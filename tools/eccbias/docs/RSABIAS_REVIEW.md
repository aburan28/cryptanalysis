# Review of RSABias (isogeny-labs/RSABias fork of crocs-muni/RSABias)

Reviewed at the fork's `main` on 2026-11-29 (shallow clone; the fork's last push was 2026-11-12).
Scope: what the tool does, how its pipeline is built, what carries over to an elliptic-curve
analogue and what does not. Private keys were not involved; the baby dataset and the sample key in
the repository are public.

## 1. What it is

A Python tool and pre-trained model from the ESORICS 2020 paper *Biased RSA private keys: Origin
attribution of GCD-factorable keys* (Janovsky, Nemec, Švenda, Sekan, Matyáš). It attributes an RSA
**private** key to one of 26 groups of sources (70 libraries, cards and HSMs collected until 2020)
from five features of the primes:

| feature | what it reads | why it is biased |
|---|---|---|
| msb5(p), msb5(q) | top 5 bits of each prime (byte-aligned width) | prime-generation interval choices (e.g. forcing the top two bits, or p in [√2·2^(k-1), 2^k)) |
| Blum | p ≡ q ≡ 3 mod 4 | some implementations force Blum primes |
| modular fingerprint | smallest bound B ∈ {1, 5, 251, 17863} such that p−1 and q−1 have no odd factor ≤ B | sieving/trial-division strategy of the prime generator (OpenSSL avoids factors to 17863) |
| ROCA | modulus has the Infineon structure (CVE-2017-15361) | a specific generator family |

The model is a "complex" (joint) Bayes table: P(feature vector | group) estimated from the training
distribution of each group, scores multiplied over keys of one source; a zero cell means the group is
"impossible". Single-key accuracy 47.7% over 26 groups (random: 4%); about 89% with 10 keys.

The fork adds what the upstream lacked for use by agents and people: a README with a supported-formats
table and known limitations, `docs/guide.md` with copy-paste walkthroughs, `tools/` (summarise
reports, PEM to dataset, compare distributions, convert the 2020 pickle to `.npz`), an `.npz` model
that loads without unpickling, regression tests against golden outputs recorded in the 2020
environment, a Dockerfile, an `AGENTS.md`, an `rsa-key-analyst` agent and a `prepare-rsa-keys`
skill with `normalize_keys.py` (converts any common encoding to PKCS#1 PEM without reordering p, q).

## 2. What works well

- **The method is sound and honest about its limits.** Features are chosen for mechanism, not
  mined; the answer is a group, with precision/recall per group; impossible groups are the most
  reliable single-key result; the guide says plainly that the model knows only sources until 2020
  and that OpenSSL 3 lands outside the OpenSSL group.
- **Distributions, not keys, are the shareable artefact.** `dist.json` per source holds counts of
  feature vectors and no key material; `compare_dist.py` and `group` work on those. This is the right
  privacy boundary and it is what the ECC tool copies.
- **Encoding pitfalls are documented** (OpenSSH import swaps p and q in pycryptodome; DER and
  encrypted PEM fail; the digest printed is of the file, not the key).
- **The fork's engineering is careful**: the `.npz` conversion is lossless and tested against the
  legacy pickle, golden outputs are frozen and must not be regenerated in the new environment, and
  the normalisation script re-reads every PEM it writes and aborts if the p/q order changed.

## 3. Weaknesses found

Code (`rsabias/core`):

1. `ProbaTable.get_trans_ranges()` and `get_feature_names()` hard-code the ranges and names of
   `5p_5q_blum_mod_roca.json` (classifier.py:507–535). Any other transformation (e.g.
   `prime_wise.json`, needed for `batch_gcd`) requires editing the code, as the README admits. In
   the ECC tool every feature declares its own finite value set, so tables are built for any
   transformation.
2. The feature DSL (`features.Parser`) is a hand-written parser of a positional mini-language
   (`__from_parameters` "guesses argument positions"; `options['part'] = options['count'] =
   options['value'] = args[0]`). Powerful but fragile and hard to extend; features.py is 1708 lines.
3. `classify_key` reads the key file as text (`open(..., 'r')`), so DER fails with a codec error, and
   `evaluate` ignores `-l`; `batch_gcd` has a placeholder path in code. All listed in the README's
   known limitations; none fixed in the fork.
4. The classification table is stored as `str(list)` per cell in the legacy pickle (`str(values)`),
   parsed back with `ast.literal_eval`; the fork's `.npz` path avoids this, but `build` still writes
   the legacy form first.
5. Clustering (`table.Table.group`) clusters each feature separately and joins the labels with `*`,
   at a fixed threshold of 0.1 that an interactive click can change; there is no estimate of the
   sampling noise of the distance, so a small source can form its own group by noise (the guide
   notes this for 10-key samples). The ECC tool reports the expected A/A distance for each pair.
6. Key-size independence of the features is asserted from the paper; the tool does not check it.
7. No feature is a negative control. A transformation known to carry no signal (e.g. small residues
   of p) would calibrate the clustering and the significance tables.

Documentation and process:

8. `docs/guide.md` says 184 sources' distributions are in `model/distributions`; the README says 70
   sources and 26 groups. Both are right (sources × key lengths vs. sources) but the two counts
   should be reconciled in one place.
9. The README still points the install at `crocs-muni/RSABias` and the paper link says "TBA" in two
   places (arXiv 2009.06700 is linked further down).
10. The `rsa-key-analyst` agent's combining snippet is correct (sum of logs), but
    `tools/summarize_classification.py` and the agent compute the same thing in two places.

None of these affects the paper's results; they affect how far the tool can be taken to new
features, new sources and new key types, which is exactly what an ECC version needs.

## 4. What transfers to elliptic curves and what does not

RSA's biases come from **prime generation**: how the interval is chosen, how candidates are sieved,
whether Blum primes are forced. ECC key generation has no primes; the private key is a scalar
d ∈ [1, n−1] and the public key is Q = dG. What differs between implementations is:

| where | choice | visible as |
|---|---|---|
| scalar drawing | rejection sampling of W = bitlen(n) bits; W bits mod n (biased towards [0, 2^W − n)); W+64 bits mod (n−1) + 1 (FIPS 186-4 B.4.1, negligible bias); forced top bit; W−1 bits | top bits and bit-length deficit of d in width W; `wrap` (d < 2^W − n) only when 2^W − n is a sizeable fraction of n, which no standard curve has |
| Montgomery/Edwards scalars | clamped at generation (OpenSSL, GnuPG) or stored raw and clamped at use (libsodium, Go) | low 3 bits, bit W−2, bit W−1 of the stored bytes |
| ECDSA nonces | random k; RFC 6979 deterministic; "hedged" (random mixed with the key and message, Go); nonce bit-length leaks (Minerva, CVE-2019-15809) | with d known, k = (z + r·d)/s mod n is recovered per signature; read as kc = min(k, n−k) because low-s normalisation maps k to n−k |
| signature encoding | s normalised to the low half (libsecp256k1, Go) or not (OpenSSL, python-ecdsa); DER INTEGER length handling | `low_s`; r/s content length relative to ceil(W/8) |
| key encoding | SEC1 vs PKCS#8; named curve vs explicit parameters; optional SEC1 fields; compressed vs uncompressed point; fixed-width vs stripped private octet string (RFC 5915) | encoding transformation, kept apart from the generation features because re-encoding changes it |

Two consequences for the design, both different from RSA:

- **Standard curves leave little room for scalar bias.** For P-256, secp256k1, P-384 and P-521,
  2^W − n < 2^−30·n, so even naive modular reduction is invisible at any practical sample size; a
  uniform-looking scalar distribution is the expected outcome for a correct implementation, and the
  tool's job is as much to confirm that (with controls that prove it would see a bias) as to find
  differences. Clamped curves (X25519) and nonces are where real structure appears.
- **The private-key analogue is the nonce, not the scalar.** RSABias needs p and q; eccbias needs d
  to recover nonces, which is where ECDSA implementations differ most and where the known attacks
  live. With public keys and signatures only, the encoding and low-s features remain (and, unlike
  RSA, they are present in every TLS handshake or certificate).

The RSABias pipeline (datasets with `meta.json` → `dist` → `group` → `build` → `classify` /
`evaluate`) transfers unchanged, as do the shareability rule (distributions, never keys), the
"impossible group" semantics and the multiply-over-keys combination. What eccbias adds: feature
value sets declared in the transformation JSON (fixes 1), a plain declarative feature list (2), JSON
tables (4), the expected A/A distance beside every measured one (5), an explicit negative-control
transformation (7), and a generation harness so that new sources are a command, not a request to
the authors.

## 5. Recommendations for the RSABias fork

- Derive table coordinates from the transformation (each feature knows its range; `Distribution.range`
  already exists) instead of `get_trans_ranges()`; `prime_wise.json` would then work.
- Open the key as bytes in `classify_key` and pass them to `RSA.importKey`, which accepts DER.
- Report the expected sampling noise of the clustering distance per pair, as eccbias does, and say
  in the guide how many keys a new source needs before it can join or leave a group.
- Reconcile the source counts and the `TBA` paper links in the README.
