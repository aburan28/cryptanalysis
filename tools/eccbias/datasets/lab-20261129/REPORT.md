# eccbias demonstration run, 2026-11-29

Everything below is an unverified assertion of this session (`[pcc:unverified]`): no pcc claim was
filed, no independent validator has replayed it. The raw key files stay on the generating host; this
directory holds every distribution, grouping, table and evaluation the numbers come from, and
`scripts/generate_lab_dataset.sh` + `scripts/analyze_lab_dataset.py` regenerate it.

## Question

Does the RSABias method (feature distributions → clustering into indistinguishable groups → Bayes
attribution) carry over to elliptic-curve keys, and what does it see on the implementations installed
on one machine? Three things had to be shown before any finding about a library counts:

1. **Positive controls**: generators with a planted bias are separated by the feature that should see
   it (and only by it).
2. **Negative controls**: two independent runs of one implementation (A/A) land in one group, at a
   distance consistent with the analytic sampling-noise estimate; a transformation that carries no
   signal (`control_mod3`) puts everything in one group.
3. **Held-out evaluation**: tables built from run 1 classify run 2.

## Setup

- Host: 4 × Intel Xeon @ 2.10 GHz (cloud VM), Linux; generation 03:11:49–03:18:59 UTC (7 min);
  analysis about 2 min. Log: [generation_log.md](generation_log.md).
- Implementations (versions as the harness read them): OpenSSL 3.0.13 CLI (`genpkey` → PKCS#8,
  `ecparam -genkey` → SEC1); python-cryptography 50.0.1 with its bundled OpenSSL 4.0.2; Go 1.24.7
  `crypto/ecdsa`, `crypto/ecdh`, `crypto/ed25519`; GnuPG 2.4.4 / libgcrypt 1.10.3; python-ecdsa 0.19.2
  (random and RFC 6979 nonces); pycryptodome 4.6.0 (FIPS 186-3 random and RFC 6979 nonces); libsodium
  via PyNaCl 1.6.2; libsecp256k1 via coincurve 21.0.0.
- Curves: P-256, P-384, secp256k1, X25519, Ed25519 where the implementation offers them; a toy order
  `0xA000…0001` (W = 256) for the modular-reduction control.
- 1000 keys per source and replicate (60 for gpg, one process per key), three ECDSA signatures per
  Weierstrass key (message 0 twice, message 1 once, SHA-256). Every key checked independently:
  d·G = Q with python-ecdsa or `cryptography`; all 68 000 Weierstrass/25519 keys passed (toy keys have
  no curve to check against).
- Synthetic arms (seeded `random.Random`, category `Synthetic`): scalar variants `uniform` (seeds 1
  and 2), `modred64`, `topbit`, `halfrange`, `clamp`, `lsbzero`, `short`; nonce variants `k_top8zero`,
  `k_lsbzero`, `k_rfc6979`, `k_highs`; on the toy order `uniform`, `modred`, `modred64`.
- 71 sources in all; `summary.json` lists the record counts.
- Transformations: `scalar_v1`, `nonce_v1`, `encoding_v1`, `control_mod3` (definitions in
  `eccbias/model/transformations`). Clustering: sum over features of the L1 distance between
  marginals, average linkage, cut at 1.0; the expected A/A distance for each pair is in
  `groups/distances.*.json`.

## Results

### Controls

| control | expected | observed |
|---|---|---|
| A/A pairs, `scalar_v1` (29 pairs) | same group; distance ≈ expected noise | 1000-key pairs: all 26 in one group, distance 0.07–0.47 vs expected 0.09–0.38 (median 0.38 vs 0.37); 60-key gpg pairs: P-256 and Ed25519 split (1.43 and 1.63 vs expected 1.48 and 1.52, both above the cut), X25519 joined |
| A/A pairs, `nonce_v1` (23 ECDSA pairs) | same group | all 23 in one group; distance 0.15–0.40 vs expected 0.09–0.23 |
| A/A pairs, `encoding_v1` | same group, distance 0 | all 29 pairs, distance 0 |
| `control_mod3` (d mod 3, d mod 5) | one group for all 71 sources | one group; A/A distances 0.08–0.57 vs expected 0.12–0.49 |
| `topbit`, `halfrange`, `clamp`, `lsbzero`, `short` | each alone, seen by `deficit`/`msb5`, `msb5`/`deficit`, `clamped`/`lsb3`, `lsb3`, `deficit`/`msb5` | each alone (groups 11, 7, 6, 8, 10); G tests `p < 1e-270` on the named features and `p > 0.1` on the others, except the expected side effects (`clamped` moves with `short`/`topbit` because the clamp needs bit W−2) |
| `modred64` (FIPS 186-4 B.4.1) | indistinguishable from uniform | in the uniform group on P-256 and on the toy order; all G tests `p > 0.3` |
| `modred` on the toy order | `wrap` excess: 2·(2^W − n)/2^W = 0.75 vs 0.6 under uniform | `wrap` G = 91.6, `p = 1e-21`; forms a group with the two unbiased toy arms at the 1.0 cut (distance 0.3–0.4 above them), i.e. visible to the G test, below the clustering cut at 1000 keys |
| `k_top8zero`, `k_lsbzero` | alone, seen by `k_msb5`/`k_deficit` and `k_lsb3` | alone (nonce groups 6 and 5); G = 16 636 and 8 318 |
| `k_rfc6979` | nonce distribution uniform; `deterministic` = True in `encoding_v1` | in the uniform nonce group; alone in `encoding_v1` (group 12). One `k_lsb3` G test gave `p = 4e-5` at seed 1; seeds 7 and 8 gave `p = 0.13` and `0.20` (a 1-in-25 000 event among about 210 tests) |
| `k_highs` (no low-s normalisation) | `low_s` ≈ 1/2 | joins the non-normalising libraries (nonce group 3) |

### What the implementations look like

`scalar_v1` (figure: `groups/dendrogram.scalar_v1.svg`, heatmaps `groups/marginal.scalar_v1.*.svg`):

- **Every Weierstrass source** (OpenSSL 3.0.13 both paths, OpenSSL 4.0.2 via python-cryptography, Go,
  libgcrypt, python-ecdsa, pycryptodome, libsecp256k1; P-256, P-384, secp256k1) is in one group with
  the uniform and `modred64` synthetic arms. No G test against the uniform model falls below
  `p = 0.02` on 40 sources × 5 features; the lowest is `lsb3` of OpenSSL ecparam P-256 run 2
  (`p = 0.004`, run 1 `p = 0.28`). This is the expected outcome for correct generators on these curves
  and the controls above show the instrument would have seen a top-bit, half-range, clamp, low-bit
  or 8-bit-short bias.
- **X25519 splits by how the scalar is stored**: OpenSSL (CLI and python-cryptography) and libgcrypt
  store the clamped scalar (`clamped` = True for 1000/1000 and 60/60 keys; `msb5` in 8–15, `lsb3` = 0),
  while Go `crypto/ecdh` and libsodium store the raw 32 random bytes (G tests `p > 0.05` against
  uniform bytes; `clamped` at the 2^-5 rate). Both are correct X25519; the stored form is the
  fingerprint.
- **Ed25519 private keys** are 32-byte seeds everywhere (uniform bytes, one group with the raw X25519
  keys).

`nonce_v1` (`groups/dendrogram.nonce_v1.svg`): five groups. Group 3 (31 sources): OpenSSL, Go,
pycryptodome, python-ecdsa and the `k_highs` arm, i.e. every implementation that does not normalise
s (`low_s` ≈ 0.5). Group 4: libsecp256k1 and the normalised synthetic arms (`low_s` = 1). Recovered
nonces of every ECDSA library are consistent with uniform `kc` (`k_msb5`, `k_deficit`, `k_lsb3`
G tests `p > 0.03`, 3000 signatures each). gpg signatures are OpenPGP signatures over message plus
metadata, so no nonce is recovered; they form their own group on `low_s`/length features alone.
`r_len`/`s_len` are DER-exact for every library (0 or +1 sign byte, each about half).

`encoding_v1` (`groups/dendrogram.encoding_v1.svg`): 12 groups, every A/A pair at distance 0. The
file writer is identified exactly: OpenSSL `genpkey`, python-cryptography and pycryptodome write
PKCS#8 with a named curve and the public key but no SEC1 parameters; OpenSSL `ecparam`, Go
(`MarshalECPrivateKey`) and python-ecdsa write SEC1 with parameters and public key; libsodium and
libsecp256k1 hand out raw bytes; gpg OpenPGP packets. Private scalars are fixed-width (32 bytes for
256-bit curves) in every encoder seen. `deterministic` (two signatures of message 0 agree) is True for
python-ecdsa-rfc6979, pycryptodome-rfc6979, libsecp256k1 and gpg P-256 (libgcrypt RFC 6979 under a
fixed `--faked-system-time`), False for OpenSSL, Go (hedged) and the random modes.

### Held-out evaluation (tables from run 1 / seed 1, keys of run 2 / seed 2)

Top-1 / top-2 / top-3 accuracy in percent; one trial is a batch of keys (or signatures) of one source.

| transformation | table | n = 1 | n = 10 | n = 100 |
|---|---|---|---|---|
| scalar_v1 (11 groups) | joint, α = 0 | 21.5 / 56.9 / 90.5 | 99.6 / 99.8 / 99.8 | 100 / 100 / 100 |
| scalar_v1 | joint, α = 0.5 | 80.5 / 98.5 / 99.8 | 99.8 / 99.8 / 99.8 | 100 / 100 / 100 |
| scalar_v1 | naive, α = 0.5 | 13.6 / 52.2 / 90.5 | 93.9 / 99.8 / 100 | 100 / 100 / 100 |
| nonce_v1 (5 groups, trials are signatures) | joint, α = 0 | 52.5 / 86.9 / 99.3 | 97.0 / 99.6 / 100 | 75.0 / 97.1 / 100 |
| nonce_v1 | joint, α = 0.5 | 55.4 / 91.4 / 99.2 | 100 / 100 / 100 | 100 / 100 / 100 |
| nonce_v1 | naive, α = 0.5 | 52.6 / 86.9 / 99.3 | 100 / 100 / 100 | 100 / 100 / 100 |
| encoding_v1 (12 groups) | joint, α = 0 | 100 / 100 / 100 | 100 / 100 / 100 | 100 / 100 / 100 |
| encoding_v1 | joint, α = 0.5 | 84.3 / 84.7 / 84.7 | 84.3 / 84.7 / 84.7 | 84.6 / 84.6 / 84.6 |
| encoding_v1 | naive, α = 0.5 | 100 / 100 / 100 | 100 / 100 / 100 | 100 / 100 / 100 |

Trials: 26 180 / 2 618 / 260 for key-level transformations, 51 180 / 5 118 / 511 for nonces. Random
guessing: 9%, 20%, 8%. The 0.2% of batches scalar_v1 misses at n = 10 and 100 are the 60-key gpg
sources, whose run 1 and run 2 were put in different groups by the clustering (see controls).

Two things the table shows about the method rather than the libraries:

- With α = 0 (RSABias's "never seen = ruled out"), the joint scalar table has 5120 cells and 1000
  training keys for a small group, so a single test key often lands in a never-seen cell of its own
  group and is ruled out (21.5% top-1); Laplace smoothing restores 80.5%. RSABias had millions of keys
  per group, so this did not arise there. The nonce table at n = 100 shows the same effect (75%
  vs 100%): a batch of 100 signatures almost surely hits one never-seen cell.
- α = 0.5 over the enumerated 16 200-cell encoding space swamps 1000-key groups (84%); smoothing has
  to be scaled to the cell count, or the naive table used, when the space is large and the data small.

## What this does and does not establish

- The pipeline works end to end on EC keys, with the controls one would want before any finding, on
  one machine and one day. `[pcc:unverified]`
- Among the implementations here, the scalar generators are indistinguishable from uniform at 1000
  keys, and the distinguishing structure is in the stored form of X25519 scalars, in low-s
  normalisation, in deterministic nonces and in the file encoding. These are facts about these
  versions on this host; a different version or build (OpenSSL 1.x, a hardware token, a different
  language runtime) may differ and is exactly what the harness is for.
- Nothing here is an attack or a weakness: a clamped stored scalar, a random nonce and a normalised s
  are all correct behaviour. The nonce features would show a Minerva-style bit-length bias if one were
  present; none is, in 3000 signatures per source.
- Sample size sets the clustering cut: at 1000 keys the expected A/A distance is about 0.37 and the
  cut 1.0 holds; at 60 keys it is about 1.5 and a source of that size cannot be placed. RSABias's
  guide notes the same for its 10-key samples; eccbias prints the number.

## Reproduce

```bash
pip install -e 'tools/eccbias[harness,dev]' && pytest -q tools/eccbias
tools/eccbias/scripts/generate_lab_dataset.sh work/ds 1000 60        # about 7 min; writes keys locally
python3 tools/eccbias/scripts/analyze_lab_dataset.py work/ds work/pkg  # dist, group, report, build, evaluate
```

The synthetic arms are seeded and reproduce exactly; the library arms are fresh draws, so their
distributions reproduce only in distribution (compare with `eccbias compare`, against the expected A/A
distance).

## Sources checked

- `research-kb` MCP server: not reachable in this session; `scripts/research-kb` has no executable.
  Fallback `rg` over cryptanalysis `docs/`: no prior ECC key-origin or nonce-bias study
  (`docs/hashed-ecdl.md`, `docs/GPU.md`, `docs/REVIEW-2026-09-25.md` match only "clamp" in other senses).
- RSABias fork `isogeny-labs/RSABias` at its `main` of 2026-11-29 (`README.md`, `AGENTS.md`,
  `docs/guide.md`, `rsabias/core/*.py`, `rsa_fingerprint.py`): reviewed in
  [docs/RSABIAS_REVIEW.md](../../docs/RSABIAS_REVIEW.md).
- Standards read for the features: FIPS 186-4 B.4.1/B.4.2 and 6.4 (hash truncation), RFC 5915 (SEC1
  ECPrivateKey), RFC 5958 (PKCS#8), RFC 7748 (X25519 clamp), RFC 6979, RFC 9580 §5.5.5.6 (OpenPGP
  Curve25519 secret byte order, confirmed against the public key in `tests/test_harness.py`).
