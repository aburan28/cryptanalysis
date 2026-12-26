# eccbias: bias analysis and origin attribution of elliptic-curve keys

The elliptic-curve analogue of [RSABias](https://github.com/isogeny-labs/RSABias) (ESORICS 2020,
*Biased RSA private keys: Origin attribution of GCD-factorable keys*). RSABias reads implementation
fingerprints off the primes of an RSA private key; eccbias reads them off what an ECC implementation
chooses: how it draws the private scalar, how it draws ECDSA nonces, and how it encodes keys and
signatures. The pipeline is RSABias's: labelled datasets → per-source feature distributions →
clustering into indistinguishable groups → a Bayes table → classification of new keys, with the same
rules (distributions are shareable, keys are not; a group never seen producing a feature vector is
ruled out; keys of one source multiply).

What is different, because ECC is different (the full comparison is in
[docs/RSABIAS_REVIEW.md](docs/RSABIAS_REVIEW.md)):

- **There is no shipped model.** RSABias was trained on 150 million keys from 70 sources collected
  over years. eccbias ships the tool, a generation harness for the implementations installed on the
  machine, synthetic positive controls, and the distributions of a demonstration run
  ([datasets/lab-20261129](datasets/lab-20261129)). Build the model for the sources you care about.
- **Correct implementations look alike on standard curves.** For P-256, secp256k1, P-384 and P-521
  the order n is within 2^-30 of 2^W, so even naive modular reduction leaves no visible trace in the
  scalar; the expected result for a sound generator is "indistinguishable from uniform", and the
  positive controls exist to show the detector would see a bias if there were one.
- **The private-key feature is the nonce.** With d known, every ECDSA signature gives back its nonce
  k = (z + r d)/s mod n. Nonce generation (random, RFC 6979, hedged) and low-s normalisation differ
  between implementations, and nonce bit-length bias is the Minerva/LadderLeak attack surface.
- **Encoding is a feature set of its own** (SEC1/PKCS#8, named/explicit parameters, compressed
  point, fixed-width scalar octets, DER integer lengths, low-s). It fingerprints the writer of the file
  or signature rather than the generator of the scalar, so it is kept in a separate transformation.

## Install

Python 3.11+. From this directory:

```bash
pip install -e '.[analysis,safe-harness]'  # other generators; no python-ecdsa

# For python-ecdsa generators, signed synthetic controls, and the full test suite, use instead:
pip install -e '.[analysis,research-harness]'
pytest -q  # -m "not slow" skips the external generators
```

External generators used when present: `openssl`, `go`, `gpg`.
The harness extras installed in the Python 3.12 validation environment. On
2026-12-13, a Python 3.14 install stopped while building `coincurve` 21.0.0
from source because its metadata step could not find a `cffi` license file.
Use a Python version with a compatible `coincurve` wheel for these extras.
The research extra installs `python-ecdsa`, which has an unpatched timing
side channel ([GHSA-wj6h-64fc-37mp](https://github.com/tlsfuzzer/python-ecdsa/security/advisories/GHSA-wj6h-64fc-37mp)).
Use it only with synthetic or otherwise controlled research keys in an isolated
environment; do not use it for real private keys. The `safe-harness` extra
does not install it. The existing `harness` extra remains an alias for the
full research set so existing experiment plans retain their dependencies.
The `python-ecdsa` generators and signed synthetic
Weierstrass controls require the research extra (or an explicit, pinned
`python-ecdsa` installation). The demonstration dataset script uses both.

## Features

Transformations are JSON files in [eccbias/model/transformations](eccbias/model/transformations); each
feature names a function, an input and its finite value set, so a Bayes table can be built for any of
them. W is the curve's scalar width (bitlen(n) for Weierstrass curves, the stored width for
X25519/Ed25519).

| transformation | level | features |
|---|---|---|
| `scalar_v1` | key | `msb5` top 5 bits of d in width W; `deficit` W − bitlen(d) capped at 4; `lsb3`; `wrap` d < 2^W − n; `clamped` X25519 clamp pattern |
| `nonce_v1` | signature | on kc = min(k, n−k): `k_msb5`, `k_deficit`, `k_lsb3`; `low_s`; `r_len`, `s_len` DER integer length relative to ceil(W/8) |
| `encoding_v1` | key | container, where the parameters sit, optional SEC1 fields, point prefix, private octet width, deterministic nonces (two signatures of one message agree) |
| `control_mod3` | key | d mod 3, d mod 5: a negative control that carries no signal for any generator |

Under uniform sampling in [1, n): `msb5` uniform over the admissible range, `deficit` geometric
(1/2, 1/4, ...), `lsb3` uniform, `wrap` never on standard curves, `clamped` with probability 2^-5,
`kc` uniform on [1, n/2) so `k_deficit` ≥ 1. `eccbias report` tests every source against this model
(G statistic per feature) and `eccbias inspect` prints the probability of a single key's values.

## Usage

Inspect one key file (PEM or DER; SEC1, PKCS#8, OpenSSH):

```bash
eccbias inspect key.pem
```

Generate labelled datasets (keys stay local; only `dist.*.json` and `meta.json` are shareable):

```bash
eccbias gen -g openssl-genpkey -c P-256 -n 1000 -o work/ds --tag run1
eccbias gen -g go -c P-256 -c X25519 -n 1000 -o work/ds
eccbias gen -g synthetic -c P-256 -n 1000 -o work/ds -O variant=clamp+k_uniform -O seed=1
eccbias gen -g gpg -c Ed25519 -n 60 -o work/ds
```

Generators: `openssl-genpkey`, `openssl-ecparam`, `python-cryptography`, `python-ecdsa`,
`python-ecdsa-rfc6979`, `pycryptodome`, `pycryptodome-rfc6979`, `pynacl`, `coincurve`, `go`, `gpg`,
`java-sunec`, `java-bc` (Bouncy Castle), `rust-crypto` (RustCrypto p256/k256, dalek ed25519/x25519),
`mbedtls`, `wolfssl`, `synthetic`. The Go, JVM, Rust and C drivers run a small native program per
implementation (`eccbias/harness/programs/`) that prints one JSON record per key; it is built once
into `~/.cache/eccbias` (variants in [eccbias/harness/synthetic.py](eccbias/harness/synthetic.py)). Every key is
checked for d·G = Q with python-ecdsa or `cryptography` before it is recorded.
With `safe-harness`, the python-cryptography generator and this check share a
backend, so that check establishes consistency rather than independent
implementation agreement. The whole
demonstration run is [scripts/generate_lab_dataset.sh](scripts/generate_lab_dataset.sh).

Distributions, comparison, clustering:

```bash
eccbias dist -i work/ds -o work/dist                   # all four transformations, no key material in work/dist
eccbias compare work/dist/Library/OpenSSL work/dist/Library/Go -t scalar_v1
eccbias group -i work/dist -o work/groups -t scalar_v1 --plots   # groups.json, dendrogram.svg, marginal heatmaps
eccbias report -i work/dist -t scalar_v1                # Markdown table of G tests against the uniform model
```

`group` uses the sum over features of the L1 distance between marginals (what RSABias effectively
does) and writes, next to every measured distance, the distance two samples of those sizes would
show if they came from one distribution. Compare sources against that noise floor and against the
A/A pair (`--tag run1`/`run2`) of the same implementation, not against zero.

Model and classification:

```bash
eccbias build -i work/dist -g work/groups/groups.scalar_v1.json -t scalar_v1 -o work/table.json
eccbias classify -T work/table.json key1.pem key2.pem      # keys of ONE source, scores combined
eccbias evaluate -T work/table.json -i work/ds-test --batch 1 --batch 10
```

## Scale

`eccbias gen --dist-only` runs sharded parallel workers that tally the distributions on the fly, keep a
5000-key sample, verify every 20th key and write atomic, resumable shards, so 10^5-10^6 keys per
source cost CPU, not storage (measured here with 3 workers: python libraries about 1 ms/key, OpenSSL
CLI 8 ms/key, gpg 36 ms/key). `eccbias merge` sums one source measured in several places. The
preregistered depth/breadth protocol is [docs/SCALE_PROTOCOL.md](docs/SCALE_PROTOCOL.md); the
implementation x version container matrix and job template are in [scale/](scale/);
`scripts/depth_tier.sh` is depth tier 1.

## Datasets

A dataset is a directory per source with `meta.json` and a gzipped JSON-lines file of records
`{"id", "curve", "d", "x", "y", "enc": {...}, "sigs": [{"r", "s", "z", "k", "kc", "r_len", ...}]}` (hex
integers). The source name `<category> <name> <version> <generator> <curve>` is the label in
`groups.json`. See [eccbias/core/dataset.py](eccbias/core/dataset.py).

## Handling keys

The same rules as RSABias: private keys are secrets; never print scalars or nonces, never commit key
files, share `dist.*.json` and `meta.json` only. The harness generates keys for the purpose of this
analysis and nothing else; the tool is for auditing one's own implementations and public test
material (repository rule: AGENTS.md "Authorized target scope").

## Limitations

- No pre-trained model; the demonstration groups cover only the implementations installed here.
- gpg signatures are OpenPGP signatures over message plus metadata, so their nonces are not
  recovered (r, s and their lengths are kept); Ed25519 signatures are not ECDSA and carry no nonce
  features.
- `wrap` is only informative on toy orders; on X25519 it is constantly true (2^256 ≫ ℓ) and carries
  no information there.
- Clustering thresholds depend on sample size; use the expected A/A distance in `distances.json`.
