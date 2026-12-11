# pqbias

Source attribution for ML-KEM (FIPS 203) and ML-DSA (FIPS 204) keys and
signatures, modelled on [RSABias](https://github.com/crocs-muni/RSABias).

RSABias answers "which library made this RSA key?" by measuring biases that
each library's prime-generation code leaves in the public modulus. pqbias runs
the same pipeline (labelled datasets from real libraries, categorical
features, grouping of sources that cannot be told apart, naive Bayes over the
groups) on the post-quantum standards.

## What it finds [pcc:unverified]

The headline result is negative, and it is the expected one.

**Public keys carry no library fingerprint.** In ML-KEM and ML-DSA the whole
key pair is a deterministic function of a 64- or 32-byte seed, expanded with
SHAKE. There is no library-specific sampling loop whose choices reach the
public key, which is what RSA prime generation gave RSABias. Every conforming
library draws from the same distribution, and the measurements agree: all
sources land in one group, source accuracy sits at chance for single keys and
for batches of 50, and a random forest on the raw key bytes does no better.
Numbers are in [results/report.md](results/report.md).

The test is not blind. A planted one-bit bias in the public seed `rho` is
separated and classified perfectly at batch size 50 (see
`test_grouping_has_power_and_respects_null`).

**What does identify a source:**

| Signal | Who can see it | Separates |
|---|---|---|
| Signature length and which verifier accepts it | anyone | CRYSTALS-Dilithium round 3 from ML-DSA |
| Private-key encoding: PKCS#8 `seed`, `expandedKey` or `both`, or a raw blob | holder of the key file | OpenSSL (`both`) from seed-only exporters from expanded-only ones |
| Seed-to-key derivation: FIPS final or round 3 | holder of the seed | pre-standard Kyber/Dilithium keygen from ML-KEM/ML-DSA |
| Signing mode: deterministic or hedged | holder of the private key | libraries whose default `sign` is deterministic (RustCrypto `ml-dsa`) |

**What stays invisible:** a round-3 Kyber public key, or its expanded private
key, is byte-for-byte a valid ML-KEM key. Without the seed nothing tells them
apart. Two OpenSSL versions are indistinguishable in every view, as are any
two libraries that share an export format and signing default.

## Use

From `tools/pqbias/`:

```bash
uv venv && uv pip install -e '.[dev]'
```

Attribute a key with the bundled model:

```bash
pqbias classify --private key.pem
```

```bash
pqbias classify --public pub.pem --sig sig.bin --msg msg.bin
```

Build your own datasets and model from the libraries on your machine:

```bash
pqbias gen --alg ML-DSA-65 -n 500 --out data/ML-DSA-65.jsonl
```

```bash
pqbias evaluate data/*.jsonl --report results/report.md --model models/default.json
```

Check a population of keys for duplicates, shared public seeds and
non-conforming records (the analogue of a batch-GCD sweep):

```bash
pqbias audit data/ML-KEM-768.jsonl
```

## Sources

`pqbias gen` uses whatever it finds, each through its default keygen, default
private-key export and default signing call:

- OpenSSL CLI, every distinct version on the machine that supports ML-KEM
- pyca/cryptography
- Go standard library (`crypto/mlkem`, `crypto/mldsa`), via `generators/go`
- RustCrypto `ml-kem` and `ml-dsa`, via `generators/rust`
- kyber-py and dilithium-py, FIPS mode
- kyber-py and dilithium-py, round-3 mode, as a known pre-standard source

To add a library, write a program that prints one JSON object per line with
hex fields `source`, `alg`, `pk`, `priv`, and for ML-DSA `msg` and `sig`, and
append its output to the dataset.

## Method

1. **Features.** All categorical. Public: validity of the encoding, small
   masks of `rho` and of the first and last `t` coefficients, a bucketed
   coefficient mean; for signatures the length, which verifier accepts, and
   masks of `c~`, `z` and the hint weight. Private: container, encoding
   choice, PKCS#8 details, internal consistency, seed derivation, signing mode.
2. **Grouping.** For each pair of sources, a chi-square homogeneity test per
   feature, Bonferroni-corrected over features and pairs, alpha 0.01. Groups
   are the connected components of "not distinguishable".
3. **Classifier.** Naive Bayes with Laplace smoothing over groups, trained on
   half the data and scored on the other half at batch sizes 1, 10 and 50.
4. **Controls.** Chi-square of `rho` bytes against uniform per source, and a
   200-tree random forest on raw public-key bytes with 5-fold cross-validation.

## Limits

- The model knows only the libraries and versions present when it was built.
  Group labels are lower bounds: a library not in the dataset may share a group.
- Private-view features describe defaults. An application can re-encode a key
  or ask for deterministic signing, and the attribution follows the
  application's choice.
- A signature that fails the pure, empty-context verifier is reported as
  `fail`. It may be a valid HashML-DSA or non-empty-context signature.
- No side channels and no active probing of how implementations treat
  malformed inputs. Both are real fingerprinting surfaces and both are out of
  scope here.

## Evidence for the bundled report

`results/report.md` and `models/default.json` come from one run on
2026-12-11 (UTC) on macOS arm64: 500 keys per source and parameter set, with
OpenSSL 4.1.0 and 3.6.5, pyca/cryptography 51.0.1, Go 1.27.4, RustCrypto
`ml-kem` 0.3.7 and `ml-dsa` 0.1.3, kyber-py 1.2.0 and dilithium-py 1.5.1.
pyca/cryptography and the Go standard library have no ML-KEM-512, so that
parameter set has five sources and the others seven.

The datasets hold throwaway private keys, total 190 MB, and are not in Git or
the artifact store. Their SHA-256 digests:

| file | sha256 |
|---|---|
| `ML-DSA-44.jsonl` | `b75a8e1a89f8c401b921c224855c2eee3ba1518418c7449966383e341f7caf98` |
| `ML-DSA-65.jsonl` | `5772181f80e6a50ff8ff69bf0b1df1b523dede05880792071cd56868a7240bc9` |
| `ML-DSA-87.jsonl` | `b51513a9695c7c8bb50b962cef109d65740a44617b31340df1a8746813a9eb23` |
| `ML-KEM-1024.jsonl` | `c9a4fdcf783fd227c1ba8308a2c7140b6945b27cf6a4d1a470b9ce5018073dfc` |
| `ML-KEM-512.jsonl` | `0a0d3dea8fa098d353dceb5ab46acb3f9199fab5a321ccd0327bcfa870333426` |
| `ML-KEM-768.jsonl` | `d6a4e926e57da0d31ccdb5249d29fad6386f41518bd343922959e242dcb0bbb6` |

The libraries draw from the operating system's entropy source and take no
seed, so a rerun gives fresh keys and the same conclusions, not the same
bytes. The train/test split and the random forest use fixed seed 1.
