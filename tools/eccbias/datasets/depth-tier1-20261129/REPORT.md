# eccbias depth tier 1, 2026-11-29

Unverified assertions of this session (`[pcc:unverified]`). Protocol: [docs/SCALE_PROTOCOL.md](../../docs/SCALE_PROTOCOL.md),
tier 1. Tables: [TABLES.md](TABLES.md).

## Question

Depth (protocol Q1, Q2): at 10^5 keys per source, do the scalar generators of the implementations
installed on the session host remain indistinguishable from uniform and from each other, and do the
recovered ECDSA nonces stay uniform on [1, n/2)? Preregistered prediction: yes for all.

## Setup

- 23 library sources × 2 replicates at 10^5 keys (gpg 10^4) on the session host (4 vCPU, Ubuntu 24.04:
  OpenSSL 3.0.13, gnupg 2.4.4 / libgcrypt 1.10.3, Go 1.24.7, python-cryptography 50.0.1 on OpenSSL
  4.0.2, python-ecdsa 0.19.2, pycryptodome 4.6.0, PyNaCl 1.6.2, coincurve 21.0.0), `eccbias gen
  --dist-only`, started 03:43:56Z.
- The session container restarts whenever the session idles; the run was resumed three times at
  shard granularity (finished shards are skipped, an interrupted shard is redone), and the remaining
  cells (OpenSSL `genpkey` Ed25519 run2, `ecparam` P-256 run2, the six gpg cells) ran on a Runpod
  `ubuntu:24.04` pod with the same OpenSSL 3.0.13 and libgcrypt 1.10.3. Where both ran a cell
  (`ecparam` P-256 run1) the session host's copy is used.
- The session host never reached the synthetic arms; the admission controls are the seven synthetic
  arms at 10^5 from the `pylibs-current-synthetic` Runpod pod (same eccbias commit family, different
  host).
- 62 sources, 5.66 × 10^6 keys.

## Results

| transformation | cut | groups | A/A pairs | largest A/A ratio | control |
|---|---:|---:|---:|---:|---|
| scalar_v1 | 0.366 | 6 | 28 | 1.22 | clamp, short, topbit each alone |
| nonce_v1 | 0.050 | 4 | 17 | 1.50 | k_top8zero alone |
| encoding_v1 | 0.050 | 11 | 28 | 1.00 | k_rfc6979 alone |
| control_mod3 | 0.116 | 1 | 28 | 1.56 | one group |

- Admissible: every A/A ratio ≤ 2, positive controls alone, negative control one group.
- Scalars: 288 G tests at 3.5 × 10^-6, no finding (flags only for the stored X25519 clamp of OpenSSL
  3.0.13, libgcrypt 1.10.3 and python-cryptography). The 30 Weierstrass sources lie at a median 1.07
  and at most 1.26 noise floors from the uniform arm.
- Nonces: 120 G tests at 8.3 × 10^-6, no finding; on the nonce-value features the 30 ECDSA sources lie
  at a median 0.92 and at most 1.22 noise floors from the uniform arm.
- Attribution (run1 → run2): `scalar_v1` 61.8 % / 99.9 % / 100 % top-1 at 1, 10, 100 keys (6 groups);
  `nonce_v1` 56.3 % / 99.9 % / 100 % (4 groups); `encoding_v1` 100 % at every size (11 groups).
- The groups are those of the 2026-11-29 demonstration at 10^3 keys, now with a noise floor three times
  lower: depth did not split any group that breadth or the demonstration had joined.

## What this establishes

At 10^5 keys and 3 × 10^5 signatures per source the installed implementations show no scalar or nonce
structure beyond the documented stored clamp. Tier 3 (10^6 keys for the anchor sources) would lower
the detectable nonce deficit-rate shift from about 1.3 × 10^-3 to 4 × 10^-4; on present evidence it is
not where attribution value lies, and breadth (more implementations, older and flawed versions) is.
