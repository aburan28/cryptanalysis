# eccbias at scale: preregistered protocol (draft v1, 2026-11-29)

Status: frozen for depth tier 1 (this host) when its first commit lands; tiers 2 and 3 are frozen
when their execution route is confirmed. Every statement about results is `[pcc:unverified]` until
an independent validator replays it. Follows `docs/experiment-seeds.md` (seed panels and logical
streams for the synthetic arms; library arms are fresh draws by construction, so their reproducibility
is in distribution, checked by the A/A replicate) and the controlled-experiment rules (negative and
positive controls on every batch, same instrument on every arm, effect sizes with uncertainty).

## 1. Questions

Q1 (depth). At 10^5 and 10^6 keys per source, do the scalar generators of the installed
implementations remain indistinguishable from uniform, and from each other, on standard curves?
Prediction: yes for every correct implementation (the only mechanism that could differ, modular
reduction without extra bits, biases by 2^-32 on P-256/secp256k1/P-384/P-521 and is invisible at any
feasible n). A difference at the 1e-3 level on `msb5`/`deficit`/`lsb3` would be a finding that needs a
mechanism before it is reported as one.

Q2 (nonces at depth). At 10^5-10^6 signatures per source, do recovered nonces kc stay uniform on
[1, n/2)? In particular, is the rate of nonces with bit-length deficit ≥ 4 (the cap) equal to 2^-3 of
the deficit ≥ 1 baseline, and is `k_lsb3` uniform? Prediction: yes for random, RFC 6979 and hedged
nonces. A Minerva-class leak would show as a deficit-rate shift; the smallest shift detectable at n
signatures is about 3·sqrt(p(1−p)/n) with p = 1/16 (deficit = 4 under uniform kc): 2.3e-3 at 10^5,
7e-4 at 10^6.

Q3 (breadth). Across implementations and versions (the matrix in `scale/matrix.json`), which
groups does the clustering form on `scalar_v1`, `nonce_v1` and `encoding_v1`, and how many sources
per group? Prediction: `scalar_v1` splits Weierstrass sources only by curve-independent anomalies
(none expected) and 25519 sources by stored clamp; `nonce_v1` splits by low-s normalisation and by
any bit-length structure; `encoding_v1` splits by writer. Older Go (≤ 1.19, N+8-byte reduction) is
predicted to join the uniform group (the 64 extra bits leave < 2^-64 bias).

Q4 (attribution). Trained on replicate 1 of every source and evaluated on replicate 2: top-1
accuracy at 1, 10, 100 keys and at 1, 10, 100 signatures, per transformation, joint table with alpha
scaled as 1/cells and naive table. Report the accuracy against the number of groups; random guessing
is 1/groups.

## 2. Arms and sample sizes

| tier | where | sources | keys per source | replicates | signatures |
|---|---|---|---|---|---|
| 1 | this host (4 cores) | the 11 installed generators on their curves (33 sources) + 15 synthetic arms | 10^5 (gpg 10^4) | 2 (A/A) for every library source; seeds 1 and 2 for the synthetic null | 3 per Weierstrass key |
| 2 | EKS Spot (isolab, custom command jobs) or a GitHub Actions matrix, decided by the owner | tier 1 sources + the version matrix (`scale/matrix.json`, about 60 images) | 10^5 | 2 | 3 per key |
| 3 | same route | anchor sources only: OpenSSL 3.x, Go current, libsecp256k1, libgcrypt, python-cryptography; P-256 and secp256k1 | 10^6 | 2 | 3 per key (3·10^6 nonces) |

Every batch of library sources runs with the synthetic null arm (two seeds) and the positive
controls at the same n, through the same shard runner, on the same image base, so that any
pipeline artefact shows on the controls first.

## 3. Instrument

`eccbias gen --dist-only` (`eccbias/scale.py`): shards of 5000 keys, feature tallies on the fly, a
5000-key sample per source, d·G = Q checked on every 20th key (sampled verification; a failure aborts
the shard), finished shards written atomically and skipped on rerun. Transformations `scalar_v1`,
`nonce_v1`, `encoding_v1`, `control_mod3` as committed in this PR's `eccbias/model/transformations`;
their JSON is part of the frozen instrument and changes only with a new protocol version.
Provenance per source: eccbias commit, library version string, image digest (tiers 2-3), host,
timestamps, per-shard seconds and seeds.

## 4. Analysis plan (fixed before the data)

1. A/A: for every source, distance(replicate 1, replicate 2) under the marginal metric against the
   analytic expected distance (`expected_aa_distance`); report the ratio. A source whose ratio
   exceeds 2 is flagged and re-run before it enters the clustering.
2. Uniform model: G test per feature per source (`eccbias report`); with about 50 sources × 5
   features × 3 transformations ≈ 750 tests, a finding needs p < 1e-6 (Bonferroni 1e-3 / 750) and a
   replicate that reproduces it, and is then described by its effect size (percentage points), not
   its p.
3. Clustering at the marginal metric; the cut is set at 3× the expected A/A distance of the
   smallest source in the batch (at n = 10^5 that is about 0.11; at 10^6 about 0.035), so a group is
   a set whose members are closer than three noise floors.
4. Attribution as in Q4, tables from replicate 1, keys from replicate 2.
5. Controls decide whether a batch is admissible: null-arm A/A ratio ≤ 2, every positive control
   alone in its group, `control_mod3` one group. A batch failing a control is reported and excluded,
   not repaired.

## 5. Stop rules and budget

Tier 1: about 3.5 CPU-hours (measured throughput: python libraries 1 ms/key with 3 workers, OpenSSL
CLI 8 ms/key, gpg 36 ms/key); stop if the null-arm A/A ratio exceeds 2 (instrument fault).
Tier 2: 60 images × 5 curves × 2 replicates × 10^5 keys; at 1-8 ms/key that is 15-120 CPU-hours
plus image builds; stop a cell at 2 hours wall. Tier 3: 10 sources × 2 × 10^6 keys, about 20-60
CPU-hours. Spot interruption loses at most one shard (5000 keys).

## 6. What is reported

Per tier: the controls table, the A/A table, the uniform-model table, the groups per transformation
with the dendrogram, the attribution table, provenance per source, and the distance of every library
source to the uniform synthetic arm with its noise floor. Distributions and samples are committed;
keys are not. Claims use the words "indistinguishable at n" and "differs by x pp on feature f"; no
implementation is called biased without a mechanism and a replicate.
