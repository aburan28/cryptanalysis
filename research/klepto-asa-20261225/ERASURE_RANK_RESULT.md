# Frozen augmented transcript: erasure-rank result

The [pre-outcome protocol](ERASURE_RANK_PROTOCOL.md) and independent
[`erasure_rank_audit.py`](erasure_rank_audit.py) were pushed at source
commit `d77df8dcc572c712a217482e10c74d5a62926c1d` before the first
run. The source SHA-256 is
`4614c780d36f64eed02fe208d1ad4e3006a58692a89f11809a0f03fe65cc95c4`.
The exact protocol command exited zero; the UTC result record was taken
at 2026-12-25T18:18:50Z. The input's verified SHA-256 was the frozen root
`3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a`.
The 150 candidate `r` values were distinct, and all 300 public rows had
rank 256 `[pcc:unverified]`.

Every one of the 150 single-signature erasures and all 11,175 unordered
two-signature erasures preserved rank 256. For each larger count, all
2,048 predetermined masks were distinct:

| Erased signatures | Full rank / 2,048 | Minimum–maximum observed rank | Independent uniform-row reference |
| ---: | ---: | ---: | ---: |
| 10 | 2,048 | 256–256 | 0.9999999404 |
| 20 | 1,933 | 255–256 | 0.9387905059 |
| 21 | 1,540 | 254–256 | 0.7701015869 |
| 22 | 605 | 253–256 | 0.2887880951 |
| 23 | 0 | 252–254 | 0 |

The primary fixed-mask result is `605/2048 = 0.29541015625` at 22 erased
signatures. At 23 erasures only `2*(150-23)=254` rows remain, so rank 256
is impossible regardless of row quality. Permuting surviving signatures
does not change GF(2) rank. This tests rank on one planted transcript;
the verified selector equations are consistent with its signing scalar,
so full rank is the algebraic condition for that transcript's unordered
linear recovery `[pcc:unverified]`.

The reference column assumes *new independent uniform row vectors*. The
actual rows are SHA-256 functions of the same frozen selected `r` values,
and the masks only sample erasures of this one matrix. The counts are not a
natural-target success rate, a worst-case erasure guarantee, a population
TV or equivalence test, or evidence that the ephemeral auxiliary field can
be transported in a standard ECDSA signature `[pcc:unverified]`.

## Complete command output

```json
{"all_retained_rank": 256, "exhaustive": [{"erased": 1, "rank_histogram": {"256": 150}}, {"erased": 2, "rank_histogram": {"256": 11175}}], "frozen_sha256": "3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a", "sampled": [{"distinct_masks": 2048, "erased": 10, "full_rank": 2048, "iid_uniform_row_reference": "0.9999999403953564088472578497747873031378674292847251119", "max_rank": 256, "min_rank": 256, "trials": 2048}, {"distinct_masks": 2048, "erased": 20, "full_rank": 1933, "iid_uniform_row_reference": "0.9387905059323202520304549690651819644795104462122610891", "max_rank": 256, "min_rank": 255, "trials": 2048}, {"distinct_masks": 2048, "erased": 21, "full_rank": 1540, "iid_uniform_row_reference": "0.7701015868976064567437325918112820802370984129084954246", "max_rank": 256, "min_rank": 254, "trials": 2048}, {"distinct_masks": 2048, "erased": 22, "full_rank": 605, "iid_uniform_row_reference": "0.2887880950866024212788997219292307800889119048406857842", "max_rank": 256, "min_rank": 253, "trials": 2048}, {"distinct_masks": 2048, "erased": 23, "full_rank": 0, "iid_uniform_row_reference": "0", "max_rank": 254, "min_rank": 252, "trials": 2048}]}
```
