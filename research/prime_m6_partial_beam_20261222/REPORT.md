# Partial-sum beam for six-point decomposition: corrected component result

**Decision, 2026-12-22.** A target-coordinate residual-nearest-base beam was implemented and tested as a classical single-target six-summand relation mechanism on four ordinary prime-field toys. After correcting an unfair exact-completion control, width one showed no consistent yield advantage over SHA pruning; width N has a formal `Omega(r^(1/2))` cold N-row operation floor at `N=Theta(r^(1/6))`. No general `O(r^(1/3+o(1)))` ECDLP algorithm or end-to-end gain was established. The full search goal remains open. [pcc:unverified]

![Corrected search architecture](architecture.svg)

## Construction and evidence

For `S=Q+[u]G`, with coordinate-only out-of-base Q and public uniform u, a state is a canonical subset mask M and full residual `R=S-sum_{i in M}B_i`. Rank unique children by the centered x-distance to an unused base point (score) or a SHA digest (control) for three layers. Both arms then expand every retained three-set by every unused fourth point and query the **same complete full-point pair multimap** `T[B_i+B_j]` for disjoint two-point completion. Every accepted six-set is re-summed and checked against S. The pair table is charged to each cold arm. [pcc:unverified]

The [initial run](reports/run-20261222T1036Z/REPORT.md) used fifth-layer nearest-x ranking, which revealed an exact one-point finish to score but not SHA control; its apparent gain was invalidated after outcomes. The [correction protocol](CORRECTION_PROTOCOL.md) and [fresh v2 seed manifest](seed_manifest_v2.json) were frozen and pushed before the [corrected run](reports/run-20261222T1044Z/REPORT.md). The [Rust evaluator](../../suite/examples/prime_m6_partial_beam.rs), [independent Euclidean-inversion replay](audit.rs), and [Lean count bound](PairExpansion.lean) are included. No target scalar enters the evaluator; the audit regenerated all Q, u and B and matched every arm outcome on 16,384 natural sources. [pcc:unverified]

![Corrected full-point hits per 4,096 sources](reports/run-20261222T1044Z/hits.svg)

| r (N) | Width 1 hits S/C | Width N hits S/C | Width 1 cold MSA, millions S/C |
| ---: | ---: | ---: | ---: |
| 4,073 (11) | 40 / 55 | 299 / 324 | 1.42 / 1.04 |
| 65,831 (17) | 26 / 24 | 288 / 318 | 8.63 / 9.35 |
| 131,009 (19) | 15 / 18 | 277 / 278 | 20.07 / 16.73 |
| 524,497 (24) | 11 / 13 | 205 / 220 | 47.16 / 39.90 |

The table is measured hits and derived optimistic field operation totals from [corrected_summary.csv](corrected_summary.csv), `N*(source+walk)/hits + setup + targets`, one useful independent row assumed per hit. All 4,096 source trials per rung, including failures, exact pair overlap tests, M/S/A/I, SHA ranking, integer comparisons and setup are retained in the [corrected benchmark record](../../benchmarks/records/20261222T1043Z-prime-m6-partial-beam-corrected.json) and [raw gzip shards](corrected_rows_c0_b0.csv.gz). The full raw CSV SHA-256 is `2de89b7e805c6d6d7bb2e0b286c4c8aaf7e0a23b9f31aa8740aa51e2872b655b`. The 64.775 s shared-host wall time and 3.31 MB process peak RSS describe this toy component run, not a cold attack. [pcc:unverified]

## Formal cost and decision boundary

With width N, all N singleton masks survive depth one and all `C(N,2)` unique pair masks are visited at depth two for every source. At most one first-layer residual is infinity and at most one second child per singleton can be its inverse, so at most `2N` second-layer updates avoid ordinary field arithmetic. For `N>=10`, N source trials therefore require `Omega(N^3)` Fp work even if every trial yields an independent row. Since `N=Theta(r^(1/6))`, this alone is `Omega(r^(1/2))`; pair setup/storage, linear algebra, descent and verification only add cost. [PairExpansion.lean](PairExpansion.lean) proves the cardinal inequalities with Lean 4.35.0; the premise about which masks the implementation visits is verified by source inspection and replay, not by Lean. [pcc:unverified]

Width one pays `Theta(N^2)` pair setup and memory plus `Theta(N)` group updates per source, so an `O(r^(1/3+o(1)))` complete collector would still require natural `p_rel=Omega(1)`, independent verified rows, affordable sparse linear algebra, target descent and final verification. On these toys the score yield fell from `40/4096` to `11/4096` and did not consistently beat the stronger control. Under an **unproved uniform-residual model**, pair-table density gives `p_rel=O(N^3/r)` and a conditional `Omega(r/N)=Omega(r^(5/6))` cold N-row term. This is a heuristic failure term for the tested architecture, not a universal lower bound. Details and the invalid first-run entry are in [NEGATIVE_RESULTS.md](NEGATIVE_RESULTS.md). [pcc:unverified]

The panel reuses toy curve families and has one curve instance per rung. No family-disjoint final holdout, rank certificate, target descent, held-out natural logarithm, matched Fp-counted automorphism-aware rho, or strongest direct resultant/quotient-Horner and IC end-to-end baseline is present. Accordingly, no attack-performance, equivalence or asymptotic inference is made. Factors and primality were checked in FactorDB before and after the experiment: each p and r is status `P`, fid equal to the integer (`4099,4073,65519,65831,131071,131009,524287,524497`), last fetched `2026-12-22T10:50:55Z`; the independent audit recounted each curve order and nonsingularity. [pcc:unverified]

The quantitative [run graph](reports/run-20261222T1044Z/hits.svg) and architecture diagram are generated from [render_figures.py](render_figures.py); [report.pdf](report.pdf) includes them. Checked canonical `docs/index-calculus-scoreboard.html`, `docs/ic/progress-timeline.json`, `experiments/ic-candidate-catalog/curves.yaml` and study-local figures: this scoped negative changes no existing verified graph data or curve route. The referenced research-visuals lessons utility `tools/lessons.py` is absent from `upstream/main`, so no lessons record was written. [pcc:unverified]
