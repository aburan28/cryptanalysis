# Target-coordinate local replacement walks for six-summand relations

**Decision:** scoped negative for a fixed-start radius-three local walk. It cannot instantiate the missing `N^(1+o(1))` six-summand decomposition oracle of [workspace PR #354](https://github.com/isogeny-labs/workspace/pull/354): its exact reachable support forces `Omega(r^(2/3))` cold work for N useful rows at `N=Theta(r^(1/6))`, even with one Fp operation per trial and all other work free. The measured score has no consistent natural hit advantage over a matched SHA move control. This is a toy-only component result, not a recovered ECDLP logarithm, a statistical equivalence conclusion, or a general ECDLP lower bound. [pcc:unverified]

![Paired full-point hits across four toy rungs](hits.svg)

## Mechanism and exact boundary

The [frozen protocol](PROTOCOL.md) committed at `53b693478d` and [pre-outcome distinct-Q amendment](AMENDMENT.md) at `b77218d094` specify four ordinary prime-field full-group toys, 32 distinct out-of-base coordinate-only Q per curve, 32 public blind sources `S=Q+[u]G` per Q, and exactly three one-point replacements from the fixed first six factor-base points. The candidate enumerates each legal replacement, checks a full-point match, then moves to the tuple whose sum x-coordinate has the smallest centered cyclic distance to x(S). The control enumerates the same neighborhood and chooses a move by SHA-256. Both arms share every Q, u, factor base and initial tuple. No target scalar enters either arm. The public [seed manifest](seed_manifest.json) has SHA-256 `70a0e7d4c0ef5a40621ac864c2f0dc2935c7c33dcd369a614851267013847fe5`. [pcc:unverified]

Every tuple reachable within three swaps differs from the fixed start in at most three positions. Therefore its total number of possible full-point sums is bounded by

`D_N = sum_{k=0}^3 C(6,k) C(N-6,k) = O(N^3)`.

For a uniformly blinded source, `p_rel <= D_N/r` regardless of the score's adaptivity. With `N=Theta(r^(1/6))`, one row per successful source and even a single Fp operation per attempted source require `Omega(Nr/D_N)=Omega(r^(2/3))` total cold work. Actual base construction, source multiplication, full neighborhoods, failed paths, verification, sparse linear algebra and descent only add cost. This argument covers the specified fixed-start radius-three architecture. It leaves deeper walks, target-dependent starts and genuine implicit multirow extraction open. [pcc:unverified]

## Frozen natural-source observations

The [Rust harness](../../suite/examples/prime_m6_local_swap.rs) source SHA-256 is `fa0c348d177d4ad9831b9540b9ffc7be58671febfca175c0168e939972d258a9` at run commit `8c15147d04`. The [aggregate rows](results.jsonl), [independent audit](audit.jsonl) and four lossless per-curve raw shards ([0](rows_curve0.csv.gz), [1](rows_curve1.csv.gz), [2](rows_curve2.csv.gz), [3](rows_curve3.csv.gz)) retain all 4,096 paired sources. The reconstructed original CSV has SHA-256 `5cc25c3e481aa0f731c21989c82d51e5b94bb026f4722b0e87ca9e8d4de9f450`. Shards are stored below the repository's 64 KiB data-file limit; their concatenated decompression reproduces that digest. [pcc:unverified]

| r | N | Radius-three tuples / distinct full-point support | Score / control hits out of 1,024 | Score / control candidate evaluations | Score optimistic cold N-row M+S+A |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 11 | 381 / 374 | 21 / 19 | 91,016 / 91,064 | 1,572,526 |
| 65,831 | 17 | 4,192 / 4,118 | 3 / 4 | 202,388 / 202,300 | 53,712,031 |
| 131,009 | 19 | 6,969 / 6,771 | 2 / 3 | 239,363 / 239,168 | 112,342,381 |
| 524,497 | 24 | 18,724 / 18,163 | 0 / 0 | 331,776 / 331,776 | infinite empirical estimate |

The displayed cold estimate equals one base setup plus `N*(source M+S+A + arm-walk M+S+A)/observed_hits`; it grants one independent useful row per hit and free sparse LA, target descent and final verification. At zero hits, the empirical quotient is censored, not mathematical failure. The preregistered one-sided 95% Wilson upper probability for 0/1,024 is `z²/(1024+z²)` with `z=1.64485`, about `0.00263`; it does not establish equivalence. The paired differences are `+2,-1,-1,0` by curve, with no superiority test or pooled confidence interval. [pcc:unverified]

The complete field ledger in `results.jsonl` records M+S+A for setup `642,1863,1860,2764`; source construction `397882,885328,1016690,1259180`; score walks `2602988,8592937,10808628,16091136`; and control walks `2513785,8387094,10560862,15759360`. Inversion counts are separate views because exponentiation M/S are already included. It also records Legendre/sqrt work, rejected target and blind draws, hash calls, and candidate counts; target generation is a diagnostic input cost and is not credited as a solver operation. The candidate stores O(N) factor-base/negated points and constant walk state; no empirical asymptotic memory claim follows from the measured process peak 2,228,224 bytes. The [hardware manifest](HARDWARE.json) and [native run log](run.log) record a shared Mac16,7, 14 logical CPUs, Rust 1.93.1, one process/thread, 0.63 s wall and 0.53 s user. [pcc:unverified]

## Independent replay, exceptions, and limits

The separate [Rust audit](audit.rs), SHA-256 `4465198daec9df8c635232d3ee8ec5f2893e5c7aa546ba129fdec4e1abd681e8`, uses Euclidean inversion rather than candidate Fermat exponentiation. It independently recounted all four group orders and ordinarity traces, regenerated every Q, blind and source point, replayed both paths and all 4,096 outcome rows, verified each positive six-point sum, and enumerated the exact radius-three support. Candidate score A/A replay was bitwise equal on every source. Unit controls cover SHA, planted initial sum, infinity, inverse, doubling and auxiliary 2-torsion. The walk enumerates six-distinct indices only, and the audit checks its emitted masks; the natural base has distinct x. A wrong sign cannot pass the full-point equality check. Leading-degree, projective-root, fixed-orbit, multimap and wrong-map branches have no polynomial or map in this mechanism. [pcc:unverified]

FactorDB API status `P` was fetched 2026-12-22T10:05:07Z and rechecked 2026-12-22T10:23:55Z for field fids `4099,65519,131071,524287` and order fids `4073,65831,131009,524497`; the audit's independent point counts agree with each order. These are tiny reused public curves, not growing-size family-disjoint holdouts. No factor-base logarithms, matrix rank certificate, target descent, held-out cold log recovery, strongest direct/IC run or matched automorphism-aware Fp-counted rho run was attempted. Therefore there is no end-to-end cost or security comparison. The strongest direct explicit 3+3 table and best existing IC remain required controls for any later attack claim. [pcc:unverified]

## Reproduction and run receipt

From this checkout, compile `rustc --edition=2021 -O -o /tmp/prime_m6_local_swap suite/examples/prime_m6_local_swap.rs`, then run it under the [closed benchmark record](../../benchmarks/records/20261222T1012Z-prime-m6-local-swap-gate.json). Rebuild the original CSV from the four `rows_curve*.csv.gz` shards in curve order, keeping the header only from shard zero, and verify its SHA-256 above. Compile `rustc --edition=2021 -O -o /tmp/prime_m6_local_swap_audit research/prime_m6_local_swap_20261222/audit.rs` and replay the rebuilt CSV. Both sources passed standalone Clippy `-D warnings`; candidate unit controls passed 3/3 and audit 1/1. The source-linked [run report](reports/run-20261222T1013Z/RUN.md), [PDF](REPORT.pdf), raw run log and [negative-results ledger](NEGATIVE_RESULTS.md) complete this cycle. A full local `benchrec gate` still reports 3,183 inherited missing-artifact errors from the sparse checkout, none belonging to this record. The full `cargo build --release --bin ca-icx` cannot load sparse-omitted vendor dependencies; standalone Rust compilation and Clippy are the checks actually run. [pcc:unverified]
