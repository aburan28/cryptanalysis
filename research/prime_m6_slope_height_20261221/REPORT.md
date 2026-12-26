# Modular chord-slope height screen — 2026-12-21 UTC

**Decision: scoped negative for the explicit height-sieved pair plus three-sum matcher.** Low rational-height representatives of modular chord slopes yielded only zero, one or two full-point factor-base pairs on the frozen toy panel. At the largest curve, increasing H from 32 to 100 raised cold setup from 753,949 to 6,910,598 underlying Fp M/S/A, but retained the same one pair and the same exact support of 715/999,377. Independently of these toy constants, this matcher needs `Ω(N^3+r/N^2)` group work for N factor-base columns and uniform sources; it is `Ω(r^(2/3))` at `N≈r^(1/6)` and optimizes only to `Ω(r^(3/5))`. It cannot replace the `N^(1+o(1))` six-summand oracle in [workspace PR #354](https://github.com/isogeny-labs/workspace/pull/354). This is not a lower bound for other algebraic relation finders. [pcc:unverified]

## Construction and frozen law

The [protocol](PROTOCOL.md) and [seed manifest](SEEDS.json) were committed at `2260f06f53` before code or outcomes (seed SHA-256 `df7b2499ca8b0b92afe3b6c926417c37734cdc56fdb255d9510b61a0998d0523`). For each height H, slopes are distinct residues of reduced rational `a/b` with `|a|≤H`, `1≤b≤H`; every line through a low-x factor-base point is intersected with E by a residual quadratic. Its Legendre test, square root, rejected branch, tangent case and exact full-point base match are charged. A selected unordered pair plus one base point is then matched against a reusable full-point three-sum table for each uniform source `R=aG+bQ`. Four high-x coordinate-only out-of-base Q points and 32 deterministic public source pairs per Q give 128 sources per curve, paired across H arms. No Q scalar enters the matcher. [pcc:unverified]

The public panel `(p,A,B,r,N,H_small,H_large)` was `(2579,983,1748,2621,4,8,14)`, `(33647,24268,14204,33547,6,14,33)`, `(63211,54713,13500,63647,7,16,40)`, `(1000003,484738,561450,999377,10,32,100)`. FactorDB status `P` and fid equal to each of the eight p/r integers were checked before the run and again before reporting on 2026-12-21 UTC. Rust independently enumerated each `#E(Fp)=r`, so the curves are ordinary, and verified every selected pair by direct chord slope plus exact six-multiset support by a second enumeration. Vertical, inverse, tangent and 2-torsion controls passed; there was one discriminant-zero line at `(r,H)=(63647,40)`. This does not exhaust exceptional branches of arbitrary higher-degree summation-polynomial solvers. [pcc:unverified]

## Measured component data

The [Rust evaluator](../../suite/src/cryptanalysis/prime_m6_slope_height.rs) produced [raw CSV](raw.csv) and [stderr](raw.stderr) under closed benchrec receipt `20261221T2257Z-prime-m6-slope-height` at source commit `8761490dab`. The [hardware manifest](HARDWARE.json) records an Apple M4 Pro, macOS 27.2, rustc 1.93.1, one process thread and unstated isolation. Fp is counted M+S+A; each inversion's exponentiation is expanded exactly once and I, Legendre, sqrt and group-add events are separately recorded. Setup below includes basis construction, all slope and root candidates, and the triple table. Test Fp is the per-source mean of source construction, probes and successful-witness verification. Exact support enumeration and direct-pair replay are validation, excluded from candidate cost. Peak whole-process RSS, including validation, was 3,145,728 bytes. [pcc:unverified]

| r | H | slopes | selected pairs | exact support/r | hits/128 | setup Fp | test Fp mean | optimistic cold Fp for N+1 rows |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2,621 | 8 | 87 | 1 | 35/2,621 | 3 | 15,736 | 823.27 | 323,990 |
| 2,621 | 14 | 255 | 2 | 60/2,621 | 4 | 42,324 | 917.41 | 242,701 |
| 33,547 | 14 | 255 | 0 | 0 | 0 | 81,383 | 1,329.31 | censored |
| 33,547 | 33 | 1,375 | 0 | 0 | 0 | 416,957 | 1,329.31 | censored |
| 63,647 | 16 | 319 | 0 | 0 | 0 | 131,549 | 1,565.47 | censored |
| 63,647 | 40 | 1,959 | 1 | 210/63,647 | 0 | 766,054 | 1,810.47 | 5,155,803 |
| 999,377 | 32 | 1,295 | 1 | 715/999,377 | 0 | 753,949 | 2,384.41 | 37,414,268 |
| 999,377 | 100 | 12,175 | 1 | 715/999,377 | 0 | 6,910,598 | 2,384.41 | 43,570,917 |

The cold projection is `setup Fp+(N+1)*(test Fp mean)/(exact support/r)`, rounded to the nearest whole Fp operation. It is an optimistic lower bound for collection because it assumes every hit is an independent usable row, and omits sparse LA and final target verification. Zero exact support on this finite selected basis is recorded as censored for extrapolation, not a mathematical failure on every curve. The 128-source hit counts are descriptive, not a confidence interval or exponent estimate. The source SHA-256 is in each raw row; raw CSV SHA-256 is `5e860c7c07c69cb902c2f8a2f7c2c39c313d13f2167289034664785e1ab5a7ad`. [pcc:unverified]

## Asymptotic failure term

Let M be the number of height-selected unordered pairs and `T3=Θ(N^3)` the explicit three-sum table size. Its construction already costs `Ω(N^3)` time and memory. Each of the `M*N` candidate pair-plus-point probes for a uniform source can cover at most `T3` full group elements. Hence `p_rel≤min(1,M*N*T3/r)=O(min(1,M*N^4/r))`. Whether hits are sparse or dense, the expected charged probe work per successful source is `Ω(r/T3)=Ω(r/N^3)` for this sequential full-point lookup: sparse panels pay for full misses, and dense panels need that many probes by the union bound. At least `N+1` independent source equations are necessary, so collection is `Ω(r/N^2)`; dependencies only increase it. Thus the optimistic cold bound is `Ω(N^3+r/N^2)`, minimized at `N≈r^(1/5)` with exponent `3/5`; the requested `N≈r^(1/6)` gives `2/3`. Slope enumeration costs at least the number of `H²` rational candidates and `N*|S_H|` line-root tests, adding to this floor. No root or memory term is hidden. [pcc:unverified]

The strongest direct 3+3/quotient-Horner IC and same-target automorphism-aware rho remain the end-to-end controls. The candidate failed its predeclared sub-square-root component gate, so no solver plumbing, held-out logarithm recovery, or rho performance claim is made. The general ordinary prime-field cube-root objective remains open. [pcc:unverified]

## Visual and check record

The [mechanism diagram](reports/run-20261221T2257Z/mechanism.svg), [quantitative support plot](reports/run-20261221T2257Z/support.svg) and [PDF](reports/run-20261221T2257Z/report.pdf) use the raw rows. Three Rust tests pass, including curve-order enumeration; all eight runtime direct-pair and six-sum replay assertions passed. The 2026-12-21 search found no affected six-summand entry in `docs/index-calculus-scoreboard.html`, `docs/ic/progress-timeline.json`, `docs/performance-gains/` or `figures/`, so no canonical graph was changed. The small raw files are committed for CI artifact upload because this host has no AWS credentials. Full historical benchrec gate remains red on missing base artifacts; this run's receipt is closed. [pcc:unverified]
