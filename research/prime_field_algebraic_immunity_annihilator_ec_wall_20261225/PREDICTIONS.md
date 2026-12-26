# Pre-Registered Predictions (`PRIME-ALGEBRAIC-IMMUNITY-ANNIHILATOR-COURTOIS-MEIER-EC-WALL-20261225`)

Registered in Commit 1 prior to any Rust or Lean implementation or measurement. Every numerical claim, count, slope, ratio, or timing bound is tagged `[pcc:unverified]`.

## Panel 1 — Positive Control A: High-Degree Low-`AI` Boolean Functions (`n in {8, 10, 12}`)

- **P1.1 (100% Minimal-Degree Annihilator Recovery):** Across all `24` high-degree low-`AI` Boolean functions (`12` monomial-product `AI = 1` functions with exact ANF degree `n - 1`, and `12` planted `AI = 2` functions with ANF degree `>= n - 2`), the exact zero-dep `GF(2)` bit-packed annihilator solver recovers an exact minimal-degree annihilator on `24/24` (`100.0%`) functions, with `f * g == 0` verified on `100%` of all `2^n` inputs `[pcc:unverified]`.
- **P1.2 (Flat `AI` Scaling vs `n`):** Recovered `AI_found` equals `1` on all `12/12` monomial-product instances and `2` on all `12/12` planted `AI = 2` instances (`AI_found << n / 2`), yielding an exact OLS slope of `0.0000` vs `n` for each fixed planted degree `[pcc:unverified]`.

## Panel 2 — Positive Control B: Exact `F_2`-Linear & Quadratic `F_p` Map Low-`AI` Collapse (`8..12b`)

- **P2.1 (Linear Parity `AI = 1` Collapse):** Across all `24` primes (`8..12b`), exact `F_2`-linear parity predicates `f(x) = <a, x> mod 2` yield exact `AI = 1` on `24/24` (`100.0%`) primes with `100%` input verification in `O(n^3)` time `[pcc:unverified]`.
- **P2.2 (Planted Quadratic `AI = 2` Collapse):** Across all `24` primes (`8..12b`), planted full-rank degree-`2` Boolean predicates yield `dim ker_{d=1} == 0` and exact `AI = 2` on `24/24` (`100.0%`) primes with `100%` input verification `[pcc:unverified]`.

## Panel 3A — Exact Exhaustive Algebraic Immunity Saturation on Cold Prime-Order `E(F_p)` (`16` curves, `p in [101, 509]`)

- **P3A.1 (Zero Sub-Optimal Annihilators Across `16/16` Cold Curves):** Across all `16` cold prime-order `E(F_p)` curves (`n in {7, 8, 9}`, `p in [101, 509]`), BOTH the cold inverse predicate `f_inv(x(Q), y(Q)&1) = LSB(k)` and the cold forward predicate `f_fwd(k) = LSB(x([k]G))` have `dim ker == 0` for BOTH `f` and `1 + f` at EVERY degree `d < floor(n/2)` (`d in {1, 2}` on `7b`; `d in {1, 2, 3}` on `8..9b`), achieving optimal algebraic immunity `AI >= floor(n/2)` on `16/16` (`100.0%`) curves (`0/16` low-`AI` curves) `[pcc:unverified]`.

## Panel 3B — Cold `E(F_p)` `12..18b` Subsampled Degree-`1, 2` Annihilator & Algebraic-Linearization Generalization Wall (`28` curves, `28,000` cold targets)

- **P3B.1 (Zero Degree-`1, 2` Annihilators Across `28/28` Curves):** Across all `28` cold prime-order `E(F_p)` curves (`12..18b`, `1,000` cold targets per curve, `28,000` total), exact `GF(2)` annihilator search at `d in {1, 2}` on `(x(Q), y(Q)&1)` yields `dim ker == 0` for BOTH `f` and `1 + f` on BOTH `LSB(k)` and `MSB(k)` across `28/28` (`100.0%`) curves `[pcc:unverified]`.
- **P3B.2 (Zero Held-Out Linearization Leakage):** Held-out degree-`<= 2` algebraic-linearization ridge predictors (`700` train / `300` test per curve) achieve `0/28` leaking curves, `mean AUC` in `[0.48, 0.52]`, `mean MI_bc` `< 0.005` bits, `max |Z| < 3.5`, and `0/28` cold ECDLP solves `[pcc:unverified]`.

## Panel 4 — E2E Head-to-Head Benchmarks (`28` curves `12..18b`, `112` cold targets)

- **P4.1 (Pollard `rho` vs Courtois–Meier Algebraic Attack Scaling Wall):** Live `W = 16` negation Pollard `rho` achieves `112/112` (`100.0%`) exact verified cold solves (`[k_rec]G == Q`) with empirical OLS log-log slope in `[0.44, 0.56]` and `O(1)` RAM, while Courtois–Meier algebraic attack at optimal `AI = floor(n/2)` scales with monomial count `C(n, floor(n/2))` OLS slope in `[0.90, 1.00]`, sparse linear algebra OLS slope `>= 1.80`, and dense linear algebra OLS slope `>= 2.70`, losing to Pollard `rho` on `28/28` (`100.0%`) cold curves by orders of magnitude at `18b` `[pcc:unverified]`.

## Panel 5 — Pure Core Lean 4 Formalization

- **P5.1 (Zero-Dep `>= 150`-Theorem Certification):** `lean/AlgebraicImmunityAnnihilatorEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, including the exact central-binomial lower bounds `4^k <= (2k+1) * C(2k, k)` and `4^(2k) <= (4k+1) * C(2k, k)^2`, Courtois–Meier pigeonhole existence, and `secp256k1` certification `C(256, 128) > 2^251` and `C(256, 128)^2 > 2^502` (`+374` bits worse than `2^128` Pollard `rho`) `[pcc:unverified]`.

## Falsification Criteria

The algebraic-immunity wall hypothesis is **falsified** if ANY of the following occurs on verified cold prime-order `E(F_p)` instances `[pcc:unverified]`:
1. Either Panel 1 (`24/24`) or Panel 2 (`24/24 + 24/24`) positive control fails to recover exact planted low-`AI` annihilators.
2. Any cold curve in Panel 3A (`16` curves) exhibits a nonzero annihilator of `f_inv` or `f_fwd` (or their complements) at degree `d < floor(n/2)` when rows exceed columns (`|S| > C_{<=d}`), OR any cold curve in Panel 3B (`28` curves) exhibits a nonzero `d in {1, 2}` annihilator.
3. Held-out degree-`<= 2` algebraic linearization in Panel 3B exceeds `|Z| >= 3.5` consistently across curves or achieves nontrivial cold solves.
4. Any `W = 16` Pollard `rho` solve fails `[k_rec]G == Q` verification in Panel 4.
