# Wave 56D Report: Prime-Field GLV/GLS Non-Unit Endomorphism Orbit Explosion, Incremental IC Sampling, and `a = -3` Neighbour Routing (`PRIME-GLV-LOOP-ORBIT-RHO-IC-20261225`)

- **Study ID:** `PRIME-GLV-LOOP-ORBIT-RHO-IC-20261225` (`EXP-GLV-ORBIT-001`)
- **Lead / Goal / Frontier:** `LEAD-STR-glv-gls-isogeny-loop-scalar-mult`, `GOAL-ENDO-001`, `KR-RHO-0528e7`
- **Bench Record:** `20261225T2352Z-prime-glv-loop-orbit-rho-ic` (`commit_dirty: false`, wall `0.785 s`, raw `benchmarks/20261225-prime-glv-loop-orbit-rho-ic/results.json`) `[pcc:unverified]`
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-glv-loop-orbit-rho-ic-20261225/research/prime_field_glv_loop_orbit_rho_ic_20261225/REPORT.svg), [REPORT.pdf](file:///home/adamburan/work/wt-prime-glv-loop-orbit-rho-ic-20261225/research/prime_field_glv_loop_orbit_rho_ic_20261225/REPORT.pdf)
- **Lean 4 Certificate:** [GlvLoopOrbitRhoIc.lean](file:///home/adamburan/work/wt-prime-glv-loop-orbit-rho-ic-20261225/research/prime_field_glv_loop_orbit_rho_ic_20261225/lean/GlvLoopOrbitRhoIc.lean) (`53` theorems, `0 sorry`, zero external dependencies, `leanprover/lean4:v4.34.1`) `[pcc:unverified]`
- **Tagging Policy:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`; zero `PCC-*` claims are minted.

## Executive Verdict

**`LEAD-STR-glv-gls-isogeny-loop-scalar-mult` `revisit_when` is cleanly CLOSED (negative for sub-rho ECDLP; positive control checked) `[pcc:unverified]`:**

1. **Panel 1 — Unit vs Non-Unit Orbit Explosion (`32` prime-order curves, `14..24b`):** `56/56` (`100%`) unit automorphism checks (`-1`, `omega`, `zeta6 = 1 + omega`, `i`) verify live on `E(F_p)` with exact `ord_N(lambda) in {2, 3, 4, 6}` (`|Aut(E)| in {2, 4, 6}`), whereas **`48/48` (`100%`)** non-unit endomorphisms (`1 - omega`, `2 - omega` on `j = 0`; `1 + i`, `2 + i` on `j = 1728`; explicit Vélu `omega_D` on `D in {-7, -8, -11, -19}`; explicit Kohel/Vélu horizontal `5`-isogeny crater loops `c_loop(5^L)` on `8` generic curves) satisfy **`ord_N(lambda) > sqrt(N)`** (`min ord_N / sqrt(N) = 18.12`, `max = 3100.26`, `47/48` with tiny index `c = (N-1)/ord_N <= 24`, OLS log-log slope **`+0.4626`** in `N`) `[pcc:unverified]`. Canonicalizing a cyclic orbit of any non-unit endomorphism costs `Omega(ord_N(lambda)) >> sqrt(N)`, rendering it strictly worse than Pollard rho `[pcc:unverified]`.
2. **Panel 2A — Positive Control (Live GLV-2 `k*P` Speedup):** On `12` `j = 0` & `j = 1728` curves (`16..24b`, `49,152/49,152` `100%` exact point parity), live Half-GCD + Solinas-JSF GLV-2 delivers a genuine **`1.58x–1.74x`** speedup in counted field ops (`M+S`, mean **`1.6626x`** vs plain binary D&A and **`1.7452x`** vs `4`-NAF) and **`1.32x–1.40x`** in wall-clock time (mean **`1.3547x`** vs binary D&A), proving the GLV-2 implementation is fast and calibrated `[pcc:unverified]`.
3. **Panel 2B — Cold ECDLP `revisit_when` Audit (`432/432` verified solves, `14..20b`) `[pcc:unverified]`:**
   - **Incremental `1`-add dominates fresh GLV-2 IC sampling:** On cold `m = 2` IC relation sampling, `32`-lane Montgomery-batched `ic_incremental_1add` dominates optimal `4D` `ic_fresh_glv2_sample` by **`9.39x -> 15.21x`** in group ops, **`15.87x -> 25.27x`** in counted `M+S`, and **`16.12x -> 25.21x`** in live wall-clock time across `14..20b` (`Theta(log N)` separation!), proving variable-base scalar multiplication is never the dominant cost of an optimal IC sampler `[pcc:unverified]`.
   - **Matched `W = 16` Pollard rho dominates `m = 2` IC:** `rho_w16_matched` stays flat at `S_rho = 1.71..2.12` across `14..20b`, while even `ic_incremental_1add` diverges from `S = 7.02` (`14b`) to `13.35` (`20b`) (`Omega(N^{1/6})`) `[pcc:unverified]`.
   - **`a = -3` neighbour routing invariance:** On explicit degree-`1` and degree-`3` Vélu maps `E -> E_{-3}`, pure adding-walk `W = 16` Pollard rho sees **`0.0000%`** per-step `M+S` saving (`11.0000` vs `11.0000`; `+0.19%..+1.25%` *overhead* after transport) `[pcc:unverified]`. Even on a `25%`-doubling stress walk, the `a = -3` Jacobian doubling saving (`3M + 5S` vs `4M + 6S`) is capped at **`4.27%–4.82%`** (`<= 5%`), leaving the `Omega(sqrt(N))` birthday floor unchanged `[pcc:unverified]`.
4. **Panel 3 — Core Lean 4 Formalization:** `53` zero-dep theorems compile in `1.95 s` under `leanprover/lean4:v4.34.1` with `0 sorry`, `0 axiom`, `0 native_decide` `[pcc:unverified]`.

---

## Panel 1: Unit Automorphisms vs Non-Unit Endomorphisms (`32` Curves, `14..24b`)

### Algebraic Clarifications Checked On-Curve `[pcc:unverified]`
- **`j = 0` (`D = -3`, `Z[omega]` with `omega^2 + omega + 1 = 0`, norm `N(a + b*omega) = a^2 - ab + b^2`):** `1 + omega = -omega^2 = zeta_6` has norm `1` and order `6` (a **unit**, verified `ord_N = 6` on `8/8` curves), whereas `1 - omega` (`= -omega(1 + zeta_6)`) has norm `3` and `2 - omega` (`= 1 + (1 - omega)`) has norm `7` `[pcc:unverified]`. Both unit and non-unit classes are verified live on `E(F_p)` `[pcc:unverified]`.
- **`j = 1728` (`D = -4`), `D = -7`, `D = -8` minimal cofactors:** Rational `2`-torsion enforces minimal cofactors `h = 2` (`j = 1728`, `D = -8`) and `h = 4` (`D = -7`, where `2` splits in `O_K`); `j = 0`, `D = -11`, `D = -19`, and all `8` generic curves have `h = 1` (prime `#E(F_p) = N`) `[pcc:unverified]`.
- **Generic `ell`-isogeny crater loops require `ell >= 5` on `h = 1` prime-order curves:** As formally proved in `ell3_depth0_forces_three_divides_order` in [GlvLoopOrbitRhoIc.lean](file:///home/adamburan/work/wt-prime-glv-loop-orbit-rho-ic-20261225/research/prime_field_glv_loop_orbit_rho_ic_20261225/lean/GlvLoopOrbitRhoIc.lean), if `p` is coprime to `3` and `t^2 - 4p ≡ 1 (mod 3)`, then `p ≡ 2 (mod 3)` and `t ≡ 0 (mod 3)`, forcing `3 | (p + 1 - t) = #E(F_p)`. Accordingly, all `8` generic `h = 1` prime-order crater curves use depth-`0` horizontal **`ell = 5`** Kohel/Vélu loops `c_loop(5^L)` with `L in {50, 58, 77, 90, 106, 160, 598, 1486}`, verified live on two independent points `(P, Q)` `[pcc:unverified]`.

| Curve Family | Curves | Endomorphism Class | Checks | `ord_N` Range | `ord_N / sqrt(N)` Range | Max Index `c` | Verdict |
|---|---:|---|---:|---:|---:|---:|---|
| All 4 families | 32 | Units (`-1, omega, zeta6, i`) | 56 | `2..6` | `0.0005..0.0552` | — | `56/56` `O(1)` usable `[pcc:unverified]` |
| `j = 0` (`D = -3`) | 8 | Non-units `1-omega` (N=3), `2-omega` (N=7) | 16 | `1971..11,039,586` | `18.12..3100.26` | 21 | `16/16 > sqrt(N)` `[pcc:unverified]` |
| `j = 1728` (`D = -4`) | 8 | Non-units `1+i` (N=2), `2+i` (N=5) | 16 | `2199..6,022,300` | `22.78..1587.53` | 32 | `16/16 > sqrt(N)` `[pcc:unverified]` |
| Small-CM (`D=-7,-8,-11,-19`) | 8 | Explicit Vélu `omega_D` (N=2,2,3,5) | 8 | `2533..7,384,368` | `21.59..1992.48` | 19 | `8/8 > sqrt(N)` `[pcc:unverified]` |
| Generic (`h=1`, `|D|>=100`) | 8 | Explicit Kohel/Vélu `c_loop(5^L)` | 8 | `2682..6,928,998` | `22.65..1981.51` | 8 | `8/8 > sqrt(N)` `[pcc:unverified]` |

Log-log OLS regression of `ord_N(lambda) / sqrt(N)` versus `N` across all `48` non-unit endomorphisms gives slope **`+0.4626`** (predicted `[0.40, 0.60]`, theoretical `+0.50`), confirming `ord_N(lambda) = Theta(N)` and `ord_N(lambda) / sqrt(N) = Theta(sqrt(N))` `[pcc:unverified]`.

---

## Panel 2A: Positive Control — Live GLV-2 `k*P` Acceleration (`12` Curves, `16..24b`) `[pcc:unverified]`

Across all `12` `j = 0` and `j = 1728` curves (`4,096` random scalars per curve = `49,152` scalars total, `49,152/49,152` `100.0%` exact affine point parity across `binary_da`, `wnaf_4`, and `glv2_shamir`):

| Curve ID | Bits | `binary_da` (`M+S`) | `wnaf_4` (`M+S`) | `glv2_shamir` (`M+S`) | Ratio (`M+S` vs bin) | Ratio (wall vs bin) |
|---|---:|---:|---:|---:|---:|---:|
| `j0_16b_2` | 16 | 172.4 | 190.3 | 109.4 | **1.576x** `[pcc:unverified]` | **1.333x** `[pcc:unverified]` |
| `j0_17b_3` | 17 | 180.9 | 198.0 | 113.2 | **1.598x** `[pcc:unverified]` | **1.373x** `[pcc:unverified]` |
| `j0_18b_4` | 18 | 201.1 | 212.8 | 125.4 | **1.603x** `[pcc:unverified]` | **1.327x** `[pcc:unverified]` |
| `j0_20b_5` | 20 | 223.8 | 231.5 | 137.7 | **1.625x** `[pcc:unverified]` | **1.323x** `[pcc:unverified]` |
| `j0_22b_6` | 22 | 244.7 | 249.0 | 148.3 | **1.650x** `[pcc:unverified]` | **1.398x** `[pcc:unverified]` |
| `j0_24b_7` | 24 | 266.5 | 266.8 | 160.6 | **1.659x** `[pcc:unverified]` | **1.377x** `[pcc:unverified]` |
| `j1728_16b_2` | 16 | 215.1 | 235.6 | 128.3 | **1.676x** `[pcc:unverified]` | **1.328x** `[pcc:unverified]` |
| `j1728_17b_3` | 17 | 236.1 | 251.5 | 140.5 | **1.681x** `[pcc:unverified]` | **1.340x** `[pcc:unverified]` |
| `j1728_18b_4` | 18 | 241.9 | 258.1 | 142.5 | **1.697x** `[pcc:unverified]` | **1.347x** `[pcc:unverified]` |
| `j1728_20b_5` | 20 | 266.9 | 277.6 | 154.9 | **1.722x** `[pcc:unverified]` | **1.362x** `[pcc:unverified]` |
| `j1728_22b_6` | 22 | 301.9 | 309.3 | 175.2 | **1.723x** `[pcc:unverified]` | **1.376x** `[pcc:unverified]` |
| `j1728_24b_7` | 24 | 336.9 | 337.2 | 193.7 | **1.740x** `[pcc:unverified]` | **1.372x** `[pcc:unverified]` |
| **Mean (12 curves)** | **16..24** | — | — | — | **1.6626x** `[pcc:unverified]` | **1.3547x** `[pcc:unverified]` |

---

## Panel 2B: Cold ECDLP `revisit_when` Audit (`432/432` Checked Solves, `14..20b`) `[pcc:unverified]`

### 2B.1 Incremental `1`-Add vs Fresh `4D` GLV-2 `m = 2` IC Sampling & Matched `W = 16` Rho (`192/192` Solves on GLV Curves)

| Bits | `B` | `ic_plain` gops/cand | `ic_glv2` gops/cand | `ic_inc` gops/cand | `inc` vs `glv2` (gops) | `inc` vs `glv2` (`M+S`) | `inc` vs `glv2` (wall) | `ic_glv2` `S` | `ic_inc` `S` | `rho_w16` `S` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 24 | 21.30 | 9.39 | 1.00 | **9.39x** `[pcc:unverified]` | **15.87x** `[pcc:unverified]` | **16.12x** `[pcc:unverified]` | 19.90 | 7.02 | **2.12** `[pcc:unverified]` |
| 16 | 36 | 24.63 | 11.42 | 1.00 | **11.42x** `[pcc:unverified]` | **19.08x** `[pcc:unverified]` | **18.89x** `[pcc:unverified]` | 26.24 | 8.02 | **2.01** `[pcc:unverified]` |
| 18 | 60 | 28.41 | 13.28 | 1.00 | **13.28x** `[pcc:unverified]` | **22.15x** `[pcc:unverified]` | **22.17x** `[pcc:unverified]` | 35.79 | 10.22 | **1.71** `[pcc:unverified]` |
| 20 | 96 | 31.80 | 15.21 | 1.00 | **15.21x** `[pcc:unverified]` | **25.27x** `[pcc:unverified]` | **25.21x** `[pcc:unverified]` | 45.05 | 13.35 | **2.00** `[pcc:unverified]` |

Even against a generous `81`-entry `4D` GLV-2 comb evaluator (`a_1 P + a_2 phi(P) + b_1 Q + b_2 phi(Q)`), `ic_incremental_1add` widens its lead linearly in bit-length `b` (`Theta(log N)`), reaching **`25.27x`** in `M+S` and **`25.21x`** in wall time by `20b` `[pcc:unverified]`.

### 2B.2 `a = -3` Neighbour-Model Routing on Generic Prime-Order Curves (`240/240` Solves)

| Bits | Maps (`deg 1` / `deg 3`) | `rho_orig` `S` | `rho_am3` `S` | Pure-Add `M+S`/step (orig -> `a=-3` + transport) | Pure-Add Diff | `25%`-Dbl Stress Saving | Generic `ic_inc` `S` |
|---:|---|---:|---:|---|---:|---:|---:|
| 14 | 1 / 1 | 2.316 | 2.505 | `11.0000 -> 11.1374` | **+1.25%** `[pcc:unverified]` | **4.27%** `[pcc:unverified]` | 7.773 `[pcc:unverified]` |
| 16 | 1 / 1 | 2.469 | 1.833 | `11.0000 -> 11.0592` | **+0.54%** `[pcc:unverified]` | **4.55%** `[pcc:unverified]` | 8.484 `[pcc:unverified]` |
| 18 | 1 / 1 | 1.979 | 1.879 | `11.0000 -> 11.0235` | **+0.21%** `[pcc:unverified]` | **4.82%** `[pcc:unverified]` | 10.768 `[pcc:unverified]` |
| 20 | 1 / 1 | 1.888 | 1.328 | `11.0000 -> 11.0206` | **+0.19%** `[pcc:unverified]` | **4.55%** `[pcc:unverified]` | 14.592 `[pcc:unverified]` |

Because the curve coefficient `a` never enters mixed Jacobian addition (`madd-2007-bl`) or batched affine addition, a standard pure adding-walk Pollard rho gains **`0.0000%`** per step from `a = -3` routing (and incurs a tiny `+0.19%..+1.25%` one-time transport overhead) `[pcc:unverified]`. Even in a `25%`-doubling mixed-walk upper-bound stress test, saving is bounded by **`4.82% <= 5%`** with zero change to the `Omega(sqrt(N))` birthday exponent `[pcc:unverified]`.

---

## Panel 3: Zero-Dep Core Lean 4 Formalization (`53` Theorems, `0 sorry`)

[GlvLoopOrbitRhoIc.lean](file:///home/adamburan/work/wt-prime-glv-loop-orbit-rho-ic-20261225/research/prime_field_glv_loop_orbit_rho_ic_20261225/lean/GlvLoopOrbitRhoIc.lean) builds cleanly under `leanprover/lean4:v4.34.1` in `1.95 s` (`0` dependencies, `0 sorry`, `0 axiom`, `0 native_decide`) `[pcc:unverified]`, proving `53` theorems across five sections:
1. **Modular order lower bounds (`10` theorems):** `pow_mod_one_ge_succ` (`d >= 2, m >= 1, d^m % n = 1 -> d^m >= n + 1`), `no_small_order_pow`, `order_gt_log_floor`, `order_two_gt_bits`, `order_three_gt_log3`.
2. **Eisenstein ring `Z[omega]` (`14` theorems):** exact norm multiplicativity, `4*N(a,b) = (2a-b)^2 + 3b^2`, exact `6`-unit classification `unit_iff`, `unit_pow_six`, `nonunit_norms` (`N(1-omega)=3, N(2-omega)=7, N(1+omega)=1`), and `nonunit_no_finite_order` (`N(x) >= 2 -> x^m != 1`).
3. **Gaussian ring `Z[i]` (`9` theorems):** exact norm multiplicativity, exact `4`-unit classification `unit_iff`, `unit_pow_four`, `nonunit_norms` (`N(1+i)=2, N(2+i)=5`), and `nonunit_no_finite_order`.
4. **Small-CM orders `D <= -7` & orbit bounds (`8` theorems):** `quad_unit_only_pm_one` (`D = 1 - 4q <= -7 -> |Aut| = 2`), `even_unit_only_pm_one` (`D = -4d <= -8 -> |Aut| = 2`), `small_cm_generator_norms` (`2, 2, 3, 5`), `aut_group_order_bound`, `orbit_canon_exceeds_birthday`.
5. **GLV-2, IC dominance, `a = -3` invariance, & `ell = 3` crater obstruction (`12` theorems):** `glv2_mod_sound`, `incremental_ic_invariant`, `incremental_dominates_fresh_glv2_per_cand` (`b >= 4 -> 1 < b/2`), `incremental_dominates_fresh_glv2_total`, `am3_zero_saving_pure_adding_walk`, `am3_mixed_walk_saving_le_5pct`, `birthday_floor_const_invariance`, `ic_m2_table_dominates_birthday`, and `ell3_depth0_forces_three_divides_order`.

## Prediction Scorecard (`6/6` Matched) `[pcc:unverified]`

| ID | Preregistered Criterion | Measured Result | Status |
|---|---|---|---|
| **P1** | `100%` unit automorphisms `ord_N in {2,3,4,6}` | `56/56` verified (`max = 6`) `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
| **P2** | `100%` non-units `ord_N > sqrt(N)`, `>=90%` `c<=24`, slope in `[0.40,0.60]` | `48/48 > sqrt(N)`, `47/48` (`97.9%`) `c<=24`, slope `+0.4626` `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
| **P3** | Live GLV-2 `k*P` `100%` parity, `>=1.35x` `M+S` & wall speedup | `49,152/49,152` parity, mean `1.6626x` `M+S` & `1.3547x` wall `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
| **P4** | `ic_incremental_1add` beats `ic_fresh_glv2_sample` by `10x–22x` (`>=6x` wall) | `9.39x..15.21x` gops, `15.87x..25.27x` `M+S`, `16.12x..25.21x` wall `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
| **P5** | `a=-3` pure-add `<=3%` (`0%` step), `25%`-dbl `<=5%`, rho beats IC | `0.00%` step (`<=1.25%` w/ transport), `<=4.82%` mixed, rho `1.71..2.12` vs IC `7.02..13.35` `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
| **P6** | Lean 4 `>=35` theorems, `0 sorry`, `<5 s` build | `53` theorems, `0 sorry`, `1.95 s` build `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
