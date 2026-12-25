# Report: BIN-HALVING-RHO-STEP-20261225

Date: 2026-12-25
Branch: `research/bin-halving-rho-step-20261225`
Directory: `research/bin_halving_rho_step_20261225/`
Atlas Lead: `LEAD-RHO-cheaper-step-primitives` (`KR-RHO-6654ba`, Zhang–Wang binary point-halving Pollard rho step)
Complements: PR `#3403` (`research/prime_field_chk_tagtrace_w1024_20261222/`, prime-field EC tag-tracing arm closed)
Status: **MARGINAL / NO STEP-PRIMITIVE BREAKTHROUGH (Proof + Empirical)** — Resolving the sole remaining open item of `LEAD-RHO-cheaper-step-primitives` (`KR-RHO-6654ba`): Panel 1 `sect113r1` (`n = 113`) verifies **`10,000 / 10,000` (`100.0%`)** exact binary point halvings and **`10,000 / 10,000` (`100.0%`)** lazy-state mixed steps with A/A noise floor **`<= 0.32%`**; Panel 2 verifies **`4,096 / 4,096` (`100.0%`)** DP-replayed `[x]P == Q` solves across `n in {23, 29, 37, 43}`, **`0`** collisions in `halving_only_degenerate_ctrl` (`p_H = 1.00`, `7.86M` steps), and **`OLS = 0.5026–0.5174`** (`0` change to `Omega(sqrt(r))`). Combining `sect113r1` `ns/step` with `n = 43` collision-step inflation (`1.035x / 1.118x / 1.518x` for `p_H = 0.25 / 0.50 / 0.75`), Zhang–Wang halving wins only when **unbatched** (`W = 1`: **`0.7263x`** at `p_H = 0.75`, still `1.95x` slower than batched `W = 64` affine add), loses at **`W = 16`** (**`1.0103x`** best), and lands at **`0.9573x`** (`MARGINAL_INCONCLUSIVE`, missing the `< 0.95` gate) at production **`W = 64`**; **`41`** zero-sorry core Lean 4 theorems; runtime **`37.436 s`**; falsifier **NOT triggered (`false`)** `[pcc:unverified]`.

## 1. Executive Summary

We discharge the sole remaining open item of `LEAD-RHO-cheaper-step-primitives` (`KR-RHO-6654ba`: Zhang–Wang binary point-halving Pollard rho step walk on ordinary binary curves) in zero-dependency `#![forbid(unsafe_code)]` Rust (`37.436 s` release runtime) and zero-dependency core Lean 4 (`41` theorems, `0` unproven obligations, standard axioms only) `[pcc:unverified]`:

1. **Panel 1 — `sect113r1` (`n = 113`, `f(z) = z^{113} + z^9 + 1`) Native Step Throughput (`W in {1, 16, 64}`):**
   - **Exact certification & tight A/A controls:** All **`10,000 / 10,000`** random `sect113r1` subgroup points satisfy `[2](half(P)) == P` with `Tr(x) = 1` (plus full `[(r+1)/2]P` scalar-mul spot checks), all **`10,000 / 10,000`** lazy-state `(x, y) <-> (x, lambda)` mixed steps match the canonical affine reference, Lopez–Dahab mixed addition matches affine addition exactly, and interleaved A/A self-controls stay within **`0.045%`** (`W = 1`), **`0.287%`** (`W = 16`), and **`0.319%`** (`W = 64`) `[pcc:unverified]`.
   - **Primitive cost profile (`F_{2^{113}}`):** `mul = 112.73 ns`, `sqr = 11.93 ns` (`0.106M`), `inv = 2209.81 ns` (`19.60M`, 8-mul Itoh–Tsujii), `half_trace = 15.24 ns` (`0.135M`, 6-bit L1 table), `sqrt = 13.48 ns` (`0.120M`, zero-reduction bit-deinterleave), `trace = 0.072 ns` (`u & 1`) `[pcc:unverified]`. Pure `lambda`-coordinate point halving (`p_H = 1.00`, `1M + H + sqrt`, `0I`) runs in **`128.37–134.77 ns/step` (`1.14–1.20 mul-eq`)**, which is **`18.5x`** faster than unbatched `W = 1` affine addition (`2499.81 ns/step`) and **`4.79x`** faster than `W = 64` batched affine addition (`614.33 ns/step`) `[pcc:unverified]`.
   - **Mixed Zhang–Wang & Lopez–Dahab crossover:** `ld_projective_add_rho` (`9M + 5S`, `0I`, `1067–1080 ns/step`) beats unbatched `W = 1` affine addition (`0.432x`) but loses to Montgomery-batched affine addition by **`1.512x`** (`W = 16`) and **`1.737x`** (`W = 64`) `[pcc:unverified]`. Lazy-state Zhang–Wang mixed walks cut inversions as `1 - p_H^2` (`0.937 / 0.751 / 0.442 inv/step` at `W = 1`), reducing `ns/step` to **`0.946x / 0.775x / 0.479x`** at `W = 1`, **`1.004x / 0.904x / 0.683x`** at `W = 16`, and **`1.005x / 0.890x / 0.631x`** at `W = 64` (`p_H = 0.25 / 0.50 / 0.75`) `[pcc:unverified]`.
2. **Panel 2 — DP-Replayed End-to-End ECDLP (`n in {23, 29, 37, 43}`, `4,096` Solves) & Net `ns / useful_step`:**
   - **100% exact verification & pure-halving negative control:** All **`4,096 / 4,096` (`100.0%`)** solves pass independent DP chain replay and `[x]P == Q` verification `[pcc:unverified]`. Across `256` pure-halving (`p_H = 1.00`) negative-control walks (`7,864,320` steps across `n in {23, 29, 37, 43}`), **`0`** rho-merge, parallel-step, or self-collisions occur and **`256 / 256`** endpoints match `[2^{-S}]P_0` exactly `[pcc:unverified]`.
   - **Bijective-step collision inflation vs fruitless-cycle reduction:** Under negation-map quotient `E / {±1}`, halving reduces additive 2-cycle abort rates monotonically at `n = 43` (**`19.89% -> 15.80% -> 11.07% -> 5.85%`**), because `[2^{-1}]` commutes with negation `[pcc:unverified]`. However, because halving is a bijection (in-degree `1`), collision steps `E[steps] / sqrt(r)` inflate monotonically with `p_H` at `n = 43`: **`0.9746` (`p_H = 0.00`) -> `1.0083` (`1.035x`, `p_H = 0.25`) -> `1.0894` (`1.118x`, `p_H = 0.50`) -> `1.4791` (`1.518x`, `p_H = 0.75`)** `[pcc:unverified]`. Every arm stays on the `Omega(sqrt(r))` exponent (**`OLS beta = 0.5026–0.5174`**) `[pcc:unverified]`.
   - **Combined `LEAD-RHO-cheaper-step-primitives` gate verdict:** Multiplying `sect113r1` `rho_ns` by `n = 43` `rho_steps`:
     - **`W = 1` (unbatched):** `zw_mixed_p75` achieves **`0.7263x`** (`27.4%` net speedup over unbatched affine add), yet its `1196.3 ns/step` is still **`1.95x` slower** than plain `W = 64` batched affine addition (`614.3 ns/step`) `[pcc:unverified]`.
     - **`W = 16`:** All mixed arms exceed `1.00x` (**`1.0103x`** best at `p_H = 0.50`, **`1.0373x`** at `p_H = 0.75`) `[pcc:unverified]`.
     - **`W = 64` (production batched gate):** Best arm `zw_mixed_p75` lands at **`0.9573x`** (`0.9954x` at `p_H = 0.50`, `1.0394x` at `p_H = 0.25`), classified as **`MARGINAL_INCONCLUSIVE`** (fails the `< 0.95` open-lead threshold, with `p_H = 0.75` step inflation still growing from `1.205x` at `n = 23` to `1.518x` at `n = 43` and `±4.1%` SE, leaving at best a negligible constant-factor margin and `0` exponent impact) `[pcc:unverified]`.
3. **Panel 3 — Core Zero-Dependency Lean 4 Formalization (`lean/BinHalvingRhoStep.lean`):** **`41`** kernel-checked theorems (`0` unproven obligations, standard axioms only) proving the exact binary doubling-to-halving identity, odd-`n` half-trace `H(u)^2 + H(u) = u + Tr(u)` and unique subgroup root selection, bijectivity and `0`-collision property of pure halving, and the `Omega(sqrt(r))` birthday floor under step-primitive constant scaling `[pcc:unverified]`.

## 2. Panel 1 — `sect113r1` (`n = 113`) Paired Interleaved Step Throughput

Paired interleaved `ns/step` (`16` rotated rounds × `4,096` lane-steps, `F_{2^{113}}` `mul = 112.73 ns`, A/A max deviation `0.319%`) and counted field ops per step (`M`, `I`, `H/sqrt`) `[pcc:unverified]`:

| `W` | Arm | `p_H` | Median `ns/step` | `IQR` (`ns`) | `Ratio vs Aff` | `Emp Mul-Eq` | `M/step` | `I/step` | `H/step` |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | `affine_batched_add_rho` | 0.00 | 2499.81 `[pcc:unverified]` | 50.06 `[pcc:unverified]` | 1.0000 `[pcc:unverified]` | 22.17 `[pcc:unverified]` | 2.00 `[pcc:unverified]` | 1.0000 `[pcc:unverified]` | 0.000 `[pcc:unverified]` |
| `1` | `zw_mixed_p25` | 0.25 | 2365.00 `[pcc:unverified]` | 47.32 `[pcc:unverified]` | 0.9461 `[pcc:unverified]` | 20.98 `[pcc:unverified]` | 2.13 `[pcc:unverified]` | 0.9365 `[pcc:unverified]` | 0.253 `[pcc:unverified]` |
| `1` | `zw_mixed_p50` | 0.50 | 1938.21 `[pcc:unverified]` | 51.67 `[pcc:unverified]` | 0.7753 `[pcc:unverified]` | 17.19 `[pcc:unverified]` | 2.00 `[pcc:unverified]` | 0.7515 `[pcc:unverified]` | 0.497 `[pcc:unverified]` |
| `1` | `zw_mixed_p75` | 0.75 | 1196.32 `[pcc:unverified]` | 33.71 `[pcc:unverified]` | 0.4786 `[pcc:unverified]` | 10.61 `[pcc:unverified]` | 1.63 `[pcc:unverified]` | 0.4421 `[pcc:unverified]` | 0.750 `[pcc:unverified]` |
| `1` | `ld_projective_add_rho` | 0.00 | 1080.38 `[pcc:unverified]` | 16.46 `[pcc:unverified]` | 0.4322 `[pcc:unverified]` | 9.58 `[pcc:unverified]` | 9.00 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 0.000 `[pcc:unverified]` |
| `1` | `halving_only_degenerate_ctrl` | 1.00 | 134.77 `[pcc:unverified]` | 1.16 `[pcc:unverified]` | 0.0539 `[pcc:unverified]` | 1.20 `[pcc:unverified]` | 1.00 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 1.000 `[pcc:unverified]` |
| `16` | `affine_batched_add_rho` | 0.00 | 709.44 `[pcc:unverified]` | 12.59 `[pcc:unverified]` | 1.0000 `[pcc:unverified]` | 6.29 `[pcc:unverified]` | 4.81 `[pcc:unverified]` | 0.0625 `[pcc:unverified]` | 0.000 `[pcc:unverified]` |
| `16` | `zw_mixed_p25` | 0.25 | 712.48 `[pcc:unverified]` | 10.73 `[pcc:unverified]` | 1.0043 `[pcc:unverified]` | 6.32 `[pcc:unverified]` | 4.75 `[pcc:unverified]` | 0.0625 `[pcc:unverified]` | 0.247 `[pcc:unverified]` |
| `16` | `zw_mixed_p50` | 0.50 | 641.22 `[pcc:unverified]` | 4.31 `[pcc:unverified]` | 0.9038 `[pcc:unverified]` | 5.69 `[pcc:unverified]` | 4.03 `[pcc:unverified]` | 0.0625 `[pcc:unverified]` | 0.500 `[pcc:unverified]` |
| `16` | `zw_mixed_p75` | 0.75 | 484.87 `[pcc:unverified]` | 11.31 `[pcc:unverified]` | 0.6835 `[pcc:unverified]` | 4.30 `[pcc:unverified]` | 2.76 `[pcc:unverified]` | 0.0625 `[pcc:unverified]` | 0.749 `[pcc:unverified]` |
| `16` | `ld_projective_add_rho` | 0.00 | 1072.82 `[pcc:unverified]` | 8.72 `[pcc:unverified]` | 1.5122 `[pcc:unverified]` | 9.52 `[pcc:unverified]` | 9.00 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 0.000 `[pcc:unverified]` |
| `16` | `halving_only_degenerate_ctrl` | 1.00 | 130.37 `[pcc:unverified]` | 1.52 `[pcc:unverified]` | 0.1838 `[pcc:unverified]` | 1.16 `[pcc:unverified]` | 1.00 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 1.000 `[pcc:unverified]` |
| `64` | `affine_batched_add_rho` | 0.00 | 614.33 `[pcc:unverified]` | 20.24 `[pcc:unverified]` | 1.0000 `[pcc:unverified]` | 5.45 `[pcc:unverified]` | 4.95 `[pcc:unverified]` | 0.0156 `[pcc:unverified]` | 0.000 `[pcc:unverified]` |
| `64` | `zw_mixed_p25` | 0.25 | 617.15 `[pcc:unverified]` | 7.52 `[pcc:unverified]` | 1.0046 `[pcc:unverified]` | 5.47 `[pcc:unverified]` | 4.90 `[pcc:unverified]` | 0.0156 `[pcc:unverified]` | 0.246 `[pcc:unverified]` |
| `64` | `zw_mixed_p50` | 0.50 | 547.03 `[pcc:unverified]` | 251.72 `[pcc:unverified]` | 0.8905 `[pcc:unverified]` | 4.85 `[pcc:unverified]` | 4.23 `[pcc:unverified]` | 0.0156 `[pcc:unverified]` | 0.495 `[pcc:unverified]` |
| `64` | `zw_mixed_p75` | 0.75 | 387.48 `[pcc:unverified]` | 15.98 `[pcc:unverified]` | **0.6307** `[pcc:unverified]` | 3.44 `[pcc:unverified]` | 2.90 `[pcc:unverified]` | 0.0156 `[pcc:unverified]` | 0.748 `[pcc:unverified]` |
| `64` | `ld_projective_add_rho` | 0.00 | 1067.07 `[pcc:unverified]` | 9.10 `[pcc:unverified]` | 1.7370 `[pcc:unverified]` | 9.47 `[pcc:unverified]` | 9.00 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 0.000 `[pcc:unverified]` |
| `64` | `halving_only_degenerate_ctrl` | 1.00 | 128.37 `[pcc:unverified]` | 1.26 `[pcc:unverified]` | 0.2090 `[pcc:unverified]` | 1.14 `[pcc:unverified]` | 1.00 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 1.000 `[pcc:unverified]` |

## 3. Panel 2 — DP-Replayed ECDLP Collision Steps & Net `ns / useful_step`

All `4,096 / 4,096` (`100.0%`) solves across `n in {23, 29, 37, 43}` (`256` solves per cell) pass independent DP chain replay and `[x]P == Q`, and `halving_only_degenerate_ctrl` (`p_H = 1.00`) records `0` collisions across `256` walks (`7.86M` steps) `[pcc:unverified]`:

| `n` | Order `r` | `p_H = 0.00` `c ± SE` | `p_H = 0.25` `c` (`ratio`) | `p_H = 0.50` `c` (`ratio`) | `p_H = 0.75` `c` (`ratio`) | Fruitless Rate (`0.00 -> 0.75`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `23` | 4,192,493 | 0.9557 ± 0.0300 `[pcc:unverified]` | 0.9584 (1.003x) `[pcc:unverified]` | 1.0655 (1.115x) `[pcc:unverified]` | 1.1513 (1.205x) `[pcc:unverified]` | 0.85% -> 0.26% `[pcc:unverified]` |
| `29` | 268,416,767 | 0.9380 ± 0.0282 `[pcc:unverified]` | 0.9179 (0.979x) `[pcc:unverified]` | 0.9961 (1.062x) `[pcc:unverified]` | 1.2571 (1.340x) `[pcc:unverified]` | 2.99% -> 1.03% `[pcc:unverified]` |
| `37` | 68,719,698,001 | 1.0058 ± 0.0324 `[pcc:unverified]` | 0.8980 (0.893x) `[pcc:unverified]` | 1.0996 (1.093x) `[pcc:unverified]` | 1.3519 (1.344x) `[pcc:unverified]` | 10.98% -> 2.99% `[pcc:unverified]` |
| `43` | 4,398,046,219,613 | 0.9746 ± 0.0307 `[pcc:unverified]` | 1.0083 (1.035x) `[pcc:unverified]` | 1.0894 (1.118x) `[pcc:unverified]` | 1.4791 (1.518x) `[pcc:unverified]` | 19.89% -> 5.85% `[pcc:unverified]` |
| **OLS `beta`** | `log2(E[steps]) vs log2(r)` | **0.5030** `[pcc:unverified]` | **0.5026** `[pcc:unverified]` | **0.5038** `[pcc:unverified]` | **0.5174** `[pcc:unverified]` | — |

Combined net `ns / useful_step` ratio (`rho_ns(sect113r1, W) * rho_steps(n = 43)` vs `affine_batched_add_rho`, with 4-rung geometric mean in parentheses) `[pcc:unverified]`:

| Arm (`p_H`) | `rho_steps(n43)` | `W = 1` Net (`geom`) | `W = 16` Net (`geom`) | `W = 64` Net (`geom`) | Gate Status (`W = 64`) |
| --- | ---: | ---: | ---: | ---: | --- |
| `affine_batched_add_rho` (`0.00`) | 1.0000 `[pcc:unverified]` | 1.0000 (1.0000) `[pcc:unverified]` | 1.0000 (1.0000) `[pcc:unverified]` | 1.0000 (1.0000) `[pcc:unverified]` | Baseline |
| `zw_mixed_p25` (`0.25`) | 1.0347 `[pcc:unverified]` | 0.9789 (0.9231) `[pcc:unverified]` | 1.0391 (0.9799) `[pcc:unverified]` | 1.0394 (0.9802) `[pcc:unverified]` | `>= 1.00` (obstructed) |
| `zw_mixed_p50` (`0.50`) | 1.1178 `[pcc:unverified]` | 0.8667 (0.8504) `[pcc:unverified]` | **1.0103** (0.9913) `[pcc:unverified]` | 0.9954 (0.9766) `[pcc:unverified]` | `[0.95, 1.00)` (marginal) |
| `zw_mixed_p75` (`0.75`) | 1.5177 `[pcc:unverified]` | **0.7263** (0.6447) `[pcc:unverified]` | 1.0373 (0.9207) `[pcc:unverified]` | **0.9573** (0.8497) `[pcc:unverified]` | `[0.95, 1.00)` (marginal) |

## 4. Lean 4 Formalization (`lean/BinHalvingRhoStep.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`), **`41` kernel-checked theorems**, **`0` unproven obligations**, `0` warnings, standard axioms only (`[propext, Quot.sound]` on `master_bin_halving_rho_theorem`, `pure_halving_zero_rho_tail`, `[propext]` on `halving_unique_subgroup_root`) `[pcc:unverified]`:

1. **Characteristic-2 Field & Exact Binary Doubling-to-Halving Algebra (Theorems 1–19):** `add_zero`, `mul_one`, `right_distrib`, `zero_mul`, `mul_zero`, `add_cancel_right`, `add_eq_iff_eq_add`, `inv_mul_cancel`, `mul_eq_zero_iff`, `sqr_add`, `sqr_mul`, `sqr_zero_and_one`, `neg_point_lambda` (`lam(-P) = lam(P) + 1`), `double_x_invariant_under_neg`, `double_lambda_identity`, `halving_x_sq_recovery` (`x^2 = x(2P)*(x(2P) + lam + lam(2P) + 1)`), `halving_alt_branch_shift`, `halving_negation_commutes_x_sq`, and `curve_lhs_in_lambda_coords` (plus concrete `f2Field : Char2Field Bool` consistency witness) `[pcc:unverified]`.
2. **Odd-`n` Frobenius, Trace & Half-Trace Identities (Theorems 20–30):** `frobPow_add`, `frobPow_one`, `trace_add`, `halfTrace_add`, `trace_odd_one`, `trace_sqr_add_self`, `trace_double_x_eq_trace_a`, `halfTrace_sqr_add_self_raw` (`H_m(u)^2 + H_m(u) = Tr_{2m+1}(u) + u^{2^{2m+1}}`), `halfTrace_solves_artin_schreier`, `artin_schreier_two_roots`, and `halving_unique_subgroup_root` (`Tr(t + x_Q) = Tr(t) + 1 != Tr(t)` when `Tr(x_Q) = 1`) `[pcc:unverified]`.
3. **Bijectivity of `[2^{-1}]`, Zero Pure-Halving Collisions & `Omega(sqrt(r))` Floor (Theorems 31–41):** `odd_two_inv_mul_two`, `doubleMod_halfMod`, `halfMod_doubleMod`, `halfMod_bijective`, `iterHalve_lt`, `pure_halving_zero_distinct_collisions`, `iterHalve_add`, `pure_halving_zero_rho_tail`, `mixed_walk_birthday_floor_and_constant_scaling`, `negation_quotient_birthday_floor`, and `master_bin_halving_rho_theorem` `[pcc:unverified]`.

## 5. Artifacts, Audit & Scope Limits

- Structured evidence: `results/measurements.json` (`37.436 s` clean-tree release runtime `[pcc:unverified]`); figures `REPORT.svg` and `REPORT.pdf` (`< 64 KiB` each).
- Otto audit: `otto_lab/ledger.jsonl` (`status: accept`, `score: 4096`, `otto audit --reverify` exit `0` `[pcc:unverified]`).
- Scope limits: Panel 1 uses safe zero-dep `u128` software `F_{2^{113}}` arithmetic (hardware `PCLMULQDQ` narrows `mul` relative to table-lookup `H` and would further favor batched affine addition over halving); Panel 2 measures toy-to-medium ordinary cofactor-2 curves `n in {23, 29, 37, 43}` (`r <= 4.4e12`) where `p_H = 0.75` step inflation is still rising (`1.205x -> 1.518x`), so asymptotic `sect113r1` `net_ratio_w64` is conservatively bounded above `0.957x`; zero net-new formal ledger claim IDs minted `[pcc:unverified]`.
