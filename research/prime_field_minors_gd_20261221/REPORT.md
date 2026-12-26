# Experiment Report: `MINORS-GUESS-AND-DETERMINE-20261221`

- **Lead:** `LEAD-EXO-minors-guess-and-determine` (Mahalanobis-Mallick / Abdullah-Mahalanobis-Mallick Riemann-Roch zero-minor and guess-and-determine ECDLP attack)
- **Branch:** `research/prime-minors-guess-determine-20261221`
- **Freeze commit:** `675e39740a`
- **Implementation commit:** `ec1a6029cc` (`commit_dirty: false` in `benchrec`)
- **Bench record:** `benchmarks/records/20261222T0410Z-prime-minors-gd.json`
- **Lean 4 formalization:** `research/prime_field_minors_gd_20261221/lean/MinorsDeterminant.lean` (`leanprover/lean4:v4.34.1`, zero Mathlib, `0 sorry`, standard axioms only)
- **Otto lab:** `research/prime_field_minors_gd_20261221/otto_lab/`
- **Falsifier verdict:** **NOT FIRED (`false`)** `[pcc:unverified]`

## 1. Executive Summary

We tested whether the Riemann-Roch zero-minor reformulation of elliptic-curve group relations $\sum_{i=1}^n P_i = O$ (over $L(3O) = \mathrm{span}\{1, x, y\}$ and $L(4O) = \mathrm{span}\{1, x, y, x^2\}$) — searched via full $n \times n$ Laplace cofactor expansion (`minors_cofactor_scan`) or incremental $(n-1)$-minor cofactor vector reuse (`minors_guess_determine_direct`) — achieves either a sub-$\sqrt{r}$ scaling exponent (upper $95\%$ CI $< 0.50$) or fewer total charged $\mathbb{F}_p$ operations than matched cycle-free distinguished-point Pollard rho (`cyclefree_pollard_rho`) at $\ge 18$ bits.

Across `4` prime-order curves ($p \in \{16411, 65537, 262147, 1048583\}$, `20` blind targets per rung, `n in {3, 4}`), **the pre-registered falsifier did not fire** `[pcc:unverified]`:
- Both minor arms exhibit scaling exponents well above `0.50` (`0.815` to `0.965`, lower $95\%$ CIs `0.673` to `0.769`) `[pcc:unverified]`.
- Incremental $(n-1)$-minor cofactor reuse delivers a pure constant-factor speedup of `4.5x` at $n = 3$ and `8.2x` to `11.7x` at $n = 4$ without altering the scaling exponent `[pcc:unverified]`.
- Matched cycle-free Pollard rho dominates all minor arms at both `18`-bit and `20`-bit rungs by `7.8x` to `425.7x` in total charged $\mathbb{F}_p$ mul-equivalents (`0` fruitless 2-cycles across all `80` solves) `[pcc:unverified]`.
- Zero-minor detection matches exact $E(\mathbb{F}_p)$ group addition with `100%` accuracy (`0` mismatches on `320/320` live accepted relations; `50/50` TP, `0` FN, `0` FP, `50/50` TN on every `planted_low_rank_control` cell) `[pcc:unverified]`.

## 2. Scaling Exponents (OLS of $\log_2(\text{median charged ops})$ vs $\log_2(r)$)

| Arm | Arity | OLS Slope | 95% Bootstrap CI (low) | 95% Bootstrap CI (high) | Upper CI < 0.50? |
| --- | ---: | ---: | ---: | ---: | --- |
| `minors_cofactor_scan` | 3 | `0.965040` `[pcc:unverified]` | `0.741971` `[pcc:unverified]` | `1.249791` `[pcc:unverified]` | No `[pcc:unverified]` |
| `minors_guess_determine_direct` | 3 | `0.963593` `[pcc:unverified]` | `0.745790` `[pcc:unverified]` | `1.270859` `[pcc:unverified]` | No `[pcc:unverified]` |
| `minors_cofactor_scan` | 4 | `0.897769` `[pcc:unverified]` | `0.768949` `[pcc:unverified]` | `1.132145` `[pcc:unverified]` | No `[pcc:unverified]` |
| `minors_guess_determine_direct` | 4 | `0.814724` `[pcc:unverified]` | `0.673311` `[pcc:unverified]` | `1.046319` `[pcc:unverified]` | No `[pcc:unverified]` |
| `cyclefree_pollard_rho` (inv = `ceil(1.5*bits)`) | — | `0.662477` `[pcc:unverified]` | `0.546641` `[pcc:unverified]` | `0.724982` `[pcc:unverified]` | — |
| `cyclefree_pollard_rho` (unit inv = `1`) | — | `0.590802` `[pcc:unverified]` | `0.475393` `[pcc:unverified]` | `0.649779` `[pcc:unverified]` | — |

The slight upward lift of `cyclefree_pollard_rho` above `0.50` under the primary cost model reflects the logarithmic growth of inversion cost (`23` to `32` mul-equivalents across `15` to `21` prime bits); under unit inversion cost the exponent drops to `0.590802` with CI `[0.475393, 0.649779]` `[pcc:unverified]`.

## 3. Per-Rung Median Charged $\mathbb{F}_p$ Operations (`20` blind targets/rung)

| $p$ | $(a, b)$ | Prime order $r$ | `inv_cost` | `scan_n3` | `gd_n3` | `scan_n4` | `gd_n4` | `rho` | `gd_n3 / rho` |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `16411` | `(1, 36)` | `16657` | `23` | `61267.5` `[pcc:unverified]` | `13700.0` `[pcc:unverified]` | `603170.0` `[pcc:unverified]` | `73598.0` `[pcc:unverified]` | `3211.0` `[pcc:unverified]` | `4.27x` `[pcc:unverified]` |
| `65537` | `(1, 125)` | `65537` | `26` | `642447.0` `[pcc:unverified]` | `143525.0` `[pcc:unverified]` | `969197.0` `[pcc:unverified]` | `97457.0` `[pcc:unverified]` | `9787.5` `[pcc:unverified]` | `14.66x` `[pcc:unverified]` |
| `262147` | `(1, 6)` | `262111` | `29` | `927445.5` `[pcc:unverified]` | `206419.0` `[pcc:unverified]` | `5756720.0` `[pcc:unverified]` | `529983.0` `[pcc:unverified]` | `26480.0` `[pcc:unverified]` | `7.80x` `[pcc:unverified]` |
| `1048583` | `(1, 104)` | `1048601` | `32` | `4624447.5` `[pcc:unverified]` | `1028489.0` `[pcc:unverified]` | `20738408.0` `[pcc:unverified]` | `1777404.5` `[pcc:unverified]` | `48720.0` `[pcc:unverified]` | `21.11x` `[pcc:unverified]` |

At `p = 1048583` (20-bit rung, `21`-bit prime), `cyclefree_pollard_rho` is:
- `21.1x` cheaper than `minors_guess_determine_direct` ($n = 3$) `[pcc:unverified]`,
- `94.9x` cheaper than `minors_cofactor_scan` ($n = 3$) `[pcc:unverified]`,
- `36.5x` cheaper than `minors_guess_determine_direct` ($n = 4$) `[pcc:unverified]`,
- `425.7x` cheaper than `minors_cofactor_scan` ($n = 4$) `[pcc:unverified]`.

Standalone relation-collection linear-algebra check (`p = 16411`, `fb_size = 24`): Gaussian elimination over $\mathbb{F}_r$ executed `2399` multiplications and `22` inversions with `verified = true` `[pcc:unverified]`.

## 4. Controls & Prediction Audit

- **P1 (`exact equivalence`): PASS.** `planted_low_rank_control` recorded `50/50` TP, `0` FN, `0` FP, `50/50` TN on all `8` `(p, n)` cells; `320/320` live accepted relations verified against $E(\mathbb{F}_p)$ group addition with `0` mismatches `[pcc:unverified]`.
- **P2 (`rho baseline`): PASS.** `20/20` blind targets recovered on every rung with `0` fruitless 2-cycles (`0` escapes triggered), median steps `123.5`, `337.5`, `827.5`, `1392.0` `[pcc:unverified]`.
- **P3 (`minor scaling >= 0.85 CI low`): PARTIAL.** Point estimates are `0.815` to `0.965`, all well above `0.50`, but bootstrap lower bounds dipped to `0.673` to `0.769` due to high geometric variance across `20` random targets per rung `[pcc:unverified]`.
- **P4 (`cofactor reuse constant factor only`): PASS.** `gd_n3 / scan_n3` is `0.223` (`4.5x` reduction) and `gd_n4 / scan_n4` is `0.086` to `0.122` (`8.2x` to `11.7x` reduction), with slope gaps `0.001` ($n=3$) and `0.083` ($n=4$) `[pcc:unverified]`.
- **P5 (`rho dominates >= 18b & A/A control`): MIXED.** Rho dominates at both `18` and `20` bits under both inversion cost models. However, the A/A replicate log2 median gap exceeded the pre-registered `0.15` threshold (`0.54256` at `p = 16411` and `1.42877` at `p = 65537`), reflecting heavy-tailed geometric hit-round variance on `20` targets with random factor bases of size $|B| \approx ((n-1)! \cdot r)^{1/(n-1)}$. Crucially, the internal `gd_n3 / scan_n3` ratio replicated identically (`0.2236` vs `0.2237` at `p = 16411`; `0.2234` vs `0.2229` at `p = 65537`) `[pcc:unverified]`.

## 5. Formal Verification (Lean 4)

In `research/prime_field_minors_gd_20261221/lean/MinorsDeterminant.lean` (`leanprover/lean4:v4.34.1`, zero Mathlib, `0 sorry`):
1. `MinorsGD.det3_eq_zero_iff_linear_relation` — proves the exact equivalence between $\det [[1, x_1, y_1], [1, x_2, y_2], [1, x_3, y_3]] = 0$ and the existence of a nonzero linear relation $a + b x_i + c y_i = 0$ at all three points (uses **no axioms**) `[pcc:unverified]`.
2. `MinorsGD.det3_zero_iff_line_condition` — proves the explicit $S_3$ chord condition $y_3 = \lambda x_3 + \nu$ with $\lambda = (y_2 - y_1)/(x_2 - x_1)$ and $\nu = y_1 - \lambda x_1$ (uses **no axioms**) `[pcc:unverified]`.
3. `MinorsGD.guess_and_determine_lower_bound`, `two_mul_binom_two`, and `six_mul_binom_three` — prove that scanning `k` candidate last columns against a nonzero cofactor vector requires at least `k` evaluations and guessing `n - 1` factor-base columns costs $\Omega(\binom{B}{n-1})$ with exact identities $2\binom{B}{2} = B(B-1)$ and $6\binom{B}{3} = B(B-1)(B-2)$ (axioms: `[propext, Quot.sound]` only) `[pcc:unverified]`.

## 6. Conclusion

`LEAD-EXO-minors-guess-and-determine` is **structurally equivalent to direct zero-sum tuple search** and offers no sub-$\sqrt{r}$ advantage over matched cycle-free Pollard rho on prime-order elliptic curves over $\mathbb{F}_p$. Reusing the $(n-1)$-minor cofactor vector yields a clean constant-factor speedup (`4.5x` to `11.7x`) over naive Laplace determinant expansion, while the asymptotic exponent remains near `1.0` for target-hit search `[pcc:unverified]`.
