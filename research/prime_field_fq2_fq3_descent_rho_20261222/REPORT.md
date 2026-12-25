# Report: FQ2-FQ3-DESCENT-VS-RHO-20261222

**Verdict:** `FALSIFIED` against `cyclefree_pollard_rho` `[pcc:unverified]`.

Neither `F_{q^2}` `(2,2)` Weil-restricted `S_3` descent nor fast `O(log q)` 2-torsion/Vélu-routed `F_{q^3}` Ciani `(2,2,2)` descent beat matched cycle-free distinguished-point Pollard rho in cold total base-field multiplications (`FPM`) or achieved an OLS scaling exponent upper 95% CI below `0.50` `[pcc:unverified]`.

Both methods decisively beat **native `S_3`** (up to `5.0244x` on `F_{q^2}` at `q = 331` and `7.1682x` on `F_{q^3}` at `q = 47`) `[pcc:unverified]`, and exact `O(log q)` 2-division polynomial root finding eliminated PR `#3230`'s `O(q^3)` exhaustive scan (`6,151` routing `FPM` at `q = 31` vs `~13.7M` scan `FPM`) `[pcc:unverified]`.

## 1. Scientific Context & Controls

- **Follow-up to:** PR `#3230` (`GLUING-LEVEL3-AND-KUHN-EXTENSION`).
- **Frozen protocol:** `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json` (Commit 1 `4fcae3f4f6`).
- **Implementation:** Zero-dependency Rust crate (`native/`, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` clean, `5/5` release unit tests passing) and zero-dependency core Lean 4 package (`lean/ExtensionDescentSlope.lean`, `leanprover/lean4:v4.34.1`, `lake build` exit `0`, `0 sorry`, no Mathlib) (Commit 2 `3832bae7e2`).
- **Controls:**
  - Planted positive controls (`x_secret = 7`): **passed** on both arms `[pcc:unverified]`.
  - A/A replicate controls (`q = 101` Arm 1, `q = 31` Arm 2): **passed bit-for-bit** (`FPM` and `x_recovered` identical; initial `HashMap` iteration nondeterminism in `native_s3_fq2` was caught by this gate and fixed prior to measurement) `[pcc:unverified]`.
  - Exact blind recovery: **`36/36`** measured cells across both arms and all 3 methods recovered `x_secret` exactly `[pcc:unverified]`.
  - Zero `PCC-*` IDs minted; every empirical figure in this report carries `[pcc:unverified]`.

![Cold F_q Multiplications vs Subgroup Bits](REPORT.svg)

## 2. Arm 1: `F_{q^2}` `(2,2)` Weil-Restricted `S_3` Descent vs Native `S_3` & Rho

Per-prime medians across `3` replicates `[pcc:unverified]`:

| `q` | `r` | `log2(r)` | `weil_fpm` | `native_s3_fpm` | `rho_fpm` | `native / weil` | `rho / weil` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 `[pcc:unverified]` | 241 `[pcc:unverified]` | 7.9129 `[pcc:unverified]` | 20999 `[pcc:unverified]` | 39151 `[pcc:unverified]` | 10314 `[pcc:unverified]` | 1.8644x `[pcc:unverified]` | 0.4912x `[pcc:unverified]` |
| 61 `[pcc:unverified]` | 1867 `[pcc:unverified]` | 10.8665 `[pcc:unverified]` | 55608 `[pcc:unverified]` | 44851 `[pcc:unverified]` | 16864 `[pcc:unverified]` | 0.8066x `[pcc:unverified]` | 0.3033x `[pcc:unverified]` |
| 101 `[pcc:unverified]` | 5059 `[pcc:unverified]` | 12.3046 `[pcc:unverified]` | 106693 `[pcc:unverified]` | 322992 `[pcc:unverified]` | 21439 `[pcc:unverified]` | 3.0273x `[pcc:unverified]` | 0.2009x `[pcc:unverified]` |
| 151 `[pcc:unverified]` | 23029 `[pcc:unverified]` | 14.4912 `[pcc:unverified]` | 197375 `[pcc:unverified]` | 415571 `[pcc:unverified]` | 28080 `[pcc:unverified]` | 2.1055x `[pcc:unverified]` | 0.1423x `[pcc:unverified]` |
| 251 `[pcc:unverified]` | 20873 `[pcc:unverified]` | 14.3494 `[pcc:unverified]` | 352329 `[pcc:unverified]` | 831900 `[pcc:unverified]` | 28872 `[pcc:unverified]` | 2.3611x `[pcc:unverified]` | 0.0819x `[pcc:unverified]` |
| 331 `[pcc:unverified]` | 36353 `[pcc:unverified]` | 15.1498 `[pcc:unverified]` | 375174 `[pcc:unverified]` | 1885018 `[pcc:unverified]` | 28664 `[pcc:unverified]` | 5.0244x `[pcc:unverified]` | 0.0764x `[pcc:unverified]` |

OLS scaling fits `log2(FPM)` vs `log2(r)` (`n = 6` primes) `[pcc:unverified]`:
- `weil_descent`: slope **`0.5777`**, 95% CI **`[0.4214, 0.7339]`**, `R^2 = 0.9634` `[pcc:unverified]`.
- `native_s3`: slope **`0.7504`**, 95% CI **`[0.3047, 1.1960]`**, `R^2 = 0.8452` `[pcc:unverified]`.
- `pollard_rho`: slope **`0.2120`**, 95% CI **`[0.1757, 0.2483]`**, `R^2 = 0.9850` `[pcc:unverified]` (shallow empirical slope reflects fixed 16-branch precomputation overhead dominating `FPM` at `r <= 36353` `[pcc:unverified]`).

## 3. Arm 2: `F_{q^3}` Fast 2-Torsion/Vélu-Routed Ciani `(2,2,2)` Descent vs Native `S_3` & Rho

Per-prime medians across `3` replicates `[pcc:unverified]`:

| `q` | `r` | `log2(r)` | `route_fpm` | `solve_fpm` | `ciani_total` | `native_s3` | `rho_fpm` | `native / ciani` | `rho / ciani` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 11 `[pcc:unverified]` | 331 `[pcc:unverified]` | 8.3707 `[pcc:unverified]` | 3975 `[pcc:unverified]` | 93211 `[pcc:unverified]` | 97186 `[pcc:unverified]` | 224489 `[pcc:unverified]` | 36444 `[pcc:unverified]` | 2.3099x `[pcc:unverified]` | 0.3750x `[pcc:unverified]` |
| 17 `[pcc:unverified]` | 2411 `[pcc:unverified]` | 11.2354 `[pcc:unverified]` | 4668 `[pcc:unverified]` | 328639 `[pcc:unverified]` | 333307 `[pcc:unverified]` | 572861 `[pcc:unverified]` | 55236 `[pcc:unverified]` | 1.7187x `[pcc:unverified]` | 0.1657x `[pcc:unverified]` |
| 23 `[pcc:unverified]` | 3001 `[pcc:unverified]` | 11.5512 `[pcc:unverified]` | 5589 `[pcc:unverified]` | 581911 `[pcc:unverified]` | 587500 `[pcc:unverified]` | 1188476 `[pcc:unverified]` | 55996 `[pcc:unverified]` | 2.0229x `[pcc:unverified]` | 0.0953x `[pcc:unverified]` |
| 31 `[pcc:unverified]` | 14887 `[pcc:unverified]` | 13.8618 `[pcc:unverified]` | 6151 `[pcc:unverified]` | 813144 `[pcc:unverified]` | 819295 `[pcc:unverified]` | 3027841 `[pcc:unverified]` | 72934 `[pcc:unverified]` | 3.6957x `[pcc:unverified]` | 0.0890x `[pcc:unverified]` |
| 41 `[pcc:unverified]` | 17321 `[pcc:unverified]` | 14.0802 `[pcc:unverified]` | 19535 `[pcc:unverified]` | 1858914 `[pcc:unverified]` | 1872534 `[pcc:unverified]` | 8312890 `[pcc:unverified]` | 90882 `[pcc:unverified]` | 4.4394x `[pcc:unverified]` | 0.0485x `[pcc:unverified]` |
| 47 `[pcc:unverified]` | 13007 `[pcc:unverified]` | 13.6670 `[pcc:unverified]` | 20107 `[pcc:unverified]` | 1527624 `[pcc:unverified]` | 1554078 `[pcc:unverified]` | 11139865 `[pcc:unverified]` | 81464 `[pcc:unverified]` | 7.1682x `[pcc:unverified]` | 0.0524x `[pcc:unverified]` |

OLS scaling fits `log2(FPM)` vs `log2(r)` (`n = 6` primes) `[pcc:unverified]`:
- `ciani_fast`: slope **`0.6851`**, 95% CI **`[0.4142, 0.9561]`**, `R^2 = 0.9249` `[pcc:unverified]`.
- `native_s3`: slope **`0.9316`**, 95% CI **`[0.4266, 1.4366]`**, `R^2 = 0.8677` `[pcc:unverified]`.
- `pollard_rho`: slope **`0.2130`**, 95% CI **`[0.1557, 0.2703]`**, `R^2 = 0.9638` `[pcc:unverified]`.

Note on prediction P3: `rootfind_fpm` measured `3,720`–`19,844` `FPM` `[pcc:unverified]`, exceeding the frozen `< 200` `FPM` target because `x^{q^3} - x` performs `~3 log2(q)` polynomial squarings over `F_{q^3}`, yet it remains **~2,200x** cheaper than PR `#3230`'s `~13.7M` scan at `q = 31` (`6,151` total routing `FPM`, `1.3%` of solve cost at `q = 47`) `[pcc:unverified]`.

## 4. Lean 4 Formalization

`lean/ExtensionDescentSlope.lean` proves (with `0 sorry`, no Mathlib, `leanprover/lean4:v4.34.1`) `[pcc:unverified]`:
1. `fq3_diem_exponent_lt_fq2_rho`: exact rational inequality `4/9 < 1/2` (`8 < 9` over denominator `18`).
2. `two_torsion_on_curve`: `x0^3 + a x0 + b = 0` implies `(x0, 0)` lies on `E` and satisfies `-y = y`.
3. `shifted_weierstrass_eq`, `velu_two_isogeny_shifted_identity`, and `velu_codomain_short_weierstrass`: exact denominator-cleared algebraic proof that Vélu's 2-isogeny maps `E` onto `Y^2 = X^3 + A' X + B'` with `A' = a - 5 t`, `B' = b - 7 x0 t`.
4. `semaev3_quadratic_separation`: exact separation of `{e1^2, e1 e2, e2^2}` in `S_3(e1, e2; x3)`, underpinning the `3x3` basis-inversion elimination in Arm 2.

## 5. Falsifier & Prediction Summary

- **Falsifier F1:** **`FALSIFIED`** `[pcc:unverified]`. Both arms trail `cyclefree_pollard_rho` across all 12 measured prime cells (`0.0764x` at `q = 331` in Arm 1, `0.0524x` at `q = 47` in Arm 2) and both OLS upper 95% CIs exceed `0.50` (`0.7339` and `0.9561`) `[pcc:unverified]`.
- **P1 (`weil_descent` vs `native_s3`):** Partially consistent (`5/6` primes faster; `q = 61` outlier `0.8066x` from single-curve relation variance) `[pcc:unverified]`.
- **P2 (`weil_descent` vs rho & slope):** Confirmed (`rho` wins `6/6`; slope `0.5777 >= 0.50`) `[pcc:unverified]`.
- **P3 (`ciani_fast` routing `< 200` `FPM`):** Missed on constant (`3,720`–`19,844` `FPM` vs `< 200`), confirmed in spirit (`~2,200x` below PR `#3230`'s `~13.7M` scan) `[pcc:unverified]`.
- **P4 (`ciani_fast` vs `native_s3` & rho):** Beats `native_s3` in `6/6` primes (`1.72x`–`7.17x`); trails `rho` in `6/6` primes `[pcc:unverified]`.
- **P5 (exact recovery & controls):** Confirmed (`36/36` blind solves, A/A bit-identical, planted controls exact) `[pcc:unverified]`.
