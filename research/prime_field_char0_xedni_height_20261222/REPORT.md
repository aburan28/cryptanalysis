# CHAR0-XEDNI-HEIGHT-20261222: Characteristic-0 Xedni Lifting Height & Relation Smoothness Audit

**Experiment ID:** `CHAR0-XEDNI-HEIGHT-20261222`
**Branch:** `research/prime-char0-xedni-height-20261222`
**Commit (measured, clean tree):** `1d4adc821e83fce4bcb99c61d6706f6054d912b1` (`commit_dirty: false`)
**Leads tested:** `LEAD-EXO-global-lift-height`, `LEAD-ICP-char0-lifting-xedni-smoothness`
**Benchrec record:** `benchmarks/records/20261222T0621Z-prime-char0-xedni-height.json`

> **Provenance notice:** Every empirical number, ratio, slope, count, and finding in this report is marked `[pcc:unverified]`. Zero `PCC-*` IDs are minted. Formal algebraic lemmas are verified in core Lean 4 (`leanprover/lean4:v4.34.1`, zero Mathlib, zero `sorry`).

## 1. Executive Summary

We tested whether lifting a prime-field elliptic curve `E/F_p` and a factor base of cardinality `M = 10` to characteristic `0` (`E_tilde/Q`) compresses naive height or produces excess mod-`p` relation smoothness across `p in {1009, 4099, 16411, 65537}` (`20` instances per prime per stratum, `[pcc:unverified]`):

- **Planted positive control:** `4/4` (`100%`) primes passed for the collinear `Q`-rational triple `(-2, 3), (-1, 4), (4, 9)` on `y^2 = x^3 + 17` (`(-2, 3) + (-1, 4) + (4, 9) = O`) `[pcc:unverified]`.
- **Generic `3D` LLL lift (`random_lll_lift`) shows zero excess smoothness:** `lll_kappa_hits_ge_2 = 0` across all `p >= 4099`, with `kappa_m2` in `[0.500, 1.000]` and `kappa_m3` in `[0.000, 1.000]` `[pcc:unverified]`.
- **Coefficient height scaling matches Minkowski bounds:**
  - `3D` LLL congruence lift (`A == u a, B == u b mod p`, det `p^2`): fitted log-log slope `0.719522` vs `ln p` (theoretical Minkowski `2/3 = 0.6667`) `[pcc:unverified]`.
  - Direct `2D` centered lift (`|A|, |B| <= p/2`, det `p^2`): fitted log-log slope `1.030577` vs `ln p` (theoretical `1.0000`) `[pcc:unverified]`.
- **Small-coefficient `Q`-models (`small_coeff_q_lift`) yield zero excess accidental mod-`p` collisions:** `m = 3` hit rates stay flat near `4.7%–5.3%` across all four primes (`115/2400`, `120/2400`, `127/2400`, `112/2400`), and **`q_integral_frac = 1.000000` (`100%`) at every prime** (`474/474` total `m = 3` relations are pre-existing global `E(Q)` collinear triples reducing mod `p`, `[pcc:unverified]`).
- **Pre-registered falsifier verdict:** The mechanical flag `small_cost_below_rho = 1` triggered at `p = 65537` (`2100.0` vs `3853.49` `F_p` ops `[pcc:unverified]`), while `lll_kappa_hits_ge_2 = 0` `[pcc:unverified]`. Scientifically, the `2100.0 < 3853.49` comparison is an **evaluation-accounting artifact** of a fixed, already-known `M = 10` `Q`-rational factor base with no blind `Q`-model discovery, target lifting, or linear algebra stage. It does **not** demonstrate a blind DLP speedup over `cyclefree_pollard_rho`.

## 2. Height Scaling Across Primes

| `p` | `small_coeff` log coeff | `random_lll` 2D log coeff | `random_lll` 3D LLL log coeff | `random_lll` log `x` | `null_a` log `x` | `small_coeff` log `x` | `small_coeff` log `x(P+Q)` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1009 | 2.5400 `[pcc:unverified]` | 5.6030 `[pcc:unverified]` | 3.8015 `[pcc:unverified]` | 5.2141 `[pcc:unverified]` | 5.1006 `[pcc:unverified]` | 1.4405 `[pcc:unverified]` | 3.2270 `[pcc:unverified]` |
| 4099 | 2.5102 `[pcc:unverified]` | 7.1192 `[pcc:unverified]` | 4.9381 `[pcc:unverified]` | 6.6940 `[pcc:unverified]` | 6.7211 `[pcc:unverified]` | 1.3965 `[pcc:unverified]` | 3.1126 `[pcc:unverified]` |
| 16411 | 2.4421 `[pcc:unverified]` | 8.5063 `[pcc:unverified]` | 5.8365 `[pcc:unverified]` | 7.9402 `[pcc:unverified]` | 8.0599 `[pcc:unverified]` | 1.3164 `[pcc:unverified]` | 2.7787 `[pcc:unverified]` |
| 65537 | 2.5219 `[pcc:unverified]` | 9.9182 `[pcc:unverified]` | 6.8375 `[pcc:unverified]` | 9.3394 `[pcc:unverified]` | 9.4419 `[pcc:unverified]` | 1.4494 `[pcc:unverified]` | 3.1602 `[pcc:unverified]` |

Log-log OLS slopes against `ln p` confirm `P1`: `slope_lll_coeff = 0.719522` `[pcc:unverified]` and `slope_2d_coeff = 1.030577` `[pcc:unverified]`. Even when `E(Q)` models exist with `O(1)` coefficients, naive height of pair sums `h(x(P + Q))` approximately doubles relative to `h(x(P))` (`1.3965 -> 3.1126` at `p = 4099`, `1.4494 -> 3.1602` at `p = 65537`, `[pcc:unverified]`), matching the expected quadratic canonical height growth.

## 3. Relation Smoothness & `Q`-Integral Fraction

| `p` | `random_lll` `m=2` hits/900 | `null_a` `m=2` hits/900 | `kappa_lll_m2` | `kappa_aa_m2` | `random_lll` `m=3` hits/2400 | `null_a` `m=3` hits/2400 | `small_coeff` `m=3` hits/2400 | `Q`-integral frac |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1009 | 12 `[pcc:unverified]` | 17 `[pcc:unverified]` | 0.7059 `[pcc:unverified]` | 0.9412 `[pcc:unverified]` | 2 `[pcc:unverified]` | 3 `[pcc:unverified]` | 115 `[pcc:unverified]` | 1.0000 `[pcc:unverified]` |
| 4099 | 7 `[pcc:unverified]` | 9 `[pcc:unverified]` | 0.7778 `[pcc:unverified]` | 0.4444 `[pcc:unverified]` | 0 `[pcc:unverified]` | 2 `[pcc:unverified]` | 120 `[pcc:unverified]` | 1.0000 `[pcc:unverified]` |
| 16411 | 1 `[pcc:unverified]` | 2 `[pcc:unverified]` | 0.5000 `[pcc:unverified]` | 2.0000 `[pcc:unverified]` | 0 `[pcc:unverified]` | 0 `[pcc:unverified]` | 127 `[pcc:unverified]` | 1.0000 `[pcc:unverified]` |
| 65537 | 0 `[pcc:unverified]` | 0 `[pcc:unverified]` | 1.0000 `[pcc:unverified]` | 1.0000 `[pcc:unverified]` | 0 `[pcc:unverified]` | 0 `[pcc:unverified]` | 112 `[pcc:unverified]` | 1.0000 `[pcc:unverified]` |

For generic curves (`random_lll_lift` and `generic_mod_p_null`), accidental `m = 2` and `m = 3` hit rates collapse as `O(p^{-1})`, reaching `0/900` and `0/2400` at `p = 65537` `[pcc:unverified]`. On `small_coeff_q_lift`, `100%` (`474/474`) of observed `m = 3` mod-`p` relations are genuinely collinear in `E(Q)` (`q_integral_frac = 1.000000` at every prime `[pcc:unverified]`). The non-`Q`-integral (accidental mod-`p`) collision count on `small_coeff_q_lift` is `0/9600` across all four primes `[pcc:unverified]`.

## 4. Charged `F_p` Operations vs `cyclefree_pollard_rho`

| `p` | `small_coeff` eval ops | `random_lll` total ops | `null_a` eval ops | `cyclefree_pollard_rho` expected ops |
|---:|---:|---:|---:|---:|
| 1009 | 2100.0 `[pcc:unverified]` | 2361.45 `[pcc:unverified]` | 1980.0 `[pcc:unverified]` | 479.37 `[pcc:unverified]` |
| 4099 | 2100.0 `[pcc:unverified]` | 2484.90 `[pcc:unverified]` | 1980.0 `[pcc:unverified]` | 961.30 `[pcc:unverified]` |
| 16411 | 2100.0 `[pcc:unverified]` | 2520.30 `[pcc:unverified]` | 1980.0 `[pcc:unverified]` | 1924.86 `[pcc:unverified]` |
| 65537 | 2100.0 `[pcc:unverified]` | 2565.30 `[pcc:unverified]` | 1980.0 `[pcc:unverified]` | 3853.49 `[pcc:unverified]` |

Because the factor-base cardinality is fixed at `M = 10`, evaluating all pairs and triples takes constant `F_p` ops (`1980.0` null, `2100.0` small-coeff, `2361.45–2565.30` with `3D` LLL reduction `[pcc:unverified]`), while `cyclefree_pollard_rho` grows as `sqrt(pi n / 2) * 12` (`479.37 -> 3853.49` `[pcc:unverified]`). This does **not** yield a blind DLP attack because a blind solver given only `(a, b) mod p` and an arbitrary target `Q in E(F_p)` receives neither a small-height `Q`-model nor a lift of `Q` to `E(Q)`.

## 5. Formal Lean 4 Proofs & Verification

Zero-dependency Lean 4 package (`lean/XedniHeight.lean`, `leanprover/lean4:v4.34.1`, zero Mathlib, zero `sorry`, standard axioms `[propext]` / `[propext, Quot.sound]` only):

- `XedniHeight.lattice2_det`: `det2 p 0 0 p = p * p`.
- `XedniHeight.lattice3_det`: `det3 p 0 0 0 p 0 a b 1 = p * p`.
- `XedniHeight.lift_diff_in_lattice`: any two lifts in the same congruence class mod `p` differ by a vector in `(pZ)^2`.
- `XedniHeight.distinct_lifts_separation`: nonzero lattice vectors satisfy `p.natAbs <= max (k1 * p).natAbs (k2 * p).natAbs`.
- `XedniHeight.collinear_preserved_mod_p`: exact `Q`-rational collinear triples (cleared denominators) reduce to collinear triples modulo every integer `p`.
- `XedniHeight.curve_point_preserved_mod_p`: exact `Q`-rational Weierstrass points reduce onto the curve modulo every integer `p`.
- `XedniHeight.planted_control_collinear_mod_p` and `planted_control_on_curve_mod_p`: formal witness for `(-2, 3), (-1, 4), (4, 9)` on `y^2 = x^3 + 17`.

## 6. Conclusions

1. **Generic LLL characteristic-0 lifting does not beat random `E(F_p)` relation smoothness:** coefficient height grows as `p^{0.7195}` (`3D` LLL) and `p^{1.0306}` (`2D` direct) `[pcc:unverified]`, and `kappa` stays at or below `1.0` across all `p >= 4099` (`lll_kappa_hits_ge_2 = 0` `[pcc:unverified]`).
2. **Apparent smoothness on small-coefficient `Q`-curves is purely inherited from `E(Q)`:** `100%` (`474/474`) of `m = 3` relations are genuine global `Q`-rational collinear triples (`q_integral_frac = 1.000000` `[pcc:unverified]`), with zero enhancement to accidental mod-`p` collisions.
3. **Obstruction status:** Both `LEAD-EXO-global-lift-height` and `LEAD-ICP-char0-lifting-xedni-smoothness` show no exploitable mod-`p` relation-smoothness compression for blind prime-field ECDLP `[pcc:unverified]`.
