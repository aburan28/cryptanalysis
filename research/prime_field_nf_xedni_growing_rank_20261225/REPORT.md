# NF-XEDNI-GROWING-RANK-20261225: Number-Field Weil Height Normalization (Prop 3), High-Rank r=6..12 & Reused-Mask Xedni Audit (Round 7–8), and 256-Bit Silverman–Suzuki Margin Formalization (Prop 4)

**Standing:** All empirical measurements, counts, slopes, ratios, and formalization summaries below are `[pcc:unverified]`. Zero net-new `PCC-*` ledger IDs are minted in this PR.
**Atlas Leads:** `LEAD-TRF-global-lift-small-height`, `LEAD-ICP-char0-lifting-xedni-smoothness` (strictly extending `cryptanalysis#3272` and `cryptanalysis#3392`, never duplicating them) `[pcc:unverified]`.
**Clean Measured Commit:** `2894975d2853b7f0311a455876e02b006f20d3da` (`commit_dirty: false`, runtime `18.176 s < 40 s`, `falsifier_triggered = false`) `[pcc:unverified]`.

## 1. Executive Verdict (`CLOSED_OBSTRUCTED`)

All three remaining open crevices of `LEAD-TRF-global-lift-small-height` and `LEAD-ICP-char0-lifting-xedni-smoothness` are resolved with `falsifier_triggered = false` across a three-panel zero-dependency Rust harness (`#![forbid(unsafe_code)]`, `8/8` unit tests, `0` clippy warnings) and `40` kernel-checked zero-dependency Lean 4 theorems (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) `[pcc:unverified]`:

- **Panel 1 — Prop 3 Number-Field Height Normalization (`3,200` exact `i128` LLL lifts, `10b..18b`):** Across `K in {Q(sqrt(-1)), Q(sqrt(-3)), Q(sqrt(2)), Q(2^{1/3})}` and both split (`f = 1`) and inert (`f = 2`) prime ideals, **absolute** logarithmic Weil height `h_abs` tracks `(f/d) * log p` (`0.4807..0.5006` for `d=2,f=1`; `0.3264` for `d=3,f=1`; `0.9880..0.9970` for `d=2,f=2`; `0.6747` for `d=3,f=2`), while **relative** logarithmic Weil height `h_K = d * h_abs` tracks `f * log p` (`rel/f in [0.9613, 1.0121]` across all `8` strata) `[pcc:unverified]`. Total `O_K`-coordinate bit-size scales as `(f / ln 2) * ln p` (`1.33..1.42` for `f = 1`, `2.85..2.96` for `f = 2`), proving that shrinking `h_abs` by `1/d` is cancelled identically by the `d` coordinates and strictly worsens by `f` when `f > 1` `[pcc:unverified]`. Planted dependent `E(K)` positive controls achieve `80/80` (`100.0%`) recovery, whereas `1,280` blind `m = 3, 4` trials yield `0` global `E_tilde(K)` dependencies and `30` non-trivial mod-`p` hits (`0/640` on `f = 2`, `30/640` vs `35.5` expected on `f = 1`, `max z = -0.01`) `[pcc:unverified]`.
- **Panel 2 — Prop 4 & Round 7–8 `r = 6..12` & Reused-Mask Xedni Audit (`768` honest trials, `8b..14b`):** Planted rank-deficient `r in {9, 10, 12}` positive controls achieve `30/30` (`100.0%`) cubic rank-drop and exact `max |n_i| <= 2` recovery `[pcc:unverified]`. Blind `r in {10, 12}` tuples achieve `0/256` (`0.0%`) linear plane-cubic fits (strictly full rank `10`), while `r = 6..9` exact cubic-to-Weierstrass lifts suffer steep discriminant blowup at `14b`: `log|Delta|` climbs from `799.1` (`r = 6`) to `6,126.6` (`r = 7`), `14,827.9` (`r = 8`), and `19,792.1` (`r = 9`) `[pcc:unverified]`. At `r = 9`, Round 7's raw tangent-origin ratio (`mean rho_raw = 4.5131`) collapses under our preregistered unimodular `T3` basis to `mean rho_T3 = 1.5043` (well below Round 7's `4.94` threshold) `[pcc:unverified]`. Across all `48` `(b, r, mask_mode)` cells, `global_eq_hits = 0/768`, post-SA-05b non-trivial mod-`p` yield is strictly generic (`max z = 1.79 < 3.0` on `b >= 10`) with zero amplification from `M = 20` mask reuse, and total charged E2E `ops30` strictly exceeds matched cold `W = 16` `cyclefree_pollard_rho` (`1.36x` to `15.60x` slower; `256/256` exact rho solves, `0` A/A drift) `[pcc:unverified]`.
- **Panel 3 — Concrete 256-Bit Silverman–Suzuki Margin Audit (`r = 2..32`):** Exact `T = 16` Theorem 1 margins reproduce Closure Note checker values (`+114.78, +101.97, +81.81, +53.95, +18.09, -27.82, -83.54, -149.51` bits at `r = 2..9`) and extend to `-5038.06` bits at `r = 32` `[pcc:unverified]`. Petsche 2006 Thm 2 at `sigma = 1` falls short of `c_req(r)` by `>= 2.75e13` across all `r >= 7` `[pcc:unverified]`. Reaching `2^{128}` via Prop 4 packing requires super-polynomial `X / lambda >= 4.93e7` (`2^{25.56}`) at `s = 9` and only reaches `X / lambda = 46.73` (`u128` bracket `[6, 7]`) at `s = 32 = 256 / log2(256)` — where linear Weierstrass fitting is overdetermined by `27` equations and general plane-cubic fitting is overdetermined by `23` equations `[pcc:unverified]`.
- **Panel 4 — Core Lean 4 Formalization (`lean/NfXedniGrowingRank.lean`):** `40` kernel-checked theorems, `0 sorry`, zero external dependencies, standard axioms only (`lake build` exit `0`), plus Otto evaluator audit (`otto audit --reverify` exit `0`, status `accept`) `[pcc:unverified]`.

## 2. Panel 1: Prop 3 Number-Field Relative-vs-Absolute Weil Height Normalization

For each field `K = Q(omega)` of degree `d in {2, 3}` and inertia degree `f in {1, 2}` (`N(mathfrak{p}) = p^f`), we reduce the rank-`d` `Z`-lattice of `mathfrak{p}` via exact `i128` Minkowski LLL and find the exact shortest coset lift via Babai nearest-plane + `[-2, 2]^d` enumeration across `b in {10, 12, 14, 16, 18}` (`80` lifts/cell, `3,200` lifts total) `[pcc:unverified]`.

| Field `K` | `d` | `f` | `h_abs` slope (theory `f/d`) | `h_K` slope (theory `f`) | `rel / f` | Bit slope vs `ln p` | Global `E(K)` | Mod-`p` non-triv (exp) | `z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Q(sqrt(-1))` | 2 | 1 | `0.4914` (`0.5000`) | `0.9828` (`1.0`) | `0.9828` | `1.3285` | `0/160` | `8` (`8.06`) | `-0.02` |
| `Q(sqrt(-1))` | 2 | 2 | `0.9970` (`1.0000`) | `1.9940` (`2.0`) | `0.9970` | `2.8486` | `0/160` | `0` (`0.01`) | `-0.01` |
| `Q(sqrt(-3))` | 2 | 1 | `0.5006` (`0.5000`) | `1.0012` (`1.0`) | `1.0012` | `1.4062` | `0/160` | `7` (`10.43`) | `-1.06` |
| `Q(sqrt(-3))` | 2 | 2 | `0.9928` (`1.0000`) | `1.9857` (`2.0`) | `0.9928` | `2.9390` | `0/160` | `0` (`0.01`) | `-0.01` |
| `Q(sqrt(2))` | 2 | 1 | `0.4807` (`0.5000`) | `0.9613` (`1.0`) | `0.9613` | `1.4183` | `0/160` | `7` (`8.42`) | `-0.49` |
| `Q(sqrt(2))` | 2 | 2 | `0.9880` (`1.0000`) | `1.9759` (`2.0`) | `0.9880` | `2.9554` | `0/160` | `0` (`0.01`) | `-0.01` |
| `Q(2^{1/3})` | 3 | 1 | `0.3264` (`0.3333`) | `0.9793` (`1.0`) | `0.9793` | `1.3559` | `0/160` | `8` (`8.62`) | `-0.21` |
| `Q(2^{1/3})` | 3 | 2 | `0.6747` (`0.6667`) | `2.0242` (`2.0`) | `1.0121` | `2.9430` | `0/160` | `0` (`0.01`) | `-0.01` |

**Interpretation `[pcc:unverified]`:** While `h_abs` shrinks by `1/d` on split primes (`0.48..0.50` for `d = 2`, `0.33` for `d = 3`), the `d` coordinates multiply the Minkowski box volume back to `exp(h_K * r / 2) = exp(d * h_abs * r / 2)`, leaving relative height strictly invariant at `1.0 * log p` (`f = 1`) and doubling it to `2.0 * log p` on inert primes (`f = 2`, theoretical bit slope `2 / ln 2 = 2.8854` vs `1 / ln 2 = 1.4427` for `f = 1`) `[pcc:unverified]`. Planted dependent `E(K)` controls (`m = 3, 4`) passed `80/80` (`100.0%`), confirming exact LLL recovery and `E(K)` dependency detection `[pcc:unverified]`.

## 3. Panel 2: Prop 4 & Round 7–8 `r = 6..12` & Reused-Mask Xedni Audit

Across `8b, 10b, 12b, 14b` (`8` fresh prime-order curves disjoint from Panel 1), we audited `768` honest trials (`4` rungs × `6` ranks × `2` mask schedules × `16` trials), `30` planted rank-deficient controls (`r in {9, 10, 12}`), and `256` matched cold `W = 16` Pollard rho / A-A solves (`256/256` verified, `0` A/A drift; mean rho `ops30`: `29,271` at `8b`, `37,607` at `10b`, `47,228` at `12b`, `60,503` at `14b`) `[pcc:unverified]`.

| `r` | Schedule | Exact Cubic Fits | `log\|Delta\|` (`14b`) | `h / log\|Delta\|` (`14b`) | Mean `rho_raw` | Mean `rho_T3` | Global `E'(Q)` | Non-triv mod-`p` (exp) | `Xedni / Rho` (`8b..14b`) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `6` | `fresh_mask` | `64/64` | `799.1` | `0.08253` | `1.03*` | `1.03*` | `0` | `22` (`23.4`) | `1.84x..2.58x` |
| `6` | `reused_mask` | `64/64` | `789.9` | `0.08243` | `1.03` | `1.03` | `0` | `24` (`23.4`) | `1.76x..2.51x` |
| `7` | `fresh_mask` | `64/64` | `6126.6` | `0.01406` | `1.02` | `1.02` | `0` | `37` (`36.4`) | `5.00x..8.99x` |
| `7` | `reused_mask` | `64/64` | `6031.8` | `0.01400` | `1.02` | `1.02` | `0` | `40` (`36.4`) | `4.90x..8.90x` |
| `8` | `fresh_mask` | `64/64` | `14827.9` | `0.01398` | `1.01` | `1.01` | `0` | `48` (`47.5`) | `8.16x..15.51x` |
| `8` | `reused_mask` | `64/64` | `14808.0` | `0.01394` | `1.01` | `1.01` | `0` | `47` (`47.5`) | `8.04x..15.38x` |
| `9` | `fresh_mask` | `64/64` | `19792.1` | `0.01395` | `4.52` | `1.50` | `0` | `50` (`47.5`) | `8.21x..15.60x` |
| `9` | `reused_mask` | `64/64` | `19280.4` | `0.01396` | `4.51` | `1.50` | `0` | `49` (`47.5`) | `8.08x..15.46x` |
| `10` | `fresh_mask` | `0/64` | `137.9` (2-pt) | `0.02790` | `1.42*` | `1.42*` | `0` | `47` (`47.5`) | `1.53x..1.74x` |
| `10` | `reused_mask` | `0/64` | `132.4` (2-pt) | `0.02998` | `1.42` | `1.42` | `0` | `50` (`47.5`) | `1.36x..1.60x` |
| `12` | `fresh_mask` | `0/64` | `140.6` (2-pt) | `0.02747` | `1.44` | `1.44` | `0` | `46` (`47.5`) | `1.70x..2.03x` |
| `12` | `reused_mask` | `0/64` | `124.8` (2-pt) | `0.03209` | `1.44*` | `1.44*` | `0` | `47` (`47.5`) | `1.50x..1.84x` |

`*` Note `[pcc:unverified]`: Three individual trials with centered lift `x_i in {0, ±1}` had `h_naive(x_i) = 0`, clamped at `1e-6` in the raw JSON cell mean (`r = 6` fresh, `r = 10` fresh, `r = 12` reused); median non-degenerate `rho` is shown above (`1.03`, `1.42`, `1.44`) and raw cell means are preserved verbatim in `results/measurements.json`.

- **Planted rank-deficient positive controls (`r = 9, 10, 12`):** `10/10` at `r = 9`, `10/10` at `r = 10`, and `10/10` at `r = 12` (`30/30 = 100.0%`) triggered both plane-cubic rank drop (`rank < 10`) and exact `E'(Q)` dependency certification with `max |n_i| = 1 <= 2` `[pcc:unverified]`.
- **Fresh-mask vs reused-mask (`M = 20` pool):** Reusing pre-lifted masks yields indistinguishable non-trivial mod-`p` hit rates (`257/384` pooled across `8b..14b` vs `250/384` fresh-mask vs `249.8` generic expectation; `max z = 1.79` on `b >= 10`) and loses `1.36x..15.46x` to cold `W = 16` Pollard rho across every `(b, r)` cell `[pcc:unverified]`.

## 4. Panel 3: Concrete 256-Bit Silverman–Suzuki Rank-Growth Margin (`r = 2..32`)

Exact 256-bit margins (`T = 16` Mazur torsion) reproduce the Closure Note checker at `r = 2..9` within `0.05` bits and extend through `r = 32 = 256 / log2(256)` `[pcc:unverified]`:

| `r` | `rho_G` | Margin `C_sharp` (`T=16`) | Margin `C_lean` (`T=16`) | Prop 4 `R_min = X/lambda` (`log2`) | `u128` `[fl, cl]` for `sqrt(R)` | Weierstrass overdet (`r-5`) | Cubic overdet (`r-9`) | Petsche `sigma=1` gap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `1.109` | `+114.78 b` | `+111.82 b` | `5.32e36` (`122.00`) | `> 2^61` | `0` | `0` | `3.68e-21` |
| `4` | `1.148` | `+81.81 b` | `+67.14 b` | `1.15e18` (`60.00`) | `[1073741823, 1073741824]` | `0` | `0` | `6.79e-02` |
| `6` | `1.065` | `+18.09 b` | `-17.22 b` | `6.93e11` (`39.33`) | `[832254, 832255]` | `1` | `0` | `2.54e+05` |
| `7` | `1.065` | `-27.82 b` | `-76.00 b` | `1.16e10` (`33.43`) | `[107522, 107523]` | `2` | `0` | `2.75e+13` |
| `8` | `1.065` | `-83.54 b` | `-146.52 b` | `5.37e08` (`29.00`) | `[23169, 23170]` | `3` | `0` | `8.29e+13` |
| `9` | `1.065` | `-149.51 b` | `-229.18 b` | `4.93e07` (`25.56`) | `[7022, 7023]` | `4` | `0` | `1.14e+14` |
| `10` | `1.065` | `-226.06 b` | `-324.35 b` | `7.30e06` (`22.80`) | `[2701, 2702]` | `5` | `1` | `1.40e+14` |
| `12` | `1.065` | `-412.21 b` | `-553.46 b` | `4.16e05` (`18.66`) | `[644, 645]` | `7` | `3` | `2.02e+14` |
| `16` | `1.065` | `-923.90 b` | `-1184.03 b` | `1.15e04` (`13.49`) | `[107, 108]` | `11` | `7` | `3.59e+14` |
| `24` | `1.065` | `-2548.97 b` | `-3124.18 b` | `3.05e02` (`8.25`) | `[17, 18]` | `19` | `15` | `5.61e+14` |
| `32` | `1.065` | `-5038.06 b` | `-6071.76 b` | `4.67e01` (`5.55`) | `[6, 7]` | `27` | `23` | `5.61e+14` |

**Structural Obstruction `[pcc:unverified]`:** Every rank `s <= 9` that can be linearly fitted by a plane cubic requires super-polynomial height ratio `X / lambda >= 4.93e7` (`2^{25.56}`) to pack `2^{128}` points, whereas the first polynomial-height Silverman–Suzuki rank `s = 32` (`X / lambda = 46.73`, `sqrt(R) in (6, 7]`) is strictly overdetermined by `27` Weierstrass equations and `23` plane-cubic equations — forcing a high-degree Diophantine lift problem equivalent in hardness to the underlying ECDLP `[pcc:unverified]`.

## 5. Panel 4: Core Lean 4 Formalization & Independent Verification Receipts

- **Lean 4 (`lean/NfXedniGrowingRank.lean`, `leanprover/lean4:v4.34.1`):** `40` kernel-checked theorems, `0 sorry`, zero external dependencies, standard axioms only (`propext`, `Classical.choice`, `Quot.sound` or no axioms) `[pcc:unverified]`:
  - *Section 1 (`11` theorems):* `relative_height_eq_degree_mul_abs`, `ideal_norm_ge_prime`, `ideal_norm_strict_gt_inert`, `inert_square_ge_double`, `minkowski_dim_cancellation`, `relative_height_ge_base`, `relative_height_strict_gt_inert`, `height_ball_volume_invariance`, `height_ball_volume_ge_base`, `inert_volume_strict_blowup`, `quadratic_cubic_bit_conservation`.
  - *Section 2 (`12` theorems):* `plane_cubic_monomial_count`, `short_weierstrass_overdetermined`, `long_weierstrass_overdetermined`, `long_weierstrass_overdet_values`, `plane_cubic_overdetermined`, `plane_cubic_overdet_values`, `silverman_suzuki_256_exceeds_linear_ceilings`, `silverman_suzuki_asymptotic_exceeds_cubic`, `t3_left_inv`, `t3_right_inv`, `t3_tail_inv`, `t3_det_one`.
  - *Section 3 (`7` theorems):* `reused_pool_m20_subset_counts`, `reused_mask_distinct_lifts_le_pool`, `reused_mask_union_bound`, `reused_mask_e2e_cost_exceeds_rho`, `fresh_mask_e2e_cost_exceeds_rho`, `sa05b_global_subtraction`, `reused_mask_duplicate_zero_denom`.
  - *Section 4 (`10` theorems):* `mazur_torsion_mul_le`, `mazur_coeff_box_le`, `lemma3_box_monotone`, `silverman_suzuki_256_s2_fails`, `silverman_suzuki_256_s6_fails`, `silverman_suzuki_256_s9_fails`, `silverman_suzuki_256_s12_fails`, `silverman_suzuki_256_s32_threshold_bracket`, `silverman_suzuki_packing_monotone_rank`, `silverman_suzuki_256_joint_obstruction`.
- **Reproducibility & Audit Receipts `[pcc:unverified]`:**
  - Raw artifact: `research/prime_field_nf_xedni_growing_rank_20261225/results/measurements.json` (`sha256: 3403efc9007486b1c64f91289e38616790eb325ac5c51e0e90c8bdb020ffbbfc`, `46 KiB`).
  - Benchmark record: `benchmarks/records/20261225T1544Z-nf-xedni-growing-rank-20261225.json` (`commit_dirty: false`, `status: measured`, wall `18.176 s`).
  - Otto ledger: `research/prime_field_nf_xedni_growing_rank_20261225/otto_lab/ledger.jsonl` (`otto audit --reverify` exit `0`, status `accept`).
- **Scope & Limitations `[pcc:unverified]`:** Panel 1 tests four class-number-1 monogenic fields (`d in {2, 3}`, `10b..18b`) and does not test curves with everywhere good reduction over higher-degree number fields. Panel 2 empirically tests `8b..14b` and `r <= 12`; an unconditional 256-bit proof for `r >= 7` still requires a construction-specific canonical-height lower bound (Lang-type) closing Petsche's `10^{13}` gap, while Silverman–Suzuki `s = 32` remains unconditionally blocked from linear Weierstrass/cubic fitting by overdetermination and from non-linear lifting by ECDLP circularity.
