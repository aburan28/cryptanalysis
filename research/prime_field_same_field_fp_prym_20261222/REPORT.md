# Report: SAME-FIELD-FP-PRYM-GLUING-20261222

Date: 2026-12-22
Branch: `research/prime-same-field-fp-prym-20261222`
Directory: `research/prime_field_same_field_fp_prym_20261222/`
Status: **Complete** (Otto-audited, Lean-4-proved, falsifier **NOT triggered** — same-field `F_p` quadratic smoothness obstruction confirmed `[pcc:unverified]`)

## 1. Executive Summary

Unlike prior extension-field Weil-restriction and cover studies (`E / F_{q^n} -> Jac(C / F_q)`, `n >= 2`, PRs `#3230`, `#3270`, `#3286`–`#3289`, `#3347`–`#3349`, `#3354`, `#3355`, `#3359`), this experiment works **strictly over the prime field `F_p` itself (`n = 1`)**. Across four ordinary (`j != 0, 1728`, `t_E != 0 mod p`) curves `E / F_p` at `p in {8191, 32771, 131071, 524287}` (`13, 15, 17, 19` bits, prime subgroup order `r = #E(F_p) / 2 in {4091, 16493, 65563, 262193}` `[pcc:unverified]`), we embedded the **identical** target curve `(E / F_p, G, r)` simultaneously into:

1. **Arm A (`hlp_g2_prym`):** a same-field genus-2 Howe–Leprévost–Poonen `(2,2)`-glued hyperelliptic Jacobian `Jac(C_2 / F_p) ~_{F_p} E'_{hlp} x E` chosen so `#E'_{hlp}(F_p)` is ultra-smooth (`lpf in {5, 2, 7, 11}`, including `32,768 = 2^{15}` at `15` bits `[pcc:unverified]`), using `0`-inversion projective Cantor reduction of `phi_1^*(S_1) + phi_2^*(R_j)` and `phi_{2,*}` Prym pushforward (`0` `E'_{hlp}` columns),
2. **Arm B (`ciani_g3_diem`):** a same-field genus-3 split Ciani plane quartic `Q_3 / F_p` (`Jac(Q_3 / F_p) ~_{F_p} E x E' x E''`) using Diem's `P^2(F_p)` asymmetric secant-line harvest and `pi_{X,*} : Div^0(Q_3) -> E(F_p)` pushforward (`0` `E' x E''` columns),
3. **Arm C1 (`ec_m5_ic`):** clean engineered `m = 5` `(3,2)`-MITM index calculus directly on `E(F_p)`, and
4. **Arm C2 (`cyclefree_pollard_rho`):** `W = 16` Montgomery-batched `32`-branch cycle-free distinguished-point Pollard rho on `E(F_p)`.

Headline empirical findings (`6` blind solves/cell × `2` streams `A, A'` = **`192` blind solves** in **`26.0275 s`** `[pcc:unverified]`):

- **Exact blind recovery:** **`192 / 192`** (`100.000%` `[pcc:unverified]`) returned `x` satisfying `[x]G == Q` across all `32` `(curve, arm, stream)` cells.
- **Pre-registered falsifier verdict:** **`FALSE` (NOT triggered)** `[pcc:unverified]`. Neither same-field higher-genus arm achieved `local_slope_17_19 < 0.50` nor beat `cyclefree_pollard_rho` at `p = 524,287` (`c19`):
  - `hlp_g2_prym`: `local_slope_17_19 = 0.7689` `[pcc:unverified]`, `4`-point `OLS = 0.9573` `[pcc:unverified]`; at `c19`, `88,466,718.4` vs `87,033.4` `ops30` (**`1,016.47x` slower than `rho`** and **`656.09x` slower than `m = 5` IC** `[pcc:unverified]`), `186.39 ms` vs `0.1617 ms` wall (**`1,153.07x` slower** `[pcc:unverified]`).
  - `ciani_g3_diem`: `local_slope_17_19 = 0.9842` `[pcc:unverified]`, `4`-point `OLS = 1.0614` `[pcc:unverified]`; at `c19`, `192,364,402.3` vs `87,033.4` `ops30` (**`2,210.24x` slower than `rho`** and **`1,426.61x` slower than `m = 5` IC** `[pcc:unverified]`), `508.55 ms` vs `0.1617 ms` wall (**`3,145.99x` slower** `[pcc:unverified]`).
- **`pi_*` pushforward symmetry collapse vs asymmetric rank restoration (cf. PR `#3276`):** Across `954` completely split involutive secant lines (`sigma_X`: `y = y_0`, `sigma_Y`: `x = x_0`, `sigma_Z`: `y = m x`), `pi_{X,*}` collapsed `100%` of equations to `0 == 0 mod r` (**`sym_surviving_rank = 0 / fb_k` on all `4 / 4` primes** `[pcc:unverified]`). Breaking `V_4` symmetry with asymmetric non-involutive secant lines `y = m x + c_0` (`m != 0, c_0 != 0`) restored **`asym_surviving_rank == fb_k` (`26/26, 51/51, 102/102, 205/205` = `100.0%` full `E`-column rank with `0` `E' x E''` columns)** on all `4 / 4` primes `[pcc:unverified]`.
- **Root-cause same-field obstruction:** Over `F_p` (`n = 1`), `#C_2(F_p) ~ p` and `#Q_3(F_p) ~ p` have no base subfield `F_q`. Under Pure-IC `k = fb_k ~ 0.40 sqrt(r)` (`max k / sqrt(r) = 0.4065 < 0.45` `[pcc:unverified]`), degree-2 residual polynomials split with probability `p_smooth = Theta(k^2 / p^2) = Theta(1 / p)`, decaying `76.6x` (`1.094e-4 -> 1.428e-6` `[pcc:unverified]`) on `g = 2` HLP and `44.3x` (`1.081e-4 -> 2.443e-6` `[pcc:unverified]`) on `g = 3` Ciani across the `64x` prime range `8191 -> 524287` `[pcc:unverified]`. Even with sparse-graph birthday cycle closing (`10.0`–`22.5` relations needed at `19` bits instead of `205` `[pcc:unverified]`), total cold cost remains `~ Theta(p^1) >> Theta(p^{1/2})`.

## 2. Pooled Empirical Results (Stream A + Stream A', `n = 12` blind solves/row)

| Curve (`p`, `r`) | Arm | `fb_cols` (`k/sqrt(r)`) | `mean_ops30` | `ops30/rho` | `ops30/m5` | Wall (`ms`) | `wall/rho` | `mean_trials` | `mean_rels` | `p_smooth` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `c13` (`8191`, `4091`) | `hlp_g2_prym` | `26` (`0.406`) `[pcc:unverified]` | `1,662,670.5` `[pcc:unverified]` | `32.54x` `[pcc:unverified]` | `76.00x` `[pcc:unverified]` | `3.061` `[pcc:unverified]` | `42.84x` `[pcc:unverified]` | `127,954.3` `[pcc:unverified]` | `14.00` `[pcc:unverified]` | `1.094e-4` `[pcc:unverified]` |
| `c13` (`8191`, `4091`) | `ciani_g3_diem` | `26` (`0.406`) `[pcc:unverified]` | `2,015,185.5` `[pcc:unverified]` | `39.43x` `[pcc:unverified]` | `92.11x` `[pcc:unverified]` | `4.646` `[pcc:unverified]` | `65.02x` `[pcc:unverified]` | `85,545.7` `[pcc:unverified]` | `9.25` `[pcc:unverified]` | `1.081e-4` `[pcc:unverified]` |
| `c13` (`8191`, `4091`) | `ec_m5_ic` | `6` (`0.094`) `[pcc:unverified]` | `21,878.6` `[pcc:unverified]` | `0.43x` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `0.057` `[pcc:unverified]` | `0.79x` `[pcc:unverified]` | `10.3` `[pcc:unverified]` | `75.75` `[pcc:unverified]` | `7.390e0` `[pcc:unverified]` |
| `c13` (`8191`, `4091`) | `cyclefree_pollard_rho` | `0` (`0.000`) `[pcc:unverified]` | `51,103.5` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `2.34x` `[pcc:unverified]` | `0.071` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `157.3` `[pcc:unverified]` | `18.58` `[pcc:unverified]` | `1.181e-1` `[pcc:unverified]` |
| `c15` (`32771`, `16493`) | `hlp_g2_prym` | `51` (`0.397`) `[pcc:unverified]` | `7,905,541.2` `[pcc:unverified]` | `126.57x` `[pcc:unverified]` | `241.07x` `[pcc:unverified]` | `15.838` `[pcc:unverified]` | `156.76x` `[pcc:unverified]` | `622,845.3` `[pcc:unverified]` | `15.17` `[pcc:unverified]` | `2.435e-5` `[pcc:unverified]` |
| `c15` (`32771`, `16493`) | `ciani_g3_diem` | `51` (`0.397`) `[pcc:unverified]` | `17,398,868.5` `[pcc:unverified]` | `278.56x` `[pcc:unverified]` | `530.57x` `[pcc:unverified]` | `42.855` `[pcc:unverified]` | `424.17x` `[pcc:unverified]` | `796,235.3` `[pcc:unverified]` | `8.25` `[pcc:unverified]` | `1.036e-5` `[pcc:unverified]` |
| `c15` (`32771`, `16493`) | `ec_m5_ic` | `8` (`0.062`) `[pcc:unverified]` | `32,792.9` `[pcc:unverified]` | `0.53x` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `0.116` `[pcc:unverified]` | `1.14x` `[pcc:unverified]` | `14.9` `[pcc:unverified]` | `90.83` `[pcc:unverified]` | `6.089e0` `[pcc:unverified]` |
| `c15` (`32771`, `16493`) | `cyclefree_pollard_rho` | `0` (`0.000`) `[pcc:unverified]` | `62,460.3` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `1.90x` `[pcc:unverified]` | `0.101` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `362.7` `[pcc:unverified]` | `17.17` `[pcc:unverified]` | `4.733e-2` `[pcc:unverified]` |
| `c17` (`131071`, `65563`) | `hlp_g2_prym` | `102` (`0.398`) `[pcc:unverified]` | `30,469,717.8` `[pcc:unverified]` | `412.52x` `[pcc:unverified]` | `440.35x` `[pcc:unverified]` | `60.597` `[pcc:unverified]` | `506.14x` `[pcc:unverified]` | `2,410,825.3` `[pcc:unverified]` | `20.83` `[pcc:unverified]` | `8.642e-6` `[pcc:unverified]` |
| `c17` (`131071`, `65563`) | `ciani_g3_diem` | `102` (`0.398`) `[pcc:unverified]` | `49,152,965.1` `[pcc:unverified]` | `665.47x` `[pcc:unverified]` | `710.36x` `[pcc:unverified]` | `121.540` `[pcc:unverified]` | `1,015.18x` `[pcc:unverified]` | `2,306,680.0` `[pcc:unverified]` | `19.75` `[pcc:unverified]` | `8.562e-6` `[pcc:unverified]` |
| `c17` (`131071`, `65563`) | `ec_m5_ic` | `11` (`0.043`) `[pcc:unverified]` | `69,194.9` `[pcc:unverified]` | `0.94x` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `0.192` `[pcc:unverified]` | `1.60x` `[pcc:unverified]` | `18.7` `[pcc:unverified]` | `108.50` `[pcc:unverified]` | `5.813e0` `[pcc:unverified]` |
| `c17` (`131071`, `65563`) | `cyclefree_pollard_rho` | `0` (`0.000`) `[pcc:unverified]` | `73,861.8` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `1.07x` `[pcc:unverified]` | `0.120` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `608.0` `[pcc:unverified]` | `17.58` `[pcc:unverified]` | `2.892e-2` `[pcc:unverified]` |
| `c19` (`524287`, `262193`) | `hlp_g2_prym` | `205` (`0.400`) `[pcc:unverified]` | `88,466,718.4` `[pcc:unverified]` | `1,016.47x` `[pcc:unverified]` | `656.09x` `[pcc:unverified]` | `186.393` `[pcc:unverified]` | `1,153.07x` `[pcc:unverified]` | `7,001,014.5` `[pcc:unverified]` | `10.00` `[pcc:unverified]` | `1.428e-6` `[pcc:unverified]` |
| `c19` (`524287`, `262193`) | `ciani_g3_diem` | `205` (`0.400`) `[pcc:unverified]` | `192,364,402.3` `[pcc:unverified]` | `2,210.24x` `[pcc:unverified]` | `1,426.61x` `[pcc:unverified]` | `508.550` `[pcc:unverified]` | `3,145.99x` `[pcc:unverified]` | `9,211,727.3` `[pcc:unverified]` | `22.50` `[pcc:unverified]` | `2.443e-6` `[pcc:unverified]` |
| `c19` (`524287`, `262193`) | `ec_m5_ic` | `14` (`0.027`) `[pcc:unverified]` | `134,839.9` `[pcc:unverified]` | `1.55x` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `0.512` `[pcc:unverified]` | `3.17x` `[pcc:unverified]` | `27.3` `[pcc:unverified]` | `145.58` `[pcc:unverified]` | `5.343e0` `[pcc:unverified]` |
| `c19` (`524287`, `262193`) | `cyclefree_pollard_rho` | `0` (`0.000`) `[pcc:unverified]` | `87,033.4` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `0.65x` `[pcc:unverified]` | `0.162` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | `1,021.3` `[pcc:unverified]` | `34.50` `[pcc:unverified]` | `3.378e-2` `[pcc:unverified]` |

## 3. Scaling Exponents & `pi_*` Symmetry-Collapse Panel

| Arm | `local_slope_13_15` | `local_slope_15_17` | `local_slope_17_19` | `4`-Point `OLS` Slope | `c19` `ops30 / rho` | Falsifier Triggered |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| `hlp_g2_prym` | `1.1245` `[pcc:unverified]` | `0.9733` `[pcc:unverified]` | `0.7689` `[pcc:unverified]` | `0.9573` `[pcc:unverified]` | `1,016.47x` `[pcc:unverified]` | `false` `[pcc:unverified]` |
| `ciani_g3_diem` | `1.5548` `[pcc:unverified]` | `0.7492` `[pcc:unverified]` | `0.9842` `[pcc:unverified]` | `1.0614` `[pcc:unverified]` | `2,210.24x` `[pcc:unverified]` | `false` `[pcc:unverified]` |
| `ec_m5_ic` | `0.2919` `[pcc:unverified]` | `0.5387` `[pcc:unverified]` | `0.4813` `[pcc:unverified]` | `0.4474` `[pcc:unverified]` | `1.55x` `[pcc:unverified]` | — |
| `cyclefree_pollard_rho` | `0.1447` `[pcc:unverified]` | `0.1210` `[pcc:unverified]` | `0.1184` `[pcc:unverified]` | `0.1273` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` | — |

*(Note: `cyclefree_pollard_rho` cold `ops30` includes the fixed `32`-branch + `16`-lane initialization overhead `~45k ops30` `[pcc:unverified]`; its pure walk steps grow `157.3 -> 362.7 -> 608.0 -> 1,021.3` with OLS exponent `0.448` `[pcc:unverified]`, approaching `0.50`.)*

| Curve (`p`) | `fb_k` (`0` `E'xE''` cols) | `sym_lines_tested` | `sym_split_lines` | `sym_surviving_rank` | `asym_lines_tested` | `asym_split_lines` | `asym_surviving_rank` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `c13` (`8191`) | `26` `[pcc:unverified]` | `566` `[pcc:unverified]` | `254` `[pcc:unverified]` | `0 / 26` `[pcc:unverified]` | `392,832` `[pcc:unverified]` | `59` `[pcc:unverified]` | `26 / 26` (`100%`) `[pcc:unverified]` |
| `c15` (`32771`) | `51` `[pcc:unverified]` | `860` `[pcc:unverified]` | `248` `[pcc:unverified]` | `0 / 51` `[pcc:unverified]` | `2,799,510` `[pcc:unverified]` | `107` `[pcc:unverified]` | `51 / 51` (`100%`) `[pcc:unverified]` |
| `c17` (`131071`) | `102` `[pcc:unverified]` | `1,437` `[pcc:unverified]` | `213` `[pcc:unverified]` | `0 / 102` `[pcc:unverified]` | `27,560,800` `[pcc:unverified]` | `274` `[pcc:unverified]` | `102 / 102` (`100%`) `[pcc:unverified]` |
| `c19` (`524287`) | `205` `[pcc:unverified]` | `2,699` `[pcc:unverified]` | `239` `[pcc:unverified]` | `0 / 205` `[pcc:unverified]` | `225,263,181` `[pcc:unverified]` | `574` `[pcc:unverified]` | `205 / 205` (`100%`) `[pcc:unverified]` |

## 4. Lean 4 Formalization (`lean/SameFieldPrymGluing.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` exit `0`, `0 sorry`, `19` proved theorems/lemmas, standard axioms only — `7 / 10` `#print axioms` checks use **zero axioms** `[pcc:unverified]`):

1. **Kani–Rosen `(2,2)` and `(2,2,2)` orthogonal decompositions:** `kani_rosen_g2_decomp`, `kani_rosen_g2_idem_plus`, `kani_rosen_g2_idem_minus`, `kani_rosen_g2_orth_minus_plus`, `kani_rosen_g2_orth_plus_minus`, `kani_rosen_g3_decomp`, `kani_rosen_g3_orth12`.
2. **`pi_*` pushforward homomorphism, auxiliary-column elimination & involutive collapse:** `pi_pushforward_list_hom`, `pi_pushforward_eliminates_aux_columns`, `involutive_secant_line_collapses`.
3. **Same-field `F_p` exponent bounds vs `O(sqrt(p))`:** `same_field_quadratic_smoothness_minimax` (`3 * max(2a, 2D - a) >= 4D`, `E >= 4/3`), `same_field_quadratic_smoothness_tight` (`E = 4/3` at `alpha = 2/3`), `same_field_diem_linear_la_floor` (`max(a, 2D - a) >= D`, i.e., `Omega(p)` even for full-curve Diem `g = 3` over `F_p`, strictly exceeding `D / 2`), and `extension_vs_same_field_diem` (`2 < n <-> 3 <= n`, failing at `n = 1`, with `1/2 < 4/5 < 1 < 4/3 < 3/2`).

## 5. Reproducibility & Artifacts

- **Frozen Commit 1 (`f8f886814b`):** `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, `docs/ACTIVE.md`.
- **Implementation Commit 2 (`e6d030ac40`):** `native/` (`#![forbid(unsafe_code)]`, zero deps, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release` `4/4` pass including `0`-`F_p`-root prime-order `#E(F_257) = 251` discriminant-matched HLP `(2,2)`-gluing `[pcc:unverified]`) and `lean/SameFieldPrymGluing.lean`.
- **Structured spec & measurements:** `experiment.yaml` (`crypto.experiment/v1`), `results/measurements.json`, closed clean-tree `benchrec` record, Otto ledger in `otto_lab/` (`otto audit --reverify` exit `0`, `accept`, `score: 192` `[pcc:unverified]`), and `REPORT.{svg,pdf}` (`< 64 KiB`). Zero `PCC-*` IDs minted.
