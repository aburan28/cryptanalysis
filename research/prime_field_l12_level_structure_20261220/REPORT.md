# Experiment L12: Level-Structure Congruence Test for Arity-3 Decomposability (`L12-LEVEL-STRUCTURE-20261220`)

- **Study ID:** `L12-LEVEL-STRUCTURE-20261220`
- **Branch:** `research/prime-l12-level-structure-20261220`
- **Protocol & Predictions (frozen before coding):** [PROTOCOL.md](PROTOCOL.md), [PREDICTIONS.md](PREDICTIONS.md), [SEEDS.json](SEEDS.json)
- **Standing:** Public synthetic toy prime-order curves only (`p in {100003, 131071}`). Every empirical count, chi-square statistic, and p-value carries `[pcc:unverified]`. No `PCC-*` identifier is minted.

## 1. Executive Verdict

**Verdict: CLOSED (Null / Independence Confirmed; Falsifier Did Not Fire)** `[pcc:unverified]`.

Across all `M = 56` primary chi-square tests (`4` ordinary prime-order curves over `p in {100003, 131071}` × `14` mod-`N_div` reduction and division-polynomial features for `N_div in {3, 5, 7}`, `4,000` distinct non-identity targets per curve, `1,000` permutations per test):

- **P1 (Supported):** `0 / 56` tests deviate from independence at Bonferroni-corrected `p_bonf < 0.01` (`min_p_raw = 0.005335`, `min_p_bonf = 0.298752`, `min_p_perm = 0.003996`, `min_p_perm_bonf = 0.223776`, `max_chi2 = 52.4935` at `df = 48`) `[pcc:unverified]`.
- **P2 (Supported — Power Confirmed):** Replacing `1_{S_3}(R)` by the planted mod-3 parity predicate `1_{x(R) mod 3 == 0}` on the exact same `4,000` targets per curve produces `chi2 = 4000.0` (`df = 8`, `p_chi2 < 1e-300 < 1e-6`, `p_perm = 0.000999`) on `4 / 4` curves `[pcc:unverified]`.
- **P3 (Supported — Calibration & Verification):**
  - Exact division polynomials `psi_3, psi_5, psi_7` pass exhaustive unit verification against `[3]P = O`, `[5]P = O`, `[7]P = O` on small prime-field curves with `0` mismatches (`6 / 6` Rust unit tests pass, `cargo clippy --all-targets -- -D warnings` clean) `[pcc:unverified]`.
  - Meet-in-the-middle `S_3` oracle matches exhaustive triple enumeration with `0` mismatches `[pcc:unverified]`.
  - Otto harness (`otto_lab`, 30 runs across `baseline`, `aa`, `planted_ctrl`) returns `outcome = supported` (`aa` negative control effect `-61,853 ppm` = `-6.19%`, inside `±15%` band; `planted_ctrl` effect `+47,551,668 ppm` = `+4755%`, `8` Bonferroni triggers on `10 / 10` seeds; `0` Bonferroni triggers on `10 / 10` baseline seeds) and `otto audit` passes (`33` entries, chain intact, every decision re-derived) `[pcc:unverified]`.
  - Core Lean 4 proof `lean/LevelStructure.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies) compiles with `0 sorry` and **zero axioms** (`four_y_sq_mul_xDouble_sub_x`, `xDouble_eq_x_iff_psi3_eq_zero`, `double_eq_neg_of_psi3_eq_zero`) `[pcc:unverified]`.
- **Falsifier:** Did **not** fire (`falsifier_fired = false`; `0` curves triggered Bonferroni significance) `[pcc:unverified]`.

## 2. Selected Curves and Factor Base Coverage

Deterministic selection of the two smallest `b >= 1` per prime `p in {100003, 131071}` for `E: y^2 = x^3 + 3x + b` with prime order `r != p` (`[pcc:unverified]`):

| Curve ID | `p` | `b` | Group order `r` | `B = floor(r^{1/3})` | `|V| = 2B` | `|S_2|` | `S_3` hits / 4000 | `S_3` rate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `E0_p100003_b13` | 100003 | 13 | 100519 | 46 | 92 | 4163 | 2858 | 0.714500 |
| `E1_p100003_b17` | 100003 | 17 | 99907 | 46 | 92 | 4159 | 2913 | 0.728250 |
| `E2_p131071_b2` | 131071 | 2 | 131321 | 50 | 100 | 4929 | 2892 | 0.723000 |
| `E3_p131071_b23` | 131071 | 23 | 131731 | 50 | 100 | 4899 | 2848 | 0.712000 |

## 3. Summary of Primary Chi-Square Results (`M = 56` Tests)

Across all `56` tests (`14` per curve: `coord_mod_N`, `blift_mod_N`, `psi_fp_mod_N`, `psi_legendre` for `N_div in {3, 5, 7}`, plus `psi_z_mod_N` for `N_div in {5, 7}`; note `psi_3(x) mod 3 == -3^2 == 0 (mod 3)` identically for `a = 3`), the analytic chi-square p-values and 1,000-permutation empirical p-values closely track the uniform null distribution `[pcc:unverified]`.

### Smallest raw p-values (top 6 of 56 tests) `[pcc:unverified]`

| Curve ID | `N_div` | Feature | `chi2` | `df` | `p_chi2` | `p_perm` | `p_bonf` (`M=56`) |
|---|---:|---|---:|---:|---:|---:|---:|
| `E2_p131071_b2` | 3 | `psi_fp_mod_N` | 10.4670 | 2 | 0.005335 | 0.003996 | 0.298752 |
| `E2_p131071_b2` | 5 | `psi_legendre` | 4.4043 | 1 | 0.035847 | 0.040959 | 1.000000 |
| `E2_p131071_b2` | 5 | `psi_fp_mod_N` | 9.1849 | 4 | 0.056641 | 0.068931 | 1.000000 |
| `E0_p100003_b13` | 5 | `psi_z_mod_N` | 5.6413 | 2 | 0.059567 | 0.058941 | 1.000000 |
| `E1_p100003_b17` | 5 | `psi_legendre` | 3.3237 | 1 | 0.068286 | 0.078921 | 1.000000 |
| `E0_p100003_b13` | 5 | `blift_mod_N` | 8.2223 | 4 | 0.083766 | 0.083916 | 1.000000 |

Even the single lowest raw p-value (`p_chi2 = 0.005335` on `E2_p131071_b2`, `N_div = 3`, `psi_fp_mod_N`) yields `p_bonf = 0.298752` and shows no replication on the other three curves (`p_chi2 = 0.1752, 0.9664, 0.4971`) `[pcc:unverified]`.

### Controls Summary `[pcc:unverified]`

| Control | Scope | Key Statistic | Result |
|---|---|---|---|
| Planted positive control (`1_{x mod 3 == 0}` vs `coord_mod_3`) | 4 / 4 curves | `chi2 = 4000.0`, `df = 8`, `p_chi2 = 0.0`, `p_perm = 0.000999` | PASS (P2 met `[pcc:unverified]`) |
| Shuffled-label negative control | 4 / 4 curves (56 tests) | `min_p_chi2` in `[0.0202, 0.0694]`, `0` Bonferroni hits | PASS |
| Otto `aa` negative control (10 disjoint seeds) | 30 Otto runs | `sum_chi2_x1000`: `4,767,048` vs `4,489,368` (`-6.19%`, band `±15%`) | PASS (`otto audit` clean) |
| Otto `planted_ctrl` arm (10 seeds) | 30 Otto runs | `sum_chi2_x1000`: `217,966,309` (`+4755%`), `8/8` triggers/seed | PASS (`outcome=supported`) |

## 4. Formal Verification (`lean/LevelStructure.lean`)

`lean/LevelStructure.lean` proves over an arbitrary abstract `Field F` (zero external dependencies, `leanprover/lean4:v4.34.1`, `0 sorry`, **no axioms**) that for any affine point `(x, y)` on `y^2 = x^3 + A x + B` with `2 y != 0` (`[pcc:unverified]`):

1. `four_y_sq_mul_xDouble_sub_x`: `(2 y)^2 * (x([2]P) - x) = -psi_3(x)` where `psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2`.
2. `xDouble_eq_x_iff_psi3_eq_zero`: `x([2]P) = x <-> psi_3(x) = 0`.
3. `double_eq_neg_of_psi3_eq_zero`: `psi_3(x) = 0 -> x([2]P) = x /\ y([2]P) = -y` (i.e., `[2]P = -P`, characterizing affine 3-torsion `[3]P = O`).

## 5. Interpretation Limits

This study tests statistical independence between exact arity-3 small-`x` decomposability `1_{S_3}(R)` and mod-`{3, 5, 7}` canonical-lift / division-polynomial classes on four ordinary prime-order toy curves (`p in {100003, 131071}`). No sub-rho ECDLP algorithm or cryptographic-scale claim is made `[pcc:unverified]`.
