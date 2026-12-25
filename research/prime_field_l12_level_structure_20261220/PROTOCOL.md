# Protocol: Level-Structure Congruence Test for Arity-3 Decomposability (`L12-LEVEL-STRUCTURE-20261220`)

- **Study ID:** `L12-LEVEL-STRUCTURE-20261220`
- **Branch:** `research/prime-l12-level-structure-20261220`
- **Origin:** `L12` (`research/prime_field_open_leads_registry_20261217/EXPERIMENTS/L12.md`: classify `R` by its mod-`N_div` torsion / division-polynomial reduction pattern of the canonical lift; chi-square test of independence from `1_{S_3}` with Bonferroni correction).
- **Standing:** Public synthetic toy curves only (`p in {100003, 131071}`). Every empirical count, chi-square statistic, and p-value carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is built).

## 1. Research question

On ordinary non-special prime-order elliptic curves `E: y^2 = x^3 + 3x + b` over `F_p` (`p in {100003, 131071}`, 2 distinct curves per prime = 4 curves total), is arity-3 Semaev decomposability `1_{S_3}(R)` (with respect to the small-`x` negation-closed factor base `V` of `B = floor(r^{1/3})` x-coordinates, `|V| = 2B`) statistically independent of the mod-`N_div` (`N_div in {3, 5, 7}`) reduction and division-polynomial classes of the canonical lift `(E_lift, R_lift)` to `Z`?

## 2. Frozen curve selection and factor base

- **Primes:** `p in {100003, 131071}`.
- **Curve selection rule (deterministic):** For each prime `p`, scan `b = 1, 2, 3, ...` and select the first 2 values of `b` such that:
  1. `4 * 3^3 + 27 * b^2 != 0 (mod p)` (nonsingular, `j != 0, 1728` automatically since `a = 3` and `b >= 1`),
  2. `r = #E(F_p)` is prime, and
  3. `r != p` (ordinary, non-anomalous).
- **Factor base `V`:** Let `B = floor(r^{1/3})`. Collect the first `B` non-negative integers `x in {0, 1, ..., p - 1}` for which `x^3 + 3x + b` is a non-zero quadratic residue mod `p`, and include both affine points `(x, y)` and `(x, p - y)` in `V` (`|V| = 2B`, negation-closed).
- **Exact `S_3` decomposability oracle:** `1_{S_3}(R) = 1` iff there exist `P_1, P_2, P_3 in V` such that `P_1 + P_2 + P_3 = R` on `E(F_p)`. Evaluated exactly via meet-in-the-middle (`S_2 = {P_1 + P_2 : P_1, P_2 in V}`, checking `exists P_3 in V` with `R - P_3 in S_2`), cross-checked by unit tests against brute-force triple enumeration on small curves.
- **Sample size:** `N = 4,000` distinct non-identity affine targets `R in E(F_p) \ {O}` per curve, sampled deterministically from `SEEDS.json` (`root_seed = 2026122012`).

## 3. Mod-`N_div` reduction and division-polynomial features (`N_div in {3, 5, 7}`)

For each sampled target `R = (x, y)` with canonical integer representatives `x, y in {0, ..., p - 1}`, `a = 3`, `b in {1, ..., p - 1}`, and canonical curve lift `b_lift(R) = y^2 - x^3 - a x in Z` (satisfying `b_lift(R) == b (mod p)`), we test the following feature maps for each `N_div in {3, 5, 7}`:

1. **`coord_mod_N`:** `(x mod N_div, y mod N_div)` (`N_div^2` classes: `9, 25, 49`), recording `(a mod N_div, b mod N_div)` as curve metadata.
2. **`blift_mod_N`:** `b_lift(R) mod N_div` (`N_div` classes: `3, 5, 7`).
3. **`psi_fp_mod_N`:** `(psi_{N_div}(x) mod p) mod N_div` (`N_div` classes: `3, 5, 7`), where `psi_N` is the exact `N`-division polynomial evaluated in `F_p` and lifted canonically to `{0, ..., p - 1}`.
4. **`psi_legendre`:** Legendre symbol `chi_p(psi_{N_div}(x)) in {-1, 0, +1}` (2 active classes `{-1, +1}` when `N_div` does not divide `r`).
5. **`psi_z_mod_N` (for `N_div in {5, 7}`):** `psi_{N_div}(x; a, b) mod N_div` evaluated directly in `Z / N_div Z` (`N_div` classes). For `N_div = 3`, `psi_3(x) = 3 x^4 + 6 a x^2 + 12 b x - a^2 == -a^2 == 0 (mod 3)` identically for `a = 3` (`df = 0`), so it is algebraically constant and excluded from chi-square testing.

This yields `4 curves * (3 * 4 + 2) = 56` primary chi-square tests.

## 4. Statistical test, Bonferroni correction, and controls

- **Pearson chi-square:** For each `K x 2` contingency table (non-empty feature classes vs `1_{S_3}(R) in {0, 1}`), compute `chi2 = sum (O - E)^2 / E` with `df = K - 1`.
- **Analytic p-value:** Exact upper-tail `p_chi2 = Q(df / 2, chi2 / 2)` via regularized upper incomplete gamma function.
- **Permutation null:** `1,000` seeded permutations of the `1_{S_3}` label vector per test, yielding empirical `p_perm = (1 + #{perm : chi2_perm >= chi2_obs}) / 1001`.
- **Bonferroni correction:** `p_bonf = min(1.0, M * p_chi2)` and `p_perm_bonf = min(1.0, M * p_perm)` over all `M = 56` tests.
- **Planted positive control:** Replace `1_{S_3}(R)` with the mod-3 parity predicate `1_{x(R) mod 3 == 0}` on the identical target samples; verify `p_chi2 < 1e-6` and `p_perm = 1 / 1001` on every curve, proving full statistical power.
- **Negative / A-A controls:** (a) Two distinct curves per prime; (b) shuffled-label null run in both the standalone binary and the Otto harness (`otto_lab`).
- **Division-polynomial unit verification:** Verify `psi_3(x(P)) == 0 <=> [3]P = O`, `psi_5(x(P)) == 0 <=> [5]P = O`, and `psi_7(x(P)) == 0 <=> [7]P = O` exhaustively on small prime-field curves with rational 3-, 5-, and 7-torsion.

## 5. Decision rule

- **Closure for tested family:** No `(curve, N_div, feature)` cell achieves Bonferroni-corrected `p_bonf < 0.01`, the planted positive control triggers `p < 1e-6` on all 4 curves, all unit tests and `otto audit` pass, and `lean/LevelStructure.lean` compiles with `0 sorry` and standard axioms only.
- **Open breakthrough lead (falsifier fired):** A Bonferroni-significant (`p_bonf < 0.01`) deviation in the same `(N_div, feature)` replicates on at least 2 curves; stop and report as an open breakthrough lead.

## 6. Lean obligation

`lean/LevelStructure.lean` (core Lean 4, `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only): prove that the 3-division polynomial `psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2` characterizes affine 3-torsion (`x([2]P) = x(P)` iff `psi_3(x) = 0`, and consequently `[2]P = -P`, whenever `2y != 0` on `y^2 = x^3 + A x + B`) `[pcc:unverified]`.
