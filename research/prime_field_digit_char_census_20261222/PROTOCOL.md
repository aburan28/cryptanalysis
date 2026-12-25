# Protocol: DIGIT-CHAR-CENSUS-20261222

- **Experiment ID:** `DIGIT-CHAR-CENSUS-20261222`
- **Directory:** `research/prime_field_digit_char_census_20261222/`
- **Lead / Idea:** `LEAD-EXO-coordinate-statistic-leakage` / `IDEA-20260921-1ec106`
- **Status:** Frozen prior to implementation and measurement.
- **Evidence policy:** All empirical claims in markdown and PR descriptions carry `[pcc:unverified]`. Zero `PCC-*` IDs are minted in this experiment.

## 1. Scientific Question

Does any base-`b` digit-sum or digit-character statistic on affine coordinates of prime-order elliptic curves `E(F_p): y^2 = x^3 + a x + b` exhibit statistically significant transition correlation (`lambda`) under group addition `P -> P + Q`, doubling `P -> 2P`, `y`-coordinate addition, or `k`-step addition `P -> P + k Q` that also survives random `PGL_2(F_p)` Möbius re-embeddings of `P^1`?

## 2. Experimental Matrix

### 2.1 Prime-Order Curves
Four primes spanning a `64x` scale range:
- `p in {4099, 16411, 65537, 262147}`

For each prime `p`, the implementation deterministically selects:
1. A **primary** prime-order short Weierstrass curve `E_p: y^2 = x^3 + a x + b` with cofactor `1` (exact order `n = #E_p(F_p)` verified by full Legendre symbol summation and primality check `[pcc:unverified]`).
2. A **disjoint A/A replicate** prime-order curve `E_p': y^2 = x^3 + a' x + b'` with a distinct `j`-invariant (`j(E_p') != j(E_p)`), independent generator offset `Q'`, and independent RNG seed.

### 2.2 Bases
- `b in {2, 3, 5, 7, 10, 16}`

### 2.3 Digit-Character Families
Every character `chi: F_p -> R` is evaluated on integer representatives in `[0, p - 1]` and centered to zero sample mean on the evaluated set before computing Pearson correlation `r`:
1. `digit_sum_mod_m`: real character `Re(zeta_m^{s_b(x)}) = cos(2 pi (s_b(x) mod m) / m)` for `b in {2, 3, 5, 7, 10, 16}` and `m in {2, 3, 5}` (`18` series).
2. `popcount_parity`: Thue–Morse binary parity `(-1)^{s_2(x)}` (`1` series; base-independent, kept distinct for reporting).
3. `top_digit_char`: leading base-`b` digit `floor(x / b^{floor(log_b x)})` for `x > 0` (`0` for `x = 0`), centered (`6` series).
4. `low_digit_char`: trailing base-`b` digit `x mod b`, centered (`6` series).
5. `weighted_alt_sum`: alternating base-`b` digit sum `sum_i (-1)^i d_i(x) mod (b + 1)` mapped to `cos(2 pi a_b(x) / (b + 1))` (`6` series).

Total distinct character series per `(prime, transition)`: `37`.

### 2.4 Transitions
For each curve and deterministic non-trivial offset `Q = k_0 G`:
1. `add_q_x`: `(x(P), x(P + Q))`
2. `dbl_x`: `(x(P), x(2P))`
3. `add_q_y`: `(y(P), y(P + Q))`
4. `step2_x`: `(x(P), x(P + 2Q))`
5. `step3_x`: `(x(P), x(P + 3Q))`
6. `step5_x`: `(x(P), x(P + 5Q))`

Total primary cells per prime: `37 * 6 = 222`; across `4` primes: `M_tests = 888`.

### 2.5 Sampling Budget
- `p in {4099, 16411}`: full-group census (all affine points `P` such that both endpoints are affine).
- `p in {65537, 262147}`: deterministic `N = 16384`-point walk `P_i = (start + i * stride) G` using distinct coprime strides per curve.

## 3. Statistics, Null Model, and `PGL_2(F_p)`-Stability

For each cell `(p, family, base, param, transition)`:
1. **Transition bias:** `lambda_0 = |corr(chi(u), chi(v))|`, where `corr` is exact Pearson correlation over valid pairs.
2. **`PGL_2`-orbit-matched permutation null:** `N_perm = 50` deterministic Fisher–Yates permutations of the target vector `chi(v)` on the exact same valid point orbit.
   - Empirical null mean `mu_null` and sample standard deviation `sigma_null`.
   - Empirical `z`-score: `z = (lambda_0 - mu_null) / max(sigma_null, 1e-12)`.
   - Two-sided permutation `p`-value: `p_perm = (1 + #{|r_perm| >= lambda_0}) / (1 + N_perm)`.
   - Normal-tail `p`-value: `p_gauss = erfc(|z| / sqrt(2))` with Bonferroni correction `p_gauss_bonf = min(1.0, p_gauss * M_tests)`.
3. **`PGL_2(F_p)`-stability:** `N_mobius = 16` deterministic random invertible Möbius transforms `phi_j(x) = (alpha_j x + beta_j) / (gamma_j x + delta_j)` with `alpha_j delta_j - beta_j gamma_j != 0 mod p` (poles skipped).
   - `lambda_j = |corr(chi(phi_j(u)), chi(phi_j(v)))|`.
   - `pgl2_mean_lambda = (1 / 16) * sum_j lambda_j`.
   - `pgl2_stability = pgl2_mean_lambda / max(lambda_0, 1e-12)` (also report `pgl2_frac_ge_half = #{lambda_j >= 0.50 * lambda_0} / 16`).

## 4. Controls

1. **Planted `PGL_2`-invariant positive control (`planted_pgl2_inv`):** A synthetic coordinate sequence where each pair `(u_i, v_i)` satisfies `v_i = u_i` with probability `0.75` and a random affine coordinate otherwise. Because equality `u = v` is strictly preserved by every `phi in PGL_2(F_p)`, the census instrument must detect `lambda_0 >= 0.40`, `z >= 20`, and `pgl2_stability >= 0.80` across digit characters.
2. **Planted coordinate-fragile control (`planted_fragile`):** A synthetic low-bit-preserving transition `v_i = u_i XOR 2` (or `u_i + 2` when `>= p`) evaluated with `popcount_parity` and `low_digit_char` (base `2`). This must yield high `lambda_0` and high `z` under identity coordinates, yet collapse under random Möbius re-embeddings (`pgl2_stability < 0.50`).
3. **A/A replicate control:** Full replication of all `888` cells on disjoint prime-order curves `E_p'` with distinct `j`-invariants and independent seeds.

## 5. Pre-Registered Falsifier

The null hypothesis of coordinate-statistic independence is **falsified** if any digit-character statistic `(family, base, param, transition)` replicates across **`>= 2` primes `p >= 16411`** with:
1. `|z| >= 4.0` (with Bonferroni-adjusted `p_gauss_bonf < 0.05` reported alongside strict `z_crit`), **AND**
2. `pgl2_stability >= 0.50` (correlation surviving random Möbius re-embedding of `P^1`).

We also record the stricter Bonferroni threshold (`p_gauss_bonf < 0.05` corresponds to `|z| >= 4.036` at `M_tests = 888`) and check whether any cell clears it.

## 6. Verification Artifacts

- Zero-dependency Rust crate (`#![forbid(unsafe_code)]`) in `native/`.
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proof in `lean/DigitCharNull.lean` with `0 sorry` and standard axioms only, formalizing affine shift non-invariance of base-`2` digit sum / parity and zero-mean orthogonality of balanced `{-1, +1}` characters.
- `benchrec.py` closed `measured` record with `commit_dirty: false`.
- `otto_lab/` passing `otto audit --reverify` exit `0`.
- `REPORT.md`, `REPORT.svg`, `REPORT.pdf` (each `< 64 KiB`), `lint-prose: 0`.
