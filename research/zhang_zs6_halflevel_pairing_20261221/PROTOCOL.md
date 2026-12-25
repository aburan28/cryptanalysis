# Protocol: Two-Branch Carry-Coupled Radix-`B` Kernel Rank and Level-Collapse Audit (`ZS6-HALF-LEVEL-PAIRING`)

- **Study ID:** `ZS6-HALF-LEVEL-PAIRING` (`zhang_zs6_halflevel_pairing_20261221`)
- **Branch:** `research/zhang-zs6-halflevel-pairing-20261221`
- **Follows:** PR #2969 (`ZS-1a`, `H_min(B, 2) = Theta(B^2)` `[pcc:unverified]`), PR #2970 (`constant-map`, `c = 2 sqrt(e_node / rho)` when `e_out <= 2 e_node`, else `e_out / sqrt(rho (e_out - e_node))` `[pcc:unverified]`), and PR #2973 (`ZS-2`, closing `smooth-cutoffs` on uncorrelated scale-group instances at `nu = 2` `[pcc:unverified]`).
- **Standing:** Exact deterministic matrix-rank, finite-Fourier, and carry-transfer analysis of a published preprint's cost-model construction (`kzoacn/math`, 2026-12-16, Sections 4.1, 5.3-5.4, 6.1-6.3, 8.1-8.2, 10.4-10.5). No elliptic curve, no group operation, and no ECDLP target are evaluated. Every empirical number and fitted exponent carries `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research question and PR #2970 constant-map link

In K. Zhang's `L_q[1/2, sqrt(12)]` sphere-sum schedule (`T <= D* (Y^10 + Y^6 n^{d/2})`, `log2 Y = n / (kappa d)`, `rho = kappa nu`), PR #2970 derived the asymptotic constant map `[pcc:unverified]`:

```text
c = 2 sqrt(e_node / rho)                   if e_out <= 2 e_node,
c = e_out / sqrt(rho (e_out - e_node))     otherwise.
```

At the paper's baseline (`e_out = 10`, `e_node = 6 = 2 + 4`, `nu = 2`, `kappa = 1`, `rho = 2`), `c = 2 sqrt(6 / 2) = sqrt(12) = 3.4641` `[pcc:unverified]`. Although `Y = B^g` has only `g` radix-`B` digit levels (`val(u) = sum_{l=0}^{g-1} u_l B^l`), Proposition 8.1 introduces `2g` frequency axes (`N_f = P_0(B)^{2g} = Theta(B^{4g}) = Theta(Y^4)`, contributing `+4` to `e_node = 2 + 4 = 6`) because the nodal net recurrence and branch combinations track two coupled `g`-digit expansions `(u, v)` (`u + v` and `u - v`) `[pcc:unverified]`.

PR #2970 identified `fewer-levels` (`2g -> g`, dropping frequency tuples from `Y^4` to `Y^2` so `e_node: 6 -> 4`) as the sole surviving structural route to shrink the level factor after `ZS-1a` fixed the per-level period at `P_0(B) = Theta(B^2)` `[pcc:unverified]`:
- `fewer-levels` alone (`e_out = 10, e_node = 4, rho = 2`, where `e_out > 2 e_node` binds) lowers `c` from `3.4641` to `10 / sqrt(12) = 2.8868` `[pcc:unverified]`;
- `fewer-levels + ram-or-multitape` (`e_out = 8 <= 2 e_node = 8, e_node = 4, rho = 2`) lowers `c` to `2 sqrt(4 / 2) = sqrt(8) = 2.8284` `[pcc:unverified]`;
- `fewer-levels + smooth-cutoffs + ram-or-multitape` (`e_out = 8, e_node = 4, rho = 4`) would reach `c = 2.0000` (`2.0412` single-tape), though PR #2973 (`ZS-2`) closed `smooth-cutoffs` on uncorrelated instances `[pcc:unverified]`;
- Under `3^g` boundary-carry conditioning (`3^g P_0(B)^g = Theta((3 B^2)^g) = Theta(Y^{2 + log_B 3})` tuples), `e_node(B) = 4 + log_B 3` converges to `4` as `B -> infinity` (`log_B 3 -> 0`), yielding `c_ram(B) = sqrt(8 + 2 log_B 3) -> sqrt(8) = 2.8284` `[pcc:unverified]`.

We test directly in Rust across `A in {2, 3, 4}` (`B = A^2 + 1 in {5, 10, 17}`) and `g in {1, 2}` (`Y = B^g in {5, 10, 17, 25, 100, 289}`) whether the two-argument radix-`B` carry-coupled quadratic-congruence and sphere-cutoff kernel `K(u, v)` admits either (i) sub-exponential `(u, v)` rank `R_eps = O(Y^{<= 0.5})`, or (ii) exact `3^g` carry-conditioned reduction from `2g` frequency axes (`Y^4`) to `g` frequency axes (`Y^{2 + o(1)}`), or whether intra-level `2 u_l v_l` and cross-level `2 B^{l+m} u_l v_m` (`l != m`) terms + two-branch `(u + v, u - v)` coupling obstruct both reductions `[pcc:unverified]`.

## 2. Exact radix-`B` representation, parameter grid, and kernel arms

- **Parameter grid:** `A in {2, 3, 4}`, `B = A^2 + 1 in {5, 10, 17}`, `g in {1, 2}`, giving `6` exact `(B, g)` cells with `Y = B^g in {5, 10, 17, 25, 100, 289}` (`Y x Y` complex matrices up to `289 x 289`).
- **Balanced radix-`B` digits:** `D_B = {-floor(B / 2), ..., ceil(B / 2) - 1}` of exact size `|D_B| = B` (`[-2, 2]` at `B = 5`; `[-5, 4]` at `B = 10`; `[-8, 8]` at `B = 17`). Each `u = (u_0, ..., u_{g-1}) in D_B^g` maps bijectively to `val(u) = sum_{l=0}^{g-1} u_l B^l in [-floor(Y / 2), ceil(Y / 2) - 1]` with radix-`B` squared norm `||u||_B^2 = sum_{l=0}^{g-1} u_l^2 <= J_max(B, g) := g floor(B / 2)^2`.
- **Exact radix-`B` carry chain:** For `(u, v) in D_B^g x D_B^g`, define `c_{-1} = 0` and recursively at `l = 0, ..., g - 1` let `(d_l, c_l)` be the unique pair with `d_l in D_B` and `u_l + v_l + c_{l-1} = d_l + B c_l`. Because `u_l + v_l + c_{l-1}` lies in `[-2 floor(B / 2) - 1, 2 ceil(B / 2) - 1]`, every carry satisfies `c_l in {-1, 0, +1}` identically (`3^g` states total) and `val(u) + val(v) = sum_{l=0}^{g-1} d_l B^l + c_{g-1} B^g`.
- **Seeded frequencies and cutoffs (`SEEDS.json`):** For each replicate seed `s` and cell `(B, g)`, `SplitMix64` selects:
  1. Prime modulus `M in (2 Y^2, 4 Y^2)` and coprime integer frequency `a in {1, ..., M - 1}` with fractional multiplier `theta = (2 a mod M) / M in [0.15, 0.85]` away from `{0, 1/2, 1}` (representing generic congruence DFT modes `exp(2 pi i a ((val(u) + val(v))^2 mod M) / M) = exp(2 pi i a (val(u) + val(v))^2 / M)`), plus a distinct second branch frequency `a_2` (`theta_2 in [0.15, 0.85]`, `|theta_2 - theta| >= 0.15`);
  2. Wrapped per-level period modulus `M_wrap = P_0(B) = 8 (floor(4 B^2 / 3) + 1) in {272, 1072, 3088}` with seeded irrational phase `alpha_irr in [0.15, 0.85]` testing explicit modular wrap-around `exp(2 pi i alpha_irr ((val(u) + val(v))^2 mod M_wrap))`;
  3. Both full-box cutoff `J_box = 2 J_max(B, g)` (`1_{||u||_B^2 + ||v||_B^2 <= J_box} = 1` on `D_B^g x D_B^g`) and interior sphere cutoff `J_sph = J_max(B, g)` (cutting actively through the interior of `D_B^g x D_B^g`).

### Tested arms and controls (`Y x Y` complex matrices `K(u, v)`)

1. **Control Baseline (`full_rank_baseline` & `full_rank_aa`):** Unitary DFT matrix `U_Y(u, v) = exp(2 pi i idx(u) idx(v) / Y)` on `D_B^g x D_B^g` (`R_eps = Y`, `eta = 1.0000`).
2. **Arm A (`carry_free_polarized`, positive level-collapse control):**
   `K_polar(u, v) = exp(2 pi i (a / M) * sum_{l=0}^{g-1} ((u_l + v_l)^2 + (u_l - v_l)^2) / 2) * 1_{||u||_B^2 + ||v||_B^2 <= J} = exp(2 pi i (a / M) (||u||_B^2 + ||v||_B^2)) * 1_{||u||_B^2 + ||v||_B^2 <= J}`.
   Tests exact cancellation of `u_l v_l` cross-terms: rank `1` on `J_box` (`eta = 0.0000`), and exact factorization into `<= |N_{<= J_sph}(B, g)| <= 1 + g floor(B / 2)^2` rank-1 products `phi_{J_u}(u) psi_{J_u}(v)` on `J_sph` with `< 1e-12` Frobenius error.
3. **Control Smooth (`smooth_nonwrapping_control`, positive low-rank SVD calibration):**
   Non-modular bounded-aperture quadratic phase `K_smooth(u, v) = exp(2 pi i (val(u) + val(v))^2 / (8 Y^2))` on `D_B^g x D_B^g`, where `|(val(u) + val(v))^2 / (8 Y^2)| <= 1/8` forces Taylor/Slepian concentration `R_eps = O(log(1 / eps)) <= 15` (`eta <= 0.30`).
4. **Arm B (`carry_conditioned_digit_norm`, exact `3^g` carry-separation audit):**
   `K_digit(u, v) = exp(2 pi i (a / M) (||u + v||_B^2 mod M)) * 1_{||u||_B^2 + ||v||_B^2 <= J}` where `||u + v||_B^2 := sum_{l=0}^{g-1} d_l^2 + c_{g-1}^2` uses the true carry-coupled radix-`B` digits `d_l = (u + v)_l` without cross-level integer products `d_l d_m B^{l+m}`. We measure:
   - **(B1) Across-level Kronecker separation (`g = 2`):** Unfold `K_digit` into the `B^2 x B^2` level matrix `K_lvl((u_0, v_0), (u_1, v_1))` and verify exact reconstruction from `3` carry slices `c_0 in {-1, 0, +1}` on `J_box` (and `<= 3 (1 + 2 floor(B / 2)^2)` `(c_0, J_0)` slices on `J_sph`) with error `< 1e-12`, plus exact `(u, v)` rank-1 factorization in `<= 3^g |N_{<= J}(B, g)| (2 B - 1)^g` terms via `g`-level 1D DFT over `w_l = u_l + v_l` with error `< 1e-12`.
   - **(B2) Direct `(c, J_u)`-only rank-1 `(u, v)` test:** Compute the exact `(u, v)` SVD rank `R_eps` of `K_digit(u, v)` and the minimum Frobenius error of summing one optimal rank-1 `(u, v)` term `phi_{c, J_u}(u) psi_{c, J_u}(v)` per `(c, J_u)` slice (`<= 3^g |N_{<= J}(B, g)|` terms, without per-level DFT).
5. **Arm C (`carry_coupled_box`, Falsifier target) & Arm D (`carry_coupled_sphere`, joint sphere + quadratic congruence):**
   `K_box(u, v) = exp(2 pi i (a / M) ((val(u) + val(v))^2 mod M))` and `K_full(u, v) = K_box(u, v) * 1_{||u||_B^2 + ||v||_B^2 <= J_sph}` (plus wrapped irrational variant `K_wrap(u, v) = exp(2 pi i alpha_irr ((val(u) + val(v))^2 mod M_wrap)) * 1_{||u||_B^2 + ||v||_B^2 <= J_sph}`).
6. **Arm E (`two_branch_net_parallelogram`, Zhang Section 5.3/6.1 two-branch `(u + v, u - v)` congruence + weight-table kernel):**
   `K_net(u, v) = exp(2 pi i (a (val(u) + val(v))^2 + a_2 (val(u) - val(v))^2) / M) * W_6(u + v) W_6(u - v) * 1_{||u||_B^2 + ||v||_B^2 <= J_sph}`, where `W_6` applies exact Lemma 6.1 modular representation weights per radix-`B` digit of `u + v` and `u - v`, testing whether simultaneous `(u + v, u - v)` branch congruences can collapse from `2g` to `g` Fourier levels.

## 3. Exact SVD rank definition, regression, and Lean 4 obligation

- **Numerical rank `R_eps` (`eps = 1e-9`):** Computed in standalone zero-dependency Rust (`#![forbid(unsafe_code)]`) via exact Hermitian Jacobi eigendecomposition of the Gram matrix `G = K^* K` (cross-checked by reconstructing `sum_{r=1}^R sigma_r u_r v_r^*` directly against `K` in Frobenius norm). Primary `R_eps` is the count of singular values satisfying `sigma_r >= eps * sigma_1`; we also record Frobenius-tail rank `R_{eps, frob}` (`(sum_{r > R} sigma_r^2 / sum_r sigma_r^2)^{1/2} <= eps`).
- **Scaling exponent `eta` (`R_eps ~ Y^eta`):** Fitted across all `6` cells `(B, g) in {5, 10, 17} x {1, 2}` (`Y in {5, 10, 17, 25, 100, 289}`) via ordinary least squares `eta = Cov(ln Y, ln R_eps) / Var(ln Y)` (alongside separate `g = 1`, `g = 2`, and within-`g` fixed-effect `eta_fe` slopes).
- **Core Lean 4 (`lean/HalfLevelPolarization.lean`, `leanprover/lean4:v4.34.1`, zero deps, `0 sorry`, standard axioms only):**
  1. Algebraic polarization identity `2 * (u^2 + v^2) = (u + v)^2 + (u - v)^2` and multi-digit sum-of-squares polarization `2 * (normSq u + normSq v) = normSq (vecAdd u v) + normSq (vecSub u v)` over `Int`.
  2. Exact radix-`B` carry-transfer identity: if `u_l + v_l + c_in = d_l + B * c_out` across levels `l = 0, ..., g - 1`, then `sum_{l=0}^{g-1} (u_l + v_l) B^l = sum_{l=0}^{g-1} d_l B^l + c_top * B^g - c_0` (and with `c_0 = 0`, `val(u) + val(v) = val(d) + c_top * B^g`), plus exact carry confinement `c_out in {-1, 0, +1}` for all balanced radix-`B` digits (`B >= 2`) and the cross-level square expansion `(d_0 + B d_1)^2 = d_0^2 + B^2 d_1^2 + 2 B d_0 d_1`.
