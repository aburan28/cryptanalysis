# Protocol: SAME-FIELD-FP-PRYM-GLUING-20261222

Date: 2026-12-22
Branch: `research/prime-same-field-fp-prym-20261222`
Directory: `research/prime_field_same_field_fp_prym_20261222/`
Status: **FROZEN** before implementation and measurement.

## 1. Scientific Question & Critical Distinction from Prior PRs

Prior PRs (`#3230`, `#3270`, `#3286`–`#3289`, `#3347`–`#3349`, `#3354`, `#3355`, `#3359`) studied **extension-field Weil restrictions and covers `E / F_{q^n} -> Jac(C / F_q)`** (`n >= 2`), where a base-field factor base of size `O(q) = O(N^{1/n})` enjoys constant-degree splitting over `F_q`.

Here we work **strictly over the prime field `F_p` itself (`n = 1`)**: given an ordinary (`j != 0, 1728`, `t_E != 0 mod p`) target elliptic curve **`E / F_p`** with large prime-order subgroup `⟨G⟩ ⊂ E(F_p)` of prime order `r`, we embed `E(F_p)` into higher-genus Jacobians **`Jac(C / F_p)` (`g = 2` and `g = 3`) over the SAME prime field `F_p`** via algebraic correspondences, Howe–Leprévost–Poonen `(2,2)`-gluing, and Ciani `(2,2,2)` split plane-quartic Prym covers. On the **identical** blind discrete-log instances `(E / F_p, G, r, Q = [x]G)` across `p in {8191, 32771, 131071, 524287}` (`13, 15, 17, 19` bits), we test whether **same-field Jacobian Mumford divisor smoothness (`g = 2`)** or **Diem `P^2(F_p)` secant-line intersections projected via `pi_* : Div^0(Q_3) -> E(F_p)` (`g = 3`)** ever achieve sub-`sqrt(p)` scaling (`< 0.50`) or beat engineered `E(F_p)` `m = 5` index calculus and `cyclefree_pollard_rho` (`W = 16`).

## 2. Matched Test Curves over `F_p` (`13, 15, 17, 19` bits)

At each prime `p`, the smooth Ciani plane quartic `Q_3 : a X^4 + b Y^4 + c Z^4 + d X^2 Y^2 + e Y^2 Z^2 + f Z^2 X^2 = 0` over `F_p` (`a = b = c = 1`, `A_4 = d^2 - 4ab` QNR in `F_p`, `A_0 = f^2 - 4ac = s_0^2` QR in `F_p`) has three smooth ordinary non-special (`j != 0, 1728`) elliptic quotients `E = Q_3 / <sigma_X>`, `E' = Q_3 / <sigma_Y>`, `E'' = Q_3 / <sigma_Z>`. The **exact same** target curve `E : y^2 = x^3 + A x + B` (`#E(F_p) = 2 r`, `r` prime) is simultaneously `(2,2)`-glued over `F_p` via Howe–Leprévost–Poonen (`x_0 in F_p, lambda = 1`) to a smooth genus-2 curve `C_2 : Y^2 = a_6 X^6 + a_4 X^4 + a_2 X^2 + a_0` (`Jac(C_2) ~_{F_p} E'_{hlp} x E`) chosen so `#E'_{hlp}(F_p)` is ultra-smooth (`lpf <= 11`, including `#E'_{hlp} = 2^{15}` at `15` bits).

| Label | Bits | `p` | Ciani `Q_3` `(d, e, f, s_0)` | Target `E : y^2 = x^3 + Ax + B` | `r = #E/2` | `G` | HLP `x_0` | `#E'_{hlp}` (`lpf`) | `fb_k` | `dp` |
| --- | ---: | ---: | --- | --- | ---: | --- | ---: | --- | ---: | ---: |
| `c13` | 13 | `8191` | `(4, 15, 3, 7402)` | `A=7519, B=2304` (`j=5845, t=10`) | `4091` | `(4204, 1132)` | `60` | `8100` (`5`) | `26` | `3` |
| `c15` | 15 | `32771` | `(1, 22, 3, 29990)` | `A=19666, B=11710` (`j=15108, t=-214`) | `16493` | `(455, 12758)` | `63` | `32768` (`2`) | `51` | `4` |
| `c17` | 17 | `131071` | `(4, 12, 3, 82255)` | `A=130639, B=2816` (`j=60245, t=-54`) | `65563` | `(65554, 12286)` | `11` | `131250` (`7`) | `102` | `5` |
| `c19` | 19 | `524287` | `(3, 33, 5, 51836)` | `A=520399, B=474239` (`j=504465, t=-98`) | `262193` | `(436522, 505480)` | `164` | `523908` (`11`) | `205` | `5` |

## 3. Four Experimental Arms + Symmetry-Collapse Panel

All four arms run cold (zero precomputed advice across solves) on the exact same blind targets `Q = [x_secret]G` (`x_secret in [1, r - 1]`) and share exact `F_p` / `F_r` operation accounting with Montgomery batch inversion.

1. **`hlp_g2_prym` (Arm A — Same-Field Genus-2 HLP `(2,2)`-Gluing `E x E'_{hlp} ~ Jac(C_2 / F_p)`):**
   - Builds `C_2 / F_p` from `(E, x_0, lambda = 1)` with ultra-smooth auxiliary curve `E'_{hlp} / F_p`, plus a folded genus-2 factor base `B_2` of `4 k` points `(+-x_i, +-y_i) in C_2(F_p)` covering `k = fb_k` prime-subgroup `E(F_p)[r]` columns (`k / sqrt(r) <= 0.41 < 0.45`, strict Pure-IC regime) and an open-addressed flat `u64` pair table `(x_i + x_j, x_i x_j)` (`O(k^2)` entries).
   - Maps `R_j = [a_j]G + [b_j]Q in E(F_p)[r]` and auxiliary shifts `S_1 in E'_{hlp}(F_p)` to balanced degree-2 Mumford divisors `D = phi_1^*(S_1) + phi_2^*(R_j) = (u(X), v(X))` via `0`-inversion projective Cantor reduction and `W_batch = 128` Montgomery batch inversion.
   - Whenever `u(X) = (X - x_1)(X - x_2)` splits over `B_2`, projects onto `E(F_p)` via `phi_{2,*}` (`phi_{2,*}(phi_1^*(S_1)) = O_E` by `iota_1^*` anti-invariance, eliminating all `E'_{hlp}` unknowns!) to obtain `[2]R_j = phi_2(P_1) + phi_2(P_2)`, solving via incremental `SparseEchelon` mod `r`.
   - Unit tests additionally verify discriminant-matched HLP `(2,2)`-gluing on a strictly prime-order curve (`#E(F_p) = r`, `#E[2](F_p) = 1`, `0` `F_p`-roots) with a non-isomorphic auxiliary curve `E' / F_p` (`Delta_E * Delta_{E'} in (F_p^x)^2`).
2. **`ciani_g3_diem` (Arm B — Same-Field Genus-3 Split Plane Quartic `E x E' x E'' ~ Jac(Q_3 / F_p)` + Diem Secant-Line Sieve + `pi_*` Pushforward):**
   - Builds a `V_4`-closed genus-3 factor base `B_3 subset Q_3(F_p)` of `4 k` points projecting via `pi_X : Q_3 -> E` onto `k = fb_k` folded `E(F_p)[r]` columns (`k / sqrt(r) <= 0.41 < 0.45`) with **zero `E'` or `E''` columns**, and an open-addressed flat `u64` pair table on `X(B_3)`.
   - Lifts random `R_j = [a_j]G + [b_j]Q` to `P_R in Q_3(F_p)` (`pi_X(P_R) = R_j`) and sweeps **asymmetric / non-involutive Diem secant lines** `L = P_R P_B` (`P_B in B_3`, slope `m != 0`, intercept `c_0 != 0`, `x_B != +-x_R`), extracting the degree-2 residual quadratic `(s_{34}, p_{34})` by exact Vieta division with `W_batch = 128` Montgomery batch inversion.
   - Whenever `L cap Q_3 = P_R + P_B + P_3 + P_4` splits completely with `P_3, P_4 in B_3`, projects via `pi_{X,*} : Div^0(Q_3) -> E(F_p)` (`R_j + pi_X(P_B) + pi_X(P_3) + pi_X(P_4) = O_E`) into the `k`-column `SparseEchelon` system over `Z/rZ`.
   - **Symmetry-Collapse Diagnostic Panel (cf. PR `#3276`):** At every prime `p`, harvests secant-line intersections from involutive pencils (`sigma_X`-invariant `y = y_0`, `sigma_Y`-invariant `x = x_0`, `sigma_Z`-invariant `y = m x`) versus asymmetric non-involutive lines (`y = m x + c_0`, `m != 0, c_0 != 0`) and records `sym_surviving_rank` vs `asym_surviving_rank` mod `r`.
3. **`ec_m5_ic` (Arm C1 — Baseline Engineered `E(F_p)` `m = 5` `(3,2)`-MITM Index Calculus):**
   - Factor base `|B| = max(4, round(p^{1/5}))` on `E(F_p)[r]`, Montgomery-batched `(3,2)`-sum build (`BUILD_BATCH = 128`), packed flat `u64` open-addressed hash table, Montgomery-batched query EC additions (`FUSED_CHUNK = 128`), and `SparseEchelon` mod `r` (zero miss-collision cache).
4. **`cyclefree_pollard_rho` (Arm C2 — Baseline `O(1)`-Memory Cycle-Free Pollard Rho, `W = 16`):**
   - `32`-branch `r`-adding walk on `⟨G⟩`, `W = 16` simultaneous Montgomery-batched affine EC lanes, DP bit-mask `dp_bits`, deterministic fresh-offset restart on cycle cap.

## 4. Reproducibility, Streams & Charged Cost Model

- **Blind solves per cell:** `n_solves = 6` uniform random secrets `x_secret in [1, r - 1]` per `(curve, arm, stream)` across two independent streams `A` and `A'` (`12` pooled solves per `(curve, arm)`, `4 x 4 x 2 = 32` cells = `192` blind end-to-end solves total). Solvers receive only `(curve, G, r, Q)` and must return `x` with `[x]G == Q` (`100%` exact recovery required).
- **Charged operation count:** Every `F_p` and `F_r` multiplication (`fp_mul`, `fr_mul`), squaring (`fp_sqr`), and inversion (`fp_inv`, `fr_inv`) is counted across factor-base setup, table construction, relation trials, and linear algebra:
  `ops30 = (fp_mul + fr_mul) + fp_sqr + 30 * (fp_inv + fr_inv)`
  (Montgomery batch inversion of `m` nonzero elements charges `3 * (m - 1)` multiplications and `1` inversion).

## 5. Metrics

For every `(curve, arm, stream)` cell and pooled `(A + A')`:
1. `exact_recovery_rate` (must equal `1.000`).
2. `mean_ops30`, `median_ops30`, `mean_wall_ns`, `median_wall_ns`.
3. `mean_trials`, `mean_relations`, `empirical_smooth_prob = relations / trials`, and `pure_ic_fb_ratio = fb_cols / sqrt(r)`.
4. `ops30_ratio_vs_rho`, `wall_ratio_vs_rho`, `ops30_ratio_vs_m5`.
5. Local log-log scaling slopes `local_slope_13_15`, `local_slope_15_17`, `local_slope_17_19` (`d log(pooled_mean_ops30) / d log(p)`) and 4-point OLS slope `ols_slope_ops30_vs_p` across `p in {8191, 32771, 131071, 524287}`.
6. Symmetry-collapse panel metrics per prime: `sym_lines_tested`, `sym_split_lines`, `sym_surviving_rank`, `asym_lines_tested`, `asym_split_lines`, `asym_surviving_rank`, `fb_k`.

## 6. Pre-registered Numeric Falsifier

The hypothesis that same-field `F_p` higher-genus / Prym embeddings suffer a quadratic divisor-smoothness penalty and cannot beat `O(sqrt(p))` Pollard rho is **falsified** (`falsifier_triggered = true`) if and only if **either** `hlp_g2_prym` **or** `ciani_g3_diem` achieves on pooled `(Stream A + Stream A')`:

> 1. **`local_slope_17_19(arm) < 0.50`** (`d log(pooled_mean_ops30) / d log(p) < 0.50` between `c17` and `c19`), **AND**
> 2. **`pooled_mean_ops30(arm, c19) < pooled_mean_ops30(cyclefree_pollard_rho, c19)`** at `p = 524287`, **AND**
> 3. **`pooled_mean_wall_ns(arm, c19) < pooled_mean_wall_ns(cyclefree_pollard_rho, c19)`** at `p = 524287`, **AND**
> 4. **`exact_recovery_rate(arm) == 1.0`** (`100%` verified `[x]G == Q`).

## 7. Lean 4 Formalization Scope

`lean/SameFieldPrymGluing.lean` (zero-dependency core Lean 4 `v4.34.1`, `0 sorry`, standard axioms only) proves:
1. **Kani–Rosen `(2,2)` and `(2,2,2)` idempotent decompositions:** `[2]`-scaled projectors `P_+, P_-` on genus-2 bielliptic Jacobians (`P_+ + P_- = 2 * id`, `P_pm^2 = 2 * P_pm`, `P_+ o P_- = P_- o P_+ = 0`) and `Pi_1, Pi_2, Pi_3` on genus-3 Klein-four (`V_4`) split Jacobians with `x + sigma_1 x + sigma_2 x + sigma_3 x = 0` (`Pi_1 + Pi_2 + Pi_3 = 2 * id`, `Pi_i^2 = 2 * Pi_i`, `Pi_i o Pi_j = 0` for `i != j`).
2. **`pi_*` pushforward homomorphism & auxiliary-column elimination + involutive collapse:** `pi_*` preserves linear dependencies, annihilates `E' x E''` pullbacks so `E' x E''` columns vanish identically, and maps `sigma_Y`- / `sigma_Z`-invariant 4-point secant divisors `{P_1, sigma(P_1), P_2, sigma(P_2)}` (`pi_*(sigma P) = -pi_*(P)`) to `0` identically.
3. **Same-field Diem `g = 3` & HLP `g = 2` exponent bounds vs `O(sqrt(p))`:** exact minimax bounds `3 * max(2a, 2D - a) >= 4D` (`E >= 4/3` under `O(k^2)` table/LA), `max(a, 2D - a) >= D` (`E >= 1`, `Omega(p)` even for full-curve linear-cost Diem `g = 3` over `F_p`), contrast against `F_{q^n}` (`1/n < 1/2 <-> n >= 3`, failing at `n = 1`), and strict exponent ordering `1/2 < 4/5 < 1 < 4/3 < 3/2`.
