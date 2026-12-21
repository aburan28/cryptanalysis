# Protocol: Padé vs Lagrange Interpolation Node Degree of Zhang's Elliptic-Net Sphere Sums (`ZS4-PADE-NODE-DEGREE-20261221`)

- **Study ID:** `ZS4-PADE-NODE-DEGREE-20261221`
- **Branch:** `research/zhang-zs4-pade-nodes-20261221`
- **Origin:** Follow-up to PR #2964 (`Stage A` sphere-sum weight instrument), PR #2970 (`constant-map`), and PR #2973 (`ZS-2` scale-group refutation of `smooth-cutoffs`). After `ZS-2` closed the two-axis `smooth-cutoffs` routes on uncorrelated instances, every surviving option set in PR #2970 strictly below `sqrt(6)` (`fast-series + linear-degree-weight + tuple-pruning(Y)` at `c = 2.121` or `2.309`) requires the **`linear-degree-weight`** lever: dropping the Section 7.4 interpolation node count `N_0` from `Theta(Y^2)` to `Theta(Y)` (`e_node` reduced by `1`) `[pcc:unverified]`.
- **Standing:** Public synthetic prime-field Weierstrass deformation families only (`p in {1009, 4099, 16411}`). No curve security claim is made and no coordinate-input ECDLP solver is claimed; no `PCC-*` identifier is minted. Every empirical number, fitted slope, and claim carries `[pcc:unverified]`.

## 1. Research question

In K. Zhang's *Elliptic Curve Discrete Logarithms in L[1/2] Time* (December 2026 preprint), the local node-times-tuple term `Y^6 = N_0 * N_f` uses `N_0 <= D* Y^2` interpolation nodes (Section 7.4) because the elliptic-net division polynomials `W_v`, regularised weights `X_v` / `Omega(v)` (Section 3.5, 3.9), and net quotients `W(v+e) W(v-e) / W(v)^2 = x(P) - x([v]P)` at digit magnitude `|v| <= Y` have algebraic degree `Theta(Y^2)` in the deformation parameter `[pcc:unverified]`.

We test directly over the function field `F_p(t)` on deformed prime-field Weierstrass pencils

```
E_t : y^2 = x^3 + (A_0 + t) x + (B_0 + c t)
```

around `t = 0` for `p in {1009, 4099, 16411}` and net bounds `Y in {4, 6, 8, 12, 16, 24, 32}`:

1. What is the **exact reduced rational degree `(deg_num, deg_den)`** in `F_p(t)` of the elliptic-net sphere/ball sum `S_Y(t) = sum_{|v| <= Y} Omega_t(v)` under both Zhang's denominator-cleared regularised polynomial weight (Section 3.5 / 3.9 / Section 7 "interpolation before division") and the un-cleared rational elliptic-net quotient `W_t(v+1) W_t(v-1) / W_t(v)^2`?
2. Evaluating exclusively at smooth non-pole nodes **away from `t = 0`**, what is the **exact minimum Cauchy–Padé / Berlekamp–Massey rational evaluation count `N_pade(Y)`** versus **Lagrange polynomial evaluation count `N_poly(Y)`** required to recover `S_Y(0)` with `0` reconstruction error against direct `E_0` evaluation?
3. Does `N_pade(Y)` or `N_poly(Y)` grow at least quadratically (`Theta(Y^2)`, slope `>= 1.80`, refuting `linear-degree-weight` on `E_t`), or do cancellation and shared denominators let Padé rational reconstruction recover `S_Y(0)` in `O(Y)` nodes (slope `<= 1.25`) `[pcc:unverified]`?

## 2. Curve deformation families and experimental arms

For each prime `p in {1009, 4099, 16411}`, deterministic seeded search (`SEEDS.json`) selects two non-singular base curves `E_0: y^2 = x^3 + A_0 x + B_0` over `F_p` (`4 A_0^3 + 27 B_0^2 != 0 mod p`) with an affine base point `P_0 = (x_0, y_0) in E_0(F_p)` (`y_0 != 0`, `ord_{E_0}(P_0) > 64` so `[v]P_0 != O` and `W_0(v) != 0` for all `1 <= |v| <= 34`):

- **Replicate 0 (`section-preserving`, `c = -x_0 mod p`):** Because `(A_0 + t) x_0 + (B_0 - x_0 t) = A_0 x_0 + B_0`, the constant section `P_t = (x_0, y_0)` lies in `E_t(F_p[t])` identically for all `t`, specializing to `P_0` at `t = 0`.
- **Replicate 1 (`generic-pencil`, seeded `c in F_p^*` with `c + x_0 != 0 mod p`):** Holding abscissa `x(P_t) = x_0`, `Z_2(t) := (2 y(P_t))^2 = 4 (x_0^3 + (A_0 + t) x_0 + (B_0 + c t))` is a degree-1 linear polynomial in `F_p[t]`. Because `2 y(P_t)` enters `W_t(v)^2` and `W_t(v+1) W_t(v-1)` only through its square `Z_2(t)`, both `X_t(v)` and `W_t(v+1) W_t(v-1) / W_t(v)^2` remain exact elements of `F_p[t]` and `F_p(t)` respectively.

Across all `3 x 2 x 7 = 42` `(p, rep, Y)` cells (`Y in {4, 6, 8, 12, 16, 24, 32}`), we measure:

1. **Single-term division polynomial (`W_Y`):** Exact degree `deg_t(bar_W_Y(t))` of the normalized division polynomial at index `v = Y` (`W_Y(t) = bar_W_Y(t)` for odd `Y`, `W_Y(t) = (2 y_t) bar_W_Y(t)` for even `Y`).
2. **Arm A (`poly-reg-omega`, cleared-denominator regularised sum — Zhang Section 3.5 / 3.9 / Section 7):**
   - On `rep = 0`: `Omega_t^{(reg)}(v) = X_t(v) + Omega_t^{[0,1]}(v)`, combining `X_t(v) = x_0 W_t(v)^2 - W_t(v+1) W_t(v-1)` (Eq. 3.5) and `Omega_t^{[0,1]}(v) = C_{1,v} W_t(v+2) = W_t(v+2)` (Eq. 3.9 for minimal odd chain `0 < 1`).
   - On `rep = 1`: `Omega_t^{(reg)}(v) = X_t(v) = x_0 W_t(v)^2 - W_t(v+1) W_t(v-1)` (Eq. 3.5, polynomial in `F_p[t]` for arbitrary `c`).
   - Sum: `S_Y^{(poly)}(t) = sum_{v = -Y}^{Y} Omega_t^{(reg)}(v)`.
3. **Arm B (`rat-net-quotient`, un-cleared rational elliptic-net quotient sum):**
   - `Omega_t^{(rat)}(v) = W_t(v+1) W_t(v-1) / W_t(v)^2 = x_0 - x([v]P_t)` for `1 <= |v| <= Y` (`0` at `v = 0`).
   - Sum: `S_Y^{(rat)}(t) = sum_{1 <= |v| <= Y} Omega_t^{(rat)}(v)`.
4. **Arm C (`single-term-quotient`, single-index rational diagnostic):**
   - Single quotient `q_t(Y) = W_t(Y+1) W_t(Y-1) / W_t(Y)^2` at `v = Y` alone, isolating single-term `Theta(Y^2)` rational degree from multi-index common-denominator LCM growth in Arm B.

## 3. Reconstruction algorithms and minimum node definition

For each series `S(t)` in Arms A, B, C:

- **Symbolic ground truth in `F_p(t)`:** Compute reduced `S(t) = Num(t) / Den(t)` with `gcd(Num, Den) = 1` and `Den` monic in `F_p[t]`, recording exact `(deg_num, deg_den)` and `S_sym(0) = Num(0) * Den(0)^{-1} mod p`.
- **Multipoint evaluation pool `V_p`:** Ordered deterministic sequence of smooth non-pole field points `t_k in F_p \ {0}` (`4 (A_0 + t_k)^3 + 27 (B_0 + c t_k)^2 != 0`, `Z_2(t_k) != 0`, and `W_{t_k}(v) != 0` for `1 <= v <= Y`), evaluated strictly by `F_p` scalar division-polynomial recurrence at `t_k` without touching `F_p[t]` polynomials.
- **Polynomial Lagrange (`N_poly`):** Incremental Newton–Lagrange interpolant `L_N(t)` (`deg < N`) on `(t_1, S(t_1)), ..., (t_N, S(t_N))`, evaluated at `t = 0`.
- **Multipoint Cauchy–Padé (`N_pade_bal` and `N_pade_opt`):** Extended Euclidean rational reconstruction on `(M_N(t), L_N(t))` where `M_N(t) = prod_{i=1}^N (t - t_i)`:
  - `N_pade_bal`: unknown-degree balanced split `m = floor((N + 1) / 2)`, `k = N - 1 - m`.
  - `N_pade_opt`: minimum over all EEA remainder steps `(r_j, v_j)` with `deg(r_j) + deg(v_j) < N` and `v_j(0) != 0` (covering every degree split `(m, k)` with `m + k + 1 = N`, including `(N - 1, 0)`).
  - If `deg_num + deg_den + 1 > |V_p|`, multipoint evaluation over `F_p` cannot fit in the base field and is recorded as `field_exhausted` (at `p = 16411`, `|V_p| > 14000 > 9505`, so all `Y in {4..32}` fit without exhaustion `[pcc:unverified]`).
- **Shifted-jet Sugiyama–Padé / Berlekamp–Massey (`N_bm`):** Formal power-series expansion `g(u) = S(t_base + u) mod u^{N_max}` in `F_p[[u]]` around deterministic smooth non-pole `t_base in V_p` (`t_base != 0`, computed by power-series recurrence and Newton series inversion without touching `Num/Den`), reconstructed via Sugiyama EEA / Berlekamp–Massey at degree budget `N` and evaluated at `u = -t_base` (`t = 0`). `N_bm` has no `N <= p` ceiling and runs on all `42/42` cells.
- **Exact `N_min` plateau rule:** `N_min` is the least `N >= 1` such that reconstructed `hat{S}(0) == S_direct(0)` holds consecutively for `8` counts `N, N+1, ..., N+7` (eliminating `1/p` accidental mod-`p` hits: false-plateau probability `<= 1009^{-8} < 10^{-24}`), cross-checked by `P_hat(t) Den(t) - Q_hat(t) Num(t) == 0` in `F_p[t]`.

## 4. Controls, Otto harness, and Lean 4 formalization

- **Controls:** (1) `100%` parity at `t = 0` between direct `E_0` elliptic-net recurrence, affine Weierstrass group-law `[v]P_0`, symbolic `Num(0)/Den(0)`, and reconstructed `hat{S}(0)`; (2) synthetic rational positive control `(1 + 2t + 3t^2)/(1 + 5t + 7t^2)` recovering `N_pade = 5`; (3) PRNG-shuffled evaluation negative control showing no 8-point zero-error plateau; (4) A/A slope comparison between `rep = 0` and `rep = 1`.
- **Otto harness (`otto_lab/`):** Preregister question, hypothesis (comparing single-term vs summed Padé node budgets with negative A/A replicate control), execute `otto run`, `otto judge`, and verify `otto audit` exits `0`.
- **Core Lean 4 (`lean/PadeDegree.lean`):** Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) proving degree bounds of `P_1 Q_2 - P_2 Q_1` and exact uniqueness of `(m, k)` rational Padé approximants under both power-series vanishing `mod t^{m+k+1}` and multipoint agreement at `m + k + 1` distinct points over an integral domain.
