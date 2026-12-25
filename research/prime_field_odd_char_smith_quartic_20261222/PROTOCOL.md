# PROTOCOL: ODD-CHAR-SMITH-QUARTIC-20261222

- **ID:** `ODD-CHAR-SMITH-QUARTIC-20261222`
- **Lead:** `LEAD-TRF-odd-char-descent-smith-quartic` (G42 atlas; note `knowledge/leads/ecdlp/transfer/LEAD-TRF-odd-char-descent-smith-quartic.yaml` is absent on `origin/main` commit `459465ca8c`)
- **Date:** 2026-12-22
- **Prior work avoided:**
  - `research/odd_char_descent_genus3_20261014/` (hyperelliptic genus-3 GHS descent `y^2 = e·g(x)(x-α)(x-α^q)` and Smith's trigonal map from hyperelliptic `H`).
  - `research/prime_field_trigonal_res_n3_20261222/` (cyclic `C_3` trigonal Picard curves `y^3 = λ(x^4 + c_2 x^2 + c_1 x + c_0)`, which realized `0 / 1,172` ordinary non-subfield `Res_{F_{q^3}/F_q}(E)` `L`-polynomials).

## Families Under Test (Odd Primes `q >= 5`)

1. **Family A — Split Ciani `V_4`-quartic over `F_q`:**
   `Q_A: a x^4 + b y^4 + c z^4 + 2 d y^2 z^2 + 2 e z^2 x^2 + 2 f x^2 y^2 = 0`.
   Automorphism subgroup contains `V_4 = {(±x : ±y : ±z)}` defined over `F_q`. Three involution quotients `E_1, E_2, E_3` are defined over `F_q`, so by Kani–Rosen `Jac(Q_A) ~ E_1 × E_2 × E_3` and `L_{Q_A}(T) = L_{E_1}(T) L_{E_2}(T) L_{E_3}(T)`.

2. **Family B — `C_3`-twisted Ciani (`F_{q^3}`-descent) plane quartic over `F_q`:**
   Fix an irreducible cubic `T^3 + c_2 T^2 + c_1 T + c_0 ∈ F_q[T]` with root `θ ∈ F_{q^3} \ F_q`, and let `L(X,Y,Z) = X + θ Y + θ^2 Z`. For `α, β ∈ F_{q^3}`:
   `Q_B(X,Y,Z): Tr_{F_{q^3}/F_q}(α L^4 + 2 β (L^σ L^{σ^2})^2) = 0`.
   Over `F_{q^3}` in `(x:y:z) = (L:L^σ:L^{σ^2})`, this is the Ciani quartic
   `α x^4 + α^q y^4 + α^{q^2} z^4 + 2(β y^2 z^2 + β^q z^2 x^2 + β^{q^2} x^2 y^2) = 0`.
   Smooth iff `α ≠ 0`, `α^{q+q^2} - β^2 ≠ 0`, and `det(M) ≠ 0` where `M` is the symmetric `3×3` coefficient matrix.
   Frobenius cyclically permutes the three `V_4`-involutions `(σ_x, σ_y, σ_z)`, so their quotient elliptic curves are Galois conjugates `E_1, E_1^σ, E_1^{σ^2}` over `F_{q^3}`, and by Galois descent:
   `Jac(Q_B) ~_{F_q} Res_{F_{q^3}/F_q}(E_1)`, `L_{Q_B}(T) = 1 - t_{E_1} T^3 + q^3 T^6`.
   The explicit quotient is `E_1: w^2 = A y^4 + 2 B y^2 z^2 + C z^4` with `A = β^{2q^2} - α α^q`, `B = β^q β^{q^2} - α β`, `C = β^{2q} - α α^{q^2}`, and degree-2 map `π_1: Q_B -> E_1`, `w = α x^2 + β^{q^2} y^2 + β^q z^2`.

3. **Family C — `S_3`-symmetric (subfield) Ciani slice:** `α, β ∈ F_q` in `Q_B`.

## Measurements

1. **Exact `L`-polynomial & automorphism decomposition check:**
   Verify `L_{Q_A}(T) = L_{E_1}(T) L_{E_2}(T) L_{E_3}(T)` on sampled smooth Family A curves (`q ∈ {5, 7, 11}`) and `L_{Q_B}(T) = 1 - t_{E_1} T^3 + q^3 T^6` on sampled smooth Family B curves (`q ∈ {5, 7, 11}`).
2. **Ordinary non-subfield `Res_{F_{q^3}/F_q}(E)` coverage:**
   Measure distinct ordinary non-subfield `t_E` values realized by Family A, Family B, and Family C across `q ∈ {5, 7, 11}` (against the exact count of ordinary non-subfield Hasse traces `t_E ∈ [-2 q^{3/2}, 2 q^{3/2}]` with `q ∤ t_E` and `t_E ≠ s^3 - 3 q s`, noting `4 | #E_1(F_{q^3})` / `2 | #E_1(F_{q^3})` congruence constraints).
3. **Cold blind DLP recovery (`[x]G == Q`) on Stream A + independent Stream A':**
   For smooth Family B curves over `q ∈ {11, 13, 17, 19}` with a large prime-order subgroup `⟨G⟩ ⊂ E_1(F_{q^3})` of order `r`, run cold blind DLP solves comparing:
   - `plane_quartic_ic`: `F_q`-rational line relations on `Q_B(F_q)` pushed forward via `π_1` to `E_1(F_{q^3})`, sparse/dense elimination mod `r`, and blind target recovery.
   - `cyclefree_pollard_rho`: cycle-free Pollard rho directly on `⟨G⟩`.
   - `native_neg_rho`: negation-map-aware Pollard rho baseline (`±P` canonicalization).
   Verify `100%` of solves satisfy `[x]G == Q` plus a planted known-answer control curve.

## Explicit Numeric Falsifier (Frozen)

- **F1 (Coverage):** Family B (`C_3`-twisted Ciani) realizes **`>= 10.0%`** of distinct ordinary non-subfield `Res_{F_{q^3}/F_q}(E)` `L`-polynomials `T^6 - t_E T^3 + q^3` at every prime `q ∈ {5, 7, 11}`, while Family A (split Ciani) realizes **`0.0%`**.
- **F2 (Cold Blind DLP Recovery & Speedup):** On matched Stream A and independent Stream A' blind targets at `q ∈ {11, 13, 17, 19}`, `plane_quartic_ic` achieves **`100%`** verified `[x]G == Q` recovery (including planted control) and strictly lower median total `group_ops` (ratio `< 1.0x`) than `cyclefree_pollard_rho` at the largest prime `q = 19`.

Every empirical count, ratio, exponent, or finding reported after running this protocol will be tagged `[pcc:unverified]`. Zero `PCC-*` IDs will be minted.
