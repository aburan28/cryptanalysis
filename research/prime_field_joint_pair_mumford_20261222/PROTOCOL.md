# Protocol: JOINT-PAIR-MUMFORD-PROJECTION-20261222

Date: 2026-12-22
Branch: `research/prime-joint-pair-mumford-20261222`
Directory: `research/prime_field_joint_pair_mumford_20261222/`
Atlas Lead Closed: `LEAD-EXO-split-jacobian-projection` (`IDEA-20260905-0e0982`, `H-ECDLP-3c2f5a`)
Status: **FROZEN** before implementation and measurement.

## 1. Scientific Question & Distinction from Prior PR `#3387`

PR `#3387` (`SAME-FIELD-FP-PRYM-GLUING-20261222`) tested single-point embedding `P in E(F_p) -> Jac(C_2 / F_p) ~ E x E'_{hlp}` via Howe–Leprévost–Poonen `(2,2)`-gluing with an unrelated smooth-order auxiliary curve `E'_{hlp}`.

The open exotic atlas lead **`LEAD-EXO-split-jacobian-projection`** (`IDEA-20260905-0e0982`, *"Split-Jacobian projected smoothness and the pair `(P, Q)` as a genus-2 divisor"*) asks a distinct **joint-pair** question over prime fields `F_p` (`n = 1`):

1. **Mechanism I — Non-Isogenous Joint-Pair Mumford Encoding `(P_1, P_2) -> D(P_1, P_2) = (u(x), v(x))` on `C : y^2 = f_5(x)` over `F_p`:**
   - **Target-interpolating quintic `C_{G,Q}`:** Given `G = (x_G, y_G)` and `Q = (x_Q, y_Q) = [x]G` on `E : y^2 = f_3(x) = x^3 + A x + B` (`x_G != x_Q`), construct the first squarefree monic quintic
     `f_5(x) = f_3(x) + (x - x_G)(x - x_Q)(x^3 + s_1 x + s_0)` (`(s_1, s_0)` scanned lexicographically from `(1, 1)`), so `(x_G, y_G)` and `(x_Q, y_Q)` lie simultaneously on `E(F_p)` and `C_{G,Q}(F_p)`, making `D_{G,Q} = ((x - x_G)(x - x_Q), v_{G,Q}(x))` an exact reduced rational Mumford divisor in `Jac(C_{G,Q})(F_p)`.
   - **Target-independent auxiliary quintic `C_{aux}`:** On the fixed squarefree quintic `C_{aux} : y^2 = x^5 + c_1 x + c_0` (independent of `Q`), map pairs `(P_1, P_2) = ([a]G, [b]Q) in E(F_p) x E(F_p)` whose `x`-coordinates lift to `C_{aux}(F_p)` (signing `y_{C,i}` by the parity of `y_E(P_i)`) to `D_{aux}(P_1, P_2) = ((x - x(P_1))(x - x(P_2)), v(x)) in Jac(C_{aux})(F_p)`.
   - **Test:** Does Cantor divisor addition on `Jac(C_{G,Q})(F_p)` or `Jac(C_{aux})(F_p)` preserve any homomorphic, bilinear, or statistical relation on `x = log_G(Q) mod r`, or does the quintic-vs-cubic discrepancy `f_5(x) - f_3(x) != 0` scramble `E`-scalars identically to a uniform permutation null?

2. **Mechanism II — Diagonal vs Asymmetric Joint-Pair Projected Smoothness in `(2,2)` Self-Gluing `E x E ~ Jac(C_{self} / F_p)` and Twist-Gluing `E x E^d ~ Jac(C_{twist} / F_p)`:**
   - Using the palindromic cubic family `E : V^2 = P(t) = (t + 1)(t^2 - b t + 1)` (`b != 2`, `b^2 - 4` non-square mod `p`, `#E(F_p) = 2 r` with `r` prime, short-Weierstrass `x = t + (1 - b)/3`):
     - **Exact `(2,2)` Self-Gluing (`C_{self} : Y^2 = P(X^2)`):** Both bielliptic quotients `\phi_1(X, Y) = (X^2, Y)` and `\phi_2(X, Y) = (1/X^2, Y/X^3)` land on the **exact same curve `E / F_p`**, giving `Jac(C_{self} / F_p) ~_{(2,2)} E x E` (`#Jac(C_{self})(F_p) = 4 r^2`) and encoding any pair `(P_1, P_2) in E(F_p) x E(F_p)` into one reduced degree-2 Mumford divisor `D_{self}(P_1, P_2) = \phi_1^*(P_1) + \phi_2^*(P_2)` whose splitting over `8`-fold dihedral orbits `{\pm x_i, \pm 1/x_i}` yields **two** simultaneous `E(F_p)[r]` relations (`\phi_{1,*} == [2]P_1` and `\phi_{2,*} == [2]P_2`) over `k` `E`-columns (`0` auxiliary columns).
     - **Exact `(2,2)` Twist-Gluing (`C_{twist} : Y^2 = P(d X^2)`, `d` non-square mod `p`):** `\psi_1(X, Y) = (d X^2, Y) in E(F_p)` and `\psi_2(X, Y) = (1/(d X^2), Y/(d X^3)) in E^d(F_p)` give `Jac(C_{twist} / F_p) ~_{(2,2)} E x E^d`, encoding `(P_1, S_2) in E(F_p) x E^d(F_p)` with `\psi_{1,*}` eliminating `S_2` identically (`0` twist columns).
   - **Test:** Measure exact projected Mumford smoothness for **diagonal** pairs `([a]G, [a]Q)`, **asymmetric** pairs `([a_1]G + [b_1]Q, [a_2]G + [b_2]Q)`, and **twist-glued** pairs `([a]G + [b]Q, S_2)` against uniform random degree-2 `F_p[X]` polynomials (`binom(|X(B_C)| + 1, 2) / p^2`) and independent product smoothness, plus full cold blind ECDLP cost (`ops30` + wall `ns/solve`) vs `ec_m5_ic` (`m = 5` `(3,2)`-MITM on `E(F_p)`) and `cyclefree_pollard_rho` (`W = 16`).

3. **Planted Homomorphic Genus-2 Cantor Control (`planted_g2_cantor_ctrl`):**
   - Across three prime-order genus-2 Jacobians `Jac(C_{ctrl} / F_q)` matched to `16, 18, 20`-bit group orders (`q in {251, 509, 1021}`, `#Jac in {60727, 242059, 1041983}`), solve blind `[x]_{Cantor} D_0 = D_{target}` via general degree-5 Cantor composition/reduction + Gaudry relation collection + `SparseEchelon` mod `r_{Jac}`, positively verifying the Cantor + linear-algebra pipeline at `100%` exact recovery.

## 2. Frozen Prime Ladder, Factor-Base Discipline, and Budget

- **Ordinary prime-field ladder (`16..20` bits):** `c16` (`p = 65521`, `r = 32911`), `c18` (`p = 262139`, `r = 130807`), `c19` (`p = 524287`, `r = 261713`), `c20` (`p = 1048573`, `r = 524219`); all four satisfy `j notin {0, 1728}`, `t_E != 0 mod p`, `#E(F_p) = 2 r`.
- **Pure-IC sub-`sqrt(r)` discipline:** Every higher-genus projected arm sets `fb_k = even(round(0.40 * sqrt(r)))` (`fb_k in {74, 146, 206, 290}`, `fb_k / sqrt(r) in [0.401, 0.408] < 0.45`), giving `|X(B_C)| = 2 * fb_k` distinct `X`-coordinates on `C_{self}(F_p)` and `C_{twist}(F_p)` and `0` auxiliary/twist columns.
- **Cold blind ECDLP matrix:** `4` curves × `4` arms (`self_glued_g2`, `twist_glued_g2`, `ec_m5_ic`, `cyclefree_pollard_rho`) × `2` streams (`A`, `A'`) × `4` blind targets/cell = **`128` cold blind `E(F_p)` solves**, plus `3` planted genus-2 controls × `2` streams × `4` blind targets/cell = **`24` cold blind `Jac(C_{ctrl})` solves** (**`152` blind DLP solves total**). Every walk includes deterministic cycle-escape reseeding.
- **Charged cost metric:** `ops30 = (fp_mul + fr_mul) + fp_sqr + 30 * (fp_inv + fr_inv)` charged cold from scratch per target `Q` (zero cross-target caching), plus cold wall-clock `ns/solve`. Total benchmark runtime budget: **`< 90 s`**.

## 3. Explicit Pre-Registered Falsifier

The exotic split-Jacobian / joint-pair Mumford obstruction is **falsified** (`falsifier_triggered = true`) if **EITHER**:
- **F1 (Non-Isogenous Joint-Pair Mumford Leakage):** Across `512` randomized targets/stream (`1,024` per prime) on any `16..20`-bit curve, non-isogenous joint `(P, Q)` Mumford Cantor transport on `C_{G,Q}` or `C_{aux}` achieves standardized correlation `|z| > 3.0` (`> 3.0 sigma`) with `x = log_G(Q)` OR produces `> 0` surviving valid `E(F_p)[r]` homomorphic linear relations; **OR**
- **F2 (Glued Joint-Pair Smoothness & Sub-Rho Advantage):** Either `self_glued_g2` (`E x E`) or `twist_glued_g2` (`E x E^d`) achieves `>= 2.0x` projected Mumford smoothness boost over random degree-2 `F_p[X]` polynomials (`binom(|X(B_C)| + 1, 2) / p^2`) AND beats `cyclefree_pollard_rho` (`W = 16`) in pooled cold `ops30` AND wall-clock `ns/solve` across `18–20` bits (`c18, c19, c20`) with `100%` exact blind recovery.
