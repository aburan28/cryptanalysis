# Protocol: Priced Isogeny-Volcano Routing for Target-Stage `m = 3` Semaev Descent (`L7-VOLCANO-ROUTER-20261221`)

- **Study ID:** `L7-VOLCANO-ROUTER-20261221`
- **Branch:** `research/prime-l7-volcano-router-20261221`
- **Origin:** `crossmath-leadmix-20261220/L7-volcano-router` and `LEAD-STR-class-representative-ic-selection`.
- **Standing:** Public synthetic ordinary curves over `F_p` (`p in [67979, 280603]`) `[pcc:unverified]`. Every empirical count, ratio, correlation, and operation total carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

## 1. Scientific question and claim under test

Across an `F_p`-isogeny class of ordinary elliptic curves, `#E(F_p)` is invariant by Tate's isogeny theorem, so random `m`-summand factor-base relation density `C(B, m) / #E` depends only on `(B, m, #E)` and not on the chosen curve representative. However, `L7-volcano-router` (`LEAD-STR-class-representative-ic-selection`) asks whether **online target-descent tree depth** and **total priced target-descent `F_p` operations** — when decomposing a blind target `Q = [k] G` via recursive `m = 3` Semaev summation-polynomial descent over a small coordinate-ordered factor base `F(E_v)` plus a 1-large-prime descent band `L_LP(E_v)` and routing `(G, Q)` along explicit `F_p`-rational Vélu `l`-isogenies (`l in {2, 3, 5, 7}`) — vary by `>= 2.0x` across an isogeny volcano as a function of the local endomorphism conductor `f(E_v)` (`4 p - t^2 = |D_0| f_max^2`, crater `f = 1` vs floor `f = f_max`), special `j`-invariant (`j = 0, 1728` or canonical minimal-`|a|` short Weierstrass models), or priced `ISO1` transfer path cost `[pcc:unverified]`.

Note on odd-degree `F_p`-rational isogenies on prime-order curves: an `F_p`-rational `l`-isogeny requires a `Gal(bar{F}_p / F_p)`-stable cyclic subgroup `C_l subset E[l]` (equivalently, a monic degree-`(l - 1)/2` kernel polynomial `h(x) in F_p[x]` dividing the `l`-division polynomial `psi_l(x)`), **not** an `F_p`-rational `l`-torsion point. Thus prime-order curves (`#E(F_p) = r` prime) admit genuine `F_p`-rational odd-degree `l`-isogenies (`l in {3, 5, 7}`) and multi-level `l`-volcanoes whenever `(D_0 / l) != -1` or `l | f_max`.

## 2. Frozen panel of five ordinary `F_p`-isogeny classes

All five classes lie in `p in [65537, 524309]`, span `5` to `10` `F_p`-isomorphism classes per component (`35` curves total), and are frozen in `SEEDS.json` `[pcc:unverified]`:

1. **`C1_2vol_j1728_d3` (`p = 91873`, `t = 606`, `#E = 91268 = 4 * 22817`, `r = 22817` prime):** `D_0 = -4, f_max = 8`, `8` vertices across `depth = 0, 1, 2, 3` (`f in {1, 2, 4, 8}`, vertex counts `1, 1, 2, 4`), crater `j = 1728` (`y^2 = x^3 + 3 x`), `2`-volcano tree plus horizontal `5`-isogenies; `(B_0, B_1) = (24, 168)` `[pcc:unverified]`.
2. **`C2_23vol_mixed_d2` (`p = 115663`, `t = -680`, `#E = 116344 = 8 * 14543`, `r = 14543` prime):** `D_0 = -7, f_max = 6`, `10` vertices across two-prime `{2, 3}` volcano conductors `f in {1, 2, 3, 6}` (counts `1, 1, 4, 4`) plus `7`-isogenies and canonical minimal-`|a|` representatives; `(B_0, B_1) = (20, 140)` `[pcc:unverified]`.
3. **`C3_3vol_j0_d2_prime` (`p = 114643`, `t = -677`, `#E = 115321 = r` prime):** `D_0 = -3, f_max = 9`, `5` prime-order vertices across `depth = 0, 1, 2` (`f in {1, 3, 9}`, counts `1, 1, 3`), crater `j = 0` (`y^2 = x^3 + 2`), `3`-volcano plus horizontal `7`-isogenies; `(B_0, B_1) = (48, 288)` `[pcc:unverified]`.
4. **`C4_5vol_d1_prime` (`p = 67979`, `t = -521`, `#E = 68501 = r` prime):** `D_0 = -19, f_max = 5`, `5` prime-order vertices across `depth = 0, 1` (`f in {1, 5}`, counts `1, 4`), `5`-volcano plus horizontal `7`-isogenies; `(B_0, B_1) = (36, 216)` `[pcc:unverified]`.
5. **`C5_7vol_d1_prime` (`p = 280603`, `t = -1059`, `#E = 281663 = r` prime):** `D_0 = -19, f_max = 7`, `7` prime-order vertices across `depth = 0, 1` (`f in {1, 7}`, counts `1, 6`), `7`-volcano (cubic kernel polynomials `deg h = 3`) plus horizontal `5`-isogenies; `(B_0, B_1) = (72, 432)` `[pcc:unverified]`.

## 3. Graph construction, conductor classification, and priced `ISO1` routing

1. **Exact rational `l`-isogeny discovery (`l in {2, 3, 5, 7}`):**
   - Factor `x^3 + a x + b` (`l = 2`) and the monic `l`-division polynomial `psi_l(x) in F_p[x]` (`deg = 4, 12, 24` for `l = 3, 5, 7`) via Cantor–Zassenhaus over `F_p[x]`.
   - Construct candidate monic degree-`d` kernel polynomials `h(x) in F_p[x]` (`d = 1` for `l = 2, 3`; `d = 2` for `l = 5`; `d = 3` for `l = 7`), apply the exact Kohel–Vélu symmetric-function formulas `X(x) = N(x) / h(x)^2`, `Y(x, y) = y (N'(x) h(x) - 2 N(x) h'(x)) / h(x)^3`, and accept iff `4 A'^3 + 27 B'^2 != 0 (mod p)`, `gcd(N, h) = 1`, and the Weierstrass morphism polynomial identity `(x^3 + a x + b) M(x)^2 == N(x)^3 + A' N(x) h(x)^4 + B' h(x)^6` holds identically in `F_p[x]`.
   - Canonicalize `F_p`-isomorphic short Weierstrass models `(u^4 A', u^6 B')` (`u in F_p^*`) to minimal-`|a|` canonical representatives `(a_v, b_v)`, folding `(u^2, u^3)` directly into the directed edge map `phi_e : E_u -> E_v`. Verify `#E(E_v) == #E(E_0)` on every vertex.
2. **Exact volcano invariants and starting vertex `v_0`:**
   - Compute `j(E_v)`, `Delta_Frob = t^2 - 4 p = D_0 f_max^2`, per-`l` rational subgroup out-degree `deg_l(v)`, and exact local endomorphism conductor `f(E_v) = prod_{l | f_max} l^{v_l(f_max) - dist_l(v, Floor_l)}` where `Floor_l = {w : deg_l(w) == 1}` for each `l | f_max`.
   - Set the class starting challenge vertex `v_0` to the canonically first floor vertex (`f(v_0) = f_max`), so routing paths traverse up to `2 * depth` volcano edges and horizontal odd-`l` shortcuts.
3. **Charged `F_p` cost model and `ISO1` edge price:**
   - Every field multiplication and squaring counts as `1` `F_p` op (`mul = 1, sqr = 1`), every field inversion counts as `12` `F_p` ops (`inv = 12`, standard constant-ratio Montgomery/Fermat conversion; raw `mul, sqr, add, inv` counts are also archived separately), and additions are tracked separately.
   - Transporting `(G, Q)` across an edge `e` of degree `l` evaluates `phi_e` twice; its priced `ISO1` edge weight is `c_edge(e) = l + 2 * velu_eval_fp_ops(l)`. Dijkstra computes shortest priced paths `P_v : v_0 ~> v` to every vertex `v`.

## 4. Blind `m = 3` Semaev target-descent engine and controls

- **Per-vertex factor base and LP band:** On each `E_v`, `F(E_v)` is the first `B_0` smallest `x in [0, p - 1]` lifting to points `(x, y)` of exact prime order `r` (`y != 0`, `[r](x, y) == O`), and `L_LP(E_v)` is the next `B_1` smallest such `x`-coordinates. Factor-base discrete logs `z_i = log_{G_v}(P_i) mod r` are precomputed ONLY for `P_i in F(E_v)` (`G_v = phi_{P_v}(G_0)`).
- **Blind recursive `m = 3` Semaev descent (`20` primary targets + `20` A/A replicate targets per class):**
  - Deterministic secrets `k_s in [2, r - 2]` (`s = 0..19`) define `Q_{s, 0} = [k_s] G_0` on `E_{v_0}`, transported blindly via `Q_{s, v} = phi_{P_v}(Q_{s, 0})` (`k_s` is withheld from the descent engine).
  - At each tree node `U` (root `Q_{s, v}` of rank `B_0 + B_1`, or unresolved large prime `L_j in L_LP(E_v)` of rank `B_0 + j`), deterministic probes `W_t = [c_t] U + [d_t] G_v` (`t = 1, 2, ...`, `c_t in (Z/rZ)^*`) solve `S_3(x(W_t), x(U_1), X) == 0 (mod p)` over `rank(U_1) < rank(U)` using batch Montgomery inversion, verifying `S_3(x(W_t), x(U_1), x(U_2)) == 0` and `W_t + s_1 U_1 + s_2 U_2 == O` for `rank(U_2) < rank(U)`. Any child in `L_LP(E_v)` is expanded recursively in BFS order until all leaves lie in `F(E_v)`.
  - Bottom-up linear back-substitution recovers `k_hat mod r`; we require `k_hat == k_s` and `[k_hat] G_0 == Q_{s, 0}` on `100%` of (`class, vertex, target`) triples (`0` failures).
- **Controls:**
  1. **Homomorphism & order null control:** `#E(E_v) == N` on all vertices, Weierstrass morphism polynomial identity exact on every edge, and `100%` exact blind DLP recovery across all routed paths.
  2. **A/A replicate control:** `20` disjoint target seeds per class (`s = 20..39`) run identically across all vertices; A/A class-mean depth and op drift must stay within `<= 20%` (`200000 ppm`) `[pcc:unverified]`.
  3. **Cross-validated router vs empirical optimum:** Route primary targets using Dijkstra `argmin_v (dist_ISO1(v_0, v) + tau_hat(v))` where `tau_hat(v)` is the A/A calibration split's mean descent `F_p` cost, and record graph edge distance `dist_edges(v_routed, v_opt)` alongside crater routing (`f(v) = 1`).
  4. **`planted_weighted_volcano` positive control:** Synthetic terminal oracle cost `tau_planted(v) = 20000 * f(E_v)` starting from floor `v_0` (`f(v_0) = f_max`); verify Dijkstra climbs to the crater `f = 1`, achieves `0` edge error from the true optimum on `5/5` classes, and cuts total cost by `>= 2.0x` (`>= 500000 ppm` reduction) `[pcc:unverified]`.

## 5. Pre-registered falsifier and decision rule

- **Falsifier FIRES (open routing lever):** Mean target-descent tree depth varies by `>= 2.0x` (`max_v mean_depth(v) / min_v mean_depth(v) >= 2.0`) on `>= 2` of the `5` classes with a consistent correlate (`|rho_Spearman| >= 0.5` against conductor `f(E_v)` or `ISO1` transfer price) **and** routing cuts total priced target-descent `F_p` ops (`ISO1` transfer + descent) by `>= 2.0x` (`>= 50%` reduction) `[pcc:unverified]`.
- **Null / stage closure (falsifier does not fire):** Mean target-descent tree depth remains within `< 2.0x` across `>= 4` of the `5` classes (or fails the `>= 2.0x` priced `F_p` op reduction), closing `"isogenous model with cheapest IC"` at the `m = 3` Semaev target-descent stage while all controls and Lean 4 proofs pass `[pcc:unverified]`.

## 6. Core Lean 4 obligation (`lean/VolcanoRouting.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` exit `0`, `0 sorry`, standard axioms only):
1. **DLP transport invariance and prime-to-`r` injectivity:** For any additive group homomorphism `phi : E_1 -> E_2`, `phi([k] G) = [k] phi(G)`; moreover, given a dual homomorphism `hat_phi : E_2 -> E_1` with `hat_phi(phi(P)) = [d] P` and coprimality witness `u * d + v * r = 1`, `phi` is injective on `E_1[r]` and `[k] phi(G) = phi(Q) <-> [k] G = Q` for all `G, Q in E_1[r]`.
2. **Canonical-height degree scaling along composed paths:** Composing isogenies multiplies degrees (`deg(psi o phi) = deg(psi) * deg(phi)`), and along any multi-hop volcano path `P`, quadratic canonical height scales by `h_hat(phi_P(X)) = deg(P) * h_hat(X)` (with round-trip dual scaling `deg(P)^2 * h_hat(X)`).
3. **Optimality of non-negative Dijkstra volcano routing:** Given non-negative edge weights, a shortest-path distance table satisfying `dist(src) = 0`, triangle relaxation `dist(e.dst) <= dist(e.src) + c(e)`, realized witness paths `cost(bestPath v) = dist(v)`, and `v^*` minimizing `dist(v) + tau(v)`, `bestPath v^*` globally minimizes `cost(P) + tau(dst(P))` over all valid paths `P` from `src`.
