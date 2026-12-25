# Protocol: Shioda–Tate Plane-Cubic Pencil Theorem and Geometric Dictionary for Function-Field Xedni (`M4-CUBIC-PENCIL-NOGO-20261221`)

- **Study ID:** `M4-CUBIC-PENCIL-NOGO-20261221`
- **Branch:** `research/prime-m4-cubic-pencil-nogo-20261221`
- **Origin:** Wave 8E — Mythos 5.1 Lead 4 (`M4-CUBIC-PENCIL-NOGO`, plane-cubic pencil / Shioda–Tate specialization obstruction for function-field Xedni).
- **Standing:** Public synthetic toy prime-order curves only (`q in {31, 61, 127, 251}`). Every empirical count, rate, and fitted exponent carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is claimed).

## 1. Research question

Every rational elliptic surface `S -> P^1` whose `t = 0` fibre is a smooth short-Weierstrass curve

`E: F(X, Y, Z) = Y^2 Z - X^3 - A X Z^2 - B Z^3 = 0`

over `F_q` with `r` base-point sections passing through prescribed points `P_1, ..., P_r in E(F_q) \ {O}` (`r <= 8`) plus `O = [0 : 1 : 0]` as the `(r + 1)`-th prescribed base point comes from a plane-cubic pencil `F + t G = 0`, where `G(X, Y, Z) in F_q[X, Y, Z]_3` vanishes at `S_0 = {P_1, ..., P_r, O}`. Because `r + 1 <= 8` distinct points on an irreducible cubic `E` impose independent conditions on `F_q[X, Y, Z]_3` (dimension `10`), the vanishing subspace `V(S_0)` has exact dimension `10 - (r + 1) = 9 - r` (`8 - r` modulo `F`).

By the Shioda–Tate theorem on `S = Bl_{B_1, ..., B_9}(P^2)` (for a reduced 9-base-point pencil `div_E(G) = sum_{b=1}^9 [B_b]` containing `S_0`) and specialization at `t = 0`:

1. **Reducible-fiber geometric dictionary:** Whenever a projective fiber `H = u F + v G` (`[u : v] in P^1(F_q) \ {[1 : 0]}`) is reducible over `F_q` (`L * Q = 0` or `L_1 * L_2 * L_3 = 0`), any point lying on two components of `H` is a singular point of `H` and would have intersection multiplicity `>= 2` with `E`. Hence on any reduced 9-base-point pencil, the irreducible components `C_1, ..., C_k` of `H` partition the 9 base points `{B_1, ..., B_9}` into disjoint sets of size `3 * deg(C_j) in {3, 6}`. Eliminating the unprescribed base points `U notin S_0` from the component-incidence matrix `(A_presc | B_unpresc)` yields a nontrivial linear dependency `sum_{i=1}^r n_i sigma_i = 0` on the prescribed sections **if and only if** at least one component `C_j` is completely saturated by `S_0` (`|C_j cap S_0| = 3 * deg(C_j)`):
   - `deg(C_j) = 1` (line `L`): `3` points of `S_0` are collinear on `E` (`P_{i_1} + P_{i_2} + P_{i_3} = O`, since `P_i != +-P_j` excludes `{P_i, P_j, O}`); or
   - `deg(C_j) = 2` (conic `Q`): `6` points of `S_0` lie on `Q` (either `6` of `{P_1, ..., P_r}` with `sum_{m=1}^6 P_{i_m} = O`, or `5` of `{P_1, ..., P_r}` plus `O` with `sum_{m=1}^5 P_{i_m} + O = O`).
   Conversely, by Cayley–Bacharach dimension counting (`dim W_L = 6 - (r - 2) = 8 - r` and `dim W_Q = 3 - (r - 5) = 8 - r` inside `dim V(S_0) = 9 - r`), whenever `S_0` contains a collinear 3-subset or coconic 6-subset, **every** pencil `<F, G>` in `V(S_0)` intersects `W_L` or `W_Q` at a unique `F_q`-rational reducible fiber recovering that exact pre-existing relation.
2. **Specialization homomorphism obstruction:** Because `sp_0: E(F_q(t)) -> E(F_q)` is a group homomorphism sending `sigma_i |-> P_i`, any Mordell–Weil relation `sum_{i=1}^r n_i sigma_i = 0` with `|n_i| <= B` forces `sum_{i=1}^r n_i P_i = O` on `E(F_q)`, which occurs on a prime-order curve of order `N = #E(F_q)` with probability `<= (2 B + 1)^r / N` (`O(1 / N)`, never `O(1 / sqrt(N))`).

We test both parts empirically across `q in {31, 61, 127, 251}` and `r in {3, 5, 6}` and formalize the specialization pushforward and `l_inf`-box counting bound in core Lean 4.

## 2. Experimental matrix and exact algebraic instrument

1. **Primes and curves:** For each `q in {31, 61, 127, 251}`, deterministically select two distinct short-Weierstrass curves `E: y^2 = x^3 + A x + B` over `F_q` (`4 A^3 + 27 B^2 != 0 mod q`) of **prime group order** `N = #E(F_q)` (`N != q`, `N >= 23`): `curve_set = 0` (primary) and `curve_set = 1` (A/A curve-invariance control).
2. **Tuple regimes (per `(q, r)` cell, `r in {3, 5, 6}`):**
   - **Random non-degenerate `r`-tuples (`2,000` tuples per `(q, r)` on `curve_set = 0`, plus `2,000` per `(q, 3)` on `curve_set = 1` for A/A scaling check):** sample `P_1, ..., P_r in E(F_q) \ {O}` uniformly without `x`-coordinate replacement (`P_i != +-P_j` for `i != j`, avoiding trivial 2-point vertical lines `P_i + P_j + O = O`).
   - **Planted collinear positive control (`r = 3`, `200` tuples per `q`, `800` total):** sample distinct non-inverse `P_1, P_2` with `P_3 := -(P_1 + P_2) notin {O, +-P_1, +-P_2}` so `P_1 + P_2 + P_3 = O`.
   - **Planted pure-coconic positive control (`r = 6`, `200` tuples per `q`, `800` total):** sample distinct non-inverse `P_1, ..., P_5` with `P_6 := -(P_1 + ... + P_5) notin {O, +-P_1, ..., +-P_5}` and no 3-subset or 5-subset summing to `O`, so `P_1, ..., P_6` lie on an irreducible conic (`sum_{i=1}^6 P_i = O`).
3. **Exact `F_q` cubic nullspace and pencil scan:**
   - Assemble the `(r + 1) x 10` evaluation matrix of `S_0 = {P_1, ..., P_r, O}` on the 10-monomial basis `(X^3, X^2 Y, X Y^2, Y^3, X^2 Z, X Y Z, Y^2 Z, X Z^2, Y Z^2, Z^3)`, compute exact RREF over `F_q`, assert `dim V(S_0) == 9 - r` and `F in V(S_0)`, and form a basis `{F, G_1, ..., G_{8 - r}}` of `V(S_0)`.
   - Sample `3` independent reduced-base-locus pencils `<F, G>` per tuple (`div_E(G)` checked squarefree of degree `9` over `bar(F_q)` via `c_{X Y^2}(G) != 0` and exact univariate `F_q[x]` norm/GCD squarefreeness), plus `1` unfiltered random pencil `<F, G_raw>` (`G_raw in V(S_0) \ <F>`) as a secondary non-transverse diagnostic `[pcc:unverified]`.
   - For each pencil `<F, G>`, scan **all** `q` non-`F` projective fibers `H in {F + t_0 G : t_0 in F_q^*} cup {G}` (`[u : v] in P^1(F_q) \ {[1 : 0]}`), extract all `F_q`-rational linear factors `a X + b Y + c Z | H` exactly, divide out `Q = H / L`, determine the full component-incidence partition `(A_presc | B_unpresc)` across all 9 base points of `div_E(G)`, solve `w^T B_unpresc = 0` for component-incidence relations `n = w^T A_presc` on `(sigma_1, ..., sigma_r)`, and verify `sum_{i=1}^r n_i P_i = O` on `E(F_q)`.

## 3. Controls

- **Positive controls:** `800` planted collinear `r = 3` tuples and `800` planted irreducible-coconic `r = 6` tuples (`100%` recovery required).
- **Brute-force factoring cross-check:** `cargo test --release` cross-checks the `O(1)` projective cubic linear-factor extractor against exhaustive trial division by all `q^2 + q + 1` projective lines `[a : b : c] in P^2(F_q)` across random, `L * Q`, and `L_1 * L_2 * L_3` cubics at `q in {31, 61}` (`0` mismatches required).
- **A/A curve control:** independent seeded prime-order curve (`curve_set = 1`) at every `q in {31, 61, 127, 251}`.
- **Otto preregistered harness (`otto_lab/`):** records question, hypothesis (`planted` baseline vs `planted_aa` negative control vs `random` treatment across `8` seeds), executes all runs, judges, replays under a second validator author, and passes `otto audit`.

## 4. Decision rule

- **Obstruction decision (`M4-CUBIC-PENCIL-NOGO` closed as no-go):** **P1**, **P2**, and **P3** hold (`100%` planted recovery, `0` non-collinear/non-coconic dependencies on reduced 9-base-point pencils, `0` specialization violations, hit rate `<= 3^r / N` decaying as `O(N^-1)`), falsifier does not fire, Otto audit passes, and `lean/PencilSpecialization.lean` compiles with `0 sorry` and standard axioms only `[pcc:unverified]`.
- **Open-lead outcome (falsifier fired):** ANY dependent pencil configuration on a tuple with no pre-existing `|n_i| <= 2` relation on `E(F_q)`, OR hit rate `> 10 * 3^r / N` at two primes. If it fires, halt closure and flag as **BREAKTHROUGH** `[pcc:unverified]`.

## 5. Lean 4 obligation

`lean/PencilSpecialization.lean` (core Lean 4, `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):
1. For any commutative groups `M, G` and specialization group homomorphism `sp : M -> G` (`sp (x + y) = sp x + sp y`, `sp 0 = 0`, `sp (-x) = -sp x`), `sp` commutes with integer scalar multiplication `zsmul` and arbitrary list linear combinations `linComb`, so any relation `sum_i n_i sigma_i = 0` in `M` pushes forward to the identical relation `sum_i n_i (sp sigma_i) = 0` in `G` (lifting never creates a relation not already satisfied on `E(F_q)`).
2. Exact counting bound on integer `l_inf`-bounded coefficient boxes: `#([-B, B]^r) = (2 * B + 1)^r`, yielding `(2 * B + 1)^r - 1` nonzero coefficient vectors of `l_inf` norm `<= B`.
