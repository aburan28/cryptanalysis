# Protocol: Multi-Curve Vélu Isogeny-Class Union Factor Bases & Cross-Curve Simultaneous `S_3` Decompositions on Prime-Order `E(F_p)` (`PRIME-ISOGENY-UNION-FACTORBASE-20261225`)

- **Study ID:** `PRIME-ISOGENY-UNION-FACTORBASE-20261225`
- **Experiment Spec:** `EXP-PIUF-001`
- **Wave:** 58D
- **Date:** 2026-12-25
- **Scope:** Toy / calibration prime-order elliptic curves `E_0(F_p)` (`12..18b` for Panels 1–2; `p in {103, 307, 1009}` for Panel 3 `msolve 0.11.0`) plus zero-dependency core Lean 4 (`v4.34.1`) formal verification (Panel 4). No production-curve break is claimed `[pcc:unverified]`.
- **PCC Discipline:** Every empirical quantity, ratio, exponent, count, and claim is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Scientific Question

Given a prime-order ordinary elliptic curve `E_0(F_p)` (`|E_0(F_p)| = N` prime, `N != p`, `t = p + 1 - N != 0`), suppose we construct `K` distinct isogenous curves `E_0, E_1, ..., E_{K-1}` (distinct `j`-invariants) via explicit `F_p`-rational small-degree Vélu isogenies `psi_i : E_0 -> E_i` built from prime steps `ell in {3, 5, 7}` where `gcd(deg(psi_i), N) = 1`. Because `gcd(deg(psi_i), N) = 1`, each `psi_i` restricts to an explicit group isomorphism `E_0(F_p) -> E_i(F_p)` with exact dual `hat{psi}_i : E_i -> E_0` satisfying `hat{psi}_i(psi_i(P)) = [deg(psi_i)]P`.

We test three concrete hypotheses for whether multi-curve Vélu transport can accelerate prime-field ECDLP relation collection or `S_3` algebraic decomposition:

1. **Isogeny-Union Factor Bases (`B_union = union_{i=0}^{K-1} psi_i^{-1}(B_i)`):** Taking `K` `x`-interval factor bases `B_i = {P in E_i(F_p) : x(P) < X_i}` of matched cardinality `L = M / K` (`+/-` pairs) across `K in {1, 2, 4, 8}` isogenous curves so `sum_i |B_i| = M` is held constant. Does the union factor base produce any super-random overlap avoidance, relation-yield excess over a single-curve base `B_0` of size `M`, or charged `F_p` work reduction relative to single-curve IC (`K = 1`) or matched `W = 16` Pollard rho?
2. **Same-Base Pushforward (`psi_i(R) in psi_i(B_0) + psi_i(B_0)`):** Does transporting a candidate `R in E_0(F_p)` and the base `B_0` to isogenous neighbors `E_i` yield any new 2-sum relations not already present in `B_0 + B_0` on `E_0`?
3. **Cross-Curve `S_3` Algebraic Coupling (`msolve 0.11.0`):** Does adjoining the rational Vélu graph equations `u_1 h(x_1)^2 - N(x_1) = 0`, `u_2 h(x_2)^2 - N(x_2) = 0` and the neighbor curve's summation polynomial `S_3^{(E_1)}(u_1, u_2, psi_x(x_Q)) = 0` to `S_3^{(E_0)}(x_1, x_2, x_Q) = 0` (`V_0(x_1) = V_0(x_2) = 0`) introduce any new algebraic constraints or shrink F4 Macaulay matrices?

## 2. Mathematical Construction

### 2.1 Explicit `F_p`-Rational Kohel–Vélu Isogenies on Prime-Order `E_0(F_p)`
For short Weierstrass `E_0: y^2 = x^3 + A x + B` over `F_p` (`p > 3`), an `F_p`-rational `ell`-isogeny (`ell in {3, 5, 7}`) exists whenever `(t^2 - 4p | ell) = +1` (or `0`), even though `ell \nmid N` (so `E_0[ell](F_p) = {O}`). Its Galois-invariant kernel subgroup `G_ell \subset E_0(\overline{F_p})` has monic kernel polynomial `h(x) = x^d - s_1 x^{d-1} + s_2 x^{d-2} - ... \in F_p[x]` of degree `d = (ell - 1)/2` dividing the `ell`-division polynomial `psi_ell(x) \in F_p[x]`.

Using Kohel's exact formulas from `h(x)` (with power sums `p_1 = s_1`, `p_2 = s_1^2 - 2 s_2`, `p_3 = s_1^3 - 3 s_1 s_2 + 3 s_3`):
- `v = 6 p_2 + 2 A d`, `w = 10 p_3 + 6 A p_1 + 4 B d`,
- Codomain `E_1: y^2 = x^3 + A' x + B'` with `A' = A - 5 v`, `B' = B - 7 w`,
- Rational map `psi(x, y) = (N(x) / h(x)^2, y * (N'(x) h(x) - 2 N(x) h'(x)) / h(x)^3)`, where
  `N(x) = (ell * x - 2 s_1) h(x)^2 - 2(3 x^2 + A) h'(x) h(x) + 4(x^3 + A x + B)(h'(x)^2 - h''(x) h(x))`.
Every candidate `h(x)` is accepted ONLY after verifying the exact polynomial morphism identity
`(x^3 + A x + B)(N'(x) h(x) - 2 N(x) h'(x))^2 == N(x)^3 + A' N(x) h(x)^4 + B' h(x)^6` in `F_p[x]`.
The dual `hat{psi}: E_1 -> E_0` is obtained by applying the same kernel finder on `E_1` at degree `ell`, selecting the unique normalized Vélu map landing on `(ell^4 A, ell^6 B)`, and composing with `(x, y) -> (x / ell^2, +/- y / ell^3)` with the unique sign satisfying `hat{psi}(psi(P)) == [ell]P`.

### 2.2 Curve Selection (Immutable Seed Stream)
From `SEEDS.json` (`splitmix64-v1`), we deterministically generate `24` ordinary prime-order curves `E_0(F_p)` across `12..18b` (`4x12b, 4x13b, 4x14b, 4x15b, 4x16b, 2x17b, 2x18b`) where `3`, `5`, and `7` all split in `End(E_0)` (`(t^2 - 4p | ell) = +1`) and BFS over `{3, 5, 7}`-isogenies yields `K = 8` distinct `j`-invariants (`E_0, ..., E_7`) at minimal chain depth (`<= 2`).

## 3. Experimental Panels

### Panel 1 — Positive Controls (Live Vélu Verification & Planted Weak-Representation Transport)
- **Control 1A (Exact Vélu Isomorphism & Dual Verification):** On all `24` prime-order curves (`12..18b`) and all three degrees `ell in {3, 5, 7}` (`72` depth-1 isogenies), test `160` random point pairs `(P, Q)` per `(curve, ell)` (`11,520` total pairs `>= 10,000`): verify `100.0%` on-curve image, `psi(P + Q) == psi(P) + psi(Q)`, and `hat{psi}(psi(P)) == [ell]P`.
- **Control 1B (Planted Weak-Representation Transport):** On each curve `E_0`, designate a non-trivial isogenous neighbor `E_weak = E_1` (`deg >= 3`) with a small `x`-interval `B_weak` (`16` `+/-` pairs on `E_weak`). Plant `16` target sums `R_j = psi_1^{-1}(P_1) + psi_1^{-1}(P_2)` (`384` total across `24` curves) with `P_1, P_2 in B_weak`. Verify that direct `x`-interval detection on `E_0` (matched size `16` `+/-` pairs) misses almost all planted targets while explicit transport `psi_1(R_j)` onto `E_weak` recovers `100.0%` (`384 / 384`) of planted hits.

### Panel 2 — Isogeny-Union Overlap, Pushforward Tautology & Exact `K`-Cancellation Audit
- **Panel 2A (Hypergeometric Pairwise Overlap Audit):** For each of the `24` curves and `K = 8` distinct isogenous neighbors, take `B_i = {P in E_i(F_p) : x(P) < X_i}` of exact cardinality `L_8 = M / 8` (`+/-` pairs) and pull back `U_i = psi_i^{-1}(B_i) \subset E_0(F_p)`. Across all `24 * binom(8, 2) = 672` unordered pairs `(i, j)`, compare exact pair-overlap `|U_i \cap U_j|_pairs` against the exact hypergeometric null on `(N - 1)/2` `+/-` classes (`mu = L_8^2 / ((N-1)/2)`), recording per-pair `Z`-scores and the pooled `Z`-score.
- **Panel 2B (Same-Base Pushforward Tautology):** Across all `24` curves, test `2,400` random points `R in E_0(F_p)` (`57,600` trials `>= 50,000`) across all `7` non-trivial neighbors `E_1..E_7` (`403,200` curve-point checks). Verify `100.0000%` (`0` exceptions) that `psi_i(R) in psi_i(B_0) + psi_i(B_0)` iff `R in B_0 + B_0` (`0` new relations).
- **Panel 2C (Live Scalar-Blind End-to-End ECDLP Solves: `K in {1, 2, 4, 8}` Union IC vs Matched `W = 16` Pollard Rho):**
  On all `24` curves (`12..18b`) with `2` cold scalar-blind targets per curve (`48` targets x `5` arms = `240` verified `[k_rec]G == Q` solves `>= 128`):
  - Hold total factor-base budget `M = K * L_K` (`+/-` pairs: `32, 40, 48, 56, 64, 80, 96` for `12..18b`) strictly constant across `K in {1, 2, 4, 8}`.
  - For each `K`, construct `B_union = union_{i=0}^{K-1} psi_i^{-1}(B_i)` using exact `x`-intervals `B_i` of size `L_K = M / K` on `E_i`.
  - Collect `|B_union| + 8` independent 1- or 2-sum relations `a_r G + b_r Q = P_1 (+ s P_2)` (`P_1, P_2 in B_union`), charging every real `F_p` multiplication (`fmul`) and inversion (`finv`, plus `ops30 = fmul + 30 * finv`) for both candidate additions `T = R - P_1` and explicit Vélu rational-map evaluations `psi_i(T)` (`i = 1..K-1`, reporting both direct unbatched and Montgomery-batched Vélu denominator costs!), then solve the exact `( |B_union| + 8 ) x |B_union|` linear system mod `N` by Gaussian elimination and assert `[k_rec]G == Q`.
  - Run matched cycle-free `W = 16` Brent Pollard rho with negation map on the exact same `48` targets (`ops30` and `fmul` charged identically).
  - Measure: (i) relation-yield ratio `yield(K) / yield(1)`, (ii) charged `fmul` and `ops30` inflation ratios `work(K) / work(1)`, (iii) OLS log-log scaling exponents vs `N` across `12..18b` for every arm.

### Panel 3 — Live `msolve 0.11.0` F4 Cross-Curve `S_3` Coupling (`E_0` + `psi_ell(E_0)`) vs Direct `E_0` `S_3`
- For `p in {103, 307, 1009}` and `deg(psi_ell) in {3, 5}` (`6` `(p, ell)` configurations x `2` planted decomposable targets = `12` direct + `12` coupled = `24` live `msolve 0.11.0` invocations, `timeout = 5 s` per call):
  - Select an ordinary non-anomalous prime-order curve `E_0(F_p)` (`N != p`) having explicit `F_p`-rational Vélu `ell`-isogeny `psi_ell : E_0 -> E_1`, choose `F_0` (`|F_0| = 8` distinct `x`-coordinates of points in `E_0(F_p)`), and plant `Q = P_1 + P_2` with `x(P_1), x(P_2) in F_0`.
  - **Direct System:** `S_3^{(E_0)}(x_1, x_2, x_Q) = 0, V_0(x_1) = 0, V_0(x_2) = 0` in `F_p[x_1, x_2]` (DRL).
  - **Coupled System:** add `u_1 h(x_1)^2 - N(x_1) = 0`, `u_2 h(x_2)^2 - N(x_2) = 0`, `S_3^{(E_1)}(u_1, u_2, psi_x(x_Q)) = 0` in `F_p[u_1, u_2, x_1, x_2]` (DRL).
  - Parse `msolve -v 2 -g 2 -t 1` outputs to extract: (a) exact reduced Groebner bases and exact root-set parity over `F_0 x F_0` (plus exact equality of the `(x_1, x_2)`-projection GB), (b) exact peak F4 Macaulay matrix dimensions (`rows x cols` and `cells = rows * cols`), `#rows reduced`, and wall time.

### Panel 4 — Zero-Dependency Core Lean 4 (`v4.34.1`) Formal Verification
- Constructively prove `>= 55` theorems (`0 sorry`, standard axioms `propext`/`Classical.choice`/`Quot.sound` only, `lake build < 15 s`) in `lean/IsogenyUnionFactorBase.lean` covering:
  1. **Isomorphism Relation-Set Invariance:** exact bijection of `m`-sum relation tuples under any group isomorphism `psi : G_1 -> G_2` (`0` new relations).
  2. **Multi-Curve Union Dimension-Yield Exact Cancellation:** cardinality bound `|union_{i<K} U_i| <= K * L`, exact `m`-sumset coverage dominance by a single base of size `M = K * L`, and strict per-trial cost dominance `c_K = K * c_1 > c_1` for all `K >= 2`, `c_1 >= 1`.
  3. **Exact Dual-Isogeny Identity & Prime-Order Bijectivity:** `hat{psi} o psi = [ell]` and `gcd(ell, N) = 1 => psi` is a bijection on an order-`N` group.
  4. **Algebraic Redundancy of Pullback `S_m`:** any zero-sum tuple `sum P_j = Q` automatically satisfies `sum psi(P_j) = psi(Q)`, so adjoining `S_m^{(E_1)} o psi` strictly preserves the zero set (`0` new constraints).

## 4. Falsification & Invalidation Rules

- **Falsifier (would refute obstruction):** Any verified prime-order curve family where (a) `K`-curve union IC achieves a statistically significant relation-yield excess (`yield(K)/yield(1) > 1.15` at `p < 1e-3`) or beats `K = 1` IC in charged `ops30`/`fmul`, OR (b) beats matched `W = 16` Pollard rho with scaling exponent `< 0.50`, OR (c) cross-curve `S_3` coupling strictly narrows the solution set or shrinks F4 Macaulay matrices vs direct `E_0` `S_3`.
- **Invalidation (aborts study as buggy):** Any Vélu isomorphism/dual check fails (`< 100%`), Control 1B fails (`< 100%`), any ECDLP solve fails `[k_rec]G == Q`, any `msolve` call fails/times out or mismatches solution sets on a planted target, or Lean 4 contains any `sorry` or non-standard axiom.
