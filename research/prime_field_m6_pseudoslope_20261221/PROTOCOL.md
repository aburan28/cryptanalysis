# Protocol: Boolean-Macaulay / Polynomial-Calculus Refutation-Degree Slope of Bit-Encoded Semaev (`M6-PSEUDO-SLOPE-20261221`)

- **Study ID:** `M6-PSEUDO-SLOPE-20261221`
- **Branch:** `research/prime-m6-pseudoslope-20261221`
- **Origin:** Wave 7A — Mythos 5.1 one-month bet `M6-PSEUDO-SLOPE` (proof-complexity / Boolean-Macaulay refutation-degree slope for bit-encoded prime-field Semaev systems).
- **Standing:** Public synthetic toy prime-field curves only (`12..20`-bit primes `p in {4093, 16411, 65537, 524309}`). Every empirical measurement, degree, and fitted slope carries `[pcc:unverified]`. No `PCC-*` identifier is minted.

## 1. Research question

Let `E: y^2 = x^3 + A x + B` be an ordinary Weierstrass curve over a prime field `F_p` (`12..20` bits), and encode an interval factor base `V = [0, 2^b) subset F_p` via binary bit variables

`x_i = sum_{j=0}^{b-1} 2^j b_{i,j}` (`i = 1, ..., m`, `b in {3, 4, 5, 6, 7}`)

subject to the Boolean axioms `B = {b_{i,j}^2 - b_{i,j} = 0}` together with:
- **`m = 2`:** Semaev's third summation polynomial `S_3(x_1, x_2, x_R) = 0`, where
  `S_3(X_1, X_2, X_3) = (X_1 - X_2)^2 X_3^2 - 2[(X_1 + X_2)(X_1 X_2 + A) + 2 B] X_3 + (X_1 X_2 - A)^2 - 4 B (X_1 + X_2)`;
- **`m = 3` (chained `S_4`):** both the chained quadratic-auxiliary presentation `S_3(x_1, x_2, w) = 0, S_3(w, x_3, x_R) = 0` (`w` free in `F_p`, bits reduced modulo `B`) and the resultant-eliminated pure-Boolean presentation `S_4(x_1, x_2, x_3, x_R) := Res_w(S_3(x_1, x_2, w), S_3(w, x_3, x_R)) = 0` in the `N = 3 b` Boolean variables.

Does the minimal Boolean Macaulay / Polynomial-Calculus refutation degree `D_min(b)` on UNSAT targets remain `O(1)` (`slope <= 0.03/bit`, firing the sub-rho breakthrough falsifier) `[pcc:unverified]`, or does `D_min(b)` grow linearly with `b` (`slope >= 0.10/bit`, establishing that the F4 degree barrier is an intrinsic proof-complexity floor of bit-encoded Semaev) `[pcc:unverified]`?

## 2. Exact Galois-clean panel design (`16` targets per `(m, b)`)

To eliminate algebraic-closure (`bar{F}_p \ F_p`) twist phantoms between `E(F_p)` group decomposition, Boolean Macaulay over `F_p`, and `msolve` over `bar{F}_p`, we select four deterministic primes spanning `12..20` bits and ordinary curves `E: y^2 = x^3 + A x + B` (`4 A^3 + 27 B^2 != 0 mod p`, `j not in {0, 1728}`) whose cubic `x^3 + A x + B` is irreducible over `F_p` (so `E(F_{p^2})[2] = {O}`):

1. `p = 4093` (`12` bits): `y^2 = x^3 + 3 x + 6`
2. `p = 16411` (`15` bits): `y^2 = x^3 + 3 x + 20`
3. `p = 65537` (`17` bits): `y^2 = x^3 + 3 x + 5`
4. `p = 524309` (`20` bits): `y^2 = x^3 + 3 x + 5`

For every target `R = (x_R, y_R) in E(F_p)` we enforce `x_R >= 2^b` (`x_R not in [0, 2^b)`). Because `E(F_{p^2})[2] = {O}` and `x_R not in [0, 2^b)`, Frobenius invariance (`sigma(P_i) = +-P_i` for `x(P_i) in F_p`) implies `2 sum_{twist} P_i = O`, hence `sum_{twist} P_i = O`; for `m in {2, 3}` with `x_i in [0, 2^b)` and `x_R >= 2^b`, zero summands can lie on the quadratic twist, and for `m = 3` the intermediate coordinate `w = x(P_1 + P_2) = x(R - P_3)` is forced into `F_p` without `F_{p^2} \ F_p` roots.

For each of the `10` cells `(m, b) in {2, 3} x {3, 4, 5, 6, 7}`, we sample `16` deterministic targets (`4` per prime = `2` SAT + `2` UNSAT per prime, giving `8` SAT + `8` UNSAT per `(m, b)` cell, `160` Semaev targets total):
- **SAT targets (`8` per `(m, b)`):** `4` diagonal/unique-witness targets `R = [m] P_1` (`x(P_1) in [0, 2^b)`, `x_R >= 2^b`, preferring unique `[0, 2^b)^m` decomposition so `D = 1` linear bits are uniquely determined) and `4` distinct-summand planted targets `R = P_1 + ... + P_m` (`x(P_i) in [0, 2^b)` distinct, `x_R >= 2^b`), partitioned into `target_set in {0, 1}` for A/A comparison.
- **UNSAT targets (`8` per `(m, b)`):** `2` seeded on-curve points `R in E(F_p)` (`x_R >= 2^b`) per prime checked by exhaustive `[0, 2^b)^m` ground-truth search to have `0` decompositions, partitioned into `target_set in {0, 1}` for A/A comparison `[pcc:unverified]`.

## 3. Instruments and measured degree metrics

Every polynomial generator is reduced modulo `b_{i,j}^2 = b_{i,j}` to squarefree multilinear form over `F_p`. On each cell `(m, b)` we run three cross-checked instruments:

1. **Pure-Rust Exact Gaussian-Elimination Multilinear Boolean-Macaulay / PC Solver (`D_pc`):**
   - Reduces every bit product modulo `b_{i,j}^2 = b_{i,j}` (bitwise OR on `u32` bitmasks) into the space of monomials of degree `<= D` (ordered descending by total degree, constant `1` last, linear `D = 1` bits immediately above `1`).
   - Maintains an exact `F_p` RREF basis of the degree-`D` Macaulay / Polynomial-Calculus closure `V_D` (inserting generators of degree `<= D` and iteratively multiplying every RREF pivot row of degree `<= D - 1`, or degree-`D` row sharing bit variables, by each variable modulo `b_{i,j}^2 = b_{i,j}` whenever reduced degree stays `<= D`, until fixed point).
   - **UNSAT targets:** `D_pc` is the minimal `D` for which `1 in V_D` (constant column receives a pivot). Uncensored up to `MAX_MACAULAY_COLS = 18000` columns (covering `100%` of `m = 2, b in {3..7}` up to full degree `2 b = 14`, `100%` of `m = 3` chained `b in {3, 4}`, and up to `D = 6` at `m = 3, b = 5`, `D = 5` at `b = 6`, and `D = 4` at `b = 7`; cells exceeding `18000` columns without refuting record certified lower bound `D_pc > D_reached`).
   - **SAT targets:** checks `1 not in V_D` (`0` false refutations) and measures linear `D = 1` bit determination rank in the RREF of `V_D` (`linear_rank == m b` uniquely recovering every bit `b_{i,j}` on unique-solution SAT targets, and matching the exact affine hull codimension `m b + 1 - affdim(S)` of the ground-truth solution set `S subset {0, 1}^{m b}` on symmetric multi-solution SAT targets) `[pcc:unverified]`.

2. **Pure-Rust Exact Uncensored Static Boolean-Macaulay / Nullstellensatz Solver (`D_nss`):**
   - For single-polynomial pure-Boolean `S_3` (`m = 2`) and resultant-eliminated `S_4 = Res_w(S_3, S_3)` (`m = 3`), checks `1 in span_{deg(u) <= k}((u * F) mod B)` across `b in {3, 4, 5, 6, 7}` (`100%` uncensored across all `80` UNSAT targets for both `m = 2` and `m = 3`, `N = m b <= 21`).
   - Because `F(v) != 0` on `{0, 1}^N` implies multiplication by `F` is a linear bijection on `F_p[b]/(b^2 - b)`, the unique certificate `H * F = 1 mod B` is `H(v) = F(v)^{-1}`, whose exact multilinear degree `k_min = deg(F^{-1})` is computed over `F_p` via exact Boolean Zeta/Mobius inversion on `{0, 1}^N` and cross-checked against explicit static Macaulay Gaussian elimination on every `N <= 10` cell (`0` discrepancies required).

3. **External Cross-Check (`msolve` 0.11.0 F4 Solving Degree `D_f4`):**
   - Runs `/home/adamburan/.local/bin/msolve -f IN -o OUT -v 2 -t 8` on the identical Boolean-encoded polynomial system (`b_{i,j}^2 - b_{i,j}` plus `S_3` at `m = 2` and `w`-first chained `S_3(x_1, x_2, w), S_3(w, x_3, x_R)` at `m = 3`) under a per-target cap `timeout_s = 15`.
   - Parses `solving_degree` (maximum `deg` column in the initial F4 Gröbner block) and SAT/UNSAT status (`[-1]` vs finite closure degree), recording uncensored degrees on all completing cells and lower bounds (`solving_degree_is_lower_bound = true`) if any `m = 3, b >= 5` cell exceeds `15 s`.

## 4. Controls

- **Positive control (planted linear-parity & quadratic-XOR-parity UNSAT systems):** For every `(m, b)` and prime `p`, we run both (a) an `N`-bit linear odd-parity cycle `{b_0 - b_1, ..., b_{N-2} - b_{N-1}, b_{N-1} + b_0 - 1}` and (b) a genuinely nonlinear degree-2 multilinear XOR odd-parity cycle `{b_k + b_{k+1} - 2 b_k b_{k+1}}_{k=0}^{N-2} U {b_{N-1} + b_0 - 2 b_{N-1} b_0 - 1}` modulo `B`. Both must refute at constant `D_pc in {1, 2}` and `D_f4 = 2` with `slope = 0.00/bit` across `b = 3..7` `[pcc:unverified]`.
- **Exhaustive ground-truth oracle:** Every `(m, b)` target is checked against exhaustive evaluation of `S_{m+1}` and exact group-law summation over `[0, 2^b)^m`; `0` SAT/UNSAT mismatches allowed.
- **A/A control:** `target_set = 0` (`4` UNSAT + `4` SAT per `(m, b)`) vs `target_set = 1` (`4` UNSAT + `4` SAT per `(m, b)`), comparing fitted `D_min(b)` slopes across `b = 3..7`.

## 5. Decision rule and Lean 4 obligation

- **OLS slope metric:** Ordinary least-squares slope of per-`b` mean UNSAT refutation degree `D_min(b)` vs `b in {3, 4, 5, 6, 7}` (`D_pc` and `D_nss` for `m = 2`; `D_nss` uncensored across `b = 3..7` plus `D_pc` exact/lower-bound monotonicity check across `b = 3..7` for `m = 3`).
- **Falsifier (breakthrough lead):** `D_min(b)` slope `<= 0.03/bit` across `b = 3..7` at `m = 2` or `m = 3` with all controls passing `[pcc:unverified]`.
- **Proof-complexity barrier confirmed:** `D_min(b)` grows with `b` at fitted slope `>= 0.10/bit` at both `m = 2` and `m = 3`, all controls pass (`0` SAT/UNSAT disagreements, positive control `slope = 0.00/bit`), `otto audit` passes, and `lean/BooleanMacaulay.lean` compiles under `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only (proving `b * b = b -> b^(k + 1) = b` for all `k : Nat`, univariate Boolean reduction to affine degree `<= 1`, and multivariate reduction modulo `{b_i^2 = b_i}` to squarefree multilinear polynomials of per-variable degree `<= 1`) `[pcc:unverified]`.
