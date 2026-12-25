# Protocol: Cuspidal `G_a` and Nodal `G_m` Generalized-Jacobian Coboundary Splitting vs Anomalous and MOV/Frey–Rück Transfers (`GEN-JAC-COBOUNDARY-AND-MOV`)

- **Study ID:** `GEN-JAC-COBOUNDARY-AND-MOV` (`prime_field_genjac_coboundary_20261221`)
- **Branch:** `research/prime-genjac-coboundary-20261221`
- **Standing:** Public synthetic toy prime-field elliptic curves only (`p <= 4,194,287`). Every empirical measurement, count, and ratio carries `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research question

Every nonsingular elliptic curve `E: y^2 = x^3 + a x + b` over `F_p` (`p >= 5`) admits non-split one-dimensional algebraic (and `p`-adic Witt) abelian group extensions over `F_p`:

1. **Cuspidal (`G_a` / vectorial extension `J_{2(O)}(F_p)`):**
   `0 -> F_p -> G_a(E)(F_p) -> E(F_p) -> 0`, defined by Semaev's second-kind differential / chord-tangent slope 2-cocycle `f_add(P, Q) in F_p` (`0` when `P = O`, `Q = O`, or `P + Q = O`; `(y_2 - y_1) / (x_2 - x_1) mod p` when `x_1 != x_2`; `(3 x_1^2 + a) / (2 y_1) mod p` when `P = Q` and `2 P != O`), together with an independent **Witt-carry `G_a` extension** `0 -> F_p -> E_tilde(Z / p^2 Z) -> E(F_p) -> 0` defined via Hensel section `sigma: E(F_p) -> E_tilde(Z / p^2 Z)` on a non-canonical lift `E_tilde`.
2. **Split nodal (`G_m` generalized Jacobian `J_{m_split}(F_p)` with 2-point modulus `m_split = (P_0) + (-P_0)`, `P_0 in E(F_p)`, `2 P_0 != O`):**
   `0 -> F_p^* -> J_{m_split}(F_p) -> E(F_p) -> 0`, defined by the Weil-reciprocity multiplicative 2-cocycle `f_mul(P, Q) = val_{P_0}(l_{P, Q}) / val_{-P_0}(l_{P, Q}) in F_p^*` where `div(l_{P, Q}) = (P) + (Q) + (-(P + Q)) - 3(O)` and `val_R(h) = (h * (x - x_0)^{-ord_R(h)})(R)` removes support collisions at `+-P_0` without exception.
3. **Inert nodal (`G_m` generalized Jacobian `J_{m_inert}(F_p)` with Galois-conjugate 2-point modulus `m_inert = (P_0) + (P_0^p)`, `P_0 = (x_0, y_0) in E(F_{p^2}) \ E(F_p)`, `x_0 in F_p`, `y_0^p = -y_0`, `P_0^p = -P_0`):**
   `0 -> T_1(F_p) -> J_{m_inert}(F_p) -> E(F_p) -> 0` into the norm-1 torus `T_1(F_p) = {z in F_{p^2}^* : z^{p + 1} = 1}` of order `p + 1`, defined by `f_inert(P, Q) = val_{P_0}(l_{P, Q}) / (val_{P_0}(l_{P, Q}))^p in T_1(F_p)`.

Given a prime-order subgroup `<G> subset E(F_p)` of odd prime order `r` and a target `Q = [k] G`, lifting `P in {G, Q}` to `(P, e_A)` (`e_A = 0` additively or `1` multiplicatively) and computing `[r]_Ext (P, e_A) = (O, c(P))` in `O(log r)` extension steps extracts the fiber invariant `c(P) in A`. Because each 2-cocycle is symmetric (`f(P, Q) = f(Q, P)`), `Ext` is abelian and `[r]_Ext` is an endomorphism satisfying the universal extension identity:
`c(P) +_A c(R) -_A c(P + R) = [r]_A f(P, R)`.

We test whether:
- **Ordinary prime-order regime (`r = #E(F_p)` prime, `r != p`, `p >= 17`):** Hasse's bound `(p + 1 - r)^2 <= 4 p` forces `gcd(r, p) = gcd(r, p - 1) = gcd(r, p + 1) = 1`, so `[r]_A` is invertible on all three kernels (`F_p`, `F_p^*`, `T_1(F_p)`), splitting every cocycle as an exact Schur–Zassenhaus coboundary `s(P) = (P, -[r]_A^{-1} c(P))` where `s(Q) = [k]_Ext s(G)` collapses to `0 = 0` / `1 = 1` with `0.000000` bits of conditional mutual information about `k` beyond `(G, Q)` `[pcc:unverified]`.
- **Sub-rho positive-control regimes (`gcd(r, #A) = r > 1`):** When `r | #A` (`#A = m * r`), `[m]_A ([r]_A f(P, R)) = [#A]_A f(P, R) = e_A` annihilates the cocycle twist and turns `tau(P) = [m]_A c(P)` into an exact transfer homomorphism:
  1. `r = p` (`m = 1`, anomalous `G_a` lift): `k = c_add(Q) * c_add(G)^{-1} mod p` recovers `k` in `O(log p)` operations `[pcc:unverified]`.
  2. `r | p - 1` (`m = (p - 1)/r`, `k_emb = 1` split nodal `G_m` Frey–Rück/Tate transfer): `tau_1(P) = c_mul(P)^{(p - 1)/r} in mu_r subset F_p^*` transfers ECDLP to `F_p^*`, where smooth-prime index calculus over `F_r` recovers `k` and beats matched Pollard rho in counted `F_p` multiplications as `p` grows `[pcc:unverified]`.
  3. `r | p + 1` (`m = (p + 1)/r`, `k_emb = 2` inert nodal `G_m` MOV/Frey–Rück transfer): `tau_2(P) = c_inert(P)^{(p + 1)/r} in mu_r subset T_1(F_p) subset F_{p^2}^*` transfers `E[r](F_p)` non-degenerately into `mu_r subset T_1(F_p)` `[pcc:unverified]`.

## 2. Experimental matrix and counted metrics

1. **Regime I — Ordinary prime-order coboundary test (`p in {1009, 10007, 65537}`):**
   - Exhaustive curve census at `p = 17` (all non-singular `(a, b) in F_{17}^2`) and deterministic seeded scan of `256` non-singular curves at `p = 1009` verifying `gcd(r, p) = gcd(r, p - 1) = gcd(r, p + 1) = 1` on `100%` of prime-order curves with `r != p` `[pcc:unverified]`.
   - Across `p in {1009, 10007, 65537}`, `4` seeded ordinary prime-order curves (`r = #E(F_p)` prime, `r != p`) per prime x `16` planted targets `k in {1, ..., r - 1}` = `192` instances evaluated across all four extension arms (`cuspidal_ga`, `witt_carry_ga`, `split_nodal_gm`, `inert_nodal_gm`):
     - `32` random 2-cocycle triple checks `(P, R, S)` per curve/arm (`1,536` triple checks total).
     - Exact section homomorphism check `s(P) +_Ext s(R) == s(P + R)` and target identity `s(Q) == [k]_Ext s(G)` across all `192` instances per arm.
     - Conditional mutual information `I(K; C(G), C(Q) | G, Q)` measured across basis re-presentations `(G_u = [u] G, k_u = u^{-1} k mod r)` holding `Q = [k_u] G_u` fixed (`16` distinct presentations per instance), verifying `c(Q)` depends purely on `Q` (`0.000000` bits about `k_u` given `G_u, Q`, and naive unsplit ratio recovery rate `c_add(Q) * c_add(G)^{-1} mod p == k mod p` consistent with random `O(1/r)` noise) `[pcc:unverified]`.

2. **Regime IIa — Anomalous `r = p` `G_a` positive control (`p = 1009`):**
   - `4` distinct seeded anomalous curves (`#E(F_{1009}) = 1009`) x `32` planted targets `k in {1, ..., 1008}` = `128` instances, comparing exact counted `F_p` multiplications of `k_hat = c_add(Q) * c_add(G)^{-1} mod p` (and `c_witt(Q) * c_witt(G)^{-1} mod p`) against matched deterministic Jacobian-coordinate Pollard rho on the identical `(E, G, Q)` instances `[pcc:unverified]`.

3. **Regime IIb — `k_emb = 1` (`r | p - 1`) split nodal `G_m` transfer + `F_p^*` index calculus:**
   - Explicit Fermat-prime boundary check at `p = 65537`: verify `p - 1 = 2^{16}` admits `0` odd prime divisors `r | p - 1` (whereas `p + 1 = 65538 = 198 * 331` admits `k_emb = 2` transfer at `r = 331`), paired with adjacent 16-bit prime `p = 65543` (`p - 1 = 2 * 32771`) `[pcc:unverified]`.
   - `5`-step `k_emb = 1` scaling ladder: `(p = 10007, r = 5003, c = 2)`, `(p = 65543, r = 32771, c = 2)`, `(p = 262147, r = 43691, c = 6)`, `(p = 1048589, r = 262147, c = 4)`, and `(p = 4194287, r = 2097143, c = 2)`, with `32` planted targets `k` per prime (`160` solves total):
     - Transfer `g_1 = c_mul(G)^{(p - 1)/r} mod p` and `y_1 = c_mul(Q)^{(p - 1)/r} mod p` into `mu_r subset F_p^*`.
     - Solve `g_1^k = y_1 (mod p)` via smooth-prime index calculus over `F_r` (`FB = {primes <= B(p)}`, `F_r` Gaussian elimination, randomized smooth descent `y_1 * g_1^s mod p`), recording exact `F_p` multiplications (both amortized across the `32`-target batch and cold single-target total) against matched Jacobian Pollard rho on the exact same `160` targets `[pcc:unverified]`.

4. **Regime IIc — `k_emb = 2` (`r | p + 1`) inert nodal `G_m` MOV/Frey–Rück transfer (`p in {1009, 10007, 65537, 262147}`):**
   - Subgroups `r in {101, 139, 331, 65537}` dividing `p + 1` (`16` planted targets per prime = `64` solves), verifying `tau_2(P) = c_inert(P)^{(p + 1)/r} in mu_r subset T_1(F_p) subset F_{p^2}^*` is non-degenerate (`tau_2(G) != 1`) and recovers `100%` of planted `k` via `T_1(F_p)` baby-step giant-step in `F_{p^2}^*` `[pcc:unverified]`.

## 3. Controls and Otto harness (`otto_lab/`)

- **Otto hypothesis test:** Baseline `ordinary_prime_order` (ordinary prime-order `E(F_p)` scalar recovery rate in ppm from extension fiber equations) + negative A/A control `ordinary_prime_order_aa` on disjoint seeds (`0 ppm`), against positive transfer controls `anomalous_ga_transfer` (`1,000,000 ppm` recovery), `kemb1_gm_ic_transfer` (`1,000,000 ppm` recovery), and `kemb2_inert_gm_transfer` (`1,000,000 ppm` recovery), plus candidate ordinary coboundary arms `ordinary_cuspidal_ga` and `ordinary_nodal_gm` testing whether extension fibers extract scalar recovery above `0 ppm` `[pcc:unverified]`.

## 4. Core Lean 4 obligation (`lean/GenJacCoboundary.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) `[pcc:unverified]`:
1. **Hasse exclusion of `r | p - 1` and `r | p + 1` at `p >= 17`:** For any odd `p >= 17` (`p % 2 = 1`) and odd `r` (`r % 2 = 1`) satisfying `(p + 1 - r) * (p + 1 - r) <= 4 * p`, prove both `¬ (r ∣ p - 1)` and `¬ (r ∣ p + 1)` `[pcc:unverified]`.
2. **Schur–Zassenhaus abelian coboundary splitting and transfer corollary:** For any finite group `G` of order `r` (with translation-invariant enumeration, instantiated concretely on cyclic `Z / r Z`) and any 2-cocycle `f: G -> G -> A` into an abelian group `A`, summing over `G` yields `S(y) + S(z) = S(y + z) + r • f(y, z)` `[pcc:unverified]`:
   - When `r` is invertible on `A` (`invR (r • a) = a`), `h(y) = -invR(S(y))` splits `f(y, z) = h(y + z) - h(y) - h(z)` as an exact coboundary so `s(x) = (x, h(x))` is an exact homomorphism into `G x_f A` satisfying `s([k] g) = [k]_Ext s(g)` identically for all `k : Nat` `[pcc:unverified]`.
   - Conversely, when `(m * r)` annihilates `A` (`(m * r) • a = 0`), `tau(y) = m • S(y)` is an exact transfer homomorphism `tau(y + z) = tau(y) + tau(z)` `[pcc:unverified]`.
