# Protocol: Wave 82A — Arithmetic Dynamics of Elliptic Lattès Rational Maps (`f_2(x)` & `f_3(x)` on `P^1(F_p)`): Pure Periodicity, Even-Order Preperiodic Trees, Disjoint Orbit Partitions, & Lattès-Mixed Pollard Rho (`PRIME-LATTES-MAP-ARITHMETIC-DYNAMICS-ORBIT-20261225`)

- **Study ID:** `PRIME-LATTES-MAP-ARITHMETIC-DYNAMICS-ORBIT-20261225`
- **Experiment ID:** `EXP-PLAD-001`
- **Date Frozen:** `2026-12-26`
- **Seed Manifest:** `research/prime_field_lattes_map_arithmetic_dynamics_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

This study performs a complete, falsifiable arithmetic-dynamics audit of the elliptic Lattès doubling map `f_2(x) = x([2]P)` (degree `4`) and tripling map `f_3(x) = x([3]P)` (degree `9`) on `P^1(F_p)` for short Weierstrass elliptic curves `E/F_p : y^2 = x^3 + A x + B`, answering whether Lattès dynamical structure (functional-graph periodicity, preperiodic trees, small multiplicative order `ord_N(2)`, `2`-adic arboreal preimages, or Lattès-mixed random walks) yields any advantage over standard `W = 16` negation-reduced `<-1>`-Pollard rho on cold prime-order `E(F_p)` [pcc:unverified].

The study executes four panels:

1. **Panel 1 — Live Positive Control A: Exact `f_2` (deg `4`) & `f_3` (deg `9`) Functional-Graph Signature vs Even-Order Preperiodic Trees & Random Degree-`4` Rational Maps (`10b..14b` Exhaustive Graphs):**
   - Implement exact `x`-only Lattès rational maps over `F_p`:
     - `f_2(x) = (x^4 - 2 A x^2 - 8 B x + A^2) / (4 (x^3 + A x + B))`
     - `f_3(x) = phi_3(x) / psi_3(x)^2`, where `psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2`, `psi_2^2 = 4(x^3 + A x + B)`, `psi_4_tilde = 2 x^6 + 10 A x^4 + 40 B x^3 - 10 A^2 x^2 - 8 A B x - 2 A^3 - 16 B^2`, and `phi_3(x) = x * psi_3(x)^2 - psi_2^2 * psi_4_tilde`.
   - Cross-check exact equality `f_2(x(P)) == x([2]P)` and `f_3(x(P)) == x([3]P)` across `24,000` random non-identity points (`1,200` points per curve across `20` prime-order curves at `10b..14b`; invalidation gate: `100.0%` exact match, `0` mismatches) [pcc:unverified].
   - Build complete exhaustive functional graphs of `f_2 : P^1(F_p) -> P^1(F_p)` across `20` prime-order curves `E(F_p)` (`4` curves each at `b in {10, 11, 12, 13, 14}`), their exact quadratic twists `E'(F_p)` (noting the parity conservation law `#E + #E' = 2(p + 1)` which forces `#E'` to also be odd when `N = #E` is odd prime!), **20 matched same-prime even-order curves & their even-order quadratic twists** `(E_even(F_p), E'_even(F_p))` with cyclic `2`-Sylow subgroup (`2^e | #E_even`, `e >= 2`, `2^{e'} | #E'_even`, `e' >= 1`), and **`80` matched random degree-`4` rational maps** `g(x) = P_4(x) / Q_3(x)` (`4` replicates per prime `p`, monic deg-`4` numerator coprime to deg-`3` denominator) [pcc:unverified]:
     - **Prime-order `E(F_p)` (and its odd-order quadratic twist `E'(F_p)`):** `100.0%` pure bijection (`mu = 0`, `0` tail nodes, `0` merges on all of `P^1(F_p)`), and every non-identity point of `E(F_p)` lies on a cycle of uniform exact length `L_2 = ord_{(Z/NZ)^*/{+-1}}(2)` (and `L_3 = ord_{(Z/NZ)^*/{+-1}}(3)` under `f_3`) [pcc:unverified].
     - **Matched same-prime even-order curves & twists `(E_even, E'_even)`:** `100.0%` exact `e`-depth binary preperiodic trees (`max_tail == e = v_2(#E_even)` on `X(E_even)` and `max_tail == e' = v_2(#E'_even)` on `X(E'_even)` whenever the `2`-Sylow subgroup is cyclic, or exact `2`-exponent `e_1` in general), with exact non-identity tail fraction `(2^e - 1) / 2^e` above periodic nodes [pcc:unverified].
     - **Matched random degree-`4` rational maps `g(x)`:** Flajolet–Odlyzko `rho`-tail statistics (`mean mu ~ sqrt(pi * p / 8)`, `~98..99%` non-periodic tail nodes), separating from Lattès `f_2` by `> 50 sigma` [pcc:unverified].

2. **Panel 2 — Live Positive Control B: Planted On-Orbit (`Q = [+-2^t]G`) & Small-`ord_N(2)` Mersenne/Fermat-Factor Controls vs Disjoint-Cycle Partition Trap (`12b..20b` + `24b/31b` Showcase):**
   - Construct `8` explicit prime-order curves `E(F_p)` across `12b..20b` whose prime orders `N` divide `2^L - 1` or `2^L + 1` with `L_2 <= 33`: `N in {2731 (L_2=13), 8191 (13), 43691 (17), 65537 (16), 131071 (17), 174763 (19), 524287 (19), 599479 (33)}`, plus `2` high-bit small-`L_2` showcase curves (`N = 15790321` at `24b`, `L_2 = 28`; `N = 2^31 - 1 = 2147483647` at `31b`, `L_2 = 31`), alongside `8` generic cold prime-order curves (`12b..20b`, `L_2 = Theta(N)`) [pcc:unverified].
   - **Planted On-Orbit Recovery (`Q = [+-2^t]G`):** Run `x`-only Lattès orbit recovery (`16` targets per `12b..20b` curve = `128` solves, plus `4` per showcase curve = `8` solves) against matched `W = 16` `<-1>`-Pollard rho (`100.0%` verified `[k_rec]G == Q`), certifying exact `O(L_2)` recovery beating rho by `>= 50x` at `19b` and `>= 1,000x` at `31b` [pcc:unverified].
   - **Disjoint-Orbit Partition & Cold Target Observables:** Verify `(N - 1) / 2 == num_orbits * L_2` on all curves. Evaluate `16,384` cold random targets (`2,048` per curve across all `8` small-`L_2` curves, plus `16,384` across the `8` generic curves):
     - Confirm empirical on-orbit hit rate matches `2 * L_2 / (N - 1)` (approaching `0%` for small `L_2`) [pcc:unverified].
     - Compute Lattès orbit observables (`x(f_2^t(Q))`, `f_2^t(x(Q)) & 1`, `Legendre(f_2^t(x(Q)))` for `t in {1, 2, 4}`) against `LSB(k_c)`, `MSB(k_c)` (canonical `k_c = min(k, N-k)`), `LSB(k)`, `MSB(k)`, and `k < N/2`, reporting `AUC`, Miller–Madow bias-corrected `MI_bc` (bits), and `|Z|` (calibrated against a live `F_p^*` Legendre positive control achieving `AUC = 1.0000`, `MI_bc = 1.0000` bits, `Z > 100 sigma`) [pcc:unverified].

3. **Panel 3 — Core Cold Prime-Field `E(F_p)` Audit: Pure Lattès Non-Collision, `2`-Adic Arboreal Preimage Collapse, & Live Lattès-Mixed Pollard Walk vs Standard `W = 16` `<-1>`-Rho (`12b..18b`):**
   - **Pure Lattès Non-Collision:** Across `14` prime-order curves (`2` per bit size `b in {12, 13, 14, 15, 16, 17, 18}`), iterate pure `f_2` from `32` random starting points per curve (`448` trajectories, up to `min(2*sqrt(N), 2048)` steps each): verify `0` distinct-point collisions and `0/448` cold ECDLP solves [pcc:unverified].
   - **`2`-Adic Arboreal Preimage Collapse (`t = 1..16`):** Using exact Cantor–Zassenhaus root-finding over `F_p` on the degree-`4` preimage polynomial `N_2(u) - x * D_2(u) = 0`, trace `8` targets per curve (`112` chains x `16` depths = `1,792` preimage inversions) and verify `100.0%` unique `F_p`-rational preimage (`root_count == 1`, `0` branching, exact match to `x([2^{-t} mod N]Q)`), contrasted against matched even-order curves showing `2`-way binary preimage branching [pcc:unverified].
   - **Live `lattes_mixed_rho_w16` vs Standard `W = 16` `<-1>`-Rho:** Solve `32` cold targets per curve across `14` curves (`448` solves per solver) using:
     1. `standard_rho_w16`: pure `W = 16` additive `<-1>`-Pollard rho (`16` precomputed additive jumps, `O(1)` RAM).
     2. `lattes_mixed_rho_w16`: `W = 16` `<-1>`-rho replacing `4/16` branches with exact Lattès `f_2(x)` rational-map doubling + `y`-recovery (`O(1)` RAM).
     3. `tangent_mixed_rho_w16`: `W = 16` `<-1>`-rho replacing `4/16` branches with Weierstrass tangent doubling (`O(1)` RAM).
     Verify `100.0%` (`448/448` each) `[k_rec]G == Q`, identical `alpha_gops ~ 0.50`, and measure exact `fmul`, `fsqr`, `finv` overhead [pcc:unverified].

4. **Panel 4 — Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization (`lean/LattesMapArithmeticDynamics.lean`):**
   - `>= 80` constructive `0-sorry` theorems, zero external dependencies, standard axioms only, `< 15 s` `lake build`, proving:
     1. Exact algebraic derivation of `f_2(x)` from Weierstrass tangent slope, twist invariance, and projective non-vanishing on prime-order curves.
     2. Odd-modulus doubling bijection, zero-collision injectivity, unique `2`-adic preimage collapse, and pure-periodicity (`mu = 0`).
     3. Uniform doubling cycle length `L_2` on prime order `N`, orbit-equivalence disjointness, exact orbit-partition counting `(N - 1) / 2 = num_orbits * L_2`, and concrete Mersenne/Fermat instantiations.
     4. Quadratic-twist parity conservation (`#E + #E' = 2(p+1)`) and exact `e`-depth preperiodic tail & `2`-to-`1` merge theorem for even-order groups (`2^e | M`).
     5. Bijection zero-collision impossibility and mixed-walk field-multiplication overhead theorems [pcc:unverified].

## 2. Invalidation & Hygiene Gates

- `SEEDS.json` is frozen at Commit 1 and never edited thereafter.
- Any single `f_2(x(P)) != x([2]P)` or `f_3(x(P)) != x([3]P)` mismatch across `24,000` points invalidates the study.
- Any nonzero tail node on a prime-order `E(F_p)`, any failure of the even-order `e`-depth tree signature or random deg-`4` `> 50 sigma` separation, any failed `[k_rec]G == Q` verification in Panel 2 or Panel 3, or any `sorry` / custom `axiom` / `native_decide` in Lean 4 invalidates the study.
- Every empirical number, ratio, exponent, and finding carries `[pcc:unverified]`; zero `PCC-*` IDs are minted.
