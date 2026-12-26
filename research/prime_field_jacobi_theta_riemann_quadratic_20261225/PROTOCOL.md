# Protocol: Level-`2`/Level-`4` Jacobi Theta Coordinates in `P^3`, Hadamard `H_4` Duality, Riemann Quadratic Addition Relations, and Lubicz–Robert `2`-Isogenies vs Cold Prime-Field `E(F_p)` ECDLP & Relation Solving (`PRIME-JACOBI-THETA-RIEMANN-QUADRATIC-RELATIONS-20261225`)

- **Study ID:** `PRIME-JACOBI-THETA-RIEMANN-QUADRATIC-RELATIONS-20261225`
- **Expspec ID:** `EXP-JTRQ-001`
- **Branch:** `research/prime-jacobi-theta-riemann-quadratic-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, threshold, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 80` constructive theorems, `0 sorry`), public synthetic prime-field curves only.

## 1. Research Questions

Level-`2`/level-`4` Jacobi theta coordinates $(\theta_{00} : \theta_{01} : \theta_{10} : \theta_{11}) \in \mathbb{P}^3$ (equivalently the $\mathbb{P}^3$ Jacobi intersection $X^2 + Y^2 = Z^2,\; k^2 X^2 + T^2 = Z^2$), the $4 \times 4$ Hadamard transform $H_4$, Riemann's quadratic differential addition relations, and Lubicz–Robert / Landen $O(1)$ Hadamard-squaring `2`-isogenies deliver genuinely faster inversion-free differential ladders and loop-free isogenies. We rigorously audit whether ANY of this theta / Hadamard / quadratic-relation structure compresses Semaev $S_3$ polynomial elimination, boosts factor-base smoothness or additive energy, or breaks the $\Omega(\sqrt{r})$ prime-subgroup ECDLP barrier on cold prime-field curves $E(\mathbb{F}_p)$:

- **Q1 (Live Positive Control A — Exact `E(F_p) -> P^3` Theta Embedding, Hadamard `H_4`, Riemann Quadratic Addition & Differential Ladder Speedup):** Across `18` deterministic prime-field Jacobi-theta curves (`12b..20b`, cofactor $h = 8$, prime subgroup order $r = \#E(\mathbb{F}_p)/8$) plus `9` companion cofactor-$4$ Jacobi-intersection curves (`12b..20b`, $h = 4$, prime $r = \#E(\mathbb{F}_p)/4$), do our exact $\mathbb{P}^3$ Jacobi-intersection, Jacobi-theta, and level-`2` Hadamard models achieve `100%` exact Riemann quadratic differential addition/doubling, `100%` exact `H_4` involution/Parseval identities, `100%` exact birational group isomorphism $\phi(P+Q) = \phi(P) + \phi(Q)$ to Short Weierstrass, and a live differential ladder `fmul` / `ops30` speedup over projective and affine Short Weierstrass `[pcc:unverified]`?
- **Q2 (Live Positive Control B — Exact Hadamard-Squaring `2`-Isogeny `phi_2: E -> E'` & Cofactor-`4`/`8` Torsion Controls):** On all `18` `h = 8` Jacobi-theta curves (`12b..20b`), does the `O(1)` Hadamard-squaring Lubicz–Robert `2`-isogeny $\phi_2: E_\theta \to E'_\theta$ (zero Vélu loops, `0` inversions) achieve `100%` exact curve-equation satisfaction on $E'_\theta$, `100%` group-homomorphism parity, `100%` order preservation `#E'(F_p) == #E(F_p)`, `100%` exact `2`-torsion kernel annihilation, and live `O(1)` small-subgroup leakage (`k mod 4` / `2`-Sylow projection) on full-curve targets versus exact `0` bits leaked on the cleared prime-order subgroup $G = [h]E(\mathbb{F}_p)$ (`|G| = r` prime) `[pcc:unverified]`?
- **Q3 (Core Cold Prime-Field Audit — Riemann `P^3` vs Semaev `S_3` Elimination, Theta/Hadamard-Dual Smoothness & Additive Energy, and Live ECDLP Benchmarks):**
  - *(3A)* Does formulating $P_1 + P_2 + P_3 = \mathcal{O}$ via `6` curve quadrics + Riemann quadratic addition relations in `9` affine $\mathbb{P}^3$ coordinates yield ZERO degree drop upon elimination (recovering exact bi-degree `(2,2,2)` / total degree `4` Semaev $S_3$ in $x_W$ and exact symmetric bi-degree `(2,2,2)` in $u_i = X_i^2/Z_i^2$, i.e. `(4,4,4)` in $X_i/Z_i$) while inflating intermediate Bézout (`512` vs `4`) and Macaulay dimension (`715` vs `35` at $d=4$) `[pcc:unverified]`?
  - *(3B)* Across `>= 32,000` (`40,000`) random prime-subgroup points projected into Weierstrass `x_W`, Jacobi `X/Z`, Jacobi `Y/Z`, theta `theta_00/theta_11`, and Hadamard-dual `(H_4 theta)_0/(H_4 theta)_3`, do factor-base hit rates (`max |Z| < 2.5` vs `|B|/p`), normalized additive energy `E(B)/E_null ~ 1.00`, and `m = 2` / `S_3` relation yields show ZERO coordinate advantage `[pcc:unverified]`?
  - *(3C)* Across `14` `h = 8` curves (`12b..18b`, `100%` verified `[k_rec]G == Q`), do matched `<-1>`-rho (`W = 16`) in theta/Jacobi vs Weierstrass and live `m = 2` index calculus (`2`-core + sparse Wiedemann `mod r`) in theta vs Weierstrass show only $O(1)$ constant arithmetic factors while preserving $\alpha_\rho \approx 0.50$ and $\alpha_{\text{ic}} \ge 0.65..1.00$ on the prime-order subgroup $G$ `[pcc:unverified]`?
- **Q4 (Core Lean 4 `v4.34.1` Formalization):** Can we certify the `H_4` involution/Parseval/convolution identities, Jacobi-intersection and Jacobi-theta addition/duplication closure, exact birational map to Legendre, `2`-isogeny algebraic closure & odd-order prime-subgroup isomorphism (`gcd(2, r) = 1`), `P^3` vs `S_3` Bézout/Macaulay inflation, and prime-subgroup $\Omega(\sqrt{r})$ & $\Omega(r^{2/3})$ `m = 2` IC lower bounds in zero-dependency core Lean 4 (`v4.34.1`, `>= 80` theorems, `0 sorry`) `[pcc:unverified]`?

## 2. Deterministic Curve Families (`12b..20b`)

All primes, nullwerte, generators, and targets are deterministically sampled from `SEEDS.json` (`splitmix64-v1`):

1. **Primary Family (`18` Full Jacobi-Theta `h = 8` Curves, `12b..20b`):**
   - `2` curves at each bit-length $b \in \{12, 13, 14, 15, 16, 17, 18, 19, 20\}$ over primes $p \equiv 3 \pmod 8$.
   - Nullwerte $(a_0, b_0, c_0) \in (\mathbb{F}_p^*)^3$ parameterized via Pythagorean identity $a_0^2 = u^2 + v^2,\; b_0^2 = u^2 - v^2,\; c_0^2 = 2 u v$ with $a_0, b_0, c_0, b' = \sqrt{a_0 b_0} \in \mathbb{F}_p^*$, automatically yielding $a_0^4 = b_0^4 + c_0^4$ AND exact rational `2`-isogenous nullwerte $(a', b', c') = (u, \sqrt{a_0 b_0}, v) \in (\mathbb{F}_p^*)^3$ satisfying $(a')^4 = (b')^4 + (c')^4$.
   - Exact curve order `#E(F_p) = 8 * r` with `r` strictly prime (verified via exact point counting / Shanks–Mestre BSGS + deterministic Miller–Rabin), so the cleared prime-order subgroup $G = [8]E(\mathbb{F}_p)$ has exact prime order $r$ and `gcd(2, r) = 1`.
2. **Companion Family (`9` Cofactor-`4` Jacobi-Intersection Curves, `12b..20b`):**
   - `1` curve per bit-length $b \in \{12, \dots, 20\}$ with exact Jacobi intersection $X^2 + Y^2 = Z^2,\; k^2 X^2 + T^2 = Z^2$ ($k \in \mathbb{F}_p^* \setminus \{\pm 1\}$) and exact cofactor $h = 4$, `#E(F_p) = 4 * r` with `r` strictly prime ($E(\mathbb{F}_p)[2^\infty] \cong \mathbb{Z}/2\mathbb{Z} \times \mathbb{Z}/2\mathbb{Z}$).

## 3. Exact Algebraic Models & Formulas

1. **Jacobi Intersection (`E_J` in `P^3`):** $X^2 + Y^2 = Z^2,\; k^2 X^2 + T^2 = Z^2$ ($k = c_0^2/a_0^2$), identity $\mathcal{O}_J = (0:1:1:1)$, negation $-(X:Y:Z:T) = (-X:Y:Z:T)$, complete Bosma–Lenstra dual addition pair (zero exceptional failures across all pairs).
2. **Jacobi Theta (`E_theta` in `P^3`):** $(\theta_{00} : \theta_{01} : \theta_{10} : \theta_{11})$ satisfying $c_0^2 \theta_{11}^2 + b_0^2 \theta_{00}^2 = a_0^2 \theta_{01}^2$ and $a_0^2 \theta_{11}^2 + b_0^2 \theta_{10}^2 = c_0^2 \theta_{01}^2$, linked to `E_J` by $(\theta_{00}, \theta_{01}, \theta_{10}, \theta_{11}) = (a_0^2 T, a_0 b_0 Z, a_0 c_0 Y, b_0 c_0 X)$.
3. **Exact Birational Isomorphism to Legendre & Short Weierstrass:**
   $x_L = (Z + T)/(Z - Y),\; y_L = (Z + T)(T + Y)/(X(Z - Y))$ onto $y_L^2 = x_L(x_L - 1)(x_L - k^2)$, shifted via $x_W = x_L - (1+k^2)/3$ to Short Weierstrass $y_W^2 = x_W^3 + A_W x_W + B_W$.
4. **Hadamard `H_4` & Level-`2` Theta Differential Ladder:**
   $H_4(x_0, x_1, x_2, x_3) = (x_0+x_1+x_2+x_3,\; x_0-x_1+x_2-x_3,\; x_0+x_1-x_2-x_3,\; x_0-x_1-x_2+x_3)$.
   Level-`2` Kummer line $(U : V) = ((\theta_{00}^2 + \theta_{01}^2)/(2a') : (\theta_{00}^2 - \theta_{01}^2)/(2c'))$ with null point $(a' : c')$ and inversion-free `H_2` Riemann differential addition & doubling.
5. **Exact `O(1)` Hadamard-Squaring `2`-Isogeny (`phi_2: E_theta -> E'_theta`):**
   $\phi_2(\theta_{00}, \theta_{01}, \theta_{10}, \theta_{11}) = ((\theta_{00}^2 + \theta_{01}^2)/(2a'),\; \theta_{00}\theta_{01}/b',\; (\theta_{00}^2 - \theta_{01}^2)/(2c'),\; \theta_{10}\theta_{11}/b')$ with exact kernel $\{\mathcal{O}, T_1\}$ (`8` `fmul`, `0` `finv`, zero Vélu loops).

## 4. Panel Specifications

- **Panel 1 (Positive Control A):** On all `18` `h = 8` + `9` `h = 4` curves (`12b..20b`), verify `3,600` `P^3` Riemann differential additions, `3,600` level-`2` `H_2` differential additions, `1,800` level-`2` doublings, `3,600` `H_4` involution/Parseval checks, `5,400` birational group-homomorphism checks `phi(P+Q) == phi(P)+phi(Q)`, and `360` verified scalar multiplications (`20`/curve on `18` curves) comparing Level-`2` theta differential ladder vs projective and affine Short Weierstrass in `fmul`, `ops30`, and wall `ns`.
- **Panel 2 (Positive Control B):** On all `18` `h = 8` curves, verify `3,600` `phi_2` curve-equation checks, `3,600` `phi_2` homomorphism checks, `18/18` order preservation `#E' == #E`, `18/18` kernel annihilation (`|ker| = 2`), and `864` small-subgroup torsion leakage trials (`32`/curve across `18` `h=8` + `9` `h=4` curves) comparing full-curve `O(1)` torsion leakage vs cleared prime-order subgroup `0` bits leaked.
- **Panel 3 (Core Cold Prime-Field Audit):**
  - *Panel 3A (Riemann `P^3` vs Semaev `S_3`):* On `3,600` prime-subgroup triples $P_1 + P_2 + P_3 = \mathcal{O}$ (`200`/curve across `18` curves), verify `100%` exact vanishing of all `9` $\mathbb{P}^3$ quadric/Riemann equations, exact eliminated symmetric bi-degree `(2,2,2)` Jacobi polynomial $\tilde{S}_{3,J}(x_1^2, x_2^2, x_3^2)$, and exact bi-degree `(2,2,2)` / total degree `4` Weierstrass $S_3(x_{W,1}, x_{W,2}, x_{W,3})$, recording Bézout and Macaulay dimensions ($d = 2..6$).
  - *Panel 3B (Factor-Base Smoothness, Additive Energy, & `S_3` Yield):* Across `16` curves (`12b..19b`, `2,500` random prime-subgroup points/curve = `40,000` points `>= 32,000`), audit all `5` projections (`weierstrass_x`, `jacobi_x`, `jacobi_y`, `theta_0_over_3`, `hadamard_h4_0_over_3`) for factor-base hit Z-score (`B_0 = ceil(0.05 * p)`), normalized additive energy $E(B)/E_{\text{null}}$ (`|B| = min(96, floor(sqrt(r)))`), and `m = 2` / `S_3` pair-sum relation yield.
  - *Panel 3C (End-to-End Live ECDLP Benchmarks, `12b..18b`):* Across `14` `h = 8` curves (`2`/bit-length `12..18b`), run `weierstrass_neg_rho_w16` (`56` targets), `theta_jacobi_neg_rho_w16` (`56` targets), `weierstrass_m2_ic` (`14` targets, `2`-core + sparse Wiedemann `mod r`), and `theta_m2_ic` (`14` targets, `2`-core + sparse Wiedemann `mod r`), requiring `100%` (`140/140`) exact `[k_rec]G == Q` verification and OLS scaling slopes with `95%` CIs on `group_ops`, `fmul`, `ops30`, and wall `ns`.
- **Panel 4 (Core Lean 4 `v4.34.1` Formalization):** `lean/JacobiThetaRiemannQuadratic.lean`, zero external dependencies, `>= 80` constructive `0-sorry` theorems, `lake build < 15 s`, standard axioms only.

## 5. Invalidating & Censoring Conditions
- Any failed quadric, Riemann diff-add, birational homomorphism, `phi_2` curve/order/kernel check, or ladder parity mismatch invalidates Panels 1–2.
- Any failed `S_3` / $\tilde{S}_{3,J}$ identity check or any ECDLP solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom axiom, `native_decide`, or theorem count `< 80` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
