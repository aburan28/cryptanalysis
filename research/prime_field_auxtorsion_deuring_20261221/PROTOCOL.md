# Protocol: Auxiliary-Curve Cyclic Torsion Ladder & Deuring Isogeny-Cycle Smoothness (`AUXTORSION-AND-DEURING-20261221`)

- **Study ID:** `AUXTORSION-AND-DEURING-20261221`
- **Branch:** `research/prime-auxtorsion-deuring-20261221`
- **Origin:** Closes the last two `open_unexamined` prime-field `ic-prime` leads in the `206`-lead `G42` atlas `[pcc:unverified]`:
  - **Part A:** `LEAD-ICP-auxiliary-curve-torsion-base` (`IDEA-20261109-61a2cf`: auxiliary-curve cyclic `B`-torsion `x`-only ladder membership without `B | p - 1`).
  - **Part B:** `LEAD-ICP-deuring-isogeny-factor-base` (`G32-002`: Deuring / small-prime isogeny-graph smoothness on ordinary `E / F_p`).
- **Standing:** Public synthetic toy prime-field fixtures only (`14..22` bits) `[pcc:unverified]`. Every empirical or predicted number, ratio, slope, or count carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

## 1. Scientific questions and hypotheses

### Part A — Auxiliary-curve cyclic `B`-torsion `x`-only ladder without `B | p - 1` (`IDEA-20261109-61a2cf`)

Kummer (`\mu_B`, `X^B - c = 0`) and Dickson (`D_B(X) - c = 0`) quotient-ring batch membership filters require `B | p - 1` or `B | p + 1` `[pcc:unverified]`. `IDEA-20261109-61a2cf` replaces the multiplicative/torus torsion group with an auxiliary curve `E_{aux} / F_p` admitting a cyclic `B`-torsion subgroup `C = E_{aux}(F_p)[B] ~= Z/BZ` (`B | #E_{aux}(F_p)`, with `gcd(#E_{aux}(F_p)/B, B) = 1` and `gcd(#E_{aux}^{tw}(F_p), B) = 1`), requiring **no** congruence condition `B | p - 1` on `p` `[pcc:unverified]`.

Define the target-curve factor base `F_{tors} = {P in E(F_p) : x(P) in V_{tors}}` where `V_{tors} = {x(Q) : Q in C \ {O}}` has exact cardinality `|V_x| = (B - 1) / 2` for odd `B` `[pcc:unverified]`. Evaluating the projective `x`-only `[B]`-multiplication ladder (`xDBLADD` on Montgomery `E_{aux}`, cross-checked against the exact Weierstrass division-polynomial ladder `Z_B^{Wei}(X) = psi_B(X)^2`) directly in the quotient ring `R = F_p[X] / (h(X))` where `h(X) = S_{m+1}(x_1, ..., x_{m-1}, x_R; X)` (`deg_X h = 2^{m-1}`) produces `Z_B(X) mod h(X)` in `O(log B)` ring steps without expanding `Z_B`, and `g(X) = gcd(Z_B(X) mod h(X), h(X))` isolates the `F_p`-roots of `h(X)` lying in `V_{tors}` `[pcc:unverified]`.

We test across `3` matched prime tiers `p in [2^{16}, 2^{22}]` (`Tier 1`: `p_no = 72937` vs `p_mu = 72931`; `Tier 2`: `p_no = 656377` vs `p_mu = 656371`; `Tier 3`: `p_no = 4084177` vs `p_mu = 4084081`), arities `m in {3, 4}` (`deg_X h in {4, 8}`), and `B in {17, 33, 65}` (`|V_x| in {8, 16, 32}`) `[pcc:unverified]`:
1. **Exact quotient-ring root-set bijection:** `100%` agreement (`0` root mismatches across all sampled `h(X)` polynomials and planted positive controls) between `F_p`-roots of `gcd(Z_B(X) mod h(X), h(X))` and brute-force `V_{tors}` membership `[pcc:unverified]`.
2. **Relation yield vs random symmetric `x`-set & `wrong_aux_curve` negative control:** Compare relation yield (`zero-count ratio`) of `V_{tors}` against a uniform random `x`-set `V_{rand}` of identical on-curve/abscissa cardinality `|V_x|`, plus a `wrong_aux_curve` negative control `E_{bad}` where `gcd(B, #E_{bad}(F_p)) = gcd(B, #E_{bad}^{tw}(F_p)) = 1` (which must yield `0` false torsion hits) `[pcc:unverified]`.
3. **Charged `F_p` multiplication cost & `msolve 0.11.0` F4 wall:**
   - Compare exact counted `F_p` multiplications per `h(X)` batch filter between the `E_{aux}` projective `x`-only `[B]`-ladder (`~6-8` ring muls per bit of `B`), `X^B - c` binary exponentiation on `\mu_B` (`~1.0-1.5` ring muls per bit of `B` on matched `p_mu`), and `t = log_2 |V_x|` Graeffe root-squaring steps `[pcc:unverified]`.
   - Measure matched-`|V_x|` (`|V_x| in {8, 16, 32}`) `msolve 0.11.0` (`-g 2 -v 2 -t 1`) F4 solving degree `D_wall` and maximum Macaulay matrix columns (`max_cols`) on both `S_3` (`2` summand variables) and `S_4` (`3` summand variables) comparing `Z_B^{ker}(x_i) = 0` (the degree-`|V_x|` split auxiliary-torsion kernel polynomial), folded QRS / unfactored `[B]`-ladder presentations, and flat split generic `L_V(x_i) = 0` `[pcc:unverified]`.
   - Run a coordinate-only blind E2E DLP solver (`solve_dlp_auxtorsion(E, G, Q)`) using the `F_p[X]/(h(X))` `[B]`-ladder relation collector and Gaussian elimination mod `r` against matched same-target negation-map Pollard rho `[pcc:unverified]`.

### Part B — Deuring / small-prime isogeny-graph smoothness on ordinary `E / F_p` (`G32-002`)

`G32-002` asks whether compositions of `<= L` small-prime-degree `F_p`-rational isogenies (`l in {2, 3, 5, 7, 11}`) in the ordinary `F_p`-isogeny cycle/volcano induce a sub-generic smoothness relation source on `E(F_p)` `[pcc:unverified]`.

1. **Algebraic & Lean 4 Category/Endomorphism Audit:**
   - Non-closed paths `phi : E -> E'` (`[frak_a] != 1 in Cl(O)`) map into distinct curves `E' != E` whose rational point groups `E'(F_p)` have no cross-curve group addition with `E(F_p)` `[pcc:unverified]`.
   - Only closed cycles (`[frak_a] = 1 in Cl(O)`, principal ideals `frak_a = (alpha)` with `alpha in End_{F_p}(E) = O`) map `E(F_p) -> E(F_p)` `[pcc:unverified]`.
   - On `E(F_p)[r] = <G> ~= Z/rZ`, Frobenius acts as the identity `pi(P) = P`, so the unique ring homomorphism `rho : Z[pi] -> Z/rZ` with `rho(pi) = 1` sends every polynomial endomorphism `P(pi)` (and every small-prime isogeny cycle `alpha = a + b pi`) to a **known scalar multiplication** `[lambda_alpha mod r]` where `lambda_alpha = a + b mod r` and `lambda_alpha * lambda_{bar(alpha)} == N(alpha) mod r` `[pcc:unverified]`.
   - Furthermore, on strict prime-order curves `#E(F_p) = r > 3`, `l = 2` (`Delta == 5 mod 8`) and `l = 3` (since any two distinct nonzero eigenvalues mod `3` are `{1, 2}`, forcing `3 | #E(F_p)`) are algebraically obstructed from splitting in `Z[pi]`; `l in {5, 7, 11}` split on prime-order curves (`h = 1`), and all four `l in {3, 5, 7, 11}` split on cofactor-`3` prime-subgroup curves (`#E(F_p) = 3 r`) `[pcc:unverified]`.
2. **Empirical `14..20`-Bit Ideal-Product Coverage & Blind Walk Probe:**
   - Across `4` bit tiers (`14, 16, 18, 20` bits) covering both strict prime-order (`h = 1`, split `l in {5, 7, 11}`) and cofactor-`3` (`h = 3`, split `l in {3, 5, 7, 11}`) ordinary curves with maximal endomorphism order `O = Z[pi]` (`Delta = t^2 - 4 p` squarefree):
     - Enumerate non-backtracking products of `<= L` split prime ideals `frak_l_1 ... frak_l_k`, reduce each ideal lattice `M Z + (pi - u) Z` via exact 2D Lagrange-Gauss reduction to extract principal cycles `(alpha) = (a + b pi)` with `N(alpha) = M`, and augment with bounded-norm `{3, 5, 7, 11}`-smooth principal endomorphisms `alpha = a + b pi` `[pcc:unverified]`.
     - Verify `100%` curve-action parity `[a]P + [b]pi(P) == [lambda_alpha]P` and norm congruence `lambda_alpha * (a + b (t - 1)) == N(alpha) mod r` on `E(F_p)[r]` `[pcc:unverified]`.
     - Measure subset-sum / `k`-fold scalar walk coverage of `<G>` by the Deuring eigenvalue set `S_{Deuring}` against a cardinality-matched uniform random scalar set `S_{rand}` (`|S_{rand}| == |S_{Deuring}|`), an A/A random-scalar replicate control, and blind coordinate-only birthday DLP solve cost vs negation-map Pollard rho `[pcc:unverified]`.

## 2. Controls

- **Positive control (Part A):** Planted `m`-tuples `(P_1, ..., P_m) in F_{tors}^m` with `R = -(P_1 + ... + P_m)` must recover `x(P_m)` via `gcd(Z_B(X) mod h(X), h(X))` in `100%` of planted trials `[pcc:unverified]`.
- **Negative control (Part A `wrong_aux_curve`):** Running the `[B]`-ladder of `E_{bad}` (`gcd(B, #E_{bad}(F_p)) = gcd(B, #E_{bad}^{tw}(F_p)) = 1`) must return `0` `F_p`-rational torsion roots across all trials `[pcc:unverified]`.
- **A/A replicate controls (Part A & Part B):** Disjoint seeded replicates on uniform random symmetric `x`-sets (Part A) and uniform random scalar subsets (Part B) establish the empirical sampling noise band `[pcc:unverified]`.
- **Curve-action & oracle controls (Part A & Part B):** `100%` agreement between quotient-ring `gcd` roots and brute-force `V_{tors}` scan (Part A), exact solution-count check on `msolve` planted systems, and `0` eigenvalue action mismatches on `E(F_p)[r]` (Part B) `[pcc:unverified]`.

## 3. Pre-registered falsifier and decision rule

- **Falsifier (reopens lead if triggered):**
  1. `Z_B(x)` auxiliary-curve torsion yields `>= 20%` excess relation density over cardinality-matched random symmetric `|V_x|` across the primary `p_no` panel `[pcc:unverified]`, **OR**
  2. `Z_B` achieves `> 15%` lower `msolve 0.11.0` F4 `log(max_cols)` growth slope across `|V_x| = 8..32` than flat split `L_V(x)` on `S_3` or `S_4` `[pcc:unverified]`, **OR**
  3. Deuring small-prime isogeny/endomorphism compositions exceed cardinality-matched generic scalar-subset coverage by `>= 20%` or beat matched negation-map Pollard rho in blind coordinate-only DLP group operations `[pcc:unverified]`.
- **Closure rule:** If none of (1)-(3) fires, all positive/negative/A-A/bijection controls pass, and `lean/AuxTorsionDeuring.lean` compiles under `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only, both `LEAD-ICP-auxiliary-curve-torsion-base` (`IDEA-20261109-61a2cf`) and `LEAD-ICP-deuring-isogeny-factor-base` (`G32-002`) close as `refuted / negative-for-sub-rho` `[pcc:unverified]`.

## 4. Lean 4 formal obligations (`lean/AuxTorsionDeuring.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only):
1. **Deuring `F_p`-point collapse & Frobenius trace law:** For any ring homomorphism `rho : Poly Int -> R` (and modular integer evaluation mod `r`) satisfying the `F_p`-rationality fixed-point law `rho(pi) = 1`, every polynomial endomorphism `P(pi)` acts as the constant scalar `P(1)`, `pi^2 - t pi + p = 0` implies `1 - t + p == 0 (mod r)` (`r | p + 1 - t`), the conjugate norm identity `(a + b) * (a + b * (t - 1)) == a^2 + a * b * t + b^2 * p (mod r)` holds, and distinct nonzero split eigenvalues mod `l = 3` force `3 | (p + 1 - t)` (obstructing `l = 3` splitting on prime-order curves `r > 3`).
2. **Polynomial quotient-ring `gcd` root-filter theorem:** Over any commutative ring/field with Euclidean division and Bezout `gcd` witness (`zB = q * h + rem`, `g | rem`, `g | h`, `g = u * rem + v * h`, plus constructive `F_p` polynomial `polyExtGcd` verification), `r` is a root of `gcd(Z_B mod h, h)` iff `h(r) = 0` and `Z_B(r) = 0`.
