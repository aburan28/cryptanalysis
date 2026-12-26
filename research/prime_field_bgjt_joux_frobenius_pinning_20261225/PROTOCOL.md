# Wave 79B Preregistered Protocol: Joux (2013) Frobenius-Representation Pinning & BGJT (2014) Quasi-Polynomial Bilinear Descent vs Prime-Field `E(F_p)`

- **Study ID:** `PRIME-BGJT-JOUX-FROBENIUS-PINNING-VS-EC-20261225`
- **Spec ID:** `EXP-BGJT-001`
- **Branch:** `research/prime-bgjt-joux-frobenius-pinning-20261225`
- **Status:** Preregistered (Commit 1 freeze prior to code/execution)

## 1. Scientific Question

Why do Joux's (2013) Frobenius-representation `PGL_2` pinning and Barbulescu–Gaudry–Joux–Thomé's (BGJT, 2014) quasi-polynomial bilinear descent achieve dramatic sub-Pollard-rho DLP complexity in small-characteristic extension fields `F_{q^{2n}}^* = (F_{q^2}[X]/(I(X)))^*`, yet collapse completely on prime-field elliptic curves `E(F_p)`?

We isolate and verify four concrete algebraic mechanisms:
1. **Binomial Collapse vs Dense Vanishing Polynomials:** Over a small subfield `F_q`, the product of all `q` linear translates collapses to a `2`-term binomial, `prod_{t in F_q} (X + t) = X^q - X`, with support density `2 / (q + 1) -> 0`. By contrast, over a prime field `F_p`, a factor-base vanishing polynomial `P_B(x) = prod_{b in B} (x - b)` of size `|B| << p` has no additive subfield closure and remains `~99.9%` dense (`|supp(P_B)| / (|B| + 1) ~ 1 - 1/p`).
2. **Non-Trivial Frobenius Representation `X^q == h_0(X)/h_1(X)` vs `n = 1` Triviality `Frob_p = id`:** In `F_{q^{2n}} = F_{q^2}[X]/(I(X))` with `I(X) | (h_1(X) X^q - h_0(X))` (`deg h_0, deg h_1 <= 1`), the `q`-Frobenius acts non-trivially both on the indeterminate `X` (collapsing degree `q` down to `<= 1`) and on the coefficient field `F_{q^2}` (`a^q != a`). Applying `PGL_2(F_{q^2})` pinning `Y = (aX+b)/(cX+d)` to `prod_{t in F_q} (Y + t) = Y^q - Y` yields `q(q^2 + 1)` distinct projective cosets `PGL_2(F_q) \ PGL_2(F_{q^2})`, each giving an exact multiplicative relation
   `h_1(X)(cX+d) prod_{t in F_q} ((a+tc)X + (b+td)) == N_m(X) mod I(X)`
   where `deg N_m(X) <= 2` (`~50%` linear split rate over `|FB_1| = q^2 << sqrt(ell)`). On prime-field `E(F_p)`, `n = 1` forces `Frob_p(x) = x^p == x mod p` identically for every `x in F_p`: `X^p - X` is identically zero on `F_p`, `|FB_1| = p >= sqrt(p)` gives zero compression, and any `PGL_2(F_p)` substitution with `a^p = a, b^p = b, c^p = c, d^p = d` degenerates to `(ad - bc)(X^p - X)`.
3. **BGJT Bilinear Degree-2 -> Degree-1 Descent vs `PGL_2(F_p)` Pinning Null:** In `F_{q^{2n}}`, solving the `4 x 4` `F_q`-linear Frobenius-pinning system `N_m(X) == 0 mod Q(X)` expresses irreducible quadratics `Q(X)` directly as products of `FB_1` linear factors (`100%` exact multiplicative identities in `F_{q^{2n}}^*`), enabling fast individual-logarithm descent via extended-Euclidean rational reconstruction `h * g^s == a(X)/b(X) mod I(X)`. On cold prime-order `E(F_p)`, `PGL_2(F_p)` Möbius pinning `x -> (ax+b)/(cx+d)` preserves factor-base cardinality `|phi(B)| = |B|`, produces `0` systematic group relations, preserves uniform factor-base hit rates, and produces `~1.00x` null excess `S_3` 2-split yield.
4. **Head-to-Head Scaling Separation:** Live end-to-end Joux+BGJT in `F_{q^{2n}}^*` achieves a sub-rho OLS scaling exponent `alpha_joux < 0.30 << 0.50 = alpha_rho` and beats matched `F_{q^{2n}}^*` `W = 16` Pollard rho in both equivalent operations and wall-clock time, whereas cold prime-order `E(F_p)` `m = 2` Semaev `S_3` index calculus scales at `alpha_{S_3} >= 0.65` (`Omega(r^{2/3})`) and loses `100%` to `E(F_p)` `W = 16` `<-1>`-Pollard rho (`alpha_rho ~ 0.50`).

## 2. Experimental Panels

### Panel A — Live Positive Control A: Exact Joux (2013) `PGL_2` Pinning & End-to-End Sub-Rho `F_{q^{2n}}^*` DLP
- **Field Ladder (`13` primary fields + `q = 5` warm control):** Small-characteristic extension fields `F_{q^{2n}} = F_{q^2}[X]/(I(X))` across all six characteristics `q in {5, 7, 11, 13, 17, 19}` with `n <= q + 1`, prime subgroup orders `ell | (q^{2n} - 1)` spanning `12b..29b` (`2,801` to `407,865,361`, covering the full `14b..26b` band and extending to `29b`), and Frobenius representation `I(X) | (h_1(X) X^q - h_0(X))` (`deg h_0, deg h_1 <= 1`, `X^q == h_0(X)/h_1(X) mod I(X)` verified algebraically on `100%` of fields).
- **Exact Pinning Relation Generation:** Enumerate the exact `q(q^2 + 1)` non-degenerate projective cosets `[(mu_1, u_0, u_1, mu_4)] in P^3(F_q)` (`mu_1 mu_4 delta + u_0^2 - delta u_1^2 != 0`), recover explicit `(a, b, c, d) in PGL_2(F_{q^2})`, verify exact product equality in `F_{q^{2n}}^*` for every smooth relation, and solve the sparse linear system over `FB_1 = {X + u : u in F_{q^2}}` (`|FB_1| = q^2`) modulo `ell` (verifying full rank `q^2 - 1` on `100%` of fields).
- **Live End-to-End DLP vs Matched `W = 16` Pollard Rho:** For `3` seeded pseudorandom targets `h = g^k` per field (`39` primary solves + `3` `q=5` control solves = `42` total solves), run BOTH:
  - Cold Joux+BGJT solver (relation generation + sparse Gaussian elimination mod `ell` + rational-reconstruction smoothing over `FB_1 U FB_2^BGJT` + exact BGJT quadratic descent), verifying `g^{k_rec} == h` (`100%`),
  - Matched `F_{q^{2n}}^*` `W = 16` Pollard rho in the exact same subgroup of order `ell`, verifying `g^{k_rec} == h` (`100%`).
- **Metrics:** Equivalent extension-field multiplications (`ext_mul_equiv`), wall-clock time (`wall_us`), OLS log-log scaling slopes `alpha_joux` and `alpha_rho` vs `log2(ell)`, and speedup ratios on the upper band (`21b..29b`).

### Panel B — Live Positive Control B: Exact BGJT (2014) Bilinear Degree-2 -> Degree-1 Descent
- Across all `13` primary fields plus the `q = 5` warm control (`14` fields total), select `24` irreducible quadratics `Q(X) in F_{q^2}[X]` per field (`336` quadratics total) that lie in the BGJT `PGL_2` bilinear descent image, solve the exact `4 x 4` `F_q`-linear Frobenius-pinning system `N_m(X) == 0 mod Q(X)` directly for each `Q(X)`, recover `(a, b, c, d) in PGL_2(F_{q^2})`, and verify:
  1. `100%` exact multiplicative equality `h_1(X)(cX+d) prod_{t in F_q} ((a+tc)X + (b+td)) == lambda * Q(X) mod I(X)` in `F_{q^{2n}}^*`,
  2. `100%` exact discrete-logarithm consistency `log_g(Q) == sum log_g(linear factors) mod ell` against the Panel A factor-base logs.

### Panel C — Core Cold Prime-Field `E(F_p)` Audit (`36` Cold Prime-Order Curves, `12b..20b`)
- Generate `36` cold, non-anomalous, prime-order short-Weierstrass curves `E(F_p): y^2 = x^3 + Ax + B` (`4` curves per bit-length across `12b..20b`, `#E(F_p) = r` prime, `r != p`) from immutable `SEEDS.json`.
- **C1 (`n = 1` Frobenius Triviality):** Test `256` pseudorandom `x in F_p` per curve (`9,216` probes total); verify `x^p == x mod p` on `100%` of probes and verify `|t| <= 2 sqrt(p)` and `t != 1` (non-anomalous).
- **C2 (Polynomial Sparsity Chasm):** Compare exact polynomial support density of `prod_{t in F_q} (X + t) = X^q - X` across `11` primes `q in {5, 7, 11, 13, 17, 19, 23, 29, 31, 61, 127}` (exact `2` nonzero monomials, density `2/(q+1)`) against prime-field vanishing polynomials `P_B(x) = prod_{b in B} (x - b) in F_p[x]` for `|B| in {16, 32, 64, 128}` (both contiguous and random EC `x`-subsets) across all `36` cold curves (`288` polynomials total).
- **C3 (`PGL_2(F_p)` Möbius Pinning Null):** Apply `1,280` pseudorandom `PGL_2(F_p)` Möbius maps `phi(x) = (ax+b)/(cx+d)` per curve (`46,080` probes total):
  1. Count systematic group relations induced by `phi` (`0 / 46,080` expected).
  2. Measure factor-base hit rates of `phi(x(Q))` into `B` (`|B| = floor(sqrt(r))`) vs exact uniform expectation; report pooled global `|Z|` and per-bit-band `max |Z|`.
  3. Compare `S_3(x_1, x_2, x(Q)) = 0` 2-split yield over original `B` vs `phi(B)` across `1,280` targets per curve (`46,080` probes total); verify ratio `~1.00x` (`0` systematic excess).

### Panel D — Head-to-Head Cold Prime-Order `E(F_p)` Benchmark (`W = 16` `<-1>`-Rho vs `m = 2` `S_3` IC)
- On the exact same `36` cold prime-order curves (`12b..20b`), run:
  - `W = 16` `<-1>`-negation-map Pollard rho (`3` targets/curve = `108` solves, `100%` verified `[k_rec]G == Q`),
  - Optimal `m = 2` Semaev `S_3` index calculus (`|B| = ceil(r^{1/3})`, `B + B` pair table + exact `S_3(x_1, x_2, x_R) == 0 mod p` verification + Gaussian elimination mod `r`, `36` solves, `100%` verified `[k_rec]G == Q`).
- Directly juxtapose the four live OLS scaling exponents: `alpha_joux` (`F_{q^{2n}}^*`), `alpha_fq_rho` (`F_{q^{2n}}^*`), `alpha_ec_rho` (`E(F_p)`), and `alpha_ec_s3_ic` (`E(F_p)`).

### Panel E — Core Lean 4 `v4.34.1` Formalization (`>= 80` Constructive `0-sorry` Theorems)
- Zero external dependencies (`leanprover/lean4:v4.34.1`, `lake build < 15 s`), `0 sorry`, `0` custom axioms, `0 native_decide`.
- Formalize Freshman's Dream & prime binomial divisibility (`q in {2, 3, 5, 7, 11, 13}`), exact `2`-term binomial collapse `prod_{t in F_q} (X - t) == X^q - X` (`q in {2, 3, 5, 7}`), Joux Frobenius substitution & `PGL_2` skew-Hermitian determinant / coset count / degree collapse (`<= 3` and BGJT cofactor `<= 1`), prime-field `n = 1` Fermat triviality & zero compression (`p >= sqrt(p)`), `PGL_2(F_p)` bijectivity & cardinality preservation, and the prime-field `m = 2` `Omega(r^{2/3})` vs `O(sqrt(r))` barrier.

## 3. Accounting, Controls, and Invalidation Rules
- **No precomputation leakage:** Panel A Joux+BGJT wall time and `ext_mul_equiv` include full cold relation generation, sparse linear algebra mod `ell`, and individual-logarithm descent.
- **Exact algebraic verification:** Every single Frobenius representation, Joux pinning relation, BGJT descent identity, `S_3` relation, and DLP solution (`g^{k_rec} == h` or `[k_rec]G == Q`) is verified algebraically; any single mismatch invalidates the run.
- **PCC & Clean-Tree Hygiene:** Every empirical number/ratio/exponent/finding carries `[pcc:unverified]`; zero `PCC-*` IDs are minted. Execution runs via `tools/benchrec.py` on a clean git tree (`commit_dirty: false`) with `< 20 s` wall time and `cargo test --release < 2 s`.
