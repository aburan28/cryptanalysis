# Protocol: Birational Curve Models (Twisted Edwards, Montgomery, Hessian vs Short Weierstrass) on Prime-Field `E(F_p)` ECDLP, Semaev `S_3` Möbius Invariance, Small-Torsion Cofactor Controls, and Coordinate-Model Factor Bases

- **Study ID:** `PRIME-EDWARDS-MONTGOMERY-JACOBI-COORD-INVARIANCE-20261225`
- **Experiment Spec:** `EXP-PEMJ-001` (`EXP-PEMJ-001.yaml` / `experiment.yaml`)
- **Wave:** Wave 75C (`isogeny-labs/cryptanalysis`)
- **Branch:** `research/prime-edwards-montgomery-jacobi-coord-invariance-20261225`
- **Seeds Manifest:** `research/prime_field_edwards_montgomery_jacobi_coord_invariance_20261225/SEEDS.json` (immutable, SplitMix64 streams)
- **Hygiene:** Every quantitative metric, ratio, exponent, or empirical claim carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

---

## 1. Scientific Question & Threat Model

Alternative birational models of elliptic curves over prime fields $\mathbb{F}_p$ — specifically **Montgomery** ($B v^2 = u^3 + A u^2 + u$), **Complete Twisted Edwards** ($a x^2 + y^2 = 1 + d x^2 y^2$), and **Hessian** ($X^3 + Y^3 + Z^3 = 3 D X Y Z$) — deliver real, well-known constant-factor arithmetic advantages (complete addition laws, `x`-only differential ladders, fewer $\mathbb{F}_p$-multiplications per group operation) over Short Weierstrass ($Y^2 = X^3 + a_W X + b_W$). Simultaneously, admitting these models forces small rational torsion ($4 \mid \#E(\mathbb{F}_p)$ for complete Twisted Edwards / Montgomery; $3 \mid \#E(\mathbb{F}_p)$ for Hessian), which leaks $k \bmod h$ in $O(1)$ operations if the protocol fails to clear the cofactor.

This study executes a methodical, controlled scientific audit of whether birational coordinate models provide **any** non-constant-factor cryptographic advantage for cold prime-field ECDLP on the prime-order subgroup $G = [h] E(\mathbb{F}_p)$ (`|G| = r` prime, $\gcd(h, r) = 1$) via:
1. Semaev $S_3$ degree reduction under `PGL_2` Möbius coordinate changes or Hessian cubic collinearity;
2. Coordinate-model factor-base smoothness enrichment (`x_model < B`), additive energy $E_+(B_{\text{model}})$, or $S_3$ 2-split relation yield across all five coordinate projections (`W_x`, `M_u`, `Ed_x`, `Ed_y`, `H_x`);
3. End-to-end live ECDLP solver scaling across matched $\langle -1 \rangle$-Pollard $\rho$ (`W = 16`) and live $S_3$ `m = 2` index calculus (`2`-core pruning + sparse Wiedemann mod $r$) executed natively in all four curve models.

---

## 2. Explicit Curve Families (`12b..20b`, Deterministic from `SEEDS.json`)

All primes and curve parameters are generated deterministically from `SEEDS.json` and certified via exact Miller–Rabin primality + exact Hasse-interval BSGS order counting:

### 2.1 Family M/E — Simultaneous Montgomery / Complete Twisted Edwards / Short Weierstrass (`20` curves, `b in {12, 14, 16, 18, 20}`)
- `4` curves per bit-size (`2` with cofactor `h = 4`, `2` with cofactor `h = 8`), `20` curves total.
- Prime $p \in (2^{b-1}, 2^b)$, $p > 3$, Montgomery parameter $B = 1$ and $A \in \mathbb{F}_p$ chosen so that:
  - $a = A + 2$ is a quadratic residue ($\chi_p(a) = +1$), and
  - $d = A - 2$ is a quadratic non-residue ($\chi_p(d) = -1$),
  ensuring the Twisted Edwards curve $a x^2 + y^2 = 1 + d x^2 y^2$ is **complete** over $\mathbb{F}_p$ (zero exceptional addition denominators) and its $2$-Sylow subgroup is cyclic $\mathbb{Z}/h\mathbb{Z}$.
- Exact group order $\#E(\mathbb{F}_p) = h \cdot r$ with $r$ prime and $\gcd(h, r) = 1$.
- Exact birational maps:
  - $\phi_{M \to W}(u, v) = (u + A/3, v)$ onto $Y^2 = X^3 + (1 - A^2/3) X + (2 A^3 - 9 A)/27$,
  - $\phi_{M \to E}(u, v) = (u/v, (u - 1)/(u + 1))$ with $\mathcal{O}_M \mapsto (0, 1)_E$ and $(0, 0)_M \mapsto (0, -1)_E$,
  - $\phi_{E \to M}(x, y) = ((1 + y)/(1 - y), (1 + y)/((1 - y) x))$.

### 2.2 Family H — Simultaneous Hessian / Short Weierstrass (`20` curves, `b in {12, 14, 16, 18, 20}`)
- `4` curves per bit-size, `20` curves total, all with exact cofactor `h = 3`.
- Prime $p \in (2^{b-1}, 2^b)$ with $p \equiv 2 \pmod 3$ (so $\omega \notin \mathbb{F}_p$ and $H_D[3](\mathbb{F}_p) = \{\mathcal{O}_H, T_1, T_2\} \cong \mathbb{Z}/3\mathbb{Z}$), parameter $D \in \mathbb{F}_p$ with $D^3 \not\equiv 1 \pmod p$.
- Exact group order $\#H_D(\mathbb{F}_p) = 3 \cdot r$ with $r$ prime and $\gcd(3, r) = 1$.
- Projective Hessian model $X^3 + Y^3 + Z^3 = 3 D X Y Z$ with identity $\mathcal{O}_H = (1 : -1 : 0)$, negation $-(X : Y : Z) = (Y : X : Z)$, and rational $3$-torsion $T_1 = (0 : -1 : 1)$, $T_2 = (-1 : 0 : 1)$.
- Exact birational map to Short Weierstrass $Y_W^2 = X_W^3 - 27 D (D^3 + 8) X_W + 54 (D^6 - 20 D^3 - 8)$:
  $$\phi_{H \to W}(X : Y : Z) = \left(\frac{12(D^3 - 1) Z}{X + Y + D Z} - 9 D^2,\; \frac{36(D^3 - 1)(X - Y)}{X + Y + D Z}\right).$$

---

## 3. Experimental Panels & Frozen Controls

### Panel 1 — Live Positive Control A: Exact Birational Isomorphisms & Arithmetic Speedup (`12b..20b`)
1. **Homomorphism Verification:** Across all `40` curves (`20` M/E + `20` H), sample `250` random point pairs per curve (`10,000` pairs total, `20,000` map evaluations across $\phi_{W \leftrightarrow M}$, $\phi_{M \leftrightarrow E}$, $\phi_{W \leftrightarrow E}$, $\phi_{W \leftrightarrow H}$) plus explicit small-torsion pairs, and verify exact round-trip invertibility and exact homomorphism $\phi(P + Q) = \phi(P) + \phi(Q)$ (`0` failures required).
2. **Arithmetic Speedup Benchmark:** On all `20` Family M/E curves (`200` full-width random scalars per curve = `4,000` scalar multiplications per model), measure exact $\mathbb{F}_p$-multiplication count (`fmul` = field muls + squarings) and wall-clock `ns/scalar_mul` for:
   - Short Weierstrass affine (`sw_affine`),
   - Short Weierstrass projective (`sw_proj`),
   - Short Weierstrass Jacobian (`sw_jac`),
   - Complete Twisted Edwards extended coordinates (`ed_ext`, HWCD `dbl`/`add`),
   - Montgomery $x$-only differential ladder (`mont_xladder`, `xDBLADD`).
   On all `20` Family H curves (`200` scalars/curve = `4,000` scalar multiplications per model), compare `sw_proj` vs Hessian projective (`hess_proj`). Every scalar multiplication must match `sw_affine` output identically (`100.0%` parity).

### Panel 2 — Live Positive Control B: Small-Torsion Cofactor Leakage (`h in {3, 4, 8}`) vs Prime-Order Clamping
- Across all `40` curves (`10` with `h = 4`, `10` with `h = 8`, `20` with `h = 3`):
  - **Unclamped full curve $E(\mathbb{F}_p)$:** `16` random secrets $k \in [1, \#E - 1]$ per curve (`640` instances). Compute $G_{\text{tor}} = [r] P_0$, $Q_{\text{tor}} = [r] Q$, recover $k \bmod h$ in $\le h$ group operations, and compute exact accuracy and empirical mutual information $I(k \bmod h; Q_{\text{tor}})$.
  - **Clamped prime-order subgroup $G = [h] E(\mathbb{F}_p)$:** `16` random secrets $k \in [1, r - 1]$ per curve (`640` instances, $G = [h] P_0, Q = [k] G$). Verify $[r] G = \mathcal{O}$ and $[r] Q = \mathcal{O}$ on `640/640` instances (`0` non-trivial $h$-torsion projections, `0.000000` bits leaked).

### Panel 3 — Core Cold Prime-Field Audit: Semaev `S_3` Möbius Invariance, Smoothness, Additive Energy, & 2-Split Yield
1. **Exact `S_3` Möbius Invariance & Hessian Collinearity:**
   - Across `20` M/E curves (`200` collinear triples in $G$ per curve = `4,000` triples): verify `S_3^W(X_1, X_2, X_3) = 0`, `S_3^M(u_1, u_2, u_3) = 0`, `S_3^{E, y}(y_1, y_2, y_3) = 0`, exact algebraic identities `S_3^W(u + A/3) = S_3^M(u)` and `(1 - y_1)^2(1 - y_2)^2(1 - y_3)^2 S_3^M(u) = 4 S_3^{E, y}(y)`, and exact non-vanishing bi-degree `(2, 2, 2)` and total degree (`4` for `W`/`M`, `6` with coefficient $d \neq 0$ for `E_y` — zero degree drop).
   - Across `20` H curves (`200` collinear triples in $G$ per curve = `4,000` triples): verify exact Hessian determinant `det([X_i, Y_i, Z_i]) = 0`, cubic fiber multiplicity (`3` roots in $y$ over $\overline{\mathbb{F}}_p$ vs `2` for Weierstrass), and exact `S_3^W` bi-degree `(2, 2, 2)` / total degree `4` invariance (`0` degree drop).
2. **Coordinate-Model Factor-Base Smoothness (`64,000` Random Subgroup Points):**
   - Draw `1,600` uniform random points in $G$ per curve (`32,000` on Family M/E mapped into `W_x`, `M_u`, `Ed_x`, `Ed_y`; `32,000` on Family H mapped into `W_x`, `H_x`).
   - Evaluate factor-base hit rate $\Pr[\text{coord}(P) < B]$ with $B = \lfloor p / 8 \rfloor$ against uniform null $B / p$, recording exact ratio and pooled $Z$-score per coordinate model.
3. **Elliptic Additive Energy $E_+(B_{\text{model}})$ & `S_3` 2-Split Relation Yield (`16` M/E + `16` H curves, `12b..16b`):**
   - For each coordinate model (`W_x`, `M_u`, `Ed_x`, `Ed_y` on M/E; `W_x`, `H_x` on H) plus a matched-cardinality uniform random subgroup baseline `rand_null`, build factor bases of matched size $|B| = 64$ (the `64` subgroup points with smallest native coordinate value) and measure:
     - Exact additive energy $E_+(B) = |\{(P_1, P_2, P_3, P_4) \in B^4 : P_1 + P_2 = P_3 + P_4\}|$ normalized to the Sidon/random expectation $2|B|^2 - |B| + |B|^2(|B|-1)^2 / r$;
     - Exact `S_3` 2-split relation yield across `1,000` random targets $R \in G$ per curve (`16,000` targets per model), comparing hit rate against `rand_null`.

### Panel 4 — End-to-End Live ECDLP Benchmarks Across All 4 Models (`12b..18b`)
- Across `16` Family M/E curves (`4` per bit-size `b in {12, 14, 16, 18}`) and `16` Family H curves (`4` per bit-size `b in {12, 14, 16, 18}`), execute matched live ECDLP solvers in $G$ (`2` fresh random targets per curve for `<-1>`-rho and `1` fresh target per curve for `m = 2` IC, `100%` verified `[k_rec]G == Q`):
  - **Matched `<-1>`-Pollard $\rho$ (`W = 16` walk table, cycle-free distinguished points):** executed natively in Short Weierstrass (`rho_w`), Montgomery (`rho_m`), Complete Twisted Edwards (`rho_ed`), and Hessian (`rho_h`). Record `group_ops`, `fmul`, `wall_ns`, and OLS scaling exponent $\alpha_\rho$ (`log2(ops)` and `log2(fmul)` vs `log2(r)`).
  - **Live `S_3` `m = 2` Index Calculus (`|B| = ceil(1.8 * r^{1/3})`, `2`-core pruning + sparse Wiedemann `mod r`):** executed natively in Short Weierstrass (`ic_w`), Montgomery (`ic_m`), Complete Twisted Edwards (`ic_ed`), and Hessian (`ic_h`), verifying `S_3 = 0` (or Hessian `det = 0`) on every collected relation and verifying `[k_rec]G == Q` on `100%` of solves. Record `group_ops`, `fmul`, `wall_ns`, `core_cols`, `wiedemann_matvecs`, and OLS scaling exponent $\alpha_{\text{ic}}$.

### Panel 5 — Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization
- Implement `lean/CoordInvarianceAudit.lean` under `leanprover/lean4:v4.34.1` with **zero external dependencies**, **`>= 80` constructive `0-sorry` theorems**, zero `native_decide`, standard axioms only, and build time `< 15 s`, proving:
  1. Exact Montgomery <-> Twisted Edwards birational isomorphism (`a = A + 2, d = A - 2`) and Montgomery <-> Short Weierstrass isomorphism;
  2. Complete Twisted Edwards addition closure (`a x_3^2 + y_3^2 = 1 + d x_3^2 y_3^2`), completeness under QR `a` / QNR `d`, and extended-coordinate soundness;
  3. Hessian `X^3 + Y^3 + Z^3 = 3 D X Y Z` full $S_3$ permutation invariance, collinear $3$-torsion inflection points, and Weierstrass birational identity;
  4. `PGL_2` Möbius invertibility, factor-base cardinality invariance `|phi(B)| = |B|`, exact `S_3^M <-> S_3^{E, y}` degree preservation (`0` degree drop), cofactor-clearing exact order `r` & `0` non-trivial `h`-torsion theorem, and birational preservation of $\Omega(\sqrt{r})$ generic hardness and $\Omega(r^{2/3})$ `m = 2` IC lower bounds.

---

## 4. Invalidation & Falsification Criteria

1. **Invalidation:** Any homomorphism mismatch, scalar-multiplication parity error, unverified ECDLP recovery (`[k_rec]G != Q`), `sorry` / `native_decide` / non-standard axiom in Lean 4, or failure of Positive Control A or B invalidates the run.
2. **Falsification (would overturn coordinate-invariance obstruction):**
   - Any coordinate model exhibits a persistent super-uniform smoothness excess (`|Z| >= 3.0`) or `> 1.15x` additive energy / `S_3` 2-split advantage over matched `rand_null`; OR
   - Any birational model drops the bi-degree `(2, 2, 2)` or total degree `< 4` of `S_3`; OR
   - Any native model achieves sub-rho scaling (`alpha < 0.45` with `95%` CI strictly below `0.50`) on the prime-order subgroup $G$.
