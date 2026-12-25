# Prime-field ECDLP idea-assessment report — supplied entries 37–45

## 0. Scope note (read first)

- The message states the assigned subset has 71 entries but **supplies exactly nine** (numbered 37–45). I produce one card for each of the nine supplied entries, in the supplied order, with exact IDs/titles. I do not fabricate cards for the 62 entries that were not transmitted.
- Entries with IDs `2612.*` (and the 2025 `v3` entries) are beyond or at the edge of my knowledge; for those I rely **only on the supplied abstract plus general background**, and I say so where an inference about the full paper is needed. Nothing was browsed; no experiment was run. All predictions are `[pcc:unverified]`.
- Outcome summary: **all nine entries are NO-GO** for prime-field ECDLP. Forcing a mechanism would have been dishonest; instead each card pins the exact obstruction, the bridge that would be needed, and the cheapest check that confirms the no-go's scope. Several obstructions are stated as reusable barrier lemmas for the lead atlas (O4, O5 below are the most valuable outputs of this batch).

## 1. Shared notation, baselines, obstruction library

**Target.** `p` prime, `E: y^2 = x^3 + ax + b` over `F_p`, `P ∈ E(F_p)` of prime order `n ≈ p` (small cofactor `h`), `Q = kP`, find `k ∈ Z/n`. Any proposal must take `Q` only through `(x_Q, y_Q)` and end with the certificate `kP == Q` (one scalar multiplication, ≈ `10·log2 n` field multiplications).

**Baselines (same target).** [pcc:unverified]
- **B-rho:** Pollard rho with negation map + distinguished points: ≈ `0.886·√n` group operations (≈ `5–6` `F_p` multiplications each with batched inversion), memory `O(ε√n)` for DPs, negligible failure, linear parallel speedup.
- **B-IC (prime field):** no index calculus beats rho over `F_p`. Naive line/3-sum IC with factor base `{R : x(R) < B}` needs `B ≥ (2p)^{1/2}` for `B` relations, total `Θ̃(p)`. Summation-polynomial PDP over `F_p` has no polynomial-time decomposition oracle; Gröbner solving is heuristically exponential in the decomposition length `m`.
- **B-generic:** Shoup/Nechaev `Ω(√n)` lower bound for any algorithm touching `E` only via group operations and equality.

**Obstruction library (codes cited in cards).**
- **O1 Generic access.** If `Q` enters only through group operations, B-generic applies.
- **O2 Albanese/torus.** A complete curve `E` has no nonconstant morphism to an affine group (`G_m`, a Pell/norm-one torus, an affine conic). A correspondence `E ⇐ Z ⇒ X` induces a homomorphism `E = Alb(E) → Alb(X)`, which is `0` whenever `X` is rational (conics, del Pezzo surfaces).
- **O3 Embedding degree.** Every known efficiently computable homomorphism `E(F_p)[n] → (small linear group over some F_{p^d})` is a pairing into `μ_n ⊂ F_{p^d}^*` with `d = ord_n(p)`; for random prime-order curves `d` is of size `≈ n` with overwhelming probability (Balasubramanian–Koblitz).
- **O4 Prime-field factor-base barrier (heuristic lemma).** Let `A ⊇ E` be an abelian variety of dimension `g` over `F_p`, `F ⊂ A(F_p)` a factor base with `|F| = B`, and assume the uniform-decomposition heuristic (a random point is a sum of `g` elements of `F` with probability `≈ B^g/(g!·p^g)`). Relation collection costs `≥ g!·p^g·B^{1−g}` trials and linear algebra `≥ B^2`; the minimum over `B` is `≈ p^{2g/(g+1)} ≥ p` for every `g ≥ 1` (large-prime variants: `p^{2−2/g} ≥ p` for `g ≥ 2`). Every such method is therefore `≥ √p` times slower than B-rho. There is no subfield of `F_p` to descend to, so the Weil-descent gain is unavailable.
- **O5 Translation invariance.** For `Q ∈ E(F_p)`, the translation `τ_Q` acts trivially on `H^i_ét(E_{\bar F_p}, Q_ℓ)`, `T_ℓE`, `H^i_dR(E/F_p)`, and on `E[ℓ]` as a set automorphism only when `Q ∈ E[ℓ]`. **Orbit lemma:** if an effective divisor `D ≠ 0` satisfies `τ_Q^* D = D` with `ord(Q) = n` prime, then `supp(D)` is a union of `τ_Q`-orbits of size `n`, so `deg D ≥ n` and `dim L(D) ≥ n`. Hence every finite-dimensional linear operator functorially attached to `Q` is either `k`-blind or lives on a space of dimension `≥ n`.
- **O6 Characteristic-zero / real-analytic ingredient** with no finite-field counterpart.
- **O7 Isogeny neutrality.** Isogenous curves over `F_p` share `#E(F_p)`, hence embedding degree and anomaly; Jao–Miller–Venkatesan random self-reducibility within an isogeny class (same endomorphism ring, under GRH) means isogeny navigation cannot manufacture an easier instance.

---

## 2. Cards

### Card 37 — arXiv:2612.26103 — *Hexagonal webs, Schubert torsion and Kazhdan-Lusztig coefficients*

**1. Status:** `NO-GO (O1 + O3: the only functor from the ECDLP instance into a web/representation category that is sensitive to k is a faithful low-dimensional representation of ⟨P⟩, i.e. a pairing; generic embedding degree kills it).`

**2. Ingredient and prior-art boundary.** From the abstract: hexagonal webs as a diagrammatic calculus controlling growth phenomena — (a) Schubert torsion at primes exponentially large in the rank, (b) sharp bounds on dual canonical basis coefficients, (c) large Kazhdan–Lusztig `μ`-coefficients, (d) exponential lower bounds for finite-group cohomology in varying degree. Boundary: these are statements about representation categories of quantum groups/algebraic groups and finite groups of Lie type (`Rep(G)`, Hecke/Schubert calculus), with positive-characteristic coefficient fields entering as the torsion prime. There is **no arithmetic input**: no abelian variety, no `F_p`-rational point, no object that varies with a group element of a cyclic group of prime order. (Since the ID is December 2026, I rely solely on the abstract.)

**3. Construction / missing bridge.** To use any web invariant (growth exponent of `V^{⊗m}`, torsion primes, KL coefficients) one needs a functor `Φ: (E/F_p, R) ↦ Ob(C)` computable in `poly(log p)` from `(x_R, y_R)` with `Φ(Q) ≅ Φ(P)^{⊗k}` in a sense visible to the invariant. Available candidates: [pcc:unverified]
- Characters/representations of `⟨P⟩ ≅ Z/n`: constructing the matrix of `Q` in any representation of `⟨P⟩` of dimension `d ≪ n` *is* a faithful low-dimensional representation `ρ: ⟨P⟩ → GL_d`, hence (image abelian, diagonalizable over `F_{p^e}`) a map into `μ_n ⊂ F_{p^e}^*` — the MOV/Frey–Rück map — blocked by **O3**. The regular representation (`d = n`) is available but then computing tensor-power multiplicities (e.g. multiplicity of the trivial character in `(χ_P ⊕ χ_{Q})^{⊗m}` = number of `(i, j)` with `i + jk ≡ 0 (mod n)` weighted by binomials) costs `Θ(n)` and is just enumeration.
- Cohomological representations attached to `E` (Frobenius on `T_ℓE`): independent of `Q` (**O5**).
Missing bridge: a representation-theoretic lift that breaks the `(Z/n)^*`-symmetry of the group without factoring through a pairing. No candidate exists in the paper or elsewhere.

**4. Hypothesis vs null.** H1: some web-growth/torsion invariant of an object built from `(E,P,Q)` is computable in `poly(log p)` and determines `k` faster than `√n`. H0: every such invariant depends on `Q` only through group operations (O1) or through a pairing (O3). Assessment: H0 holds structurally. `[pcc:unverified]` only in the sense that no formal impossibility theorem exists beyond Shoup's model.

**5. Charged cost model.** No online mechanism exists, so the honest entry is `∞`. The only well-defined computation (regular-representation tensor multiplicities) costs `Θ(n)` arithmetic ops and `Θ(n)` memory vs B-rho `0.886√n`, i.e. `√n` times worse; B-IC irrelevant.

**6. Smallest discriminating check.** Literature check (minutes): confirm the paper's objects are `Rep(G)` for `G` reductive/finite-of-Lie-type and that "exponentially large primes" refers to coefficient characteristic relative to rank — no abelian-variety input. Optional toy (Rust, `<1` CPU-minute): for `n ≤ 10^4`, implement the character-ring invariant and verify that for `m < n` the trivial multiplicity reveals only the residue set `{−i·j^{-1}}` and for `m ≥ n` costs `Θ(n)`. Support gate / kill criterion: not applicable (no proposal). Resource cap: 1 CPU-hour.

**7. Lean 4 / scope check.** No obligation worth formalizing beyond Shoup's bound (absent from Mathlib; hardest lemma = generic-group-model `Ω(√n)`). Scope check = the literature check in item 6.

**8. Dedup.** Distinct from all leads; the only contact is a re-derivation of the O3 obstruction already underlying the PKM/pairing family — recorded as a negative annex, not a new lead.

---

### Card 38 — arXiv:2612.26932 — *Eigenvalues of locally positive semidefinite matrices: Frames, Grassmannians, Graphs, and the GTZ Conjecture*

**1. Status:** `NO-GO (O6: psd-ness, eigenvalues, σ_min and inertia are ordered-field notions; over F_p the only linear-algebra requirement is nonsingularity mod n, which needs no selection theory).`

**2. Ingredient and prior-art boundary.** Polynomial-optimization formulations in Plücker coordinates of spectral problems for locally psd matrices; the Goreinov–Tyrtyshnikov–Zamarashkin conjecture (every `n×k` matrix with orthonormal columns has a `k×k` submatrix with `σ_min ≥ (k(n−k)+1)^{−1/2}`) settled for `n ≤ 7` by certified computation; links to real equiangular tight frames and graph inertia; a counterexample to a diagonal-rescaling realizability conjecture. Boundary: real closed fields only (positivity certificates, moment relaxations, singular values). Plücker coordinates are characteristic-free but carry no information without the order structure.

**3. Construction / missing bridge.** The only place an ordered-field conditioning bound could touch ECDLP research is the Coppersmith/HNP lattice lead (real embeddings, LLL/BKZ Gram–Schmidt profiles), and there (i) the bases are integer HNP lattice bases, never orthonormal frames, so GTZ's hypothesis fails, and (ii) that lead presupposes leakage, so it is not the pure ECDLP problem. Inside index calculus over `F_p`, submatrix "selection" reduces to picking `B` relations with nonsingular `B×B` minor mod `n`; for random full-rank matrices this holds with probability `∏_{i≥1}(1 − n^{−i}) ≈ 1 − 1/n`, so no selection problem exists. Missing bridge: a finite-field analogue of `σ_min` (e.g. via a valuation/height) that controls some ECDLP relation step — no such step exists over prime fields.

**4. Hypothesis vs null.** H1: a GTZ-type guarantee improves a linear-algebra or lattice step in a prime-field ECDLP pipeline. H0: no step in any known prime-field pipeline depends on real conditioning. H0 holds. [pcc:unverified]

**5. Charged cost model.** No mechanism; `∞`. For completeness: sparse linear algebra over `Z/n` on a `B×B` relation matrix costs `Õ(B^2)` (Wiedemann/Lanczos) regardless of conditioning; B-rho `0.886√n`.

**6. Smallest discriminating check.** Literature check: GTZ statement requires the Euclidean inner product (orthonormal columns). Optional toy (Rust, seconds): sample random `B×2B` matrices over `F_n`, `B ≤ 500`, and measure the fraction of random `B×B` minors that are nonsingular; gate: within `±1%` of `∏(1−n^{−i})` — confirms no selection theory is needed. Cap: 10 CPU-minutes.

**7. Lean 4 / scope check.** Formalizable now in Mathlib: `Matrix.det` nonsingularity of a random square matrix over `ZMod n` has probability `∏_{i=1}^{B}(1 − n^{−i})` (a counting lemma via `GL`-order formula, `Matrix.card_GL_field`). Hardest missing lemma: none meaningful. Scope check = item 6.

**8. Dedup.** Distinct; a negative note for the Coppersmith lead only.

---

### Card 39 — arXiv:2612.26936 — *Conic Group Laws Underlying Endomorphisms of the Büchi Surface $B_4$*

**1. Status:** `NO-GO (O2 + O3: the Büchi surface's group laws live on affine conics (tori); its projective closure is a smooth dP4 with trivial Albanese, so no correspondence transports E's group structure to a torus; its endomorphisms restrict to hyperplane-section elliptic curves as birational re-embeddings/translations).`

**2. Ingredient and prior-art boundary.** `B_4: x_1^2 − 2x_2^2 + x_3^2 = x_2^2 − 2x_3^2 + x_4^2 = 2` as a `G_m`-quotient of a threefold; two pencils of conics on the quotient; conic (Pell-type) group laws explain two endomorphisms and two recurrences on integral points; Buell's characterization of length-4 Büchi sequences. Boundary: stated over `Z`/`Q` (integral points), but the geometry is defined over `Z[1/2]` and specializes to `F_p`, `p` odd. Over `F_p` each nondegenerate conic with a rational point is `≅ P^1`, and a Pell conic `u^2 − Dv^2 = c` with chosen identity is a torus `≅ F_p^*` or the norm-one subgroup of `F_{p^2}^*`, whose DLP is subexponential (NFS). That is precisely why this entry is tempting.

**3. Construction and why it fails (my derivation from the abstract, `[pcc:unverified]` as to the paper's exact endomorphisms).**
- *Projective closure.* `B̄_4 ⊂ P^4`: `x_1^2 − 2x_2^2 + x_3^2 − 2x_0^2 = 0`, `x_2^2 − 2x_3^2 + x_4^2 − 2x_0^2 = 0`. The pencil `λQ_1 + μQ_2` is diagonal with coefficient vector `(−2λ−2μ, λ, −2λ+μ, λ−2μ, μ)`; singular members at `(λ:μ) ∈ {(1:−1), (0:1), (1:2), (2:1), (1:0)}`, pairwise distinct for `p ≥ 5`. Hence `B̄_4` is a **smooth del Pezzo surface of degree 4** for `p ≥ 5`, rational over `\bar F_p`, `Alb(B̄_4) = 0`; the two conic pencils are two of its ten conic-bundle structures; the hyperplane at infinity `x_0 = 0` cuts a smooth genus-1 curve (coefficients `(λ, −2λ+μ, λ−2μ, μ)`, four distinct roots for `p ≠ 3`).
- *Would-be transfer (a):* an algebraic group-compatible map from `E(F_p)` to a conic group. **O2:** every morphism from complete `E` to an affine conic/torus is constant; any correspondence through `B̄_4` induces `E → Alb(B̄_4) = 0`. Any computable homomorphism `E(F_p)[n] → T(F_{p^d})` is a pairing with `d ≈ n` (**O3**).
- *Would-be transfer (b):* use the endomorphisms `φ` (reading of the abstract: fibrewise conic-group multiplication/translation on a pencil, after choosing a section as identity) on hyperplane sections `C_H = H ∩ B̄_4`, which are quartic genus-1 curves (intersections of two quadrics in `P^3`). `C_H` is a bisection of each conic bundle (`F·H = 2`), `φ(C_H)` is again a bisection, and `C_H → φ(C_H)` is generically birational; by Riemann–Hurwitz the normalization of `φ(C_H)` is `C_H` itself. The two conic-bundle involutions `ι_1, ι_2` on `C_H` (swap the two points on a conic) compose to a **translation** by `D_1 − D_2 ∈ Pic^0(C_H)`. So the Büchi structure restricted to an elliptic curve yields re-embeddings and translations — generic group operations (**O1**).
- *Missing bridge:* an efficiently computable **non-algebraic** group isomorphism `E(F_p) → T(F_p)` (exists abstractly iff orders match, but any such map is itself a DLP oracle), or an algebraic correspondence with nonzero Albanese image — ruled out by O2.

**4. Hypothesis vs null.** H1: the conic group laws/endomorphisms of `B_4` induce an efficiently computable map from `E(F_p)` to a torus or an isogeny of degree `> 1` between hyperplane sections. H0: they induce only translations and birational re-embeddings of hyperplane sections, and no torus transfer. Prediction: H0 `[pcc:unverified]`.

**5. Charged cost model.** Hypothetical torus-DLP: `L_p[1/3]` via NFS, but transfer cost `= ∞` (no map). Scope experiment (item 6): `≈ 10^6–10^7` `F_p` operations total, zero online ECDLP work. B-rho `0.886√n`.

**6. Smallest discriminating experiment (scope check; Rust for curve arithmetic, Sage/PARI for normalization/j-invariant).** For `p ∈ {101, 1009, 10007}`: (i) verify smoothness of `B̄_4` by computing the five discriminant roots mod `p`; (ii) sample 100 random hyperplanes `H` over `F_p`, check `C_H` smooth, compute `j(C_H)` and `#C_H(F_p)`; (iii) implement the two conic bundles explicitly (diagonal-quadric parametrization), fix a rational section as identity, implement fibrewise multiplication-by-`m` (`m = 2, 3`) and fibrewise translation by a second section; push forward 40 points of `C_H`, interpolate the image curve, normalize, compute its `j`-invariant and the degree of `C_H → image`. **Support gate for H0:** `≥ 95%` of smooth samples give `j(image) = j(C_H)` and degree 1. **Kill criterion for the no-go:** any sample with degree `≥ 2` and `j(image) ≠ j(C_H)` (an isogeny) — would contradict my reading, though by **O7** still not an attack. **Controls:** random (non-Büchi) smooth dP4 with a random conic bundle, same pipeline. **Cap:** 2 CPU-hours. **Certificate:** JSON log `(p, seed, H, j, #C_H, m, image equation, degree)`, replayable from fixed seeds.

**7. Lean 4 / scope check.** (L1) Smoothness of `B̄_4` over `F_p`, `p ≥ 5`, via distinctness of the five pencil roots — formalizable with `Polynomial` and `ZMod` (tedious, feasible). (L2) "Nonconstant morphism from a complete variety to an affine variety does not exist" — not available at scheme level in Mathlib; **hardest missing lemma**. Scope check: experiment in item 6 plus literature check that Pell-conic DLP ≡ DLP in `F_p^*` / norm-one subgroup of `F_{p^2}^*` (standard; Lemmermeyer-style treatment).

**8. Dedup.** Negative annex to the **isogeny lead** (torus transfer = MOV/Frey–Rück family) — distinct from PKM in that no new map on `E` is produced at all.

---

### Card 40 — arXiv:2612.27025 — *Integrability and quantization of decorated quiver varieties*

**1. Status:** `NO-GO (O6: integrability by symplectic groupoids, monodromy of principal bundles, Chern classes, star products and the "arithmetic condition" on level lines are complex/real-analytic period statements with no finite-field counterpart).`

**2. Ingredient and prior-art boundary.** Decorated quiver varieties as holomorphic Poisson manifolds via reduction along invariant embedded complex submanifolds / 1-shifted coisotropics; monodromy groups via coadjoint stabilizers and boundary maps of principal bundles over symplectic leaves; a non-integrable `D_4` example from a determinantal decoration; for affine families of central levels, integrability ⇔ pointwise discreteness of monodromy expressed through tautological Chern classes; universal Poisson deformation of the minimal resolution of a Kleinian singularity integrable, a line of levels integrable only under an arithmetic (commensurability) condition, non-constructible integrable locus; formal star products from vanishing Lie-algebroid cohomology in degrees 1, 2. Boundary: Crainic–Fernandes integrability requires a smooth/holomorphic manifold; the "arithmetic condition" is on complex periods of the level line, not on anything `F_p`-rational. Nakajima quiver varieties do exist over `F_q` with algebraic Poisson structures and their point counts are Kac-polynomial-type functions of `q` (Hausel–Letellier–Rodriguez-Villegas) — independent of any elliptic-curve datum.

**3. Construction / missing bridge.** One would need a quiver representation built from `(E, P, Q)` whose Poisson/monodromy data varies with `k`. The only finite-dimensional linear operators attached to `Q` are cohomological (trivial action, **O5**) or regular-representation-sized (dimension `≥ n`, orbit lemma). A positive-characteristic "integrability" theory tied to `#E(F_p)` or to `k` does not exist. Missing bridge: a theorem relating integrable parameters of a quiver-variety family over `Z` to a congruence condition detectable mod `p` on rational points of an elliptic curve — no such statement is known and the paper's condition is on periods.

**4. Hypothesis vs null.** H1: some invariant of a decorated quiver variety attached to the instance determines `k`. H0: no instance-dependent quiver variety exists below dimension `n`. H0 holds by O5/orbit lemma.

**5. Charged cost model.** `∞` (no mechanism). B-rho `0.886√n`.

**6. Smallest discriminating check.** Literature check (minutes): Crainic–Fernandes criteria presuppose a smooth Lie algebroid over a manifold; confirm the paper's arithmetic condition is a commensurability of complex periods. No experiment.

**7. Lean 4 / scope check.** None. Scope check = item 6.

**8. Dedup.** Distinct; no lead.

---

### Card 41 — arXiv:2010.12511 — *Birational geometry of irreducible holomorphic symplectic tenfolds of O'Grady type*

**1. Status:** `NO-GO (O4: embedding E into a higher-dimensional abelian variety over the same prime field — here an intermediate Jacobian/Prym 5-fold — makes every factor-base method ≥ √p times slower than rho; O6 for the Kähler/Lagrangian content).`

**2. Ingredient and prior-art boundary.** Characterization of Kähler classes and Lagrangian fibrations on OG10-type manifolds; symplectic compactifications of intermediate Jacobian fibrations `J → (P^5)^∨` of smooth cubic fourfolds `X` (fibre over a hyperplane `H`: `J(X ∩ H)`, a 5-dimensional ppav, realizable as `Prym(D̃/D)` for the conic-bundle structure induced by a line, `D` a plane quintic). Boundary: the classification is Hodge/Kähler-theoretic (complex only); the fibration itself is algebraic and specializes to `F_p` (char `≠ 2, 3`), giving abelian 5-folds over `F_p`.

**3. Construction / missing bridge.** The only conceivable use is the **higher-genus/abelian-variety lead**: realize `E` (or an isogenous curve) inside an abelian variety `A = J(Y)/F_p` of dimension `g = 5` and run Gaudry-style index calculus in `A(F_p)` with relations `Σ_i R_i = aP + bQ`, `R_i` in a factor base `F ⊂ A(F_p)`. Cost under the uniform-decomposition heuristic (**O4**): `T(B) ≥ g!·p^g·B^{1−g} + B^2`, minimized at `B ≈ p^{g/(g+1)}`, `T ≈ p^{2g/(g+1)} = p^{5/3}` for `g = 5` (large-prime variants: `p^{2−2/g} = p^{8/5}`). For the elliptic subgroup of order `≈ p` this is `p^{1.1}`–`p^{1.17}` times slower than B-rho (`√p`). No Prym/conic-bundle feature changes the count: relations are among `F_p`-points of a `g`-dimensional variety with `≈ p^g` points, and there is no subfield to descend to (contrast Weil descent, which gains only by shrinking the field). Missing bridge: a decomposition oracle on `A(F_p)` with success probability `≫ (B/p)^g`, or a relation finder on a factor base of size `≤ p^{1/4}` with poly-time PDP — unknown for any abelian variety over a prime field.

**4. Hypothesis vs null.** H1: the Prym/Lagrangian structure of intermediate Jacobians yields a sub-`√p` relation finder on an abelian variety containing `E`. H0 (O4): every factor-base method on `A(F_p)` costs `≥ p^{2g/(g+1)}`. H0 holds under the uniform-decomposition heuristic `[pcc:unverified only as to the heuristic constant]`.

**5. Charged cost model.** Setup: construct `A` and an embedding of `E` (expensive, dimension-5 arithmetic in Prym varieties — no practical implementation; charge `≫ p^{1/2}` just for arithmetic); online: `p^{5/3}` (or `p^{8/5}`) decomposition trials + `B^2` linear algebra, memory `≈ p^{5/6}`; target descent: `Q` enters as `aP + bQ` on the right-hand side, standard. B-rho `0.886√p`, memory `O(1)`. B-IC baseline (`Θ̃(p)` naive) is also beaten by rho. Conclusion: strictly dominated.

**6. Smallest discriminating check / proof obligation.** Proof obligation (reusable barrier): prove `min_B [g! p^g B^{1−g} + B^2] ≥ c_g·p^{2g/(g+1)}` and `p^{2g/(g+1)} ≥ p` for `g ≥ 1`. Optional toy (Rust, 10 CPU-minutes): simulate uniform `g`-fold decompositions in a random abelian group of order `≈ p^g` (`p ≤ 10^4`, `g = 2, 3`) with factor base size `B`; gate: measured success rate within `±10%` of `B^g/(g!p^g)`; kill criterion for the barrier: a systematic excess `≥ 2×` (would indicate a model error, not an attack). Controls: planted factor base vs random factor base. Certificate: seeds + rate table. [pcc:unverified]

**7. Lean 4 / scope check.** The barrier inequality is formalizable now (`Real.rpow`, AM–GM-type bounds in Mathlib). Hardest missing lemma: none for the inequality; the heuristic itself is not a theorem. Scope check: Gaudry (2009) explicitly requires extension degree `≥ 2`; Diem's plane-curve IC and GTTD large-prime analyses give exponents `≥ 1` for `g ≥ 2`.

**8. Dedup.** Negative annex to the **higher-genus lead**; O4 should be filed as that lead's prime-field barrier lemma.

---

### Card 42 — arXiv:2310.13185 — *The point insertion technique and open $r$-spin theories I: moduli and orientation*

**1. Status:** `NO-GO (O6 for the open/bordered theory; for the algebraic shadow, O1/O5: n-spin structures on E are exactly Pic^0(E)[n] ≅ ⟨P⟩, and all moduli-theoretic invariants are universal constants or level-n modular data whose evaluation is DLP-complete).`

**2. Ingredient and prior-art boundary.** Graded `r`-spin surfaces with multiple internal/boundary states; open Witten bundle over moduli of `r`-spin disks (orientation) and cylinders (orbibundle after excising the bad locus); point insertion = gluing moduli spaces along boundary strata with canonical lift to Witten bundles and compatibility of relative orientations; sequels compute intersection numbers and the `g = 1` Gelfand–Dikii wave function. Boundary: bordered Riemann surfaces, orientations, orbibundles — real/complex-analytic. Closed `r`-spin moduli are algebraic (Jarvis; Chiodo) over fields of characteristic `∤ r`, but their intersection numbers are universal rational numbers.

**3. Construction / missing bridge.** Algebraic shadow stated precisely: on `E` (`ω_E ≅ O_E`) an `r`-spin structure is `L` with `L^{⊗r} ≅ O_E`, i.e. `L ∈ Pic^0(E)[r] ≅ E[r]`. With `r = n`, the `F_p`-rational `n`-spin structures are `Pic^0(E)(F_p)[n] = E(F_p)[n] = ⟨P⟩`, and `L_Q := O(Q − O) = L_P^{⊗k}`. So the ECDLP is tautologically "DLP in the group of `n`-spin structures of `E`" — no new handle. Any invariant of the pair `(E, L)` factors through the moduli stack of `n`-spin elliptic curves (a level-`n` modular object, essentially `X_1(n)`-type data), and evaluating a nonconstant level-`n` function at `(E, Q)` from `(x_Q, y_Q)` requires the `n`-division structure (degree `≈ n^2`) — DLP-complete folklore. Witten-class intersection numbers are constant on the fibre over `[E]`. Missing bridge: a level-`n` modular function evaluable at `(E, Q)` in `poly(log n)` from coordinates together with an identity expressing the diamond-operator index `k` — nothing of the kind exists.

**4. Hypothesis vs null.** H1: `r`-spin moduli data of `(E, L_Q)` determine `k` sub-generically. H0: all such data are universal or DLP-complete to evaluate. H0 holds.

**5. Charged cost model.** `∞`; the only concrete computation (division-polynomial evaluation) costs `Õ(n^2)` ≫ B-rho `0.886√n`.

**6. Smallest discriminating check.** Literature check: Jarvis/Chiodo for algebraic `r`-spin moduli; confirm the open theory is topological/analytic. Trivial toy (Rust, seconds): verify `L_Q ≅ L_P^{⊗k}` via Riemann–Roch linear equivalence for `p ≤ 10^4` — adds nothing, skip unless needed for documentation.

**7. Lean 4 / scope check.** Mathlib lacks `Pic`; no obligation. Scope check = item 6.

**8. Dedup.** Distinct; the `X_1(n)`/diamond-operator restatement is a negative note for the isogeny/modular lead.

---

### Card 43 — arXiv:2501.13300 — *Arithmétique des schémas en groupes de Bruhat-Tits sur un anneau de Dedekind semi-local*

**1. Status:** `NO-GO (O7 + O3: the only Bruhat–Tits ↔ ECDLP bridge is the PGL_2(Q_ℓ) tree ↔ ℓ-isogeny graph, which yields hardness-equivalence (JMV), not an attack; Grothendieck–Serre says generically trivial torsors are trivial, i.e. there is no hidden torsor invariant to mine).`

**2. Ingredient and prior-art boundary.** Foundations for the étale cohomology of Bruhat–Tits group schemes `G` over a semi-local Dedekind ring `R`; a simplified proof of Grothendieck–Serre (injectivity `H^1(R, G) → H^1(K, G)`) in this setting and the analogue for Bruhat–Tits models of semisimple simply connected groups. Boundary: fully algebraic, mixed characteristic allowed; purely about torsors/étale `H^1`. (2025 `v3`; I rely on the abstract.)

**3. Construction / missing bridge.** Two attempted encodings:
- *Torsor encoding of the relation.* `Q ∈ E(F_p)` defines a Kummer class `κ(Q) ∈ H^1(F_p, E[n])`, `κ(Q) = k·κ(P)`; computing `κ(Q)` needs an `n`-division point of `Q`, rational only over `F_{p^d}` with `d = ord(Frob | E[n])`, generically `≈ n` (**O3**). Non-abelian refinements through Bruhat–Tits torsors over `R` are, by the paper's theorem, determined by generic-fibre data — nothing new is created.
- *Building/isogeny encoding.* Parahoric stabilizers in `PGL_2(Q_ℓ)` ↔ vertices of the `ℓ`-isogeny volcano (Kohel). Navigation to another curve preserves `#E(F_p)`, embedding degree, anomaly; JMV random self-reducibility makes DLP hardness isogeny-invariant (**O7**).
Missing bridge: an efficiently computable torsor invariant refining `κ` without passing through `μ_n ⊂ F_{p^d}^*` — Grothendieck–Serre is the statement that such invariants vanish generically.

**4. Hypothesis vs null.** H1: Bruhat–Tits torsor cohomology over a semi-local Dedekind ring attached to `(E, P, Q)` carries a `k`-sensitive, efficiently computable class. H0: all such classes are generic-fibre data; the pairing/Kummer map is the only bridge and is blocked by O3. H0 holds.

**5. Charged cost model.** Kummer-class computation: `≥ p^{d}` field-extension arithmetic with `d ≈ n` — astronomically above B-rho `0.886√n`. Isogeny navigation: `poly(log p)` per step, hardness-neutral (no gain).

**6. Smallest discriminating check.** Literature check: JMV (ASIACRYPT 2005) statement/hypotheses (GRH, same endomorphism ring); Balasubramanian–Koblitz for `d`. No experiment.

**7. Lean 4 / scope check.** None (Mathlib has no étale cohomology or isogeny graphs). Scope check = item 6.

**8. Dedup.** Negative annex to the **isogeny lead**; reaffirms the PKM/Kummer-map obstruction (O3) rather than extending it.

---

### Card 44 — arXiv:2507.23259 — *Notes on the cohomology of partial Hessenberg varieties*

**1. Status:** `NO-GO (O5: every finite-dimensional linear operator functorially attached to Q is k-blind or of dimension ≥ n, so no Hessenberg variety Hess(X,h) built from the instance can vary with k; for regular semisimple X the cohomology does not even depend on X).`

**2. Ingredient and prior-art boundary.** Cohomology of Hessenberg varieties `Hess(X, h) ⊂ G/P` in partial flag varieties, expressed through full-flag Hessenberg varieties (push/pull along `G/B → G/P`), with connections to hyperplane arrangements and Stanley–Stembridge/Shareshian–Wachs. Boundary: cohomology over `C`/`Q`, but Hessenberg varieties are defined over any field; regular nilpotent/semisimple cases have affine pavings (Tymoczko; Precup), so `#Hess(F_q)` is a polynomial in `q` whose coefficients are Betti numbers, depending on `h` (and Jordan type) but not on eigenvalues. (2025 `v3`; abstract only.)

**3. Construction / missing bridge.** To use `Hess(X, h)` one needs `X ∈ gl_m(F_p)` built from `(x_Q, y_Q)`. Candidates: (i) `τ_Q^*` on a Riemann–Roch space `L(D)`: stable only if `τ_Q^* D = D`, forcing `deg D ≥ n` (orbit lemma, O5) — the regular representation, where `Hess` data is the DLP itself; (ii) `τ_Q` on `H^1_dR`, `E[ℓ]`, `T_ℓE`: trivial (O5); (iii) `X = diag(x_P, y_P, x_Q, y_Q, …)` regular semisimple: `H^*(Hess(X, h))` and `#Hess(X,h)(F_p)` are independent of the eigenvalues. Missing bridge: an operator attached to `Q` on a space of dimension `< n` whose conjugacy class varies with `k` — provably absent for cohomological spaces and for Riemann–Roch spaces.

**4. Hypothesis vs null.** H1: a Hessenberg point count/cohomology attached to the instance is `k`-sensitive. H0: O5. H0 holds (the orbit lemma is a theorem, not a heuristic).

**5. Charged cost model.** `∞`; regular-representation Hessenberg varieties live in `GL_n` with `n ≈ p` — hopeless vs B-rho `0.886√n`.

**6. Smallest discriminating check.** Literature check: affine pavings and eigenvalue-independence (Tymoczko 2006; Precup 2013; De Mari–Procesi–Shayman 1992); translations act trivially on cohomology of abelian varieties (Mumford). No experiment.

**7. Lean 4 obligation (reusable, formalizable now).** Orbit lemma: for a free action of `ZMod n` (`n` prime) on a finite set `S` (here `supp D`) with `S` invariant and nonempty, `n ∣ |S|`, hence `|S| ≥ n` — available via `MulAction.card_orbit`/`orbit` cardinality lemmas; the elliptic-curve layer (`WeierstrassCurve.Affine.Point` has a group instance) only needs "translation by a point of order `n` acts freely". Hardest missing lemma: `τ_Q` trivial on `H^1` (no étale cohomology in Mathlib). Scope check = item 6.

**8. Dedup.** Distinct; O5 should be filed as a general barrier for all "attach a matrix/operator to `Q`" ideas in the atlas.

---

### Card 45 — arXiv:2510.11378 — *Inversion of adjunction for higher rational singularities*

**1. Status:** `NO-GO (O6 + absence of any instance-dependent variety: k-rational/k-Du Bois singularities are defined through Hodge theory in characteristic 0, and no variety one can attach to (E,P,Q) below degree n has k-dependent singularities).`

**2. Ingredient and prior-art boundary.** Inversion of adjunction for higher (`k`-)rational singularities (Friedman–Laza framework; related `k`-Du Bois results of Mustață–Popa and others): if a divisor `D ⊂ X` has `k`-rational singularities then `X` has them near `D` (the abstract states only "we prove inversion of adjunction"). Boundary: characteristic 0 (Du Bois complexes, Hodge filtration); even if the proof uses positive-characteristic or mixed-characteristic tools (as Witaszek often does), the statement concerns local singularity types, not rational points or group structures. (2025 `v3`; abstract only.) [pcc:unverified]

**3. Construction / missing bridge.** Two leads could in principle touch singularities: Xedni (lifting to `Q` and degenerate members of pencils of cubics) and PDP (summation-polynomial hypersurfaces `S_m = 0`). In neither does a singularity invariant depend on `k`: the Xedni failure is a rank/height-probability failure (JKSST), and detecting an `F_p`-point of `S_m` is unrelated to the singular locus of `S_m`. An auxiliary variety `V_{P,Q}` whose singularity type changes exactly when `Q = kP` would have to see the `n`-division structure (degree `≥ n`), and `k`-rationality has no finite-field test (only `F`-rationality, a different notion). Missing bridge: a positive-characteristic "higher rationality" invariant computable in `poly(log p)` on a low-degree variety attached to the instance that jumps on the relation — no such construction exists.

**4. Hypothesis vs null.** H1: singularity invariants of some instance-built variety determine `k`. H0: no instance-built variety of degree `< n` has `k`-dependent local structure. H0 holds (division-polynomial degree argument).

**5. Charged cost model.** `∞`. B-rho `0.886√n`.

**6. Smallest discriminating check.** Literature check: Friedman–Laza definitions (char 0); JKSST 2000 to confirm singular-fibre considerations play no role in Xedni's failure. No experiment.

**7. Lean 4 / scope check.** None. Scope check = item 6.

**8. Dedup.** Distinct; not even an annex to Xedni/PDP.

---

## 3. Coverage table

| # | arXiv ID | Title (short) | Status | Primary obstruction | Rank |
|---|---|---|---|---|---|
| 37 | 2612.26103 | Hexagonal webs, Schubert torsion, KL coefficients | NO-GO | O1 + O3 | 6 |
| 38 | 2612.26932 | Locally psd matrices / GTZ conjecture | NO-GO | O6 | 7 |
| 39 | 2612.26936 | Conic group laws on Büchi surface `B_4` | NO-GO | O2 + O3 (+O7) | 3 |
| 40 | 2612.27025 | Integrability/quantization of decorated quiver varieties | NO-GO | O6 (+O5) | 9 |
| 41 | 2010.12511 | Birational geometry of OG10 tenfolds | NO-GO | O4 (+O6) | 1 |
| 42 | 2310.13185 | Point insertion / open `r`-spin theories I | NO-GO | O6, O1/O5 shadow | 5 |
| 43 | 2501.13300 | Bruhat–Tits group schemes over semi-local Dedekind rings | NO-GO | O7 + O3 | 4 |
| 44 | 2507.23259 | Cohomology of partial Hessenberg varieties | NO-GO | O5 | 2 |
| 45 | 2510.11378 | Inversion of adjunction, higher rational singularities | NO-GO | O6 | 8 |

Each of the nine supplied IDs appears exactly once; order preserved; none merged, skipped, or replaced.

## 4. Ranking by expected information gained per unit cost

1. **41 (O4 barrier lemma).** Hours of proof writing; yields a reusable, Lean-formalizable prime-field barrier for the entire higher-genus/abelian-variety lead family. Highest value per cost.
2. **44 (O5 orbit lemma).** Minutes to formalize the combinatorial core in Mathlib; kills a whole class of "attach an operator to `Q`" proposals atlas-wide.
3. **39 (Büchi scope experiment).** `≤ 2` CPU-hours; closes the only superficially plausible "conic group law = subexponential torus" temptation with a concrete computation (and would surface an isogeny if my reading of the endomorphisms is wrong).
4. **43.** Literature check reaffirming O7/O3; low cost, low-moderate information.
5. **42.** Literature check; records the `X_1(n)`/`n`-spin tautology as DLP-complete.
6. **37.** Literature check; low information.
7. **38.** Literature check + trivial simulation; very low information.
8. **45.** Literature check; very low information.
9. **40.** Literature check; very low information.

## 5. Primary sources relied on (from memory; not browsed; bibliographic details to be verified before citation)

- Shoup, EUROCRYPT 1997; Nechaev 1994 — generic-group `Ω(√n)`.
- Pollard 1978; Wiener–Zuccherato (negation map); van Oorschot–Wiener (distinguished points).
- Jacobson–Koblitz–Silverman–Stein–Teske 2000, "Analysis of the xedni calculus attack"; Silverman 2000.
- Silverman–Suzuki 1998 (index calculus fails on prime-field elliptic curves); Semaev 2004 (summation polynomials, ePrint 2004/031); Gaudry, J. Symb. Comp. 2009; Diem, Compositio 2011; Gaudry–Thomé–Thériault–Diem, Math. Comp. 2007; Diem, ANTS VII 2006 (plane curves of small degree).
- Menezes–Okamoto–Vanstone 1993; Frey–Rück 1994; Balasubramanian–Koblitz, J. Cryptology 1998; Smart 1999 / Satoh–Araki / Semaev 1998 (anomalous curves).
- Kohel 1996 (thesis, isogeny volcanoes); Jao–Miller–Venkatesan, ASIACRYPT 2005 (random self-reducibility within isogeny classes).
- Lemmermeyer, "Conics – a poor man's elliptic curves" (2003 preprint) — Pell-conic group laws over `F_p`.
- Buell, Math. Comp. 1987, integer squares with constant second difference (Büchi sequences).
- Reid 1972 (thesis), intersections of two quadrics; standard dP4 facts (ten conic bundle structures, 16 lines).
- Mumford, *Abelian Varieties* — translations act trivially on cohomology; Albanese universality.
- Laza–Saccà–Voisin, Acta Math. 2017 (intermediate Jacobian fibration of a cubic fourfold); Prym description of `J(Y)` for cubic threefolds via conic bundles.
- Crainic–Fernandes, Ann. Math. 2003 (integrability of Lie algebroids/Poisson manifolds); Nakajima 1994/1998 (quiver varieties); Hausel–Letellier–Rodriguez-Villegas 2013 (point counts/Kac polynomials).
- Jarvis 2000; Chiodo 2006 (algebraic moduli of `r`-spin curves).
- De Mari–Procesi–Shayman 1992; Tymoczko 2006; Precup 2013 (Hessenberg varieties, affine pavings).
- Friedman–Laza (higher Du Bois / higher rational singularities, 2022–2024); Mustață–Popa (`k`-Du Bois); Smith 1997 (`F`-rational ⇒ rational).
- Kuperberg 1996 (spider/web categories) as background for entry 37.

Mathlib availability assumptions (as of my cutoff): `WeierstrassCurve`/`EllipticCurve` with group law on affine points, `ZMod`, `GaloisField`, `Matrix.det`, `card_GL_field`, `MulAction` orbit lemmas; **absent:** schemes-level Albanese, étale cohomology, divisors/Riemann–Roch on curves, generic-group model.
