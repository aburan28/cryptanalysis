# Prime-field ECDLP idea-assessment report — assigned arXiv batch (entries 1–9 as transmitted)

## 0. Scope, conventions, shared obstruction lemmas

**Transmission note (non-negotiable coverage).** The assignment header announces 71 entries, but the message body contains exactly nine: 2612.25496, 2612.25555, 2612.25799, 2612.26046, 2612.26052, 2612.26097, 2612.26121, 2612.26207, 2612.26214. I assess exactly these nine, in the supplied order, with exact IDs/titles. I do not fabricate the remaining 62 IDs; the coverage table lists the nine transmitted entries and flags the shortfall. All assessments are from the supplied abstracts plus standard background; nothing was browsed and no experiment was run. All predictions are **[pcc:unverified]**.

**Target problem and conventions.** E: y² = x³ + ax + b over F_p, p > 3; n = #E(F_p) prime with p ∤ n (n = p is the anomalous case, a published solve: Satoh–Araki, Semaev, Smart 1998–99); P a generator; Q = kP with k ∈ Z/n unknown; Q enters only through (x_Q, y_Q) ∈ F_p². Verification of a candidate k: one scalar multiplication, ≈1.5·log₂n group ops (≈384 ops ≈ 2¹² F_p-mults at 256 bits). Replay certificate for any claimed solve: (p, a, b, x_P, y_P, x_Q, y_Q, k) and the check kP = Q.

**Baselines (same target, 256-bit n).** Pollard rho with negation map: ≈0.886·√n ≈ 2^127.8 group additions (≈2^130.5 F_p-mults with batched affine additions), negligible memory (distinguished points), linear parallel speedup (van Oorschot–Wiener). Prime-field index calculus: no published method beats rho (Semaev summation polynomials have no decomposition oracle over F_p; Gaudry/Diem need subfields); the charged IC baseline is therefore "rho". Coppersmith/lattice methods apply only to short/structured scalars, where BSGS/kangaroo already cost O(√k). [pcc:unverified]

**Shared obstruction lemmas** (each is elementary; they are stated once and cited by the cards; Lean-ready forms in §7 of the relevant cards):

- **L-TRANS (functorial-invariant collapse).** Let I be any invariant of polarized elliptic curves (E, L) functorial under isomorphisms (divisor rules, cohomology dimensions, numerical classes). Write L of degree d as L_R := O((d−1)O + R). Translation t_s gives (E, L_R) ≅ (E, L_{R−ds}), so I(E, L_Q) = t_s^*-transport of I(E, L_O) for any s with ds = Q. Hence I reveals at most a d-th root of Q, i.e. the point d⁻¹Q ∈ E(F_p) (p ∤ d, gcd(d,n)=1): a bijective, DL-preserving relabeling. No functorial invariant of (E, L_Q) carries information about k beyond the point Q itself. [pcc:unverified]
- **L-INTERP (no low-degree algebraic logarithm; published).** Any polynomial f over F_p with f(x(kP), y(kP)) = k on a large set of k has degree lower-bounded polynomially in the size of that set (Lange–Winterhof 2005; Kiltz–Winterhof 2006; exact constants [pcc:unverified from memory]). Any "cycle class / modular function reads off k" idea must evade this.
- **L-SPLIT (lift-and-logarithm collapse).** Let G be an abelian group, H ≤ G a subgroup on which multiplication by n is bijective, and nG ⊆ H. Then G = H ⊕ G[n], with projection π(g) := the unique h ∈ H with nh = ng. Apply to G = E(Z_p), H = E₁(Z_p) (formal group; a Z_p-module, n invertible since p ∤ n), nG ⊆ H because G/H ≅ E(F_p) has exponent n. Every homomorphism L: E(Z_p) → (Q_p,+) (e.g. the extended p-adic elliptic logarithm) vanishes on G[n] ≅ E(F_p). Consequently, for lifts P̃, Q̃ of P, Q, the quantity L(Q̃) − kL(P̃) = log(π(Q̃)) − k·log(π(P̃)) is independent of the reductions: zero bits about k. (For n = p the sequence does not split generically and Smart's attack works — the published exception.)
- **L-SPEC (specialization/restriction collapse).** Let Λ be a finitely generated abelian group with computable law (NS of a surface, Mordell–Weil of an elliptic surface, Chow group of a lift) and s: Λ → E(F_p) a computable homomorphism with s(e_j) = T_j. Given Q by coordinates, producing λ ∈ Λ with s(λ) = Q is *equivalent* to the multi-base DL of Q in ⟨T_1,…,T_r⟩; knowing ker s is equivalent to knowing the DLs of the T_j. Lattice-theoretically, preimages of Q of height ≈ n^{2/r} exist (Minkowski), but finding one is CVP in the unknown kernel lattice. Therefore lifting to Λ cannot beat generic multi-base DL (≈√n).
- **L-AMB (ambient-surface relation triviality).** For E ⊂ X (surface over F_q) and a curve C ⊂ X meeting E properly in R_1,…,R_d, the relation R_1 + … + R_d = s_{[C]} ∈ E(F_q) (s_{[C]} the "sum" of the class [C]|_E ∈ Pic^d(E)) is the only relation X contributes; it is the group law applied to points that must already be found by coordinates. Surface-assisted relation finding is therefore a sub-case of PDP (point decomposition) on E; the ambient geometry never supplies a smoothness notion.
- **L-TORUS (maps to tori).** With G = E(F_p) ≅ Z/n, n prime, p ∤ n: Hom(G, F_p^+) = 0; Hom(G, F_{p^e}^×) ≠ 0 iff n | p^e − 1, in which case it is realized by the Weil/Tate pairing (MOV/Frey–Rück). Any "toric/mirror/degeneration" route to a torus-valued log must pass through this gate.

---

## Card 1 — 2612.25496 — *A candidate for a new tautological relation on $\overline{\mathcal{M}}_{4,27}$ in Chow*

1. **Status:** `NO-GO (identity-type input; no point-dependent content; L-INTERP)`.

2. **Ingredient and prior-art boundary.** Specific theorem: a codimension-19 class QQ on M̄_{4,27}, obtained by gluing the genus-2 relation Q ∈ RH*(M̄_{2,14}) (arXiv:2611.17536) to its pullback to M̄_{2,15} along a boundary gluing map, is a cohomological relation outside the span of Pixton's 3-spin (Witten r=3 class) relations; it vanishes in Chow conditionally on Bloch–Beilinson. Boundary: characteristic-zero/complex orbifold cohomology, Q-coefficients, universal (holds identically for every family); Bloch–Beilinson is a number-field conjecture with no finite-field content for a fixed curve.

3. **Missing bridge (instead of construction).** The only ECDLP-relevant stacks are M_{1,n}. The DL datum is a single F_p-point x = (E, O, P, Q) ∈ M_{1,3}(F_p); the unknown is which "graph divisor" Z_k := closure{Q = kP} ⊂ M̄_{1,3} contains x (x ∈ Z_k(F_p) ⇔ k ≡ k₀ mod n). The classes [Z_k] ∈ Pic(M̄_{1,3})_Q are tautological (Belorousski: Pic(M̄_{1,n})_Q is spanned by λ and boundary) and quadratic in k by the theorem of the cube: [Z_k] = k[Z_1] + (1−k)[Z_0] + ½(k²−k)·π*(c), c a ψ-type class on M̄_{1,2}. But a relation such as QQ = 0 is an identity in the ring; evaluated against the one cycle available by coordinates (the point x) it is the zero polynomial in k. To extract k one would need an *effective Z_k-membership test* computable from x in poly(log p) — which is ECDLP itself — or a modular function on M_{1,3} separating the Z_k, forbidden at low degree by L-INTERP. No gluing/3-spin/Chow content touches this.

4. **Hypothesis vs null.** H1 (what a proponent would need): some tautological class pulled back to the fiber E² over [E] has intersection numbers with x-derived cycles that depend on k₀ and are computable. H0: every such pullback is a combination of diagonals, [O]-pullbacks and fiber-constant classes, invariant under simultaneous translation, hence constant in k₀; recovery rate 1/n. Published: Pixton relations (Pandharipande–Pixton–Zvonkine), Getzler's genus-1 relation; new here: nothing. **[pcc:unverified]** that H0 holds for every tautological class is immediate from the definition of the fiber as a translation quotient.

5. **Charged cost.** No mechanism to charge. The implied algorithm "test k over Z/n" costs n scalar multiplications ≈ n·2¹² F_p-mults, i.e. 2^268 at 256 bits vs rho 2^130.5. Setup/online/memory/failures: n/a.

6. **Smallest scope-confirming action.** Literature check only: (i) Belorousski's description of Pic(M̄_{1,n})_Q; (ii) Lange–Winterhof / Kiltz–Winterhof interpolation degree lower bounds (L-INTERP). Optional 1-minute Rust sanity: for p ≈ 2¹⁶, enumerate (P, Q) ∈ E(F_p)² and check the Z_k(F_p) (k ∈ Z/n) partition E(F_p)×E(F_p) \ ({O}×E) into n blocks of size n−1 each, confirming "DL = block index" with no numerical invariant separating blocks. Kill criterion: none needed; resource cap: trivial; certificate: block counts.

7. **Lean 4 obligations.** Formalizable now: `Z_k := {(P,Q) : Q = k•P}`, disjointness for k ≢ k' (mod n), each of size n−1, translation invariance of the fiber description. Hardest missing lemma: a Weil-bound-type degree lower bound for interpolation of the DL function (L-INTERP) — far from Mathlib.

8. **Dedup.** Distinct from PKM/Xedni/Coppersmith/isogeny/higher-genus/digit/PDP; registers the "tautological/identity input" no-go. Nearest lead: PDP (relation finding), which it does not advance.

---

## Card 2 — 2612.25555 — *Homological mirror symmetry for the Cox category*

1. **Status:** `NO-GO (toric varieties have no Pic⁰; A-side is symplectic/complex-only; L-TORUS)`.

2. **Ingredient and prior-art boundary.** Specific theorem: the Cox category — a single category gluing D^b Coh(X_Σ) over all toric varieties sharing a Cox ring S (all GIT chambers) — is equivalent to a partially wrapped Fukaya category; three independent proofs interfacing with toric HMS. Boundary: the B-side (graded S-modules, toric varieties) is defined over any field, but the A-side (Fukaya category, Lagrangian skeleta, Novikov/C coefficients) is complex/symplectic; the equivalence is characteristic zero.

3. **Missing bridge.** An elliptic curve over F_p is not toric and not a Mori dream space (Pic⁰(E_{F̄_p}) is infinite, so its Cox ring is not finitely generated); there is no "Cox category of E". E sits only as an anticanonical divisor of a toric surface (e.g. plane cubic ⊂ P²), and restriction D^b(P²) → D^b(E) sees only O(3kO + fixed), never Pic⁰(E) ≅ E(F_p). Toric/Cox methods see exactly the degenerate cubics (nodal/cuspidal), whose point groups F_p^× and F_p^+ have easy DL — but no F_p-rational group map E(F_p) → torus exists except pairings (L-TORUS), i.e. the published MOV/Frey–Rück gate. The transcendental elliptic HMS (Polishchuk–Zaslow) identifies Pic⁰(E_C) with flat U(1)-connections via periods; the finite-field shadow of a period map is the p-adic elliptic log, void for p ∤ n (L-SPLIT). Bridge required: an "arithmetic Fukaya category" over F_p whose mirror of Pic⁰(E)(F_p) is a group with cheap DL and whose mirror functor is poly(log p)-computable — this would be a homomorphism contradicting L-TORUS unless n | p^e − 1 for small e.

4. **Hypothesis vs null.** H1: a Cox-category/toric-HMS construction yields a computable homomorphism E(F_p) → (cheap group). H0: no such homomorphism exists outside embedding degree e ≤ 6-ish (pairings); recovery 1/n. Published: MOV, Frey–Rück, Polishchuk–Zaslow. New: nothing. **[pcc:unverified]**.

5. **Charged cost.** No mechanism. If a pairing route is forced: MOV costs L_{p^e}[1/3] only when n | p^e − 1 with e small — a published, curve-specific exception (probability ≈ 0 for random curves); otherwise exhaustive. Rho 2^130.5.

6. **Smallest scope-confirming action.** Literature check: Hu–Keel (Mori dream spaces ⇔ finitely generated Cox ring; abelian varieties/elliptic curves excluded), Polishchuk–Zaslow 1998. Optional Rust micro-check (seconds): for a toy curve compute the embedding degree e = ord_n(p) and confirm Hom(E(F_p), F_{p^e}^×) ≠ 0 only there (L-TORUS). Kill criterion/certificate: e and n | p^e − 1.

7. **Lean 4 obligations.** L-TORUS is immediate in Mathlib (`ZMod n`, `orderOf`, Lagrange). Hardest missing: anything about toric varieties/Fukaya categories (not in Mathlib; unneeded for the no-go).

8. **Dedup.** Distinct from all leads; collapses, if forced, into the PKM lead (atlas label; if it is the pairing/MOV lead, the only torus-valued maps live there). No advance.

---

## Card 3 — 2612.25799 — *Functorial divisor rules and moduli of polarised varieties*

1. **Status:** `NO-GO (functorial rules on (E, L) reduce to d-th roots of the polarization sum; L-TRANS; equals division polynomials)`.

2. **Ingredient and prior-art boundary.** Specific construction: a *functorial divisor rule* assigns to a polarized (X, L) an effective divisor compatibly with families; the general mechanism is the cokernel/determinant of a generically invertible map of reflexive sheaves, notably jet evaluation ev: H⁰(X, L^m) ⊗ O_X → P^k_X(L^m) (sheaves of principal parts), giving *jet divisors*; *jet stability* yields quasi-finite moduli morphisms and projective compactifications (K3, abelian surfaces, Enriques, Fano varieties of lines on cubic fourfolds). Boundary: algebraic, but the paper's settings are characteristic zero (klt pairs, stable minimal models); in characteristic p jet/Wronskian divisors can be non-reduced (Laksov–Thorup, Stöhr–Voloch), though for E and p ∤ d they are reduced.

3. **Missing bridge.** Exact specialization to E: L of degree d, L ≅ L_R = O((d−1)O + R). Jet evaluation H⁰(L) ⊗ O_E → P^{d−1}(L) is an isomorphism of rank-d bundles away from hyperosculation points; its determinant is a section of L^{⊗d} ⊗ ω^{⊗d(d−1)/2} ≅ L^d (ω_E trivial), degree d², with support {T : dT ∼ L} = {T : [d]T = R} = d⁻¹R + E[d]. So the canonical jet divisor of (E, L_Q) is [d]⁻¹(Q); as a function it equals c·ψ_d(x) translated by d⁻¹Q (ψ_d the division polynomial). By L-TRANS *every* functorial rule on (E, L_Q) is the transport of its value on (E, L_O) by a d-th root of Q, so the maximal information is the point d⁻¹Q — a relabeling k ↦ d⁻¹k. The bridge needed would be a divisor rule whose support is *not* a torsion translate (impossible by functoriality) or a sub-polynomial representation of [d]⁻¹ for d ≈ n (impossible: degree d²).

4. **Hypothesis vs null.** H1: some jet/Wronskian divisor of a coordinate-built polarization encodes k nontrivially. H0 (forced by L-TRANS): output ≅ d⁻¹Q + E[d]; recovery 1/n. Published: hyperosculation points of |dO| are E[d] (classical). New: nothing.

5. **Charged cost.** Computing the jet divisor of degree d: O(d²) F_p-mults (division-polynomial recurrence) or a d×d Wronskian determinant O(d³); to "see" k through a torsion-type divisor one needs d ≥ n: ≥ 2^512 ≫ rho 2^130.5. Setup: none; memory O(d²); every trial "fails" (yields d⁻¹Q); verification unchanged.

6. **Smallest scope-confirming experiment (Rust, < 1 min).** p = 10007 (or any p with a prime-order toy curve found by counting), d = 5. Basis of L(5O): {1, x, y, x², xy}; derivative via the invariant differential, f' := (2y)·∂_x f + (3x² + a)·∂_y f (i.e. df/ω). Compute the 5×5 Wronskian W as an element of F_p[x, y]/(curve) and verify W ≡ c·ψ_5(x) (c ∈ F_p^×), hence zeros = E[5] \ {O} with pole order 24 at O. Control: random polynomial of the same degree (zeros not torsion). Support gate/kill: equality holds vs fails; certificate: c and the reduced polynomial. Resource cap: trivial. Information gain: closes all "Wronskian/jet" variants in the atlas.

7. **Lean 4 obligations.** L-TRANS in abstract form: for any map D from {(E, L)}/≅ to Div(E) with D(φ*L) = φ*D(L), D(L_Q) = t_s^* D(L_O) whenever ds = Q — a two-line proof over Mathlib's `WeierstrassCurve` group law (translation = addition of a point). Hardest missing: sheaves of principal parts (not in Mathlib; not needed for the no-go).

8. **Dedup.** Collapses into the digit lead (torsion/division descent) with zero advance; not Xedni/Coppersmith/isogeny/PDP.

---

## Card 4 — 2612.26046 — *On Lipman's vanishing conjecture*

1. **Status:** `NO-GO (cohomology-dimension statements are numerical/translation-invariant; the only char-p input is F-splitting = ordinarity, already in the attack landscape)`.

2. **Ingredient and prior-art boundary.** Specific theorems: (a) R^i f_*(ω_Y ⊗ IO_Y) = 0 (i > 0) for f: Y → Spec R a composition of closed-point blow-ups over a regular local ring, in Kawamata–Viehweg form (any characteristic); (b) counterexamples in every characteristic p > 0 when positive-dimensional regular centers are allowed; (c) via logarithmic Hodge–Tate splitting, log Akizuki–Nakano vanishing for successive closed-point blow-ups of F-split F-finite regular projective varieties. Boundary: positive/mixed characteristic commutative algebra; statements about dimensions of coherent cohomology; for curves, closed-point blow-ups are isomorphisms (vacuous).

3. **Missing bridge.** Objects buildable from (E, P, Q) by coordinates: E itself (vacuous), E×E blown up at (P, Q), ideal sheaves of points. Lipman-type vanishing there is point-independent (rational singularities of a point blow-up). The only k-sensitive cohomology on E×E is h⁰(O(Γ_k − Γ'_k)) ∈ {0,1} for translates Γ'_k of the graph of [k] — exactly DL verification — and writing Γ_k costs degree ≈ k². On E itself, Riemann–Roch leaves only h⁰(O(Q − kP)) ∈ {0,1}: verification again. The characteristic-p input (F-split ⇔ ordinary for E and E×E, Mehta–Ramanathan) is the supersingular/ordinary dichotomy that already determines the pairing (MOV) regime. Bridge required: a coherent-cohomology invariant of a coordinate-built scheme that depends on k through something other than Pic⁰-membership of an exponential-degree divisor — none; L-TRANS applies to all numerical invariants, and Pic⁰-membership is the DL.

4. **Hypothesis vs null.** H1: a vanishing/non-vanishing pattern (closed-point blow-ups of a coordinate-built scheme) varies with k and is poly-computable. H0: all such patterns are translation-invariant or require an exponential-degree ideal; recovery 1/n. Published: Mehta–Ramanathan F-splitting; MOV/Frey–Rück for supersingular curves. New: nothing.

5. **Charged cost.** No mechanism; the only computable arithmetic input (a_p mod p, i.e. ordinarity) costs one point count (poly-time, Schoof/SEA) and yields ≤ 1 bit, namely which published attack class applies. Rho 2^130.5; MOV applies only if supersingular (never for prime-order E over F_p with n ≠ p + 1 small embedding degree) — published exception.

6. **Smallest scope-confirming action.** Literature check: Mehta–Ramanathan (F-split ⇔ ordinary), Lipman's theorem on rational singularities of point blow-ups. No experiment adds information.

7. **Lean 4 obligations.** None beyond card-level restatement of "h⁰(O(Q − kP)) = 1 ⇔ Q = kP" (Riemann–Roch on E; not in Mathlib). Hardest missing: coherent cohomology of blow-ups (far).

8. **Dedup.** Collapses into the isogeny/ordinary-vs-supersingular classification and the PKM lead (if pairing); no advance.

---

## Card 5 — 2612.26052 — *Sharp Arakelov type Inequalities and Ball Uniformization*

1. **Status:** `NO-GO (global numerical inequalities for families; complex-analytic Higgs/VHS; no single-fiber content)`.

2. **Ingredient and prior-art boundary.** Specific theorem: for a Viehweg–Zuo Higgs system on a log pair (S, D) with K_S + D nef, b = dim S, a rank-one Hodge subsheaf L generating a Higgs subsystem of length N satisfies c₁(L)·(K_S+D)^{b−1} ≤ (N/(b+1))(K_S+D)^b (proof via the Hilbert function of the algebra generated by the Higgs field); equality (b ≥ 2, ample) ⇔ log Miyaoka–Yau equality ⇔ compact complex ball quotient; weight-one and pluricanonical variants. Boundary: complex-analytic (Simpson correspondence, VHS, ball uniformization); characteristic zero; invariants are degrees/intersection numbers over the whole base.

3. **Missing bridge.** ECDLP is a question on one fiber; Arakelov data are base-global. The b = 1, weight-one case over a modular curve (Legendre family: N = 1, deg λ = ½ deg Ω¹(log D)) has a characteristic-p shadow — the Hasse invariant ∈ H⁰(λ^{p−1}) has degree (p−1)/2 = number of supersingular λ's (Igusa/Deuring) — again point-independent. The only family built from the DL unknown is the universal curve over Z_k ≅ M_{1,2}, whose Hodge bundle is independent of k. Bridge required: a family parametrized by data computable from (P, Q) whose Arakelov degree is a nonconstant function of k — contradicts L-TRANS (Hodge/Arakelov degrees are numerical) unless the family's construction already encodes k.

4. **Hypothesis vs null.** H1: some Higgs-length/Arakelov quantity of a coordinate-built family depends on k. H0: all such quantities are numerical invariants of M_{1,2}-families; recovery 1/n. Published: Faltings/Arakelov inequality, Igusa's supersingular count. New: nothing.

5. **Charged cost.** No mechanism; computing deg λ or supersingular counts is point-counting (poly) and yields 0 bits about k. Rho 2^130.5.

6. **Smallest scope-confirming action.** Literature check: Faltings 1983 (Arakelov inequality for abelian schemes), Igusa 1958 (supersingular Legendre parameters); verify the char-p shadow is a count over the base, not a function on a fiber.

7. **Lean 4 obligations.** None (nothing to formalize beyond L-TRANS, already in Card 3).

8. **Dedup.** Nearest: Xedni (heights/Arakelov theory in Silverman's lift), not advanced; distinct from PKM/Coppersmith/isogeny/higher-genus/digit/PDP.

---

## Card 6 — 2612.26097 — *Gamma-integral FJRW periods and critical $L$-values*

1. **Status:** `NO-GO (complex periods/L-values; the finite-field shadow of a period map is the formal-group log, void for p ∤ n by L-SPLIT; the only curve involved, 27a/Fermat cubic, is j = 0 CM with published special attacks)`.

2. **Ingredient and prior-art boundary.** Specific results: for the sextic Landau–Ginzburg model, the FJRW unit pairing of the Gamma-integral flat section on a difference of graded Koszul classes equals −648/(2πi)⁴ × an exponential period of the primitive form; at the Fermat fiber the rapid-decay cycle maps to a compact class with period L(f_{108.4.a.c}, 3); for the sum of Koszul classes the first marginal derivative gives (4π²i/(9√3))⁻¹·L(f_{27.2.a.a}, 1) — f_{27.2.a.a} is the newform of the conductor-27 isogeny class containing the Fermat cubic (CM by Z[ζ₃]); a cylinder correspondence splits h¹(F₃)(−1) off the middle motive; saturated Betti lattices and cokernel (Z/3Z)² of rapid-decay → compact homology. Boundary: complex Hodge theory, transcendental periods, Beilinson-type L-value identities; characteristic zero.

3. **Missing bridge.** For E_27 (j = 0) over F_p: p ≡ 2 (3) ⇒ supersingular, #E = p + 1, embedding degree 2 ⇒ MOV (published, L_{p²}[1/3]); p ≡ 1 (3) ⇒ ordinary CM, #E = p + 1 − a_p with a_p from the Hecke character (Cornacchia), 3 | #E (rational 3-torsion), and the order-6 automorphism gives a √3-factor rho speedup (Duursma–Gaudry–Morain; Wiener–Zuccherato) — all published; generic j has no link to this motive. The p-adic shadow of "Gamma-integral" is Gross–Koblitz (Jacobi sums as products of Γ_p), which computes point counts, not logarithms. A genuine mechanism would need a computable homomorphism E(F_p) → (G,+) with cheap DL in G; the only ones known are the formal-group log (n = p; Smart) and pairings (n | p^e − 1); L-SPLIT and L-TORUS close everything else. [pcc:unverified]

4. **Hypothesis vs null.** H1: lattice/period structure of h¹(F₃)(−1) induces a computable additive invariant on E_27(F_p). H0: every lift-based additive invariant factors through E₁(Z_p) and vanishes on the prime-to-p lift of E(F_p); recovery 1/n. Published: Smart/Satoh–Araki/Semaev; MOV; Gross–Koblitz. New: nothing. **[pcc:unverified]** only in that I have not re-derived the FJRW normalizations.

5. **Charged cost.** Lift-and-log "mechanism": Hensel lift O(log p) mults, formal log mod p² O(log p); information 0 bits (L-SPLIT); expected failed trials n. Rho 2^130.5 (2^130 with the j = 0 automorphism factor). Verification unchanged.

6. **Smallest scope-confirming experiment.** Identical to Card 8's L-SPLIT experiment (shared; run once).

7. **Lean 4 obligations.** L-SPLIT abstract form (Card 8). Hardest missing: formal groups/elliptic logarithm (not in Mathlib).

8. **Dedup.** Collapses into published isogeny/CM (j = 0 GLV/automorphism), PKM (pairing, p ≡ 2 mod 3) and anomalous-lift (Xedni-adjacent) leads; no advance.

---

## Card 7 — 2612.26121 — *Smooth rational quartics and set-theoretic complete intersections*

1. **Status:** `NO-GO (class-group "infinite order" is a torsion-free NS statement; transport to E(F_p) via restriction collapses by L-SPEC/L-AMB; char-0 only)`.

2. **Ingredient and prior-art boundary.** Specific theorems (char 0, algebraically closed): a smooth rational quartic C ⊂ P³ cut out set-theoretically by F = G = 0 forces deg F, deg G ≥ 5; on a normal quartic S ⊃ C the class [C] − H has infinite order in Cl(S), proved by comparing local adjunction corrections with gradient vanishing along C and negative indices of Milnor intersection forms; nonnormal quartics via descent from normalizations/double structures/conic fibrations; Du Val quintics: second degree between 8 and 672. Boundary: characteristic zero (set-theoretic complete intersections behave differently in char p, e.g. Cowsik–Nori for affine curves); algebraically closed base; genus-0 curve, no Pic⁰. [pcc:unverified]

3. **Missing bridge.** The paper's object is "order of a class in the finitely generated group Cl(S)" (K3-type surface); ECDLP is "order/relations in the finite group Pic⁰(E) = E(F_p)". The only transport is restriction Λ := NS(S)_{E-degree 0} → E(F_p) for a surface S ⊃ E; by L-SPEC producing a class restricting to Q is the multi-base DL, and by L-AMB any coordinate-driven curve through Q (e.g. a plane section H_Q: Q = h − (R₁ + R₂ + R₃) for E a quartic c.i.) yields a PDP relation with unknown R_i — the standard prime-field failure. The quantitative gap: NS(S) has rank ρ ≤ 22, preimages of Q of height ≈ n^{2/ρ} exist (small, e.g. 2^26 for ρ = 20), but finding one is a cubic polynomial system in ≈ n^{2/ρ} unknowns whose solution set is a coset of the unknown kernel lattice; no solver beats the generic ≈√n. Bridge required: a smoothness notion on E(F_p) (open PDP problem) or a computable kernel of restriction (equivalent to DL of ρ − 1 points). [pcc:unverified]

4. **Hypothesis vs null.** H1: local adjunction/Milnor-form bookkeeping on a surface S ⊃ E transports to effective relations in E(F_p). H0: all transported relations are L-AMB group-law identities; recovery 1/n beyond PDP. Published: Jacobson–Koblitz–Silverman–Stein–Teske (Xedni fails by height growth), Shioda–Tate/MW lattices. New here: the registration of L-SPEC as a formal atlas lemma (not a mechanism). **[pcc:unverified]** for the n^{2/ρ} scaling (Minkowski heuristic on random index-n sublattices).

5. **Charged cost (would-be surface descent).** Setup: NS/MW of a K3 over F_p — poly(log p) via point counting but with large constants; online: solve for a section through Q — system size ≥ n^{2/ρ} with no sub-exponential solver, or equivalently (ρ−1)-base DL ≈ √n; memory: lattice basis; failed trials: all; verification unchanged. Strictly ≥ rho 2^130.5.

6. **Smallest scope-confirming experiment (Rust, minutes).** Toy rational elliptic surface Y: y² = x³ + a(t)x + b(t), deg a ≤ 4, deg b ≤ 6, over F_p with p ≤ 50; brute-force all sections with deg x ≤ 2 (p³ candidates, check the cubic is a square); pick t₀ with E_{t₀} of prime order n; compute DLs by brute force; verify (i) ker(specialization) equals the DL kernel (tautology), (ii) the number of enumerated sections specializing to a random Q matches the coset prediction, (iii) no relation among specialized points beyond group-law identities. Control: random points vs section specializations (indistinguishable). Kill criterion: any extra relation (would contradict L-SPEC). Cap: < 10⁷ operations. Certificate: section list + DL table.

7. **Lean 4 obligations.** L-SPEC in abstract form: for a hom s: Λ → G with G cyclic of prime order n, "find λ with s(λ) = Q" ⇔ "multi-base DL"; two-line definitional proof over `AddMonoidHom`. Hardest missing: Shioda–Tate/NS of surfaces (far; unneeded).

8. **Dedup.** Xedni-negative and PDP: registers L-SPEC (new formal obstruction, not an attack); otherwise no advance.

---

## Card 8 — 2612.26207 — *The Strong Oort Conjecture in Odd Characteristic*

1. **Status:** `NO-GO (char-0 lifting of wild p-group covers; ECDLP covers with group Z/n, p ∤ n, are étale and lift trivially; every lift+logarithm route dies by L-SPLIT)`.

2. **Ingredient and prior-art boundary.** Specific theorems: for k algebraically closed of characteristic p > 2, the local Oort groups are exactly the cyclic groups and D_{2pⁿ} (n ≥ 1); the dihedral local lifting conjecture holds for all odd p and n, proved by induction over the reduced final upper jump using polynomial representatives of Kummer characters, depth via coefficient valuations, a norm computation, boundary intersection multiplicities and a recurrence for lengths of solution schemes; global corollary via the local–global principle. Boundary: deformation theory of wildly ramified covers of k[[t]] to characteristic 0 (existence statements over p-adic rings; not effective algorithms); algebraically closed residue field. [pcc:unverified]

3. **Missing bridge.** Covers of E relevant to DL: the dual isogeny E/⟨P⟩ → E (group Z/n, p ∤ n) is étale, lifts canonically, and carries no additive structure; Artin–Schreier (p-cyclic) covers of E — the paper's objects — have nothing to do with E(F_p) ≅ Z/n when p ∤ n. The one interaction (n = p) is Smart's published attack. A lifting route must terminate in a homomorphism E(Z_p) → (Q_p,+); by L-SPLIT, E(Z_p) = E₁(Z_p) ⊕ E(Z_p)[n] and every such homomorphism kills E(Z_p)[n] ≅ E(F_p): L(Q̃) − kL(P̃) = log π(Q̃) − k log π(P̃) is independent of k. Bridge required: an additive invariant on the prime-to-p torsion of E(Z_p) — none exists (it is a finite group injecting into E(F_p)); or a p-adic lift of the *problem* in which n-torsion becomes p-power torsion — impossible (orders are preserved by reduction for p ∤ n).

4. **Hypothesis vs null.** H1: some Oort-type lifted cover with group Z/n (or an auxiliary p-group cover) yields a computable additive invariant separating k. H0 (L-SPLIT): all lift-based logarithms vanish on the lift of E(F_p); recovery 1/n. Published: Satoh–Araki, Semaev, Smart (n = p), Deuring/Serre–Tate lifts (point counting). New here: L-SPLIT as an atlas-level scope lemma (not a mechanism). **[pcc:unverified]** only the numerical experiment below.

5. **Charged cost (would-be lift-and-log).** Setup: Hensel lift of P, Q to Z/p² — ≈ 2 inversions + O(1) mults; online: formal-group log mod p² — O(1) F_p ops; information: 0 bits for p ∤ n; expected failed trials n; verification 2¹² mults per trial ⇒ ≈ n·2¹² total vs rho 2^130.5. Memory negligible.

6. **Smallest scope-confirming experiment (Rust, seconds).** (a) p ≈ 2¹⁵, toy E with p ∤ n prime; for 10⁴ random k: Hensel-lift P, kP to E(Z/p²), compute z = −x/y and the truncated formal log mod p² for the multiples n·P̃, n·Q̃ (which lie in E₁), form the "Smart quotient" and test equality with k. Prediction: success rate ≈ 1/p (chance). (b) Control: an anomalous toy curve (search small p, (a,b) with #E = p, e.g. p ≈ 50–200): success rate ≈ 1 (except when the lift is canonical). Support gate: (b) ≥ 0.9; kill criterion: (a) success rate > 10/p would falsify L-SPLIT (it cannot). Certificate: tables of (p, a, b, P, Q, lifted coordinates, log values, outcome).

7. **Lean 4 obligations.** L-SPLIT abstract: `AddCommGroup G`, `H : AddSubgroup G`, `hn : Bijective (n • · : H → H)`, `hG : ∀ g, n • g ∈ H` ⊢ `G ≃+ H × G[n]` via π(g) := (n•·)⁻¹(n•g); plus "any `AddMonoidHom H → ℚ_p`-extension vanishes on G[n]". Fully within Mathlib. Hardest missing: formal group of E over Z_p and its logarithm (the instantiation; cited to Silverman AEC IV/VII).

8. **Dedup.** Xedni/anomalous-lifting negative; registers L-SPLIT. No advance to PKM/Coppersmith/isogeny/higher-genus/digit/PDP.

---

## Card 9 — 2612.26214 — *Twisted Beauville-Voisin class is Beauville-Voisin*

1. **Status:** `NO-GO (CH₀ identities on K3 surfaces are vacuous over finite fields and kill E(F_p) under pushforward; restriction routes collapse by L-AMB)`.

2. **Ingredient and prior-art boundary.** Specific theorem: for every complex projective K3 X and Brauer class α, the twisted Beauville–Voisin class (Chen–Li–Zhang–Zhang: discriminant of a stable α-twisted sheaf on a moduli space) equals the classical c_X ∈ CH₀(X)_Q; proof by elementary modifications of stable twisted bundles and Chow relations for isotropic divisors (D² = 0 classes, e.g. elliptic fibrations); consequence: twisted and ordinary Shen–Yin–Zhao filtrations agree on CH₀(X)_Q for smooth projective Bridgeland moduli spaces. Boundary: complex K3 surfaces, Q-coefficients, Mumford-infinite CH₀; over finite fields CH₀(X_{F_q})_{deg 0} is finite (Kato–Saito unramified class field theory) and, since K3 surfaces are simply connected, trivial at least away from p [pcc:unverified for the p-primary part — irrelevant since n ≠ p].

3. **Missing bridge.** Take X an elliptic K3 over F_q with fiber E = X_{t₀} (or any K3 ⊃ E). The pushforward i_*: CH₀(E)_0 = E(F_q) → CH₀(X)_0 = 0 (prime-to-p) is the zero map: Q − O ∼_X 0 for *every* Q, so every Chow relation on X among points of E (twisted or not) is automatically true and carries no information about k. The reverse direction, restriction Pic(X) → Pic(E) = CH₀(E), produces only L-AMB relations: for a curve C ⊂ X, Σ(C ∩ E) = s_{[C]} — identical in content to Semaev's line relation R₁ + R₂ + R₃ = 0 in P², with the constant replaced by the specialization of an MW/NS class whose log is itself unknown (L-SPEC). Bridge required: a correspondence X ⇝ E inducing a computable homomorphism from a group with easy DL *onto* E(F_q) with computable kernel — equivalent to DL (L-SPEC) — or a smoothness notion on E(F_q) (open PDP).

4. **Hypothesis vs null.** H1: BV-type 0-cycle identities on an ambient K3 induce effective relations in E(F_q). H0: i_* kills E(F_q), and restriction relations are L-AMB group-law identities; recovery 1/n beyond PDP. Published: Beauville–Voisin 2004 (c_X), Kato–Saito 1983/86, Semaev 2004. New here: L-AMB registered as a formal atlas lemma.

5. **Charged cost (would-be K3-assisted index calculus).** Setup: NS/MW of X over F_q (poly, large constants); factor base of size B; relation search: curves C in |D| through dim|D| factor-base points, last point in base with probability ≈ B/p (same as plane lines, since restriction H⁰(X, D) → H⁰(E, D|_E) is surjective, giving complete degree-d linear systems); expected cost ≈ p·(curve construction) per relation-batch — exponent 1 > rho's 1/2. Linear algebra B^{2+ε}; failed trials dominate; verification unchanged.

6. **Smallest scope-confirming action.** Literature check (Kato–Saito finiteness; π₁(K3) = 0 in char p; BV 2004). No experiment: the X = P² case *is* Semaev's published failure; the only change for general X is the constant s_{[C]} (L-AMB).

7. **Lean 4 obligations.** L-AMB abstract: for a hom r: Pic(X) → Pic(E) and C with r([C]) = Σ R_i, the identity Σ R_i = s_{[C]} is `rfl`-level; the content is definitional. Hardest missing: CH₀ of K3 surfaces over finite fields (far; unneeded).

8. **Dedup.** PDP/Xedni negative; registers L-AMB; no advance to any lead.

---

## Coverage table

| # | arXiv ID | Title (short) | Status | Shared lemma(s) |
|---|---|---|---|---|
| 1 | 2612.25496 | New tautological relation on M̄_{4,27} | NO-GO | L-INTERP |
| 2 | 2612.25555 | HMS for the Cox category | NO-GO | L-TORUS, L-SPLIT |
| 3 | 2612.25799 | Functorial divisor rules / jet stability | NO-GO | L-TRANS |
| 4 | 2612.26046 | Lipman's vanishing conjecture | NO-GO | L-TRANS |
| 5 | 2612.26052 | Sharp Arakelov inequalities / ball uniformization | NO-GO | L-TRANS |
| 6 | 2612.26097 | Gamma-integral FJRW periods / L-values | NO-GO | L-SPLIT, L-TORUS |
| 7 | 2612.26121 | Rational quartics / set-theoretic c.i. | NO-GO | L-SPEC, L-AMB |
| 8 | 2612.26207 | Strong Oort conjecture, odd characteristic | NO-GO | L-SPLIT |
| 9 | 2612.26214 | Twisted Beauville–Voisin class | NO-GO | L-AMB, L-SPEC |

Each transmitted ID appears exactly once, in supplied order, no merges/replacements. **Shortfall:** 62 of the announced 71 entries were not transmitted and are not assessed; their metadata must be re-sent for coverage.

## Ranking by expected information gained per unit cost

All nine are no-gos; the ranked items are scope-confirming actions and reusable obstruction registrations (information = how many future atlas proposals they close; cost = engineering/formalization effort).

1. **Card 8 (L-SPLIT) experiment + Lean lemma** — seconds of Rust, two-line Mathlib proof; closes every "lift to characteristic 0 and take a logarithm" proposal (also covers Cards 2 and 6). Highest value/cost.
2. **Card 3 (L-TRANS) Wronskian check + Lean lemma** — < 1 min; closes all jet/Wronskian/functorial-divisor variants and torsion-translate descents.
3. **Card 7/9 (L-SPEC, L-AMB) Lean registrations + toy elliptic-surface check** — minutes; closes surface/lattice/Chow-restriction "surface index calculus" variants; experimental content is tautological, formal content is useful for dedup.
4. **Card 1 (L-INTERP) literature verification** — moderate value: pins the exact published degree bounds forbidding low-degree algebraic DL functions; cost: reading two papers.
5. **Card 2 (L-TORUS) embedding-degree micro-check** — trivial; marginal value (already standard in the pairing lead).
6. **Cards 4, 5, 6 literature checks** — near-zero new information; included only for scope certification.

## Primary sources checked (from memory; nothing browsed; all post-cutoff claims limited to the supplied abstracts)

- Supplied abstracts for the nine entries above (sole source for their specific theorems).
- Pollard 1978; van Oorschot–Wiener 1999; Bernstein–Lange–Schwabe (negation map) — rho baseline.
- Semaev 2004 (summation polynomials); Gaudry 2009; Diem 2011 — prime-field IC boundary.
- Satoh–Araki 1998; Semaev 1998; Smart 1999 — anomalous attack (L-SPLIT exception); Silverman, *Arithmetic of Elliptic Curves* IV, VII — formal group/log.
- Menezes–Okamoto–Vanstone 1993; Frey–Rück 1994 — pairing gate (L-TORUS).
- Silverman 2000 (xedni); Jacobson–Koblitz–Silverman–Stein–Teske 2000 — Xedni failure (L-SPEC context).
- Lange–Winterhof 2005; Kiltz–Winterhof 2006 — interpolation lower bounds (L-INTERP; constants unverified).
- Belorousski 1998 (Chow of M̄_{1,n}); Getzler 1997; Pandharipande–Pixton–Zvonkine 2015 — Card 1 context.
- Hu–Keel 2000; Polishchuk–Zaslow 1998 — Card 2 context.
- Laksov–Thorup / Stöhr–Voloch — Weierstrass points in char p (Card 3).
- Mehta–Ramanathan 1985; Lipman 1969 — Card 4 context.
- Faltings 1983; Igusa 1958; Deuring — Card 5 context.
- Gross–Koblitz 1979; Duursma–Gaudry–Morain 1999; Wiener–Zuccherato 1998 — Card 6 context.
- Shioda 1990 (Mordell–Weil lattices); Cowsik–Nori — Card 7 context.
- Obus–Wewers 2014; Pop 2014 (Oort conjecture, cyclic case) — Card 8 context.
- Beauville–Voisin 2004; Kato–Saito 1983/1986 — Card 9 context.
