# Prime-Field ECDLP Idea-Assessment Cards — Assigned Subset 46–54

**Scope note.** The assignment delivered to me contains nine entries (numbers 46–54 of the 71-entry pool). All nine are assessed below in the supplied order; none is skipped, merged, or reordered. The arXiv IDs are dated after my knowledge cutoff, so every statement about a paper's *content* is derived solely from the supplied abstract; I have not browsed, run experiments, or consulted the full texts. All proposals, predictions, and un-run checks are **[pcc:unverified]** unless marked as standard theorems.

**Conventions used in every card.** [pcc:unverified]
- Instance: E/F_p, #E(F_p) = n prime, P a generator, Q = kP, unknown k. Q enters any pipeline only through (x(Q), y(Q)) ∈ F_p², possibly after randomisation R = Q + aP (a known). A claimed scalar is verified by one double-and-add, ≈ 1.5 log₂n group operations.
- Rho baseline (same target): Pollard rho with negation map, ≈ √(πn)/2 ≈ 0.886√n group ops, each ≈ 6–10 F_p multiplications (affine, batched inversion); memory O(1) with distinguished points. Interval-of-length-L variant: kangaroo, ≈ 2√L group ops.
- Best relevant index-calculus (IC) baseline for *prime* fields: none is known to beat rho. The closest published analyses are Semaev's summation polynomials (2004; prime-field decomposition has no subfield structure), Petit–Kosters–Messeng (PKC 2016, "PKM": digit/interval factor bases + Gröbner bases, concluded non-competitive), and Huang–Kosters–Yeo (2015, last-fall-degree obstructions). Semaev's 2015 heuristic subexponential claim is contested and treated here as unestablished.
- "Charged" cost means setup + online + failed trials + verification + target descent, with no stage metric presented as end-to-end.

---

## 46. 2601.04114 — Genus-one open r-spin theory and the Gelfand-Dikii wave function

**Status: NO-GO** (deformation-invariant intersection numbers carry no point data; the only arithmetic shadow is the modular curve Y₁(n), where the ECDLP becomes a diamond-operator problem with no known sub-√n evaluation).

**2. Ingredient and boundary.** Genus-one open r-spin intersection numbers with descendants on moduli of graded r-spin cylinders; agreement with the genus-one term of log of the Gelfand–Dikii wave function; open TRR, string and dilaton equations. Boundary: complex-symplectic (multisections, boundary conditions on relative cotangent summands, point insertion); the invariants are rational constants attached to the moduli stack, not functions on it. The only piece that survives over F_p: on a smooth genus-one curve, ω_E ≅ O_E, so a closed r-spin structure is a line bundle L with L^{⊗r} ≅ O_E, i.e. a point of Pic⁰(E)[r] ≅ E[r]; the moduli of (E, L) with L of exact order r is (up to ±) the modular curve Y₁(r). The *open/cylinder* structures of the paper have no algebraic char-p counterpart.

**3. Missing bridge (instead of construction).** Under the identification above, the ECDLP reads: (E,P), (E,Q) ∈ Y₁(n)(F_p) lie in the same fibre of Y₁(n) → Y₀(n); find the diamond operator ⟨k⟩ ∈ (Z/n)^×/±1 with ⟨k⟩(E,P) = (E,Q). A bridge would be a function f on Y₁(n), evaluable at (E,P) from (x(P),y(P)) in o(√n) F_p-ops, with f(E,kP)/f(E,P) = χ(k) for a non-trivial character χ of (Z/n)^×. Concretely, the cheapest candidate is Π_QR(P) := ∏_{j∈QR(n)} x(jP) and Π_NR(P) := ∏_{j∈NR(n)} x(jP): then Π_QR(kP) = Π_QR(P) if (k/n)=1 and = Π_NR(P) otherwise, so these products expose the Legendre bit of k. Their naive cost is Θ(n) group ops; no o(√n) method is known (the sequence x(jP) obeys the non-linear elliptic-divisibility recursion, so Bostan–Gaudry–Schost √-products do not apply). Even granting an oracle for the Legendre bit of k + a (a chosen), the best published Legendre-PRF key-recovery techniques are not polynomial-time without many cheap queries [pcc:unverified], so the bridge is necessary but not obviously sufficient. The paper supplies nothing toward it: its outputs are integrals over moduli.

**4. Hypothesis / null.** No-go claim (standard): the paper's invariants are independent of the base point of moduli, hence of (P,Q). Competing hope: an efficiently evaluable level-n modular unit with multiplicative-in-k ratio [pcc:unverified, no evidence].

**5. Charged cost of the forced route.** Setup: none. Online: Θ(n) group ops for the QR/NR products per instance (vs rho 0.886√n); memory O(1); gives one bit; full recovery needs further Θ(n)-cost oracle calls or Legendre-PRF recovery. Dominated by rho at every n.

**6. Smallest confirming check.** Rust: p ≈ 2³¹ (public Mersenne prime 2³¹−1 or a seeded 32-bit prime), random prime-order curves, n ≤ 2²⁰ for the toy; compute Π_QR, Π_NR by brute force and confirm the Legendre-bit identity on 100 random (P,k); then attempt a timing fit of any "fast" product idea versus Θ(n). Controls: random (non-multiple) point sets. Support gate: identity holds 100/100. Kill: nothing to kill — the experiment only bounds the bridge's cost. Cap: 1 CPU-hour. Certificate: seed + list of (p, curve, P, k, Π_QR, Π_NR, (k/n)).

**7. Lean 4 obligations.** (a) For r invertible in the field, the map Pic⁰(E)[r] → {L : L^{⊗r} ≅ O_E} is a bijection (needs Picard-group infrastructure; Mathlib lacks it — hardest missing lemma). (b) Elementary: the identity Π_QR(kP) = Π_{kQR}(P) and kQR = QR or NR according to (k/n) — formalizable now via `ZMod` and quadratic residues.

**8. Dedup.** Distinct from PKM/Xedni/Coppersmith/higher-genus/digit/PDP; isogeny-adjacent (modular-curve viewpoint) but no isogeny step is used. Label: *modular-curve/diamond-operator reframing — no-go*.

---

## 47. 2602.13039 — A sparse overview on sparse resultants

**Status: NO-GO (rigorous closure of the resultant branch of the PKM/digit lead).** Executable, but provably no better than grid enumeration and dominated by rho.

**2. Ingredient and boundary.** Canny–Emiris rational determinantal formula Res = det M / det M′ (Newton matrices from a mixed subdivision), the Koszul-complex determinant of n+1 nef divisors on a toric variety, and Newton polytopes of sparse resultants. All of this is valid over any field (resultants are defined over Z), so it is *available* over F_p; the boundary is cost, not characteristic.

**3. Construction (the forced mechanism, then why it dies).** Digit factor base 𝔽_B = {P : 0 ≤ x(P) < B = 2^ℓ}, m-fold decompositions R = ±P₁ ± … ± P_m, R = Q + aP (Q enters only via x(R)). PDP: find x₁,…,x_m ∈ [0,B) with S_{m+1}(x₁,…,x_m, x_R) = 0 (Semaev polynomial; deg_{x_i} S_{m+1} = 2^{m−1}). Write x_i = Σ_{j<ℓ} b_{ij}2^j; the system Σ = {b_{ij}² − b_{ij}}_{(i,j)} ∪ {g} with g := S_{m+1}(Σ b_{1j}2^j, …, x_R) is N+1 polynomials in N = mℓ unknowns: exactly the sparse-resultant setting surveyed. Pseudocode: (i) build the Canny–Emiris Newton matrix M(x_R) for Σ (supports: segments [0,2]e_{ij} and supp g ⊆ {0,1}^N; ambient toric variety (P¹)^N); (ii) Res(x_R) := det M / det M′; (iii) decide "R decomposes" iff Res(x_R) = 0; (iv) recover the decomposition by root extraction on the grid; (v) linear algebra over Z/n on the relation matrix; (vi) verify kP = Q.

Why it dies (theorem-level): the ideal ⟨b_{ij}² − b_{ij}⟩ is radical with zero set {0,1}^N (2^N points = mixed volume of the N segments), and by the Poisson/Stickelberger product formula the eliminant of t in ⟨b²−b, g−t⟩ is ∏_{b∈{0,1}^N}(t − g(b)); hence
Res(x_R) = c · ∏_{(x₁,…,x_m)∈[0,B)^m} S_{m+1}(x₁,…,x_m,x_R),
of degree 2^{m−1}B^m in x_R. With the balanced choice B^m ≈ n (decomposition probability ≈ 1/m!), deg_{x_R} Res ≈ 2^{m−1}n. Any determinantal evaluation has size ≥ #lattice points of the Minkowski sum ≥ 3^N, and any method that outputs Res as a polynomial costs ≥ 2^{m−1}n. Nested √-product tricks (Bostan–Gaudry–Schost) apply only to the innermost single-variable product, giving B^{m−1}√B ≥ brute force B^{m−1}. Even multipoint evaluation of a precomputed Res at the M ≈ m!B targets costs Õ(2^{m−1}n + M) total, and Res = 0 only certifies existence, not the decomposition.

**Missing bridge.** An *algebraic* factor base over F_p (zero set of low-degree equations) of size ≈ n^{1/m} whose membership constraint keeps the system zero-dimensional with Bézout number ≪ n^{(m−1)/m}; "x small" is not algebraic. This is the open prime-field PDP problem itself.

**4. Hypothesis / null.** H_closure (rigorous for the surveyed determinantal/eliminant methods): cost ≥ 2^{m−1}B^m per decomposition test. The hoped alternative (sublinear structured evaluation of the grid product) is stated as [pcc:unverified-false]; it is a theorem only for eliminant-outputting methods.

**5. Charged cost.** Setup: S_{m+1} computation (known: feasible to m+1 ≤ 7). Online per target: ≥ 2^{m−1}n F_p-ops (eliminant) vs brute-force PDP n^{(m−1)/m} vs rho 0.886√n group ops. Memory: Newton matrix ≥ (3^N)² entries — infeasible beyond toys. Failed trials: fraction ≈ 1 − 1/m! of targets fail, each at full cost. Relation collection total ≥ m!·n^{1/m}·2^{m−1}n ≫ √n. Verification: 1.5 log n group ops. Baseline comparison: PKM's Gröbner route was already non-competitive; this closes the resultant alternative.

**6. Smallest discriminating experiment.** Rust (`u64` modular arithmetic, seeded): p = 2³¹−1 or a 40-bit prime, random prime-order E; m = 3, ℓ ∈ {2,3,4} (B = 4,8,16). Compute Res(x_R) by (a) the product formula and (b) the multiplication-matrix characteristic polynomial of g on F_p[b]/⟨b²−b⟩ (size 2^N); confirm equality (Schwartz–Zippel at 50 random x_R). Planted control: R = P₁+P₂+P₃ with x_i < B ⇒ Res(x_R) = 0; random control: R uniform ⇒ Res ≠ 0 with probability ≈ 1 − B³/(6p). Support gate: 50/50 identities, planted zeros 50/50, random zero-rate within 3σ of B³/(6p). Kill: any sub-2^N evaluation route — none expected. Cap: 1 CPU-hour, 2 GB. Certificate: seed, (p, E, B), hash of Res coefficients, replayable.

**7. Lean 4 obligations.** Main: `charpoly (mulLeft g) = ∏_{b ∈ {0,1}^N} (X − C (g b))` for the finite-dimensional algebra F_p[b]/⟨b_i²−b_i⟩ ≅ F_p^{2^N} (Chinese remainder + `Matrix.charpoly` diagonal case; feasible with Mathlib). Hardest missing lemma: the sparse resultant itself and the Canny–Emiris extraneous-factor statement are absent from Mathlib; the closure proof deliberately avoids them.

**8. Dedup.** Advances the existing **PKM + digit + PDP** leads by a closure lemma on the resultant/eliminant branch (PKM only treated Gröbner bases). Label: *PKM-closure (resultant branch)*.

---

## 48. 2602.19563 — Multigraded Hurwitz forms

**Status: NO-GO** (elimination degrees do not bound straight-line cost; the only ECDLP content is a degree lower bound in the dense-certificate model, essentially prior art).

**2. Ingredient and boundary.** Multigraded Hurwitz form: for X ⊂ P^{n₁}×…×P^{n_k}, the hypersurface in a product of Grassmannians of products of linear subspaces of complementary dimension meeting X non-transversally; explicit degree formula for complete intersections; parallels Osserman–Trager multigraded Chow forms. Boundary: characteristic 0 (non-transversality/duality can fail reflexivity in char p; the paper's applications are complex). Chow-type multidegrees are available over F_p.

**3. Missing bridge (and what the paper does allow).** (a) Relation-finder reading: for E ⊂ P^m embedded by |(m+1)O|, hyperplane sections are divisors P₁+…+P_{m+1} with Σ P_i = O — index-calculus relations; the Hurwitz form (dual hypersurface of E, degree 2(m+1) by Riemann–Hurwitz) parametrises relations with a repeated point. This is the determinantal form det[f_j(P_i)] = 0 of Semaev's condition — known, and it leaves the PDP untouched. (b) Lower-bound reading (rigorous, elementary intersection theory, not using Hurwitz non-transversality): let Γ_k = {(P,kP)} ⊂ E×E ⊂ P²×P², a curve with Γ_k·f₁ = 1, Γ_k·f₂ = k² (f₁ = {pt}×E, f₂ = E×{pt}). If F has bidegree (d₁,d₂), vanishes on all (P,kP) for 1 ≤ k ≤ L, and F|_{E×E} ≠ 0, then F|_{E×E} ∼ 3d₁f₁ + 3d₂f₂ contains V_L = ∪_{k≤L}Γ_k, and intersecting the effective difference with the ample f₁+f₂ gives [pcc:unverified]
3(d₁+d₂) ≥ Σ_{k≤L}(1 + k²) ≈ L³/3.
Bridge that would be needed: a theorem transporting eliminant degree to arithmetic-circuit complexity. It is false in general: the division polynomial ψ_k has degree (k²−1)/2 yet ψ_k(P) is evaluated in O(log k) operations, and the kangaroo solves the interval problem in 2√L group ops. No restricted model in which the ECDLP eliminant lacks small circuits is known.

**4. Hypothesis / null.** No-go claim (rigorous): degree-type invariants of (multigraded) Hurwitz/Chow forms of the DLP correspondence are not cost proxies. The lower bound in (b) is itself a true statement [new only as a bivariate variant; Lange–Winterhof's interpolation bounds are the prior art, exact statements pcc:unverified].

**5. Charged cost of the forced route.** Evaluating a dense bivariate certificate of the "k ≤ L" relation: Θ(L³) F_p-ops vs kangaroo 2√L; full ECDLP via certificates of size L = n: Θ(n³) vs rho 0.886√n. Memory Θ(L³) coefficients. Setup (computing the certificate) ≥ its size.

**6. Smallest confirming check.** Rust: for toy p (32-bit) and k ≤ 200, verify deg ψ_k = (k²−1)/2 and that ψ_k(P) via the standard doubling recursion costs ≤ 40 log₂k multiplications (instrumented counter); literature check: Lange–Winterhof interpolation lower bounds for ECDL. Controls: random polynomials of equal degree evaluated by Horner (Θ(k²)) to exhibit the degree/circuit gap. Gate: counters within 10% of the model. Kill: n/a. Cap: minutes. Certificate: operation-count log + seed.

**7. Lean 4 obligations.** (i) `natDegree (ψ k) = (k²−1)/2` for the recursively defined division polynomials (feasible: polynomial degree arithmetic in Mathlib). (ii) The intersection-theoretic inequality on E×E — hardest missing lemma: Mathlib has no intersection theory on abelian surfaces; even the Bézout route on P²×P² is absent. (iii) A cost-monad statement "ψ_k(P) computable in O(log k)" — definable, provable by induction on the binary expansion.

**8. Dedup.** Distinct from the atlas leads; belongs to the algebraic-model lower-bound line (Shoup; Lange–Winterhof); PDP-adjacent via the determinantal summation condition. Label: *interpolation-degree bound — no computational content*.

---

## 49. 2606.11460 — Answer to a decomposition question on tori raised by Colliot-Thélène and Sansuc

**Status: NO-GO** (torus "valuation logarithms" land in torsion-free lattices; any F_p-torus containing an element of order n has dimension ≥ φ(ord_n(p))).

**2. Ingredient and boundary.** A torus T/Q and a prime p with T(Z_p)T(Q) ≠ T(Q_p), T(Z_p) the maximal compact subgroup — a negative answer to the 1987 decomposition question, via flasque-resolution/H¹ considerations. Boundary: global–local arithmetic of tori over number fields; no finite-field computational content.

**3. Missing bridge.** A lifting strategy (Xedni-type) would map E(F_p) to T(Q_p)/K for some compact open K and use T(Q)-points to create relations. Two obstructions, both rigorous: (i) with K = T(Z_p) maximal compact, T(Q_p)/K = {t : |χ(t)|_p = 1 ∀χ ∈ X*(T)_{Q_p}}-quotient embeds in Hom(X*(T)_{Q_p}, Z) ≅ Z^r (standard), torsion-free, so every homomorphism Z/n → T(Q_p)/K is zero; (ii) with smaller K the finite part is a quotient of a residue torus T̄(F_p), and #T̄(F_p) = ∏_e Φ_e(p)^{a_e} with dim T̄ = Σ_e a_e φ(e) (characteristic polynomial of Frobenius on X*(T̄) is a product of cyclotomics). If a prime n ∤ e divides Φ_e(p) then ord_n(p) = e, so n | #T̄(F_p) forces dim T̄ ≥ φ(ord_n(p)). For random prime-order curves ord_n(p) is of size ≈ n with overwhelming probability (Balasubramanian–Koblitz), so the torus must have dimension ≈ n/log log n. The required bridge would thus be small embedding degree — a restriction on the instance, not an algorithm. The paper's content (failure of T(Q)-density modulo T(Z_p)) is, if anything, an additional obstruction to the lifting branch.

**4. Hypothesis / null.** No-go claim (rigorous as stated). Alternative hope: a non-homomorphic encoding of E(F_p) into torus data with cheap group law — none known [pcc:unverified-false].

**5. Charged cost of the forced route.** Representing elements of a torus of dimension d ≥ φ(ord_n(p)) ≈ n/log log n costs Ω(d) F_p-elements per element and Ω(d) per group op, i.e. ≥ Ω(n/log log n) ≫ rho's 0.886√n before any DLP work (which would be an index calculus in F_{p^{ord}} with ord ≈ n — hopeless).

**6. Smallest confirming check.** Rust: 1000 seeded random 32-bit prime-order curves; compute ord_n(p) and φ(ord_n(p)); tabulate the fraction with ord_n(p) < n^{1/2} (expected ≈ 0, except planted supersingular/low-embedding-degree controls which must be flagged). Gate: planted controls detected 100%, random fraction ≤ 1%. Cap: minutes. Certificate: seed + table. Literature check: Ono/Platonov–Rapinchuk description of the maximal compact subgroup of T(Q_p).

**7. Lean 4 obligations.** (i) `orderOf (p : ZMod n) = e` from `n ∣ Φ_e(p)` and `¬ n ∣ e` (Mathlib has cyclotomic polynomials and primitive-root API; feasible). (ii) `Hom(ZMod n, Λ) = 0` for torsion-free Λ (trivial). (iii) #T̄(F_p) = det(p − σ | X*) — hardest missing lemma: no torus point-count machinery in Mathlib.

**8. Dedup.** Xedni-adjacent (lifting obstruction analogue), and the dimension bound also closes torus-embedding (XTR/CEILIDH-style) branches. Label: *torus-lifting closure — distinct, no-go*.

---

## 50. 2610.41174 — An atomic approach to Shokurov's conic-bundle conjecture

**Status: NO-GO** (birational invariants are constant on families; the only arithmetic reading is a transfer to a Prym/Jacobian over the same F_p, which can only increase cost).

**2. Ingredient and boundary.** Weak Hodge atoms ⇒ a standard conic bundle X → S over a smooth projective rational surface is irrational if |2K_S + Δ| ≠ ∅ (Shokurov's conjecture); classification of rational nodal quartic double solids; cubic threefolds; a stably-rational X with X×P¹ irrational. Boundary: complex Hodge theory; atoms are birational/deformation invariants; no finite-field version exists.

**3. Missing bridge.** The intermediate Jacobian of a conic bundle over P² is the Prym of the discriminant double cover Δ̃ → Δ; an elliptic Prym needs a genus-2 discriminant (e.g. a one-nodal quartic). Lines in the degenerate fibres are parametrised by Δ̃, and the Abel–Prym map sends a line ℓ_t to [ℓ_t − ιℓ_t]; relations among such classes come from surfaces in X containing several fibre-lines. This is index calculus on a Prym ⊂ J(Δ̃) with g(Δ̃) = 3 over F_p, i.e. Diem/Gaudry-type cost Õ(p^{2−2/g}) ≥ Õ(p) for a group of size ≈ p^{g}, versus rho on E at 0.886√p. The bridge that would be needed is a cheap relation generator among points of E itself — which is the original problem — or a finite-field-computable, point-sensitive analogue of Hodge atoms (impossible by their birational invariance: they are constant on the family of pairs (X, cycle)).

**4. Hypothesis / null.** No-go claim: for g ≥ 2, p^{2−2/g} ≥ p^{1/2} (trivial arithmetic), so any transfer of a prime-field ECDLP to a Prym/Jacobian over the same field is dominated by rho. Alternative hope: a Prym with extra structure (e.g. decomposable cycles) — none supplied.

**5. Charged cost of the forced route.** Setup: construct X, Δ̃ with Prym ≅ E (needs the (2,2)-gluing/Richelot machinery; polynomial but non-trivial). Online: Õ(p) relation collection on J(Δ̃) + linear algebra on a factor base of size ≈ p^{1/2}·polylog; memory ≈ p^{1/2}·polylog; descent of the target class back to E: O(1) Abel–Prym evaluations. Versus rho 0.886√p with O(1) memory.

**6. Smallest confirming check.** Literature-only: Beauville's Prym/conic-bundle theory; Diem (2006, genus-3 non-hyperelliptic Õ(p)); Gaudry–Thomé–Thériault–Diem (Õ(p^{2−2/g})). No experiment adds information.

**7. Lean 4 obligations.** `∀ g ≥ 2, (2 − 2/g : ℚ) ≥ 1/2` (seconds). The geometric statements (Prym ≅ intermediate Jacobian) are far outside Mathlib — hardest missing lemma.

**8. Dedup.** Existing **higher-genus** lead (cover/transfer); no new content. Label: *higher-genus transfer — no-go*.

---

## 51. 2611.16034 — Comparing grade restriction windows to Cox windows

**Status: NO-GO** (window categories transport sheaves on toric GIT quotients; the only path to E is the Orlov/matrix-factorisation description of points, which is non-linear, and faithful linear representations of Z/n over F_{p^j} have dimension ord_n(p^j)).

**2. Ingredient and boundary.** New class of toric varieties with HKKN stratifications compatible with the GKZ/secondary fan (including smooth projective toric varieties of Picard rank 1, 2); grade-restriction windows (Halpern-Leistner; Ballard–Favero–Katzarkov) agree with intrinsic Cox windows there; a DM-stack counterexample; reordering/subset effects. Boundary: derived categories of coherent sheaves and GIT, characteristic 0 in the cited frameworks; no computational content over F_p.

**3. Missing bridge.** E ⊂ P² sits in a toric ambient with Cox window {O, O(1), O(2)}; Orlov's equivalence D^b(E) ≃ graded matrix factorisations of the cubic f; degree-0 line bundles O(P−O) ↔ rank-one MCM modules ↔ linear determinantal representations M_P (3×3 matrices of linear forms with det M_P = f; Beauville 2000). Group law: M_{P⊕Q} from the reflexive tensor product of cokernels — O(1) F_p linear algebra per step, no cheaper than the chord-tangent law; M_{kP} needs the usual double-and-add. The window formalism never changes this. Any attempt to replace the non-linear equivalence-class action by a genuine linear representation ρ: Z/n → GL_d(F_q), q = p^j, meets the rigorous bound d ≥ ord_n(q) (non-trivial irreducible F_q-representations of Z/n have dimension ord_n(q)), and ord_n(p) ≈ n generically. Bridge needed: a representation with a non-linear "k-th power" admitting a lattice/linear-algebra shortcut — none exists in the window literature.

**4. Hypothesis / null.** No-go claim (rigorous): no F_{p^{O(1)}}-linear faithful representation of E(F_p) of dimension < ord_n(p^{O(1)}). Hope: structured non-linear representation — [pcc:unverified-false].

**5. Charged cost of the forced route.** Dimension d ≥ ord_n(p) ≈ n; one group op ≥ d² F_p-ops; any eigen/Jordan-based log ≥ d^ω ≫ rho's 0.886√n.

**6. Smallest confirming check.** Rust: for seeded 24-bit curves, implement the determinantal representation composition for small cases only if cheap; otherwise reuse the ord_n(p) table of card 49 (same code). Literature check: Beauville "Determinantal hypersurfaces" (2000), Orlov (2009). Gate/kill/cap as in card 49.

**7. Lean 4 obligations.** `F_q[ZMod n] ≅ F_q[X]/(X^n − 1)` and the factorisation of X^n − 1 over F_q into irreducibles of degree ord_n(q) (Mathlib has finite-field cyclotomic splitting results; feasible). Hardest missing lemma: the Orlov equivalence (not formalizable soon; not needed for the closure).

**8. Dedup.** Distinct from atlas leads; shares the representation-dimension closure lemma with card 52. Label: *linear-representation closure — no-go*.

---

## 52. 2611.24717 — On automorphisms of symplectic varieties acting trivially on the second cohomology group

**Status: NO-GO** (the H²-trivial action is useless by the theorem itself; the higher-cohomology action of translations by torsion points reduces to Weil-pairing eigenvalues, i.e. the MOV/Frey–Rück transfer).

**2. Ingredient and boundary.** Aut₀(X) := automorphisms acting trivially on H²(X,Z)/torsion of a primitive symplectic variety is a locally-trivial deformation invariant, with examples. Boundary: complex (Hodge structures, Torelli-type arguments). Model example (prior art, Boissière–Nieper-Wißkirchen–Sarti): for generalised Kummer varieties K_m(A), dim ≥ 4, Aut₀ ⊇ A[m+1] acting by translation.

**3. Missing bridge.** Take A = E×E′ and m+1 = n so that ⟨P⟩ ⊂ A[n] ⊂ Aut₀(K_{n−1}(A)) — formally only, since dim K = 2(n−1). The translation by Q = kP acts on ℓ-adic cohomology H*(K, Q̄_ℓ) by an automorphism of order n, hence with eigenvalues in μ_n; on each eigenline where P acts by ζ, Q acts by ζ^k (ρ(kP) = ρ(P)^k for any representation of ⟨P⟩). Extracting k is therefore a DLP in μ_n ⊂ F_{p^e}^×, e = ord_n(p) — the Weil-pairing/MOV reduction (the eigencharacters are Weil-pairing values with A^∨[n], via the isotrivial fibration A^{[n]} → A; exact identification [pcc:unverified], not needed for the obstruction). Bridge required: embedding degree e small enough for finite-field index calculus (e ≤ polylog p), which is a restriction on the instance satisfied with negligible probability by random curves (Balasubramanian–Koblitz). The paper adds only that the degree-2 part of this representation is trivial.

**4. Hypothesis / null.** No-go claim (rigorous): any cohomological realisation of translation-by-Q yields k only through an element of μ_n ⊂ F_{p^e}^×. Hope: an F_p-rational realisation with e = 1 — equivalent to n | p−1, i.e. special curves.

**5. Charged cost of the forced route.** Miller's algorithm: O(log n) operations in F_{p^e}, e ≈ n ⇒ Ω(n) F_p-ops just to compute one pairing, vs rho 0.886√n; then a DLP in F_{p^e}^× with e ≈ n is astronomically harder.

**6. Smallest confirming check.** Rust: embedding-degree histogram on 1000 seeded 32-bit prime-order curves plus planted supersingular controls (e = 2) that must be detected; gate: random fraction with e ≤ 20 below 1%. Literature: Balasubramanian–Koblitz (1998). Cap: minutes.

**7. Lean 4 obligations.** (i) For any group hom ρ: ZMod n → GL_d(F), eigenvalues of ρ(Q) are n-th roots of unity and equal ζ^k on P-eigenlines (feasible). (ii) μ_n ⊂ F_{p^e}^× iff ord_n(p) | e (Mathlib). Hardest missing lemma: existence/bilinearity of the Weil pairing (absent from Mathlib).

**8. Dedup.** Distinct from atlas leads (pairing/MOV is not listed); shares the dimension lemma with card 51. Label: *pairing/MOV restatement — no-go*.

---

## 53. 2611.25863 — Learning Coefficients at Exceptional Singularities of Fully Connected Polynomial Neural Networks

**Status: NO-GO** (singular learning theory governs posterior asymptotics in sample size over R; the ECDLP has one exact observation, no real-analytic structure, and λ is not a complexity measure).

**2. Ingredient and boundary.** Learning coefficient λ (real log-canonical threshold of the KL divergence) and multiplicity θ for polynomial networks in Gaussian noise; (λ,θ) = (d/2,1) at neurovariety points whose real fibre consists of good parameters (d = parameter dimension − symmetry-group dimension); λ < d/2 at interior non-maximal-rank points; node-vs-cusp statistical interpretation. Boundary: real parameter spaces, i.i.d. samples N → ∞, Watanabe's free-energy asymptotics; nothing over F_p.

**3. Missing bridge.** One would need: (i) an observation model with N ≫ 1 samples of the form (P_i, kP_i + ε_i) where ε_i is "small" in a sense that makes the likelihood real-analytic in a parametrisation of k, and (ii) a theorem converting posterior concentration (λ) into an algorithm costing o(√n). Neither exists: F_p has no notion of small noise compatible with the group law (an "elliptic-curve hidden number problem" exists only with leaked partial information, which is side-channel input, not pure ECDLP), and λ bounds generalisation error, not computation. The paper's own result — that exceptional singularities leave no trace on (λ,θ) — is a statement about Bayesian invariants of a real statistical model.

**4. Hypothesis / null.** No-go claim: the "likelihood" of the deterministic model k ↦ kP given (P,Q) is a point mass; the KL divergence between candidates is 0 or ∞, so the RLCT is undefined/vacuous. Hope: a leakage model — out of scope.

**5. Charged cost.** Not applicable; any "learn k by gradient descent on a real embedding of F_p" collapses to brute force (Θ(n)) since the loss has no exploitable landscape — [pcc:unverified] but consistent with published failures of ML on modular DLP.

**6. Smallest confirming check.** Literature-only: Watanabe (2009), requirement of i.i.d. samples and real-analytic K(w). No experiment adds information.

**7. Lean 4 obligations.** Vacuous: "the fibre {k ∈ ZMod n : k•P = Q} is a singleton" (trivial, cyclic group of prime order). Not worth formalizing; the hardest missing lemma (RLCT theory) is irrelevant to ECDLP.

**8. Dedup.** Distinct; no atlas lead involves statistical learning. Label: *SLT — no-go*.

---

## 54. 2612.15244 — The geometry of spectral variance

**Status: NO-GO** (singularity spectra are μ-constant (Varchenko) and Hodge-theoretic; the cone over any plane cubic has the same spectrum, independent of j(E), let alone of a point).

**2. Ingredient and boundary.** Hertling's conjecture M₂ ≤ μW/12 for the spectrum of an isolated hypersurface singularity; the defect Δ; Yomdin perturbations expressed via transverse spectra and Bernoulli sums; cyclic-action stabilisers on Milnor fibres; sharp positive lower bound when the projectivised tangent cone D is a reduced singular curve of degree d ≥ 3 with semi-weighted-homogeneous singularities and (P²,(3/d)D) log canonical; a degree-7 example with Δ = −1/728; M₂ via logarithmic Chern numbers on a resolution. Boundary: complex singularity theory / mixed Hodge structures on vanishing cohomology.

**3. Missing bridge.** The only elliptic object nearby is the simple-elliptic cone f = x³+y³+z³+λxyz with D = E; its spectrum is {0, 1/3,1/3,1/3, 2/3,2/3,2/3, 1} (μ = 8, from the Milnor algebra of weights (1/3,1/3,1/3)), constant in λ by μ-constancy. Bernoulli/Dedekind-type sums s(a,c) appearing in the defect are functions of a residue class a mod c, computable in O(log c) *from a* by reciprocity; nothing supplies s(k,n) from (P,kP). A bridge would be a singularity whose spectrum depends non-trivially on k mod n and is computable from (x(Q),y(Q)) in o(√n); discreteness and μ-constancy exclude continuous dependence, and over F_p the spectrum is not defined at all.

**4. Hypothesis / null.** No-go claim (standard theorems): spectrum constant in μ-constant families; no F_p-definition. No competing hope with evidence.

**5. Charged cost.** Not applicable.

**6. Smallest confirming check.** Literature-only: Varchenko (1982) μ-constant theorem; Steenbrink's spectrum of weighted-homogeneous singularities. Optional 5-minute Rust/Lean sanity computation of the spectrum of x³+y³+z³ from the Hilbert series (1+t)³ of its Milnor algebra.

**7. Lean 4 obligations.** Hilbert series of F[x,y,z]/(x²,y²,z²) equals (1+t)³ (feasible). Hardest missing lemma: the definition of the spectrum via mixed Hodge structures — out of reach and unnecessary.

**8. Dedup.** Distinct; no atlas lead. Label: *singularity spectrum — no-go*.

---

## Coverage table

| # | arXiv ID | Title (short) | Status | Dedup label |
|---|---|---|---|---|
| 46 | 2601.04114 | Genus-one open r-spin theory / Gelfand–Dikii | NO-GO | modular-curve/diamond reframing (distinct) |
| 47 | 2602.13039 | Sparse resultants survey | NO-GO (closure) | PKM + digit + PDP (resultant branch closed) |
| 48 | 2602.19563 | Multigraded Hurwitz forms | NO-GO | interpolation-degree bound (distinct) |
| 49 | 2606.11460 | Tori decomposition (Colliot-Thélène–Sansuc) | NO-GO | Xedni-adjacent torus-lifting closure |
| 50 | 2610.41174 | Shokurov conic-bundle conjecture | NO-GO | higher-genus transfer |
| 51 | 2611.16034 | Grade restriction vs Cox windows | NO-GO | linear-representation closure (distinct) |
| 52 | 2611.24717 | Aut trivial on H² of symplectic varieties | NO-GO | pairing/MOV restatement (distinct) |
| 53 | 2611.25863 | Learning coefficients, polynomial NNs | NO-GO | SLT (distinct) |
| 54 | 2612.15244 | Geometry of spectral variance | NO-GO | singularity spectrum (distinct) |

Each of the nine assigned IDs appears exactly once; no entry was merged, replaced, or reordered.

## Ranking by expected information gained per unit cost

1. **47** — Poisson/Stickelberger closure of the resultant branch of PKM: a short Lean proof plus a 1-CPU-hour Rust replay permanently retires an executable-looking branch. Highest value per cost.
2. **51** — Representation-dimension lemma (dim ≥ ord_n(q)); a cheap Lean lemma that simultaneously closes all "small linear representation" ideas (also serves 52).
3. **49** — Cyclotomic/order lemma and torus-dimension bound; cheap Lean plus a minutes-long embedding-degree table; closes torus-embedding/lifting branches.
4. **52** — Same table as 49 plus the eigenvalue argument; information mostly already captured by 51 and 49 (MOV is well known), so lower marginal gain.
5. **48** — Degree-vs-circuit separation (ψ_k degree lemma + instrumented evaluation); modest Lean value, confirms that Chow/Hurwitz degrees are not cost proxies.
6. **46** — The QR/NR product-of-multiples bridge is the only genuinely new question raised in this batch (cost of Π_QR(P)); the toy experiment is cheap but the expected outcome (Θ(n)) is near-certain, so information gain is small.
7. **50** — Literature check only; trivial inequality.
8. **54** — Literature check only.
9. **53** — No check adds information.

## Primary sources checked (from prior knowledge; not browsed)

- Semaev, "Summation polynomials and the discrete logarithm problem on elliptic curves" (2004); Semaev 2015 eprint (claim treated as unestablished).
- Petit–Kosters–Messeng, "Algebraic approaches for the ECDLP over prime fields" (PKC 2016); Huang–Kosters–Yeo, "Last fall degree, HFE, and Weil descent attacks on ECDLP" (2015).
- Canny–Emiris, "A subdivision-based algorithm for the sparse resultant" (JACM 2000); Gelfand–Kapranov–Zelevinsky, *Discriminants, Resultants and Multidimensional Determinants*; Osserman–Trager, multigraded Chow forms; Sturmfels, "The Hurwitz form of a projective variety".
- Bostan–Gaudry–Schost, "Linear recurrences with polynomial coefficients and application to integer factorization and Cartier–Manin operator" (2007); Strassen (1977).
- Lange–Winterhof, polynomial interpolation of the elliptic-curve discrete logarithm (2002/2005); Shoup, generic-group lower bounds (1997).
- Beauville, "Determinantal hypersurfaces" (2000); Orlov, derived categories of graded singularities (2009); Halpern-Leistner (2015); Ballard–Favero–Katzarkov (2019).
- Boissière–Nieper-Wißkirchen–Sarti, automorphisms of generalised Kummer varieties trivial on H²; Oguiso on cohomologically trivial automorphisms; Balasubramanian–Koblitz (1998) on embedding degrees; Menezes–Okamoto–Vanstone; Frey–Rück.
- Colliot-Thélène–Sansuc (1987); Platonov–Rapinchuk, *Algebraic Groups and Number Theory* (maximal compact subgroups of tori); Ono on Tamagawa numbers of tori.
- Beauville on Pryms and conic bundles; Diem (2006) and Gaudry–Thomé–Thériault–Diem (2007) index calculus in small genus.
- Watanabe, *Algebraic Geometry and Statistical Learning Theory* (2009).
- Varchenko (1982) μ-constant/spectrum; Steenbrink spectrum; Hertling's variance conjecture; Buryak–Clader–Tessler and Pandharipande–Solomon–Tessler on open intersection theory; Jarvis/Chiodo on r-spin moduli.
- Beullens–Beyne–Udovenko–Vitto, Legendre PRF cryptanalysis (2020) [exact bounds pcc:unverified].
