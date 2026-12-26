# AG6 independent source review

## Verdict

Coverage is complete: entries **46–54** occur in the supplied order, with the exact IDs and titles in `source_packs/ARXIV_AG_20261217.md`, and each has one assessment card. The report contains substantially more explicit mathematics than a metaphor-only survey, especially in cards 46–49. It also makes several unsupported closure claims and two material computational errors: the graph-of-multiplication intersection calculation in card 48 and the mixed Prym/Jacobian dimensions and costs in card 50.

**Disposition:** no attack mechanism survives. Retain, in structure-first order, (1) the Boolean-eliminant product formula in card 47 as a narrowly scoped proof object, (2) the cyclotomic torus-dimension observation in card 49, and (3) the elementary representation-dimension lemma in card 51. The QR/NR products in card 46 are correct under stated nonvanishing conventions but already dominated and duplicate AG5 card 42’s modular reframing. Reject the claim that the sparse-resultant branch, all torus routes, or all same-field Prym constructions have been closed.

This is a source and mathematics review only. No experiments were run and no PCC claims are made.

## Sources and boundaries checked

- `prompts/AG_COMMON.md`: exact coverage, arbitrary-target coordinates, charged end-to-end costs, controls, kill criteria, and dedup requirements.
- `source_packs/ARXIV_AG_20261217.md`, entries 46–54. Most detailed ECDLP constructions are reviewer/agent-derived forced routes, not paper results.
- `source_packs/RANDOM_MATH_PRIOR_ART_20261218.md`: PKM/digit and higher-genus leads are not closed by naive solver costs; explicit functorial transport is required; December 2026 algorithms must be acknowledged with their conditional status.
- `source_packs/LEAD_ATLAS_20261218.md`: card 47 belongs to `LEAD-ICP-digit-presentation-solving-degree` and the PKM/PDP family; card 50 belongs to `LEAD-TRF-same-field-genus-g-embedding`; cards 49/51/52 share obstruction lemmas rather than three independent leads.

## Shared issues

1. **Outdated baseline.** “No index calculus beats rho” contradicts the supplied prior-art pack as a literature statement. The December 2026 claims are recent, conditional, incompletely reviewed, and often impractical; they are not validated speedups, but they must not be omitted. Same-target rho remains the mandatory practical comparison. [pcc:unverified]
2. **Closure is often proved only for one presentation.** A dense eliminant, a chosen matrix representation, or a uniform decomposition model does not bound every zero test, straight-line program, structured solver, or relation finder.
3. **No arbitrary-target attack is actually implemented.** The forced routes describe how \(Q+aP\) could enter, but no route meets the full charged-cost and support gates. A no-go card need not run an experiment; it must not convert an unrun cost intuition into a theorem.
4. **Several barriers are shared duplicates.** Cards 49, 51, and 52 all reduce to cyclotomic order/representation or embedding-degree facts. They should be consolidated rather than counted as independent information gains.

## Card-by-card findings

### 46 — 2601.04114 — Genus-one open r-spin theory and the Gelfand-Dikii wave function

**Decision: NO-GO for the paper; duplicate modular reframing, with a correct but dominated character-product identity.** The abstract supports independence of intersection numbers from auxiliary choices, not an algorithm on marked elliptic curves. The natural forgetful map from \(Y_1(n)\) forgets the marked point to the unmarked modular curve \(Y(1)\), **not \(Y_0(n)\)** as stated. Diamond-operator language must be corrected accordingly.

For odd prime \(n\), if all used \(x(jP)\) are defined and nonzero, permutation of quadratic residues does justify
\[
\Pi_{QR}(kP)=\Pi_{QR}(P)\quad((k/n)=1),\qquad
\Pi_{QR}(kP)=\Pi_{NR}(P)\quad((k/n)=-1).
\]
This exposes one bit after \(\Theta(n)\) work and does not recover \(k\). Zero/infinite \(x\)-coordinates, inversion, signs, and exceptional targets need explicit handling. No fast evaluation or full-key recovery is supplied. Consolidate with AG5 card 42; do not prioritize a toy run of an already dominated identity.

### 47 — 2602.13039 — A sparse overview on sparse resultants

**Decision: CONDITIONAL proof audit only; highest AG6 priority. The claimed resultant-branch closure is overbroad.** The source abstract covers Canny–Emiris determinantal formulas, Koszul determinants, and Newton polytopes. It does not supply the ECDLP construction or its lower bounds.

The real structure worth retaining is the multiplication-matrix/eliminant identity on the Boolean algebra. Under standard normalization and no extraneous-factor ambiguity, multiplication by \(g\) on
\[
\mathbb F_p[b_{ij}]/\langle b_{ij}^2-b_{ij}\rangle\cong\mathbb F_p^{2^N}
\]
has characteristic/eliminant product \(\prod_{b\in\{0,1\}^N}(t-g(b))\). Substituting the digit expressions yields a product over the bounded grid. This is a useful way to expose the enumeration hidden by one eliminant presentation.

The report does not prove the following: [pcc:unverified]

- that this Boolean eliminant equals the particular Canny–Emiris sparse resultant without extraneous factors and toric boundary zeros;
- that every determinantal evaluation has dimension bounded below by the asserted Minkowski-sum/ \(3^N\) count;
- that every resultant zero test or decomposition-recovery method costs at least the dense polynomial output size;
- that a fast nested product is impossible or that its cost has the stated \(B^{m-1}\sqrt B\) form;
- that a resultant zero certifies an actual bounded ECDLP decomposition rather than a boundary/extraneous solution.

Thus “rigorous closure,” “provably no better,” and the claimed universal per-test lower bound must be withdrawn. The product formula advances only a proof obligation inside the existing digit/PKM/PDP lead, not a new attack and not a universal no-go.

### 48 — 2602.19563 — Multigraded Hurwitz forms

**Decision: NO-GO for computational content, but the advertised lower bound is numerically wrong.** For
\[
\Gamma_k=\{(P,kP):P\in E\}\subset E\times E,\qquad k\neq0,
\]
both projections are nonconstant of degree one after identifying \(\Gamma_k\cong E\). Hence \(\Gamma_k\cdot f_1=\Gamma_k\cdot f_2=1\), not \(1\) and \(k^2\). The claimed sum \(\sum_{k\le L}(1+k^2)\) and resulting \(\Theta(L^3)\) certificate bound are therefore invalid. Under the report’s other intersection assumptions, the displayed argument would instead give a linear-in-\(L\) degree bound, with a correspondingly different dense-coefficient cost.

The qualitative separation between polynomial degree and straight-line complexity is valid and important. Also, the division-polynomial degree formula \((k^2-1)/2\) requires the odd-case convention; even \(k\) has a different degree after the standard factor removal. Redo or delete the intersection calculation before retaining this card. No attack survivor.

### 49 — 2606.11460 — Answer to a decomposition question on tori raised by Colliot-Thélène and Sansuc

**Decision: NO-GO for the paper’s lifting analogy; retain a scoped torus lemma, second AG6 priority.** The abstract concerns a global–local decomposition failure and supplies no ECDLP lift. The torsion-free valuation-quotient observation and the cyclotomic factorization of a finite-field torus point count are legitimate obstructions for the specific homomorphic residue-torus model.

The statement \(n\mid\Phi_e(p)\) with \(n\nmid e\) giving \(\operatorname{ord}_n(p)=e\) needs those hypotheses and \(n\neq p\), which should be stated with the lemma. The dimension bound is \(d\ge\varphi(e)\) for a relevant cyclotomic factor; it does not justify an exact asymptotic \(d\approx n/\log\log n\) for every instance. Representation and arithmetic costs must also distinguish algebraic dimension, splitting-field degree, and any compressed parametrization. This is not a universal prohibition on nonhomomorphic encodings or special small-embedding-degree curves. Consolidate with cards 51/52 and the existing lift/pairing obstruction notes.

### 50 — 2610.41174 — An atomic approach to Shokurov’s conic-bundle conjecture

**Decision: NO-GO for the forced transfer; duplicate, with invalid dimension/cost accounting.** The report mixes different constructions. An elliptic Prym from a genus-two discriminant and its genus-three double cover has Prym dimension one, while the full double-cover Jacobian has dimension three and approximately \(p^3\) points. It is inconsistent to use \(g(\widetilde\Delta)=3\) to assign approximately \(p^g\) points to the target group and simultaneously quote the genus-three \(\widetilde O(p)\) route as the cost on the elliptic Prym. The quoted \(p^{2-2/g}\) family would give \(p^{4/3}\) at \(g=3\), not \(p\), under its own hypotheses.

No explicit arbitrary-target transport is constructed, and decomposition on the full Jacobian cannot be silently restricted to a one-dimensional subgroup with the same success model. The birational/Hodge-atom assertion also does not prove point insensitivity for every algebraic construction. Keep only a duplicate negative note under `LEAD-TRF-same-field-genus-g-embedding`; do not use its numerical costs. [pcc:unverified]

### 51 — 2611.16034 — Comparing grade restriction windows to Cox windows

**Decision: NO-GO for the window analogy; retain the elementary representation lemma, third AG6 priority.** For \(n\) prime and invertible in \(\mathbb F_q\), a nontrivial irreducible representation of \(C_n\) has degree \(\operatorname{ord}_n(q)\), and a faithful representation has at least that dimension. This is a correct scoped lemma and is shared with cards 49 and 52.

The derived-category construction is not enough to establish an attack or a universal closure. A plane-cubic linear determinantal representation is associated to suitable theta/MCM data, not automatically to every arbitrary divisor \(P-O\) with the simple composition law asserted here; that construction needs a source and precise twists. A \(d\)-dimensional representation also does not force \(\Omega(d^2)\) work per group operation: diagonal or sparse representations permit cheaper arithmetic. Retain only the cyclotomic representation fact, not the determinantal composition or \(d^2/d^\omega\) lower bounds.

### 52 — 2611.24717 — On automorphisms of symplectic varieties acting trivially on the second cohomology group

**Decision: NO-GO because no computable finite-field bridge is supplied; the claimed rigorous MOV restatement is not established.** An \(\ell\)-adic cohomology operator has eigenvalues in \(\overline{\mathbb Q}_\ell\), not automatically in \(\mathbb F_{p^e}\). Turning a translation eigencharacter into Miller-pairing values requires an explicit computable identification and a finite-field realization. The report labels the exact identification unverified but nevertheless calls the reduction rigorous and charges Miller’s algorithm as though it evaluated this cohomological representation. That does not follow.

The huge generalized-Kummer dimension reinforces that this is a forced analogy, not an attack. Consolidate the useful root-of-unity observation with card 51; retain no independent MOV result.

### 53 — 2611.25863 — Learning Coefficients at Exceptional Singularities of Fully Connected Polynomial Neural Networks

**Decision: NO-GO at the statistical-model boundary; some rhetoric is too strong.** The abstract is explicitly Gaussian-noise singular learning theory and supplies no finite-field observation model or algorithm. Exact deterministic observations do not by themselves make every Gaussian-noise KL divergence zero or infinite; that conclusion depends on a zero-noise/degenerate model. “Collapses to brute force” is an unsupported universal complexity claim. The defensible no-go is that neither a leakage-free statistical model nor a posterior-to-algorithm conversion is supplied. No survivor.

### 54 — 2612.15244 — The geometry of spectral variance

**Decision: NO-GO at the complex/Hodge boundary.** The abstract concerns spectral moments of isolated hypersurface singularities and supplies no finite-field spectrum or target encoding. The direct weighted-homogeneous Fermat-cubic spectrum calculation is a useful scoped sanity check, but “spectra are \(\mu\)-constant” needs the precise hypotheses of the cited theorem and should not be used as an unrestricted universal statement. The report correctly notes that Dedekind/Bernoulli evaluation from a known residue does not evaluate it from \(Q\). No survivor.

## Independent structure-first priorities and mandatory gates

1. **Card 47: Boolean eliminant/product formula.** Prove the algebra identity and its exact relation (or non-relation) to Canny–Emiris resultants, including extraneous factors and boundary solutions. Do not advertise it as closing all sparse-resultant algorithms. [pcc:unverified]
2. **Card 49: cyclotomic torus-dimension lemma.** Keep a precise theorem for homomorphic finite-field torus models; merge shared representation/embedding-degree deductions.
3. **Card 51: representation-dimension lemma.** Retain as the elementary companion to card 49, below it because it adds less arithmetic content.
4. **Card 46: QR/NR products.** Mathematically explicit but dominated and duplicate; documentation only, not an experimental priority.

Any future revival as an ECDLP mechanism must pass all of the following gates:

- **Arbitrary target:** accept an arbitrary public \(Q=(x_Q,y_Q)\) and form \(Q+aP\) without access to \(k\), a planted relation, or a scalar-dependent selector. Planted data may be used only as labelled correctness controls. [pcc:unverified]
- **Full charged pipeline:** charge setup; every randomized target attempt and failure; resultant/representation/torus construction; decomposition or eigenvalue recovery; relation verification; relation-matrix construction and linear algebra; target descent; memory; and final scalar replay. Compare on the same arbitrary target with rho and the best relevant IC claimant under one operation model.
- **Matched controls:** include random nondecomposable targets, planted decompositions, extraneous/boundary resultant zeros, non-Boolean algebraic controls, and special small-embedding-degree curves clearly separated from generic instances.
- **Card 47 support gate:** certify that zero tests recover actual bounded decompositions and compare against direct grid enumeration on identical inputs, including recovery rather than existence alone.
- **Card 47 kill gate:** kill attack promotion if the complete zero-test-plus-recovery route is no better than grid enumeration, if extraneous zeros dominate, or if its charged relation-collection/target cost cannot beat matched rho. A proof of dense-output size alone is not a kill theorem for other algorithms.
- **Cards 49/51/52 kill gate:** require an explicit coordinate-built map/representation and a cheap logarithm extraction. Kill the generic route if the required splitting/embedding degree or representation arithmetic already exceeds matched rho; retain special low-degree instances as a separate scope.
- **Card 46 kill gate:** require sub-\(\sqrt n\) evaluation of the products and a complete charged multi-bit/key-recovery method; a one-bit \(\Theta(n)\) oracle is already killed as an attack.
- **Frozen limits and replay:** predeclare toy sizes, seeds, resource caps, correctness certificates, and failure handling. These are conditions on later work, not experiments performed in this review.

## Review outcome

The report has useful algebraic ingredients but overstates their reach. The appropriate record is **nine covered IDs, zero attack survivors, three retained elementary proof structures, one dominated character-product identity, and two required numerical corrections (cards 48 and 50)**.
