# AG5 independent source review

## Verdict

Coverage is complete: entries **37–45** occur in the supplied order, with the exact IDs and titles in `source_packs/ARXIV_AG_20261217.md`, and each has one assessment card. The report correctly avoids forcing an attack out of predominantly complex, analytic, or categorical material. It does **not**, however, justify its blanket closure language. Several shared obstructions are false or much narrower than stated, and the prime-field baseline omits the December 2026 literature explicitly flagged in the prior-art pack.

**Disposition:** retain the abstract-level no-go decisions where they mean only “the paper supplies no computable ECDLP bridge”; reject the claimed general impossibility theorems. No attack mechanism survives. The only structure-first items worth retaining are (1) the explicit Büchi-surface geometry in card 39, pending correction of its map/degree assertions, and (2) the narrow divisor-orbit lemma in card 44, separated from the false universal operator barrier. Card 41 retains only a conditional cost model inside the existing same-field higher-genus lead.

This is a source and mathematics review only. No experiments were run and no PCC claims are made.

## Sources and boundaries checked

- `prompts/AG_COMMON.md`: coverage, arbitrary-coordinate target, charged costs, controls, kill criteria, and dedup requirements.
- `source_packs/ARXIV_AG_20261217.md`, entries 37–45. The abstracts support the report’s high-level descriptions, but not most of its detailed paper-specific geometric constructions.
- `source_packs/RANDOM_MATH_PRIOR_ART_20261218.md`: explicit maps are required for functorial transport; same-field higher-genus and PKM/isogeny leads remain distinct; the December 2026 sub-rho/subexponential claims must be acknowledged as recent, conditional, and incompletely reviewed rather than erased by a blanket baseline.
- `source_packs/LEAD_ATLAS_20261218.md`: card 41 belongs to `LEAD-TRF-same-field-genus-g-embedding`; card 43 touches `LEAD-ICP-isogeny-transported-relation-yield`; none of the abstract-level barriers closes those leads.

## Shared mathematical defects

### 1. The baseline is outdated as a literature summary

Both the shared notation and individual comparisons say that no prime-field index calculus beats rho. The supplied prior-art pack expressly says that this is outdated after December 2026. Those new results are not thereby validated or practical, but a review must state their claim status and use the best *relevant* baseline for each comparison. Same-target rho remains the required practical reference. [pcc:unverified]

### 2. O4 is a conditional model, not a prime-field barrier

The formula
\[
g!p^gB^{1-g}+B^2
\]
assumes a fixed summand count, a uniform decomposition probability, enough independent relations, and a particular linear-algebra exponent. Its minimization is a useful heuristic calculation. It does not cover large-prime variants, structured or known-label bases, nonuniform decomposition oracles, transfers, or new coordinate algorithms. Consequently O4 cannot support “every factor-base method” or close the atlas’s same-field higher-genus lead. The separate large-prime exponents cannot be imported without deriving their hypotheses on the same target subgroup.

### 3. O5’s universal operator conclusion is false

The translation action on the usual cohomology theories is a useful observation. The divisor argument also shows that a nonzero effective divisor invariant under translation by a point of prime order \(n\) has support of size at least \(n\). It does **not** follow that every finite-dimensional operator functorially attached to \(Q\) is blind to \(k\) or has dimension at least \(n\). For example, \(\operatorname{diag}(x_Q,y_Q)\) is a two-dimensional coordinate-built operator that varies with \(Q\). This gives no attack, but it is a direct counterexample to the stated universal classification. Cards 37, 40, 44, and 45 must therefore use “no useful construction supplied,” not O5 as a theorem.

### 4. O3 and O7 are repeatedly overextended

A faithful low-dimensional representation of a cyclic group is not automatically a pairing or an MOV/Frey–Rück map. Likewise, “every efficiently computable homomorphism is a pairing” is a literature assertion, not a proved classification. Embedding-degree obstructions apply only after a concrete finite-field representation or pairing has been constructed and charged. [pcc:unverified]

Isogeny random-self-reducibility is not a theorem that isogeny navigation cannot change relation yield or produce an easier auxiliary representation. It also has hypotheses. The prior-art and atlas packs explicitly retain auxiliary-isogeny and transported-relation leads. O7 may reject an uncharged claim of a free win; it is not neutrality for every isogeny mechanism.

## Card-by-card findings

### 37 — 2612.26103 — Hexagonal webs, Schubert torsion and Kazhdan-Lusztig coefficients

**Decision: NO-GO at the abstract/bridge level; rationale needs narrowing.** The source abstract supplies growth and torsion results but no elliptic-curve or finite-field-point construction. The report appropriately declines a web-category analogy. However, a representation of \(\langle P\rangle\) need not factor through a pairing, and the regular-representation example does not classify coordinate-built representations. Retain only the requirement for an explicit, cheap, target-sensitive functor and a charged extraction algorithm. No new lead; pairing/MOV language is a duplicate obstruction family, not a result of this paper.

### 38 — 2612.26932 — Eigenvalues of locally positive semidefinite matrices: Frames, Grassmannians, Graphs, and the GTZ Conjecture

**Decision: NO-GO; dominated analogy.** The real ordered-field and positive-semidefinite boundary is correctly identified, and the abstract gives no ECDLP mechanism. Random dense-matrix nonsingularity estimates do not establish that actual sparse relation matrices require no selection or rank analysis. Likewise, sparse linear algebra is not universally \(\widetilde O(B^2)\) independently of row weight and representation. These caveats do not rescue a lead. No further structure is worth advancing.

### 39 — 2612.26936 — Conic Group Laws Underlying Endomorphisms of the Büchi Surface \(B_4\)

**Decision: CONDITIONAL structural audit only; highest AG5 priority.** This is the batch’s most concrete algebraic object: an explicit intersection of quadrics, conic pencils, and genus-one hyperplane sections. The projective closure and Albanese obstruction can rule out particular torus-transfer constructions, but not every non-algebraic or correspondence-based mechanism.

Several assertions are not proved: [pcc:unverified]

- A bisection being mapped to another bisection does not imply that the restricted map is generically birational.
- Riemann–Hurwitz does not say that the normalization of the image “is \(C_H\) itself” in a way that excludes a degree-\(>1\) isogeny.
- Equal \(j\)-invariants do not certify birationality, and a degree-\(\geq2\) map with different \(j\)-invariants is not by itself a certified group isogeny.
- The exact endomorphisms and their restriction to hyperplane sections are inferred from, not stated in, the supplied abstract.
- O3/O7 do not supply the claimed fallback exclusion of all torus or isogeny constructions.

The proposed 95% sampling gate is not a mathematical certificate and can miss a sparse exceptional locus. Retain the explicit geometry, but require a proof of map degree, base-point behavior, and group compatibility before drawing even a scoped no-go conclusion.

### 40 — 2612.27025 — Integrability and quantization of decorated quiver varieties

**Decision: NO-GO at the source boundary.** The abstract is explicitly holomorphic/real Poisson geometry and supplies no finite-field target encoding. The report’s additional point-count discussion is background, not paper content. O5 and the assertion that no instance-dependent object below dimension \(n\) exists are not valid proofs. The defensible conclusion is simply that no computable bridge is supplied. No survivor.

### 41 — 2010.12511 — Birational geometry of irreducible holomorphic symplectic tenfolds of O’Grady type

**Decision: NO-GO for the forced construction; duplicate and dominated as a lead.** The abstract supports intermediate-Jacobian fibrations, not the report’s full Prym recipe or an embedding of an arbitrary challenge curve. O4 gives only a conditional uniform-decomposition screen and cannot close same-field higher-genus embeddings. Setup is asserted to exceed rho without an implementation or operation count, so that charge is not established. File only as a heuristic negative annex to `LEAD-TRF-same-field-genus-g-embedding`; do not create a new barrier or mark the atlas lead closed.

### 42 — 2310.13185 — The point insertion technique and open \(r\)-spin theories I: moduli and orientation

**Decision: NO-GO for the paper; duplicate of AG6 card 46.** The open/orientation theory has no supplied finite-field algorithm. The algebraic \(r\)-spin restatement is the same modular/diamond-operator reframing as card 46 and should be consolidated. The rational \(n\)-spin group equals \(\langle P\rangle\) only under the full-group/order hypotheses, not merely because \(P\) has order \(n\) with an unspecified cofactor. Full \(n\)-division-field degree does not prove that every modular-function evaluation at a rational marked point costs \(\widetilde O(n^2)\), nor that all such evaluations are DLP-complete. The report’s own cheap \(j(E)\) counterexample shows why “universal or DLP-complete” is too broad. No independent survivor. [pcc:unverified]

### 43 — 2501.13300 — Arithmétique des schémas en groupes de Bruhat-Tits sur un anneau de Dedekind semi-local

**Decision: NO-GO only because no bridge is supplied; the stated cohomological proof is invalid.** Grothendieck–Serre injectivity does not say that torsors carry no refined invariant, and it does not rule out a \(k\)-sensitive construction. More seriously, for a full prime-order finite-field group with \(n\neq p\), the finite-field Kummer group \(E(\mathbb F_p)/nE(\mathbb F_p)\) is zero; the report’s informative \(\kappa(Q)=k\kappa(P)\) encoding is therefore wrong in its primary setting. A division-point extension must be derived from an actual Kummer/pairing construction, not assigned the generic MOV degree by assertion. JMV/O7 also does not prove isogeny neutrality for relation collection. This is a negative abstract-level note, not an advance on the isogeny lead. [pcc:unverified]

### 44 — 2507.23259 — Notes on the cohomology of partial Hessenberg varieties

**Decision: NO-GO for an attack; retain only the narrow orbit lemma, second AG5 priority.** The source abstract relates partial- and full-flag cohomology; it supplies no instance map. The finite-support orbit calculation is valid and potentially reusable for translation-invariant Riemann–Roch spaces. The universal operator conclusion is false, as noted above. In addition, conjugacy over an algebraic closure does not by itself make every \(\mathbb F_p\)-point count independent of a semisimple operator’s eigenvalues; rational conjugacy and Frobenius matter. “Provably absent” must be replaced by the narrow proved statement. This is a proof-cleanup item, not an ECDLP mechanism. [pcc:unverified]

### 45 — 2510.11378 — Inversion of adjunction for higher rational singularities

**Decision: NO-GO at the abstract/bridge level; impossibility language rejected.** The one-sentence abstract supports neither the report’s detailed scope assertions nor an ECDLP construction. There is no theorem that every low-degree variety built from coordinates has singularities independent of \(Q\); coordinates can be inserted directly into low-degree equations. A division-polynomial degree observation does not prove the asserted classification. JKSST supplies a scoped asymptotic Xedni obstruction, not a universal prohibition on lifts. No survivor. [pcc:unverified]

## Independent structure-first priorities and promotion gates

1. **Card 39: explicit Büchi/dP4 geometry.** Advance only as a proof audit of the two conic pencils and the actual endomorphisms. This is not yet an ECDLP proposal.
2. **Card 44: translation-orbit lemma.** Formalize only the finite-support/Riemann–Roch statement and delete its universal operator extrapolation.
3. **Card 41: conditional cost calculation.** Preserve solely as an example inside the existing same-field higher-genus lead, below the two items above because it is duplicate and heuristic.

Any future promotion of card 39 (or another retained structure) to an ECDLP mechanism must satisfy **all** of the following before timing or support claims:

- **Arbitrary-target interface:** construct every target-dependent object solely from an arbitrary public \(Q=(x_Q,y_Q)\), with no scalar, planted decomposition, secret endomorphism, or known-scalar selector. State the transport of both \(P\) and \(Q\), including reverse transport. [pcc:unverified]
- **Full charged cost:** include surface/map construction, subgroup and cofactor handling, all randomized target attempts and failures, relation/decomposition recovery, relation verification, linear algebra, target descent, memory, and final \(kP=Q\) replay. Compare on the same target with rho and the best relevant baseline, with December 2026 algorithms described by their actual claim status.
- **Controls:** use matched random hyperplanes/curves, a non-Büchi dP4 or unrelated conic-bundle control, and planted translation and planted based-isogeny controls. Controls must distinguish birational re-embedding, translation, arbitrary nonconstant genus-one maps, and genuine group transport.
- **Support gate:** first prove the map is well-defined on the target subgroup and determine its degree and group action exactly; sampling percentages are not substitutes.
- **Kill gate:** kill torus-transfer promotion if no computable nonconstant group-compatible transfer exists; kill isogeny/index-calculus promotion if transport is not logarithm-compatible or if charged target work cannot improve on matched enumeration/rho. Any degree-one translation-only outcome closes that specific route, not all geometry.
- **Resource/replay cap:** fix toy sizes, seeds, and CPU/memory limits before outcomes and retain equations, map certificates, and scalar replay. These are requirements for later work, not runs performed here.

## Review outcome

The report is useful as a list of source boundaries and as a warning against metaphor-only transfers. It is not reliable as a set of general no-go theorems. The appropriate record is **nine covered IDs, zero attack survivors, two narrowly retained mathematical structures, and one duplicate heuristic annex**.
