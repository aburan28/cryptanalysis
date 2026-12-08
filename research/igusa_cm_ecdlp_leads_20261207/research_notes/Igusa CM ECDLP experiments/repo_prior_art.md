# Repository prior art and paper-specific experiment screens

## Which ideas already occur in the repository?

### Takeaway

The current genus-2 lead atlas already contains the broad Igusa/Humbert factor-base, quartic-CM crater, Richelot double-walk, Hurwitz/Prym-cover, and Kani-gluing proposals. A new catalog should cite and test these entries rather than rename them; its distinctive contribution can be the paper's arithmetic-intersection and CM-embedding cross-checks, plus an explicit fixed-group relation gate.

### Cited Findings

- `docs/ACTIVE.md` lists an ongoing genus 2-9 / Igusa / isogeny round with 36 leads and names Richelot double walks, Humbert heights, Hurwitz-Prym covers, Howe-Lehavi gluing, Kani-Rosenhain anti-isometry, and quartic-CM crater sizes. — [ACTIVE.md](https://github.com/aburan28/cryptanalysis/blob/ecb96307e9845455dfe4d6bddcebb80641bc9a34/docs/ACTIVE.md#L34)
- The atlas's "Humbert Surface Factor Base in Igusa Space" asks whether a modular-polynomial collision can become a linear relation in a single order-\(n\) subgroup; it identifies that map as unmet. The "Igusa Modular Correspondence" and "Igusa modular polynomials crater vs product locus" entries already cover modular-neighbor search. — [LEADS-G2.md, lines 35-55](https://github.com/aburan28/cryptanalysis/blob/ecb96307e9845455dfe4d6bddcebb80641bc9a34/research/math_leads_20261206/LEADS-G2.md#L35-L55); [lines 231-275](https://github.com/aburan28/cryptanalysis/blob/ecb96307e9845455dfe4d6bddcebb80641bc9a34/research/math_leads_20261206/LEADS-G2.md#L231-L275)
- The quartic-CM crater entry states the proposed crater-vertex-to-elliptic-relation map is missing and that the asserted ordinary-crater expansion is false. The Richelot double-walk entry is likewise an isogeny-class traversal proposal. — [LEADS-G2.md, lines 77-116](https://github.com/aburan28/cryptanalysis/blob/ecb96307e9845455dfe4d6bddcebb80641bc9a34/research/math_leads_20261206/LEADS-G2.md#L77-L116)
- Hurwitz/bielliptic covers and Kani gluing already have entries; the bielliptic entry explicitly kills its chosen odd-order target family because both proposed elliptic quotients have rational 2-torsion. The large-\(n\) Kani entry notes that transferring a point to a Jacobian subgroup alone preserves its DLP difficulty. — [LEADS-G2.md, lines 119-140](https://github.com/aburan28/cryptanalysis/blob/ecb96307e9845455dfe4d6bddcebb80641bc9a34/research/math_leads_20261206/LEADS-G2.md#L119-L140); [lines 180-227](https://github.com/aburan28/cryptanalysis/blob/ecb96307e9845455dfe4d6bddcebb80641bc9a34/research/math_leads_20261206/LEADS-G2.md#L180-L227)
- The source paper computes Igusa denominator support, arithmetic intersection predictions, and embeddings \(\mathcal O_K\hookrightarrow\operatorname{End}(E\times E')\); Section 6.1 gives an enumeration algorithm but explicitly makes no running-time claim. — [Grundman et al., Introduction and Section 6.1](https://arxiv.org/html/1006.0208v1)

### Inferences

- Treat existing atlas entries as **overlap**, not independent evidence for a new attack. The paper-specific addition is a reproducible three-way arithmetic screen and a way to reject false transfer inferences earlier.
- The repository's genus-4 Schottky-Igusa work concerns a different dimension and mainly validates isogeny/Jacobian machinery; use it as an implementation pointer, not as evidence of a quartic-CM fixed-target relation. — [hyperiso genus-4 README](https://github.com/aburan28/cryptanalysis/blob/ecb96307e9845455dfe4d6bddcebb80641bc9a34/research/hyperiso-genus4-transfer/README.md)

### Gaps

- I found no checked-in replay of this paper's thirteen-field embedding table or its Magma appendix by targeted search of the current default branch. This is a search result, not a claim about all historical branches.
- The atlas's illustrative microsecond and density figures have not been independently reproduced here; do not carry them into a cost claim.

## What distinct experiments does this paper support?

### Takeaway

The following ten experiments test different failure modes of using quartic-CM arithmetic as a DLP filter or transfer. Each has a public fixture from the paper, an observable, and a falsifier. None assumes that counting embeddings produces logarithm relations.

### Cited Findings

- Table 1 gives thirteen cyclic quartic-CM fields and compares Igusa-denominator, Bruinier-Yang, and embedding columns. Its discussion flags cancellations at 2, multiplicity at 3, unexplained 23 in row 11, and out-of-domain even-discriminant cases. — [Grundman et al., Section 7 and Table 1](https://arxiv.org/html/1006.0208v1)
- The paper distinguishes the relative-discriminant norm \(\widetilde D\) used in its computations from Yang's \(\Delta\Delta'\), which may disagree outside his assumptions. — [Grundman et al., Section 4.4 and Remark 7.2](https://arxiv.org/html/1006.0208v1)
- Proposition 6.1 reduces a Rosati-compatible integral embedding to two commuting matrices with four polynomial/Rosati conditions; Section 6.1 additionally quotients by polarized automorphisms and field automorphisms. — [Grundman et al., Proposition 6.1 and Section 6.1](https://arxiv.org/html/1006.0208v1)
- The paper relates poles of Igusa invariants to zeros of \(\chi_{10}\), whose zero locus is the decomposable product-polarized locus; it warns of numerator cancellation, especially at 2. — [Grundman et al., Sections 3.2, 4, 7.2](https://arxiv.org/html/1006.0208v1)

### Inferences

The tests below use the cited paper's rows as public fixtures. Record exact defining polynomial, CM type, prime, maximal-order basis, class-polynomial normalization, software version, and source hash before computation. Keep raw embedding counts, orbit counts, local multiplicities, and denominator valuations in separate columns.

| ID | Experiment and public fixture | Observable | Falsifier / interpretation | Boundary |
|---|---|---|---|---|
| P01 | Replay Section 6.1's embedding enumeration for \(K=\mathbf Q(\zeta_5)\), the all-one Table 1 control, with an independently generated maximal quaternion order. | Raw \((\Lambda_1,\Lambda_2)\), Rosati equations, quotient-orbit count. | Any nonzero embedding count after exact orbit quotient contradicts the row or implementation; investigate normalization before theory. | Arithmetic replay, not a DLP relation. |
| P02 | Replay \(K=\mathbf Q(\sqrt{-29+2\sqrt{29}})\), the Table 1 positive 5-adic row, using two inequivalent maximal-order presentations. | Same embedding orbits and prime-support valuations under both presentations. | Presentation-dependent count falsifies invariance of the implementation. | Charge order/ideal-class enumeration. |
| P03 | For the paper's composite-relative-discriminant field \(K=\mathbf Q(\sqrt{-65+26\sqrt5})\), independently calculate \(\widetilde D=N_{F/\mathbf Q}(\operatorname{Disc}(K/F))\), then run both this convention and Yang's \(\Delta\Delta'\) when defined; use the \(D=53\) and \(D=61\) rows as controls. | Predicted prime support and exponents against the paper's columns. | Treat any mismatch as a convention or theorem-domain issue; a numerical match outside hypotheses is only evidence. | Freeze discriminant convention and proof hypotheses. |
| P04 | Reproduce the four Table 1 rows with 2-adic denominator/embedding disagreement (rows 2, 4, 9, 11) using numerator and \(\chi_{10}\) valuations separately. | \(v_2\) of numerator, denominator before cancellation, final reduced Igusa invariant. | If apparent denominator absence is asserted as absence of a decomposable reduction, the separate valuations refute that inference. | A pole filter must keep cancellation state. |
| P05 | For the last Table 1 row \(K=\mathbf Q(\sqrt{-61+6\sqrt{61}})\), compare unweighted embedding orbits with the paper's candidate \((\operatorname{ord}_{\mathfrak p}t+1)/2\) multiplicity. | Weighted 3-adic exponent vs the reported Igusa exponent. | If weighting fails, local deformation length must be computed; do not tune weights to match. | Multiplicity is conditional on Yang's hypotheses. |
| P06 | Isolate the paper's row-11 23-adic anomaly for \(K=\mathbf Q(\sqrt{-13+3\sqrt{13}})\). Recompute ideals in the reflex field, the relevant \(t\)-terms, and embedding orbit/stabilizer sizes. | Signed discrepancy in \(v_{23}\) after each independently checked stage. | If mismatch persists, label unresolved; do not convert it to a new relation source. | The paper itself says it cannot explain this discrepancy. |
| P07 | For the two even-real-discriminant examples \(\mathbf Q(\sqrt{-2+\sqrt2})\) and \(\mathbf Q(\sqrt{-10+5\sqrt2})\), enumerate admissible \((m,n)\) before/after the proposed \(8m+n\equiv0\pmod{16}\) filter. | Odd-prime support, 2-adic remainder, removed-pair ledger. | One matching row with a post-hoc filter is insufficient; use the other row as held-out check, and reject if odd-prime support deteriorates. | Both examples lie outside the stated Bruinier-Yang conjecture. |
| P08 | For a positive-embedding paper row, compare the exact order of \(\operatorname{Aut}(E\times E',\lambda)\) stabilizing each matrix pair with Section 6.1's orbit deletion. | Burnside/orbit-stabilizer count vs deduplicated list, including \(E\simeq E'\). | Any difference reveals missed/over-applied conjugations. | Do not identify raw embeddings with intersection multiplicity. |
| P09 | Take one reported decomposable reduction prime and explicitly construct the reduction and polarization; test whether the corresponding genus-2 Jacobian is product-polarized and whether the elliptic factors are defined over \(\mathbf F_p\), \(\mathbf F_{p^2}\), or only \(\overline{\mathbf F}_p\). | Field of definition, explicit isogeny/polarization, group orders. | A decomposition only over an extension does not yield a base-field transfer at the original prime. | Setup, extension-field arithmetic and maps are charged. |
| P10 | On the same reduction fixture, attempt a point-level commutative square for \(P,Q\) in a fixed public subgroup: original group \(\to\) proposed Jacobian/product \(\to\) returned log. | Defined images of both points, subgroup-order preservation, kernel intersection, independently checked scalar relation. | No computable homomorphism on arbitrary \(Q\), or kernel meeting the target subgroup, kills the claimed DLP transfer regardless of P01-P09 outcomes. | Compare charged cold setup plus each query with matched same-target rho; no key data needed. |

These are ten distinct checks: algebraic enumeration, representation independence, formula convention, cancellation, multiplicity, a known anomaly, congruence domain extension, orbit accounting, geometric field descent, and point-level DLP transfer. They do not duplicate the existing atlas's broad random genus-2 modular-walk or gluing proposals. P09-P10 are the only steps that could begin to connect the paper to cover DLP or index calculus, and P10 remains a mandatory gate. — [Paper, Sections 4-7](https://arxiv.org/html/1006.0208v1); [existing atlas](https://github.com/aburan28/cryptanalysis/blob/ecb96307e9845455dfe4d6bddcebb80641bc9a34/research/math_leads_20261206/LEADS-G2.md)

### Gaps

- The paper supplies no map from a fixed elliptic target's arbitrary point to these characteristic-changing reductions, no relation-density estimate, and no run-time estimate for the embedding algorithm. — [Grundman et al., Sections 5-6.1](https://arxiv.org/html/1006.0208v1)
- The field equations are shown in the user-supplied HTML with formatting damage. Any implementation must fetch and compare the source PDF or TeX before transcribing formulas. — [arXiv source entry](https://arxiv.org/abs/1006.0208)

## What claim and cost gates should a catalog impose?

### Takeaway

Separate an arithmetic indicator from a group relation. A credible ECDLP lead must show an explicit target-point map, a independently checked relation or recovered scalar in the same order-\(n\) group, and a setup-charged cost advantage on a frozen public fixture.

### Cited Findings

- The paper's primitive quartic CM setting excludes biquadratic fields and describes its CM abelian surfaces as simple in characteristic zero, whereas the product \(E\times E'\) appears at special reduction primes. — [Grundman et al., Sections 2 and 5](https://arxiv.org/html/1006.0208v1)
- The existing atlas itself flags that isogeny-class collisions or crater walks do not automatically provide relations among point logarithms in a fixed elliptic group. — [LEADS-G2.md, lines 52-55, 86-89, 172-175](https://github.com/aburan28/cryptanalysis/blob/ecb96307e9845455dfe4d6bddcebb80641bc9a34/research/math_leads_20261206/LEADS-G2.md)

### Inferences

- Record outputs as arithmetic validation, filter quality, explicit point-map feasibility, relation yield, or end-to-end cost, in that order. Do not roll a successful earlier stage into a later claim.
- For any positive P10, freeze \((p,E,n,P,Q)\), precomputation, seeds, and rho control. Count failed candidates, class polynomial construction, quaternion order and ideal class enumeration, field extensions, conversion maps, and relation matrix solving. Show cold single-target cost first; repeated use of a fixed CM field may be reported separately.

### Gaps

- No selected target \((p,E,n,P,Q)\) or frozen cost protocol was provided for a same-target benchmark; the catalog should nominate a public fixture before an implementation campaign.
