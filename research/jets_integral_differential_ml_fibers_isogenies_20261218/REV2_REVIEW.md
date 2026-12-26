# Review of `MYTHOS_REPORT_REV2.md`

## Verdict: **REVISE**

Revision 2 incorporates most of the binding corrections in `INDEPENDENT_REVIEW.md` and `DECISIONS.md`, and all four requested added lanes are present. It is substantially improved, but it is not yet acceptable. New or residual errors remain in the L3 projection/translation accounting, L4 discriminant interpretation and graph formula, L8 quotient-only conclusion, L9 selection-ceiling claim, L10 membership cost and calibration rule, L11 Prym evidence statement, and L12 differential-scope wording. E1 and E3 also make factor-base cardinality assumptions that are false for arbitrary Kummer cosets, and the common primary endpoint lacks a same-rank/zero-rank support rule. [pcc:unverified]

This was a read-only review. No experiments, benchmarks, proofs, or PCC verification were run. Every assessment, derivation, correction, and proposed edit below is an unexecuted assertion covered by **[pcc:unverified]**, including statements without an individual tag. [pcc:unverified]

## 1. Required-correction audit

| Item | Status | Assessment |
|---|---|---|
| **L1 — reject Xedni jet lead** | **Satisfied** | The point-dependent deformation map, fixed target lift, zero exact rational relations, correct 28-propagation scope, invalid clustering/support gates, and bounded JKSST obstruction are now stated correctly. |
| **L2 — squarefree saturation** | **Satisfied** | The relation-set restriction, lost-yield charge, degree \(2m-1\), removed conormal classifier, finite-base incidence bound, Macaulay convention, and squarefree planted gate are corrected. |
| **L3 — orbit span and calibration** | **Partial** | The orbit-span correction and quotient-presentation collapse are present. New wording incorrectly calls projection “zero cost” and states free translate rows without consistently restricting them to the projected presentation. |
| **L4 — heuristic LP model and Dec-14 baseline** | **Partial** | The baseline, omitted costs, sign handling, natural-rank endpoint, and scoped Shoup statement are added. The discriminant is called a square for the wrong reason, and \(n-\#L\) is misidentified as a component count. |
| **L5 — corrected ML cost model** | **Satisfied mathematically; E3 partial** | The \((c_f+sc_s)/(sq_s)\) formula, speedup \(sL/(s+c_f/c_s)\), break-even lift, and scoped ML disposition are correct. E3's base/point counts and holdout feasibility need repair. |
| **L6 — descent, coordinates, fibres, yield** | **Satisfied** | The normalized 2-isogeny, special image point, negation-odd \(y/x\) correction, total-mean scope, twist filtering, bijective 3-isogeny conditions, and split/partial/inert classification are present. |
| **L7 — certificate-first volcano transport** | **Satisfied** | Full-versus-cyclic torsion is distinguished, necessary full-torsion conditions are stated, ascent is not claimed to create order-\(\ell\) points, and setup/native-base/class-propagation limits are explicit. |
| **L8 — 2-isogeny formulas and taxonomy** | **Partial** | The \(+a\), Möbius-generator qualification, Montgomery root test, and four-cell taxonomy are corrected. The claim that \(b\) nonsquare always leaves only permutation symmetry ignores the \((-,+)\) full-\(E[2]\)/G₄ cell. |
| **L9 — other jet lanes** | **Partial** | All requested lanes are added with appropriate bounded-evidence framing, but the asserted comparison between Miller-jet overhead and “any \(1/q\) ceiling” is unsupported. |
| **L10 — compact factor bases/calibration** | **Partial** | The lane and reversed-kill correction are present. Algebraic Kummer membership is not generally \(O(1)\), and calibration agreement needs a CI-containment rule rather than a qualitative statement. |
| **L11 — fibre/Prym constraints** | **Partial** | The degree-two split/inert fibre statement and complementary constraints are appropriate. The negative Prym control is misdescribed as a relation-yield result. |
| **L12 — differential scope** | **Partial** | The non-transferability conclusion is suitably scoped, but “scalar multiplication has no round structure” is literally false and should be replaced by the absence of an identified transferable low-degree round decomposition. |
| **Scoped relevance gate and transport table** | **Satisfied** | Fixed-\(m\), non-universal \(\theta\), complete cold cost, same-base transport, native-base distinctions, and total-mean shape-blindness are corrected. |
| **Common statistical protocol** | **Partial** | Effect margins, equivalence, clustering, Holm correction, pilots, and inconclusive outcomes are improved. A same-rank support rule and zero-rank/censoring rule are still missing. |
| **E1 — orbit-closed square-class pilot** | **Partial** | Population, certificates, target law, arms, and ground truth are rebuilt. The specified Kummer construction does not guarantee the asserted \(|V|=B\), 128-style point doubling, or \(B/4\) orbits without an explicit lifting/rounding rule. |
| **E2 — transport ledger** | **Satisfied subject to common rank edit** | Eligibility, cold setup, native/transported arms, deterministic wrong-map control, and kernel-collision control are substantially improved. |
| **E3 — cost-derived ML endpoint** | **Partial** | Cost calibration, exact labels, class splitting, matched classical baseline, and primary realised-speedup endpoint are good. Base cardinality, curve/subgroup law, pilot wording, and test-class power remain inconsistent. |

## 2. Exact required edits

### R1 — L4, line 58: correct why the discriminant is square

The identity

\[
\operatorname{Disc}_{x_3}S_3=16f(x_1)f(x_2)
\]

does **not** make the discriminant a square in the polynomial ring. It is a square when \(x_1=x(P_1)\) and \(x_2=x(P_2)\) for rational curve points, because then \(f(x_i)=y_i^2\), giving \((4y_1y_2)^2\). For the newly inserted example \(f=x^3\), the expression is \(16x_1^3x_2^3\), which is not automatically a polynomial square. My earlier independent-review phrase “square in the polynomial ring” was also wrong and should not be propagated. [pcc:unverified]

**Replace the relevant sentence with:**

> For \(y^2=f(x)\), \(\operatorname{Disc}_{x_3}S_3=16f(x_1)f(x_2)\). When \(x_1=x(P_1)\) and \(x_2=x(P_2)\) for rational points \(P_1,P_2\), this equals \((4y_1y_2)^2\); it is not a square for arbitrary field elements \(x_1,x_2\) or as a general polynomial-square identity. Thus the discriminant imposes no additional condition once rational input points are fixed; the remaining condition is factor-base membership.

### R2 — L4, line 60: replace the graph-component formula

For a general graph with \(n\) edges, \(v=\#\text{distinct }L\) vertices, and \(c\) connected components, cycle rank is \(n-v+c\). The quantity \(n-v\) is edge surplus, not component count. In the special rooted, connected 1LP graph it can differ from cycle rank only by the specified root/component convention, but it still does not certify relation-matrix rank. [pcc:unverified]

**Replace:**

> “\(n-\#\text{distinct }L\) counts graph components under extra assumptions …”

**with:**

> “\(n-\#\text{distinct }L\) is edge surplus; cycle rank is \(n-\#\text{distinct }L+c\) for \(c\) connected components (with the virtual root included according to the declared graph convention). Neither quantity certifies independent relation-matrix rank.”

### R3 — L3, line 52(b)–(c): charge projection and qualify free translates

Projection to \(G\) is information-theoretically known but not computationally zero-cost. Cofactor multiplication, any log rescaling, and explicit torsion/orbit adjustments belong in cold cost. Also, an arbitrary translate pattern gives a row for the same target only after projection to \(G\) or when its torsion sum is zero; in the exact full group it generally decomposes \(R+\sum T_i\), not \(R\). [pcc:unverified]

**Make these two replacements:**

- Replace [pcc:unverified] “the projection \(\pi:E(F_p)\to G\) is known at zero cost” with “the projection \(\pi:E(F_p)\to G\) requires no additional PDP solve, but cofactor multiplication and log rescaling are charged.”
- Begin item (c) with “In the projected-to-\(G\) presentation, translates require no additional PDP solves, although their index/torsion adjustments are charged.” Add that in the exact full-group presentation a translate pattern decomposes \(R+\sum T_i\), and is a row for the original \(R\) only when \(\sum T_i=O\).

### R4 — L8, line 116(b): qualify “permutation symmetry only”

The \((\chi(b),\chi(a^2-4b))=(-,+)\) cell has full rational \(E[2]\) and can be G₄-eligible even though the selected \(T\) has no G₂ Montgomery coordinate. Thus \(b\) nonsquare does not imply permutation-only symmetry. [pcc:unverified]

**Replace the final clause of item (b) with:**

> “When only the \(\langle T\rangle\) action is used and no full-\(E[2]\) presentation is certified, using that action amounts to solving on \(E'\) with permutation symmetry. If \(a^2-4b\) is square, a separate full-\(E[2]\)/G₄ presentation may still exist and requires its own root and base-closure certificate.”

### R5 — L9, line 131(c): remove the unsupported ceiling comparison

A 19.6–34.5× selected/uniform overhead ratio does not exceed every possible \(1/q\) ceiling. For example, \(1/q\approx m!\) under the report's own calibrated model can be 120 at \(m=5\). The source supports a bounded selection/rank negative, not this universal comparison. [pcc:unverified]

**Replace:**

> “dominated score (selection cost exceeds any \(1/q\) ceiling)”

**with:**

> “bounded negative selection/rank result: selected evaluation cost 19.6–34.5× uniform selection in the tested panel and did not improve split rank; no end-to-end advantage was measured.”

### R6 — L10, line 133: correct membership complexity and calibration decision

An algebraic Kummer character test normally costs \(O(\log p)\) field operations, not \(O(1)\), unless a particular fixed-cost implementation or precomputed table is explicitly meant. Also, a 90% CI merely overlapping the agreement region is inconclusive; equivalence requires containment. [pcc:unverified]

**Replace the membership comparison with:**

> “approximately 135 EEA steps per membership test, against \(O(1)\) table lookup or \(O(\log p)\) field operations for an algebraic Kummer character test.”

**Replace the calibration rule with:**

> “Declare equivalence iff the 90% CI for observed/predicted lies wholly inside \([0.95,1.05]\), non-equivalence iff it is wholly outside that interval, and otherwise inconclusive. At least 1,000 observed relations are required. Equivalence calibrates only the conditional mean-yield predictor, not independent rank or cost.”

### R7 — L11, line 135: state the actual Prym control

The local gluing report gives **0/224 odd-order curve matches** for rational-2-torsion Prym covers. That is an eligibility obstruction, not a measured demonstration that relation yield equals a transported count. [pcc:unverified]

**Replace:**

> “the negative Prym controls showed no yield attributable to the Prym constraint beyond the transported count”

**with:**

> “the rational-2-torsion Prym control found 0/224 eligible odd-order curve matches, an eligibility obstruction; it did not measure a natural-relation yield comparison.”

### R8 — L12, line 137: remove the literal no-round-structure assertion

Double-and-add and other scalar-recoding algorithms do have iterative/round decompositions. The supported statement is that no AES/hash-style low-degree round mechanism has been identified as transferring, and the tested Boolean panels were dense. [pcc:unverified]

**Replace:**

> “scalar multiplication has no round structure in the scalar bits”

**with:**

> “no low-degree round decomposition of scalar multiplication has been identified that transfers the AES/hash differential or integral mechanisms; the tested Boolean panels were fully dense, which is bounded negative evidence only.”

### R9 — E1, line 176: replace the exact-\(B\) base assertion with a realizable construction

A coset \(cH\) need not consist entirely of abscissae of \(E(F_p)\). Taking “all points over these \(x\)-values” therefore does not guarantee two points per \(x\), an exact prescribed \(B=(m!p)^{1/m}\), or exactly \(B/4\) generic Γ₂-orbits. Coset unions and exceptional-orbit removal also quantize the possible sizes. [pcc:unverified]

**Replace the last part of the base-law paragraph, beginning “\(V\) = all points …”, with:**

> “Filter each translation-closed \(V_0\) to abscissae with \(f(x)\) square, and take both signs over each retained abscissa. This filtering preserves the \(\Gamma_2\) action. Remove only complete exceptional orbits and add whole translation-closed cosets/orbits until reaching a preregistered feasible size nearest the target \(B_{\rm target}=(m!p)^{1/m}\). Use the identical resulting \(V\) in every arm, record \(B_{\rm actual}=|V|\), and use \(B_{\rm actual}\), not the unrounded formula, in yield and cost calculations. After exceptional-orbit removal, the number of unknown generic Γ₂-orbits is \(|V|/4\); if the selected construction also includes stabilised orbits, count them separately rather than asserting \(B/4\). G₄ arms require a separate full-\(E[2]\)-closed construction or remain deferred.”

The phrase “intervals cannot be orbit-closed” should also be softened to “generic interval bases are not eligible for these translation actions,” unless a universal impossibility proof is supplied. [pcc:unverified]

### R10 — E3, line 194: make the factor base and subgroup law consistent

The assertions “64 x-values (128 points)” and \(q\approx C(130,3)/2^{20}\) require every coset abscissa to lift and a specified target group. Neither follows from “Kummer coset.” The population also omits whether curves have prime order or whether a cofactor projection is used. [pcc:unverified]

**Replace the population/base sentences with:**

> “Use prime-order 20-bit curves, or declare \(N=hr\), the projection to \(G\), and targets uniform in \(G\). Select a Kummer coset all of whose 64 abscissae lift, giving 128 points; if eligibility instead filters a larger coset, record the actual numbers \(B_x\) and \(B=|V|\) and recompute the expected counts. Let \(N_G=|G|\). The mean number of unordered 3-multiset representations is \(C(B+2,3)/N_G\); for \(B=128\) and \(N_G\approx2^{20}\) it is approximately 0.34, corresponding to a Poisson first-hit approximation \(q\approx0.29\), not an exact identity.”

Remove “pilot-checked” from the parenthetical “≈16 ms per target … pilot-checked.” Section 0 says nothing was executed. Replace it with “budget estimate to be measured in the pilot,” or cite an existing local measurement with its path and unverified status. [pcc:unverified]

### R11 — Common protocol and L4: add same-rank support and zero-rank/censoring rules

Cost per unit independent rank is not a valid stand-alone comparison when one arm produces very few or zero rows. A cheap low-rank arm could otherwise win without solving the DLP, and a zero denominator is undefined. L4's “otherwise record as … dominated mechanism” also conflicts with the common rule that intermediate CIs are inconclusive. [pcc:unverified]

**Add to the common protocol:**

> “The primary comparison is made at a frozen common certified-rank target, chosen from the number of base-orbit unknowns plus the informative target column. Every arm must attain that rank under its budget; otherwise it is censored/infeasible for the primary comparison. Zero-rank cells receive no cost-per-rank ratio. Report both time/operations to the common rank and rank attained at a common budget, plus final target recovery. A timeout or failure to attain the support rank is not superiority or equivalence.”

**In L4, replace the final “otherwise record as score … or dominated mechanism” wording with:**

> “Superiority requires the CI to lie entirely below \(1/2\) at the common rank. A separate dominance conclusion requires its own preregistered interval rule; all intermediate or underpowered outcomes are inconclusive. Row yield without rank remains a score.”

### R12 — E3, lines 194–198: make holdout power binding

The common protocol says the pilot fixes a sample size for 80% power, but E3 fixes the test set at only 10 curves/classes. A cluster bootstrap over 10 units may be too unstable, and the pilot cannot increase power within the frozen population if more test classes are required. [pcc:unverified]

**Add:**

> “The pilot must estimate the required number of independent test classes. If more than 10 are required for the declared 90% CI and 80% power, increase the curve/class population before model selection; do not proceed with the 40/10/10 split as a powered test. The top-decile selection rule must be fixed globally or per curve in advance and applied identically to every arm.”

## 3. Non-blocking observations

- Line 18's “every measured difference is a bounded constant factor” should preferably read “all reported measurements are finite-size ratios; constant-factor asymptotic classifications are heuristic.” This would align it with §7 without changing the report's substance. [pcc:unverified]
- L9(d)'s “not transferable” is stronger than needed. The Richelot identity transfers as a representation/correctness statement; what is unsupported is a prime-field sub-rho benefit through a genus-2 destination. [pcc:unverified]
- E1 should select the primary C presentation from eligibility certificates before timing, rather than allowing a post hoc best-of choice between G₂ and G₄. Cross-pair best-of comparisons are already secondary. [pcc:unverified]
- The revised recovery discussion is reasonable only in the declared projected/orbit-unknown presentation. Keep the qualification that no additional PDP solves are needed; do not turn it into a claim that explicit point recovery, projection, or verification has zero field cost. [pcc:unverified]

## 4. Acceptance condition

**Accept after R1–R12 are applied verbatim or with mathematically equivalent wording.** No new experiment is needed for this editorial decision. The revision already satisfies the central requests: L1/L3 are rejected as proposed, L2 and L4–L8 retain their required dispositions, L9–L12 are present, the December 14 large-prime baseline is included, and the universal no-go language is mostly replaced by scoped evidence statements. The remaining edits are necessary because they affect mathematical correctness or whether the rebuilt experiments have well-defined inputs and endpoints. [pcc:unverified]
