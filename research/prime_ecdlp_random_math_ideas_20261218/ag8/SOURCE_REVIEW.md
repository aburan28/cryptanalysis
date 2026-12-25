# Source review — batch ag8

## Scope and verdict

Reviewed `MYTHOS_REPORT.md` against `prompts/AG_COMMON.md` and the three supplied source packs. This is a source-limited mathematical review, not independent verification of the cited papers. No experiments were run and no proof-carrying claims are made.

All eight assigned IDs occur exactly once below, in the required order. Coverage and exact titles agree with the arXiv source pack.

| Card | arXiv ID | Exact title | Review disposition |
|---|---|---|---|
| 64 | 2607.17418 | Quadratic residue patterns of length 4 and 5 | Revise: useful exact counting structure, but the claimed $\Theta(p)$ no-go and linear-algebra cost are not established. |
| 65 | 2609.16234 | Stability of closed leaves holomorphic foliations via torsion behavior of groups of germs | Closed and dominated by the standard SSSA/formal-log scope argument; overbroad universal language. |
| 66 | 2609.17627 | Flexible-body Modeling, Kinematic Identification, and Assembly Accuracy of Overconstrained Spatial Linkages | Narrow no-go only; the representation “iff” lemma is false as stated and the genus argument is overapplied. |
| 67 | 2610.09269 | Fundamental groups of Calabi-Yau spaces | Valid Lang-torsor field-degree obstruction; standard proof-only scope, not a new attack lead. |
| 68 | 2610.37017 | From amplituhedra to flagtopes | Keep the finite-field positivity no-go; remove the claim that automorphisms are the only possible exploitable symmetry. |
| 69 | 2611.05216 | Two examples in amplituhedron tilings | Duplicate/dominated by card 68; no independent survivor or rho replay. |
| 70 | 2611.31807 | Linear preservers of determinantal loci and rank strata | **Conditional survivor, proof-only.** The finite-field theorem and non-uniform complement both have material proof gaps. |
| 71 | 2612.10756 | Chow rings and Hodge theory of Bruhat intervals | Narrow no-go for the supplied bridge; not a universal impossibility theorem. |

## Cross-report corrections

1. **The baseline is outdated as a literature summary.** B3's absolute statement conflicts with the prior-art pack's December 2026 section. Use “no established deployed-size practical sub-rho attack,” and treat the recent tensor/counting/theta claims separately with their conditional premises, incomplete review, hidden constants, and crossovers. Same-target rho remains mandatory for any practical speed comparison.
2. **Heuristics are being promoted to impossibility claims.** Semi-regularity, random-root behavior, generic projection, and distributional embedding-degree estimates cannot support universal $\Theta(\cdot)$ lower bounds or “killed deterministically” language without additional proof.
3. **A missing bridge is not a global no-go.** Most cards correctly reject the exact analogy suggested by the abstract. They should not then claim to exclude every representation, cover, stratification, or poset construction.
4. **Duplicates/dominated mechanisms.** Card 65 duplicates batch ag7's formal-log/anomalous-only closure. Card 69 is the same positive-geometry closure as card 68 and should be merged for prioritization. Cards 66 and 67 are standard MOV/Lang-scope arguments, not new lead families.

## Card-specific mathematical review

### Card 64 — revise, no attack survivor

The character-sum description of the pattern factor base is a genuine reusable counting control. The quantitative attack exclusion is not proved. [pcc:unverified]

- The success estimate bounds the **particular fix-$(m-1)$-and-solve sampler**. It gives a lower bound on that sampler's trial count under an independence/novelty model, not a lower bound for every decomposition algorithm. An upper bound on per-trial success also does not supply the matching lower bound needed for $\Theta(p)$.
- Duplicate relations, rank deficiency, sign folding, and the number of novel rows are omitted. “After $|F_S|+1$ relations” does not guarantee solvability.
- Sparse Wiedemann-style linear algebra is not $\widetilde O(mN)$ for an $N\times N$ matrix with $m$ nonzeros per row; the usual leading term is proportional to $N$ times total row weight, i.e. $\widetilde O(mN^2)$ in this simplified model, plus storage and implementation details.
- The semi-regular Gröbner assertion and “no precomputation below $p/2$” are not proofs. The no-go should read: this natural sampler is dominated under its stated heuristic, while other solvers remain unexcluded.

Do not advance this as a new lead beyond PKM/decomposition-probability auditing.

### Cards 65–69

- **65:** The torsion-free logarithm argument closes the displayed lift construction, not every $p$-adic/formal-group method. The claimed exact $1/p$ output-success probability is unjustified, and a million trials at $p\approx2^{31}$ could not resolve it. Use the algebraic scope lemma only. This is dominated by batch ag7 card 61. [pcc:unverified]
- **66:** Only the necessary direction of the representation lemma survives: a faithful $C_n$-representation forces $n\mid q^i-1$ for some $i\le r$. The stated converse is false. For example, $n=31$, $p=2$, $r=2$, $s=3$ gives $e=5\le rs=6$, but $31$ divides neither $8^1-1=7$ nor $8^2-1=63$, so there is no faithful representation in $GL_2(\mathbb F_8)$. Also, absence of a nonconstant morphism $\mathbb P^1\to E$ does not rule out a cyclic-group action on a rational variety. The small-embedding-degree obstruction is enough for a narrow no-go.
- **67:** The iteration $\pi^r(R')=R'+rR$ correctly proves that a point over $R$ first becomes rational over degree $\operatorname{ord}(R)$. This is the cleanest secondary scope lemma in the batch, but it is standard Lang-isogeny infrastructure and not a new algorithmic direction. Claims about uniqueness of every cover should state their precise equivalence category.
- **68:** Surjectivity of the full-rank Grassmannian image and absence of an ordered-field structure are sound finite-field obstructions to the positivity analogy. “Only exploitable symmetry is $\operatorname{Aut}(E)$” is unproved. The syndrome-decoding cost is a heuristic comparison, not a universal lower bound. Merge card 69 here.
- **69:** The negation map is indeed the standard sign-identification analogue. Replaying its known $\sqrt2$ rho constant supplies no new information about the paper and is not an independent research priority.

### Card 70 — conditional proof-only survivor

The uniform-sketch question is real structure, but neither main assertion is ready to stand.

1. In Theorem T, choosing invertible $X$ with $c^TX=c^TN$ makes $X-N$ singular, but it does not by itself make the rank exactly $k-1$. The proposed generic $B'$ perturbation must simultaneously preserve invertibility of $X$, the prescribed row vector, and the rank condition.
2. “Proper closed condition” gives a nonempty open complement over an algebraically closed field, **not** an $\mathbb F_p$-point for every $p\ge3$. A finite-field proof needs an explicit construction or a sufficiently-large-field bound with all exceptional cases checked.
3. The non-uniform rank-$\le2k+1$ generic-projection claim is not automatic over a fixed finite field. Generic projection over an algebraic closure does not ensure an $\mathbb F_p$-linear projection with the desired injectivity.
4. The claims that the projected cone has degree at least the Semaev hypersurface and that membership is no cheaper than determinant evaluation need proof. They do not follow from set-theoretic injectivity.

The deliverable should be narrowed to a rigorously proved uniform model over a precisely stated field class. Drop the non-uniform complement unless separately proved. The source abstract's $j=1$ lower bound over an algebraically closed field may be used only with its actual cone/codimension hypotheses; it does not repair the finite-field proof automatically. Even after repair, this is an input-representation lower bound, not an ECDLP speedup or general PDP lower bound. [pcc:unverified]

### Card 71

A prime-order cyclic group lacking a natural Coxeter/Bruhat structure justifies rejecting the proposed analogy. It does not prove that no coordinate-defined interval or poset invariant could ever encode a target. No experiment is warranted. [pcc:unverified]

## Independent structure-first priority

1. **Card 70:** repair the uniform theorem first, with explicit finite-field or large-field hypotheses and a complete rank-preserving perturbation. Use planted relation/non-relation matrices only as later correctness controls, never as a substitute for proof. Kill the survivor if the rank gap cannot be closed; do not spend effort on the non-uniform projection unless its existence and membership-cost assertions are independently proved. [pcc:unverified]
2. **Card 64:** retain only the exact character-sum/counting identity as a control inside existing PKM/decomposition-probability work. Correct sparse-linear-algebra and novelty accounting before citing any total cost. It is not an independent survivor.
3. **Card 67:** optional concise Lang-torsor scope proof. It is useful dedup infrastructure, below the preceding items.

Cards 65, 66, 68, 69, and 71 remain closed for the supplied constructions, without new experiments.

## Mandatory gate before any survivor becomes an ECDLP proposal

Any future mechanism derived from these cards must evaluate fresh arbitrary targets supplied only by affine coordinates. Known-scalar points may construct fixtures outside the algorithm and timing interval, but the evaluator receives no scalar, lift secret, or generating endomorphism. Every recovered scalar must be checked by $kP=Q$ on the same target.

Charge all setup and target-dependent work: factor-base/representation construction, reusable precomputation, query generation, failed and timed-out trials, decomposition, relation verification, duplicate/novel-rank handling, matrix build, final linear algebra, target descent, recovery verification, and memory. Report one-target online and cold costs separately. Pair against strong same-target rho and the best applicable IC baseline, with recent asymptotic alternatives identified by their audit status.

Controls must use frozen paired public inputs, matched random/null constructions, planted relations used only for correctness, and independent replay. Card 70 additionally needs both uniform and fixed-base controls and explicit small-field exceptional-case tests before any finite-field theorem is stated. Kill on an unrepaired proof gap, failure on arbitrary targets, absent full-rank recovery, incomplete costs, or no verified end-to-end gain under the frozen comparison. A linear-sketch theorem or character-count fit alone never qualifies as an ECDLP improvement. [pcc:unverified]
