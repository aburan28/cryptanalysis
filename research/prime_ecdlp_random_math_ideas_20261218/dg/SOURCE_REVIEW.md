# Source review — DG

## Decision

**No arbitrary-target ECDLP mechanism survives.** DG-1 duplicates GN C-1 and survives only as the same narrowed coprime-splitting obstruction. DG-2 is a tautological diamond-orbit encoding with an already dominated orbit search; its genus inequality is valid only for an explicit non-isotrivial classifying family and does not prove the advertised `Omega(r^2)` algorithmic barrier. DG-3 duplicates known principal-divisor relation search; only its conditional finite-group counting lemma survives as a narrow decomposition-probability audit. [pcc:unverified]

This review used only the report, `prompts/COMMON.md`, `prompts/DG.md`, and the two supplied source packs. No experiments were run, no sources were browsed, and no PCC claims were created. All review dispositions are unverified analytical judgments, not ledger-verified claims. [pcc:unverified]

## Coverage and baseline

Three cards are supplied, below `COMMON.md`'s minimum of five. The state-of-the-art map, ranking, and source list are present. No additional geometric metaphors should be added to satisfy a numerical quota.

The report correctly insists on exact finite-field counterparts, but it repeatedly turns a scoped model into a general obstruction. It also omits the prior-art pack's December 2026 conditional/incompletely reviewed sub-rho and subexponential claims. Those claims do not displace same-target rho as the practical reference and are not independently validated here; they do make blanket literature summaries and “only possible route” statements incomplete.

Most importantly for DG-3, the source pack explicitly identifies **Mahalanobis–Mallick principal-divisor/plane-curve relation detection** and its dominated success probability. Osculating, polar, and contact-divisor enumeration is therefore not a new relation mechanism merely because it is expressed in projective-DG terminology.

## DG-1 — arithmetic jets: consolidate with GN C-1

### Sound core

Under good reduction, a surjective reduction with finite `p`-group kernel splits canonically on every prime-to-`p` subgroup. For `r != p`, the displayed Hensel correction gives the unique section on the target `r`-subgroup. If `f` is a homomorphism into `M` with `M[r]=0`, then `f(s(P))=0`; this closes the stated canonical-section-to-additive-log construction. The anomalous `r=p` case is the known Smart/Semaev/Satoh–Araki exception, not evidence for a generic lift attack.

### Overclaims and invalid experiment logic

1. **This is not a classification of all lift-based algorithms.** Nonlinear functionals, pairings, non-group-compatible lifts, Xedni, PKM/APS, and auxiliary constructions are outside the theorem. The report itself acknowledges nonlinear functions but elsewhere uses broader closure language. [pcc:unverified]
2. **A multiplicative homomorphism need not literally be MOV/Frey–Rück.** The condition `r | p^j-1` is a necessary gate for a nontrivial representation on the `r`-subgroup, not a proof that every such representation is a pairing or that all useful representations have been classified.
3. **General local-ring claims need their hypotheses.** The kernel size `p^{k-1}` and inverse formulas are specific to the stated `Z/p^k` good-reduction setting; arbitrary Artinian/ramified bases require separate exponent and group-law proofs.
4. **The chance-level prediction for `phi` is not a theorem.** Splitting does not imply that a fixed-lift digit is linear with probability `1/p`. A zero or otherwise degenerate functional can satisfy the linear identity on every input without revealing the scalar. Thus a pass rate above `10/p` is not automatically an implementation bug or a counterexample, and chance agreement would not prove no-information.
5. **The characteristic-class remark is scoped.** Vanishing of the relevant cyclic-group cohomology for uniquely `r`-divisible coefficients does not prohibit coordinate-built nonlinear invariants.

### Preserved proof and control gates

Consolidate this with GN C-1 as one proof record, not a separate DG priority.

- Prove the exact sequence, section, uniqueness, and additive-homomorphism corollary with `r != p` and good reduction explicit. Keep local-ring elliptic group formalization open until its actual prerequisites are available. [pcc:unverified]
- Retain seed `20261217` and the declared `Z/p^2`, `Z/p^3` controls only for implementation identities: reduction, order, and homomorphism must pass on all `10^4` samples, and the trace-one control must recover every tested scalar. Failure triggers code/hypothesis audit; a bounded sample does not prove the theorem.
- Delete the random-linear/quadratic pass-rate test as evidence for or against the theorem.
- Kill promotion of any attack whose target input is used only through `s(Q)` and an additive homomorphism into an `r`-torsion-free group. Any other lift proposal must supply its own coordinate-only evaluator and charged analysis rather than claiming an exception to this lemma.

## DG-2 — moduli transport: dominated encoding, overclaimed barrier

For nonzero `k`, `(E,P)` and `(E,kP)` really do define points of `X_1(r)` in the same fibre over the corresponding cyclic-subgroup invariant, and the diamond operator encodes `k` modulo sign. But computing the orbit by enumerating `(Z/r)^*/{±1}` is just brute-force scalar enumeration in modular coordinates. Its `O(r)` steps are dominated by `O(sqrt(r))` generic methods; Tate-normal-form conversion does not change that conclusion. This is not a survivor.

### What the geometry does and does not prove

- For a smooth projective non-isotrivial family, a nonconstant classifying morphism `B -> X_1(r)` does imply `g(B) >= g(X_1(r))` by Riemann–Hurwitz. The stated prime-level genus formula has the standard `r>=7` hypotheses. [pcc:unverified]
- This is a statement about a **particular explicit family**, not about the input size of every algorithm that mentions moduli, cusps, Jacobians, or degenerations.
- Dense-model degree and coefficient counts do not bound sparse or implicit representations. A genus-`g` curve can have a description with `O(g)` coefficients in other models, and the report itself concedes implicit modular membership tests. Therefore “every global geometry algorithm must handle `Omega(r^2)` coefficients” is unsupported.
- The isotrivial-section argument may close a specified constant/twisted-family construction after its descent and automorphism hypotheses are checked. It does not prove that every degeneration or moduli algorithm is circular.
- Distinct closed points not sharing a formal neighborhood is a useful consistency observation, not an independent complexity lower bound.

Consequently H2 and the “dominated for every `r`” theorem must be split: the **toy orbit algorithm is dominated**, while the proposed universal moduli barrier is not established. A fitted model-size exponent below `1.5` would not by itself contradict an asymptotic theorem, and an exponent above it would not prove one. [pcc:unverified]

### Disposition and gates

Reject DG-2 as an attack and as a general `Omega(r^2)` lower bound. Retain only an optional scoped proof note: for any future **explicit** family, compute its classifying map, prove whether it is non-isotrivial, and then apply the genus inequality. Kill that family's degeneration proposal if the classifying map is constant or if target transport is not computable; kill any coefficient-cost claim unless the representation class is fixed and its description length is proved. The report's `r in {5,7,11,13}` DiamondSolve experiment can validate the tautology, but there is no research reason to run it as a mechanism because the orbit cost is already dominated. [pcc:unverified]

## DG-3 — projective divisors: duplicate mechanism, narrow counting lemma only

### Duplicate and scope

The construction samples points, imposes Riemann–Roch/contact conditions, computes a residual point, and accepts when that point is factor-base smooth. This is the established principal-divisor relation-detector family identified in the prior-art pack, closely related to ordinary relation search. Tangents, osculating conics, polar conics, and jets change the multiplicities/profile but do not create a new arbitrary-target logarithm evaluator. The report's own cost is asymptotically dominated.

### Corrected yield statement

Let `S_{chi,m}=sum_{P in F} chi([m]P)`. Orthogonality gives, for a fixed weight vector `(m_1,...,m_j)`,

`count(R) = |F|^j/|G| + (1/|G|) sum_{chi != 1} chi(-R) prod_i S_{chi,m_i}`.

If every nontrivial weighted character sum is at most `B`, the absolute error is at most `B^j` (up to the precise normalization already used in the report). This is the sound conditional content. It requires the weights to be nonzero modulo the relevant group order and the mixed character-sum bound to apply to each twisted character.

The subsequent conclusions need narrowing:

- This is a yield/asymptotic-cost statement for the **specified enumerate-and-test-residual sampler**, not a lower bound for batch polynomial solving, adaptive curve selection, all divisor constructions, or all projective-DG methods.
- “Jet/contact structure cannot change the yield” applies only to fixed profiles under the same random-input model and uniform character hypothesis. It does not cover adaptive profiles or a different relation distribution.
- The factor-base normalization must distinguish `|F| ~ 2L` from a sign-folded base of size about `L`.
- The Kohel–Shparlinski/Bombieri-type bound and its logarithmic factor are explicit unverified hypotheses here; no constant is supplied by the source pack.
- Above threshold, `Theta(p)` relation trials and quadratic sparse linear algebra make this sampler unattractive. Below threshold, absence of a proof is not evidence for or against a sparse attack.

### Preserved audit and exact gates

Retain the counting identity under `LEAD-ICE-decomposition-probability-audit`, not as a new DG mechanism.

1. **Proof gate:** derive the weighted identity with exact character normalization, state the weight/non-degeneracy hypotheses, and cite or assume the mixed-sum bound explicitly. Restrict the cost theorem to the displayed sampler. [pcc:unverified]
2. **Small exact control:** on a separately frozen curve with `|G| <= 2^14` and seed `20261217`, enumerate all tuples for small `j` and compare exact counts against the character formula for unit weights, tangent weights, and one nontrivial mixed-weight profile. Require exact agreement; any mismatch invalidates the implementation or formula until corrected.
3. **Larger diagnostic:** the report's interval, random-set, and dilated-interval controls may be retained only with exact enumeration/sample distinctions and precomputed Poisson or exact-count uncertainty. A `3 sigma` gate at `L >= 2^12` is not licensed by the theorem when the stated threshold is nearer `2^13.8` and the constant is unspecified.
4. **Positive-lead kill gate:** a 10% deviation is only a trigger to audit the distribution, not an exploit. Promotion requires a complete arbitrary-`Q` coordinate evaluator and a charged improvement after failed trials, relation verification, linear algebra, descent, memory, and scalar replay. Otherwise the route remains rejected as dominated and duplicate.

## Final outcome and mandatory positive-mechanism gate

There is no positive DG lead to rank. Preserve one shared lift obstruction (DG-1/GN C-1), one optional scoped moduli-family lemma without its cost extrapolation, and one conditional decomposition-counting audit (DG-3). None supplies scalar recovery.

Any future positive proposal must accept an arbitrary public `Q=(x_Q,y_Q)` without the fixture scalar, recover `k`, verify `[k]P=Q`, and charge every setup and online stage against same-target rho and the best relevant IC comparator. The recent algorithms in the prior-art pack must be described with their conditional/audit status. Geometric reformulation, a known-scalar toy, or a stage-yield identity is not enough.
