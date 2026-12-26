# Source review — ag1

## Decision

**No card survives as an ECDLP mechanism.** The report is useful mainly as a set of negative research directions, but several stated obstructions are stronger than the supplied arguments justify. In particular, a failed analogy or an exponential-cost straw implementation is not a proof that every coordinate-built invariant, lift, surface, or Chow construction is unusable.

This is an analytical review only: no experiments were run, no sources were browsed, and no PCC claims were created. Specific corrections below follow from elementary algebra or direct comparison with the three supplied source packs.

## Mechanical coverage check

The card headings and coverage table were extracted mechanically and compared with `ARXIV_AG_20261217.md`. There are exactly **9 card headings and 9 table rows**, with matching order and no missing or duplicated IDs. Across ag1 and ag2, all **18 assigned IDs occur once** in their respective card sequences.

| # | arXiv ID | Coverage | Review disposition |
|---|---|---|---|
| 1 | 2612.25496 | exact ID/title | no-go not proved; stated constancy argument conflicts with its own class formula |
| 2 | 2612.25555 | exact ID/title | plausible rejection of the proposed toric analogy, but categorical/torus claims overreach |
| 3 | 2612.25799 | exact ID/title | concrete jet-divisor structure; dominated as stated; cost/no-go argument overreaches |
| 4 | 2612.26046 | exact ID/title | contains a false MOV/supersingularity assertion; universal cohomology no-go unsupported |
| 5 | 2612.26052 | exact ID/title | appropriate low-priority rejection of the presented family-level analogy, not a universal no-go |
| 6 | 2612.26097 | exact ID/title | contains a false assertion about rational 3-torsion on every ordinary j=0 reduction |
| 7 | 2612.26121 | exact ID/title | specialization is real structure but Xedni/PDP-dominated; lattice and cost claims unsupported |
| 8 | 2612.26207 | exact ID/title | coprime splitting is a useful negative lemma; duplicates ag2 card 11 |
| 9 | 2612.26214 | exact ID/title | ambient restriction is PDP-like; the stated relation-cost calculation assumes false surjectivity |

The report's “62 of 71 not transmitted” note is not a coverage defect for this assignment: the source pack and both reports define an 18-entry review slice. It should not be interpreted as a request to invent or review the other entries.

## Source and baseline corrections

1. **The blanket baseline is stale.** Ag1 says “Prime-field index calculus: no published method beats rho.” `RANDOM_MATH_PRIOR_ART_20261218.md` explicitly says that such statements are outdated as literature summaries because of the December 2026 sub-rho/subexponential claims. Those claims are conditional, incompletely reviewed, or have unreachable practical crossovers; they are not validated practical baselines. The correct wording is that rho remains the practical deployed-size bar, while the newer claims must be named and their status kept separate. PKM and the relevant current IC records remain structural comparators. [pcc:unverified]
2. **Source fidelity is generally good.** The nine paper ingredients agree with the supplied abstracts. Most additional theorems are explicitly from memory rather than the arXiv pack, so they cannot be presented as source-pack-verified facts.
3. **A missing bridge is not a universal impossibility theorem.** The shared lemmas often show only that a particular construction returns Q, a torsion translate, or a group-law relation. They do not rule out an algorithm that exploits coordinates nonlinearly or computes an otherwise useful invariant.
4. **The atlas labels need tightening.** Division-polynomial/torsion ideas should be compared with `LEAD-ICB-cofactor-torsion-quotients` as well as the digit lead. Surface/specialization ideas match the existing Xedni/global-lift records in the prior-art pack. Naive PDP failure (`KR-IC-401ebf`) does not rule out non-naive solvers.

## Assessment of the shared lemmas

- **L-TRANS:** For fixed d prime to n, translation by a d-th root does transport the polarization as described. This proves that the constructed functorial object is a translate/orbit determined by Q. It does **not** prove that no coordinate-built invariant can help solve ECDLP; “carries no information beyond Q” is a restatement of the input, not a complexity lower bound. Uses in cards 4 and 5 must therefore be narrowed. [pcc:unverified]
- **L-INTERP:** Interpolation lower bounds can rule out low-degree polynomial representations of the scalar map on large sets. They do not rule out membership tests, decomposition oracles, non-polynomial representations, or algorithms whose output is not a low-degree algebraic logarithm.
- **L-SPLIT:** The coprime-order splitting is the sound core. With multiplication by n invertible on the pro-p kernel, arbitrary additive logarithms kill the canonical prime-to-p complement. This blocks the stated lift-and-log ratio for non-anomalous curves, not every possible p-adic or nonlinear lift algorithm. The notation should distinguish #E(F_p) from the order of P when they differ.
- **L-SPEC:** A specialization preimage is a relation-finding problem, but “equivalent to multi-base DL,” the existence scale `n^(2/r)`, and the claim that no solver can beat generic DL are not established. For an index-n lattice of rank r, the usual determinant/Minkowski scale is `n^(1/r)` for a norm (with conventions for squared height stated separately), not automatically `n^(2/r)`.
- **L-AMB:** Restriction of a curve class gives a group-law relation, which is a useful deduction. “The only relation X contributes” and “ambient geometry never supplies a smoothness notion” do not follow. Each candidate still needs an explicit relation sampler and charged decomposition analysis.
- **L-TORUS:** The character/pairing gate is relevant, but it concerns homomorphisms to multiplicative or additive targets. It does not classify every possible computable group representation or coordinate-exploiting algorithm.

## Card-by-card findings

### 2612.25496 — tautological relation

The report's own formula `[Z_k] = k[Z_1] + (1-k)[Z_0] + ...` is quadratic in the integer k, directly contradicting the later null claim that every such pullback is constant in k. Also, `Z_k` and `Z_(k+n)` can be distinct characteristic-zero substacks while having the same condition modulo n on a fixed finite-field subgroup. The observation that their F_p-fibers partition the point pairs does not prove that no numerical invariant separates useful cycles. [pcc:unverified]

**Disposition:** no mechanism was extracted, but the proposed universal no-go is invalid as written. Retain only the narrow requirement for a cheap, coordinate-only membership/oracle construction; remove the claim that tautological identities necessarily evaluate to a zero polynomial in k.

### 2612.25555 — Cox-category HMS

The source supports toric HMS, not an elliptic-curve logarithm. Rejecting that direct analogy is reasonable. However, restriction of line bundles from a toric ambient missing Pic^0 does not imply that every derived restriction, Hom with a point sheaf, or associated construction is independent of Pic^0. Likewise, L-TORUS does not prove that the only possible group representations are pairings. The arbitrary “embedding degree <= 6-ish” cutoff is not a mathematical gate. [pcc:unverified]

**Disposition:** no advance; categorical-decoration duplicate of the pairing/torus obstruction, with overbroad language removed.

### 2612.25799 — functorial divisor rules

This is one of the few genuinely concrete constructions: on an elliptic curve, jet/Wronskian divisors are torsion-translate objects and are closely related to division polynomials. That makes the proposed route dominated by known torsion/division structure. But the claim that one needs `d >= n` “to see k” is false: for any permitted d, the support determines a d-th-root translate of Q, and recovering the original scalar from it is still ECDLP-hard. Large-degree cost is not the reason for the obstruction.

**Disposition:** structure-only, not a survivor. A survivor would need a new low-cost relation oracle, not merely computation of the torsion divisor.

### 2612.26046 — Lipman vanishing

The assertion that “MOV applies only if supersingular” is false. Ordinary elliptic curves can have small embedding degree and are equally subject to MOV/Frey–Rück when the subgroup divides the relevant multiplicative-group order. Supersingularity is sufficient in standard small-degree cases, not necessary. The claim that the only k-sensitive cohomology is the listed exponential-degree graph/divisor example is also unsupported.

**Disposition:** reject the presented analogy, but do not retain its global cohomology no-go or its pairing classification.

### 2612.26052 — Arakelov inequalities

The abstract concerns global Higgs/Arakelov inequalities and complex ball uniformization; no target-dependent finite-fiber algorithm follows. That is enough to reject this card at low priority. It is not enough to assert that every coordinate-built family has translation-invariant Arakelov data: that depends on the construction, and L-TRANS does not supply a general complexity theorem.

**Disposition:** narrow no-go for the stated analogy; no structure worth advancing.

### 2612.26097 — FJRW periods and L-values

For `p = 1 mod 3`, it is false that every ordinary j=0 reduction has `3 | #E(F_p)` or rational 3-torsion. For example, `E: y^2 = x^3 + 2` over `F_13` has 19 points. The automorphism speedup and small-embedding-degree exceptions must be stated per curve, not inferred from j=0 alone. The abstract's motivic/L-value identities still provide no arbitrary-target mechanism, and the formal-log objection to the particular lift analogy is sound. [pcc:unverified]

**Disposition:** no advance after correcting the CM/torsion statements; duplicate of the same lift obstruction as card 8.

### 2612.26121 — rational quartics and specialization

A computable specialization map from an MW/NS-type group to E(F_p) is actual mathematical structure, unlike the purely analytic analogies. It is nevertheless the existing Xedni/elliptic-surface and principal-divisor/PDP problem, not a new lead. The paper's infinite-order class statement does not supply a specialization kernel, a relation sampler, or a smoothness oracle.

The claimed `n^(2/r)` preimage scale, “cubic polynomial system” size, polytime computation of an explicit NS/MW basis, and strict rho lower bound are not established by the abstract or L-SPEC. Point counting alone does not in general provide explicit NS generators.

**Disposition:** highest structural relevance in this batch but **dominated and non-surviving**. Advance only if a new explicit family yields a coordinate-only kernel/relation algorithm with a nontrivial cost bound.

### 2612.26207 — strong Oort lifting

The paper addresses local lifting, including wild dihedral cases; it does not supply an ECDLP cover or additive character. The coprime splitting lemma correctly kills the report's specific non-anomalous lift-and-log quotient, with Smart/Semaev/Satoh–Araki as the exceptional anomalous mechanism. It does not prove that every lift-based or auxiliary-cover construction fails. [pcc:unverified]

**Disposition:** useful negative lemma only. This is a **duplicate** of ag2 card 11 and should be maintained as one shared obstruction, not two independent priorities.

### 2612.26214 — twisted Beauville–Voisin

The proposed Chow pushforward/restriction discussion leads back to group-law relations, not a decomposition method. However, the assertion that `H^0(X,D) -> H^0(E,D|_E)` is surjective is false in general; its kernel/cokernel involves cohomology of the ideal sheaf. Therefore the claimed complete-linear-system probability and `p * construction` relation cost are not justified. The prime-to-p CH_0(K3) statement also needs a precise citation and hypotheses rather than being used as an unqualified complexity argument.

**Disposition:** PDP/Xedni-dominated and non-surviving; cost paragraph must be withdrawn or rebuilt from an explicit surface and linear system.

## Duplicate and dominated mechanisms

- **One shared coprime-splitting record:** cards 6 and 8 here, plus ag2 card 11. These are not three independent leads.
- **One surface-specialization/ambient-divisor family:** cards 7 and 9, overlapping ag2 cards 10 and 18. Match the existing Xedni/global-lift and PDP records before further work.
- **Torsion/division relabeling:** card 3 is not a new decomposition method and should be checked against cofactor/torsion-quotient and digit-presentation leads.
- **Pairing/torus transfers:** cards 2 and 6 collapse to the known MOV/Frey–Rück gate when a homomorphic transfer is actually supplied.
- No card justifies a new entry that competes independently with PKM/APS, isogeny transport, same-field higher-genus embeddings, or the recent tensor/counting claims.

## Mandatory gates before any future survivor is promoted

1. **Exact arbitrary-target evaluator.** Provide executable `f(E,P,x(Q),y(Q)) -> k` with no access to the fixture scalar, a known-log basis, or a generating endomorphism unavailable from the coordinates. Evaluate every nonzero target on a small prime-order control curve, then fresh arbitrary targets. Accept a result only after exact `[k]P=Q` verification. Known-scalar constructions used to build a pencil, surface, or factor base are fixture generation and must remain outside the online interval. [pcc:unverified]
2. **Charged cost.** Freeze setup and target-dependent online intervals. Charge all coordinate-built surfaces/lifts, failed and timed-out trials, relation checks, memory, linear algebra, target descent, and recovery verification. Compare on the same Q with one-target rho and the best relevant IC record; mention the 2026 claims only with their conditional/audit status. A torsion-divisor computation, specialization identity, or stage probability is not an end-to-end result.
3. **Support and kill gates.** Support requires a complete arbitrary-target implementation plus a predeclared nontrivial success/cost bound. Kill on hidden scalar use, chance-level recovery, failure on arbitrary targets, a reduction to uncharged multi-base DL/PDP, or failure to beat the matched baseline after all costs. A bounded toy failure alone is not a universal no-go.

Since none of the nine cards has such an evaluator, **there are no survivors to rank by paper ID or expected speedup**. [pcc:unverified]
