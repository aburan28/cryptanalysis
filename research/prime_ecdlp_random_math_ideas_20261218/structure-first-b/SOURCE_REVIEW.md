# Source review — structure-first-b

## Decision

**No card survives as an ECDLP attack mechanism.** Only Card 1's bounded-degree coordinate-zero bound is ranked, after narrowing it to a pole-divisor theorem for the explicitly listed coordinate maps. Card 4 contains a sound coprime-order splitting lemma, but it is a known/duplicate negative control rather than a novel lead. Card 2's real-curve eliminant lower bound, Card 3's universal Kummer-cover barrier, and all claimed end-to-end advantages or obstructions beyond their restricted models are unsupported. [pcc:unverified]

This is an analytical source review only. No experiments were run, no external sources were browsed, no PCC claims were created, and the original report was not changed.

## Prompt and source-pack compliance

- The report supplies four cards plus an exhaustion argument, satisfying the formal fewer-than-ten option but not proving exhaustion. [pcc:unverified]
- The cards contain membership, decomposition, or lift validators, not an end-to-end arbitrary-target coordinate evaluator returning `k`. Such validators can support a proof card, but they do not establish a mechanism.
- The blanket statement “No prime-field index calculus beats this” is outdated as a literature summary under `RANDOM_MATH_PRIOR_ART_20261218.md`. The December 2026 claims remain conditional, criticized, incompletely reviewed, or practically unreachable, but they must be named separately. Likewise, Models A/B at `Theta(p)` are not established as the “honest best IC baseline.”
- Card 2 must respect the source pack's distinction between Shoup/structured-GGM lower bounds and coordinate-exploiting algorithms. A restricted generic-plus-membership-oracle theorem is not a prime-field ECDLP lower bound.
- Card 3 is adjacent to PKM's composed rational-map and smooth-subgroup factor bases and to `LEAD-ICP-pkm-tower-algebraic-oracle`. The exact mean is elementary bookkeeping, not a new decomposition oracle.
- Card 4 overlaps the established Semaev/Smart/Satoh–Araki anomalous-curve boundary and the non-anomalous lift rejection in structure-first-a. The source pack says the necessity of the anomalous condition is already remarked in that literature; no novelty case is supplied here.
- The atlas receipt is limited and its registry is marked changed/unreviewed. “I found no statement” is therefore not an exhaustive novelty claim.

## Ranked survivor

### Card 1, Theorem 1.1 only — bounded-degree zero sets on explicit coordinate maps

A rigorous narrow statement is available: for fixed rational functions `phi_j` on `E`, a nonzero composition `f(Phi)` has at most as many geometric zeros, counted by the relevant zero/pole convention, as the degree of its pole divisor. Total degree `D` gives the pole-degree bound `D*sum_j deg(phi_j)`, which implies a safe explicit bound of the report's stated loose form for multiples and translations. This is real algebraic proof work and has a coordinate membership evaluator. [pcc:unverified]

**Scope retained:** the listed finite family of polynomial conditions on coordinates of bounded multiples/translates. **Scope rejected:** a dichotomy for every coordinate-definable or Semaev factor base, the claimed membership-cost exponent, and any decomposition lower bound. The mathematical kill gate is an explicit `f,Phi` with nonzero composition and more zeros than the proved pole bound. The planted total identity and product-of-linear-factors tightness control are appropriate controls once poles and point multiplicities are handled exactly. [pcc:unverified]

Novelty is limited: this is an explicit Bézout/pole-divisor bound next to the cited qualitative definable-set and Lang–Weil prior art. It is not a new IC mechanism and earns no speedup ranking. [pcc:unverified]

No other card is ranked as a validated survivor. Card 4's exact algebra should be retained only as a shared known control; Cards 2 and 3 require new proof before their central lower bounds can be ranked.

## Card-by-card findings

### Card 1 — coordinate-definable factor bases

The main bound is salvageable through pole divisors, but several supplied justifications and consequences are incorrect or overbroad:

- The assertion that every `Phi`-fiber has at most two points because `x(P)=x(P')` is false for a coordinate `x∘[i]`, whose fiber can have order `2i^2`. A correct Bézout argument must track the degree of `E -> C`, intersection multiplicity, and poles rather than use that fiber claim. [pcc:unverified]
- The self-contained univariate degree bound is not valid as written. Multiplying a rational expression by a common `prod_i psi_i^(2D)` can add denominator-clearing degree; it does not in general leave a polynomial of degree at most `D*sum_i i^2`. The pole-divisor proof avoids this erroneous shortcut.
- “Every Semaev/Weil-descent factor base” is not shown to have the displayed form. Intervals, digits, non-algebraic labels, extension-field subspace conditions, and more general rational/symmetric conditions require separate treatment. Theorem 1.2 is qualitative prior art and does not supply cheap membership or decomposition.
- The claimed `p^(1/6)` membership bound does not fully charge degree `D`, evaluation strategy, or the number of coordinates. `F_f=E(F_p)` also does not by itself prove a general `n^2` lower bound for every continuation.

The frozen experiment is incompatible with one core-hour. There are 18 `(A,r,D)` settings; 10,000 polynomials per setting and exhaustive scanning of roughly one million `x` values entails about `1.8*10^11` curve/polynomial tests before controls and setup. That is not a smallest discriminating experiment.

**Disposition:** rank only the explicit pole-divisor bound. Reject the claimed design-space exhaustion and cost consequences. [pcc:unverified]

### Card 2 — decomposition barrier

Model A is a meaningful restricted-model research object, but the proof is not yet a rigorous adaptive lower bound. Theorem 2.2 mixes `N=|F|` with `ell=|L|`, the number hit so far. The birthday scale for the first repeated hit is governed by the factor-base size and the adaptive hit distribution; the corollary then substitutes one symbol for both. A valid theorem needs an exact expectation/probability statement, a transcript-based fresh-query definition, and a birthday bound valid for adaptive queries. It must also state exactly which known-log relations and auxiliary oracles are excluded.

Model B is substantially weaker than claimed:

- The displayed eliminant degree `2^(m-1)N^(m-1)` is asserted without a valid resultant-degree proof for the full system and all elimination orders.
- Even a correct output-polynomial degree does not automatically lower-bound every evaluation/root-selection algorithm by that degree. “The candidate set is materialized” must define exactly which coefficients or candidates are materialized and charge that representation.
- `N^2*m` is not a universal lower bound for solving every sparse relation matrix. It is a cost estimate for particular dense/sparse methods, not an algorithm-independent barrier.
- Consequently, the constants `4p`, `24p`, and `2^(m-1)m!p` and the claim that Model B is the best honest IC baseline must be withdrawn.

The generic simulation can test one reuse-and-coincide algorithm, not the real-curve eliminant proposition. Its planted control gives logs to a BSGS solver; that is acceptable only as a harness-side contrast, never as a coordinate-only attack. A finite average below a threshold cannot refute an asymptotic theorem unless the theorem's exact finite-domain quantifiers are supplied.

**Disposition:** unranked. Retain Model A as a proof obligation only; reject Model B's lower bound and all numerical conclusions. [pcc:unverified]

### Card 3 — multiplicative-subgroup factor bases

Proposition 3.1 is exact double counting, but it is not an algorithm. Proposition 3.2 is explicitly conditional and needs constants independent of `d`, careful treatment of signs/lifts and extraneous summation-polynomial roots, and a precise Deligne–Katz statement before the coverage threshold follows.

The sampler yields a bound for **that sampler**: at most `2^(m-1)` roots, each with approximately a `1/d` chance of subgroup membership. It does not prove that every point-finder requires `Omega(d)` operations. H3 is an interesting hypothesis but no lower-bound argument is supplied. The proposed `o(d)` algorithm exists only as the null; no Jacobian, CM-descent, or other mechanism is constructed. [pcc:unverified]

Under the report's own estimate, the concrete `m=3,d=sqrt(p)` method costs order `p log p` multiplications and approximately `sqrt(p)` relation storage, so it is dominated by same-target rho. Setup/enumeration of the factor base, relation verification, failed trials, final scalar verification, and the practical sparse-LA implementation must also be charged. A hypothetical `sqrt(d)` point-finder still leaves the report's own total above rho. There is no positive mechanism to advance.

The exact experiment is infeasible at its small-`d` end. For `d=32`, `|F_H|` is on the order of `p/d ≈ 31,250`; exact `N_3(R)` for all targets by multiset enumeration has order `|F_H|^3` work, incompatible with four core-hours and 2 GB. Coverage need not be Poisson merely because the mean is known, and a fitted exponent at three toy `d` values cannot settle the asymptotic H3.

**Disposition:** reject as a dominated PKM-adjacent factor-base mechanism. The exact mean may be kept as bookkeeping; H3 and N3 remain unproved hypotheses, not ranked lower-bound work. [pcc:unverified]

### Card 4 — canonical p-adic splitting

Theorems 4.1 and 4.2 have a sound abstract-group core. For a smooth reduction with kernel of `p`-power order and `gcd(n,p)=1`, the prime-to-`p` complement is canonical, the displayed CRT multiplier projects onto it, and arbitrary lift ambiguity lies in the formal-group kernel. Uniformity as an independently random lift varies is valid. [pcc:unverified]

The complexity and information claims go beyond that lemma:

- A deterministic Hensel or CM lift is computable and can be a hard function of the public input. The torsor decomposition does not show that every statistic of such lifts is independent of `k` or computationally useless; the input DLP instance already determines `k` information-theoretically.
- N4's claim that `lambda(T_P)` and `lambda(T_Q)` are unknown “over the rule's design” is false for an explicitly computable deterministic lift. Those values can be computed. What remains missing is an independent target equation that turns them into a cheaper scalar recovery; the report does not supply a general impossibility proof.
- Uniformity under independently randomized lift ambiguity tests one randomization model. It does not rule out nonlinear, correlated, precision-varying, or auxiliary-curve algorithms. Testing 20 functionals cannot establish the universal H4.

The anomalous control is the known exceptional mechanism. The non-anomalous uniformity experiment therefore serves as a sanity check for the splitting lemma, not as evidence for a universal no-go. The fallback search for an anomalous curve is also not a frozen public input until the exact prime, curve, and selection procedure are fixed.

**Disposition:** retain the abstract splitting/torsor lemma as a known shared negative control, unranked for novelty. Reject H4 as a universal p-adic transfer theorem. [pcc:unverified]

## Cost and baseline audit

- Use one-target rho on the same `Q` as the practical comparator and distinguish it from the conditional December 2026 IC claims. Neither Model A nor the report's straw Model B is automatically the best relevant IC baseline. [pcc:unverified]
- Card 1 is a mathematical size bound, not an end-to-end cost theorem. Membership, decomposition, failed trials, LA, and target recovery remain separate.
- Card 2's generic hit count cannot be transferred to real coordinates. Eliminant degree, root finding, candidate materialization, sparse LA, memory, and verification require actual algorithms and charged costs.
- Card 3 is dominated under its own concrete accounting even before missing setup and verification costs. A lower-cost hypothetical point-finder is not evidence of an improvement.
- Card 4's lift-operation count measures a construction, not the cost of a universal lower bound. No speedup follows.

## Mandatory gates before promotion

1. **Arbitrary-target evaluator:** any algorithmic revival must supply executable `f(E,P,x(Q),y(Q)) -> k` with no fixture scalar, known-log basis, or secret auxiliary data. Check every nonzero target on a small prime-order control curve and then fresh arbitrary targets; accept only exact `[k]P=Q`. Known-scalar fixture generation remains outside the online interval.
2. **Model fidelity:** state generic encodings, membership oracles, known-log relations, adaptivity, and coordinate access exactly. Do not transfer Model-A bounds to real curves or turn a sampler-specific cost into a universal point-finding bound.
3. **Fully charged comparison:** freeze setup and online intervals; include factor-base construction, elimination and root selection, every failed/timed-out trial, relation verification, LA, memory, target descent, and final scalar verification. Pair on the same `Q` with one-target rho and the best relevant IC record.
4. **Feasible support/kill gates:** fix every prime, curve, divisor, polynomial family, seed, and constructor before outcomes. Reduce exhaustive-count workloads to what the declared cap can actually execute. Use mathematical counterexamples for theorem kill gates and growing families for asymptotic falsification; a finite fit or a 20-functional search is not exhaustive.
5. **Novelty/dedup:** advance the existing decomposition-probability and PKM records where applicable. Keep Card 4 and structure-first-a's p-adic rejection as one known negative-control family, not independent new leads.

The sole ranked item is therefore **Card 1's narrow explicit zero-set bound**. Card 4 is sound known algebra; Cards 2 and 3 are unproved restricted-model hypotheses; no card is an attack survivor. [pcc:unverified]
