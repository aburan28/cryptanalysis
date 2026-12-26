# Source review — structure-first-a

## Decision

**No card survives as an ECDLP attack mechanism.** None supplies an end-to-end arbitrary-target coordinate evaluator that returns and verifies the scalar. Two narrowed mathematical statements are rankable as proof work: Card C's resultant degree bound and Card A's elementary decomposition-support bound. The report's stronger cost theorems, tightness predictions, and surface-lifting obstruction do not follow as written. [pcc:unverified]

This is an analytical source review only. No experiments were run, no external sources were browsed, no PCC claims were created, and the original report was not changed.

## Prompt and source-pack compliance

- The four-card format is permitted only because the report includes an exhaustion argument. Its rejected-idea list is useful, but it is not evidence that the mechanism space is exhausted.
- Every card has the seven requested headings, but the “evaluators” generally check a lemma or a planted fixture; they are not arbitrary-target scalar-recovery evaluators. That is acceptable only for a genuinely rigorous proof/lower-bound card, not for a claimed algorithm.
- The opening statement that the best prime-field IC is “super-rho” is stale as a literature summary. `RANDOM_MATH_PRIOR_ART_20261218.md` requires separate treatment of the December 2026 counting/tensor/theta claims, their external assumptions, criticism, and impractical crossovers. Rho remains the practical deployed-size comparator; the newer claims are not thereby validated practical baselines.
- Cards A and D overlap `LEAD-ICE-decomposition-probability-audit`: support, charged decomposition cost, and predictors are already an atlas family. Any future work should advance that record rather than create a duplicate lead.
- Card B is expressly in the existing Xedni/global-lift/elliptic-surface family identified in the prior-art pack. The pack also warns that JKSST is not an unconditional prohibition on every global or function-field lift.
- Card C must be compared with known automorphism/orbit rho work. The supplied packs do not establish novelty for the non-unit resultant bound, so “appears unstated” remains an unchecked literature assertion, not a novelty result.

## Ranked survivors

Only the exact statements below are ranked. The ranking does **not** endorse the surrounding attack claims, numerical asymptotics, or proposed experiments.

### 1. Card C, Lemma C1 only — resultant degree bound

This is a real algebraic lower-bound statement with a short proof. If an explicit degree-`d` endomorphism satisfies its characteristic quadratic and acts as a scalar of exact order `r >= 3` on the order-`n` subgroup, then the common modular root forces `n` to divide the resultant. Nonvanishing except for the imaginary-quadratic root-of-unity cases gives the stated norm bound. [pcc:unverified]

**Scope retained:** a necessary degree bound for an already specified rational endomorphism. **Scope rejected:** the claimed universal class-rho cost kill. The proof itself is the discriminating test; an explicit `E, alpha, d, T, n, r` violating either resultant divisibility or the norm inequality is the kill gate. A toy scan is only a correctness control and must enumerate every nonzero target on a small prime-order curve using coordinates, verify `alpha(X)=[lambda]X`, and independently check any recovered scalar by `[k]P=Q`.

Novelty remains unproved. This should be maintained as a scoped lemma, not promoted as a new rho mechanism.

### 2. Card A, Theorem A1 only — decomposition-support counting

For a fixed signed factor base, the number of `m`-multiset sums is at most `C(2B+m-1,m)`, so an independently uniform target lies in the support with probability at most `min(1,(2B)^m/(m!n))`. This is exact and representation-independent in the stated support sense. [pcc:unverified]

**Scope retained:** a support-size/probability bound for uniform queries. **Scope rejected:** Theorem A2 as a lower bound on “any decomposition IC,” the numerical oracle thresholds, and the claimed experimental confirmation of tightness. The mathematical kill gate is simply a fixed factor base and a multiset family whose distinct-sum count exceeds the binomial bound; no such issue is apparent in this elementary lemma.

There is no positive mechanism or speedup to rank. H_A and Card D remain unverified tightness questions under the existing decomposition-probability lead. [pcc:unverified]

## Card-by-card findings

### Card A — SCB

The support bound is sound, but the expected-cost theorem needs a restricted query model. The report defines arbitrary targets `R_j=[a_j]P+[b_j]Q` and then applies a uniform-target probability. Adaptive or coordinate-selected targets need not be uniform conditional on the transcript; an algorithm that can bias a query toward `mF'` has success probability greater than the uniform support fraction. A valid theorem must assume independent uniform queries, or prove a conditional bound for the actual adaptive distribution. [pcc:unverified]

The optimization also contains direct algebra errors:

- For `m=2` and `c_o >= 1`, minimizing `max(B,c_o n/(2B))` gives `sqrt(c_o n/2)`. For `c_o < 1`, the report's own `max(1,c_o)` leaves the bound unchanged. Thus `c_o=0.4` does not close the window. Against `0.886 sqrt(n)`, the threshold is approximately `c_o >= pi/2 = 1.5708`, not `0.4`.
- When the support bound is unsaturated, the `m=3` expression is `max(B,3c_o n/(4B^3))`, whose optimized scale is `(3c_o n/4)^(1/4)`, not the displayed one-third power. When `pmax=1`, the cost instead includes the saturated-query branch. The claimed general `m` exponent and the derived `c_o <= sqrt(B)` target therefore do not follow.
- Rank lower bounds do not repair the missing distributional hypothesis. At least one target-dependent equation and enough independent factor-base relations are needed, but each successful relation cannot be assigned the uniform success probability without the extra model.

The frozen experiment is not executable within its own cap. At `B=2^13`, exact enumeration of signed triple sums has order `(2B)^3/6` entries before deduplication, far beyond 1 GB and 10 minutes; even the signed pair table is approximately `2B^2` entries. Brute-force decomposition of 10,000 targets for `m=3` compounds the cost. The asymptotic H_A also is not killed by one finite interval below a constant-factor threshold; that rejects only the displayed finite support claim, unless a growing family with the required asymptotic is supplied.

**Disposition:** retain only Theorem A1. Withdraw Theorem A2 and all numerical consequences until a precise adaptive query model and piecewise optimization are supplied. [pcc:unverified]

### Card B — elliptic-surface lifting

Lemma B1 proves only that the Gram matrix of a fixed collection of sections is independent of the fiber at which specialization is later evaluated. It does **not** prove that the Gram matrix carries zero information about the specialization kernel or about `k`. The sections and surface are selected using the target fiber and target coordinates, so target dependence can enter through that selection even when the pairing formula itself has no `t_0` argument. [pcc:unverified]

The height inequality in B2 is a useful conditional consequence of a positive-definite pairing and the stated degree-height comparison. It is not a lower bound on the cost of finding kernel coefficients. Moreover, a known nonzero kernel vector `(c_1,c_2)` with `c_2` invertible modulo `n` reveals `k=-c_1/c_2` directly; the claimed need for a two-dimensional collision search is not explained. B3's generic meet-in-the-middle calculation is an upper bound for one search strategy, not a proof that no coordinate or lattice algorithm can do better.

The asserted `O(1)` Groebner construction of two sections is unsupported and is not an arbitrary-target algorithm. No executable section constructor, exact height implementation, or coordinate-only kernel solver is supplied. Testing whether a shortest kernel vector agrees with a shortest Gram vector on 200 planted instances cannot establish the universal ratio in H_B.

**Disposition:** reject as a duplicate Xedni/elliptic-surface lead and as an unproved universal obstruction. Retain only the narrow observation that fixed-section Gram data do not explicitly contain `t_0`. A survivor would require an arbitrary-target section constructor and a charged kernel/relation algorithm that beats the matched baseline. [pcc:unverified]

### Card C — non-unit endomorphism classes

The resultant argument is the strongest proof object in this batch, but the cost kill is not rigorous:

- Velu or square-root-Velu complexity is an upper-bound method for evaluating an isogeny, not a universal lower bound on every explicit degree-`d` endomorphism. A sparse closed-form rational map or a special scalar representation can have a different cost. The assertion `c_alpha >= log2(d)*5M` needs a proof over the allowed representation model. [pcc:unverified]
- The final substitution `phi(r)=r-1` holds only for prime `r`, while the claim is made for every `r >= 3`.
- Consequently, the statement that no algebraic class map can be net-positive “for any `r`” must be withdrawn. Lemma C1 still sharply constrains the degree, but degree alone does not prove the displayed evaluation-cost lower bound.

The proposed scan is not frozen constructively. A small Frobenius discriminant does not by itself supply the desired rational endomorphism, and a Velu isogeny becomes an endomorphism only after an explicit isomorphism from its codomain back to `E`. Those maps, the CM order, and rational-kernel conditions must be fixed before outcomes. Checking 100 random points is weaker than the required all-nonzero-target control curve.

**Disposition:** rank Lemma C1 only; reject the class-rho mechanism and universal cost kill. [pcc:unverified]

### Card D — additive-energy certification

The Fourier/Weil route is plausible proof work, but the report supplies a proof sketch rather than a rigorous constant-exact theorem. A completed proof must handle the `#E(F_p)` versus `p` factors, `R=O` and diagonal terms, poles of the rational functions, signs and multiplicity in `F_I`, small characteristics, and the precise Bombieri–Weil bound. Those details may be repairable, but they are part of the claimed theorem, not implementation minutiae.

The attacker's null is reversed. Excess additive energy creates collisions and **shrinks** the sumset, hurting decomposition coverage; unusually low energy would be the favorable surprise. The report itself concedes that the displayed high-energy null is not an attack. It therefore cannot be used to rank a positive mechanism.

The experiment's kill gate is inconsistent with H_D. At `B≈sqrt(p)`, H_D permits additive error `B^2 p^(1/4)=p^(5/4)`, while the normalization `B^4/p+2B^2` is only `O(p)`. Thus normalized `epsilon` may grow like `p^(1/4)` under H_D. Requiring `|epsilon|` to be within random-control spread would reject H_D, not confirm it.

The resource cap also fails at the most important sizes. For `p=2^24` and `B=p^(3/4)=2^18`, one pair-sum pass has `2^36` pairs before the 20 offsets and controls; this is incompatible with 4 GB and 30 minutes. The proposed upper-regime certification therefore is not tested by the stated experiment.

**Disposition:** unranked pending a complete theorem and a corrected, feasible protocol. No attack evaluator or charged improvement is present. [pcc:unverified]

## Cost and baseline audit

- Every claimed IC/rho comparison must distinguish the practical one-target rho baseline from the conditional December 2026 literature claims in the source pack. [pcc:unverified]
- Cards A and D charge toy enumeration memory/time but do not charge an end-to-end arbitrary-target attack. Their proof statements should not be assigned an online speedup.
- Card B omits a concrete charged surface/section construction and treats generic multi-DLP search as a lower bound. Setup, failed lifts, specialization, kernel search, verification, and target dependence remain unresolved.
- Card C's per-step comparison rests on an unproved evaluation-cost lower bound. Explicit endomorphism construction, canonical representative selection, failed walks, and recovery verification cannot repair that missing premise.
- A missing phase or unjustified lower bound makes the claimed speedup/no-go **unknown**, not zero-cost or proved.

## Mandatory gates before promotion

1. **Arbitrary-target evaluator:** for any algorithmic revival, provide executable `f(E,P,x(Q),y(Q)) -> k` with no fixture scalar, secret known-log basis, or unavailable generating endomorphism. Evaluate every nonzero target on a small prime-order control curve, then fresh arbitrary targets, and accept only exact `[k]P=Q`. Fixture construction from a known scalar remains outside the online interval.
2. **Exact proof scope:** separate uniform-query support bounds from adaptive algorithms, explicit endomorphism degree bounds from evaluation-cost bounds, and fixed-section height identities from kernel-search complexity. A bounded failed experiment is not a universal obstruction.
3. **Fully charged comparison:** freeze setup and target-dependent online intervals; include construction, all failed/timed-out trials, relation checks, memory, linear algebra, target descent, and scalar verification. Pair on the same `Q` with one-target rho and the best relevant IC record, preserving the audit status of the 2026 claims.
4. **Feasible support/kill gates:** publish exact inputs and constructors before outcomes, use random and planted controls, count all enumeration/storage, and choose gates that actually falsify the stated hypothesis. Kill on hidden scalar use, missing arbitrary-target recovery, an uncharged reduction to PDP/Xedni/multi-DLP, infeasible accounting, or failure against the fully charged baseline.

The report's only defensible priorities are therefore the **C1 resultant lemma** and the **A1 support lemma**, in that order. Everything else remains rejected or unranked. [pcc:unverified]
