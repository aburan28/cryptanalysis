# Source review — GN

## Decision

**No arbitrary-target ECDLP mechanism survives.** C-1 survives only as a corrected coprime-splitting and field-degree obstruction. C-2 survives only as exact finite Fourier bookkeeping plus a conditional second-moment calculation under `LEAD-ICE-decomposition-probability-audit`; its claimed “Weil barrier = rho barrier” is false as stated. C-3's degree observations do not imply its elimination-cost lower bound, so that card does not survive as an ECDLP lower bound.

This review used only `MYTHOS_REPORT.md`, `prompts/COMMON.md`, `prompts/GN.md`, and the two supplied source packs. No experiments were run, no literature was browsed, and no PCC claims were created. Review judgments below are unverified analytical assessments, not verified ledger results. [pcc:unverified]

## Coverage and source-boundary check

The report contains three cards, C-1 through C-3, a state-of-the-art map, a ranking, and sources. It therefore does **not** meet `COMMON.md`'s literal minimum of five ideas. The correct remedy is not to pad the report with vacuous topology: none of the missing-card quota changes the zero-mechanism conclusion.

The report correctly rejects discrete-topology decoration and gives finite-field meanings to inverse systems and Fourier convergence. Its lift material must, however, be distinguished from the prior-art pack's anomalous-curve and point-counting records. C-2 belongs to the existing decomposition-probability audit, not a new lead. C-3 overlaps naive Semaev, digit presentations, and Coppersmith but does not prove a barrier for those families. [pcc:unverified]

The comparison baseline is also incomplete. `RANDOM_MATH_PRIOR_ART_20261218.md` expressly says that blanket “no index calculus beats rho” summaries are outdated after the December 2026 conditional or incompletely reviewed claims. Those claims are not thereby practical or validated, but they must be named when making literature-wide statements. Same-target rho remains the required practical comparator. [pcc:unverified]

## C-1 — completion access: retain only corrected algebraic obstructions

### What is sound

For good reduction and a fixed lift over `Z/p^k`, the reduction kernel `K_k` is a `p`-group. On any prime-to-`p` subgroup, in particular the target `r`-subgroup when `r != p`, multiplication by its order is invertible on `K_k`. The Hensel-lift correction constructs the unique homomorphic section on that subgroup. Consequently a homomorphic additive/logarithmic invariant valued in a group without `r`-torsion vanishes on the canonical section. The anomalous attack is the exceptional target setting `r = p`, with the usual trace-one positive control.

The Weil-pairing argument also gives a genuine **field-degree** constraint: rationality of all of `E[r^k]` forces `mu_{r^k}` into the field, so `r^k | p^{n_k}-1`. Under the stated LTE hypotheses, the multiplicative-order formula is the right form. The direct-system rank-one observation below the embedding degree is likewise sound.

### Required corrections

1. **`p | N` is not the exact failure set for the target section.** The section on the `r`-subgroup exists whenever `gcd(r,p)=1`, even if `p` divides the full group order `N`. If the whole group is used, `p | N` still does not by itself prove that no section exists. The relevant ECDLP exception is `r = p`, normally with `N = p` for Smart/Semaev/Satoh–Araki. [pcc:unverified]
2. **Splitting does not make every function of arbitrary lifted data base-point computable.** An arbitrary lift contains an independent kernel component. Coordinates of such a lift, or extra data about a canonical lift of the curve, are not determined by `(x(P),y(P))` merely because the prime-to-`p` section splits.
3. **Field size is not operation cost.** `p^{n_k}` is the size of the field, not a lower bound on field-arithmetic time. Representation and arithmetic are polynomial in `n_k log p`; the proved obstruction is exponential growth of `n_k` in `k`, not a cost of `p^{n_k}`.
4. **The proposed mutual-information null is unjustified.** Neither splitting nor the cocycle identity implies that a fixed-lift artifact has zero mutual information with the scalar. A nonzero sample statistic would not contradict Theorem A, and a zero statistic would not strengthen it.
5. **No universal tower-algorithm lower bound follows.** The theorem closes canonical-section/additive-homomorphism transfers and imposes field-degree floors. It does not cover nonlinear coordinate functions, pairings, non-group-compatible lifts, Xedni, PKM, or every possible tower algorithm.

### Preserved proof and experiment gates

Preserve one consolidated lift-obstruction record together with DG-1, not two independent leads.

- **Proof gate:** state the exact sequence and good-reduction hypotheses; prove the section on the prime-to-`p` subgroup; state the no-information corollary only for homomorphisms into `M` with `M[r]=0`; prove the Weil-pairing divisibility and LTE formula with exceptional small primes explicit. Leave local-ring elliptic group formalization open until that structure is actually available. [pcc:unverified]
- **Frozen implementation control:** retain seed `0xC1A0`, the report's non-anomalous curve sample, `k in {2,3}`, and the anomalous trace-one control. Check section reduction/order/homomorphism and the cocycle identity on `10^5` random pairs, and check the multiplicative-order formula exactly on the declared `(p,r)` sample. Support is 100% identity agreement. A failure triggers implementation/hypothesis audit; a bounded test cannot disprove or prove the theorem.
- **Attack kill gate:** kill any route whose only target-dependent step is `Q -> s(Q)` followed by an additive homomorphism with no `r`-torsion. Kill any claimed information advantage based on an arbitrary lift unless the extra kernel input and its computation are included. Delete the mutual-information test and the `p^{n_k}` time-cost assertion.

## C-2 — convolution mixing: retain exact identities, replace the regime theorem

The exact Fourier identities are useful and correct with consistent notation. If `B = max_{chi != 1}|sigma_F(chi)|`, Parseval gives
`|r_m(R)-|F|^m/|G|| <= B^{m-2}|F|` and
`sum_R (r_m(R)-|F|^m/|G|)^2 <= B^{2m-2}|F|`.
These are finite-group facts, not an attack.

The subsequent regime assertion is wrong. Relative second-moment control requires

`|F|^{2m-1} >> |G| B^{2m-2}`.

For `|G| ~ p` and the **assumed** interval bound `B <= c sqrt(p) log p`, this becomes, up to constants,

`|F| >> p^{m/(2m-1)} (log p)^{(2m-2)/(2m-1)}`.

For `m=2`, the threshold is about `p^{2/3}`, not `sqrt(p)`; it approaches `sqrt(p)` only as `m` grows. For the general-set bound `B <= c sqrt(p|A|)`, the same calculation is essentially vacuous until the base is dense. Thus “provable mixing requires `|F| >> sqrt(p)` for every `m`” and the slogan “Weil barrier = rho barrier” must be withdrawn. Nor does `|F|=p^{1/m}` imply `|F|^2 >= p` for `m>2`.

The mixed character-sum bound is an explicit unverified hypothesis, not a source-pack-certified theorem with constant `c <= 4`. Spectral flatness alone also does not imply Poisson-like decomposition counts: the error must be small relative to `|F|^m/|G|`. A spectral spike is not an exploit without a cheaply computable character and a charged relation sampler. H2 is therefore an empirical question only, not a preserved mechanism.

### Preserved proof and experiment gates

- **Scope:** retain under `LEAD-ICE-decomposition-probability-audit`, conditionally on a precisely cited mixed-sum bound. Do not claim a new lower bound on IC or a target-recovery algorithm. [pcc:unverified]
- **Exact identity control:** before any spectral interpretation, use a separately frozen toy curve with `|G| <= 2^14`, seed `0xC2A0`, several interval/random/adversarial bases, and `m in {2,3}`. Enumerate every character and every `R`, and compare both identities exactly. Any mismatch kills the implementation or derivation until corrected.
- **Sparse audit:** the report's larger curve sizes may be used only with a feasible charged algorithm. Exact `r_4` enumeration at the largest proposed base is not credible within the stated cap and must not be silently treated as measured. Report confidence intervals and exact count methods.
- **Interpretation kill gate:** a finite `3/10` curve screen cannot falsify an asymptotic universal conjecture. Treat it only as a screen. Kill any exploit promotion if no coordinate-only character/relation evaluator is supplied or if total relation collection, linear algebra, descent, memory, and verification do not beat the matched reference.

## C-3 — Zariski dichotomy: reject the cost theorem

D1 and D2 are elementary size/degree facts after adding the usual caveat that a nonzero defining equation sharing no component with `E` is required for the Bézout bound. D3 is a fiber-counting observation for a specified rational map, not a general lower bound on every definable factor base.

The main inference does not follow:

- Polynomial degree is not a field-operation lower bound. Sparse polynomials such as `x^H-1` and structured resultant systems can be represented and manipulated without generic dense-polynomial cost.
- A lower bound for one parametrization with `S=F_p` does not bound all parametrizations, membership certificates, or solvers.
- The claimed resultant degree `>= |F|^{m-1}2^{O(m)}` is not derived from D1–D3, and generic Bézout degree does not charge an actual elimination algorithm.
- The per-trial and total `Omega(p)` calculation therefore describes at most a separately defined dense resultant-chain model, not “F_p-algebraic relation search” generally.
- Circle quotients, Archimedean pullbacks, and product topology add no algorithm here. They cannot support the assertion that Coppersmith/digits are the only escape, especially given the newer conditional algorithms flagged in the prior-art pack.

The proposed scaling fit cannot rescue the theorem: a finite exponent over four `H` values neither proves nor refutes an asymptotic lower bound, and Solver C beating enumeration would not kill D1–D3. [pcc:unverified]

**Disposition:** reject C-3 as an ECDLP lower bound and as a new lead. D1/D2 may remain inline proof cleanup only; no standalone experiment or pursuit lane is justified.

## Final promotion requirements

No card currently supplies `f(E,P,x(Q),y(Q)) -> k` for arbitrary nonzero `Q`. Any future mechanism, as opposed to the two narrowed negative/audit records above, must provide that coordinate-only interface, verify `[k]P=Q`, and charge setup, online target work, failed trials, relation checks, linear algebra, descent, memory, and final replay. It must be paired on the same target with rho and the best relevant IC comparator, with the December 2026 claims labelled by their actual status. Known-scalar fixtures, spectral diagnostics, and bounded toy failures are not substitutes for these gates.
