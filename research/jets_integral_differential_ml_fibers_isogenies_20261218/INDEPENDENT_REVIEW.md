# Independent adversarial review of `MYTHOS_REPORT.md`

## Standing and scope

**Overall decision: REVISE BEFORE PROMOTION. No lead is acceptable verbatim.** L1 and L3 should be rejected in their present form; L2, L4, L5, L6, L7, and L8 require substantive revision. The report has a useful taxonomy and several correct local identities, but it also contains a wrong zero-sum rank claim, a wrong filtered-PDP cost formula, an inconsistent equivariant coordinate, an inconsistent 2-isogeny identity, an impossible E1 pairing rule, unsupported universal no-go language, and several statistically invalid or operationally incomplete gates. [pcc:unverified]

This was a read-only mathematical and source review. I did not run any cryptanalytic experiment, benchmark, proof, or PCC verification. All mathematical rederivations, corrections, predictions, proposed protocols, and assessments below are unexecuted assertions and are covered by **[pcc:unverified]**, including statements not individually tagged. Repository measurements quoted here remain producer-local **[pcc:unverified]**. I reviewed the two supplied source packs and the primary local records listed at the end. [pcc:unverified]

## 1. Dispositions

| Lead | Disposition | Reason |
|---|---|---|
| **L1 — Hensel jets in CRT-Xedni** | **REJECT as proposed** | The formal-group linearity observation is valid only with point-dependent tangent maps and does not supply rational-relation evidence. The source's 11/14 events are public modular relation hits, while its full-grid audit found zero exact rational relations. The proposed support gate is unlikely to be reachable, its dependence model is invalid, and “proof-level dominated” is not proved. |
| **L2 — discriminant rigidification** | **REVISE** | Saturation discards valid repeated-root decompositions, so this is not class P for the original relation set. The Rabinowitsch equation's degree is misstated, conormal differentiation is not a multiplicity classifier as written, and the experiment must charge lost natural yield and exceptional planted inputs. |
| **L3 — integral/zero sums on torsion cosets** | **REJECT as proposed** | A sum of translated rows lies in the span of the *complete translated orbit*, not necessarily in the span of the original rows. Thus the claimed provable zero incremental rank and the proposed rank comparison are wrong unless all translates are already included. The calibration kill inequality is reversed. |
| **L4 — large-prime matching** | **REVISE** | The heuristic birthday calculation is potentially useful, but it is not a proof of independent rank, a Shoup-lower-bound corollary with the stated exact ratio, or a complete cold cost. The assertion that no prime-field experiment exists is false in the local repository; a directly relevant December 14 experiment is omitted. |
| **L5 — learned PDP pre-filter** | **REVISE** | The filtered expected cost omits a factor \(1/s\). The fixed feature-cost threshold does not follow from the measured lift, the null hypotheses are not complementary, and “closes the ML family” is unsupported. |
| **L6 — complete/inert fibres and 2-descent** | **REVISE** | The explicit 2-isogeny and descent image are mostly correct, but \(s=y/x\) is not the stated negation-even FHJRV coordinate. Shape-blindness proves only total mean representation count for uniform targets in a fixed ambient group, not equal hit rate, rank, subgroup-restricted yield, or cost. Twist and 3-isogeny statements need tighter hypotheses. |
| **L7 — crater ascent** | **REVISE; reject the universal torsion-maximizing construction** | Injective transport is correct, but ascent does not guarantee useful full rational \(\ell^k\)-torsion or an FHJRV coordinate. The construction conflates full and cyclic torsion, omits necessary existence certificates and setup costs, and overstates class-wide propagation of a native-base attack. |
| **L8 — torsion flips across a 2-isogeny** | **REVISE** | The three square-class criteria are the strongest part of the report, but \(x+b/x=x'\circ\psi\) is inconsistent with L6's displayed map, “only” needs a function-field qualification, and E1's claimed `{trivial,G₂}` pair is impossible under the report's own criteria. |

No **ACCEPT** verdict is warranted: even L8, whose core square-class criteria are correct, is tied to an unimplementable experiment and contains an explicit formula error. [pcc:unverified]

## 2. Cross-cutting findings

### 2.1 The relevance gate is conditional, not a universal classification theorem

For fixed \(m\), \(B^m\approx m!p\), per-solve cost \(B^\theta\), and approximately \(B\) independent rows, the report's relation-stage expression

\[
m!B^{1+\theta},\qquad \theta<m/2-1
\]

is the correct heuristic exponent comparison before linear algebra. The additional \(B^2\lesssim p^{1/2}\) condition gives \(m\ge4\), and \(\theta=m-1\) gives \((m!)^2p\). These are useful model calculations, not lower bounds on arbitrary index calculus. [pcc:unverified]

The sentence “a lead that does not lower \(\theta\) [is only] a constant factor” is false even within the report. L4 changes relation combination and birthday matching and claims a polynomial improvement from \((m!)^2p\) to \(\sqrt{2Bp}\) without changing the plain solver's \(\theta\). A mechanism can change attempt count, reusable precomputation, relation weight, large-prime graph, memory, or linear algebra rather than the per-solve exponent. The gate must be restricted to pipelines retaining the plain PDP relation-generation model. Also, \(m!\), \(\ell^{m-1}\), and orbit-recovery factors are constants only when \(m\) and \(\ell\) are fixed. [pcc:unverified]

Sparse linear algebra cannot merely be appended as an afterthought: the report elsewhere proposes rows of weight \(2m\), large-prime auxiliary columns, translated sums, and orbit recovery. Each changes sparsity, rank attainment, filtering, and memory. A complete gate must use cold time or a fully specified operation model, including setup, rejected probes, matching, storage, LA, descent, and verification. [pcc:unverified]

### 2.2 Shape-blindness is narrower than the report repeatedly assumes

The Farey/a–b source proves `[pcc:unverified]` the exact identity

\[
\sum_{R\in G}r_F(R)=\binom{|F|+m-1}{m}
\]

for every labelled factor base \(F\) of a fixed size in a fixed finite group. Hence the *total mean number of representations* is base-shape independent for uniform targets over that same group. It does not prove equality of \(P(r_F(R)\ge1)\), first-hit yield, per-target variance, independent rank, relation cost, or yield for targets uniform over a subgroup or image. The Farey report itself measures small differences in \(P(r\ge1)\) and warns against binomial error bars for deterministic base comparisons. [pcc:unverified]

Consequently, §3's blanket “native base … yield per base size unchanged” must be replaced by “total mean representation count is unchanged under the fixed-group uniform-target hypothesis; all other yield notions require measurement.” This correction affects L6, L7, E1, and E2. Restricting a base to \(\operatorname{im}\psi\) while also restricting targets to that index-two image changes the ambient group and can change first-hit yield; projecting away torsion is a different experiment from solving exact full-group equations. The 14–23× hit-rate changes in the local isogeny-pullback experiment are not contradictions of the total-sum identity; they demonstrate why “yield” must be defined. [pcc:unverified]

### 2.3 Transport is exact only for the same labelled base

The statement that an injective additive map preserves indices, multiplicities, target coefficient pairs, informativeness, and relation-matrix rank is correct. The source Lean proof covers additive transport, not the elliptic injectivity application or solver cost. A newly selected native codomain base is outside that theorem. [pcc:unverified]

The table entry saying that a transported non-interval base gives “Nothing” and that the solver “cannot exploit \(E'\) structure” is too strong. Relation content is invariant, but the target-native equations, torsion action on an orbit-closed transported base, monomial support, and F4 behavior can still differ. Conversely, a sub-enumeration attack using a *native interval* on one curve does not automatically become an equally cheap attack on every isogenous curve: interval membership and the native base are not transported by Vélu maps. Class-wide propagation requires an explicit constructed chain, a reproducible native base and membership evaluator on the destination, and all setup charges. [pcc:unverified]

### 2.4 Most proposed “null proofs” and CI gates do not establish nulls

A confidence interval containing 1 is failure to reject a difference, not evidence of equivalence. This affects L5, L6, L7, E1, and E2. Equivalence requires a frozen nontrivial margin, adequate power, paired sampling, and an interval lying wholly inside that margin. Repeated targets and rerandomized lifts within one curve or target are clustered observations, not independent replicates. Multiplicity across curves, sizes, features, and arms needs a declared correction or a single primary endpoint. [pcc:unverified]

Planted rows test equation/recovery correctness, not natural yield. A support gate that cannot be reached under the frozen natural distribution makes a study infeasible, not negative. CPU caps must be justified by an implementation and workload estimate; a timeout is not a mathematical kill. These distinctions are especially important for L1's demand for 30 rational relations and E1/E2's demands for 100 natural rows per arm. [pcc:unverified]

## 3. Lead-by-lead review

### L1 — First-order Hensel jets as a lift filter

**Construction and formula.** For a fixed nonsingular reduction and smooth points over \(\mathbf Z/p^2\), the reduction kernel is indeed one-dimensional and formal-group linearization gives a first-order residual. The correct deformation statement is schematically

\[
\delta K=\sum_i a_i L_{P_i}(\delta_i)-L_R(\delta_R),
\]

where \(L_{P_i}\) is the derivative of the relevant group operation at the specified lifted point. Writing one undecorated \(\omega(\delta_i)\) suppresses the basepoint and branch hypotheses. It is not a conormal equation and does not give archimedean rationality. The target lift should normally be fixed, making \(\delta_R=0\), rather than silently rerandomized. [pcc:unverified]

The source report materially weakens the motivational reading: 11/14 is the number of *public modular relation hits* on which jet lookup selected exact rational residual depth two. The independent full-grid audit found **zero exact rational relations**. The jet stage cost 0.0164 s versus 0.0015 s for ordinary probes. Thus the inventory supplies a correct negative component-cost result and no positive evidence that depth two enriches genuine rational relations. The integral-chord source's two rational relations concern a restricted \(U+2V=O\), integral-\(a_1,a_2\), centered-lift policy, not arbitrary rational relations among arbitrary Hensel lifts. [pcc:unverified]

**Cost/no-go.** JKSST height growth is a strong obstruction and prior-art argument, but “expected successes tend to zero,” “rank computation super-polynomial,” and “proof-level dominated” are not established for this new randomized-lift algorithm. The claimed \(m\log p\) field operations conflates bit complexity with field operations, and the source's 28 `[q]` propagations were spread over its 14-hit jet panel, not a justified per-lift or per-target asymptotic. Retain the negative component measurement; remove the proof-level language unless a precise theorem is supplied. [pcc:unverified]

**Experiment.** Sixteen lift rerandomizations within one target are dependent. A chi-squared test across them without target-level clustering is invalid, and variation of depth-two frequency under rerandomization is predicted by the construction rather than an independent kill criterion. Invariance of the restricted chord/monic count does not prove invariance of all rational relations. Mutual information near zero with sparse binary rationality outcomes needs a clustered equivalence design and a prespecified estimand; a bootstrap CI is not a method by itself. The requirement for at least 30 rational relations across panels that include regimes with prior zero-yield cells is not supported by a power calculation. [pcc:unverified]

**Required disposition.** Reject this as a cryptanalytic lead. Preserve only the formal-group deformation lemma and the already measured negative cost result. A future calibration must use a fresh preregistered panel, define “depth two” independently of the old selector, use the restricted chord test only as a scoped proxy, and avoid claiming a universal Xedni no-go. [pcc:unverified]

### L2 — Conormal/discriminant rigidification

**Construction.** The identity

\[
V(I+\langle t\Delta-1\rangle)=V(I)\setminus V(\Delta)
\]

is correct, including on rational points with \(t=\Delta^{-1}\). But the saturated system represents only squarefree decompositions. Valid rows with repeated \(x_i\) are removed, so the construction is not a presentation of the same relation set and class P is inaccurate unless the problem is explicitly redefined and the lost yield is charged. “Measure zero” should be “lower-dimensional, with \(O(B^{m-1})\) tuples under the stated finite-base model,” not a measure-theoretic finite-field claim. [pcc:unverified]

Adding \(\partial\widetilde S/\partial e_i\) does not by itself “classify multiplicities.” Ramification of the roots-to-elementary-symmetric map involves the Jacobian of that map and the stabilizer of the permutation action. Derivatives of one summation equation can impose additional critical-point conditions and change the variety. A precise conormal module or Jacobian-rank computation is required before these equations enter an experiment. [pcc:unverified]

**Degree and cost.** The discriminant of a degree-\(m\) polynomial has ordinary total degree at most \(2m-2\) in its elementary symmetric coefficients, but \(t\Delta-1\) has total degree at most \(2m-1\). The report's degree statement is off by one. The Macaulay-column ratio \((D+m+1)/(m+1)\) is valid only for one particular convention using monomials of degree at most \(D\); homogeneous-degree columns give a different ratio. Neither ratio is a general F4 width prediction. [pcc:unverified]

The \(1/B\) fraction heuristic bounds natural repeated-root incidence, not solver degree or matrix width. A low-dimensional component can affect elimination disproportionately, so the simpler explanation is not a proof that saturation cannot matter. [pcc:unverified]

**Experiment.** Use squarefree planted witnesses explicitly; otherwise the 95% recovery support gate can conflict with the construction. Compare raw, symmetrized, and saturated arms on identical natural targets, charge all setup and root recovery, and report lost repeated-root rows separately. Use curve/target-clustered intervals and declare the primary cell rather than “all \(|V|\)” without multiplicity handling. End-to-end rank and yield are required, not just F4 degree and width. [pcc:unverified]

**Required disposition.** Revise to a scoped “squarefree PDP saturation” experiment. It can remain a useful solver diagnostic, but not a proof-only collapse or a same-relation-set presentation until the exceptional rows are accounted for. [pcc:unverified]

### L3 — Integral/zero-sum structure over torsion cosets

**Central rank claim is wrong as written.** Let \(\rho_{R+T}\) denote translated rows. The zero-sum row

\[
\sigma_R=\sum_{T\in K}\rho_{R+T}
\]

lies in

\[
\operatorname{span}\{\rho_{R+T}:T\in K\},
\]

not necessarily in \(\operatorname{span}\{\rho_R\}\) or in the span of an arbitrary initial row set. Therefore

\[
\operatorname{rank}(\mathcal R\cup\{\sigma_R\})=\operatorname{rank}(\mathcal R)
\]

is not a provable statement unless \(\mathcal R\) already contains the complete translated orbits or another spanning hypothesis is supplied. If the experiment includes all translates, the conclusion is tautological; if it includes only one row per orbit, the summed row can add rank. The cost of obtaining it through \(\ell\) independent PDP solves is real, but “adds zero rank” does not follow. [pcc:unverified]

Projection to the prime-order subgroup removes the torsion contribution to the target, but it does not place the translated base-point rows in the span of the original row. Rank conservation for an injective map applied to an exactly transported labelled base is a different theorem. [pcc:unverified]

**Integral distinction.** The \(K\)-invariant rational-function observation is valid away from poles for a separable rational quotient. It does not imply an integral attack on ECDLP. Dense ANF measurements on selected ECC2K-130 functions are bounded negative evidence, not a universal proof that \(x([k]P)\) lacks every useful low-degree or division-property structure. FHJRV's anti-equivariant coordinate is also not “exactly a signed zero-sum”; it is a coordinate transformation with a specified translation character. The report correctly distinguishes integer integrality in the Xedni chord filter from integral/cube distinguishers, and correctly warns that SHA-3 permutation zero sums are not hash attacks. [pcc:unverified]

**Experiment and reversed kill.** The proposed rank comparison tests the wrong span. It should compare

\[
\operatorname{span}(\mathcal R\cup\mathcal R^K)
\quad\text{with}\quad
\operatorname{span}(\mathcal R\cup\{\sigma_R\})
\]

and separately measure incremental rank relative to the actually supplied initial rows, natural yield, and cost. The calibration instruction “kill if \(|observed/predicted-1|<0.05\)” kills the model when prediction and observation agree within five percent. If the intent is to reject a yield predictor, the inequality must be reversed and accompanied by an equivalence/power rule; if the intent is to kill the attack when support predicts yield accurately, the rationale must be stated rather than called a calibration test. [pcc:unverified]

**Required disposition.** Reject the claimed no-go and experiment. Replace them with the elementary orbit-span lemma, which is a transport/linear-combination fact and needs no 2,000-row experiment. Any remaining attack hypothesis must show that zero sums produce independent useful rows more cheaply than obtaining the constituent PDP rows. [pcc:unverified]

### L4 — Differential/large-prime matching

**What is correct.** Matched partial relations eliminate the shared large-prime unknown and give valid rows. Under a uniform-partial heuristic, \(n\) partials over \(C=|V_2|\) large-prime values give approximately \(n^2/(2C)\) collisions when \(n/C\) is small. With \(B^m\approx m!p\), an enumeration of the small-base tuples yields roughly \(m!C\) partials, and the report's formal optimization at \(C\approx p\) gives the heuristic time scale \(\sqrt{2Bp}\). The displayed \(S_3\) discriminant is also correct: for short Weierstrass \(y^2=f(x)\),

\[
\operatorname{Disc}_{x_3}S_3(x_1,x_2,x_3)=16f(x_1)f(x_2),
\]

so it is automatically a square in the polynomial ring. The source pack's statement that \(S_{m+1}\) has per-variable degree \(2^{m-2}\) is the typo; the report's \(2^{m-1}\) is correct for \(m\) summands plus the target. [pcc:unverified]

**What is not proved.** Birthday collisions are not automatically \(B\) independent base rows. Rows contain two target coefficient pairs and up to \(2m\) base legs; repeated large primes, degenerate legs, target dependencies, cycles, and LA fill affect rank. The exact expression \(n-\#\text{distinct }L\) is a component/cycle count under additional graph assumptions, not an independent-rank theorem. Sorting/hash matching, storage of \(n=O(\sqrt{Bp})\) partials, large-prime membership setup, row weight, filtering, LA, and descent are missing from the asymptotic total. A large \(V_2\) is affordable only with a genuinely cheap algebraic membership test; materializing it can erase the claimed gain. [pcc:unverified]

Shoup's generic-group lower bound applies only to the genuinely generic-group instantiation, not automatically to the proposed algebraic-membership/F4 variant; it is an asymptotic probabilistic statement, not a proof that every finite implementation has LP/rho ratio at least \(\sqrt{2B}\). The report also omits the rho prefactor it previously quoted. Thus “provably dominated” and “LP/rho < 1 would falsify the generic argument” must be weakened. A 24-bit experiment cannot falsify Shoup. It can falsify the explicit heuristic cost model or implementation prediction. [pcc:unverified]

**Coverage failure and baseline.** The claim “No prime-field experiment exists in the inventory” is not sustainable against the local repository. `research/prime_field_large_prime_residual_20261214/REPORT.md` directly studies prime-field residual large primes. It reports 19–21× more 1LP rows at some rungs, but the LP arms overall attain only 0.001–0.104× baseline independent rank per charged operation; it identifies probe count and auxiliary elimination as the obstruction [pcc:unverified]. Its oracle is meet-in-the-middle rather than F4, so it does not refute every PKM variant, but it is a mandatory prior baseline and mechanism warning. The report's own source inventory missed a highly relevant negative result. [pcc:unverified]

**Experiment.** A fair revision must include the December 14 full/1LP pipeline or explain the exact oracle mismatch, use natural rather than only planted partials, match large-prime signs rather than only \(x_L\) unless both signs are handled, oversample until certified independent rank \(B\), and charge memory and matching. The tested \(C\in\{B,8B,64B\}\) is far from the asymptotic optimizer \(C\approx p\), so it cannot validate the claimed optimum. The primary endpoint should be independent rank per cold charged operation and full target recovery, not collision count. [pcc:unverified]

**Required disposition.** Revise to a conditional large-prime mechanism with a heuristic cost model and a prior-art baseline. Remove the generic-proof and exact-ratio language. [pcc:unverified]

### L5 — Learned PDP pre-filter

**Cost formula is wrong.** Let \(q\) be the unconditional decomposition probability, \(s\) the selection rate, and \(q_s\) the conditional success probability among selected candidates. With feature cost \(c_f\) per candidate and solve cost \(c_s\) per selected candidate, the expected cost per relation is

\[
\frac{c_f+s c_s}{s q_s},
\]

not \((c_f+s c_s)/q_s\). Plain PDP costs \(c_s/q\). If \(L=q_s/q\) is the lift, the speedup `[pcc:unverified]` is

\[
\frac{sL}{s+c_f/c_s}.
\]

Hence a necessary and sufficient condition for an online gain under this independence model is

\[
c_f/c_s < s(L-1),
\]

not a universal \(c_f/c_s\le0.05\). At top-decile selection \(s=0.1\), for example, lift \(L=1.1\) requires feature cost below \(0.01c_s\); the proposed 0.05 threshold would still lose. The perfect zero-cost oracle recovers the stated maximum factor \(1/q\approx m!\), but only after using the correct formula. Training, label acquisition, model selection, failed probes, and amortization across curves also need an explicit accounting boundary. [pcc:unverified]

**Hypotheses and validation.** Top-decile lift, AUC, and Brier score measure different things. AUC \(=0.5\) plus Brier equality to a constant predictor is not the complement of top-decile lift \(>1\), and a Brier-calibrated model can still rerank the top tail usefully. The planted \(x\bmod7\) leak is a pipeline sanity check, not a power calculation for a small top-decile effect. The study must state whether \(10^5\) labels are total or per curve and show expected positive counts in each holdout. [pcc:unverified]

Curve-disjoint splitting is necessary but not obviously “family-disjoint”: isogeny-class or other family grouping must match the declared generalization unit. The x-disjoint null must be reconciled with the main split rather than introduced as a second, incompatible partition. The local shared ML contract also calls for matched acquisition, classical baselines, multiple-testing correction, and label shuffles; the report implements only part of that contract. “Pohlig–Hellman-free structured check” is undefined. [pcc:unverified]

**Claimed closure.** A single feature family at \(m=3\), \(|V|=64\), 24 bits cannot “close the ML family.” It can reject this pre-filter protocol under a powered equivalence gate. It says nothing universal about learned solver scheduling, invariant selection, relation merging, or other feature classes. Weak-class screening by SEA is a correct practical comparison but is a different task. [pcc:unverified]

**Required disposition.** Revise the cost model and make cold end-to-end relation cost the primary endpoint. Keep AUC/Brier as diagnostics, define a minimum useful lift from the measured cost ratio, and replace “closes the family” with a scoped disposition. [pcc:unverified]

### L6 — Fibre predicates and the 2-descent character

**Correct formulas.** For

\[
E:y^2=x(x^2+ax+b),\qquad T=(0,0),
\]

the displayed quotient

\[
E':Y^2=X(X^2-2aX+(a^2-4b)),\qquad
X=\frac{y^2}{x^2}=x+a+\frac bx,\qquad
Y=\frac{y(b-x^2)}{x^2}
\]

is the standard normalized 2-isogeny. Away from \(X=0\), nonzero image points have square \(X\), and \((0,0)\) lies in the image exactly when \(a^2-4b\) is square. A rational-kernel isogeny fibre over a rational image point is complete; otherwise it is empty. Partial fibres require a non-Galois rational-point kernel situation, possible for degree at least three. These statements need the nonsingularity conditions \(b(a^2-4b)\ne0\) and the special point treatment. [pcc:unverified]

**Equivariant-coordinate error.** If \(s=\sqrt X=y/x\), then

\[
s(P+T)=-s(P),\qquad s(-P)=-s(P).
\]

Thus \(s\) is odd under negation, not the degree-two *negation-even* coordinate described in the torsion source pack. It cannot be identified verbatim with the FHJRV coordinate whose generic four-point translation/negation orbit is separated. L8's Möbius coordinate

\[
\phi(P)=\frac{x-\sqrt b}{x+\sqrt b}
\]

is \(x\)-only, negation-even, and satisfies \(\phi(P+T)=-\phi(P)\); that is the appropriate construction when \(b\) is square. L6 and L8 currently use two incompatible coordinates without acknowledging the distinction. [pcc:unverified]

**Yield and evaluator.** The total mean representation identity applies for uniform targets over one fixed group. It does not prove H1 for base and target restrictions to \(\operatorname{im}\psi\), for first-hit yield, or for independent rank. “PDP on \(E'\) with base restricted to \(\operatorname{im}\psi\)” must specify whether equations are exact in \(E'(\mathbf F_p)\) or projected to the order-\(r\) subgroup, how targets are sampled, and how base points outside the image are projected. Those are different distributions. A Legendre symbol per candidate also has rejection/setup cost when constructing a fixed-size image base. [pcc:unverified]

The claim that all complete-fibre points share “the G-logarithm” is meaningful only after projection or on the prime-order subgroup; \(P+T\) need not lie in \(G\). Orbit factors bound representative counts, not F4 time. The statement that inert fibres impose no cost requires an explicit dual transport and base-generation ledger. [pcc:unverified]

**Twist and degree-three qualifications.** The Frobenius derivation \(2\sum_{twist}P_j=O\) is correct for points in the quadratic-twist \((-1)\)-eigenspace. Calling all such mixed solutions “negligible” is not a proof: structured factor bases can deliberately create twist-pair sums, and exceptional 2-torsion conditions must be filtered rather than assumed away. A degree-three isogeny with no rational kernel point and \(3\nmid N\) is injective on equal finite rational groups and hence bijective; this is a valid construction, but native-base mean, hit rate, and solver cost still require separate comparisons. [pcc:unverified]

**Experiment.** Replace the H1 CI-includes-1 kill with exact total-count checks where applicable and powered equivalence tests for first-hit yield. Include same labelled transported base, size-matched native random base within the same target group, and image-restricted base as three distinct arms. Report target law, projection, rejected base candidates, independent rank, and cold cost. [pcc:unverified]

**Required disposition.** Revise substantially. Retain the descent formulas and complete/inert distinction; remove the incorrect coordinate identification and universal shape-blindness interpretation. [pcc:unverified]

### L7 — Crater ascent as a symmetry-target transport

**Transport and cost.** If \(\gcd(\deg\Psi,r)=1\), then \(\Psi\) is injective on the order-\(r\) subgroup and preserves its logarithms. This condition is sufficient, not necessary; kernel intersection is the general criterion. Once an explicit chain is available, fixed small-degree Vélu evaluation is a constant-factor overhead relative to a growing PDP solve. The local 2-isogeny experiment supports identical group work plus map overhead for its BSGS route, not a universal solver theorem. [pcc:unverified]

**Torsion construction is overclaimed.** The notation \(E_c[\ell^k]\subset E_c(\mathbf F_p)\) means full rational \(\ell^k\)-torsion. Full rational \(\ell^k\)-torsion requires \(\ell^{2k}\mid N\) and, by the Weil pairing, \(\ell^k\mid p-1\), in addition to the relevant Frobenius/endomorphism condition; it is not guaranteed by small \(\ell\mid h\) or by reaching a crater. FHJRV's cyclic translation symmetry does not require full \(\ell^k\)-torsion. The construction must not infer a larger usable symmetry group merely from ascent. [pcc:unverified]

For the proposed \(N=4r\) or \(8r\) panels, full \(E[4]\) is impossible because \(16\mid N\) would be necessary; only full \(E[2]\) can be at issue. Likewise, \(3\mid h\) supplies a rational point of order three but does not supply full rational 3-torsion. Every selected crater must carry an explicit certificate for the actual rational torsion and compatible equivariant coordinate used by the solver. “Maximal” must be defined over the chosen volcano and level \(k\), not assumed to mean cryptanalytically useful. [pcc:unverified]

**Missing setup and baseline distinctions.** Mapping only \(P,Q\) is not the full setup for every arm. A transported-base arm maps the entire labelled base; a native-base arm constructs a new base; locating the volcano, choosing vertical kernels, constructing maps, and validating exceptional fibres are cold setup costs. These may be amortized only under a declared multi-target model. The source's ECC2K-130 and M83 records explicitly show that construction/atlas work can dominate. [pcc:unverified]

The orbit ratios are representative-count bounds, not upper bounds on runtime. Native floor and native crater bases are not related by the transport gate. The experiment must specify equal target laws and whether the primary comparison is total mean count, first-hit yield, or independent rank. [pcc:unverified]

**Experiment.** Thirty classes with several arms and 100 natural rows per arm cannot be declared feasible without an implementation of the relevant FHJRV invariant systems and orbit recovery. Wrong-map controls should be deterministic algebraic mutations with a known failing identity; a “non-injective” map can still transport some subgroup targets correctly, so “must fail verification” is too strong unless a kernel-colliding target is constructed. Cluster intervals by isogeny class and freeze one primary endpoint. [pcc:unverified]

**Required disposition.** Revise to a certificate-first experiment: construct the chain and destination torsion/coordinate before timing, or declare the class ineligible. Reject the universal crater-maximization rationale, but retain the standard injective transport lemma and the scoped destination-solver question. [pcc:unverified]

### L8 — Exact torsion packaging flips across a 2-isogeny

**Correct square-class criteria.** With the same \(E,E'\) as in L6:

1. \(E\) has full rational 2-torsion iff \(a^2-4b\) is square;
2. \(E'\) has full rational 2-torsion iff \(b\) is square, since its second quadratic has discriminant \(16b\);
3. \(E\) has the stated Montgomery/negation-even degree-two coordinate at \(T\) iff \(b\) is square.

The displayed \(\phi=(x-\sqrt b)/(x+\sqrt b)\) satisfies the claimed anti-equivariance under \(x(P+T)=b/x\). Odd-degree isogenies preserve rational \(E[2]\); a 2-isogeny can change full level structure and the available packaging. These are appropriate short Lean targets with nonsingularity and denominator hypotheses. [pcc:unverified]

**Explicit inconsistency.** L8 says \(x+b/x=x'\circ\psi\), but L6's displayed map gives

\[
x'\circ\psi=\frac{y^2}{x^2}=x+a+\frac bx.
\]

The \(+a\) is missing. One may normalize the quotient by a translation, but then the descent equation and all formulas must use that normalization consistently. “The only degree-2 invariant” should be proved via the degree-two invariant function field: any degree-two invariant generator is a Möbius transform of the quotient coordinate, not literally equal to one fixed formula. [pcc:unverified]

**Degree qualifications.** Per-variable degree \(2^{m-1}\) is correct for Weierstrass-\(x\) \(S_{m+1}\) with \(m\) summands plus a target. It is not an invariant under arbitrary coordinates, as the report's own raw-Hessian degree inflation shows. Pullback degree \(2^{m-1}\deg\psi\) is a generic upper bound after denominator clearing, subject to cancellation and exceptional components, not an unconditional exact degree. Term counts and ideal-degree quotients do not imply F4 speedups. [pcc:unverified]

**E1 pairing rule is impossible as stated.** Under the report's own criteria, quotient Montgomery availability corresponds to a square \(a^2-4b\) on the source, hence to full source \(E[2]\). If the quotient has a G₂ Montgomery presentation, the source has full rational 2-torsion and is a candidate G₄ case, not “trivial.” If both \(b\) and \(a^2-4b\) are nonsquare, both sides lack the stated Montgomery/full-2 packaging. Therefore “exactly one member has \(b\) square” can produce `{G₂,G₄}` or `{G₄,G₂}` in appropriate cases; it does not imply a `{trivial,G₂}` pair. The requested E1 population cannot be sampled as described. [pcc:unverified]

**Required disposition.** Revise the formula and regenerate E1 from an explicit four-way square-class taxonomy \((\chi(b),\chi(a^2-4b))\). Keep the algebraic criteria and the measurement question, but do not call the experiment implementable until the curve populations and coordinates are corrected. [pcc:unverified]

## 4. Review of the three headline experiments

### E1 — Torsion-variation matrix

E1 is not implementable as written. Its `{trivial,G₂}` population is impossible under L8's own criteria. It also specifies interval and Kummer bases while the torsion arms require orbit-closed bases. A generic interval or Kummer coset is not closed under translation by \(T\), negation, and the additional full-2 action. Closing it changes the base law and size, so raw/sym/torsion arms no longer share the same membership distribution. A same labelled transported-base control does not repair a non-orbit-closed native base. [pcc:unverified]

The experiment needs, for every arm: an explicit invariant coordinate; a base closed under exactly the group being quotiented; denominator and exceptional-orbit handling; a representative recovery algorithm; and a matched raw arm using the same base law. Equal \(B\) after orbit closure, equal target distribution, and natural-row yield must be distinguished. The requirement that a random-base yield CI include 1 is not a valid shape-blindness gate. Exact total representation counts can be checked by enumeration at toy sizes; first-hit and rank comparisons need powered paired equivalence tests. [pcc:unverified]

The CPU cap is unsupported given the number of curve pairs, arities, base laws, invariant systems, F4 runs, natural rows, and recovery paths. No implementation plan is supplied for higher-torsion invariants or exceptional fibres. E1 should be split into a small 2-isogeny square-class pilot first; higher \(\ell\) should be a separate eligible-certificate experiment. [pcc:unverified]

### E2 — Transport ledger

E2 correctly calls for map charges, natural rows, same-base transport, native arms, and independent verification. It still lacks a precise native-base law, target distribution, clustering rule, cold setup boundary, and feasible implementation of crater torsion coordinates. Non-injective negative controls must be constructed on kernel collisions, not merely expected to fail. [pcc:unverified]

The statement “any arm with hit-rate gain but worse S/rho is a score, not a mechanism” contradicts the report's class-M definition. A real relation-yield change is a mechanism even if dominated; it is simply not an end-to-end improvement. Hit rate without independent rank or lower cost is a score; independent yield with verified rows can be a dominated mechanism. [pcc:unverified]

The bijective 3-isogeny arm is mathematically eligible when the rational kernel has no nontrivial rational point and the equal finite group orders force bijectivity. It still compares two native relation presentations, not merely transport, unless the exact same labelled base is mapped. [pcc:unverified]

### E3 — Learned pre-filter

E3 inherits L5's incorrect cost model and fixed 5% feature budget. It must first derive the required lift from \(s,c_f,c_s\), then power the holdout for that effect. The primary endpoint should be cold charged cost per verified independent relation and, ultimately, per recovered scalar, with training/amortization stated. Top-decile lift, Brier, and AUC are secondary diagnostics. The protocol needs explicit isogeny-class/family grouping, positive counts, multiplicity control, and a classical non-ML baseline with identical feature access. [pcc:unverified]

E3 is not “the only place a score could become a mechanism”: L4's large-prime matching directly changes relation combination, and E1/E2 can change actual solver cost or relation supply. This sentence should be removed. [pcc:unverified]

## 5. Coverage assessment

The report covers the requested vocabulary but not all material source-backed leads or distinctions.

1. **Jets coverage is incomplete.** ATJCS tensor jets, Wronskian/jet sparse-circuit decoding, selected generalized-Jacobian Miller jets, hashed-ECDL Hermite/tensor jets, and closed Richelot fibres are mostly reduced to citations or omitted. The Wronskian lane has the important matched random-base control showing no jet-specific advantage; the selected Miller-jet lane has 19.6–34.5× selection overhead and rank limitations. These deserve explicit dispositions rather than a single Xedni lead standing for “jets.” [pcc:unverified]
2. **Large-prime prior work is materially incomplete.** The local December 14 prime-field large-prime residual report is directly relevant to L4 and must be included. Its row-yield/rank dissociation and LA analysis are more relevant than several symmetric-cipher examples. [pcc:unverified]
3. **Integral coverage is mostly analogical.** The report distinguishes integer integrality from symmetric integral attacks and notes censored ECC2K searches, which is good. It does not give a separate disposition to zero-sum factor-base representations: the Farey source contains both an exact total-count theorem and a measured 135-EEA-step membership obstruction. That compact-description-versus-membership issue belongs in the main lead analysis. [pcc:unverified]
4. **Fibre coverage misses required cases.** Complete and inert fibres are treated, but split fibres, genuinely partial non-Galois fibres, complementary/Prym constraints, and the negative Prym controls are not developed. The README explicitly requested complete/partial/split/inert and complementary/Prym distinctions. A one-sentence “partial only for degree at least three” is not a full classification. [pcc:unverified]
5. **Differential scope should be declared.** Restricting differential mechanisms to large-prime trails and automorphism class walks is reasonable for prime-field ECDLP, but the report should state why AES/hash differential and linear evidence is non-transferable rather than simply omitting most of it. Differential recovery of a few key bytes is not full key recovery, just as a partial PDP is not a scalar evaluator. [pcc:unverified]
6. **ML closure is overbroad.** Only PDP pre-filtering is tested conceptually. Other uses of ML are neither reviewed nor excluded by a theorem. The report should say “closes this feature/pre-filter protocol if the powered gate succeeds.” [pcc:unverified]
7. **Torsion and model availability need implementation-level detail.** The matrix usefully records orbit and recovery counts, but compatible coordinates, exceptional orbits, denominator components, and orbit-closed membership are prerequisites, not footnotes. The source pack's PKM distinction—auxiliary membership towers versus target transport—is correctly understood and should be preserved. [pcc:unverified]
8. **Bounded evidence is sometimes promoted to asymptotic language.** Finite monomial counts, wall ratios, 24–42-bit scaling, and atlas overheads do not prove constant-factor asymptotics. Every such statement should be labelled as a bounded measurement or a heuristic prediction with a growing-size gate. [pcc:unverified]

## 6. Corrections that should survive revision

The following parts are mathematically useful and should not be discarded with the flawed claims: [pcc:unverified]

- The fixed-\(m\) heuristic threshold \(\theta<m/2-1\) and the \(m\ge4\) sparse-LA condition, with their model assumptions stated.
- The same-labelled-base injective transport theorem and the distinction between subgroup injection and a full-group inverse.
- The explicit L6 2-isogeny and descent-image square criterion, including special handling of \((0,0)\).
- L8's two full-2-torsion discriminants and the Montgomery anti-equivariant Möbius coordinate.
- The \(S_{m+1}\) Weierstrass-\(x\) per-variable degree \(2^{m-1}\) in the report, notwithstanding the source pack typo.
- L4's \(S_3\) discriminant \(16f(x_1)f(x_2)\).
- The distinctions between score and recovery, natural and planted relations, row count and independent rank, censored search and UNSAT, and ideal degree and actual F4 cost.
- The negative conclusion that no displayed lead currently supplies evidence of a sub-rho prime-field ECDLP algorithm. This is an evidence-status conclusion, not a universal impossibility theorem.

## 7. Minimum revision bar

Before promotion, the report should: [pcc:unverified]

1. Correct L3's span statement and reversed kill, L5's cost formula, L6/L8's coordinate inconsistencies, L2's Rabinowitsch degree, and E1's impossible curve population.
2. Remove “provable,” “proof-level dominated,” “only,” “cannot,” and “closes the family” wherever the argument is heuristic, finite, or scoped.
3. Add the December 14 large-prime residual experiment and reconcile L4 with its measured rank-per-op obstruction.
4. Define every yield notion and target distribution; restrict shape-blindness to the exact total-mean theorem.
5. Rebuild E1 around orbit-closed bases and explicit square-class/torsion certificates; split higher-torsion work into a separate eligible pilot.
6. Replace CI-includes-null gates with powered equivalence tests or call outcomes inconclusive, and use clustered paired analyses with frozen primary endpoints.
7. Charge complete cold cost, including setup, native/transported base construction, rejected attempts, matching and memory, orbit recovery, LA, descent, and verification.
8. Give explicit accept/revise/reject dispositions to the omitted jet, fibre/Prym, and zero-sum factor-base lanes, or state a precise reason they are out of scope.

Until those changes are made, the report is a useful idea inventory but not a reliable mathematical classification or an executable experimental plan. [pcc:unverified]

## Sources checked

### Supplied packs

- `research/jets_integral_differential_ml_fibers_isogenies_20261218/source_packs/JETS_ISOGENY_EVIDENCE_20261218.md`
- `research/jets_integral_differential_ml_fibers_isogenies_20261218/source_packs/TORSION_SUMMATION_20261218.md`

### Primary local evidence read

- `experiments/xedni-jacobian-jet-20261118/RESULT.md` — 11/14 public hits versus zero exact rational relations in the full-grid audit; component-cost result [pcc:unverified].
- `experiments/xedni-integral-chord-filter-20261115/RESULT.md` — exact hypotheses and scope of the integral chord filter [pcc:unverified].
- `research/prime_field_large_prime_residual_20261214/REPORT.md` — prime-field LP yield/rank/cost/LA baseline omitted by the Mythos report [pcc:unverified].
- `research/cm_joint_s4_20261123/TRANSPORTED_RELATION_GATE.md` — exact scope of additive same-base transport and its Lean boundary [pcc:unverified].
- `experiments/examine-2isogeny-20261118/REPORT.md` — normalized toy map, dual, subgroup inverse, and measured overhead [pcc:unverified].
- `ecdlp-ideas/prime-ic-52-20261118/ab-farey-20261123/report.md` — exact total representation identity, first-hit distinctions, and membership cost [pcc:unverified].
- `research/prime_field_weak_class_instruments_20261214/REPORT.md` — subgroup-order confounding and instrument-versus-solve cost [pcc:unverified].
- `research/pkm_aux_curve_odd_isogeny_20261123/README.md` — equal-cardinality versus equal-\(t\) baselines and enumeration-order elimination [pcc:unverified].
- `research/prime_ecdlp_cuberoot_ic_20261209/REPORT.md` — coordinate degree inflation and model exclusions [pcc:unverified].
- `research/gluing_conservation_pure_ic_20261210/REPORT.md` — scoped gluing representation results and negative Prym controls [pcc:unverified].
- `crates/prime-field-m3-cdclt/src/curve.rs` — implemented short-Weierstrass \(S_3\) formula used to cross-check the discriminant derivation [pcc:unverified].
