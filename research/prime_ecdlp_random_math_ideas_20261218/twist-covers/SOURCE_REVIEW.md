# Independent source review of `MYTHOS_REPORT.md`

**Scope.** Read-only mathematical and evidence review against the three files in `../source_packs/`, `../../prime_field_qq_prym_relations_20261212/REPORT.md`, and `../prompts/TWIST_COVERS.md`. No experiment was run and no PCC claim is made. The original report is unchanged.

## Decision

The report's **relation-space** conclusion is correct, but its headline **relation-generation-cost exhaustion** conclusion is not established.

- The norm identity proves that a pushed-forward principal divisor is an ordinary principal divisor on `E`. It does not lower-bound the cost of finding one. [pcc:unverified]
- The shared-`x` Frobenius argument proves separate curve/twist sums (up to the exactly identified 2-torsion caveat), not a universal cost law for every `x`-solver.
- The finite-group lemma S4 is exact, but its application to relation frequencies requires uniform sampling of the relevant fiber. The forcing-cost law, deck-sign formula, and general Prym tax are equidistribution heuristics, not proved lemmas.
- The proposed reconciliation of `144.2x–653.0x` is incompatible with the cited experiment's actual parameters (`p = 131,137,157`, six-subsets, and Prym sizes `153,127,163`).
- The claimed connected genus-5 fiber product `C x_E C'` is degenerate: it splits geometrically into two components. Its claimed four-dimensional Prym tax therefore has no valid construction behind it.
- The local experiments cover particular bielliptic, twisted/stacked, quartic, and gluing implementations at three small primes. Together with the standard full-Jacobian upper bound, they do **not** exhaust all same-field principal-divisor generators or decomposition algorithms.

Consequently, verdict lines 122 and 129 must not be used as a theorem or as a reason to close the general same-field cover lead.

## 1. What is proved, with qualifications

### 1.1 Norm and conorm/norm identities

For a finite morphism `pi:C -> E` of smooth projective curves,

`pi_*(div h) = div(N_{C/E}(h))` and `pi_* pi^* = [deg pi]` on `Pic^0(E)`.

These are standard and are accurately identified in source pack `TWIST_COVER_NORMS_20261218.md`, sections 1.1–1.3. On an `r`-primary component with `gcd(deg pi,r)=1`, the scalar is invertible; otherwise kernel and image must be checked.

The report's S1 needs three wording corrections:

1. `deg N(h)` means the degree of its zero or pole divisor, not `deg div(Nh)`, which is zero.
2. `dim L(D)=deg D-g_C+1` requires the usual non-special/large-degree hypothesis; the displayed projective dimensions are not valid for arbitrary `D`.
3. The asserted codimension of a norm image requires a generic-finiteness/dimension argument for the particular linear system. It is valid for the explicit degree-6 bielliptic model after such a check, not as an unqualified statement for every `D`.

For the explicit `D=3 infinity_+ +3 infinity_-`, the basis and the displayed norm formula in report lines 77–79 are algebraically consistent.

### 1.2 Split, inert, and Prym arguments

For `C:y^2=f(x^2)` and `pi_1(x,y)=(x^2,y)`, a nonramified rational base point with abscissa `X` is split exactly when `X` is square and inert when `X` is nonsquare. An inert fiber is one degree-2 closed point and pushes forward with coefficient 2. The case `X=0` is ramified and must be stated separately; an odd prime group order excludes roots of `f`, but does not exclude a point with `X=0`.

The complementary quotient

`pi_2(x,y)=(x^2,xy)`,  `E_2:Y^2=X f(X)`

is the correct explicit model. Choosing `(0,0)` as origin is permissible because it is 2-torsion; computations must nevertheless declare the group-law convention rather than silently mix it with the usual infinity-based formulas.

The Weil-restriction/Frobenius argument in S3 is sound under the report's odd-prime and coprime-order hypotheses. Embedded twist points are anti-Frobenius, so a zero sum in `E(F_{p^2})` gives two 2-torsion sums on the rational and anti-rational components. With both relevant group orders odd, the two sums vanish separately. This is an exact group-theoretic splitting statement.

The composition table is correct in its ordinary special cases:

- function-field `N(pi^*g)=g^d`;
- Picard `pi_*pi^*=[d]`;
- for a Galois cover, `pi^*N(h)=prod_sigma sigma(h)`;
- for the bielliptic involution, `pi^*pi_*=1+iota_{1*}`;
- quadratic geometric trace has the embedded twist as its kernel.

The general Galois expression should not be relabelled `d pr_{pi^*E}` without defining and proving that projection for the cover in question.

### 1.3 S4 is exact only as finite-group counting

For finite abelian groups, the formula

`# {D in ker f_1 : f_2(D)=0} = #ker(f_1) / #f_2(ker f_1)`

is exact. It says that **uniform** choice in `ker f_1` makes the second component uniform on its image. It does not say that a low-weight factor-base-supported divisor, a random low-degree function, a Cantor trial, or a summation-polynomial solution is uniform in that group.

Likewise, `f_1(D)=f_2(D)=0` puts `D` in the joint kernel, which the report itself bounds by 2-torsion. It does not by itself imply `D=0`. Thus report line 112's assertion that principal lifts are **exactly** the Prym-zero lifts requires a separate principal/Cantor check or a proof that the relevant joint kernel is trivial.

## 2. Claims that must be rejected or narrowed

### 2.1 The claimed forcing-cost law is not a theorem

Report lines 84–85 and 104 derive a law of the shape

`cost_C / cost_E ~ (p/B)^(g_C-1) * constant`

by forcing `n-g_C` points and assuming the remaining effective divisor behaves like a uniform random base divisor. This is a model for one randomized forcing sampler. S4 supplies a conditional group-counting interpretation; it does not prove the sampling assumption, and L2d only characterizes Prym-free classes in the bielliptic setting. [pcc:unverified]

Neither statement excludes:

- structured or nonuniform function families;
- algorithms that solve for the residual points rather than waiting for independent smooth hits;
- specialized polynomial-system solvers or symmetry reductions;
- a different relation weight or factor-base policy;
- amortized/shared computations not represented by the trial model.

The direct forcing formula `(p/B)c_add` is a baseline cost for one sampler, not a lower bound on direct PDP. `B` collected relations also need not be independent, and the comparison omits duplicate/rank and final-linear-algebra effects unless those are charged separately. Therefore N2 and the verdict's “proven mechanism” are overbroad.

This directly contradicts the narrower and correct warning in `TWIST_COVER_NORMS_20261218.md`, sections 1.3–1.4 and 7: the norm identity and Diem's standard full-Jacobian algorithmic bound do not prove a universal specialized-algorithm lower bound. [pcc:unverified]

### 2.2 The `144.2x–653.0x` reconciliation fails arithmetically

The proposed formula `rho(n)=ell_2/2^(n-1)` assumes independent, approximately uniform deck-sign Prym sums. It is not a consequence of S4. In addition, a suppression ratio should be truncated below at 1 when the zero-probability estimate saturates.

More decisively, the prior report's section 5 audits **signed distinct-`u` 6-subsets**, not weight-3 or weight-4 relations at primes around `1.1k–5.2k`. Its Tate-inflation rows give the following direct comparison:

| Cell | `ell_2` from `#J/#E` | Audited weight | `ell_2/2^(n-1)` | Reported suppression |
|---|---:|---:|---:|---:|
| `fresh-p131-d3` | 153 | 6 | 4.78 | 228.3 |
| `fresh-p137-d4` | 127 | 6 | 3.97 | 144.2 |
| `fresh-p157-d5` | 163 | 6 | 5.09 | 653.0 |

Even using `n=3` or `n=4` would not approach the two largest observed ratios. The actual counts (`1370 -> 6`, `1442 -> 10`, `1306 -> 2`) also show why small-count, support-restricted, nonuniform data cannot be summarized by the proposed independent-sign estimate.

The valid conclusion is only that an additional Prym/principality constraint is present in the audited construction. The numerical formula, its proposed `(p,n)` reinterpretation, and its extension to every higher-genus cover are rejected.

### 2.3 `C x_E C'` is not a connected genus-5 cover

With `C:y^2=f(x^2)` and `C':v^2=f(epsilon u^2)`, a common base point satisfies

`X=x^2=epsilon u^2`, hence `(x/u)^2=epsilon`

away from ramification. Over an algebraic closure, choosing a square root of `epsilon` gives two constant choices of sign and hence two components. This is the same geometric degeneration mechanism as the shared-`x` curve/twist fiber product explained in source-pack section 3.1.

There is therefore no connected normalized genus-5 curve with the Jacobian decomposition and Prym dimension asserted in report line 90. The associated `p^4` tax and closure claim must be removed.

### 2.4 Complementary supplies and matrix rank are not proved

The complementary lift coverage of `C` and `C'` is exact away from ramification. It does not prove: [pcc:unverified]

- independence of the two principal-relation supplies;
- the proposed `ell_2/2^(n-1)` and twisted analogue;
- absence of coincident pushed relations or cross-cancellation;
- connectivity/full rank of the mixed matrix.

Coefficient 2 is invertible modulo odd `ell`, but that alone does not establish rank or “nothing is lost.” These require explicit support, rank, and subgroup checks. A function-field intersection statement for distinct quadratic extensions also must not be confused with statistical independence of their relation outputs.

### 2.5 Shared-`x` claims need exact scope

The separate-sum statement and coordinate-only target construction are valid. The following qualifications are necessary:

- `n>=6` is the threshold only for a mixed relation with both sides having **no proper zero-sum subrelation**. Mixed weight-4 examples exist using an inverse pair on each curve. The report uses “nondegenerate” without defining it.
- The `1/(ell ell^epsilon)` probability is exact for an independent uniform group tuple in the direct product with a fixed genuinely mixed label pattern. It is not automatically the density among `S_n=0` `x`-tuples emitted by a sieve; that requires a sign/output-distribution argument.
- The `2^(n-1)` enumeration penalty is specific to the stated enumeration/domain model. It cannot be transferred unchanged to arbitrary Semaev-system solvers.
- Failure of a cost prediction or an equidistribution prediction would not falsify S3 or S4, which are exact algebraic lemmas. It would falsify the relevant sampling/cost model or its implementation.
- A filtered-versus-unfiltered experiment on one frozen grid can reject that implementation's single-target advantage; it cannot close every shared-`x` decomposition algorithm.

The “no log transfer” conclusion should be read as absence of the asserted norm/conorm or correspondence homomorphism. It is not a proof that no algorithm can ever reuse coordinate computations.

### 2.6 Proposed gates do not establish their stated conclusions

Report lines 65 and 116 repeatedly say that an empirical cost/rate event would falsify S3 or S4. That is logically incorrect. A finite experiment can test the equidistribution hypothesis, a predicted constant, or an implementation, but not refute the exact group identities.

Likewise, agreement on a small grid does not “close the class,” and a factor-2 cost agreement at selected `p,B` does not prove an asymptotic exponent. The statement that the non-Galois degree-3 genus-2 case is the only structurally admissible untested class is unsupported by the atlas receipt, which explicitly lists same-field genus-`g` embeddings and decomposition-probability/solver leads as open. [pcc:unverified]

## 3. Exhaustion decision by mechanism

| Mechanism | Defensible disposition |
|---|---|
| Norm pushforward creating a new relation lattice on `E` | Closed by the norm identity. “Strictly inside” is unnecessary; containment is the theorem. |
| Bare quadratic-twist norm/log transfer between rational prime-order groups | Closed by Frobenius eigenspaces and subgroup orders. |
| `E x_{P^1_x} E^epsilon` as a new connected cover | Closed: geometric split into graph components. |
| Shared-`x` reuse when both curve and twist DLPs are wanted | Genuine candidate/setup reuse remains a cost question, not a new relation type. |
| Shared-`x` reuse for one target | Twist coordinates are separable waste in the stated enumeration model; no universal solver-independent lower bound is proved. |
| Tested `C_t`, twists/stacks, quartic, and `(2,2)` toy harvesters | Negative local evidence, with worse measured cost and zero new rank in the cited unverified record. Not a universal impossibility proof. |
| Standard full-Jacobian fixed-genus index calculus | Unfavourable by the cited Diem upper-bound comparison; this is not a lower bound on specialized elliptic-factor algorithms. |
| All same-field covers harvested through principal divisors | **Not cost-exhausted.** No theorem supplied covers all generators and decomposition algorithms. |
| `C x_E C'` genus-5/Prym-4 route | Reject as stated because the fiber product splits. |
| Non-Galois degree-3 genus-2 covers | A plausible untested explicit class, not proved to be the smallest or only remaining class. |
| Covers used to change polynomial-system structure or decomposition solving | Explicitly untested by the cited evidence and still open. |

## 4. Coordinate-only evaluator required for retained tests

Every retained target test must implement the same public-input boundary:

`eval_point(E, G, Q)` receives only curve coefficients and the affine coordinates of nonidentity `G` and arbitrary `Q`. It never receives `log_G(Q)`, a twist scalar, or a known-scalar target fixture.

Choose reproducible `a,b mod ell`, with `b != 0`, and compute `R=[a]G+[b]Q`; resample if `R=O`. A successful decomposition has the verified form [pcc:unverified]

`sum_i c_i P_i + t R = O`, with `P_i in F` and `t in {+1,-1}`.

After independently verified factor-base logs `L_i=log_G(P_i)` are available, put `L=sum_i c_i L_i` and recover [pcc:unverified]

`d = -(t L + a)/b mod ell`,

then accept only if `[d]G=Q`. Without base logs, emit the relation to the ordinary relation matrix instead; do not substitute known-scalar target generation. For cover tests, `Q` enters through both coordinates of `R`, with the target abscissa used in the polynomial/fiber computation and its ordinate used in sign recovery and verification. Any twist-labelled points must form a separately verified zero sum and must be discarded from the `E` relation. [pcc:unverified]

## 5. Retained next experiments and exact decision boundaries

These are protocols to preserve, not experiments performed here.

### 5.1 Shared-`x` enumeration and mixed-completion diagnostic

**Question.** Does the unfiltered common-`x` enumeration reduce verified single-target `E` relation cost relative to the identical enumerator restricted to `X_+`, and do mixed completions have the exact group-theoretic rate? [pcc:unverified]

**Frozen controls.**

1. Planted six-point control: three nonidentity `E` points and three embedded twist points, each side summing to zero with no proper zero subrelation. Verify `S_6=0`, both split sums, and exact sign recovery.
2. Degeneracy control: a weight-4 inverse-pair example on each side. This must pass and prevents the unqualified `n>=6` claim.
3. Random matched control: sample five independent uniform group points with a predeclared mixed label pattern and complete the sixth by negation in `E(F_{p^2})`. Under this sampling, the probability of a rational sixth abscissa is exactly `1/ell + 1/ell^epsilon` in the odd, coprime-order setting; the pure-`E` control has probability 1.
4. Cost arms: identical targets, factor base, seeds, arity, enumeration code, and resource limits for `X` and `X_+`. Charge all failed trials, root solving, labels/ordinates according to the frozen setup/online boundary, sign recovery, and verification. Preserve duplicates and zero-yield cells.

**Kill/support gates.** Reject the sampling implementation or stated output-distribution model if the replayed completion rate lies outside its preregistered binomial interval. Reject an advantage **only for this enumerator/grid** if the paired confidence interval for verified `E`-relation cost has unfiltered/filtered ratio at least 1. A reproducible paired interval entirely below 1 supports an implementation advantage; neither outcome changes S3. No class-wide closure is permitted. [pcc:unverified]

### 5.2 Bielliptic principal-lift and matched-cost diagnostic

**Question.** What is the actual deck-lift zero distribution in the original six-subset census, and does the particular Cantor/norm harvester beat the same-weight direct forcing sampler for arbitrary targets? [pcc:unverified]

**Frozen controls.**

1. Reproduce the exact `p=131,137,157`, 14-abscissa, signed distinct-`u` six-subset census before changing parameters. Record the complete per-relation distribution of Prym-zero counts, not just aggregate ratios.
2. For every planted `E`-zero relation, enumerate all deck lifts. Test both `pi_{1*}D=0` and `pi_{2*}D=0`, then independently Cantor-check principality to dispose of residual 2-torsion.
3. Use support- and weight-matched divisors with nonzero `E` projection as negative controls; they cannot be principal. Treat uniform Prym distribution as a hypothesis to measure, not as a control identity.
4. Match cover and direct trials on target set, relation weight, factor-base policy, seeds, and resource limit. Charge failed/timed-out trials, Mumford reduction, root finding, norm computation, pushforward verification, duplicates/novel rank, and target recovery separately.

**Kill/support gates.** The simple `ell_2/2^(n-1)` reconciliation is already rejected by the frozen arithmetic above; a replay may diagnose it but cannot revive it without a new derivation. For the tested harvester, reject a cost advantage if the paired interval for `cost_C/cost_direct` is at least 1 throughout the frozen grid. Reject the conditional-uniformity model when exact replay contradicts its preregistered predictive intervals. Neither outcome falsifies S4 or closes other covers/function families.

### 5.3 Explicit non-Galois degree-3 genus-2 cover (untested candidate)

**Admission requirements.** Before timing, commit an explicit smooth genus-2 model, finite degree-3 `pi:C->E`, ramification/fiber handling, a computable complementary elliptic projection on `ker pi_*`, and exact subgroup/log transport. If these are unavailable, record the class as untested rather than claiming either success or obstruction.

**Evaluator and controls.** Use the coordinate-only evaluator above. Plant relations from explicitly constructed functions and verify both norm pushforward and principality. Match random effective divisors by degree, support distribution, and fiber type; separately test split, `(1,2)`, and `(3)` fibers. Compare against same-weight direct forcing and, for any end-to-end claim, same-point Pollard rho with full failed-trial and linear-algebra accounting.

**Kill/support gates.** Kill only a measured implementation's advantage when its paired verified-relation cost ratio has a confidence interval at least 1 on the frozen grid. Reject any proposed lift-count formula when the exact fiber census contradicts it. A deviation in exponent would reject that equidistribution/cost model, not S4; agreement would support that model only for the declared class and sampling law. [pcc:unverified]

## 6. Final source-conformant verdict

The valid narrow obstruction is:

> A same-field cover cannot create a new principal-divisor relation lattice by norm pushforward, and a bare quadratic twist does not transfer the rational prime-order ECDLP by norm/conorm. In the explicit bielliptic construction, a cover-principal class must also kill the complementary/Prym component (up to the explicitly checked finite kernel).

The evidence does **not** justify:

> Every same-field principal-divisor generator has a proved `(p/B)^dim Prym` cost law, or relation-generation cost for same-field covers is exhausted.

Retain the tested negative records as negative local evidence, reject the numerical reconciliation and genus-5 fiber-product claim, and leave general structured cover/decomposition algorithms open with the narrow protocols above.
