# Prime-field ECDLP toy panel v1.1 — frozen protocol

Status: **FROZEN SPECIFICATION**. This document integrates `PROTOCOL_DRAFT.md`, the v1.1 amendments, and the corrections in `PROTOCOL_REVIEW_V1_1.md`. It specifies intended behavior, not completed implementation or completed proofs.

## 0. Ground rules

### 0.1 Evidence and check classes

The runner emits `evidence.json` listing `(path, git_commit, blake3)` for every compiled source file and every required artifact. A stage with a missing required input reports `BLOCKED`, never a scientific verdict. Final report claims cite `(path, commit, line-range)`.

**T-checks** are theorem-backed correctness checks. Failure is an implementation failure: stage `HALT`, with no scientific claim. **H-checks** are pre-registered hypotheses. Failure with all T-checks green is a negative result. A resource overflow is `TIMEOUT`; rank exhaustion is `INCONCLUSIVE`; neither is a negative result.

Semaev's semantic theorem is used in its projective form: for the binary-form polynomials below, `S_k(z)=0` iff the sign oracle finds a relation. This includes repeated coordinates, 2-torsion, and degree drop. Disagreement is an implementation failure. Zeros are classified as `degenerate` (a repeated coordinate among all coordinates used by the relation, or `f(x_i)=0`) or `non-degenerate`; correctness checks include all zeros and natural yields count non-degenerate zeros.

### 0.2 Toolchain and resource cap

Stable Rust; pinned `Cargo.lock`; crates `std`, `blake3`, `rand_chacha`, `rand_core`, `serde_json`. Arithmetic intermediates use `u128`; `p<2^20`, so all `F_{p^2}` and `Z/p^2` products fit.

Resources: one machine, at most 4 cores, 6 CPU-hours total, 2 GiB RSS, and 20 minutes wall time per stage. Overflow gives `TIMEOUT`.

### 0.3 Seed and replay certificate

Master key (32 bytes):

`M=7a1d0e4c9b2f6e8853a0c1d2e3f40596b7c8d9eaf0012345678a9bcd0ef1a2b3`.

For each Appendix A context `c`, derive `blake3::derive_key("ecdlp-panel-v1.1/"+c,M)` and initialize `ChaCha20Rng::from_seed`. Sampling and byte accounting are defined in Appendix A. Official statistical samples never use `SplitMix64` or modulo-biased field sampling.

`replay.json` records: protocol version `1.1`; `M`; KDF and RNG names; every context and bytes consumed; `rustc -V`; BLAKE3 of `Cargo.lock`; git commit; instance tuples; deterministic input and output orderings; per-stage `(inputs_hash,outputs_hash,counts,status)`; resource usage; and Lean commit and obligation statuses. A replay with the same `M` must reproduce every `outputs_hash` byte-exactly, excluding timings.

## 1. Shared mathematics and instances

### 1.1 Fields, curve, and twist

For odd prime `p=3 mod 4`, define `chi(0)=0` and otherwise `chi(u)=u^((p-1)/2)`. Use `sqrt(u)=u^((p+1)/4)` on `F_p`, and Tonelli–Shanks on

`F_{p^2}=F_p[s]/(s^2+1)`.

Frobenius is `pi(c+d*s)=c-d*s`. The canonical `F_p` square root is the numerically smaller of `y` and `p-y`; the canonical `F_{p^2}` root is the lexicographically smaller of `(c,d)` and `(-c,-d)`.

The curve is `E:y^2=f(x)=x^3+a*x+b`, with `4a^3+27b^2!=0`. The twist is fixed to `d=-1` in the shared-x model

`E^(-1): -y^2=f(x)`.

Thus `#E=p+1+sum_x chi(f(x))` and `#E^(-1)=2p+2-#E`. The embedding into `E(F_{p^2})` is `psi(x,y)=(x,s*y)`.

The Rust short-twist model `Y^2=X^3+a*d^2*X+b*d^3` is a different presentation. The conversion from the shared-x model is `(X,Y)=(d*x,d^2*y)`; shared-x artifacts must not be confused with short-twist coordinates.

The affine group law is the usual slope law, with explicit inverse, doubling, 2-torsion, and infinity branches. Complete projective formulas are required for jets and exceptional ribbon cases.

### 1.2 Summation polynomials as binary forms

Define `S2=x1-x2` and

`S3=A*X^2-2*B*X+C`, where
`A=(x1-x2)^2`,
`B=(x1+x2)(x1*x2+a)+2b`,
`C=(x1*x2-a)^2-4b(x1+x2)`.

Equivalently, `S3=(x1*x2+x1*X+x2*X-a)^2-4(x1*x2*X+b)(x1+x2+X)`, and `B^2-A*C=4f(x1)f(x2)`.

For recursive construction, homogenize the last variable to `(X:Z)` and use fixed formal degrees:

`H3(x1,x2;X:Z)=A*X^2-2*B*X*Z+C*Z^2`.

Define

`S4=Res_X(S3(x1,x2,X),S3(x3,x4,X))` and
`S5=Res_X(S3(x1,x2,X),S4(x3,x4,x5,X))`.

The quadratic resultant is

`Res(aX^2+bX+c,a'X^2+b'X+c')=(ac'-a'c)^2-(ab'-a'b)(bc'-b'c)`.

For `S5`, obtain the formal-degree-4 X-coefficients of `S4` by five evaluations and Lagrange interpolation, then compute the 6x6 Sylvester determinant for formal degrees 2 and 4. Leading-coefficient loss is retained as a root at `(1:0)`, never treated as an extraneous artifact. The forms are nonzero on a nonsingular curve.

The projective root set of `H3(x1,x2)` is `x(P1+P2),x(P1-P2)`, with `x(O)=(1:0)` and with multiplicity. Inductively, `S_k` vanishes iff a signed sum is infinity. Generic degrees are `2^(k-2)` per variable and total `(k-1)2^(k-2)`; symbolic coefficients are authoritative for measured degrees. Line interpolation is only a cross-check, using generic lines for total degree and coordinate lines for individual degrees.

### 1.3 Semantic oracle and A2.0

For a coordinate tuple, lift every coordinate independently to a point over `F_{p^2}`: `y in F_p` if `chi(f(x))=1`, `y in sF_p` if `chi=-1`, and `y=0` if `f(x)=0`. Enumerate signs with the first sign fixed positive (`2^(k-1)` sums). Repeated x-coordinates still have independent sign choices. `is_rel` returns all witnesses satisfying `sum epsilon_i P_i=O`.

**A2.0 micro-instance T-check.** For each `p in {7,11,19,23}`, use `(a,b)=(-1,0)` and the first nonsingular `(a,b) in F_p*^2` in lexicographic order. For `k=3,4,5`, exhaust every `z in F_p^k` and compare `S_k(z)=0` with `is_rel`. This explicitly covers every affine degree-drop pattern. The optimized m=4 common-root implementation must pass the same check.

### 1.4 Instances and factor base

Search increasing primes `p=3 mod 4`; draw `(a,b) in F_p*^2` from `common/instance-search/<I>`, at most `2^12` draws per prime; reject singular curves and failed predicates.

- **I1s / I1m:** `n=#E` and `n'=#E^(-1)` are distinct odd primes. Ranges: `p in [257,1021]` / `[2^16,2^17)`.
- **I2s / I2m:** `f` has exactly one root `x0`; `n=2q`, `n'=2q'`, with `q,q'` prime. `T=(x0,0)` is the shared nonzero rational 2-torsion point. Same p-ranges.

For I1, `G` is any non-infinity point. For I2, choose `P0 not in {O,T}` and set `G=2P0`, of order `q`.

The factor box is `V=[0,B)`, with `B=32` for s and `64` for m. Define `V_E={x in V:chi(f(x))=1}`, `V_T={x in V:f(x)=0}`, and `V_twist={x in V:chi(f(x))=-1}`. Define `F_E={(x,+/-sqrt(f(x))):x in V_E}`. Decomposition weight is `m=3` (`S4`) primary and `m=4` (`S5`) stretch.

### 1.5 Targets and controls

All sampled targets are non-infinity and non-2-torsion.

- **Planted:** 64 per workload. Choose `m` ordered points uniformly from `F_E`; resample the entire witness if its sum is infinity or 2-torsion. Store the ordered witness and sorted x-tuple. The scalar is not supplied to any solver.
- **Random:** 64 for s and 1024 for m primary workloads. In I1, sample `k in [1,n-1]` and set `R=kG`. In I2, sample `k in [1,q-1]` and a coset bit; set `R=kG` or `R=kG+T`.
- **Arbitrary-x:** a coordinate-first set with `K_arb=K_random`. Sample x by rejection until `chi(f(x))=1`, sample a sign bit, and in I2 reject until the coset matches the paired random target. These points support rate comparisons; solver access is coordinate-only.
- **CLI:** `--target x:y` is checked on-curve and is a case study only, with no rate claim. A BSGS log may be computed post hoc by the evaluator and is never supplied to solvers.

Each planted target receives one random control with the same I2 coset (using `qR`) and the same degeneracy stratum (`f(x_R)=0`, `x_R in V`, or `x_R not in V`). No scalar-parity matching is used. For I2, the evaluator's projected target log is defined through `(q+1)R`.

The m=4 stretch workload per instance is reduced to 64 planted, 64 matched controls, and 128 random targets; arbitrary-x has 128 points. H_B3's 1024-target rate test is primary-weight only.

### 1.6 Cost accounting

Report additions `A`, subtractions, multiplications `M`, squarings `S`, inversions `I`, negations, tuple counts, and wall time separately. Inversion includes its exponentiation work. The pre-registered combined field metric is `C_field=M+S+20I`; additions are reported but not hidden in this metric. Every comparison states whether setup is included. Full-cost comparisons include relation collection, conversion, witness recovery, linear algebra, and answer verification.

## 2. Panel A — shared-x quadratic-twist splitting

### A0 Fiber table

For every `x in F_p`, store `f(x)`, `chi(f(x))`, and the canonical root on E or the twist. T-checks:

1. `#{y:y^2=f(x)}+#{y:-y^2=f(x)}=2` for every x;
2. summing gives `n+n'=2p+2`;
3. `n,n'` satisfy the instance predicate.

### A1 Direct-sum / anti-Frobenius

For I*s, exhaustively count `#E(F_{p^2})=p^2+1+sum_{x in F_{p^2}}chi_2(f(x))` and check that it equals `n*n'`. For I*m, use the trace identity `#E(F_{p^2})=n*n'` derived from `n+n'=2p+2`; no exhaustive medium-field enumeration is claimed.

T-check `psi(E^(-1)(F_p)) subset E(F_{p^2})`, with pi acting by `+1` on `E(F_p)` and `-1` on the embedded twist. Sample 256 points using `A/fp2sample/<I>`.

For I1, let `N=n*n'` and `u=(N+1)/2`. Define `P+=u(P~+pi(P~))`, `P-=u(P~-pi(P~))`. T-check `pi(P+)=P+`, `pi(P-)=-P-`, `P++P-=P~`, `N*P~=O`, and `E(F_p) intersect psi(E^(-1)(F_p))={O}`.

For I2, define `A=P~+pi(P~)` and `D=P~-pi(P~)`; check `pi(A)=A`, `pi(D)=-D`, `A+D=2P~`, `N*P~=O`, and intersection `{O,T}`. No halving scalar is used.

### A2 Relation enumeration and classification

For each target R and each sorted tuple in `V^m`, evaluate `S_{m+1}(x,x_R)`. Also evaluate homogeneous `S_m` on sorted tuples in `V^m`. At every zero, run `is_rel`; failure to find a relation is `HALT`.

For the m=4 stretch, precompute the binary quadratics `H3(x_i,x_j;X:Z)` for factor-box pairs. Per target, precompute the formal quartics `H4(x_k,x_l,x_R;X:Z)`. For each 4-tuple, evaluate the `(2,4)` resultant by a projective Euclidean common-root test with explicit degree-drop branches (budget approximately 25 field multiplications, with actual counters authoritative). Compute full S5 coefficients and jets only where required by B2/C-stage checks. This optimization must return exactly the binary Sylvester-resultant zero predicate and pass A2.0; it does not introduce an artifact class.

Record the chi-pattern, degeneracy, all sign witnesses modulo global negation, and class `pure-E`, `pure-twist`, or `mixed`. For mixed relations, the rational side includes the target (when present) and every QR or 2-torsion coordinate; the twist side contains the NR lifts. T-check that both partial sums lie in `E(F_p)[2]`.

In I1, every mixed zero splits into two zero-sum pure sub-relations (`mixed-decomposable`). In I2, the two sums are either both zero or both T (`mixed-T`). Applying pi gives another K-point over the same coordinates. For non-2-torsion target mixed zeros, this K-point is not the global negative and C1 predicts singularity. A homogeneous mixed-T zero whose entire rational side is exactly `{T}` is predicted smooth unless another criterion clause applies.

### A3 Accounting and hypotheses

For E alone, compare filtered target enumeration on `V_E^m` with shared target enumeration on `V^m`; report relation sets and costs. **H_A3:** SUPPORT iff shared enumeration contains a non-degenerate E relation absent from filtered enumeration on any instance; KILL iff the sets are equal on all instances. Expected KILL.

For homogeneous production, compare `S_m` on `V^m` with the sum of separate baselines `S_m` on `V_E^m` and `V_twist^m`. **H_A3′:** SUPPORT iff

`(non-degenerate pure-E + pure-twist zeros)/cost_shared >= 1.1*(summed baseline zeros)/(summed baseline costs)`

on at least 3 of 4 instances. Expected KILL. The informational shared/summed-baseline tuple ratio is about `2^(m-1)`. Pure-zero counts have a partition identity; no Grobner-cost conclusion is drawn.

In I1, mixed zeros yield only lower-weight pure relations in the full group. In I2 this statement holds after quotienting by `<T>`; full-group mixed-T records are reported separately. A mixed zero with partial sums outside `{O,T}` is an implementation failure.

The informational target-zero heuristic is approximately

`2^m*C(|V_E|+m-1,m)/n`

per target. Non-degenerate I1 mixed zeros require at least three twist-side points, hence first occur at m=4 with target. In I2, mixed-T can occur at m=3 as `(R,P | P~,P~')`.

Planted recovery must be 64/64. Failure of a T-check, planted recovery, or the semantic equivalence is `HALT`.

## 3. Panel B — presentation variation

All stages consume identical instance, factor-box, and target artifacts.

### B1 Raw (R0)

Enumerate sorted tuples in `V_E^m` and evaluate `S_{m+1}(x,x_R)`. Record tuple count, all zeros, non-degenerate natural yield, total degree, planted recovery (T-check 64/64), and decomposable fractions by target class. Every sign witness is retained for relation-matrix construction.

### B2 Permutation-symmetrized (R1)

Build `S_{m+1}` symbolically with a sparse `BTreeMap<exponent-vector,F_p>` engine and rewrite it in elementary symmetric functions `e1..e_m`, with `x_R` fixed. For m=2, T-check

`S3=(e1^2-4e2)x_R^2-2(e1(e2+a)+2b)x_R+(e2-a)^2-4b*e1`.

Record monomial count, ordinary degree in each `e_i`, total degree, weighted degree with `wt(e_i)=i`, variable count, and membership condition that `T^m-e1*T^(m-1)+... +/- e_m` splits over `V_E`.

Enumerate e-tuples constructed from `V_E`-multisets. T-check that their zero count equals B1's all-zero and non-degenerate-zero counts, respectively. Sample `10^6` general e-tuples from `B/esample/<I>` for informational split-outside/non-split classification; no exhaustive `F_p^m` enumeration is performed.

**H_B1_total:** SUPPORT iff total degree strictly decreases, with the zero-count identity green; expected SUPPORT on degree and no yield change. **H_B1_variable:** record whether every per-variable degree strictly decreases; no SUPPORT expectation (false already for m=2). Weighted degree is informational.

### B3 Rational-2-torsion-compatible (R2), I2 only

Set `A0=3x0`, `B0=3x0^2+a`, and `u=x-x0`, so `E:y^2=u^3+A0*u^2+B0*u`. Define

`phi(u,y)=(X,Y)=(y^2/u^2, y(B0-u^2)/u^2)`

onto `Y^2=X^3-2A0*X^2+(A0^2-4B0)X`, with `phi(T)=O` by extension. Set `X'=X-2A0/3`, giving

`a'=-A0^2/3-4B0`,
`b'=(2A0^3-72A0*B0)/27`.

In original x-coordinates, the short-form image abscissa is

`X'=x+(3x0^2+a)/(x-x0)`.

T-check the map on 256 random pairs from `B/isohom/<I>/pairs`, on-curve images, `phi(T)=O`, and `#E'=#E` by exhaustive `F_p` counts. Construct `V'` in X'-coordinates and retain every preimage under collisions.

Evaluate `S_{m+1}^{E'}(x',X'(phi(R)))`. Each semantic candidate satisfies `sum P_i in {R,R+T}`; resolve by the group law. In the order-q quotient, project every point and target by `q+1`; every candidate then gives a quotient relation. Do not double relation rows.

Charge isogeny setup, base conversion, collisions, target conversion, and candidate resolution. R0+ is the control arm running R0 on both targets R and R+T. Define

`rho_pred=(1/2)*(|V'|+1)/(|V_E|+1)`.

The expected zeros/target ratio is about `2*(|V'|/|V_E|)^m`; this is a known subgroup-confinement effect. **H_B2:** SUPPORT iff measured cold cost-to-full-rank ratio against R0+ is at most `0.9*rho_pred`; report the raw ratio against 0.9 separately as the known constant-factor subgroup gain.

### B4 Target-native / eliminated (R3)

Precompute a sorted table `D` of `x(sum P_i)` over multisets of m points of `F_E`, storing at least one ordered witness for every x. For I*s, also construct `P_D(X)=prod_{d in D}(X-d)`. Per target, perform lookup or evaluation; retrieve witnesses for B5. Charge all precomputation and report crossover against R0.

**H_B3:** on I*m primary workloads, compare decomposition rates of the 1024 arbitrary-x and paired random targets, stratified by I2 coset. Use two one-sided tests for absolute equivalence margin 0.05, with alpha 0.05 on each side. KILL the claim of a practically meaningful difference iff equivalence is established on every I*m instance; otherwise report the estimates and confidence intervals without claiming absence. I*s and m=4 are informational; CLI targets are case studies.

As an additional informational diagnostic, randomize an arbitrary Q to `Q+kG` (preserving its I2 coset) using `B/randomize/<I>/k` and query the same table.

### B-unavailable (I1)

T-check L6: prime `n>3` excludes rational points of order 2 or 3, so Montgomery, twisted Edwards, Hessian models, and R2 are `N/A`. The cubic f is irreducible by root scan and the full 2-torsion field is `F_{p^3}`. No fallback is scored.

### B5 Full cost (I1m, R0/R1/R3)

Choose coordinate-only Q from the arbitrary-x stream. For each relation target, sample `a_j,b_j in Z/n` from `B/ic/<I>/ab` and set `R_j=a_jG+b_jQ`. Unknowns are `ell_x=log_G(P_x)` for a canonical point at each `x in V_E`, together with `k=log_G(Q)`.

For a signed relation, fold every point coefficient into its x-column with its sign. Normalize a sum equal to `-R_j` by multiplying the relation by -1. The row is

`sum_x c_x*ell_x-b_j*k=a_j (mod n)`.

Collect distinct verified `[pcc:unverified]` relation rows until dense Gaussian elimination reaches rank `|V_E|+1`, or until the cap `3(|V_E|+1)` rows. Reaching the cap without full rank is `INCONCLUSIVE`, not HALT. Record duplicates, degenerate rows, rank trajectory, targets consumed, and relations. Solve k and T-check `kG=Q`; BSGS is evaluator-only verification. Known-log synthetic unit tests validate matrix assembly outside official workloads.

Cold cost includes all relation generation, R1/R3 conversion and witness recovery, elimination, and verification. Report the gap to same-Q BSGS/Pollard-rho wall time; a timeout or rank cap is not a negative security result.

## 4. Panel C — first-order ribbon and pullback membership

### 4.1 Construction and no-go

Use `F_p[epsilon]/epsilon^2`, with the usual product and inverse for nonzero reduction. Dual evaluation gives exact partial derivatives, including derivatives with respect to a and b. The ribbon is

`E_epsilon:y^2=x^3+(a+epsilon*alpha)x+(b+epsilon*beta)`.

Let `Z=V(S_{m+1})` and `K={(P_i):sum P_i=O}`. The x-projection is generically 2:1 modulo global sign.

**L7:** for every split augmented `F_p`-algebra A, `Z(A)` is nonempty iff `Z(F_p)` is nonempty. Only for the first-order dual-number fibre is the fibre over z described by the tangent space. First-order data cannot create or destroy base-field membership.

### C-2′ singularity criterion

Over the algebraic closure, let a zero have K-point `(P_i)`, let `J={i:P_i in E[2]}`, and let r be the number of K-points over z modulo global negation. Then

`grad S(z)=0 iff r>=2 or |J|>=2`.

Computationally, `r>=2` is tested by a proper nonempty subset I whose signed sum is 2-torsion, with neither I nor its complement contained in J. The second clause is tested directly.

For m=2, r=1; singular affine S3 points are precisely the permutations of three 2-torsion x-coordinates. L9 is only the discriminant identity for one partial derivative. Trivial sign-flip subrelations are singular when they produce a second K-point modulo global sign. Target mixed zeros with non-2-torsion R are singular. Homogeneous mixed-T with rational side exactly `{T}` is smooth unless `|J|>=2` or another subset applies.

### C0 Arithmetic T-checks

Check ring axioms and inverses for dual numbers and `Z/p^2` on `10^4` samples from `C/dual/<I>/samples` and `C/zp2/<I>/samples`. Compare dual partials with symbolic partials for S3 and S4. For S5, restrict to each coordinate line, interpolate the degree-at-most-8 polynomial from 9 distinct points, and compare its exact derivative. No finite-difference identity is used.

### C1 Rank classification

For every A2/B1 zero, compute all `m+1` partials by jets, classify singular iff every partial vanishes, and independently evaluate C-2′. **H_C2′:** SUPPORT the classifier iff agreement is 100% on every instance and target class. Recheck disagreements with the independent exact derivatives; persistent disagreement is a negative result for C-2′, not an ECDLP advance.

**C1.0:** on `p=7`, `y^2=x^3-x`, exhaustively scan S3 and require exactly the six permutations of `(0,1,-1)` as singular points; exhaustively scan S4 and require full C-2′ agreement. Report statistics by trivial, mixed-T target, mixed-T homogeneous, multi-x0, degenerate, planted, random, and arbitrary classes.

### C2 Ribbon obstruction

Draw `(alpha,beta)` independently per zero in canonical table order from `C/ribbon/<I>/alphabeta`, and compute `o(z)=alpha*S_a(z)+beta*S_b(z)`.

At a smooth zero, choose one nonvanishing partial and set its `delta_i=-o/S_i`, with other deltas zero. T-check `S_epsilon(z+epsilon*delta)=0`. The value `o` need not vanish.

At a singular zero, a lift exists iff `o(z)=0`; the K-lift below makes `o(z)=0` a theorem-backed prediction.

For every zero, construct a relation-preserving K-lift. Lift the first m points independently: for `y!=0`, hold x fixed and set `y_epsilon=y+epsilon*(alpha*x+beta)/(2y)`; at T, set `x_epsilon=x0-epsilon*(alpha*x0+beta)/f'(x0)`, `y_epsilon=0`. Use the complete group law to define the last lifted point as minus the sum of the first m lifted points. Check its reduction, then T-check `S_epsilon=0` on its coordinates. Use `F_{p^2}[epsilon]` for mixed points. At smooth zeros, check that the one-coordinate lift and K-lift differ by an element of `ker(grad S)`. At singular zeros, only the K-lift and `o=0` checks apply.

After independent symbolic recheck, failure of these theorem-backed lift checks is `HALT`, not a negative smoothness result.

### C3 Tangent principality and pullback

For each relation, sample tangent vectors from `C/tangent/<I>/v`: if `y!=0`, sample `delta_x` and set `delta_y=(3x^2+a)delta_x/(2y)`; if `y=0`, set `delta_x=0` and sample `delta_y`. Evaluate the invariant differential by `omega=delta_x/(2y)` away from 2-torsion and `omega=delta_y/(3x^2+a)` at 2-torsion.

Use complete projective addition over `F_p[epsilon]` and `F_{p^2}[epsilon]`, including vertical and infinity cases. T-check

`sum P~_i=O_epsilon iff sum omega(v_i)=0`.

For I2 pullback, T-check

`sum phi(P~_i)=O_epsilon iff sum P_i in {O,T} and sum omega(v_i)=0`,

and `omega'(dphi(v))=-omega(v)`, including at T by the pullback identity rather than 0/0 evaluation. Record mixed-T behavior.

### C4 `Z/p^2` scope

Lift z to canonical representatives in `[0,p)`, and lift a,b trivially. Draw eight coordinate delta vectors per zero from `C/lift/<I>/delta`.

At a smooth zero, use one nonvanishing partial and Hensel correction `delta_i=-(S(z~)/p)/S_i(z) mod p`; T-check `S(z~+p*delta)=0 mod p^2`.

At a singular zero, T-check that all eight values of `S(z~+p*delta) mod p^2` are equal and zero. Equality follows from vanishing gradient; zero follows from the smooth K-lift over `Z/p^2`. Persistent failure after symbolic recheck is `HALT`.

### H_C usefulness [pcc:unverified]

The hypothesis is: “some first-order construction yields membership information for an arbitrary target not computable from F_p-point data.” KILL iff L7 is proved `[pcc:unverified]`, C1 agrees, all smooth and singular C2 checks pass (with `o=0` required only at singular zeros), and C4 congruences hold.

SUPPORT would require a jet statistic at non-zeros that predicts decomposability on random-matched targets with binomial `p<0.01` on two instances. L7 predicts that no such statistic exists; this is a sanity hook, not an expected result. A confirmed C-2′ classifier supplies no asymptotic speedup `[pcc:unverified]` over the subset criterion.

## 5. Shared artifacts and run order

| Shared public input | Consumers |
|---|---|
| Fiber table `(I,p,a,b,d=-1)` | A0, B0 |
| Zero and sign-witness tables | A2, B1, C1, C2, C4 |
| I2 isogeny data `(x0,a',b')` | A2, B3, C3 |
| `F_{p^2}` embedding | A1, C2 mixed lifts |

Run: instance search -> A0/B0 -> A1 -> A2.0 -> A2/B1 -> C0–C4 -> B2 -> B3 -> B4 -> A3 -> B5 -> certificates.

Stage statuses are `PASS`, `NEGATIVE`, `SUPPORT`, `HALT`, `BLOCKED`, `TIMEOUT`, or `INCONCLUSIVE`. No absent artifact, timeout, or rank cap may be promoted to a mathematical negative result.

## 6. Lean and literature obligations

No `sorry` is permitted for a `PROVED` `[pcc:unverified]` release obligation. Record `#print axioms`, toolchain, dependency revisions, and status for each obligation.

- **L1:** fiber law for odd p and nonsquare d.
- **L2:** involution splitting and 2-torsion partial sums.
- **L3 (optional):** affine S3 root identity for `x1!=x2`; optional extension to the projective statement.
- **L4:** symmetric S3 identity.
- **L5:** group-homomorphism kernel relation.
- **L6:** prime-order exclusion of rational 2- and 3-torsion.
- **L7:** split-augmented-algebra existence equivalence.
- **L8:** first-order Taylor and smooth/singular lift criteria.
- **L9:** discriminant identity and `partial_X S3=0 iff f(x1)f(x2)=0`; not a singularity theorem.
- **L10 (`CITED`):** Semaev's summation-polynomial theorem and binary-form resultant vanishing iff a common projective root, computationally checked by A2.0.
- **L11 (optional):** singular affine S3 points are exactly all-2-torsion coordinate triples, checked by C1.0.
- **L12 (`CITED`):** first-order principality iff the invariant-differential sum vanishes, and `phi^*omega'=-omega`.

Statuses `[pcc:unverified]` are `PROVED`, `SORRY`, `NOT-ATTEMPTED`, or `CITED`. A `CITED` obligation must name a precise literature theorem and its pre-registered computational check. Panels relying on `CITED` with all required checks green are not downgraded solely for lacking a Lean formalization; unproved non-cited required obligations give `UNVERIFIED`.

## Appendix A — deterministic sampling and serialization

### A.1 Primitive draws

The pinned `rand_chacha` `next_u64` consumes 8 bytes and `next_u32` consumes 4. To sample uniformly from `[0,n)`, for `1<=n<2^64`, let `t=2^64 mod n`; draw u64 until `x>=t`, then return `x mod n`. Rejected draws remain consumed. To sample `[1,n-1]`, use `1+uniform(n-1)`. Uniform `Z/n` uses `uniform(n)`.

A field element is `uniform(p)`. A nonzero field element is `1+uniform(p-1)`. A sign bit is the low bit of `next_u32`. Random x sampling draws field elements until the requested on-curve/coset predicate holds. Canonical roots and signs follow §1.1. Planted witnesses use uniform indices into `F_E`, ordered by `(x,y)` with y canonical numeric order; rejection resamples the entire ordered witness.

Points for A1 are generated by uniform `F_{p^2}` x-coordinates (two independent `F_p` draws, real then s-coefficient), Tonelli–Shanks, and a sign bit after a successful root. Random pair tests draw points independently in their documented order.

### A.2 Contexts

The complete suffixes appended to `ecdlp-panel-v1.1/` are:

- `common/instance-search/<I>`
- `common/targets/<I>/planted`
- `common/targets/<I>/random`
- `common/targets/<I>/arbitrary-x`
- `common/controls/<I>`
- `A/fp2sample/<I>`
- `B/esample/<I>`
- `B/isohom/<I>/pairs`
- `B/randomize/<I>/k`
- `B/ic/<I>/ab`
- `C/ribbon/<I>/alphabeta`
- `C/tangent/<I>/v`
- `C/lift/<I>/delta`
- `C/dual/<I>/samples`
- `C/zp2/<I>/samples`

Each instance and purpose uses a distinct stream. Within a stream, instances/targets/zeros are processed in their canonical serialized order. The RNG byte position is recorded after every stage, including rejected draws.

### A.3 Serialization

Integers serialize as fixed-width little-endian unless JSON decimal schema explicitly applies. Field and extension elements use canonical representatives. Points use infinity tag 0 or affine tag 1 followed by `(x,y)`. Polynomials use sorted exponent vectors and canonical coefficients. All maps use `BTreeMap`; all sets and relation witnesses are sorted before hashing. Tuples use increasing numeric x; sign bits use 0 for positive and 1 for negative, lexicographic order, with the first sign fixed positive when quotienting global negation. JSON objects have sorted keys and arrays retain the specified canonical order.
