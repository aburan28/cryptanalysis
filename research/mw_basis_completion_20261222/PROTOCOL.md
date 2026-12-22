# Mordell–Weil basis completion with known-log reductions

Protocol `EXP-MW-BASIS-COMPLETION-20261222-V1`, frozen before implementation and outcomes. Tracking draft
cryptanalysis#3388. This is a finite discriminating control for a global-relation mechanism, not a natural-yield,
novelty, general-recovery or performance experiment.

## Question and exact construction

Can a target-dependent rational lift supply a non-tautological global relation that determines an arbitrary
coordinate target after reduction, without introducing an auxiliary elliptic-curve discrete logarithm?

The fixed public source instance is `E/F_67: y^2=x^3+3x+5`, prime subgroup order 53 and generator `G=(1,3)`.
The evaluator visits every `d=1,...,52`, constructs `[d]G`, and passes only its affine coordinates to the solver.
For a target `(x,y)` with `x != 1`, use its least nonnegative integer representatives and construct

`a_Q=(y^2-x^3-6)/(x-1)`, `b_Q=6-a_Q`, `E_Q/Q: y^2=x^3+a_Q*x+b_Q`.

Thus `G~=(1,3)` and `Q~=(x,y)` are exact rational points, and `(E_Q,G~,Q~)` reduces to `(E,G,Q)` modulo 67.
The two excluded coordinate cases are exactly `Q=G` and `Q=-G`; they are classified as forced known group sums,
not honest global-relation successes.

On each `E_Q`, enumerate rational `x=u/v` with `|u|<=4`, `1<=v<=3`, `gcd(|u|,v)=1`, in lexicographic order
`(v,|u|,u)`. Accept both signs of `y` when `x^3+a_Q*x+b_Q` is an exact rational square. Retain at most six
points total including mandatory `G~,Q~`, ordered by the enumeration; duplicates are removed. This is an
integral/rational-point availability screen, not a height-density measurement.

## Height-pairing sublattice and relation certification

For the retained points, compute a numerical Néron–Tate height-pairing Gram matrix using the duplication limit
`hhat(P)=4^-N*h(x([2^N]P))`, `N=8`, and
`<P,R>=(hhat(P+R)-hhat(P)-hhat(R))/2`. These floating values are proposals only. They are not a certified
Mordell–Weil basis, a proof of independence, or a new raw-height harvest.

Greedily complete a numerical independent sublattice. At a residual at most `0.02`, solve the basis Gram system
and rational-reconstruct each coordinate with denominator at most 12. Every proposed relation must be certified
by exact rational short-Weierstrass addition. Independently, reuse the exact multi-prime modular-kernel/LLL
relation search with four auxiliary primes, coefficient bound 64 and at most 32 exact rational checks. A relation
is admitted only after exact global group replay in the standard infinity-origin law.

Classify and quotient every certified relation by these exact rules:

- **Negation:** two inverse points with coefficients `(1,1)` up to global sign.
- **Line:** three signed collinear points with absolute coefficients one and standard sum zero.
- **Conic:** a nonnegative degree-six effective divisor, including multiplicities, whose exact sum is zero.
- **Known group sum:** the forced `Q=G`, `Q=-G` cases or a relation solely among tracked combinations of `G~,Q~`.
- **CM automorphism:** a two-point relation explained by the exact `j=0` or `j=1728` automorphism.
- **Forced hyperplane:** none is imposed by this two-point short-Weierstrass fit; any such classification requires
  an explicit determinant/incidence certificate and cannot be inferred from a lift's existence.

Only the residual relations enter the target system. Every extra enumerated point receives a separate unknown
reduction logarithm. If a relation has auxiliary coefficients, recovery requires enough independent relations to
determine all of those logarithms simultaneously. Discarding an unknown auxiliary column or assigning its log by
enumeration is a correctness failure.

## Honest success, kill and control gates

Let the modular variables be `d,z_1,...,z_k`. A certified standard relation gives
`c_Q*d + sum_j c_j*z_j = -c_G (mod 53)`. Exact prime-field RREF must determine `d` uniquely. The evaluator then
independently checks `[d]G=Q`; a wrong replay invalidates the implementation.

- **Honest positive mechanism control:** at least one non-forced target has a certified residual global relation,
  the full auxiliary system determines its target coefficient, and coordinate-only replay succeeds. A planted
  dependence never satisfies this gate.
- **Bounded honest null:** all 51 non-forced targets complete with no qualifying residual relation, all controls
  pass, and every failure is retained. This excludes only this frozen curve family, point box and relation search.
- **Unresolved:** an arithmetic, custody, planted-control, unknown-log-rank or replay check fails, a resource cap
  is reached, or the frozen runs cannot be launched under the checkpoint rule.

Mandatory controls:

1. **Planted dependence positive control:** on `E/Q:y^2=x^3+3x+5`, use `G~=(1,3)`, `H~=(-1,-1)` and
   `T~=G~+H~=(4,-9)`. Height completion must propose or exact search must find `T~-G~-H~=O`, and exact replay
   must accept it. This is implementation qualification only.
2. **Independent-height control:** the same height routine must not emit an exact relation between `G~` and `H~`.
   Numerical nonzero determinant is not promoted to a proof of rank two.
3. **Unknown-log control:** one relation containing both the target and one undetermined auxiliary must not recover
   a scalar. Adding an independent determining relation and checking the resulting full system is the positive
   linear-algebra control.
4. **Forced controls:** `Q=G` and `Q=-G` must be classified before lift search and excluded from honest positives.
5. **Replay:** two complete frozen invocations must produce byte-identical mathematical JSON. No timing comparison
   is made.

## Cost and execution limits

For every target retain the curve coefficients, all retained points, numerical Gram matrix and sublattice indices,
all proposed/certified/classified relations, auxiliary rank, candidate or failure, and evaluator replay. Count
rational-x evaluations, rational-square tests, exact global additions/doublings, height duplications, height
pairings, modular auxiliary group operations, LLL calls, exact rational relation certificates, modular RREF
operations, source group operations and independent replay group operations. Their unweighted sum is a diagnostic
work unit with every stage included; it is not calibrated against Pollard rho and supports no speed claim.

Resource ceiling per complete invocation: 200,000,000 diagnostic operations and 300 seconds. Exceeding either is a
retained unresolved run. No paid job, production target or benchmark record is used. Raw reports and qualification
logs belong under `raw/` with the repository artifact rules.

Before any frozen experiment launch, run `scripts/checkpoint.sh gate` and an S3 `scripts/checkpoint.sh push`.
If S3 remains unavailable, do not switch transports to admit the experiment: unit and separate development
controls may run, while both frozen all-target runs remain explicitly unexecuted and the blocker is recorded.

## Sources checked and scope

Accepted atlas rows `LEAD-ICP-char0-lifting-xedni-smoothness` and
`LEAD-ICP-lift-fixed-rank-fresh-mask-over-q`, `KN-LIT-021`, the prior
`research/prime_lifting_e2e_20261220/REPORT.md`, and `problems/lifts-only-decode-existing-short-relations.md`.
The research-kb executable is unavailable and the lead-atlas wrapper fails on its missing `orchestration` import;
the accepted primary files are the fallback, not evidence of novelty. This construction uses a target-dependent
curve and additional rational points, not the closed fixed-rank fresh-mask-only scope. It does not repeat the
rank<=2 harvest or raw-height measurements.

A qualifying finite relation would justify only a fresh exact arithmetic/cost successor. General recovery requires
a construction with charged total cost `o(sqrt(r))`, coordinate-only fresh-target evaluation and independent
same-target Pollard-rho comparison. No such conclusion follows from this control.
