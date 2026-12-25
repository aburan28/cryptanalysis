# M6 — Proof-complexity floor for the bit-encoded Semaev system

**Lead**: Mythos v3 Lead 6 (answers/mythos-v3.md; claude-mythos-5-1) —
PSEUDO-SLOPE (Mythos's one-month bet)
**Fields mixed**: proof complexity (Sherali-Adams / SoS / Polynomial Calculus
degree lower bounds via pseudo-expectations — Grigoriev's Omega(n) bound for
knapsack; Buss-Grigoriev-Impagliazzo-Pitassi for modular counting; Lasserre
hierarchies as the algorithmic side) x commutative algebra (Castelnuovo-Mumford
regularity of the Semaev ideal with Boolean bit axioms b^2 = b; Macaulay matrices
as the shared object of F4, SA and CDCL learning) x analytic number theory
(Weil-type equidistribution of low-degree moments of the bits of x(P) — the natural
source of a pseudo-expectation that fools low-degree tests).
**Status**: `open` — pre-registered, not run

## Claim

Attacks the slope barrier from the other side: is 0.125/bit a property of F4 or of
the problem? Encode x_i = sum_j 2^j b_{ij}, b_{ij}^2 = b_{ij}, S_{m+1}(x, x_R) = 0
over F_p (or the lab's Kummer-tower/MILP-with-carry encoding, where the modular
equation becomes S(x) = p*w with bounded integer w; the S3 no-wrap condition is a
linear SA constraint). Two outcomes, both decisive. Positive: if the SA level (or
SoS degree) at which the relaxation becomes integral/refuting stays O(1) or
O(log p) as p grows for m >= 3, then decomposition costs quasi-polynomial time,
and with m = 5 (|V| = p^{1/5}, sparse LA p^{2/5}) the pipeline beats p^{1/2} —
the only route in the document to an actual L-exponent change. Negative: if the
tightness level grows linearly in bits (predicted ~ 0.125/bit, matching F4 by
Lazard's regularity correspondence), the slope barrier becomes a proof-complexity
statement and the MILP/CDCL/SA/equation-budget lanes die together; the theorem
candidate is then a degree lower bound c*bits built from a pseudo-expectation whose
degree-d moments are the uniform-on-V^m moments corrected by the Fourier expansion
of 1[sum P_i = R], with the nontrivial-character terms controlled by M1's character
sums.

## Cheapest discriminating test

m = 3 (S_4, degree 4 per variable), bit length per variable b in {4,5,6,7,8}
(p ~ 2^{12..24}), 100 random targets per b, half decomposable. Run SA levels 1-5
with HiGHS and SoS degrees 2-6 with SCS (degree 6 on 24 bit variables: moment
matrix ~ C(27,3) ~ 3*10^3, trivial; on 40 variables ~ 1.2*10^4 rows, ~ 1.2 GB,
feasible). Record the minimal level that certifies infeasibility or yields an
integral point; fit level vs b; compare with the F4 slope on the same instances via
M5's harness. Cost: ~ 50-200 core-hours, well under the 44 GB cap. Expected signal:
level slope >= 0.1/bit (kill).

## Pre-registered falsifier

Level slope <= 0.03/bit across b = 4..8 with the same trend at m = 4 would falsify
the barrier hypothesis and justify a dedicated program; level slope >= 0.1/bit
kills the six lanes below and promotes the lower bound to the Lean frontier as a
theorem target.

## Merge map

Subsumes Sherali-Adams level / MILP nodes, Macaulay span as CDCL propagator, A7
equation-budget attempt, shared-coefficient membership circuits, S3 no-wrap
closedness screen, bilinear section presentation (the chord determinant is the
bidegree-(1,1) presentation of the m = 2 fibre; chaining through auxiliary points
gives an all-bilinear system whose SA/SoS behaviour is exactly what this lead
measures). Independent of correlated targets for sub-quadratic linear algebra (LA
is not the binding barrier for prime fields; leave it as engineering).

## Cross-references (house lane)

L6 Orbit propagator runs the C5 kill screen on the equivariant Macaulay-CDCL
arm; if M6's negative outcome fires (level slope >= 0.1/bit), the CDCL branch
dies together with it — run M6's level fit first when the harness is shared. L2's
staircase invariant explains the F4 side of the same regularity correspondence
(Lazard): M6 measures the SA/SoS side.

## Prior-art check

"pseudo-expectation"/"pseudoexpectation": 0 hits in both corpora (verified
2026-12-21). The SA/MILP live label is subsumed, not duplicated. SA/SoS =>
algorithm if level bounded: theorem. F4-degree ~ regularity: theorem (Lazard) for
the zero-dimensional case; the Boolean-axiom variant is standard. Degree lower
bound via Weil-equidistributed pseudo-expectation: speculation — the
trivial-character pseudo-expectation does not satisfy the exact vanishing, so the
construction needs the Fourier correction to be made rigorous. Probability of the
positive outcome: 1-2%.

## Cost and hardware

~50-200 core-hours, <= 44 GB; `exp compute` with durable checkpointed jobs (long
SoS runs). Rust-first for the encoding and the harness; HiGHS/SCS are the external
solvers (labelled; the moment-matrix construction is the suite work).

## Launch

1. Build the bit-encoded Semaev system with the carry encoding; freeze the target
   seed manifest (100 targets per bit length, half decomposable).
2. Run SA levels 1-5 (HiGHS) and SoS degrees 2-6 (SCS) across b = 4..8.
3. Fit level vs b; compare with the M5 F4 slope on the same instances.
4. Apply the pre-registered decision; on a negative, open the Lean lower-bound
   obligation with M1's character sums.

## Artifacts and evidence

- `answers/mythos-v3.md` §Lead 6 + §3 (one-month bet).
- RESULT.md (pending — create when run).
