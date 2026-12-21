# Experiment protocols for the crossmath-leadmix batch (2026-12-20).
# Sources: answers/house-lane.md (house-lane consultant lane, dedup-verified
# against the 2026-12-18 random-math batch, the 304-record heatmap, the lead
# atlas and the mythos-rho live set). Each protocol carries the corpus four
# fields: claim / cheapest discriminating test / pre-registered falsifier /
# status, per the mythos-run-rho/LEADS.md closing rule.

EXPERIMENTS = {}

EXPERIMENTS["L1-quenched-census"] = """\
# L1 — Quenched census: the replica tilt budget for factor-base yield

**Lead**: house-lane L1 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: disordered systems (replica method, quenched/annealed free
energy) x additive combinatorics and finite Fourier analysis on E(F_p) (additive
energy, spectral moments) x large deviations / importance sampling.
**Status**: `open` — pre-registered, not run

## Claim

Every prime-field IC cost model assumes the annealed decomposition probability
Pr[R in mF] ~ H^m/(m! r). The exact all-target census (GM-1 instrument: N_m(Q)
by length-r FFT convolution of the factor-base indicator over Z/r) gives the
full distribution of N_m(Q), not just its mean. The new objects are the quenched
rate function I(s) of s = N_m(Q)/<N_m> and the higher cumulants kappa_3..kappa_5
(kappa_2 is the refuted identity record 9b7fa3 — a floor, not a lever). Two
outputs: (i) the exact tilt gain G = max_w E_w[relations/query] / E_uniform — a
hard upper bound on every smart-target mechanism; (ii) the best cheaply
predictable tilt (degree-d polynomial filters on x(Q) — what an F1/MOON-8
feature span could realize). Barrier attacked: factor-base yield (the ceiling
on all yield mechanisms) and the information budget of the F1 program.

## Cheapest discriminating test

Rust module `suite/src/cryptanalysis/replica_census.rs` (new; GM-1-style FFT
machinery). Prime-order curves p = 65537, 1048583, 16777213, 33554467 (ecdb-
verified or least-b scan); factor base F = interval {x in [0,B)}; m = 3 with
B = floor(r^(1/3)) and m = 2 with B = floor(r^(1/2)); exact census by Bluestein
FFT over Z/r (r <= 2^25: ~256 MB); extract kappa_j, j <= 5; Poisson comparison
over all r targets; compute G exactly and the degree-d predictable tilt
(d in {1,2,3} filters fitted on half the targets, evaluated on the other half).
<=6 CPU-hours under `exp compute`, <=8 GB. Signal: G >= 3 and kappa_3 or
kappa_4 outside the Poisson band at 5 sigma => tilt is real and F1 is worth
scaling; G < 1.5 => every feature-learning target predictor is capped.

## Pre-registered falsifier

On >=2 of 4 curves and both m in {2,3}, the empirical N_m distribution matches
Poisson(mu) within 5 sigma in total variation => I(s) == 0, G = 1: dead as an
attack, surviving only as a bound on F1/C4.

## Merge map

Supplies the gold-standard instrument and information bound for F1 unsupervised
U2 character learning (MOON-8) and for correlated targets for sub-quadratic
linear algebra (SUBEXP-3/C4). Reuses the prior-batch GM-1 census as instrument.
Independent of L2-L8.

## Prior-art check

kappa_2 identity: 9b7fa3 (reused as known floor, not re-derived). GM-1
(prior batch): census + energy certificate — instrument reused; the distribution
beyond kappa_2, the rate function and the tilt budget appear nowhere there, nor
in FA-1/GM-2. Refuted, not duplicated: b8d3b0 (energy of x(kP), L<p — different
statistic), b2 subcube prefix bias (different locality), F3 coord spectrum null.
Heatmap: 0 hits for "replica", "rate function", "tilt", "importance" (verified
2026-12-20).

## Cost and hardware

<=6 CPU-hours, <=8 GB, `exp compute`. Rust-first: new module under
`suite/src/cryptanalysis/` with unit controls and the clippy gate.

## Launch

1. `exp build -- cargo build --release --lib` in suite if not built.
2. Implement the census (FFT convolution over Z/r) with a planted-control test
   (known decomposition counts must be recovered exactly).
3. Run the four-curve panel; freeze the seed manifest before any random draws
   (docs/experiment-seeds.md).

## Artifacts and evidence

- `answers/house-lane.md` §Lead 1 (full mechanism text).
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["L2-staircase-slope"] = """\
# L2 — Staircase slope: tropical initial-ideal prediction of the fall-degree slope

**Lead**: house-lane L2 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: tropical geometry (initial ideals, Newton polytopes, weight-
vector LP) x commutative algebra (Hilbert-Poincare series, solving degree,
regularity) x convex optimisation (LP over tropical weight space).
**Status**: `open` — pre-registered, not run

## Claim

The live slope barrier (ENC-0.1 C-step law d_F = 4 + floor((t-2)/4), 0.125
bits/unknown vs the 0.017-0.066 bits parity band; A3/A4 memory-blocked cells)
has a rigorous invariant underneath: the Hilbert function of R/I_K for the
Kummer ideal I_K. Tropical deformation: for a weight vector w the initial ideal
in_w(I_K) is monomial, has the same Hilbert function, and is read off the
generators' Newton polytopes by LP, not by F4. The slope question becomes a
density question: the standard-monomial (staircase) density of in_w(I_K)
predicts the fall-degree. Payoffs: (i) if some w gives a sparse staircase, the
solving degree drops below the F4 wall — a genuine slope improvement; (ii) the
prediction costs less than the F4 solve it predicts (setup-cost attack). The
invariant also explains why presentation changes cannot move the slope:
bilinear section presentations, chained x-doubling and Macaulay
reparametrisations are invertible linear changes of the same ring, and the
Hilbert function is invariant.

## Cheapest discriminating test

Rust: extend `suite/src/cryptanalysis/f4_fp_tower.rs`/`pkm_criterion.rs` with
an initial-ideal mode (reuse the HornerQuad/QuotDiv reduction machinery to
monomial systems). Cells: the ENC-0.1 d_F ladder cells t = 1..6 already run
(Kummer g*mu_{2^t}, P-224-shape primes, 31-32-bit solving degrees — rerun at
the same cells with the tropical mode), plus the A1 radix-3 cell at |V| = 2^18
if it fits 44 GB. Per cell: (a) measured fall-degree slope (existing slope
tracking); (b) in_w(I_K) at degree-reverse-lex w via LP on the Newton
polytopes; (c) staircase density vs measured slope. <=20 GB, <=8 CPU-hours
under `exp compute`. Signal: staircase density tracks the measured slope within
10% across >=3 ladder levels => invariant real and prediction cheaper than
solve; >30% underprediction => the initial ideal does not capture F4 behaviour
and the lead downgrades to an obstruction.

## Pre-registered falsifier

At the largest runnable cell, computing in_w(I_K) (LP + staircase enumeration)
costs more than 2x the F4 solve time it predicts => the invariant is right but
unusable: dead on setup cost.

## Merge map

Subsumes the invariant role of Sherali-Adams level / MILP nodes (the staircase
is the exact algebraic invariant, read off the Newton polytope instead of
solved). Merges with the S3 no-wrap closedness screen (wrap events = staircase
closures). Makes bilinear section presentation and chained x-doubling base
corollaries (Hilbert invariance) — those two live leads lose their exponent
hope and keep their presentation role.

## Prior-art check

Prior batch: AG47 (sparse resultants — NO-GO on degrees), AG48 (multigraded
Hurwitz forms — NO-GO), CT-3 (norm functionals — different object),
structure-first B Card 2 (eliminant degrees). Heatmap refuted: 9067a2 (PC
refutation degree), 506334 (Nullstellensatz degree), 7b46cc (flattening-rank
floor), e064f5 (rank-drop locus) — all degree invariants; none a Hilbert
function or initial ideal. "tropical"/"initial ideal"/"staircase": 0 hits in
the 304 records and the random-math batch (verified 2026-12-20). The suite
tracks fall-degree slopes but never predicts them from an invariant.

## Cost and hardware

<=20 GB, <=8 CPU-hours, `exp compute`. Rust-first: initial-ideal mode in the
existing tower modules; Hilbert-function invariance under tropical deformation
is a Lean theorem candidate (standing owner rule: formalise when feasible).

## Launch

1. Reuse the ENC-0.1 ladder cells (same instances, same seeds discipline).
2. Implement in_w(I_K) by LP on Newton polytopes for the Kummer generators.
3. Report staircase density vs measured slope per level; apply the
   pre-registered decision.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 2.
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["L3-stride-calculus"] = """\
# L3 — Stride calculus: expander stride patterns for the IC relation matrix

**Lead**: house-lane L3 (answers/house-lane.md; 2026-12-20) — the one-month bet
**Fields mixed**: spectral graph theory (expansion / Cheeger gap of the
relation graph) x representation theory of Z/r (Paley/Singer difference sets as
explicit expander stride patterns; characters as the eigenbasis) x numerical/
commutative algebra (displacement rank; Wiedemann vs structured solvers).
**Status**: `open` — pre-registered, not run

## Claim

The relation matrix M (rows = collected relations over factor-base logs, plus
the target log k) is where m = 3 subexponential IC either wins or dies: the SCB
target (prior-batch Card A) needs quasi-linear LA at B ~ r^(1/4), and no
current lane has one. The stride pattern {(a_j,b_j)} of R_j = a_j P + b_j Q
controls two competing invariants of M: (i) additive structure — arithmetic-
progression strides (R_0 + jT, the SUBEXP-3 correlation) give near-low
displacement rank and fast structured solves; (ii) expansion — difference-set
strides (Singer (r^2+r+1, r+1, 1) sets for r = 2^k-1, Paley-type coset patterns
otherwise) make the target-difference multiset an expander in Z/r with every
nontrivial character sum O(sqrt r), by explicit construction and without Weil
input, keeping the relation hypergraph connected so rank grows to full at the
minimum query count (no stuck phase). The lead is the calculus: compute both
invariants across a family of stride patterns (AP, expander, random, hybrid
AP+expander) and find the pattern minimising collection + LA wall time.
Subsumes SUBEXP-3 (AP strides only) and promotes the stride to a controlled
variable. Barrier attacked: linear-algebra cost and the collection stuck phase.

## Cheapest discriminating test

Rust module `stride_calculus.rs` over the `ic_engine.rs`/`pollard_rho.rs`
harnesses. r ~ 2^20 prime-order curve (p scanned or ecdb), B = 2^10, m in
{2,3}; four arms: (A) AP stride R_0 + jT; (B) Singer/Paley expander stride;
(C) random stride; (D) 50/50 hybrid. Per arm: rank-growth curve; empirical
displacement rank of M (standard displacement operator); Wiedemann and
structured-solver wall time on the collected matrix. Controls: planted
log-aligned stride (positive control must fire); matched random null; seed
manifest per docs/experiment-seeds.md. <=16 GB, <=8 CPU-hours. Signal: some
hybrid arm dominates every pure arm by >=2x on the combined metric
(queries x LA time); if all arms sit within 10% on every invariant, stride is
not a lever and the LA cost is density-fixed — dead.

## Pre-registered falsifier

Displacement rank and rank-growth curves within 10% across all four arms on
>=2 curves => stride pattern does not control M's structure: dead (and
SUBEXP-3's premise is confirmed dead with it).

## Merge map

Subsumes correlated targets for sub-quadratic linear algebra (SUBEXP-3/C4):
arm A is its special case; arm D is the new hypothesis. Merges with
relation-graph rank accounting (LEAD-ICE-relation-graph-rank-large-prime, live
engineering): expander strides make per-query rank accounting predictable.

## Prior-art check

Heatmap: "displacement", "Toeplitz", "stride", "Krylov", "Wiedemann",
"minimal polynomial", "block Wiedemann": 0 hits (verified 2026-12-20).
SUBEXP-3 reuses existing 16-24-bit relation sets and never touches stride
design. Prior batch: MG M1/M2/M3 are walk-stage spectral analysis and lower
bounds, not the LA matrix; FA-3 (moment/Hankel correspondence) is extraction
from the walk operator — a different operator (note: FA-3's text names Krylov
methods explicitly; this lead is distinct — it controls the relation matrix,
not the walk operator). Difference sets appear nowhere (0 hits, verified).
Wiedemann appears in the prior batch only as solver-cost references, never as a
stride-design invariant.

## Cost and hardware

<=16 GB, <=8 CPU-hours, `exp compute`. Rust-first: new module under
`suite/src/cryptanalysis/` on the existing harnesses; difference-set
constructions and character-sum bounds are theorem-grade (Lean candidate).

## Launch

1. Weeks 1-2: Rust implementation + the four-arm panel at r = 2^20 (decision
   gate: any arm >=2x on the combined metric).
2. Weeks 3-4: scaling to r = 2^24 and the displacement-rank structured-solve
   arm.
3. Apply the two-sided falsifier; record nulls as closing SUBEXP-3 with a
   measured reason.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 3 + §3 (the one-month bet).
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["L4-diffusive-schedule"] = """\
# L4 — Diffusive schedule: driven-diffusion collection scheduler

**Lead**: house-lane L4 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: nonequilibrium statistical mechanics (driven diffusive
systems; KPZ-type scaling of fluctuation curves) x Markov-chain theory
(collision chain over a growing log database) x optimal stopping / convex
optimisation (stopping-time problem as an SDP).
**Status**: `open` — pre-registered, not run

## Claim

Relation collection is a driven particle system: queries arrive, each
annihilates (inserts a relation into the growing database) or passes; the
birthday analysis assumes independent uniform trials and a fixed budget B + eps.
In reality the rank-growth curve R(t) is stochastic, its variance is not
negligible at B ~ r^(1/4), and the optimal stopping time t* — stop when expected
rank reaches B - 1 with a verified-relation buffer — beats the fixed budget by
the variance term. The driven-diffusion / Fokker-Planck calculation gives R(t)
and Var R(t) in closed form (diffusive scaling R(t) ~ B*f(t/B^2)); the
optimal-stopping SDP gives t*. Barrier attacked: setup cost (fewer wasted
queries) and linear-algebra cost (fewer over-collected relations, hence a
smaller matrix). This is a scheduler, not a relation source: it reaps the same
yield faster.

## Cheapest discriminating test

Rust simulation over the `ic_engine.rs` harness: r = 2^22, B in {2^10, 2^12},
m in {2,3}, 200 seeds per cell (frozen seed manifest): empirical R(t) curves;
cumulant fit against the diffusive prediction; realised total cost at
(a) fixed budget B + 10%, (b) SDP optimal stopping. <=8 GB, <=6 CPU-hours.
Signal: optimal stopping saves >=10% of queries at m = 3 (where over-collection
is worst) while the empirical curve stays within 10% of the diffusive
prediction; savings <2% or a failed fit => dead.

## Pre-registered falsifier

Empirical R(t) deviates >10% from the diffusive mean-field prediction at
t = B on >=2 of 4 cells => mean-field model wrong; or optimal-stopping gain
<2% => not worth building. (Either kills.)

## Merge map

Merges with L3 (expander strides change the diffusion constant; the scheduler
must be stride-aware) and with SUBEXP-3/C4 (correlated strides enter as a drift
term).

## Prior-art check

Prior batch: GM-3 gives expected cost, not the distribution or a schedule; SCB
(Card A) gives expected trial counts, no stopping rule; DG/M2 yield thresholds,
no scheduling. Heatmap: CL-B12 (early abort of hopeless targets, engineering) is
per-target abort — this is a global schedule; "residual/large-prime partials"
(refuted) and "decomposition probability audit" (refuted) are different classes;
"driven", "KPZ", "stopping": 0 hits (verified 2026-12-20).

## Cost and hardware

<=8 GB, <=6 CPU-hours, `exp compute`. Rust-first: simulation module on the
existing harness; diffusive scaling and optimal stopping are heuristic — label
as engineering unless variance compounds across stages (then an advance).

## Launch

1. Freeze the seed manifest (200 seeds x 4 cells) before any run.
2. Implement the R(t) recorder and the two cost arms.
3. Apply the pre-registered decision; report as engineering unless an exponent
   effect is measured.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 4.
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["L5-cubic-inverse"] = """\
# L5 — Cubic inverse: Gowers U^3 inverse theorem as a relation source

**Lead**: house-lane L5 (answers/house-lane.md; 2026-12-20) — the cheapest
discriminating experiment in the set
**Fields mixed**: higher-order Fourier analysis (Gowers U^3 norm; inverse
theorem: large U^3 => correlation with cubic phase functions / 2-step
nilsequences) x additive combinatorics x arithmetic geometry of E(F_p) (theta
translates and Heisenberg structure as the finite-field home of 2-step
nilsequences).
**Status**: `open` — pre-registered, not run

## Claim

The live lead 6a9a3d measures U^3 of the log image of F_beta = {x < p^beta}.
The new step is the inverse theorem as a constructor: if U^3(A) >= eps for the
log image A of the factor base, the inverse algorithm exhibits an explicit
cubic/nilsequence character Phi with |sum_{P in A} Phi(P)| >= eps' — and on
E(F_p) the 2-step nilsequences are theta-translate character sums, computable
by point counts. A large U^3 then yields a weighted relation source: the
nilsequence-weighted m-tuple count sum_{P in F} Phi(P)*N_{m-1}(-P) counts
decompositions with weights, biasing collection toward the correlated stratum —
a relation source beyond sumsets, at cubic order. Distinct from every nulled
U2-level statistic: the quadratic-phase exponential sum (refuted, null 9/9
decisive curves) is a quadratic phase; U^3 is cubic, and an inverse construction
is a different object from a band check.

## Cheapest discriminating test

One curve with n <= 2^16 (the 6a9a3d plan): beta in {0.3, 0.4, 0.5, 0.6};
compute U^3 of the log image of F_beta by 4 Bluestein FFTs (minutes); nulls =
20 random negation-closed subsets + planted quadratic control (must fire). For
any A outside the band: run the cube-conditioning inverse (Gowers rank-1
decomposition) and measure the correlation of the recovered Phi with the m =
2/3 decomposition indicator. Rust, <=8 GB, <=1 CPU-hour. Signal: U^3 outside
the band at >=2 beta values with correlation >=0.05 => a cubic relation source
exists and the inverse is computable; inside the band => the log image is
U^3-random and the whole higher-order branch is dead.

## Pre-registered falsifier

U^3 of the log image inside the random band at every beta (the outcome the
orbit-sequence sibling dc7411 found) — the band check itself, minutes, kills
the lead.

## Merge map

Subsumes Gowers U^3 of the log image (6a9a3d): its measurement is step 1; the
inverse construction is the new content. Merges with F1 unsupervised U2
character learning (MOON-8): U2 is the quadratic case of the same program; the
Cubic Inverse supplies the cubic analogue, and L1's tilt budget caps both.

## Prior-art check

Refuted, not duplicated: dc7411 (U^3 of orbit sequences — different object),
b8d3b0 (energy of x(kP), L<p — U2 level), LEAD-EXO-quadratic-phase-small-x-
leakage (quadratic-phase sums — U2-type, null), 9b7fa3 (variance identity).
Unexamined siblings: 6a9a3d (subsumed), MOON-8 (merged). Prior batch: FA-1/GM-1
(U2 energy certificates), FA-3 (moment/Hankel — different transform), DG/M2
(mean yield only). Heatmap: "nilsequence", "inverse theorem": 0 hits (verified
2026-12-20).

## Cost and hardware

<=8 GB, <=1 CPU-hour, `exp compute`. Rust-first; the inverse theorem for Z/N is
theorem-grade (Gowers/Green-Tao/Ziegler); nilsequence-theta equidistribution on
E(F_p) is heuristic; the relation-construction step is speculation.

## Launch

1. Pick the 6a9a3d instance (n <= 2^16 prime-order curve; ecdb lookup first).
2. Implement U^3 via 4 Bluestein FFTs + null panel + planted control.
3. If outside the band: cube-conditioning inverse and correlation measurement.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 5 + §2 (cheapest experiment).
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["L6-orbit-propagator"] = """\
# L6 — Orbit propagator: equivariant Macaulay CDCL propagator

**Lead**: house-lane L6 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: equivariant machine learning (learned solvers equivariant
under group actions) x representation theory of Z/r (regular representation;
orbit decomposition of clauses and monomials) x SAT/CDCL (clause learning,
propagation) x commutative algebra (Macaulay span).
**Status**: `open` — pre-registered, not run

## Claim

The PDP CNF of the m-term Semaev system over F_p carries a hidden Z/r symmetry:
relabelling the log coordinates permutes solutions, and the target k shifts the
system. The live C5 lead (Macaulay span as CDCL propagator, prior 0.005) learns
clauses over monomials of the Macaulay matrix. The equivariant version learns
clause orbits under the Z/r action: one orbit representative plus stabiliser
codes, shrinking the learned model by a factor of r and generalising across
targets at no extra per-conflict cost. The representation-theoretic constraint
is rigorous (the propagator commutes with the regular representation; orbit
computation is exact linear algebra over Z/r); the learning gain is heuristic.
Barrier attacked: setup cost (propagator construction) and PDP solving degree
(propagation strength per learned clause).

## Cheapest discriminating test

At the C5 kill-screen scale: m = 3 system, B = 8, D = 3; train two propagators
on identical training targets — the C5 baseline (plain Macaulay-span clauses)
and Orbit Propagator (orbit-clauses; orbit sizes from the exact Z/r action on
monomials); measure clauses fired per conflict and field ops per triple on
held-out planted + random targets, under the C5 kill gate (e lower CI >= 0.7,
or >=100x enumeration field ops per triple, kills both arms). Rust in
`suite/src/cryptanalysis/` (hooks into `sat.rs`/`sparse_macaulay.rs`), <=8 GB,
<=4 CPU-hours. Signal: the equivariant arm fires >=1.5x more clauses per
conflict at equal model size and passes the C5 gate => equivariance is a free
generalisation; otherwise the branch is dead.

## Pre-registered falsifier

The C5 recorded kill screen itself: if the equivariant propagator does not beat
the non-equivariant baseline at equal model size (or either arm hits e lower CI
>= 0.7), the whole branch is dead, C5 included.

## Merge map

Subsumes Macaulay span as CDCL propagator (C5/MOON-2): the equivariant
restriction is a strict generalisation at equal cost. Merges with F1 unsupervised
U2 character learning (MOON-8): the feature span is the U2 case; the orbit
propagator is its clause-level analogue.

## Prior-art check

Refuted: MOON-1 (ladder-CNF SAT + clause reuse — no equivariance), MOON-7 (BDD
compressibility), MOON-9 (physics solvers on Semaev QUBO — solver class, not
propagator). Unexamined: fec899 (CDCL slope on direct CNF — measures slope,
does not learn). Prior batch: CT-1 (coend resultant harvesting — algebraic, not
learned). Heatmap: "equivarian", "orbit clause": 0 hits (verified 2026-12-20).

## Cost and hardware

<=8 GB, <=4 CPU-hours, `exp compute`. Rust-first; equivariance constraint and
orbit computation are theorem-grade; the learning gain is heuristic (C5 prior
0.005; expected outcome null to marginal).

## Launch

1. Build at the C5 kill-screen scale; reuse the C5 harness and gate.
2. Train both arms on identical targets; measure per-conflict clause fire and
   field ops per triple.
3. Apply the C5 kill gate to both arms; record the verdict.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 6.
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["L7-volcano-router"] = """\
# L7 — Volcano router: isogeny-route descent scheduler

**Lead**: house-lane L7 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: arithmetic geometry of isogeny volcanoes (canonical heights,
volcano levels, endomorphism conductors) x graph algorithms (Dijkstra shortest
path on the isogeny graph) x transfer economics (ecdb priced DLP transfers).
**Status**: `open` — pre-registered, not run

## Claim

Target descent (the TD stage) is the most target-dependent IC phase, and
descent-tree depth depends on the curve the target is decomposed on: yield is
isogeny-invariant (refuted record LEAD-ICP-isogeny-transported-relation-yield),
but the shape of the descent tree — branching driven by torsion and
endomorphism structure — has never been tested for invariance ("descent tree":
0 heatmap hits). ecdb records isogeny classes with kernel polynomials,
endomorphism data and priced transfers; canonical height scales by isogeny
degree, h(phi(P)) = deg(phi)*h(P), so a route to a class member with richer
relation structure (special j, small endomorphism conductor — the two live
engineering leads) should shallow the descent tree. Mechanism: route the target
along the isogeny graph by shortest priced path (Dijkstra over the ecdb graph)
to the class member minimising expected descent depth, charging the ISO1 route
cost explicitly. Barrier attacked: target-descent cost — a stage no current lane
prices.

## Cheapest discriminating test

Query ecdb (MCP `ecdb_search_curves`, then `ecdb_curve_detail` parts
isogenies/traits/endomorphisms) for 3-5 prime-order toy curves with
isogeny_count > 0, p < 2^32; for each class member run the toy PDP (m = 3,
small factor base, `semaev_decomp.rs`/`semaev_higher.rs`) on 10 targets and
measure descent-tree depth; correlate depth with the ecdb transfer price and
endomorphism conductor; test whether Dijkstra on the priced graph finds the
depth-minimising member within one edge of optimal. Cost: ecdb queries + toy
PDPs, <=8 GB, <=6 CPU-hours. Signal: depth varies >=2x across a class with a
predictable correlate (price or conductor) => routing is a real lever; depth
invariant within 2x => dead.

## Pre-registered falsifier

Descent-tree depth invariant within 2x across the whole isogeny class on >=2
classes => the route choice does not matter: dead (this also closes the
"isogenous model with cheapest IC" hope at the descent stage with a measured
reason).

## Merge map

Merges isogenous model with cheapest IC and Semaev special-j IC (both live
engineering) with the ecdb pricing infrastructure; extends B5 (Vélu kernel
characterisation) as a route-selection criterion.

## Prior-art check

Refuted, not duplicated: LEAD-ICP-isogeny-transported-relation-yield (yield —
different quantity), LEAD-STR-isogeny-class-generic-invariance (rho/BSGS
invariance — not IC descent), LEAD-STR-isogeny-walk-weak-neighbour (rho),
LEAD-TRF-teske-secret-isogeny-trapdoor (rho), LEAD-STR-isogeny-transport-
preprocessing (transport, not depth). Prior batch: twist-covers exhaust
relation supply, not descent routing.

## Cost and hardware

<=8 GB, <=6 CPU-hours, `exp compute` + ecdb queries. ecdb transfer prices are
formula estimates, not measured speedups (ecdb contract). Rust-first: toy PDPs
via the existing `semaev_decomp.rs`/`semaev_higher.rs` modules.

## Launch

1. ecdb lookup (look up before computing): 3-5 prime-order toy curves with
   isogeny_count > 0, p < 2^32.
2. Toy PDP on 10 targets per class member; measure descent-tree depth.
3. Correlate with price/conductor; Dijkstra near-optimality test.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 7.
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["L8-tropical-theta"] = """\
# L8 — Tropical theta: tropical certificate for the genus-four endpoint

**Lead**: house-lane L8 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: tropical geometry (tropicalisation of theta divisors:
polyhedral complexes, LP) x algebraic geometry (theta multipliers, polarisation,
Schottky/Thomae relations) x convex optimisation.
**Status**: `open` — pre-registered, not run

## Claim

The lab's genus-four theta line — the HEC g4 theta input gate
(crypto:research/hec_g4_theta_admission_20261118; models p = 31/c16 and
p = 61/c2, F = x^9+x^3+cx+1; 11 admitted kernels; Thomae table (sum P^2, sum
P^4)) and the Kummer theta gate (crypto:research/kummer_theta_20261022) —
carries the standing endpoint/realisation obligation: prove the polarisation
descends through the realised intersection on the actual cover. The tropical
analogue of the theta divisor is a polyhedral complex computable by LP from the
source curve's defining equations; if the tropical theta satisfies the endpoint
parallelogram identity Q(f+g)+Q(f-g) = 2Q(f)+2Q(g) as a tropical divisor class —
a finite combinatorial check over the admitted kernels — the full geometric
endpoint inherits a conditional certificate, the missing piece for the ISO1
transport route (transporting factor-base logs along verified isogeny
morphisms). Barrier attacked: setup cost of the ISO1 route, and the lab's
standing endpoint obligation, where the tropical check is finite and the
geometric proof is not.

## Cheapest discriminating test

On the admission-gate models (p = 31, c = 16; p = 61, c = 2): tropicalise the
recorded Schottky/Thomae data into a tropical theta divisor; check the endpoint
parallelogram identity on the 11 admitted kernels (kernel ledger in
CONTROL.txt); report pass/fail per kernel and the exact obstruction class of
any failure, at the same arc-level granularity as the local probe audits. Lean +
native toolchain of the genus-four project, <=8 GB, <=4 CPU-hours + Lean build.
Signal: identity holds on all 11 kernels => the tropical route to the endpoint
is viable as a conditional certificate; any failing kernel isolates the
obstruction.

## Pre-registered falsifier

A single admitted kernel where the tropical parallelogram fails => the tropical
route is dead as a certificate (or the geometric identity must be repaired
first — a different obligation).

## Merge map

Merges the lab's genus-four theta endpoint project (standing obligation) with
the ISO1 transport route for prime-field IC; independent of L1-L7 (feeds them,
does not compete).

## Prior-art check

Prior batch: twist-covers (relation supply exhausted by the Prym tax;
polarisation transport is a different invariant); AG1 Card 9 (Beauville-Voisin/
CH0 vacuity over finite fields — different class); AG2 Card 18 (Hodge modules/
decomposition theorem — different). Heatmap: "tropical": 0 hits (verified
2026-12-20); the theta records are gate infrastructure (admission), not endpoint
proofs.

## Cost and hardware

<=8 GB, <=4 CPU-hours + Lean build, `exp build`/`exp compute`. The tropical
parallelogram is a conjecture; the endpoint is open; the connection to
prime-field IC complexity is indirect (ISO1 route only; the refuted
yield-invariance records still apply to transported bases).

## Launch

1. Pull the admission-gate records (p = 31/c16, p = 61/c2; 11 kernels).
2. Tropicalise; check the parallelogram identity per kernel at arc granularity.
3. Lean formalisation of any passing identity (standing owner rule).

## Artifacts and evidence

- `answers/house-lane.md` §Lead 8.
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["M1-sidon-ceiling"] = """\
# M1 — Sidon ceiling on factor-base yield (theorem-grade yield bound)

**Lead**: Mythos v3 Lead 1 (answers/mythos-v3.md; claude-mythos-5-1, bounded retry,
2026-12-21) — SIDON-CEILING
**Fields mixed**: additive combinatorics (B_m/Sidon sets; the exact identity
sum_R D_m(R)^2 = N^-1 sum_chi |V-hat(chi)|^{2m}) x analytic number theory / l-adic
sheaves (Kohel-Shparlinski interval character-sum bound via the Lang-torsor sheaf)
x complexity (Goldreich-Levin / Akavia-Goldwasser-Safra list decoding).
**Status**: `open` — pre-registered, not run

## Claim

Let G = E(F_p), |G| = N, V subset G, v = |V|, D_m(R) = #{(P_1..P_m) in V^m :
sum P_i = R}. The number of unordered m-multisets is M = C(v+m-1, m), so
#{R : D_m(R) > 0} <= M for ANY V, while a uniformly random V of the same size
decomposes N(1-e^{-lambda})(1+o(1)) targets, lambda = M/N. Hence the yield beat of
any factor base over a random one is <= lambda/(1-e^{-lambda}) <= e/(e-1) ~ 1.58
in the balanced regime lambda <= 1, with equality iff V is a B_m set in G. This is
a theorem, independent of how V is defined, and it subsumes the refuted algebraic-
locus class and anything MOON-8 could learn. The second-moment identity sharpens
it: given Parseval sum |V-hat|^2 = Nv, the 2m-th moment is minimized at a flat
spectrum, which intervals already achieve up to (1+o(1)) by Kohel-Shparlinski. The
only way to deviate from flatness is correlation of 1_V with some nontrivial
chi; for N prime that is a hardcore predicate, so any coordinate-decidable V with
non-flat spectrum is already an ECDLP break. Corollary for Gowers: U^2 structure
of the log image is exactly the Pohlig-Hellman part; the U^3 residual is a sum over
the 4-dimensional eight-fold fibre product, and Deligne-type cancellation predicts
it indistinguishable from random.

## Cheapest discriminating test

ecdb curve with p ~ 2^20, N prime; full log table (16 MB). Bases of size
v ~ sqrt(N): V_rand, V_int = {x < v}, V_sidon = {aP : a in a Bose-Chowla B_2 set}
(needs the log table, fine for a toy), and on a second curve with rational E[2],
V_desc = 2E(F_p). For m = 2 compute the decomposable fraction exactly and
sum |V-hat|^4 by a length-N FFT in log-space. Cost: < 1 minute. Expected signal:
V_rand ~ V_int to within 1% (both near-flat), V_sidon at the ceiling
lambda/(1-e^{-lambda}), V_desc exactly the PH gain and nothing else. One-off U^3
check: exact ||.||_{U^3}^8 via p FFTs at p ~ 2^18 (hours on 64 threads), compared
against a random-function control.

## Pre-registered falsifier

Any coordinate-decidable base from the lab catalogue whose measured beat exceeds
lambda/(1-e^{-lambda}) at two primes (would contradict the theorem =>
implementation bug), or MOON-8 recovering on a prime-N curve a character
correlation > 4/sqrt(N) (would be a hardcore-bit break; publish immediately).

## Merge map

Subsumes Gowers U3 of the log image (6a9a3d), F1 unsupervised U2 character
learning (MOON-8), torsor/deck period (the deck group of the Lang torsor is E(F_p);
the period of a fibre point over R is ord(R), i.e. the DLP), and Lange-Winterhof
interpolation (their degree lower bounds are the same Weil-bound family; with the
ceiling, interpolating log on a structured base has no target). Independent of the
slope lanes.

## Cross-references (house lane)

L1 Quenched census measures the empirical rate function and tilt gain G; the
ceiling bounds G from above (<= 1.58 in the balanced regime) — L1 becomes the
measurement of where inside the proved ceiling the lab sits, and of the higher
cumulants the counting argument does not see. L5 Cubic inverse's band test is the
U^3 check predicted by this lead's corollary (both predict: indistinguishable from
random). Run the cheap L5/M1 FFT once to calibrate MOON-8 and the yield instrument
against the proved ceiling.

## Prior-art check

Refuted, not duplicated: b8d3b0 (energy of x(kP), L<p — different statistic),
algebraic-locus FB class (K1 counting — subsumed here as the random-base bound),
9b7fa3 (variance identity — reused as the kappa_2 floor). Heatmap: "sidon",
"bose-chowla", "hardcore": 0 hits (verified 2026-12-21). Kohel-Shparlinski interval
bound: standard theorem, cited not re-derived.

## Cost and hardware

< 1 minute per curve panel (log table + FFTs); U^3 one-off hours on 64 threads;
`exp compute`. Rust-first: the log-table FFT machinery exists (GM-1-style census);
the ceiling itself is a two-line counting + Fourier theorem (Lean candidate).

## Launch

1. ecdb lookup for a prime-N curve p ~ 2^20; build the log table.
2. Run the four-base panel; verify the ceiling numerically.
3. Optional one-off U^3 exact check at p ~ 2^18 with random-function control.

## Artifacts and evidence

- `answers/mythos-v3.md` §Lead 1.
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["M2-split-audit"] = """\
# M2 — Serre-Tate splitting audit of local lifts (closes the p-adic lift lanes)

**Lead**: Mythos v3 Lead 2 (answers/mythos-v3.md; claude-mythos-5-1) — SPLIT-AUDIT
**Fields mixed**: formal groups / p-adic Hodge theory (the splitting E_0(Z_p) =
E_1(Z_p) + T for p not dividing N; Serre-Tate canonical lift as the splitting of
the p-divisible group) x class field theory (T generates the ray class field of
conductor N over the CM field; Shimura reciprocity makes "DLP on T" the Artin-
symbol search — exponential) x elliptic divisibility sequences (Ward/Stange nets;
the audit is phrased in their terms).
**Status**: `open` — pre-registered, not run

## Claim

The projection onto T is computable: T(P-hat) = [M]P-hat with M = N*(N^-1 mod p^n),
and T(kP-hat) = k*T(P-hat) exactly (prime-to-p torsion reduces injectively). Every
lane-relevant local invariant factors through the E_1-component: (i) Coleman's
extended elliptic log kills T, so the integral depends only on the formal
components; (ii) the Bernardi/MTT local height extended by lambda_p(Q) := N^-2
lambda_p([N]Q) satisfies lambda_p((c,t)) = lambda_p(c); (iii) Serre-Tate
coordinates are invariants of the CURVE, not the point. For an arbitrary lift the
formal component is a free choice; for the torsion lift it is 0. Hence no local
lift invariant depends on k unless p | N (Smart's attack). Positive content: the
only p-adic loophole is a_p == 1 mod p, and the Hasse invariant (Cartier operator
on H^0(Omega)) only detects a_p == 0 — so "Cartier defect" is the wrong instrument
for the wrong exception.

## Cheapest discriminating test

Toy ordinary curve, p ~ 2^20, N prime != p; naive Weierstrass lift and the
canonical lift (Satoh iteration to precision p^8). For 10^3 random (P, k): compute
T(P-hat), check T(R-hat) = [k]T(P-hat) mod p^8; evaluate the lab's EDS height,
Coleman integral and "E^nat coordinates" on (a) P-hat, (b) P-hat + c for random
c in E_1, (c) T(P-hat). Regress each against k. Cost: minutes, zero new code
beyond glue. Expected signal: (a)-(b) differences depend only on c; (c)
identically 0 (heights, logs) to precision p^-8; regression coefficient on k = 0.

## Pre-registered falsifier

A nonzero k-coefficient (above p^-8 noise) for any of the three invariants on a
non-anomalous toy curve. If none appears, the three lanes close; the anomalous
subfamily is already Smart.

## Merge map

Closes: quasi-quadratic p-adic height (EDS), Coleman = E^nat coordinates, and
constrains the Cartier-defect-vs-zeta lane to the a_p == 0 detection role. The
anomalous subfamily (p | N) remains open and is already Smart.

## Prior-art check

Refuted, not duplicated: LEAD-TRF-cm-canonical-lift-heights (CM height-shrinking
question — different quantity), IDEA-20261109-5dd4ab (Teichmuller lift degrees —
different). Prior batch: gn lane L-SPLIT is an atlas-level scope lemma ("all
lift-based logarithms vanish on the lift of E(F_p); recovery 1/n"), not a
mechanism and not proved; this lead proves the splitting rigorously and adds the
decisive experiment plus the positive content (the a_p == 1 mod p loophole and the
Cartier mis-instrument observation). Deuring/Serre-Tate lifts appear in the prior
batch only as point-counting references.

## Cost and hardware

Minutes; `exp compute`. Rust-first: Satoh iteration and the formal log exist or
are small additions to the suite; the splitting theorem is a Lean candidate
(formal groups over Z_p are in Mathlib-adjacent territory — record the exact
missing definitions if the formalization is partial).

## Launch

1. Pick the toy ordinary curve (ecdb lookup first).
2. Implement the torsion projection and the three-invariant regression.
3. Apply the falsifier; close or reopen the three lanes.

## Artifacts and evidence

- `answers/mythos-v3.md` §Lead 2.
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["M3-epsilon-parity"] = """\
# M3 — Global-lift audit: root numbers and Sha phantoms versus hardcore bits

**Lead**: Mythos v3 Lead 3 (answers/mythos-v3.md; claude-mythos-5-1) —
EPSILON-PARITY
**Fields mixed**: analytic number theory (root number w(E_0) = product of local
Tate numbers; Helfgott equidistribution) x Galois cohomology / arithmetic
statistics (2-descent, Sel^2, Cassels-Tate; Delaunay-Poonen-Rains distribution of
Sha[2]) x complexity (Blum-Micali halving; Goldreich-Levin: a predictor of
LSB(k) or any Z/2-linear function of the bits of k with advantage delta gives an
ECDLP algorithm in O(delta^-2 log N) oracle calls; to beat rho one needs
delta > p^-1/4).
**Status**: `open` — pre-registered, not run

## Claim

A global lift E_0/Q through integer lifts (x-hat_P, y-hat_P, x-hat_R, y-hat_R;
a_4, a_6 solved linearly) does not carry k in its root number or 2-Selmer/Sha
structure. Two obstructions: (1) decoupling — w_p = +1 because E_0 reduces to E at
p, and for l != p, w_l depends on the l-adic data of a_4, a_6 in Q, i.e. on
residues of the integer lifts mod l^j, which are a free lifting choice independent
of k once x_R mod p is fixed; (2) any correlation that survives is an efficiently
computable predicate of (P, kP) with advantage delta, hence a bit-security break.
Same for dim Sel^2 and the Sha[2] indicator: DPR heuristics give lift-independent
distributions. The lane is a hardcore-bit conjecture in disguise; it deserves one
empirical number, not a program.

## Cheapest discriminating test

p ~ 2^20, N prime; 10^4 random (P, k); two lifting rules (minimal lifts in [0,p);
randomized lifts). Compute w(E_0) with PARI `ellrootno` (the discriminant ~ p^6
factors in ~1 s; Tate's algorithm is 200 lines of Rust if PARI is absent).
Correlate w with LSB(k), MSB(k), (k/N), and 16 random Z/2-linear functions of the
bits of k. On a 10^3 subsample at p ~ 2^12 run `ellrank` for Sel^2 and correlate
dim Sel^2 and the Sha[2] indicator the same way. Cost: <= 3 core-hours. Expected
signal: all |rho| <= 0.03 (3 sigma), and no dependence on lifting rule.

## Pre-registered falsifier

|rho| > 0.05 for any fixed predicate, reproduced on a second curve with the
randomized lifting rule. Pass => both lanes close; fail => a bit-security break of
ECDLP, the most valuable outcome in the document.

## Merge map

Subsumes root number of a lift as a bit of k (IDEA-20261109-d9715b, unexamined)
and phantom points of Sha[2] (IDEA-20261109-d448ce, unexamined). Independent of
M2 (local) and M4 (function-field).

## Prior-art check

Refuted, not duplicated: IDEA-20261109-ccbcdc (dependent two-point lift — the
compatible-lift obstruction; different configuration — this lead measures
independent lifts and adds the Sel^2/Sha indicator and the hardcore-bit framing).
"hardcore": 0 hits in both corpora (verified 2026-12-21). Helfgott equidistribution
is about averages, not correlation with k — the null expectation is heuristic and
labelled as such.

## Cost and hardware

<= 3 core-hours; `exp compute`. Rust-first: Tate's algorithm in Rust if PARI is
absent (the suite may already carry reduction data — check before writing); the
Goldreich-Levin reduction is theorem-grade (Lean candidate).

## Launch

1. ecdb lookup for p ~ 2^20 prime-N curve.
2. Root-number correlation panel (two lifting rules, two curves).
3. Sel^2/Sha subsample at p ~ 2^12.
4. Apply the falsifier; close or celebrate.

## Artifacts and evidence

- `answers/mythos-v3.md` §Lead 3.
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["M4-pencil-nogo"] = """\
# M4 — Cubic-pencil theorem for function-field xedni (closes the xedni lanes)

**Lead**: Mythos v3 Lead 4 (answers/mythos-v3.md; claude-mythos-5-1) —
PENCIL-NOGO
**Fields mixed**: algebraic geometry of elliptic surfaces (Shioda-Tate; every
rational elliptic surface is the blow-up of P^2 at nine base points of a pencil of
cubics <F,G>; MW ~ E_8 generated by E_i - E_9; Oguiso-Shioda stratum moduli) x
height theory / Diophantine geometry (Silverman specialization sp_{t_0} is a group
homomorphism; Shioda's height pairing bounds coefficients of any lattice relation)
x generic-group lower bounds (Shoup / Gaudry-Schost: finding sum n_i P_i = 0 with
|n_i| <= B among r points of a prime-order group costs Omega((2B+1)^{r/2})
generically).
**Status**: `open` — pre-registered, not run

## Claim

Because sp_{t_0} is a homomorphism, sum n_i sigma_i = 0 in E(F_q(t)) forces
sum n_i P_i = O in E(F_q): lifting cannot create relations, it can only certify
pre-existing ones with |n_i| <= B(heights). For random points in a prime-order
group such a relation exists with probability <= (2B+1)^r/N, so success requires
(2B+1)^r >~ N — rho cost or worse unless the lift does non-generic work. For fibre
degree d = 1 the statement is exact and geometric: the interpolation family
(surfaces with fibre E at t = 0 and r integral sections through P_1..P_r) is the
(8 - r)-dimensional family of cubics G through P_1..P_r modulo F; the sections are
the exceptional curves over the base points; they are dependent iff a reducible
fibre passes through the P_i, i.e. iff a line (r >= 3) or conic (r >= 6) through a
subset of the P_i is a fibre component — which is exactly the chord relation
P_i + P_j + P_k = O or the coconic relation sum_6 P_i = O, already visible on E,
each with probability 1/N. The Noether-Lefschetz count agrees: expected dimension
(8 - r) - (9 - r) = -1, i.e. q^-1 expected surfaces. For d >= 2 (K3 via quartic or
(2,2) pencils) the same mechanism reads: dependent sections iff a low-degree
hypersurface through the points in a fixed embedding of E iff a relation with
coefficients in {0, +-1, +-2}. "Growing rank" (CH-L4) only enlarges B polynomially
while the success bound stays (2B+1)^r/N.

## Cheapest discriminating test

q in {31, 61, 127}, E with prime N. For r in {3, 5, 7}, sample 10^4 random
r-tuples; enumerate cubics G through them (projective (9 - r)-dimensional space,
<= q^6 members at r = 3; subsample 10^3 at random if larger); for each pencil
compute Delta(t) (degree 12), factor it, run Tate's algorithm per bad fibre, get
the MW rank by Shioda-Tate and the Gram matrix of the r exceptional sections via
intersection numbers. Cost: ~ 10^6 pencils x 10^4 ops ~ 10^10, minutes on 64
threads. Expected signal: det Gram = 0 exactly when three of the points are
collinear or six coconic in the Weierstrass plane; dependent fraction ~ C(r,3)/N
(+ C(r,6)/N), matching the predicted relation-count. Second run: instrument CH-L4
on the same instances, record B from section heights, compare its hit rate to
(2B+1)^r/N.

## Pre-registered falsifier

A dependent configuration with no line/conic (d = 1) through a subset of the
points, or CH-L4 hit rate > 10x(2B+1)^r/N at two primes. Either would mean the
lift does non-generic work — then, and only then, fund the lane.

## Merge map

Subsumes xedni function-field sections, function-field xedni lift (alpha=3
linear), and lifting with growing rank (CH-L4). Independent of M2-M3.

## Prior-art check

Refuted, not duplicated: IDEA-20261109-37ca77 (K3 surfaces, Shioda height bounds
cap relation coefficients, specialisation recovers only a 2^-56 fraction — the
same obstruction family by an analytic route; this lead proves the d = 1 rational
elliptic surface case by the exact geometric dictionary and MEASURES it) and
IDEA-20261109-dd7eed (Sha/Brauer exponent argument — different quantity; its
alpha=3.0000 toy is the xedni-lift sibling this lead subsumes). Prior batch:
structure-first-a records the published JKSST "Xedni fails by height growth" —
this lead sharpens it to the (2B+1)^r/N bound with a geometric dictionary.
"shioda": prior-batch hits are context references only (verified 2026-12-21).

## Cost and hardware

~10^10 ops, minutes on 64 threads; `exp compute`. Rust-first: pencil enumeration,
Delta factorisation and Tate's algorithm are new suite work; the homomorphism
obstruction and the success bound are theorems (Lean candidates); the d >= 2
extension is heuristic and must be labelled partial.

## Launch

1. q in {31, 61, 127} panels with prime-N curves (ecdb lookup first).
2. Pencil enumeration + Gram-matrix measurement; verify the chord/coconic
   dictionary.
3. CH-L4 instrumentation run; apply the falsifier.

## Artifacts and evidence

- `answers/mythos-v3.md` §Lead 4.
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["M5-molien-slope"] = """\
# M5 — Symmetry/monodromy-reduced Semaev slope spectroscopy

**Lead**: Mythos v3 Lead 5 (answers/mythos-v3.md; claude-mythos-5-1) —
MOLIEN-SLOPE
**Fields mixed**: invariant theory (the group Gamma = S_m (semi)direct (E(F_p)[2]^m)_{sum=0}
acts on the fibre of the summation map; Molien series of the invariant ring give
the degree-by-degree size of the quotient system — FGHR did the binary case) x
commutative algebra (Bardet-Faugere-Salvy degree of regularity from Hilbert series;
Lazard: F4 cost is governed by the Castelnuovo-Mumford regularity of the Macaulay
matrices) x Galois/monodromy theory (the decomposition cover E^m -> A^m has
monodromy a subgroup of the wreath product modulo the group law; the first fall
degree is the smallest degree with a nontrivial Gamma-invariant syzygy).
**Status**: `open` — pre-registered, not run

## Claim

Attacks the slope barrier (0.125/bit) directly, in the only direction where
something could move: whether the slope is intrinsic or partly symmetry waste.
Prediction from the Molien/BFS calculation: dividing by |Gamma| lowers the
intercept of fall degree versus bits by ~ log|Gamma| but leaves the slope
unchanged, because the slope is carried by the number of bit variables, which
Gamma does not touch. If that prediction holds for generic j, j = 0, j = 1728, and
full rational E[2] (with Gamma-invariant factor bases built from I union tau(I)),
the lanes Semaev special-j IC, isogenous model with cheapest IC (cheapest =
maximal Gamma), chained x-doubling base (the [2]-quotient is the Gamma-quotient by
the 2-torsion part) and rho on E/Aut collapse to one known constant factor
sqrt(|Aut|)/|Gamma|. The non-zero chance: special-j curves where the monodromy
drops by a factor growing with m, which would show up as a slope change, i.e. a
genuine weak class.

## Cheapest discriminating test

ecdb curves with p from 2^8 to 2^24, four families (generic; j=0 with p == 1 mod
3; j=1728 with p == 1 mod 4; full E[2]), m = 3 and m = 4, bit-encoded interval
base, Gamma-invariant encoding in the Rust F4 tower with the existing fall-degree
slope tracker; also compute the Molien-predicted Hilbert series of the invariant
quotient in Macaulay2/Singular for m = 3 and compare predicted vs observed first
fall degree. Cost: ~ 10-20 core-hours total. Expected signal: intercept shift ~
log_2|Gamma| bits-equivalent, slope within 5% across families.

## Pre-registered falsifier

Slope difference < 5% between special and generic families at m = 3 and m = 4
kills the exponent hope and closes the five lanes to a constant-factor engineering
note. (Slope drop > 15% for any family: switch all compute here.)

## Merge map

Subsumes Semaev special-j IC, isogenous model with cheapest IC, chained x-doubling
base, rho on E/Aut, and provides the instrument for weak-class instrument
calibration and construction normal forms / instruments. Feeds M6 (same harness).

## Cross-references (house lane)

L2 Staircase slope attacks the same barrier by a different transformation (tropical
initial ideals / Hilbert-function invariance) and predicts a possible sparse
staircase; M5 predicts intercept-only shifts under symmetry quotienting. The two
are complementary slope-barrier probes: L2 vs M5 is the key discriminating pair —
if L2 finds a sparse staircase AND M5 confirms slope invariance, the improvement
comes from presentation, not symmetry; if both predict invariance, the barrier is
doubly confirmed and the compute moves to M6.

## Prior-art check

"molien": 0 hits in both corpora (verified 2026-12-21). FGHR (binary case) is
cited, not re-derived. The Gamma-action and invariance of S_{m+1}: theorem.
Molien/BFS prediction of intercept-only effect: heuristic (semi-regularity is not
proved for Semaev systems — that is the point of measuring). Monodromy <-> first
fall degree: conjecture, stated to be falsified. Probability of a slope change: a
few percent.

## Cost and hardware

~10-20 core-hours; `exp compute`. Rust-first: Gamma-invariant encoding in the
existing F4 tower + slope tracker; Macaulay2/Singular for the Hilbert-series
prediction is inherently-CAS work (labelled; the suite covers the measurement arm).

## Launch

1. ecdb lookup: the four j-family panels, m = 3, 4.
2. Run the slope tracker on both encodings; compare intercepts and slopes.
3. Molien-predicted Hilbert series vs observed first fall degree (m = 3).
4. Apply the pre-registered decision; close the five lanes or switch compute here.

## Artifacts and evidence

- `answers/mythos-v3.md` §Lead 5.
- RESULT.md (pending — create when run).
"""

EXPERIMENTS["M6-pseudo-slope"] = """\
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
"""

SOURCES = [
    "`answers/house-lane.md` — house-lane consultant report (8 leads, dedup-verified).",
    "`answers/attempt1-mythos-refused.json`, `answers/attempt1-astra-refused.json` — first-attempt receipts.",
    "`answers/attempt2-astra63-refused-in-text.md` — Astra 6.3 v2 refusal (in-text).",
    "`answers/attempt3-astra62-refused-in-text.md` — gpt-6.2-astra substitution refusal.",
    "`answers/mythos-v3.md` — Mythos 5.1 bounded-retry report (6 leads, succeeded 2026-12-21).",
    "`answers/attempt4-mythos51-succeeded.json` — the Mythos v3 receipt (model, batch id, usage).",
    "`prompts/brief-v2.md` + `prompts/system-*.txt` — the shared consultation brief.",
    "Dedup corpora: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json` (304 records); "
    "`crypto-autoresearcher knowledge/leads/ecdlp/` (atlas YAML); "
    "`research/prime_ecdlp_random_math_ideas_20261218/` (6 category lanes + 2 structure-first + "
    "twist-covers + 71 AG cards); `cryptanalysis-make-install/experiments/mythos-rho-leads-20261220/INDEX.md`.",
]

PROVENANCE = """\
- Consultations queued 2026-12-20/21 via `delphi ask` (batch API): mixmythos (refused,
  cryptanalysis classifier), mixastra (partial refusal), mixmythos2 (5.2 refused -> 5.1
  fallback, max_tokens with no visible text), mixastra2 (6.3 refused in-text), mixastra62
  (6.2 refused in-text), mixmythos3 (bounded-output retry on claude-mythos-5-1 at 128k
  tokens — succeeded, 6 leads).
- House-lane leads generated by an in-house consultant lane after the external refusals;
  term checks independently re-verified 2026-12-20 (tropical/nilsequence/difference set/
  stride/displacement/rate function/tilt = 0 hits; Krylov/Wiedemann appear in the prior
  batch only as solver-cost references, which does not affect the dedup verdicts).
- Mythos lead dedup re-verified 2026-12-21 (molien/pseudo-expectation/sidon/bose-chowla/
  hardcore = 0 hits; the Serre-Tate/Shioda/root-number hits in the corpora are the
  refuted records and scope lemmas each protocol cites and distinguishes).
- Conversion rule: one experiment directory per surviving lead; corpus four fields
  (claim/test/falsifier/status) pre-registered before any compute; randomized steps freeze
  their seed manifest (docs/experiment-seeds.md) before outcomes; arithmetic probes are
  Rust-first (`suite/src/cryptanalysis/`).
"""