# Structured two-lane 2LP BSGS reporting: protocol v1

Date: 2026-12-25. Branch: `research/structured-2lp-bsgs-20261225`.
Base: `46b124da37d4915dd70e0177d60859f106756de7` (dense PR #3452 head).
Tracking: draft PR #3498. All observations are `[pcc:unverified]`.
Only public synthetic instances are used. `docs/ACTIVE.md` remains untouched under the
inherited reservation.

## Objective and mathematical boundary

Compare the original dense explicit table with a structured two-lane pool and a reusable
rectangular baby-box/giant-box reporter. The reporter may reduce table/reporter work below
L^2, but the complete full-rank table/BSGS/multipoint families retain the independently
assessed lower bound `Omega(sqrt(rB))=Omega(B^2)` for `r=Theta(B^3)` and at least B+1
relations. No strict-subquadratic or sub-rho claim is permitted. Graph density and raw
cycle counts are not speedup evidence `[pcc:unverified]`.

Correctness is killed on any missed or extra reporter witness, projection/emission-order
difference, failed replay, wrong target, or mathematical repeat mismatch. Incomplete or
capped cells remain rows and receive no complete-work slope or paired complete ratio.

## Frozen inputs and custody

Use `residual_walk::generate_instance(bits,seed)` for bits 18,20,22,24,26,28 and seeds
11,23,37. `B=max(1,ceil(r^(1/3)))`, `L=ceil(B^1.10)`. All arms receive only public curve
parameters, G/Q coordinates, and constructed public point coordinates. The planted target
scalar remains in the outer evaluator until after coordinate replay.

Use `SEEDS.json`: existing StdRng fixture generation and SplitMix64 with the exact master,
stream tags, and child derivation. D1 and C use identical structured pool, walks, residual
order, graph implementation, replay, LA, caps, and null streams. D0 retains the original
small-x pool and exhaustive canonical table. Run one identical repeat per cell; this is
repeatability, not an independent replicate. Per-process cap: 100,000,000 complete-work
units, 120 CPU seconds, and 2 GiB address space.

## Arms and structured pool

### D0

Preserve the dense small-x explicit-table arm: first L disjoint nonidentity small-x points,
canonical `u<v`, `s_v=±1` pair sums, exact residual lookups, signed graph, replay, and LA.

### D1

Choose public nonidentity points T and H by deterministic small-x retry, without using
their discrete logs. For `m1=floor(L/2)`, `m2=L-m1`, construct ordered lanes
`[a]T, a=1..m1` and `[b]H, b=1..m2`. Reject/retry nonidentity, duplicate, base-overlap,
or `T=±H` natural-pool failures; all retries and multiples are charged. T=±H is separately
admitted only in synthetic reporter controls.

D1 enumerates every unordered pool pair `u<v` and all four sign combinations, computes the
actual point sum, and retains every point collision, axis/same-lane witness, and identity.
For residual R it returns the exact exhaustive witness list. For relation insertion,
canonical negation of R flips both witness signs; invalid identity/loop rows are rejected.

### C

Use the identical D1 pool and signed witness domain, but no exhaustive point table. A
witness maps to a coefficient vector `(x,y)` with sum `xT+yH`:

- cross-lane: `(±a,±b)`;
- same-T lane: `(±a±a',0)`;
- same-H lane: `(0,±b±b')`.

Every same-lane coefficient decomposition is regenerated and emitted on an output hit.
Let `S=2L(L-1)` be the signed witness count and Q0 the distinct valid coefficient-vector
count. With `X=2m1-1`, `Y=2m2-1`, C covers `[-X,X]x[-Y,Y]` by translated rectangles.
Choose `k=ceil(Q0^(1/4))`, baby dimensions `bx=by=k`, `M=bx*by`; nondividing dimensions
are retained. Store all M baby coefficient pairs in `[0,bx)x[0,by)`, including axes and
identity. Giant origins are `(i*bx,j*by)` covering the bounding box; `G=nx*ny`.

Setup computes only M baby points and G giant points. Each residual uses G translated
residual probes `R-(i bx)T-(j by)H`. A baby hit yields full coefficient `origin+baby`;
validity and all original witness decompositions are regenerated, with every output charged.
No O(S) or O(Q0) setup enumeration is allowed. Preflight records exact M,S,G,Q0.

## Graph prerequisite

Before any complete-work comparison, replace global tree scans by per-component,
insertion-ordered edge lists and replace eager whole-component gauge/anchor relation
updates by lazy component-link transforms. Evaluate expressions only on demand. A legacy
differential harness must demonstrate identical projected relations and emission order on
planted even/odd cycles, anchored joins, signed regauges, merges, duplicate cycles, and
capped batches. Existing mutation, wrong-target/permutation, cap, rewire/ER, and final
independent-replay controls remain binding.

## Reporter controls

With early stop disabled, D1 and C must return identical lexicographically sorted witness
sets for fixed residual streams containing hits, nonhits, canonical negatives, and all
point collisions. Exhaustive tiny controls cover odd/even L, same-lane sums/differences,
axis vectors, identity, T=H, T=-H, duplicate points, nondividing baby dimensions, and
multiple witnesses per coefficient/point. Every returned witness is also checked by exact
curve arithmetic. Any missed or extra witness kills correctness for the run.

## Accounting and analysis

Use the dense raw-counter and complete-work definitions, with inversion weight 16 and
sensitivity 0/32. Charge all pool retries, baby/giant setup, residuals, probes, output
witnesses, graph operations, replay, LA, and final recovery. Null analysis remains separate.
Reporter work (setup plus reporter probes/outputs) and complete work are reported separately.

Compression interpretation requires at least three growing rungs with `M<=S/2`; otherwise
report counts without a compression claim. Report per-cell M,S,G,Q0, reporter/complete work,
rank, target correctness, censoring, and independent replay. Use only fully admitted complete
cells for slopes and paired complete-work ratios. Report paired median ratios, a two-sided
sign test over non-tied pairs, and OLS log(work)/log(B) slopes with sample counts. Also
report reporter slopes separately from complete slopes. Retain all capped cells.

## Evidence and stop

Freeze and push this protocol and seed manifest before implementation outcomes. Use Git and
GCS resume checkpoints before runs. Store raw logs, JSONL, witness/replay documents, and
manifests under `gs://clyde-frog/artifacts/structured-2lp-bsgs-20261225/`; do not commit bulk
run data. Publish exact outcomes and pending/censored cells. If the full ladder cannot finish
within the task limit, deliver the implementation and controls with explicit pending runs.

Sources checked: dense PR #3452 head `46b124da37`, its protocol/report and Rust collector;
the supplied independent agent-43 mathematical assessment; atlas prior art previously read
for `LEAD-ICE-relation-graph-rank-large-prime` and `LEAD-ICP-residual-partial-relations`.


## Pre-outcome amendment 2026-12-25: signed coverage and exact Q0

No reporter or ladder outcome existed at this amendment. The coefficient coverage and
preflight definitions are clarified as follows.

`Q0` is the distinct valid coefficient-vector count, computed without enumeration as

`Q0 = 4*m1*m2 + A(m1) + A(m2)`, where `A(m)=0` for `m<2`,
`A(2)=4`, and `A(m)=4*m-2` for `m>=3`. For a same-lane axis, sums occupy
`3..2m-1` and differences occupy `1..m-1`; their overlap must be counted once.

Baby coefficients remain `[0,bx) x [0,by)`. Giant origins are signed:
`i` ranges from `floor(-X/bx)` through `floor(X/bx)`, and `j` ranges from
`floor(-Y/by)` through `floor(Y/by)`. Thus `nx=floor(X/bx)-floor(-X/bx)+1`,
`ny` is analogous, and `G=nx*ny`. Each origin is `(i*bx,j*by)`, and a recovered
coefficient is the signed origin plus the nonnegative baby coefficient. This covers
`[-X,X] x [-Y,Y]`, including negative and mixed-sign witnesses and nondividing edges.

The exhaustive D1/C equality controls must include `(-X,-Y)`, `(-X,Y)`, `(X,-Y)`,
mixed-sign cross-lane extremes, and negative same-lane axes. Any missed or extra
witness remains a correctness kill. This amendment changes no arm, schedule, density,
cap, accounting, or acceptance rule.

### Q0 correction after controls, before ladder outcomes

The first exact coefficient census rejected the initial `2*(3*m-4)` axis formula at an
overlapping sum/difference value (one test read 74 predicted versus 72 enumerated).
The corrected `A(2)=4`, `A(m)=4*m-2` for `m>=3` formula above is part of the frozen
preflight before any D0/D1/C cell. The census remains a required control. No ladder
cell, reporter timing, work comparison, or scaling outcome existed at this correction.
