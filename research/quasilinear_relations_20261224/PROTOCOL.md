# Near-linear prime-field relation collection: protocol v1

Date: 2026-12-24. Branch: `research/quasilinear-relations-20261224`.
All future observations are `[pcc:unverified]`. Only public synthetic curves are used.

## Objective and admission

Collect B independent, independently replayed factor-base relations and one additional
independent target-eliminating row, then recover and verify a held-out `dlog_G(Q)`.
The primary metric is total charged `F_mul_eq` through rank B+1 and verified recovery.
Report raw `fp_mul`, `fp_sqr`, `fp_inv`, `scalar_ops`, `hash_ops`, `bucket_probes`,
`filter_ops`, polynomial operations, peak stored field elements, and wall time separately.
Raw hits, duplicates and zero syzygies receive no rank credit.

Escalation requires exact recovery on every non-censored cell, an empirical exponent
`1+eta < 2` for charged work versus B, and lower complete work than the incumbent pair
collector. A candidate that does not reach rank B+1 is incomplete and cannot claim a
ratio or exponent. Matched same-target negation rho is a separate reference, converted
through its actual charged field operations. Any sub-rho interpretation additionally
requires growing-r evidence with all work charged; this first ladder is a relation-stage
screen.

## Inputs and target custody

Use `residual_walk::generate_instance(bits, seed)` for five deterministic seeds at bits
16,20,24,28. The generator's planted scalar remains outside every collector input.
Collectors receive curve parameters, G, Q coordinates, subgroup order, and factor-base
point coordinates only. The outer evaluator alone compares a returned scalar with the
planted value after independent `[d]G=Q` replay.

For each instance, use two schedules `B=ceil(r^beta)`, beta=1/3 and 0.4. At the 24-bit
instances add a fixed-p B-sweep with beta=0.25,1/3,0.4,0.45. A factor-base build that
cannot supply B distinct non-two-torsion points is invalid, never silently resized.
Record source revision, protocol/seed hashes, binary SHA-256 and exact command in each
report manifest.

## Shared exact accounting

All candidate and baseline point arithmetic uses the same counted affine formulas.
A field multiplication or squaring costs one raw unit; inversions are also reported raw.
The headline `F_mul_eq` prices `fp_mul + fp_sqr + 16*fp_inv + scalar_ops + hash_ops
+ bucket_probes + filter_ops`, with sensitivity at inversion weights 0 and 32. The
weight 16 is a declared pricing model, not a timing calibration. No curve group counter
substitutes for field counters. Polynomial addition, multiplication, division and GCD
use the same counted field methods. Every SplitMix64 call, table insert/probe, point
comparison and filter evaluation is charged in its named counter. Setup, verification,
rank insertion, target replay and failed candidates are included. Peak memory is reported
but never converted into a fictitious field-work saving.

## Arms

### A0: incumbent pair and Semaev-walk collector

Build the smallest-x base with charged point lifts. Generate all signed pair sums/differences
as homogeneous relations and independently replay each before echelon insertion. Then sample
`R=aG+bQ` from frozen streams and apply the exact S3 quadratic pair oracle until a mixed
relation completes rank B+1. This is the B^2-pair reference. Its complete target search is
always executed; no homogeneous-only success is allowed.

### A1: fast multipoint/bucket membership

Construct the base product polynomial with a counted product tree and evaluate it at walked
R x-coordinates with a counted remainder tree. Zero values produce signed one-term relations,
independently replayed before insertion. Compare the tree against naive membership on identical
R inputs. The arm stops at its declared query cap if rank B+1 is not reached. This tests whether
subquadratic membership overcomes one-term hit density; one-term structure is not mislabeled as
pair decomposition.

### A2: explicit-pool partial-relation cycles

Choose the first `L=ceil(B^(1+epsilon))` nonidentity small-x curve points as the explicit large-prime
pool, with epsilon=0.10. Generate `R=aG+bQ-P_i`; only residuals lying in L are inserted into the
exact point-keyed table. Collisions produce closed relations, which are independently replayed
before rank insertion. Record accepted residuals, pool occupancy, components, nontrivial cycles,
duplicate/trivial collisions, and all rejected samples. The arm stops at its cap if rank B+1 is
not reached. The acceptance filter and all residual arithmetic are charged.

### A3: constructive Semaev/fiber slices

For walked R, evaluate the exact S3 quadratic against every base abscissa, solve its discriminant,
and test both roots against the base. Return signed pair relations after independent group replay.
The constructive variant additionally retains roots outside the base as partial residuals for A2's
pool when present. Record the number of quadratics, split discriminants, roots in F, roots in L,
relations and rank. The measured `r/B^m` density and its effect on eta are reported. No lower-degree
claim is made from the quadratic representation alone.

## Controls and stop rules

- Product/remainder-tree outputs equal direct polynomial evaluation on every cell.
- Planted pair and cycle relations replay; mutated coefficients and off-curve targets are rejected.
- Every accepted row is replayed before rank insertion. Final target recovery replays independently.
- Repeat each frozen main invocation once and compare mathematical JSON byte-for-byte; this is a
  repeatability check, not an independent sample.
- Per-process caps: 2,000,000,000 F_mul_eq, 2 GiB, and 10 minutes CPU. Preserve timeout/censor status.
- A zero-rank or incomplete arm receives no fitted exponent. Failed controls make the cell inconclusive.

## Evidence

Store protocol, seeds, raw JSON, replay JSON, compact logs, operation tables, source/binary hashes,
and `ARTIFACTS.json` with SHA-256 values. Use `CHECKPOINT_GCS_BUCKET=clyde-frog` in run custody and
`ARTIFACTS_REMOTE=s3://clyde-frog/store AWS_PROFILE=isogeny` for the artifact route validated on
2026-12-11. A supported Git checkpoint may be used for resume custody; raw benchmark artifacts still
use the requested clyde-frog route. No failed storage gate is bypassed.

## Pre-outcome amendment 2026-12-24: Trace-F4 / SGE coupling and sub-rho custody

This amendment is written after the protocol freeze and before any candidate outcome or benchmark
run. It adds the requested coupling details without changing the frozen instances, seeds, arms, or
stop caps.

- The constructive A3 oracle uses the exact S3 quadratic with fixed solving degree `d_solv=2`.
  Symbolic elimination is recorded once as a straight-line trace; specialization performs only the
  recorded counted `F_p` operations. Quadratic denominators in a candidate batch are inverted by a
  counted Montgomery batch inversion. Root membership uses charged exact bucket lookups. There is no
  degree-B polynomial inside a Groebner basis and no uncharged symbolic setup.
- A3 uses `F_hub` as the first `ceil(B^theta)` base points, `theta=0.60`, and the remainder as
  `F_leaf`. Hub-root candidates produce full hub-leaf or hub-hub splits. A root in the explicit A2
  pool is retained as a signed hub-leaf partial edge and exact residual collisions are cycle-filtered
  before emission. `|L|=ceil(B^1.10)` remains bounded as frozen. Every bucket join, filter and cycle
  check is charged.
- Every arm folds `+P/-P` into one column. Independent rows are still admitted by the charged exact
  rank tracker. At rank B+1, SGE performs singleton peeling and bounded-fill elimination restricted
  to leaf columns (pivot row weight at most 8, column occurrence at most 4, result row weight at most
  16), leaving a hub/target core. The core is solved modulo r by sequential sparse Wiedemann with
  counted SpMV and Berlekamp-Massey; rectangular systems use implicit normal equations. Back
  substitution and a final independent coordinate replay are charged. Rank insertion is collection
  work; SGE/Wiedemann/back-substitution work is also reported separately for the `la_kappa` fit.
- Eligible coupling sweeps require `B <= r^(3/8)` exactly. The frozen beta=1/3 schedule and the
  fixed-p beta=0.25,1/3 cells are eligible. Frozen beta=0.40 and 0.45 cells may run only as
  out-of-regime diagnostics; they are excluded from eligible `rel_eta`, `la_kappa`, sub-rho, and
  ratio-versus-rho claims. No cell may be silently resized to pass the gate.
- Per-row output includes `(bits,B,d_solv,trace_muls_per_trial,indep_rank)`, collection and LA work,
  and paired incumbent/rho work. Fits over complete eligible cells report `rel_eta` and `la_kappa`;
  incomplete cells contribute no fit. The final decision explicitly distinguishes a trace replay win
  over A0 from the expected `p/B^m` splitting-density wall.

## Engineering amendment 2026-12-24 after smoke v1, before the main ladder

The first smoke row exposed generic modular-square-root work as the dominant S3 trace cost. For two
on-curve points the quadratic discriminant has the exact identity

`B^2 - 4AC = 16 (x1^3 + a x1 + b) (x2^3 + a x2 + b) = (4 y1 y2)^2`.

The main-ladder A3 trace therefore computes `4*y_R*y_i` directly and omits C, the discriminant and
Tonelli-Shanks. A0 retains the generic discriminant/root path as its incumbent oracle. The identity
control checks `root^2 == B^2-4AC` and equality of the A,B coefficients on multiple frozen points;
any mismatch or witness failure invalidates the optimization. The `smoke-20261224T2150Z` run is
retained as engineering version v1 and is not pooled with main-ladder v2 rows. Both versions charge
batch inversion, root joins, partial cycles, rank insertion, LA and target replay. The predicted
effect is a lower constant in trace_muls_per_trial, not a change in splitting density.

The primary exponent fits use all complete eligible growing-r beta=1/3 ladder cells. Fixed-p 24-bit
B-sweep fits are supplementary because holding p fixed can hide the splitting-density factor. A
positive subquadratic decision requires the growing-r exponent, exact recovery, and the paired cost
gates. Formalization: `S3Discriminant.lean` proves `s3_discriminant_factor` and `s3_on_curve_root`
for an arbitrary commutative ring; `lake env lean` passed with only the standard `propext` and
`Quot.sound` axioms reported by `#print axioms`.

Execution-version custody: the `ladder{16,20,24,28}-20261224T215928Z` shards use the pinned v1
binary and provide the A0/A1/A2 baselines plus the generic-S3 engineering control. The main v2 run
executes only A3 from a separately named binary and output directory. A comparison row may pair arms
across these runs only for the identical `(bits,seed,beta)` and only after each run's repeatability,
binary hash and replay checks pass. No fit mixes v1 and v2 rows within an arm. The earlier single
`ladder-20261224T215928Z` invocation was stopped before version mixing and is excluded from fits.
