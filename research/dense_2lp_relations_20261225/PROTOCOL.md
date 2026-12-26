# Dense two-large-prime relation collection: protocol v1

Date: 2026-12-25. Branch: `research/dense-2lp-relations-20261225`.
Parent: PR #3432 at `2b0cb0b57b6736bb60fb108854755fc71086496e`.
Tracking: draft PR #3452. All observations are `[pcc:unverified]`.
Only public synthetic curves are used. `docs/ACTIVE.md` is write-reserved and untouched.

## Question and acceptance

Implement actual prime-field partial rows

`aG + bQ = P_i + s_u L_u + s_v L_v`, with `u != v`, `s_u,s_v in {-1,+1}`,

over an explicit coordinate pool `|L|=ceil(B^(1+epsilon))`, `epsilon=0.10`.
Eliminate both LP labels through a signed spanning forest and its fundamental cycle
basis. Compare complete charged work against the same-target pair incumbent and the
existing 1LP residual-collision pool. The scaling gate is an ordinary least-squares
exponent of complete work against B strictly below 2 on the growing-instance ladder.
A cell is complete only at independent base-system rank B+1, correct coordinate replay
of the recovered target scalar, and an independent replay of every charged projected
relation. Capped, failed, or incomplete cells are retained and excluded from every fit
and complete-work ratio. Raw LP edges, raw hits, duplicates, zero syzygies, and trivial
cycles receive no base-rank credit.

## Frozen instances, custody, and streams

Use `residual_walk::generate_instance(bits, seed)` for bits 12, 14, 16, and 18 and
seeds 11, 23, and 37, in that order. Use `B=max(1,ceil(r^(1/3)))`; never resize B or L.
The planted scalar returned by fixture generation stays in the outer evaluator. Every
collector sees only p, curve coefficients, subgroup order, G and Q coordinates, and
constructed point coordinates. The evaluator alone compares the returned scalar with
the planted witness after `[d]G=Q` replay.

The seed manifest is `SEEDS.json`. Curve generation uses its pinned existing StdRng
implementation. Walks and nulls use SplitMix64 with unsigned wrapping arithmetic and
the exact stream tags in the manifest. All three arms pair the same public instance,
B schedule, work cap, and single-thread release binary. Arm labels never change the
instance stream. Repeat each invocation once; mathematical JSON and replay JSON must
be byte-identical. A repeat is a repeatability check, not an independent replicate.

## Arms

### Pair incumbent

Preserve PR #3432's signed pair-sum/difference incumbent followed by its walked exact
S3 pair decomposition target search. Every emitted relation is replayed before charged
mod-r echelon insertion. Stop only at rank B+1 and correct target replay or at the cap.

### 1LP pool

Preserve PR #3432's explicit-pool residual arm: walk `R=aG+bQ`, subtract one base point,
and accept only a residual in the same explicit coordinate pool used by dense 2LP.
Exact point-keyed residual collisions emit candidate base relations. Replay precedes
rank insertion. The pool construction, rejected residuals, hashing, collisions, replay,
and LA are charged.

### Dense 2LP

Build the first L nonidentity, non-two-torsion small-x curve points disjoint from the
factor base. Precompute canonical signed pair sums `L_u+s_v L_v` for every `u<v` and
`s_v in {-1,+1}`, retaining all collisions. For each walked R and every base point P_i,
look up `R-P_i`; each table entry is an actual two-LP partial row. Canonical negation
flips both LP signs and is part of the relation witness. Reject loops and failed partial
point replay.

Maintain signed vertex gauges, a spanning forest, component expressions, and DSU
membership. A connecting edge is a tree edge. A non-tree edge with zero fundamental-cycle
anchor coefficient is an even-cycle elimination and emits its projected base relation.
A nonzero anchor is an odd cycle: solve the component anchor modulo the odd prime r,
propagate it through the tree, and emit the tree-edge projections. Joining an anchored
and unanchored component propagates the anchor; two anchored components eliminate LP
labels directly. Every projected relation, including controls, is independently point
replayed before echelon insertion. Zero/trivial projections are counted and discarded
before rank credit.

Record L, table entries, accepted raw edges, unique edges, tree edges, even and odd
cycles, anchored components, active vertices, 2-core vertices/edges, giant-component
size/fraction, cycle rank, independent base rank, duplicates, trivial projections,
failed replay, and all work.

## Graph density and nulls

For the unique undirected graph on active LP vertices, cycle rank is `E-V+c`. Let L_g
be its active-vertex count. Report `delta = log(cycle_rank)/log(L_g)-1` when both
cycle_rank>0 and L_g>1, and null otherwise. This is the prior-art `D(A2)` convention;
the known `delta approximately 1/4` boundary is an obstruction/context, not a novelty
claim. Cycle rank itself is fixed by E, V, and c and is not enrichment evidence.

For each dense cell generate 32 degree-preserving double-edge-swap rewire replicates
and 32 Erdos-Renyi simple-graph replicates with the same active vertex and unique-edge
counts. Use independent frozen child streams and include zero-cycle replicates. Report
mean/null distributions, actual-minus-mean cycle rank, and
`log_L_g(cycle_rank/mean_null_cycle_rank)` when defined. Null-analysis work is charged
and reported separately from candidate collection work.

## Complete operation ledger

Use the parent's counted affine field formulas and exact mod-r arithmetic. Raw counters
include fp_mul, fp_sqr, fp_add, fp_inv, scalar_ops, hash_ops, bucket_probes, filter_ops,
poly_ops, graph_ops, dsu_ops, cycle_path_ops, replay_ops, and sge_la_ops. The headline
`complete_work` charges every counter:

`fp_mul + fp_sqr + fp_add + 16*fp_inv + scalar_ops + hash_ops + bucket_probes +
filter_ops + poly_ops + graph_ops + dsu_ops + cycle_path_ops + replay_ops + sge_la_ops`.

The inversion weight 16 is a frozen pricing model; report raw counts and sensitivity at
0 and 32. Setup, pair-table construction, candidate generation, rejected candidates,
all graph/DSU/cycle-path work, all pre-insertion replay, echelon/SGE/LA, final solve,
and target replay are included. Null-analysis costs are separate and never omitted from
the run ledger. Peak memory and wall time are diagnostics, not substitutes for work.

## Controls

Rust unit and CLI controls include:

- planted signed even cycles that emit a nontrivial replayed projection;
- planted signed odd cycles that anchor a component and replay every projection;
- raw tree edges and zero/trivial cycles yielding no base-rank credit;
- mutated partial and projected relations rejected before insertion;
- wrong-target and unremapped-pool-permutation nulls rejected by exact replay;
- degree-preserving rewire and ER controls on planted forest and dense graphs;
- final independent replay through `residual_walk`, not the producer's counted type.

Any failed control invalidates the run. Per-process cap: 100,000,000 complete-work units,
120 CPU seconds, and 2 GiB address space. Preserve every cap, timeout, and failure.

## Analysis and evidence

Fit `log(complete_work)` against `log(B)` separately for each arm using all and only
complete growing-ladder cells, with at least two distinct B values. Report sample count,
RSS, exponent, and the strict `<2` decision. Report dense/pair and dense/1LP ratios only
where both cells complete. Retain per-cell values without selecting seeds or outcomes.

Commit this protocol and seed manifest before implementation outcomes. Push a Git resume
checkpoint and a GCS checkpoint under `gs://clyde-frog/checkpoints/dense-2lp-relations-20261225/`
before tests or experiment runs. Store raw logs, JSONL, replay documents, manifests,
source/binary hashes, and analysis through `gs://clyde-frog/artifacts/dense-2lp-relations-20261225/`.
Do not commit bulk run data. Generate a source-linked Markdown/SVG/PDF result report.
The knowledge-base executable and lead-atlas CLI were unavailable during review; primary
atlas files and merged crypto-autoresearcher PR #3328 were read directly.

## Sources checked

- `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-residual-partial-relations.yaml`
- `crypto-autoresearcher:knowledge/leads/ecdlp/ic-engine/LEAD-ICE-relation-graph-rank-large-prime.yaml`
- `crypto-autoresearcher:ledger/evidence/EV-RELN-3c9a24.yaml`
- `crypto-autoresearcher` merged PR #3328, EXP-RELN-d7a38c
- `cryptanalysis:research/quasilinear_relations_20261224/PROTOCOL.md` at parent HEAD
- `cryptanalysis:suite/src/cryptanalysis/quasilinear_relations.rs`
- `cryptanalysis:suite/examples/quasilinear_relations.rs`

## Pre-outcome amendment 2026-12-25: seed encoding and control expectations

Before any scaling-cell invocation, the manifest master seed was corrected to the exact
64-bit value `0x64656e73652d326c`, and every walk/null stream now XORs that value as
specified by the manifest. No ladder result existed at this change.

The planted odd-cycle control explicitly requires its initial tree/closing projections
to be trivial and earn zero rank; it then adds another edge within the anchored component
and requires a nontrivial replayed projection. This distinguishes component anchoring
from base-rank credit. Independent audit replay additionally reports its raw
`residual_walk` group-operation count; candidate `complete_work` retains the fully
counted pre-insertion replay and coordinate target-replay path without mixing the
independent audit's group-op unit into field-work units.

## Post-outcome defect-correction amendment 2026-12-25: fixed-D0 full-panel rerun

Successor differential testing found that the eager `(_,0)` anchored/unanchored merge
captures `component_tree_edges(component_u)` only after pushing the connecting tree edge,
then also emits the connecting projection after the merge. The correction snapshots the
pre-connecting component edges before `tree.push`; a targeted formal-graph control requires
exactly one connecting projection. No other arm, input, seed, stream, B/L schedule, cap,
work definition, replay rule, or admission rule changes.

The original 12/14/16/18-bit, three-seed, three-arm panel will be rerun in full with one
identical repeat per invocation, including the unchanged pair and 1LP references. All
corrected runs must use fresh output directories and the original 100,000,000-work,
120-CPU-second, and 2-GiB limits. The original V1/V2 artifacts remain immutable historical
records and are never mixed into corrected fits or ratios. Only newly corrected rows
satisfying the original clean rank-B+1/target/replay/cap admission enter corrected fits
and paired comparisons. All failures and capped cells remain rows. The corrected run and
analysis receive a new GCS prefix and report section; historical values remain labelled
as superseded for the affected dense comparisons rather than silently rewritten.
