# Dense two-large-prime relation collection

Status: corrected fixed-D0 full-panel rerun complete; `[pcc:unverified]`.
Tracking: PR #3452. Corrected source `e07daff147`.
Original V1/V2 measurements and artifact manifests remain immutable historical records.

## Corrected decision

The true dense 2LP collector works end to end on all 12 frozen public synthetic
instances and lowers complete work relative to the pair incumbent in 11/12 cells.
It does not clear the frozen scaling gate: the corrected complete-work exponent in B
is **2.1503584643653433**, above strict `<2`. The corrected median dense/pair ratio is
**0.35684266299533995**. This is a toy-scope aggregate operation-count stage result,
with no asymptotic, wall-time, or sub-rho claim. The 1LP pool completed 0/12 cells,
so no 1LP exponent or complete-work ratio is fitted. `[pcc:unverified]`

## Defect and correction

Successor differential testing found that the eager `(_,0)` anchored/unanchored merge
pushed the connecting partial into the tree before collecting
`component_tree_edges(component_u)`, emitted it in that loop, and emitted its post-merge
projection again. The correction snapshots the pre-connecting component edges before
`tree.push`. A targeted formal-graph control requires exactly one connecting projection;
the focused dense release tests pass **9/9**. The release example builds.

The frozen post-outcome amendment preserves bits 12/14/16/18, seeds 11/23/37, all three
arms, streams, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, the 100,000,000-work cap, 120-CPU-second
and 2-GiB limits, accounting, replay, and admission. Pair and 1LP were rerun unchanged.
No old and new rows are mixed. `[pcc:unverified]`

## Implementation and correctness

`suite/src/cryptanalysis/dense_2lp_relations.rs` implements actual rows
`aG+bQ=P_i+s_uL_u+s_vL_v`, with distinct LP vertices over an explicit coordinate pool.
`suite/examples/dense_2lp_relations.rs` builds all canonical signed pool pair sums,
looks up every walked `aG+bQ-P_i`, and replays every partial row. A signed spanning forest
maintains gauges, component expressions, DSU membership, and tree edges. Every projected
base relation is replayed before mod-r echelon insertion; raw edges, duplicate/dependent
rows, and zero/trivial projections earn no base-rank credit. Collection stops only at
rank B+1 with correct coordinate target replay or the cap. Independent replay uses
`residual_walk`, separately from the producer's counted arithmetic.

- Pair and dense each complete 12/12 at rank B+1 with correct target replay.
- 1LP completes 0/12: every cell stops above cap at rank B, exactly one row short.
- All 36 primary/repeat mathematical JSON pairs and all 36 replay JSON pairs match;
  all 72 processes exit successfully with zero timeouts and zero replay failures.
- Corrected dense totals comprise 1,900 replayed partial rows, 1,307 replayed projected
  rows, 417 independent rank increases, 890 duplicate/dependent rows, and 593 trivial rows.
- Each dense cell ran 32 degree-preserving rewires and 32 Erdos-Renyi controls.
- Independent review found no blocker: it reproduced every stored rank and all 24
  admitted target scalars, freshly replayed all 36 primary replay documents, checked
  all 144 accounting identities, and confirmed the corrected fits, ratios, and censoring.
`[pcc:unverified]`

Protocol SHA-256 `d7090cc7f634fb3eb8ffa6a1d0166988ecdf6485f4d834c3cd3fdccf703d743f`;
seeds SHA-256 `5beaabfb447c4997f7dee544cc1e337dcb74ed3905f0fb01b3c8ec092f6184d8`;
corrected binary SHA-256 `b6887296b837ec7453cfb287565b1b45f568dfdc21aaea9130540fc61c6e8170`.

## Corrected exact results

`complete_work` includes every raw counter, including fp_add, relation bookkeeping,
polynomial, graph/DSU/path, pre-insertion replay, and SGE/LA categories. Ratios are
dense/pair; below 1 favors dense. Only clean admitted complete cells enter ratios or fits.

| bits | seed | B | L | dense work | pair work | ratio | accepted edges | 2-core | giant | cycle rank | delta |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 11 | 15 | 20 | 101,939 | 104,807 | 0.972635 | 40 | 20 | 20 | 17 | -0.054250 |
| 12 | 23 | 16 | 22 | 125,123 | 192,261 | 0.650798 | 44 | 22 | 22 | 19 | -0.047428 |
| 12 | 37 | 16 | 22 | 105,564 | 181,383 | 0.581995 | 41 | 19 | 22 | 12 | -0.196094 |
| 14 | 11 | 23 | 32 | 347,887 | 1,240,446 | 0.280453 | 95 | 32 | 32 | 54 | 0.150978 |
| 14 | 23 | 22 | 30 | 415,603 | 340,456 | 1.220725 | 120 | 29 | 30 | 71 | 0.253288 |
| 14 | 37 | 24 | 33 | 276,000 | 742,847 | 0.371544 | 78 | 30 | 32 | 41 | 0.071510 |
| 16 | 11 | 40 | 58 | 705,320 | 8,909,327 | 0.079166 | 155 | 56 | 58 | 85 | 0.094130 |
| 16 | 23 | 33 | 47 | 429,705 | 3,824,215 | 0.112364 | 95 | 41 | 46 | 46 | 0.000000 |
| 16 | 37 | 33 | 47 | 474,240 | 1,386,092 | 0.342142 | 111 | 44 | 47 | 59 | 0.059060 |
| 18 | 11 | 63 | 96 | 2,142,649 | 49,566,637 | 0.043228 | 329 | 96 | 96 | 220 | 0.181686 |
| 18 | 23 | 60 | 91 | 2,067,609 | 28,150,277 | 0.073449 | 294 | 88 | 91 | 197 | 0.171219 |
| 18 | 37 | 60 | 91 | 3,219,934 | 3,482,225 | 0.924677 | 498 | 91 | 91 | 371 | 0.311547 |

Dense/pair ratio minimum **0.04322764524048706**, median
**0.35684266299533995**, maximum **1.2207245576520902**. The sole pair-lower cell is
14-bit seed 23. `[pcc:unverified]`

| arm | admitted samples | distinct B | exponent | RSS | strict <2 |
|---|---:|---:|---:|---:|---|
| dense2lp | 12 | 9 | 2.1503584643653433 | 0.7536274689154256 | fail |
| pair | 12 | 9 | 3.533028815330219 | 5.380714956979707 | fail |
| 1LP | 0 | 0 | null | null | not fitted |

## Historical V2 disposition

The historical V2 dense exponent **2.149796074674265**, median dense/pair ratio
**0.3573754354637935**, and associated dense work values are preserved in
`ARTIFACTS.json` and artifacts study `20261225-dense-2lp-null`. They are superseded for
corrected dense comparisons by this fixed-D0 rerun; they are not rewritten or used in
any corrected fit. Pair results reproduce exactly because that arm is unchanged.
`[pcc:unverified]`

## Density obstruction

Corrected dense `delta` values span **-0.19609429916168541** to
**0.31154651437498404**. Rewire log-ratios span **-0.0016806035360206796** to 0;
Erdos-Renyi log-ratios span **-0.021983089179083135** to 0. No cell exceeds its matched
random-graph controls. Cycle rank is fixed by edge count, vertex count, and components;
graph bookkeeping supplies no enrichment or novelty claim. `[pcc:unverified]`

## Evidence and reproduction

Corrected raw parent prefix:
`gs://clyde-frog/artifacts/dense-2lp-relations-20261225/fixed-v1-20261226T000212Z/`.
`ARTIFACTS-FIXED-V1.json` binds **150 files and 32,518,637 bytes** by SHA-256. Corrected
`results.json` SHA-256 is
`863ad16266bfb518e5b89de665e1ab2fa21e48b0ac4468e250d689c4ca688914`; rows SHA-256 is
`89576ce6a26ccb9979c48ffc05205fdde7842bf1505e5e2cec7565129ca521c8`.
Remote full-panel readback matches all 150 files with no missing or extra paths. `RESULTS.md`, `RESULTS.svg`, and `RESULTS.pdf`
are regenerated from the corrected rows. Git and GCS checkpoints preceded the run.

```sh
cd suite
cargo test --release --lib dense_2lp_relations
cargo build --release --example dense_2lp_relations
cd ..
python3 research/dense_2lp_relations_20261225/run_ladder.py --repeat \
  --out research/dense_2lp_relations_20261225/data/new-fixed-run
python3 research/dense_2lp_relations_20261225/fit_results.py \
  research/dense_2lp_relations_20261225/data/new-fixed-run \
  --out research/dense_2lp_relations_20261225/data/new-fixed-run/results.json
```

Every output directory must be fresh. `Dense2lp.lean` proves the even-cancellation and
odd-anchor identities; Lean 4.35.0-rc4 reports only `propext` for both, and
`lean4checker` is unavailable. `[pcc:unverified]`

## Limits and next direction

Toy tier only; no cryptographic-scale, asymptotic, wall-time, or sub-rho claim. The
strict complete-work exponent `<2` objective remains unmet at **2.1503584643653433**.
The 1LP comparison remains cap-censored. Strict clippy retains inherited library errors,
and `benchrec.py gate` retains the inherited `20261104T0352Z-descent-walks-k0n53.json`
integrity exclusion. `[pcc:unverified]`

The next discriminating work must increase admitted independent relation yield or reduce
the dense pair-table/setup term while preserving exact replay and complete accounting.
Reporter-only storage compression and higher raw edge budgets do not remove this boundary.
