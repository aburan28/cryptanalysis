# Dense two-large-prime relation collection

Status: final merged-parent implementation and frozen toy ladder; `[pcc:unverified]`.
Tracking: PR #3452, final measurement source `2cba91f16e`.
Parent: PR #3432 through `c82de61a86`; original frozen protocol `b2413be43f`.

## Decision

The true dense 2LP collector works end to end on all 12 frozen public synthetic
instances and lowers complete work relative to the pair incumbent in 11/12 cells.
It does **not** clear the frozen scaling gate: the final complete-work exponent in B
is **2.1497960747**, above the required strict `<2`. This is a measured constant-factor
stage result at the tested toy scope, together with a failed exponent objective. The
1LP pool completed 0/12 cells, so no 1LP exponent or complete-work ratio is fitted.
No speedup claim is derived from graph density or raw cycles. `[pcc:unverified]`

## Implementation and review fixes

`suite/src/cryptanalysis/dense_2lp_relations.rs` implements actual rows
`aG+bQ=P_i+s_uL_u+s_vL_v`, with distinct LP vertices over an explicit coordinate pool
of `ceil(B^1.10)` points. `suite/examples/dense_2lp_relations.rs` builds all canonical
signed pool pair sums, looks up every walked `aG+bQ-P_i`, and replays every partial row.

A signed spanning forest maintains vertex gauges, component expressions, DSU membership,
and tree edges. Zero-anchor fundamental cycles eliminate LP labels; nonzero-anchor
cycles solve the component anchor modulo r and propagate it through the tree. Joining
two already anchored components takes the `(0,0)` arm and emits the connecting partial's
post-merge projection. The two-disjoint-anchored-triangles regression requires this
projection to be nontrivial, replayed, and rank increasing. Capped graph insertion and
collector acceptance check complete work through anchor propagation, component merges,
and potentially large projection batches.

Every projected base relation is replayed before mod-r echelon insertion. Raw edges,
duplicate/dependent rows, and zero/trivial projections earn no base-rank credit.
Collection stops only at rank B+1 with correct coordinate target replay or the declared
cap. The collector receives coordinates and public curve parameters only; independent
replay uses `residual_walk`, separately from the producer's counted arithmetic.

The parent accounting update is merged: Relation construction, subtraction, and row
conversion use the parent's charged API. Final measurements below were rerun after that
merge and after the cap/regression fix. Accounting-v1 numbers remain in commit
`c1f1fdc8bb` and `ARTIFACTS-V1.json`; they are not mixed into final fits.

## Frozen workload and checks

Protocol: `PROTOCOL.md`, SHA-256
`d7e0680410dcd685684ef2bb49e94cc3423cbc7420f682a38bf9e66a4ca7fb84`.
Seeds: `SEEDS.json`, SHA-256
`5beaabfb447c4997f7dee544cc1e337dcb74ed3905f0fb01b3c8ec092f6184d8`.
Bits 12/14/16/18, seeds 11/23/37, `B=ceil(r^(1/3))`, cap 100,000,000 complete-work
units per cell. Final binary SHA-256:
`44338f79ed059585e7539e9f12556cb2ee08dd6159236cdc5a3cfceabeed2b8b`.

- Pair: 12/12 reached rank B+1 and recovered/replayed the target.
- Dense: 12/12 reached rank B+1 and recovered/replayed the target.
- 1LP: 0/12; every cell reached rank B and stopped at the cap, deficit exactly one row.
- All 36 primary/repeat mathematical JSON pairs and all 36 replay JSON pairs are
  byte-identical. There were zero timeouts and zero replay failures.
- Dense totals: 1,900 replayed partial rows, 1,307 replayed projected rows, 417
  independent rank increases, 890 duplicates/dependent rows, and 688 trivial rows.
- Each dense cell ran 32 degree-preserving rewires and 32 Erdos-Renyi controls:
  384 replicates of each type across the ladder.

Focused release tests: 8/8 pass, covering planted even and odd cycles, two disjoint
anchored triangles, capped projection batches, raw tree/trivial rank rejection,
mutation, wrong-target and pool-permutation nulls, rewire degree preservation,
ER/2-core controls, and accounting categories. The release example builds.
`Dense2lp.lean` proves the even-cancellation and odd-anchor identities; Lean
4.35.0-rc4 reports only `propext` for both. `lean4checker` is unavailable.
`[pcc:unverified]`

## Exact final results

`complete_work` includes every raw counter, including fp_add, Relation bookkeeping,
polynomial, graph/DSU/path, pre-insertion replay, and SGE/LA categories. Ratios are
dense/pair; values below 1 favor dense. Only complete cells enter ratios or fits.

| bits | seed | B | L | dense work | pair work | ratio | accepted edges | 2-core | giant | cycle rank | delta |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 11 | 15 | 20 | 101,939 | 104,807 | 0.972635 | 40 | 20 | 20 | 17 | -0.054250 |
| 12 | 23 | 16 | 22 | 125,384 | 192,261 | 0.652155 | 44 | 22 | 22 | 19 | -0.047428 |
| 12 | 37 | 16 | 22 | 105,909 | 181,383 | 0.583897 | 41 | 19 | 22 | 12 | -0.196094 |
| 14 | 11 | 23 | 32 | 348,686 | 1,240,446 | 0.281097 | 95 | 32 | 32 | 54 | 0.150978 |
| 14 | 23 | 22 | 30 | 416,208 | 340,456 | 1.222502 | 120 | 29 | 30 | 71 | 0.253288 |
| 14 | 37 | 24 | 33 | 276,254 | 742,847 | 0.371885 | 78 | 30 | 32 | 41 | 0.071510 |
| 16 | 11 | 40 | 58 | 706,194 | 8,909,327 | 0.079265 | 155 | 56 | 58 | 85 | 0.094130 |
| 16 | 23 | 33 | 47 | 429,989 | 3,824,215 | 0.112439 | 95 | 41 | 46 | 46 | 0.000000 |
| 16 | 37 | 33 | 47 | 475,243 | 1,386,092 | 0.342865 | 111 | 44 | 47 | 59 | 0.059060 |
| 18 | 11 | 63 | 96 | 2,144,119 | 49,566,637 | 0.043257 | 329 | 96 | 96 | 220 | 0.181686 |
| 18 | 23 | 60 | 91 | 2,070,691 | 28,150,277 | 0.073558 | 294 | 88 | 91 | 197 | 0.171219 |
| 18 | 37 | 60 | 91 | 3,222,355 | 3,482,225 | 0.925372 | 498 | 91 | 91 | 371 | 0.311547 |

Dense/pair ratio minimum 0.0432573023, median 0.3573754355, maximum
1.2225015861. The sole pair-lower cell is 14-bit seed 23.

OLS fits of `log(complete_work)` against `log(B)`:

| arm | complete samples | distinct B | exponent | RSS | strict <2 |
|---|---:|---:|---:|---:|---|
| dense2lp | 12 | 9 | 2.1497960747 | 0.7536119367 | fail |
| pair | 12 | 9 | 3.5330288153 | 5.3807149570 | fail |
| 1LP | 0 | 0 | null | null | not fitted |

## Density obstruction

The frozen statistic is `delta=log(cycle_rank)/log(active_vertices)-1`. Observed dense
values span -0.1960942992 to 0.3115465144. Rewire log-ratios span
-0.00168060354 to 0; Erdos-Renyi log-ratios span -0.0219830892 to 0. Individual
cells can cross the prior `delta approximately 1/4` boundary, but their cycle rank does
not exceed the matched random-graph controls. Cycle rank is fixed by edge count, vertex
count, and components; graph bookkeeping supplies no enrichment or novelty claim.
This preserves atlas lead `LEAD-ICE-relation-graph-rank-large-prime` and
crypto-autoresearcher PR #3328.

## Evidence and reproduction

Final raw prefix:
`gs://clyde-frog/artifacts/dense-2lp-relations-20261225/ladder-v2-20261225T1800Z/`.
`ARTIFACTS.json` binds 158 files and 32,662,672 bytes by SHA-256. Remote and local
`results.json` SHA-256 both equal
`a0aa1738f9a03ede88a052c0d2f41e5edd0d766d7d01025dc1a28fcfe10c818e`.
Combined rows SHA-256:
`3be68c33948b49375758149b1631468f2326a4b685f51652e5241c88d1fca721`.
`RESULTS.md` contains every arm/cell row; `RESULTS.svg` and `RESULTS.pdf` summarize
complete cells and the scaling decision. Git and GCS resume checkpoints preceded runs.

Reproduce from `2cba91f16e` with the frozen scripts:

```sh
cd suite
cargo test --release --lib dense_2lp_relations
cargo build --release --example dense_2lp_relations
cd ..
python3 research/dense_2lp_relations_20261225/run_ladder.py \
  --bits 12 --repeat --out research/dense_2lp_relations_20261225/data/new-run
```

Run the other bits separately, combine with `combine_runs.py`, and analyze with
`fit_results.py`; each output directory must be fresh.

## Limits and remaining gaps

- Toy tier only (12-18 bits, three seeds per size); no cryptographic-scale or sub-rho claim.
- The strict complete-work exponent `<2` objective remains unmet at 2.1497960747.
- No complete 1LP cell exists under the frozen cap, so the complete 1LP comparison is
  censored rather than estimated.
- Strict clippy exits red on 41 existing library errors before checking the example;
  no dense module path appears in its diagnostics. One diagnostic is in the inherited
  quasilinear square-root loop; the rest are outside this change.
- `benchrec.py gate` is blocked by the inherited
  `20261104T0352Z-descent-walks-k0n53.json` integrity exclusion.
- Research-kb and the atlas CLI were unavailable; primary atlas records and merged
  prior-art PR #3328 were read directly. No independent PCC verification is claimed.

Next discriminating work is reducing the dense pair-table/setup term responsible for
the superquadratic exponent, while preserving exact replay and testing beyond 18 bits.
A higher edge budget alone only moves the percolation/density statistic and does not
address that work exponent.
