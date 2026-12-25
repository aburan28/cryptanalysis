# Dense two-large-prime relation collection

Status: complete implementation and frozen toy ladder; `[pcc:unverified]`.
Tracking: PR #3452, source commit `9c4439482d`.
Parent: PR #3432 at `2b0cb0b57b6736bb60fb108854755fc71086496e`.

## Decision

The true dense 2LP collector works end to end on all 12 frozen public synthetic
instances and lowers complete work relative to the pair incumbent in 11/12 cells.
It does **not** clear the frozen scaling gate: the complete-work exponent in B is
**2.1608313183**, above the required strict `<2`. This is a measured constant-factor
stage improvement at the tested toy scope, together with a failed exponent objective.
The 1LP pool completed 0/12 cells, so no 1LP exponent or complete-work ratio is fitted.
`[pcc:unverified]`

## Implementation

`suite/src/cryptanalysis/dense_2lp_relations.rs` implements actual rows
`aG+bQ=P_i+s_uL_u+s_vL_v`, with distinct LP vertices over an explicit coordinate pool
of `ceil(B^1.10)` points. `suite/examples/dense_2lp_relations.rs` builds all canonical
signed pool pair sums, looks up every walked `aG+bQ-P_i`, and replays every partial row.

A signed spanning forest maintains vertex gauges, component expressions, DSU membership,
and tree edges. Zero-anchor fundamental cycles eliminate LP labels; nonzero-anchor
cycles solve the component anchor modulo r and propagate it through the tree. Joining
anchored and unanchored components propagates the anchor. Every projected base relation
is replayed before mod-r echelon insertion. Raw edges, duplicate/dependent rows, and
zero/trivial projections earn no base-rank credit. Collection stops only at rank B+1
with correct coordinate target replay or the declared cap.

The collector receives coordinates and public curve parameters only. The planted target
scalar remains in the outer evaluator. Independent replay uses `residual_walk`, separately
from the producer's counted arithmetic.

## Frozen workload and checks

Protocol: `PROTOCOL.md`, SHA-256
`d7e0680410dcd685684ef2bb49e94cc3423cbc7420f682a38bf9e66a4ca7fb84`.
Seeds: `SEEDS.json`, SHA-256
`5beaabfb447c4997f7dee544cc1e337dcb74ed3905f0fb01b3c8ec092f6184d8`.
Bits 12/14/16/18, seeds 11/23/37, `B=ceil(r^(1/3))`, cap 100,000,000 complete-work
units per cell. Binary SHA-256:
`d48c47de37ded59a70b1a1d825625f550d6a2fcd01c6d233df4213ad10c77893`.

- Pair: 12/12 reached rank B+1 and recovered/replayed the target.
- Dense: 12/12 reached rank B+1 and recovered/replayed the target.
- 1LP: 0/12; every cell reached rank B and stopped at the cap, deficit exactly one row.
- All 36 primary/repeat mathematical JSON pairs and all 36 replay JSON pairs are
  byte-identical. There were zero timeouts and zero replay failures.
- Dense totals: 1,900 replayed partial rows, 1,307 replayed projected rows, 417
  independent rank increases, 890 duplicates/dependent rows, and 688 trivial rows.
- Each dense cell ran 32 degree-preserving rewires and 32 Erdos-Renyi controls:
  384 replicates of each type across the ladder.

Focused release tests: 6/6 pass, covering planted even and odd cycles, raw tree/trivial
rank rejection, mutation, wrong-target and pool-permutation nulls, rewire degree
preservation, ER/2-core controls, and the new accounting categories. The release example
builds. `Dense2lp.lean` proves the even-cancellation and odd-anchor identities; Lean
4.35.0-rc4 reports only `propext` for both. `lean4checker` is unavailable.
`[pcc:unverified]`

## Exact results

`complete_work` includes every raw counter, including fp_add, polynomial, graph/DSU/path,
pre-insertion replay, and SGE/LA categories. Ratios are dense/pair; values below 1 favor
dense. Only complete cells enter this table's ratios or the fits.

| bits | seed | B | L | dense work | pair work | ratio | accepted edges | 2-core | giant | cycle rank | delta |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 11 | 15 | 20 | 96,768 | 102,760 | 0.941689 | 40 | 20 | 20 | 17 | -0.054250 |
| 12 | 23 | 16 | 22 | 121,100 | 190,121 | 0.636963 | 44 | 22 | 22 | 19 | -0.047428 |
| 12 | 37 | 16 | 22 | 101,692 | 179,187 | 0.567519 | 41 | 19 | 22 | 12 | -0.196094 |
| 14 | 11 | 23 | 32 | 338,421 | 1,235,799 | 0.273848 | 95 | 32 | 32 | 54 | 0.150978 |
| 14 | 23 | 22 | 30 | 404,604 | 336,242 | 1.203312 | 120 | 29 | 30 | 71 | 0.253288 |
| 14 | 37 | 24 | 33 | 263,074 | 737,942 | 0.356497 | 78 | 30 | 32 | 41 | 0.071510 |
| 16 | 11 | 40 | 58 | 682,578 | 8,896,230 | 0.076727 | 155 | 56 | 58 | 85 | 0.094130 |
| 16 | 23 | 33 | 47 | 414,361 | 3,815,205 | 0.108608 | 95 | 41 | 46 | 46 | 0.000000 |
| 16 | 37 | 33 | 47 | 459,117 | 1,376,939 | 0.333433 | 111 | 44 | 47 | 59 | 0.059060 |
| 18 | 11 | 63 | 96 | 2,082,428 | 49,534,868 | 0.042040 | 329 | 96 | 96 | 220 | 0.181686 |
| 18 | 23 | 60 | 91 | 2,010,241 | 28,121,599 | 0.071484 | 294 | 88 | 91 | 197 | 0.171219 |
| 18 | 37 | 60 | 91 | 3,161,861 | 3,453,447 | 0.915567 | 498 | 91 | 91 | 371 | 0.311547 |

Dense/pair ratio minimum 0.0420396396, median 0.3449649618, maximum
1.2033119004. The sole pair-better cell is 14-bit seed 23.

OLS fits of `log(complete_work)` against `log(B)`:

| arm | complete samples | distinct B | exponent | RSS | strict <2 |
|---|---:|---:|---:|---:|---|
| dense2lp | 12 | 9 | 2.1608313183 | 0.7820624127 | fail |
| pair | 12 | 9 | 3.5412477738 | 5.4281994479 | fail |
| 1LP | 0 | 0 | null | null | not fitted |

## Density obstruction

The frozen statistic is `delta=log(cycle_rank)/log(active_vertices)-1`. Observed dense
values span -0.1960942992 to 0.3115465144. Rewire log-ratios span
-0.00168060354 to 0; Erdos-Renyi log-ratios span -0.0219830892 to 0. Thus individual
cells can cross the prior `delta approximately 1/4` boundary, but their cycle rank does
not exceed the matched random-graph controls. Cycle rank is fixed by edge count, vertex
count, and components; graph bookkeeping alone supplies no enrichment or novelty claim.
This preserves the obstruction recorded in atlas lead
`LEAD-ICE-relation-graph-rank-large-prime` and crypto-autoresearcher PR #3328.

## Evidence and reproduction

Raw prefix:
`gs://clyde-frog/artifacts/dense-2lp-relations-20261225/ladder-20261225T1445Z/`.
`ARTIFACTS.json` binds 162 files and 32,756,511 bytes by SHA-256. Remote and local
`results.json` SHA-256 both equal
`55ceb8387cda0ca1b5b8dbb123526e5696576e4414b60f42bef9a1c7c4d5b7a6`.
Combined rows SHA-256:
`e9710d490b559bccff2c65a69c87b2b3aa7374916698448f66cd92fbb3eb9e6f`.
`RESULTS.md` contains every arm/cell row; `RESULTS.svg` and `RESULTS.pdf` summarize
complete cells and the scaling decision.

Reproduce from commit `9c4439482d` with the frozen scripts:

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
- The strict complete-work exponent `<2` objective remains unmet at 2.1608313183.
- No complete 1LP cell exists under the frozen cap, so the requested complete 1LP
  comparison is censored rather than estimated.
- Standard clippy exits red on 42 existing library errors outside this change before
  checking the example; no dense/quasilinear path appears in its diagnostics.
- `benchrec.py gate` is blocked by the inherited
  `20261104T0352Z-descent-walks-k0n53.json` integrity exclusion.
- Research-kb and the atlas CLI were unavailable; primary atlas records and merged
  prior-art PR #3328 were read directly. No independent PCC verification is claimed.

Next discriminating work is to reduce the dense pair-table/setup term responsible for
the superquadratic exponent, while preserving exact replay and testing beyond 18 bits.
A higher edge budget alone only moves the percolation/density statistic and does not
address that work exponent.
