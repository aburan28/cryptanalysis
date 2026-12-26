# Structured two-lane 2LP BSGS reporting

Status: full frozen ladder complete; `[pcc:unverified]`.
PR #3498. Producer source `6c77b24b3e`; prefix/visual analysis `684effdc8c`;
final censoring analysis and this report are at the PR head.
Base: dense head `46b124da37d4915dd70e0177d60859f106756de7`.

## Decision

The structured reporter is correct on the exhaustive controls and matched natural
streams, but the measured C reporter is substantially more expensive than D1 at every
mutually admitted cell and C caps beyond 18 bits. No reporter-compression claim is
admitted. The complete-work comparison is censored for C above 18 bits and for every
arm at 26/28 bits. No strict-subquadratic, sub-rho, density, or raw-cycle speedup claim
is made. `[pcc:unverified]`

## Implementation

- `suite/src/cryptanalysis/fast_signed_graph.rs`: per-component insertion-ordered edge
  lists and lazy component-link gauge/anchor expressions. The dense collector uses this
  graph. A 90-insertion differential test checks exact projection/emission order against
  the legacy implementation; a separate anchored-join control requires one connecting
  projection.
- `suite/src/cryptanalysis/structured_2lp_bsgs.rs`: deterministic two-lane public pools,
  natural retries, exhaustive D1, reusable C baby/giant reporter, exact M/S/G/Q0 preflight,
  same-lane/axis regeneration, and collision retention. C setup constructs M baby and G
  giant points without an O(S) or O(Q0) enumeration.
- `suite/examples/dense_2lp_relations.rs`: D0/D1/C with common D1/C pool, walks, canonical
  residuals, graph, replay, LA, caps, and independent recovery checks. Reporter work is
  snapshotted separately from complete work.

The exact Q0 census corrected an initial axis-overlap formula before any ladder cell:
`A(2)=4` and `A(m)=4m-2` for `m>=3`. The correction and signed giant-origin coverage are
recorded in the frozen protocol amendments.

## Correctness evidence

- Exhaustive tiny D1/C equality: odd/even L, same-lane sums/differences, axes, identity,
  T=H, T=-H, point collisions, nondividing boxes, mixed signs, and exact point replay.
- Exact coefficient census passes for L=2..12; preflight M/S/G/Q0 checks pass.
- All 54 frozen primary/repeat mathematical JSON pairs and all 54 replay JSON pairs are
  byte-identical. Zero producer or independent replay failures occurred.
- Seventeen cells with comparable D1 streams have identical public inputs and exact C
  partial/relation prefixes. At 28-bit seed 37, D1 caps during explicit-table setup before
  producing a stream, so that reference is explicitly setup-censored rather than compared.
- Existing cycle, mutation, wrong-target/permutation, cap, rewire/ER, and independent
  target-replay controls pass. Analysis admission/sign-test controls pass 3/3.

## Frozen panel and censoring

Bits 18/20/22/24/26/28, seeds 11/23/37, cap 100,000,000 complete-work units and 120 CPU
seconds. D0 and D1 complete all three cells at 18/20/22/24 and none at 26/28. C completes
all three 18-bit cells and none above 18. Thus D0/D1 contribute 12 admitted cells over
four growing rungs; C contributes three cells at one rung. `[pcc:unverified]`

All six preflight rungs satisfy M<=S/2, but only one C rung is admitted. The requirement
for at least three admitted M<=S/2 rungs is unmet, so compression is ineligible. C's
cross-seed finite-difference pseudo-slope at 18 bits is suppressed rather than interpreted
as a growing slope.

## Exact slopes and paired results

OLS fits use only admitted complete cells and `log(work)` against `log(B)`.

| quantity | exponent | samples | RSS |
|---|---:|---:|---:|
| D0 complete work | 1.9722687099 | 12 | 0.4788694804 |
| D1 complete work | 2.0355654904 | 12 | 0.3712303052 |
| D1 reporter work | 2.1948024169 | 12 | 0.0001103799 |
| C complete/reporter work | null: one admitted rung | 3 cells | null |

Paired ratios use candidate/reference:

| comparison | pairs | candidate lower/higher | median ratio | range | exact two-sided sign p |
|---|---:|---:|---:|---:|---:|
| D1/D0 complete | 12 | 2/10 | 1.5265348122 | 0.9634409785..2.8841707985 | 0.03857421875 |
| C/D1 complete | 3 | 0/3 | 16.6698656295 | 15.6144307566..17.6777309067 | 0.25 |
| C/D1 reporter | 3 | 0/3 | 95.6670653051 | 71.7750833325..99.3123311254 | 0.25 |
| C/D0 complete | 3 | 0/3 | 17.9060412177 | 16.0604316537..24.4706695761 | 0.25 |

D0's finite toy fit below 2 does not override the supplied full-rank
`Omega(sqrt(rB))=Omega(B^2)` obstruction for `r=Theta(B^3)` and is not a strict
subquadratic claim. Per-cell M,S,G,Q0, reporter/complete work, ranks, and censoring are
in `RESULTS.md` and raw `results.json`.

## Evidence and reproduction

Raw prefix:
`gs://clyde-frog/artifacts/structured-2lp-bsgs-20261225/ladder-20261225T2005Z/`.
`ARTIFACTS.json` binds 248 files and 74,742,985 bytes by SHA-256. Remote and local final
`results.json` SHA-256 both equal
`7564fa4735d6586f28b72eef9c5cc6b643790f5ab1c9c3efb0394c1571163384`.
Combined rows SHA-256:
`716ea8b963546b4ecd594a5200670bf4a185fba9d2bd90db03bd2033dd66ec8a`.
Protocol SHA-256 `2c734c153fc9b25ef456ab26dcd6c3d4e4700f27f415143c34ca49f19d67ca77`;
seeds SHA-256 `b377dca3167e6dfae244ad9098da95f171f77dbbb71e39cfaa907101747370af`.

Reproduce with `run_ladder.py` for each bit size, `combine_runs.py`, and `fit_results.py`.
Every run directory must be fresh. Git and clyde-frog GCS checkpoints preceded the smoke
and full ladder.

## Gates and remaining gaps

- Focused release controls: graph 2/2, structured reporter/preflight 4/4, dense 8/8;
  analysis 3/3. Release example builds.
- Independent measurement review found no scoped blocker and reproduced all 54-cell
  admissions, raw work accounting, repeatability, replay/prefix checks, fits, and ratios.
- Strict clippy remains red on 41 inherited library errors before checking the example;
  no fast-graph or structured-reporter diagnostic appears.
- `benchrec.py gate` retains the inherited 20261104 integrity-exclusion blocker.
- Toy tier only. C lacks at least three admitted rungs, and 26/28-bit complete slopes are
  censored for every arm.

The next discriminating reporter experiment must reduce G translated-residual probes per
walk/base residual, not merely M storage. Any successor needs a fresh protocol and must
retain exact witness parity and the complete full-rank lower bound.
