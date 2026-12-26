# Tracked multi-base 2LP walks

Status: full frozen panel complete; `[pcc:unverified]`.
Stacked PR #3551. Source and run commit `3fb66c835f80e39e710b0926c17318c204dcfa6e`.

## Decision

Tracking public factor-base-step coefficients increases independent rank yield per natural
partial, but the extra walk, replay, and LA work more than offsets that gain on the frozen
12–18-bit toy panel. Neither M2 nor M4 improves median complete work over corrected D0, and
all fitted exponents remain above 2. No strict-subquadratic, asymptotic, wall-time, or sub-rho
claim follows. `[pcc:unverified]`

## Mechanism and correctness

The walk state is `R=aG+bQ+sum_j d_jP_j`. A signed residual-table hit
`R=P_i+s_uL_u+s_vL_v` emits extra base coefficients `(j,-d_j)`, giving
`aG+bQ=(P_i-sum_jd_jP_j)+s_uL_u+s_vL_v`. M2 takes a base step every second total step;
M4 every fourth. Base selection uses an independent SplitMix64 stream. D0 is the corrected
single-base collector with no base steps.

`MultiBaseWalk.lean` proves this coefficient-sign identity in an additive commutative group
and reports only `propext`. Producer and independent residual_walk replay validate every
extra coefficient, canonical ordering, projected relation, and recovered target. Hit-index
overlap is normalized by `Relation::new`, including cancellation of the hit coefficient.

Pre-panel independent review required complete base-step/negation accounting, distinct total/
natural/base step counters, raw byte/process admission, pinned D0 reproduction, and direct
mutation controls. All were implemented; final review cleared commit `3fb66c835f` for the panel.

## Controls and panel integrity

- Focused Rust library tests **10/10**; example walk/replay tests **4/4**; analysis guards **3/3**.
- Nine-cell smoke: all 18 processes clean, raw repeats equal, and nine independent CLI replays pass.
- Full panel: **36 cells and 72 clean invocations**, all mathematical/replay repeat checks equal.
- All **36 primary independent CLI replays pass**, including every extra coefficient and target.
- Every arm completes **12/12** at rank B+1 within the 100,000,000-work cap, with zero timeouts
  or replay failures. All 36 cells are admitted.
- D0 reproduces the pinned corrected dense reference in all 12 cells with zero mismatches;
  reference SHA-256 is `863ad16266bfb518e5b89de665e1ab2fa21e48b0ac4468e250d689c4ca688914`.
- Independent measurement audit found no discrepancies: it freshly replayed **3,507 relations,
  5,277 partials, 21,447 extra terms, and 36 target scalars**, checked all **144 charged-work
  identities and 36 schedule identities**, and recomputed every fit, ratio, and yield field.
`[pcc:unverified]`

The initial unprojected-residual test expectation and a later private-method compile failure are
preserved under `data/controls-20261226/`; neither supplies a measurement outcome.

## Exact scaling and paired complete work

| arm | admitted | distinct B | exponent | RSS | strict <2 |
|---|---:|---:|---:|---:|---|
| D0 | 12 | 9 | 2.1503584643653433 | 0.7536274689154256 | fail |
| M2 | 12 | 9 | 2.2311866274456342 | 1.1193917686122359 | fail |
| M4 | 12 | 9 | 2.122365918187689 | 0.6366568230751982 | fail |

| comparison | pairs | candidate lower/higher | median | range | two-sided sign p |
|---|---:|---:|---:|---:|---:|
| M2/D0 | 12 | 4/8 | 1.3741179577908227 | 0.531377299971367..2.0827265216834805 | 0.3876953125 |
| M4/D0 | 12 | 4/8 | 1.2890900592628416 | 0.6652804063685778..2.0531396227155456 | 0.3876953125 |

Both candidates lose 8/12 paired cells. M4's finite toy exponent is lower than D0's but remains
above 2 and does not overcome its median complete-work regression. `[pcc:unverified]`

## Relation yield and overhead

| arm | total work | partials | independent | partials/independent | work/independent | extra terms | duplicates | total/natural/base steps |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| D0 | 10,411,573 | 1,900 | 417 | 4.556354916067146 | 24,967.800959232613 | 0 | 890 | 461/461/0 |
| M2 | 13,149,268 | 1,628 | 417 | 3.904076738609113 | 31,533.016786570744 | 12,931 | 623 | 375/191/184 |
| M4 | 12,238,937 | 1,749 | 417 | 4.194244604316546 | 29,349.96882494005 | 8,516 | 743 | 403/305/98 |

M2 reduces partials per independent row by about 14.3% and D0 duplicates by 267, while M4 has
smaller yield changes. Mean extra terms per partial are **7.9428746928746925** for M2 and
**4.86906803887936** for M4; maxima are 22 and 16. These denser rows explain why raw yield and
fewer steps do not imply lower charged work. `[pcc:unverified]`

## Evidence and reproduction

Raw parent:
`gs://clyde-frog/artifacts/multibase-2lp-walk-20261226/final-20261226T014628Z/`.
`ARTIFACTS.json` binds **190 files and 10,722,787 bytes**, covering controls, smoke, full panel,
repeats, replay documents, and analysis. Local hashes and full remote readback pass.

- Results SHA-256 `254472d4757dc1eb9bd8f4826964039d12b74627ba8587e0f8ed65c42114f48f`.
- Rows SHA-256 `1573a3fa210e7b7b675ce9d07c215d6154ac591a1f8ad26664239829608ad18e`.
- Binary SHA-256 `939118322e57a87920a4d0056a2d1c80680bb5aad2ee4e61c74a2d97bf15e3d8`.
- Protocol SHA-256 `a7732781aba4f20eca073d053c686d2f153ba72e48afa8f4753fe8e43896e521`.
- Seeds SHA-256 `32173b7c66afc932c11df7bb699391c94b49a6c53be6d548e165bf935c4ca1c9`.
- Lean source SHA-256 `605fd7ea1e68db88020c7508ffe7f7d2d43619ca0185da9fecb2384d20a0c9cf`.

```sh
cd suite
cargo test --release --lib dense_2lp_relations
cargo test --release --example dense_2lp_relations
cargo build --release --example dense_2lp_relations
cd ..
python3 research/multibase_2lp_walk_20261226/run_ladder.py --repeat \
  --out research/multibase_2lp_walk_20261226/data/new-run
python3 research/multibase_2lp_walk_20261226/fit_results.py \
  research/multibase_2lp_walk_20261226/data/new-run \
  --reference-d0 /path/to/pinned/corrected-dense/results.json \
  --out research/multibase_2lp_walk_20261226/data/new-run/results.json
```

Every run directory must be fresh. Timing is algorithmic diagnostic only, with no isolation claim.

## Limits and next direction

This is a three-seed 12–18-bit toy panel with deterministic repeats, not independent replicates.
No beyond-18-bit extrapolation or matched-rho win is supported. A successor would need to retain
multi-base rank yield while bounding row width and replay/LA cost, or find a different mechanism
for non-enumerative independent relation yield.
