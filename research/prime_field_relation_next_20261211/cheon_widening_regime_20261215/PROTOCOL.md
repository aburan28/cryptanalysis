# Frozen protocol: Cheon widening regime — larger subgroups and wider relation boxes

Study id: `CHEON-WIDENING-REGIME-20261215`. Frozen 2026-12-15 before
implementation outcomes or relation rows. Toy/public mathematics only.
Every result is producer-side `[pcc:unverified]`; no PCC claim,
asymptotic rate, wall-time result or deployed-target experiment is
permitted.

This is the scientific successor of the merged cost line
(`CHEON-H-XEDN-4A5B50-FIXEDBASE-20261211` -> `CHEON-SILENT-SELECTOR-
20261214` -> `CHEON-TAIL-SCREEN-20261214`, PRs #2895 and #2928). The
cost instruments are done: the selector removed the ordinate-box probe
cost and the mod-prime screen removed 44-56% of the rational tail, both
losslessly, with identical relation output. The family's verdict is
consistent: constructive positive as a mechanism, alias-only as a relation
source at the frozen sizes. The open question this study answers is the
thread's own (H-XEDN-4a5b50): **does the prescribed-lift family ever
produce a row outside the degree-through-three alias span, and does a
wider regime change that?**

The yield evidence motivates the regime change: certified relations appear
exactly when the source-scalar condition `a*(i+1) + b*(j+1) = 0 (mod r)`
has solutions in the frozen `|a|,|b|<=8` box — 16 at r=5, 4 at r=7, 1 at
r=11, 0 at r=3 (p=83). The number of box solutions of the congruence
grows with the box width and shrinks with r, so the frozen box starves at
larger subgroups. This study separates the two effects: old primes at
widened boxes (fixed small r) and new primes at the frozen box and beyond
(growing r).

## 1. Corpus

Source curve unchanged: `E0: y^2 = x(x^2 - x + 16)`, `A0=-1, B0=16`.

Primes, frozen before outcomes (r = largest prime point order = largest
prime divisor of #E(F_p), by Lagrange and Sylow):

| p | #E(F_p) | r | role |
|---|---------|---|------|
| 43 | 40 | 5 | old: continuity + widened-box control at fixed small r |
| 101 | 88 | 11 | old: continuity + widened-box control |
| 131 | 136 | 17 | new: smallest larger subgroup |
| 353 | 344 | 43 | new: the historical Cheon-example prime of the thread's literature |
| 461 | 472 | 59 | new: large subgroup |
| 563 | 568 | 71 | new: largest subgroup |

Generators and bases (design-time computation, not run results):
G(131)=(28,1), G(353)=(9,63), G(461)=(5,203), G(563)=(28,60); on all four
new primes every fixed-base abscissa is a quadratic residue (the
squareclass pattern of the frozen panels), so on p=131/563 (3 mod 4) only
the `(+,+)` arm is eligible and on p=353/461 (1 mod 4) all four arms are.

Relation-box arms: `|a|,|b| <= B` with `b != 0` and `gcd(a,|b|)=1`, for
`B in {8, 16, 32}` — B=8 is the frozen panel's box (continuity control),
B=16 and B=32 are the widened arms. The cell domain is carried over
unchanged: `t_max=64`, four representatives per point, ordinate shifts
`[-8,8]`, fixed base `[G,...,kG]` with `k=min(6,r-1)`, screen primes
`{1009, 1013}`.

## 2. Instruments

The composed cost instruments run exactly as merged, with the screen's
relation box widened to the arm's bound (the screen searches the study's
box, so losslessness is with respect to that box):

- **selector+screen arm** (production): the silent selector enumerates
  same-sign cells exactly; mixed-sign arms use the unchanged box
  fallback; the mod-prime screen rejects a cell only when every good
  screen prime finds no witness for the arm's box; survivors run the
  unchanged rational pipeline at the arm's bound.
- **box arm** (reference, bound 8 only): the original full-box pipeline
  (`cheon_lift::evaluate_cell`), unscreened.

Per (prime, bound) cell the pipeline records: certified relation rows
(global + source replay, mutation controls), alias classification against
the unchanged line/conic/degree-three `RelationSystem` over `F_r`,
non-alias rank beyond degree three, and charged totals.

## 3. Targets

Coordinate-only targets at bound 8 only (the recovery question is about
the relation box, and the widened arms' target runs would multiply the
cost without answering the regime question): on every prime, every nonzero
`d` in `1..r-1`; the evaluator alone forms `Q=[d]G`; the solver receives
only `p` and the coordinates of `G` and `Q`; a candidate is returned only
after `[candidate]G=Q`. Both arms run (selector+screen and box); recovery
sets must be identical.

## 4. Controls and invalid-run rules

- **Continuity (bound 8, old primes):** the selector+screen arm's relation
  rows must equal the frozen selector+screen panel's rows on p=43 (16
  relations) and p=101 (1 relation), compared by the committed validation
  script against the frozen `results.json` files.
- **Losslessness (bound 8, all primes):** box arm vs selector+screen arm:
  identical ordered relation rows and identical target recovery sets.
- **Mutation controls** carry over (on-curve `+1`, coefficient `a+1`,
  off-curve generator).
- **Byte replay:** run the complete panel twice; `results.json` and
  `results-replay.json` must be byte-identical.
- Any crash, timeout, incomplete enumeration or invalid control is
  inconclusive/failed infrastructure, never a mathematical zero.

## 5. Predictions

`PREDICTIONS.json` is frozen before outcomes:

- **P1 (continuity + losslessness):** identical ordered relation rows and
  target sets between the two arms at bound 8 on all six primes; on the
  old primes the bound-8 rows equal the frozen selector+screen data.
- **P2 (monotonicity):** relation counts are non-decreasing across the
  bound arms on every prime, and strictly increasing on at least one
  prime.
- **P3 (the bet):** non-alias rank beyond degree three is at least 1 on at
  least one (prime, bound >= 16) cell.
- **P4 (target correctness):** every returned candidate on both arms is
  coordinate-checked and correct.
- **P5 (starvation):** the bound-8 arm produces at most 4 certified
  relations in total across the four new primes, and at least one new
  prime produces none.

## 6. Cost model, resources, artifacts

Charged API operations only; the screen's small-field work stays in its
own counter class; no cross-class total, no timing tier, no benchrec
benchmark. One local CPU process under `exp compute`, no GPU/cloud, at
most 45 minutes per release build, **120 minutes** per complete panel run
(the widened regime is larger than the frozen panels; any exceedance is a
disclosed resource deviation, not a timing result) and 2 GiB memory.
Retain `results.json`, `results-replay.json`, compact `summary.json`,
`environment.json`, source/binary hashes, `REPORT.md`, `diagram.svg` and
`REPORT.pdf`, the validation script, plus
`research_notes/prime_field_relation_next_20261211/cheon_widening_regime_
20261215.md`.

Any protocol, corpus, parameter, prediction or cost-boundary change
requires a dated pre-outcome amendment and new hashes; post-outcome
changes cannot redefine the frozen gates. The original H-XEDN-4a5b50
32-pair corpus is VLT1 ciphertext remotely and is not claimed to be
replayed.