# Protocol — trial-drift attribution for the shifted-m2 hybrid (follow-up to PR #2795)

Label: **retrospective attribution study**. The protocol was written after the run (the lab rule for a protocol and a result published together); the run itself is a single frozen execution of the committed crate (`trial-drift drift 24 24`), replayed byte-identically.

## Hypothesis
PR #2795 reported mean trials-to-solve above PR #2755's by +38.7 % and +29.4 %, outside its pre-registered ±25 % band, and recorded the decision `inconclusive`. Both decomposition arms are exact (each returns the complete relation set of a target; PR #2795: 0 mismatches on every target; PR #2755: 100 % bijection), so for a shared walk they return identical relation sets and identical rank sequences. Hypothesis H1: the trial drift is an effect of trial semantics — walk schedule, arity-1 collection, stop rule, m=3 gating — plus fixture and sampling noise, and not a property of the decomposition arm. H2: the walk effect itself is an algebraic coefficient-spread effect: scaling the walk's step multipliers at fixed table geometry and keying reproduces most of it.

## Frozen inputs
Cells (p, d) in {(131,3), (1009,5), (4099,5)}; 24 split-graph fixtures per cell (seed rule in `SEEDS.json`); 24 targets per fixture; every configuration runs on the same fixtures and targets; every recovered logarithm is asserted equal to the planted scalar. Ten configurations (walk × arity-1 × stop × gating): `w4` = 4-entry table {G, Q, G+Q, 2G+Q} keyed on trial^seed (PR #2795's Part B walk); `t8` = 8-entry table {1,3,9,27}·G, {1,3,9,27}·Q keyed on splitmix(seed ^ trial·C ^ x) (PR #2755's walk); `w4x3` = w4 with step multipliers scaled by 3; `t8k` = t8 table keyed as w4 is; `a1` = arity-1 "target is ±P_k" relations collected (PR #2755); `diso` = stop when the log Q row is isolated (PR #2755) vs `full` = full rank (PR #2795); `m3new` = fire the m=3 fallback when m=2 yields no new independent row (PR #2795) vs `m3none` = only when m=2 yields no relation (PR #2755).

## Predictions
P1: every configuration recovers every logarithm (correctness gate). P2 (H1): the PR #2755-semantics configuration `t8|a1|diso|m3none` has lower mean trials than `w4|full|m3new` in every cell, and the paired difference decomposes with |t| ≥ 4 for walk and stop rule; arity-1 and gating are secondary. P3 (H2): `w4x3` recovers at least half of the `w4 → t8k` difference, and `t8k → t8` (keying only) is smaller than `w4x3 → t8k`... stated as: |w4x3 − w4| ≥ 0.5 · |w4 − t8| in every cell. P4: rows per trial are equal across walks within 5 % (the yield is a property of the target, not of the walk). P5: a 16-target mean deviates from the cell mean by more than 25 % with probability below 0.02 in every configuration, i.e. the ±25 % band of PR #2795 could not distinguish semantics that differ by less than the observed factors' effects with 16 targets... stated as: the bootstrap probability is reported; the reading is in the report.

## Falsifiers
H1 fails if the relation sets of the two arms differ on any common target (they cannot: both are exact; tested here for this arm against exhaustive ground truth on 60 targets). H2 fails if |w4x3 − w4| < 0.5 · |w4 − t8| in some cell.

## Cost accounting
Counted unit: one trial = one decomposition attempt on one walk point (the m=2 pass and, when fired, the shifted-m=3 pass). Field operations are not the object of this study (see PR #2795 for them). The bootstrap uses 20 000 resamples of 16 targets.
