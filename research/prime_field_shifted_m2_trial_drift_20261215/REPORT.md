# Trial drift of the shifted-m2 hybrid is a property of trial semantics, not of the decomposition arm (follow-up to PR #2795)

Retrospective attribution study, 2026-12-15. Public synthetic toy instances only (`p` in {131, 1009, 4099}, split-graph bases with `d` in {3, 5, 5}). Every number below is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted; no speed, sub-rho or NIST-size claim is made.

## Question
PR #2795 (shifted-m2 QQ-Horner) landed as `inconclusive` because its mean trials-to-solve exceeded PR #2755's reported means by +38.7 % and +29.4 %, outside a pre-registered `±25 %` band, while every other prediction held (0 mismatches on every target; 21.6x to 257x fewer field ops than PR #2755's bivariate chain). Its report named the open test: a same-walk A/B against PR #2755's hybrid. Is the drift a property of the decomposition arm?

## Answer
No. Both decomposition arms are exact: each returns the complete relation set of a target (this arm: 0 mismatches against exhaustive enumeration on every target; PR #2755 reports 100 % bijection). Under a shared walk they therefore return the same rows, the same rank sequence and the same stopping trial — `lean/TrialDrift.lean`, `run_congr` and `ranksAlong_congr` (kernel-checked, no axioms). The trial count is a function of the walk schedule, the auxiliary relations collected, the stop rule, the fixture and the sample.

![Mean trials by configuration](FIGURE.svg)

Measured on identical fixtures and targets (24 split-graph fixtures x 24 targets per cell, 10 configurations, 17,280 solves, every recovered logarithm asserted equal to the planted scalar; raw rows `data/drift.jsonl` in the `isogeny-labs/artifacts` store, pointer committed; byte-identical replay):

| configuration | p=131 (d=3) | p=1009 (d=5) | p=4099 (d=5) |
|---|---:|---:|---:|
| `w4|full|m3new` | 7.62 (se 0.73; 1.168 rows/trial; P16-off 0.014) | 15.05 (se 1.05; 0.996 rows/trial; P16-off 0.000) | 51.74 (se 3.85; 0.272 rows/trial; P16-off 0.002) |
| `w4x3|full|m3new` | 6.87 (se 0.57; 1.144 rows/trial; P16-off 0.004) | 13.87 (se 1.07; 0.948 rows/trial; P16-off 0.002) | 47.62 (se 3.96; 0.267 rows/trial; P16-off 0.011) |
| `t8k|full|m3new` | 6.84 (se 0.62; 1.113 rows/trial; P16-off 0.008) | 12.72 (se 0.91; 0.979 rows/trial; P16-off 0.001) | 46.87 (se 4.33; 0.265 rows/trial; P16-off 0.010) |
| `t8|full|m3new` | 6.60 (se 0.53; 1.132 rows/trial; P16-off 0.002) | 12.86 (se 0.88; 0.965 rows/trial; P16-off 0.001) | 44.79 (se 3.87; 0.272 rows/trial; P16-off 0.006) |
| `t8|a1|diso|m3none` | 5.67 (se 0.47; 1.162 rows/trial; P16-off 0.003) | 10.94 (se 0.76; 0.960 rows/trial; P16-off 0.001) | 37.07 (se 3.15; 0.275 rows/trial; P16-off 0.004) |


Paired differences on the same fixture and target (`summary.csv`):

| pair (a − b) | p=131 | p=1009 | p=4099 |
|---|---:|---:|---:|
| `w4|full|m3new` − `w4x3|full|m3new` | +0.75 (se 0.13, t 5.9) | +1.18 (se 0.24, t 4.8) | +4.13 (se 0.88, t 4.7) |
| `w4x3|full|m3new` − `t8k|full|m3new` | +0.03 (se 0.11, t 0.2) | +1.15 (se 0.21, t 5.5) | +0.75 (se 0.95, t 0.8) |
| `t8k|full|m3new` − `t8|full|m3new` | +0.24 (se 0.10, t 2.3) | -0.13 (se 0.20, t -0.7) | +2.08 (se 0.89, t 2.3) |
| `w4|full|m3new` − `t8|full|m3new` | +1.02 (se 0.13, t 8.1) | +2.19 (se 0.21, t 10.2) | +6.95 (se 0.89, t 7.8) |
| `w4|a1|full|m3new` − `w4|a1|diso|m3new` | +0.73 (se 0.09, t 8.4) | +1.19 (se 0.12, t 10.3) | +5.90 (se 0.50, t 11.8) |
| `w4|full|m3new` − `w4|a1|full|m3new` | +0.18 (se 0.04, t 4.3) | -0.01 (se 0.03, t -0.4) | +0.25 (se 0.09, t 3.0) |
| `w4|full|m3new` − `w4|full|m3none` | -0.60 (se 0.06, t -9.9) | -0.71 (se 0.08, t -8.7) | -0.68 (se 0.18, t -3.8) |
| `w4|full|m3new` − `t8|a1|diso|m3none` | +1.95 (se 0.13, t 15.0) | +4.11 (se 0.21, t 19.6) | +14.67 (se 0.82, t 17.9) |

Reading `[pcc:unverified]`:
- The configuration reproducing PR #2755's trial semantics (its walk table, arity-1 collection, `log Q`-isolated stop, m=3 only when m=2 yields no relation) needs 1.95 / 4.11 / 14.67 fewer trials than this crate's Part-B semantics (t = 15.0, 19.6, 17.9), i.e. 26 % to 34 % fewer. That brackets the two reported means and exceeds the `±25 %` band on its own.
- Attribution at p = 131 / 1009 / 4099 (paired mean differences): walk table −1.02 / −2.19 / −6.95 (t = 8.1 / 10.2 / 7.8); stop rule −0.73 / −1.19 / −5.90 (t = 8.4 / 10.3 / 11.8); m=3 gating +0.60 / +0.71 / +0.68 in favour of firing m=3 on a rank miss (t = 9.9 / 8.7 / 3.8); arity-1 −0.18 / −0.01 / −0.25 (t = 4.3 / −0.4 / 3.0). The factors are not additive: their sum is −1.33 / −2.68 / −11.42 against a total of −1.95 / −4.11 / −14.67.
- The walk effect is an algebraic coefficient-spread effect, not a target-distribution effect: scaling the 4-entry walk's step multipliers by 3 at fixed table geometry and keying recovers 0.75 / 1.18 / 4.13 of the 1.02 / 2.19 / 6.95-trial walk difference (74 %, 54 %, 59 %), while switching the 8-entry table to the trial-keyed mixing changes −0.24 / +0.13 / −2.08. Rows per trial are equal across walks within 5 % in every cell (yield is a property of the target). The mechanism is the two-row identity (`two_rows_sub`, `two_rows_determine_target_log`): relations sharing a base support determine `log Q` only when their target coefficients differ; small step multipliers make signed combinations of rows cancel in the target column more often, so the `log Q` column stays longer in the span of the base columns and full rank takes more relations (14.99 vs 12.40 rows for rank 11 at p=1009).
- The `±25 %` band on 16-target means is a tight instrument for a fixed semantics (a 16-target mean deviates by more than 25 % from its cell mean with probability 0.000 to 0.015 across configurations) and therefore detected the semantic difference between the two implementations, not an arm effect.

## Decision
**Explained: the trial drift of PR #2795 is a trial-semantics effect (walk schedule and stop rule dominant), not a property of the decomposition arm.** The open item of PR #2795 is closed by this attribution. The reading of PR #2795 becomes: P1, P2 and the ops/recovery half of P3 hold; the "trial-drift" falsifier compared two different trial semantics and does not bear on the arm; the honest status of the algebraic arm is the one its own P4 states — obstructed, since a generic pair table is cheaper. No change to any number in PR #2795.

## What this does not say
Not a speed claim: fewer trials under PR #2755's semantics do not make the hybrid cheaper than a pair table, and the field-operation ledger is unchanged. Toy sizes only. The bootstrap is a resampling of the pooled trials, not a model of the walk. `firstTrial`/`run` model the rank by an abstract `rank` function; the identity of ranks with linear-algebraic rank is not formalized (core Lean has no Mathlib), and the unit step of Part B is stated under an explicit unit hypothesis.

## Artifacts
Crate `native/trial-drift` (zero dependency; `cargo clippy --all-targets -- -D warnings` clean; 4 tests, including exhaustive ground-truth bijection of the arm); `trial-drift drift 24 24 > data/drift.jsonl` (12.7 s, 1 thread) replays byte-identically; `trial-drift summarise < data/drift.jsonl > summary.csv`; `lean/TrialDrift.lean` (`leanprover/lean4:v4.35.0`, core only, 5 theorems, `0 sorry`, `lean/axioms.txt`); `FIGURE.svg`.
