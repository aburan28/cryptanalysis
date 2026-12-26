# Pre-registration: folded point decomposition, fresh-seed A/B (nb 40-48)

Frozen 2026-12-07, **before any run of this study** (pilot or measured). Code under test:
`--decomp-fold` and `--rho-predict-only` in PR #2351 (`suite/src/highgenus`, `suite/src/cli/tools/ic/hec.rs`).
Predecessor: the merged A/B `../hec-decomposition-20261204/` (PRs #2335, #2350). Nothing below may be edited
after the first run of this study; a change needs a dated amendment that says what it replaces and why,
made before the outcome it affects. `[pcc:unverified]` until a bench record says otherwise.

## What is being tested, and why

The hyperelliptic involution `y -> -y` makes the class of a place `P` the negative of the class of its
conjugate `P-bar`, so `log P-bar = -log P`. The folded source keeps one column per conjugate pair of places
(and one large-prime column per pair), with a sign. It removes real work: about half the columns, so about
half the relations to collect, and a smaller linear system. The matched rho model already takes a factor
sqrt 2 from the negation map; the unfolded decomposition arms take no symmetry. The previous A/B found Arm 2
faster than the walk at nb 42 and 44 and 2.3x above the rho model at nb 44.

## Disclosure of exploratory runs that informed this design (excluded from every cell)

While developing the fold, single runs on seed 1 (not a seed of this study, never reused) were made with the
same flags as below: nb 38, alpha 0.75, L = 2: unfolded total 3.90e8 / wall 7.6 s against folded 1.90e8 / 3.1 s;
folded at nb 42 (alpha 0.75) total 6.73e8 / wall 11.1 s; at nb 44 (alpha 0.7) 1.60e9 / 25.5 s and (alpha 0.75)
1.19e9 / 24.0 s. All verified. The rho model at those sizes is about 9.2e8 and 1.8e9 counted products (previous
study's medians). So the predictions below are not blind; the measured seeds, the pilot seed and the sizes 46
and 48 are untouched.

## Predictions written before the data

P1. Folding at equal alpha reduces total counted products to 0.45-0.60 of the unfolded value at every size.
P2. Folded Arm 2 total is below the rho model's at nb 44, in the range 0.5-0.8 of it; wall within 0.8-1.4 of the
model wall.
P3. The ratio folded Arm 2 / rho model at nb 46 and 48 is not larger than at nb 44 by more than 25%.
A prediction that fails is reported as failed; none is a decision rule.

## Instances

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source jacobi --n-bits NB,56 --seed SEED --no-fold --fb-cap 400000
--force --max-seconds 3600 --json`, single thread, sizes NB = 40, 42, 44, 46, 48. The instance is generated from
`--seed` and `--n-bits` and is shared by every arm of a (NB, seed) cell. Runner: `decomp_fold_ab.sh` in this directory.

## Arms

- **walk**: `hec run --relations walk` (the current baseline).
- **arm2_a<A>_L2**: unfolded reduced base + 2 large primes: `hec run --relations decomposition --decomp-fb-alpha A --large-primes 2`.
- **arm2f_a<A>_L2**: the same with `--decomp-fold`.
- **rho**: `hec rho` (full run, measured), **only for NB <= 44** (budget; "not run (budget)" at NB 46, 48).
- **rhop**: `hec rho --rho-predict-only`, the engine's rho cost model with its measured `c_J` and time per group
  operation, at **every** size.

## Pilot (chooses the Arm 2 parameters; the measured seeds never do)

Pilot seed `3624140556` only. For each NB: `arm2f` with alpha in {0.65, 0.70, 0.75, 0.80, 0.85} and `arm2` (unfolded) with alpha in
{0.70, 0.75, 0.80}, L = 2, pilot-stage timeout 900 s (a configuration that times out or fails is dropped for that NB).
The headline configuration of each family at each NB is the **argmin of wall** (ties by total) over the
configurations that ran. **Edge rule, fixed in advance:** if the argmin of a family is the smallest or largest alpha of its grid at
some NB, that family's grid is extended by one step (0.05) in that direction at that NB and the pilot repeated for the new
point, once; the argmin over all points that ran is then the headline.

## Measured cells

Measured seeds 2111440244, 3962677002, 3607513024 (manifest below). Per (NB, seed): walk, the two headline Arm 2
configurations, the fixed folded configurations `arm2f_a0.70_L2`, `arm2f_a0.75_L2`, `arm2f_a0.80_L2` (a configuration
that is also a headline one is run once), `rhop`, and `rho` (NB <= 44). Arm order inside a cell is the order of
`sha256("<study>/order/v1|<master>|nb|seed|arm")`. Every cell of measured seed 1 is run a second time (replay and A/A
timing control; pass 2 is not an independent replicate). Per-run timeout 1800 s ("not measured" beyond it).

## Metrics

- **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul` (as in the predecessor, Amendment 1 there);
- **wall** = `factor_base.seconds + relations.seconds + linear_algebra.seconds`;
- **rho model total** = `rho.prediction.expected_group_ops x field_ops.c_j.add_mul` of the `rhop` run; **rho model wall** =
  median over the three measured seeds of `rho.prediction.predicted_seconds` of the `rhop` runs (the per-operation time is
  measured from 64 additions and is noisy, about +-25% run to run; the replay pass reports its spread);
- secondary, never used for a verdict: the measured `rho` run's `field_ops.mul` and `seconds` (NB <= 44);
- inversions are reported separately and are not converted into products.

## Gate

A cell is reported only if every run in it has `index_calculus.verified == true` (`rho.verified` for `rho`; for `rhop`, which
runs no walk and so verifies nothing, `status == "predicted"` with a positive `field_ops.c_j.add_mul` and `rho.prediction.expected_group_ops`).
Otherwise it is
**FAILED**, with the number of failed seeds, and contributes no timing to any comparison, table, fit or chart. A cell is also
FAILED if `group.n` or `instance.planted_k` differ between arms of one (NB, seed), or `relations.walk_threads != 1`. A run over its timeout is
**not measured**, never a negative or a positive.

## Decision rules (medians over the three measured seeds, per size)

An arm **improves on** another at size NB iff its total **and** its wall are both lower in the median **and** in at least 2 of 3 seeds.

- **E1, fold vs unfolded.** Headline `arm2f` against headline `arm2`.
- **E2, fold vs walk.** Headline `arm2f` against the walk.
- **E3, sub-rho (the headline claim).** At **NB = 48**, `arm2f` (headline) beats the rho model iff median total < median rho model total
  **and** median wall < median rho model wall, with every seed of the cell verified. Outcomes are stated exactly: both lower =
  measured improvement over matched rho at the sizes measured; one of the two lower = mixed, named as such; neither = measured negative for
  the sub-rho claim at nb 48. A result at a smaller NB is reported as such and does not satisfy E3 by itself.
- **E4, scaling (descriptive).** OLS slope of log(total) and of log(wall) on log(q) over NB 40-48 for the headline `arm2f` path, for each fixed
  `arm2f` alpha, and for the rho model (realized q, seed-bootstrap 95% interval, B = 2000, seeded from the master). "Grows more slowly than the
  rho model" is stated only if the upper end of Arm 2's interval is below the lower end of the model's.
- **E5, gap to rho.** For every arm and size, total / rho model total and wall / rho model wall, whether or not below 1. Each is a ratio of medians over the measured seeds (the quantity E3 compares); the per-seed ratios are reported beside it.

| outcome | wording |
|---|---|
| E1 holds at NB | measured improvement of the folded over the unfolded arm at NB |
| E2 holds at NB | measured improvement over the walk baseline at NB (rho gap stated) |
| E3 both lower | measured improvement over matched rho at the sizes measured |
| E3 mixed or neither | named exactly; no "just beyond reach", "constant-limited" or "would win at larger q" in the verdict |
| a cell FAILED / not measured | reported as such; no verdict on that cell |

## Seed manifest (`docs/experiment-seeds.md`)

Study `hec-decomp-fold-20261207`; master `0x4d5ad3177e597d1b` = first 8 bytes of `sha256("hec-decomp-fold-20261207/master/v1")`.
Child seeds `sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]` as a big-endian u32:

| role | i | hex | decimal |
|---|---|---|---|
| measured | 1 | 0x7dda0574 | 2111440244 |
| measured | 2 | 0xec31a70a | 3962677002 |
| measured | 3 | 0xd70647c0 | 3607513024 |
| pilot | 1 | 0xd803ff0c | 3624140556 |
| pilot | 2 | 0x7023c578 | 1881392504 |
| pilot | 3 | 0x5a811dbf | 1518411199 |

Engine streams: `StdRng` seeded from `--seed` with the engine's fixed per-stream constants (as in the predecessor). The instance is shared
across arms; relation streams are independent between arms. Executable SHA-256, commit, host and load are recorded in the bench record.

## Not in scope

Plane quartics, GHS covers, cover-and-decomposition over F_(q^6) (own pre-registrations); folding the walk baseline (the walk is the
engine default and is not changed here); multi-threaded collection.

## Amendment 1 (2026-12-07, written after the measured grid ran and before any measured outcome was computed)

Nothing in this amendment depends on a timing, a total, a verification result or any arm's outcome. The summarizer had not been run on
the measured directory when it was written.

**(a) Observed.** In the measured grid at **NB 46, seed 3607513024** (measured seed 3), all six arms (`walk`, `arm2_a0.80_L2`,
`arm2f_a0.70_L2`, `arm2f_a0.75_L2`, `arm2f_a0.80_L2`, `rhop`) exited 1 after 1.2-1.6 s with
`budget exhausted: no hyperelliptic Jacobi-sum instance with a subgroup in range`. The instance generator found no instance for
`--seed 3607513024 --n-bits 46,56`; no relation source ran. This is a property of the instance, shared by every arm, not an arm
outcome. The generator is deterministic in `--seed` and `--n-bits`, so a rerun gives the same failure.

**(b) What the frozen rules give.** Read literally, the Gate marks a cell FAILED when any of its seeds has a failed run, so every
NB 46 cell would be FAILED, with 1 of 3 seeds failed, and NB 46 would contribute no timing to a table, a fit or a chart. The summarizer
reports exactly that under `--as-frozen` (seeds 2111440244, 3962677002, 3607513024 at every NB). This literal result stays in the evidence
beside the amended one.

**(c) Amended rule (used for the verdict tables, flagged wherever it applies).** A (NB, seed) pair for which every run reports the
no-instance error above has **no instance**. At that NB only, it is replaced by the next measured seed derived by the manifest rule,
`sha256("<study>/seed/v1|<master>|measured|i")[:4]` with the next unused `i`; if that seed also has no instance, the next one, and so
on. Computed now, before any run: **i = 4 -> 0xa20c32ec = 2718708460**; i = 5 -> 0x99cdbd1e = 2580397342 (spare). The replacement seed runs the
same arms at that NB as the others (`PLAN` unchanged), pass 1 only (the replay pass stays on measured seed 1 and is not repeated).
Every decision rule is then applied unchanged to the three seeds in use at that NB; E1/E2 still require 2 of those 3 seeds. The seed
set per NB and every dropped (NB, seed) are listed in `summary.json` (`seeds_by_nb`, `no_instance`). A pair with a failed run for any
other reason is not replaced: it stays a FAILED cell under the Gate.

**(d) Summarizer.** `decomp_fold_summary.py measured` gains `--as-frozen` and the per-NB seed set of (c); the table builder prints the
seed count per NB. No definition (total, wall, rho model, the decision rules, bootstrap) changes.

**(e) Execution record (disclosure, not a rule change).** The container restarted once at about 08:23 UTC during the first launch of the
measured grid, after 11 runs. Those 11 runs are set aside, excluded from every cell, and kept in the archive. The grid was relaunched
from scratch with the same plan, seeds and executable (sha256 `6c07f3a0...a7141`, verified identical). The pilot (and the aborted first
launch) ran on an Intel Xeon @ 2.10 GHz host (kernel v1252); the relaunched measured grid ran on an Intel Xeon @ 2.30 GHz host
(kernel v1300), logged every 2 min in `host.log` with no change until the grid ended. The headline configurations were chosen on the first host and
measured on the second; every arm of a measured cell ran on the same host. The replacement seed's cell is run in this same container, and its
host line is in `host.log`; if the host changes before it ends, that cell is set aside and rerun whole, by the same rule.

## Amendment 2 (2026-12-07, after the measured grid and the summary; adds a control, changes no rule)

**What was found.** The sparse linear algebra (`suite/src/highgenus/sparse.rs`) and the CRT minors run on rayon workers, which default to every
core of the host (4 cores here). This study's "single thread" (Instances, Gate) is the relation collection (`relations.walk_threads == 1`,
which the gate checks), not the linear algebra, so the registered `wall` includes multi-threaded LA while the rho model's time is one
thread's. The predecessor study had the same setup. `total` (counted products) does not depend on the thread count.

**Control C1 (post hoc, one seed, no decision rule).** Rerun at NB 46 and 48, measured seed 2111440244 only, with `RAYON_NUM_THREADS=1`
set in the environment of every run: `walk`, `arm2_a0.80_L2`, `arm2f_a0.80_L2`, `arm2f_a0.75_L2` and `rhop` (same runner, same flags, an
output directory of its own, timeout 1800 s). Reported in full whatever it shows: each arm's wall at one thread against the same arm's
registered wall, the single-thread wall against the registered rho model wall, and the single-thread E2/E3-style ratios on this one seed.
It does not replace a registered result; the registered `wall` comparison stays as registered and is read with this control beside it.

**Also reported (descriptive, `supplement.py`):** factor-base products and inversions that the registered `total` leaves out, inversions
against the rho model's inversions at several weights, and the rho model wall re-computed with one pooled seconds-per-group-operation.
