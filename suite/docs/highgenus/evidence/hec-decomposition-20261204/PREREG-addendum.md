# Pre-registration addendum: decision rules for the decomposition A/B

Frozen 2026-12-05, **before any decomposition A/B data exists** (the only
decomposition runs so far are toy correctness runs). It tightens
`theory-and-predictions.md` after an independent review found that prediction 3
let a negative result be described as "crossover just beyond reach". Nothing
below may be edited after the first A/B cell is run; a change needs a dated
amendment that says what it replaces and why, made before the outcome it
affects. `[pcc:unverified]` until a bench record says otherwise.

## Arms and matching

- **Walk** (baseline, the current index calculus): `--relations walk`, cap=0.
- **Arm 1**, plain decomposition: `--relations decomposition`, all degree-1
  places as the factor base.
- **Arm 2**, reduced factor base with large primes: `--relations decomposition
  --decomp-fb-alpha A --large-primes L`, with A in {0.6, 0.667, 0.7} and
  L in {1, 2}. Parameters are chosen by a small pilot on seeds that are then
  **excluded** from the measured cells.
- Same instances for every arm: `--source jacobi`, `--no-fold`, g = 3
  hyperelliptic, seeds frozen per `docs/experiment-seeds.md`, at least 3 seeds
  per cell, sizes nb = 34, 36, 38, 40, 42, 44 (a size that cannot be run inside
  the budget is reported as **not measured**, never as a negative or a positive).

## Metrics

1. **LA mulmods**: `linear_algebra.stats.mulmods` (linear algebra only).
2. **Collection group operations** and, from the same run, the **measured**
   `c_J` (field products per Jacobian addition) and per-decomposition cost
   reported by the run. **Total mulmods = LA mulmods + collection group ops x
   measured c_J (+ measured decomposition cost x trials).** No estimated
   constant may enter a headline number; if a run does not report a measured
   constant, its total is **not computed** and only LA mulmods and wall are
   compared.
3. **Wall seconds**, reported next to the totals.
4. **Matched rho** from the engine's own rho cost model in the same unit.

## Gate

A cell is reported only if **every** seed in it has `index_calculus.verified ==
true`. A cell with any unverified seed is reported as **FAILED**, with the
number of failed seeds, and contributes **no** timing to any comparison, table,
fit or chart.

## Decision rules (all on medians over seeds, per size)

- **D1, Arm 1 vs walk.** Arm 1 is a measured **improvement over the baseline**
  at size nb iff its total mulmods **and** its wall are both below the walk's
  at that nb, in the median and in at least 2 of 3 seeds. Expected from the
  theory report: no improvement for nb <= 38. A win at nb <= 38 refutes the
  q^2-vs-walk scaling and is to be reported as a surprise.
- **D2, Arm 2 vs walk.** Same rule as D1.
- **D3, Arm 2 vs rho (the sub-rho claim).** Arm 2 beats rho iff, at **nb = 44**
  (the largest pre-registered size), median total mulmods < matched rho, with
  every seed in that cell verified. A win at a smaller nb is reported as such but
  does not satisfy D3 on its own. If Arm 2 does not beat rho at nb = 44, the outcome is a **measured negative**
  for the sub-rho claim **at the sizes measured**. The words "just beyond
  reach", "constant-limited" or "would win at larger q" are **not** permitted
  in the verdict; they may appear only as a labelled, separate extrapolation
  with its own stated assumptions.
- **D4, scaling.** Fit log(total) against log(q) over the verified sizes for
  Arm 2 (q = 2^(nb/3)). Report the slope with a seed-bootstrap 95% interval.
  The Gaudry-Theriault-Thome-Diem exponent 4/3 is **supported** only if the
  interval's upper end is <= 1.40; if it is above 1.40 the report says the
  measured scaling does not support the asymptotic claim at these sizes.
- **D5, gap to rho.** For every arm and size, report total / matched rho as the
  distance remaining, whether or not it is below 1.

## What each outcome is called

| outcome | verdict wording |
|---|---|
| D1 or D2 holds at some nb | measured improvement over the walk baseline at nb (rho gap stated) |
| D3 holds | measured improvement over matched rho at the sizes measured |
| none holds | measured negative, obstruction named, rho gap stated |
| a cell is FAILED or not measured | reported as such; no verdict on that cell |

## Not in scope of this addendum

Plane quartics (Diem line relations, expected O~(q)) have their own engine and
are not covered here; they need their own pre-registration before any run.

## Amendment 1 (2026-12-07), made before any measured A/B cell exists

Nothing has been measured under this addendum. The only decomposition runs so
far are toy correctness and pilot-sizing runs (seed 1, `--n-bits 28,34`, group
order 2^32), which are **excluded** from every cell below. Amendment 1 replaces
the text it names and nothing else; each replacement says why.

**Why now.** The code branch was merged with `origin/main` (139 commits). Main now
counts F_q field products per phase (`field_ops`: factor base, relations with
the smoothness tests and the solution check, replay), measures `c_J`, and
reports a rho cost in the same counter. That is a direct measurement of what
this addendum estimated as `group ops x c_J + decomposition cost x trials`.

1. **Total (replaces Metrics 2 and the "total mulmods" formula).**
   `total = linear_algebra.stats.mulmods + field_ops.index_calculus.mul`, where
   `field_ops.index_calculus` is the counted factor base plus relation phase.
   `field_ops.replay` is excluded for every arm (verification, identical in
   kind for all). Estimated `c_J`/`C_dec` products no longer enter any headline
   number. Unit caveat, unchanged from before: an F_q product and a Z/N
   multiplication are each counted as one "mulmod"; wall time is the
   independent check and is reported beside every total.
2. **Wall (adds a definition).** `factor_base.seconds + relations.seconds +
   linear_algebra.seconds` for every arm (the definition `cap_ab.sh` used).
3. **Matched rho (replaces Metrics 4; D3 and D5 read it).** Primary, as
   pre-registered: the engine's cost model `expected_group_ops =
   sqrt(pi N / 2) / sqrt 2` (negation map), read as
   `rho.prediction.expected_group_ops` of the `hec rho` run on the same
   instance, times `field_ops.c_j.add_mul` of that run. Secondary, reported
   beside it and **not** used for D3: that run's measured `rho.field_ops.mul`
   (one walk per cell). Inversions (`inv`) are reported as a separate column for
   every arm and are not converted into products (main's counter does not).
   A measured rho run is noisy (a single walk), which is why the model decides.
4. **Seeds (adds the manifest `docs/experiment-seeds.md` requires).**
   Study `hec-decomp-20261207`, master seed `0x7a3e91c4d2058b6f`, PRNG for the
   engine's own streams as in the code (`StdRng` seeded from `--seed`, with the
   engine's fixed per-stream xor constants), child seeds
   `sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]` read as a big-endian u32:

   | role | i | hex | decimal |
   |---|---|---|---|
   | measured | 1 | 0x548cf643 | 1418524227 |
   | measured | 2 | 0xcc5cdffa | 3428638714 |
   | measured | 3 | 0x589d271b | 1486694171 |
   | pilot | 1 | 0xa55b911a | 2774241562 |
   | pilot | 2 | 0x8ae1ae1a | 2330045978 |
   | pilot | 3 | 0x908206be | 2424440510 |

   The instance (curve, subgroup, `D1`, `D2`, `k`) is generated from `--seed`
   and `--n-bits nb,56`, so it is **shared** across arms; relation streams are
   internal to each arm and **independent** between arms. Arm order inside a
   (nb, seed) cell is the order of `sha256("<study>/order/v1|<master>|nb|seed|arm")`
   (stable, outcome-independent, counterbalanced over the grid).
5. **Pilot for Arm 2 (replaces the pilot sentence under Arms).** For each nb the
   Arm 2 configuration is the argmin of total over A in {0.6, 0.667, 0.7} x
   L in {1, 2} on pilot seed 1 only; if a pilot run fails, that configuration
   is dropped for that nb. The measured seeds never choose a configuration.
   All six configurations are still run on the measured seeds and reported, but
   only the pilot-chosen one is the Arm 2 of D2, D3, D4 and D5.
6. **Extra gates (add to Gate).** A cell is also FAILED if, within a (nb, seed),
   `group.n` or `instance.planted_k` differ between arms (unpaired instance), or
   `relations.walk_threads != 1` for any arm (wall comparisons are
   single-thread). A run that exceeds its 1800 s timeout is **not measured**.
7. **Noise and replay (adds, per the seeds policy).** Every cell of measured
   seed 1 is run twice (pass 1, pass 2). Pass 2 is the replay check (every
   deterministic field must match pass 1: recovered log, relation counts, LA
   and field-op counts) and the A/A timing-noise control; the median of the
   pair is **not** used as an independent replicate. Executable SHA-256,
   commit, `nproc` and load are recorded in the bench record.
8. **Arm 2 relation cap (states what the code does).** Collection stops at three
   times the full degree-1 base; if the system is not solved by then, the cell
   is FAILED (a measured negative for that configuration), not retried.

**Amendment 1a (2026-12-07, runner fix, before any run of it).** `decomp_ab.sh`
read `REPLAY_SEEDS` with `${REPLAY_SEEDS:-...}`, which treats an explicitly
empty value as unset and would have run an unwanted replay pass in the pilot.
It now uses `${REPLAY_SEEDS-...}`. No protocol rule changes; no cell had been
run.

**Amendment 1b (2026-12-07, pilot stage only, written before any pilot output at
nb = 42 or 44 was seen).** The pilot of Amendment 1 item 5 inherited the 1800 s
per-run timeout. At nb 34-40 the one-large-prime configurations (L = 1) took
5-10x as long as L = 2 at every size (for example nb 40: 232 s against 32 s),
so at nb 42 and 44 they could cost hours only to confirm they lose. For nb >= 42
the pilot-stage timeout is **600 s**; a configuration that times out is dropped
for that nb (as a failed pilot run is under item 5). The argmin is unchanged
unless every configuration exceeds 600 s, in which case the pilot is repeated at
1800 s. This changes only how long the *pilot* waits. The measured cells keep the
1800 s timeout and run **all six** configurations regardless, so a configuration
dropped by the pilot is still measured and reported.

**Amendment 1c (2026-12-07, after the pilot of Amendment 1 item 5 and before any
measured cell).** Pilot result on the pilot seed only: the argmin is
`arm2_a0.7_L2` at all six sizes, and total cost falls monotonically with alpha
(0.6 > 0.667 > 0.7) at every size, so the **pre-registered grid edge is binding**:
the pilot cannot tell where the optimum is. An Arm 2 tuned only to a grid whose
boundary it sits on would be an unfair arm against a walk whose bound is chosen
by the engine's own plan. Two changes, both made before any measured seed was run:

1. **Grid extension (replaces the alpha set in Arms).** Add alpha in {0.75, 0.8}
   with L = 2. The pilot is repeated for these two on the pilot seed, at all six
   sizes, and the argmin over all configurations that ran is the headline Arm 2
   per nb (same rule as item 5; measured seeds still never choose). The one-large-
   prime configurations are not extended (they were 5-10x worse than L = 2 at every
   pilot size).
2. **Measured-cell budget (replaces the "run all six" sentence of Amendment 1b).**
   L = 1 configurations are measured at nb <= 40 only (they finish there inside
   the pilot budget) and are **not run** at nb 42 and 44, where in the pilot they
   timed out at 600 s or took 304-470 s. "Not run (budget)" is reported as exactly
   that, never as a negative or a positive. All L = 2 configurations, the walk,
   Arm 1 and rho are measured at every size.
