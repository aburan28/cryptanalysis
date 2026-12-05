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
