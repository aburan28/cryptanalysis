# Folded point decomposition (hyperelliptic ± symmetry), genus 3: pre-registered fresh-seed A/B (2026-12-07)

PR #2352. Pre-registered in [`PREREG.md`](PREREG.md) (rules E1-E5 and predictions P1-P3 frozen and pushed before any run; Amendment 1
and Amendment 2 dated and pushed before the outcomes they touch). `[pcc:unverified]`: within-engine measurement on one shared cloud
container (4 cores, isolation unstated), 3 seeds per cell, one curve family (`y^2 = x^7 + a`). Every one of the 136 measured runs
that produced a result and every one of the 45 pilot runs is known-answer and verified (the 6 that did not run are the no-instance seed,
see Disclosure 2). Code under test: `--decomp-fold`, `--rho-predict-only` (`suite/src/highgenus/{ic,pipeline}.rs`).

## Verdict (wording fixed by the PREREG outcome table)

| rule | outcome | wording |
|---|---|---|
| **E1**, folded Arm 2 vs unfolded Arm 2 (headline arms) | **holds at nb 40, 42, 44, 46, 48** (3 of 3 seeds at every size) | **Measured improvement of the folded over the unfolded arm at every size measured.** Folded / unfolded: total 0.37, 0.13, 0.45, 0.30, 0.30 and wall 0.33, 0.64, 0.44, 0.43, 0.40 at nb 40..48. |
| **E2**, folded Arm 2 vs the walk baseline | **holds at nb 42, 44, 46, 48**; does **not** hold at nb 40 | **Measured improvement over the walk baseline at nb 42, 44, 46 and 48** (rho gap below). Folded / walk: total 0.048, 0.147, 0.050, 0.043 and wall 0.35, 0.19, 0.13, 0.092. At nb 40 the folded arm has the lower total (0.18x) but the walk is faster in wall (folded wall 1.38x the walk's, 0 of 3 seeds): no improvement there. |
| **E3**, folded Arm 2 vs the rho model, **registered at nb 48** | **mixed: wall lower only** | **Mixed, named exactly.** Median total 7.38e9 against the model's 7.03e9 (1.05x, not lower; per seed 1.05, 1.04, 1.05); median wall 40.4 s against the model's 86.8 s (0.47x, lower; per seed 0.46, 0.45, 0.48). Not a measured improvement over matched rho at nb 48 by the registered rule (both must be lower). |
| **E4**, scaling (descriptive) | total slope **1.83** (1.82-1.84) for the folded headline path against the model's **1.50**; wall slope **1.11** (1.08-1.14) against the model's **1.63** (1.45-1.81) | In **wall** the folded path grows more slowly than the model (the registered test passes); in **counted products** it does not. The wall slope is the less certain one (Disclosures 5, 6). |
| **E5**, gap to rho | every arm and size in the T2 table below | Headline folded arm / rho model, total: 0.64, 0.62, **2.31**, 1.00, 1.05; wall: 0.83, 0.95, 0.57, 0.34, 0.47 at nb 40..48. The nb 44 headline is a high-alpha outlier (Disclosure 1). |
| P1 (fold/unfold total in 0.45-0.60) | **fails**, in the favourable direction | 0.46 (nb 40), 0.30 (nb 46), 0.30 (nb 48): at equal alpha the fold removed more than predicted. |
| P2 (nb 44 folded total 0.5-0.8 of the model, wall 0.8-1.4) | **fails** | 2.31 and 0.57: the pilot's wall-based headline at nb 44 is alpha 0.90 (Disclosure 1). |
| P3 (nb 46, 48 ratio not above 1.25x the nb 44 ratio) | holds, **vacuously** | 1.00 and 1.05 against a nb 44 ratio of 2.31 that is inflated by the alpha 0.90 headline. |

**What this is.** The fold is a measured, verified improvement over the current index-calculus baselines: against the walk at nb 42-48
(total 0.043-0.15x, wall 0.092-0.35x) and against the previous best arm, the unfolded reduced-base arm (total 0.13-0.45x, wall
0.33-0.64x). Against matched rho the registered claim is **not** met: the headline arm's counted products sit 1.05x above the
rho model at nb 48 while its wall is 0.47x of the model's. Distance remaining to rho, in counted products, for the headline arm: 1.05x
(nb 48) and 1.00x (nb 46); for the unfolded arm it was 3.5x and 3.3x, and for the walk 24.5x and 19.9x.

**An observation that is not a verdict.** The three fixed folded alphas were pre-registered arms, so they ran on every size and seed and
are in T2. The middle one, `arm2f_a0.75_L2`, is below the rho model in counted products **and** in the model's wall at all five sizes, in
3 of 3 seeds at each size (total / model 0.79, 0.72, 0.68, 0.83, 0.82; wall / model 0.88, 0.89, 0.81, 0.39, 0.58). It is not the E3
headline arm (the pilot's wall rule chose alpha 0.80 at nb 48, whose total is 1.05x), it was singled out **after** seeing three fixed
alphas at five sizes, and its total ratio is not falling with size (slope 1.55 against the model's 1.50). It is a hypothesis for a
confirmatory pre-registered run on fresh seeds at larger sizes, not a result.

![chart](fold-chart.svg)

## What was measured

Instances: `ca-ic hec run <arm flags> --model hyperelliptic --genus 3 --source jacobi --n-bits NB,56 --seed <seed> --no-fold --fb-cap 400000
--force --max-seconds 3600` (y^2 = x^7 + a over F_q; q = 17291-17333, 26083-26293, 41399-43597, 65647-69203, 104147-105407 at
nb 40..48; the group is the whole Jacobian, of prime order of 43..51 bits). Arms, the identical instance per (nb, seed):

- **walk**: `--relations walk`, the engine default and the baseline.
- **arm2_a&lt;A&gt;_L2**: unfolded reduced factor base (about q^A places) plus 2 large primes: `--relations decomposition --decomp-fb-alpha A --large-primes 2`.
- **arm2f_a&lt;A&gt;_L2**: the same with `--decomp-fold`: class(P-bar) = -class(P), so log(P-bar) = -log(P); one column per conjugate pair of places with a sign on each
  entry, one large-prime column per pair, the reduced target halved. Ramified places keep an ordinary column.
- **rhop**: `hec rho --rho-predict-only`: the engine's rho cost model (sqrt(pi N / 2) group operations, divided by sqrt 2 for the negation map) times the measured
  per-addition field products `c_J` (234 products and 11 inversions) and a 64-addition timing for the per-operation time. **rho**: `hec rho`, the full reference run (nb <= 44 only).

Alphas: the pilot (seed 3624140556 only, 45 runs, 5 sizes) chose each family's headline alpha per size as the argmin of wall, with the
edge rule applied once: folded 0.80, 0.80, 0.90, 0.80, 0.80 and unfolded 0.75, 0.85, 0.85, 0.80, 0.80 at nb 40..48. The measured grid ran,
per (nb, seed): walk, both headlines, folded 0.70/0.75/0.80, rhop, rho (nb <= 44). Metrics: total = LA mulmods + `field_ops.index_calculus.mul`;
wall = factor base + relations + LA seconds; rho model total = expected group operations x `c_J.add_mul`; rho model wall = median over seeds
of `predicted_seconds`; inversions are reported separately (supplement S2).

## Results (median over the 3 seeds in use at each size; ratios are medians of per-seed ratios where marked)

### T1: headline arms against the walk and the rho model

| nb | rho model total | rho model wall s | walk total | walk wall s | Arm 2 (unfolded) | total | wall s | folded Arm 2 | total | wall s | folded/rho model total | folded/rho model wall | folded/walk total | folded/walk wall |
|---:|---:|---:|---:|---:|:--|---:|---:|:--|---:|---:|---:|---:|---:|---:|
| 40 | 4.71e+08 | 5.8 | 1.64e+09 | 3.5 | arm2_a0.75_L2 | 8.09e+08 | 14.3 | arm2f_a0.80_L2 | 3.01e+08 | 4.8 | 0.64 | 0.83 | 0.18 | 1.38 |
| 42 | 8.78e+08 | 10.5 | 1.13e+10 | 28.7 | arm2_a0.85_L2 | 4.03e+09 | 16.0 | arm2f_a0.80_L2 | 5.42e+08 | 10.0 | 0.62 | 0.95 | 0.05 | 0.35 |
| 44 | 1.8e+09 | 25.6 | 2.85e+10 | 74.2 | arm2_a0.85_L2 | 9.23e+09 | 31.7 | arm2f_a0.90_L2 | 4.15e+09 | 14.6 | 2.31 | 0.57 | 0.15 | 0.19 |
| 46 | 3.53e+09 | 70.3 | 7.03e+10 | 184.3 | arm2_a0.80_L2 | 1.17e+10 | 53.6 | arm2f_a0.80_L2 | 3.55e+09 | 24.1 | 1.00 | 0.34 | 0.05 | 0.13 |
| 48 | 7.03e+09 | 86.8 | 1.72e+11 | 440.9 | arm2_a0.80_L2 | 2.49e+10 | 102.9 | arm2f_a0.80_L2 | 7.38e+09 | 40.4 | 1.05 | 0.47 | 0.04 | 0.09 |

### T2: every arm against the rho model (E5): total / model · wall / model

| arm | nb 40 total/rho · wall/rho | nb 42 total/rho · wall/rho | nb 44 total/rho · wall/rho | nb 46 total/rho · wall/rho | nb 48 total/rho · wall/rho |
|:--|---:|---:|---:|---:|---:|
| arm2_a0.75_L2 | 1.72 · 2.48 | – | – | – | – |
| arm2_a0.80_L2 | – | – | – | 3.32 · 0.76 | 3.54 · 1.19 |
| arm2_a0.85_L2 | – | 4.59 · 1.52 | 5.13 · 1.24 | – | – |
| arm2f_a0.70_L2 | 1.08 · 1.11 | 1.00 · 1.08 | 0.93 · 0.92 | 0.95 · 0.55 | 0.93 · 0.82 |
| arm2f_a0.75_L2 | 0.79 · 0.88 | 0.72 · 0.89 | 0.68 · 0.81 | 0.83 · 0.39 | 0.82 · 0.58 |
| arm2f_a0.80_L2 | 0.64 · 0.83 | 0.62 · 0.95 | 0.62 · 0.98 | 1.00 · 0.34 | 1.05 · 0.47 |
| arm2f_a0.90_L2 | – | – | 2.31 · 0.57 | – | – |
| walk | 3.49 · 0.60 | 12.83 · 2.74 | 15.82 · 2.90 | 19.90 · 2.62 | 24.45 · 5.08 |

### T3: decision rules per size (amended seed set at nb 46; see Disclosure 2)

| nb | E1 folded vs unfolded (total ×, wall ×, seeds both lower, holds) | E2 folded vs walk (total ×, wall ×, seeds, holds) | E3 folded vs rho model |
|---:|:--|:--|:--|
| 40 | 0.37, 0.33, 3/3, **yes** | 0.18, 1.38, 0/3, **no** | both lower |
| 42 | 0.13, 0.64, 3/3, **yes** | 0.05, 0.35, 3/3, **yes** | both lower |
| 44 | 0.45, 0.44, 3/3, **yes** | 0.15, 0.19, 3/3, **yes** | mixed: wall lower only |
| 46 | 0.30, 0.43, 3/3, **yes** | 0.05, 0.13, 3/3, **yes** | mixed: wall lower only |
| 48 | 0.30, 0.40, 3/3, **yes** | 0.04, 0.09, 3/3, **yes** | mixed: wall lower only |

With the Gate read literally (`--as-frozen`: the three manifest seeds at every size), nb 46 is FAILED for every arm (one seed has no instance) and
E1/E2/E3 are "not computed" there; every other row and E3 at nb 48 are identical. Full literal tables: [`tables_as_frozen.md`](tables_as_frozen.md),
[`summary_as_frozen.json`](summary_as_frozen.json).

### T5: scaling (E4), OLS slope of log y on log q, seed-bootstrap 95% interval (B = 2000)

| series | slope (95% seed-bootstrap) | sizes | points |
|:--|:--|:--|---:|
| headline_arm2f.total | 1.83 (1.82–1.84); grows more slowly than the rho model (PREREG test): False | 40–48 | 15 |
| headline_arm2.total | 1.73 (1.73–1.74); grows more slowly than the rho model (PREREG test): False | 40–48 | 15 |
| walk.total | 2.45 (2.43–2.46) | 40–48 | 15 |
| arm2f_a0.70_L2.total | 1.42 (1.42–1.43) | 40–48 | 15 |
| arm2f_a0.75_L2.total | 1.55 (1.54–1.56) | 40–48 | 15 |
| arm2f_a0.80_L2.total | 1.83 (1.83–1.84) | 40–48 | 15 |
| headline_arm2f.wall | 1.11 (1.08–1.14); grows more slowly than the rho model (PREREG test): True | 40–48 | 15 |
| headline_arm2.wall | 1.14 (1.13–1.14); grows more slowly than the rho model (PREREG test): True | 40–48 | 15 |
| walk.wall | 2.52 (2.47–2.57) | 40–48 | 15 |
| arm2f_a0.70_L2.wall | 1.33 (1.32–1.35) | 40–48 | 15 |
| arm2f_a0.75_L2.wall | 1.24 (1.23–1.25) | 40–48 | 15 |
| arm2f_a0.80_L2.wall | 1.11 (1.08–1.14) | 40–48 | 15 |
| rho_model.total | 1.50 (1.50–1.50) | 40–48 | 15 |
| rho_model.wall | 1.63 (1.45–1.81) | 40–48 | 15 |

### T6: fold against unfold at equal alpha (P1)

| nb | alpha | folded/unfolded total |
|---:|---:|---:|
| 40 | 0.75 | 0.46 |
| 46 | 0.80 | 0.30 |
| 48 | 0.80 | 0.30 |

### Where the counted products go (medians, headline arms)

| nb | arm | total | LA mulmods | collection (IC mul) | relations | LA share |
|---:|:--|---:|---:|---:|---:|---:|
| 46 | folded `arm2f_a0.80_L2` | 3.55e9 | 2.28e9 | 1.28e9 | 37,627 | 64% |
| 46 | unfolded `arm2_a0.80_L2` | 1.17e10 | 9.23e9 | 2.50e9 | 75,194 | 79% |
| 48 | folded `arm2f_a0.80_L2` | 7.38e9 | 5.04e9 | 2.34e9 | 58,109 | 68% |
| 48 | unfolded `arm2_a0.80_L2` | 2.49e10 | 2.03e10 | 4.57e9 | 116,274 | 82% |
| 48 | walk | 1.72e11 | 1.71e11 | 6.5e8 | 104,352 | 99.5% |

At equal alpha (nb 48) the fold halves the relations (0.50x) and the collection products (0.51x) and cuts the linear-algebra products to
0.25x: the shape expected if rows and columns both halve and the sparse solve is roughly quadratic in them. That is a reading consistent with the data, not a test
of it. The linear algebra is still 64-68% of the folded headline's products at nb 46 and 48, so it is the binding stage after the fold.

### Controls and gates

- replay (pass 2 of seed 1): 34 runs, deterministic fields equal in all: **True**
- A/A wall ratio pass 2 / pass 1: median 1.046 (min 0.96, max 1.11)
- paired-instance and single-thread gates: all OK
- cells not ok: {'46/rho': 'not run (budget)', '48/rho': 'not run (budget)'}
- summary mode: **amended**; seeds by nb: {'40': [2111440244, 3607513024, 3962677002], '42': [2111440244, 3607513024, 3962677002], '44': [2111440244, 3607513024, 3962677002], '46': [2111440244, 2718708460, 3962677002], '48': [2111440244, 3607513024, 3962677002]}; (nb, seed) with no instance: [[46, 3607513024]]

### Thread-count control C1 (PREREG Amendment 2; post hoc, one seed)

Seed 2111440244 only; counted totals are thread-independent (column 'total equal').

| nb | arm | wall s, all cores | wall s, 1 thread | 1 thread / all | LA s, all cores | LA s, 1 thread | total equal | verified (1 thread) | 1-thread wall / rho model wall (registered median) | 1-thread wall / rho model wall (this run's own timing) |
|---:|:--|---:|---:|---:|---:|---:|:--|:--|---:|---:|
| 46 | arm2_a0.80_L2 | 53.6 | 86.9 | 1.62 | 21.5 | 54.1 | True | True | 1.24 | 1.48 |
| 46 | arm2f_a0.75_L2 | 26.7 | 30.7 | 1.15 | 3.6 | 6.9 | True | True | 0.44 | 0.52 |
| 46 | arm2f_a0.80_L2 | 22.7 | 29.8 | 1.31 | 6.6 | 13.6 | True | True | 0.42 | 0.51 |
| 46 | walk | 150.3 | 475.3 | 3.16 | 146.0 | 471.0 | True | True | 6.76 | 8.11 |
| 48 | arm2_a0.80_L2 | 99.5 | 190.3 | 1.91 | 44.5 | 129.4 | True | True | 2.19 | 1.43 |
| 48 | arm2f_a0.75_L2 | 50.0 | 60.7 | 1.21 | 7.2 | 15.3 | True | True | 0.70 | 0.46 |
| 48 | arm2f_a0.80_L2 | 40.4 | 58.8 | 1.45 | 12.0 | 30.7 | True | True | 0.68 | 0.44 |
| 48 | walk | 440.9 | 1261.5 | 2.86 | 433.7 | 1253.7 | True | True | 14.53 | 9.46 |

nb 46: folded/walk wall at one thread 0.063; nb 46: folded/unfolded wall at one thread 0.343; nb 48: folded/walk wall at one thread 0.047; nb 48: folded/unfolded wall at one thread 0.309; nb 46 folded alpha 0.80 wall 29.8 s at one thread vs 22.7 s on all cores, 0.42x the registered rho model wall; nb 48 folded alpha 0.80 wall 58.8 s at one thread vs 40.4 s on all cores, 0.68x the registered rho model wall

Reading (one seed, so descriptive): every arm's counted total is identical at one thread and every run verifies. Wall at one thread against all cores: walk 3.2x and 2.9x slower at
nb 46 and 48 (its linear algebra is 99% of its wall), unfolded Arm 2 1.6x and 1.9x, folded alpha 0.80 1.3x and 1.45x, folded alpha 0.75 1.15x and 1.21x. At one thread the folded alpha 0.80 arm takes
29.8 s (nb 46) and 58.8 s (nb 48), which is 0.42x and 0.68x of the registered rho model wall, and 0.51x and 0.44x of the model wall timed inside the same control; folded alpha 0.75 takes 30.7 s and 60.7 s (0.44x, 0.70x).
So the "wall below the model" reading at nb 48 survives one thread on this seed, the registered all-cores wall flatters every arm against a one-thread model by 1.2-1.5x, and the fold's advantage over the
walk and over the unfolded arm in wall is larger at one thread (folded/walk 0.063 and 0.047, folded/unfolded 0.34 and 0.31 at nb 46 and 48) than on all cores (0.13, 0.092; 0.43, 0.40).


### Supplement S1-S3 (post hoc, descriptive; not decision rules)

Factor-base products and every inversion are outside the registered `total`; the rho model's per-operation time is noisy. [`supplement.md`](supplement.md) shows
how far the conclusions move. Short version: factor-base products are 0.8-4.1% of the folded arms' total (headline folded at nb 48: total plus factor base = 1.07x the model instead of 1.05x); the headline folded arm's
inversions are 0.75-1.29x the model's (0.75x at nb 46 and 48), so at an inversion weight of 8 products the headline's ratio at nb 48 becomes 0.98 and at 32 it is 0.88 (the registered E3 does not
convert inversions and stays "mixed"; some fixed folded arms have more inversions than the model, up to 1.77x); the 15 `rhop` timings of seconds per group operation range 2.78e-6 to 1.44e-5 (5.2x), and with
one pooled value (2.90e-6) the model wall at nb 46 falls from 70.3 s to 43.9 s, at nb 44 from 25.6 s to 22.3 s, is the same at nb 40 (5.8 s) and moves by under 4% at nb 42 (10.5 s to 10.9 s) and nb 48 (86.8 s to 87.3 s).

Pooled seconds per rho group operation (median of 15 rhop runs): 2.9e-06; range 2.78e-06 - 1.44e-05 (5.2x).

| nb | arm | total (reg.) | FB mul | FB mul / total | total + FB / rho model | inversions IC / rho model | ratio at I=8 | at I=32 | at I→∞ | wall s | wall / rho wall (reg., per-run timing) | wall / rho wall (pooled s per op) |
|---:|:--|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | folded headline `arm2f_a0.80_L2` | 3.01e+08 | 1.2e+07 | 0.041 | 0.67 | 1.29 | 0.84 | 1.04 | 1.29 | 4.8 | 0.83 | 0.82 |
| 40 | unfolded headline `arm2_a0.75_L2` | 8.09e+08 | 1.2e+07 | 0.015 | 1.75 | 2.12 | 1.85 | 1.97 | 2.12 | 14.3 | 2.48 | 2.45 |
| 40 | fixed a0.70 `arm2f_a0.70_L2` | 5.09e+08 | 1.2e+07 | 0.024 | 1.11 | 1.77 | 1.29 | 1.50 | 1.77 | 6.4 | 1.11 | 1.09 |
| 40 | fixed a0.75 `arm2f_a0.75_L2` | 3.7e+08 | 1.2e+07 | 0.033 | 0.81 | 1.47 | 0.99 | 1.21 | 1.47 | 5.1 | 0.88 | 0.87 |
| 40 | walk `walk` | 1.64e+09 | 1.2e+07 | 0.007 | 3.51 | 0.95 | 2.81 | 1.98 | 0.95 | 3.5 | 0.60 | 0.59 |
| 42 | folded headline `arm2f_a0.80_L2` | 5.42e+08 | 2.1e+07 | 0.039 | 0.64 | 1.16 | 0.78 | 0.95 | 1.16 | 10.0 | 0.95 | 0.91 |
| 42 | unfolded headline `arm2_a0.85_L2` | 4.03e+09 | 2.1e+07 | 0.005 | 4.62 | 1.39 | 3.74 | 2.68 | 1.39 | 16.0 | 1.52 | 1.47 |
| 42 | fixed a0.70 `arm2f_a0.70_L2` | 8.74e+08 | 2.1e+07 | 0.024 | 1.02 | 1.59 | 1.18 | 1.36 | 1.59 | 11.3 | 1.08 | 1.04 |
| 42 | fixed a0.75 `arm2f_a0.75_L2` | 6.32e+08 | 2.1e+07 | 0.033 | 0.74 | 1.32 | 0.90 | 1.09 | 1.32 | 9.3 | 0.89 | 0.85 |
| 42 | walk `walk` | 1.13e+10 | 2.1e+07 | 0.002 | 12.85 | 0.86 | 9.58 | 5.65 | 0.86 | 28.7 | 2.74 | 2.64 |
| 44 | folded headline `arm2f_a0.90_L2` | 4.15e+09 | 3.4e+07 | 0.008 | 2.33 | 0.82 | 1.91 | 1.42 | 0.82 | 14.6 | 0.57 | 0.66 |
| 44 | unfolded headline `arm2_a0.85_L2` | 9.23e+09 | 3.4e+07 | 0.004 | 5.15 | 1.13 | 4.05 | 2.74 | 1.13 | 31.7 | 1.24 | 1.42 |
| 44 | fixed a0.70 `arm2f_a0.70_L2` | 1.67e+09 | 3.4e+07 | 0.020 | 0.95 | 1.37 | 1.06 | 1.20 | 1.37 | 23.6 | 0.92 | 1.05 |
| 44 | fixed a0.75 `arm2f_a0.75_L2` | 1.23e+09 | 3.4e+07 | 0.027 | 0.70 | 1.11 | 0.81 | 0.95 | 1.11 | 20.8 | 0.81 | 0.93 |
| 44 | fixed a0.80 `arm2f_a0.80_L2` | 1.11e+09 | 3.4e+07 | 0.030 | 0.64 | 0.95 | 0.72 | 0.83 | 0.95 | 25.1 | 0.98 | 1.12 |
| 44 | walk `walk` | 2.85e+10 | 3.4e+07 | 0.001 | 15.84 | 0.68 | 11.70 | 6.74 | 0.68 | 74.2 | 2.90 | 3.32 |
| 46 | folded headline `arm2f_a0.80_L2` | 3.55e+09 | 5e+07 | 0.014 | 1.02 | 0.75 | 0.95 | 0.86 | 0.75 | 24.1 | 0.34 | 0.55 |
| 46 | unfolded headline `arm2_a0.80_L2` | 1.17e+10 | 5e+07 | 0.004 | 3.33 | 1.06 | 2.71 | 1.97 | 1.06 | 53.6 | 0.76 | 1.22 |
| 46 | fixed a0.70 `arm2f_a0.70_L2` | 3.37e+09 | 5e+07 | 0.015 | 0.97 | 1.15 | 1.02 | 1.08 | 1.15 | 38.5 | 0.55 | 0.88 |
| 46 | fixed a0.75 `arm2f_a0.75_L2` | 2.94e+09 | 5e+07 | 0.017 | 0.85 | 0.91 | 0.86 | 0.88 | 0.91 | 27.4 | 0.39 | 0.62 |
| 46 | walk `walk` | 7.03e+10 | 5e+07 | 0.001 | 19.92 | 0.52 | 14.62 | 8.27 | 0.52 | 184.3 | 2.62 | 4.20 |
| 48 | folded headline `arm2f_a0.80_L2` | 7.38e+09 | 1.1e+08 | 0.015 | 1.07 | 0.75 | 0.98 | 0.88 | 0.75 | 40.4 | 0.47 | 0.46 |
| 48 | unfolded headline `arm2_a0.80_L2` | 2.49e+10 | 1.1e+08 | 0.004 | 3.56 | 1.02 | 2.86 | 2.03 | 1.02 | 102.9 | 1.19 | 1.18 |
| 48 | fixed a0.70 `arm2f_a0.70_L2` | 6.54e+09 | 1.1e+08 | 0.017 | 0.95 | 1.13 | 1.00 | 1.05 | 1.13 | 71.5 | 0.82 | 0.82 |
| 48 | fixed a0.75 `arm2f_a0.75_L2` | 5.8e+09 | 1.1e+08 | 0.019 | 0.84 | 0.89 | 0.85 | 0.87 | 0.89 | 50.0 | 0.58 | 0.57 |
| 48 | walk `walk` | 1.72e+11 | 1.1e+08 | 0.001 | 24.46 | 0.55 | 17.93 | 10.10 | 0.55 | 440.9 | 5.08 | 5.05 |

## Disclosures (read before citing a number)

1. **Pilot and headline arms.** The headline alpha of each family is chosen on **one** pilot seed by **wall**, as pre-registered. At nb 44 that picks folded alpha 0.90
   (wall 14.6 s, total 4.15e9 = 2.31x the model), while folded 0.75 and 0.80 have totals 1.23e9 and 1.11e9 (0.68x and 0.62x) with walls 20.8 s and 25.1 s. P2 fails and E3-style
   ratios at nb 44 are poor because of that choice, not because the fold stops working there. The pilot ran on a 2.10 GHz host, the measured grid on a 2.30 GHz host (item 3).
2. **A seed with no instance (PREREG Amendment 1).** At nb 46, measured seed 3 (3607513024) has no instance for any arm (generator error `budget exhausted: no hyperelliptic Jacobi-sum
   instance with a subgroup in range`, 6 runs, 1.2-1.6 s). It was replaced at that size only by the next derived measured seed (2718708460), run after the amendment was pushed. The literal
   frozen result (nb 46 FAILED) is reported beside it. Nothing else changes.
3. **A container restart and a host change.** The container restarted once at about 08:23 UTC during the first launch of the measured grid (11 runs done). Those 11 runs are excluded
   (`measured-interrupted-restart1/` in the archive) and the grid was relaunched from scratch with the same executable (sha256 identical). The pilot and the aborted launch ran on a Xeon at
   2.10 GHz (kernel v1252), the relaunched grid and the replacement seed on a Xeon at 2.30 GHz (kernel v1300), uninterrupted (`host.log`, every 2 minutes). Every arm of a measured cell ran on the same host.
4. **Exploratory runs before the PREREG.** Seed-1 single runs (not a study seed) showed about 2x lower total and wall for folded against unfolded at a fixed alpha. They motivated the study and are not evidence.
5. **"Single thread" means the relation collection.** The sparse linear algebra and the CRT minors run on rayon workers (all 4 cores), which the gate does not check
   (`relations.walk_threads == 1` only). The registered `wall` therefore includes multi-threaded LA while the rho model's time is one thread's; the predecessor study had the same setup. `total` does not depend on the
   thread count. PREREG Amendment 2 added control C1; read its table before quoting a wall ratio against the model.
6. **The rho model's wall is noisy.** Its per-operation time is a 64-addition timing: across the 15 `rhop` runs it ranges 2.78e-6 to 1.44e-5 s (5.2x); one run (nb 46, replacement seed) predicts 231.8 s where its neighbours predict 58-70 s. The nb 46 wall
   ratios (0.34-0.55) are flattered by this; nb 48, where the three timings agree within 2%, is the cleanest wall comparison. The model's total does not have this noise.
7. **The registered total leaves out** factor-base products and inversions (S1, S2). Inversions are of the same order as the model's (0.75-1.29x), so a total that converted them would move E3's total ratio
   (S2). The registered rule is kept.
8. **The fixed alpha 0.75 observation is post hoc** (see the Verdict): selected from 3 fixed alphas x 5 sizes after the data were seen.
9. **The reference rho is not matched rho.** The measured `hec rho` run spends 2.4x, 3.7x, 7.8x the model's products at nb 40, 42, 44 (and 2.6x, 4.1x, 7.6x its seconds) and is untuned and undiagnosed; the folded headline is lower than it in both, but no weight is put on that. The yardstick is the model.
10. **`--no-fold` is inert here.** Every run passes `--no-fold`, which switches off the engine's own automorphism fold. That fold is built only for the line-relation source
    (`pipeline.rs`: `source == RelationSource::Lines`, no reduced base, no large primes), so it never applied to the walk or to the decomposition arms; a paired walk run at nb 34 with and without the flag gave
    identical counts (LA mulmods 22,637,792, rows 4364, columns 4340, IC products 20,607,144; `nofold_check/` in the archive; the check was run again under the bench record with identical counts after a write race had dropped its first record entry). The walk baseline is therefore the engine default.
11. **Scope.** One curve family (`y^2 = x^7 + a`, q = 1 mod 7, prime group order), nb <= 48 (q up to about 105,000), 3 seeds per size, one container, unit mix of F_q products and Z/N multiplications as in the predecessor. The walk is the
    engine default, not the best walk. A fold of order 2 is not an order-14 fold (next lever below).
12. **Disclosure 5 was found after the grid ran**, from reading the source; control C1 is the response, and it is post hoc.

## Next lever (not part of this study's evidence)

Every one of the 15 measured instances has q = 1 mod 7 and a **prime** group order n = 1 mod 7 (all checked from the raw JSON). The curve `y^2 = x^7 + a` then has the automorphism rho: (x, y) -> (zeta x, y) of order 7 over F_q, and rho and
the hyperelliptic involution generate a group of order 14. On a group of prime order n = 1 mod 7, rho acts as multiplication by a primitive 7th root of unity mod n. If that holds in the engine, the fold of order 2 generalises to an
orbit fold of order 14: columns and relations divided by 14 and the linear algebra by about 14^2 in principle, which would attack exactly the stage that binds after the fold. This is a hypothesis `[pcc:unverified]`; it needs its
own pre-registration, a matched rho model that divides by sqrt 14 as well (otherwise the comparison is unfair), and a known-answer check. It is a curve-family-specific lever, not a generic genus-3 one.
The remaining deck items (plane-quartic Diem line relations, GHS covers, cover-and-decomposition over F_(q^6)) are still open.

## Reproduce

```
# in suite/: cargo build --release --bin ca-ic   (sha256 of the executable in the bench record)
# pilot (one seed):  REPLAY_SEEDS= SEEDS=3624140556 CELL_TIMEOUT=900 bash docs/highgenus/evidence/hec-decomp-fold-20261207/decomp_fold_ab.sh <out>/pilot
# summary + plan:    python3 -I decomp_fold_summary.py pilot <out>/pilot --plan P --ext-plan E   (extension arms once, PLAN=E, same dir)
# measured grid:     PLAN=P NBS="40 42 44 46 48" bash decomp_fold_ab.sh <out>/measured
# replacement seed:  PLAN=P NBS=46 SEEDS=2718708460 REPLAY_SEEDS= bash decomp_fold_ab.sh <out>/measured      (Amendment 1)
# control C1:        RAYON_NUM_THREADS=1 NBS="46 48" SEEDS=2111440244 REPLAY_SEEDS= PLAN=<plan> bash decomp_fold_ab.sh <out>/ctrl1
python3 -I decomp_fold_summary.py measured <out>/measured --pilot <out>/pilot --json summary.json
python3 -I decomp_fold_summary.py measured <out>/measured --pilot <out>/pilot --as-frozen --json summary_as_frozen.json
python3 -I make_tables.py summary.json tables.md; python3 -I make_chart.py summary.json fold-chart.svg
python3 -I supplement.py <out>/measured summary.json supplement.json supplement.md
```

In the seed derivation `sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]`, `<master>` is the literal string `0x4d5ad3177e597d1b` (with the `0x`); the bare hex gives other seeds.

`tar xzf ab-runs.tar.gz -C <dir>` gives `pilot/`, `measured/`, `measured-interrupted-restart1/` (excluded), `ctrl1/`, the plans, `host.log`, the executable sha256 and the summary outputs.

## Files

`PREREG.md` (frozen rules, Amendments 1-2) · `decomp_fold_ab.sh` (runner) · `decomp_fold_summary.py` (frozen summarizer, with the Amendment 1 flag) · `make_tables.py`, `make_chart.py`, `make_report.py`, `supplement.py` ·
`summary.json`, `summary_as_frozen.json`, `supplement.json`, `tables.md`, `tables_as_frozen.md`, `supplement.md` · `fold-chart.svg`, `report.pdf` · `ab-runs.tar.gz` (raw JSON of every run) · bench record `benchmarks/records/20261207T0746Z-hec-decomp-fold-ab.json`.
