# L1 within-run analysis, phase 1, run selection --jobs 2

`[pcc:unverified]`; toy parameters (p = 786433); no speed claim and no claim about rho. Written by `analyze.py` from rows authenticated by `custody.py`. Ratios pair each lead arm only with the raw arm of its own run.

Status: **ok**

## Runs

| lead | role | run | jobs | verdict | cells read from |
|---|---|---|--:|---|---|
| rr | 2026-12-02 sweep (--jobs 2) | 20261202T055451Z-phase1 | 2 | FAIL | cells.tar.xz |
| rrsub | 2026-12-02 sweep (--jobs 2) | 20261202T090559Z-phase1 | 2 | FAIL | cells.tar.xz |
| sym | 2026-12-02 sweep (--jobs 2) | 20261202T124117Z-phase1 | 2 | PASS | cells.tar.xz |

## Replay across the raw arms

- rr vs rrsub: 197 rows completed in both, 0 mismatches
- rr vs sym: 197 rows completed in both, 0 mismatches
- rrsub vs sym: 197 rows completed in both, 0 mismatches

## rr: 2026-12-02 sweep (--jobs 2)

Runner verdict: **FAIL**: lead lost cells the reference completed at ['pkm-m3']

Planned-row accounting (tower rows; both arms):

| cell | arm | status | planned | completed | failed | timed out | not attempted | censored |
|---|---|---|--:|--:|--:|--:|--:|--:|
| pkm-m2 | baseline | ok | 144 | 134 | 0 | 10 | 0 | 0 |
| pkm-m3 | baseline | oom_killed | 126 | 45 | 0 | 21 | 36 | 24 |
| pkm-m4 | baseline | ok | 126 | 18 | 0 | 18 | 90 | 0 |
| pkm-m5 | baseline | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m6 | baseline | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m7 | baseline | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m8 | baseline | oom_killed | 108 | 0 | 0 | 6 | 30 | 72 |
| pkm-m9 | baseline | oom_killed | 90 | 0 | 0 | 2 | 0 | 88 |
| pkm-m2 | lead | ok | 144 | 134 | 0 | 10 | 0 | 0 |
| pkm-m3 | lead | ok | 126 | 42 | 0 | 24 | 60 | 0 |
| pkm-m4 | lead | ok | 126 | 18 | 0 | 18 | 90 | 0 |
| pkm-m5 | lead | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m6 | lead | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m7 | lead | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m8 | lead | oom_killed | 108 | 0 | 0 | 12 | 60 | 36 |
| pkm-m9 | lead | oom_killed | 90 | 0 | 0 | 0 | 0 | 90 |

Within-run pairs, raw / rr max_cols (> 1: rr narrower), and reach inside this run:

| m | kind | raw/rr | completed raw / rr | max N raw / rr |
|--:|---|---|---|---|
| 2 | kummer | 1.82 [1.54, 2.14] (n=44) | 44 / 44 | 16 / 16 |
| 2 | dickson | 1.76 [1.50, 2.08] (n=45) | 45 / 45 | 16 / 16 |
| 2 | isogeny | 1.22 [1.10, 1.37] (n=45) | 45 / 45 | 16 / 16 |
| 2 | all | 1.57 [1.44, 1.72] (n=134) | 134 / 134 | 16 / 16 |
| 3 | kummer | 1.36 [1.10, 1.68] (n=15) | 15 / 15 | 12 / 12 |
| 3 | dickson | 1.32 [1.05, 1.65] (n=15) | 15 / 15 | 12 / 12 |
| 3 | isogeny | 1.28 [1.18, 1.39] (n=12) | 15 / 12 | 12 / 9 |
| 3 | all | 1.32 [1.18, 1.48] (n=42) | 45 / 42 | 12 / 12 |
| 4 | kummer | 0.87 [0.87, 0.87] (n=6) | 6 / 6 | 8 / 8 |
| 4 | dickson | 0.84 [0.81, 0.86] (n=6) | 6 / 6 | 8 / 8 |
| 4 | isogeny | 0.36 [0.26, 0.51] (n=6) | 6 / 6 | 8 / 8 |
| 4 | all | 0.64 [0.50, 0.79] (n=18) | 18 / 18 | 8 / 8 |
| 5 | kummer | – | 0 / 0 | None / None |
| 5 | dickson | – | 0 / 0 | None / None |
| 5 | isogeny | – | 0 / 0 | None / None |
| 5 | all | – | 0 / 0 | None / None |
| 6 | kummer | – | 0 / 0 | None / None |
| 6 | dickson | – | 0 / 0 | None / None |
| 6 | isogeny | – | 0 / 0 | None / None |
| 6 | all | – | 0 / 0 | None / None |
| 7 | kummer | – | 0 / 0 | None / None |
| 7 | dickson | – | 0 / 0 | None / None |
| 7 | isogeny | – | 0 / 0 | None / None |
| 7 | all | – | 0 / 0 | None / None |
| 8 | kummer | – | 0 / 0 | None / None |
| 8 | dickson | – | 0 / 0 | None / None |
| 8 | isogeny | – | 0 / 0 | None / None |
| 8 | all | – | 0 / 0 | None / None |
| 9 | kummer | – | 0 / 0 | None / None |
| 9 | dickson | – | 0 / 0 | None / None |
| 9 | isogeny | – | 0 / 0 | None / None |
| 9 | all | – | 0 / 0 | None / None |

## rrsub: 2026-12-02 sweep (--jobs 2)

Runner verdict: **FAIL**: lead lost cells the reference completed at ['pkm-m2', 'pkm-m3']

Planned-row accounting (tower rows; both arms):

| cell | arm | status | planned | completed | failed | timed out | not attempted | censored |
|---|---|---|--:|--:|--:|--:|--:|--:|
| pkm-m2 | baseline | ok | 144 | 134 | 0 | 10 | 0 | 0 |
| pkm-m3 | baseline | oom_killed | 126 | 45 | 0 | 21 | 36 | 24 |
| pkm-m4 | baseline | ok | 126 | 18 | 0 | 18 | 90 | 0 |
| pkm-m5 | baseline | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m6 | baseline | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m7 | baseline | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m8 | baseline | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m9 | baseline | oom_killed | 90 | 0 | 0 | 5 | 0 | 85 |
| pkm-m2 | lead | oom_killed | 144 | 131 | 0 | 7 | 0 | 6 |
| pkm-m3 | lead | oom_killed | 126 | 45 | 0 | 15 | 36 | 30 |
| pkm-m4 | lead | ok | 126 | 18 | 0 | 18 | 90 | 0 |
| pkm-m5 | lead | oom_killed | 108 | 0 | 0 | 12 | 60 | 36 |
| pkm-m6 | lead | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m7 | lead | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m8 | lead | ok | 108 | 0 | 0 | 18 | 90 | 0 |
| pkm-m9 | lead | ok | 90 | 0 | 0 | 18 | 72 | 0 |

Within-run pairs, raw / rrsub max_cols (> 1: rrsub narrower), and reach inside this run:

| m | kind | raw/rrsub | completed raw / rrsub | max N raw / rrsub |
|--:|---|---|---|---|
| 2 | kummer | 1.99 [1.78, 2.25] (n=44) | 44 / 44 | 16 / 16 |
| 2 | dickson | 1.91 [1.69, 2.18] (n=45) | 45 / 45 | 16 / 16 |
| 2 | isogeny | 1.59 [1.48, 1.73] (n=42) | 45 / 42 | 16 / 14 |
| 2 | all | 1.83 [1.71, 1.95] (n=131) | 134 / 131 | 16 / 16 |
| 3 | kummer | 2.66 [2.24, 3.24] (n=15) | 15 / 18 | 12 / 12 |
| 3 | dickson | 2.49 [2.06, 3.07] (n=15) | 15 / 15 | 12 / 12 |
| 3 | isogeny | 2.07 [1.92, 2.25] (n=12) | 15 / 12 | 12 / 9 |
| 3 | all | 2.42 [2.19, 2.70] (n=42) | 45 / 45 | 12 / 12 |
| 4 | kummer | 1.57 [1.32, 1.87] (n=6) | 6 / 6 | 8 / 8 |
| 4 | dickson | 1.45 [1.15, 1.82] (n=6) | 6 / 6 | 8 / 8 |
| 4 | isogeny | 1.14 [1.12, 1.17] (n=6) | 6 / 6 | 8 / 8 |
| 4 | all | 1.37 [1.22, 1.57] (n=18) | 18 / 18 | 8 / 8 |
| 5 | kummer | – | 0 / 0 | None / None |
| 5 | dickson | – | 0 / 0 | None / None |
| 5 | isogeny | – | 0 / 0 | None / None |
| 5 | all | – | 0 / 0 | None / None |
| 6 | kummer | – | 0 / 0 | None / None |
| 6 | dickson | – | 0 / 0 | None / None |
| 6 | isogeny | – | 0 / 0 | None / None |
| 6 | all | – | 0 / 0 | None / None |
| 7 | kummer | – | 0 / 0 | None / None |
| 7 | dickson | – | 0 / 0 | None / None |
| 7 | isogeny | – | 0 / 0 | None / None |
| 7 | all | – | 0 / 0 | None / None |
| 8 | kummer | – | 0 / 0 | None / None |
| 8 | dickson | – | 0 / 0 | None / None |
| 8 | isogeny | – | 0 / 0 | None / None |
| 8 | all | – | 0 / 0 | None / None |
| 9 | kummer | – | 0 / 0 | None / None |
| 9 | dickson | – | 0 / 0 | None / None |
| 9 | isogeny | – | 0 / 0 | None / None |
| 9 | all | – | 0 / 0 | None / None |

## sym: 2026-12-02 sweep (--jobs 2)

Runner verdict: **PASS**: lead better than the reference at m in [2, 3, 4], including m = 2, with no cell lost

Planned-row accounting (tower rows; both arms):

| cell | arm | status | planned | completed | failed | timed out | not attempted | censored |
|---|---|---|--:|--:|--:|--:|--:|--:|
| pkm-m2 | baseline | ok | 144 | 134 | 0 | 10 | 0 | 0 |
| pkm-m3 | baseline | timeout | 126 | 45 | 0 | 27 | 54 | 0 |
| pkm-m4 | baseline | ok | 126 | 18 | 0 | 18 | 90 | 0 |
| pkm-m5 | baseline | unsupported | | | | | | |
| pkm-m6 | baseline | unsupported | | | | | | |
| pkm-m7 | baseline | unsupported | | | | | | |
| pkm-m8 | baseline | unsupported | | | | | | |
| pkm-m9 | baseline | unsupported | | | | | | |
| pkm-m2 | lead | ok | 144 | 134 | 0 | 10 | 0 | 0 |
| pkm-m3 | lead | ok | 126 | 51 | 0 | 21 | 54 | 0 |
| pkm-m4 | lead | ok | 126 | 24 | 0 | 24 | 78 | 0 |
| pkm-m5 | lead | unsupported | | | | | | |
| pkm-m6 | lead | unsupported | | | | | | |
| pkm-m7 | lead | unsupported | | | | | | |
| pkm-m8 | lead | unsupported | | | | | | |
| pkm-m9 | lead | unsupported | | | | | | |

Within-run pairs, raw / sym max_cols (> 1: sym narrower), and reach inside this run:

| m | kind | raw/sym | completed raw / sym | max N raw / sym |
|--:|---|---|---|---|
| 2 | kummer | 1.87 [1.61, 2.19] (n=44) | 44 / 44 | 16 / 16 |
| 2 | dickson | 1.78 [1.52, 2.10] (n=45) | 45 / 45 | 16 / 16 |
| 2 | isogeny | 1.37 [1.26, 1.51] (n=45) | 45 / 45 | 16 / 16 |
| 2 | all | 1.66 [1.53, 1.80] (n=134) | 134 / 134 | 16 / 16 |
| 3 | kummer | 2.60 [1.98, 3.39] (n=15) | 15 / 18 | 12 / 12 |
| 3 | dickson | 2.38 [1.76, 3.20] (n=15) | 15 / 18 | 12 / 12 |
| 3 | isogeny | 1.65 [1.38, 1.98] (n=15) | 15 / 15 | 12 / 12 |
| 3 | all | 2.17 [1.85, 2.53] (n=45) | 45 / 51 | 12 / 12 |
| 4 | kummer | 2.29 [1.40, 3.75] (n=6) | 6 / 9 | 8 / 12 |
| 4 | dickson | 1.86 [1.13, 3.04] (n=6) | 6 / 9 | 8 / 12 |
| 4 | isogeny | 0.56 [0.28, 1.10] (n=6) | 6 / 6 | 8 / 8 |
| 4 | all | 1.34 [0.82, 2.14] (n=18) | 18 / 24 | 8 / 12 |

## Cross-run diagnostics (labelled; not within-run, not a gate)

- sym/rr (lead arm of the sym run against lead arm of the rr run): m = 2: 0.95 [0.93, 0.97] (n=134); m = 3: 0.58 [0.54, 0.63] (n=42); m = 4: 0.48 [0.30, 0.80] (n=18)
- sym/rrsub (lead arm of the sym run against lead arm of the rrsub run): m = 2: 1.09 [1.02, 1.16] (n=131); m = 3: 1.08 [0.96, 1.20] (n=45); m = 4: 1.03 [0.72, 1.54] (n=18)
- rr/rrsub (lead arm of the rr run against lead arm of the rrsub run): m = 2: 1.15 [1.07, 1.24] (n=131); m = 3: 1.83 [1.70, 1.97] (n=42); m = 4: 2.14 [1.74, 2.67] (n=18)

## D7: the 2026-12-02 pooled pairing (union of the raw arms)

summary_phase1.json paired every lead with the union of the three runs' raw arms (first run wins). Recomputed here and checked against the committed file; `foreign` counts the pairs whose raw row did not complete in the lead's own run.

| lead | m | union pairs | of which foreign | union geomean | matches summary_phase1.json |
|---|--:|--:|--:|---|---|
| rr | 2 | 134 | 0 | 1.5742 | True |
| rr | 3 | 42 | 0 | 1.3236 | True |
| rr | 4 | 18 | 0 | 0.6427 | True |
| rrsub | 2 | 131 | 0 | 1.8274 | True |
| rrsub | 3 | 42 | 0 | 2.4187 | True |
| rrsub | 4 | 18 | 0 | 1.3745 | True |
| sym | 2 | 134 | 0 | 1.6588 | True |
| sym | 3 | 45 | 0 | 2.1705 | True |
| sym | 4 | 18 | 0 | 1.3357 | True |
