# Order-14 automorphism fold of genus-3 point decomposition on y² = c(x⁷ + a): pre-registered fresh-seed A/B (2026-12-07)

Pre-registered in [`PREREG.md`](PREREG.md) (rules F1-F6, C and predictions P1-P5 frozen and pushed before any pilot or measured run; no amendment).
`[pcc:unverified]`: within-engine measurement on one shared cloud container (Intel Xeon 2.3 GHz, 4 cores, isolation unstated), single thread
(`RAYON_NUM_THREADS=1`, linear algebra included), serial, 3 seeds per size, one curve family. Every measured run that produced a result is
known-answer and verified (all 21 (size, seed) gates OK); 204 measured runs (159 in pass 1, of which one hit the 1800 s timeout, and 45 in the pass-2
replay) and 79 pilot runs. Code under test: `--decomp-fold14`, `--rho-automorphism` (`suite/src/highgenus/{orbit,ic,pipeline}.rs`,
`suite/src/cli/tools/ic/hec.rs`; PRs #2356, #2357). Predecessor: the ± fold study [`../hec-decomp-fold-20261207/`](../hec-decomp-fold-20261207/README.md).

## Verdict (wording fixed by the PREREG outcome table)

| rule | outcome | wording |
|---|---|---|
| **F1**, order-14 fold vs the ± fold (both headline arms) | **holds at nb 40, 42, 44, 46, 48, 50, 52** (3 of 3 seeds at every size) | **Measured improvement of the order-14 fold over the ± fold at nb 40-52.** Order-14 / ±: total 0.112, 0.108, 0.107, 0.067, 0.064, 0.067, 0.060 and wall 0.080, 0.074, 0.047, 0.075, 0.076, 0.084, 0.095 at nb 40..52. |
| **F2**, order-14 fold vs the walk baseline (nb ≤ 48) | **holds at nb 40, 42, 44, 46, 48** (3 of 3 seeds) | **Measured improvement over the walk baseline at nb 40-48** (rho gap below). Order-14 / walk: total 0.029, 0.006, 0.004, 0.003, 0.002 and wall 0.062, 0.011, 0.006, 0.004, 0.003. The walk was not run above nb 48. |
| **F4**, order-14 fold vs the automorphism-matched model `rhopa`, **registered headline sizes nb 48 and 52** | **both lower and robust at nb 48 and 52**, and at the other five sizes | **Measured improvement over the automorphism-matched rho model at nb 40, 42, 44, 46, 48, 50, 52** (the two registered headline sizes are nb 48 and 52). nb 48: total 0.134 of the model (per seed 0.133, 0.143, 0.136), wall 0.082 (0.080, 0.087, 0.080); S₈ 0.27, S₃₂ 0.43. nb 52: total 0.120 (0.120, 0.123, 0.115), wall 0.079 (0.077, 0.057, 0.102); S₈ 0.19, S₃₂ 0.28. The tightest robust case is nb 40: total 0.241, wall 0.123, S₃₂ 0.86; on inversions alone the arm's count exceeds the model's at nb 40 and 42 (1.27×, 1.26×; supplement S2). |
| **F3**, order-14 fold vs the negation-map model `rhop` (reported) | both lower and robust at all seven sizes | nb 48: total 0.051, wall 0.047; nb 52: total 0.045, wall 0.048. All sizes in T3. |
| **F3m / F4m**, secondary, vs the measured walks | `rhoa` (14-class walk, nb 40-52): both lower at all seven sizes. `rho` (negation-map walk): both lower at nb 40-46; **nb 48 not measured, nb 50 and 52 not run** | Described, never a verdict. Order-14 / measured `rhoa`: total 0.231, 0.319, 0.191, 0.102, 0.078, 0.069, 0.065 and wall 0.126, 0.167, 0.106, 0.067, 0.051, 0.044, 0.052 at nb 40..52 (3 seeds, a walk is heavy-tailed). **Not in every seed:** at nb 52, seed 1747962035, the headline is 1.74× that walk's total and 1.70× its wall, the walk having used 0.06× the model's group operations; per-seed values are in T9. |
| **F5**, scaling against realized q (OLS slope of log y on log q, seed-bootstrap 95%, B = 2000) | order-14 headline **total slope 1.25 (1.24-1.26)** against `rhopa`'s and `rhop`'s **1.50 (1.50-1.50)**; **wall slope 1.39 (1.37-1.41)** against `rhopa` 1.51 (1.41-1.60) and `rhop` 1.54 (1.44-1.64) | The registered test ("grows more slowly than a rho model": upper end of the arm's interval below the lower end of the model's) **passes for the order-14 headline in total against both models** (0.23 between the interval ends against `rhopa`) **and in wall against both, but the wall test against `rhopa` passes by only 0.0009 between interval ends (1.4120 against 1.4128)**: at the margin of the bootstrap noise, with a model wall that carries about 2× timing noise. Against `rhop` the wall margin is 0.025. The ± headline's total slope is 1.50 (1.48-1.52) and does not pass, but its wall slope 1.30 (1.27-1.33) passes the same wall test and is lower than the order-14 headline's 1.39, so the wall test does not separate the two folds. The walk's slopes are 2.47 (total) and 2.74 (wall), nb 40-48. Seven sizes, three seeds, toy sizes: fitted slopes over nb 40-52, not an asymptotic claim. |
| **F6**, gap to rho | every arm and size in T2 | Headline order-14 / `rhopa`, total: 0.24, 0.22, 0.18, 0.15, 0.13, 0.14, 0.12 and wall: 0.12, 0.10, 0.09, 0.09, 0.08, 0.08, 0.08 at nb 40..52. Distance remaining to the two matched rho models **in this engine, on this family, at these sizes: none** (the ratios are below 1 at every size; the wall ratio falls with size, the total ratio is not monotone: 0.134 at nb 48 and 0.139 at nb 50, where the headline α changes). Against the measured 14-class walk the headline is not below in every seed (T9). |
| **C**, confirmatory: fixed ± fold `arm2f_a0.75_L2` vs `rhop` (nb 40-48) | **both lower at all five sizes** (median); at nb 44 the wall is lower in 2 of 3 seeds | The predecessor's post hoc observation **holds on fresh seeds by the F3 wording (both lower in the median), now with single-thread linear algebra; the margins are thin at nb 44 (wall 0.968, lower in 2 of 3 seeds) and at nb 40-42 (S₃₂ 0.99 and 0.92)**: total / model 0.811, 0.756, 0.660, 0.842, 0.818 and wall / model 0.881, 0.895, 0.968, 0.715, 0.607 at nb 40..48 (nb 50: 0.778 · 0.614, nb 52: 0.752 · 0.513 reported). |
| P1 (columns ± / order-14 in [6, 8]) | **holds** | 6.99-7.00 at every size: the orbit base is 7× smaller than the ± base, as the algebra says. |
| P2 (fixed α 0.75 order-14 / ± total in [0.08, 0.30]) | **holds** | 0.187, 0.178, 0.158, 0.107, 0.100, 0.092, 0.083 at nb 40..52. |
| P3 (headline total / `rhopa` ≤ 0.5 at nb 48 and 52) | **holds** | 0.134 and 0.120. |
| P4 (linear algebra ≤ 15% of the headline total) | **holds** | 1.8%, 4.0%, 3.4%, 5.2%, 9.5%, 6.8%, 11.8% at nb 40..52. |
| P5 (headline total slope below `rhopa`'s) | **holds** | 1.25 against 1.50. |

Ratios in F1 and F2 are medians of per-seed ratios; F3, F4, F6 and the T1/T2 ratios are ratios of medians (they can differ in the third digit, e.g. F1 total at nb 44: 0.107 as a median of ratios, 0.111 from the T1 medians). Per-seed ratios are in `summary.json` and T4/T9.

The predictions were **not blind**: a non-study seed was run before the PREREG was frozen (disclosed in it), and all five hold. They are reported, not rules.

## What this is, and what it is not

**What it is.** On the family `y² = c(x⁷ + a)` (every measured instance has c = 1) the order-14 automorphism σ = ι∘ρ cuts the decomposition system's columns by 7 relative to the ± fold
(P1: 6.99-7.00). For the pilot-selected headline arms it cuts the counted products by 9-17× (F1, total 0.060-0.112) and the single-thread wall by 10-21× (0.047-0.095); for the
selection-free fixed α 0.75 pair the products are cut by 5-12× (P2, 0.083-0.187) and the wall by 7-10× (0.100-0.145, nb 44 the smallest). Linear algebra, 99.6% of
the walk's counted products at nb 48 and 51% of the ± fold's at nb 52, is 12% of the order-14 fold's at nb 52. Against both matched Pollard rho models
the headline arm has fewer counted field products **and** less wall time at every size from nb 40 to nb 52, in the median and in 3 of 3 seeds, robust to
the registered inversion weights (8 and 32; on inversions alone the arm exceeds `rhopa`'s at nb 40 and 42, 1.27× and 1.26×, see the supplement). By the owner's success criterion this is a verified, measured improvement over the current index-calculus baseline
(the walk: total 0.002-0.029x, wall 0.003-0.062x) and over the previous best arm (the ± fold), and by the registered F4 rule over the automorphism-matched rho model at the sizes named.

**What it is not.**

- **One family.** The order-14 automorphism group exists for `y² = c(x⁷ + a)` only. Nothing here is a claim about generic genus-3 hyperelliptic
  curves, plane quartics, or any curve without this group. The instances are toy, synthetic public benchmark instances: realized group orders 2⁴³ (nb 40) to 2⁵⁵ (nb 52) over F_q with q from about 1.7e4 to 2.6e5, all of the form `y² = x⁷ + a`.
- **Not an asymptotic claim.** The fitted slopes cover nb 40-52. Asymptotically, genus-3 index calculus is already below rho's q^1.5 in the literature
  (as recalled, `[pcc:unverified]`: the double-large-prime variants run in about q^(2-2/g), that is q^(4/3), against rho's q^(g/2) = q^1.5; the research-kb server was
  unreachable and this was not looked up). What this study measures is **the constant factor inside this engine at
  these sizes**, and that the symmetry of this family moves it a long way.
- **Not a novelty claim.** Orbit-reduced factor bases under automorphisms are in the literature (Faugère-Gaudry-Huot-Renault 2014; Tsakou-Ionica 2021), known here
  only as search snippets and not read. The contribution is this implementation's measured cost against the stated baselines.
- **The rho models are models.** `rhop` is √(πN/2)/√2 group operations (negation map); `rhopa` divides by a further √7 (class size 14). Each is multiplied by
  the measured field products per group addition (234 products and 11 inversions, `c_j`). Their wall is a 64-addition timing that varies 2.0× across runs
  (2.65e-6 to 5.25e-6 s per group operation, `rhop` and `rhopa` runs together). The measured walks are only a partial check: with three seeds each, the measured negation-map walks used 1.9-14.3× the model's group
  operations in the 14 runs that finished (nb 40-48) and the measured 14-class walks 0.06-2.1×; the headline is below them in the median at every size, but not in every seed (T9).

## Results (medians over the 3 seeds at each size; no replacement seed was needed, `summary_as_frozen.json` equals `summary.json` apart from its mode label)

### T1: headline arms against the walk and both rho models

| nb | `rhop` total | `rhop` wall s | `rhopa` total | `rhopa` wall s | walk total | walk wall s | fold-2 | total | wall s | fold-14 | total | wall s |
|---:|---:|---:|---:|---:|---:|---:|:--|---:|---:|:--|---:|---:|
| 40 | 4.53e+08 | 5.9 | 1.71e+08 | 3.4 | 1.44e+09 | 6.5 | arm2f_a0.75_L2 | 3.67e+08 | 5.2 | arm2f14_a0.90_L2 | 4.12e+07 | 0.4 |
| 42 | 8.74e+08 | 10.4 | 3.31e+08 | 6.6 | 1.09e+10 | 63.5 | arm2f_a0.75_L2 | 6.61e+08 | 9.3 | arm2f14_a0.95_L2 | 7.16e+07 | 0.7 |
| 44 | 1.84e+09 | 21.8 | 6.95e+08 | 14.1 | 2.84e+10 | 200.1 | arm2f_a0.80_L2 | 1.11e+09 | 27.0 | arm2f14_a0.85_L2 | 1.23e+08 | 1.3 |
| 46 | 3.53e+09 | 42.6 | 1.34e+09 | 25.9 | 7.21e+10 | 526.4 | arm2f_a0.75_L2 | 2.97e+09 | 30.5 | arm2f14_a0.85_L2 | 1.96e+08 | 2.3 |
| 48 | 7.03e+09 | 90.9 | 2.66e+09 | 52.0 | 1.65e+11 | 1254.6 | arm2f_a0.75_L2 | 5.75e+09 | 55.1 | arm2f14_a0.85_L2 | 3.57e+08 | 4.3 |
| 50 | 1.39e+10 | 168.6 | 5.26e+09 | 105.9 | – | – | arm2f_a0.75_L2 | 1.08e+10 | 103.5 | arm2f14_a0.80_L2 | 7.29e+08 | 8.5 |
| 52 | 2.79e+10 | 381.8 | 1.05e+10 | 234.2 | – | – | arm2f_a0.75_L2 | 2.1e+10 | 195.8 | arm2f14_a0.80_L2 | 1.27e+09 | 18.4 |

Headline α of each family is the argmin of pilot wall on one pilot seed (`502902440`), disjoint from the measured seeds: order-14 α 0.90, 0.95, 0.85, 0.85, 0.85,
0.80, 0.80 and ± α 0.75, 0.75, 0.80, 0.75, 0.75, 0.75, 0.75 at nb 40..52. At nb 42 the order-14 headline is the one edge-extension point (α 0.95) the PREREG's edge rule
adds; at nb 40 the extension point ran and lost to α 0.90. The fixed α 0.75 arms of both families ran at every size and seed with no selection.

### T2: every arm against both rho models (F6): total / model · wall / model

**negation-map model (`rhop`)**: total / model total · wall / model wall

| arm | nb 40 | nb 42 | nb 44 | nb 46 | nb 48 | nb 50 | nb 52 |
|:--|---:|---:|---:|---:|---:|---:|---:|
| arm2f14_a0.75_L2 | 0.152 · 0.128 | 0.134 · 0.113 | 0.104 · 0.097 | 0.090 · 0.088 | 0.082 · 0.070 | 0.072 · 0.068 | 0.062 · 0.056 |
| arm2f14_a0.80_L2 | – | – | – | – | – | 0.052 · 0.051 | 0.045 · 0.048 |
| arm2f14_a0.85_L2 | – | – | 0.067 · 0.058 | 0.055 · 0.054 | 0.051 · 0.047 | – | – |
| arm2f14_a0.90_L2 | 0.091 · 0.071 | – | – | – | – | – | – |
| arm2f14_a0.95_L2 | – | 0.082 · 0.067 | – | – | – | – | – |
| arm2f_a0.75_L2 | 0.811 · 0.881 | 0.756 · 0.895 | 0.660 · 0.968 | 0.842 · 0.715 | 0.818 · 0.607 | 0.778 · 0.614 | 0.752 · 0.513 |
| arm2f_a0.80_L2 | – | – | 0.604 · 1.238 | – | – | – | – |
| walk | 3.188 · 1.105 | 12.424 · 6.111 | 15.432 · 9.184 | 20.404 · 12.359 | 23.526 · 13.808 | – | – |

**automorphism-matched model (`rhopa`)**: total / model total · wall / model wall

| arm | nb 40 | nb 42 | nb 44 | nb 46 | nb 48 | nb 50 | nb 52 |
|:--|---:|---:|---:|---:|---:|---:|---:|
| arm2f14_a0.75_L2 | 0.402 · 0.223 | 0.355 · 0.177 | 0.276 · 0.150 | 0.238 · 0.144 | 0.217 · 0.122 | 0.189 · 0.109 | 0.165 · 0.092 |
| arm2f14_a0.80_L2 | – | – | – | – | – | 0.139 · 0.081 | 0.120 · 0.079 |
| arm2f14_a0.85_L2 | – | – | 0.178 · 0.090 | 0.147 · 0.088 | 0.134 · 0.082 | – | – |
| arm2f14_a0.90_L2 | 0.241 · 0.123 | – | – | – | – | – | – |
| arm2f14_a0.95_L2 | – | 0.217 · 0.105 | – | – | – | – | – |
| arm2f_a0.75_L2 | 2.147 · 1.534 | 1.999 · 1.409 | 1.747 · 1.501 | 2.227 · 1.178 | 2.163 · 1.060 | 2.059 · 0.977 | 1.989 · 0.836 |
| arm2f_a0.80_L2 | – | – | 1.599 · 1.920 | – | – | – | – |
| walk | 8.436 · 1.923 | 32.870 · 9.620 | 40.829 · 14.239 | 53.983 · 20.352 | 62.245 · 24.126 | – | – |

### T3: decision rules per size (F1-F4)

| nb | F1 fold-14 vs fold-2 (total ×, wall ×, seeds both lower, holds) | F2 fold-14 vs walk | F3 vs `rhop` (total × · wall ×) | F4 vs `rhopa` (total × · wall ×) |
|---:|:--|:--|:--|:--|
| 40 | 0.112, 0.080, 3/3, **yes** | 0.029, 0.062, 3/3, **yes** | 0.091 · 0.071: **both lower**, robust: True (S8: 0.20, S32: 0.33) | 0.241 · 0.123: **both lower**, robust: True (S8: 0.53, S32: 0.86) |
| 42 | 0.108, 0.074, 3/3, **yes** | 0.006, 0.011, 3/3, **yes** | 0.082 · 0.067: **both lower**, robust: True (S8: 0.19, S32: 0.32) | 0.217 · 0.105: **both lower**, robust: True (S8: 0.50, S32: 0.85) |
| 44 | 0.107, 0.047, 3/3, **yes** | 0.004, 0.006, 3/3, **yes** | 0.067 · 0.058: **both lower**, robust: True (S8: 0.14, S32: 0.23) | 0.178 · 0.090: **both lower**, robust: True (S8: 0.37, S32: 0.60) |
| 46 | 0.067, 0.075, 3/3, **yes** | 0.003, 0.004, 3/3, **yes** | 0.055 · 0.054: **both lower**, robust: True (S8: 0.11, S32: 0.17) | 0.147 · 0.088: **both lower**, robust: True (S8: 0.29, S32: 0.46) |
| 48 | 0.064, 0.076, 3/3, **yes** | 0.002, 0.003, 3/3, **yes** | 0.051 · 0.047: **both lower**, robust: True (S8: 0.10, S32: 0.16) | 0.134 · 0.082: **both lower**, robust: True (S8: 0.27, S32: 0.43) |
| 50 | 0.067, 0.084, 3/3, **yes** | not computed | 0.052 · 0.051: **both lower**, robust: True (S8: 0.09, S32: 0.14) | 0.139 · 0.081: **both lower**, robust: True (S8: 0.24, S32: 0.36) |
| 52 | 0.060, 0.095, 3/3, **yes** | not computed | 0.045 · 0.048: **both lower**, robust: True (S8: 0.07, S32: 0.10) | 0.120 · 0.079: **both lower**, robust: True (S8: 0.19, S32: 0.28) |

### T3b: fixed-α order-14 arm vs `rhopa`, confirmatory C, measured walks (secondary)

| nb | F4 with the fixed α 0.75 arm (`arm2f14_a0.75_L2`) vs `rhopa` | C `arm2f_a0.75_L2` vs `rhop` (nb ≤ 48 registered) | F3m headline vs measured `rho` (total × · wall ×) | F4m headline vs measured `rhoa` |
|---:|:--|:--|:--|:--|
| 40 | 0.402 · 0.223: **both lower**, robust: False (S8: 0.69, S32: 1.03) | 0.811 · 0.881: **both lower**, robust: True (S8: 0.90, S32: 0.99) | 0.044 · 0.032: both lower | 0.231 · 0.126: both lower |
| 42 | 0.355 · 0.177: **both lower**, robust: True (S8: 0.64, S32: 0.98) | 0.756 · 0.895: **both lower**, robust: True (S8: 0.83, S32: 0.92) | 0.019 · 0.014: both lower | 0.319 · 0.167: both lower |
| 44 | 0.276 · 0.150: **both lower**, robust: True (S8: 0.47, S32: 0.70) | 0.660 · 0.968: **both lower**, robust: True (S8: 0.70, S32: 0.74) | 0.033 · 0.023: both lower | 0.191 · 0.106: both lower |
| 46 | 0.238 · 0.144: **both lower**, robust: True (S8: 0.38, S32: 0.55) | 0.842 · 0.715: **both lower**, robust: True (S8: 0.80, S32: 0.74) | 0.010 · 0.009: both lower | 0.102 · 0.067: both lower |
| 48 | 0.217 · 0.122: **both lower**, robust: True (S8: 0.35, S32: 0.51) | 0.818 · 0.607: **both lower**, robust: True (S8: 0.76, S32: 0.70) | not computed: rho not measured | 0.078 · 0.051: both lower |
| 50 | 0.189 · 0.109: **both lower**, robust: True (S8: 0.29, S32: 0.41) | 0.778 · 0.614: **both lower**, robust: True (S8: 0.71, S32: 0.62) | not computed: rho absent | 0.069 · 0.044: both lower |
| 52 | 0.165 · 0.092: **both lower**, robust: True (S8: 0.24, S32: 0.32) | 0.752 · 0.513: **both lower**, robust: True (S8: 0.67, S32: 0.56) | not computed: rho absent | 0.065 · 0.052: both lower |

### T4 (per seed) and T9 (per seed against the measured walks) are in [`tables.md`](tables.md)

### T5: scaling (F5)

| series | slope (95% seed-bootstrap) | sizes | points |
|:--|:--|:--|---:|
| headline_arm2f14.total | 1.25 (1.24–1.26); grows more slowly than rhop (PREREG test): True; grows more slowly than rhopa (PREREG test): True | 40–52 | 21 |
| headline_arm2f.total | 1.50 (1.48–1.52); grows more slowly than rhop (PREREG test): False; grows more slowly than rhopa (PREREG test): False | 40–52 | 21 |
| walk.total | 2.47 (2.44–2.50) | 40–48 | 15 |
| arm2f14_a0.75_L2.total | 1.18 (1.16–1.19); grows more slowly than rhop (PREREG test): True; grows more slowly than rhopa (PREREG test): True | 40–52 | 21 |
| arm2f_a0.75_L2.total | 1.50 (1.50–1.51); grows more slowly than rhop (PREREG test): False; grows more slowly than rhopa (PREREG test): False | 40–52 | 21 |
| headline_arm2f14.wall | 1.39 (1.37–1.41); grows more slowly than rhop (PREREG test): True; grows more slowly than rhopa (PREREG test): True | 40–52 | 21 |
| headline_arm2f.wall | 1.30 (1.27–1.33); grows more slowly than rhop (PREREG test): True; grows more slowly than rhopa (PREREG test): True | 40–52 | 21 |
| walk.wall | 2.74 (2.72–2.76) | 40–48 | 15 |
| arm2f14_a0.75_L2.wall | 1.22 (1.21–1.24); grows more slowly than rhop (PREREG test): True; grows more slowly than rhopa (PREREG test): True | 40–52 | 21 |
| arm2f_a0.75_L2.wall | 1.30 (1.29–1.32); grows more slowly than rhop (PREREG test): True; grows more slowly than rhopa (PREREG test): True | 40–52 | 21 |
| rhop.total | 1.50 (1.50–1.50) | 40–52 | 21 |
| rhop.wall | 1.54 (1.44–1.64) | 40–52 | 21 |
| rhopa.total | 1.50 (1.50–1.50) | 40–52 | 21 |
| rhopa.wall | 1.51 (1.41–1.60) | 40–52 | 21 |

### T6: predictions

| prediction | holds | values |
|:--|:--|:--|
| P1: columns ± fold / order-14 fold in [6, 8] | **True** | `{"ratios": [{"nb": 40, "fold2_over_fold14_columns": 7.0}, {"nb": 42, "fold2_over_fold14_columns": 6.993197278911564}, {"nb": 44, "fold2_over_fold14_columns": 7.0}, {"nb": 46, "fold2_over_fold14_columns": 6.989864864864865}, {"nb": 48, "fold2_over_fold14_columns": 6.990407673860911}, {"nb": 50, "fold` |
| P2: fold-14 / fold-2 total at α 0.75 in [0.08, 0.30] | **True** | `{"ratios": [{"nb": 40, "fold14_over_fold2_total_a0.75": 0.1873431930295348}, {"nb": 42, "fold14_over_fold2_total_a0.75": 0.1775253898027411}, {"nb": 44, "fold14_over_fold2_total_a0.75": 0.1581197723844983}, {"nb": 46, "fold14_over_fold2_total_a0.75": 0.10694803372641203}, {"nb": 48, "fold14_over_fol` |
| P3: headline total / `rhopa` ≤ 0.5 at nb 48 and 52 | **True** | `{"headline_total_over_rhopa": {"48": 0.134377178398787, "52": 0.12009991542958555}}` |
| P4: LA ≤ 15% of the headline total | **True** | `{"la_share": [{"nb": 40, "la_share": 0.018472999608110854}, {"nb": 42, "la_share": 0.03972886509092944}, {"nb": 44, "la_share": 0.034052501833321265}, {"nb": 46, "la_share": 0.05181390620273022}, {"nb": 48, "la_share": 0.09489773499633447}, {"nb": 50, "la_share": 0.06761393876727244}, {"nb": 52, "la` |
| P5: slope below `rhopa`'s | **True** | `{"slope_fold14_headline_total": 1.2518448581110908, "slope_rhopa_total": 1.4983493520636229}` |

### T7: where the order-14 headline spends its time

| nb | FB s | relations s | LA s | LA share of total | columns | relations | `icinv` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | 0.01 | 0.37 | 0.03 | 0.018 | 1208 | 2137 | 1.02e+07 |
| 42 | 0.01 | 0.54 | 0.13 | 0.040 | 1862 | 4131 | 1.96e+07 |
| 44 | 0.03 | 1.09 | 0.16 | 0.034 | 2898 | 4158 | 2.85e+07 |
| 46 | 0.05 | 1.74 | 0.44 | 0.052 | 4494 | 6314 | 4.18e+07 |
| 48 | 0.07 | 2.90 | 1.28 | 0.095 | 7100 | 9772 | 7.83e+07 |
| 50 | 0.12 | 6.87 | 1.60 | 0.068 | 10641 | 12801 | 1.27e+08 |
| 52 | 0.20 | 12.62 | 6.03 | 0.118 | 16883 | 19997 | 1.88e+08 |

At nb 52 the order-14 headline has 0.15× the columns, 0.16× the relations, 0.11× the collection products and 0.01× the linear-algebra products of the ± headline. **Relation
collection is now the binding stage**: about two thirds of the wall at nb 52 (12.6 of 18.4 s), against 6.0 s for linear algebra and 0.2 s for the factor base.

### T8: controls and gates

- replay (pass 2 of seed 1): 45 runs, deterministic fields equal in all: **True**
- A/A wall ratio pass 2 / pass 1: median 1.012 (min 0.92, max 1.13)
- paired-instance and single-thread gates: all OK
- cells not ok: {'48/rho': 'not measured'}
- summary mode: **rule**; seeds by nb: {'40': [3698599408, 386856133, 1747962035], '42': [3698599408, 386856133, 1747962035], '44': [3698599408, 386856133, 1747962035], '46': [3698599408, 386856133, 1747962035], '48': [3698599408, 386856133, 1747962035], '50': [3698599408, 386856133, 1747962035], '52': [3698599408, 386856133, 1747962035]}; (nb, seed) with no instance: none

### Supplement S1-S3 (post hoc, descriptive; not decision rules): how far the comparison leans on the factor-base charge and on inversions

[`supplement.md`](supplement.md) has every row. **The registered total already contains the factor-base counters.** On all 106 runs that carry the three counters,
`field_ops.index_calculus.{mul,inv}` = `factor_base.{mul,inv}` + `relations.{mul,inv}` exactly, so `total` = `linear_algebra.stats.mulmods` + `index_calculus.mul` includes the
factor-base products and the registered S_w includes the factor-base inversions (PREREG disclosure (d): the plan's place count is charged to every arm). An earlier draft of this supplement and
README added them a second time; an independent fact-check found it and it is corrected here. For the headline order-14 arm against `rhopa`:

| nb | total / model (registered) | (total − FB products) / model | inversions (index_calculus, incl. FB) / model | ratio at inversion weight 8 | at 32 | break-even weight I\* | wall / model (registered) | wall / model (pooled) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | 0.241 | 0.168 | 1.27 | 0.52 | 0.86 | 60 | 0.123 | 0.121 |
| 42 | 0.217 | 0.142 | 1.26 | 0.50 | 0.85 | 63 | 0.105 | 0.105 |
| 44 | 0.178 | 0.128 | 0.87 | 0.37 | 0.60 | none (below at every weight) | 0.090 | 0.091 |
| 46 | 0.147 | 0.109 | 0.67 | 0.29 | 0.46 | none (below at every weight) | 0.088 | 0.086 |
| 48 | 0.134 | 0.099 | 0.63 | 0.27 | 0.43 | none (below at every weight) | 0.082 | 0.081 |
| 50 | 0.139 | 0.111 | 0.51 | 0.24 | 0.36 | none (below at every weight) | 0.081 | 0.081 |
| 52 | 0.120 | 0.101 | 0.38 | 0.19 | 0.28 | none (below at every weight) | 0.079 | 0.087 |

Reading it, without a verdict of its own:

- **The registered verdict does not depend on this table.** The ratios at weight 8 and 32 are the registered S₈ and S₃₂ without their 200 × relations term (nb 40: 0.52 and 0.86 here, 0.53 and 0.86 registered).
- **On inversions alone the comparison with `rhopa` flips at the two smallest sizes.** The order-14 arm's inversions are above the model's at nb 40 and 42 (1.27 and 1.26), so there its total beats the model's only
  while an inversion costs less than about 60 field products (I\* 60 and 63); at nb 44-52 it is below at every weight. Against `rhop` it is below at every weight at every size.
- **The factor-base counters are a fixed charge per size, nearly the same for every arm** (within 1.6% across the arms of a (size, seed); 1.2e7 products at nb 40 for both folds) and most likely the plan's place count, not executed work: at nb 40 the headline run reports
  9.0e6 factor-base inversions (of 1.0e7 index-calculus inversions) and 1.2e7 products while the stage takes about 0.01 s, roughly 0.5 ns per counted operation, and the factor base is 1-2% of the measured wall at every size.
  They are 16-34% of the order-14 headline total (1-4% of the ± headline's). Executed or charged, they are inside the registered total; without the products the ratio to `rhopa` is 0.10-0.17 instead of 0.12-0.24.
- **The measured wall includes real inversion cost on both sides** (the model's per-operation time is timed on actual additions, 11 inversions each) and is the end-to-end figure: 0.08-0.12 of the model's wall with each run's own
  timing, and 0.08-0.12 with two pooled per-operation times (2.78e-6 s per group operation, 2.7e-7 s per Frobenius application; `rhopa` keeps its 7 applications per step).

## Disclosures (read before citing a number)

1. **Predictions are not blind**, because of the seed-1 exploratory runs disclosed in the PREREG. They were run on a non-study seed and are in no cell.
2. **The headline α is selected** on one pilot seed by wall, per family and size. It is a pilot-selected configuration, not a tuned-on-test one, but one seed is a noisy
   selector: the ± headline at nb 44 (α 0.80) is slower in wall than the fixed α 0.75 arm (27.0 s against 21.1 s). The fixed-α arms are the selection-free comparison.
   F4 with the fixed order-14 α 0.75 arm is both lower at every size and robust at nb 42-52, but **not robust at nb 40** (S₃₂ 1.03); see T3b.
3. **One measured cell is not measured.** The negation-map walk `rho` at nb 48, seed 3698599408, hit the 1800 s timeout (exit 124). Per the PREREG a run over its timeout is
   "not measured", never a result, so the nb 48 `rho` cell has no median and F3m at nb 48 is not computed. The other two seeds finished (1367 s and 405 s, a spread that shows
   how heavy-tailed a walk is). The model arms `rhop` and `rhopa` are unaffected and carry every verdict. The walk was not run above nb 48 and `rho` not above nb 48 by registration.
4. **Accounting (PREREG (a)-(d)).** (a) Inversions are not converted to products in the registered total; the sensitivity S₈, S₃₂ and the supplement show how the comparison moves.
   (b) The order-14 relation collection does integer work mod N that no counter sees (about one inverse and `#coefficients + 2` products per relation), and the walk-step bookkeeping of every arm is likewise uncounted. The first favours the fold,
   and is small: even 100 uncounted products per relation would add about 0.16% to the nb 52 total (20 000 relations against 1.3e9 counted products). (c) The `rhopa` model total
   omits the 7 ρ applications per step, which favours the model, so the order-14 advantage is conservative on that count. (d) The `factor_base` counters include the plan's
   place count and the registered total includes them (`index_calculus` = `factor_base` + `relations`): a charge that is nearly the same for every arm of a size (within 1.6%) and probably not executed work (see the supplement), so it over-charges the fold; it is 16-34% of the order-14 headline total.
5. **The rho comparators are models, and the wall of a model is noisy.** The registered wall uses each run's own 64-addition timing (per-operation time 2.65e-6 to 5.25e-6 s, `rhop` and `rhopa` runs together). The pooled
   column replaces it by two medians (group operation and Frobenius application) and the ratio stays at 0.08-0.12. The measured walks are heavy-tailed and, with 3 seeds, a partial check only (T9). The timings of the 14 replayed model runs repeat within 0.72-1.60 of pass 1 (median 1.00).
6. **Single host, shared container, 4 cores, isolation unstated, single thread.** `host.log` records one CPU model and core count for every cell. The pass-2 replay
   reproduced every deterministic field in all 45 runs, and its wall ratio to pass 1 (the A/A control, over the 31 replay runs that measure a wall) has median 1.012 (min 0.92, max 1.13). Pass 2 is a replay, not an independent replicate.
7. **Build.** One executable for every run: `suite/target/release/ca-ic`, sha256 `f03976c2b0b1df72d6ac5b515e52b2e885332487641934c9845f41b32a38f6c5`, built at commit
   `c71c56c0` with a cargo-updated `suite/Cargo.lock` (`sha2` 0.11.1 → 0.11.3). The PREREG says that lock change was "not committed"; it was committed afterwards (with
   `tools/binary-genus2-cover/Cargo.lock`) and the PREREG text describes the state at freeze time.
8. **Two stages, one record.** Stage A (168 runs: 129 in pass 1 and 39 replays) and stage B (36 runs: 30 in pass 1, `walk` and `rho` at nb 40-48, and 6 replays at nb 40-44; the study's 45 replays are 39 + 6) ran under one `bench.record/v1`
   (`benchmarks/records/20261207T1155Z-hec-decomp-fold14-ab.json`). The subject line of the stage B bench-record commit (`cdc610eb`) says "204 runs"; that is the study total, stage B alone is 36.
9. **Verification gates.** Every cell passes the PREREG gate: `index_calculus.verified`, `fold_order == 14` with a `fold14` block, `rho.prediction.class_size == 14`, equal `group.n`
   and `instance.planted_k` across the arms of a (size, seed), `relations.walk_threads == 1`. No (size, seed) had no instance, so no replacement seed was used.
10. **Raw data.** The S3 store is unavailable to this session (invalid credentials), so the raw runs are committed as [`ab14-runs.tar.gz`](ab14-runs.tar.gz) (152 KB, sha256
    `66481fb9b93f2b9e7b3ca137a447ff51dd2deb2fb3cc54e6b945f56b21d929c4`; `measured/` with `runs.tsv` and `host.log`, `pilot/`). `decomp_fold14_summary.py measured` re-derives `summary.json` from the
    extracted archive identically (checked). The `store`, `artifacts` and `records` CI checks need S3 and cannot pass from here.
11. **Prior art and novelty not checked.** The research-kb MCP server was unreachable from this session; the two papers named above are known only as search snippets.
12. **Independent fact-check.** A separate agent recomputed T1, T2 and the headline ratios from the raw run JSONs and checked T3, T3b, T5, T7, the run counts, the gates, the seed manifest and the pilot headline selection against them:
    no numerical difference in the tables. It found, and this version corrects, (i) the supplement and the README counting the factor-base counters twice (above), (ii) the F5 wall-test margin against `rhopa`, (iii) the missing per-seed
    reversal against the measured 14-class walk at nb 52 (T9), (iv) ranges quoted for pilot-selected arms without the fixed-α pair, (v) the pooled-wall column dropping `rhopa`'s 7 Frobenius applications, and smaller wording and labelling items.
    The `research-kb` prior-art status, the literature recollection and whether the factor-base counters are executed work could not be checked.

## Next lever (not part of this study's evidence)

The binding stage is now relation collection (two thirds of the wall at nb 52) and its inversions, not linear algebra. Candidates, each needing its own pre-registration: batching the
per-relation inversions, a cheaper decomposition oracle for the orbit base, and, for curves without this automorphism group, the deck's plane-quartic Diem line relations and
cover-and-decomposition over F_(q⁶). None of them is claimed here.

## Reproduce

```
# in suite/:  cargo build --release --bin ca-ic   (the executable's sha256 is in Disclosure 7; the bench record carries the archive's)
# pilot (one seed):  REPLAY_SEEDS= SEEDS=502902440 CELL_TIMEOUT=900 bash decomp_fold14_ab.sh <out>/pilot
# summary + plans:   python3 -I decomp_fold14_summary.py pilot <out>/pilot --plan-a plan_stage_a.tsv --plan-b plan_stage_b.tsv --ext-plan pilot_edge_extension.tsv
# stage A:           PLAN=plan_stage_a.tsv bash decomp_fold14_ab.sh <out>/measured
# stage B (after A): PLAN=plan_stage_b.tsv bash decomp_fold14_ab.sh <out>/measured
# summary:           python3 -I decomp_fold14_summary.py measured <out>/measured --pilot <out>/pilot --json summary.json   (add --as-frozen for the literal gate)
# supplement, tables, chart, report:
#   python3 -I supplement14.py <out>/measured summary.json supplement.json supplement.md
#   python3 -I make_tables14.py summary.json tables.md ; python3 -I make_chart14.py summary.json fold14-chart.svg
#   python3 -I make_report14.py summary.json supplement.json report.pdf
```

## Files

[`PREREG.md`](PREREG.md) (frozen), [`decomp_fold14_ab.sh`](decomp_fold14_ab.sh) (runner), [`decomp_fold14_summary.py`](decomp_fold14_summary.py) (rules), `plan_stage_a.tsv`, `plan_stage_b.tsv`,
`pilot_edge_extension.tsv`, [`summary.json`](summary.json), `summary_as_frozen.json`, [`tables.md`](tables.md), `tables_as_frozen.md`, [`supplement.md`](supplement.md), `supplement.json`,
[`fold14-chart.svg`](fold14-chart.svg), [`report.pdf`](report.pdf) (two pages), [`ab14-runs.tar.gz`](ab14-runs.tar.gz) (raw), and the builders `supplement14.py`, `make_tables14.py`,
`make_chart14.py`, `make_report14.py` (presentation only).

![order-14 fold against the walk, the ± fold and rho](fold14-chart.svg)
