# Report: SPLIT-GRAPH-SECANT-E2E-20261222

## Executive Summary & Atlas Lead Closure (`LEAD-ICP-split-graph-secant-presentation`)

Closed open prime-field index-calculus atlas lead `LEAD-ICP-split-graph-secant-presentation` by executing the complete operational pipeline — split-graph ordinate factor-base construction (charging every rejected Newton/Cantor-Zassenhaus proposal), native Gebauer-Moller iterative F4 Macaulay elimination, exact zero-dimensional FGLM (`grevlex -> lex`) + Cantor-Zassenhaus triangular root extraction, mod-`r` `ModEchelon` independent rank, complete `ops30` field-operation accounting, and cold blind ECDLP wall-clock timing — across `p in {101, 257, 641, 1601, 4093}` and `d in {3, 4, 5, 8}` (`|V| = 2d in {6, 8, 10, 16}`) on Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) `[pcc:unverified]`. All `1200/1200` (`100%`) blind solves verified `[x]G == Q` with `0` extraction caps in `265.183 s` (peak RSS `63508 KiB`, `measurements.json` SHA-256 `6b9f9ac4428be765...`) `[pcc:unverified]`.

**Frozen numeric falsifier:** *`split_graph_secant_elim` achieves empirical cold scaling slope `< 0.50` (`log ops30 / log p` across `p in {{101, 257, 641, 1601, 4093}}`) AND beats both `engineered_mitm` and `cyclefree_pollard_rho` in cold `ops30` and wall-clock `ns/solve` at `p = 4093` with `100%` `[x]G == Q`* `[pcc:unverified]`.

- **Verdict: NOT TRIGGERED (`OBSTRUCTION-CONFIRMED-LEAD-CLOSED`).** Across `p in {101, 257, 641, 1601, 4093}`, `split_graph_secant_elim` exhibited empirical OLS scaling slopes `1.659` (`d = 3`, high-`p` `1601->4093` local slope `0.970`), `1.530` (`d = 4`, high-`p` `1.089`), `1.212` (`d = 5`, high-`p` `1.538`), `0.940` (`d = 8`, high-`p` `0.974`), and best-`d`-per-`p` envelope slope `1.622` — all strictly above `0.50` `[pcc:unverified]`. At `p = 4093` (`d = 4`, optimal degree for all algebraic arms), `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) ran in median `0.084 ms` (`50,790 ops30`) and `engineered_mitm` ran in `0.168 ms` (`79,185 ops30`), whereas `split_graph_secant_elim` required `259.050 ms` (`45,219,700 ops30`, `890.3x` higher `ops30` than Pollard rho and `571.1x` higher `ops30` than `engineered_mitm`) `[pcc:unverified]`.
- **Resolution of `LEAD-ICP-split-graph-secant-presentation` (`split_graph_secant_elim` vs `dense_semaev_elim`):** (1) Zero-dimensional FGLM + Cantor-Zassenhaus triangular back-solve eliminated `100%` of coordinate-cube extraction caps (`0` censored probes vs `26` historical `F_127/d=5` caps) and achieved full independent rank `2d + 1` on every target `[pcc:unverified]`. (2) `split_graph_secant_elim` confirmed exact `2x` F4 handled degree reduction (`4, 5, 6, 9` = `d + 1` vs `8, 10, 12, 18` = `2d + 2`) and narrower single-branch Macaulay width (`25, 35, 45, 75` cols vs `33, 45, 57, 93` cols) `[pcc:unverified]`. (3) Nevertheless, evaluating all `4` mandatory ordinate-sign branches `(eps_1, eps_2) in {+1, -1}^2` caused `split_graph_secant_elim` to consume `1.75x-2.14x` **more** complete `ops30` and `1.89x-2.30x` **slower** wall-clock `ns/solve` than 1-branch `dense_semaev_elim` (`45,219,700` vs `25,841,678 ops30` and `259.050` vs `113.728 ms` at `p = 4093, d = 4`) `[pcc:unverified]`. (4) Retaining `+2` explicit ordinate variables in `split_graph_secant_explicit5` expanded peak F4 Macaulay width to `39, 47, 73, 125` cols and raised `p = 4093, d = 4` cost to `75,682,440 ops30` (`625.719 ms`) `[pcc:unverified]`.

## Panel 1A: Best-`d`-per-`p` Cold Blind ECDLP Envelope (`Stream A + A'` Medians, `n = 12`/cell)

| Arm | `p=101` `ops30` (`d`) | `p=257` `ops30` (`d`) | `p=641` `ops30` (`d`) | `p=1601` `ops30` (`d`) | `p=4093` `ops30` (`d`) | `p=4093` `ms` | OLS Slope | `1601->4093` Slope |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `split_graph_secant_elim` | 144,480 (`3`) | 497,232 (`3`) | 5,264,937 (`4`) | 16,274,321 (`4`) | 45,219,700 (`4`) | 259.050 | 1.622 | 1.089 `[pcc:unverified]` |
| `split_graph_secant_explicit5` | 373,610 (`4`) | 943,318 (`4`) | 8,863,850 (`4`) | 27,425,650 (`4`) | 75,682,440 (`4`) | 625.719 | 1.515 | 1.081 `[pcc:unverified]` |
| `dense_semaev_elim` | 84,496 (`3`) | 282,644 (`3`) | 3,021,564 (`4`) | 9,304,078 (`4`) | 25,841,678 (`4`) | 113.728 | 1.617 | 1.088 `[pcc:unverified]` |
| `engineered_mitm` | 10,590 (`3`) | 13,975 (`3`) | 24,583 (`4`) | 38,492 (`4`) | 79,185 (`4`) | 0.168 | 0.546 | 0.768 `[pcc:unverified]` |
| `cyclefree_pollard_rho` | 24,686 (`8`) | 31,644 (`8`) | 36,766 (`8`) | 43,884 (`4`) | 50,318 (`8`) | 0.084 | 0.190 | 0.146 `[pcc:unverified]` |

## Panel 1B: Matched Same-Base Degree Sweep at `p = 4093` (`r = 4049`, `n = 12` Blind Targets/Cell)

| `d` (`|V|`) | Arm | F4 Deg | F4 Cols/Rows | Med Probes | Rank | FB `ops30` | Elim `ops30` | Med Total `ops30` | Med Wall `ms` | Fixed-`d` Slope (`1601->4093`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` (`6`) | `split_graph_secant_elim` | 4 | 25/30 | 3204 | 7 | 580 | 48,901,154 | 48,902,768 | 284.863 | 1.659 (`0.970`) `[pcc:unverified]` |
| `3` (`6`) | `split_graph_secant_explicit5` | 3 | 39/55 | 3204 | 7 | 580 | 133,551,238 | 133,552,850 | 810.733 | 1.670 (`0.969`) `[pcc:unverified]` |
| `3` (`6`) | `dense_semaev_elim` | 8 | 33/23 | 3204 | 7 | 580 | 27,115,042 | 27,116,370 | 123.620 | 1.645 (`0.964`) `[pcc:unverified]` |
| `3` (`6`) | `engineered_mitm` | — | — | 3204 | 7 | 1,123 | 139,222 | 141,102 | 0.277 | 0.727 (`0.825`) `[pcc:unverified]` |
| `3` (`6`) | `cyclefree_pollard_rho` | — | — | 136 | 1 | 0 | 50,590 | 50,590 | 0.086 | 0.187 (`0.140`) `[pcc:unverified]` |
| `4` (`8`) | `split_graph_secant_elim` | 5 | 35/35 | 1456 | 9 | 3,000 | 45,214,070 | 45,219,700 | 259.050 | 1.530 (`1.089`) `[pcc:unverified]` |
| `4` (`8`) | `split_graph_secant_explicit5` | 4 | 47/47 | 1456 | 9 | 3,000 | 75,676,810 | 75,682,440 | 625.719 | 1.515 (`1.081`) `[pcc:unverified]` |
| `4` (`8`) | `dense_semaev_elim` | 10 | 45/27 | 1456 | 9 | 3,000 | 25,836,220 | 25,841,678 | 113.728 | 1.513 (`1.088`) `[pcc:unverified]` |
| `4` (`8`) | `engineered_mitm` | — | — | 1456 | 9 | 3,938 | 72,724 | 79,185 | 0.168 | 0.517 (`0.768`) `[pcc:unverified]` |
| `4` (`8`) | `cyclefree_pollard_rho` | — | — | 160 | 1 | 0 | 50,790 | 50,790 | 0.084 | 0.189 (`0.156`) `[pcc:unverified]` |
| `5` (`10`) | `split_graph_secant_elim` | 6 | 45/41 | 1284 | 11 | 16,056 | 76,824,275 | 76,837,774 | 334.679 | 1.212 (`1.538`) `[pcc:unverified]` |
| `5` (`10`) | `split_graph_secant_explicit5` | 5 | 73/81 | 1284 | 11 | 16,056 | 201,599,355 | 201,612,854 | 1543.490 | 1.218 (`1.537`) `[pcc:unverified]` |
| `5` (`10`) | `dense_semaev_elim` | 12 | 57/31 | 1284 | 11 | 16,056 | 41,052,078 | 41,065,400 | 177.129 | 1.197 (`1.537`) `[pcc:unverified]` |
| `5` (`10`) | `engineered_mitm` | — | — | 1284 | 11 | 17,503 | 66,440 | 84,304 | 0.181 | 0.255 (`0.777`) `[pcc:unverified]` |
| `5` (`10`) | `cyclefree_pollard_rho` | — | — | 176 | 1 | 0 | 51,475 | 51,475 | 0.087 | 0.189 (`0.158`) `[pcc:unverified]` |
| `8` (`16`) | `split_graph_secant_elim` | 9 | 75/59 | 780 | 17 | 13,304,674 | 205,099,964 | 218,262,414 | 1212.874 | 0.940 (`0.974`) `[pcc:unverified]` |
| `8` (`16`) | `split_graph_secant_explicit5` | 8 | 125/121 | 780 | 17 | 13,304,674 | 557,523,623 | 570,686,073 | 3333.939 | 1.138 (`1.073`) `[pcc:unverified]` |
| `8` (`16`) | `dense_semaev_elim` | 18 | 93/43 | 780 | 17 | 13,304,674 | 88,791,578 | 101,953,922 | 544.230 | 0.762 (`0.714`) `[pcc:unverified]` |
| `8` (`16`) | `engineered_mitm` | — | — | 780 | 17 | 13,308,317 | 46,912 | 13,351,360 | 24.053 | 0.209 (`0.230`) `[pcc:unverified]` |
| `8` (`16`) | `cyclefree_pollard_rho` | — | — | 104 | 1 | 0 | 50,318 | 50,318 | 0.084 | 0.190 (`0.145`) `[pcc:unverified]` |

## Panel 2: Multi-Gate Binary Addition Tree Auxiliary-Variable Macaulay Width Census (`p = 257`)

| `d` | Presentation (`arity m`) | `n_vars` (`+aux`) | Hom Deg `D` | Ambient `C(n+D, D)` | F4 Handled Deg | Peak F4 `cols x rows` | Mean `ops30 / probe` | Extracted Roots |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | `dense_semaev_m2_2var` (`m=2`) | 2 (`+0`) | 7 | 36 | 8 | 33 x 23 | 8,457 | 16 `[pcc:unverified]` |
| 3 | `secant_elim_m2_3var` (`m=2`) | 3 (`+1`) | 4 | 35 | 4 | 25 x 30 | 15,180 | 16 `[pcc:unverified]` |
| 3 | `secant_explicit_m2_5var` (`m=2`) | 5 (`+3`) | 4 | 126 | 3 | 39 x 55 | 41,550 | 16 `[pcc:unverified]` |
| 3 | `secant_tree_m3_7var` (`m=3`) | 7 (`+3`) | 4 | 330 | 5 | 307 x 383 | 3,526,505 | 12 `[pcc:unverified]` |
| 4 | `dense_semaev_m2_2var` (`m=2`) | 2 (`+0`) | 9 | 55 | 10 | 45 x 27 | 17,773 | 32 `[pcc:unverified]` |
| 4 | `secant_elim_m2_3var` (`m=2`) | 3 (`+1`) | 5 | 56 | 5 | 35 x 35 | 30,671 | 32 `[pcc:unverified]` |
| 4 | `secant_explicit_m2_5var` (`m=2`) | 5 (`+3`) | 5 | 252 | 4 | 47 x 47 | 55,228 | 32 `[pcc:unverified]` |
| 4 | `secant_tree_m3_7var` (`m=3`) | 7 (`+3`) | 5 | 792 | 6 | 545 x 494 | 14,784,267 | 16 `[pcc:unverified]` |
| 5 | `dense_semaev_m2_2var` (`m=2`) | 2 (`+0`) | 11 | 78 | 12 | 57 x 31 | 31,754 | 33 `[pcc:unverified]` |
| 5 | `secant_elim_m2_3var` (`m=2`) | 3 (`+1`) | 6 | 84 | 6 | 45 x 41 | 58,886 | 33 `[pcc:unverified]` |
| 5 | `secant_explicit_m2_5var` (`m=2`) | 5 (`+3`) | 6 | 462 | 5 | 73 x 81 | 158,983 | 33 `[pcc:unverified]` |
| 5 | `secant_tree_m3_7var` (`m=3`) | 7 (`+3`) | 6 | 1,716 | 7 | 847 x 725 | 37,121,051 | 15 `[pcc:unverified]` |
| 8 | `dense_semaev_m2_2var` (`m=2`) | 2 (`+0`) | 17 | 171 | 18 | 93 x 43 | 113,634 | 70 `[pcc:unverified]` |
| 8 | `secant_elim_m2_3var` (`m=2`) | 3 (`+1`) | 9 | 220 | 9 | 75 x 59 | 260,612 | 70 `[pcc:unverified]` |
| 8 | `secant_explicit_m2_5var` (`m=2`) | 5 (`+3`) | 9 | 2,002 | 8 | 125 x 121 | 731,610 | 70 `[pcc:unverified]` |
| 8 | `secant_tree_m3_7var` (`m=3`) | 7 (`+3`) | 9 | 11,440 | 10 | 2559 x 2268 | 1,259,714,188 | 57 `[pcc:unverified]` |

## Formal Verification (Lean 4) & Otto Audit

- **Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies):** `lean/SplitGraphSecantE2e.lean` compiles cleanly (`lake build` exit `0`, `25` theorems, `0 sorry`, standard foundations `[propext, Classical.choice, Quot.sound]` only) proving (i) exact secant-slope group-law closure and Vieta cubic equivalence (`secant_group_law_on_curve`, `secant_third_intersection_iff_vieta`) plus universal `SECANT_GRAPH.md` eq. (3) soundness and completeness (`secant_target_pinned_cubic_identity`, `secant_system_soundness`, `secant_system_completeness`), (ii) sharp homogeneous first-vanishing degree reduction `d + 1` vs `2d + 1` and F4 S-pair LCM halving `d + 1` vs `2(d + 1)` (`secant_top_vanishes_at_d_add_one`, `secant_top_survives_at_d`, `dense_semaev_top_vanishes_at_two_d_add_one`, `dense_semaev_top_survives_at_two_d`, `homogeneous_and_f4_degree_reduction`), and (iii) `+2` auxiliary variables per secant gate strictly expanding Macaulay binomial `C(n_vars + D, D)` and driving `4`-branch / `+2`-variable secant envelopes strictly above `2`-variable dense Semaev (`macaulay_expands_per_secant_gate`, `macaulay_expands_multi_gate`, `secant_macaulay_overtakes_dense_semaev`, `secant_four_branch_and_plus2_aux_dominate_dense`, `concrete_frozen_panel_macaulay_table`) `[pcc:unverified]`.
- **Otto Audit (`/home/adamburan/work/otto/bin/otto`):** `otto_lab/ledger.jsonl` (`18` entries, `otto audit --reverify` exit `0`, `9/9` replay runs exact, A/A negative controls `0.00%`) records `refuted` on the `p = 4093, d = 4` sub-rho falsifier (`7203d5a08a89`, `-149423.97%`), `supported` on 1-branch `dense_semaev_elim` reducing `mean_total_ops30` by `42.86%` below 4-branch `split_graph_secant_elim` on identical targets (`48ce87ec2b5b`), and `supported` on ordinate-substituted `3`-var `split_graph_secant_elim` reducing `mean_total_ops30` by `40.12%` below `+2`-ordinate-variable `5`-var `split_graph_secant_explicit5` (`016b6d61a7ad`) `[pcc:unverified]`.
- **Prior-art & graph audit:** Checked `crypto:research/prime_factor_base_degree_20261031/{SECANT_GRAPH.md, parallel_20261031/RESULTS.md, pencil_search_20261101/README.md}` and `LEAD-ICP-split-graph-secant-presentation`; canonical leaderboard graphs remain unchanged because no arm improves upon Pollard rho `[pcc:unverified]`. Every empirical number and claim is tagged `[pcc:unverified]`; zero `PCC-*` IDs were minted `[pcc:unverified]`.

![Split-Graph Secant vs Dense Semaev, MITM, and Pollard Rho Scaling](REPORT.svg)
