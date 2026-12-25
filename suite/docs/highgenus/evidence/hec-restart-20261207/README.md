# Fixed-base comb for relation-walk restarts in genus-3 index calculus on y² = c(x⁷ + a): pre-registered fresh-seed A/B (2026-12-07)

Pre-registered in [`PREREG.md`](PREREG.md) (rules E0, H1-H5 and predictions P1-P5 frozen, by commit order, before the pilot and before any measured run (Disclosure 9); one dated
pre-outcome Amendment 1, which adds one string-valued field to the identity gate's removal list). `[pcc:unverified]`: within-engine measurement on one shared cloud
container (Intel Xeon 2.3 GHz, 4 cores, isolation unstated), single thread (`RAYON_NUM_THREADS=1`, linear algebra included), serial, 3 seeds per size, one curve
family. 133 runs, none timed out or set aside: 21 pilot runs (one pilot seed, chooses the window) and 112 measured runs (84 in pass 1, 28 in the seed-1 replay).
Group orders 2^42 to 2^54. Code under test: `--restart-comb W` (`FixedBase` and `RestartComb` in `suite/src/highgenus/ic.rs`; plumbing in `pipeline.rs` and
`suite/src/cli/tools/ic/hec.rs`; PR #2365). Predecessor: the order-14 study [`../hec-decomp-fold14-20261207/`](../hec-decomp-fold14-20261207/README.md) (PR #2362).

## Verdict (wording fixed by the PREREG outcome table)

| rule | outcome | wording |
|---|---|---|
| **E0**, identity gate (per pair comb off / on) | **holds in all 30 pairs** (24 decomposition pairs, 6 walk pairs), none failed, none missing | With the comb on, the walks, trials, relations, matrix, linear algebra block and recovered logarithm are equal to the comb-off run's; only operation counts and times differ. P5 holds. |
| **H1**, order-14 fold, comb on / off (registered headline sizes nb 48 and 52) | **holds and robust at nb 40, 44, 48, 52**, 3 of 3 seeds at each size | **Measured improvement of the relation collection by the comb at nb 40, 44, 48 and 52 (output identical; rho gap below).** On / off total 0.742, 0.679, 0.644, 0.601 and wall 0.654, 0.613, 0.556, 0.552 at nb 40..52. nb 48: total 0.644 (per seed 0.659, 0.644, 0.643), wall 0.556 (0.559, 0.544, 0.595), S₈ 0.778, S₃₂ 0.847. nb 52: total 0.601 (0.584, 0.601, 0.613), wall 0.552 (0.543, 0.530, 0.569), S₈ 0.720, S₃₂ 0.793. |
| **H1**, ± fold, comb on / off | **holds and robust at nb 40, 44, 48, 52**, 3 of 3 seeds | **Measured improvement of the relation collection by the comb at nb 40-52 (output identical).** Total 0.611, 0.618, 0.738, 0.767 and wall 0.686, 0.746, 0.644, 0.661 at nb 40..52. The total saving shrinks with size (H4). |
| **H1**, walk (nb ≤ 44), comb on / off | nb 40: holds and robust (3 of 3). nb 44: **mixed, total only** (1 of 3 seeds both lower) | nb 40: total 0.979, wall 0.907, **a measured improvement by the rule, but small: 2% of the counted products and a wall effect (9%) the size of the A/A spread (replay, below).** nb 44: total 0.997 and wall 1.032 (median above 1): **not worded as an improvement.** The comb cannot help much here because the relation phase is 13% (nb 40) and 1% (nb 44) of the walk's wall (H5): linear algebra carries it. |
| **H2**, order-14 fold with the comb vs the walk (nb ≤ 44) | **holds, robust, 3 of 3 seeds at nb 40 and 44**, against the engine as merged and against the matched walk | vs `walk_w0` (the engine as merged): total 0.030, 0.005 and wall 0.063, 0.007 at nb 40, 44. vs `walk_w8` (matched): total 0.031, 0.005 and wall 0.069, 0.006. **The comb's own share is small:** comb-off order-14 / `walk_w0` is already 0.041, 0.007 (total) and 0.096, 0.011 (wall); the walk's cost is its linear algebra, which the comb does not touch. |
| **H3**, distance to rho (reported, not a gate) | order-14 arm: **both lower and robust against both models at every size, comb off and on**. ± fold: both lower against `rhop` at every size with the comb, in 3 of 3 seeds (comb off: lower in the median at every size, but at nb 44 the wall ratio is 0.987 and above 1 in 2 of 3 seeds); **above `rhopa` in total at every size** | Order-14 / `rhopa`, comb off → on: total 0.355 → 0.263, 0.285 → 0.194, 0.218 → 0.140, 0.162 → 0.098 and wall 0.202 → 0.132, 0.143 → 0.088, 0.112 → 0.062, 0.096 → 0.053 at nb 40..52 (the registered headline sizes: nb 48 total 0.140, wall 0.062; nb 52 total 0.098, wall 0.053). Order-14 / `rhop` with the comb: total 0.100, 0.073, 0.053, 0.037; wall 0.084, 0.060, 0.042, 0.032. **± fold with the comb / `rhop`** (the like-for-like model: both use the negation map only): total 0.456, 0.419, 0.599, 0.574; wall 0.582, 0.736, 0.410, 0.353, both lower and robust. **± fold with the comb / `rhopa`: total 1.206, 1.108, 1.585, 1.519 (above 1 at every size), wall 0.911, 1.075, 0.610, 0.582** (mixed, wall only at nb 40, 48, 52; neither at nb 44; none robust). Comb off, same arm: total 1.973, 1.794, 2.147, 1.981: **the comb narrowed the ± fold's gap to `rhopa` (1.98 → 1.52 at nb 52) but did not close it.** `rhopa` uses the order-7 x-scaling automorphism, which exists for this family only. |
| **H4**, scaling (OLS slope of log y on log q, seed-bootstrap 95%, B = 2000) | order-14 with the comb: **total 1.119 (1.094-1.144), wall 1.160 (1.144-1.175)**; comb off 1.192 (1.171-1.213) and 1.239 (1.225-1.253); both models 1.496 (1.495-1.498) in total; wall `rhop` 1.527 (1.512-1.540), `rhopa` 1.481 (1.446-1.511) | By the registered test (upper end of the arm's interval below the lower end of the comparator's) the order-14 arm **with the comb grows more slowly than both models in total and in wall**, and (a comparison the PREREG leaves open, read off the same intervals) more slowly than the same arm with the comb off. ± fold: **wall passes against both models** (1.296 (1.269-1.328) with the comb), **total does not** (1.600 (1.583-1.627) with the comb, above its comb-off 1.501 (1.487-1.521): the comb's total saving shrinks with size). Four sizes, three seeds, toy sizes: fitted slopes over nb 40-52, not an asymptotic claim. |
| **H5**, where the saving comes from (descriptive) | order-14 at nb 52 (median of per-seed ratios, on / off): relation group ops 0.317, relation products 0.531, relation inversions 0.456, relation seconds 0.491, setup ops 1.710, wall 0.543, total 0.601 | Group operations fall by two thirds; products fall less (0.531) because about half of the products are not group operations (smoothness test, relation assembly; see "What the comb leaves" below); the comb's table additions are counted (setup ops 1.71×, +39,248 operations at nb 52, 3.4% of the on-arm relation operations). Wall falls less than relation seconds because the factor base, the linear algebra and the part of `seconds_total` outside the registered wall (about 15 s per run at nb 52, unchanged by the comb, Disclosure 13) are untouched. |
| **P1-P5** (not blind, not rules) | P1 holds (0.317 in [0.30, 0.45], at the lower edge); **P2 missed, below the range** (0.531, registered [0.55, 0.75]); **P3 missed, below the range** (0.543, registered [0.55, 0.80]); P4 holds (0.601 ≤ 0.85; by construction the same ratio as the total on / off at nb 52, since the model total is the same in both arms, so not independent evidence); P5 holds | Both misses are on the favourable side: the saving in relation products and in wall was larger than predicted. |

Ratios in H1, H2 and H3 are ratios of medians (per-seed ratios beside them in the tables); H5 and P1-P5 are medians of per-seed ratios, so the nb 52 order-14 wall is 0.552 in H1 and 0.543 in H5 and P3.
By the owner's success criterion this is a measured improvement of the engine's relation collection against the same arm with the comb off (the engine as merged), and not a relabelling: executed group operations fall, counted field products fall, and wall time falls, with identical output (E0). `[pcc:unverified]` The PREREG's "current index-calculus baseline" is the walk, which was run only at nb 40 and 44; against it (H2) most of the gain is the decomposition's and the order-14 fold's, not the comb's, and at the registered headline sizes nb 48 and 52 no walk comparison exists.

## What this is, and what it is not

**What it is.** Every relation walk restarts after 8 smooth hits from a fresh uniform `αD₁ + βD₂` computed with two double-and-add scalar multiplications (about 156 group
operations at nb 52, about 75% of the relation-phase group operations of the predecessor's headline arm: 75.2% of `relations.group_ops`, 76.4% of `walk_group_ops` on recomputation; the PREREG's 77% is a rounding, Disclosure 14). The comb replaces them with sums of precomputed fixed-base
multiples: the same group element, so the same walks and relations, in about a third of the group operations. At nb 52 the order-14 arm's total falls to 0.601 and its wall to 0.55
of what it was (11.5 s against 20.8 s, T1; end-to-end `seconds_total` 26.3 s against 36.4 s, 0.72, Disclosure 13), and its distance to the automorphism-matched rho model falls from 0.162 to 0.098 in total and from 0.096 to 0.053 in wall. The ± fold
falls to 0.77 in total and 0.66 in wall at nb 52 (125 s against 190 s). Nothing in the comb depends on the family: it applies to every walk-based relation collector in
`collect_relations_decomp` and `collect_relations_lp`; the measurement covers this family only.

**What it is not.**

- **One family, toy sizes.** All instances are `y² = c(x⁷ + a)` from `--source jacobi` (the predecessor's generator), group orders 2^42 to 2^54. Nothing here is a claim about other genus-3
  curves or plane quartics, and the order-14 arm needs this family's automorphism group. The ± fold arm needs only the hyperelliptic involution.
- **A constant factor, not an asymptotic claim.** The restart share falls as walks lengthen and the exponent of the algorithm is untouched; the fitted slopes (H4) cover nb 40-52.
- **Not a novelty claim.** Fixed-base windowed scalar multiplication is textbook (Brickell-Gordon-McCurley-Wilson; Lim-Lee), known here as a recollection only. The research-kb MCP server was unreachable from this session
  (blocker recorded), so prior art was not looked up. `[pcc:unverified]`.
- **The rho comparators are models** (expected group operations × the measured field products per addition, with a 64-addition timing for the model's wall), not measured walks; no rho walk was run in this study (PREREG, not in scope).
  The model wall is noisy: per expected group operation the `rhopa` model's timing varies up to 1.7× across the runs of this study (`rhop`'s 1.1×), and up to 2× in the predecessor (`rhop` 21.2 s at nb 44 here against 21.8 s there; nb 52: 354.9 s against 381.8 s). The total ratios and S₈, S₃₂, which are deterministic counts, carry the verdicts.
- **The comb moved the margin, not the status, for the order-14 arm.** It was already below the `rhopa` model before the comb (total 0.162, wall 0.096 at nb 52) and is at 0.098 and 0.053 with it, so no distance to the model remains on this family at these sizes (an expected-operation model: no rho walk was run); for the generic ± fold the distance remains (1.52× above `rhopa` in total, 0.57× of `rhop`). End-to-end `seconds_total` ratios are in Disclosure 13.

## Results (medians over the 3 seeds at each size; seeds {1481574727, 3853519789, 2939532753} at every size, no replacement seed needed; `summary_as_frozen.json` equals `summary.json` apart from its mode label)

### T1: absolute medians

| nb | arm | total (field products) | wall (s) | relation group ops | relation s | setup ops |
|--:|:--|--:|--:|--:|--:|--:|
| 40 | f14_w0 | 64,402,562 | 0.73 | 146,801 | 0.71 | 23,338 |
| 40 | f14_w8 | 47,787,504 | 0.48 | 83,846 | 0.46 | 41,686 |
| 40 | f2_w0 | 357,936,674 | 4.82 | 856,881 | 4.11 | 31,314 |
| 40 | f2_w8 | 218,677,858 | 3.30 | 333,373 | 2.42 | 55,778 |
| 40 | walk_w0 | 1,580,513,714 | 7.60 | 193,607 | 0.97 | 3,981 |
| 40 | walk_w8 | 1,546,904,712 | 6.89 | 72,363 | 0.55 | 7,039 |
| 40 | rhop (model) | 479,910,524 | 5.68 | | | |
| 40 | rhopa (model) | 181,389,128 | 3.63 | | | |
| 44 | f14_w0 | 193,210,914 | 2.08 | 399,711 | 2.02 | 34,102 |
| 44 | f14_w8 | 131,184,848 | 1.28 | 175,577 | 1.21 | 58,566 |
| 44 | f2_w0 | 1,215,225,896 | 20.96 | 2,547,305 | 13.03 | 38,300 |
| 44 | f2_w8 | 750,883,905 | 15.63 | 870,280 | 6.94 | 65,822 |
| 44 | walk_w0 | 28,048,905,012 | 195.65 | 490,324 | 2.65 | 4,372 |
| 44 | walk_w8 | 27,961,553,726 | 201.98 | 170,671 | 1.54 | 7,430 |
| 44 | rhop (model) | 1,792,483,885 | 21.22 | | | |
| 44 | rhopa (model) | 677,495,227 | 14.54 | | | |
| 48 | f14_w0 | 585,376,060 | 6.53 | 1,182,128 | 6.17 | 41,870 |
| 48 | f14_w8 | 376,707,232 | 3.63 | 430,612 | 3.29 | 73,982 |
| 48 | f2_w0 | 5,775,014,874 | 55.21 | 8,012,310 | 41.45 | 46,527 |
| 48 | f2_w8 | 4,263,027,469 | 35.53 | 2,547,270 | 21.42 | 82,207 |
| 48 | rhop (model) | 7,116,186,871 | 86.63 | | | |
| 48 | rhopa (model) | 2,689,665,821 | 58.21 | | | |
| 52 | f14_w0 | 1,718,521,129 | 20.76 | 3,617,673 | 18.65 | 55,145 |
| 52 | f14_w8 | 1,032,367,444 | 11.47 | 1,144,092 | 9.52 | 94,393 |
| 52 | f2_w0 | 20,946,803,287 | 189.60 | 25,135,331 | 127.52 | 60,189 |
| 52 | f2_w8 | 16,063,516,125 | 125.31 | 7,496,717 | 62.87 | 103,005 |
| 52 | rhop (model) | 27,981,181,229 | 354.85 | | | |
| 52 | rhopa (model) | 10,575,892,417 | 215.35 | | | |

Total = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul` (includes the factor-base counters and the comb's table additions); wall = factor base + relations + linear algebra seconds, single thread. Model rows: expected group operations × field products per addition, and the model's own predicted seconds.

### H1: comb on / comb off, same family

| nb | family | total on/off | wall on/off | per-seed total | per-seed wall | S8 | S32 | seeds both lower | improves | robust | E0 | claim |
|---:|:--|---:|---:|:--|:--|---:|---:|---:|:--|:--|:--|:--|
| 40 | f14 | 0.742 | 0.654 | 0.732, 0.742, 0.736 | 0.652, 0.678, 0.661 | 0.848 | 0.897 | 3/3 | True | True | True | True |
| 40 | f2 | 0.611 | 0.686 | 0.605, 0.611, 0.590 | 0.611, 0.705, 0.620 | 0.645 | 0.676 | 3/3 | True | True | True | True |
| 40 | walk | 0.979 | 0.907 | 0.979, 0.978, 0.979 | 0.931, 0.960, 0.870 | 0.972 | 0.957 | 3/3 | True | True | True | True |
| 44 | f14 | 0.679 | 0.613 | 0.679, 0.675, 0.672 | 0.622, 0.613, 0.711 | 0.805 | 0.867 | 3/3 | True | True | True | True |
| 44 | f2 | 0.618 | 0.746 | 0.623, 0.619, 0.618 | 0.714, 0.746, 0.752 | 0.635 | 0.652 | 3/3 | True | True | True | True |
| 44 | walk | 0.997 | 1.032 | 0.997, 0.997, 0.997 | 1.156, 1.050, 0.926 | 0.996 | 0.992 | 1/3 | False | False | True | False |
| 48 | f14 | 0.644 | 0.556 | 0.659, 0.644, 0.643 | 0.559, 0.544, 0.595 | 0.778 | 0.847 | 3/3 | True | True | True | True |
| 48 | f2 | 0.738 | 0.644 | 0.742, 0.738, 0.736 | 0.644, 0.648, 0.625 | 0.718 | 0.690 | 3/3 | True | True | True | True |
| 52 | f14 | 0.601 | 0.552 | 0.584, 0.601, 0.613 | 0.543, 0.530, 0.569 | 0.720 | 0.793 | 3/3 | True | True | True | True |
| 52 | f2 | 0.767 | 0.661 | 0.765, 0.767, 0.770 | 0.648, 0.661, 0.659 | 0.735 | 0.684 | 3/3 | True | True | True | True |

### H2: order-14 fold with the comb against the walk (nb ≤ 44)

| nb | comparison | total ratio | wall ratio | seeds both lower | improves | robust |
|---:|:--|---:|---:|---:|:--|:--|
| 40 | vs_walk_w0 | 0.030 | 0.063 | 3/3 | True | True |
| 40 | vs_walk_wW | 0.031 | 0.069 | 3/3 | True | True |
| 40 | f14_w0_vs_walk_w0 | 0.041 | 0.096 | 3/3 | True | True |
| 44 | vs_walk_w0 | 0.005 | 0.007 | 3/3 | True | True |
| 44 | vs_walk_wW | 0.005 | 0.006 | 3/3 | True | True |
| 44 | f14_w0_vs_walk_w0 | 0.007 | 0.011 | 3/3 | True | True |

### H3: distance to the matched rho models (ratios of medians; per seed beside)

| nb | arm | model | total/model | wall/model | outcome | robust | per-seed total | per-seed wall |
|---:|:--|:--|---:|---:|:--|:--|:--|:--|
| 40 | f14_w0 | rhop | 0.134 | 0.129 | both lower | True | 0.149, 0.144, 0.133 | 0.129, 0.127, 0.129 |
| 40 | f14_w0 | rhopa | 0.355 | 0.202 | both lower | True | 0.395, 0.380, 0.353 | 0.187, 0.196, 0.202 |
| 40 | f14_w8 | rhop | 0.100 | 0.084 | both lower | True | 0.109, 0.107, 0.098 | 0.084, 0.086, 0.085 |
| 40 | f14_w8 | rhopa | 0.263 | 0.132 | both lower | True | 0.289, 0.282, 0.260 | 0.122, 0.133, 0.133 |
| 40 | f2_w0 | rhop | 0.746 | 0.849 | both lower | True | 0.813, 0.799, 0.739 | 0.952, 0.932, 0.849 |
| 40 | f2_w0 | rhopa | 1.973 | 1.330 | neither | False | 2.150, 2.113, 1.956 | 1.377, 1.436, 1.330 |
| 40 | f2_w8 | rhop | 0.456 | 0.582 | both lower | True | 0.492, 0.488, 0.436 | 0.582, 0.657, 0.526 |
| 40 | f2_w8 | rhopa | 1.206 | 0.911 | mixed (wall only) | False | 1.301, 1.291, 1.153 | 0.841, 1.012, 0.824 |
| 44 | f14_w0 | rhop | 0.108 | 0.098 | both lower | True | 0.108, 0.112, 0.105 | 0.095, 0.101, 0.103 |
| 44 | f14_w0 | rhopa | 0.285 | 0.143 | both lower | True | 0.285, 0.297, 0.278 | 0.147, 0.143, 0.111 |
| 44 | f14_w8 | rhop | 0.073 | 0.060 | both lower | True | 0.073, 0.076, 0.070 | 0.059, 0.062, 0.074 |
| 44 | f14_w8 | rhopa | 0.194 | 0.088 | both lower | True | 0.194, 0.201, 0.186 | 0.091, 0.088, 0.079 |
| 44 | f2_w0 | rhop | 0.678 | 0.987 | both lower | True | 0.669, 0.696, 0.675 | 0.900, 1.012, 1.001 |
| 44 | f2_w0 | rhopa | 1.794 | 1.441 | neither | False | 1.770, 1.841, 1.787 | 1.397, 1.441, 1.069 |
| 44 | f2_w8 | rhop | 0.419 | 0.736 | both lower | True | 0.417, 0.431, 0.417 | 0.643, 0.754, 0.753 |
| 44 | f2_w8 | rhopa | 1.108 | 1.075 | neither | False | 1.103, 1.139, 1.104 | 0.998, 1.075, 0.804 |
| 48 | f14_w0 | rhop | 0.082 | 0.075 | both lower | True | 0.088, 0.082, 0.083 | 0.075, 0.070, 0.073 |
| 48 | f14_w0 | rhopa | 0.218 | 0.112 | both lower | True | 0.232, 0.218, 0.218 | 0.119, 0.112, 0.096 |
| 48 | f14_w8 | rhop | 0.053 | 0.042 | both lower | True | 0.058, 0.053, 0.053 | 0.042, 0.038, 0.043 |
| 48 | f14_w8 | rhopa | 0.140 | 0.062 | both lower | True | 0.153, 0.140, 0.140 | 0.067, 0.061, 0.057 |
| 48 | f2_w0 | rhop | 0.812 | 0.637 | both lower | True | 0.820, 0.811, 0.810 | 0.651, 0.591, 0.660 |
| 48 | f2_w0 | rhopa | 2.147 | 0.948 | mixed (wall only) | False | 2.169, 2.147, 2.143 | 1.032, 0.942, 0.868 |
| 48 | f2_w8 | rhop | 0.599 | 0.410 | both lower | True | 0.608, 0.599, 0.596 | 0.419, 0.383, 0.413 |
| 48 | f2_w8 | rhopa | 1.585 | 0.610 | mixed (wall only) | False | 1.610, 1.585, 1.577 | 0.664, 0.610, 0.543 |
| 52 | f14_w0 | rhop | 0.061 | 0.059 | both lower | True | 0.059, 0.061, 0.063 | 0.061, 0.061, 0.056 |
| 52 | f14_w0 | rhopa | 0.162 | 0.096 | both lower | True | 0.157, 0.162, 0.167 | 0.094, 0.109, 0.096 |
| 52 | f14_w8 | rhop | 0.037 | 0.032 | both lower | True | 0.035, 0.037, 0.039 | 0.033, 0.032, 0.032 |
| 52 | f14_w8 | rhopa | 0.098 | 0.053 | both lower | True | 0.092, 0.098, 0.102 | 0.051, 0.058, 0.055 |
| 52 | f2_w0 | rhop | 0.749 | 0.534 | both lower | True | 0.740, 0.749, 0.755 | 0.560, 0.534, 0.521 |
| 52 | f2_w0 | rhopa | 1.981 | 0.880 | mixed (wall only) | False | 1.958, 1.980, 1.998 | 0.868, 0.951, 0.889 |
| 52 | f2_w8 | rhop | 0.574 | 0.353 | both lower | True | 0.566, 0.574, 0.581 | 0.363, 0.353, 0.343 |
| 52 | f2_w8 | rhopa | 1.519 | 0.582 | mixed (wall only) | False | 1.498, 1.519, 1.538 | 0.563, 0.629, 0.586 |

### H4: log-log slopes against log q (95% seed-bootstrap interval)

| arm | metric | slope | low | high | points |
|:--|:--|---:|---:|---:|---:|
| f14_w0 | total | 1.192 | 1.171 | 1.213 | 12 |
| f14_w0 | wall | 1.239 | 1.225 | 1.253 | 12 |
| f14_w8 | total | 1.119 | 1.094 | 1.144 | 12 |
| f14_w8 | wall | 1.160 | 1.144 | 1.175 | 12 |
| f2_w0 | total | 1.501 | 1.487 | 1.521 | 12 |
| f2_w0 | wall | 1.306 | 1.286 | 1.326 | 12 |
| f2_w8 | total | 1.600 | 1.583 | 1.627 | 12 |
| f2_w8 | wall | 1.296 | 1.269 | 1.328 | 12 |
| rhop | total | 1.496 | 1.495 | 1.498 | 12 |
| rhop | wall | 1.527 | 1.512 | 1.540 | 12 |
| rhopa | total | 1.496 | 1.495 | 1.498 | 12 |
| rhopa | wall | 1.481 | 1.446 | 1.511 | 12 |

### H5: where the saving comes from (descriptive)

| nb | family | rel group ops | rel products | rel inversions | rel seconds | setup ops | wall | total | group-op share of relation wall | relation share of wall |
|---:|:--|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | f14 | 0.583 | 0.683 | 0.651 | 0.648 | 1.786 | 0.661 | 0.736 | 0.577 | 0.978 |
| 40 | f2 | 0.389 | 0.569 | 0.527 | 0.545 | 1.785 | 0.620 | 0.605 | 0.589 | 0.852 |
| 40 | walk | 0.384 | 0.562 | 0.520 | 0.568 | 1.768 | 0.931 | 0.979 | 0.555 | 0.135 |
| 44 | f14 | 0.433 | 0.602 | 0.547 | 0.612 | 1.717 | 0.622 | 0.675 | 0.558 | 0.972 |
| 44 | f2 | 0.341 | 0.550 | 0.489 | 0.542 | 1.719 | 0.746 | 0.619 | 1.175 | 0.627 |
| 44 | walk | 0.348 | 0.548 | 0.488 | 0.581 | 1.699 | 1.050 | 0.997 | 0.822 | 0.013 |
| 48 | f14 | 0.361 | 0.568 | 0.492 | 0.544 | 1.768 | 0.559 | 0.644 | 0.584 | 0.949 |
| 48 | f2 | 0.318 | 0.544 | 0.465 | 0.523 | 1.770 | 0.644 | 0.738 | 1.985 | 0.751 |
| 52 | f14 | 0.317 | 0.531 | 0.456 | 0.491 | 1.710 | 0.543 | 0.601 | 0.845 | 0.898 |
| 52 | f2 | 0.298 | 0.518 | 0.444 | 0.493 | 1.710 | 0.659 | 0.767 | 3.577 | 0.673 |

**Do not read the last two columns** (`group-op share of relation wall`, `relation share of wall`) as shares of time without the caveat in Disclosure 5: the share uses each run's calibrated `seconds_per_add`, which ranges from 2.7 to 18 µs between runs, so it exceeds 1 for the ± fold at nb 44-52. The `relation share of wall` column (relation seconds over wall of the comb-off arm) uses measured seconds only and is sound.

### Predictions (not blind; reported, none is a decision rule)

| prediction | value | registered | holds |
|:--|---:|:--|:--|
| P1_relops_ratio_nb52 | 0.317 | [0.3, 0.45] | True |
| P2_relmul_ratio_nb52 | 0.531 | [0.55, 0.75] | False |
| P3_wall_ratio_nb52 | 0.543 | [0.55, 0.8] | False |
| P4_total_over_rhopa_change_nb52 | 0.601 | <= 0.85 | True |
| P5_every_pair_passes_E0 | True | all pairs | True |

### What the comb leaves (post hoc, derived from the medians above, descriptive; not a decision rule and not a profile)

Relation seconds against counted relation group operations, comb off and on, medians of 3 seeds, fitted as `seconds = x · group_ops + y` through the two points (the comb leaves the number of trials and the
smoothness work unchanged, so `y` is what the group operations do not explain):

| nb | family | µs per group op, off | on | fitted x (µs per op) | fitted y (s) | y as share of the on-arm relation seconds |
|---:|:--|--:|--:|--:|--:|--:|
| 40 | order-14 | 4.85 | 5.50 | 3.98 | 0.13 | 28% |
| 44 | order-14 | 5.06 | 6.87 | 3.64 | 0.57 | 47% |
| 48 | order-14 | 5.22 | 7.65 | 3.82 | 1.65 | 50% |
| 52 | order-14 | 5.16 | 8.32 | 3.69 | 5.30 | 56% |
| 40 | ± fold | 4.79 | 7.26 | 3.22 | 1.35 | 56% |
| 44 | ± fold | 5.12 | 7.98 | 3.63 | 3.78 | 54% |
| 48 | ± fold | 5.17 | 8.41 | 3.67 | 12.09 | 56% |
| 52 | ± fold | 5.07 | 8.39 | 3.67 | 35.39 | 56% |

At nb 44-52 the fitted cost of one group operation is stable (3.6-3.8 µs, both families) and what is left after the comb is more than half of the relation time at nb 52: per-trial work that is not a counted group
operation, most likely the smoothness test and relation assembly (relation products per counted group operation rise from 404 to 678 at nb 52 for the order-14 arm, while a Cantor addition costs 234 products and 11 inversions).
That is an inference from two points per size, not a measurement: a profile (skill `profile`) would be the instrument. It names the next lever.

### Replay (pass 2 of seed 1481574727): repeatability and A/A timing control (post hoc script `restart_replay_check.py`; the PREREG names the replay but no statistic)

| nb | arm | repeat_ok | counts_equal | total p2/p1 | wall p2/p1 | relation s p2/p1 | differing keys |
|---:|:--|:--|:--|---:|---:|---:|:--|
| 40 | f14_w0 | True | True | 1.000 | 0.974 | 0.976 |  |
| 40 | f14_w8 | True | True | 1.000 | 1.080 | 1.085 |  |
| 40 | f2_w0 | True | True | 1.000 | 0.930 | 0.953 |  |
| 40 | f2_w8 | True | True | 1.000 | 0.975 | 0.985 |  |
| 40 | rhop | True | True |  |  |  |  |
| 40 | rhopa | True | True |  |  |  |  |
| 40 | walk_w0 | True | True | 1.000 | 1.000 | 1.031 |  |
| 40 | walk_w8 | True | True | 1.000 | 0.966 | 1.044 |  |
| 44 | f14_w0 | True | True | 1.000 | 0.997 | 0.996 |  |
| 44 | f14_w8 | True | True | 1.000 | 0.967 | 0.963 |  |
| 44 | f2_w0 | True | True | 1.000 | 0.992 | 0.971 |  |
| 44 | f2_w8 | True | True | 1.000 | 0.982 | 0.941 |  |
| 44 | rhop | True | True |  |  |  |  |
| 44 | rhopa | True | True |  |  |  |  |
| 44 | walk_w0 | True | True | 1.000 | 1.107 | 0.939 |  |
| 44 | walk_w8 | True | True | 1.000 | 0.880 | 0.959 |  |
| 48 | f14_w0 | True | True | 1.000 | 0.986 | 0.997 |  |
| 48 | f14_w8 | True | True | 1.000 | 1.042 | 1.044 |  |
| 48 | f2_w0 | True | True | 1.000 | 0.976 | 0.971 |  |
| 48 | f2_w8 | True | True | 1.000 | 0.964 | 0.965 |  |
| 48 | rhop | True | True |  |  |  |  |
| 48 | rhopa | True | True |  |  |  |  |
| 52 | f14_w0 | True | True | 1.000 | 0.953 | 0.955 |  |
| 52 | f14_w8 | True | True | 1.000 | 1.007 | 0.999 |  |
| 52 | f2_w0 | True | True | 1.000 | 0.950 | 0.940 |  |
| 52 | f2_w8 | True | True | 1.000 | 0.986 | 1.003 |  |
| 52 | rhop | True | True |  |  |  |  |
| 52 | rhopa | True | True |  |  |  |  |

wall p2/p1 over 20 arms: min 0.880, median 0.979, max 1.107

## Disclosures (read before citing a number)

1. **Predictions are not blind**, because of the exploratory runs disclosed in the PREREG (seed 7 at nb 40, the predecessor's seed 3698599408 at nb 40, seed 1 at nb 36) and in its Amendment 1 (a dry run on seeds 11, 12, 13 at nb 40 with W = 4); none is a cell of this study and no pilot or measured seed was used. P2 and P3 missed, on the favourable side.
2. **The window was chosen on a pilot seed and sits at the edge of the grid.** Pilot seed 964465301, nb 40, 48, 52, order-14 arm, w ∈ {0, 2, 3, 4, 5, 6, 8}: the sum of relation group operations is 2.19M, 1.98M, 1.85M, 1.75M, 1.69M, 1.66M for w = 2, 3, 4, 5, 6, 8
   (4.93M with the comb off), so the rule chose w = 8 over w = 6 by 1.6%, and 8 is the largest window the CLI accepts. Larger windows were not tried. The pilot is not evidence for any verdict.
3. **Table-building is counted and repeated.** The comb's tables are rebuilt in each collector call, and a run makes many calls: from the setup-operation counts (the walk arm, one collector call, calibrates the per-build cost) the order-14 arm builds the tables 6-7 times at nb 40, 7-8 at nb 44, 9-10 at nb 48 and 10-14 at nb 52 (median 11), the ± fold 7-12 times (fact-check derivation). Their additions are in every count (PREREG disclosure (e)); a single build per run would remove most of the +39,248 operations at nb 52 (about 3.1% of the on-arm relation operations). Not done.
4. **Accounting.** The registered total includes the factor-base counters and, as in the predecessor, is not changed by the comb in that part. The comb removes executed operations and wall time; E0 shows the output is equal. The models are unchanged by the comb (PREREG (f)), so every change in a ratio to a model is the arm's. `total` follows the PREREG formula and so excludes the products of the relation replay (up to 1.0% of it, per the fact-check).
5. **The H5 share column is not interpretable.** `field_ops.c_j.seconds_per_add` is a 64-addition timing taken inside each run; across the order-14 and ± arms over the comb-off arms its median over the 3 seeds ranges from 2.7 µs (order-14, nb 40) to 18 µs (± fold, nb 52), and over all arms up to 34 µs (± fold with the comb, nb 48), while the fitted cost of a group operation is 3.7 µs, so `seconds_per_add × group_ops / relation seconds` is 0.56-0.85 for the order-14 arm and 0.59 (nb 40), then 1.2-3.6 (nb 44-52) for the ± fold. The frozen rule defined that column and it is reported as defined; nothing here uses it.
   The rho models' wall is built from a timing of the same kind: 2.7-3.1 µs per expected group operation in the 12 `rhop` runs and 4.4-6.9 µs in the 12 `rhopa` runs (which prices in the 7 Frobenius applications per step, as in the predecessor), the same order as the fitted 3.7 µs but noisy.
6. **Single host, shared container, 4 cores, isolation unstated, single thread.** `host.log` has one CPU model and core count for all 112 measured cells and all 21 pilot cells. The replay reproduced every deterministic field and every operation count in all 28 cells; its wall ratio (pass 2 / pass 1) over the 20 arms that measure a wall has median 0.979, min 0.880, max 1.107, so a single wall figure carries about ±10%: the walk arm's wall effect (0.907 at nb 40) is inside it, the order-14 and ± fold effects (0.55-0.75) are far outside it. Pass 2 is a replay, not an independent replicate.
7. **Post-hoc items.** `restart_replay_check.py`, the "What the comb leaves" table, the H4 comparison against the comb-off arm, and the wording of the ± fold / `rhop` as the like-for-like model were written or chosen after the outcome tables had been read; none is a decision rule and none changes a registered verdict. `make_visuals.py` is presentation only and reads everything from `summary.json` and `replay.json`.
8. **Build.** One executable for the whole study (pilot and measured): `suite/target/release/ca-ic`, sha256 `80dd338ce923f3db3b76ce4e1ed18e22409defffca1f440f9740336d6f27246c`, built from the code of commit `c21c3678`. Main has since changed one Rust file, `suite/src/cli/tools/ic/fixed.rs`, a different tool; the `hec` path is the same source. The bench record's `commit` field is `5d2f3d72`, the commit at `init`. The `software.git_commit` field of the run JSONs is observational (HEAD of the build checkout when the process started: `072391c6` in all measured runs, four different earlier commits in the pilot runs) and is not the build commit; `software.binary_blake3` is identical in all 133 runs, which is the evidence for one executable.
9. **History of the PRs.** The tracking PR #2363 was merged by the owner automation three minutes after it opened, with only the `docs/ACTIVE.md` line; the code and the PREREG went in as PR #2365 (merged 2026-12-07 18:53) and this evidence is a third PR. Commit times (UTC): PREREG `5d2f3d72` 18:43:57, Amendment 1 `cdb586ba` 18:46:42, first pilot cell 18:46:52 (`host.log`), first measured cell 18:52:48, #2365 merged 18:52:59. The order "frozen before the pilot" rests on the commit order: the repository records no push timestamp, and the Amendment's commit precedes the first pilot cell by 10 seconds. The PREREG names the code's PR as #2363; it landed as #2365. In support of the order: the first 8 pilot JSONs record `software.git_commit` `cdb586ba` (the Amendment's commit) and the PREREG file's modification time precedes the first pilot cell.
10. **Run gate.** Every run passes the registered gate (`index_calculus.verified` and `matches_planted`, `walk_threads == 1`, `restart_comb` equals the flag, fold fields as registered, equal `group.n` and `planted_k` across the arms of a (size, seed)); no run is excluded. `[pcc:unverified]`
11. **Raw data.** The S3 store is unavailable to this session (invalid credentials), so the raw runs are committed as [`restart-runs.tar.gz`](restart-runs.tar.gz) (61,695 bytes, under the repository's 64 KiB data-file limit; sha256
    `feb6af61f14ee6cb780ae962c1ce0b53f9beb3a3ae92a8ff56bd4168fad81b01`; `measured/` and `pilot/`, each with `runs.tsv` and `host.log`). `restart_comb_summary.py measured` re-derives `summary.json` and `tables.md` from the extracted archive byte for byte (checked), and the pilot rule gives W = 8 from it again. The `store`, `artifacts` and `records` CI checks need S3 and cannot pass from here.
12. **Independent fact-check** (a separate agent, from the committed archive with its own code, python3 -I). It recomputed all 28 T1 rows, E0 (30 of 30 pairs; without Amendment 1 only 26 of 30 pass, the 4 failures being walk pairs, as the Amendment says), H1, H2, H3 (all 32 rows), P1-P4, the "What the comb leaves" table, the pilot sums and rule, the replay (28 cells, 20 wall ratios), the seed manifest, the run counts, host and gate, the archive hash and size, and the byte-identical re-derivation of `summary.json` and `tables.md`: **no numerical error in any table or verdict row**. It found, and this version corrects, (i) Disclosure 3 (tables are built 6-14 times per run, not about 6), (ii) the range of `seconds_per_add` in Disclosure 5 (it held for the comb-off arms only), (iii) the registered wall excluding about 15 s per run at nb 52 that `seconds_total` carries (new Disclosure 13), (iv) "pushed" before the pilot, which the repository cannot show (now "by commit order"), (v) the success-criterion sentence naming the comb-off arm as the "current baseline" (the PREREG names the walk), (vi) the ± fold against `rhop` at nb 44 comb off (wall ratio above 1 in 2 of 3 seeds), (vii) the "about 2×" model-wall noise (1.7× and 1.1× in this study), (viii) "about 77%" restart share (75-76%), (ix) a frozen PREREG sentence on the wall share of relation collection (Disclosure 14), (x) the "no distance remains" bullet (the order-14 arm was below the model before the comb), and noted that P4 is not independent of H1. Not checked by it: commit times and PR merge times (no git repository in its environment), that the build came from `c21c3678`, the unit tests and clippy counts, linear algebra being single-threaded (only `walk_threads` is in the JSON), the chart and PDF, the bench record, and what makes up the unattributed time. Between its first and last reading the README changed by one `[pcc:unverified]` tag (a lint fix).
13. **End-to-end time (`seconds_total`) is larger than the registered wall, by a part the comb does not touch.** The registered wall (factor base + relations + linear algebra, inherited from the predecessor) leaves out about 0.8 s (nb 40), 2.5 s (nb 44), 7 s (nb 48) and 15 s (nb 52) per run that `seconds_total` includes, equal with and without the comb; the JSON does not say what it is (not broken down; the planning and preparation stages are 0.3 s). Where it is real work of the algorithm the wall ratios to the rho model's wall are understated. Post hoc, medians of 3 seeds, on / off and against the model wall:

| nb | family | `seconds_total` off (s) | on (s) | on / off | outside the registered wall, off → on (s) | on / `rhopa` model wall | on / `rhop` model wall |
|--:|:--|--:|--:|--:|--:|--:|--:|
| 40 | order-14 | 1.49 | 1.30 | 0.871 | 0.76 → 0.82 | 0.358 | 0.228 |
| 44 | order-14 | 4.59 | 3.91 | 0.852 | 2.51 → 2.64 | 0.269 | 0.184 |
| 48 | order-14 | 13.57 | 11.01 | 0.812 | 7.04 → 7.38 | 0.189 | 0.127 |
| 52 | order-14 | 36.40 | 26.30 | 0.722 | 15.64 → 14.83 | 0.122 | 0.074 |
| 40 | ± fold | 5.70 | 4.26 | 0.747 | 0.88 → 0.95 | 1.174 | 0.750 |
| 44 | ± fold | 23.55 | 18.37 | 0.780 | 2.59 → 2.74 | 1.263 | 0.865 |
| 48 | ± fold | 61.97 | 42.68 | 0.689 | 6.76 → 7.15 | 0.733 | 0.493 |
| 52 | ± fold | 204.84 | 140.04 | 0.684 | 15.24 → 14.73 | 0.650 | 0.395 |

End-to-end the order-14 arm with the comb is still below both models at every size (0.122 of `rhopa` at nb 52); the ± fold with the comb is above the `rhopa` model's wall at nb 40 and 44 (1.17, 1.26), below it at nb 48 and 52, and below `rhop` at every size. The comb's end-to-end saving at nb 52 is 0.72 (order-14) and 0.68 (± fold), not the 0.55 and 0.66 of the registered wall.
14. **Two sentences of the frozen PREREG's motivation are inexact**; no rule or prediction depends on them. "About 77% of the relation-phase group operations" recomputes to 75.2% of `relations.group_ops` (76.4% of `walk_group_ops`) on the predecessor's run, and "relation collection is about two thirds of the order-14 wall at nb 52" is about 0.90 of the registered wall (0.898 here; H5's last column). The PREREG is not edited (it is frozen); this note is the correction.

## Next lever (not part of this study's evidence)

After the comb, more than half of the order-14 relation time at nb 52 is not group-operation time (table above): a profile of the per-trial path and a cheaper smoothness test are the next candidates, then explicit genus-3 addition formulas (234 products and 11 inversions per Cantor addition in this engine) and batched inversions across walks, and, for curves without this
automorphism group, the deck's plane-quartic Diem line relations and cover-and-decomposition over F_(q⁶). Each needs its own pre-registration. None is claimed here.

## Reproduce

```
# in suite/:  cargo build --release --bin ca-ic   (the executable's sha256 is in Disclosure 8)
# pilot (one seed):  ARMS="f14_w0 f14_w2 f14_w3 f14_w4 f14_w5 f14_w6 f14_w8" NBS="40 48 52" SEEDS=964465301 REPLAY_SEEDS= CELL_TIMEOUT=900 bash restart_comb_ab.sh <out>/pilot
# pilot rule:        python3 -I restart_comb_summary.py pilot <out>/pilot            (prints W)
# measured:          W=8 bash restart_comb_ab.sh <out>/measured
# summary:           python3 -I restart_comb_summary.py measured <out>/measured --window 8 --json summary.json --md tables.md   (add --as-frozen for the literal gate)
# replay, visuals:   python3 -I restart_replay_check.py <out>/measured --json replay.json --md replay.md
#                    python3 -I make_visuals.py summary.json replay.json restart-chart.svg report.pdf
```

## Files

[`PREREG.md`](PREREG.md) (frozen, plus Amendment 1), [`restart_comb_ab.sh`](restart_comb_ab.sh) (runner), [`restart_comb_summary.py`](restart_comb_summary.py) (rules), [`summary.json`](summary.json), `summary_as_frozen.json`, [`tables.md`](tables.md), `tables_as_frozen.md`,
[`replay.md`](replay.md), `replay.json`, [`restart-chart.svg`](restart-chart.svg), [`report.pdf`](report.pdf) (one page), [`restart-runs.tar.gz`](restart-runs.tar.gz) (raw), and the post-hoc and presentation scripts `restart_replay_check.py`, `make_visuals.py`.

![comb on / off, and the order-14 arm against rhopa](restart-chart.svg)
