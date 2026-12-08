# Fast degree-1 factor-base enumeration in genus-3 index calculus on y² = c(x⁷ + a): pre-registered fresh-seed A/B (2026-12-08)

Pre-registered in [`PREREG.md`](PREREG.md) (rules E0, H1-H5 and predictions P1-P7 frozen, by commit order, before the pilot and before any measured run (Disclosure 3); two later appended amendments, one editorial and one erratum, neither changes a rule or a prediction (Disclosure 14)).
`[pcc:unverified]`: within-engine measurement on one shared cloud container (Intel Xeon 2.3 GHz, 4 cores, isolation unstated), single thread (`RAYON_NUM_THREADS=1`, linear algebra
included), serial, 3 seeds per size, one curve family. 132 runs, none timed out or set aside: 20 pilot runs (one pilot seed, a harness check that selects nothing) and 112 measured runs
(84 in pass 1, 28 in the seed-1 replay). Group orders about 2^42 to 2^54. Code under test: `--fast-places` (`fast_degree_one_places` in `suite/src/highgenus/cantor.rs`,
`enumerate_places` in `suite/src/highgenus/ic.rs`; plumbing in `pipeline.rs` and `suite/src/cli/tools/ic/hec.rs`; commit `940bd475`, PR #2435). Predecessor: the comb study
[`../hec-restart-20261207/`](../hec-restart-20261207/README.md) (PR #2373). Every arm carries that study's comb (`--restart-comb 8`); "off" below is that engine, not the code's default.

## Verdict (the PREREG outcome wording, with the deviations listed in Disclosure 20)

| rule | outcome | wording |
|---|---|---|
| **E0**, identity gate (per pair flag off / on; stricter than the predecessor's: group operations and the relation, replay and `c_j` field-operation blocks stay in the comparison) | **holds in all 30 pairs** (24 decomposition pairs, 6 walk pairs), none failed, none missing | E0 compares the consequences: with the flag on, the factor-base size and degree split, the plan's counts, trials, successes, relations, matrix, linear-algebra block, recovered logarithm and every counted group operation equal the flag-off run's; only the factor-base field-operation blocks and the times differ. That the places, their order and the random stream are equal is inferred from this (any difference in the stream would change the walks); direct equality is shown by the unit test for p ≤ 1009 only (Disclosure 15). P7 holds. |
| **H1**, order-14 fold, flag on / off (registered headline sizes nb 48 and 52) | **holds and robust at nb 40, 44, 48, 52**, 3 of 3 seeds at each size | **Measured improvement of the end-to-end cost by the flag at nb 40, 44, 48 and 52 (output identical; the registered wall unchanged; rho gap below).** On / off end-to-end seconds 0.360, 0.348, 0.381, 0.466 and total 0.796, 0.772, 0.812, 0.836 at nb 40..52; S_32 0.227, 0.193, 0.212, 0.251. At nb 52 the median end-to-end seconds are 27.78 without and 12.95 with the flag, the median registered wall 11.69 and 11.67 s, and the median time outside the wall 15.66 and 1.44 s (each a median over the three seeds of its own column, so no single run carries all three numbers; T1 note). `[pcc:unverified]` |
| **H1**, ± fold, flag on / off | **holds and robust at nb 40, 44, 48, 52**, 3 of 3 seeds | **Measured improvement of the end-to-end cost at nb 40-52 (output identical), smaller than the order-14 arm's because its relation stage is longer.** End-to-end 0.759, 0.847, 0.854, 0.920 and total 0.956, 0.960, 0.984, 0.989 at nb 40..52. `[pcc:unverified]` |
| **H1**, walk (nb ≤ 44), flag on / off | nb 40 and nb 44: **holds and robust by the rule** (3 of 3 and 2 of 3 seeds) | nb 40: end-to-end 0.855, total 0.995, **a measured improvement by the rule, about 14 % of the time.** nb 44: end-to-end 0.984 (per seed 0.987, 0.984, 1.003) and total 0.999: **the rule's claim holds, but the time effect is inside the A/A spread of the replay (0.964-1.099), so it rests on the deterministic count, which is 0.1 % lower.** `[pcc:unverified]` |
| **H2**, order-14 fold with the flag vs the walk (nb ≤ 44) | **holds, robust, 3 of 3 seeds at nb 40 and 44**, against the engine as merged and against the matched walk | vs `walk_fb0`: total 0.022, 0.004 and end-to-end 0.068, 0.008 at nb 40, 44. vs `walk_fb1` (matched): total 0.022, 0.004 and end-to-end 0.080, 0.009. Comb-on order-14 without the flag (the predecessor's state) vs `walk_fb0`: end-to-end 0.190, 0.024, so the flag moves the end-to-end ratio by 2.8× at nb 40 and 2.9× at nb 44. `[pcc:unverified]` |
| **H3**, distance to rho (reported, not a gate) | order-14 arm: **both lower (total and end-to-end seconds) and robust against both models at every size, flag off and on**. ± fold: both lower against `rhop` (its like-for-like model, the hyperelliptic involution only) at every size; **above `rhopa` in total at every size, flag off and on** | Order-14 / `rhopa` at nb 52: total 0.100 → 0.084 and end-to-end 0.120 → 0.056 (off → on). ± fold / `rhopa` at nb 52: total 1.530 → 1.513, end-to-end 0.589 → 0.542, **above 1 in total at every size, flag off and on, and in S_8 as a ratio of medians at every size (at nb 44 with the flag on only by 0.2 %: 1.002, per seed 1.034, 0.940, 1.002); with the flag S_32 is below 1 at nb 44, 48, 52 (0.850, 0.923, 0.829) and above it at nb 40 (1.050)**. ± fold / `rhop` at nb 52 (the fold's own model): total 0.572, S_8 0.455, S_32 0.313, end-to-end 0.368, all below 1. Model seconds come from a 64-addition timing and vary by 2.2× across seeds (`rhop` at nb 52: 729.85, 337.34, 340.07 s) and by up to 1.67× between two runs of the same cell (`rhopa`, nb 48, seed 2182053666: 48.95 and 81.91 s), so total / model is the steadier column. |
| **H4**, scaling (OLS slope of log y on log q, seed-bootstrap 95 %, B = 2000) | order-14: **total 1.134 (1.111-1.157) off, 1.149 (1.131-1.165) on; end-to-end 1.114 (1.073-1.157) off, 1.177 (1.159-1.193) on**; ± fold total 1.601 / 1.613, end-to-end 1.270 / 1.315; models total 1.500 (1.498-1.503) | By the registered test (upper end of the arm's interval below the lower end of the comparator's): the order-14 arm, flag off and on, grows more slowly than both models in total and in end-to-end seconds; the ± fold grows **faster** than both models in total (1.60-1.62 against 1.50). Post hoc reading, not a registered test: the flag-on order-14 end-to-end slope is above the flag-off one (1.114 → 1.177, intervals 0.002 apart, three seeds per size); the removed stage costs Θ(p log p) field operations, not O(p), and its per-`x` cost depends on which primes the seeds drew (below), so the steeper on-arm slope is partly a prime-choice effect. The saving shrinks with size (H5). |
| **H5**, where the saving comes from (descriptive) | order-14 at nb 52 (median of per-seed ratios, on / off): factor-base products 0.271, factor-base inversions 0.000, relation products 1.000, relation seconds 1.008, outside-wall seconds 0.085, wall 1.008, end-to-end 0.466, total 0.837 | The saving is the factor-base stage and nothing else: relation products and group operations are equal, the registered wall is unchanged (1.008, inside the A/A spread), the time outside it falls by an order of magnitude (15.66 → 1.44 s at nb 52), and the factor base was 85 % of the inversions (0.853 at nb 52). `[pcc:unverified]` |
| **P1-P7** (not blind, not rules; Disclosure 1) | **all seven hold by the summarizer's definitions; P2 holds there only** | P1 0.0003 (≤ 0.01), P2 0.271 as the median of per-seed ratios (0.202, 0.271, 0.328; in [0.10, 0.30]), but the ratio of the medians in T1 (66.2 M / 217.7 M) is 0.304, outside it, and one seed is above 0.30: the PREREG does not say which ratio P2 means, so it holds by one reading and misses by the other, P3 0.837 (in [0.78, 0.92]), P4 0.251 (in [0.15, 0.40]), P5 0.466 (in [0.40, 0.60]), P6 1.008 (in [0.95, 1.05]), P7 E0 in every pair. |

Ratios in H1, H2 and H3 are ratios of medians (per-seed ratios beside them in the tables); H5 and P1-P3, P5-P6 are medians of per-seed ratios, and P4 is a ratio of medians (it equals 0.2512 both ways). The nb 52 order-14 end-to-end ratio is 0.466 in H1, H5 and P5 alike (the two definitions coincide there); P2 is the one prediction where they differ (0.271 against 0.304).

**By the owner's success criterion this is a measured improvement of the engine's end-to-end cost against the same arm without the flag (the comb-on engine of the predecessor), and not a relabelling:** the
executed factor-base field operations fall (products to 0.27, inversions to 0.0003), the counted `total` and `S_8`, `S_32` fall, and the end-to-end seconds fall, with identical output (E0), measured on a build
whose instruction profile pointed at the stage first. `[pcc:unverified]` **What it is not:** the exponent of the index calculus is unchanged (the relation stage is untouched and is 86, 85, 83 and 74 % of the flag-on order-14 run's end-to-end seconds at nb 40..52), it is a constant factor on a stage that costs Θ(p log p) field operations (an Euler test costs about 1.5 · log₂ p products; not an exponent change), and the flag-off registered wall of the predecessor studies never contained that stage (Disclosure 7), so **the registered-wall columns of those studies
are unchanged by this result.** The comparison with the code's default (no comb, no flag) was not run jointly; the two ratios are not multiplied here.

**Distance remaining to the matched rho, stated as measured (cost models, toy sizes, one family with an order-14 automorphism):** order-14 / `rhopa` (its matched model, 14 classes): total 0.084, S_8 0.076, S_32 0.067, end-to-end 0.056 at nb 52, all below 1,
robust; ± fold / `rhop` (its like-for-like model, the involution only): total 0.572, S_8 0.455, S_32 0.313, end-to-end 0.368 at nb 52, all below 1; ± fold / `rhopa` (the stricter 14-class model, which the ± fold does not use): total 1.513, S_8 1.203, S_32 0.829, end-to-end 0.542: above it in products, below it in seconds and (S_32) in weighted products. The bench record tags its ± fold metrics against `rhopa` as `matched_rho` (Disclosure 19). Neither is a break of any
cryptosystem or a claim about sizes beyond nb 52. `[pcc:unverified]`

## Setup

Same instances, runner discipline and metrics as the predecessor. `ca-ic hec <arm> --model hyperelliptic --genus 3 --source jacobi --n-bits NB,56 --seed SEED --no-fold --fb-cap 400000 --force --max-seconds 3600 --json`, nb 40, 44, 48, 52
(the walk at 40 and 44), measured seeds 2182053666, 2128788016, 3194921706 (derived by the documented rule from master `0x399a6169c8c51166`; no no-instance replacement was needed), pass 2 repeats every cell of seed 2182053666.
Arms: `f14_fb{0,1}` (order-14 fold), `f2_fb{0,1}` (± fold), `walk_fb{0,1}`, `rhop`, `rhopa` (matched rho cost models); `fb1` adds `--fast-places`; every arm has `--restart-comb 8`.
Binary sha256 `9878125a277f3815ae7cd2e615e523ac8efca60c2a844263d4c86ebfaac250fd`, built from the tree of commit `940bd475`. Metrics: `total`, `S_w`, registered wall and end-to-end `seconds_total` as in the PREREG.

### T1. Medians over the three seeds

Each column is the median over the three seeds of that column. "Outside wall" is the median of the per-seed differences end-to-end − wall, so it is not the difference of the two printed medians (nb 52, `f14_fb0`: 15.66 against 27.78 − 11.69 = 16.09 s; `f14_fb1`: 1.44 against 12.95 − 11.67 = 1.28 s).

| nb | arm | total (field products) | end-to-end (s) | registered wall (s) | outside wall (s) | factor-base products | factor-base inversions |
|--:|:--|--:|--:|--:|--:|--:|--:|
| 40 | f14_fb0 | 48,554,951 | 1.39 | 0.44 | 0.95 | 12,431,475 | 8,937,836 |
| 40 | f14_fb1 | 38,648,331 | 0.50 | 0.44 | 0.06 | 2,524,855 | 3,123 |
| 40 | f2_fb0 | 222,710,325 | 3.98 | 3.07 | 0.91 | 12,262,540 | 8,934,713 |
| 40 | f2_fb1 | 212,803,705 | 3.02 | 2.96 | 0.06 | 2,355,920 | 0 |
| 40 | walk_fb0 | 1,778,882,197 | 7.32 | 6.41 | 0.91 | 12,262,540 | 8,934,713 |
| 40 | walk_fb1 | 1,769,488,653 | 6.26 | 6.17 | 0.06 | 2,355,920 | 0 |
| 40 | rhop (model) | 463,097,454 | 5.61 (model) | 5.61 (model) | | | |
| 40 | rhopa (model) | 175,034,385 | 3.40 (model) | 3.40 (model) | | | |
| 44 | f14_fb0 | 141,998,765 | 3.94 | 1.22 | 2.71 | 39,556,670 | 28,759,065 |
| 44 | f14_fb1 | 109,660,422 | 1.37 | 1.22 | 0.15 | 7,313,108 | 2,575 |
| 44 | f2_fb0 | 805,240,641 | 16.81 | 13.95 | 2.86 | 39,281,435 | 28,758,179 |
| 44 | f2_fb1 | 773,079,820 | 14.24 | 14.07 | 0.16 | 7,001,712 | 0 |
| 44 | walk_fb0 | 28,010,180,084 | 161.31 | 159.17 | 2.81 | 39,281,435 | 28,758,179 |
| 44 | walk_fb1 | 27,987,289,964 | 158.70 | 158.55 | 0.15 | 7,001,712 | 0 |
| 44 | rhop (model) | 1,822,345,612 | 23.43 (model) | 23.43 (model) | | | |
| 44 | rhopa (model) | 688,781,899 | 13.53 (model) | 13.53 (model) | | | |
| 48 | f14_fb0 | 374,116,561 | 10.45 | 3.54 | 6.92 | 94,822,209 | 69,033,498 |
| 48 | f14_fb1 | 303,753,713 | 3.99 | 3.58 | 0.41 | 19,873,005 | 3,725 |
| 48 | f2_fb0 | 4,189,060,564 | 40.44 | 33.83 | 6.62 | 94,139,620 | 69,030,767 |
| 48 | f2_fb1 | 4,121,056,428 | 34.54 | 34.06 | 0.43 | 19,149,648 | 0 |
| 48 | rhop (model) | 7,000,379,332 | 82.60 (model) | 82.60 (model) | | | |
| 48 | rhopa (model) | 2,645,894,685 | 49.16 (model) | 49.16 (model) | | | |
| 52 | f14_fb0 | 1,058,846,328 | 27.78 | 11.69 | 15.66 | 217,656,505 | 158,983,622 |
| 52 | f14_fb1 | 885,164,723 | 12.95 | 11.67 | 1.44 | 66,229,717 | 5,851 |
| 52 | f2_fb0 | 16,178,378,053 | 135.92 | 121.03 | 15.47 | 216,033,416 | 158,981,638 |
| 52 | f2_fb1 | 16,004,696,448 | 125.10 | 123.86 | 1.44 | 64,527,578 | 0 |
| 52 | rhop (model) | 27,983,569,615 | 340.07 (model) | 340.07 (model) | | | |
| 52 | rhopa (model) | 10,576,795,143 | 230.93 (model) | 230.93 (model) | | | |

## H1 - flag on / off, same family

| nb | family | total on/off | end-to-end s on/off | registered wall on/off | per-seed total | per-seed end-to-end | S8 | S32 | seeds both lower | improves | robust | E0 | claim |
|---:|:--|---:|---:|---:|:--|:--|---:|---:|---:|:--|:--|:--|:--|
| 40 | f14 | 0.796 | 0.360 | 1.016 | 0.796, 0.832, 0.816 | 0.360, 0.423, 0.376 | 0.385 | 0.227 | 3 | True | True | True | True |
| 40 | f2 | 0.956 | 0.759 | 0.964 | 0.956, 0.963, 0.960 | 0.759, 0.816, 0.801 | 0.772 | 0.609 | 3 | True | True | True | True |
| 40 | walk | 0.995 | 0.855 | 0.962 | 0.995, 0.993, 0.995 | 0.881, 0.879, 0.852 | 0.955 | 0.854 | 3 | True | True | True | True |
| 44 | f14 | 0.772 | 0.348 | 0.994 | 0.772, 0.814, 0.775 | 0.343, 0.423, 0.355 | 0.347 | 0.193 | 3 | True | True | True | True |
| 44 | f2 | 0.960 | 0.847 | 1.009 | 0.961, 0.968, 0.960 | 0.865, 0.854, 0.847 | 0.784 | 0.606 | 3 | True | True | True | True |
| 44 | walk | 0.999 | 0.984 | 0.996 | 0.999, 0.999, 0.999 | 0.987, 0.984, 1.003 | 0.993 | 0.976 | 2 | True | True | True | True |
| 48 | f14 | 0.812 | 0.381 | 1.011 | 0.795, 0.787, 0.817 | 0.385, 0.370, 0.388 | 0.380 | 0.212 | 3 | True | True | True | True |
| 48 | f2 | 0.984 | 0.854 | 1.007 | 0.982, 0.980, 0.984 | 0.853, 0.846, 0.857 | 0.883 | 0.730 | 3 | True | True | True | True |
| 52 | f14 | 0.836 | 0.466 | 0.999 | 0.836, 0.837, 0.867 | 0.466, 0.446, 0.482 | 0.434 | 0.251 | 3 | True | True | True | True |
| 52 | f2 | 0.989 | 0.920 | 1.023 | 0.989, 0.989, 0.992 | 0.924, 0.898, 0.907 | 0.924 | 0.807 | 3 | True | True | True | True |

## H2 - order-14 fold against the walk (nb ≤ 44)

| nb | comparison | total ratio | end-to-end ratio | seeds both lower | improves | robust |
|---:|:--|---:|---:|---:|:--|:--|
| 40 | f14_fb1_vs_walk_fb0 | 0.022 | 0.068 | 3 | True | True |
| 40 | f14_fb1_vs_walk_fb1 | 0.022 | 0.080 | 3 | True | True |
| 40 | f14_fb0_vs_walk_fb0 | 0.027 | 0.190 | 3 | True | True |
| 44 | f14_fb1_vs_walk_fb0 | 0.004 | 0.008 | 3 | True | True |
| 44 | f14_fb1_vs_walk_fb1 | 0.004 | 0.009 | 3 | True | True |
| 44 | f14_fb0_vs_walk_fb0 | 0.005 | 0.024 | 3 | True | True |

## H3 - distance to the matched rho models

| nb | arm | model | total/model | S8/model | S32/model | end-to-end/model | registered wall/model | outcome | robust | per-seed total | per-seed end-to-end |
|---:|:--|:--|---:|---:|---:|---:|---:|:--|:--|:--|:--|
| 40 | f14_fb0 | rhop | 0.105 | 0.208 | 0.330 | 0.248 | 0.078 | both lower | True | 0.105, 0.101, 0.108 | 0.258, 0.198, 0.260 |
| 40 | f14_fb0 | rhopa | 0.277 | 0.549 | 0.873 | 0.408 | 0.128 | both lower | True | 0.277, 0.267, 0.286 | 0.415, 0.330, 0.428 |
| 40 | f14_fb1 | rhop | 0.083 | 0.080 | 0.075 | 0.089 | 0.079 | both lower | True | 0.083, 0.084, 0.088 | 0.093, 0.084, 0.098 |
| 40 | f14_fb1 | rhopa | 0.221 | 0.211 | 0.198 | 0.147 | 0.130 | both lower | True | 0.221, 0.222, 0.233 | 0.150, 0.140, 0.161 |
| 40 | f2_fb0 | rhop | 0.481 | 0.561 | 0.652 | 0.709 | 0.548 | both lower | True | 0.481, 0.455, 0.495 | 0.740, 0.622, 0.755 |
| 40 | f2_fb0 | rhopa | 1.272 | 1.484 | 1.725 | 1.169 | 0.903 | neither | False | 1.272, 1.204, 1.309 | 1.189, 1.041, 1.245 |
| 40 | f2_fb1 | rhop | 0.460 | 0.433 | 0.397 | 0.538 | 0.528 | both lower | True | 0.460, 0.438, 0.475 | 0.562, 0.507, 0.605 |
| 40 | f2_fb1 | rhopa | 1.216 | 1.146 | 1.050 | 0.887 | 0.870 | mixed (time only) | False | 1.216, 1.160, 1.256 | 0.902, 0.849, 0.997 |
| 44 | f14_fb0 | rhop | 0.078 | 0.161 | 0.259 | 0.168 | 0.052 | both lower | True | 0.078, 0.070, 0.078 | 0.169, 0.157, 0.168 |
| 44 | f14_fb0 | rhopa | 0.206 | 0.425 | 0.686 | 0.291 | 0.090 | both lower | True | 0.206, 0.185, 0.208 | 0.296, 0.229, 0.291 |
| 44 | f14_fb1 | rhop | 0.060 | 0.056 | 0.050 | 0.058 | 0.052 | both lower | True | 0.060, 0.057, 0.061 | 0.058, 0.066, 0.060 |
| 44 | f14_fb1 | rhopa | 0.159 | 0.148 | 0.133 | 0.101 | 0.090 | both lower | True | 0.159, 0.151, 0.161 | 0.102, 0.097, 0.103 |
| 44 | f2_fb0 | rhop | 0.442 | 0.483 | 0.530 | 0.718 | 0.595 | both lower | True | 0.459, 0.403, 0.442 | 0.752, 0.743, 0.718 |
| 44 | f2_fb0 | rhopa | 1.169 | 1.279 | 1.402 | 1.243 | 1.031 | neither | False | 1.214, 1.067, 1.169 | 1.319, 1.084, 1.243 |
| 44 | f2_fb1 | rhop | 0.424 | 0.379 | 0.321 | 0.608 | 0.601 | both lower | True | 0.441, 0.390, 0.424 | 0.650, 0.634, 0.608 |
| 44 | f2_fb1 | rhopa | 1.122 | 1.002 | 0.850 | 1.053 | 1.040 | neither | False | 1.167, 1.032, 1.122 | 1.141, 0.926, 1.053 |
| 48 | f14_fb0 | rhop | 0.053 | 0.104 | 0.165 | 0.127 | 0.043 | both lower | True | 0.054, 0.057, 0.053 | 0.103, 0.131, 0.124 |
| 48 | f14_fb0 | rhopa | 0.141 | 0.276 | 0.437 | 0.213 | 0.072 | both lower | True | 0.142, 0.150, 0.141 | 0.214, 0.206, 0.202 |
| 48 | f14_fb1 | rhop | 0.043 | 0.040 | 0.035 | 0.048 | 0.043 | both lower | True | 0.043, 0.045, 0.043 | 0.040, 0.048, 0.048 |
| 48 | f14_fb1 | rhopa | 0.115 | 0.105 | 0.092 | 0.081 | 0.073 | both lower | True | 0.113, 0.118, 0.115 | 0.082, 0.076, 0.078 |
| 48 | f2_fb0 | rhop | 0.598 | 0.544 | 0.478 | 0.490 | 0.410 | both lower | True | 0.598, 0.607, 0.598 | 0.397, 0.514, 0.505 |
| 48 | f2_fb0 | rhopa | 1.583 | 1.440 | 1.264 | 0.823 | 0.688 | mixed (time only) | False | 1.583, 1.607, 1.583 | 0.826, 0.810, 0.820 |
| 48 | f2_fb1 | rhop | 0.589 | 0.480 | 0.349 | 0.418 | 0.412 | both lower | True | 0.587, 0.595, 0.589 | 0.339, 0.435, 0.433 |
| 48 | f2_fb1 | rhopa | 1.558 | 1.271 | 0.923 | 0.703 | 0.693 | mixed (time only) | False | 1.554, 1.575, 1.558 | 0.705, 0.685, 0.703 |
| 52 | f14_fb0 | rhop | 0.038 | 0.066 | 0.100 | 0.082 | 0.034 | both lower | True | 0.038, 0.040, 0.036 | 0.038, 0.089, 0.075 |
| 52 | f14_fb0 | rhopa | 0.100 | 0.175 | 0.265 | 0.120 | 0.051 | both lower | True | 0.100, 0.107, 0.096 | 0.133, 0.115, 0.111 |
| 52 | f14_fb1 | rhop | 0.032 | 0.029 | 0.025 | 0.038 | 0.034 | both lower | True | 0.032, 0.034, 0.032 | 0.018, 0.040, 0.036 |
| 52 | f14_fb1 | rhopa | 0.084 | 0.076 | 0.067 | 0.056 | 0.051 | both lower | True | 0.084, 0.089, 0.083 | 0.062, 0.051, 0.054 |
| 52 | f2_fb0 | rhop | 0.578 | 0.492 | 0.388 | 0.400 | 0.356 | both lower | True | 0.579, 0.590, 0.574 | 0.186, 0.426, 0.400 |
| 52 | f2_fb0 | rhopa | 1.530 | 1.302 | 1.027 | 0.589 | 0.524 | mixed (time only) | False | 1.531, 1.561, 1.519 | 0.650, 0.551, 0.589 |
| 52 | f2_fb1 | rhop | 0.572 | 0.455 | 0.313 | 0.368 | 0.364 | both lower | True | 0.572, 0.583, 0.569 | 0.171, 0.382, 0.362 |
| 52 | f2_fb1 | rhopa | 1.513 | 1.203 | 0.829 | 0.542 | 0.536 | mixed (time only) | False | 1.514, 1.543, 1.506 | 0.600, 0.495, 0.534 |

## H4 - scaling

| arm | metric | slope | low | high | points |
|:--|:--|---:|---:|---:|---:|
| f14_fb0 | total | 1.134 | 1.111 | 1.157 | 12 |
| f14_fb0 | e2e | 1.114 | 1.073 | 1.157 | 12 |
| f14_fb1 | total | 1.149 | 1.131 | 1.165 | 12 |
| f14_fb1 | e2e | 1.177 | 1.159 | 1.193 | 12 |
| f2_fb0 | total | 1.601 | 1.586 | 1.617 | 12 |
| f2_fb0 | e2e | 1.270 | 1.249 | 1.291 | 12 |
| f2_fb1 | total | 1.613 | 1.599 | 1.629 | 12 |
| f2_fb1 | e2e | 1.315 | 1.293 | 1.331 | 12 |
| rhop | total | 1.500 | 1.498 | 1.503 | 12 |
| rhop | e2e | 1.581 | 1.480 | 1.749 | 12 |
| rhopa | total | 1.500 | 1.498 | 1.503 | 12 |
| rhopa | e2e | 1.530 | 1.494 | 1.565 | 12 |

## H5 - where the saving comes from

| nb | family | FB products | FB inversions | relation products | relation seconds | outside-wall seconds | wall | end-to-end | total | outside share of end-to-end (off) | (on) | FB share of inversions (off) |
|---:|:--|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | f14 | 0.225 | 0.000 | 1.000 | 1.006 | 0.073 | 1.004 | 0.376 | 0.816 | 0.651 | 0.114 | 0.857 |
| 40 | f2 | 0.208 | 0.000 | 1.000 | 0.993 | 0.072 | 1.003 | 0.801 | 0.960 | 0.219 | 0.019 | 0.538 |
| 40 | walk | 0.208 | 0.000 | 1.000 | 1.001 | 0.075 | 0.991 | 0.879 | 0.995 | 0.124 | 0.010 | 0.844 |
| 44 | f14 | 0.187 | 0.000 | 1.000 | 1.018 | 0.057 | 1.012 | 0.355 | 0.775 | 0.688 | 0.112 | 0.885 |
| 44 | f2 | 0.181 | 0.000 | 1.000 | 0.974 | 0.058 | 1.009 | 0.854 | 0.961 | 0.163 | 0.012 | 0.572 |
| 44 | walk | 0.181 | 0.000 | 1.000 | 0.993 | 0.064 | 1.005 | 0.987 | 0.999 | 0.018 | 0.001 | 0.876 |
| 48 | f14 | 0.191 | 0.000 | 1.000 | 1.012 | 0.060 | 1.008 | 0.385 | 0.795 | 0.662 | 0.103 | 0.877 |
| 48 | f2 | 0.185 | 0.000 | 1.000 | 1.009 | 0.064 | 1.008 | 0.853 | 0.982 | 0.164 | 0.012 | 0.527 |
| 52 | f14 | 0.271 | 0.000 | 1.000 | 1.008 | 0.085 | 1.008 | 0.466 | 0.837 | 0.577 | 0.116 | 0.853 |
| 52 | f2 | 0.266 | 0.000 | 1.000 | 1.028 | 0.080 | 1.018 | 0.907 | 0.989 | 0.114 | 0.011 | 0.462 |

### What remains after the flag, and what it costs (post-hoc, descriptive)

* **The relation stage is what is left.** With the flag on, the time outside the registered wall is 0.06, 0.15, 0.41 and 1.44 s at nb 40..52 for the order-14 arm (11 %, 11 %, 10 %, 12 % of its end-to-end seconds, H5).
  The rest is the registered wall: the relation stage takes 0.43, 1.16, 3.29 and 9.54 s (86, 85, 83 and 74 % of the end-to-end seconds), and at nb 52 the linear algebra already takes 1.94 s (15 %; 0.22 s at nb 48) and the factor-base stage 0.19 s.
  A further saving on the enumeration is bounded by those 10-12 %; the linear algebra is the next stage to watch as the size grows. `[pcc:unverified]`
* **The residual enumeration cost depends on the prime.** `field_ops.factor_base` products per `x` with the flag on, read off the f14 runs (post hoc; products / (2 · p), the plan's and the run's enumeration): 65, 74, 106 (nb 40), 72, 86, 87 (nb 44), 93, 87, 123 (nb 48), 130, 84, 126 (nb 52); and 229
  on the nb 48 pilot seed. They split by p mod 4: p ≡ 3 (mod 4): 65-93 (nine runs); p ≡ 1 (mod 4): 106, 123, 126, 130 and, on the pilot (p = 104161), 229. For p ≡ 3 the square root in `Fp::sqrt` is one exponentiation; for p ≡ 1 it is Tonelli-Shanks and, on every call, a search for a non-residue (for p = 104161 the least non-residue is 11). An op-count model written during the fact-check reproduced all 13 values to within 3-7 products per `x` and put about 108 of the pilot's 229 on the length of that search (the model is not archived). Counting is by group size, so the numbers are not a function of the 2-adic valuation alone (valuation 3 gives 126, below valuation 2's 130).
  Factor-base products against p have a log-log slope of 1.083 (flag off) and 1.131 (flag on) over the 12 runs (my computation, post hoc). A Cipolla root or per-enumeration constants would remove the p mod 4 effect; it is outside the PREREG and was not run. `[pcc:unverified]`
* **The saving shrinks with size.** The off arm's outside-wall share of the end-to-end time is 65 %, 69 %, 66 %, 58 % at nb 40..52 (H5): the relation stage grows faster than the enumeration (Θ(p log p) products), so the end-to-end on / off ratio goes from 0.35-0.38 at nb 40-48 to 0.47
  at nb 52 and the flag-on end-to-end slope (1.177) is above the flag-off one (1.114); the p mod 4 effect above feeds the on-arm slope (two of the three nb 52 primes are ≡ 1 mod 4, none at nb 44). No claim is made for sizes beyond nb 52. `[pcc:unverified]`

## Predictions

| prediction | value | registered | holds |
|:--|---:|:--|:--|
| P1_fb_inv_ratio_max_over_nb | 0.0003 | <= 0.01 | True |
| P2_fb_mul_ratio_nb52 | 0.2707 | [0.1, 0.3] | True |
| P3_total_ratio_nb52 | 0.8373 | [0.78, 0.92] | True |
| P4_S32_ratio_nb52 | 0.2512 | [0.15, 0.4] | True |
| P5_e2e_ratio_nb52 | 0.4663 | [0.4, 0.6] | True |
| P6_wall_ratio_nb52 | 1.0075 | [0.95, 1.05] | True |
| P7_every_pair_passes_E0 | True | all pairs | True |

## Replay (pass 2 of seed 2182053666; post hoc, descriptive)

PREREG.md freezes the replay pass but names no statistic for it; `profile_replay_check.py` was written after the tables were read, and no decision rule depends on it.

| nb | arm | repeat_ok | counts_equal | total p2/p1 | end-to-end p2/p1 | wall p2/p1 | relation s p2/p1 | differing keys |
|---:|:--|:--|:--|---:|---:|---:|---:|:--|
| 40 | f14_fb0 | True | True | 1.000 | 1.008 | 1.212 | 1.219 |  |
| 40 | f14_fb1 | True | True | 1.000 | 1.046 | 1.049 | 1.048 |  |
| 40 | f2_fb0 | True | True | 1.000 | 0.994 | 0.994 | 0.984 |  |
| 40 | f2_fb1 | True | True | 1.000 | 1.003 | 1.003 | 0.970 |  |
| 40 | rhop | True | True |  |  |  |  |  |
| 40 | rhopa | True | True |  |  |  |  |  |
| 40 | walk_fb0 | True | True | 1.000 | 1.023 | 1.013 | 1.004 |  |
| 40 | walk_fb1 | True | True | 1.000 | 1.002 | 1.001 | 0.985 |  |
| 44 | f14_fb0 | True | True | 1.000 | 1.099 | 1.125 | 1.130 |  |
| 44 | f14_fb1 | True | True | 1.000 | 1.043 | 1.049 | 1.053 |  |
| 44 | f2_fb0 | True | True | 1.000 | 1.046 | 1.055 | 1.047 |  |
| 44 | f2_fb1 | True | True | 1.000 | 0.993 | 0.992 | 1.062 |  |
| 44 | rhop | True | True |  |  |  |  |  |
| 44 | rhopa | True | True |  |  |  |  |  |
| 44 | walk_fb0 | True | True | 1.000 | 1.021 | 1.021 | 1.012 |  |
| 44 | walk_fb1 | True | True | 1.000 | 1.036 | 1.036 | 1.041 |  |
| 48 | f14_fb0 | True | True | 1.000 | 0.990 | 0.994 | 1.004 |  |
| 48 | f14_fb1 | True | True | 1.000 | 0.967 | 0.978 | 0.983 |  |
| 48 | f2_fb0 | True | True | 1.000 | 1.024 | 1.016 | 1.018 |  |
| 48 | f2_fb1 | True | True | 1.000 | 1.004 | 1.004 | 1.000 |  |
| 48 | rhop | True | True |  |  |  |  |  |
| 48 | rhopa | True | True |  |  |  |  |  |
| 52 | f14_fb0 | True | True | 1.000 | 0.974 | 0.903 | 0.911 |  |
| 52 | f14_fb1 | True | True | 1.000 | 0.964 | 0.974 | 0.983 |  |
| 52 | f2_fb0 | True | True | 1.000 | 1.029 | 1.031 | 1.048 |  |
| 52 | f2_fb1 | True | True | 1.000 | 0.986 | 0.987 | 1.002 |  |
| 52 | rhop | True | True |  |  |  |  |  |
| 52 | rhopa | True | True |  |  |  |  |  |

wall p2/p1 over 20 arms: min 0.903, median 1.009, max 1.212
end-to-end p2/p1 over 20 arms: min 0.964, median 1.006, max 1.099

## Disclosures

1. **Exploratory work before the PREREG** (PREREG "Disclosure of exploratory work"): one callgrind profile (seed 4242, nb 40, scratch), the predecessor's archived JSONs read for the factor-base shares, one scratch pair on seed 7 at nb 40
   and the unit test. The predictions are therefore not blind: the order-14 arm at nb 40 (profile, scratch pair), and P3 and P4 (nb 52), which were derived from the predecessor's archived nb 52 factor-base shares (other seeds). The measured seeds were not run before the PREREG.
2. **Unit test and lint:** `fast_places_match_the_generic_enumeration_and_stream` passes (11 primes 3-1009, genus 1-3, bounds 1 and 2, places, order and the next 8 draws of the stream equal); `cargo clippy --release --lib --tests`
   (re-run after the fact-check, `--message-format=json`) reports 35 distinct warnings in 15 files from the library targets, none in the four files this change touches, and stops with exit 101 on two errors in `tests/affine_registry_oracle.rs` (a missing `experiments/ic-affine-native-20261115/instances.json`, a file this change does not touch), so the other test targets were not checked. The count "26 findings in 17 files" of the PREREG (Disclosure 4 there) and of the first draft of this README could not be reproduced and is withdrawn (Amendment 2).
3. **Order of events** (git commit order, not a trusted timestamp): code `940bd475` (04:5x), PREREG `6434c7cb` (04:52:53), resume note and bench record `c374aceb` (04:56:26), pilot, then the measured stage from about 05:04; the
   bench record's own commit `869ce9af` (05:04:35) and its push ran during the first minutes of the measured stage (a few seconds of CPU on the same host; host.log load never above 1.09, no cell was repeated or set aside).
4. **Pilot** (seed 236871456, nb 40, 48, 52, 20 runs, harness check): the gate and the summarizer ran on real output; E0 held in all 7 pairs run (nb 44 was not part of the pilot); no pilot value is in a verdict. The pilot's one oddity (factor-base
   products with the flag at nb 48: 229 per x) is explained post hoc above. Raw pilot JSONs are in the archive.
5. **The launch command's busy-guard failed** (`pgrep` given two patterns exited with a usage error before the pilot, and the one before the measured stage listed no process): the "nothing else runs" precondition rests on the preceding build having
   finished and on the host log (single 4-core container, load 0.61 at the start of the measured stage, one `ca-ic` at a time).
6. **"Off" is the comb-on engine** (`--restart-comb 8`, the predecessor's window), because the comb is merged but off in the code's default. The ratios here are not the flag's effect on the default configuration; the joint comb-and-flag
   effect against the pre-comb default was not run.
7. **The registered wall excludes the enumeration.** `factor_base.seconds` starts after `build_factor_base` returns and the plan's count of places runs before it (Disclosure 13 of the predecessor). Every wall ratio of the predecessor studies is therefore unchanged by this result; the
   lever acts on `total`, `S_w` and `seconds_total`, which is why H1 uses `total` and end-to-end seconds and reports the wall (1.016, 0.994, 1.011, 0.999 for the order-14 arm).
8. **The walk at nb 44 and the A/A spread.** The rule's claim holds there on 2 of 3 seeds, but the effect (end-to-end 0.984) is smaller than the replay's A/A spread (0.964-1.099 over 20 arms); count-based `total` is 0.1 % lower in every seed.
9. **Model seconds are noisy** (`rho.prediction.predicted_seconds` is a 64-addition timing: `rhop` at nb 52 gives 729.85, 337.34, 340.07 s over the three seeds, a 2.2× spread, and the replay's two runs of `rhopa` at nb 48 give 48.95 and 81.91 s; per-seed end-to-end / `rhop` at nb 52 for the flag-off order-14 arm is 0.038, 0.089, 0.075), so end-to-end / model columns carry that noise; total / model does not.
10. **Post-hoc material:** the replay statistic, the products-per-x table, its split by p mod 4 and the log-log slopes of the factor-base products, the reading of the H4 slope gap and of the Θ(p log p) cost, the "what remains" shares, the P2 reading by ratio of medians, and the walk-44 remark above. None is in a decision rule.
11. **No S3:** the credentials of this session are invalid (the `artifacts`, `store` and `records` checks fail on main too), so the raw archive is committed (`profile-runs.tar.gz`, its sha256 in the bench record) and no object was uploaded.
12. **No novelty claim:** the research-kb server was unreachable from this session; Euler's criterion and Tonelli-Shanks are textbook (PREREG, "Prior art").
13. **Scope:** `y² = c(x⁷ + a)` at nb 40-52, one host, three seeds; degree ≥ 2 places, `h ≠ 0`, characteristic 2 and extension base fields keep the generic path; no asymptotic claim.

14. **PREREG edits after the outcome:** four lines of `PREREG.md` gained a trailing `[pcc:unverified]` so that the prose lint passes (Amendment 1 there; a `diff` against `6434c7cb` shows only those four appended tags and the amendment itself). After the independent fact-check, Amendment 2 (an erratum, appended, no frozen line edited) corrects four statements of the PREREG text: the predecessor's factor-base share of `total` at nb 52 was quoted as "18-23 %" and is 18.4-21.3 % of `total` (19.5-22.4 % of `field_ops.index_calculus.mul`); the cost of the stage is Θ(p log p), not O(p); the clippy count; and the four places where the summarizer is looser than the PREREG text (Disclosure 17). No rule, prediction or outcome wording changes.
15. **What the unit test does not cover** (fact-check): no exhaustive (c, u) check (u = 0 and u² = c are met only by chance in the sampled stream; the fact-check's independent port of the generic root finder agrees for every odd prime below 260, every c and every u, 6,336 (p, c) cases, and is not archived); no p above 1009 and none at or above 2^32; no p with v₂(p − 1) of 3 or 5; only `HyperellipticCurve::random` curves, not the `x⁷ + a` family; no test that the fallback (h ≠ 0, characteristic 2, extension fields, flag on) takes the generic path; no test of the plan's `counted_places` or of the plumbing in `run_with` and `inspect`, which are covered by E0 on the real runs only.
16. **Independent fact-check of this directory** by a separate agent (model output, not a person): the tables, 132 JSONs, seeds, run order, gates, E0 on 47 pairs, the 12 bench-record metrics and the Rust identity argument agree; the discrepancies it found are corrected here (the T1 outside column and the "median run" sentence, the model-seconds spread, the P2 reading, the products-per-x explanation, the ± fold and S_8 wording, the blindness wording, the H4 reading and the O(p) wording, the "no amendment" statement, the ± fold's matched model, the walk-44 status in the PDF, the replay script's usage line, the clippy count).
17. **The summarizer is looser than the PREREG in four places, none active here** (0 of 132 runs fail the gate, 0 pairs failed E0): `walk_threads` missing is accepted (PREREG: equal to 1); `fast_places` missing counts as false; a `group.n` or `planted_k` mismatch is logged but does not drop the cell (PREREG: FAILED); and E0 gates the H1 `claim` only, not `improves`, `robust`, H2 or H3 (PREREG: a failed pair contributes nothing to any improvement verdict).
18. **Records and archive:** the executable's sha256 (`9878125a…`, above) is in this README only; the PREREG says it is recorded in the bench record, and it is not. Nine measured JSONs (nb 40 seed 1, all 8 arms, and the first run of seed 2) carry `software.git_commit` `c374aceb` with `git_dirty` true; the other 103 carry `869ce9af` (clean), the commit boundary of Disclosure 3 (`binary_blake3` is the same in all 132). The runner writes `$f.err` per run; all were empty and none was archived (the predecessor archived them).
19. **Bench-record reference:** the closed record `20261208T0456Z-hec-profile-fastplaces.json` tags the ± fold's end-to-end metrics against `rhopa` as `matched_rho`; the ± fold's like-for-like model is `rhop` (H3 above). A closed record cannot be re-closed, so the correction is stated here.
20. **Deviations of the verdict table from the PREREG outcome wording:** the ± fold and walk rows omit "the registered wall unchanged; rho gap stated" and "by the lever"; the walk nb 44 row is downgraded to "rests on the deterministic count" (more conservative than the rule's claim); `tables.md` still prints `claim True` for it, and `report.pdf` now carries the same A/A caveat (it said "10 of 10 H1 claims" without one in the first draft).

## Reproduce

```
cd suite && cargo build --release --bin ca-ic        # tree of commit 940bd475 (sha256 above)
export BENCHREC=benchmarks/records/20261208T0456Z-hec-profile-fastplaces.json
bash docs/highgenus/evidence/hec-profile-20261208/profile_ab.sh OUT/measured   # serial, nothing else running, about 50 minutes
python3 -I docs/highgenus/evidence/hec-profile-20261208/profile_summary.py measured OUT/measured --json summary.json --md tables.md   # add --as-frozen for the literal manifest seeds
python3 -I docs/highgenus/evidence/hec-profile-20261208/profile_replay_check.py OUT/measured --json replay.json --md replay.md
python3 -I docs/highgenus/evidence/hec-profile-20261208/make_visuals.py summary.json replay.json profile-chart.svg report.pdf
```

## Files

`PREREG.md` (frozen), `profile_ab.sh` (runner), `profile_summary.py` (gate, rules, tables), `profile_replay_check.py` (post hoc), `make_visuals.py`, `summary.json`, `summary_as_frozen.json` (identical here: no pair was dropped), `tables.md`,
`tables_as_frozen.md`, `replay.json`, `replay.md`, `profile-chart.svg`, `report.pdf`, `profile-runs.tar.gz` (raw run JSONs, pilot and measured, runs.tsv and host.log).
