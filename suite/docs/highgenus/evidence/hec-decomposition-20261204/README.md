# Genus-3 point decomposition vs the walk baseline and rho: measured A/B (2026-12-07)

PR #2335. Pre-registered in [`PREREG-addendum.md`](PREREG-addendum.md) (decision rules D1-D5 frozen
2026-12-05; Amendments 1, 1a, 1b, 1c all dated and pushed before any measured seed was run).
`[pcc:unverified]`: within-engine measurement on one shared cloud container (isolation unstated),
3 seeds per cell, one curve family. Every one of the 240 runs is known-answer and verified.

## Verdict (wording fixed by the addendum's outcome table)

| rule | outcome | wording |
|---|---|---|
| **D2**, Arm 2 vs walk | **holds at nb 42 and nb 44**; does not hold at nb 34-40 | **Measured improvement over the walk baseline at nb 42 and nb 44.** Arm 2 is lower than the walk in total counted products and in wall time in 3 of 3 seeds at both sizes (total 0.18x and 0.15x, wall 0.53x and 0.55x of the walk). Rho gap at nb 44: 2.3x the matched-rho model (see D3, D5). |
| **D1**, Arm 1 vs walk | does not hold at any size | Measured negative: plain decomposition never beats the walk (total 1.8-13.7x, wall 2.7-11.4x of the walk). |
| **D3**, Arm 2 vs rho at nb 44 | **fails** | **Measured negative for the sub-rho claim at the sizes measured.** Arm 2's median total at nb 44 is 4.10e9 against the rho model's 1.79e9 (2.28x). |
| **D4**, scaling | **fails** | The measured scaling does not support the 4/3 exponent at these sizes: slope 1.66 (95% bootstrap 1.64-1.68) against realized q; 1.57 (1.54-1.60) against the literal `q = 2^(nb/3)`. The bound for support was 1.40. |
| **D5**, gap to rho | reported for every cell (table below) | Arm 2 / rho model: 1.83, 1.70, 1.57, 1.63, 2.37, 2.32 at nb 34..44. The gap **widens** from nb 40 to nb 42. |

The improvement is real against the baseline as it stands, and it is a **crossover**, not a uniform
gain: below nb 42 the walk is faster in wall time by 1.5x to 4.8x. What the data show about the
crossover: the walk's linear algebra is 98.7-99.2% of its counted products at nb 42 and 44 and its LA
count jumps 9.8x from nb 40 (1.2e9) to nb 42 (1.2e10); Arm 2's LA is 12x and 28x smaller than the
walk's there (1.0e9 and 9.6e8 against 1.2e10 and 2.7e10) at the price of more collection products
(1.2e9 and 3.1e9 F_q products against 1.4e8 and 2.3e8). Arm 2 does **not** avoid linear algebra: it is
45% of its total at nb 42 and 24% at nb 44. An earlier draft of this README, the PR body and the
report PDF attributed the crossover to "the walk's dense core, which Arm 2's sparse system avoids".
That is not supported: at nb 42 and 44 the walk's solver is the structured elimination with a
Wiedemann finish and **no dense core** (0 x 0), the same solver as Arm 2's; the dense core (up to
1740 x 1381 at nb 40) exists only at nb 36-40. The 9.8x jump coincides with that solver switch. The
cause of the walk's LA growth is not isolated here.

![chart](ab-chart.svg)

## What was measured

Instances: `ca-ic hec run <arm flags> --model hyperelliptic --genus 3 --source jacobi --n-bits nb,56 --seed <seed> --no-fold --fb-cap 400000 --force --max-seconds 3600`
(y^2 = x^7 + a over F_q, nb a lower bound on the group-order bits; q = 4649, 8219, 10739, 16787,
26783, 42323 at nb 34..44), single thread. Arms, identical instance per (nb, seed) (gate: same
`group.n` and `planted_k` across arms, `walk_threads == 1`, both passed in every cell):

- **walk**: `--relations walk`, the current baseline (engine-chosen bound).
- **Arm 1**: `--relations decomposition`, all degree-1 places in the factor base, iterative Wiedemann.
- **Arm 2**: `--relations decomposition --decomp-fb-alpha A --large-primes L`, a reduced base of about
  q^A places plus L large primes, structured elimination. **A and L are chosen by the pilot** on pilot
  seed 2774241562 only (argmin of total; the measured seeds never choose): `a0.8 L2` at nb 34-40,
  `a0.75 L2` at nb 42, `a0.7 L2` at nb 44. At nb 34-40 the chosen alpha sits on the extended grid edge
  (Amendment 1c), which is conservative against Arm 2.
- **rho**: `hec rho` on the same instance.

Seeds (study `hec-decomp-20261207`, master `0x7a3e91c4d2058b6f`): measured 1418524227, 3428638714,
1486694171; pilot 2774241562. Arm order within a cell is the SHA-256 hash order in the addendum.
Binary: `suite/target/release/ca-ic`, SHA-256 `2235fcfcaf0a1359...3b01` (full value in `ab-runs.tar.gz`,
`ca-ic.sha256`), built from sources last changed in `4fb98461`. Runner: [`decomp_ab.sh`](decomp_ab.sh).
Summarizer applying the frozen rules: [`decomp_ab_summary.py`](decomp_ab_summary.py). Tables and chart
below are produced from the raw JSON by [`make_tables.py`](make_tables.py) and
[`make_chart.py`](make_chart.py) (presentation only, no decision logic).

Metrics (Amendment 1): **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul`;
**wall** = `factor_base.seconds + relations.seconds + linear_algebra.seconds`; **rho model** =
`rho.prediction.expected_group_ops x field_ops.c_j.add_mul` (the idealised sqrt(pi N/2)/sqrt 2 walk,
primary, the one D3 reads); **rho measured** = the `hec rho` run's own `field_ops.mul` (secondary).
Inversions are reported separately and are not converted into products.

## Results (median over 3 measured seeds; ratios are medians of per-seed ratios)

Two readings of a ratio are possible and both are shown where they differ: the median of the three
per-seed ratios (used in the verdict tables) and the ratio of the two medians. For the wall ratio
Arm 2 / walk they are 1.50 against 1.40 at nb 34 and 0.55 against 0.60 at nb 44 (47.9 s / 79.7 s);
D2 holds at nb 42 and 44 and fails at nb 34-40 under either.

| nb | q (median) | walk total | Arm 2 total | Arm 2/walk | walk wall s | Arm 2 wall s | Arm 2/walk wall | rho model | Arm 2/rho model | rho measured mul | Arm 2/rho measured |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 34 | 4649 | 4.58e+07 | 1.12e+08 | 2.50 | 1.4 | 1.9 | 1.50 | 6.42e+07 | 1.83 | 1.28e+08 | 0.88 |
| 36 | 8219 | 1.77e+08 | 2.41e+08 | 1.28 | 1.4 | 5.2 | 3.68 | 1.24e+08 | 1.70 | 2.56e+08 | 1.05 |
| 38 | 10739 | 3.92e+08 | 3.65e+08 | 0.93 | 2.3 | 8.6 | 3.76 | 2.32e+08 | 1.57 | 5.32e+08 | 0.64 |
| 40 | 16787 | 1.28e+09 | 7.28e+08 | 0.58 | 4.0 | 19.1 | 4.82 | 4.52e+08 | 1.63 | 1.19e+09 | 0.63 |
| 42 | 26783 | 1.19e+10 | 2.17e+09 | 0.18 | 35.7 | 18.9 | 0.53 | 9.16e+08 | 2.37 | 3.71e+09 | 0.60 |
| 44 | 42323 | 2.68e+10 | 4.1e+09 | 0.15 | 79.7 | 47.9 | 0.55 | 1.79e+09 | 2.32 | 1.12e+10 | 0.39 |

Arm 2 is the pilot-chosen configuration. D3 uses the ratio of medians at nb 44 (4.10e9 / 1.79e9 =
2.28); the table's 2.32 is the median of the three per-seed ratios.

### D2 per seed (the rule needs median **and** at least 2 of 3 seeds, both total and wall)

| nb | seed | walk total | Arm 2 total | ratio | walk wall s | Arm 2 wall s | ratio | both lower |
|---:|---:|---:|---:|---:|---:|---:|---:|:--:|
| 34 | 1418524227 | 4.9e+07 | 1.22e+08 | 2.50 | 1.4 | 1.9 | 1.32 | no |
| 34 | 1486694171 | 4.58e+07 | 1.12e+08 | 2.45 | 1.4 | 2.1 | 1.50 | no |
| 34 | 3428638714 | 4.18e+07 | 1.06e+08 | 2.54 | 1.2 | 1.9 | 1.63 | no |
| 36 | 1418524227 | 1.77e+08 | 2.41e+08 | 1.36 | 1.9 | 5.2 | 2.77 | no |
| 36 | 1486694171 | 2.26e+08 | 2.68e+08 | 1.19 | 1.4 | 5.6 | 3.91 | no |
| 36 | 3428638714 | 1.63e+08 | 2.1e+08 | 1.28 | 1.0 | 3.7 | 3.68 | no |
| 38 | 1418524227 | 4.87e+08 | 3.81e+08 | 0.78 | 1.6 | 8.7 | 5.48 | no |
| 38 | 1486694171 | 3.23e+08 | 3.43e+08 | 1.06 | 2.4 | 7.8 | 3.18 | no |
| 38 | 3428638714 | 3.92e+08 | 3.65e+08 | 0.93 | 2.3 | 8.6 | 3.76 | no |
| 40 | 1418524227 | 1.24e+09 | 7.17e+08 | 0.58 | 4.0 | 19.1 | 4.82 | no |
| 40 | 1486694171 | 1.51e+09 | 7.28e+08 | 0.48 | 3.3 | 18.3 | 5.56 | no |
| 40 | 3428638714 | 1.28e+09 | 7.44e+08 | 0.58 | 4.7 | 20.5 | 4.37 | no |
| 42 | 1418524227 | 1.21e+10 | 2.21e+09 | 0.18 | 35.7 | 19.8 | 0.55 | yes |
| 42 | 1486694171 | 1.09e+10 | 2.11e+09 | 0.19 | 35.9 | 18.9 | 0.53 | yes |
| 42 | 3428638714 | 1.19e+10 | 2.17e+09 | 0.18 | 35.6 | 18.9 | 0.53 | yes |
| 44 | 1418524227 | 2.68e+10 | 4.07e+09 | 0.15 | 79.7 | 44.1 | 0.55 | yes |
| 44 | 1486694171 | 2.68e+10 | 4.1e+09 | 0.15 | 77.9 | 47.9 | 0.61 | yes |
| 44 | 3428638714 | 2.94e+10 | 4.35e+09 | 0.15 | 90.4 | 48.6 | 0.54 | yes |

### Matched rho, both ways, and inversions

| nb | rho measured / model group ops, per seed | rho model wall s (predicted) | rho measured wall s | Arm 2 wall s | rho inv (measured) | Arm 2 inv |
|---:|---|---:|---:|---:|---:|---:|
| 34 | 2.75, 1.97, 0.92 | 0.9 | 1.7 | 1.9 | 6.02e+06 | 6.44e+06 |
| 36 | 1.84, 1.56, 3.42 | 1.7 | 3.6 | 5.2 | 1.2e+07 | 1.22e+07 |
| 38 | 2.55, 2.39, 1.80 | 3.4 | 7.5 | 8.6 | 2.5e+07 | 1.83e+07 |
| 40 | 2.16, 7.02, 2.61 | 6.5 | 16.5 | 19.1 | 5.59e+07 | 2.9e+07 |
| 42 | 3.97, 6.89, 1.91 | 12.2 | 54.1 | 18.9 | 1.74e+08 | 6.57e+07 |
| 44 | 5.73, 7.16, 5.97 | 26.8 | 166.4 | 47.9 | 5.28e+08 | 1.54e+08 |

Read this table before reading the last column of the first. The measured reference rho
(`pollard_rho_classes`, documented in its own header as "a reference solver ... not the tuned"
one) runs **1.8x to 6.0x the group operations of the idealised model** (per-size medians 2.0, 1.8, 2.4,
2.6, 4.0, 6.0 at nb 34..44; per seed 0.9 to 7.2), and the overhead rises with nb. Against that measured rho,
Arm 2 is lower in counted products at the median of per-seed ratios at every size except nb 36
(0.88, 1.05, 0.64, 0.63, 0.60, 0.39 at nb 34..44; the ratio of medians at nb 36 is 0.94), but per cell
it is above measured rho in 4 of 18 (nb 34 seed 3428638714, nb 36 seeds 1418524227 and 1486694171,
nb 42 seed 3428638714), because a single measured rho walk is noisy. It is lower in wall time at
nb 42 and 44 (18.9 s against 54.1 s, 47.9 s against 166.4 s). **That is not a sub-rho claim**:
D3 was frozen on the model because a single measured walk is noisy and, as shown here, this
implementation is untuned; against the model, which a tuned rho approaches, Arm 2 is 2.3x higher in
products and 1.5x to 1.8x higher in wall time (12.2 s and 26.8 s predicted). The cause of the
measured rho's overhead is **not diagnosed**. A candidate, not verified: fruitless cycles longer than
two steps are not escaped and a trapped walk runs to `max_walk_len = 20 * 2^dp_bits` before it
restarts. Tuning or replacing the reference rho is a separate piece of work and would move only the
secondary column.

## Controls and gates

- Every seed of every reported cell has `index_calculus.verified == true` (240 of 240 runs
  verified, 0 non-zero exits, no cell FAILED or not measured).
- Paired-instance and single-thread gates pass in all 18 (nb, seed) cells.
- Replay: all 60 pass-2 runs (every cell of measured seed 1418524227) match pass 1 in every
  deterministic field (recovered log, relation counts, LA and field-op counts).
- A/A timing control: wall of pass 2 over pass 1 has median 0.984 and range 0.82 to 1.13 over 54
  paired runs (the rho runs are excluded), so single-run wall differences below about 20% are
  inside the noise. The D2 wall ratios at nb 42 and 44 (0.53 and 0.55) are far outside it.

## Disclosures (read before citing a number)

1. **Mixed unit.** A counted "product" is one F_q product (16-bit fields) in the factor-base and
   relation phases and one Z/N multiplication (47-bit modulus) in the linear algebra. They cost
   different wall time; that is why wall is reported beside every total and why D2 needs both lower.
   At nb 34-40 Arm 2 has the lower total at nb 38 and 40 (0.93x, 0.58x) but loses on wall
   (3.8x, 4.8x), so those sizes are **not** an improvement under D2.
2. **D4 q definition.** The addendum text says `q = 2^(nb/3)`; the frozen summarizer fitted the
   realized field size of each run. Both are reported above. The verdict is the same: neither upper
   end is at or below 1.40. For context (descriptive, not a rule), the same fit gives the rho model
   1.55 (1.50-1.65) and Arm 1 1.98 (1.96-2.01, matching Gaudry's q^2), and the walk 2.99. Over nb 40-44
   only, the pilot-chosen Arm 2's slope is 1.88. The headline 1.66 depends on the pilot's alpha path
   (0.8 at nb 34-40, 0.75 at nb 42, 0.7 at nb 44), not on one configuration. Fixed-alpha slopes of the
   same data (L = 2, realized q, 95% bootstrap), descriptive and not a rule: over nb 34-44 alpha 0.6:
   1.46 (1.44-1.48), 0.667: 1.42 (1.41-1.44), 0.7: 1.44 (1.43-1.46), 0.75: 1.57 (1.54-1.59), 0.8: 1.81
   (1.79-1.83); over nb 40-44, 1.49, 1.51, 1.57, 1.84 and 2.21. D4 as frozen is judged on the
   pilot-chosen configuration and still fails (every upper end above 1.40), but a fixed alpha of
   0.6-0.7 grows more slowly over this range than the rho model's 1.55, at a larger constant (at nb 44
   the median totals are 8.1e9, 4.8e9, 4.1e9, 4.1e9 and 5.6e9 for alpha 0.6, 0.667, 0.7, 0.75 and
   0.8). That slope is a statement about nb 34-44 only.
3. **Pilot criterion versus wall.** The pilot chooses by total, as frozen. The measured seeds also ran
   the other alpha values, and post hoc the wall-minimising alpha differs from the pilot's total-minimising choice at nb 36-44 (no
   configuration beats the walk's wall time at nb 40 or below): at nb 44,
   `a0.8 L2` has median wall 30.8 s (0.39x the walk, 1.15x the rho model's 26.8 s predicted) and
   `a0.75 L2` 34.4 s, against 47.9 s for the pilot-chosen `a0.7 L2`; at nb 42, `a0.8 L2` 17.0 s against
   18.9 s. That selection was made on the measured seeds, so it is **optimistically biased** and is
   **not** a verdict; it is the lead for the next pre-registered run (fresh seeds, pilot choosing by
   wall).
4. **Summarizer edit.** `decomp_ab_summary.py` gained an `incomplete` cell status after it crashed on
   a partially filled grid mid-run. No decision rule changed and the final grid has no incomplete
   cell. A later edit (same file and `make_tables.py`, `make_chart.py`) makes them find the run JSON next to
   `runs.tsv` when its recorded absolute path no longer exists, so the archive reproduces the tables;
   re-running the frozen summarizer on the extracted archive gives identical verdicts, gates, D3, D4 and
   tables. I also looked at the nb 34-38 cells while the grid was running and made no protocol change.
5. **Baseline.** The walk is the engine's default `--relations walk` with its automatic bound. The
   earlier LA study (#2259/#2260) and weight-cap study (#2262/#2264) both found no walk-side lever.
   No tuned walk was run here.
6. **Scope.** One family (`jacobi`, y^2 = x^7 + a), 3 seeds per cell, sizes up to nb 44 (47-bit
   groups), single thread, one shared container. Nothing here transfers to other families or to
   larger sizes without its own run.
7. **Not run (budget).** The one-large-prime configurations (`L = 1`) were measured at nb 34-40 only and
   were **not run** at nb 42 and 44 (Amendment 1c, item 2); they were 5-10x worse than `L = 2` at every
   size where both ran, so this says nothing about them at nb 42 and 44. The pilot had four timeouts
   (exit 124, the 600 s pilot-stage limit of Amendment 1b), all `L = 1` at nb 42 and 44. The factor-base cap
   `--fb-cap 400000` never binds (the largest base is 43316 places).
8. **Timing of the amendments.** GitHub push times for the branch: Amendment 1b `f47da75d` at 01:53:49Z,
   Amendment 1c `ed363ed3` at 03:06:03Z, the first measured run started at 03:09:42Z (bench record),
   and the commit that recorded the grid in flight was pushed at 03:10:03Z. The frozen addendum
   itself was pushed on 2026-12-05. (Commit dates in this PR were rewritten by a cherry-pick; the push
   times above come from the repository's activity log.)
9. **Storage.** Raw runs are in [`ab-runs.tar.gz`](ab-runs.tar.gz) in Git (S3 upload needs AWS
   credentials this session does not have; `benchrec.py upload` records it when they exist). The
   `.err` files were empty and are not included.

## What this changes and what it does not

The two earlier studies on this engine (#2259/#2260 and #2262/#2264) were measured negatives; this is a
measured improvement over the baseline: Arm 2 solves nb 42 and 44 in 0.53x and 0.55x of the walk's wall time and 0.18x and
0.15x of its counted products. The distance remaining to the matched rho is **2.3x in products** at
nb 44 (model), **1.8x in wall time** against the model's 26.8 s, and it grew from about 1.6x at nb 38-40
to 2.3-2.4x at nb 42-44. The measured Arm 2 exponent (1.57-1.66) is not below the rho model's
(1.48-1.55) at these sizes.

Next, each needing its own pre-registration: (a) a wall-based pilot and a fresh-seed A/B at nb 42, 44,
46 and 48 around alpha 0.75-0.85 (disclosure 3); (b) collection speed, since F_q products in
collection are 56-93% of Arm 2's counted cost (per-size medians; per seed 55-93%) and are single-threaded; (c) the remaining deck items
(plane-quartic Diem line relations, GHS covers, cover-and-decomposition over F_(q^6)).

## Reproduce

```sh
cd suite && cargo build --release --bin ca-ic
# pilot: SEEDS=2774241562 REPLAY_SEEDS= ARMS="..." bash docs/highgenus/evidence/hec-decomposition-20261204/decomp_ab.sh <out>/pilot
# measured: the two invocations in run_measured.sh (inside ab-runs.tar.gz), then
# (or: tar xzf ab-runs.tar.gz -C <dir> and use <dir>/measured, <dir>/pilot; <dir> is the second argument below)
python3 -I docs/highgenus/evidence/hec-decomposition-20261204/decomp_ab_summary.py <out>/measured --pilot <out>/pilot --json summary.json
python3 -I docs/highgenus/evidence/hec-decomposition-20261204/make_tables.py <out> tables.md
python3 -I docs/highgenus/evidence/hec-decomposition-20261204/make_chart.py <out> ab-chart.svg
python3 -I docs/highgenus/evidence/hec-decomposition-20261204/make_report.py tables.md report.pdf   # needs reportlab
```

Record: `benchmarks/records/20261207T0133Z-hec-decomposition-ab.json`.
