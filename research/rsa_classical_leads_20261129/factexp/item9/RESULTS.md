# FACTEXP item 9: S3 control panel at sieve-dominated sizes (150, 180, 210 bits)

**Local development check, not a benchmark record, [pcc:unverified].** No S3 store, no benchrec
record, no replay certificate, no validator report, no matched-rho reference, no host isolation.
**No claim was screened and no S1-S4 verdict is given.** This amends the control arm of
`../../LEAD-2-FACTEXP-exponent-claim-screen.md` ("Deviations and amendments", red-team finding 8);
no preregistered threshold of the card was moved. Prior run: `../RESULTS.md` (60-120 bits, slope
0.025, "not usable").

## Setup (all frozen in `seeds.json` before `instances.json` and `results.jsonl` existed)

- Binary: `cargo build --release --bin crax` in `suite/` (exit 0, 3 min 7 s). SHA-256
  `abb4eab7da132e78fc109d46fa52b6579ac58e047bfd531d890ac1b35160c4bd`. Git HEAD
  `bb3c2220f06a4dd77596d4250fa1693865e4d9e0`. **The tree was dirty**: `git diff HEAD -- suite/src
  suite/Cargo.toml suite/Cargo.lock` has SHA-256 `0613147c...e450` (another agent's `lattice.rs` edit,
  mtime before the build; not in the `qs` or `gnfs` code path, but it is in the binary). Runs used a byte copy
  of the binary (so a concurrent rebuild in the shared `target/` could not change it); the copy was hashed at
  the start of every run and is recorded in every row (`binary_sha256`, `git_head`,
  `suite_diff_vs_head_sha256`, `suite_dirty`): one value of each across all 96 rows. This SHA differs from the
  previous run's binary (`9507b94b...`), which was a different build.
- PRNG and streams: Python `random.Random` (MT19937), seed = first 64 bits of SHA-256 of
  `"20261129:<stream>"`. Instance streams `factexp/item9/<bits>/<replicate>`; `.../qs` is the `--seed` for
  `crax qs` (same value in both passes); `.../gnfs` is recorded but unused (`crax gnfs` has no `--seed` flag);
  `factexp/item9/schedule`, `factexp/item9/bootstrap`. No `<claim-id>` component (no claim).
- Instances: 8 seeded semiprimes per size, p and q of equal bit length (75, 90, 105 bits, top two bits set,
  Miller-Rabin with 12 fixed + 8 seeded bases), n of exactly 150, 180, 210 bits (46, 55, 64 decimal digits).
  Every factorisation was verified by `f*c == n`, `1<f<n`, `{f,c} == {p,q}` (96/96 true).
- Order: replicate-major blocks, replicate order shuffled by the schedule stream; sizes ascending in even
  blocks, descending in odd blocks (150 180 210 | 210 180 150 | ...: ABBA across sizes). Pass 2 is the
  **A/A arm**: same binary copy, same instances, same seeds, the pass-1 sequence reversed. Passes ran serially,
  `--threads 1`, `qs` first (12 min) then `gnfs` (75 min). Interpretation note: "ABBA across sizes" was read
  this way; it is not ABBA per cell.
- Per run: wall (`perf_counter` around the child), CPU user+sys (`RUSAGE_CHILDREN` delta), `/proc/loadavg`
  (1, 5, 15 min) at start and end, exit code, `crax`'s own `total_seconds`. Cap 1200 s per run, 4 h total
  budget (never approached; last row at 1.25 h). `--force` retry rule: never triggered. `crax qs` accepts to about
  75 digits and `crax gnfs` to about 65 digits (message printed by `crax`), and 210 bits is 64 digits, so
  neither arm refused any cell.
- Fit: least squares of log2(wall s) on bits, per pass and per arm (24 points); 95 % interval from 2000
  bootstrap resamples stratified by size over the 8 replicates, seed stream `factexp/item9/bootstrap`.
  Analyst not masked to arm labels (no claim arm exists).
- Frozen criterion (in `seeds.json`, `criteria_frozen_before_run`): the control is usable if the measured wall
  slope, in each pass, lies within 20 % of the L_N[1/2, 1] local slope at 180 bits,
  s = (ln ln N + 1) / (2 sqrt(ln N ln ln N)) = 0.11872 log2(s)/bit, i.e. in [0.09497, 0.14246].

## Reference slopes (log2 L per bit, arithmetic from the formula)

| bits | L_N[1/2,1] local | L_N[1/3,(64/9)^(1/3)] local |
|--:|--:|--:|
| 120 | 0.14135 | |
| 150 | 0.12843 | 0.11545 |
| 180 | 0.11872 | 0.10370 |
| 210 | 0.11106 | 0.09469 |
| secant 150..210 | 0.11906 | |

## Results (local development check, [pcc:unverified])

All 96 runs (48 `qs`, 48 `gnfs`): exit 0, status ok, verified by multiplication; 0 refusals, 0 timeouts.

Fitted wall slope, log2(wall s) per bit, with 2000-resample bootstrap 95 % interval:

| arm | pass | slope | 95 % interval | intercept | ratio to L[1/2,1] at 180 | within 20 % | CI inside window |
|:--|:--|--:|:--|--:|--:|:--|:--|
| crax qs | 1 | 0.0996 | [0.0971, 0.1021] | -17.20 | 0.839 | yes | yes |
| crax qs | 2 (A/A) | 0.1009 | [0.0979, 0.1037] | -17.42 | 0.850 | yes | yes |
| crax gnfs | 1 | 0.1072 | [0.1033, 0.1115] | -14.99 | 0.903 | yes | yes |
| crax gnfs | 2 (A/A) | 0.1078 | [0.1038, 0.1121] | -15.06 | 0.908 | yes | yes |

CPU-time slopes agree to within 0.0004 (qs 0.0998 / 0.1008; gnfs 0.1073 / 0.1080; `analysis.json`).
Window: [0.0950, 0.1425]. Pass 1 and pass 2 intervals overlap for both arms.

**Answer to the card's criterion.** Against the frozen reference (L_N[1/2,1] local slope at 180 bits),
the `qs` control slope is within 20 % in both passes (0.84 and 0.85 of the reference, 5 percentage points
above the lower edge of the window) and the `gnfs` slope too (0.90 and 0.91). So at 150-210 bits the control
arms satisfy the criterion that 60-120 bits did not (0.025 against 0.141, about 0.18 of it). Things this
does not establish:

- Against the local slope at 150 bits (0.1284) the `qs` ratio is 0.776 (outside 20 %); against 210 bits
  (0.1111) it is 0.896. The criterion was frozen at 180 bits; the fitted slope is a panel average and the local
  slope falls 14 % across the panel.
- The 3-size panel cannot tell L[1/2,1] from L[1/3,1.923] for `gnfs`: its slope is 0.903-0.908 of the first
  reference and 1.034 (pass 1) and 1.040 (pass 2) of the second (0.1072/0.1037, 0.1078/0.1037). Both are inside
  20 %. The L[1/3] comparison is supplementary and was not a frozen criterion.
- The `qs` slope (0.0996, 0.1009) is below the `gnfs` slope (0.1072, 0.1078) and the intervals do not overlap
  (pass 1: qs [0.0971, 0.1021], gnfs [0.1033, 0.1115]). The `gnfs`/`qs` wall ratio of geometric means is
  11.2 (150 bits), 10.3 (180), 15.1 (210): `qs` is faster at every size, with no crossover in this range.
  (Only a three-point trend; the 180 to 210 jump in the ratio is instance-dependent, see the ranges below.)
- L_N[1/2,1] drops the o(1) term; agreement of a slope with it at three sizes is an empirical match for this
  implementation, not an asymptotic statement.

Wall time per size and pass (s): geometric mean, with min to max over the 8 instances.

| arm | bits (digits) | pass 1 | pass 2 (A/A) |
|:--|:--|:--|:--|
| qs | 150 (46) | 0.217 (0.183 to 0.266) | 0.213 (0.177 to 0.268) |
| qs | 180 (55) | 1.547 (1.306 to 1.691) | 1.527 (1.005 to 1.773) |
| qs | 210 (64) | 13.64 (11.52 to 15.84) | 14.15 (11.78 to 16.24) |
| gnfs | 150 (46) | 2.382 (2.153 to 2.783) | 2.426 (2.087 to 2.906) |
| gnfs | 180 (55) | 15.95 (11.13 to 26.16) | 15.81 (11.80 to 25.20) |
| gnfs | 210 (64) | 205.8 (153.3 to 334.7) | 214.4 (155.1 to 352.9) |

CPU geometric means match wall to within 5 % (`analysis.json`, `per_size`). Process-start cost is no longer
a factor: the smallest cell is 0.18 s against the 3.3 ms process floor measured in the prior run (`../floor.json`,
not re-measured here).

**A/A pass-to-pass ratio (pass 2 / pass 1 wall, same instance, geometric mean over 8; per-cell min to max):**

| arm | 150 bits | 180 bits | 210 bits |
|:--|:--|:--|:--|
| qs | 0.985 (0.811 to 1.239) | 0.987 (0.770 to 1.051) | 1.037 (1.019 to 1.084) |
| gnfs | 1.018 (0.946 to 1.063) | 0.991 (0.933 to 1.060) | 1.042 (0.983 to 1.084) |

The A/A arm shows no slope drift (overlapping intervals). At 210 bits both arms are 3.7 % and 4.2 % slower in
pass 2, and for `qs` all 8 cells are slower (min ratio 1.019); I did not test the cause (pass 2 ran later and in
mirrored order, so thermal state, host neighbours or order are not separated). Sub-second `qs` cells swing up to
+24 % / -23 % pass to pass; the 210-bit cells are within 8 %. Instance-to-instance spread, not the A/A noise,
dominates `gnfs` at 210 bits (about 2.2x min to max in each pass).

Host: `/proc/loadavg` 1-minute value ranged 0.27 to 1.08 (qs) and 0.81 to 1.06 (gnfs) at run start and end; with a
single serial thread this includes the run's own load, so it cannot separate other agents' load, and I do not claim
an idle host. CPU/wall per run 0.946 to 0.998 (qs) and 0.970 to 0.994 (gnfs), so no run was descheduled for long.
4 cores, no pinning, no isolation, no PMU. Other agents were editing and building in the same checkout.

## What this does and does not support

- Supported (local check): at 150-210 bits, `crax qs` and `crax gnfs` wall slopes (0.100 and 0.107 log2(s)/bit)
  fall inside the card's 20 % window around the L_N[1/2,1] local slope, reproduced in an A/A pass, with
  `qs` 210 bits in 14 s and `gnfs` 210 bits in about 3.4 to 3.6 minutes (geometric mean) per instance, so this panel is runnable with
  these controls inside the card's budget. Size panel proposal for the next frozen manifest (not applied to the card):
  150, 180, 210 bits, replacing 60-120.
- Not done: RSA-100/110/120/129 (330+ bits, above the 75 / 65 digit limits; `--force` runs of that size would be hours to
  months and were not attempted, so S3 as written on the card, with the RSA challenge instances, still has no executed
  control); no claim arm; no L[1/3]-versus-L[1/2] discrimination; 1 CPU-day cap behaviour not tested; no
  size above 210 bits (the `gnfs` practical limit is about 65 digits, 210 bits is 64); no independent replay on another host or by a
  second analyst; no matched rho (not applicable to factoring); store/benchrec/checkpoint not used (no S3).

## Files

- `../../../../tools/factexp/item9.py` (subcommands `seeds`, `gen`, `run <qs|gnfs>`, `analyze`, `plot`; Python 3 stdlib only)
- `seeds.json` (frozen first), `instances.json` (24 rows), `results.jsonl` (96 rows), `analysis.json`,
  `plot.svg`, `clock.json`, `run_qs.log`, `run_gnfs.log`, `RESULTS.md`

## Reproduce

```
cd /home/user/cryptanalysis/suite && cargo build --release --bin crax
cp target/release/crax <copy>      # set CRAX in item9.py to <copy>
cd /home/user/cryptanalysis/tools/factexp
python3 -I item9.py seeds && python3 -I item9.py gen
python3 -I item9.py run qs && python3 -I item9.py run gnfs
python3 -I item9.py analyze
```
