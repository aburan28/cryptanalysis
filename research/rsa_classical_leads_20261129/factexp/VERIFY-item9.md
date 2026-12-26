# VERIFY item 9 (factexp S3 control panel, 150/180/210 bits)

**Local development check, not a benchmark record, [pcc:unverified].** No S3 store, no benchrec, no replay certificate, no validator report, no host isolation. Independent adversarial verifier, written 2026-11-29. No claim is screened here and no S1-S4 verdict is given.

**Verdict: PASS_WITH_NOTES.** Every number in `factexp/item9/RESULTS.md` that I checked reproduces from the raw rows, from a re-analysis, and from a fresh re-run. No blocking issue found. Six non-blocking notes follow, one of which (N1) is a factual error in the RESULTS text.

Reproduced = yes. Files I wrote: this file only. Scratch (not in the repo): `/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/v9/` (`an.py`, `an2.py`, `repro.py`, `runner.py`, `fresh.py`, `rerun/`).

## What I read first

`REPORT.md` and `RED_TEAM.md` (finding 8 is the origin of this item: run `crax qs --force` / `crax gnfs`, report slope from 150, 180, 210 bits, "sizes where the control slope is within 20 % of L[1/2]"), then `LEAD-2-FACTEXP-exponent-claim-screen.md`, `item9/RESULTS.md`, `tools/factexp/item9.py` (456 lines, read in full), `seeds.json`, `instances.json`, `results.jsonl`, `analysis.json`, logs.

## Commands and exit codes (all mine; none needs the store)

| command | exit | note |
|:--|:--|:--|
| `python3 -I an.py` (instances, 96 rows, fits, A/A, load, derivatives) | 0 | all asserts pass |
| `python3 -I repro.py` (regenerate instances; re-run `analyze` on a copy of the raw rows in scratch) | 0 | instances identical; `analysis.json` and `plot.svg` byte-identical to the implementer's |
| `crax gnfs --json --threads 1 <46-digit n>`; `crax qs ... --seed 1 <n>` | 0, 0 | both print the full real pipeline (polyselect, sieve, linalg, sqrt); `verified: true` |
| `python3 -I mkseeds.py` -> `rerun/seeds.json` (frozen before any run) | 0 | sha256 `04d4427e...af82` |
| `python3 -I runner.py qs` and `runner.py gnfs` (concurrent, one thread each) | 0, 0 | qs 24/24, gnfs 18/18 ok and verified |
| `python3 -I fresh.py seeds` -> `rerun/seeds_fresh.json`; `fresh.py run` | 0, 0 | sha256 `14cf8775...a279`; 24 fresh qs cells |

## Frozen seeds (policy isogeny-labs/experiment-seeds/v1), written before any run of mine

PRNG: Python `random.Random` (MT19937), seed = first 64 bits of SHA-256 of `"<base>:<stream>"`. Base 20261130.
- `verify9/schedule` = 4620430843019195145 (rep order 6,7,4,3,1,0,5,2; sizes ascending in even blocks, descending in odd).
- `verify9/gnfs210_rep_selection` = 17274396864593077287 (210-bit gnfs reps = first two of the shuffled order: 6, 7).
- `verify9/bootstrap` = 14673092122522882398.
- Re-run cells use the implementer's 24 instances (pairing) and their `--seed` values; fresh-instance cells have one logical stream per cell `verify9/fresh/<bits>/<rep>` and `.../qs`, listed in `rerun/seeds_fresh.json`, plus `verify9/fresh/schedule` and `verify9/fresh/bootstrap`.
- Criterion unchanged: wall slope in [0.8, 1.2] x L_N[1/2,1] local slope at 180 bits = [0.09497, 0.14246].

## Check 1: every number in RESULTS.md against raw data

I recomputed from `results.jsonl` (not from `analysis.json`).

- 96 rows, 96 distinct cells, each exit 0, `status ok`, `crax verified: true`. I re-verified every factorisation myself: `f*c == n`, `1<f<n`, `{f,c} == {p,q}`: 96/96. I re-checked p and q of all 24 instances with 50 Miller-Rabin bases (12 fixed + 8 seeded in the tool; mine: 20 fixed + 30 seeded): all prime; p, q are 75/90/105 bits, n is exactly 150/180/210 bits and 46/55/64 digits; `n_sha256` and the seed derivation match. Regenerating the instances from `seeds.json` with the tool's `gen` gives byte-identical `instances.json`.
- One binary sha256 `abb4eab7...c4bd`, one git HEAD `bb3c2220...`, one suite-diff hash `0613147c...e450` in all 96 rows. The hash of the byte copy used (`crax_item9`) equals the current `suite/target/release/crax`, and the current `git diff HEAD -- suite/src ...` still hashes to `0613147c...` (the dirty change is `lattice.rs`, +576/-3 lines).
- Order in the rows equals the frozen schedule (pass 1) and its mirror (pass 2), both arms.
- Slopes (log2 wall s per bit, 24 points per pass): qs 0.09962 / 0.10088; gnfs 0.10722 / 0.10776. CPU-time slopes: qs 0.09976 / 0.10084; gnfs 0.10731 / 0.10799. Ratios to the 180-bit reference 0.118716: qs 0.8392 / 0.8497; gnfs 0.9031 / 0.9077. All match RESULTS (0.0996, 0.1009, 0.1072, 0.1078; 0.839, 0.850, 0.903, 0.908).
- Bootstrap intervals: the implementer's `analyze` on a copy gives `analysis.json` byte-identical, so the seeded 2000-resample intervals reproduce: qs [0.0971, 0.1021] / [0.0979, 0.1037]; gnfs [0.1033, 0.1115] / [0.1038, 0.1121] (my own full run printed 0.09709-0.10206, 0.09793-0.10369, 0.10331-0.11147, 0.10381-0.11212).
- L[1/2,1] local slopes 0.12843 / 0.11872 / 0.11106 and L[1/3,1.923] 0.11545 / 0.10370 / 0.09469, secant 0.11906: I checked the closed forms against central finite differences of the L-functions, agreement to 1e-10. Window [0.09497, 0.14246] correct.
- Geometric mean wall (s), pass 1 / pass 2: qs 0.217/0.213, 1.547/1.527, 13.64/14.15; gnfs 2.382/2.426, 15.95/15.81, 205.8/214.4. Min-max ranges all match, including gnfs 210 (153.3-334.7; 155.1-352.9).
- A/A pass2/pass1 ratios (geomean, min, max): qs 0.985 (0.811-1.239), 0.987 (0.770-1.051), 1.037 (1.019-1.084); gnfs 1.018, 0.991, 1.042: match. qs 210 pass 2 slower in 8/8 cells: yes.
- gnfs/qs wall ratio 11.2 / 10.3 / 15.1: reproduces only as the ratio of geometric means pooled over both passes (per pass: 11.0 and 11.4 at 150, 10.31 and 10.35 at 180, 15.09 and 15.15 at 210). See N3.
- CPU/wall: qs 0.946-0.998, gnfs 0.970-0.994; load1 ranges qs 0.27-1.08, gnfs 0.81-1.06 (start and end): match. Total timed wall qs 0.070 h, gnfs 1.047 h: match.

## Check 2: independent re-run (local development check)

Same binary copy, same 24 instances, same `--seed` per qs cell, `--threads 1`, my own order. qs and gnfs blocks ran concurrently as two single-thread processes on the 4-core host, so absolute times carry a contention effect (cpu/wall down to 0.872 in one qs cell). Start 12:13:24 UTC, loadavg 0.06; ended 12:23:29.

| arm | cells | exit/verified | slope (log2 s/bit) | bootstrap 95 % | ratio to ref | in window |
|:--|:--|:--|--:|:--|--:|:--|
| qs re-run, implementer's instances | 24 (8/8/8) | 24/24 ok, verified | 0.10082 | [0.09783, 0.10401] | 0.849 | yes |
| qs, 24 fresh instances (my seeds) | 24 (8/8/8) | 24/24 ok, verified | 0.10016 | [0.09666, 0.10354] | 0.844 | yes |
| gnfs re-run, implementer's instances | 18 (8/8/**2**) | 18/18 ok, verified | 0.10249 | [0.09704, 0.10734] | 0.863 | yes |

Geometric mean walls, re-run vs implementer pass 1 (paired cells): qs 150: 0.205 s (0.948x), 180: 1.474 s (0.953x), 210: 13.59 s (0.996x); gnfs 150: 2.40 s (1.008x), 180: 15.19 s (0.952x), 210 (reps 6, 7 only): 226.8 s (0.985x; 195.9 and 262.6 s against 198.9 and 266.5 s in pass 1). qs fresh instances: 0.203 / 1.523 / 13.06 s. Total wall of my timed runs: qs 120 s + 122 s, gnfs about 604 s. Load1 at run starts 0.06 to 1.74 (includes my own concurrent job). The gnfs slope is from 2 instances at 210 bits, so it is a weaker check than the implementer's (wider interval, 0.0970-0.1073, still inside the window); I label it as such. qs reproduces tightly, and also on instances the implementer never saw. I did not re-run all of gnfs at 210 (about 30 min alone).

## Check 3: do the controls control what they claim?

- **Harness verifier (negative control).** I called the tool's own `run_cell` on a tampered instance (p + 2, n unchanged) with the real binary: the factor `crax` returned is correct for n but not equal to the recorded p, q, and the row came out `status unverified`, `verified_by_multiplication false`. The untampered instance gave `ok / True`. So the verification step rejects a wrong answer, and a success needs `f*c == n` plus the known p, q.
- **No-refusal arm.** The refusal path (`--force` retry) never fired: `force` false and `force_needed` false in 96/96 rows; 210 bits is 64 digits, inside the printed 75 (qs) and 65 (gnfs) digit limits. So `--force` plays no part in the result.
- **A/A arm.** It measures what it claims for run-to-run noise and order mirroring on the same instances: slope difference pass 2 minus pass 1 is +0.0013 (qs) and +0.0005 (gnfs), inside the intervals. It does not measure instance-to-instance variance (same instances in both passes); that was covered by my fresh-instance qs run (slope 0.1002, consistent).
- **Real implementations.** Both arms print a full pipeline in their JSON (gnfs: polynomial 195*x^3+..., 5584/5658 factor-base primes, 6526 full relations, linear algebra, square root; qs: multiplier, 1120 factor-base primes, 839 full relations). Nothing indicates a fallback to trial division or a cached answer. `crax`'s own `total_seconds` equals the external wall within 3.3 % (min ratio 0.967, max abs difference 0.067 s).
- **Not tested by me:** the claimed idempotency re-invocation of `run qs` (it appends to the live `results.jsonl`, which I may not touch).

## Check 4: scope and thresholds

- Scope: `item9.py` has no network code (grep: no socket/http use); it only runs a local binary. Moduli are seeded synthetic semiprimes of 150/180/210 bits with known factors; no RSA challenge number and no third-party key was used. `crax` ran with no network. Loopback-only is trivially satisfied (no network at all). OK.
- The frozen criterion text is in `seeds.json` (frozen_at 11:00:35 UTC), before `instances.json` (11:00:35) and the first row (11:00:40). The window in the RESULTS equals the one in `seeds.json`. No threshold moved: the card file `LEAD-2-FACTEXP-...md` and `factexp/RESULTS.md`, `factexp/VERIFY.md` are unmodified in the working tree (`git diff` empty). The 60-120 to 150-210 panel change is declared as a proposal for the next frozen manifest, not applied to the card.
- Writing paths: the implementer touched only `tools/factexp/item9.py` and `factexp/item9/`. (`git status` shows other agents' paths separately.)

## Non-blocking notes

- **N1 (factual error in RESULTS text).** "`qs` first (12 min) then `gnfs` (75 min)" mislabels cumulative elapsed time since the budget clock as run duration. From the rows: qs span 4.25 min (sum of wall 4.19 min), gnfs span 62.85 min (sum 62.80 min); 11.9 and 75.1 min are `elapsed_since_task_start_s` at the last row of each arm (clock started 10:53:00 with the first run at 11:00:40). Total runtime 67 min, not 87. No number of the analysis depends on it, but the "12 min / 75 min" in RESULTS and in the implementer's command list should read 4.3 / 62.9 min.
- **N2 (margin and reference-size sensitivity of the headline).** The "usable control" outcome for qs is supported only against the 180-bit reference that the implementer chose (red-team finding 8 did not name the size) and froze before the run. Pass 1 is 3.9 percentage points above the lower edge (RESULTS says "5": that is pass 2 only). Against the 150-bit local slope the window is [0.1027, 0.1541] and qs fails in both passes (0.0996, 0.1009), gnfs passes (0.1072, 0.1078 >= 0.1027); against the 210-bit slope or the 150-210 secant both pass. RESULTS discloses the 150-bit ratio (0.776) but states the criterion as "met"; read it as "met against the frozen 180-bit reference, not robust to the choice of reference size". qs bootstrap lower bounds (0.0971, 0.0979; fresh 0.0967) are 1.8-2.2 % above the window edge.
- **N3 (arm ratio).** `gnfs/qs` 11.2 / 10.3 / 15.1 is the pooled two-pass ratio of geometric means; RESULTS does not say pooled. Also, the two arms were run in separate serial blocks (qs 11:00-11:05, gnfs 11:05-12:08), not interleaved, so any statement comparing the arms (qs slope below gnfs slope, no crossover) carries a time-block confounder; the per-arm criterion does not.
- **N4 (A/A drift at 210 bits).** qs 210 is slower in pass 2 in 8/8 cells (sign test p about 0.008 two-sided) and gnfs 7/8; 3.7 % and 4.2 % mean. The implementer discloses this and says the cause is untested; I agree it is untested (my re-run, on the same cells, was at 0.996x and 0.985x of pass 1, i.e. 3-4 % faster than pass 2, which points to a pass-2 or late-run effect rather than an instance effect, but I did not separate order, thermal state and neighbours). It does not change a slope conclusion (slope difference inside the intervals). Also small: "sub-second qs cells swing +24 % / -23 %": the -23 % cell (ratio 0.770) is a 180-bit cell of about 1-1.7 s.
- **N5 (provenance, as disclosed).** The binary was built from a dirty tree (other agent's `lattice.rs` edit, 576 added lines, hash recorded in every row; there is also an untracked `suite/src/bin/coprsa_dim41.rs` that is not in the recorded diff hash). Neither is in the `qs` or `gnfs` code path as far as I checked by output, but I did not audit the build. `item9.py` hard-codes `CRAX` to a scratchpad copy that will not survive; reproducing needs the copy step in RESULTS. The budget clock origin `t_start_unix` 1795949580.0 (a round number, from an environment variable) cannot be verified.
- **N6 (what is not established, all disclosed by the implementer and confirmed by me).** `plot.svg` is well-formed and its coordinates look plausible by reading the source, but I could not render it (no `rsvg-convert`, no `cairosvg`). Only 3 sizes; 8 instances per size; no L[1/3] versus L[1/2] discrimination; RSA-100..129 and the 1 CPU-day cap untested, so S3 as written on the card still has no executed control; no isolation or pinning (4 cores, other agents active; load1 includes the run's own thread); analyst unmasked; no independent host.

## What failed / what I could not do

Nothing failed. Could not: render the SVG; test the implementer's idempotent re-invocation; run all 48 gnfs cells again (gnfs 210 only 2 of 8 reps); isolate the host; verify the budget clock origin; call benchrec, checkpoint, or any store (not available). I did not update `docs/session-logs/`, `docs/ACTIVE.md` or open a PR, because the task limits me to this one file and forbids git writes; the main session should record this verification in the session log.
