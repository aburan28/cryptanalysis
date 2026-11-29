# RSAORC lane: independent verification

**local development check, not a benchmark record, [pcc:unverified].** I am an adversarial verifier
from a separate session (2026-11-29). I reproduced everything below in this container on loopback only.
No S3, no benchrec, no checkpoint. I edited no file except this one.

**Verdict: FAIL, on claim wording only.** The raw data, the statistics and the code paths all check out:
the stored raw files reproduce every number in RESULTS.md, and my re-run reproduces the verdicts.
Two headline claims go beyond what the data show and must be restated before anything is cited
(see "Blocking").

## What was checked and how

| check | method | result |
|:--|:--|:--|
| source files unchanged since the run | sha256 of the 4 sources against `seeds.json.source_sha256` | all 4 match |
| seeds frozen before data | `seeds.json` mtime 02:48:48, first server start 02:48:48 (run.log); all 105 stream seeds re-derived from base 20261129 | match; 0 mismatches |
| raw file integrity | sha256 of the 13 `raw/*.bin.gz` against `results.json` | 13/13 match |
| every RESULTS.md number vs raw | independent re-analysis (`numpy` average ranks, not the implementer's bisect code): U, z, p, Bonferroni, flags, median differences, Friedman Q/p/mean ranks, expected-differ/same counts, mean abs z, mean abs median diff, valid-class robust sd, predicted z, MDE 50/80 %, A/A floor | 0 mismatches over 13 runs × all pairs (tolerance 1e-6 relative on z, 0.6 ns on medians) |
| interleaving and seeded order | replayed `random.Random(seed rsaorc/<arm>_<stage>/order/<rep>)` through 300 warm-up + n rounds and compared with the per-round positions stored in the raw files (first 3000 rounds plus every 97th) | 13/13 match; every round is a permutation |
| `correct` server is uniform | read `server.py`: one constant response byte 0x00 and `except: pass`. Locally decrypted 20 blocks of each class with the cryptography PKCS1v15 path (throwaway key, seed 12345): it never raises (implicit rejection; invalid classes return synthetic messages of random length). Raw files: every correct-arm cell returned only 0x00 | uniform at the response and Python-control-flow level |
| planted delay on the bad-padding path only | `server.py`: `if not constant_shape_valid(em): spin_us(delay)`. Locally, `constant_shape_valid` gives 0 for exactly bad_header, zero_early, no_zero, short_pad and 1 for valid, other_len, empty_msg, matching `DELAYED` in run_panel.py | correct |
| leaky codes | raw: valid/other_len 0x01, the 4 bad classes 0x02, empty_msg 0x03 | as reported |
| hand p-value | 10+10 samples, planted1000 bad_header vs valid: U = 100, z = (100−50−0.5)/√(100·21/12) = 3.741848, p = 1.82672e-4. Implementation gives the same. 30+30 samples, planted10 short_pad vs other_len: U = 562, z = 1.648463, p = 0.0992576. Implementation gives the same. 12+12 with U = μ: p = 1 (Monte Carlo permutation over 1e5 draws also gives 1.0) | correct |
| stats self-test | `python3 tools/rsa_oracle/test_stats.py` | exit 0, 12 tests OK |
| loopback only | read code: the server binds `127.0.0.1` and the detector calls `assert_loopback`. During my re-run, the server sockets in `/proc/net/tcp` were LISTEN `127.0.0.1:38315` and `127.0.0.1:44681`, each with one ESTABLISHED peer on 127.0.0.1. The only 0.0.0.0 listener is the container's own process_api on port 2024 (not ours). No other network calls appear in the 5 .py files | loopback only |
| leftover processes | `pgrep -af 'server.py --mode'` after each of my runs | none |

## Re-run (same seeds, stage 1 only; stage 2 at n = 1e5 skipped for time)

Command: `python3 tools/rsa_oracle/run_panel.py --outdir <scratchpad>/rerun --n1 10000 --no-stage2`
Exit code 0. Wall time 702.1 s. CPU time of the child processes: 610.0 s user and 41.6 s sys.

| run | implementer: wall s / client CPU s / server CPU s / flagged | re-run: wall s / client CPU s / server CPU s / flagged |
|:--|:--|:--|
| leaky n1 | 55.8 / 20.9 / 31.3 / 15/21 | 54.5 / 20.5 / 31.2 / 15/21 |
| correct n1 rep0 | 98.1 / 25.4 / 33.0 each / A 0, B 0, A/A 0 | 93.3 / 23.9 / 32.2 each / A 0, B 0, A/A 0 |
| correct n1 rep1 | 91.7 / 23.7 / 31.5 / 0, 0, 0 | 93.1 / 23.7 / 32.1 / 0, 0, 0 |
| correct n1 rep2 | 89.4 / 22.9 / 30.9 / 0, 0, 0 | 93.1 / 24.1 / 31.9 / 0, 0, 0 |
| planted1000 | 100.9 / 22.4 / 75.0 / 12/12 differ, 0/9 same | 116.3 / 23.1 / 76.3 / 12/12, 0/9 |
| planted100 | 62.0 / 21.2 / 38.1 / 12/12, 0/9 | 68.8 / 21.9 / 39.4 / 12/12, 0/9 |
| planted10 | 57.5 / 21.4 / 33.5 / 12/12, 0/9 | 56.3 / 20.8 / 32.9 / 12/12, 0/9 |
| planted3 | 57.1 / 21.1 / 33.3 / 12/12, 0/9 | 56.4 / 20.9 / 32.7 / 12/12, 0/9 |
| planted1 | 57.8 / 21.6 / 33.5 / 2/12, 0/9 (mean abs z 3.42, realised shift 2450 ns) | 55.9 / 20.7 / 32.6 / 6/12, 0/9 (mean abs z 4.10, realised shift 2435 ns) |

Re-run A/A floor: 21 pairs, 0 flagged after Bonferroni, 0 with raw p < 0.05, largest |median diff| 1330 ns.
Re-run correct-arm Friedman p (A/B): 0.94/0.80, 0.75/0.64, 0.087/0.096.
H3 falsification check: largest A/A |z| = 1.24 against 4.10, so it is not triggered.

## Extra control: fresh seeds, planted D = 0 and D = 1, n = 1e4

`seeds.json` was written before any server started, with base seed 20261199, MT19937, and streams
`rsaorc/vplanted{0,1}/<class>/0` and `rsaorc/vplanted{0,1}_n1/order/0`. Script:
`<scratchpad>/fresh_check.py`. Exit code 0.

| D us | wall s | client CPU s | server CPU s | expected-differ flagged | expected-same flagged | mean abs median diff ns | mean abs z | Friedman p | valid robust sd ns |
|--:|--:|--:|--:|:--|:--|--:|--:|--:|--:|
| 0 | 57.0 | 20.7 | 33.1 | 0/12 | 0/9 | 1576 | 2.45 | 3.1e-15 | 60494 |
| 1 | 63.8 | 21.9 | 33.7 | 10/12 | 0/9 | 2600 | 5.18 | 7.4e-44 | 43921 |

With D = 0 the bad-padding path is still about 1.6 µs slower: the `spin_us(0)` call and the
`perf_counter_ns` reads run only on that path. The Friedman test detects this at p = 3e-15 and n = 1e4.
Across runs the realised shift is about D + 1.2 to 1.9 µs (D = 1: 2.2 to 2.6 µs; D = 3: 4.3 to 4.9 µs;
D = 10: 11.0 to 11.8 µs).

## Blocking

1. **The H3 headline "resolution ≤ 1 µs" is not supported.** The planted server is not delay-free at
   D = 0: it leaks about 1.6 µs on the bad-padding path, as the table above shows. Flagging D = 1
   therefore means detecting a realised shift of about 2.2 to 2.6 µs, most of which is present without
   any planted delay. The card defines resolution as the smallest detectable injected difference.
   The data support only this: "a realised median shift of about 2.2 µs is detected at n = 1e5 (12/12)
   and only partly at n = 1e4 (2/12, 6/12 and 10/12 in three runs). The resolution in nominal D is not
   measured, because no D = 0 arm was run and the D = 0 path carries its own about 1.6 µs offset."
   RESULTS.md does mention the realised shift, but the headline and the `measured` entry
   ("smallest D flagged 1 µs") say otherwise. To fix: add a D = 0 arm, and move the delay so that both
   paths make the same calls (for example, spin on both paths with a target of 0 or D).
2. **H2 is labelled "supported" in the implementer's report** (`hypotheses[H2].outcome`). The card's H2
   names rustls 0.23.x and Go `crypto/rsa`, and an A/A pair of rustls servers. None of these was run.
   The arm that was run is cryptography 50.0.1 with bundled OpenSSL 4.0.2. At n = 1e5 its Friedman
   test gives p < 0.001 on both servers (5.07e-4 and 1.04e-4, reproduced from the raw files), so
   "no distinguishable timing class" is not cleanly met even for that substitute. H2 should read
   `not_tested` (targets not built). The cryptography/OpenSSL result is a separate observation:
   pairwise null, Friedman unresolved. RESULTS.md's `supported_partial` is closer but still says
   "supported".

## Non-blocking notes

- RESULTS.md and results.json were edited by hand at 03:49:48, after the run ended at 03:44:00, to add
  `post_run_observations`. I checked every number in that section against the raw files. All agree.
- The stage-2 skip list, the 120 s rule and the conditional D ladder (3 and 1 µs) are the implementer's
  additions, not the card's. They were frozen in seeds.json and run_panel.py before the data, but after
  a dev smoke run at n = 400.
- "valid-class robust sd correct server about 65000 ns" holds for n = 1e5 (65131 to 66064 ns). At
  n = 1e4 it ranged from 38705 to 80066 ns across replicates.
- The predicted MDE at n = 1e4 ranges from 3.5 to 5.0 µs (50 %) across D rows. The 4.3/5.2 µs figure
  is the D = 1 row only.
- The H3 falsification clause compares A/A |z| from the `correct` arm (a different engine) with the
  planted arm. The planted arm's own expected-same pairs (0/9 flagged everywhere) are the better null.
- Strong drift from the first half to the second half of a run: log10 p is as low as −22.6 at n = 1e4
  and −138 at n = 1e5, and −88 on planted10 at n = 1e5. This is as reported, so the p-values are
  indicative only.
- The detector docstring says the valid PS is "190 B". The code builds 221 B (256 − 3 − 32).
  This is cosmetic.
- The `correct` server's start-up probe uses `os.urandom`. It is not seeded, but it is not timed and
  not part of the data.
- `raw/` is 16 MB. It belongs in the object store, not Git, as the implementer says.
- Every arm except correct n1 has one replicate. The n = 1e5 cells were not re-run here
  (they take about 43 min).

## Files

- this note: `research/rsa_classical_leads_20261129/rsaorc/VERIFY.md`
- verifier scratch, not for commit: `/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/`
  (`verify_raw.py`, `fresh_check.py`, `orig_verify.json`, `rerun_verify.json`, `rerun/`, `fresh/`)

---

# Round 2: verification of the 2026-11-29 repair

**local development check, not a benchmark record, [pcc:unverified].** Separate adversarial verifier session,
2026-11-29 05:05 to 05:20 UTC. Loopback only, throwaway seeded key, no S3, no benchrec, no checkpoint, no git
write. The only file I changed is this one (section appended; round 1 above left unchanged).
Scratch (not for commit): `/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/verify2/`
(`indep.py`, `v1chk.py`, `aachk.py`, `hand.py`, `srvchk.py`, `cmp.py`, `repair_indep.json`, `rerun_indep.json`, `rerun_s1/`).

**Verdict: FAIL, on one hard-coded number.** Every repair number (H3 tables, D = 0 control, seeds, costs) reproduces
exactly from the raw files using code that does not import the implementer's code. My same-seed re-run of stage 1
gives the same verdicts. One number in RESULTS.md does not reproduce from the raw data (blocking item 1). This is a
one-number text fix. No hypothesis outcome depends on it.

## Checks

| check | method | result |
|:--|:--|:--|
| source hashes | sha256 of server.py, detector.py, rsaorc_stats.py, run_panel.py against `repair/seeds.json` | 4/4 match |
| seeds frozen first | `repair/seeds.json` mtime 04:11:34.58; run.log says seeds were written 04:11:34, before the first server start; first raw file 04:13:13. Re-derived all 113 streams from base 20261203 with my own sha256 code | 0 mismatches |
| raw integrity, repair | sha256 of 14 `repair/raw/*.bin.gz` against `repair/results.json` | 14/14 |
| planted D is what the label says | `servers.planted.delay_us` in each run's READY record vs arm name; key seed and N sha256 identical across runs | 14/14 consistent |
| interleaving and seeded order | replayed `random.Random(rsaorc/<arm>_<stage>/order/<rep>)` over 300 warm-up + n rounds and compared every round's stored positions | 14/14 runs, 0 mismatched rounds; every round a permutation |
| failures / responses | from raw: any time < 0; set of response bytes | 0 failures in 3.5e6 queries; planted responses only 0x00 |
| every repair number in RESULTS.md | independent numpy re-analysis (own average ranks, MW with tie and continuity correction, Bonferroni ×21, Friedman with df = 6 closed-form chi-square tail): flags, expected-differ and expected-same counts, signed shift, mean and max abs z, Friedman p, valid robust sd | 0 differences; max abs z difference vs stored 0.0, max median difference 0.0, 0 flag differences |
| headline arithmetic | D = 0 pooled shift (216 − 11 − 187)/3 = 6 ns; n = 1e5: −106.5 ns; D = 1 pooled (1025 + 333 + 547)/3 = 635 ns; 710 − (−106.5) = 816.7 ns; sums: wall 2909 s over runs (2951 s total including server start-up), client CPU 1007.9 s, server CPU 1617.5 s; load avg at end 1.98 to 6.55 | all agree |
| resolution rule | applied the rule in `repair/seeds.json` to my own table: n = 1e4 → 3 us (D = 1 has 0/3 replicates flagged); n = 1e5 → 1 us (only D = 0 is smaller, and it is the control) | agrees |
| H3 falsification | max null abs z: n = 1e4, 2.22 (an expected-same pair at D = 3), D = 0 max 1.49; n = 1e5, 1.75. Mean abs z at smallest flagged D: 5.55 and 6.59 | agrees, not triggered |
| v1 (superseded and H2 substitute) | sha 13/13; Friedman p recomputed: correct n2 A 5.07e-4, B 1.04e-4; planted v1 D = 1: 1.54e-22 (n1), 6.26e-268 (n2); A/A 28 pairs, 0 flagged, 1 raw p < 0.05, max abs median diff 1418.5 ns; n2 mean ranks max abs deviation from 4: 0.022 (A), 0.028 (B), empty_msg lowest on both | agree |
| repaired server code | `server.py` planted branch: `valid = constant_shape_valid(...)`; `spin_us(delay * (1 - valid))`; one constant byte. Both paths call `spin_us` once. Ran `constant_shape_valid` on 200 blocks per class (seed 777001): 1 for valid, other_len, empty_msg; 0 for bad_header, zero_early, no_zero, short_pad, which matches `DELAYED` | delay is on the bad-padding path only; D = 0 is symmetric by construction |
| correct server | code unchanged: try/except around `priv.decrypt`, constant 0x00 reply; v1 raw shows only 0x00 | uniform at the response level |
| loopback only | grep of the 6 .py files: one `bind(("127.0.0.1", ...))`, one `create_connection` behind `assert_loopback`, no HTTP or other network calls. During my re-run the server's two sockets in `/proc/net/tcp` were LISTEN 0100007F:9A75 (127.0.0.1:39541) and ESTABLISHED to 127.0.0.1. Server affinity CPU 2. The only 0.0.0.0 listener is the container's port 2024 (not ours) | loopback only; no leftover server after the run |
| hand p-value | planted1 n2, first 12 rounds, bad_header vs valid: U = 64 by direct pair counting, μ = 72, no ties, var = 12·12·25/12 = 300, z = (64 − 72 + 0.5)/√300 = −0.433013, p = erfc(0.433013/√2) = 0.665006. The implementation gives the same; a seeded permutation test (B = 20000, seed 424242) gives 0.672. planted3 n1, first 20 rounds, no_zero vs other_len: U = 228, var = 1366.667, z = 0.743877, p = 0.456951. The implementation gives the same; permutation 0.464 | correct |
| stats self-test | not re-run this round (12/12 OK in round 1; rsaorc_stats.py hash unchanged) | n/a |

## Re-run (same seeds, repair stage 1 only)

Command: `python3 tools/rsa_oracle/run_panel.py --outdir <scratch>/verify2/rerun_s1 --n1 10000 --no-stage2 --only planted --base-seed 20261203`.
Exit code 0. Wall 586 s (bash `time` real 9 m 46.0 s). CPU of the process tree: user 538.5 s, sys 27.3 s. The generated seeds.json
streams, panel and source hashes are identical to `repair/seeds.json`. I skipped stage 2 (n = 1e5, about 38 min) for time,
so the n = 1e5 rows are checked only from the raw files.

| run | implementer: wall s / client CPU s / server CPU s / differ / same / shift ns / mean abs z / Friedman p | verifier re-run: same fields |
|:--|:--|:--|
| planted1000_n1_rep0 | 97.2 / 21.1 / 73.2 / 12/12 / 0/9 / 1013846 / 122.17 / <1e-300 | 95.3 / 20.4 / 72.3 / 12/12 / 0/9 / 1012921 / 122.24 / <1e-300 |
| planted100_n1_rep0 | 59.3 / 20.7 / 36.1 / 12/12 / 0/9 / 101590 / 92.07 / <1e-300 | 57.1 / 19.6 / 35.4 / 12/12 / 0/9 / 100832 / 99.23 / <1e-300 |
| planted10_n1_rep0 | 56.8 / 21.0 / 32.9 / 12/12 / 0/9 / 10559 / 17.67 / <1e-300 | 52.9 / 19.6 / 31.4 / 12/12 / 0/9 / 9754 / 24.95 / <1e-300 |
| planted3_n1_rep0 | 55.6 / 20.5 / 32.3 / 11/12 / 0/9 / 2988 / 5.55 / 1.5e-50 | 52.4 / 19.5 / 31.0 / 12/12 / 0/9 / 2696 / 7.85 / 4.5e-71 |
| planted1_n1_rep0 | 54.7 / 20.5 / 31.8 / 0/12 / 0/9 / 1025 / 2.18 / 3.8e-06 | 52.8 / 19.8 / 31.0 / 0/12 / 0/9 / 809 / 1.79 / 0.0028 |
| planted0_n1_rep0 | 54.8 / 20.5 / 31.7 / 0/12 / 0/9 / 216 / 0.47 / 0.50 | 52.3 / 19.4 / 30.9 / 0/12 / 0/9 / 360 / 0.93 / 0.15 |
| planted1_n1_rep1 | 54.4 / 20.2 / 31.6 / 0/12 / 0/9 / 333 / 1.06 / 0.013 | 52.1 / 19.3 / 30.8 / 0/12 / 0/9 / 820 / 2.14 / 0.00037 |
| planted0_n1_rep1 | 58.1 / 22.0 / 33.0 / 0/12 / 0/9 / −11 / 0.27 / 0.63 | 52.3 / 19.3 / 31.0 / 0/12 / 0/9 / −113 / 0.38 / 0.76 |
| planted1_n1_rep2 | 61.6 / 21.9 / 33.0 / 0/12 / 0/9 / 547 / 1.54 / 7.3e-06 | 52.4 / 19.5 / 30.9 / 0/12 / 0/9 / 1094 / 2.29 / 0.0024 |
| planted0_n1_rep2 | 66.1 / 20.9 / 32.7 / 0/12 / 0/9 / −187 / 0.62 / 0.29 | 52.6 / 19.7 / 31.0 / 0/12 / 0/9 / 134 / 0.78 / 0.028 |

Re-run pooled results at n = 1e4:
- D = 0 control: 0/36 flagged, signed shift +127 ns, so the control passes.
- D = 1: 0/36 flagged, shift 908 ns.
- D = 3: 12/12 flagged, shift 2696 ns.
- Resolution under the preregistered rule: 3 us, the same as the implementer's.
- Load average during my run: 0.1 to 1.2.

## Blocking

1. **A RESULTS.md number does not reproduce from the raw data.** The "Non-stationarity" bullet is hard-coded in
   `tools/rsa_oracle/make_results.py` (line about 381). It says the drift log10 p on the OpenSSL server lies "between
   -100 and -134 at n = 10^5". From `raw/correct_n2_rep10.bin.gz` I get −100.0 to −133.6 on server A and −112.3 to
   −138.4 on server B, so the range over both servers is −100 to −138. The n = 10^4 range in the same sentence (−0.1 to
   −22.6) does cover both servers. Round 1 of this file already reported −138. To fix: change −134 to −138, or generate
   the range from the data instead of hard-coding it. No hypothesis outcome depends on this number.

## Non-blocking notes

- The lane-root `results.json` (v1 run record) still says `H2.outcome = "supported_partial"`, and its H3 block still says
  "resolution <= 1 us". It has a `repair_note` key, and RESULTS.md is correct, but a script that reads `H2.outcome`
  without the note would get the superseded label. Consider renaming the old fields, for example `H2_superseded`.
- The realised shift at D = 1 us is below 1 us: 0.71 us at n = 1e5, and 0.64 us (implementer) or 0.91 us (my re-run)
  pooled at n = 1e4. When I timed `spin_us` in isolation on CPU 3 (200000 calls each), the medians were 263 ns for D = 0,
  1251 ns for D = 1 and 3239 ns for D = 3, so the extra time is about 0.99 us at D = 1 and about 2.98 us at D = 3. D = 3
  matches its realised shift (2.7 to 3.05 us), but D = 1 falls short by about 0.3 us. The implementer reports this and
  did not investigate it.
- The nominal resolution at n = 1e5 ("at most 1 us") rests on one run at each D. Its replication is only in the raw
  files, which I re-analysed; I did not re-run it. The n = 1e4 stage reproduces in my re-run, with D = 3 going from 11/12
  to 12/12 flagged.
- The resolution rule, the D = 0 pass/fail rule and the unconditional ladder are frozen in `repair/seeds.json` before the
  repair data. They were written after the v1 data and the round-1 report, so they are a post-hoc design, not the card's.
  The card's H3 wording ("smallest detectable Δ at n = 10^5") is met only as an upper bound, because no D between 0 and
  1 us was run.
- The card also asks for an analyst masked to server identity, a pinned CPU with fixed frequency, and a bench.record.
  The analysis is automated but not masked. There is no frequency control, and the container is shared. No bench.record
  can be written here. All of this is disclosed.
- The wall time per run differs between the implementer's runs and mine by up to 13.5 s (66.1 s vs 52.6 s), which fits
  the load averages: 1.98 to 6.55 for theirs, 0.1 to 1.2 for mine.

---

# Round 3: verification of the regenerated RESULTS.md (drift sentence)

**local development check, not a benchmark record, [pcc:unverified].** Separate adversarial verifier session,
2026-11-29 06:31 to 06:40 UTC. Analysis only: no server, no timed run, no random draw, loopback not involved, no S3,
no benchrec, no checkpoint, no git write. Frozen manifest before any script ran: `item6/seeds.json` (PRNG none,
policy isogeny-labs/experiment-seeds/v1). Files written: this section, and `item6/` (`seeds.json`, `indep.py`,
`check_round3.py`, `check_round3.json`, `check_round3.log`, `check_b.sh`, `check_b.log`, `check_extra.py`,
`check_extra.log`). Scratch regenerations (not for commit) are under
`/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/item6_lane/`.

**Verdict: PASS_WITH_NOTES.** The round-2 blocking item is fixed. The drift sentence now derives from the data and equals
the raw range. Only that sentence and the Round 3 note changed. Every remaining headline reproduces from the raw files.

## Raw files and the round-2 reading

The raw `.bin.gz` files are present on disk (gitignored): 4 `raw/correct_*` and the planted files in `raw/` and
`repair/raw/`, so (a) and (c) were checked against the raw bytes as well as `results.json`. sha256 of every raw file used
matches its `results.json` entry (4 correct-arm files, 10 repair files).
The round-2 `RESULTS.md` is not in Git (first committed in 58481891e, already regenerated). The reading used for (b)
is the coordinator's copy `scratchpad/RESULTS.old` (made 05:36:37, sha256 e8aa62d0...). It is a proxy, supported two ways:
the sentence it holds ("between -100 and -134 at n = 10^5 on the OpenSSL server") is the one the round-2 section above
quotes, and running the pre-fix generator (`scratchpad/make_results.old`, `--skip-verify`, on a copy of the lane) reproduces
`RESULTS.old` byte for byte.

## (a) Drift sentence: PASS

The sentence in RESULTS.md reads: log10 p between -0.1 and -22.6 at n = 10^4, and between -100.0 and -138.4 at n = 10^5,
across both OpenSSL servers A and B.

| source | n = 1e4 (42 cells) | n = 1e5 (14 cells) |
|:--|:--|:--|
| `results.json` `drift_first_vs_second_half`, correct arm, A and B | -0.085 to -22.606 | -99.975 to -138.386 |
| raw files, my own first-half vs second-half Mann-Whitney (numpy average ranks, tie and continuity corrected, continued-fraction log erfc) | -0.085 to -22.606 | -99.975 to -138.386 |
| sentence (1 decimal) | -0.1 to -22.6 | -100.0 to -138.4 |

Per server at n = 1e5: A -100.0 to -133.6, B -112.3 to -138.4. The old text's -134 is A's minimum only. Max relative
difference of my per-cell log10 p against the stored value: 2.5e-16 over all 56 correct-arm cells. The generator code
(`make_results.py`, lines 380 to 388) computes the range from `results.json` for `arm == "correct"` over every server in the
stored analysis, so no number is typed by hand any more. The superseded v1 planted arms are excluded by the filter
(their n = 1e5 drift is -73.1 to -88.1, -0.5 to -2.4 and -0.2 to -1.6), as the sentence says "OpenSSL server".

## (b) Nothing else changed: PASS

`diff RESULTS.old RESULTS.md` has 6 changed lines in 2 hunks and nothing else:
1. line 133, the Non-stationarity bullet (the sentence above; the n = 1e4 range and the rest of the bullet are unchanged
   apart from the added words "across both OpenSSL servers (A and B)" replacing "on the OpenSSL server");
2. lines 247 to 250, the appended "Round 3 (coordinator fix)" section (blank line, heading, blank line, one paragraph).

Running the current `make_results.py --skip-verify` on a copy of the lane reproduces RESULTS.md exactly except for hunk 2
(the Round 3 note is hand-appended and is not produced by the generator). `repair/summary.json` regenerates byte-identical.
`git status` shows `RESULTS.md` and `make_results.py` unmodified against HEAD (both in 58481891e).
The Round 3 paragraph's own claims (sentence is the only changed line; n = 1e4 range unchanged; summary.json
byte-identical; `--skip-verify`) all hold.

## (c) Remaining headlines: PASS

Recomputed from the raw repair files with my own Mann-Whitney, Bonferroni x21 and adjusted p < 0.001 rule, and compared
with the stored strings and with the text of RESULTS.md. D classes delayed: bad_header, zero_early, no_zero, short_pad.

| headline | RESULTS.md | raw recomputation | stored |
|:--|:--|:--|:--|
| D = 0 control, n = 1e5, expected-differ flagged | 0/12 | 0/12 (shift -106.5 ns, max abs z 1.509) | 0/12 |
| D = 0 control, n = 1e4, 3 replicates | 0/36 | 0, 0, 0 of 12 (shifts 216, -11, -187 ns) | 0/36 |
| D = 1 us, n = 1e5, expected-differ flagged | 12/12 | 12/12, expected-same 0/9, mean abs z 6.592 | 12/12 |
| D = 1 us, n = 1e5, realised shift | 710 ns (0.71 us) | 710.17 ns | 710 |
| D = 1 us, n = 1e4, 3 replicates | 0/36, shift 635 ns | 0, 0, 0 of 12; shifts 1025, 333, 547 ns, mean 635.04 ns | 0/36, 635 |
| D = 3 us, n = 1e4 | 11/12, 2988 ns | 11/12, 2988.0 ns | 11/12 |
| n = 1e4 resolution | "between 1 and 3 us" | D = 1 unflagged in all 3 replicates, D = 3 flagged, D = 0 clean | agrees |

My flag counts equal the stored strings for all 10 runs checked (expected-differ and expected-same). The D = 3 resolution rests on
one replicate, as RESULTS.md says. The "0.64 to 0.71 us" at D = 1 is 635 ns (n = 1e4, pooled) and 710 ns (n = 1e5).

## (d) Lane-root `results.json`: still mislabelled (non-blocking, same as round 2)

`results.json` (mtime 05:03:34, unchanged since before round 2) still has:
- `H2.outcome = "supported_partial"` with `outcome_text` "supported (partial): no class pair distinguishable ...". The repair
  makes H2 `not_tested`; `repair/results.json` has `H2.outcome = "not_tested"`. The Friedman p at n = 1e5 in the same
  file's H2 runs is 5.07e-4 (A) and 1.04e-4 (B).
- `H3.resolution.n1` and `.n2` with `smallest_D_flagged_us = 1` and `resolution_bracket = "resolution <= 1 us (no smaller D
  was run)"`, and `H3_falsification_check`, all from the superseded asymmetric planted server (its D = 1 rows carry 2450 and
  2162 ns of realised shift; v1 D = 1 at n = 1e4 flagged only 2/12).
- Its only correction is the `repair_note` key, which says these are superseded. No field was renamed.
`grep` finds no script in the repository that reads `H2.outcome` or `H3.resolution`, so nothing consumes the stale labels today.
RESULTS.md and REPORT.md state the correct outcomes.

## Non-blocking notes

1. The Round 3 section of RESULTS.md is hand-appended after the "Files" section. Re-running `make_results.py` drops it.
   Either move it into `REPAIR_SECTION.md` or have the generator emit it.
2. The Round 3 paragraph ends "Verdict stays FAIL until a round-3 verifier re-reads the regenerated file". This round-3
   reading is PASS_WITH_NOTES, so that line is now stale and should be updated by the coordinator.
3. One hand-typed number remains in `make_results.py`, unchanged since round 2 and outside the round-3 scope: "at D = 3 and
   10 us it is within about 0.1 us of D". From `summary.json`: n = 1e4 D = 3: 12 ns off; n = 1e5 D = 3: 49 ns; n = 1e5
   D = 10: 99 ns; but n = 1e4 D = 10: 10559 ns, 559 ns off. The sentence is wrong for that one cell (`item6/check_extra.log`).
   No hypothesis outcome depends on it.
4. `RESULTS.old` is not in Git, so the round-2 reading rests on the coordinator's copy plus the two supports listed above.
5. Rounding: the sentence's "-0.1" is -0.085 and "-100.0" is -99.975; these are one-decimal roundings, as printed.
6. Carried over from rounds 1 and 2 and not re-examined here: single replicate at n = 1e5 for every D, no D between 0 and
   1 us, no frequency control, shared container, H1 and H2 targets not run, no bench.record.

## Cost of this round (local development check, [pcc:unverified])

`python3 -I item6/check_round3.py`: exit 0, wall 1.4 s, CPU 1.4 s, load average at start 3.58 3.01 1.89, at end 3.61 3.03 1.90
(the run whose output is in `check_round3.log`; the first complete run took wall 3.6 s, CPU 1.7 s). `item6/check_b.sh`: exit 0, wall 0.29 s, load average 3.28 2.84 1.75
at start and end. `item6/check_extra.py`: exit 0. No timed server run was made, so there are no timing results of this round.
