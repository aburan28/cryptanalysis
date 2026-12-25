# VERIFY item 7 (RSAORC load-matched timing rerun): independent adversarial verification

**Verdict: PASS_WITH_NOTES.** No blocking issue found. Every number in `item7/RESULTS.md` that I checked reproduces from the raw bytes with an independent parser and Mann-Whitney implementation, and from a fresh-seed re-run. Notes below are interpretation and hygiene issues, none of which changes an outcome.

All numbers here: **local development check, not a benchmark record, [pcc:unverified]**. Verifier: Sonnet 5.5 subagent, 2026-11-29, host 4 vCPU Xeon 2.10 GHz, loopback only, public/seeded throwaway key only (`rsaorc/item7/key/0`, seeded `random.Random`, not secret). No git commit/push/stash/checkout/reset, no benchrec/checkpoint/S3.

## Files written

- This file only inside the project: `/home/user/cryptanalysis/research/rsa_classical_leads_20261129/rsaorc/VERIFY-item7.md`.
- Scratch (outside the project, scratchpad `/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/v7/`): `seeds.json` (my frozen manifest, sha256 `0611a18d662365fd9af55a7937a47440d762dbe16183481e33bb9b4224cb0594`), my re-run's `run_results.json`, `raw/*.bin.gz` (12 files), `run.log`, `stdout.log`, `exit.txt`, and my analysis scripts `indep.py`, `drive_impl.py`, `mine.py`, `more.py`.
- Side effect to disclose: running `run_panel.py` and `test_stats.py` from `tools/rsa_oracle/` may have refreshed `tools/rsa_oracle/__pycache__/*.pyc` (directory already existed). No source file was edited. The implementer's `item7/seeds.json` sha256 is still `528ded06...6bec9` after my work, and all four frozen source hashes (server.py, detector.py, rsaorc_stats.py, run_panel.py) still equal `seeds.json` `source_sha256`.

## What I read first

`REPORT.md`, `RED_TEAM.md` (findings 4 to 7), `LEAD-4-RSAORC-oracle-harness.md` (card and its "Deviations and amendments"), `item7/PROTOCOL.md`, `item7/RESULTS.md`, `item7/run.log`, `item7/seeds.json`, `server.py`, `detector.py` (collect, pooled_test, server timing alignment), `run_panel.py` (`build_manifest_pairs`, `run_pair_member`, `pairs_main`, `ITEM7_PRIMARY_RULE`), `rsaorc_stats.mann_whitney`, the git diff of the tools edits, and the rule application in `make_item7_results.py`.

## Commands and exit codes

| # | command | exit | note |
|:--|:--|--:|:--|
| 1 | `cat /proc/loadavg` (13:01:46Z) | 0 | 0.18 0.64 0.83 before any work |
| 2 | `python3 tools/rsa_oracle/run_panel.py --pairs --seeds-only --n1 10000 --blocks 2 --base-seed 20261211 --outdir <scratch>/v7` (13:02:31Z) | 0 | my manifest written before any server start: 57 streams, 12 runs; implementer's seeds.json untouched |
| 3 | `python3 tools/rsa_oracle/run_panel.py --pairs --n1 10000 --blocks 2 --base-seed 20261211 --outdir <scratch>/v7` (13:02:39Z to 13:14:58Z) | 0 (`exit.txt`) | 12 runs; total wall 738.3 s; loadavg at start 0.03 0.46 0.74, at end 0.97 0.99 0.93 (the experiment's own load) |
| 4 | `python3 -I drive_impl.py` (own numpy parser and Mann-Whitney over the implementer's 24 raw files) | 0 | 1.9 s |
| 5 | `python3 -I mine.py` (same code over my 12 raw files) | 0 | |
| 6 | `python3 -I more.py` (21-pair counts, Stouffer, repair re-analysis) | 0 on second run | first run failed on a `%` format error in my own script (fixed, rerun) |
| 7 | `python3 tools/rsa_oracle/test_stats.py` | output "Ran 14 tests ... OK" | exit code of python not captured (piped to tail; tail exit 0) |
| 8 | in-process micro-benchmark of `perf_counter_ns` / `spin_us`, pinned to cpu 3 | 0 | see check E |

Deviation from the implementer's design in my re-run: 2 blocks instead of 4 (12 runs instead of 24) so that it fits the 20 minute budget; everything else (n = 10^4 per class, 7 classes, 300 warm-up rounds, cpu 0 client and cpu 2 server, D ladder 0/1/3, pair types, block randomisation, primary and secondary rules, alpha = 0.001) is the same code; base seed 20261211 (fresh, not used by earlier runs 20261129, 20261203, 20261207).

## A. Raw data integrity and independent recomputation (implementer's 24 runs)

My parser (numpy, struct layout from the `save_raw` docstring, not `make_item7_results.load_raw`) and my Mann-Whitney (midranks via argsort, tie correction, continuity correction 0.5, erfc p) share no code with the implementer's pipeline.

- sha256 of all 24 raw files equals `run_results.json` `raw_sha256`: **24/24**.
- Each file parses with no trailing bytes; every run: n = 10 000 rounds, k = 7 cells, 0 failed queries (negative times), 0 negative server log entries (all runs "aligned: 72100 entries" = (300 + 10 000) x 7).
- Pooled primary z of all 24 runs: **max |my z - runner z| = 0.0** (identical to printed precision), 0 flag mismatches, 0 mismatches of the 21-pair secondary flag (any adjusted p < 0.001).
- Counts reproduce exactly: D = 0 primary 0/16, 21-pair 0/16; D = 1 primary 0/4, 21-pair 0/4; D = 3 primary 4/4, 21-pair 2/4 (runs 11 and 12 by file number; runs 00 and 19 have z 4.97 and 5.68, flagged by the primary test only).
- z summaries: D = 0 median 0.34, min -0.90, max 1.29, sd 0.595 (results.json 0.5954), D = 1 median 2.13 [1.61, 2.65], D = 3 median 5.95 [4.97, 7.90]. Stouffer: D = 1 4.253 (p 2.11e-05), D = 0 1.190 (p 0.234): equal to RESULTS.
- Expected-differ pair flags (12 pairs per run, own recomputation): D = 0 0/192, D = 1 0/48, D = 3 10/48: equal to RESULTS table.
- Server-side realised D, paired against the pair's D = 0 run (median [min, max], ns): D = 1 handler 451.8 [163, 1052], spin 700.0 [690, 711], client 549.0 [388, 2399]; D = 3 handler 2485.8 [2018, 3406], spin 2629.5 [2615, 2653], client 2398.5 [2308, 2760]. Against the mean of all 16 D = 0 runs: D = 1 handler 655.2, spin 699.6, client 738.6; D = 3 handler 2416.5, spin 2629.1, client 2275.4. All equal to RESULTS section 3.
- A/A-style null (4 D0vD0 pairs): within-pair client shift differences -74, +666, -384, +1502 ns (sd 841), handler -596, +286, +304, +651 (sd 532): equal.
- Alignment of the server log to the client's round order is validated by the data themselves: median spin per class at D = 1 is 1756 to 1757 ns for bad_header, zero_early, no_zero, short_pad and 1056 to 1058 ns for valid, other_len, empty_msg; at D = 3 3714 to 3716 vs 1087 to 1088; at D = 0 all seven classes 1023 to 1026. A misaligned log could not give that pattern.
- Cost table (wall 56.9 to 63.0 s per run, panel 1461.1 s; client CPU 20.8 to 22.6 s; server CPU 32.8 to 37.5 s; max 1-minute load at any boundary 1.11; background cpu1/cpu3 busy fraction mean 0.0053, max 0.0113): equal to RESULTS.
- Scope: every run's server info has the same `n_sha256` (`07b65e2a...1bc4`), key seed 7248377116104600078 (stream `rsaorc/item7/key/0`), affinity cpu 2, `handler_timing` true; client host `127.0.0.1` only (`assert_loopback` in `detector.py`, bind `127.0.0.1` in `server.py`). No non-loopback or real key anywhere.
- The 2026-11-29 repair raw (RSAORC1, n = 10^4) exploratory pooled re-analysis reproduces: D = 0 z +0.78, +0.06, -0.29 (0/3 flagged); D = 1 +4.03, +1.08, +2.85 (1/3 flagged); D = 3 +10.28 (1/1). The repair run's own "0/36 pairwise, 635 ns" statement is from the earlier `repair/results.json` and I did not re-check it.

## B. Independent replication with fresh seeds (my 12 runs, base seed 20261211)

Frozen manifest (sha256 above) written before any server start; all 12 runs completed, 0 failed queries, all raw sha256 equal to my `run_results.json`, my z equal to my runner's z.

| D (us) | runs | primary flagged | 21-pair flagged | pooled z |
|--:|--:|--:|--:|:--|
| 0 | 8 | 0/8 | 0/8 | -0.47, -0.31, +0.72, +0.21, -0.43, -0.15, -0.29, +0.69 (mean -0.00) |
| 1 | 2 | 0/2 | 0/2 | +0.88, +2.48 |
| 3 | 2 | 2/2 | 2/2 | +7.46, +6.87 |

Paired server-side realised D, my runs: spin only D = 1 665 and 714 ns, D = 3 2630 and 2635 ns (implementer: 700 and 2630 median); handler D = 1 190 and 788, D = 3 3635 and 2585; client D = 1 -975 and +544, D = 3 4034 and 2179 (client and handler estimates are noisy, as the implementer said; the spin estimates are tight). Wall 57.1 to 61.8 s per run, client CPU 20.7 to 22.3 s, server CPU 33.6 to 36.5 s, background cpu1/cpu3 busy at most 0.0125, load at boundaries 0.03 to 1.10. Qualitative outcome identical to item 7: control not flagged, D = 1 not flagged, D = 3 flagged. This is a 2-block replicate (fewer runs), so it cannot reproduce the "all 4 runs" rule; it is a consistency check, not a second resolution claim.

## C. Do the controls control what they claim

- D = 0 control: the server executes identical calls on both paths (`spin_us(delay * (1 - valid))`, timers on both paths and in every arm, including D = 0), ciphertexts byte-identical inside a pair (class streams `rsaorc/item7/ct/<pair>/<class>/0` shared by both members, same RNG draw count per round, same key), member order randomised. Control passes under the frozen rule (0/16 primary, 0/16 21-pair) and my own 0/8 agrees. It is a valid false-positive control for this instrument.
- Positive control: D = 3 flagged in 4/4 (mine 2/2) and the server log confirms the delay is applied only to the bad-padding classes. Valid.
- Negative case worth recording: the control's pass says little beyond "false-positive rate at alpha = 0.001 is plausibly small": 0/16 bounds the rate only to about 17 % (95 % one-sided). The implementer's further reading, "null z sd 0.60 so the test is conservative", rests on 16 z values that are not independent (the two members of a pair share ciphertexts); under independence the 95 % CI for the sd is about [0.44, 0.92]. The inference is plausible and is labelled as read from the D = 0 runs, but should not be quoted as a calibration. See note 2.
- Rule application: `make_item7_results.py` applies exactly the frozen rules (D flagged iff all runs flagged and control 0/16; resolution = smallest of {1, 3} flagged; control failure voids the claim). `ITEM7_PRIMARY_RULE` in `run_panel.py` (frozen by hash) reads the same as PROTOCOL.md. Alpha 0.001 unchanged; the 21-pair rule is unchanged as secondary. **No preregistered threshold was moved.**
- Timing of freeze: `seeds.json` mtime 12:33:12.1, `PROTOCOL.md` 12:33:42.0, first run start 12:33:48 (log), first raw file 12:34:51. Frozen before data (by 6 s for PROTOCOL.md); the pooled test and thresholds were fixed in code earlier (source hashes in the manifest).

## D. Checks against the success/blocking criteria

- A number that does not reproduce: none (every RESULTS number I recomputed matches; the unchecked ones are listed below).
- A success without an exact verification: the item claims no success of an attack, only an instrument measurement; none to verify exactly. The headline outcome is negative for D = 1 under the frozen rule, stated as such.
- A negative control that "passes": the D = 0 control passes legitimately, and its power is limited (above).

## E. The "30 % shortfall is inside the server timer" explanation

Implementer's claim (labelled a hypothesis, untested): the deadline is taken from one clock reading and the first loop check comes one clock call later. My in-process micro-benchmark (pinned cpu 3, host load 0.34, not the server): consecutive `perf_counter_ns` reads differ by a median 111 ns; `spin_us(0)` elapsed median 443 ns, `spin_us(1)` 1239 ns, `spin_us(3)` 3235 ns, i.e. realised D = 796 ns at nominal 1000 and 2792 ns at nominal 3000, a constant deficit of about 200 ns, the size of two clock calls. The deficit is real and constant, consistent with the hypothesis in direction and mechanism; in the server it is larger (300 and 370 ns) because the `spin_us(0)` baseline there is 1024 ns (clock calls after socket I/O are slower). I did not test the hypothesis separately in the server.

## Notes (non-blocking)

1. **"Resolution = 3 us" is largely a property of the frozen all-4-runs rule at D = 1.** Observed D = 1 pooled z has mean 2.13 (item 7) so a single run exceeds z 3.29 with probability roughly 0.12, and all 4 with probability about 2e-4. The frozen outcome is correctly stated as "not resolved under the frozen rule"; it must not be read as "1 us undetectable". Exploratory context (not a decision rule): all 9 D = 1 pooled z known to me are positive (item 7: 1.61, 2.58, 2.65, 1.67; repair: 4.03, 1.08, 2.85; my re-run: 0.88, 2.48). RESULTS says this correctly (Stouffer labelled exploratory).
2. **Calibration wording.** D = 0 mean z is +0.30 over the 16 item-7 runs (12 of 16 positive, t about 2.0 on 15 df, not significant) but -0.00 over my 8 D = 0 runs; sd 0.595 (item 7). Treat "conservative test" as plausible, not established.
3. **"No number in RESULTS.md is typed by hand" is not literally true.** The findings 5/6/7 paragraph in `make_item7_results.py` contains typed prose including "about 0.7 us and 2.6 us" and "the red-team expectation ... is not confirmed". The values match the data (700 and 2630 ns spin), so this is a wording and provenance defect only.
4. **Small unexplained drift in not-delayed spin time with D**: median spin of valid, other_len, empty_msg is 1025 (D = 0), 1056 (D = 1), 1087 (D = 3) ns. It does not affect within-run shifts, which are what realised D uses, but it is the same code path in every arm and is not discussed.
5. **Design departures, disclosed by the implementer:** n = 10^4 only (the card's H3 resolution is stated at n = 10^5, and REPORT.md's next step was three pairs at n = 10^5); 4 pairs per D instead of 3; D = 0 and D > 0 members are sequential about 1 minute apart, so "load-matched" means interleaved on identical ciphertexts with a quiet background (cpu1/cpu3 at most 0.011), not simultaneous.
6. **Panel exit code was not captured** by the implementer; `run_results.json` exists with 24 complete records and `run.log` ends with "wrote run_results.json; total wall 1461s". I treat the panel as completed. No server process was left running (checked with `pgrep` after my runs; none).
7. **Shared code means "0 mismatches" in `make_item7_results.py` is not independent** (runner and aggregator both call `det.analyze`); my numpy re-implementation is, and agrees.
8. **Stale doc string:** `detector.py` `CLASS_DOC["valid"]` says PS 190 B, `build_block` uses `K - 3 - L_MSG` = 221 bytes. Cosmetic.
9. **Required by CLAUDE.md and not done by the implementer:** session-log entry in `docs/session-logs/2026-11-29.md`, commit of `item7/` and the `tools/rsa_oracle` edits (source state at run time is pinned only by the hashes in `item7/seeds.json`), benchrec record, S3, replay certificate, validator report, matched rho. None is possible in this container; the main session should do them. The H1 Bleichenbacher driver and H2 rustls/Go targets remain not built.

## What I could not do

- No S3, benchrec, checkpoint or replay certificate (no store). A byte-level replay of the implementer's exact manifest (base seed 20261207) was not attempted: it takes about 24 minutes, over my 20 minute budget; I replayed a fresh-seed 2-block version instead.
- I did not verify "byte-identical ciphertexts inside a pair" from data (ciphertexts are not stored in the raw file); I verified it by reading the stream and RNG logic.
- I did not re-check the repair run's own reported numbers (`repair/results.json`), only the pooled re-analysis from the repair raw files.
- I did not test the spin-timer hypothesis inside the server, only in-process.
