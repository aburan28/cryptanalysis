# RSAORC item 7: load-matched timing rerun, preregistered protocol

**Local development check, not a benchmark record, [pcc:unverified].** Frozen 2026-11-29 before any item-7 timing run.
Answers RED_TEAM.md findings 5 (control not load-matched, one run deep), 6 (resolution is a property of the 21-pair
rule), 7 (D axis uncalibrated, server-side cost never measured) and the LEAD-4 card section "Deviations and amendments".
No threshold of the card or of the earlier runs is moved: alpha stays 0.001, the 21-pair Bonferroni rule stays, the
D = 0 pass rule stays "no flag". New here are one added primary test, the paired design, the server-side timer.

Scope (CLAUDE.md "Authorized target scope"): loopback `127.0.0.1` only, the seeded throwaway 2048-bit key
(`rsaorc/item7/key/0`), the lab's own planted server. No other host, no real key.

## Frozen files

- `seeds.json` (sha256 `528ded066baad7299187dc1d56247773fb19c2addfd310493f51f899d546bec9`), written by
  `python3 tools/rsa_oracle/run_panel.py --pairs --seeds-only --n1 10000` at 12:33:12Z, before any server started.
  Policy `isogeny-labs/experiment-seeds/v1`, PRNG MT19937 (`random.Random`), base seed 20261207 (fresh; earlier runs
  used 20261129 and 20261203), 113 named streams, the 24-run schedule, and the sha256 of `server.py`, `detector.py`,
  `rsaorc_stats.py`, `run_panel.py`. `run_panel.py --pairs` refuses to run if the manifest on disk differs from what it
  would write or if a source hash differs.
- Stream families: `rsaorc/item7/key/0` (key); `rsaorc/item7/schedule/<block>` (block randomisation);
  `rsaorc/item7/ct/<pair>/<class>/0` (ciphertext class streams, shared by both runs of a pair: paired public workload,
  byte-identical ciphertexts in the same round order); `rsaorc/item7/<arm>/<pair>/<member>` (per-run visiting order of
  the 7 cells in a round; member 0 = first-listed D of the pair).

## Design

- Server: `server.py --mode planted --delay-us D --handler-timing`. Every request makes identical calls on both paths
  (`spin_us(D * (1 - valid))`); with `--handler-timing` it additionally reads `perf_counter_ns` at request-received,
  before the spin and after the spin, on every request, and logs (handler_ns, spin_ns). The log is fetched with op `T`
  after the run and stored in the raw file (RSAORC2). The extra reads are on both paths and in every arm, including
  D = 0.
- D ladder {0, 1, 3} us. n = 10^4 samples per class, 7 classes (valid, bad_header, zero_early, no_zero, short_pad,
  other_len, empty_msg), 300 warm-up rounds discarded. Delayed classes (bad-padding path): bad_header, zero_early,
  no_zero, short_pad. Not delayed: valid, other_len, empty_msg.
- 4 blocks x 3 pairs x 2 runs = 24 runs. Pair types: D0vD0 (A/A-style null), D0vD1, D0vD3. Within a block the order of
  the 3 pairs and, inside each pair, which member runs first are shuffled from `rsaorc/item7/schedule/<block>` (result
  frozen in `seeds.json` panel.runs). D = 0 appears in 16 runs, D = 1 and D = 3 in 4 runs each. All runs strictly
  sequential, client pinned to CPU 0, server to CPU 2.
- Host: nothing else may run. `/proc/loadavg` is read before the first run; if the 1-minute load is above 1.0, wait up
  to 10 minutes and record what was seen. Every run records `/proc/loadavg` before and after, the per-CPU busy fraction
  from `/proc/stat` over the run, client wall and CPU, server CPU. A load mismatch between D arms is reported, not
  corrected.

## Tests (frozen)

1. **PRIMARY, one test per run.** Pooled two-sided Mann-Whitney U, all samples of the 4 delayed classes (n = 40 000)
   against all samples of the 3 other classes (n = 30 000), alpha = 0.001, no multiplicity correction. Run
   "primary-flagged" iff p < 0.001 (sign of the shift reported; a wrong-sign flag is reported as such and still counts
   as a flag). D "primary-flagged" iff all 4 of its runs are and the D = 0 control passes. **D = 0 control passes iff 0 of
   the 16 D = 0 runs is primary-flagged.** If it fails, no resolution is claimed and the failure is the result.
   Instrument resolution at n = 10^4 = smallest D in {1, 3} us that is primary-flagged (an upper bound when D = 1 is
   flagged: no D strictly between 0 and 1 us is run).
2. **SECONDARY.** The earlier 21-pair Bonferroni rule, unchanged: run flagged iff any of the 21 within-server class-pair
   Mann-Whitney tests has Bonferroni-adjusted p < 0.001. Same all-runs rule per D, same control rule (0 of 16).
3. **Reported, not decision rules:** Friedman test across classes; the 12 expected-differ and 9 expected-same pairs;
   per-pair (12 pairs) pooled-test flags; the A/A-style null from the 4 D0vD0 pairs (8 runs): pooled z and p of every
   run and the within-pair difference of the client-side shift; first-versus-second-half drift per cell.

## Realised D (frozen definitions)

- Server-side shift of a run = median(handler_ns | delayed classes) - median(handler_ns | other classes).
  Server-side realised D of a D run = its shift minus the shift of its pair partner (the D = 0 member), i.e. paired;
  also given minus the mean shift of all 16 D = 0 runs. The same for the spin time alone (spin_ns).
- Client-side shift = pooled median difference (delayed minus other) of the round-trip times; client realised D likewise
  paired against the D = 0 partner.
- Reported as median (and min, max) over the runs of each D, in ns, against nominal D = 1000, 3000 ns.

## Outputs

`run_results.json` and `raw/*.bin.gz` (written by the runner); `results.json` and `RESULTS.md` written by
`make_item7_results.py`, which re-reads every raw file, checks its sha256, recomputes every pooled test, 21-pair test and
server-side median from the raw bytes, and aborts on any mismatch with the runner's numbers.

## Retained as it is

Failed or misaligned runs (client failures > 0, server log count mismatch) are reported and kept. Only a run that
crashes before completing may be repeated, with the same streams; both attempts are kept and named. No arm, seed,
rule or threshold is changed after the first run. Anything run outside this schedule is labelled exploratory.

## Budget

90 min total; 24 runs at about 1 minute each (earlier n = 10^4 runs took 55 to 66 s wall).

## What this does NOT do

No benchrec record, S3 push, checkpoint, replay certificate or validator report (no store in this container); no
matched rho (nothing here is an ECDLP or IC measurement). rustls and Go targets (H2) and the Bleichenbacher driver
(H1) are still not built.
