# RSAORC timing-detector panel: results

**local development check, not a benchmark record, [pcc:unverified].** Produced by `tools/rsa_oracle/run_panel.py` in a shared container; no S3, no benchrec record, no replay certificate, no validator report, no matched rho. Nothing here is a leaderboard or benchmark claim and nothing here concerns a deployed system.

**Status after the 2026-11-29 repair (see the final section).** The original planted arms are superseded: the planted server ran a spin and two clock reads only on the bad-padding path, so it leaked at D = 0 and the "resolution <= 1 us" headline was wrong. H3 below comes from a repaired server, a D = 0 control and fresh seeds. H2 is `not_tested`.

## Setup

- host: Intel(R) Xeon(R) Processor @ 2.10GHz, 4 CPUs, Python 3.13.18, cryptography 50.0.1, bundled OpenSSL 4.0.2 25 Aug 2026, system libcrypto OpenSSL 3.0.13 30 Jan 2024
- client pinned to CPU [0], servers to CPU 2 (same CPU for every server, so A and B differ only by process); no frequency control available (no cpufreq in this container); other agents' jobs shared the container during both runs and were not pinned away from these CPUs
- servers: loopback 127.0.0.1, throwaway 2048-bit key from a frozen seed (seeded `random.Random` primes: reproducible, not secret), same key on every server of an arm
- raw RSA for `leaky`/`planted` is system libcrypto `RSA_private_decrypt(RSA_NO_PADDING)` via ctypes, then unpadding in Python; `correct` is `cryptography` PKCS1v15 decrypt (bundled OpenSSL) with implicit rejection and a constant response byte
- `planted` (repaired): every request runs `spin_us(delay * (1 - valid))`, so both paths make the same calls (one `perf_counter_ns` for the deadline, one for the loop test) and `--delay-us 0` has no planted delay and no path asymmetry by construction
- classes (7): valid, bad_header, zero_early, no_zero, short_pad, other_len, empty_msg
- test: Mann-Whitney U (pure Python, normal approx.) per class pair, Bonferroni over the pairs of its family (21 within a server, 7 across the A/A servers); verdict `distinguishable` iff adjusted p < 0.001; Friedman test across classes (rounds as blocks) reported separately
- seeds (policy isogeny-labs/experiment-seeds/v1, MT19937): original run `seeds.json` base 20261129 (leaky, correct); repair run `repair/seeds.json` base 20261203 (planted ladder); both written before any server started
- time recorded for every run: wall seconds and CPU seconds (client process, and each server process from `/proc/<pid>/stat`)

## Runs

### Original run (leaky and correct arms; unchanged server code paths)

| run | n/class | wall s | wall s/server | client CPU s | server CPU s | failures | verdict(s) | flagged pairs | Friedman p |
|:--|--:|--:|--:|--:|--:|--:|:--|:--|:--|
| leaky_n1_rep0 | 10000 | 55.8 | 55.8 | 20.9 | leaky:31.3 | 0 | leaky:distinguishable | leaky:15/21 | leaky:<1e-300 |
| correct_n1_rep0 | 10000 | 98.1 | 49.1 | 25.4 | A:33.0, B:33.0 | 0 | A:not_distinguishable, B:not_distinguishable, A/A:not_distinguishable | A:0/21, B:0/21, A/A:0/7 | A:0.29, B:0.49 |
| correct_n1_rep1 | 10000 | 91.7 | 45.8 | 23.7 | A:31.5, B:31.5 | 0 | A:not_distinguishable, B:not_distinguishable, A/A:not_distinguishable | A:0/21, B:0/21, A/A:0/7 | A:0.039, B:0.74 |
| correct_n1_rep2 | 10000 | 89.4 | 44.7 | 22.9 | A:30.9, B:30.9 | 0 | A:not_distinguishable, B:not_distinguishable, A/A:not_distinguishable | A:0/21, B:0/21, A/A:0/7 | A:0.54, B:0.77 |
| correct_n2_rep10 | 100000 | 977.9 | 488.9 | 245.9 | A:319.8, B:319.6 | 0 | A:not_distinguishable, B:not_distinguishable, A/A:not_distinguishable | A:0/21, B:0/21, A/A:0/7 | A:0.00051, B:0.0001 |

### Repair run (planted ladder, repaired server, D = 0 control, fresh seeds)

| run | n/class | wall s | wall s/server | client CPU s | server CPU s | failures | verdict(s) | flagged pairs | Friedman p |
|:--|--:|--:|--:|--:|--:|--:|:--|:--|:--|
| planted1000_n1_rep0 | 10000 | 97.2 | 97.2 | 21.1 | planted:73.2 | 0 | planted:distinguishable | planted:12/21 | planted:<1e-300 |
| planted100_n1_rep0 | 10000 | 59.3 | 59.3 | 20.7 | planted:36.1 | 0 | planted:distinguishable | planted:12/21 | planted:<1e-300 |
| planted10_n1_rep0 | 10000 | 56.8 | 56.8 | 21.0 | planted:32.9 | 0 | planted:distinguishable | planted:12/21 | planted:<1e-300 |
| planted3_n1_rep0 | 10000 | 55.6 | 55.6 | 20.5 | planted:32.3 | 0 | planted:distinguishable | planted:11/21 | planted:1.5e-50 |
| planted1_n1_rep0 | 10000 | 54.7 | 54.7 | 20.5 | planted:31.8 | 0 | planted:not_distinguishable | planted:0/21 | planted:3.8e-06 |
| planted0_n1_rep0 | 10000 | 54.8 | 54.8 | 20.5 | planted:31.7 | 0 | planted:not_distinguishable | planted:0/21 | planted:0.5 |
| planted1_n1_rep1 | 10000 | 54.4 | 54.4 | 20.2 | planted:31.6 | 0 | planted:not_distinguishable | planted:0/21 | planted:0.013 |
| planted0_n1_rep1 | 10000 | 58.1 | 58.1 | 22.0 | planted:33.0 | 0 | planted:not_distinguishable | planted:0/21 | planted:0.63 |
| planted1_n1_rep2 | 10000 | 61.6 | 61.6 | 21.9 | planted:33.0 | 0 | planted:not_distinguishable | planted:0/21 | planted:7.3e-06 |
| planted0_n1_rep2 | 10000 | 66.1 | 66.1 | 20.9 | planted:32.7 | 0 | planted:not_distinguishable | planted:0/21 | planted:0.29 |
| planted10_n2_rep10 | 100000 | 619.4 | 619.4 | 204.7 | planted:320.0 | 0 | planted:distinguishable | planted:12/21 | planted:<1e-300 |
| planted3_n2_rep10 | 100000 | 572.7 | 572.7 | 201.4 | planted:315.7 | 0 | planted:distinguishable | planted:12/21 | planted:<1e-300 |
| planted1_n2_rep10 | 100000 | 563.5 | 563.5 | 198.0 | planted:308.2 | 0 | planted:distinguishable | planted:12/21 | planted:5.5e-67 |
| planted0_n2_rep10 | 100000 | 534.9 | 534.9 | 194.7 | planted:305.2 | 0 | planted:not_distinguishable | planted:0/21 | planted:0.25 |

Repair run total wall 2951 s; load average at start [1.5908203125, 1.966796875, 2.111328125].

## H1 (Bleichenbacher driver, positive control)

**not_tested.** The adaptive driver is out of scope for this run. The `leaky` server exposes the oracle (one-byte response 0x01 ok, 0x02 bad padding, 0x03 short message) for a later driver.

## H2 (negative control)

**Outcome: not_tested.** The card's H2 names rustls 0.23.x and Go `crypto/rsa` with an A/A pair of rustls servers; none was built or run. The only correct-arm server that was run is a different library (cryptography/OpenSSL), so it does not decide H2.

### Separate observation: cryptography 50.0.1 / OpenSSL 4.0.2 (not an H2 result)

Pairwise result: no class pair distinguishable (adjusted p < 0.001) on A, B or A/A in any run. Secondary Friedman test across the 7 classes at n = 10^5: A p = 0.00051, B p = 0.0001. Status: unresolved: pairwise null, Friedman p < 0.001 on both servers at n = 1e5; not a finding and not a negative-control pass; needs fresh seeds and a replicate.

| stage | rep | n/class | A verdict (flagged) | A Friedman p | B verdict (flagged) | B Friedman p | A/A verdict (flagged of 7) |
|:--|--:|--:|:--|--:|:--|--:|:--|
| n1 | 0 | 10000 | not_distinguishable (0) | 0.29 | not_distinguishable (0) | 0.49 | not_distinguishable (0) |
| n1 | 1 | 10000 | not_distinguishable (0) | 0.039 | not_distinguishable (0) | 0.74 | not_distinguishable (0) |
| n1 | 2 | 10000 | not_distinguishable (0) | 0.54 | not_distinguishable (0) | 0.77 | not_distinguishable (0) |
| n2 | 10 | 100000 | not_distinguishable (0) | 0.00051 | not_distinguishable (0) | 0.0001 | not_distinguishable (0) |

A/A false-positive floor over 28 cross-server same-class pairs: 0 flagged after Bonferroni; raw p<0.05: 1 (null expectation 1.40); raw p<0.001: 0 (null expectation 0.028); largest |median difference| 1418 ns. Pairs within one run share a clock and are not independent. This floor is for the OpenSSL pair, not for rustls.

## H3 (sensitivity, planted delay on the bad-padding path), repair run

Per run:

| D us | stage | rep | n/class | expected-differ flagged | expected-same flagged | signed realised shift ns | mean abs z | max abs z (differ / same) | Friedman p | valid robust sd ns | pred. MDE ns (50%/80%) |
|--:|:--|--:|--:|:--|:--|--:|--:|:--|:--|--:|:--|
| 1000 | n1 | 0 | 10000 | 12/12 | 0/9 | 1013846 | 122.17 | 122.26 / 0.74 | <1e-300 | 40236 | 2368 / 2858 |
| 100 | n1 | 0 | 10000 | 12/12 | 0/9 | 101590 | 92.07 | 92.59 / 0.88 | <1e-300 | 43202 | 2543 / 3069 |
| 10 | n1 | 0 | 10000 | 12/12 | 0/9 | 10559 | 17.67 | 19.58 / 1.71 | <1e-300 | 46904 | 2761 / 3332 |
| 3 | n1 | 0 | 10000 | 11/12 | 0/9 | 2988 | 5.55 | 7.35 / 2.22 | 1.5e-50 | 43359 | 2552 / 3080 |
| 1 | n1 | 0 | 10000 | 0/12 | 0/9 | 1025 | 2.18 | 3.58 / 1.78 | 3.8e-06 | 38497 | 2266 / 2735 |
| 1 | n1 | 1 | 10000 | 0/12 | 0/9 | 333 | 1.06 | 2.69 / 1.99 | 0.013 | 38499 | 2266 / 2735 |
| 1 | n1 | 2 | 10000 | 0/12 | 0/9 | 547 | 1.54 | 2.58 / 1.52 | 7.3e-06 | 34989 | 2059 / 2486 |
| 0 | n1 | 0 | 10000 | 0/12 | 0/9 | 216 | 0.47 | 1.38 / 0.97 | 0.5 | 38122 | 2244 / 2708 |
| 0 | n1 | 1 | 10000 | 0/12 | 0/9 | -11 | 0.27 | 0.61 / 0.61 | 0.63 | 55551 | 3270 / 3946 |
| 0 | n1 | 2 | 10000 | 0/12 | 0/9 | -187 | 0.62 | 1.49 / 1.43 | 0.29 | 28353 | 1669 / 2014 |
| 10 | n2 | 10 | 100000 | 12/12 | 0/9 | 10099 | 79.43 | 80.73 / 1.65 | <1e-300 | 33475 | 623 / 752 |
| 3 | n2 | 10 | 100000 | 12/12 | 0/9 | 3049 | 22.24 | 23.12 / 1.75 | <1e-300 | 35917 | 669 / 807 |
| 1 | n2 | 10 | 100000 | 12/12 | 0/9 | 710 | 6.59 | 7.41 / 1.03 | 5.5e-67 | 27205 | 506 / 611 |
| 0 | n2 | 10 | 100000 | 0/12 | 0/9 | -106 | 0.73 | 1.51 / 1.18 | 0.25 | 28788 | 536 / 647 |

Pooled over replicates, n = 10000/class (signed realised shift = median of the bad-padding-path class minus median of the valid-path class, mean over the 12 expected-differ pairs):

| D us | replicates | expected-differ flagged (pooled) | replicates with a flag | expected-same flagged (pooled) | signed realised shift ns | shift minus D = 0 shift ns | mean abs z | max abs z (differ / same) |
|--:|--:|:--|--:|:--|--:|--:|--:|:--|
| 1000 | 1 | 12/12 | 1/1 | 0/9 | 1013846 | 1013840 | 122.17 | 122.26 / 0.74 |
| 100 | 1 | 12/12 | 1/1 | 0/9 | 101590 | 101584 | 92.07 | 92.59 / 0.88 |
| 10 | 1 | 12/12 | 1/1 | 0/9 | 10559 | 10553 | 17.67 | 19.58 / 1.71 |
| 3 | 1 | 11/12 | 1/1 | 0/9 | 2988 | 2982 | 5.55 | 7.35 / 2.22 |
| 1 | 3 | 0/36 | 0/3 | 0/27 | 635 | 629 | 1.59 | 3.58 / 1.99 |
| 0 | 3 | 0/36 | 0/3 | 0/27 | 6 | 0 | 0.45 | 1.49 / 1.43 |

Pooled over replicates, n = 100000/class (signed realised shift = median of the bad-padding-path class minus median of the valid-path class, mean over the 12 expected-differ pairs):

| D us | replicates | expected-differ flagged (pooled) | replicates with a flag | expected-same flagged (pooled) | signed realised shift ns | shift minus D = 0 shift ns | mean abs z | max abs z (differ / same) |
|--:|--:|:--|--:|:--|--:|--:|--:|:--|
| 10 | 1 | 12/12 | 1/1 | 0/9 | 10099 | 10205 | 79.43 | 80.73 / 1.65 |
| 3 | 1 | 12/12 | 1/1 | 0/9 | 3049 | 3156 | 22.24 | 23.12 / 1.75 |
| 1 | 1 | 12/12 | 1/1 | 0/9 | 710 | 817 | 6.59 | 7.41 / 1.03 |
| 0 | 1 | 0/12 | 0/1 | 0/9 | -106 | 0 | 0.73 | 1.51 / 1.18 |

**Headline (computed from the tables above):**

- n1: n = 10000/class: D = 0 control: 0/36 expected-differ pairs flagged, signed realised shift 6 ns, max |z| 1.49 (control passed); smallest D flagged in every replicate = 3 us; largest smaller D not flagged in every replicate = 1 us. Realised shift at D = 3 us: 2988 ns (minus the D = 0 value 2982 ns).
- n2: n = 100000/class: D = 0 control: 0/12 expected-differ pairs flagged, signed realised shift -106 ns, max |z| 1.51 (control passed); smallest D flagged in every replicate = 1 us; largest smaller D not flagged in every replicate: no D between 0 and the smallest flagged D was run (D = 0 is the control, not flagged). Realised shift at D = 1 us: 710 ns (minus the D = 0 value 817 ns).

Resolution here means the preregistered rule in `repair/seeds.json` (`panel.resolution_rule`): per stage: the resolution in nominal D is the smallest D >= 1 us such that EVERY replicate of that D has at least one expected-differ pair flagged (adjusted p < 0.001) AND the D = 0 control arm of the same stage has 0 flagged expected-differ pairs over all its replicates; if the D = 0 control flags any expected-differ pair, no nominal-D resolution is claimed (the planted offset is not removed). The realised shift is reported separately as the mean abs median difference minus the D = 0 value.

The predicted z assumes a small location shift in normal noise; obs/pred is informative only near the detection threshold. The realised shift is not D; it is measured directly from the medians (at D = 3 and 10 us it is within about 0.1 us of D; at D = 1 us it came out below 1 us, which is within about two median standard errors and was not investigated further).

H3 falsification clause (the card: the A/A arm shows a difference at the power of the planted D), evaluated on the planted arm's own nulls:

- n1: largest null |z| (D = 0 expected-differ pairs and all expected-same pairs) = 2.22 versus mean |z| = 5.55 at the smallest D with a flag (D = 3 us): not triggered
- n2: largest null |z| (D = 0 expected-differ pairs and all expected-same pairs) = 1.75 versus mean |z| = 6.59 at the smallest D with a flag (D = 1 us): not triggered

The measured resolution is for this loopback client/server pair (a Python server process in a shared container); it is not the resolution against a TLS stack or a remote host.

## Observations retained from the original run (checked by the independent verifier against the raw files)

- **H2 substitute: pairwise verdict vs Friedman.** On the cryptography/OpenSSL server the preregistered pairwise rule gives `not_distinguishable` in all four runs, while the secondary Friedman test is below 0.001 on both servers at n = 10^5 (see the table above). Mean ranks differ from the null value 4.0 by at most 0.03, with `empty_msg` and `other_len` lowest on both servers. Unresolved weak signal (message-length dependence or a non-stationarity artefact); not a finding; would need fresh seeds and a replicate.
- **Non-stationarity.** First-half versus second-half drift of the same cell gives log10 p between -0.1 and -22.6 at n = 10^4 and between -100.0 and -138.4 at n = 10^5 across both OpenSSL servers (A and B) in the original run; the host clock or load drifts over a run, so pairwise p-values are indicative only. The interleaved design makes drift common to all cells of a round. The repair run's drift is in `repair/results.json` (`drift_first_vs_second_half`).
- **Leaky positive control.** 15 of 21 class pairs flagged at n = 10^4; the response byte also differs by class (ok 0x01, bad padding 0x02, short message 0x03).
- **Run bookkeeping.** Original run: 13 runs, 0 failed queries, total wall 3312 s. Repair run: 14 runs, 0 failed queries, total wall 2951 s. Raw data is in `raw/` and `repair/raw/` (object store, not Git).

## Limits and failures

- single machine, shared container, 4 vCPUs; no frequency control, no isolation tier; other agents' jobs ran in the same container during both runs (unpinned processes were seen on CPUs 0-3; the 1-minute load average at the end of the repair runs ranged from 2.0 to 6.5)
- replication is thin: the original correct arm has 3 n = 10^4 replicates and one n = 10^5 run; in the repair run D = 0 and D = 1 have 3 replicates at n = 10^4 and one run at n = 10^5, every other D one run
- `correct` is cryptography/OpenSSL (implicit rejection) on loopback, not rustls or Go: H2 is `not_tested`
- `leaky` and `planted` use a different private-key engine (system libcrypto raw op + Python unpadding) from `correct`, so absolute timings are not comparable across those arms; only within-arm contrasts are meaningful
- the planted delay is an integer-microsecond Python busy-wait, so no D between 0 and 1 us was run; the resolution in nominal D is bracketed only at the granularity of the ladder (0, 1, 3, 10, 100, 1000 us)
- the Mann-Whitney test assumes exchangeable samples; autocorrelated, drifting timing noise inflates z, so p-values are indicative; the interleaved design, the D = 0 control and the expected-same pairs are the protections
- H1 (Bleichenbacher driver) not built; stage 2 (10^5) was preregistered only for the arms listed in each seeds.json
- the original-run stage-2 skip list, the 120 s rule and the conditional D ladder were the implementer's additions to the card, frozen in seeds.json before the data; the repair run drops the conditional rule
- no benchrec record, S3 upload, replay certificate or validator report: local development check
- no matched rho or other arm: an instrument check, not an ECDLP/IC comparison

## Superseded: original planted results (server leaked at D = 0)

These rows come from `results.json` and `raw/planted*` of the original run, whose server called `spin_us(delay)` and so read the clock twice only on the bad-padding path. Every row includes that asymmetry, about 1.6 us in the verifier's D = 0 control, and no D = 0 arm was run. Kept for the record; do not cite their `resolution <= 1 us` statement.

| D us | stage | rep | n/class | expected-differ flagged | expected-same flagged | signed realised shift ns | mean abs z | max abs z (differ / same) | Friedman p | valid robust sd ns | pred. MDE ns (50%/80%) |
|--:|:--|--:|--:|:--|:--|--:|--:|:--|:--|--:|:--|
| 1000 | n1 | 0 | 10000 | 12/12 | 0/9 | 1017624 | 121.87 | 121.90 / 0.79 | <1e-300 | 82740 | 4870 / 5878 |
| 100 | n1 | 0 | 10000 | 12/12 | 0/9 | 104410 | 75.11 | 75.74 / 1.69 | <1e-300 | 84813 | 4992 / 6025 |
| 10 | n1 | 0 | 10000 | 12/12 | 0/9 | 11032 | 17.44 | 18.76 / 1.60 | <1e-300 | 60164 | 3541 / 4274 |
| 3 | n1 | 0 | 10000 | 12/12 | 0/9 | 4296 | 6.57 | 7.31 / 1.11 | 2.3e-80 | 64569 | 3800 / 4587 |
| 1 | n1 | 0 | 10000 | 2/12 | 0/9 | 2450 | 3.42 | 4.65 / 1.29 | 1.5e-22 | 73232 | 4310 / 5202 |
| 10 | n2 | 10 | 100000 | 12/12 | 0/9 | 11676 | 77.11 | 77.73 / 0.63 | <1e-300 | 37245 | 693 / 837 |
| 3 | n2 | 10 | 100000 | 12/12 | 0/9 | 4434 | 28.79 | 29.85 / 1.80 | <1e-300 | 37750 | 703 / 848 |
| 1 | n2 | 10 | 100000 | 12/12 | 0/9 | 2162 | 12.96 | 14.90 / 2.52 | 6.3e-268 | 41029 | 764 / 922 |

## Repair (2026-11-29)

**local development check, not a benchmark record, [pcc:unverified].** Triggered by two blocking issues in the
independent verifier's report (`VERIFY.md`). Nothing outside `tools/rsa_oracle/` and this directory was touched.

### Issue 1: the H3 headline "resolution <= 1 us" was wrong

- **What was wrong.** The original planted server ran `if not valid: spin_us(delay)`. With D = 0 the bad-padding
  path still made the `spin_us(0)` call and its two `perf_counter_ns` reads, which the valid path never made. The
  verifier's fresh-seed D = 0 control (base seed 20261199, n = 10^4) showed that path about 1.6 us slower (mean |z| 2.45,
  Friedman p = 3.1e-15). Flagging D = 1 therefore meant detecting a realised shift of about 2.2 to 2.6 us, most of it
  present without any planted delay, and no D = 0 arm had been run. The resolution in nominal D was not measured.
- **What the original data support, and nothing more.** "About 2.2 us realised shift detected at n = 10^5 (12/12) and
  only partly at n = 10^4 (2/12, 6/12 and 10/12 across three runs)." The headline "resolution <= 1 us" and the
  `measured` entry "smallest D flagged 1 us" are withdrawn. The original planted rows are kept in the "Superseded"
  section above with that label.
- **What changed.**
  - `tools/rsa_oracle/server.py`: planted mode now runs `spin_us(delay * (1 - valid))` on every request, so both paths
    make identical calls and `--delay-us 0` has no planted delay and no path asymmetry by construction.
  - `tools/rsa_oracle/run_panel.py`: new D = 0 control arm (`planted0`); the D ladder (1000, 100, 10, 3, 1, 0 us) runs
    unconditionally; D = 1 and D = 0 have three n = 10^4 replicates (interleaved by replicate) and one n = 10^5 run;
    `--base-seed` and `--only planted` options; signed realised shift, replicate pooling and the preregistered resolution
    rule (stated in `repair/seeds.json`: the control must have 0 flagged expected-differ pairs, and a D counts only if
    every replicate flags it); `write_markdown` moved out.
  - `tools/rsa_oracle/make_results.py` (new): re-derives every analysis from the raw files and builds this file.
  - `tools/rsa_oracle/README.md`: documents the repaired server and the new commands.
  - Not weakened: the verdict rule (adjusted pairwise p < 0.001), the Bonferroni families and the expected-same pairs
    are unchanged. The D = 0 control was frozen as a pass/fail check before the data.
- **Seeds (policy isogeny-labs/experiment-seeds/v1).** Fresh base seed 20261203, MT19937, 113 named streams
  (`rsaorc/<arm>/<class>/<rep>`, `rsaorc/<arm>_<stage>/order/<rep>`, `rsaorc/key/0`), written to `repair/seeds.json` at
  04:11:34 before the first server started. All 113 re-derived: 0 mismatches. The four source sha256 values in the
  manifest match the files on disk. The original run's seeds (base 20261129) are untouched.
- **Command and cost.** `python3 tools/rsa_oracle/run_panel.py --outdir research/rsa_classical_leads_20261129/rsaorc/repair
  --n1 10000 --n2 100000 --only planted --base-seed 20261203`, exit 0, 14 runs, 0 failed queries, no server left running.
  Wall 2951 s in total; client CPU 1008 s and server CPU 1618 s summed over runs (per run in the Runs table). Client on
  CPU 0, server on CPU 2, no frequency control, other agents' jobs in the same container (1-minute load average at the
  end of runs 2.0 to 6.5).
- **Results (local development check, [pcc:unverified]).**
  - D = 0 control passes: 0/36 expected-differ pairs flagged at n = 10^4 (3 replicates), 0/12 at n = 10^5; signed realised
    shift +6 ns and -107 ns; max |z| 1.49 and 1.51; Friedman p 0.50, 0.63, 0.29 (n = 10^4) and 0.25 (n = 10^5). Expected-same
    pairs: 0 flagged in every planted run (0/9 per run). The path asymmetry is gone.
  - n = 10^5 per class: D = 1 us flagged 12/12 (signed realised shift 710 ns, mean |z| 6.59), D = 3 us 12/12 (3049 ns),
    D = 10 us 12/12 (10099 ns). Resolution in nominal D at n = 10^5: at most 1 us, with D = 0 the only smaller arm
    (no D strictly between 0 and 1 us was run, so it is an upper bound).
  - n = 10^4 per class: D = 1 us flagged in none of 3 replicates (0/36; signed realised shift 635 ns; the Friedman test
    does reject, p = 3.8e-6, 0.013 and 7.3e-6); D = 3 us flagged 11/12 (2988 ns, one replicate); D = 10 us 12/12. Resolution in
    nominal D at n = 10^4: between 1 and 3 us, with D = 3 resting on a single replicate.
  - The realised shift now tracks D at D = 3 and 10 us (3.0 and 10.1 to 10.6 us). At D = 1 us it is 0.64 to 0.71 us, below 1 us
    by roughly two median standard errors (about 0.1 us per cell median at n = 10^5); not investigated.
  - H3 falsification clause: largest null |z| 2.22 (n = 10^4) and 1.75 (n = 10^5) against mean |z| 5.55 at D = 3 and 6.59 at
    D = 1: not triggered.
  - Restated claim: "On a clean planted server (D = 0 control passing), a delay of 1 us is detected at n = 10^5 per class
    (12/12, realised shift about 0.7 us) and not at n = 10^4 (0/36 over 3 replicates); 3 us is detected at n = 10^4 (11/12,
    one replicate)." Comparison with the original data: at D = 1 the original run reported a realised shift of 2.2 us;
    about 1.5 us of it was the path asymmetry.
- **Checks.** `make_results.py` recomputed the full analysis (all pairwise tests, A/A pairs, Friedman, drift) from the
  raw bytes for all 27 raw files (13 original, 14 repair): sha256 13/13 and 14/14 match, 0 differences from the stored
  analysis, every round a permutation. `python3 tools/rsa_oracle/test_stats.py`: exit 0, 12 tests OK.

### Issue 2: H2 was labelled "supported"

- **What was wrong.** The card's H2 targets rustls 0.23.x and Go `crypto/rsa`, with an A/A pair of rustls servers. None was
  built or run. The implementer's report labelled H2 `supported`; RESULTS.md said `supported_partial`.
- **What changed.** `run_panel.h2_summary` now returns `not_tested` with the reason, and keeps the cryptography 50.0.1 /
  OpenSSL 4.0.2 result as `substitute_observation`. In this file H2 reads `not_tested`.
- **Separate, unresolved observation (not an H2 result).** On the OpenSSL server the pairwise rule gives
  `not_distinguishable` in all four runs, but the Friedman test across the 7 classes at n = 10^5 gives p = 5.1e-4 (A) and
  1.0e-4 (B), so "no distinguishable timing class" is not cleanly met even for that library. It is not a finding and not a
  negative-control pass; it would need fresh seeds and a replicate. It was not re-run in this repair.
- The original `results.json` still carries its old hand-written H2 and H3 labels as run records; it now has a
  `repair_note` key pointing here. Its raw files and numbers are unchanged.

### Not done

H2 targets (rustls, Go, rustls A/A pair) were not built. No D between 0 and 1 us was run, and no replicate of D = 3 at
n = 10^4 or of any D at n = 10^5. The leaky and correct arms were not re-run (their server code paths are unchanged), so
the original run's `source_sha256` entries for `server.py` and `run_panel.py` no longer match the files. No benchrec
record, S3 upload, checkpoint, replay certificate or validator report (no store in this container). No commit was made.

## Files

`seeds.json`, `results.json`, `raw/*.bin.gz` (original run); `repair/seeds.json`, `repair/results.json`, `repair/raw/*.bin.gz`, `repair/run.log`, `repair/verify_from_raw.log` (repair run and the raw re-derivation); `RESULTS.md` (this file, generated by `tools/rsa_oracle/make_results.py`); `VERIFY.md` (the independent verifier's report on the original run). Raw format: `run_panel.save_raw`; sha256 in each `results.json`. Raw files exceed the 64 KiB artifact threshold and belong in the object store, not in Git.

## Round 3 (coordinator fix), 2026-11-29

Local development check, not a benchmark record, [pcc:unverified]. Red-team finding 4 and the round-2 verifier FAIL concerned one hand-typed number: the n = 10^5 drift range "between -100 and -134" in the Non-stationarity bullet. `tools/rsa_oracle/make_results.py` now computes both drift ranges (n = 10^4 and n = 10^5) from `drift_first_vs_second_half` of the stored `results.json` analyses of the `correct` arm across both servers A and B, and `RESULTS.md` was regenerated with `--skip-verify` (no server, detector or raw re-derivation was run). The sentence now reads "between -100.0 and -138.4 at n = 10^5 across both OpenSSL servers (A and B)". A diff against the previous file shows that sentence is the only line that changed (the n = 10^4 range, -0.1 to -22.6, is unchanged); `repair/summary.json` regenerated byte-identical. No hypothesis outcome changes. Verdict stays FAIL until a round-3 verifier re-reads the regenerated file.
