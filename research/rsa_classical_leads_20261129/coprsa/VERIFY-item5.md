# VERIFY, item 5 (COPRSA frozen manifest v2): adversarial verification

**Local development check, not a benchmark record, [pcc:unverified].** Verifier session, 2026-11-29, 06:24 to 06:35 UTC, on the same 4-core host as the implementer. Read first: `../REPORT.md`, `../RED_TEAM.md`, the card `../LEAD-3-COPRSA-coppersmith-at-scale.md`. Implementer's files: `item5/{seeds_v2.json, seeds_v2.sha256, MANIFEST.md, make_seeds_v2.py, bounds_v2.md}` and the appended card section "Frozen manifest v2 (2026-11-29)". This is the only file I wrote in the repository. No git commit, push, stash, checkout or reset; no S3, benchrec or checkpoint call; no network use at all (everything local, not even loopback).

## Verdict: FAIL (one blocking defect in the specified external check; everything else reproduces)

| class | count |
|:--|--:|
| numbers that do not reproduce | 0 |
| threshold moved retroactively | 0 |
| scope violations (non-public or non-synthetic modulus, non-loopback) | 0 |
| blocking | 1 (B1: the external reducedness check as specified passes vacuously) |
| non-blocking | 8 (N1 to N8) |

B1 is a one-line manifest amendment, so this is "fix and re-verify", not "item 5 is wrong". Default-to-FAIL applied because the card section says it "closes the card side of red-team finding 12" and that claim is not true as specified.

## Frozen seeds of this verification (frozen before any panel run)

`/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/v5/seeds.json`, sha256 `79e3677c33578a4d069a5abc8315098cf6da4765136195cd56c1992ea945507d` (it replaced an earlier version, hash `c2f6c8e0...`, written before any run and before probe B was added; no run happened in between). Policy `isogeny-labs/experiment-seeds/v1`. The verifier uses **no PRNG for sampling**: every check is a full enumeration. The only randomness exercised is the implementer's manifest: `instance_seed_hex` of the 256 synthetic cells, one logical stream per cell (`coprsa/v2/512/<m>/<u>/<replicate>`), run in sorted stream order. Exception, declared here: the checker self-test of B1 used `random.Random(20261129)` locally to build test matrices; it is not an experiment on any manifest cell.

## What I re-ran, with exit codes

All in `/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/v5/` (`indep.py`, `probe.py`, `fp.py`, `fp2.py`, `probeA.jsonl`, `probeB.jsonl`).

| # | command | exit | result |
|--:|:--|--:|:--|
| 1 | `python3 make_seeds_v2.py` on a scratch copy of the implementer's generator | 0 | wall 0.047 s, user 0.047 s, sys 0.000 s. `cmp` against the implementer's `seeds_v2.json`, `bounds_v2.md`, `seeds_v2.sha256`: all three byte-identical. sha256 of `seeds_v2.json` = `072c12961a7dd2451b4b06948da0ea71eda853bcfff5c3e5477fb7eaa088c7a0`, equal to the recorded one. |
| 2 | `python3 -I indep.py`: independent re-derivation written from the card text and the Rust formula, not importing the implementer's code | 0 | every line PASS, listed below |
| 3 | `probe.py A`: panel binary `cell` subcommand, arm `lll_f64`, all 256 synthetic cells (builds each instance and lattice) | 0 | 256/256 rc 0, status ok; wall 13.47 s total, CPU 13.27 s total; `/proc/loadavg` start `1.39 0.90 0.62`, end `1.75 1.00 0.65` |
| 4 | `probe.py B`: arm `compress` on the 32 synthetic negative-control cells (offset +4) and 32 offset -4 cells | 0 | 64/64 rc 0; wall 61.81 s, CPU 61.47 s; loadavg start `1.80 1.05 0.68`, end `2.85 1.47 0.85` (4 cores, other agents active) |
| 5 | `python3 -I fp.py`, `fp2.py`: checker self-test of fpylll 0.6.4 `LLL.is_reduced` | 0 | see B1 |

Per-run wall, CPU and loadavg at start and end are in the two `.jsonl` files. Binary used: a copy of `suite/target/release/coprsa_panel` taken at 06:26 (sha256 `3e6562386bde355375fe58a99035e9ca6945baee14863312259062e33d001155`, file mtime 06:20:08). It is **not** the binary of `coprsa/panel_binary.sha256` (`cf6d58fe...`): another agent rebuilt it from the working tree. So probes 3 and 4 are not replays of v1 and not v2 results.

## Every number of the implementer's report, against my derivation

| claim | my value | status |
|:--|:--|:--|
| log2 N = 511.7068, log2 p = 255.8261, p*q = N, both 256-bit, p < q | recomputed; own Miller-Rabin says p and q probable primes | reproduces |
| B_3, B_4, B_5, B_6 = 108.939, 113.072, 115.707, 117.533 | 108.9390, 113.0718, 115.7065, 117.5333 | reproduces |
| the same B_m as the Rust binary computes | v1 raw `theory_finite_bits` for RSA-155 (output of the Rust code): 108.939023, 113.07184, 115.706515, equal to my Python to 6 decimals | reproduces (formula checked against binary output, not only against its source text) |
| asymptote 127.93; gaps 18.99 / 14.85 / 12.22 / 10.39 | 127.9267; 18.988 / 14.855 / 12.220 / 10.394 | reproduces |
| synthetic envelope 108.31..109.03 / 112.44..113.16 / 115.07..115.80 / 116.90..117.63 | corners of (log2 p, log2 q): 108.315..109.029, 112.442..113.164, 115.073..115.800, 116.898..117.628 | reproduces |
| envelope contains real instances | v1 raw synthetic bounds: 108.41..108.96, 112.53..113.09, 115.16..115.73; **v2 instances from probe A** (256 N built by the Rust generator): 108.365..108.928, 112.463..113.100, 115.126..115.732, 116.974..117.590; 0 outside the claimed envelope | reproduces |
| u grids 100..114 / 105..119 / 107..121 / 109..123 (step 2) | same | reproduces |
| negative control u = 112/117/119/121; 3.06/3.93/3.29/3.47 bits past B_m | same | reproduces |
| 2.97 to 4.56 bits past an instance bound over the envelope | 2.97 / 3.84 / 3.20 / 3.37 minimum, 3.69 / 4.56 / 3.93 / 4.10 maximum; on the real v2 instances: 3.11 to 4.54 (m=3: 3.11..3.56, m=4: 4.05..4.54, m=5: 3.27..3.70, m=6: 3.45..3.92) | reproduces |
| 512 cells, 2048 reductions | 2 kinds x 4 m x 8 offsets x 8 replicates = 512; x 4 = 2048 | reproduces |
| every cell seed, garbage seed and instance seed = SHA-256(policy\|base\|stream) | 0 defects over 512 cells; base `8ffb7edf46f2c2cf` re-derived from its label | reproduces (implementer: 0 mismatches; mine: 0) |
| k = 256 - u, t = m, D = 2m+1, role and `expect` labels | 0 defects | reproduces |
| 512 distinct cell seeds | 1024 distinct among cell + garbage seeds; 256 distinct synthetic instances (distinct (log2 N, bound) pairs, probe A, built by the real generator) | reproduces; distinctness of N now **measured**, not only implied (the implementer says it was not checked) |
| all synthetic p are 256-bit | probe A: bits_p = 256 on 256/256; bits_n 512 on 149, 511 on 107 | reproduces |
| v1 base seed not reused, v2 held out from v1 | no v2 cell/garbage/H3 seed equals any of 645 v1 or addendum seeds; log2 N overlap with v1 raw synthetic instances: 0 | reproduces |
| 41 H3 cells (4x5 public, 5 + 5 + 5 + 5 synthetic, 1 optional m=20) with u = floor(nominal B) - 4, streams `coprsa/v2/<bits>/h3/<m>/<rep>` | recomputed all 41: bound, u, stream, seed, dim | reproduces |
| dump sample 41 of 2048 (ceil 2 %), 2 per (m, arm) stratum then lowest keys | independent selection from the stated rule gives the same 41 (cell, arm) pairs; 41/2048 = 2.002 % | reproduces (the rule is as described; I did not judge the rule itself beyond N6) |
| generator 0.046 s wall, 0.037 + 0.008 s CPU | 0.047 s wall, 0.047 s user | reproduces |
| loadavg `3.49 1.61 0.68` at start and end of the generator | cannot be reproduced (a different moment: mine 0.13 0.71 0.53 at 06:24); not material | not reproducible, immaterial |

## Controls: do they control what they claim?

* **Negative control (compress, offset +4).** v1 raw data, recounted by me over all 564 compress records with 256-bit p (including the 3 of 8 replicates that the 512-bit filter drops): maximum u minus instance bound among successes is 0.475 bits; 0 successes among the 34 records at 2.97..4.56 bits past the bound; every record above +0.64 failed. On the **actual v2 instances** (probe 4, pre-probe, existing panel binary): 0/32 recovered, 0/32 verified p*q=N, b0 above the Howgrave-Graham bound by 1.40 / 1.58 / 1.73 / 1.85 bits (log2) at m = 3 / 4 / 5 / 6. The must-fail expectation is consistent with the data and the control would catch a leak of a few bits. Controls the claim it makes, for `compress`; see N2 for the other arms.
* **Inside-bound counterpart (offset -4).** 32/32 recovered, each with the binary's own `p*q = N` check and `matches_true_p`; exactly reduced 32/32; volume preserved 32/32. So the instrument is not simply failing everywhere. This is my probe, not a v2 result.
* **Garbage-p_high arm.** Only designed, not implementable with the present binary (no such arm exists). I could not test it. Its seeds are distinct and re-derive correctly.
* **External reducedness check (fpylll).** Defective as specified: B1.

## Blocking

**B1. The external reducedness check specified in the manifest returns "reduced" on unreduced bases at the panel's entry sizes.** Manifest (`dump_sample.external_check`, card, MANIFEST.md): "fpylll `LLL.is_reduced` (delta 0.99, eta 0.51) ... float type and precision recorded". The implementer notes the call "was not exercised". I exercised it (fpylll 0.6.4). `LLL.is_reduced` has signature `(M, delta=0.99, eta=0.51)`: no `float_type`/precision argument exists, so "float type and precision recorded" cannot be done with that call. On a random, certainly unreduced 9x9 integer basis (checked as unreduced by `LLL.reduction` and by the long double and mpfr GSO tests):

| entry bits | default `LLL.is_reduced(IntegerMatrix)` | `GSO.Mat(float_type="double")` | `"long double"` | `"mpfr"`, precision 2*bits+400 | truth |
|--:|:--|:--|:--|:--|:--|
| 200 | False | False | False | False | not reduced |
| 1100 | **True** | **True** | False | False | not reduced |
| 3000 | **True** | **True** | False | False | not reduced |

All variants return True on the LLL-reduced version of the same matrices. The panel's lattices have `max_entry_bits_before` 1536..3072 at 512-bit N (more at 1024/2048 bits), i.e. in the range where the default call is wrong. As written, every compress dump would be certified "reduced" by the default call whether or not it is, and the lll_hp / lll_f64 control dumps would then raise a spurious "blocking disagreement" on every unreduced basis. The manifest's control (unreduced dumps must not be called reduced) would expose this at run time, but the specified instrument is wrong and the card sentence "Closes the card side of red-team findings 9, 10, 12 and 14" is not true for 12.
**Fix before any v2 run:** specify `GSO.Mat(A, float_type="mpfr")` with `FPLLL.set_precision(2*max_entry_bits + 400)` then `LLL.is_reduced(gso, delta=0.99, eta=0.51)`, require a recorded self-test (a known-unreduced basis of the same size must be reported not reduced, and a known-reduced one reduced) before any dump is read, and record precision and fpylll version in the check record.

## Non-blocking

* **N1. Positive control inherited from a premise the card itself disproves.** MANIFEST/card section: "Positive control ... as in the card above". The card's positive control is `lll_reduce_hp` works at 512-bit, dim <= 12; the card's own Deviations section and v1 data say it does not: over the 132 v1 compress-inside-bound records, `lll_hp` recovers 3/132 (all literal-card, u <= 8), `lll_f64` 0/132, `compress` 132/132. v2 contains no small-modulus positive-control cells (the v1 addendum cells are not carried over) and labels the inside-bound cells `recoverable_by_determinant_bound` as an analysis label that "is not a pass/fail threshold". Result: no operative positive control that invalidates a run if `compress` fails everywhere (then the negative controls pass vacuously). State one, for example "compress must recover 8/8 at offset -8, -6, -4 at every m on the synthetic cells, otherwise the run is void".
* **N2. "Must fail on every arm" is vacuous for `lll_hp` and `lll_f64`.** They fail inside the bound too (129/132 and 132/132 at v1, 512-bit), so the negative control carries information only for `compress`. Say so in the analysis plan.
* **N3. H2 decision rule is not frozen.** v2 freezes the grid and `expect` labels but no numeric H2 criterion for the next run (the card's "more than 4 bits short of N^(1/4) at m = 5" is unreachable by construction, the amendment "within 4 bits of the finite bound" is recommended in the Deviations section but v2 does not adopt it as a rule). Freeze one before the run so the verdict cannot be chosen after the data.
* **N4. Wording errors in `item5/MANIFEST.md` line 60.** "3.06 to 4.00 bits past B_m at RSA-155's values": the figures are 3.06 / 3.93 / 3.29 / 3.47, so 3.06 to 3.93 (the card says it correctly). "u = B + 1.1 failing 0/8 at m = 3 and B + 2.3 failing 0/8 at m = 5" inverts the meaning: the v1 data are 0/8 **recovered** (all failed) at those offsets. The conclusion drawn is supported by the data (see Controls) but the sentence as written says the opposite.
* **N5. Distinct N per (m, u, replicate) removes pairing across u within an m** and mixes N-to-N variation (u minus bound spans about 0.5 bit within a cell) with the u effect. Disclosed by the implementer; the analysis must use `u_minus_instance_bound`, as stated. Arms within a cell stay paired.
* **N6. Dump-sample rule not independent of the generator by construction.** My re-selection implements the same stated rule, so it confirms the manifest follows its own rule, not that the rule is a good sample (2 per (m, arm) stratum pooled over public and synthetic; public cells replicate one N).
* **N7. Masking and A/A.** The card's "analyst masked to the routine label" has no mechanism in v2; the A/A arm exists only in the H3 block, not in the reach grid.
* **N8. Probe caveats.** The panel binary used is not the v1 binary (above); probe 4 shows v2 outcomes for 64 cells to whoever reads this file, so the v2 analyst is not blind to the negative-control and offset -4 results (disclosed, and the manifest and its hash are unchanged). No `compress_runner`, no fplll, no H3 timing was run, so no H3 number of the manifest is verified beyond its design fields; the optional dim-41 cell was not run.

## Scope and threshold audit

* **Scope.** `make_seeds_v2.py`, `MANIFEST.md`, `bounds_v2.md` and `seeds_v2.json`: grep for URLs, IPv4 addresses, sockets, requests, subprocess, AWS found nothing. Moduli: public RSA-155 and seeded synthetic only; RSA-1024/2048 challenge numbers are not used (the card allowed them for timing; v2 uses synthetic 1024/2048-bit instead, a narrowing). My own runs: local process spawns only, no network.
* **Preregistered thresholds.** `git diff` of the card: 30 insertions, 0 deletions, one hunk at the end (`@@ -114,3 +114,33 @@`); the sections "Hypotheses", "Controls", "Falsification" and the committed "Deviations and amendments" (HEAD `58481891e`) are byte-unchanged. The H3 thresholds (2x at dim <= 40, equal or better at dim >= 80) are repeated unchanged in `seeds_v2.json` (`h3.card_thresholds_unchanged`). The card's negative control "16 bits below the bound" is replaced by "bound + 4 bits" **for the next run**, which was already announced in the committed Deviations section; the original text is kept. I count that as an amendment, not a retroactive threshold move. H2's falsification clause is neither repeated nor changed (N3).
* **Sabotage check on the implementer's own flag.** The implementer said `make_seeds_v2.py` changed on disk by something other than its last read. I read the whole file as it is now: no network, no file access outside its directory, no unexplained branch, and it regenerates `seeds_v2.json`, `bounds_v2.md` and the sha256 byte-for-byte. All five files carry mtimes 06:21:11 to 06:21:12, consistent with a final sed plus regeneration. No evidence of tampering.

## What I could not do

* Run the garbage-p_high arm, the dump sample, the h3 subcommand or the m = 20 cell: the binary does not implement them (as the manifest itself says).
* Verify the claim that no dim >= 80 cell is feasible (the red-team extrapolation, not mine).
* Check `p*q = N` independently of the Rust binary for probe 4's recoveries: the binary prints no `p`, so the "32/32 recovered" rests on the binary's own multiplication check (the same instrument v1 used). N is not printed either, so N-distinctness rests on 256 distinct (log2 N, bound) pairs to 15 digits plus 256 distinct seeds.
* Reproduce the implementer's loadavg figure.

All numbers above: local development check, not a benchmark record, [pcc:unverified].
