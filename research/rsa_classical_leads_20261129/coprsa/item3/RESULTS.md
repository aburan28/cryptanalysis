# COPRSA item 3: Howgrave-Graham partial-p at dim 41 (m = 20, t = m)

**local development check, not a benchmark record, [pcc:unverified].** No S3 store, replay certificate, validator report or matched rho. One instance per instance-arm cell (plus one unplanned repeat of `lll_compress` on RSA-155), no replicates beyond that; host load recorded per run. Frozen manifest `seeds.json` (sha256 in `seeds.sha256`, policy `isogeny-labs/experiment-seeds/v1`) was written before any reduction. Binaries and source state: `binary.sha256`. Regenerate this file with `python3 make_results.py`.

## Outcome

- **`lll_compress` finished well inside the 2 h cap** on both dim-41 lattices: reduce wall 3470 s (RSA-155) and 3412 s (synthetic), output exactly LLL-reduced (Rust `is_lll_reduced`, delta 0.99, and fpylll `LLL.is_reduced`), volume preserved, **p recovered with p*q = N on both**. The card's decision-rule branch for a timeout ("correct at toy dimension; fplll/flatter through FFI is the tool") is therefore **not triggered**; the other branch applies (exponent below; the first exponent reported was withdrawn after verification, see the correction in that section).
- **fplll is still far faster**: LLL.reduction on the identical integer lattice, median 2.71 s (RSA-155, n = 3) and 3.70 s (synthetic, n = 3); `lll_compress` is 1281x and 921x slower. This is a ratio to the reference, not a speedup; the card's H3 clause ("equal or better than fplll at dim >= 80") is not met at dim 41 by three orders of magnitude.
- **`lll_reduce_hp` returned `Ok` on both lattices after 2469 s / 2170 s, with output that is not LLL-reduced and no recovery** (max entry 120603 / 121215 bits from an input of 10235 / 10214 bits): the silent-`Ok` defect of `problems/lll-reduce-hp-silent-ok.md`, now at dim 41. The red team's extrapolation (about 100 h for compress at dim 41) was wrong by about two orders of magnitude; its direction (compress is very much slower than fplll) was right.

## Frozen parameters (seeds.json)

| instance | stream | bits N | bits p | m = t | dim | finite (m,t) bound, unknown bits | N^(1/4) | u = floor(bound) - 2 | known bits k |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| RSA-155 (public) | `coprsa/item3/512pub/0` | 512 | 256 | 20 | 41 | 124.4281 | 127.927 | 122 | 134 |
| synthetic 512-bit | `coprsa/item3/512/0` | 511 | 256 | 20 | 41 | 123.9470 | 127.671 | 121 | 135 |

Bound: `rsa_attacks::coppersmith_partial_p_reach_bits`, `2*(m*log2 p - 0.5*log2 D - (D-1)/4*log2(4/(4*delta-1)) - log2 N*m(m+1)/(2D))/(D-1)`, `D = m+t+1`, delta = 0.99; re-computed in Python from the same closed form (equal to 1e-12). The same function gives 108.9 / 113.1 / 115.7 at m = 3 / 4 / 5 (`../RESULTS.md`). The attack sees only N and the top k bits of p; the lattice is `coppersmith_partial_p_lattice` (and equals, entry for entry, an independent Python construction, checked before the runs).

## Arms (hard cap 7200 s wall: `timeout -s TERM -k 60 7200` on a child process)

`reduce wall/CPU` are in-process around the reducer only. `process wall` is the driver's wall (2 s poll granularity, includes construction, lattice export, the exactness certificate and root search); `process CPU` and `max RSS` are `wait4` rusage of the capped child. `loadavg` = /proc/loadavg 1/5/15 min at process start and end; the host is a shared 4-vCPU VM, up to 3 of our processes ran at once (see Run plan).

| instance | arm | rep | status | reduce wall s | reduce CPU s | process wall s | process CPU s | max RSS MB | exactly reduced | p recovered (p*q = N) | loadavg start | loadavg end |
|:--|:--|:--|:--|--:|--:|--:|--:|--:|:--|:--|:--|:--|
| RSA-155 (public) | fplll_lll_reference | r1 | ok | 2.63 | 2.67 | 4.0 | 3.2 | 48 | True | n/a; first vector vanishes at true x0: True | 0.13 0.77 | 0.20 0.77 |
| RSA-155 (public) | fplll_lll_reference | r1 | ok | 2.71 | 2.86 | 4.0 | 3.3 | 48 | True | n/a; first vector vanishes at true x0: True | 0.08 0.65 | 0.16 0.65 |
| RSA-155 (public) | fplll_lll_reference | r1 | ok | 3.04 | 3.05 | 4.0 | 3.5 | 49 | True | n/a; first vector vanishes at true x0: True | 0.16 0.65 | 0.23 0.66 |
| synthetic 512-bit | fplll_lll_reference | r1 | ok | 3.70 | 3.81 | 4.0 | 4.2 | 48 | True | n/a; first vector vanishes at true x0: True | 0.23 0.66 | 0.29 0.67 |
| synthetic 512-bit | fplll_lll_reference | r1 | ok | 3.69 | 3.82 | 4.0 | 4.2 | 48 | True | n/a; first vector vanishes at true x0: True | 0.29 0.67 | 0.29 0.67 |
| synthetic 512-bit | fplll_lll_reference | r1 | ok | 3.86 | 3.99 | 6.0 | 4.4 | 48 | True | n/a; first vector vanishes at true x0: True | 0.29 0.67 | 0.39 0.68 |
| RSA-155 (public) | lll_reduce_hp | r1 | ok | 2469.4 | 2448.2 | 2920.5 | 2893.8 | 115 | False | False | 0.33 0.65 | 4.00 4.00 |
| RSA-155 (public) | lll_compress | r1 | ok | 3470.1 | 3441.1 | 3584.6 | 3553.9 | 80 | True | True | 0.33 0.65 | 3.93 3.97 |
| synthetic 512-bit | lll_compress | r1 | ok | 3411.9 | 3384.5 | 3524.5 | 3495.3 | 73 | True | True | 2.86 3.00 | 4.00 3.86 |
| synthetic 512-bit | lll_reduce_hp | r1 | ok | 2169.9 | 2153.5 | 2614.4 | 2593.5 | 111 | False | False | 3.56 3.90 | 2.87 3.02 |
| RSA-155 (public) | lll_compress | rep2 | ok | 3517.7 | 3497.1 | 3626.5 | 3604.4 | 79 | True | True | 2.78 3.01 | 1.93 1.99 |

Exactly-reduced for the fplll rows is fpylll's `LLL.is_reduced(delta=0.99)` (see the caveat below on that checker); for the Rust rows it is `lattice::is_lll_reduced` (exact integer Gram-Schmidt, delta 0.99).

## One table: arm, exact output, recovery, wall, ratio to fplll (dim 41, first run of each arm)

| instance | arm | output exactly reduced | p recovered | reduce wall s | ratio to fplll median |
|:--|:--|:--|:--|--:|--:|
| RSA-155 (public) | fplll LLL (reference) | True | known-answer check only | 2.71 | 1 |
| RSA-155 (public) | lll_compress | True | True | 3470 | 1281 |
| RSA-155 (public) | lll_reduce_hp | False (output invalid) | False | 2469 | 911 (prices a wrong answer) |
| synthetic 512-bit | fplll LLL (reference) | True | known-answer check only | 3.70 | 1 |
| synthetic 512-bit | lll_compress | True | True | 3412 | 921 |
| synthetic 512-bit | lll_reduce_hp | False (output invalid) | False | 2170 | 586 (prices a wrong answer) |

## Repeat of lll_compress on RSA-155 (timing noise, not preregistered)

Two runs: reduce wall 3470.1 s and 3517.7 s (CPU 3441.1 s and 3497.1 s); difference 1.4%. Reduced-basis sha256 of the two runs equal: True. Load during run 1: 0.33 0.65 0.52 2/146 1845 to 3.93 3.97 3.87 4/159 4941; run 2: 2.78 3.01 3.34 3/160 5181 to 1.93 1.99 2.06 2/146 6218.

## Decision rule: implied exponent against the dim 7-21 points of ../h3_fplll.json

Points are medians of `compress_runner` wall (5 runs each, a different lattice family: 512-bit N, u = 112 for m = 3, 4, 5 and u = 100 for the synthetic m = 10 point, so entry size grows with dim in the same way as here, 1536 to 5110 bits against 10235 bits at dim 41). Implied e = ln(w41 / w_d) / ln(41 / d), using the first-run reduce wall of the RSA-155 / synthetic dim-41 cell.

| from point | dim | wall s | e to RSA-155 dim 41 | e to synthetic dim 41 |
|:--|--:|--:|--:|--:|
| RSA-155 m=3 u=112 | 7 | 0.0401 | 6.43 | 6.42 |
| RSA-155 m=4 u=112 | 9 | 0.1702 | 6.54 | 6.53 |
| RSA-155 m=5 u=112 | 11 | 0.7139 | 6.45 | 6.44 |
| synthetic 512-bit m=10 u=100 | 21 | 95.8498 | 5.36 | 5.34 |

~~Between the last measured point (dim 21, 95.8 s) and dim 41 the local exponent is 5.36 (RSA-155) / 5.34 (synthetic); the dim 7-21 fit the red team made (about 7.2) overstated it. One lattice per cell, so this is a two-point slope, not a fitted exponent with an interval. Extrapolating it to dim 81 (two points beyond the data, labelled as such): 3470 s x (81/41)^5.4 is about 38 h; not measured.~~

**Withdrawn (coordinator, 2026-11-29, after verifier B1 in [VERIFY-item3.md](../VERIFY-item3.md)).** The dim-21 anchor above used u = 100, 21 bits below the bound, while the dim-41 cells used u = floor(bound) − 2; the anchor did not reproduce either (126.7 s idle vs 95.85 s). With matched u = floor(bound) − 2 at every dimension the verifier measured dim 21 36.98 s and dim 31 585.3 s, giving local exponents 7.09 (21→31), 6.37 / 6.31 (31→41) and 6.79 / 6.76 (21→41) — consistent with the red team's ~7.2, not below it. The 38 h dim-81 figure is struck; at the matched exponents the unmeasured extrapolation is about 75–113 h. compress/fplll at matched anchors grows 389× (dim 21) → 982× (dim 31) → 1281× (dim 41). The lane conclusion is unchanged and stronger: `lll_compress` is correct at dim 41 but three orders slower than fplll and falling further behind; fplll/flatter through FFI is the tool. Local development check, not a benchmark record, [pcc:unverified].


## Why the lll_reduce_hp output cannot be reduced, and a checker caveat

The lattice is triangular, so log2 det = m(m+1)/2 log2 N + (sum_{k=0..2m} k) u is exact. A delta = 0.99, size-reduced basis has |b*_{i+1}|^2 >= 0.74 |b*_i|^2, so sum_i log2 |b*_i| >= 41 log2|b_1| - 0.2158 * 820. `hp_diagnostic.py` evaluates this from the first-vector size:

| instance | arm | log2 |b_1| | max log2 row norm | sum log2 row norms | exact log2 det | minimum possible sum if reduced | reduced possible by volume? |
|:--|:--|--:|--:|--:|--:|--:|:--|
| RSA-155 (public) | compress | 5060.4 | 5114.8 | 207545 | 207498 | 207298 | True |
| RSA-155 (public) | fplll | 5060.4 | 5114.8 | 207542 | 207498 | 207300 | True |
| RSA-155 (public) | hp | 5238.5 | 120602.7 | 4617836 | 207498 | 214601 | False |
| synthetic 512-bit | compress | 5034.9 | 5101.3 | 206508 | 206464 | 206255 | True |
| synthetic 512-bit | fplll | 5035.1 | 5101.3 | 206512 | 206464 | 206262 | True |
| synthetic 512-bit | hp | 6751.5 | 121214.3 | 4427651 | 206464 | 276634 | False |

For both hp outputs the volume argument rules out reducedness by itself (the minimum possible sum exceeds log2 det), independent of any Gram-Schmidt code, agreeing with the Rust exact check (`false`). **Caveat: fpylll 0.6.4 `LLL.is_reduced(delta=0.99)` returned `True` on both hp outputs (120603 / 121215-bit entries)**, a false positive by that argument (fplll's default floating-point Gram-Schmidt is not trustworthy at that entry size); the exact Rust check and the volume argument agree with each other, fpylll does not. `LLL.is_reduced` on the compress and fplll outputs is consistent with the Rust exact check, and both have row norms within 54 bits of |b_1|.

| file | sha256 | dim | max entry bits | fpylll is_reduced(0.99) |
|:--|:--|--:|--:|:--|
| rsa155_lll_compress.reduced.txt | `c851651738be4796...` | 41 | 5114 | True |
| rsa155_fplll.reduced.txt | `7281f56f2dd97157...` | 41 | 5114 | True |
| rsa155_lll_reduce_hp.reduced.txt | `b4d3364b92c0a863...` | 41 | 120603 | True |
| syn_lll_compress.reduced.txt | `23f5463bebe162eb...` | 41 | 5101 | True |
| syn_fplll.reduced.txt | `18cd6826c9950e37...` | 41 | 5101 | True |
| syn_lll_reduce_hp.reduced.txt | `8af96131c79d5fee...` | 41 | 121215 | True |

## Run plan as executed, deviations, what was not done

- Order: fplll reference arms first on an idle host (load 0.1-0.4), then `lll_compress` and `lll_reduce_hp` on RSA-155 concurrently (06:25Z), `lll_compress` on the synthetic lattice from 06:47Z, synthetic `lll_reduce_hp` from 07:14Z, the compress repeat from 07:36Z. Up to three of our single-threaded processes ran at once on the 4-vCPU VM, with other agents' work present (load average 3-4); walls are therefore load-affected, CPU times are within 1-2 % of walls. ABBA interleaving was not applicable (one run per cell, concurrent arms).
- Budget decision: the card says the synthetic instance only if time remains; cores were free, so it ran concurrently. All runs finished inside the 2 h cap; no timeout occurred.
- New binary: `suite/src/bin/coprsa_dim41.rs` (not an edit of `coprsa_panel.rs`), because the panel's `cell` subcommand prints one JSON line only at the very end and would lose the reduction timing if the cap hit during the exactness certificate (which took 62 s for compress and about 390 s for hp). `lattice.rs`, `rsa_attacks.rs` and `coprsa_panel.rs` are unedited. Cross-check: at m = 4 (dim 9, RSA-155, u = 112) the new binary and the step-1 panel binary agree on dimension, entry size before/after (2047/1022 bits), reducedness and recovery.
- fplll arm: fpylll 0.6.4 (cysignals 1.13.1, installed before this task; no wheel hash recorded), `LLL.reduction(A, delta=0.99)` with default eta and wrapper, in-process timing of the reduction only (matrix conversion excluded, 3 ms). Recovery for the fplll arm is only a known-answer check (the first reduced vector vanishes at the true x0), not an independent root search. `flatter` is not installed; the lane frontier reference was not measured.
- Not done: no replicates on distinct synthetic N, no m other than 20, no dim >= 80, no 1024/2048-bit lattices, no replay certificate, no matched rho (not applicable to this lane), no S3 or benchrec records (none available here), `perf` counters not used.
- Seeds: the manifest was frozen after `coprsa_dim41 params` generated the instances and bounds (instance generation, not a reduction); the unknown-bit rule (floor of finite bound minus 2) was fixed before any reduction. The repeat run and the choice to run the synthetic arms concurrently were not in the manifest's plan and are disclosed here.
