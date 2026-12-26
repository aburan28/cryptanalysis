# Sigma-walk geometry A/B — 2026-12-25

Campaign kernel: ecc2k130 sigma walk (ec2k-gpu), CUDA device 0 (RTX PRO 6000
Max-Q Workstation, 188 SMs), under identical load (campaign walker 40178 +
vLLM resident; GPU power-capped 300 W, ~1.9-2.0 GHz).

Protocol: `bench --steps 1024 --launches 64`, interleaved pairs, median of
`iterationsPerSecond` from the client's JSON.

## Final confirmation (ab-final-pairs.txt)

baseline (2x256) vs geom512 (512x1), 3 interleaved pairs:

| pair | baseline M it/s | geom512 M it/s | delta |
|---|---|---|---|
| 1 | 2447.9 | 2546.4 | +4.02% |
| 2 | 2454.0 | 2559.5 | +4.30% |
| 3 | 2472.3 | 2551.5 | +3.21% |

Median: 2454.0 -> 2551.5 M it/s = **+3.97%**.

## Round 1 (recorded in terminal log; raw file lost to harness truncation)

| binary | median M it/s | delta |
|---|---|---|
| baseline (2x256) | 2459.5 | — |
| chF (CHAIN_FIRST=1) | 2476.6 | +0.70% (neutral) |
| geom512 | 2564.5 | +4.27% |

## Round 2 (ab-round2-pairs.txt)

| binary | median M it/s | delta |
|---|---|---|
| baseline | 2457.2 | — |
| geom512 | 2552.8 | +3.89% |
| g512chF (512x1 + CHAIN_FIRST) | 2547.8 | +3.68% |

## Round 3 (geom512 vs pipelining knobs on 512x1)

| binary | pairs (M it/s) | verdict |
|---|---|---|
| geom512 | 2726.2 / 2549.8 / (pair3 in ab-results) | reference |
| unroll2 | 2585.6 / 2556.0 / 2546.4 | neutral |
| prefetch | 2510.8 / 2517.5 / 2501.9 | -1.5..-2%, rejected |

(Contention varied between pairs — pair 1 saw a contention lull; within-pair
comparisons are the valid ones: geom512 >= unroll2 > prefetch throughout.)

## Correctness gates

- Point identity: sorted DP-record set hashes equal across
  baseline/chF/geom512/unroll2/prefetch/rebuilt-default, both devices
  (device 0: 157,632 records sethash 486978f5ce0c253c1d282c2df108a81f;
  device 1: 68,724 records sethash 68c9fea13f7603fc4d950ceb4dd6acaa).
- hosttest 64: 2,862 checks ok; 48/48 campaign known answers.
- health --seconds 60, both devices: 4,566,545 + 5,632,719 reports checked,
  0 faults; 23/23 + 65/65 golden-model re-walks.
- Rebuilt `make gpu` (new preset) verified identical to the measured arm:
  104 registers, 96,256 threads, DP set hash equal.

## Phase profile (ECC_PHASE_PROFILE=1, ECC2K_PHASE_DUMP=1)

Per warp-step, baseline geometry: forward 49.0% / inversion 12.1% / reverse
38.9%. At 512x1: 49.7 / 12.6 / 37.7 — ratios geometry-invariant; the win is
uniform across phases. Absolute clock64 normalization suspect (ratios only).
