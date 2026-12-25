# FACTEXP S3 control arm: `crax qs` slope on seeded semiprimes

**Local development check, not a benchmark record, [pcc:unverified].** No S3 store, no
benchrec record, no replay certificate, no validator report, no matched-rho reference.

**This is the control arm only. No claim was screened and no S1-S4 verdict is given.**
It exists so the S3 slope test has a control slope ready when a claim arrives.

Lead card (preregistration, not edited): `../LEAD-2-FACTEXP-exponent-claim-screen.md`.

## Setup

- Binary: `suite/target/release/crax` (release build, exit 0), `crax qs --json --threads 1 --seed <derived>`.
  `crax qs` accepted every size (no fallback to `crax factor` was needed).
- Instances: 4 seeded semiprimes p*q per size in {60, 80, 100, 120} bits, p and q of equal bit
  length (top two bits set), `instances.json`. Primality of every p, q cross-checked with `openssl prime`.
- Seeds (`seeds.json`, written before instances and runs): Python `random.Random` (MT19937), base seed
  20261129, per-stream seed = first 64 bits of SHA-256 of `"<base>:<stream>"`. Streams
  `factexp/<bits>/<rep>` (instance), `factexp/<bits>/<rep>/qs` (the `--seed`, identical in both passes),
  plus `factexp/schedule` and `factexp/bootstrap`. The card's 8 seeds per size and claim-id path component
  were not used: the task asked for 4 replicates and there is no claim.
- Order: 16 cells shuffled with the schedule stream; pass A runs them in that order, pass B in the reverse
  order (mirror, A1..A16 B16..B1), which cancels linear drift. Each cell therefore sees A early/B late or the reverse.
  This is a mirrored order, not four runs per cell (ABBA per cell would need 4 passes). Pass B is the A/A arm:
  same binary, same input, same seed.
- Per run: wall (`perf_counter` around the child), CPU user+sys (`getrusage(RUSAGE_CHILDREN)` delta),
  `crax`'s own `total_seconds`, exit code. Each factorization checked by `f*c == n`, `1<f<n`, and `{f,c} == {p,q}`.
  Cap 1200 s per run (never approached).
- Analysis: least squares of log2(wall s) on bits per pass (16 points); 95% interval from 2000 bootstrap
  resamples stratified by size over the 4 replicates (seeded). Analyst was not masked to the arm labels (no
  claim arm exists, so there is nothing to mask).

## Results (local development check, [pcc:unverified])

All 32 runs: exit code 0, factorization verified by multiplication. 

| quantity | pass A | pass B (A/A) |
|:--|--:|--:|
| slope, log2(wall s) per bit | 0.0254 | 0.0238 |
| bootstrap 95% interval | [0.0208, 0.0299] | [0.0209, 0.0268] |
| intercept, log2(wall s) | -8.08 [-8.46, -7.70] | -7.90 [-8.16, -7.66] |
| slope, log2(CPU s) per bit | 0.0251 [0.0202, 0.0298] | 0.0227 [0.0188, 0.0266] |

Geometric-mean wall time per size (s), both passes: 60 bits 0.0133 / 0.0141; 80 bits 0.0115 / 0.0120;
100 bits 0.0195 / 0.0184; 120 bits 0.0360 / 0.0367.

A/A noise floor, wall B/A per size (geomean over 4 cells, per-cell min to max):
60 bits 1.062 (1.010 to 1.113); 80 bits 1.050 (0.975 to 1.101); 100 bits 0.946 (0.758 to 1.023);
120 bits 1.019 (0.788 to 1.281). Per-cell A/A swings reach about 25% at the larger sizes.

Process-start floor (`floor.json`, `crax qs` on a prime, 30 runs): median wall 3.3 ms, CPU 2.8 ms.

## Reading this control (what it does and does not support)

- Every run takes 10 to 44 ms. The 60 and 80 bit cells (about 11 to 14 ms) are indistinguishable
  from each other within noise, and the whole range is a small multiple of the 3.3 ms process floor.
  The fitted slope (about 0.025 log2 per bit, so 60 bits of range gives about 1.5 doublings, a factor of about 2.8)
  most likely reflects fixed setup cost and a minimum factor-base size rather than the asymptotic growth of the
  sieve (an interpretation, not tested here).
- Passes A and B give overlapping slope intervals, so the A/A arm shows no pass-to-pass drift in slope at this
  resolution. That is a statement about timing noise only.
- This slope is **not usable as the GNFS/QS slope in the S3 comparison**: a claimed method slope compared against it
  would be compared against a startup-dominated number. The card's S3 asks for a distance to the GNFS slope; this
  control does not provide it at 60 to 120 bits.
- Not done, and a decision for the main session: extending sizes where the sieve dominates (the doc, `docs/CRAX.md`
  "Factoring", states 50 digits about 1 s and 60 digits about 16 s, which is roughly 166 to 200 bits; that is a
  documentation figure I did not measure). Such an extension would be a change to the card's size panel and is not
  made here. The card's RSA-100/110/120/129 instances were not run (RSA-100 is 330 bits, above the QS
  practical limit `--force` gate, and the task listed only the synthetic sizes).
- Host: 4 cores shared with another agent's builds. `/proc/loadavg` 1-minute value read 3.06 for every run
  (it is a slow average, so it does not resolve per-run contention). CPU/wall per run ranged 0.77 to 0.99;
  values well below 1 point to contention or scheduling on some runs. No isolation, no CPU pinning, no PMU.

## Files

- `../../../tools/factexp/factexp.py` (subcommands `seeds`, `gen`, `run`, `analyze`, `floor`; Python 3, stdlib only)
- `seeds.json`, `instances.json`, `results.jsonl` (32 rows), `analysis.json`, `floor.json`, `plot.svg`, `RESULTS.md`

## Reproduce

```
cd /home/user/cryptanalysis/tools/factexp
python3 -I factexp.py seeds && python3 -I factexp.py gen && python3 -I factexp.py run
python3 -I factexp.py floor && python3 -I factexp.py analyze
```
