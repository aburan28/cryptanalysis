# FACTEXP control arm: independent adversarial verification

**This is a local development check, not a benchmark record. All numbers are [pcc:unverified].** There was no S3 store, no
benchrec, no replay certificate and no validator. The verifier session ran on 2026-11-29 and assumed that the implementer
might be sabotaging the work.

Lead card checked: `../LEAD-2-FACTEXP-exponent-claim-screen.md`. `git diff` on it is empty, so it is unchanged since
commit 3fa581731. RESULTS.md claims no S1-S4 verdict, and the card's P1/P2 predictions and S3 thresholds are not used.

## What was checked and how

The verifier's scratch copies are in `/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/fv/`.
They are not committed. Every re-run used a copy of `tools/factexp/factexp.py` in which only `OUT` was changed to point
at the scratchpad. The lane files were not overwritten.

| check | result |
|:--|:--|
| seeds.json streams re-derived as `int(sha256("20261129:<stream>")[:16],16)` | 34/34 match |
| seeds.json written before instances and results (mtimes 04:56:27.965 < 04:56:28.006 < 04:56:34.97) | yes |
| instances regenerated from the frozen seeds by the verifier | byte-identical to `instances.json` |
| 16 instances: p*q = n, n has exactly the stated bits, p and q are distinct and each has half that bit length, all 32 factors pass `openssl prime` | all pass |
| 32 result rows: rc 0, status ok, recorded factors multiply to n and equal {p, q} | 32/32 (checked by the verifier, independently of the script's flag) |
| script's verification logic | `f*c == n and 1<f<n and {f,c}=={p,q}`, exact Python integers. A row is marked unverified otherwise and dropped from the analysis |
| interleaving | seq 0..31 is contiguous. A is seq 0-15 in the order given by the `factexp/schedule` seed (the verifier re-shuffled it and got the same order). B is the exact reverse |
| OLS slope / intercept (numpy.polyfit, independent of the script's `fit`) | identical to analysis.json to every printed digit |
| bootstrap CI recomputed with a different RNG (numpy, 5000 resamples, stratified) | A [0.0206, 0.0300], B [0.0209, 0.0269]; reported [0.0208, 0.0299] and [0.0209, 0.0268] |
| geomean wall per size, A/A ratios, 10.1-44.4 ms range, CPU/wall 0.765-0.994, loadavg 3.06 | all reproduced from results.jsonl |
| floor input 1152921504606846883 | `openssl prime`: prime. crax returns `failure: "n is < 4 or prime"` and exits 1 without sieving |
| network use | none. The script only runs subprocesses of the local binary and contains no socket or http code |
| plot.svg | parses as XML |

## Re-run (two replicates of the full 32-run schedule, same seeds and instances)

The command was `python3 -I fx.py run`, which exited 0. The bash `time` result for the whole 32-run pass was 0.702 s real,
0.597 s user and 0.086 s sys. `analyze` and `floor` also exited 0. Load average was 2.01 for the whole pass. The crax
binary's sha256 is 9507b94b8e69af13dfa2c38df914a4d6738fdad15a1fccccae407b7b16ff81b1. The implementer did not record the
binary hash, so this hash is for the current binary only.

| quantity | original | re-run 1 | re-run 2 |
|:--|--:|--:|--:|
| runs verified | 32/32 | 32/32 | 32/32 |
| wall slope A, log2(s)/bit | 0.0254 [0.0208, 0.0299] | 0.0233 [0.0191, 0.0265] | 0.0232 [0.0193, 0.0273] |
| wall slope B | 0.0238 [0.0209, 0.0268] | 0.0208 [0.0162, 0.0252] | 0.0228 [0.0179, 0.0267] |
| CPU slope A | 0.0251 | 0.0226 | 0.0232 |
| CPU slope B | 0.0227 | 0.0227 | 0.0232 |
| geomean wall 120 bits A/B, s | 0.0360 / 0.0367 | 0.0362 / 0.0324 | 0.0323 / 0.0350 |
| per-cell A/A wall ratio range | 0.758 to 1.281 | 0.698 to 1.810 | 0.961 to 1.291 |
| wall range, ms | 10.1-44.4 | 10.4-40.5 | 10.4-40.9 |
| floor median wall / CPU, ms | 3.3 / 2.8 | 3.0 / 2.8 | n/a |

The factor-base sizes chosen by crax are identical to the original run in every cell. Each original slope lies inside at
least one re-run 95% interval, so the original numbers reproduce within the timing noise.

## Findings

No blocking issues were found. Every number in RESULTS.md matches the raw file and reproduces within noise. Every
factorization is checked by exact multiplication. The run order is interleaved and seeded. The slope arithmetic is
correct.

Non-blocking notes:

1. **Startup wording.** "Startup-dominated" overstates the role of process start. The 3.3 ms floor is 9-30% of the median
   wall time (23%, 30%, 16% and 9% at 60, 80, 100 and 120 bits). Fits on crax's own `total_seconds` give slopes of
   0.0304 (A) and 0.0299 (B). Subtracting the floor gives 0.0306 (A) and 0.0284 (B). The flat part comes mostly from
   crax's minimum internal cost: 80 bits runs faster than 60 bits inside crax too. The conclusion still holds. The
   L[1/2, 1] local slope near 120 bits is about 0.14 log2/bit (verifier's arithmetic), so 0.025-0.030 is not an
   asymptotic QS slope and cannot serve as the S3 control.
2. **A/A noise is larger than reported.** In re-run 1 one 80-bit cell had B/A = 1.81, and the 100-bit geomean was 0.831.
   The A/A noise floor at ms resolution on this shared host is closer to ±80% per cell than ±25%. "H-AA-no-drift
   supported" is weak evidence.
3. **Hypothesis labels are post hoc.** H-control-slope-usable, H-AA-no-drift and H-qs-accepts-all-sizes are not in the
   card, which has P1/P2 and S1-S4. RESULTS.md does not claim they were preregistered, but the implementer's report
   presents them as hypotheses.
4. **Deviations from the card (all disclosed).** The runs used 4 replicates instead of 8. The stream names lack the
   `<claim-id>` component. The order is mirrored A..B rather than ABBA per cell. RSA-100/110/120/129 were not run. The
   analyst was not masked.
5. **Binary and earlier runs not recorded.** No crax binary hash or commit is recorded in results.jsonl. The binary
   mtime is 04:55:24, about one minute before seeds.json (04:56:27). All lane files were rewritten in one pass at 04:56,
   so the verifier cannot rule out earlier discarded runs. The factors are deterministic, so this does not affect
   correctness.
6. **CPU time measurement.** CPU time is `RUSAGE_CHILDREN` deltas. This is correct for one child at a time with
   `--threads 1`.

## What the verifier could not do

- No benchrec, S3, isolab-eks, replay certificate or validator. This is a local check only.
- No isolated host and no PMU. The verifier's re-runs shared the 4-core host with other agents.
- The verifier did not rebuild crax from source to tie the binary to a commit.
