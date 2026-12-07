# Resume: cryptanalysis @ claude/hec-decomposition-code-g3

## Goal
Measure whether genus-3 hyperelliptic **true point decomposition** (Nagao/Gaudry/Semaev, the Vitse-Joux
deck's method) improves on the current index-calculus baseline (the Enge-Gaudry walk), and report the
gap to matched Pollard rho at each size. Owner's criterion: every verified, measured improvement over the
current IC baseline is a success; beating rho is the long-term goal, reached iteratively; relabelling or
accounting changes are not improvements. Predecessors were two measured negatives (LA study #2259/#2260,
walk weight-cap #2262/#2264).

## Lead / hypothesis
Plain degree-1 decomposition (Arm 1) is Gaudry's O~(q^2) regime and is expected to lose to the walk below
about nb 41-42 and never to beat rho at g=3. The reduced-factor-base + large-prime arm (Arm 2, GTTD,
O~(q^{4/3}) vs rho q^{3/2}) is the candidate for beating the walk and, only at larger q, rho. A win over the
walk at any nb in the pre-registered grid is a measured improvement; Arm 2 beating the model rho at nb=44
is D3. Literature table: suite/docs/highgenus/POINT_DECOMPOSITION_PLAN.md (unverified; two eprint PDFs 403).

## Spec
suite/docs/highgenus/evidence/hec-decomposition-20261204/PREREG-addendum.md (decision rules D1-D5 and
Amendment 1, frozen before any measured cell), theory-and-predictions.md, runner decomp_ab.sh in the same
directory. Seeds: study hec-decomp-20261207, master 0x7a3e91c4d2058b6f; measured seeds 1418524227,
3428638714, 1486694171; pilot seed 2774241562 (pilot chooses the Arm 2 config per nb; measured seeds never
do). Instances: `--source jacobi --genus 3 --model hyperelliptic --n-bits nb,56 --no-fold`, nb in
34 36 38 40 42 44. Code: PR #2335 (draft), head 4fb98461 on claude/hec-decomposition-code-g3.

## State
- Code merged with origin/main and reviewed: ca-ic builds; ic_hec 36/36; highgenus 159 pass + 1 failure
  (plane_trigonal genus_four_plane_line_rows_feed_a_verified_dlp) that fails identically on origin/main's
  sources; both decomposition unit tests pass; clippy has no finding on added lines.
- Toy single-seed check only (seed 1, --n-bits 28,34, order 2^32; NOT evidence, excluded): totals walk
  7.5e6, arm1 6.6e7, arm2 4.3e7, model rho 1.0e7 counted products; every arm verified on the same instance.
- Measured grid IN FLIGHT (see below); no result yet. Independent re-review of 4fb98461 requested from session
  session_01QejjB2MhtL5Zh2iMpxmVvR; reply pending.

## Next steps
1. `python3 tools/benchrec.py init --slug hec-decomposition-ab --problem hec-g3-point-decomposition-ab`
2. Pilot (Arm 2 config per nb): from suite/, `SEEDS=2774241562 REPLAY_SEEDS= ARMS="arm2_a0.6_L1 arm2_a0.6_L2
   arm2_a0.667_L1 arm2_a0.667_L2 arm2_a0.7_L1 arm2_a0.7_L2" bash docs/highgenus/evidence/hec-decomposition-20261204/decomp_ab.sh <out>/pilot`
   (a failed pilot run drops that config for that nb; pick the argmin of total).
3. Measured grid: same script, default SEEDS/ARMS/REPLAY_SEEDS, `<out>/measured`.
4. Summarise per PREREG D1-D5 (gate: every seed verified, same group.n/planted_k across arms,
   walk_threads==1); chart + report PDF; close the record; tick the ACTIVE line only with a verdict.

## Runs in flight
Measured grid started 2026-12-07 ~02:50 UTC, host = this container (4 cores, single-thread runs), driver
`/tmp/claude-0/-home-user/512e028d-2d03-5058-99d8-48a3fc47895e/scratchpad/ab/run_measured.sh` (two benchrec-wrapped
invocations of decomp_ab.sh), output dir `.../scratchpad/ab/measured/` (runs.tsv + per-run JSON), log
`.../ab/measured.log` ends with ALL_DONE. Pilot output (pilot seed only) is in `.../ab/pilot/`; pilot argmin:
a=0.8,L=2 at nb 34-40, a=0.75 at nb 42, a=0.7 at nb 44 (Amendments 1b, 1c). If the container is lost the raw JSON is
lost with it: re-run `run_measured.sh` (deterministic per seed). Summarise with
`python3 -I suite/docs/highgenus/evidence/hec-decomposition-20261204/decomp_ab_summary.py <measured> --pilot <pilot> --json out.json`.

## Stop and success conditions
Per-cell timeout 1800 s (over it = "not measured"). Success = a verified, measured improvement over the walk
(D1/D2) reported with total/rho; D3 only if median total < model rho at nb=44 with every seed verified.
Otherwise a measured negative with the obstruction named. Words "just beyond reach" are banned in the verdict.

## Open questions
- GTTD exact crossover table not independently verified.
- Remaining deck items: plane-quartic Diem lines (own pre-registration), GHS covers, cover-and-decomposition
  over F_{q^6}, O~(q) write-up.
- The 1 pre-existing plane_trigonal test failure on origin/main is not part of this work.

## Parallel handoff: P-224 additive ladder PR #2345

Branch `codex/nist-p224-additive-ladder-20261130` contains the complete
producer-unverified P-224 `P,Q,P+Q,2P` signed-lift ladder. Four exact Tian
systems yielded 48 roots in eight six-permutation divisor orbits; exact
Khuri--Makdisi doubling and addition selected unique compatible signs. The
6,931-byte certificate is
`experiments/nist-333-transfer-20261120/artifacts/p224_additive_ladder.json`
at SHA-256 `741f9d6f852ff767716841e7800dc72a89eabe5524887882596d8c3abb5cd172`.
The additive file passed 7 tests in 636.181 s and the full NIST suite passed 81
tests in 1239.511 s with one expected optional-backend skip. PR #2345 is ready
for review. The next mathematical gate is global interpolation with a second
divisor chart and exceptional/projective fibers, followed by the transpose and
executable `pi^dagger*pi=[3]`; no speedup is established. [pcc:unverified]
