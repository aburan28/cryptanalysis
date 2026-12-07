# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

## Goal
Speed up genus-3 hyperelliptic index calculus (user request: "plane quartics and hyperelliptic
index calculus speed ups for genus 3 and don't stop until you improve", and integrate the
Vitse-Joux "Cover and Decomposition Attack on Elliptic Curves" deck). Owner criterion
(CLAUDE.md): every VERIFIED, MEASURED improvement over the current index-calculus baseline is a
success; beating Pollard rho is the long-term goal reached iteratively; report the gap to
matched rho as distance remaining. Relabelling/accounting changes are not improvements.

## Lead / hypothesis
Hyperelliptic +- symmetry ("fold") for the point-decomposition relation source: class(P-bar) =
-class(P), so log(P-bar) = -log(P); one column per conjugate pair of places (sign on each entry)
and one large-prime column per pair, ~half the columns and relations. Predecessor A/B (merged
#2335, #2350, #2351; evidence `suite/docs/highgenus/evidence/hec-decomposition-20261204/`):
Arm 2 (reduced base + 2 large primes) beat the walk at nb 42/44 (total 0.18x/0.15x, wall
0.53x/0.55x, 3/3 seeds) but stood 2.28x above the rho model at nb 44 (counted F_q products).
Confirm: folded Arm 2 lower than unfolded Arm 2 and the walk in total AND wall on fresh seeds;
kill: no improvement over unfolded at equal alpha. Gap to rho model reported either way.

## Spec
`suite/docs/highgenus/evidence/hec-decomp-fold-20261207/PREREG.md` (frozen before any run;
change only by dated amendment before the outcome it affects), runner `decomp_fold_ab.sh`,
summarizer `decomp_fold_summary.py` (same directory). Study `hec-decomp-fold-20261207`, master
seed 0x4d5ad3177e597d1b, measured seeds 2111440244 3962677002 3607513024, pilot seed 3624140556
(single seed). Instance: `--model hyperelliptic --genus 3 --source jacobi --n-bits NB,56 --no-fold
--fb-cap 400000 --force --max-seconds 3600`, single thread, NB = 40 42 44 46 48. Code under test:
`--decomp-fold`, `--rho-predict-only` (PR #2352, draft). Binary sha256 and commit are recorded in
the bench record.

## State
Done: code (ic.rs, pipeline.rs, hec.rs, mod.rs exit status) with tests (lib highgenus 160 pass
+ 1 known failure `plane_trigonal::...genus_four_plane_line_rows_feed_a_verified_dlp`, identical on
main; ic_hec 37 pass; clippy: no new warning on an added line); PREREG, runner, summarizer pushed
(commits 1d8c31d7, 187cdb69). Exploratory single-seed runs (seed 1, not a study seed, disclosed in
PREREG) suggested ~2x lower total and wall at fixed alpha. No pilot or measured seed has run yet.

## Next steps
1. (done) `benchrec init --slug hec-decomp-fold-ab --problem hec-g3-point-decomposition-fold-ab`; then pilot:
   `REPLAY_SEEDS= SEEDS=3624140556 CELL_TIMEOUT=900 bash suite/docs/highgenus/evidence/hec-decomp-fold-20261207/decomp_fold_ab.sh <scratch>/pilot`
   via `benchrec run`; then `decomp_fold_summary.py pilot <dir> --ext-plan E --plan P`; run the
   extension arms (PLAN=E, same dir) once if the edge rule fires; regenerate the plan.
2. Measured grid: `PLAN=P bash decomp_fold_ab.sh <scratch>/measured` (3 seeds + replay pass of seed 1).
3. `decomp_fold_summary.py measured <dir> --pilot <pilot dir> --json summary.json`; evidence README,
   report PDF, chart, tarball; close the bench record; tick `docs/ACTIVE.md`; PR #2352 ready for review
   only after an independent fact-check agent has read the evidence; run report in the PR body.
4. Remaining deck items (own pre-registrations): plane-quartic Diem line relations, GHS covers,
   cover-and-decomposition over F_(q^6), an O~(q) write-up.

## Runs in flight
STATE 2026-12-07 ~10:20 UTC: the measured grid (relaunched 08:24 UTC after one container restart; first launch's 11 runs set aside in
`scratchpad/fold/measured-interrupted-restart1/`, excluded) FINISHED: 136 runs in `scratchpad/fold/measured/runs.tsv`, 130 exit 0 and 6 exit 1.
The 6 failures are nb 46 seed 3607513024, all arms, "no hyperelliptic Jacobi-sum instance" (instance generator, arm-independent).
PREREG Amendment 1 (committed before any outcome was computed) replaces that seed at nb 46 only by the next derived measured seed
2718708460 (spare 2580397342) and keeps the literal frozen result via `decomp_fold_summary.py measured ... --as-frozen`.
NEXT (run, same container/host): `python3 tools/benchrec.py run benchmarks/records/20261207T0746Z-hec-decomp-fold-ab.json -- env NBS=46
SEEDS=2718708460 REPLAY_SEEDS= PLAN=<scratchpad>/fold/plan.tsv bash suite/docs/highgenus/evidence/hec-decomp-fold-20261207/decomp_fold_ab.sh
<scratchpad>/fold/measured` (6 arms; log `fold/measured-seed4.log`; ~20-40 min). If the container restarts first (host.log gap / uptime reset), set
the partial seed-4 rows aside and rerun that cell whole. Then: summarizer in both modes (`--json summary.json`, `--json summary_as_frozen.json`),
`make_tables.py`, `make_chart.py`, README + report PDF, tarball, close the bench record, tick ACTIVE.md, fact-check agent, PR #2352 ready.
(scratchpad = /tmp/claude-0/-home-user/512e028d-2d03-5058-99d8-48a3fc47895e/scratchpad). If the container is lost the runs are lost: re-run the
same grid command (same seeds, same plan; see PREREG and the bench record).

## Stop and success conditions
Success: E1/E2 hold on fresh seeds at some size (measured improvement over the unfolded arm /
the walk), E3 stated exactly at nb 48. A negative is reported as a measured negative; the research
loop continues with the next lever (AGENTS.md, persistent loop). Per-run timeout 1800 s (pilot 900 s).

## Open questions
Reference rho runs 1.8-6.0x the model's group ops (untuned, undiagnosed); the rho-model wall
(64-addition timing) is noisy (~+-25%); GTTD crossover table unverified. S3 credentials are
invalid, so the checkpoint goes to a git ref (`refs/heads/checkpoints/...`).
