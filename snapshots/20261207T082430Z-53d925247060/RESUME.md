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
RESTART NOTE: the container restarted once (~08:23 UTC); the first measured launch (11 runs done) was killed and set aside in
`scratchpad/fold/measured-interrupted-restart1/` (excluded; disclose). The grid was relaunched from scratch at 08:24 UTC on a
different host (Xeon 2.30GHz, kernel v1300; the pilot ran on Xeon 2.10GHz, v1252). `scratchpad/fold/host.log` logs host every 2 min;
a gap/uptime reset means another restart: then set the partial run aside again and relaunch (a cell must not span hosts).
Measured grid: `python3 tools/benchrec.py run benchmarks/records/20261207T0746Z-hec-decomp-fold-ab.json -- env NBS="40 42 44 46 48" PLAN=<scratchpad>/fold/plan.tsv bash suite/docs/highgenus/evidence/hec-decomp-fold-20261207/decomp_fold_ab.sh <scratchpad>/fold/measured`
(scratchpad = /tmp/claude-0/-home-user/512e028d-2d03-5058-99d8-48a3fc47895e/scratchpad). Log `fold/measured.log`; runs.tsv in
`fold/measured/`. Expected ~2.5 h (walk at nb 46/48 may time out at 1800 s = "not measured"). Check:
`pgrep -af decomp_fold_ab`; `wc -l fold/measured/runs.tsv` (expect ~200 rows when done). If the container is lost the runs
are lost: re-run the same command (same seeds, same plan).

## Stop and success conditions
Success: E1/E2 hold on fresh seeds at some size (measured improvement over the unfolded arm /
the walk), E3 stated exactly at nb 48. A negative is reported as a measured negative; the research
loop continues with the next lever (AGENTS.md, persistent loop). Per-run timeout 1800 s (pilot 900 s).

## Open questions
Reference rho runs 1.8-6.0x the model's group ops (untuned, undiagnosed); the rho-model wall
(64-addition timing) is noisy (~+-25%); GTTD crossover table unverified. S3 credentials are
invalid, so the checkpoint goes to a git ref (`refs/heads/checkpoints/...`).
