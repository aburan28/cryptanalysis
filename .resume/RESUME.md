# Resume: cryptanalysis @ claude/hec-fast-smooth-20261208 (study hec-fastsmooth-20261208)

## Goal
Lever 2 of 8 of the parallel Vitse-Joux programme (parent session_01QejjAy9AkPZSfCDyU8LyWR, owner "All in
parallel", 2026-12-08): a cheaper per-trial smoothness test in the genus-3 decomposition relation path, flag
`--fast-smooth`, default off. Owner success criterion: every verified, measured improvement over the current
index-calculus baseline (here: the `--fast-places` arm) is a success; report the gap to the matched rho as the
distance remaining; a null/negative is reported with its evidence.

## Lead / hypothesis
A scratch callgrind profile (nb 40, seed 4242, --fast-places on) puts the per-trial `decompose` at 33% of all
instructions: `is_smooth` 21.9% (dominated by one `x^p mod u` Frobenius, 14.8%) + `factor` 10.8%. For a reduced
genus-3 divisor the Mumford u(x) has degree <= 3, and `is_smooth(1,.)` asks whether u splits completely over F_p.
`Poly::is_1_smooth_fast` returns the SAME boolean using a discriminant and at most one Legendre symbol where a
theorem decides (degree 2 by b^2-4c; degree 3 by the cubic discriminant, Stickelberger), keeping the Frobenius only
for the square-discriminant cubics; it draws no randomness and `factor()` is unchanged, so relations, matrix,
logarithm and every counted group operation are identical (gate E0) and only the index_calculus/relations field
operations and times change. Confirms: E0 holds and `total` + end-to-end seconds lower in the median and >= 2 of 3
seeds, robust (S_8, S_32). Kills: E0 fails anywhere (defect), or total/e2e not lower.

## Spec
`suite/docs/highgenus/evidence/hec-fastsmooth-20261208/PREREG.md` (frozen, commit 2d8bed067). Code commit
`d2c69e3d6` (feature), `Poly::is_1_smooth_fast` (poly.rs), `HyperellipticCurve::decompose` + `fast_smooth_applies`
(ic.rs, cantor.rs), plumbing pipeline.rs + hec.rs. Runner `fastsmooth_ab.sh`, summarizer `fastsmooth_summary.py`,
replay `fastsmooth_replay_check.py`, visuals `make_visuals.py`. Master seed 0xa32b0fc081db261c; measured seeds
2194512143, 4148150676, 4202293286 (replacements 3943504205, 1746701272, 1194686788); pilot 3391574776,
2495363210, 488815667. Sizes nb 40, 44, 48, 52 (walk at 40, 44).

## State
Done: implementation (builds clean), unit test `is_1_smooth_fast_matches_is_smooth` (passes), clippy clean on the
five touched files, scratch E0 pairs at nb 40 and 48 seed 7 (E0 held by hand; total 0.867 / 0.827, seconds 0.823 /
0.911), PREREG frozen, runner + summarizer + replay + visuals committed. Not yet: bench record init, pilot (harness
check), measured grid, A/A replay pass, evidence README, visuals PDF, raw archive, close record, fact-check, PR.

## Next steps
1. `python3 tools/benchrec.py init --slug hec-fastsmooth-fastsmooth --problem hec-genus3-ic` and `export BENCHREC=<record>`.
2. Pilot: `NBS="40 48 52" SEEDS=3391574776 REPLAY_SEEDS= bash suite/docs/highgenus/evidence/hec-fastsmooth-20261208/fastsmooth_ab.sh <out>/pilot`,
   then `python3 -I .../fastsmooth_summary.py measured <out>/pilot --test-seeds 3391574776`.
3. Measured: `bash .../fastsmooth_ab.sh <out>/measured` (serial, nothing else running), then
   `python3 -I .../fastsmooth_summary.py measured <out>/measured --json summary.json --md tables.md` and `--as-frozen`.
4. `python3 -I .../fastsmooth_replay_check.py <out>/measured --json replay.json --md replay.md`;
   `python3 .../make_visuals.py summary.json replay.json fastsmooth-chart.svg report.pdf`.
5. README (verdicts in the PREREG wording, distance to rho), archive the raw JSONs (< 64 KiB or ask for the
   large-file-ok label), `benchrec.py add-raw` + `close`, tick the ACTIVE line, evidence PR (ready), fact-check.

## Runs in flight
none

## Stop and success conditions
Stop after the measured stage and the evidence PR. Success: PREREG H1 holds and is robust at the registered sizes;
a failure of E0 or of the end-to-end test is reported as such. BLOCKER: `git push` is refused by the benchrec
pre-push hook (707 pre-existing broken records on main, invalid S3 token) and the auto-mode classifier denies the
sanctioned `BENCHREC_SKIP git push` escape hatch, so the draft PR and evidence PR cannot be opened from this
session; all work is committed locally on branch claude/hec-fast-smooth-20261208 awaiting a push by the owner or a
permission rule for `BENCHREC_SKIP=* git push`.

## Open questions
research-kb unreachable (no novelty claim). S3 invalid (raw archive committed in-tree). The matched rho models are
unchanged by the lever, so any improvement is a constant factor on the per-trial smoothness test, not an exponent.
