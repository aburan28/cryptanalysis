# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

<!-- Written for a fresh session with none of this conversation. -->

## Goal
Owner request: "Work on plane quartics and hyperelliptic index calculus speed ups for genus 3 and don't stop until you improve", and "Integrate all the stuff in this slide deck" (Vitse-Joux cover-and-decomposition: double large prime, Diem relations, GHS covers, Nagao/Gaudry/Semaev decomposition). Success criterion (owner, 2026-10-15): every verified, measured improvement over the current index-calculus baseline counts; beating Pollard rho is the long-term goal, reached iteratively; report the gap to the matched rho as the distance remaining. Relabelling and accounting changes are not improvements.

## Lead / hypothesis
Order-14 automorphism fold of genus-3 point decomposition on y^2 = c(x^7 + a): sigma = iota o rho, (x, y) -> (zeta7 x, -y), acts on the Jacobian as mu (primitive 14th root of unity mod N), so one column per sigma-orbit of places (about 7x fewer columns than the merged +- fold, 14x than unfolded). The matched rho gains sqrt 7 from the same automorphism (`--rho-automorphism`). Predecessor: merged +- fold (PRs #2352, #2355): E3 vs the plain rho model at nb 48 was "mixed". Confirm: fold-14 below fold-2, the walk and the automorphism-matched rho model in counted products AND single-thread wall, robustly (inversion weights 8, 32). Kill: any of those fails on the measured seeds, reported as such.

## Spec
`suite/docs/highgenus/evidence/hec-decomp-fold14-20261207/PREREG.md` (frozen at commit 4a0973aa), runner `decomp_fold14_ab.sh`, summarizer `decomp_fold14_summary.py` (pilot and measured modes). Study `hec-decomp-fold14-20261207`, master 0x405b7aa8ba647aa3, measured seeds 3698599408 386856133 1747962035 (spares 3636289073 3749334635 223033463), pilot seed 502902440. Binary `suite/target/release/ca-ic` sha256 f03976c2b0b1df72d6ac5b515e52b2e885332487641934c9845f41b32a38f6c5 (built at c71c56c0, cargo-bumped uncommitted Cargo.lock). All runs RAYON_NUM_THREADS=1, serial, container otherwise idle.

## State
Code merged to main in #2356 (orbit.rs, ic.rs, pipeline.rs, hec.rs flags `--decomp-fold14`, `--rho-automorphism`); integration test and matched rho walk on this branch (PR #2357, draft). 12 unit/integration tests pass. Smoke on non-study seed 1 (disclosed in PREREG): nb 40..52 fold-14 verified, total 6.7e7..1.7e9, wall 0.73..20.8 s, below both rho models (rhopa total 1.7e8..1.1e10, wall 4.2..297 s). No pilot or measured seed has been run yet. Summarizer tested on synthetic data built from the smoke JSON.

## Next steps
1. `scripts/checkpoint.sh push` then `gate`; `python3 tools/benchrec.py init ...` and `run` (units fmul / wall_s).
2. Pilot: `cd suite && SEEDS=502902440 REPLAY_SEEDS= CELL_TIMEOUT=900 ARMS="<arm2f and arm2f14 grid>" NBS="40 42 44 46 48 50 52" docs/highgenus/evidence/hec-decomp-fold14-20261207/decomp_fold14_ab.sh <pilotdir>`; then `decomp_fold14_summary.py pilot <pilotdir> --plan-a A.tsv --plan-b B.tsv --ext-plan E.tsv`; run E.tsv once (PLAN=E.tsv), re-run `pilot`.
3. Stage A: `PLAN=A.tsv ... decomp_fold14_ab.sh <measdir>`; stage B: `PLAN=B.tsv` into the same dir. Then `decomp_fold14_summary.py measured <measdir> --pilot <pilotdir> --json summary.json` (and `--as-frozen`).
4. Evidence README, tables, chart, report, fact-check, benchrec close, tick ACTIVE line, mark PR #2357 ready, run report in the PR body (model: resolve from the session; thinking xhigh; run hash rh1-65bee09c9bf154a4).

## Runs in flight
none

## Stop and success conditions
Stop when F1-F6 and C are computed on gated cells and reported as they fall (negative included). Success = a verified measured improvement over the fold-2 baseline and the walk (F1, F2); the gap to the matched rho (F4) is reported either way. A negative result is reported; the persistent research loop then continues with the next lever (factor-base/plan cost, plane quartic Diem lines, GHS cover, cover-and-decomposition).

## Open questions
research-kb unreachable (prior art unverified); S3 store invalid (raw-run tarball above 64 KiB trips the store check; `large-file-ok` label and PR comments were classifier-denied); the `Cargo.lock` sha2 bump is cargo's, uncommitted; CI checks pcc-gate, records, shellcheck+actionlint red on main.
