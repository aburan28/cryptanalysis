# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

<!-- Written for a fresh session with none of this conversation. -->

## Goal
Owner request: "Work on plane quartics and hyperelliptic index calculus speed ups for genus 3 and don't stop until you improve", and "Integrate all the stuff in this slide deck" (Vitse-Joux cover-and-decomposition: double large prime, Diem relations, GHS covers, Nagao/Gaudry/Semaev decomposition). Success criterion (owner, 2026-10-15): every verified, measured improvement over the current index-calculus baseline counts; beating Pollard rho is the long-term goal, reached iteratively; report the gap to the matched rho as the distance remaining. Relabelling and accounting changes are not improvements.

## Lead / hypothesis
Order-14 automorphism fold of genus-3 point decomposition on y^2 = c(x^7 + a): sigma = iota o rho, (x, y) -> (zeta7 x, -y), acts on the Jacobian as mu (primitive 14th root of unity mod N), so one column per sigma-orbit of places (about 7x fewer columns than the merged +- fold, 14x than unfolded). The matched rho gains sqrt 7 from the same automorphism (`--rho-automorphism`). Predecessor: merged +- fold (PRs #2352, #2355): E3 vs the plain rho model at nb 48 was "mixed". Confirm: fold-14 below fold-2, the walk and the automorphism-matched rho model in counted products AND single-thread wall, robustly (inversion weights 8, 32). Kill: any of those fails on the measured seeds, reported as such.

## Spec
`suite/docs/highgenus/evidence/hec-decomp-fold14-20261207/PREREG.md` (frozen at commit 4a0973aa), runner `decomp_fold14_ab.sh`, summarizer `decomp_fold14_summary.py` (pilot and measured modes). Study `hec-decomp-fold14-20261207`, master 0x405b7aa8ba647aa3, measured seeds 3698599408 386856133 1747962035 (spares 3636289073 3749334635 223033463), pilot seed 502902440. Binary `suite/target/release/ca-ic` sha256 f03976c2b0b1df72d6ac5b515e52b2e885332487641934c9845f41b32a38f6c5 (built at c71c56c0, cargo-bumped uncommitted Cargo.lock). All runs RAYON_NUM_THREADS=1, serial, container otherwise idle.

## State
Code, tests, matched-rho walk and the FROZEN pre-registration are merged to main (#2356, #2357; ACTIVE-only #2358). Pilot (seed 502902440, nb 40-52, 77 runs + 2 edge-rule extension runs, all exit 0, one host) is finished: headlines arm2f14 a0.90/0.95/0.85/0.85/0.85/0.80/0.80 and arm2f a0.75/0.75/0.80/0.75/0.75/0.75/0.75 at nb 40/42/44/46/48/50/52 (edge extension a0.95 run at nb 40, 42; nb 42 moved to 0.95). Plans written by `decomp_fold14_summary.py pilot` to scratchpad fold14/planA.tsv, planB.tsv. Stage A and stage B of the measured grid NOT yet run. Results PR is #2359 (draft). Smoke on non-study seed 1 is disclosed in the PREREG.

## Next steps
1. Stage A: `python3 tools/benchrec.py run benchmarks/records/20261207T1155Z-hec-decomp-fold14-ab.json -- env PLAN=<planA.tsv> NBS="40 42 44 46 48 50 52" bash suite/docs/highgenus/evidence/hec-decomp-fold14-20261207/decomp_fold14_ab.sh <measdir>` (defaults: measured seeds, replay of seed 1, RAYON_NUM_THREADS=1, serial, nothing else running). Then stage B with PLAN=planB.tsv into the same <measdir>.
2. `decomp_fold14_summary.py measured <measdir> --pilot <pilotdir> --json summary.json` (also `--as-frozen`); make_tables14.py; chart/report; evidence README; archive pilot and measured dirs.
3. Benchrec metrics and close; independent fact-check; tick the ACTIVE line; run report in the PR body (model: resolve from the session; xhigh; rh1-65bee09c9bf154a4); mark #2359 ready.
Restart rule: the runner skips cells already recorded with exit 0; a cell killed mid-run is rerun whole.

## Runs in flight
none

## Stop and success conditions
Stop when F1-F6 and C are computed on gated cells and reported as they fall (negative included). Success = a verified measured improvement over the fold-2 baseline and the walk (F1, F2); the gap to the matched rho (F4) is reported either way. A negative result is reported; the persistent research loop then continues with the next lever (factor-base/plan cost, plane quartic Diem lines, GHS cover, cover-and-decomposition).

## Open questions
research-kb unreachable (prior art unverified); S3 store invalid (raw-run tarball above 64 KiB trips the store check; `large-file-ok` label and PR comments were classifier-denied); the `Cargo.lock` sha2 bump is cargo's, uncommitted; CI checks pcc-gate, records, shellcheck+actionlint red on main.
