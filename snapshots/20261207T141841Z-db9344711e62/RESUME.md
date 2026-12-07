# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

<!-- Written for a fresh session with none of this conversation. -->

## Goal
Owner request: "Work on plane quartics and hyperelliptic index calculus speed ups for genus 3 and don't stop until you improve", and "Integrate all the stuff in this slide deck" (Vitse-Joux cover-and-decomposition: double large prime, Diem relations, GHS covers, Nagao/Gaudry/Semaev decomposition). Success criterion (owner, 2026-10-15): every verified, measured improvement over the current index-calculus baseline counts; beating Pollard rho is the long-term goal, reached iteratively; report the gap to the matched rho as the distance remaining. Relabelling and accounting changes are not improvements.

## Lead / hypothesis
Order-14 automorphism fold of genus-3 point decomposition on y^2 = c(x^7 + a): sigma = iota o rho, (x, y) -> (zeta7 x, -y), acts on the Jacobian as mu (primitive 14th root of unity mod N), so one column per sigma-orbit of places (about 7x fewer columns than the merged +- fold, 14x than unfolded). The matched rho gains sqrt 7 from the same automorphism (`--rho-automorphism`). Predecessor: merged +- fold (PRs #2352, #2355): E3 vs the plain rho model at nb 48 was "mixed". Confirm: fold-14 below fold-2, the walk and the automorphism-matched rho model in counted products AND single-thread wall, robustly (inversion weights 8, 32). Kill: any of those fails on the measured seeds, reported as such.

## Spec
`suite/docs/highgenus/evidence/hec-decomp-fold14-20261207/PREREG.md` (frozen at commit 4a0973aa), runner `decomp_fold14_ab.sh`, summarizer `decomp_fold14_summary.py` (pilot and measured modes). Study `hec-decomp-fold14-20261207`, master 0x405b7aa8ba647aa3, measured seeds 3698599408 386856133 1747962035 (spares 3636289073 3749334635 223033463), pilot seed 502902440. Binary `suite/target/release/ca-ic` sha256 f03976c2b0b1df72d6ac5b515e52b2e885332487641934c9845f41b32a38f6c5 (built at c71c56c0, cargo-bumped uncommitted Cargo.lock). All runs RAYON_NUM_THREADS=1, serial, container otherwise idle.

## State
Code, integration test, frozen PREREG (4a0973aa), pilot plans, chart/report/supplement builders and the bench record are merged to main (#2356, #2357, #2359, #2360, #2361). Pilot finished (headlines: fold-14 nb40 a0.90, nb42 a0.95, nb44 a0.85, nb46 a0.85, nb48 a0.85, nb50 a0.80, nb52 a0.80; fold-2 a0.75 except nb44 a0.80). Measured stage A finished 2026-12-07 14:18 UTC: 168 runs (129 pass 1, 39 pass 2), all exit 0, one host (Xeon 2.30 GHz, 4 cores), recorded under benchrec run on benchmarks/records/20261207T1155Z-hec-decomp-fold14-ab.json. Raw data are in the scratchpad (`.../scratchpad/fold14/measured`, `.../fold14/pilot`) and are NOT yet in the repo: archive them under the evidence directory before anything else if the container is lost. No summary has been computed on stage A yet except a between-stage test of the builders. No verdict exists.

## Next steps
1. Stage B (walk and rho, nb 40-48, `PLAN=planB.tsv`) into the same measured dir under `python3 tools/benchrec.py run <record> -- env PLAN=.../planB.tsv bash suite/docs/highgenus/evidence/hec-decomp-fold14-20261207/decomp_fold14_ab.sh <measdir>` (about 2 h, serial, container idle, RAYON_NUM_THREADS=1). The runner skips cells already recorded with exit 0. Commit the record afterwards.
2. `decomp_fold14_summary.py measured <measdir> --pilot <pilotdir> --json summary.json` and again with `--as-frozen`; `supplement14.py`, `make_tables14.py`, `make_chart14.py`, `make_report14.py`.
3. Evidence README (execution disclosures, Cargo.lock note, smoke-run disclosure, replay/A-A, sensitivity), raw-run tarball, benchrec metric/close, independent fact-check, tick the ACTIVE line, open the evidence PR, run report (model: resolve from the session; thinking xhigh; run hash rh1-65bee09c9bf154a4).

## Runs in flight
none at the time of writing; stage B is about to be launched.

## Stop and success conditions
Stop when F1-F6 and C are computed on gated cells and reported as they fall (negative included). Success = a verified measured improvement over the fold-2 baseline and the walk (F1, F2); the gap to the matched rho (F4) is reported either way. A negative result is reported; the persistent research loop then continues with the next lever (factor-base/plan cost, plane quartic Diem lines, GHS cover, cover-and-decomposition).

## Open questions
research-kb unreachable (prior art unverified); S3 store invalid (raw-run tarball above 64 KiB trips the store check; `large-file-ok` label and PR comments were classifier-denied); the `Cargo.lock` sha2 bump is cargo's, uncommitted; CI checks pcc-gate, records, shellcheck+actionlint red on main.
