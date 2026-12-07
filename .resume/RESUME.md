# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

<!-- Written for a fresh session with none of this conversation. -->

## Goal
Owner request: "Work on plane quartics and hyperelliptic index calculus speed ups for genus 3 and don't stop until you improve", and "Integrate all the stuff in this slide deck" (Vitse-Joux cover-and-decomposition: double large prime, Diem relations, GHS covers, Nagao/Gaudry/Semaev decomposition). Success criterion (owner, 2026-10-15): every verified, measured improvement over the current index-calculus baseline counts; beating Pollard rho is the long-term goal, reached iteratively; report the gap to the matched rho as the distance remaining. Relabelling and accounting changes are not improvements.

## Lead / hypothesis
Order-14 automorphism fold of genus-3 point decomposition on y^2 = c(x^7 + a): sigma = iota o rho, (x, y) -> (zeta7 x, -y), acts on the Jacobian as mu (primitive 14th root of unity mod N), so one column per sigma-orbit of places (about 7x fewer columns than the merged +- fold, 14x than unfolded). The matched rho gains sqrt 7 from the same automorphism (`--rho-automorphism`). Predecessor: merged +- fold (PRs #2352, #2355): E3 vs the plain rho model at nb 48 was "mixed". Confirm: fold-14 below fold-2, the walk and the automorphism-matched rho model in counted products AND single-thread wall, robustly (inversion weights 8, 32). Kill: any of those fails on the measured seeds, reported as such.

## Spec
`suite/docs/highgenus/evidence/hec-decomp-fold14-20261207/PREREG.md` (frozen at commit 4a0973aa), runner `decomp_fold14_ab.sh`, summarizer `decomp_fold14_summary.py` (pilot and measured modes). Study `hec-decomp-fold14-20261207`, master 0x405b7aa8ba647aa3, measured seeds 3698599408 386856133 1747962035 (spares 3636289073 3749334635 223033463), pilot seed 502902440. Binary `suite/target/release/ca-ic` sha256 f03976c2b0b1df72d6ac5b515e52b2e885332487641934c9845f41b32a38f6c5 (built at c71c56c0, cargo-bumped uncommitted Cargo.lock). All runs RAYON_NUM_THREADS=1, serial, container otherwise idle.

## State

Stage A and stage B finished on one host (204 runs, one 1800 s timeout: nb 48 measured negation-map `rho`, seed 3698599408). Summaries (`summary.json`, `summary_as_frozen.json`), supplement, tables, chart, report, README and the raw archive `ab14-runs.tar.gz` are committed in `suite/docs/highgenus/evidence/hec-decomp-fold14-20261207/` on branch claude/upbeat-darwin-pckteq (head 03822020 or later). Result: F1, F2, F4 (both lower and robust at nb 40-52, registered headline sizes nb 48 and 52), F3, C, P1-P5 hold; F5 passes (the wall test against rhopa by only 0.0009); one cell not measured. The first independent fact-check found the supplement counting the factor-base counters twice; corrected and committed; a second fact-check of the changed parts was requested. Bench record `benchmarks/records/20261207T1155Z-hec-decomp-fold14-ab.json` has the 14 headline metrics and the raw archive but is still OPEN. No evidence PR is open yet (#2359-#2361 merged earlier).

## Next steps

1. Read the second fact-check; fix any discrepancy in README/report/tables (builders are in the evidence directory; README is generated from the committed tables by hand, edit it directly).
2. `python3 tools/benchrec.py close benchmarks/records/20261207T1155Z-hec-decomp-fold14-ab.json --status measured --report <evidence>/report.pdf --svg <evidence>/fold14-chart.svg --summary '...'`, commit it.
3. Tick the order-14 line in `docs/ACTIVE.md` (add the evidence PR number), refresh this note, `scripts/checkpoint.sh push` and `gate`.
4. Open the evidence PR as a draft (body ends with the Run report: Model: resolve from the session; thinking level xhigh; run hash rh1-65bee09c9bf154a4; session ID session_01QejjAy9AkPZSfCDyU8LyWR; head commit), subscribe to its activity, mark it ready when checks that this change can affect are green or red only on the known S3/pcc-gate/shellcheck blockers.
5. Next lever (own PREREG): relation collection is now two thirds of the wall at nb 52; candidates are batching inversions and a cheaper oracle for the orbit base; for curves without the automorphism the deck's plane-quartic Diem lines and cover-and-decomposition over F_(q^6).

## Runs in flight

none.

## Stop and success conditions
Stop when F1-F6 and C are computed on gated cells and reported as they fall (negative included). Success = a verified measured improvement over the fold-2 baseline and the walk (F1, F2); the gap to the matched rho (F4) is reported either way. A negative result is reported; the persistent research loop then continues with the next lever (factor-base/plan cost, plane quartic Diem lines, GHS cover, cover-and-decomposition).

## Open questions
research-kb unreachable (prior art unverified); S3 store invalid (raw-run tarball above 64 KiB trips the store check; `large-file-ok` label and PR comments were classifier-denied); the `Cargo.lock` sha2 bump is cargo's, uncommitted; CI checks pcc-gate, records, shellcheck+actionlint red on main.
