# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

<!-- Written for a fresh session with none of this conversation. -->

## Goal
Owner request: "Work on plane quartics and hyperelliptic index calculus speed ups for genus 3 and don't stop until you improve", and "Integrate all the stuff in this slide deck" (Vitse-Joux cover-and-decomposition: double large prime, Diem relations, GHS covers, Nagao/Gaudry/Semaev decomposition). Success criterion (owner, 2026-10-15): every verified, measured improvement over the current index-calculus baseline counts; beating Pollard rho is the long-term goal, reached iteratively; report the gap to the matched rho as the distance remaining. Relabelling and accounting changes are not improvements.

## Lead / hypothesis
Order-14 automorphism fold of genus-3 point decomposition on y^2 = c(x^7 + a): sigma = iota o rho, (x, y) -> (zeta7 x, -y), acts on the Jacobian as mu (primitive 14th root of unity mod N), so one column per sigma-orbit of places (about 7x fewer columns than the merged +- fold, 14x than unfolded). The matched rho gains sqrt 7 from the same automorphism (`--rho-automorphism`). Predecessor: merged +- fold (PRs #2352, #2355): E3 vs the plain rho model at nb 48 was "mixed". Confirm: fold-14 below fold-2, the walk and the automorphism-matched rho model in counted products AND single-thread wall, robustly (inversion weights 8, 32). Kill: any of those fails on the measured seeds, reported as such.

## Spec
`suite/docs/highgenus/evidence/hec-decomp-fold14-20261207/PREREG.md` (frozen at commit 4a0973aa), runner `decomp_fold14_ab.sh`, summarizer `decomp_fold14_summary.py` (pilot and measured modes). Study `hec-decomp-fold14-20261207`, master 0x405b7aa8ba647aa3, measured seeds 3698599408 386856133 1747962035 (spares 3636289073 3749334635 223033463), pilot seed 502902440. Binary `suite/target/release/ca-ic` sha256 f03976c2b0b1df72d6ac5b515e52b2e885332487641934c9845f41b32a38f6c5 (built at c71c56c0, cargo-bumped uncommitted Cargo.lock). All runs RAYON_NUM_THREADS=1, serial, container otherwise idle.

## State

Order-14 fold study finished: stage A and B (204 runs, one 1800 s timeout), summaries, tables, report, README (two fact-check rounds applied), raw archive and the CLOSED bench record are on branch claude/upbeat-darwin-pckteq; evidence PR #2362 is open, marked ready for review and subscribed (head 0b8342a7 or later). ACTIVE line ticked. Result: F1, F2, F4 (both lower and robust at nb 40-52; headline sizes nb 48 total 0.134 / wall 0.082 of rhopa, nb 52 0.120 / 0.079), F3, C, P1-P5 hold; F5 wall test against rhopa passes by 0.0009 only; one cell not measured. Known red CI: S3-token checks (store, artifacts, records), pcc-gate on main, install.sh SC2016 shellcheck.

## Next steps

1. Handle PR #2362 events (subscribed): fix failures this change causes; do not comment on GitHub unless asked (the classifier denied a status comment and the large-file-ok label earlier).
2. Next lever, own PREREG and own ACTIVE line + draft PR first: relation collection is two thirds of the wall at nb 52 (batch the per-relation inversions, cheaper oracle for the orbit base); for curves without this automorphism, the deck's plane-quartic Diem line relations, GHS covers, cover-and-decomposition over F_(q^6), an O~(q) write-up. Persistent research loop: a positive result does not end the objective either.

## Runs in flight

none.

## Stop and success conditions
Stop when F1-F6 and C are computed on gated cells and reported as they fall (negative included). Success = a verified measured improvement over the fold-2 baseline and the walk (F1, F2); the gap to the matched rho (F4) is reported either way. A negative result is reported; the persistent research loop then continues with the next lever (factor-base/plan cost, plane quartic Diem lines, GHS cover, cover-and-decomposition).

## Open questions
research-kb unreachable (prior art unverified); S3 store invalid (raw-run tarball above 64 KiB trips the store check; `large-file-ok` label and PR comments were classifier-denied); the `Cargo.lock` sha2 bump is cargo's, uncommitted; CI checks pcc-gate, records, shellcheck+actionlint red on main.
