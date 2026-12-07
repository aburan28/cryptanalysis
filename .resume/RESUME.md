# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

## Goal
Speed up genus-3 hyperelliptic index calculus (user request: "plane quartics and hyperelliptic index calculus speed ups for genus 3, don't stop until you improve"; the Vitse-Joux deck: point decomposition, double large prime, automorphism folds). Owner criterion: every verified, measured improvement over the current index-calculus baseline counts; report the gap to the matched rho as the distance remaining; relabelling and accounting changes are not improvements. The order-14 fold study is merged (PR #2362). This effort: study `hec-restart-20261207`, PR #2363 (draft).

## Lead / hypothesis
Relation walks restart every 8 smooth hits from a fresh `alpha*D1 + beta*D2` computed by two double-and-add scalar multiplications (about 156 group operations at nb 52). In the order-14 study's nb 52 headline run: 852,759 trials, 17,705 walks, 3.61M walk group operations, so about 77 % are restarts. A fixed-base windowed comb (`--restart-comb W`, `FixedBase`/`RestartComb` in `suite/src/highgenus/ic.rs`) returns the same group element for the same (alpha, beta), so walks, relations, matrix and logarithm are bit-identical (gate E0) and only group operations and time change. Confirms: E0 holds and total and wall are lower in the median and in >= 2 of 3 seeds, robustly (S_8, S_32). Kills: E0 fails anywhere, or wall not lower.

## Spec
`suite/docs/highgenus/evidence/hec-restart-20261207/PREREG.md` (frozen before any pilot or measured run), runner `restart_comb_ab.sh`, summarizer `restart_comb_summary.py`. Code at commits `334b6c71` and `c21c3678`. Master seed `0xd968d16d50670682`; measured seeds 1481574727, 3853519789, 2939532753; pilot seeds 964465301, 965511587, 1742937189. Sizes nb 40, 44, 48, 52 (walk at 40, 44). Window W by the pilot rule (min of summed `relations.group_ops` over nb 40, 48, 52 on the f14 arm, w >= 2).

## State
Done: scouting (disclosed in PREREG), code, two unit tests, regression check (new binary with the comb off reproduces every non-timing field of an archived order-14 run), PREREG, runner, summarizer written. Not yet: pilot, measured runs, evidence README, bench record, report. Predecessor evidence is in `suite/docs/highgenus/evidence/hec-decomp-fold14-20261207/` (merged).

## Next steps
1. `python3 tools/benchrec.py init ...` for the study (one record), then build `cd suite && cargo build --release --bin ca-ic` and note the sha256.
2. Pilot: `cd suite/docs/highgenus/evidence/hec-restart-20261207 && ARMS="f14_w0 f14_w2 f14_w3 f14_w4 f14_w5 f14_w6 f14_w8" NBS="40 48 52" SEEDS=964465301 REPLAY_SEEDS= bash restart_comb_ab.sh <out>/pilot`, then `python3 -I restart_comb_summary.py pilot <out>/pilot`.
3. Measured: `W=<w> bash restart_comb_ab.sh <out>/measured` (serial, nothing else running; about 1 h), then `python3 -I restart_comb_summary.py measured <out>/measured --window <w> --json summary.json --md tables.md`.
4. Evidence README (verdicts in the PREREG wording, caveats), archive the raw JSONs, close the bench record, tick the ACTIVE line, mark PR #2363 ready, fact-check by a separate agent.

## Runs in flight
none

## Stop and success conditions
Stop after the measured stage and the evidence PR. Success: the PREREG's H1 claim holds and is robust at the registered sizes; a failure of E0 or of the wall test is reported as such. The persistent research loop continues afterwards (explicit genus-3 addition formulas, batched inversions, plane-quartic Diem line relations, GHS covers).

## Open questions
research-kb is unreachable from this session (no novelty claim). S3 credentials are invalid here (artifacts and store checks fail; the raw archive is committed, and the `size` check needs the `large-file-ok` label from the owner for any archive over 64 KiB). The matched rho models are unchanged by the comb, so the improvement is specific to index calculus.
