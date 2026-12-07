# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

## Goal
Speed up genus-3 hyperelliptic index calculus (user request: "plane quartics and hyperelliptic index calculus speed ups for genus 3, don't stop until you improve"; the Vitse-Joux deck: point decomposition, double large prime, automorphism folds). Owner criterion: every verified, measured improvement over the current index-calculus baseline counts; report the gap to the matched rho as the distance remaining; relabelling and accounting changes are not improvements. The order-14 fold study is merged (PR #2362). This effort: study `hec-restart-20261207`, PR #2363 (draft).

## Lead / hypothesis
Relation walks restart every 8 smooth hits from a fresh `alpha*D1 + beta*D2` computed by two double-and-add scalar multiplications (about 156 group operations at nb 52). In the order-14 study's nb 52 headline run: 852,759 trials, 17,705 walks, 3.61M walk group operations, so about 77 % are restarts. A fixed-base windowed comb (`--restart-comb W`, `FixedBase`/`RestartComb` in `suite/src/highgenus/ic.rs`) returns the same group element for the same (alpha, beta), so walks, relations, matrix and logarithm are bit-identical (gate E0) and only group operations and time change. Confirms: E0 holds and total and wall are lower in the median and in >= 2 of 3 seeds, robustly (S_8, S_32). Kills: E0 fails anywhere, or wall not lower.

## Spec
`suite/docs/highgenus/evidence/hec-restart-20261207/PREREG.md` (frozen before any pilot or measured run), runner `restart_comb_ab.sh`, summarizer `restart_comb_summary.py`. Code at commits `334b6c71` and `c21c3678`. Master seed `0xd968d16d50670682`; measured seeds 1481574727, 3853519789, 2939532753; pilot seeds 964465301, 965511587, 1742937189. Sizes nb 40, 44, 48, 52 (walk at 40, 44). Window W by the pilot rule (min of summed `relations.group_ops` over nb 40, 48, 52 on the f14 arm, w >= 2).

## State
Done: scouting (disclosed in PREREG), code, two unit tests, regression check, PREREG + Amendment 1, runner, summarizer, resume checkpoint, bench record opened, PRs: tracking #2363 (merged, line only), code + PREREG #2365 (draft). Pilot done (seed 964465301, nb 40/48/52, windows 0,2,3,4,5,6,8, E0 held for all vs w0): summed `relations.group_ops` by w = 2:2188119, 3:1982264, 4:1853127, 5:1750115, 6:1688198, 8:1661691, so **W = 8** by the frozen rule. Pilot raw data: `/tmp/claude-0/-home-user/512e028d-2d03-5058-99d8-48a3fc47895e/scratchpad/restart/pilot` (runs.tsv, JSONs, pilot_summary.json); lost if the container is reclaimed, then rerun the pilot (deterministic group-op counts) or take W = 8 from here. Not yet: measured stage, evidence README, report, bench record close.

## Next steps
1. Wait for the measured stage (do not run anything else meanwhile); then summarize (command under Runs in flight), `--as-frozen` too.
2. Evidence README (verdicts in the PREREG wording, caveats), archive raw JSONs (`restart-runs.tar.gz`, committed; note the S3 blocker and `large-file-ok`), report PDF + chart if time, bench record metrics + close, tick the ACTIVE line, evidence PR (new draft), lint the PR body with `printf '%s' "$(cat body)" | python3 tools/pcc/pcc.py lint-prose --stdin` first, fact-check by a separate agent.

## Runs in flight
Measured stage launched 2026-12-07 about 19:00 UTC: `python3 tools/benchrec.py run $BENCHREC -- env W=8 bash suite/docs/highgenus/evidence/hec-restart-20261207/restart_comb_ab.sh /tmp/claude-0/-home-user/512e028d-2d03-5058-99d8-48a3fc47895e/scratchpad/restart/measured` (BENCHREC=benchmarks/records/20261207T1844Z-hec-restart-ab.json), serial, single thread, about 1 h (pass 1 three seeds, pass 2 replay of seed 1). Resumable: rerun the same command, finished cells are skipped. Check: `tail runs.tsv` in the out dir. Collect: `python3 -I restart_comb_summary.py measured <out>/measured --window 8 --json summary.json --md tables.md`.

## Stop and success conditions
Stop after the measured stage and the evidence PR. Success: the PREREG's H1 claim holds and is robust at the registered sizes; a failure of E0 or of the wall test is reported as such. The persistent research loop continues afterwards (explicit genus-3 addition formulas, batched inversions, plane-quartic Diem line relations, GHS covers).

## Open questions
research-kb is unreachable from this session (no novelty claim). S3 credentials are invalid here (artifacts and store checks fail; the raw archive is committed, and the `size` check needs the `large-file-ok` label from the owner for any archive over 64 KiB). The matched rho models are unchanged by the comb, so the improvement is specific to index calculus.
