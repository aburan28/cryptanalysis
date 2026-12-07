# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

## Goal
Speed up genus-3 hyperelliptic index calculus (user request: "plane quartics and hyperelliptic index calculus speed ups for genus 3, don't stop until you improve"; the Vitse-Joux deck: point decomposition, double large prime, automorphism folds). Owner criterion: every verified, measured improvement over the current index-calculus baseline counts; report the gap to the matched rho as the distance remaining; relabelling and accounting changes are not improvements. The order-14 fold study is merged (PR #2362). This effort: study `hec-restart-20261207`, PR #2363 (draft).

## Lead / hypothesis
Relation walks restart every 8 smooth hits from a fresh `alpha*D1 + beta*D2` computed by two double-and-add scalar multiplications (about 156 group operations at nb 52). In the order-14 study's nb 52 headline run: 852,759 trials, 17,705 walks, 3.61M walk group operations, so about 77 % are restarts. A fixed-base windowed comb (`--restart-comb W`, `FixedBase`/`RestartComb` in `suite/src/highgenus/ic.rs`) returns the same group element for the same (alpha, beta), so walks, relations, matrix and logarithm are bit-identical (gate E0) and only group operations and time change. Confirms: E0 holds and total and wall are lower in the median and in >= 2 of 3 seeds, robustly (S_8, S_32). Kills: E0 fails anywhere, or wall not lower.

## Spec
`suite/docs/highgenus/evidence/hec-restart-20261207/PREREG.md` (frozen before any pilot or measured run), runner `restart_comb_ab.sh`, summarizer `restart_comb_summary.py`. Code at commits `334b6c71` and `c21c3678`. Master seed `0xd968d16d50670682`; measured seeds 1481574727, 3853519789, 2939532753; pilot seeds 964465301, 965511587, 1742937189. Sizes nb 40, 44, 48, 52 (walk at 40, 44). Window W by the pilot rule (min of summed `relations.group_ops` over nb 40, 48, 52 on the f14 arm, w >= 2).

## State
Done: code, tests, PREREG + Amendment 1 (PR #2365 merged), pilot (W = 8), **measured stage finished 2026-12-07 ~20:00 UTC** (112 runs, all exit 0, one host; E0 holds in all 30 pairs; H1 holds and is robust for f14 and f2 at nb 40-52, for the walk at nb 40 only), replay (28 cells repeat exactly), summaries (`summary.json`, `summary_as_frozen.json`, `tables.md`), post-hoc `restart_replay_check.py`, `make_visuals.py` (chart + one-page PDF), README, raw archive `restart-runs.tar.gz` (61,695 bytes, sha256 feb6af61...), bench record closed (16 metrics, progress report regenerated). Headline: order-14 on/off total 0.742, 0.679, 0.644, 0.601 and wall 0.654, 0.613, 0.556, 0.552 at nb 40..52; order-14 with the comb / rhopa model: total 0.263, 0.194, 0.140, 0.098, wall 0.132, 0.088, 0.062, 0.053. Raw runs are in the scratchpad `restart/` (measured, pilot, derived) and in the committed archive.
In flight: an independent fact-check agent over the committed archive and README (results recorded in README Disclosure 12). Not yet: commit, push, new draft evidence PR (#2363 and #2365 are merged), tick the ACTIVE line, PR number into the line.

## Next steps
1. Apply the fact-check findings to `suite/docs/highgenus/evidence/hec-restart-20261207/README.md` (build script in the scratchpad `readme/`; the README is also plain text and can be edited directly), fill Disclosure 12.
2. Tick the `docs/ACTIVE.md` line, commit (evidence dir, bench record + progress report, ACTIVE, this note with `git add --sparse -f .resume/RESUME.md`), merge main if needed (ff-only worked), push `claude/upbeat-darwin-pckteq`, open a NEW draft PR (body lint: `python3 tools/pcc/pcc.py lint-prose --stdin < body`; Run report with model 'resolve from the session', effort xhigh, run hash rh1-65bee09c9bf154a4, session ID + head), put `PR #n` in the ACTIVE line in a follow-up commit, subscribe to PR activity, mark ready when checked.
3. Follow-ups, each its own PREREG/ACTIVE line/draft PR: profile the per-trial path and a cheaper smoothness test (more than half of the on-arm relation time at nb 52 is not counted group operations), explicit genus-3 addition formulas, batched inversions, plane-quartic Diem line relations, GHS covers. Also: the workspace `docs/results/index.json` has no record for any of the 2026-12-04..07 genus-3 hec studies (decomposition, fold, order-14, comb): add them in a workspace PR.

## Runs in flight
None. The measured stage (`buo7fl1qh`) finished; its raw data is archived. Rerun command if ever needed: `W=8 bash suite/docs/highgenus/evidence/hec-restart-20261207/restart_comb_ab.sh <out>/measured` (resumable).

## Stop and success conditions
Stop after the evidence PR is up and checked. Success: reached (H1 holds and is robust at the registered headline sizes nb 48 and 52 for the order-14 fold, E0 holds). The persistent research loop continues (next steps 3).

## Open questions
research-kb is unreachable from this session (no novelty claim). S3 credentials are invalid here (artifacts and store checks fail; the raw archive is committed, and the `size` check needs the `large-file-ok` label from the owner for any archive over 64 KiB). The matched rho models are unchanged by the comb, so the improvement is specific to index calculus.
