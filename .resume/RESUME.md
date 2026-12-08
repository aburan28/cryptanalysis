# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

## Goal
Speed up genus-3 hyperelliptic index calculus (user request: "plane quartics and hyperelliptic index calculus speed ups for genus 3, don't stop until you improve"; the Vitse-Joux deck: point decomposition, double large prime, automorphism folds). Owner criterion: every verified, measured improvement over the current index-calculus baseline counts; report the gap to the matched rho as the distance remaining; relabelling and accounting changes are not improvements. The order-14 fold study (PR #2362) and the restart-comb study (PR #2373) are merged. This effort: study `hec-profile-20261208`, tracking PR #2435 (draft), user go-ahead 2026-12-08 ("Yes to 22").

## Lead / hypothesis
A callgrind profile (scratch, nb 40, order-14 comb) put 68 % of the instructions in factor-base enumeration, done twice per run (the plan's count of places and the run's own build) by the generic extension-polynomial root finder, both before the timer of the registered wall; the relation path is 29 %. `--fast-places` (default off; `fast_degree_one_places` in `suite/src/highgenus/cantor.rs`, used by `enumerate_places` in `ic.rs`) finds the degree-1 places by Euler's criterion and one square root and replays the generic splitter's random draws by Legendre tests, so places, order, random stream, relations, matrix and logarithm are identical (gate E0, stricter than the comb study's: group operations and `field_ops.relations/replay/c_j` stay in the comparison). Confirms: E0 holds and `total` and end-to-end `seconds_total` are lower in the median and in >= 2 of 3 seeds, robustly (S_8, S_32). Kills: E0 fails anywhere (a defect, reported as such), or end-to-end seconds not lower. The registered wall is expected unchanged (reported, not a rule).

## Spec
`suite/docs/highgenus/evidence/hec-profile-20261208/PREREG.md` (frozen before any pilot or measured run), runner `profile_ab.sh`, summarizer `profile_summary.py`. Code at commit `940bd475`, PREREG commit `6434c7cb`. Binary `suite/target/release/ca-ic` rebuilt from that tree, sha256 `9878125a277f3815ae7cd2e615e523ac8efca60c2a844263d4c86ebfaac250fd`. Master seed `0x399a6169c8c51166`; measured seeds 2182053666, 2128788016, 3194921706 (replacements 3275975916, 2668253682, 3038638752); pilot seeds 236871456, 2177768467, 182309521. Sizes nb 40, 44, 48, 52 (walk at 40, 44). Arms `<family>_fb0` / `<family>_fb1` with `--restart-comb 8` in all, plus the rho models `rhop`, `rhopa`.

## State
Done: profile and scouting (disclosed in the PREREG), code, unit test `fast_places_match_the_generic_enumeration_and_stream` (passes), clippy (26 findings, none in a touched file), scratch identity check on seed 7 nb 40, PREREG, runner, summarizer (dry-run on the scratch pair). Bench record initialised: `benchmarks/records/20261208T0456Z-hec-profile-fastplaces.json` (`export BENCHREC=...`). Not yet: pilot (harness check), measured stage, evidence README, report, archive, fact-check, PR ready.

## Next steps
1. `scripts/checkpoint.sh push` and `gate` (the record exists).
2. Pilot (harness check, selects nothing): `cd suite/docs/highgenus/evidence/hec-profile-20261208 && NBS="40 48 52" SEEDS=236871456 REPLAY_SEEDS= python3 ../../../../../tools/benchrec.py run <record> -- bash profile_ab.sh <out>/pilot`, then `python3 -I profile_summary.py measured <out>/pilot --test-seeds 236871456`.
3. Measured: `bash profile_ab.sh <out>/measured` (serial, nothing else running), then `python3 -I profile_summary.py measured <out>/measured --json summary.json --md tables.md` and again with `--as-frozen`.
4. Evidence README (verdicts in the PREREG wording, distance to rho in total, S_8, S_32 and end-to-end seconds), archive the raw JSONs (under 64 KiB or ask for the `large-file-ok` label), close the bench record, tick the ACTIVE line, new evidence PR (ready), independent fact-check.

## Runs in flight
none

## Stop and success conditions
Stop after the measured stage and the evidence PR. Success: the PREREG's H1 claim holds and is robust at the registered sizes; a failure of E0 or of the end-to-end test is reported as such. The persistent research loop continues afterwards (comb tables once per run, cheaper smoothness test, explicit genus-3 addition formulas, batched inversions, plane-quartic Diem line relations, GHS covers, F_{q^6}, an Õ(q) write-up).

## Open questions
research-kb is unreachable from this session (no novelty claim). S3 credentials are invalid here (artifacts, store and records checks fail on main too; the raw archive is committed). The matched rho models are unchanged by the lever, so any improvement is specific to index calculus and is a constant factor on the factor-base stage, not an exponent.
