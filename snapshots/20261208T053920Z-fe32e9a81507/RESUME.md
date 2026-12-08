# Resume: Frobenius geometric chart controls

## Goal
Investigate a factor-base strategy that may reduce the degree of an ECC2K-130 decomposition system. The degree reduction, challenge yield and full-cost advantage remain unproven.

## Lead / hypothesis
Use a polynomial geometric seed and relative Frobenius shifts as separately solved charts. Small mixed product spaces might reduce Boolean Macaulay difficulty, but chart enumeration and yield may erase any gain.

## Spec
research/frobenius_geometric_charts_20261207/PROTOCOL.md, frozen at b6488f8a4 and PR #2425. Deterministic all-coordinate n=7 controls and exact n=131 product dimensions; no random seeds or performance timing.

## State
The protocol and initial Rust evaluator are committed before running. The first control could not build: sparse checkout omitted cuda/ca_device.cuh; the failed build log is at /tmp/frobenius-chart-control-build-failure.log. The cuda directory has now been included. The next build also required challenges/elliptic/corpus.json; that missing directory is now included and the build error is saved at /tmp/frobenius-chart-control-second-build-failure.log. No chart-control result has been collected yet. The user's live campaign is untouched.

## Next steps
Run cargo test --locked --offline --release --lib frobenius_geometric_charts::tests -- --nocapture with output retained under /tmp/frobenius-chart-control.log. Inspect every target, failures and actual dimensions; compare against same-base and unshifted controls. Do not infer n=131 solving degree from these small systems.

## Runs in flight
None; run launch follows the checkpoint gate.

## Stop and success conditions
Success requires a checked degree reduction on representative valid targets, held-out tests and accounting for all charts, yield and verification. A toy-only result is not a challenge solution.

## Open questions
Whether the solver degrees differ on any target and whether a real subgroup-relation cost improves remain unmeasured.

## Completed control
At source b6488f8a4 the Rust tests passed: exact n=131 dimensions 24 and 46; the n=7 control checked every listed symbolic coordinate against direct field arithmetic. Raw log: /tmp/frobenius-chart-control.log. Across 128 field x coordinates, shifted charts did not generally lower the resolver degree; these are not all subgroup targets, and roots were not yet point-lifted. Next: implement an exact point-coordinate lifting control before interpreting the candidate as a relation source. Two sparse-checkout build failures are retained in /tmp/frobenius-chart-control-build-failure.log and /tmp/frobenius-chart-control-second-build-failure.log.

## Point control frozen
Commit 0250954a3 and draft PR #2427 add a point-coordinate control and preserve the all-coordinate log. Next run: CARGO_TARGET_DIR=/home/adamburan/cryptanalysis-make-install/suite/target CARGO_BUILD_JOBS=2 cargo test --locked --offline --release --lib all_subgroup_point_coordinates_match_exhaustive_group_addition -- --nocapture > /tmp/frobenius-point-control.log 2>&1. Test enumerates all nonidentity subgroup points and requires agreement between S3-filtered lifts and exact group addition. No result exists yet.

## Wider positive control
The ell=2 point-coordinate test passed but found zero valid subgroup relations, so it is a vacuous positive control. Before seeing ell=4 output, commit d57004f9d freezes the repair in PR #2427. Run cargo test --locked --offline --release --lib wider_chart_has_a_positive_group_witness -- --nocapture with output at /tmp/frobenius-point-control-ell4.log; it requires a real subgroup witness and compares filtered and direct group sums.

## Positive-control result and remaining checks
The ell=4 subgroup test passed. It checked all 28 nonidentity points: 6, 16 and 14 targets had subgroup decompositions for shifts 0, 1, 2 respectively; all filtered results matched direct point addition. For each shifted chart, 10 targets resolved in both charts at degree 4 and 18 were unresolved under the cap; this does not demonstrate a degree reduction. Output is committed as research/frobenius_geometric_charts_20261207/point-control-n7-ell4.log on PR #2429; full record is in PROTOCOL.md at 2b81e82da. The required release clippy command failed on 28 existing suite lints outside the chart file; see /tmp/frobenius-chart-clippy.log. The draft is not ready to merge. Next action: fix or otherwise resolve the reported baseline clippy failures without bypassing the gate, then implement a coordinate-input, wide-field evaluation and held-out controls. No candidate is established as faster or as reducing degree.

## Wide-field continuation
User requested the wide-field evaluator and held-out controls. Commit 43ef48e49 and draft PR #2438 freeze a full-width coefficient descent, coordinate witness replay, full labelled chart enumeration, accounting and the held-out protocol before the tests. Next run: CARGO_TARGET_DIR=/home/adamburan/cryptanalysis-make-install/suite/target CARGO_BUILD_JOBS=2 cargo test --locked --offline --release --lib frobenius_geometric_charts::tests -- --nocapture > /tmp/frobenius-wide-controls.log 2>&1. The n=7 and n=11 controls compare every returned outcome to exact group enumeration; the n=131 challenge test visits only five charts. Retain every result and failure. No new observations exist yet.

## Wide control initial result
At 43ef48e49, six tests passed including the exact 131-bit public-coordinate arithmetic and five explicit n=131 chart queries; two failed because the K_0/n=11 constructor returned None. Full raw output retained in the branch as wide-control-initial-failure.log. Before any n=9 output, commit eb9c5fb95 replaces the unavailable n=11 toy fixture with the pre-existing K_0/n=9 fixture and records the protocol amendment. Repeat the identical command, with output at /tmp/frobenius-wide-controls-repair.log; no claim from the truncated n=11 control.

## Repaired wide controls
At eb9c5fb95 all eight focused tests passed; output /tmp/frobenius-wide-controls-repair.log contains interleaved per-test lines because the default test runner used concurrent threads. Repeat the identical frozen controls serially only to retain unambiguous target rows: add --test-threads=1 and save /tmp/frobenius-wide-controls-serial.log. No selection or changed inputs. Then move to the separately frozen full 131^2-chart control at db0dd2b6c.

## Full challenge chart accounting
All eight focused wide controls passed at eb9c5fb95; a serial repeat is saved in /tmp/frobenius-wide-controls-serial.log. The initial n=11 control remains failed and the replacement n=9 was chosen after that failure. Commit db0dd2b6c freezes a separate exploratory full scan of all 131^2 ordered charts for ell=4 on the public ECC2K-130 point, if no witness stops it early. It uses MatrixF4 degree cap 3 and node budget 50000 per chart; output /tmp/frobenius-full-union.log. It is a small-base accounting test, not an ECC2K-130 solving or generic-yield claim.

## Full scan and sound-negative correction
The n=131 ell=4 full chart accounting at db0dd2b6c visited 17161/17161 charts, returned zero roots, degree 2 and no splits; raw output is committed in PR #2440 at 31d0a148b. While this ran, code review found that rejected polynomial roots can hide additional assignments when the solver collapses free variables. Commit b19bf786d therefore makes any no-witness chart with returned roots inconclusive. This corrects the earlier n=9 exhaustive-negative annotation; independent group enumeration still recorded no witness. The full n=131 scan had zero roots, so this specific issue does not change that result. Next run all focused tests on 31d0a148b serially and capture /tmp/frobenius-wide-corrected.log; report the cutoff behavior rather than silently asserting completeness.

## Corrected classification and matched-size continuation
At 31d0a148b the focused serial controls passed (8 passed, one ignored). The n=9 no-witness input now correctly reports 12 inconclusive charts and 12 rejected roots. Raw output /tmp/frobenius-wide-corrected.log. After observing the small-base pilot, commit a38edec3e freezes a new matched-size n=131 degree-two control at ell=16, including two fixed SHAKE256 baseline domains and three fixed coordinate inputs. Next run cargo test --locked --offline --release --lib ecc2k130_matched_degree_two_control -- --ignored --nocapture > /tmp/frobenius-matched-degree.log 2>&1. It is a per-chart comparison, not a full union yield or a claim of lower theoretical regularity.

## All-shift matched control
The n=131 matched-size degree-two control at a38edec3e passed: the two geometric charts refuted the challenge and two synthetic inputs at degree two; the unrelated chart did not resolve under that cap. Raw output is committed as matched-degree-n131.log. This is not a challenge solution or end-to-end advantage. PR #2442 commit fe32e9a81 freezes an exploratory all-shift comparison on the exact public point: two rank-16 seed unions, all 131^2 ordered charts per arm, explicit degree-two refuted/pinned/unresolved/capped counts and full construction/profile timing. Next run the full chart control and the relative-frame toy group identity under cargo test, with separate logs /tmp/frobenius-all-shifts.log and /tmp/frobenius-relative-frame.log; do not call low-degree relaxation a complete relation solve.

## Relative-frame control completed
The exhaustive n=7 relative Frobenius point-sum check at fe32e9a81 passed; raw output /tmp/frobenius-relative-frame.log. Next run cargo test --locked --offline --release --lib ecc2k130_all_shift_degree_two_control -- --ignored --nocapture > /tmp/frobenius-all-shifts.log 2>&1. This scans 17161 ordered chart pairs per arm and prints each relative shift. Treat degree-two unresolved, capped and pinned outcomes separately and charge all charts; do not infer relation yield or complete-solving costs.
