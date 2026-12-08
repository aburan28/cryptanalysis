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

Current P-224 interpolation acquisition is running on branch
`codex/nist-p224-training-fixtures-20261207`, draft PR #2354.  Three detached
fail-closed importers have PPID 1 and independent sessions: PID 12391 runs
`Q_plus_R,two_R,P_plus_Q_plus_R` with logs
`runs/p224-interpolation-20261207/batch1cubic.import.{log,stderr.log}`; PID
12388 runs `two_Q,P_plus_two_Q,two_P_plus_Q,three_P` with
`batch2.import.{log,stderr.log}`; and PID 12384 runs the four held-out fixtures
with `batch3_heldout.import.{log,stderr.log}`.  Do not launch duplicates while
these PIDs are live.  PID 12986 runs
`SYMPY_GROUND_TYPES=python python3 -m unittest -v tests.test_finite_field_theta`
and logs to `finite_field_theta.tests.log`.  All paths are relative to
`experiments/nist-333-transfer-20261120/`.  At the latest poll, batch 1 and
batch 1 and batch 3 had entered root verification and batch 2 had decoded its
first cubic root set.  The detached regression run finished all five tests in
882.064 seconds under `SYMPY_GROUND_TYPES=python`: cubic inversion, P-224
normal-Weil set, selected-kernel fiber, coherent Weil values, and the P-256
two-division split all passed.  Its PID 12986 is now only an unreaped zombie.
The first held-out import, `two_P_plus_R`, is now accepted as well: all 12
quadratic-extension roots passed every replay check, forming two six-element
orbits; artifact SHA-256
`870323269387d533c2d218f505a7fa78b2edbabefc36cdb074adae99aa89966b`.
The first real nested-cubic import, training fixture `Q_plus_R`, is also now
accepted after all 12 roots passed the same checks; its two six-element-orbit
artifact has SHA-256
`fae1f5088af4fc440830431d5f339a8bbe27db488ca302bdecc96eccbef7d8e9`.
Batch 1 has advanced to cubic `two_R`, and the held-out importer to cubic
`P_plus_two_R`.  That held-out cubic fixture has now completed too, with all
checks true, two six-element orbits, and artifact SHA-256
`ce207b619e89126ae22ec3d2f114d176bfac79f3f0573e8cc351be368193da8a`;
the held-out importer has advanced to quadratic `two_Q_plus_R`.  `R`,
`P_plus_R`, `Q_plus_R`, `two_P_plus_R`, and `P_plus_two_R` are the only
accepted interpolation root artifacts so far.

Training fixture `two_Q` is now accepted too: its cubic root field yielded 12
fully replayed roots, two six-element divisor orbits, and artifact SHA-256
`7d4121461c2d22e3a6707f826503a02ac3dc06b1d220c8b4c5b92ce055f2acee`.
Batch 2 has advanced to quadratic `P_plus_two_Q`.

Training fixture `P_plus_two_Q` is now accepted after 12 quadratic-extension
root replays, with two six-element divisor orbits and artifact SHA-256
`b41fcb39e4ac7df7c3b98596550e35b4d3f8cb1d37230b95b8b02e2fa3a25b48`.
Batch 2 has advanced to quadratic `two_P_plus_Q`.

Training fixture `two_P_plus_Q` is now accepted after 12 quadratic-extension
root replays, with two six-element divisor orbits and artifact SHA-256
`8686a3821b48cb1232fcfc25ecf2ba02d801555488025060c1284f44b7f97236`.
Batch 2 has advanced to its final cubic fixture, `three_P`.

Held-out fixture `two_Q_plus_R` is now accepted after 12 quadratic-extension
root replays, with two six-element divisor orbits and artifact SHA-256
`7781931076181ca3c6505ac9c0459631d25e7f676f02645487253073c4bf316f`.
The held-out lane has advanced to its final cubic fixture,
`P_plus_Q_plus_two_R`.

That final held-out fixture is now accepted after 12 cubic-extension root
replays, with two six-element divisor orbits and artifact SHA-256
`01a122c53a90932778d5246e59b8ec02d6ca22e1ade61b994e6a33d845540edd`.
The held-out process exited successfully and its stdout JSON binds all four
held-out artifact hashes.  Held-out acquisition is complete, but none of
these four values may enter fitting.

Training fixture `two_R` is now accepted after all 12 cubic-extension roots
passed, with two six-element divisor orbits and artifact SHA-256
`a0824c33ae11a905443c82cc5be804bbbf6ff5664eebd699f1da671375d1649c`.
Batch 1 has advanced to its final cubic fixture, `P_plus_Q_plus_R`.

That final batch-1 fixture is now accepted after 12 cubic-extension root
replays, with two six-element divisor orbits and artifact SHA-256
`9cc932c5570fc6a579d520d1f4e0a327ae05ba9955409b0ceb5c4b169725d323`.
Batch 1 exited successfully with a complete three-artifact JSON receipt.  The
only remaining import is batch 2's `three_P`, last observed at root 11/12.

That final fixture is now accepted after 12 cubic-extension root replays, with
two six-element divisor orbits and artifact SHA-256
`fb975996e2d781c075ccbd5f101e35d976ffa8fbce6f5a0fefe4b07f20970bfd`.
Batch 2 exited successfully with a complete four-artifact JSON receipt.  All
13 new fixtures are now accepted: 156 replayed roots and 26 sign-candidate
orbits before aggregation.  The importer and regression PIDs are now only
unreaped zombies; no import process remains live.  Next run the hash-bound
acquisition aggregator and its regression tests, then checkpoint before
launching destination sign orientation.

The aggregator has now passed and written
`artifacts/p224_interpolation_root_acquisition.json`, SHA-256
`0fa646d0e895e688ecb0e8ef0f95c55f5ee885b16fe4fea821357871fdd0a36e`.
It certifies 13 fixtures, 156 roots, 26 divisor-sign candidates, field-degree
histogram `{1:1,2:5,3:7}`, and all eight exact aggregate checks.  Eleven
focused acquisition/parser/kernel/interpolation tests pass.  This closes root
acquisition only: all 13 signs remain unoriented and interpolation remains
false.  Commit and push the 11 new root artifacts, aggregate artifact, and
test; then checkpoint/gate and start `src/p224_interpolation_orient.py`
detached with `--progress`.

Destination sign orientation is now live as detached PID 21539 (PPID 1,
independent session), launched from the experiment directory with
`SYMPY_GROUND_TYPES=python python3 src/p224_interpolation_orient.py --progress --out artifacts/p224_interpolation_destination_orientation.json`.
Stdout/stderr are
`runs/p224-interpolation-20261207/orient.log` and `orient.stderr.log`.
Do not launch a duplicate while PID 21539 is live.  The run first decodes all
34 divisor candidates and constructs their rank-14 spaces, then initializes
one exact Khuri--Makdisi model and executes the 12 frozen relations.  A final
artifact is accepted only if every relation has exactly one compatible sign
assignment and all 13 new signs are selected.

Latest orientation progress: all 34 candidate spaces loaded, the model
initialized in 0.722128 s, and the first `P+R` candidate addition completed in
331.941453 s.  PID 21539 is now evaluating exact class equalities for that
candidate.  These are operational receipts only; no sign has been selected
yet and the timings are not complexity evidence.

The second `P+R` candidate addition has now completed in 340.248010 s.  The
run is executing the final two exact class equalities for the four-way joint
anchor.  No compatible pair has been accepted yet.

The joint anchor has now passed uniquely: exactly one of the four
`P + (+/-R) = +/-(P_plus_R)` pairs matched, selecting the destination signs
for both `R` and `P_plus_R`.  PID 21539 has advanced to the frozen relation
`Q + R = Q_plus_R`.  The remaining 11 new signs are not yet selected.

The `Q+R` addition completed in 335.066272 s and exactly one of the two
`Q_plus_R` candidates matched.  The run has selected three new signs total
(`R`, `P_plus_R`, `Q_plus_R`) and advanced to `R + R = two_R`.

The `R+R` addition completed in 351.661844 s and exactly one `two_R`
candidate matched.  Four new signs are selected; PID 21539 has advanced to
`P_plus_Q + R = P_plus_Q_plus_R`.

The `P_plus_Q+R` addition completed in 347.719181 s and exactly one
`P_plus_Q_plus_R` candidate matched.  Five new signs are selected; PID 21539
has advanced to `Q + Q = two_Q`.

The `Q+Q` addition completed in 333.062161 s and exactly one `two_Q`
candidate matched.  Six new signs are selected; PID 21539 has advanced to
`P_plus_Q + Q = P_plus_two_Q`.

The `P_plus_Q+Q` addition completed in 329.016997 s and exactly one
`P_plus_two_Q` candidate matched.  Seven new signs are selected; PID 21539
has advanced to `two_P + Q = two_P_plus_Q`.

The `two_P+Q` addition completed in 333.147055 s and exactly one
`two_P_plus_Q` candidate matched.  Eight new signs are selected; PID 21539
has advanced to `two_P + P = three_P`.

The `two_P+P` addition completed in 336.144840 s and exactly one `three_P`
candidate matched.  All nine new training signs are selected.  PID 21539 has
entered held-out-only orientation at `two_P + R = two_P_plus_R`; interpolation
has not run and cannot influence these four held-out sign choices.

The held-out `two_P+R` addition completed in 336.502449 s and exactly one
`two_P_plus_R` candidate matched.  Ten of thirteen new destination signs are
now selected, including all nine training signs and the first held-out sign.
PID 21539 has advanced to `P + two_R = P_plus_two_R`; interpolation still has
not run, so the held-out orientation remains independent of the fit.

The held-out `P+two_R` addition completed in 321.200120 s and exactly one
`P_plus_two_R` candidate matched.  Eleven of thirteen new destination signs
are now selected, including two of four held-out signs.  PID 21539 has
advanced to `two_Q + R = two_Q_plus_R`; the fit remains unrun.

The held-out `two_Q+R` addition completed in 329.616005 s and exactly one
`two_Q_plus_R` candidate matched.  Twelve of thirteen new destination signs
are now selected, including three of four held-out signs.  PID 21539 has
advanced to the final relation
`P_plus_Q + two_R = P_plus_Q_plus_two_R`; the fit remains unrun.

Destination orientation completed successfully.  The final
`P_plus_Q+two_R` addition took 335.809978 s and selected exactly one
`P_plus_Q_plus_two_R` sign.  The certificate is
`artifacts/p224_interpolation_destination_orientation.json`, SHA-256
`7ec52f2adf0b26dbb53836725388a5eba47d9a113dc07cdac3b695c22ce564f4`.
It records 12 unique relations, 17 selected divisors, 34 rank-14 candidate
spaces, all seven checks true, and 7434.963293 measured wall seconds.  Its
global-map, exceptional-fiber, dual-composition, and complexity flags remain
false.  Checkpoint and gate before running the frozen weight-three fit; the
fit has not run yet.

The admitted next exact command, from
`experiments/nist-333-transfer-20261120`, is
`SYMPY_GROUND_TYPES=python python3 src/p224_interpolation_fit.py --out artifacts/p224_weight_three_interpolation.json`.
Accept only six rank-13/nullity-one coefficient systems, nonzero denominators,
all 13 exact training matches, and all four exact held-out divisor matches.
On failure, preserve the falsification rather than changing the frozen rung.

The admitted frozen weight-three run exited 1 after 3.777670 wall seconds with
`AssertionError: s1 does not reproduce heldout fixture two_P_plus_R`.  It had
already obtained the unique rank-13 training fit and reproduced all training
values for `s1`; the first independent held-out value falsified that model.
No success artifact was written.  Preserve this negative result as a
structured, hash-bound rejection certificate, keep the 13+4 split frozen, and
audit the smallest next weighted-degree rung without post-hoc relaxation.

`src/p224_interpolation_fit.py` now preserves the rejection in the requested
output while still exiting nonzero.  It records every zero denominator or
coordinate mismatch, the target/predicted/residual field elements, false
acceptance checks, and the fitted coefficients.  The model and 13+4 split are
unchanged.  Pycompile, both existing fit unit tests, and `git diff --check`
pass.  Checkpoint/gate before rerunning the same exact command to emit the
durable rejection artifact.

The durable weight-three rejection artifact is
`artifacts/p224_weight_three_interpolation.json`, SHA-256
`3ce999cf74f223649a53e4e08f9cc4342bfcc679b3bcc1e66ec22576b8f13156`.
All six 13x14 constraint matrices have rank 13/nullity one, all 78 training
coordinates match, and all held-out denominators are nonzero, but all 24
held-out coordinates mismatch.  The rung is rejected, not accepted.

The next-row polynomial test is frozen in
`WEIGHT_FOUR_INTERPOLATION_PROTOCOL.md`, SHA-256
`dd705e8fe7db7722f95c991355bb5cafe79aceee37181087dcae6d46349da2b6`.
Its exact admitted command is
`SYMPY_GROUND_TYPES=python python3 src/p224_weight_four_polynomial_fit.py --out artifacts/p224_weight_four_polynomial_interpolation.json`.
The 13 weight-four features must have training rank 13; all six unique
polynomials must reproduce all four still-frozen held-out divisors.  Any
mismatch rejects the rung.  Pycompile and `git diff --check` pass; checkpoint
and gate before running it.

The frozen weight-four polynomial run exited 1 and wrote
`artifacts/p224_weight_four_polynomial_interpolation.json`, SHA-256
`91d4872191ade0bf357ef076464f1520002b98a49eb603639b185bf73645e113`.
The 13x13 training matrix has rank 13 and all 78 training coordinates replay,
but all 24 held-out coordinates mismatch.  The polynomial rung is rejected.
Next preserve both negative certificates, add regression tests, and
preregister a new-fixture weight-four rational rung; do not fit a larger model
to these 17 fixtures alone.

Both negative artifacts now have exact replay tests.  The interpolation-focused
suite passes 21 tests in 45.199 s; the weight-four/current-status pair passes
2 tests in 5.688 s.  `artifacts/assessment.json`,
`artifacts/follow_on_status.json`, README, report, requirements, attempts, and
`docs/ACTIVE.md` now record 17 oriented fixtures and both 24/24 held-out
rejections while keeping the global map, exceptional charts, transpose,
`pi^dagger*pi=[3]`, and speedup open.  The next integration step is to commit
and push this producer-unverified milestone, open a follow-up PR because
#2354 is already merged, and then start a new-fixture weight-four rational
protocol.

Follow-up PR #2401 was merged at 2026-12-07T23:33:16Z:
`https://github.com/isogeny-labs/cryptanalysis/pull/2401`, from commit
`d26fb39a4`.  New branch
`codex/nist-p224-weight-four-rational-20261207` starts from that commit.
`WEIGHT_FOUR_RATIONAL_PROTOCOL.md`, SHA-256
`9ee50b57a56fcd2c854139b28b4807fd338701626abf240ed2258a0cb2f2ab96`,
freezes the natural shared-denominator model: six weight-four numerators plus
one shared weight-four denominator, 91 homogeneous coefficients/90 projective
degrees of freedom, hence 15 training fixtures.  It retains the prior 13
training fixtures, excludes the four now-exposed heldouts, adds `three_Q` and
`four_P` as training, and freezes four fresh heldouts.  Six exact Tian solves
and six one-result orientation relations are required.

The admitted source-fixture command is
`python3 src/p224_weight_four_rational_fixtures.py --out artifacts/p224_weight_four_rational_source_fixtures.json`.
Accept only 23 distinct subgroup triples, exact source relations, prior
rejection/hash bindings, exclusion of the old heldouts, and weight-four source
feature rank 13 on the 15 training inputs.  Pycompile and `git diff --check`
pass.  Checkpoint/gate before running it.

The first source-fixture invocation omitted `SYMPY_GROUND_TYPES=python` and
failed inside SymPy's Flint `factor_list` conversion before any fixture logic
or output write.  This is the known backend defect, not a mathematical
rejection.  The corrected exact command is
`SYMPY_GROUND_TYPES=python python3 src/p224_weight_four_rational_fixtures.py --out artifacts/p224_weight_four_rational_source_fixtures.json`.
Checkpoint/gate and rerun without changing the frozen inputs.

The corrected source-fixture run completed and wrote
`artifacts/p224_weight_four_rational_source_fixtures.json`, SHA-256
`9a03ab792405cedf737e1dccdebd2c4fe1866f3c73b2ad75d28d601d57878dd5`.
It certifies 23 distinct subgroup triples, 15 training/four fresh heldout
names, exclusion of all four exposed heldouts, six exact topological source
relations, and weight-four feature rank 13.  Two exact replay/parameter-count
tests pass in 43.991 s.  The six-system exporter pycompiles and `git diff
--check` passes.

The admitted next exact command is
`SYMPY_GROUND_TYPES=python python3 src/p224_weight_four_rational_systems.py --run-dir runs/p224-weight-four-rational-20261207 --out artifacts/p224_weight_four_rational_tian_systems.json`.
Accept only six hash-bound eleven-polynomial systems in frozen order, with the
same backend/control hashes and equation term-count controls as the prior
batch.  This emits systems only; it does not acquire roots or signs.

The system exporter completed and wrote
`artifacts/p224_weight_four_rational_tian_systems.json`, SHA-256
`769cfe4aea28c2ed775da21dc30e9db60dc97a448cc4ade44d2dcf72f2bd0148`.
All six systems are in frozen order, use pivot zero, have the common term-count
profile `(15,15,15,114,165,505,503,769,769,908,55)`, and their 4.8 MB of Julia
scripts match the recorded hashes.  Systems remain unsolved and no signed
destination fixture is claimed.

After checkpoint/gate, run the first exact solver batch for `three_q`,
`four_p`, and `three_r` as three concurrent pipelines.  Each pipeline must run
`julia --project=julia RUN.jl` into its `.gb.log/.gb.stderr.log`, then only on
success run `julia --project=julia src/p224_basis_root_extract.jl BASIS` into
its `.roots.log/.roots.stderr.log`.  Preserve every exit status; do not import
partial output.

The first solver batch failed immediately with exit 127 because `julia` was
not on this cloud instance's PATH; all three stderr logs contain only
`julia: command not found`, and no basis/root computation ran.  Julia 1.11.7
was restored from the official x86-64 archive at the already recorded SHA-256
`aa5924114ecb89fd341e59aa898cd1882b3cb622ca4972582c1518eff5f68c05`.
The verified executable is
`/tmp/p224-julia-DFiDhR/julia-1.11.7/bin/julia`.  `Pkg.instantiate()` completed
from the committed manifest and reports Groebner 0.10.12 and Nemo 0.57.2.
Checkpoint/gate, then rerun the unchanged three pipelines with that absolute
binary path.

Solver batch 1 completed successfully.  Groebner times were 369.304361 s for
`three_Q`, 369.970565 s for `four_P`, and 373.430169 s for `three_R`; every
basis has length 17 and both control/end markers.  Root extraction reports 12
roots for each fixture: quadratic fields for `three_Q` and `four_P`, cubic for
`three_R`.  All stderr files contain only Groebner's expected generic-field
fallback warning.  The fail-closed weight-four root importer now pycompiles;
two metadata/protocol-mutation tests pass.

After checkpoint/gate, import this batch with
`SYMPY_GROUND_TYPES=python python3 src/p224_weight_four_rational_roots.py --run-dir runs/p224-weight-four-rational-20261207 --name three_Q --name four_P --name three_R --progress`,
capturing stdout/stderr separately.  Accept each artifact only after all 12
original-equation, descent, incidence, good-image, and Kummer replays pass and
the roots form exactly two six-permutation divisor orbits.

The first batch-1 import rebuilt all three contexts, decoded 12 quadratic
`three_Q` roots, then failed closed on the first good-image replay with
`KeyError: source_image`.  The new system-context dictionary had computed but
not retained that value.  No root artifact was written.  The context now
retains `source_image`; equations, metadata, scripts, transcripts, and frozen
fixtures are unchanged.  Pycompile, both metadata tests, the no-partial-output
check, and `git diff --check` pass.  Checkpoint/gate before rerunning the same
batch-1 import command.

While the corrected importer rebuilds its three contexts, the independent
second solver batch may use the verified absolute Julia binary for
`p_plus_three_r`, `q_plus_two_r`, and `two_p_plus_two_q_plus_r`.  Use the same
per-fixture Groebner-then-root pipeline and separate stdout/stderr logs; do not
import a fixture unless both stages exit zero and transcript markers parse.

Solver batch 2 completed successfully.  Groebner times were 342.774647 s for
`P_plus_three_R`, 504.882730 s for `Q_plus_two_R`, and 347.752631 s for
`two_P_plus_two_Q_plus_R`; all three bases have length 17 and intact
control/end markers.  Root extraction returned exactly 12 roots for each:
cubic fields for `P_plus_three_R` and `two_P_plus_two_Q_plus_R`, and the
coefficient field for `Q_plus_two_R`.  Basis / Groebner-log / root-log hashes
are respectively
`35e5e2e5326e3202fb4f3bf27d243c67f4e94c0b340a3561e09d76503deb7e58` /
`a5b7e17bdba7476658b5a32952f447a50beb646e0c583d25f769a09406103970` /
`0e5f4e7d50c9dcb06c92e011805181eee8712bb96537cd0d93591cbddf287c2e`,
`f46ec0a1236a659048edf9782e9147199ac0b4d3a5b190436339099cf57af3f6` /
`67691acf64d556e7b05322bf78f61a30ccf20db1bae8da165a6fb0a53bbe6b10` /
`496607000e819f3a1c3e3eec54fd20c06c63e63a589e78fac11c5e0d1828c9a8`,
and
`74413cf992bde4f29d370b5bb67ca7699fcf7429f8a34800d350aba59026894c` /
`5c8f3fabc45e10a66c96e407eabc94a08a10435c6b16bbd22203be0532026fc0` /
`39c241896c0af070bc91a0fe2e40dba26da58998d0b755864c947acaef82a327`.
All stderr files contain only the expected generic-field fallback warning.
Checkpoint/gate before importing these three fixtures; the corrected batch-1
import remains live and must not be duplicated.

The corrected batch-1 importer completed successfully.  All 36 roots passed
the original equations, incidence, coefficient-field descent, good-image,
and destination-Kummer checks, and each fixture produced exactly two
six-permutation divisor orbits.  Root-artifact SHA-256 values are
`three_Q` `7789b2b3af0f3b9c65e2d1d45ec386bd5fa6d15c730be488f6745c104afa60d1`,
`four_P` `250557aa8bd0ff14c3129b3ad2e2e4e899b3cf4feff7d20f05d05fa0b6293b78`,
and `three_R` `a8744068695e052c0f3732d65d009c93542c1628212d8afeb80560cef8ecf9dc`.
The independent batch-2 importer has already certified
`P_plus_three_R` at
`ba1063339c348ff4078dacc73a422c4f5e4155e738c114ca536a01c800090d52`
and `Q_plus_two_R` at
`4c30e37afb266443ed0d6e6d69671dc36dda568280a8d2df25a8ac24d6d5ea71`;
its final cubic `two_P_plus_two_Q_plus_R` replay is still live and must not be
duplicated.  No acquisition, orientation, or fit claim is made yet.

That batch-2 command session was terminated externally after
`two_P_plus_two_Q_plus_R` root 6/12.  It wrote no partial artifact.  A
final-fixture-only retry is live as PID 42118, with stdout/stderr in
`batch2-final.import.log` and `batch2-final.import.stderr.log`; do not launch a
duplicate while that PID exists.  The five completed artifacts remain valid
and were included in the 20261208T005001Z checkpoint.

The final-fixture-only retry completed successfully and exited zero.
`two_P_plus_two_Q_plus_R` passed all 12 exact replays and produced two
six-permutation orbits at artifact SHA-256
`c208b728508629a3f5b8e9668d906731d9d274dbbc43f8c44660b586b5561680`.
The complete six-artifact set has 72 roots and 12 divisor-sign candidates,
with field-degree histogram one coefficient-field, two quadratic, and three
cubic fixtures.  All four heldout roles remain frozen.  Checkpoint/gate before
running the aggregate acquisition builder; orientation and fitting have not
run yet.

The aggregate builder completed and wrote
`artifacts/p224_weight_four_rational_root_acquisition.json`, SHA-256
`d11ede4379cdf99c1943416c2497f9dd15bd403cc914efec915eccf17be4714b`.
It binds all six root artifacts and certifies 72 roots, 12 divisor candidates,
and the field-degree histogram `1:1, 2:2, 3:3`; every acquisition check is
true.  Its currentness and mutation-rejection tests pass (2 tests, 0.007 s).
The exact next command is
`SYMPY_GROUND_TYPES=python python3 src/p224_weight_four_rational_orient.py --jobs 6 --progress --out artifacts/p224_weight_four_rational_destination_orientation.json`,
with stdout/stderr captured separately.  The six preregistered relations are
independent and each forked worker performs one exact Khuri--Makdisi addition
and both result-candidate equalities.  Accept only six unique matches and all
four fresh heldout signs selected before fitting.  Checkpoint/gate first.

The first pycompile preflight was invoked from the repository root with
experiment-relative paths and failed with `No such file or directory`; no
program ran or output changed.  The corrected experiment-directory pycompile,
`git diff --check`, checkpoint, and gate all passed.

The six-worker exact orientation completed and exited zero.  All six relations
had exactly one compatible result sign, selecting all six new fixtures and all
four fresh heldouts before fitting.  The artifact is
`artifacts/p224_weight_four_rational_destination_orientation.json`, SHA-256
`86895ade010c6eb9f9d99486b19395ae321901ef10ff8d883e4d1ebb3d9b935b`.
It contains a complete 23-fixture selected-sign map, 12 new rank-14 candidate
spaces, six additions, twelve equalities, and all checks true.  Summed worker
operation wall times are 4770.323072 s addition and 2678.789546 s equality;
parallel measured wall time is 1389.544143 s, not a DLP benchmark.  Two
hash/currentness orientation tests pass in 0.002 s.

After checkpoint/gate, run the frozen fit exactly as
`SYMPY_GROUND_TYPES=python python3 src/p224_weight_four_rational_fit.py --out artifacts/p224_weight_four_rational_interpolation.json`.
Exit zero means the single 90x91 system has rank 90/nullity one, its shared
denominator is nonzero, and all 90 training plus 24 fresh-heldout coordinates
match.  Exit one is a durable rejection.  Previously exposed heldouts must not
appear in either fit or acceptance.  Even an acceptance is finite-fixture
evidence only, not a symbolic global map, exceptional-chart proof, transpose,
`pi^dagger*pi=[3]`, DLP reduction, or speedup.

The frozen fit exited 1 and wrote the durable rejection artifact
`artifacts/p224_weight_four_rational_interpolation.json`, SHA-256
`84560a0d0506f3647cf654dfc89d21201d2eb550c599792f9d57cb0d272faa18`.
The 15-sample joint matrix has rank 90/nullity one and normalizing free column
90.  The shared denominator is nonzero on all training and fresh-heldout
inputs; all 90 training coordinates replay exactly.  Every one of the 24
fresh-heldout coordinates mismatches (six coordinates on each of four
heldouts).  The model is rejected.  Do not enlarge/refit on these now-exposed
heldouts or promote this finite negative to a global-map, transpose,
composition, reduction, or speed claim.  Add exact replay tests, update the
assessment/status/docs to 23 signed fixtures, 276 roots, 46 candidate spaces,
18 orientation relations, and the third frozen-rung rejection, then commit,
push, and open the follow-up PR.

The exact rejection replay test regenerated the artifact and matched it in
43.017 s.  The focused weight-four-rational plus follow-on-status suite passes
10 tests in 85.519 s.  Assessment/status/docs now report 23 signed fixtures,
276 roots, 46 rank-14 candidates, 18 exact relations, and three frozen
low-degree rejections while retaining every global-map/exception/transpose/
composition/speed boundary.  `SYMBOLIC_GRAPH_PROTOCOL.md` freezes the new goal:
stop empirical degree escalation; derive a saturated generic Tian graph or a
rigorous formula-degree lower bound, cover the three exceptional components,
then attach the transpose and execute `pi^dagger*pi=[3]`.  Next run final
focused/status checks, commit all non-run evidence (exclude `runs/`), push the
branch, and open the cryptanalysis PR; then update the workspace root pin.

Commit `36f56a027` adds the fail-closed 13-artifact acquisition aggregator and
is pushed to the PR branch.  After all importers exit successfully, validate
all newly written root artifacts, run
`SYMPY_GROUND_TYPES=python python3 src/p224_interpolation_acquisition.py --out artifacts/p224_interpolation_root_acquisition.json`,
add a hash-binding regression test, and checkpoint the result.  Then run the
already committed destination-orientation program detached with `--progress`;
only after exact orientation succeeds may the frozen weight-three fit run.
No global map, exceptional-chart coverage, transpose, executable
`pi^dagger*pi=[3]`, DLP reduction, or speedup is established.

The first batch importer verified all 12 `P_plus_R` roots and wrote two
six-permutation divisor orbits to
`artifacts/p224_interpolation_root_p_plus_r.json`, SHA-256
`0433d6050046f12b5f5001fa1aacf41ea46034f78218e03f83f820fbfc7f9af9`.
It then failed closed before the first `Q_plus_R` root because the outer
cubic context rejected a value from P-224's already-cubic base field. No
cubic artifact was written. Nested-cubic scalar coercion is now implemented
and covered by a regression test; nine focused parser/kernel tests pass.
Rerun the importer only for `Q_plus_R`, `two_R`, and `P_plus_Q_plus_R`.
The cubic-only retry was interrupted after verifying `Q_plus_R` roots 1--6;
no fixture artifact was written. The concurrent training and held-out
importers were interrupted before finishing context reconstruction, and also
wrote no artifacts. Restart all three with detached checked processes so a
tool-session interruption cannot kill them. Their logs are
`batch1cubic.import.*`, `batch2.import.*`, and
`batch3_heldout.import.*`; held-out values remain verification-only and must
not enter the interpolation fit.
The detached restarts are live with PPID 1 and independent sessions:
batch1 cubic PID 12391, batch2 training PID 12388, and batch3 held-out PID
12384. Poll these PIDs and logs; do not launch duplicates while they are live.
The first `Q_plus_R`,
`two_R`, and `P_plus_Q_plus_R` root-extraction
attempts failed closed after reporting factor degrees `3,3,3,3`: the retained
extractor supported only coefficient-field and quadratic splitting. It wrote
no root records, and no importer consumed those transcripts. The extractor
and importer now support a common cubic extension explicitly, including
18-coefficient root values, a four-coefficient monic modulus, exact cubic
arithmetic, and descent rejection when a divisor coefficient is not in the
base `F_(p^6)`. Seven focused parser/kernel tests and Julia syntax parsing
passed at that stage; all three cubic-capable reruns are now complete.
The cubic-capable `Q_plus_R` rerun has now succeeded: quotient dimension 12,
root-field degree 3, 12 roots, transcript SHA-256
`0be28f622e33bce136327b4177cce89b93dcce5c947f9b22be57f617aab2a458`.
`two_R` and `P_plus_Q_plus_R` also now succeed over the cubic extension, with
12 roots each and transcript SHA-256 values
`ae19317622b8d6dea32936cd1ca2fc516d0068200b0d61ce81bd05922df4e584`
and `ee757dfa629df9b7d5ffd8367155a28cfeefdfce6761d138279fae03883327c4`.
All five completed bases now have complete root transcripts; `R` and
`P_plus_R` are imported, while the three cubic fixtures remain to import.
Four additional immutable single-thread solves completed with 17-polynomial
bases and intact controls: `two_Q` 575.336467 s, `P_plus_two_Q` 559.089090 s,
`two_P_plus_Q` 588.880081 s, and `three_P` 436.777562 s. Their concurrent
wall times are not performance evidence.
Their four root extractions completed with 12 roots each: `two_Q` cubic
transcript SHA-256 `418311d11c2e5528dc85a22b1c063a653ccea9a71c32165aaf8e2ba1b69fa560`,
`P_plus_two_Q` quadratic `3833a7f1c852062a61086be07954fd4d278fd21d88948516ddf3aae49207422f`,
`two_P_plus_Q` quadratic `3b7986ecaf985a48760b3aa06c5823741521bf55ca2139310e9a1aed8440944c`,
and `three_P` cubic `3aeb1a958d9a8a0d18888652c39c8f9d40c134239f51b91996fc665814d7d43c`.
The first held-out solve processes were interrupted before they produced any
basis or completion marker. Their exact immutable scripts were restarted and
all completed with 17-polynomial bases and intact controls: `two_P_plus_R`
449.721291 s, `P_plus_two_R` 604.299491 s, `two_Q_plus_R` 599.925041 s, and
`P_plus_Q_plus_two_R` 564.432253 s. Held-out results remain excluded from
every future fit; these concurrent wall times are not performance evidence.
All thirteen new systems now have complete Groebner bases and root
transcripts. The final held-out transcript fields/hashes are `two_P_plus_R`
quadratic `4e2752f808c6548822309542297c0b87c47217f1e9703278f62660a4c7e2f324`,
`P_plus_two_R` cubic `e109f87baf8951e79db0ec3b978372106cd6c2505a940739f72e691bb357427f`,
`two_Q_plus_R` quadratic `44c287f0d1b71208086e1805fe34c0a0624b7cda498cfd32aa6d78faa6c47c07`,
and `P_plus_Q_plus_two_R` cubic
`ac9c52e05ecea9308c58f495889a290e8ab8fce0b1f52da56194eccddf6a9886`.
Each has quotient dimension/root count 12. Import and orientation are still
required; held-out fixtures remain excluded from fitting.
Five interpolation Groebner solves are complete with 17 basis
polynomials and complete control/end markers each: `R` 382.286205 s,
`P_plus_R` 514.092214 s, `Q_plus_R` 588.634910 s, `two_R` 655.893261 s,
and `P_plus_Q_plus_R` 672.483405 s. The latter four concurrent wall times are
not performance evidence. `R` and `P_plus_R` root extraction both completed
with quotient dimension/root count 12. `R` split over `F_(p^6)` itself;
`P_plus_R` used the quadratic extension. The fail-closed `R` importer replay
passed every equation, incidence, descent, good-image, and Kummer-image check
and retained two six-permutation divisor orbits in
`artifacts/p224_interpolation_root_r.json`, SHA-256
`a5a81d7b452ff347437c554d5cf58794999acda259f0d3596ce3c5a6dd21d1ee`.

## Stop and success conditions
Stop after the evidence PR is up and checked. Success: reached (H1 holds and is robust at the registered headline sizes nb 48 and 52 for the order-14 fold, E0 holds). The persistent research loop continues (next steps 3).

## Open questions
research-kb is unreachable from this session (no novelty claim). S3 credentials are invalid here (artifacts and store checks fail; the raw archive is committed, and the `size` check needs the `large-file-ok` label from the owner for any archive over 64 KiB). The matched rho models are unchanged by the comb, so the improvement is specific to index calculus.
