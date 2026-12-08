# Resume: cryptanalysis @ claude/hec-decomposition-code-g3

## Goal
Measure whether genus-3 hyperelliptic **true point decomposition** (Nagao/Gaudry/Semaev, the Vitse-Joux
deck's method) improves on the current index-calculus baseline (the Enge-Gaudry walk), and report the
gap to matched Pollard rho at each size. Owner's criterion: every verified, measured improvement over the
current IC baseline is a success; beating rho is the long-term goal, reached iteratively; relabelling or
accounting changes are not improvements. Predecessors were two measured negatives (LA study #2259/#2260,
walk weight-cap #2262/#2264).

## Lead / hypothesis
Plain degree-1 decomposition (Arm 1) is Gaudry's O~(q^2) regime and is expected to lose to the walk below
about nb 41-42 and never to beat rho at g=3. The reduced-factor-base + large-prime arm (Arm 2, GTTD,
O~(q^{4/3}) vs rho q^{3/2}) is the candidate for beating the walk and, only at larger q, rho. A win over the
walk at any nb in the pre-registered grid is a measured improvement; Arm 2 beating the model rho at nb=44
is D3. Literature table: suite/docs/highgenus/POINT_DECOMPOSITION_PLAN.md (unverified; two eprint PDFs 403).

## Spec
suite/docs/highgenus/evidence/hec-decomposition-20261204/PREREG-addendum.md (decision rules D1-D5 and
Amendment 1, frozen before any measured cell), theory-and-predictions.md, runner decomp_ab.sh in the same
directory. Seeds: study hec-decomp-20261207, master 0x7a3e91c4d2058b6f; measured seeds 1418524227,
3428638714, 1486694171; pilot seed 2774241562 (pilot chooses the Arm 2 config per nb; measured seeds never
do). Instances: `--source jacobi --genus 3 --model hyperelliptic --n-bits nb,56 --no-fold`, nb in
34 36 38 40 42 44. Code: PR #2335 (draft), head 4fb98461 on claude/hec-decomposition-code-g3.

## State

Measured grid finished on 2026-12-07.
- Code PR #2335 (head 4fb98461 + evidence commit): merged with origin/main, reviewed, ca-ic builds, ic_hec 36/36,
  highgenus 159 pass + the 1 plane_trigonal failure that fails identically on origin/main. Independent re-review of
  4fb98461 requested from session_01QejjB2MhtL5Zh2iMpxmVvR; reply still pending.
- Measured grid DONE (240 runs, all verified, 0 failures, 60/60 replays deterministic). Verdict (README in
  suite/docs/highgenus/evidence/hec-decomposition-20261204/): D2 holds at nb 42, 44 (Arm 2 total 0.18x/0.15x, wall
  0.53x/0.55x of the walk, 3 of 3 seeds); no improvement at nb 34-40; Arm 1 never beats the walk; D3 fails (Arm 2 =
  2.28x rho model at nb 44); D4 fails (slope 1.66 vs bound 1.40). Bench record 20261207T0133Z-hec-decomposition-ab is
  CLOSED (measured). Raw runs in ab-runs.tar.gz in Git; S3 upload needs credentials this session lacks.
- Post hoc lead (NOT a verdict, chosen on the measured seeds): wall-optimal alpha is 0.75-0.8; at nb 44 a0.8 L2 has
  wall 30.8 s vs 26.8 s predicted rho-model wall. Reference rho (`pollard_rho_classes`) runs 1.8-6.0x the model's group
  ops and is untuned; cause undiagnosed.

## Next steps
1. Land this PR: update the PR body with the verdict and run report, mark ready, enable auto-merge only after the
   independent re-review and green checks. Before merge restore `.resume/RESUME.md` to main's version if it conflicts
   (this lane's note replaced the PuTTY lane's).
2. New task, own ACTIVE.md line + draft PR first: pre-register a fresh-seed A/B at nb 42, 44, 46, 48 with a
   wall-based Arm 2 pilot (alpha 0.75-0.85, L=2); decision rules before any seed; seeds from the same study master
   with a new study id. Parallel collection (threads) is a second lever but changes the single-thread gate.
3. Remaining deck items need their own pre-registration: plane-quartic Diem line relations, GHS covers,
   cover-and-decomposition over F_(q^6). Diagnose or tune the reference rho so its measured column is meaningful.

## Runs in flight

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
Per-cell timeout 1800 s (over it = "not measured"). Success = a verified, measured improvement over the walk
(D1/D2) reported with total/rho; D3 only if median total < model rho at nb=44 with every seed verified.
Otherwise a measured negative with the obstruction named. Words "just beyond reach" are banned in the verdict.

## Open questions
- GTTD exact crossover table not independently verified.
- Remaining deck items: plane-quartic Diem lines (own pre-registration), GHS covers, cover-and-decomposition
  over F_{q^6}, O~(q) write-up.
- The 1 pre-existing plane_trigonal test failure on origin/main is not part of this work.

## Parallel handoff: P-224 additive ladder PR #2345

Branch `codex/nist-p224-additive-ladder-20261130` contains the complete
producer-unverified P-224 `P,Q,P+Q,2P` signed-lift ladder. Four exact Tian
systems yielded 48 roots in eight six-permutation divisor orbits; exact
Khuri--Makdisi doubling and addition selected unique compatible signs. The
6,931-byte certificate is
`experiments/nist-333-transfer-20261120/artifacts/p224_additive_ladder.json`
at SHA-256 `741f9d6f852ff767716841e7800dc72a89eabe5524887882596d8c3abb5cd172`.
The additive file passed 7 tests in 636.181 s and the full NIST suite passed 81
tests in 1239.511 s with one expected optional-backend skip. PR #2345 is
merged. The next mathematical gate is global interpolation with a second
divisor chart and exceptional/projective fibers, followed by the transpose and
executable `pi^dagger*pi=[3]`; no speedup is established. [pcc:unverified]

## Parallel handoff: P-224 invariant interpolation gate

PR #2345, its timeout-only follow-up #2347, and workspace pin #453 are merged.
Branch `codex/nist-p224-global-interpolation-20261207` now quotients the sixfold
ordered-root ambiguity: all eight selected/inverse ladder divisors round-trip
through `(s1,s2,s3,v0,v1,v2)`, satisfy the symmetric eleven-equation system,
and retain their Kummer images. The focused exact replay passed in 1039.275 s.
The workflow-equivalent local replay (all preflights plus the complete suite)
passed 90 tests in 2227.884 s on 2026-12-07, including exact regeneration and
equality of the committed symmetric-ladder artifact.
The current chart boundary is `disc(U)*v2*good_pivot=0`. An exact rank audit
over the actual working field gives rank four from the four selected fixtures;
the weighted-degree-three rational rung has seven features and needs 13 generic
training samples up to scale. Freeze 13 training plus four held-out fixtures:
nine new training and four held-out signed solves are next. Global
interpolation, every exceptional component, the transpose, and executable
`pi^dagger*pi=[3]` remain open; no speedup is established. [pcc:unverified]

## Parallel handoff: P-224 13+4 interpolation fixtures

Draft PR #2354 on branch `codex/nist-p224-training-fixtures-20261207` freezes
`experiments/nist-333-transfer-20261120/INTERPOLATION_FIXTURE_PROTOCOL.md`.
It retains the four merged signed fixtures, adds the independent source
direction `R=(11,13,17)`, nine deterministic training fixtures, and four
held-out fixtures. The source-fixture builder now passes four focused tests in
33.615 s: all 17 triples are distinct subgroup inputs, `P,Q,R` are independent,
the 13 training inputs attain exact weight-three feature rank seven, and the
12-relation topological addition graph covers every new fixture. The retained
source artifact has SHA-256 `8d87ac16a0f1af293acc193ab5e58c372ab3ee96fdb59897957497b185aa7326`.
All 13 exact Tian systems have now been emitted under
`experiments/nist-333-transfer-20261120/runs/p224-interpolation-20261207/`;
the 11 MB script batch is bound by
`artifacts/p224_interpolation_tian_systems.json` at SHA-256
`e90ebfe65e4d00e5ddddb60f1c03cc15c6d1ef885f33981a73702bb5fdab184c`.
Every system uses pivot zero and the same eleven-term-count profile. Five of
thirteen systems are solved; `R` is imported and `P_plus_R` has a complete
root transcript. The pinned Julia 1.11.7 / Nemo 0.57.2 / Groebner 0.10.12 backend
is now restored and captured by the exact project and manifest under
`experiments/nist-333-transfer-20261120/julia/`; the project SHA-256 is
`5f7381836936ec7a3cfb3e293b589f257eeafe32a6bdf628f68ca1f2e197f6a5`, the
manifest SHA-256 is
`241b3f08d754c0865c7686f7c3abaf88a66a4673d1d95ef413792c5d1e7cfda6`,
and the verified official Julia archive SHA-256 is
`aa5924114ecb89fd341e59aa898cd1882b3cb622ca4972582c1518eff5f68c05`.
Next, re-root-extract `Q_plus_R`, `two_R`, and `P_plus_Q_plus_R` with the
cubic-capable extractor; then import all
four unimported completed fixtures together with
`src/p224_interpolation_roots.py --progress`. Seven focused parser/kernel tests
pass. The importer replays every original equation, descent, good-function
image, and destination Kummer image before retaining either divisor orbit.
Success at weight three requires six rank-13 rational
constraint matrices and exact reproduction of all four held-out divisors;
exceptional charts, the transpose, and `pi^dagger*pi=[3]` remain open.
[pcc:unverified]
