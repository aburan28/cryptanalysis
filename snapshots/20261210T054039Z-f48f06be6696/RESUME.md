# Resume: cryptanalysis @ claude/ic-walk-la-perf-20261209

## Goal
Pure-speed (wall-time) tuning of the prime-field index-calculus pipeline, no
math/algorithm change; every integer cost count byte-identical and `verified`
true. Branch `claude/ic-walk-la-perf-20261209`, PR #2568. Iteration 2 of the
loop (iteration 1 = the mitm setup build, PRs #2560/#2563 merged).

## Lead / hypothesis
Retarget from the mitm setup build to where wall actually goes in heavier runs.
Phase breakdown (secp256k1 analogue) located the dominant costs per oracle.

## Invariant
Every integer count in the `ca-icx run` JSON stays byte-identical; only wall
fields move. (Mirrors the scaling.py integer fingerprint parity check.)

## Spec
Reproducible: `ca-icx run secp256k1 --bits {18|20} --factor-base prime-abscissa:size={128|256} --oracle {mitm|subtract} --repeats 4 --rho-runs 0 --seed 20260922 --json`. Phase metrics read from `result.reports[*]`: factor_base/setup/walk/linalg wall_ns + total wall_seconds. Harness: `benchmarks/20261209-prime-ic-phase-map/phase_capture.py <bin> <invocations>`. Baseline binary `suite/target/release/ca-icx` (engine == main; unchanged).

## State
ITERATION 2 = NULL (no engine change). Phase map built and recorded:
- `mitm` size256 bits20: setup-bound (2.25ms / 2.57ms = 88%). Setup is the
  build_prime_batched pair table -- iteration 1 showed it near-optimal.
- `subtract` size256 bits20: walk-bound (19.9ms / 20.1ms = 99%). But that walk
  is `SubtractOracle::decompose`, the deliberate honest O(|F|) baseline whose
  COUNTED group-ops are its cost model; batching its inversions would change
  the counted adds/lookups -> breaks the fingerprint. Not pure-speed-able.
- The mitm probe walk (`prime_probe_candidates`) -- the one optimized
  non-baseline path -- is already batched (one batched inversion per target)
  and is minor (~0.14ms) at these scales.
Conclusion: no safe pure-speed headroom at these scales; the dominant cost is
the algorithmic baseline, so further gains belong to the algorithmic/cost-model
track (the project success criterion), not micro-opt.
Landed: `benchmarks/20261209-prime-ic-phase-map/` (phases.py, phase_capture.py,
FINDINGS.md, report.pdf) + measured record
`benchmarks/records/20261210T0539Z-prime-ic-phase-map.json` (0 check failures).
Blocker: no AWS creds -> raw-data S3 upload + S3 checkpoint transport deferred
(git transport used; raw committed in Git).

## Runs in flight
None. Short local `ca-icx run` measurements only.

## Stop and success conditions
STOP (success): a landed wall-time win with byte-identical integer-count
fingerprint, verified true, and median+min wall improvement beyond the ~3%
noise floor, recorded as bench.record/v1.
STOP (null, current): the pipeline is already well-tuned; dominant costs are
cost-model baselines or already batched. Reported faithfully; engine unchanged.
Shelved lever (needs owner/user call): Montgomery-form map keys (~6-8% of the
mitm setup, sub-noise, touches shared probe get() sites + same_entries +
calibration across the binary Wide path -> needs an exhaustive lookup-site
audit). Never change an integer count to make wall look better.

## Next steps
1. Decide on the Montgomery-key experiment (audit every get() site first), or
2. Pivot to the algorithmic/cost-model track (beat the baseline), which is
   where the remaining prime-IC gains actually live.
