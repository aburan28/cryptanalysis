# Coordinate-only Xedni E2E control protocol

Protocol `EXP-XEDNI-E2E-COORDINATE-20261220-V1`, frozen before all-target outcomes. Tracking draft
cryptanalysis#3108. This validates machinery and exposes failures; it is not a natural-yield, novelty or
performance experiment.

## Input and custody

Public curve `E: y^2 = x^3 + 3x + 5` over `F_67`, prime subgroup order 53, generator `(1,3)`.
The evaluator visits `d = 1, ..., 52`, constructs `[d]G` itself and passes only target coordinates to
`solve_xedni_ecdlp`. The planted scalar is evaluator metadata and is never a solver configuration field.
`e2e_p67.json` is the fixed solver template: direct mode, seven rank points, pool 20, six auxiliary
primes, at most 80 trials per target, seed 20261118 and non-collinear relations required.

The all-target limit is 52 solver calls and 4,160 lift trials. No paid job is used. The existing d=29
unit example is a positive control only and is not cherry-picked out of this exhaustive sequence.

## Output and checks

For every target retain coordinates, the evaluator-only scalar, the complete solve report or error,
and a second evaluator-side `[x]G=Q` replay. Aggregate trials, lifts, relations, aliases, charged work
and matched-rho reference counts without discarding failed calls. The template's placeholder target is
overwritten before every call.

- Interface success: 52 distinct coordinate inputs attempted, no planted scalar supplied to the solver,
  every outcome serialized and every claimed recovery independently replayed by the evaluator.
- Complete coordinate control: `targets_evaluated=52`, `verified_recoveries=52`, `all_verified=true`,
  and each recovered scalar agrees with the evaluator's scalar modulo 53.
- Partial control: fewer than 52 evaluator-replayed recoveries. Preserve every failure and use it to locate the
  next machinery defect; do not relax the completeness rule after outcomes.
- Repeatability: two identical evaluator invocations produce byte-identical JSON reports. No wall time
  is measured or compared.

This control is limited to machinery correctness. General solve, non-generic algorithm and natural
lift-frequency claims require a separate coordinate-only evaluator, matched same-target rho protocol,
fresh held-out inputs and growing sizes.

## Evidence

Run through the native `ca-icx xedni-coordinate-control` CLI into `raw/e2e-p67/` with source/binary
hashes, input/protocol hashes, both JSON reports and test logs. Large outputs use
`ARTIFACTS_REMOTE=file:///mnt/nas-data/artifacts/store`; resume custody uses the repository checkpoint
mechanism before launch. Retain the outcome in the study report with an explanatory diagram/PDF.
