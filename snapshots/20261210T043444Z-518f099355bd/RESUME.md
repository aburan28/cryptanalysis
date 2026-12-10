# Resume: cryptanalysis @ claude/ic-prime-mitm-setup-perf-20261209

## Goal
Pure-speed (wall-time) tuning of the prime-field MITM index-calculus pipeline
(`ca-icx run <curve> --oracle mitm`, prime-abscissa factor base). No
mathematical/algorithmic change. Branch
`claude/ic-prime-mitm-setup-perf-20261209`. Draft PR #2560.
Owner success criterion: every verified, measured improvement over the
index-calculus baseline is a success; relabelling/accounting are not
improvements; report gap to matched rho as distance remaining, not pass/fail;
null/negative results reported faithfully.

## Lead / hypothesis
The dominant wall cost of a prime MITM run is the pair-table build
`decomposition/setup/wall_ns` (~2.5 ms at size=256, ~96% of `wall_seconds`;
the counted GAE cost `decomposition/setup/gae` = 65792 = n(n+1)/2 folded, is a
DETERMINISTIC cost MODEL, not wall time). The build is
`PairTable::build_prime_batched` -> `flush_pairs` in
`suite/src/cryptanalysis/ic_boundary/prime_batch.rs`, which computes x(P±Q) for
all abscissa pairs via Montgomery batch inversion. HYPOTHESIS: the batched
build has wall-time slack (batch-inversion scratch allocation, per-pair field
op scheduling, map insertion) that can be reduced WITHOUT changing any integer
count.

## Invariant (correctness gate)
Every integer cost count must stay byte-identical across the A/B:
`total_gae`, `decomposition.setup.gae` + `group_ops.adds`, `relations`,
`rows`, `rank`, factor-base counts, and `all_verified == true`. Only wall
fields (`*_wall_ns`, `*_seconds`, `setup_ns`) may change. This mirrors the
`scaling.py` integer-count fingerprint parity check. Any change that moves an
integer count is OUT OF SCOPE (it would be a math/accounting change).

## Spec
Reproducible instance (CLI evolved: old `bench` subcommand -> `run`):
`ca-icx run secp256k1 --bits 20 --factor-base prime-abscissa:size=256
--oracle mitm --repeats N --rho-runs 0 --json`. `--bits 20` = 20-bit prime
analogue (max analogue size). Baseline binary built at
`suite/target/release/ca-icx`. Metric: median/min of `setup_ns` and
`wall_seconds` over many repeats (wall is noisy at ms scale; take many
replicates, report median + min, pin CPU if possible). A/B = baseline binary
vs tuned binary on identical `--seed`.

## State
Done: identified target + cost model, confirmed CLI, built baseline binary
(clean), captured a baseline JSON (`/tmp/.../base.json`): setup gae 65792
deterministic, setup_ns ~2.5ms, total_gae ~68644. Scaffolding: branch + ACTIVE
line + draft PR #2560 + this checkpoint.
Blocker: no AWS creds -> S3 upload + S3 checkpoint transport unavailable; using
git checkpoint transport; bench-record raw data committed locally, flagged for
later S3 upload.
Not yet: profile the setup hot path (perf/callgrind on a long `--repeats` run),
implement one wall-time optimization in `prime_batch.rs`, prove fingerprint
identical + faster, unit test + clippy, bench.record/v1, progress report, mark
PR ready.

## Next steps
1. Build a stable A/B measurement harness: many repeats, capture full JSON,
   extract the integer-count fingerprint + wall stats; script in scratch.
2. Profile `build_prime_batched`/`flush_pairs` (perf record or callgrind) on a
   high-`--repeats` run to locate the wall hot spot.
3. Implement one targeted wall-time optimization that leaves every integer
   count identical; rebuild.
4. Verify: fingerprint byte-identical + all_verified true + wall faster
   (median & min over >=50 replicates).
5. benchrec init/run/metric/close (status measured); regenerate progress
   report; commit.
6. Iterate for further wins; keep this checkpoint current; then mark PR ready
   and track to merge.

## Runs in flight
None. Measurement runs are short local `ca-icx run` invocations (sub-second to
a few seconds per batch of repeats) driven from scratch; no long-lived jobs.
The current step is profiling + implementing a wall-time optimization in
`ic_boundary/prime_batch.rs`.

## Stop and success conditions
STOP (success) when: at least one wall-time optimization is landed for which
(a) every integer cost count in the `ca-icx run` JSON is byte-identical to
baseline on the same `--seed` (GAE fingerprint parity), (b) `all_verified` is
true, and (c) median AND min `setup_ns`/`wall_seconds` over >=50 replicates are
lower than baseline by a margin exceeding run-to-run noise; recorded as a
`bench.record/v1` with a regenerated progress report, PR #2560 marked ready and
tracked to merge.
STOP (null) when: profiling shows no wall-time slack, or no change preserves
the integer-count fingerprint while improving wall time; report the null
faithfully and leave the engine unchanged.
Never change an integer count to make wall time look better (that is the
forbidden relabelling/accounting change, and breaks the fingerprint parity).
