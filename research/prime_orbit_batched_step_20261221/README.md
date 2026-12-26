# Prime-orbit affine collector: batched probe-step inversion

Engineering change in `suite/src/cryptanalysis/prime_orbit_index_calculus.rs`
and `suite/src/cryptanalysis/bsgs_fast.rs`. No mathematical claim and no
change to any operation count, sample stream or recovered scalar.

## Profiling basis

`perf record` on `ca-ic prime --type generic --bits 42 --targets 4` (build of
`origin/main` at `4eb1a54cb`):

```
36.41%  prime_orbit_index_calculus::collect_large_prime_probe
15.16%  <bsgs_fast::FastField>::batch_inv
10.21%  <bsgs_fast::FastCurve>::add
10.08%  prime_orbit_index_calculus::rho_baseline
 6.38%  prime_orbit_index_calculus::descend_with
 5.27%  prime_orbit_index_calculus::solve_logs
```

Each affine large-prime probe paid two field inversions: `AddingWalk::advance`
goes through `FastCurve::add`, which inverts its own step denominator, and
`collect_large_prime_probe` runs a `batch_inv` over the `m` factor-base
representatives. The same pattern appears in `descend_with` (probe step plus
first peel block).

## Change

`FastCurve::step_mode` / `step_finish` / `StepMode` are made `pub(crate)`.
The collector classifies the pending walk step before the probe, appends its
denominator as one extra element to the first block's `batch_inv`, and finishes
the step with the returned inverse (`PendingStep`). `descend_with` does the
same for its first (adaptive) block. One inversion per probe instead of two;
every field value, walk step, relation, anchor and operation count is
unchanged.

## Controls

- `cargo test --release --lib prime_orbit_index_calculus`: 28 passed, 0 failed.
- `ca-ic prime --type generic --bits 42 --targets 4 --no-rho --json` from the
  baseline (`4eb1a54cb`) and candidate binaries is identical on every field
  except `seconds`/`resources`/`software` (`base-bits42-t4.json`,
  `cand-bits42-t4.json`; equal `probes = 750550`, `probe_ops = 752691`,
  `relations = 13`, same recovered log `53`).
- `perf stat -e instructions,cycles` and wall time, 4 alternating pairs pinned
  to CPU 8 (`taskset -c 8`), both binaries warmed once before:

| pair | base instructions | cand instructions | base wall s | cand wall s |
|---|---:|---:|---:|---:|
| 0 | 5,100,217,325 | 4,504,760,426 | 1.535 | 1.255 |
| 1 | 5,100,216,512 | 4,504,764,821 | 1.260 | 1.172 |
| 2 | 5,100,216,432 | 4,504,764,621 | 1.321 | 1.219 |
| 3 | 5,100,215,309 | 4,504,755,913 | 1.201 | 1.243 |

Instruction ratio base/cand is 1.132 in every pair (5.10e9 -> 4.50e9,
**-11.7%**). Cycle and wall ratios are noisy on this shared host (mean wall
ratio 1.087; one pair 0.966); the instruction count is the deterministic
quantity here.

Host: `wrx90`, 64-thread AMD Threadripper PRO; exploratory timing under
shared load.
