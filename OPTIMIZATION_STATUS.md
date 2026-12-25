# ECC2K-130 IC Optimization Progress

## Completed: Parallel Decomposition (PR #2575)

**Optimization:** Parallelized the Semaev pairs-and-solve decomposition outer loop using rayon.

**Measured speedups (20 non-decomposing targets):**
- l=7, n=21: 3.30x (0.034s → 0.010s)
- l=8, n=24: 4.29x (0.155s → 0.036s)  
- l=9, n=27: 13.37x (0.638s → 0.048s)

**Impact:** Directly reduces relation collection time for ECC2K-130 IC runs where decomposition is the bottleneck.

**Files changed:**
- `suite/src/cryptanalysis/semaev_decomp.rs` - Added `decompose_parallel` to both `Gf2` and `SubspaceOracle`
- `benchmarks/20261209-parallel-decomp/output.txt` - Benchmark results
- `benchmarks/records/20261209T-parallel-decomp-ecc2k130.json` - Bench record
- `docs/ACTIVE.md` - Updated with first increment

**Tests:** 113 semaev tests pass including `parallel_matches_sequential`.

## Increment 2 (2026-12-19): per-worker buffer reuse in the decomposition (PR #3088)

**Optimization:** `decompose_parallel` allocated three Vecs per x1 task
(`qs`/`leads`/`scratch`, up to 2^l elements each, ~28 KB at l=9) — allocation churn
and memory bandwidth across the 2^l tasks. Replaced with a thread-local reusable
buffer (`DecompScratch`), cleared and reserved to the maximum once per worker. The
per-task work moved into a `decompose_x1_task` helper. Same quartics, same batch
inversion, same roots — wall time only.

**Measured (perf stat instruction counts — the deterministic measure, contention-
independent; 3 runs per arm, non-overlapping groups):**
- baseline: ~48.31B instructions (48,294M – 48,316M)
- candidate: ~47.60B instructions (47,595M – 47,605M)
- **reduction: ~709M instructions = 1.47%** (~3,900 instructions saved per x1 task,
  the three Vec allocations).

**Wall time:** 8 alternating A/B pairs under the current machine load (load 72–96):
medians l=7 ~1.14x, l=8 ~0.94x, l=9 ~1.02x — all inside the A/A spread (the l=9
series spans 2x). The 1.47% instruction reduction is expected to show as ~1.47% wall
on an isolated host; here it is masked by scheduling stalls. Instruction counts are
the reliable measure (AGENTS.md §10: "where wall time is noisy, add a deterministic
measure beside it").

**Correctness:** `parallel_matches_sequential` and the 25 `semaev_decomp` tests pass;
clippy clean on the changed file.

**Files changed:**
- `suite/src/cryptanalysis/semaev_decomp.rs` — `decompose_parallel` refactored into
  the `decompose_x1_task` helper + a thread-local `DecompScratch` buffer.

**Profiling findings (perf, cycles) — corrects the increment-1 note.** The benchmark
note "limited by memory bandwidth and serial batch inversion" is misleading:
`batch_inv_clmul` is only **3.2%** of cycles. The real cost is the per-quartic field
multiplications — the root-finding Frobenius chain (~64 clmuls/quartic) + `quartic_with`
(~24) + the modular reduction. Verified mathematically (exhaustive over all t):
**no irreducible trinomial exists for n=24 or n=27**, so the l=8/l=9 fields are forced
onto the slow byte-table reduction (`reduce_table`); l=7 (n=21) has a trinomial
(z^21+z^2+1) and uses the fast shift-fold reduce. That is the larger-l per-multiply
cost the note did not name.

**Class:** engineering (instructions fell, algorithm unchanged). Ratchet: the
decomposition kernel is 1.47% fewer instructions per run.

## Increment 3 (2026-12-19): log/antilog-table inversion in the in-memory IC pipeline (PR pending)

**Question:** the in-memory `koblitz_index_calculus` pipeline (binary-subspace
factor base + mitm oracle + walk collector), profiled on the `ecc2-131` scaled
analogue at degree 23 (`ca-icx run ecc2-131 --degree 23`). The profile put
**62% of cycles in `Gf2::inv`** (the GF(2^n) inversion inside the Itoh–Tsujii
chain), called from `PairTable::build_filtered`'s ~|F|²/2 affine pair-adds and
the decomposition.

**Optimization:** lazy discrete-log tables in `semaev_decomp::Gf2`. For a
generator `g`, `alog[i] = g^i` and `log[alog[i]] = i`, so
`a^{-1} = alog[(2^n-1 - log[a]) mod (2^n-1)]` — one lookup pair instead of the
chain. Built once per field (cached with the reduction tables) for
`n ≤ LOG_TABLE_MAX_N = 25`; above that (where the `2^n`-entry build and memory
would not pay off) `inv` falls back to the chain unchanged. Same field, same
inverses — `inv` is the same function, only faster.

**Measured (perf stat instruction counts — the deterministic measure; 3
alternating pairs, non-overlapping groups):**

| arm | instructions (n=23 analogue) |
|---|---|
| baseline (increment 2) | ~7.677B (7,675M – 7,680M) |
| candidate (tables) | ~3.211B (3,205M – 3,218M) |
| **reduction** | **~58%** |

Post-fix profile: `Gf2::inv` self fell 62% → 5%; the cost moved to
`FastCurve::add` field arithmetic (39% self) and `PairTable::build_filtered`
(25% self) — the next targets. The one-time table build shows as ~10% of this
short run and amortises on longer runs. Wall 0:02 → 0:01 under the current
machine load (coarse; instruction counts are the reliable measure).

**Correctness:** the IC run recovers the same log — `S = 4.117e3`,
`verified=true` (scalar replay) — and 111 semaev tests pass including the
quartic-route inversion check on tiny fields. `n ≤ 1` and `n > 25` fall back
to the chain (the degenerate `n = 1` group is left to it).

**Files changed:**
- `suite/src/cryptanalysis/semaev_decomp.rs` — `Gf2Tables.log/alog` +
  `build_log_alog` + the `inv` table path + `LOG_TABLE_MAX_N`.

**Class:** engineering (instructions fell ~58%, algorithm and answers
unchanged). Ratchet: the in-memory IC pipeline is ~58% fewer instructions per
run at the profiled size.

## Increment 4 (2026-12-19): abscissa-only pair-table build (PR #3097, stacked on increment 3 / PR #3095)

**Question:** the increment-3 profile put `PairTable::build_filtered` + its
`FastCurve::add` callees at ~66% of the run. `build_filtered` keys every pair
sum by `g.key(&s) >> 1` — and `FastPoint::pack()` is `((x+1)<<1)|sign`, so
`>> 1` is the **abscissa plus one**; the ordinate `y3` (one field
multiplication per pair in `add_with_lambda`) is computed and then discarded.

**Optimization:** `FastCurve::add_abscissa_key(p, q)` mirrors `add`'s exact
degenerate case analysis (infinity, `P + (-P) = O`, doubling) but stops at the
abscissa, returning `Some(x3 + 1)` / `None` for O. A `CountedGroup::add_key`
method (default: one counted addition + `key >> 1`; `BinaryGroup` overrides
with the abscissa-only path, still counting the addition) lets
`build_filtered` / `build_negation_folded_filtered` skip the wasted ordinate.
The probe is unchanged (`g.key(&target) >> 1` is the same `x + 1`). Same pair
table, same map, same additions counted.

**Measured (perf stat instruction counts, 3 alternating pairs,
non-overlapping; baseline = increment 3):**

| arm | instructions (n=23 analogue) |
|---|---|
| increment 3 (baseline) | ~3.214B (3,208M – 3,223M) |
| increment 4 (candidate) | ~2.878B (2,872M – 2,883M) |
| **reduction** | **~10.5%** |

Cumulative over increments 3–4 from increment 2: ~7.68B → ~2.88B ≈ **62%**.

**Correctness:** the IC run recovers the same log — `S = 4.117e3`,
`verified=true` (scalar replay); 105 ic_boundary + 34 koblitz_fast + 25
semaev_decomp tests pass; compiles clean.

**Files changed:**
- `suite/src/cryptanalysis/koblitz_fast.rs` — `FastCurve::add_abscissa_key`.
- `suite/src/cryptanalysis/ic_boundary.rs` — `CountedGroup::add_key` (default
  + `BinaryGroup` override); `build_filtered` / `build_negation_folded_filtered`
  use `add_key`.

**Class:** engineering (instructions fell ~10.5%, algorithm, pair table and
answers unchanged). Ratchet: the in-memory IC pipeline is ~62% fewer
instructions per run than increment 2 at the profiled size.

## Next Optimization Targets

Corrected by the increment-2 profile (batch inversion is NOT the bottleneck — 3.2% of
cycles):

### 1. Batch Inversion Optimization — DEPRIORITIZED (increment-2 profile)
**Current:** Uses 4 lanes in `batch_inv_body`. Tried 8 lanes but was slower.
**Finding:** `batch_inv_clmul` is only 3.2% of decomposition cycles (increment-2
profile) — not the bottleneck the increment-1 note claimed. 8 lanes was slower because
pclmulqdq throughput and GPR pressure saturate at 4 lanes. Little headroom here.

### 1b. Modular reduction for the larger fields (increment-2 finding)
**Current:** l=8 (n=24) and l=9 (n=27) have no irreducible trinomial (verified), so
they use the slow byte-table `reduce_table`; l=7 (n=21) uses the fast shift-fold.
**Opportunity:** `reduce_table` is already the measured-better choice for
tetra/pentanomial moduli (the in-code note: a pentanomial shift chain measured 0.84x
the table at n=53), so headroom is limited; a wider-index fold (fewer lookups) or a
per-n specialized fold could be measured, but the table is already tuned.

### 2. Linear Algebra Phase
**Current:** Dense path clones matrix/RHS on every attempt.
**Opportunity:** Avoid unnecessary clones; use incremental updates or in-place operations.

### 3. Relation Collection Parallelization
**Current:** `collect_swept` processes probes sequentially.
**Opportunity:** Parallelize probe evaluation across multiple targets.

### 4. Factor Base Construction
**Current:** Orbit walks are sequential.
**Opportunity:** Investigate if orbit computation can be parallelized or optimized.

## Current Status

- **Branch (increment 2):** `optimize/ecc2k130-ic-inc2-20261219`, PR #3088
- **Increment 1:** `optimize/ecc2k130-ic-perpetuity-20261209`, PR #2575 (merged)
- **Tests:** All passing (`parallel_matches_sequential` + 25 semaev_decomp tests)
- **Benchmark:** increment-1 3.3-13.4x decomposition speedup (isolated host);
  increment-2 1.47% instruction reduction in the decomposition kernel (perf stat,
  deterministic; wall masked by current machine contention)

## Next Steps

1. Relation collection (`collect_swept` probe evaluation) and factor-base construction
   are the next un-profiled hot paths (targets 3 and 4).
2. The decomposition kernel is near its floor for the current field representation
   (table reduction forced at l>=8); a further gain needs an algorithmic change or a
   different solver line, not kernel micro-tuning.
3. Measure each with bench records; continue iterating (the perpetuity ratchet).
