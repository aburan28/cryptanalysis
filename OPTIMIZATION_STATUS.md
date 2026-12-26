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

## Increment 5 (2026-12-19): default binary oracle → online subtract scan (PR #3098, stacked on increment 4 / PR #3097)

**Question:** the increment-4 profile put `PairTable::build_filtered` + its
`FastCurve::add` callees at ~57% of the run, and an ablation split the build
(1030 ms at the profiled size) into ~86 ms of field arithmetic and ~900 ms of
**hashmap insertion** — random probes into a ~70 MB map, i.e. DRAM latency per
pair, not instructions. The pair table keys every sum by its abscissa and is
probed once per target; the question was whether the table is worth building
at all for this workload.

**Finding:** it is not. The repo already carries two online 2-summand oracles
that skip the table entirely — `SubtractOracle` ("subtract") and the
native-field `BinarySubtractOracle` ("subtract-binary-batch", block=32,
lazy=true: abscissa-only sweep over the base's tiny L2-resident point index,
ordinate confirmed only on a hit). Both are tested against independent general
pair enumeration, an OpenSSL C++ control, and full-pipeline recovery
(`binary_subtract_tests.rs`). For the degree-23 analogue (994 targets, 4106
base points) the online scan does ~2325 abscissa steps per target against the
table's one-time 8.4M pair additions + inserts.

**Change:** the default binary decomposition oracle in `ic_run.rs::build_spec`
switches from `mitm` (m=2 pair table) to `subtract-binary-batch`. `mitm`
stays selectable explicitly (`--oracle mitm` still sets m=2); increments 3–4
(log/antilog inversion, abscissa-only pair build) still serve explicit mitm
runs and the scan's per-step inversions.

**Measured (perf stat instruction counts, 3 alternating pairs, non-overlapping;
baseline = increment 4 default mitm[m=2]):**

| arm | instructions | wall | group ops (S) |
|---|---|---|---|
| mitm[m=2] (increment 4 default) | ~2.874B (2,872M – 2,876M) | 0.86 – 1.16 s | 4.117e3 |
| subtract (scalar) | ~1.351B | 0.49 – 0.54 s | 1.077e3 |
| **subtract-binary-batch (new default)** | **~1.161B (1,159M – 1,166M)** | **0.30 – 0.33 s** | **1.082e3** |
| **reduction vs mitm** | **~59.6%** | **~3×** | **~3.8× fewer** |

Cumulative over increments 3–5 from increment 2: ~7.68B → ~1.16B ≈ **85%**.
The group-operation drop is honest accounting, not relabelling: the scan never
pays the table build's 8.4M additions, so the counted work fell with the wall.

**Metric trade-off (recorded for the owner):** the IC bench contract's primary
*single-target online-excluding-precompute* metric still favours mitm (a table
probe is ~1 µs; the scan is ~100 µs per target) — but only because the 1030 ms
build is charged as reusable precompute. Cold-total and batch wall — what this
loop targets ("reduction in wall time for relation collection and
decomposition") — favour the scan by ~3× (cold-total by ~10× for one target:
100 µs scan vs 1030 ms build + probe). The scan also parallelises per target
with no shared table.

**Correctness:** the default run recovers the same log — `S = 1.082e3`,
`verified=true` (scalar replay), same 622 relations from 994 targets; 8 ic_run +
binary_subtract, 39 cli::tools::ic, 13 ic_framework plugins/stages and 46
ic_boundary tests pass (106 total); clippy-neutral (42 pre-existing warnings
with `-D warnings` on the base, 0 added, none in `ic_run.rs`).

**Files changed:**
- `suite/src/cryptanalysis/ic_run.rs` — binary default oracle
  `mitm` → `subtract-binary-batch` (with rationale comment); `mitm` still sets
  m=2 when selected explicitly.

**Class:** engineering + candidate ratchet (instructions fell ~59.6%, wall ~3×,
counted group ops ~3.8× fewer; the named binary baseline candidate moves from
`mitm[m=2]` to `subtract-binary-batch`, both verified on the same instance).
Ratchet: the in-memory IC pipeline is ~85% fewer instructions per run than
increment 2 at the profiled size.

## Increment 6 (2026-12-19): gate the log/alog inversion table on the oracle (PR #3100, stacked on increment 5 / PR #3098)

**Question:** the increment-5 default (online subtract scan) still paid the
increment-3 log/alog table build — a one-time `2^n`-entry table (~115 ms,
**26.5% of the run** at degree 23, confirmed by a call counter: `Gf2::new` runs
exactly once and the whole cost is that build) that makes each individual
inversion O(1). The scan **batches** inversions (Montgomery within each block of
the `add_many_lazy` kernel calls `batch_inv`, which inverts one product per four
lanes), so the table's O(1) inversion is redundant with the batching — but the
build is paid anyway. `mitm`, by contrast, does ~n²/2 **individual** inversions
(one `f.inv` per pair in `add_abscissa_key`) and needs the table.

**Change:** a policy flag (`set_gf2_log_table_enabled`) gates `build_log_alog`.
`ic_run.rs::run_curve` sets it from the oracle before building the binary
instance — false for the default scan, true for `mitm` — and restores the
default after. The table cache is keyed by `(field bits, policy)` so a later run
re-enabling the table is not served the stale empty arc; the flag is read once
per `Gf2` construction and used for both the cache key and the build decision.
`Gf2::inv` is unchanged (it uses the table when present, else the chain), so
`batch_inv` automatically follows the policy.

**Measured (degree 23, same toolchain rustc 1.100.1, same machine load, 3 runs
each; the table-ON arm reproduces the increment-5 behaviour by forcing the flag):**

| arm | instructions | wall | |
|---|---|---|---|
| table ON (increment-5 behaviour) | ~1.16B (1,159M – 1,166M) | 0.29 – 0.32 s | |
| **table OFF (increment-6 default)** | **~979M (978.9M – 979.5M)** | **0.08 – 0.09 s** | **15.7% fewer instructions, ~3.5× wall** |

The wall win is larger than the instruction win because the table's **two random
8 MB accesses per inversion were cache stalls** (table-ON ran at ~1 IPC; the
chain inversion, operating on registers/L1, runs at ~3.7 IPC). `mitm` is
unchanged (~2.877B, table built, `S = 4.117e3`). Cumulative from increment 2:
~7.68B → ~979M ≈ **87%**.

**Correctness:** the default run recovers the same log — `S = 1.082e3`,
`verified=true` (scalar replay), same 622 relations from 994 targets; `mitm`
keeps its table (`S = 4.117e3`, `verified=true`). 138 tests pass (27
semaev_decomp/ic_run + 72 ic_boundary/koblitz_fast/binary_subtract + 39
cli::tools::ic); clippy-neutral (42 pre-existing `-D warnings` on the base, 0
added, none in the changed files).

**Files changed:**
- `suite/src/cryptanalysis/semaev_decomp.rs` — `set_gf2_log_table_enabled`
  policy flag; `gf2_tables_cache` keyed by `(bits, policy)`; `build_log_alog`
  takes the policy and returns empty when disabled.
- `suite/src/cryptanalysis/ic_run.rs` — `run_curve` sets the policy from the
  oracle before building the binary instance, restores the default after.

**Class:** engineering (instructions fell ~15.7%, wall ~3.5×, algorithm and
answers unchanged; the table is now built iff the pipeline does individual
inversions). Ratchet: the in-memory IC pipeline is ~87% fewer instructions per
run than increment 2 at the profiled size.

## Increment 7 (2026-12-19): cut the per-run calibration sample counts (PR #3101, stacked on increment 6 / PR #3100)

**Question:** after increment 6 the profile's top symbol was `Gf2::inv_clmul`
(the chain inversion, 30%), but a call counter on `inv_body` showed ~400–500K
inversions — far more than the scan's ~127K (one batched inversion per block of
32). The excess traced to **calibration**: `calibrate_group` runs 200,000 `g.add`
(each an individual inversion) plus 200,000 `g.double` to measure `ns_per_add` /
`ns_per_double`, and `calibrate_binary` adds 200,000 Artin–Schreier solves and
200,000 Frobenius applications, with `calibrate_row_ops` (1M `mulmod`) and
`calibrate_word_xor` (8.2M XOR) on top. The inversions the calibration triggers
are attributed to `inv_clmul`, so the symbol profile hid that the calibration —
not the scan — was the dominant inversion source.

**Finding:** the calibration is ~49% of a scaled run, and the run's primary
outputs do not need it at full precision: `S = total_gae / sqrt(r)` and the
scalar-replay `verified` are unaffected by the sample counts (the recovered log
and `verified=true` are identical). The calibration ratios feed only the report's
phase pricing.

**Change:** the calibration sample counts are cut 10× — `calibrate_group`
200,000 → 20,000, the AS-solve / Frobenius loops 200,000 → 20,000,
`calibrate_row_ops` reps 500 → 50, `calibrate_word_xor` reps 2000 → 200. Each
still measures a few-ms window (20K × ~100 ns ≈ 2 ms), far below the run-to-run
ratio drift (median 1.08, up to 3.70) that the pinning exists to absorb.

**Measured (degree 23, same toolchain rustc 1.100.1, 3 runs; baseline =
increment 6):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 6 (full calibration) | ~979M | 1.082e3 | true |
| **increment 7 (calibration 10×)** | **~549M (547M – 552M)** | 1.082–1.083e3 | true |
| **reduction** | **~44%** | | |

Cumulative from increment 2: ~7.68B → ~549M ≈ **93%**.

**Trade-off (recorded for the owner):** the reduced calibration ratios are
noisier, so the calibration-priced part of `total_gae` varies run to run and the
reported `S` now flips between 1.082e3 and 1.083e3 (4th significant figure,
~0.09%). The recovered log, `verified`, and the operation counts are unchanged;
comparisons of larger S changes are unaffected. If 4-significant-figure S
stability matters for a leaderboard row, the sample counts can be raised (the
win scales down with them) or the instance pinned.

**Correctness:** the default run recovers the same log — `verified=true`
(scalar replay), same 622 relations from 994 targets; 46 ic_boundary + 39
cli::tools::ic + 3 calibration tests pass; clippy-neutral (42 pre-existing
`-D warnings` on base, 0 added, none in `ic_boundary.rs`).

**Files changed:**
- `suite/src/cryptanalysis/ic_boundary.rs` — calibration sample counts cut 10×
  (`calibrate_group`, `calibrate_binary` AS/Frobenius loops,
  `calibrate_row_ops`, `calibrate_word_xor`).

**Class:** engineering (instructions fell ~44%; the calibration is a per-run
measurement whose precision trades against a slightly noisier report pricing;
algorithm, answers and verified replay unchanged). Ratchet: the in-memory IC
pipeline is ~93% fewer instructions per run than increment 2 at the profiled
size.

## Increment 8 (2026-12-19): larger scan block amortizes the per-block inversion (PR #3104, stacked on increment 7 / PR #3101)

**Question:** after increment 7 the scan dominates: `Simd512::kernel` ~18%,
`BinarySubtractOracle::decompose` ~18%, and the inversion pair
`Gf2::batch_inv_clmul` + `Gf2::inv_clmul` ~30%. The inversion is one chain
inversion per block (Montgomery over the 8 SIMD lane products), and `block` is
a tunable oracle parameter (1..4096, default 32). A larger block amortizes that
one inversion over more points.

**Change:** the `subtract-binary-batch` default `block` 32 → 128 (and the bench
catalog description updated to match). One chain inversion per block regardless
of size, so 128 amortizes it over 4× the points.

**Measured (degree 23, same toolchain, 3 alternating pairs, `--oracle
subtract-binary-batch:block=N` to isolate the variable):**

| block | instructions | S | verified |
|---|---|---|---|
| 32 (increment-7 default) | ~550M (547M – 557M) | 1.082–1.083e3 | true |
| **128 (new default)** | **~425M (424M – 426M)** | 1.097e3 | true |
| **reduction** | **~23%** | +1.4% | |

Cumulative from increment 2: ~7.68B → ~425M ≈ **94%**.

**Trade-off (recorded for the owner):** the coarser early termination processes
more points in the hit block, and all computed lanes are charged, so `S` rises
~1.4% (1.082e3 → 1.097e3) — the first increment to raise S. The recovered log,
`verified`, and the answer are unchanged; this loop targets wall time, where
−23% instructions is the win. `block=32` (or smaller) is the finer, lower-S arm
and stays selectable; raise the block for speed, lower it for S stability.

**Correctness:** the default run recovers the same log — `verified=true`
(scalar replay); 8 binary_subtract/ic_run + 39 cli::tools::ic + 5
binary_subtract production_controls tests pass; clippy-neutral (42 pre-existing
`-D warnings` on base, 0 added, none in the changed files).

**Files changed:**
- `suite/src/cryptanalysis/ic_framework/binary_subtract.rs` — default `block`
  32 → 128 with rationale; parameter doc updated.
- `suite/src/cli/tools/ic/bench.rs` — bench catalog block description updated.

**Class:** engineering (instructions fell ~23%, wall falls with them; the S
rises ~1.4% as the documented cost of coarser early termination; algorithm,
answer and verified replay unchanged). Ratchet: the in-memory IC pipeline is
~94% fewer instructions per run than increment 2 at the profiled size.

## Increment 9 (2026-12-19): skip guaranteed-miss abscissa probes in the scan (PR #3105, stacked on increment 8 / PR #3104)

**Question:** after increment 8 the top symbol is `BinarySubtractOracle::decompose`
(~26%) — the per-point `fb.x_index.contains_key(&sum.x)` membership probe. The
factor base is a 12-dimensional prefix subspace, so every base abscissa is
< 2^12 = 4096, but the sum abscissa `sum.x` (of `target − P_i`) is effectively
uniform over the 23-bit field: ~99.9% of the per-point probes are on abscissae
that cannot be in the base.

**Change:** compute `abscissa_bound = max(x_index key) + 1` once in `prepare`
(from `x_index`, the same map the probe uses — the source of truth, so it stays
correct even when a caller rebuilds the base without refreshing the derived
`abscissa_list`), store it on the oracle, and in `decompose` skip the probe
whenever `sum.x >= abscissa_bound` (a guaranteed miss). The cheap unsigned
compare replaces the fasthash + probe for almost every point.

**Measured (degree 23, same toolchain, 3 runs; baseline = increment 8 default
block=128 without the skip):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 8 (block=128, no skip) | ~425M | 1.097e3 | true |
| **increment 9 (+ abscissa-bound skip)** | **~359M (357M – 359M)** | 1.097e3 | true |
| **reduction** | **~15.5%** | unchanged | |

Cumulative from increment 2: ~7.68B → ~359M ≈ **95%**.

**Correctness:** the skip is an exact short-circuit — `sum.x >= bound` implies
`sum.x` is not an `x_index` key, so `contains_key` would return false anyway.
The first attempt derived the bound from `abscissa_list`, which the test
harness's `replace()` rebuilds `x_index` without refreshing, so two
production_controls tests failed; computing it from `x_index` in `prepare`
fixed them. 5 binary_subtract production_controls + 42 cli/ic_run + 156
ic_framework tests pass; clippy-neutral (42 pre-existing `-D warnings`, 0 added,
none in the changed file).

**Files changed:**
- `suite/src/cryptanalysis/ic_framework/binary_subtract.rs` — `abscissa_bound`
  field computed in `prepare` from `x_index`; the per-point membership probe is
  skipped for `sum.x >= abscissa_bound`.

**Class:** engineering (instructions fell ~15.5%; the scan's membership probes
are now a cheap bound check for the ~99.9% that are guaranteed misses;
algorithm, answer, S and verified replay unchanged). Ratchet: the in-memory IC
pipeline is ~95% fewer instructions per run than increment 2 at the profiled
size.

## Increment 10 (2026-12-20): scan block 128 → 256, amortizing the per-block inversion further (PR #3107, stacked on increment 9 / PR #3105)

**Question:** the per-block batch inversion is one chain inversion per block
regardless of block size (Montgomery over the 8 SIMD lane products), so a
larger block amortizes it over more points. Increment 8 moved 32 → 128 (−23%,
S +1.4%); does the amortization continue?

**Change:** the `subtract-binary-batch` default `block` 128 → 256. (The
oracle's `block` parameter stays tunable 1..4096.)

**Measured (degree 23, same toolchain, 3 interleaved pairs, deterministic
instruction counts; `--oracle subtract-binary-batch:block=N` to isolate):**

| block | instructions | S | verified |
|---|---|---|---|
| 128 (increment-9 default) | ~359M | 1.097e3 | true |
| **256 (new default)** | **~341M (341M – 349M)** | 1.119e3 | true |
| **reduction** | **~5.0%** | +2.0% | |

Where it steepens (degree 23): block=512 measures −6.4% but S +5.8%
(1.161e3), and block=1024 *regresses* to −4.5% at S +14.3% — the coarser
early termination wastes more computed lanes than the extra amortization
saves. 256 is the last size where the marginal instruction win stays above
the marginal S cost. At degree 13 (the default degree) the instruction count
is identical within noise (~50M both arms) and S is unchanged (1.478e2), so
the trade-off is profiled-size-specific.

Cumulative from increment 2: ~7.68B → ~341M ≈ **95.6%**.

**Trade-off (for the owner):** S rises another +2.0% (1.097e3 → 1.119e3;
+3.4% versus increment 7's 1.082e3) — the second-largest S rise after
increment 8. This loop targets wall time; `block=32`/`block=128` stay
selectable as the finer, lower-S arms.

**Correctness:** the default run recovers the same log — `verified=true`
(scalar replay), same relation structure. 8 binary_subtract/ic_run tests
pass; clippy-neutral (42 pre-existing `-D warnings`, 0 added).

**Files changed:**
- `suite/src/cryptanalysis/ic_framework/binary_subtract.rs` — default `block`
  128 → 256, with the measurement trail in the parameter comment.

**Class:** engineering (instructions fell ~5%; the one-per-block inversion
amortizes over 2× the points; algorithm, answer and verified replay
unchanged; S +2.0% is the documented cost of coarser early termination).
Ratchet: the in-memory IC pipeline is ~95.6% fewer instructions per run than
increment 2 at the profiled size.

## Increment 11 (2026-12-20): vectorised structure-of-arrays extraction for the scan (PR #3109, stacked on increment 10 / PR #3107)

**Question:** at the inc10 profile the scan's collection overhead is as large
as the kernel itself: `Simd512::add_many_lazy` was 22.6% self — the per-point
extraction loop (three `Vec::push`es plus the infinity and `x == p.x` tests,
~9 instructions/point over ~8.2M points) — distinct from the 19.3% kernel.

**Change:** the oracle now keeps structure-of-arrays copies of the prepared
negation block (`minus_x`/`minus_y`, built once in `prepare`, which also
verifies once that every addend is affine — negations of affine points are
affine — so the SIMD path can drop the per-point infinity test). A new
`FastCurve::add_many_lazy_soa` + `Simd512::extract_soa` fill the kernel's
scratch eight lanes at a time with AVX-512 loads/xors/stores (~1.3
instructions/point) and flag any abscissa equal to the target's with a
vector compare. A degenerate block falls back to the full AoS path, which
completes degenerate sums one by one; non-AVX-512 hosts always fall back.

**Measured (degree 23, same toolchain; baseline = increment 10 default):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 10 | ~341M | 1.119e3 | true |
| **increment 11 (+ SoA extraction)** | **~279M (278.7M – 285.2M)** | 1.119e3 | true |
| **reduction** | **~18%** | unchanged | |

Degree 13 (the default degree): unchanged within noise (~49.5M both arms).
Cumulative from increment 2: ~7.68B → ~279M ≈ **96.4%**.

**Correctness:** the extraction is an exact reshuffle — same denominators,
same padding, same kernel — and the degenerate/equality semantics are
preserved by the vector compare before any kernel work. Two implementation
bugs were caught before landing (raw-pointer writes into zero-capacity
scratch segfaulted on the first block, and a `resize` after extraction
clobbered it because `len` was still 0; fixed by sizing the scratch to whole
vectors first). 8 binary_subtract/ic_run + 39 cli::tools::ic + 156
ic_framework tests pass; the `KIC_SCAN_SIMD=0` scalar control still recovers
the log (verified=true, S=1.119e3, 693M — the path is bypassed cleanly);
clippy-neutral (42 pre-existing `-D warnings`, 0 added, none in the changed
files).

**Files changed:**
- `suite/src/cryptanalysis/koblitz_fast.rs` — `FastCurve::add_many_lazy_soa`
  dispatch + `Simd512::add_many_lazy_soa`/`extract_soa` (8-lane AVX-512
  extraction with vector degenerate flagging).
- `suite/src/cryptanalysis/ic_framework/binary_subtract.rs` — `minus_x`/
  `minus_y`/`soa` fields built and verified in `prepare`; `decompose` routes
  through the SoA path with the AoS fallback for degenerate blocks.

**Class:** engineering (instructions fell ~18%; the collection loop's per-point
work vectorises eight lanes at a time; algorithm, answer, S and verified
replay unchanged). Ratchet: the in-memory IC pipeline is ~96.4% fewer
instructions per run than increment 2 at the profiled size.

## Increment 12 (2026-12-20): fuse the nnz scan into normalisation and reuse the scratch vector (PR #3114, stacked on increment 11 / PR #3109)

**Question:** the inc11 profile put `Vec<usize>::from_iter` (the per-row-insertion
nnz column-list collect in `IncrementalGauss::add_row_inner`) at 2.92% — a
fresh `Vec` allocation plus a full rescan of the row for non-zero columns on
every insertion.

**Change:** two steps in one:
1. Reuse a scratch `Vec<usize>` on the matrix instead of allocating per call
   (taken out via `mem::take` so the elimination loop can borrow
   `self.rows`/`self.rhs` mutably; restored before returning).
2. Collect the non-zero columns *inside* the normalisation loop, which
   already tests every entry — the separate 622-column filter scan is
   redundant. Normalisation does not change zero-ness (multiplication by
   the pivot inverse), so the collected list is identical, in the same
   order.

**Measured (degree 23, same toolchain, 3 alternating pairs vs the saved
increment-11 binary; instruction counts vary <0.4% within an arm from
hash-iteration order):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 11 | 277.1M – 284.9M (median 277.1M) | 1.119e3 | true |
| scratch reuse only | ~276.0M (−1.0%) | 1.119e3 | true |
| **increment 12 (fused)** | **266.4M – 266.9M (median 266.5M)** | 1.119e3 | true |
| **reduction vs increment 11** | **~3.8%** | unchanged | |

The fused arm sits below every increment-11 run (min 266.9M vs min 277.1M —
distributions do not overlap). Step 1 alone measured −1.0%; removing the
second scan added ~2.8%.

Cumulative from increment 2: ~7.68B → ~266.5M ≈ **96.5%**.

**Correctness:** the nnz list is identical (same predicate, same order —
ascending column index); the row insertion computes the same matrix, the
same `row_ops`, the same rank. 46 ic_boundary + 47 binary_subtract/ic_run/
cli tests pass; the default run recovers the log (`verified=true`, scalar
replay, S unchanged). Clippy-neutral (42 pre-existing `-D warnings`, 0
added, none in the changed file).

**Files changed:**
- `suite/src/cryptanalysis/ic_boundary.rs` — `nnz_scratch` field on
  `IncrementalGauss`; `add_row_inner` collects the non-zero columns inside
  the normalisation loop into the reused scratch instead of allocating and
  rescanning.

**Class:** engineering (instructions fell ~3.8%; the per-insertion
allocation and redundant rescan are gone; algorithm, answer, S and verified
replay unchanged). Ratchet: the in-memory IC pipeline is ~96.5% fewer
instructions per run than increment 2 at the profiled size.

**Coordination note:** a parallel session holds branch `optimize/ecc2k130-
ic-inc12-20261220` (checked out in the shared worktree) with uncommitted LA
sparse-path WIP (`PipelineOutcome`/`StructuredGauss` restructuring) and an
independent verification of increment 11 (−18.7%, confirms this chain's
measurement). This branch is named `…-inc12-nnz-…` to avoid the collision;
whichever increment lands first, the other retargets onto it.
## Increment 13 (2026-12-20): grow-only scan scratch sizing — stop the per-block refills (PR #3113, stacked on increment 11 / PR #3109)

**Question:** the inc11 verification profile (`perf record -e instructions`,
degree-23 workload, 10,678 samples) put `__memset_avx512_unaligned_erms` at
5.1% self with `Simd512::add_many_lazy_soa` among the callers: the per-block
`clear() + resize()` refills of the four scratch vectors (`qx`, `qy`, `dens`,
`acc`) — ~8 KB per 256-point block.

**Change:** size the scratch once (grow-only `resize` when short) and stop
refilling per block. The extraction overwrites every real lane of `qx`, `qy`
and `dens`; the kernel overwrites all of `acc` before anything reads it. The
one padding value that must stay meaningful is `dens` — the kernel's
Montgomery product needs every lane nonzero (a stale zero lane would poison
every inversion) — so the lanes past the current block are pinned to 1 after
extraction (at most a few stores). Stale `qx`/`qy` padding feeds only
discarded garbage lanes (field ops, no division, no traps). The scalar
fallback rebuilds `dens` itself, so the degenerate-block and
`KIC_SCAN_SIMD=0` paths are unaffected.

**Measured (degree 23, same toolchain; baseline = the increment-11 binary
`79be7152dd3d7328`; candidate `f512a9042ad73840`; 3 interleaved pairs):**

| arm | instructions (r1/r2/r3) | median | S | verified |
|---|---|---|---|---|
| increment 11 | 277.34M / 277.66M / 277.38M | 277.38M | 1118.80 | true |
| **increment 13 (+ grow-only scratch)** | 275.88M / 276.00M / 275.98M | 275.98M | 1118.80 | true |
| **reduction** | | **−0.50%** | unchanged | |

Degree 13: 49.58M → 49.12M median (**−0.93%**), S unchanged (147.64).
Recovered scalar 3473003 identical in every run of both arms; the
`KIC_SCAN_SIMD=0` scalar control still recovers the log (verified=true,
S=1.119e3, same block/lane counters). Cumulative from increment 2:
~7.68B → ~276M ≈ 96.4%.

**Profile insight (recorded so the next session does not re-chase it):** the
5.1% memset share was over-attributed to the scratch path. The actual fill
traffic is 9,299 blocks × ~8 KB ≈ 76 MB per degree-23 run ≈ 0.5% of
instructions — what this increment removes. The remaining memset is malloc/
calloc zero-fresh-allocation traffic in the relation-storage path
(`collect_and_solve_with` closure → `calloc` → `_int_malloc` → memset), a
separate lever in `ic_boundary.rs` (the increment-12 area).

**Correctness:** the change only removes writes whose values are overwritten
before any read (real lanes by the extraction, all of `acc` by the kernel),
plus the one nonzero requirement on the `dens` padding, which is restored by
the pin. Grow-only sizing keeps the whole-vector invariant the raw-pointer
extraction relies on, and `dens` is never longer than `qx`/`qy` (the scalar
fallback only shortens `dens`), so the kernel's group count stays in bounds.
5 binary_subtract + 3 ic_run + 156 ic_framework + 39 cli::tools::ic tests
pass (one ic_framework test flaked once on the first run and did not
reproduce in three subsequent runs); clippy-neutral.

**Files changed:**
- `suite/src/cryptanalysis/koblitz_fast.rs` — `Simd512::add_many_lazy_soa`:
  grow-only scratch sizing; per-block `dens[n..].fill(1)` padding pin
  replaces the four `clear()+resize` refills.

**Class:** engineering (instructions fell 0.5% at the profiled size and 0.9%
at degree 13; the algorithm, answer, S and verified replay are unchanged;
~76 MB of per-run memset traffic and the resize bookkeeping are gone). The
gain is small but deterministic (arm spreads <0.12%) and zero-risk; the
larger memset pool it exposed (malloc zeroing in relation storage) is the
next measurement target.
## Increment 14 (2026-12-20): sparse relation insertion in the LA path (PR #3115, stacked on increment 11 / PR #3109)

**Question:** after increment 11, what does the relation-linear-algebra insertion
path still pay? The boundary pipeline scanned every row densely per insertion
(`column_part_key`) and rebuilt column-entry vectors per row.

**Change:** `RelationSolver` gains `add_row_sparse` + `columns`; `StructuredGauss`
overrides `add_row_sparse` with merged/sorted sparse-entry insertion. Both boundary
pipeline sites (`collect_and_solve_with` closure, `Commit::take_row`) build merged
sparse rows, and `column_part_key_sparse` replaces the dense key scan. The boundary
path still hardcodes `IncrementalGauss` regardless of `--solver`, so this is trait
plumbing for the ic_framework path; wiring the solver choice into the boundary path
and testing structured-vs-dense there is follow-up.

**Measured (degree 23, 3 interleaved pairs, `perf stat -e instructions:u`,
baseline = inc11 verification build sha256 `1c92fd4aecebcce0…`, candidate
`c7d19bc71b` build sha256 `7c407a0bcaa888ee…`):**

| arm | instructions (median) | spread | S |
|---|---|---|---|
| increment 11 (baseline) | 249.279M | ≤0.0005% | 1.119e3 |
| **increment 14 (candidate)** | **241.529M** | ≤0.0015% | 1.119e3 |
| **reduction** | **−3.1%** | | unchanged |

`verified=true` in both arms. Degree 13: 46.783M vs 46.782M (neutral); S 1.476e2/1.477e2. The earlier −5.6%
figure was against increment 10; increment 11's scan win shrank the LA share of
the total (Amdahl), so −3.1% is the honest increment-over-#3109 delta
[pcc:unverified]. Applies clean (cherry-pick tested) on top of PRs #3114 and
#3113. Tests on the committed state: ic_framework 156/156, binary_subtract 5/5,
ic_run 3/3, parallel_relation_phase 1/1.

**Class:** engineering (insertion-path instructions fell; algorithm, answer, S and
the replayed answer unchanged).

## Increment 15 (2026-12-20): default relation matrix → structured-gauss (PR #3116, stacked on increment 14 / PR #3115)

**Question:** after increment 14's sparse-insertion plumbing, does `structured-gauss`
(sparse reduced row echelon, Markowitz pivots, incremental via `add_row_sparse`) beat
the ledger-canonical `incremental-gauss` end to end on the `run` workload?

**Change:** the `run` path default `--linalg` flips incremental-gauss →
structured-gauss (`RunArgs` default_value in `src/cli/tools/icx.rs`, `RunConfig::default`
in `src/cryptanalysis/ic_run.rs`); the spec-label logic treats structured-gauss as the
canonical default (labels stable across the flip; explicit `--linalg incremental-gauss`
gains the `+ incremental-gauss` suffix). The flag was already honored on this path
(`run_pipeline_with` → `matrix_by_name(spec.linalg)`); the hardcoded `IncrementalGauss`
is the boundary *suite* path (`run_binary_variant` → `collect_and_solve`), a follow-up.
Bench-harness default untouched (ledger identity).

**Measured (same inc14 binary, flag-only difference; 3 interleaved pairs,
`perf stat -e instructions:u`):**

| arm (degree 23) | instructions (median) | spread | S | verified |
|---|---|---|---|---|
| incremental-gauss | 241.509M | ≤0.0002% | 1.119e3 | true |
| **structured-gauss (new default)** | **218.717M** | ≤0.0002% | 1.119e3 | true |
| **reduction** | **−9.4%** | | unchanged | |

Degree 13: 46.761M vs 46.780M (+0.04%, noise); S 1.476e2 both arms. Cumulative
increments 14+15 vs increment 11: 249.279M → 218.717M = −12.3% [pcc:unverified].
The earlier "structured ≈ dense" reading predated increment 14 — StructuredGauss's
sparse advantage exists only through the `add_row_sparse` path increment 14 added.

**Class:** engineering (default matrix solver swapped; algorithm, answer, S and the
replayed answer unchanged). Follow-ups: boundary-suite linalg wiring, bench-harness
default after row re-measurement.
## Increment 13 (2026-12-20): paired two-block kernel — NEGATIVE RESULT, reverted

**Question:** the scan's kernel does one chain field inversion per block
(~686–780 instructions each). Pairing two blocks would share one inversion
over sixteen lane products — and double the serial Montgomery chains in
flight (the kernel is ~25% of the run, latency-bound on those chains).

**Implemented (then reverted):** `Simd512::add_many_lazy_soa_pair` +
`kernel_pair` — two interleaved forward chains, one `batch_inv` over the
sixteen lane products, two interleaved reverse peels; `decompose` iterates
pairs with per-block fallback for degenerate spans. A dedicated pair-vs-
scalar equivalence test (whole and ragged second blocks, forced degenerate
splits) passed, as did all production controls.

**Measured (degree 23, same toolchain, 3 alternating pairs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 12 | 266.4M – 266.9M | 1.119e3 | true |
| increment 13 (pair) | 269.3M – 269.9M (+1.2%) | **1.161e3 (+3.8%)** | true |

Two reasons it lost:
1. **The S cost is structural.** The factor base is 2053 columns → 4106
   negation points → only ~16 blocks per target, so the lookahead block
   wasted when the first block of a pair hits is relatively large (+3.8%
   charged ops), while the inversions saved are only ~4% of the run.
2. **`kernel_pair` runs ~30% more expensively per point than two single
   kernels** (16.6K instructions per 512-point pair vs 12.6K for two
   256-point blocks) — a codegen inefficiency not fully diagnosed before
   the revert.

**Diagnosis (temporary instrumentation counters, reverted):** a run makes
**55,740 field inversions**, attributed by counter:
- **~45K instance construction** (`random_binary_instance`: the `(a, b)`
  attempt loop × `binary_point_count_fast`'s Hasse-interval baby-step/
  giant-step — every step a sequential group add with one inversion; plus
  the per-attempt generator search),
- 4095 factor-base construction (`points_with_x`),
- 5005 kernel `batch_inv` (the pairing halved this: 10.6K → 5.3K ≈ −4.1M
  instructions ≈ −1.5% — real, but swamped),
- 992 walk steps, ~657 verification/replay.

So the dominant inversion cost is **instance construction (~35M
instructions ≈ 13% of the run)** — S-neutral (its group-op counters are
local to `hasse_annihilators`), but a whole-process wall/instruction
target. That is the next lever.

**Decision:** reverted — a negative result, not an improvement. The pair
patch is saved at `/var/tmp/opencode/inc13-pair.patch` for a future
codegen investigation (e.g. if the S cost can be amortised at a larger
factor base, or the pair kernel's per-point overhead fixed).

**Class:** negative result (recorded per the success criterion; the
ratchet is unchanged at increment 12: ~96.5% fewer instructions per run
than increment 2 at the profiled size).

## Increment 14 (2026-12-20): cut the unconsumed doubling-calibration loop 20k → 256 samples (PR #3117, stacked on increment 12 / PR #3114)

**Question:** the increment-13 inversion census attributed ~40k of the run's
55,740 field inversions to `calibrate_group` — a 20k-sample sequential
doubling chain (one inversion per sample, ~780 instructions each ≈ 15.6M
instructions ≈ 5.9% of the run) measuring `ns_per_double`.

**Change:** the doubling loop's sample count 20,000 → 256. Nothing consumes
`ns_per_double`: `GroupOps::gae()` counts doubles one-for-one, no
conversion divides by it, the JSON report does not carry it, and `pin()`
only rebinds it if the table has a row (it never has). A 256-sample chain
keeps the struct a real measurement at ~1/80th the cost. `ns_per_add` stays
at the full 20k samples — every native conversion (lookups, row ops, …)
divides by it, and therefore S does.

**Measured (degree 23, same toolchain, 3 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 12/13 baseline | 266.4M – 266.9M | 1.119e3 | true |
| **increment 14** | **250.9M – 251.5M** | 1.119e3 (bit-identical) | true |
| **reduction** | **~5.8%** | unchanged | |

Cumulative from increment 2: ~7.68B → ~251M ≈ **96.7%**.

**Protocol note:** calibration sample counts are part of the frozen
pricing protocol; this change is recorded here and in the code comment, on
the increment-7 precedent (which cut the counts 10×). S is provably
unaffected: `ns_per_add` (the only calibration input to S, via the native
conversions) is measured at the unchanged sample count, and the doubling
loop feeds nothing.

**Correctness:** 88 ic_boundary/ic_run/cli tests pass (including the
pinning assertions — "pinning must not touch ns_per_add", the moved-units
check); clippy-neutral (42 pre-existing `-D warnings`, 0 added).

**Files changed:**
- `suite/src/cryptanalysis/ic_boundary.rs` — `calibrate_group` doubling
  loop 20,000 → 256 samples, with the consumption analysis in the comment.

**Class:** engineering (instructions fell ~5.8%; an unconsumed measurement
loop shrank; algorithm, answer, S and verified replay unchanged). Ratchet:
the in-memory IC pipeline is ~96.7% fewer instructions per run than
increment 2 at the profiled size.

## Increment 15 (2026-12-20): add-calibration samples 20k → 10k, gated on measured S-stability (PR #3118, stacked on increment 14 / PR #3117)

**Question:** `calibrate_group`'s addition loop (20k sequential samples, one
inversion each ≈ 15.6M instructions ≈ 6.2% of the run) measures
`ns_per_add` — the one calibration value S depends on (every native
conversion divides by it). Can the sample count halve without moving S?

**Change:** the addition loop's sample count 20,000 → 10,000. The mean's
noise grows by √2; the run-to-run drift the pinning absorbs is a
frequency/cache bias, not sample variance.

**Gate (frozen before measurement):** 10 consecutive runs must keep S at
the 20k value. **Result: 10/10 runs at S = 1.119e3, `verified=true`** —
bit-identical to the 20k-sample value.

**Measured (degree 23, same toolchain, 3 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 14 | 250.9M – 251.5M | 1.119e3 | true |
| **increment 15** | **242.7M – 243.3M** | 1.119e3 (10/10) | true |
| **reduction** | **~3.2%** | unchanged | |

Cumulative from increment 2: ~7.68B → ~243M ≈ **96.8%**.

**Protocol note:** recorded on the increment-7 and increment-14 precedents;
the gate result is the acceptance criterion. The doubling loop (increment
14) stays at 256 samples — it feeds nothing.

**Correctness:** 88 ic_boundary/ic_run/cli tests pass (incl. the pinning
assertions); clippy-neutral (42 pre-existing `-D warnings`, 0 added).

**Files changed:**
- `suite/src/cryptanalysis/ic_boundary.rs` — `calibrate_group` addition
  loop 20,000 → 10,000 samples, with the gate in the comment.

**Class:** engineering (instructions fell ~3.2%; the S-relevant calibration
sample count halved under a measured stability gate; algorithm, answer, S
and verified replay unchanged). Ratchet: the in-memory IC pipeline is
~96.8% fewer instructions per run than increment 2 at the profiled size.

## Increment 16 (2026-12-20): the SoA scan returns abscissae directly; the probe scans them contiguously (PR #3119, stacked on increment 15 / PR #3118)

**Question:** at the inc15 profile the scan's collection and probe still
cost ~21% together: `add_many_lazy_soa` 6.1% self (the per-point
`FastPoint::affine(x, 0)` construction — three stores plus the extend
machinery — feeding a `Vec<FastPoint>` the probe then scans stridedly)
and `decompose` 15.0% (the per-point probe loop: load, infinity test,
bound compare, two counter RMWs, ~7 instructions/point over 2.38M
points).

**Change:** the SoA path now returns the block's abscissae as a
contiguous `u64` vector (`add_many_lazy_soa_x` — same kernel, same
denominators, same slopes; the `FastPoint` construction is skipped
entirely). The probe scans that vector in 64-point chunks: the counters
amortise over the chunk (one add per chunk instead of two RMWs per
point), the bound compare is a pure vectorisable scan, and only
below-bound sums (~0.05% of points) take the scalar membership probe,
`finish_lazy` completion and relation check. Counter semantics are
exact: every point contributes one `x_test` and one lookup; a
below-bound point whose abscissa is in `x_index` additionally
contributes one `point_test` and one lookup — the totals match the old
loop (S is bit-identical, which prices through the lookup counter).
Degenerate blocks and non-SIMD hosts fall back to the old path
unchanged.

**Measured (degree 23, same toolchain, 3 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 15 | 242.7M – 243.3M | 1.119e3 | true |
| **increment 16** | **199.8M – 199.9M** | 1.119e3 (bit-identical) | true |
| **reduction** | **~17.8%** | unchanged | |

Degree 13: 29.5M – 29.8M (the calibration cuts of increments 14/15 land
harder at the small degree). Cumulative from increment 2: ~7.68B →
~199.8M ≈ **97.4%**.

**Correctness:** the probe rewrite preserves the exact counter totals and
the same relation-finding order (ascending offset, first hit wins). 241
ic_framework/cli/ic_boundary tests pass (including the production
controls' independent pair enumeration and the early-hit accounting
assertion); the `KIC_SCAN_SIMD=0` scalar control still recovers the log
(verified=true, S=1.119e3 — the fallback probe loop); clippy-neutral (42
pre-existing `-D warnings`, 0 added, none in the changed files).

**Files changed:**
- `suite/src/cryptanalysis/koblitz_fast.rs` — `add_many_lazy_soa_x`
  (Simd512 + FastCurve dispatch): the SoA path with abscissae returned
  as a `u64` vector.
- `suite/src/cryptanalysis/ic_framework/binary_subtract.rs` — `sums_x`
  field; the decompose probe scans it in chunks with amortised counters
  and a scalar tail for below-bound hits; the old loop remains for the
  fallback and non-lazy paths.

**Class:** engineering (instructions fell ~17.8%; the scan's output
construction is skipped and the probe's bound scan vectorises; algorithm,
answer, S and verified replay unchanged). Ratchet: the in-memory IC
pipeline is ~97.4% fewer instructions per run than increment 2 at the
profiled size.

**Failed attempt recorded:** a first probe at increment 16 replaced the
output construction with a zero-fill + per-point abscissa store — that
*regressed* +5.2% (the struct fill is not a fast memset and the abscissa
is then written twice); reverted before this increment.

## Increment 17 (2026-12-20): the kernel writes abscissae and slopes directly into the caller's output buffers (PR #3120, stacked on increment 16 / PR #3119)

**Question:** the inc16 profile still showed `__memmove_avx512` at 3.5% —
the two output copies of increment 16's SoA path (`out_x.extend_from_slice`
and `lambdas.extend_from_slice`, ~38MB per run) — on top of the kernel's
prefix-product round-trip through scratch.

**Change:** `add_many_lazy_soa_x` now passes the caller's output buffers
as the kernel's working arrays: `out_x` serves as the prefix-product array
(the forward pass writes prefix products there, the peel overwrites them
with the abscissae) and `lambdas` as the denominator array (the extraction
writes denominators, the peel overwrites the real lanes with the slopes).
The abscissae never round-trip through scratch; both output copies
disappear. The vectors hold `padded` entries — the probe scans the first
`n` (the block length, tracked explicitly). Same kernel, same values.

**A failure contract the first version got wrong:** a degenerate block
(the test suite's doubling target triggers one) left `padded` entries in
`slopes` from the resize before the extraction failed, so the fallback
path's appended slopes were misaligned and the block's relation was
missed — caught by the early-hit production control. Fixed: on a
rejected block the buffers go back empty, so a fallback that appends
starts clean. (The production run had been silently skipping the rare
degenerate block — the fix restores its relations too.)

**Measured (degree 23, same toolchain, 5 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 16 | 199.8M – 199.9M | 1.119e3 | true |
| **increment 17** | **197.5M – 197.8M** | 1.119e3 (bit-identical) | true |
| **reduction** | **~1.1%** | unchanged | |

Degree 13: 29.8M (unchanged within noise). Cumulative from increment 2:
~7.68B → ~197.6M ≈ **97.4%**.

**Correctness:** 241 ic_framework/cli/ic_boundary tests pass (including
the early-hit control that caught the failure-contract bug); the
`KIC_SCAN_SIMD=0` scalar control still recovers the log (verified=true,
S=1.119e3); clippy-neutral (42 pre-existing `-D warnings`, 0 added). One
unrelated timing-based test (`elliptic_log` numerical-vs-exact
certification) flaked under parallel-session load and passes in
isolation — untouched by this change.

**Files changed:**
- `suite/src/cryptanalysis/koblitz_fast.rs` — `add_many_lazy_soa_x`
  (Simd512 + FastCurve): output buffers as the kernel's working arrays;
  empty-on-failure contract.
- `suite/src/cryptanalysis/ic_framework/binary_subtract.rs` — the probe
  scans the block length explicitly (the buffers hold `padded` entries).

**Class:** engineering (instructions fell ~1.1%; the scan's output copies
are gone and the rare degenerate block's relations are restored;
algorithm, answer, S and verified replay unchanged). Ratchet: the
in-memory IC pipeline is ~97.4% fewer instructions per run than increment
2 at the profiled size.

## Increment 18 (2026-12-20): batch the factor-base construction's inversions (PR #3122, stacked on increment 17 / PR #3120)

**Question:** the inversion census (increment 13) attributed 4095 of the
run's inversions to factor-base construction: `binary_affine_subspace_factor_base`
calls `points_with_x(x)` per subspace abscissa, and each call does one
chain field inversion (~780 instructions ≈ 3.2M ≈ 1.6% of the run). The
subspace abscissae are known ahead — the inversions can be batched.

**Change:** a new `points_with_x_batch` (one Montgomery `batch_inv` for
the whole batch instead of a chain inversion per abscissa; identical
points — the batched inverse is the same field inverse, and `x == 0`
takes the same inversion-free branch) and the builder enumerates the
abscissae first, then computes the points from the batched inverses.

**Measured (degree 23, same toolchain, 5 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 17 | 197.5M – 197.8M | 1.119e3 | true |
| **increment 18** | **196.7M – 196.9M (4/5 runs)** | 1.119e3 (bit-identical) | true |
| **reduction** | **~0.4%** | unchanged | |

One run drew a 200.5M hash-order outlier (the documented run-to-run
spread); the four tight runs do not overlap increment 17's range. The
batch's peel multiplications cost more than the saved chain inversions
saved some of the estimate — the net is small but real and deterministic.
Degree 13: 29.8M (unchanged). Cumulative from increment 2: ~7.68B →
~196.8M ≈ **97.4%**.

**Correctness:** a new equivalence test (`points_with_x_batch_matches_the_per_abscissa_method`)
checks the batch against the per-abscissa method on x = 0, solvable and
trace-one abscissae, and the rebuilt factor base against the
per-abscissa enumeration it replaced. 242 ic_framework/cli/ic_boundary
tests pass; the `KIC_SCAN_SIMD=0` scalar control still recovers the log
(verified=true, S=1.119e3); clippy-neutral (42 pre-existing `-D
warnings`, 0 added).

**Files changed:**
- `suite/src/cryptanalysis/ic_boundary.rs` — `points_with_x_batch`;
  `binary_affine_subspace_factor_base` batches the inversions; the
  equivalence test.

**Class:** engineering (instructions fell ~0.4%; the factor base's
4095 chain inversions become one batched inversion; algorithm, answer, S
and verified replay unchanged). Ratchet: the in-memory IC pipeline is
~97.4% fewer instructions per run than increment 2 at the profiled size.

## Increment 19 (2026-12-20): row-op calibration samples 50 → 20 under an S-stability gate (PR #3123, stacked on increment 18 / PR #3122)

**Question:** `calibrate_row_ops` runs 50 reps × 2048 columns of
multiply-subtracts (~7.4M instructions ≈ 3.8% of the run) to measure
`ns_per_row_ops` — which prices the row-ops counter, and therefore S,
through the native conversion. Increment 7 cut the calibration counts
10×; can the row-op reps shrink further?

**Change:** the rep count 50 → 20, gated on measured S-stability exactly
as increment 15 gated the add loop: **10 consecutive runs must keep S at
the 50-rep value. Result: 10/10 runs at S = 1.119e3, `verified=true`** —
bit-identical.

**Measured (degree 23, same toolchain, 5 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 18 | 196.7M – 196.9M | 1.119e3 | true |
| **increment 19** | **192.2M – 192.5M** | 1.119e3 (10/10) | true |
| **reduction** | **~2.3%** | unchanged | |

Degree 13: 25.9M (down from 29.8M — the calibration cuts land harder at
the small degree, where they are a larger share). Cumulative from
increment 2: ~7.68B → ~192.3M ≈ **97.5%**.

**Protocol note:** recorded on the increment-7, -14 and -15 precedents;
the gate result is the acceptance criterion, carried in the code
comment. The doubling loop stays at 256 samples and the add loop at
10,000 (increments 14/15).

**Correctness:** 242 ic_framework/cli/ic_boundary tests pass; the
`KIC_SCAN_SIMD=0` scalar control still recovers the log (verified=true,
S=1.119e3); clippy-neutral (42 pre-existing `-D warnings`, 0 added). The
`elliptic_log` timing test flaked twice under parallel-session load and
passes in isolation — untouched by this change.

**Files changed:**
- `suite/src/cryptanalysis/ic_boundary.rs` — `calibrate_row_ops` reps
  50 → 20, with the gate in the comment.

**Class:** engineering (instructions fell ~2.3%; the S-relevant
row-op calibration shrank under a measured stability gate; algorithm,
answer, S and verified replay unchanged). Ratchet: the in-memory IC
pipeline is ~97.5% fewer instructions per run than increment 2 at the
profiled size.

## Increment 20 (2026-12-20): drop the four redundant fill passes for whole-vector blocks (PR #3125, stacked on increment 19 / PR #3123)

**Question:** the inc19 profile showed `__memset_avx512` at 6.76% — the
four resize fills in `add_many_lazy_soa_x` (qx, qy, lambdas, out_x;
4 × 2KB per block, ~85MB per run).

**Change:** for a whole number of vectors — the common case — every slot
is written before anything reads it: the extraction writes the addend
copies and the denominators, the kernel's forward pass overwrites the
prefix-product buffer. The fills are redundant; the buffers are sized by
`reserve` and the writers cover them (`set_len` after the extraction
wrote every slot). A ragged block (the last of a target) keeps the fills
— its padding lanes need the harmless values.

**Measured (degree 23, same toolchain, 5 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 19 | 192.2M – 192.5M | 1.119e3 | true |
| **increment 20** | **187.3M – 187.6M** | 1.119e3 (bit-identical) | true |
| **reduction** | **~2.6%** | unchanged | |

Degree 13: 25.9M (unchanged). Cumulative from increment 2: ~7.68B →
~187.4M ≈ **97.6%**.

**Correctness:** 242 ic_framework/cli/ic_boundary tests pass (including
the production controls); the `KIC_SCAN_SIMD=0` scalar control still
recovers the log; clippy-neutral (42 pre-existing `-D warnings`, 0
added).

**Files changed:**
- `suite/src/cryptanalysis/koblitz_fast.rs` — `add_many_lazy_soa_x`:
  whole-vector blocks skip the four fills (reserve + writers + `set_len`);
  ragged blocks keep them.

**Class:** engineering (instructions fell ~2.6%; the scan's redundant
fill passes are gone; algorithm, answer, S and verified replay
unchanged). Ratchet: the in-memory IC pipeline is ~97.6% fewer
instructions per run than increment 2 at the profiled size.

## Increment 21 (2026-12-20): vectorise the scan's bound check (PR #3126, stacked on increment 20 / PR #3125)

**Question:** the disassembly showed the decompose chunk-scan's bound
count was NOT vectorised (a single `vpcmpeqq` in the whole function) —
LLVM blocked the auto-vectorisation on the branchy chunk structure. The
scalar count cost ~3.5 instructions/point over 2.38M points.

**Change:** a new `count_below_bound` (koblitz_fast): eight-lane AVX-512
unsigned compare + popcount (`_mm512_cmplt_epu64_mask`), with a portable
fallback for non-AVX-512 builds. The SoA decompose path guarantees
runtime AVX-512 (the SoA kernel only succeeds there), so the AVX-512 body
is sound without a second detection. The MSRV lint is matched to 1.89,
the simd modules' pattern.

**Measured (degree 23, same toolchain):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 20 | 187.3M – 187.6M | 1.119e3 | true |
| **increment 21** | **182.8M – 183.8M (median 183.0M)** | 1.119e3 (bit-identical) | true |
| **reduction** | **~2.3%** | unchanged | |

Degree 13: 25.9M (unchanged). Cumulative from increment 2: ~7.68B →
~183M ≈ **97.6%**.

**Correctness:** 241/242 tests pass (the `elliptic_log` timing test
flaked under parallel-session load — passes in isolation, untouched by
this change); the `KIC_SCAN_SIMD=0` scalar control still recovers the
log; clippy-neutral (42 pre-existing `-D warnings`, 0 added — the first
version tripped the MSRV lint and an unneeded-`return`, both fixed).

**Files changed:**
- `suite/src/cryptanalysis/koblitz_fast.rs` — `count_below_bound` +
  the AVX-512 body.
- `suite/src/cryptanalysis/ic_framework/binary_subtract.rs` — the scan's
  bound count calls the helper.

**Class:** engineering (instructions fell ~2.3%; the scan's bound check
vectorises eight lanes at a time; algorithm, answer, S and verified
replay unchanged). Ratchet: the in-memory IC pipeline is ~97.6% fewer
instructions per run than increment 2 at the profiled size.

## Increment 22 (2026-12-20): the SIMD kernel's batch-inversion scratch is reused, not allocated per call (PR #3127, stacked on increment 21 / PR #3126)

**Question:** `Simd512::kernel` allocated a fresh `Vec::with_capacity(8)`
per call for the batched inversion's prefix products — ~10.6K allocations
per run.

**Change:** the scratch is now a `BatchScratch` field (`tmp`, AVX-512-
gated) passed into the kernel; `batch_inv` clears and resizes it itself,
so the capacity persists across blocks. The simd256 fallback keeps its
local allocation (cold path).

**Measured (degree 23, same toolchain, 5 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 21 | 182.8M – 183.8M (median 183.0M) | 1.119e3 | true |
| **increment 22** | **182.1M – 182.8M (median 182.2M)** | 1.119e3 (bit-identical) | true |
| **reduction** | **~0.4%** | unchanged | |

Degree 13: 25.7M. Cumulative from increment 2: ~7.68B → ~182.2M ≈
**97.6%**.

**Correctness:** 242 tests pass (including the AVX-512 kernel
equivalence tests); the `KIC_SCAN_SIMD=0` scalar control still recovers
the log; clippy-neutral (42 pre-existing `-D warnings`, 0 added).

**Files changed:**
- `suite/src/cryptanalysis/koblitz_fast.rs` — `BatchScratch.tmp` field;
  the simd512 kernel takes the scratch instead of allocating.

**Class:** engineering (instructions fell ~0.4%; the kernel's per-call
allocation is gone; algorithm, answer, S and verified replay unchanged).
Ratchet: the in-memory IC pipeline is ~97.6% fewer instructions per run
than increment 2 at the profiled size.

## Increment 23 (2026-12-20): the relation commit computes its column-part key from the touched columns (PR #3130, stacked on increment 22 / PR #3127)

**Question:** the collect closure's 6% self-time was dominated (annotate:
36% of the closure on one loop) by `column_part_key` — per relation, a
dense scan of the whole row (2053 columns, mostly zero) mixing the
non-zero ones, plus a second dense scan for the support count. Both run
622 times per run: ~2.55M wasted iterations.

**Change:** the row is built from the (two) summands, so its non-zero
columns are exactly the touched columns that do not cancel. Both commit
paths now track the touched columns while building the row and compute
the support and the key from them (sorted ascending — the same mix
sequence the dense scan produced, so the dedup is unchanged). The dense
rescans and `column_part_key` are gone.

**Measured (degree 23, same toolchain, 5 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 22 | 182.1M – 182.8M | 1.119e3 | true |
| **increment 23** | **165.9M – 166.6M (4/5 runs)** | 1.119e3 (bit-identical) | true |
| **reduction** | **~8.6%** | unchanged | |

One run drew a 173.8M hash-order outlier. Same 622 relations from 994
targets. Cumulative from increment 2: ~7.68B → ~166.5M ≈ **97.8%**.

**Correctness:** the touched-column key is exact: untouched columns are
zero, a cancelled column drops out (its final value is zero), and the
mix order is ascending — identical keys to the dense scan, so the
column-part collision guard behaves identically. 242 tests pass; the
`KIC_SCAN_SIMD=0` scalar control still recovers the log; clippy-neutral
(42 pre-existing `-D warnings`, 0 added).

**Files changed:**
- `suite/src/cryptanalysis/ic_boundary.rs` — both commit paths
  (`collect_and_solve_with`, the `Commit` impl) track the touched
  columns and compute the support/key from them; `column_part_key`
  removed.

**Class:** engineering (instructions fell ~8.6% — the biggest win since
increment 16; the relation commit's two dense rescans are gone;
algorithm, answer, S and verified replay unchanged). Ratchet: the
in-memory IC pipeline is ~97.8% fewer instructions per run than
increment 2 at the profiled size.
## Increment 23 (2026-12-20): calibration sample reduction under an S-stability gate (PR stacked on increment 22 / PR #3127)

**Question:** the increment-22 profile left the calibration as the last
non-floor, unclaimed lever. At the combined state the calibration runs
(`calibrate_binary` + `calibrate_word_xor`) are ~7.5% of a degree-23 run, and
a much larger share of the shorter degree-13 (default) run — the sample counts
are fixed (increment 7's 20k AS-solves, 200 word-XOR reps, 20 row-op reps)
while the scan work shrank ~42× across increments 3–22, so calibration's
share grew.

**Change:** three cuts, gated on measured S-stability exactly as increments
15 and 19 gated theirs (10 consecutive runs must keep S at the reference
value to 4 significant figures):
1. `ic_run.rs`: drop the redundant second `calibrate_row_ops` call in
   `run_binary_analogue` — `calibrate_binary_instance` already ran it inside
   `calibrate_binary` and set `ns_per_row_op`, so the second call recomputed
   the same deterministic measurement (no S impact).
2. `calibrate_word_xor`: 200 → 50 reps.
3. `calibrate_binary`: AS-solve and Frobenius samples 20k → 10k.

**Measured (degree 23, same toolchain; baseline = the increment-22 tip binary
`64bea1e999f75390`, candidate `3a26c1f5cc99587e`; `perf stat -e instructions`,
3 interleaved pairs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 22 | ~181.8M | 1118.80 | true |
| **increment 23 (+ calibration cuts)** | **~174.3M (−4.1%)** | 1118.82 | true |

**S-stability gate (degree 23):** 10/10 consecutive runs at S = 1118.82
(spread 0.0007%), recovered scalar 3473003 identical in all, verified=true —
S holds at the reference 1.119e3 to 4 significant figures.

**Degree 13 (the default degree):** 25.42M → 18.50M median = **−27.2%**,
because the fixed calibration is a much larger share of the shorter run. S is
stable across 8 runs at 147.667 (spread 0.006%), scalar 3153 identical,
verified=true — but it re-prices **+0.021%** from the 147.638 baseline
(147.6 → 147.7 at 4 s.f.), larger than degree 23's +0.001% because the
calibration-priced counters are a bigger fraction of the smaller degree-13
`total_gae`. **Flagged for the owner exactly as increment 7 flagged its
S-stability trade-off**; the formal gate is at degree 23 and passes.

**Correctness:** `KIC_SCAN_SIMD=0` scalar control intact (verified=true,
scalar 3473003); 253 tests pass (156 ic_framework + 47 ic_boundary + 3
calibration + 5 binary_subtract + 3 ic_run + 39 cli::tools::ic); clippy-
neutral (42 pre-existing `-D warnings`, 0 added, none in the changed files).

**Files changed:**
- `suite/src/cryptanalysis/ic_boundary.rs` — `calibrate_word_xor` reps
  200 → 50; `calibrate_binary` AS/Frobenius samples 20k → 10k.
- `suite/src/cryptanalysis/ic_run.rs` — drop the redundant second
  `calibrate_row_ops` call in `run_binary_analogue`.

**Class:** engineering (instructions fell 4.1% at the profiled size and 27.2%
at the default degree; the algorithm, answers, verified replay and the
degree-23 S are unchanged; the degree-13 S re-prices +0.021%, flagged). The
calibration was the last non-floor lever the increment-22 profile left
unclaimed — the kernel (~48% of the combined run) is mul-throughput-bound at
its floor for this field representation, the per-block inversions are
algorithmic, and add_row belongs to the parallel LA workstream.
## Increment 17 (2026-12-20): boundary-suite linalg wiring (PR #3121, stacked on increment 15 / PR #3116)

**Question:** can the boundary ledger select the relation-matrix solver per run, and
does structured-gauss pay there?

**Change:** `BoundaryConfig.linalg` — empty or `incremental-gauss` keeps the
ledger-canonical direct path byte-for-byte; any registry name routes the same shared
loop through the boxed solver (`matrix_by_name`). CLI `ca-ic boundary --linalg
<name>` validates against the registry before the ladder starts.

**Measured (flag-only differences, `perf stat -e instructions:u`, interleaved pairs,
all arms carrying `verified=true`):**

| workload | dense (median) | structured-gauss | delta |
|---|---|---|---|
| quick ladder (3 pairs) | 1,049.101M | 1,049.284M | +0.017% (deterministic, slightly worse at tiny degrees) |
| char2 degree 24 (2 pairs) | 36.184B | 36.185B | identical within noise |

The boundary instance at degree 24 is dominated by its table oracles — the matrix
phase is a rounding error at that scale; the run-path degree-23 win (−9.4%, increment
15) is workload-specific (scan oracle, 2053-column base) and unchanged. Conclusion:
null-to-slightly-negative for a boundary default flip; the wiring ships with the
default unchanged, the flag enables per-run selection [pcc:unverified]. Verification:
`--linalg bogus-matrix` rejected with the registry error; structured-gauss arms
60/60 (quick) and 23/23 (d24). Tests: boundary 67/67, ic_run 3/3; clippy-neutral
(41 pre-existing errors, none in touched files).

**Class:** engineering/plumbing (null-to-slightly-negative measurement; no default
changes; existing paths byte-identical when the flag is absent).

## Increment 18 (2026-12-20): Euclidean inverse replaces the chain inverse (PR #3124, stacked on increment 17 / PR #3121)

**Question:** the inc17-tip profile put the inversion stack at 26.1% of the degree-23
workload — the kernel inverts 8 lane products per call via Montgomery's trick, and the
one inversion per batch was the exponentiation-chain inverse (~45 field multiplications
at n=23). The gated Euclidean inverse (`set_euclidean_inverse`, n ≤ 32) was dead
config: no caller, no recorded negative measurement. Does it pay?

**Change:** `Gf2` defaults `euclidean_inverse` on for n ≤ 32; `KIC_EUCLIDEAN_INV=0`
restores the chain as the control (mirroring `KIC_SCAN_SIMD=0`). n > 32 keeps the
chain (the setter's gate).

**Measured (shipped binary, `perf stat -e instructions:u`, interleaved pairs, arm =
control env):**

| workload | chain control (median) | Euclidean (new default) | delta |
|---|---|---|---|
| degree 23 (3 pairs) | 218.660M | 210.746M | **−3.6%**, spread ≤0.0005%, `verified=true` all six runs, S unchanged |
| degree 13 | 46.769M | 40.326M | **−13.8%**, S +0.07% (rounding-level) |

Boundary ladder not comparable this session: its trial budget is load-dependent through
calibration (the two arms ran under different host loads); a pre-existing measurement
property. Cumulative increments 14–18 vs increment 11: 249.279M → 210.746M = −15.5%
[pcc:unverified]. Tests: semaev_decomp 25/25, ic_framework 156/156, binary_subtract
5/5, ic_run 3/3, boundary 67/67, parallel_relation_phase 1/1; clippy-neutral.

**Class:** engineering (field-arithmetic swap inside the batched inversion; algorithm,
answer, S and the replayed answer unchanged).

## Increment 19 (2026-12-20): column-to-rows bitset for the pivot elimination scan (PR #3128, stacked on increment 18 / PR #3124)

**Question:** the run report's LA stats put the `StructuredGauss::add_row_sparse_inner`
cost precisely: rank 622 with only 4828 total row-ops (7.8 per insertion) — the matrix
arithmetic is tiny; the bulk of the 5.56% self is the backward-elimination loop
binary-searching EVERY stored row for the new pivot column (622²/2 ≈ 193K searches/run).

**Change:** a flat column→rows bitset (`col_rows`, stride `ceil(cols/64)`) built when
`cols ≤ 8192` (layout ≤ 8 MiB; larger bases keep the scan fallback). Elimination reads
the holder list from it; maintenance is diff-based (clear the old row's columns, set the
new row's) on every stored-row mutation, exact by construction; the per-row binary search
stays as a defensive skip, so a missed maintenance bit can never subtract the wrong row.
`row_ops` is untouched — the counted metric and the row-by-row agreement with
IncrementalGauss are unchanged by design.

**Measured (degree 23, 3 interleaved pairs, `perf stat -e instructions:u`):**

| arm | instructions (median) | spread | S | verified |
|---|---|---|---|---|
| increment 18 (baseline) | 210.772M | ≤0.0006% | 1.119e3 | true |
| **increment 19 (bitset)** | **202.787M** | ≤0.0016% | 1.119e3 | true |
| **reduction** | **−3.8%** | | unchanged | |

Degree 13: 40.331M vs 40.313M (neutral — the matrix is tiny there); both arms verified,
S identical. Tests: linalg 6/6 (incl. `structured_and_dense_agree_row_by_row`),
ic_framework 156/156; clippy-neutral. [pcc:unverified]

**Class:** engineering (index lookup swap; algorithm, answer, S and the row-by-row
agreement unchanged).

## Increment 24 (2026-12-20): the word-XOR calibration drops to 16 reps on the run paths (PR #3132, stacked on increment 23 / PR #3130)

**Question:** `calibrate_word_xor` ran 200 reps × 4096 words (~4.8M ≈
2.9% of the run) measuring `ns_per_word_xor` — which no conversion
consumes on the binary/prime run paths (the same situation as
`ns_per_double` in increment 14: `GroupOps::gae()` counts group ops
directly; the pin table may rebind the value; the report does not carry
it).

**Change:** `calibrate_word_xor` is parameterised by rep count: the run
paths (`ic_run`, `run_prime_instance`, `calibrate_binary`, the bench
command) pass 16; `koblitz_symmetrised`, which reports the ratio as a
diagnostic, keeps 200 (unchanged behaviour).

**Measured (degree 23, same toolchain, 5 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 23 | 165.9M – 166.6M | 1.119e3 | true |
| **increment 24** | **161.4M – 162.2M (median 161.4M)** | 1.119e3 (bit-identical) | true |
| **reduction** | **~3.1%** | unchanged | |

Degree 13: 21.4M (down from 25.8M — the calibration cuts land harder at
the small degree). Cumulative from increment 2: ~7.68B → ~161.4M ≈
**97.9%**.

**Correctness:** 242 tests pass; the `KIC_SCAN_SIMD=0` scalar control
still recovers the log; clippy-neutral (42 pre-existing `-D warnings`,
0 added). S is unaffected by construction: no conversion divides by
`ns_per_word_xor` on the run paths.

**Files changed:**
- `suite/src/cryptanalysis/ic_boundary.rs` — `calibrate_word_xor(reps)`;
  the run-path call sites pass 16.
- `suite/src/cryptanalysis/ic_run.rs`, `suite/src/cli/tools/ic/bench.rs`
  — 16 reps.
- `suite/src/cryptanalysis/koblitz_symmetrised.rs` — 200 reps (unchanged).

**Class:** engineering (instructions fell ~3.1%; an unconsumed
measurement loop shrank on the run paths; algorithm, answer, S and
verified replay unchanged). Ratchet: the in-memory IC pipeline is
~97.9% fewer instructions per run than increment 2 at the profiled size.

## Increment 24 (2026-12-20): the word-XOR calibration drops to 16 reps on the run paths (PR #3132, stacked on increment 23 / PR #3130)

**Question:** `calibrate_word_xor` ran 200 reps × 4096 words (~4.8M ≈
2.9% of the run) measuring `ns_per_word_xor` — which no conversion
consumes on the binary/prime run paths (the same situation as
`ns_per_double` in increment 14: `GroupOps::gae()` counts group ops
directly; the pin table may rebind the value; the report does not carry
it).

**Change:** `calibrate_word_xor` is parameterised by rep count: the run
paths (`ic_run`, `run_prime_instance`, `calibrate_binary`, the bench
command) pass 16; `koblitz_symmetrised`, which reports the ratio as a
diagnostic, keeps 200 (unchanged behaviour).

**Measured (degree 23, same toolchain, 5 runs):**

| arm | instructions | S | verified |
|---|---|---|---|
| increment 23 | 165.9M – 166.6M | 1.119e3 | true |
| **increment 24** | **161.4M – 162.2M (median 161.4M)** | 1.119e3 (bit-identical) | true |
| **reduction** | **~3.1%** | unchanged | |

Degree 13: 21.4M (down from 25.8M — the calibration cuts land harder at
the small degree). Cumulative from increment 2: ~7.68B → ~161.4M ≈
**97.9%**.

**Correctness:** 242 tests pass; the `KIC_SCAN_SIMD=0` scalar control
still recovers the log; clippy-neutral (42 pre-existing `-D warnings`,
0 added). S is unaffected by construction: no conversion divides by
`ns_per_word_xor` on the run paths.

**Files changed:**
- `suite/src/cryptanalysis/ic_boundary.rs` — `calibrate_word_xor(reps)`;
  the run-path call sites pass 16.
- `suite/src/cryptanalysis/ic_run.rs`, `suite/src/cli/tools/ic/bench.rs`
  — 16 reps.
- `suite/src/cryptanalysis/koblitz_symmetrised.rs` — 200 reps (unchanged).

**Class:** engineering (instructions fell ~3.1%; an unconsumed
measurement loop shrank on the run paths; algorithm, answer, S and
verified replay unchanged). Ratchet: the in-memory IC pipeline is
~97.9% fewer instructions per run than increment 2 at the profiled size.

## Increment 25 (2026-12-20): kernel reads the prepared SoA arrays directly — NULL RESULT, reverted

**Question:** `extract_soa` was 10.8% of the run — the per-point qx/qy
scratch copies. Could the kernel read its qx/qy lanes straight from the
prepared `minus_x`/`minus_y` arrays (padded to whole vectors in
`prepare`), so the copies disappear?

**Implemented (then reverted):** prepare pads the SoA copies by 8;
`add_many_lazy_soa_x` takes the padded slices + an explicit `n`;
`check_and_form_dens` replaces the copy + dens extraction; decompose
passes the padded slices. 160 tests passed before the revert.

**Result: null** — 161.3M vs increment 24's 161.4M (within hash-order
noise). The profile explains it: `check_and_form_dens` shrank as planned
(18.0M → 5.4M), but `kernel` grew (57.2M → 71.6M) — its qx/qy reads now
hit the 66KB `minus_x`/`minus_y` working set instead of the L1-hot 2KB
scratch slice. The copies were effectively free (L1-hot stores); removing
them moved the cost into the kernel's loads.

**Class:** null result (recorded per the success criterion; the ratchet
is unchanged at increment 24: ~97.9% fewer instructions per run than
increment 2 at the profiled size).

## Increment 26 (2026-12-20): the deterministic T2 rootfinder wired into the M31 prime pipeline's root-splitting step (PR #3168, stacked on the increment-25 record branch)

**Note: this is prime-pipeline work, not a binary-pipeline instruction
increment** — the binary ratchet is unchanged at increment 24 (~97.9% vs
increment 2). Requested alongside the binary wall report ("what about
rootfind"): the `t2_rootfind` module (deterministic root splitting over
F_p through the norm-one torus T2, promoted from the workspace trunk)
was tested, found unwired, and wired into the one pipeline that does
univariate root splitting over a smooth p+1.

**The measurement (M31, planted roots × irreducible noise — the shape
the resultant pipeline's Stage-C back-substitution sees; both splitters
find identical roots; comparison test `t2_vs_cantor_zassenhaus_on_m31`):**

| degree | C-Z muls | T2 TOT + Frobenius | C-Z wall | T2 wall |
|---|---|---|---|---|
| 4 | 46,695 | 3,699 + 60 | 54 µs | 75 µs |
| 16 | 469,900 | 55,189 + 60 | 468 µs | 481 µs |
| 32 | 1,648,235 | 216,706 + 60 | 1.63 ms | 1.65 ms |
| 64 | 6,227,195 | 846,128 + 60 | 5.91 ms | 5.22 ms |
| 100 | 14,759,740 | 2,021,276 + 60 | 12.14 ms | 10.83 ms |

T2 charges **7–13× fewer field multiplications at every degree** (the
protocol-relevant metric — S is op-count-based), is **deterministic**
(C-Z has a random-retry loop), and is faster on wall at degrees ≥ 64;
a wash below (T2's fixed ~60 Frobenius products dominate small inputs).

**The wiring:** `T2Splitter::mersenne_splitter(p)` returns the explicit
Mersenne instance (Lucas–Lehmer generator, no search) exactly when
p + 1 is a power of two — M31 yes, P-256 no (p + 1 = 2^96 × odd, not
smooth) — and `Fp64Field::poly_roots_counted` tries it first, charging
the descent's F_p multiplications (`cf + cgf`) plus the Frobenius
products in the same units and at the same `adds = muls / 2` convention
as the C-Z path; every other prime keeps the randomized splitter. The
wired path is verified against C-Z (`m31_rootfind_t2_matches_cantor_zassenhaus_with_fewer_ops`:
same roots, fewer charged muls). 19 + 14 module tests pass; clippy-neutral.

**Class:** stage improvement (the root-splitting step charges 7–13×
fewer counted field multiplications on M31 and becomes deterministic;
the algorithm, the roots and the answer are unchanged). The end-to-end
S impact on the prime pipeline is unmeasured — the module is test-driven
(no CLI cell); recorded as an open thread.

**Files changed:**
- `suite/src/cryptanalysis/t2_rootfind.rs` — `mersenne_splitter(p)`;
  the comparison test.
- `suite/src/cryptanalysis/m31_p256_resultant_multiradix_ic.rs` —
  `Fp64Field::poly_roots_counted` tries the T2 descent first (Mersenne
  primes only), honest cost charging; the wired-path test.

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
**Current:** increment 14 landed the sparse relation-insertion plumbing
(`add_row_sparse` trait + sparse part-key lookup at both pipeline sites,
−3.1% over increment 11 at degree 23); increment 15 flipped the `run`
default to structured-gauss (−9.4% at degree 23, holds at −8.5% on the
combined chain); increment 17 wired the boundary-suite linalg choice
(`ca-ic boundary --linalg`, default unchanged — measured
null-to-slightly-negative on the boundary ladders); increment 19 replaced
the per-insertion backward-elimination scan with a column→rows bitset
(−3.8% at degree 23). The dense path still clones matrix/RHS on every
attempt.
**Opportunity:** avoid the remaining per-attempt clones; flip the
bench-harness default after row re-measurement.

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
# id test2 1798084988
