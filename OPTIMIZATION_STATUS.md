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
