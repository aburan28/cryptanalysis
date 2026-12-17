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

## Next Optimization Targets

Based on the benchmark output ("Speedup is limited by memory bandwidth and serial batch inversion") and code analysis:

### 1. Batch Inversion Optimization
**Current:** Uses 4 lanes in `batch_inv_body`. Tried 8 lanes but was slower.
**Opportunity:** Investigate if the lane count can be tuned per field size or if the algorithm can be restructured.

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

- **Branch:** `optimize/ecc2k130-ic-perpetuity-20261209`
- **PR:** #2575 (open)
- **Commits:** 4 commits with parallel decomposition implementation and benchmarks
- **Tests:** All passing
- **Benchmark:** Confirms 3.3-13.4x speedup on decomposition

## Next Steps

1. Profile the full IC pipeline to identify the next bottleneck
2. Implement targeted optimization based on profiling results
3. Measure improvement with bench records
4. Continue iterating on optimizations
