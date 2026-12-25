# Prime-field IC pipeline: wall-time phase map (tuning iteration 2)

Pure-speed tuning loop, iteration 2. Goal: find the hottest **non-baseline**
wall cost in the prime-field index-calculus pipeline and optimize it, holding
every integer cost count byte-identical and `verified` true.

**Outcome: no safe pure-speed headroom found at these scales; the engine is
left unchanged.** This directory lands the phase-breakdown diagnostic
(`phases.py` / `phase_capture.py` + `data/phase_breakdown.json`) so future
work targets the right place. The result is a map, not a speedup.

## Where the wall goes (secp256k1 analogue, seed 20260922, median of samples)

| config | factor_base | setup | **walk** | linalg | total | bound by |
|---|--:|--:|--:|--:|--:|---|
| mitm size256 bits20 | 0.08 ms | **2.25 ms** | 0.14 ms | 0.10 ms | 2.57 ms | **setup** (88%) |
| subtract size256 bits20 | 0.09 ms | ~0 | **19.9 ms** | 0.15 ms | 20.1 ms | **walk** (99%) |
| mitm size128 bits18 | 0.05 ms | **0.59 ms** | 0.11 ms | 0.04 ms | 0.77 ms | setup (77%) |
| subtract size128 bits18 | 0.05 ms | ~0 | **6.81 ms** | 0.05 ms | 6.95 ms | walk (98%) |

All runs verified. `factor_base` and `linalg` are minor everywhere.

## Why the two dominant costs resist pure-speed tuning

**`subtract` walk (walk-bound, ~99%).** `SubtractOracle::decompose`
(`ic_framework/plugins.rs`) is, by its own documentation, "the honest baseline
every table oracle is an improvement on": for each signed base point `P` it
tests whether `R − P ∈ F`, an O(|F|) scan with an early return on the first
hit. Its **counted group operations are its cost model** (GAE). Batching the
inversions of the `R − P_i` (the trick the mitm build already uses) would force
computing all |F| candidates even when an early hit exists, changing the
counted `adds`/`lookups` — i.e. breaking the integer-count fingerprint. So its
wall cannot be lowered without changing the accounting, which is out of scope
(and would be a relabelling, not an improvement).

**`mitm` setup (setup-bound, ~88%).** The pair-table build
(`ic_boundary/prime_batch.rs::build_prime_batched`). Iteration 1 showed this is
already near-optimal — Montgomery batch inversion, a tight single-word REDC, an
exactly-sized (`a·a+1` ≈ `a²` inserts) pair-witness map, the storage enum
hoisted out of the per-pair loop — and that removing the per-pair temp-buffer
round-trip (H1) is performance-neutral (within noise), fingerprint-identical.
See `benchmarks/20261209-prime-mitm-setup-tuning/`.

**The mitm probe walk** (`prime_probe_candidates`), the one optimized,
non-baseline path with potential slack, is already batched (one batched
inversion per target over all base abscissae, `from_mont` only on results) and
is a minor cost (~0.14 ms) at these scales.

## Avenue left on the shelf (needs a call; not pursued)

**Montgomery-form map keys** — skip the ~`a²` `from_mont` calls at build time
and `to_mont` the ~5× fewer probe queries instead. Estimated ~6–8 % of the mitm
setup, i.e. barely above the ~3 % run-to-run noise floor, and it changes the
key representation across `build_prime_batched`, both `PairTable::probe`
methods, `same_entries`, and `calibration_probe` (shared with the binary
`Wide` path). Under the repository's byte-identical-count / "sabotage is
assumed" discipline this needs an exhaustive audit of every lookup site for a
sub-noise, toy-path-only gain — judged poor risk/reward.

## Reproduce

```
cargo build --release --bin ca-icx        # from suite/
python3 benchmarks/20261209-prime-ic-phase-map/phase_capture.py \
        suite/target/release/ca-icx 12
```

## Direction this points

The prime-IC pipeline is already well tuned for wall time; its remaining
dominant cost is the **algorithmic baseline** (the O(|F|) subtract scan /
counted group-op model), not implementation slack. Further speedups over the
baseline therefore belong to the algorithmic / cost-model track (the project's
actual success criterion — beating index calculus, then rho), not to
micro-optimization of the current kernels.
