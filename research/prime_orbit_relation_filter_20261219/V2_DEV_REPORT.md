# V2 development report — cyclic prime-orbit relation indexing

Standing: public synthetic toy curves, shared-host exploratory measurements, `[pcc:unverified]`.

Amendment 1 replaced `(rep_off + start + i) % m` by guarded subtraction, valid because every block
has `j < 2m`. The negative Bloom filter is absent from this candidate. Baseline `b9781cd06`;
candidate `a02698b5e`; binary hashes are in `data-v2-dev/manifest.json`.

The 18-cell full-decomposition development panel (generic/j0/j1728, 20/24 bits, seeds 11/29/47,
ABBA ×3) completed 216/216 invocations with zero semantic mismatches, rejected relations,
uncertified logs, or target failures. The per-cell pooled candidate/baseline ratio is **0.926427**
(95% CI [0.913239, 0.939804]); 17/18 cell medians improve. Subgroup geometric means are generic
0.942275, j0 0.917442, j1728 0.919765. `[pcc:unverified]`

![development ratios](V2_DEV_REPORT.svg)

The direction is separated from one, but the effect misses Amendment 1's required geometric mean
≤0.90. The development decision is therefore **inconclusive**, not a positive result. Amendment 2
freezes a fresh-seed replication of direction only; it preserves the original effect-gate verdict.
Rust tests pass 28/28. `lean/CyclicIndex.lean` proves the modulo identity and block bound with
standard axioms only. Hardware and timing limits are those in `HARDWARE.json` and `FILTER_REPORT.md`. `[pcc:unverified]`
Raw rows SHA-256 `574f7553515868c4af4d452e1a7fcb8b2d7de013aa06d0d4cd205f79e26e226a`.
