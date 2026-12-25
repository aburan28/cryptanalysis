# V1 report — Bloom-filtered prime-orbit relation lookup

Standing: public synthetic toy curves, shared-host exploratory measurements, `[pcc:unverified]`.
No exponent, sub-rho, deployed-curve, or qualified wall-time claim.

## Question and mechanism

Test whether the word-blocked Bloom negative filter used by crypto's newer rootfinder speeds up
`cryptanalysis`'s prime-orbit relation collector. The candidate inserts five bits per key into one
selected 64-bit filter word and retains exact hash lookup on every pass. Four base-lookup call sites
were routed through the helper. The mechanism changes no group arithmetic or search order.

## Frozen inputs and revisions

Protocol `PROTOCOL.md`, seeds `SEEDS.json`; baseline `b9781cd06fb53f6873f9148eac4db22d05cee31d`,
candidate `ddf193af4502304170ee85e10f3acfc4234a8295`.
Baseline binary SHA-256 `31c0d001009b8626ee8faa2ca4b5bada56de8b55988785cac31f88dfbf8eaba3`;
candidate `0834fbd8c55e09524bed90e1bf3422e96e3df8e5b564293c14c6461b68c157ff`.
A/A: 3 cells, 36 invocations. Panel: 36 cells (generic/j0/j1728, 20/24 bits, seeds 11/29/47,
full and large-prime collection), ABBA ×3, 432 invocations. Primary interval is factor-base
selection plus `solve_logs`; two target recoveries per invocation are separate.

## Correctness

All 468 A/A and panel invocations exited successfully. There were zero semantic mismatches,
rejected rows, uncertified database logs, or target-recovery failures. Database digests, relation
counts, operation ledgers, and recovered scalars agree in every pair. The additional baseline and
candidate replay agrees with the original first row on every non-timing field. Focused Rust tests:
28/28 passed, including exact/filter lookup controls. The full clippy gate is red on 41 unrelated
pre-existing warnings; none identifies the changed file.

## Measurements

- A/A candidate/baseline: 1.01989, 95% CI [0.92592, 1.12340], n=3 cells; median relation wall
  0.12636 s over 36 invocations. This wide interval reflects the loaded host.
- Filter panel per-cell pooled candidate/baseline: **1.028745**, 95% CI [1.002958, 1.055196],
  n=36; 13/36 cell medians below one. Decision under the frozen gate: **negative-for-this-protocol**.
- All-invocation median relation wall: baseline 14.870 ms, candidate 15.994 ms (216 each).
- Full-decomposition subgroup geometric means: generic 1.03482, j0 1.08045, j1728 1.07013.
- Large-prime subgroup geometric means: generic 0.99062, j0 0.99840, j1728 1.00169.

![V1 subgroup ratios](FILTER_REPORT.svg)

## Interpretation and next action

The filter is exact but its hashing overhead exceeds the avoided lookups in the full collector;
large-prime collection is approximately neutral. The candidate is not promoted. Amendment 1 tests
a different hotspot: variable integer modulo in the full sweep's cyclic representative index.
V1 seeds are development-only for that successor; fresh seeds are reserved if it advances.

## Hardware, raw evidence, and limits

`HARDWARE.json`: AMD Threadripper PRO 9975WX, one NUMA node, CPU 16 (SMT sibling 48), Ubuntu
26.04.1, rustc 1.100.1. Load average about 85 on 64 hardware threads; no core reservation, so all
ratios are exploratory. Per-process peak RSS and page placement were not captured; the runner caps
address space at 4 GiB. Commands and raw rows are in `data-aa/` and `data-panel/` with manifests.
Raw SHA-256: A/A rows `58ea3f5b98fdb385385308fdb81fca83c6f1dccd23c110309b6d1ce99e25c070`;
panel rows `43c965810f9d3d719e6ce23406c4564f5adf82a27d25d045600ef20395aa9fef`.
S3 credentials are unavailable; raw files use the lab artifact-store fallback and tracked pointers.

Benchmark records: `20261219T2216Z-prime-orbit-filter-aa` and
`20261219T2218Z-prime-orbit-filter-panel`. Sources checked: local ECDLP lead atlas rows
`LEAD-ICP-prime-ic-constant-engineering`, `LEAD-ICE-gpu-rootfind-oracle`, crypto
`rootfind_floor.rs` and `rootfind_runtime_reduce_20261210/README.md`. The research-kb executable
and catalog were unavailable; no novelty claim is made.
