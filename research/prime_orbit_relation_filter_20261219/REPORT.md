# Prime-field ECDLP index-calculus relation finding: lead review and measured cyclic-index improvement

Standing: all empirical values are shared-host exploratory `[pcc:unverified]` measurements on public
synthetic toy curves. No sub-rho algorithm, changed complexity exponent, deployed-target result, or
qualified isolated wall-time claim is made.

## Result

The landed source change removes variable integer division from the full two-decomposition orbit
sweep. `suite/src/cryptanalysis/prime_orbit_index_calculus.rs:1184` defines the guarded rotation;
`:1237` uses it in place of `(rep_off + start + i) % m`.

For `m > 0`, `rep_off < m`, and a block inside the base, `j = rep_off + start + i < 2m`, so
`j mod m = j` when `j < m` and `j-m` otherwise. The search order, field arithmetic, relation rows,
and charged operation counts are unchanged. `lean/CyclicIndex.lean` proves both the modulo identity
and the block bound; the build and axiom audit report only `propext` and `Quot.sound`. `[pcc:unverified]`

| Experiment | Cells / invocations | Candidate / baseline | 95% CI | Correctness | Decision |
|---|---:|---:|---:|---|---|
| Bloom filter, development | 36 / 432 | 1.028745 | [1.002958, 1.055196] | exact | negative; removed |
| Cyclic index, development | 18 / 216 | 0.926427 | [0.913239, 0.939804] | exact | direction separated; 10% gate missed |
| Cyclic index, fresh held-out | 18 / 216 | **0.918886** | **[0.909642, 0.928225]** | exact; 18/18 cells improve | **direction replicated** |

The held-out value is an **8.11% relation-stage wall-time reduction** against the frozen baseline.
Every held-out curve-kind geometric mean is below one: generic 0.919058, j0 0.917444, j1728
0.920158. Amendment 1's original geometric-mean ≤0.90 target was still missed, so that gate remains
**inconclusive**; Amendment 2's separately frozen direction-only replication passes. This is an
engineering stage improvement, not an end-to-end or counted-`S` improvement claim. `[pcc:unverified]`

Across the A/A, filter, development, and held-out panels, 900/900 formal invocations succeeded with
zero semantic mismatches, rejected relations, uncertified database logs, or target-recovery failures.
Every invocation independently recovered two planted targets. Ten additional replay invocations
matched their original rows on every non-timing field; three large-prime controls also matched.

![Measured relation-stage ratios](REPORT.svg)

## What the lab has already explored

The review covered `crypto`, `cryptanalysis`, `crypto-autoresearcher`, the 191-lead ECDLP atlas,
and the prime-field synthesis and successor reports. The shared research-kb executable/catalog was
unavailable, so the atlas and primary repository files are the sources checked; no novelty claim is
based on absence from search results.

| Family | Evidence and outcome |
|---|---|
| Enumeration, subtraction, MITM and k-sum tables | `LEAD-ICP-generic-table-decomposition`: exact and useful constants, but generic time/memory bounds apply. Higher arity alone is closed in this scope. |
| CPU root finding | `crypto:research/rootfind_runtime_reduce_20261210/README.md`: threaded v2 reports 1.87× full method and 3.21× relation phase on p31, with exact ledgers. This is the current engineering baseline family for practical follow-up. |
| GPU root finding | `crypto:research/rootfind_50x_20261204/README.md` cites A100 relation ratios 21.4–121.2× and full-method 2.5–43.5× on covered workloads, plus device pair-table and LA follow-ups. The frozen p31 `rootfind-gpu-batch-v1` 50× candidate still has no device result in the reviewed record. |
| PKM/Kummer/Dickson/isogeny towers | Solving degree grows. `prime_field_qrs_tower_split_20261213/REPORT.md` reports large solver-level constants but NNZ still grows per level; no exponent advantage or complete low-cost relation source. |
| Split-graph secants and Horner/resultant solvers | `prime_field_ic_workstream_synthesis_20261215/REPORT.md` and the m4 ratchet reports retain substantial component wins, but generic pair tables remain cheaper and full relation cost stays linear in group order in the measured lane. |
| SAT, SMT and CDCL(T) | Direct CDCL is closed in the reviewed synthesis; remaining work is encodings, proof logs and solver engineering. Solver speed alone does not establish cheaper independent relations. |
| Large-prime and correlated-target collection | `prime_field_large_prime_residual_20261214` found rank-per-op and LA-fill obstructions. Correlated matrix structure was flat except the later identified step-orbit linkage mechanism. |
| CM/automorphism folding, statistics and heights | Endomorphism folds are constant-factor on cyclic prime subgroups. Ordinary-base additive/multiplicative statistics and tested height/formal-group signals showed no usable smoothness leak. |
| Xedni, lifts, covers and isogeny transfer | Tested generic lift relations collapsed to aliases; transfer constructions carried higher costs or lacked a coordinate-only target interface. Reopening requires the specific non-alias/injective-map/cost gates in the primary reports. |
| Bloom negative filtering in this orbit collector | This task's v1: exact on every run but 2.87% slower overall, 3.5–8.0% slower in full decomposition. Retained as a negative result and removed from the net source change. |

## What is still missing, in priority order

1. **A fully charged p31 GPU relation run.** The current host has two sm_120 GPUs and CUDA 13.5.
   The discriminating experiment is the frozen `rootfind-gpu-batch-v1` p31 candidate with device
   table construction, cold copies, launches, CPU confirmation, incremental echelon LA and exact
   recovery, paired against the strongest CPU v2 and same-device rho. The `isogeny-labs/crypto`
   remote currently returns HTTP 403 "repository is disabled", so this task did not open a crypto
   implementation PR.
2. **The fixed non-oracle floor.** The quoted CPU v2 p31 row leaves preparation at 10.44 ms and LA
   at 3.45 ms beside 8.36 ms relations. A kernel-only cells/s number cannot move the complete solve
   unless these phases, context setup and transfers are charged.
3. **A genuinely sub-`B` algebraic oracle at arity at least four.** It must include misses, root
   extraction, witness verification, independent rank and final LA. Another presentation-only
   degree reduction does not answer this; the next lead must change the per-query growth law.
4. **An output-sensitive locator that avoids the quadratic pair predicate.** `Report_T` product-tree
   work is exact but still quadratic; the six-term successor needs an implicit common-root or
   quotient-algebra operator and must pass the signed miss controls.
5. **Higher-arity independent-rank evidence for split-graph methods.** A new arity-specific
   primitive is needed before extrapolating the two-/three-term component gains.

## Reproduction and evidence

- Baseline: `b9781cd06fb53f6873f9148eac4db22d05cee31d`; binary SHA-256
  `31c0d001009b8626ee8faa2ca4b5bada56de8b55988785cac31f88dfbf8eaba3`.
- Cyclic candidate: `a02698b5e83a147c655391a58fbb7a57ebe1567a`; binary SHA-256
  `fe6a74e0693faa58ee8f086d65324e2d58ea4139065ebf3a6d1b2b878a9c8791`.
- Build: `cd suite && cargo build --release --example prime_orbit_relation_filter`.
- Focused tests: `cargo test --release --lib prime_orbit_index_calculus` — 28/28 pass.
- Formal runner and analyzer: `run_pairs.py` and `analyze.py`; protocols and seed manifests are
  `PROTOCOL.md`, `SEEDS.json`, `AMENDMENT-1.md`, `SEEDS-V2.json`, `AMENDMENT-2.md`, and
  `SEEDS-V2-HELDOUT.json`.
- Benchmark records: `20261219T2216Z-prime-orbit-filter-aa`,
  `20261219T2218Z-prime-orbit-filter-panel`, `20261219T2232Z-prime-orbit-cyclic-index-dev`, and
  `20261219T2239Z-prime-orbit-cyclic-index-heldout`.
- Raw row SHA-256: A/A `58ea3f5b…c070`; filter `43c96581…9fef`; development
  `574f7553…e226a`; held-out `a02f818d…1413`. Content-addressed bytes are in
  `isogeny-labs/artifacts#11`; tracked `.artifacts.json` pointers name exact digests.

Hardware is in `HARDWARE.json`: AMD Threadripper PRO 9975WX, one NUMA node, CPU 16, Ubuntu 26.04.1,
rustc 1.100.1. Load average was about 85 on 64 hardware threads with no core reservation. Per-process
peak RSS and page placement were not captured; address space was capped at 4 GiB. S3 credentials
were unavailable, so the Git artifact store is the raw-data fallback. The exact standard clippy
command and output are retained in `CLIPPY.log`/`CLIPPY.exit`; the full gate has unrelated existing
warnings and is not represented as passing.

Primary sources checked include the atlas rows named above,
`research/prime_field_ic_workstream_synthesis_20261215/REPORT.md`,
`research/prime_field_relation_execution_20261210/INTEGRATED_REPORT.md`, and
`research/prime_field_open_leads_registry_20261217/INDEX.md`.
