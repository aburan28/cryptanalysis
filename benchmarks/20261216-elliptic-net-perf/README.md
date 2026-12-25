# 20261216-elliptic-net-perf

Bench record `benchmarks/records/20261216T2238Z-elliptic-net-perf.json`.
Study: `ecdlp-ideas/elliptic-net-performance-20261216/` (PROTOCOL.md with two
dated pre-outcome amendments, RUN_MANIFEST.md, seeds.json, results/, metrics.json,
TABLES.md, REPORT.md, replay/REPLAY.json).

What this measures: the **cost of the lab's own elliptic-net instruments**, per
unit and per complete solve, against the matched `ca-ic rho` negation walk at the
same group orders. Arm A is `zhang_sphere_sum` driven by `zhang_stage_a`
unchanged (brute-force sphere search); arm R is the native counted rho ladder;
arm B is `eds_residue` through the new `suite/examples/eds_cost.rs` timing
harness.

Headline, all `[pcc:unverified]`: fast per unit, enumerative per solve. One
support-weight evaluation costs 23–94 µs (prime) / 248–609 µs (GF(2^m)); one EDS
term 3.7 µs. Search wall time grows as `N^{1.10 ± 0.16}` (prime, 12 cells) and
`N^{1.03 ± 0.02}` (binary, 6 cells). On the one exactly matched instance —
`K_1/GF(2^17)`, `r = 65 587` — the sphere search takes 110.9 s against the
matched rho's 0.035 ms, a factor 3.1 × 10⁶, reported as the distance remaining.

What it does **not** measure: the cost of Zhang's algorithm (the sums are
enumerated here and the evaluator of §§5–10 exists in no repository in the lab),
and it ranks nothing — the AGENTS.md §5a GAE band does not hold an order across
0 / 0.1 / 1 GAE, so no cross-method ranking is claimed. No IC leaderboard row, no
improvement over any baseline `[pcc:unverified]`.

Controls: positive (order and logarithm recovered on all 20 arm-A cells),
negative (the shifted-table control returned no logarithm on every sphere cell),
A/A (second seed; exponent moves by 0.0026 in `e_C` and 0.0219 in `e_W` over the
sizes it covers) and replay (one instance of each arm re-run from the manifest,
field-for-field identical once wall-clock keys are removed, zero differences).

Host: one Claude Code cloud container, Intel Xeon @ 2.30 GHz, 4 CPUs, shared
tenancy, no `perf` counters, no isolation tier. Blockers recorded in REPORT.md §7.

| file | what |
|---|---|
| `../../ecdlp-ideas/elliptic-net-performance-20261216/report.pdf` | the inspected 4-page report. One copy only: at 207 KB it is over the artifact-store size policy (`docs/artifacts.md`) and this runtime has no credentials to push it to the store, so it is not duplicated here. The bench record's `reports.pdf` names that path. |
| `measurement_map.svg` | labelled diagram: the three arms, their records, metrics and controls |
| `cost_vs_order.svg` / `.png` | wall-clock per solve vs group order, both arms, with the matched rho row |
| `per_unit_costs.svg` / `.png` | M1 cost per support weight vs field size; M6 the structural EDS instrument |
