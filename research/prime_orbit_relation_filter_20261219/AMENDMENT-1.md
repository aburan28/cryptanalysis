# Amendment 1 — cyclic orbit indexing after the negative filter result

Frozen after the filter panel and before any cyclic-index timing outcome: 2026-12-19.

## Observed development result

The filter candidate `ddf193af4502304170ee85e10f3acfc4234a8295` completed all 432 invocations with
zero semantic mismatches and exact target recovery. Its pooled candidate/baseline ratio is 1.0287
(95% CI 1.0030–1.0552); full-decomposition subgroups are slower. It is negative under the original
protocol and will not be promoted. One baseline/candidate replay matched the original first row on
every non-timing field. These rows are development evidence for choosing the next mechanism.

## New mechanism and reason it differs

The full decomposition sweep computes `(rep_off + start + i) % m` twice per candidate. Variable
integer modulo requires division in the hot loop. Since `rep_off < m`, `start < m`, and the block
never exceeds `m`, `j = rep_off + start + i < 2m`; the same index is `j` when `j < m`, else `j-m`.
The v2 candidate restores the baseline module and changes only this expression to a guarded
conditional subtraction. It does not include the negative filter, alter search order, arithmetic,
or operation ledgers. The large-prime collector has no such modulo and is a control path.

## Development and held-out panels

- Development: every full-decomposition cell of the original panel (3 curve kinds × 2 sizes ×
  seeds 11/29/47), ABBA ×3 against baseline `b9781cd06fb53f6873f9148eac4db22d05cee31d`.
  Seed file `SEEDS-V2.json`; these seeds are reused for mechanism development and cannot support
  final held-out validation.
- If and only if development clears the correctness and performance gates, run the same full
  panel on fresh seeds 53/71/89, frozen in `SEEDS-V2-HELDOUT.json` before that run.
- Large-prime replay controls on all three curve kinds must agree on every non-timing field; they
  are not pooled into the full-decomposition timing metric because their relation path is unchanged.

## Gates

Correctness gates and paired-ratio computation are unchanged from the original protocol. For the
18 full cells: pooled upper two-sided 95% confidence bound below 1.0, geometric mean at most 0.90,
and no curve-kind subgroup geometric mean above 1.0. Otherwise the result is negative or
inconclusive using the original thresholds. A development win advances only to the fresh panel;
the held-out panel determines the reported result. Host timings remain exploratory under the
same A/A and shared-hardware limits.

All source/binary hashes, raw rows, failures, analysis, replay, and reports are retained as separate
v2 records; v1 rows are never rewritten or pooled with v2.
