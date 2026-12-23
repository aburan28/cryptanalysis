# Amendment 09 — complete resource enforcement and stop accounting

Frozen before any post-review-07 outcome. All prior evidence remains preserved; new runs use
`development-p7-review-09` and `frozen-p67-review-09`. `[pcc:unverified]`

1. Add resource callbacks through HNF/intersection and the fixed-point LLL loop, exact tautology RREF,
   classification, modular RREF and scalar replay. Check once more immediately before report return. Admit or
   interrupt source parsing/setup under the same invocation context. Tests must stop inside these sections and
   prevent any `resource_limit_exceeded=false` result after a crossed budget.
2. Snapshot completed work after generating the current target, so its source-group operations are included in
   active resource accounting. The stop `operations` value and final aggregate work must reconcile exactly.
3. Count one resource stop once in aggregate `errors`. Add explicit per-row `resource_limit_exceeded` and `complete`
   fields. A stop row carries the flag and partial work; successful rows complete normally. Aggregate repeatability
   and incomplete status remain distinct.
4. Remove prose saying residual representatives are projectively deduplicated. Normalized quotients classify only;
   every distinct certified modular representative is retained.

The F7/F67 inputs, mathematical relations, 300-second/200,000,000-operation limits and Git checkpoint admission
are unchanged. New evidence preserves elapsed/binary/source/invocation receipts and exact stop counts.
`[pcc:unverified]`
