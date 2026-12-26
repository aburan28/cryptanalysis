# Pre-analysis amendment: reciprocal baseline hash

Date: 2026-12-26, before any analysis result is accepted.

The copied analyzer initially pinned the older cancelling-lane analysis hash. The smoke runner completed all
four cells and then stopped on that digest mismatch before writing analysis. The protocol already names the
correct reciprocal baseline SHA-256 `94ed01d414b04c9a00f2bf3b65dcaa18db9c27c4b64c798a7ede8acb337bcdad`.
The analyzer is corrected to that same pin. Smoke cells are retained; no result is rewritten or discarded.
