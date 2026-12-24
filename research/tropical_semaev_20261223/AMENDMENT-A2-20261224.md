# Amendment A2: independent-review repairs and prospective r3/r4

Date: 2026-12-24, before r3/r4 outcomes. R1/r2 raw objects, closed records, and their immutable hashes are preserved. No cell, seed, algebraic selector, or threshold changes.

## Prospective arms and accounting

Add `unshifted_f4`, containing exactly `{f,membership_z,membership_w}` with no graph/lift work. It measures the minimal ideal-equivalent baseline omitted from r1/r2. The full, tropical, null, direct, and cell-screen arms remain unchanged except for the accounting repair below.

Run the same midpoint-hole tests in the tropical and null arms. This changes only null accounting. The expected null nonconvexity-test increment is 378 over the seven-cell panel, but r3 must measure it rather than assuming it. Full and unshifted perform no such tests.

The realized-matrix implementation now matches the original protocol: a cell is compared only when full and tropical matrix elements are both nonzero; every one-sided cell is rejected; at least one both-nonzero cell must pass the `<=0.90` size and strictly lower-work conditions; any contrary compared cell rejects escalation. Unit controls cover zero-zero, full-only, tropical-only, passing, size-contrary, and work-contrary cells.

## Terminology and solver scope

`pre_elimination_rows`, `pre_elimination_cols`, and `pre_elimination_elements` are dimensions of the **input-generator × monomial-union array**, not an F4 matrix. The solver retains maximum pair degree 12. The shifted S5 inputs have higher-degree critical pairs that are discarded above that bound; coprime cubic membership leading monomials permit univariate enumeration and substitution, followed by original-equation filtering. Consequently, zero realized matrices mean that these cells do not exercise Macaulay elimination.

The counter model includes the explicitly listed r5 field/map work and tropical integer operations, including solver normalization maps. It excludes generic `f4_fp` `FxSet`, `FxMap`, and per-basis `HashSet` operations. Therefore “declared charged work” is precise; it is not a claim to instrument every generic implementation operation.

## Structural closure

For `D>=1` in the frozen full-box lift:

- `(1,0)` and `(2,0)` are selected exactly when the number of nonzero coefficients on the `i=0` axis differs from one; the `(0,1)/(0,2)` rule is symmetric. Zero coefficients at valuation one make the zero-axis case retain the pair.
- `(1,1)` is selected exactly when the constant coefficient is zero and at least one linear coefficient is nonzero.
- Null always selects both axis pairs and rejects `(1,1)`.

The two axis selections must each agree at degree one and two. Under those equalities and retained origin, any midpoint hole forces both axis pairs present and `(1,1)` absent, hence exactly the null set. `lean/TropicalSemaev.lean::midpoint_hole_forces_null` checks this finite structural statement and uses only `propext`. No new targets can satisfy midpoint-hole and null-distinct gates under this selector. A successor requires a changed selector or lift, not a new target panel.

## Rust-only evidence pipeline

Delete all three lane-introduced Python files. `tropical::analysis` and `suite/examples/tropical_semaev_analysis.rs` implement analysis JSON, Markdown tables, SVG, replay comparison, and self-contained PDF generation in Rust, with unit controls. No replacement Python analysis, replay, or report generator is used.

## New records and significance

R3 runs the corrected implementation and unshifted arm. R4 is an exact r3 replay under a new record. Both raw outputs and analyses receive new hashes and durable artifact custody. The prior records are not edited. Significance is limited to input size and declared preprocessing work on public toys; no Macaulay-elimination, valuation-specific, wall-time, RSS, or end-to-end DLP interpretation is permitted. Escalation remains subject to the original exactness, nonconvexity, both-nonzero matrix, complete-work, and held-out gates.
