# Predictions — `PRIME-FIELD-SYNTHESIS-20261222`

All predictions are frozen before generating `results/campaign_index.json` or running Otto verification.

- **P1 (Exponent Hierarchy):** Exact rational arithmetic in both Rust (`native/`) and Lean 4 (`lean/`) verifies `1/2 < 3/5 < 2/3 < 1`, placing the prime-field Pollard rho barrier (`1/2`) strictly below `m=5` left-table build (`3/5` = `0.600` `[pcc:unverified]`), Ciani `full_only` scaling (`2/3` ≈ `0.662` `[pcc:unverified]`), and genus-3 Weil-floor `E_IC` (`1.000`–`1.600` `[pcc:unverified]`).
- **P2 (No Verified Sub-Rho Asymptotic Breakthrough):** Zero indexed PRs in the `#3135–#3360` campaign synthesis subset report a verified cold asymptotic exponent strictly below `0.50` against cycle-free Pollard rho `[pcc:unverified]`.
- **P3 (Constant-Factor Stacking & Pure-IC Compression):** Multiplicative stacking of `best_of_2_shared_pm` onto `j=0` GLV6 preserves a strict step-count reduction (`< 1.0`, observed `0.9667` stacking interaction ratio `[pcc:unverified]`), and streaming `2`-core `col_G`-pivot + `1LP` achieves `> 10x` trial/op reduction vs full-rank plain MITM at `m=2` (`12.32x–16.97x` `[pcc:unverified]`).
- **P4 (Finite-Size Turnover Resolution):** Sweeping `m=5` wide to `24` bits (`#3360`) resolves the apparent `< 0.50` slope from `#3357` back above `0.50`, governed by its `0.600` `3`-sum table-build exponent `[pcc:unverified]`.
- **P5 (Verification Cleanliness):** `cargo test --release`, `cargo clippy --all-targets -- -D warnings`, `lake build` (`0 sorry`, standard axioms only), `otto audit --reverify` (`accept`), `otto lint-prose`, `render_report.py` (`REPORT.svg`, `REPORT.pdf` `< 64 KiB`), and `tools/prepush_research_gate.py` (`STATUS: OK`) all pass.
