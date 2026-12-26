# Amendment 11 — qualification binary provenance

Frozen before any new qualification or provenance outcome. All review-10 evidence is preserved. `[pcc:unverified]`

The `22e73ac3…` value at the start of `review-10-qualification.log` was measured before `cargo test --release --test
icx mw_basis_completion` linked the final ca-icx executable. The retained final binary is SHA-256
`710a72f3d4cc37c3ae7f69cdfdc80380a5e4c79f178565fd815f8bb0019dd539`, with mtime before all affected panels.
Record these as distinct pre-CLI and final-build measurements, with the actual commands, rather than replacing the
historical pin.

Issue a new `review-11-qualification.log` measuring SHA-256 before and after the focused suites, plus a fresh
provenance probe whose receipt binary BLAKE3 is compared with the affected-panel receipts. If that executable
binding differs, rerun the affected evidence. Otherwise retain the scientific outcomes and add only the corrected
build/receipt chain. `[pcc:unverified]`
