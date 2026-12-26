# Qualification build and receipt chain

All empirical statements are `[pcc:unverified]`.

## Execution source

Execution-relevant source is `51d50de88c07be3c2dc263810fe253ca128f9e51`. The source pin is valid through the
provenance-correction commits; later changes are documentation/evidence only. `[pcc:unverified]`

## Actual binaries and commands

1. **Pre-CLI measurement, `22e73ac3…`.** `review-10-qualification.log` starts with source `51d50de88c` and
   `22e73ac3a24d4bc1db5a970f8f4c110f2ec5f43f9f83faff51b96e6cc95ae2c5`. This was measured by
   `sha256sum target/release/ca-icx` before `cargo test --release --test icx mw_basis_completion` linked the final
   CLI build. It is retained as the pre-CLI measurement, not as the final affected-panel binary.
2. **Affected-panel final build, `710a72f3…`.** After that CLI test, the executable was SHA-256
   `710a72f3d4cc37c3ae7f69cdfdc80380a5e4c79f178565fd815f8bb0019dd539` (mtime 2026-12-22 20:52:08 PST).
   The affected F7/F67 commands used this executable. Their receipts carry binary BLAKE3
   `3dff6c4123d18e3cce67460c135045592ec4d160073e888393a0aa1c44d8efb9`. The first review-11 probe independently
   returned the same SHA-256 and receipt BLAKE3, establishing that the scientific outcomes were bound to this build.
3. **Corrected qualification final build, `a9904f5b…`.** `review-11-qualification.log` begins with `710a72f3…`,
   runs all focused suites, and its post-suite command returns
   `a9904f5b60c52eeb128bbea6946badb124827fee0efccd6d519d0168896a3675` (mtime 2026-12-22 21:26:23 PST).
   This final retained binary also hashes to `a9904f5b…` directly. The receipt therefore matches the executable
   that completed the corrected qualification.
4. **Final-build probe.** A fresh post-qualification invocation of
   `suite/target/release/ca-icx mw-basis-completion --input suite/tests/fixtures/mw_basis_control_p7.json --json`
   returns receipt binary BLAKE3 `8b0f7d7c1e13288c0b84847dda70674ac9e3f2d2f85a915812bd82c48575df5f`.
   This is the receipt for the `a9904f5b…` build only; it is not substituted into the older affected-panel evidence.

The original affected-panel binding remains valid, so no scientific outcome rerun is required. All original logs,
hashes, and this additive correction evidence are preserved. `[pcc:unverified]`
