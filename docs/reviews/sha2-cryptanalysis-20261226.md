# SHA-2 cryptanalysis code review (2026-12-26)

Scope: `suite/src/cryptanalysis/sym_techniques/hash/{characteristic_search,structured_sfs,semi_free_start}.rs`, the `sha2_characteristic_search` and `sha256_structured_sfs` examples, and `research/sha256-38step-verification-20261130/`. Reviewed at `0f676a3436fcf271741d0a8321f9d39f51cf90d8`.

## Finding: `Pair` is not conditional on verification

Priority: medium for experiment integrity. `search` calls `extract_pair` and returns `Outcome::Pair` whenever extraction succeeds (`characteristic_search.rs`, lines 2313–2321). Extraction computes `satisfies_start`, `satisfies_final`, direct collision, and IR verification, but does not require any of them to pass (lines 2215–2249). The example writes those flags, yet uses the `Pair` outcome alone to stop trying staged candidates (`sha2_characteristic_search.rs`, lines 443–460). Thus a solver or model defect that produces a candidate failing the direct or IR check would still be recorded as `Pair` and end that seed's search. This is a control-flow gap, not evidence that an invalid pair has occurred. [pcc:unverified]

Recommendation: distinguish a verified collision from an extracted candidate in the outcome field. For a semi-free-start run, require shared chaining, distinct read message words, `satisfies_start`, `satisfies_final`, direct collision, and `verified_ir_at_n == Some(true)` before reporting success and stopping. Keep a failed candidate and its checks in the JSON row, and continue to the next staged attempt. Add a test that injects a candidate with one failed check into the result-handling path.

The structured SAT driver similarly writes its `status` and `verified_at_n` as separate fields (`sha256_structured_sfs.rs`, lines 192–199 and 263–270). Consumers should require both `Sat` and `verified_at_n == true` when counting collisions. The code already exposes the verification flag; this review found no false SAT witness. [pcc:unverified]

## Evidence boundary

`semi_free_start::verify` checks a reduced compression pair with distinct message words read by the requested steps. That is a semi-free-start compression collision when the chaining value is free. It does not establish a standard-IV collision or a collision of full 64-step SHA-256. The 38-step artifact report explicitly separates these claims and labels the from-IV 38-step block it could not access as unverified.

## Checks

- `python3 -I check_coll.py --selftest` passed: standard SHA-256 vectors, one known 36-step positive control, and two negative controls. This is a local repeat of a bundled self-test, not an independent verification of the 38-step artifact. [pcc:unverified]
- `cargo test --lib cryptanalysis::sym_techniques::hash::characteristic_search -- --nocapture` could not start: `cargo` is absent from this environment. Rust execution remains untested in this review.

No new collision or security-margin claim is made here.
