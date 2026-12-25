# Decision log

All research outcomes are `[pcc:unverified]`.

## 2026-12-22 — D0: freeze the local-query route

- Chose the scalar-to-`x` base word `chi(s)=enc([s]G)` and relation codeword `F(a,b)=chi(a+bd)`, with a quadratic reconstruction hypothesis and algebraic root/list intersection for `d`.
- Required held-out line points and independent affine group replay. A low-degree synthetic control tests the decoder; it does not supply evidence that actual ECDLP words are low degree.
- Froze the diagnostic and escalation panels, seed derivation, accounting weights, query/work gate and no-enumeration kill rules in `PROTOCOL.md` and `seeds.json` before implementation or outcomes.
- Distinguished this mechanism from `LEAD-ICP-public-score-list-decoder`, which concerns global elliptic AG-code scores and list construction.
- Left `docs/ACTIVE.md` untouched because Conductor reports T-952 holding it and the task explicitly reserves it. Conductor cleared all paths owned by this lane.
- KB executable and functioning atlas CLI were unavailable; exact errors and searched primary paths are recorded in the protocol. Public local-decoding literature supplied the line-restriction background.
- Tracking record: draft PR #3421, https://github.com/isogeny-labs/cryptanalysis/pull/3421. Git-transport resume checkpoints use `refs/heads/checkpoints/cryptanalysis/research__relation-local-decoder-20261223`.

## 2026-12-22 — D1/A1: pre-outcome null-control correction

- Required the random-permutation fixture to change at least one symbol value, using a deterministic first-unequal-pair swap only when the sampled permutation is value-identical. This prevents an identity/duplicate-symbol permutation from becoming an accidental positive before any experiment outcomes exist.
- Corrected the implementation review's small-instance guard: `r=5` has all five distinct interpolation/held-out points and may produce an exact actual certificate, but escalation considers only `r>6` and the strict query gate remains in force.
- Pinned the actual lockfile BLAKE3 version 1.8.7 and wrote the exact replicate/counter byte layout into the seed manifest before outcomes; the executable checks the amended manifest hash.
- Initial CI `lab-parity` on commit `ec8137b5ee` did not start: check-run annotation says an Actions budget prevented further use. This is an infrastructure blocker, not a source parity result; later heads still require applicable checks before review/merge.
- Build record: the first release-test attempt failed on three ordinary Rust compile errors (fixed); `cargo fmt --all` touched unrelated files (all unrelated edits reverted); the second attempt was killed at the 15-minute harness cap while compiling the suite and ran zero tests. A fresh checkpoint preceded the resumed one-hour release-test task.

## 2026-12-22 — D2: negative actual-word result, retain only the low-degree witness route

- Frozen run source `b82eab0424`: 85 rows, 18/18 actual candidates rejected at the first held-out point, 18/18 direct joins replayed exactly, 12/12 synthetic quadratic positives recovered, all 36 frozen null rows rejected, and `escalation_not_admitted`. No actual candidate reached root extraction or exact recovery [pcc:unverified].
- Raw `results.jsonl` and `replay.jsonl` are byte-identical at SHA-256 `64854f2a265a204b260d816ac15c8b867552ceee7c4a3be24e1f3cebf753e8a7`; every summary validation predicate is true. Each raw file is 64,644 bytes and below the Git data threshold.
- Decision: `negative-for-this-protocol / local_low_degree_witness_only`. Cheap 481-unit high-degree exits are not recoveries and imply no cost ratio or sub-rho claim. Named the obstruction in `problems/relation-codeword-low-degree-obstruction.md` and indexed it.
- Added a supplementary planted-word wrong-`d` unit control that reaches both root extractions before rejection, because all frozen actual wrong-`d` rows exit at the base-line degree check. This changes no protocol, gate, seed or frozen output.
- Strict Clippy rerun has no decoder diagnostics and remains red on unrelated pre-existing library errors (41 on `b82eab0424`, 40 on the final source). Repository-wide fmt is red on unrelated pre-existing formatting. Neither gate was bypassed.
- Final source: 9/9 release units, CLI integration, release build and fresh 85-row replay pass. Final-head `parity` again reports the Actions-budget non-start; other applicable checks remain queued, so the draft is not merged.
- Review qualification: the 18 actual rows are six unique curve/base-word transcripts repeated across three targets. All 36 frozen nulls stop at the first held-out base-word degree screen and do not exercise target-dependent extraction. The supplementary root-stage wrong-`d` control now asserts the nonempty candidate intersection `{13}` before rejection.
- Encoding correction: point-to-`x` symbols identify `P` and `-P`; the encoding is by sign/orbit plus infinity, with full-coordinate replay required. V1's `injective` wording is preserved only as a frozen historical record and corrected in `PROTOCOL-V2.md`, this report and the obstruction record.

## 2026-12-24 — D3: additive v2 certificate replay addresses the independent review

- Preserved v1 JSONL byte-for-byte. Added versioned per-row source revision, protocol/seed hashes and exact command; every v2 row now carries a charged `rld.replay-certificate/v2`, with explicit reason and no recovered scalar on negatives.
- Added `ca-icx relation-local-decoder-v2` and `ca-icx relation-local-replay`. Replay consumes emitted rows and certificates, checks row/certificate identity and charged-cost bindings, and never invokes fixture regeneration. Actual/wrong/permutation/direct/synthetic/escalation arms all have replay logic.
- Final v2 generated SHA-256 `89467104235254a596361481261aaca1785920a45d8c09f5dd0f3953f9a45a45`; replay SHA-256 `40da5a51af2722df43c93ae75ddcb5ee4f142636b60c7556c3c3af2be4250c63`; 85/85 certificates replayed successfully [pcc:unverified].
- Qualified 18 actual rows as six unique curve transcripts repeated across three targets and all 36 frozen nulls as first-held-out/base-word-degree-screen only. The supplementary root-stage wrong-`d` control now asserts nonempty intersection `{13}` before rejection. V2 consumes `wrong-d-delta` and rejects identity response draws.
- Corrected point encoding terminology to sign/orbit-plus-infinity with full-coordinate replay. Preserved the v1 protocol as historical input and placed the correction in versioned `PROTOCOL-V2.md`.
- Final v2 release units 10/10, binary build and CLI generation/replay integration pass. Final strict Clippy has 42 unrelated pre-existing errors and no decoder diagnostics. Raw final, initial, failed and cancelled logs are committed under `logs/`.
- The mathematical decision remains negative for the six actual words; v2 changes evidence quality, not recovery, gate admission or any sub-rho claim. The PR remains draft for Actions-budget-blocked CI.

## 2026-12-25 — D4: complete duplicated-row binding

- `replay_binding_ok` now checks every duplicated evidence field: instance, target, polynomial, transcript, both root lists, fixture scalar-multiplication count, exact status, scalar, costs/units and all identity/arm/case/replicate/status fields. It also requires the expected v2 study, identity schema, source-revision form and protocol/seed hashes, plus consistent exact/scalar semantics.
- Added row-level tamper tests for target-only, transcript-only, negative-`exact=true` and positive-`exact=false` mismatches; all 85 unmodified rows pass the complete binding baseline.
- Focused release result: 11 passed, 0 failed, 4593 filtered out. Raw output: `logs/row-binding-tests-v2.log`.
- Frozen v1/v2 evidence was not rewritten. Their raw hashes remain unchanged: v1 `64854f2a265a204b260d816ac15c8b867552ceee7c4a3be24e1f3cebf753e8a7`; v2 generated `89467104235254a596361481261aaca1785920a45d8c09f5dd0f3953f9a45a45`; v2 replay `40da5a51af2722df43c93ae75ddcb5ee4f142636b60c7556c3c3af2be4250c63`. This is verifier hardening only [pcc:unverified].
