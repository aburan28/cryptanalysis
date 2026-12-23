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
