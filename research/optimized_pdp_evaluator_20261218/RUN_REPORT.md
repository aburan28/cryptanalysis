# Run report

- **Task:** Conductor `T-14030`; PR `#3050`.
- **Mythos:** `optimized-pdp-revision-mythos51-20261218`, succeeded/end_turn.
- **Review:** `PROTOCOL_REVIEW_V2.md` gives final **ACCEPT** after the T-count, operation-ledger, and natural-yield corrections.
- **Frozen design:** `PROTOCOL.md` (v2) and `SEEDS.json`.
- **Harness:** 8/8 tests pass. Production arms, Lean, SIMD, large instances, rho, LA/descent, and full statistical gates remain `BLOCKED`.
- **Claims:** no benchmark or speed claim exists; presentation changes alone are not evidence.
- **Polynomial structure:** `POLYNOMIAL_STRUCTURE.md` is design-accepted after correcting the eliminant, exponent baseline, coset sampling, degeneracy model, mixed-volume scope, full-system leading ideal, variant rank certificates, and multi-stage bootstrap/holdout rules. No structure-aware exponent or speed claim has run.
- **Diagnostic driver:** 12/12 tests pass. `run-diagnostic.jsonl` has 32 targets (16 natural and four of each planted class), byte-exact A0/A1/A2-aff/A2-proj/A3 relations and replay digest `3ae01c2d7b509909827c8ab3abf5e6d120d7529f81c6d5423b24694d6dde0361`. Large instances, Lean, SIMD, rho, LA/descent and statistical gates remain `BLOCKED`.
