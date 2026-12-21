# Run report

- **Task:** Conductor `T-14030`; PR `#3050`.
- **Mythos:** `optimized-pdp-revision-mythos51-20261218`, succeeded/end_turn.
- **Review:** `PROTOCOL_REVIEW_V2.md` gives final **ACCEPT** after the T-count, operation-ledger, and natural-yield corrections.
- **Frozen design:** `PROTOCOL.md` (v2) and `SEEDS.json`.
- **Harness:** 11/11 lib tests pass (`MontFp` 1-limb Montgomery CIOS + 256-block `batch_inv`, dense `F_N` Gauss-Jordan + pivot-set certificate replay, and matched same-target automorphism-aware Pollard rho for generic and `j=0` CM curves).
- **Claims:** no verified benchmark, speedup, or security claim exists; all numbers below are toy-only and `[pcc:unverified]`.
- **Polynomial structure:** `POLYNOMIAL_STRUCTURE.md` is design-accepted after correcting the eliminant, exponent baseline, coset sampling, degeneracy model, mixed-volume scope, full-system leading ideal, variant rank certificates, and multi-stage bootstrap/holdout rules. No structure-aware exponent claim has run.
- **Diagnostic driver (`smoke-v1`):** 20/20 driver tests pass, including A1 ledger reconciliation, genuine inversion-free `A2-proj` pair setup with hoisted `2M+4E` per G-triple (`776M` vs `1216M` on non-coincident `n=12` target `[pcc:unverified]`), batched-inversion table equivalence (`78I -> 1I` pair setup, `12I -> 1I` target setup `[pcc:unverified]`), and end-to-end pilot verification. `run-diagnostic.jsonl` has 32 targets (16 natural and four of each planted class), byte-exact `A0`/`A1`/`A2-aff`/`A2-proj`/`A3` relations, and replay digest `bdba0453618a647ebe09b8ea688f7b7255f820792ff7b1f47adbb50d7bf89c0f` `[pcc:unverified]`.
- **Natural arbitrary-target toy pilot (`pilot-v1`, `b=8..16`):** deterministic end-to-end ladder (`cargo run --manifest-path suite/Cargo.toml --example optimized_pdp_evaluator_experiment -- pilot`) under one complete cold cost boundary (factor-base construction including rejected candidates/Legendre/sqrts, pair and H-table setup, target generation, relation search to rank `r=n`, dense `F_N` LA + pivot-set replay, arbitrary coordinate-only target descent `Q=[d]G`, and independent verification) vs matched same-target automorphism-aware Pollard rho (`A4`, symmetry-parity matched). All six rungs passed 100% planted recall, byte-exactness across all five IC arms, full rank `r=n`, pivot-certificate replay, `l_i*P = P_i`, `[l_Q]P = Q`, and rho witness verification `[pcc:unverified]`:

| Rung | Family | `p` | `N` | `n` | `A1` cold ops | `A2-aff` cold ops | `A2-proj` cold ops | `A3` batched cold ops (am10 / am100) | `A4` rho cold ops (steps, sym) | `A3 / A4` |
|---|---|---|---|---|---:|---:|---:|---|---:|---:|
| `b08_gen` | `non_cm_a1` | 251 | 271 | 12 | 27,783 | 8,641 | 11,188 | 5,016 (785 / 362) | 9,430 (27, neg) | 0.53x |
| `b10_gen` | `non_cm_a1` | 1009 | 1013 | 16 | 55,491 | 17,543 | 23,551 | 8,115 (1,174 / 480) | 12,084 (48, neg) | 0.67x |
| `b12_gen` | `non_cm_a1` | 4093 | 4049 | 20 | 186,293 | 53,813 | 77,523 | 15,238 (2,045 / 726) | 14,144 (8, neg) | 1.08x |
| `b12_cm0` | `cm_j0_a0` | 4093 | 3967 | 20 | 208,298 | 58,877 | 85,553 | 15,539 (2,149 / 810) | 14,488 (41, neg+cm) | 1.07x |
| `b14_gen` | `non_cm_a1` | 16381 | 16361 | 28 | 1,307,328 | 386,496 | 578,842 | 56,750 (6,467 / 1,439) | 18,306 (150, neg) | 3.10x |
| `b16_gen` | `non_cm_a1` | 65521 | 65761 | 40 | 4,459,371 | 1,421,051 | 2,150,791 | 112,051 (12,690 / 2,754) | 19,850 (83, neg) | 5.64x |

- **Evidence taxonomy & scope:** toy-only component and end-to-end pilot (`[pcc:unverified]`, no extrapolation). Within IC arms, `A3` (batched tables + bitset/multimap) reduces cold ops by `39.8x` vs `A1` and `12.7x` vs `A2-aff` at `b=16`, while `A2-proj` reduces cold ops by `2.07x` vs `A1` `[pcc:unverified]`. Against matched same-target Pollard rho (`A4`), IC cold cost crosses above rho by `b=12` (`1.07x-1.08x`) and reaches `5.64x` slower at `b=16`, consistent with a toy-scale scoped negative for IC vs rho `[pcc:unverified]`.
- **Remaining blockers:** multi-limb `Fp<L>` (`L in {2,4}`), AVX2/SIMD kernels, hardware cycle/perf benchmarks, large instances (`b in {24..48}`), Lean 4 proofs (`L1-L11`), statistical decision gates, and `holdout/v2` reveal remain `BLOCKED`.
