# Callers of `lll_reduce`, `lll_reduce_hp` (and `bkz_reduce`, which calls `lll_reduce`)

Local development check, not a benchmark record, [pcc:unverified]. Grep over `*.rs` under `/home/user/cryptanalysis` (excluding `target/`), 2026-11-29. "Err handling" is what the call site does with the new `Err("basis not LLL-reduced at this precision")`.

| caller | routine | Err handling | tests that reach it | result on the changed tree |
|:--|:--|:--|:--|:--|
| `suite/src/cryptanalysis/hnp_ecdsa.rs:228` (`HnpReduction::Lll`, delta 0.75) | `lll_reduce` | `?`: `hnp_recover_key_with_reduction` returns the `Err` (`&'static str`) | `hnp_ecdsa::tests::*`, `tests/curve_audit.rs` `hnp_recovers_p256_key_via_lll_phase15`, `tests/lll_degeneracy_probe.rs` | all pass (see RESULTS.md) |
| `hnp_ecdsa.rs:233` (`HnpReduction::Bkz`) | `bkz_reduce` -> `lll_reduce` | `?` | `bkz_*` tests in `hnp_ecdsa` are `#[ignore]` (slow) | ignored tests run separately, see RESULTS.md |
| `hnp_ecdsa.rs:235` (`HnpReduction::LllHp`, delta 0.75) | `lll_reduce_hp` | `?` | `lattice::tests::lll_hp_recovers_p384_key`, P-521 `#[ignore]` probes in `tests/lll_degeneracy_probe.rs` | pass |
| `suite/src/cli/ecdsa.rs:516-518` | via `hnp_recover_key_with_reduction` | propagated to the CLI as a failed recovery | `cli::ecdsa` tests | pass |
| `suite/src/cryptanalysis/factoring/rsa_attacks.rs:567-569` (`LatticeReduction::{Lll,LllHp}.reduce`, delta 0.99) | both | **`coppersmith_partial_p`: `if reduce.reduce(&mut basis).is_ok() { recover }`**: on `Err` the attack returns an unrecovered `FactorAttackResult` (no root recovery attempted). Before the change root recovery ran on the unreduced basis. | `rsa_attacks::tests::partial_p_*` | pass; behaviour change on lattices outside the envelope is quantified in RESULTS.md ("COPRSA panel re-run") |
| `suite/src/bin/coprsa_panel.rs`, `coprsa_dim41.rs` (`arm_of`) | via `LatticeReduction` | `status`/`success` fields: an `Err` is recorded as a failed reduction | none (binaries) | re-run of the addendum panel in RESULTS.md |
| `suite/src/cryptanalysis/ml_dsa_leakage.rs:502` (delta 0.99) | `lll_reduce` | `.ok()?`: the attack function returns `None` (reads as "no key found") | `ml_dsa_leakage::tests` | pass |
| `suite/src/cryptanalysis/mlwe/sieve.rs:591`, `:597` (`progressive_bkz`) | `lll_reduce`, `bkz_reduce` | `?` | `sieve::tests::progressive_bkz_shortens_the_head_monotonically` | **failed on the first version of the check (finding F1), pass after the zero-row rule** |
| `sieve.rs:728` (`measure_gauss_scaling`) | `lll_reduce` | `let _ =`: the `Err` is **ignored** and the (unreduced) basis is used as left; same behaviour as before the change, but now the ignored result is a real signal | `sieve::tests` | pass |
| `sieve.rs:798-964` | `lll_reduce` | `.unwrap()` in tests | `sieve::tests` | pass |
| `suite/src/cryptanalysis/xedni_lift.rs:529` (affine-lift directions), `:1677` (3-D point lift, entries <= bits of the field prime), `:2155` (kernel sublattice), delta 0.99 | `lll_reduce_hp` | `.map_err(str::to_string)?`: error propagated. **Audit only, file not edited.** | `xedni_lift::tests` | pass |
| `suite/src/cryptanalysis/xedni_solver.rs:747` (delta 0.99) | `lll_reduce_hp` | `.map_err(str::to_string)?` | `xedni_solver::tests` | pass |
| `suite/src/cryptanalysis/lattice.rs` internal: `bkz_reduce` (initial LLL and after each block insertion) | `lll_reduce` | `?` | `bkz_tests`, `sieve` tests | see F1 |
| `suite/src/cryptanalysis/lattice.rs` internal: `lll_compress` | `lll_reduce_hp_impl` (private, **not** the checked wrapper) | unchanged | `compress_tests` | pass |
| `suite/src/cryptanalysis/mod.rs:355` | re-export only | n/a | n/a | n/a |
| `crates/xedni-phase2/src/*` (`lll_reduce_hp` in `linalg_lll.rs`) | **a separate function in another crate**, no dependency on the suite's `lattice.rs` | unchanged | n/a | **not covered by this change; same defect class not audited** |

Python scripts under `coprsa/` only name the arms; they call the panel binary.

No caller outside this table exists in `*.rs` (benches, examples, bindings): the grep list is in the session record.
