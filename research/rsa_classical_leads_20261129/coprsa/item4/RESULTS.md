# Item 4: exit postcondition for `lll_reduce_hp` and `lll_reduce` (red-team finding 11)

**Local development check, not a benchmark record, [pcc:unverified].** No S3, no `benchrec`, no checkpoint, no matched rho, no replay certificate. Working tree only; nothing committed. Host: 4 vCPU shared with other agents; `/proc/loadavg` recorded at the start and end of every timed trial in `probe.jsonl`. Policy `isogeny-labs/experiment-seeds/v1`; seeds frozen in `seeds.json` (sha256 `seeds.sha256`, base seed `97379ccb8b6f558c`, frozen 2026-11-29 before any run of the probe); the preregistered thresholds of `REPORT.md` / `RED_TEAM.md` were not touched.

## What changed (`suite/src/cryptanalysis/lattice.rs`; full diff `lattice_item4.diff`, working tree was identical to HEAD before this item)

- `lll_reduce_hp(basis, delta)`: runs `lll_reduce_hp_impl(.., HP_PREC, None)` as before, then `certify_reduced` (exact `is_lll_reduced`); on failure returns `Err("basis not LLL-reduced at this precision")` and leaves `basis` as computed (documented; no rollback). Signature unchanged.
- `lll_reduce(basis, delta)`: the old body is now private `lll_reduce_unchecked`; `lll_reduce` = unchecked + `certify_reduced`. Signature unchanged.
- `certify_reduced` skips all-zero rows before calling `is_lll_reduced` (design decision D1 below).
- `lll_compress` calls the private `lll_reduce_hp_impl` and is unchanged; `bkz_reduce` calls the public `lll_reduce` and therefore inherits the check.
- Docs of `lll_reduce`, `lll_reduce_hp`, `is_lll_reduced` updated. Tests added: module `postcondition_tests` (4 tests); `postcondition_probe` (2 `#[ignore]` measurement/diagnostic tests that need `ITEM4_SEEDS`).
- rustfmt: `rustfmt --edition 2021 --check suite/src/cryptanalysis/lattice.rs` clean (exit 0). clippy: `cargo clippy --release --lib --tests` exit 0, 0 warnings in `lattice.rs` (`clippy_summary.txt`; the crate has 25 pre-existing warnings elsewhere).

### D1. Decision not literally in the task: zero rows are ignored by the check

The first version called `is_lll_reduced(basis)` unconditionally. It broke `mlwe::sieve::tests::progressive_bkz_shortens_the_head_monotonically` (`called Result::unwrap() on an Err value: "basis not LLL-reduced at this precision"`, `sieve.rs:925`). Cause (read from `bkz_reduce`, lattice.rs): after a block insertion BKZ calls `lll_reduce` on `n+1` rows spanning a rank-`n` lattice and relies on LLL producing one zero row, which it then drops; `is_lll_reduced` returns false on dependent rows. The fix skips all-zero rows and still requires the non-zero rows to be independent and reduced. Justification: the row operations are exact integer swaps/additions, so a zero row proves the input rows were dependent; it cannot be produced by precision loss on an independent basis. Regression test `dependent_generating_set_gives_zero_row_and_ok`. If the main session prefers the literal check, `bkz_reduce` must call `lll_reduce_unchecked` for its insertion step instead.

## Seeds (`seeds.json`, 27 cells)

Instances: synthetic N from `StdRng::from_seed(SHA-256(policy|base|stream))` with the `coprsa_panel` generator (two bits/2-bit primes, fixed Miller-Rabin bases, p < q): 384-bit N at m = 4, k = 116 (u = 76) x3; 384-bit N at m = 3, k = 119 x3; 256-bit N at m = 4, k = 80 and m = 3, k = 82 x3 each (controls); the same 384-bit m = 4 and m = 3 cells on the three pinned instances of `coprsa/seeds_addendum.json` (base `7a22e12366c44ae4`, streams `coprsa/384/inst/{0,1,2}`), on which `lll_reduce_hp` previously returned `Ok` unreduced. HNP: real ECDSA signatures, seeded private key and nonces, Boneh-Venkatesan lattice exactly as in `hnp_ecdsa.rs`: P-384 (k_bits 288, m = 8, dim 10), P-521 (384, 8, dim 10), P-256 (192, 8, dim 10), 3 seeds each. Arm order ABBA per cell (A = unchecked, B = checked), first arm from the parity of the stream seed. The regression and P-384 tests in `lattice.rs` embed the pinned seeds / the p384 rep-0 seeds.

## 1. Regression and controls (test: `cargo test --release --lib -- cryptanalysis::lattice:: cryptanalysis::hnp_ecdsa::`)

Exit 0: 24 passed, 0 failed, 6 ignored (`cargo_test_lattice_hnp.log`). New tests, all passing:

- `hp_rejects_unreduced_384bit_m4_coppersmith_lattice`: on the three pinned 384-bit, m = 4 (dim 9) lattices `lll_reduce_hp` returns `Err("basis not LLL-reduced at this precision")`; the basis is left changed (volume equal, not reduced); `lll_reduce` (f64) also returns `Err`; `lll_compress` returns `Ok` with an exactly reduced basis of the same volume.
- `hp_still_ok_inside_the_coppersmith_envelope`: 384-bit m = 3 (3 pinned instances) and 256-bit m = 4: `Ok`, exactly reduced.
- `hp_still_ok_on_p384_hnp_lattice`: P-384, k_bits 288, m = 8, delta 0.75: `Ok`, exactly reduced (and the input was not).
- `dependent_generating_set_gives_zero_row_and_ok` (D1).
- Existing `lll_hp_recovers_p384_key` (real signatures, `HnpReduction::LllHp`) passes unchanged.

Panel (`probe.jsonl`, 192 timed trials, `analysis.txt`): on the 384-bit m = 4 cells (6 cells, pinned and new), the unchecked HP reducer returned `Ok` 12/12 trials with an exactly reduced output in 0/12 (reproducing the original defect); the checked routine returned `Ok` 0/12. On every cell expected `Ok` (CM controls, P-256/P-384/P-521 HNP with HP) the checked routine returned `Ok` in all trials; no cell expected `Err` returned `Ok`. In all 192 trials the checked result agreed with the exact test on its own output and on the unchecked output of the same cell.

## 2. Cost of the postcondition (arm C = `is_lll_reduced` on the output, medians over 6 trials per row; `probe.jsonl`; final binary, loadavg 1.30 to 1.35)

| lattice (HP, delta) | dim | max entry bits in | A: unchecked reduce, wall ms | C: postcondition, wall ms | C / A |
|:--|--:|--:|--:|--:|--:|
| 256-bit N, m = 3 (0.99) | 7 | 766 | 18.58 | 0.239 | 1.29 % |
| 256-bit N, m = 4 | 9 | 1022 | 64.49 | 1.083 | 1.68 % |
| 384-bit N, m = 3 | 7 | 1151 | 41.51 | 0.696 | 1.68 % |
| 384-bit N, m = 4 (fails) | 9 | 1534 | 92.37 | 2.160 | 2.34 % |
| P-384 HNP, m = 8 (0.75) | 10 | 768 | 157.61 | 3.742 | 2.37 % |
| **P-521 HNP, m = 8 (0.75)** | 10 | 1042 | 228.16 | **5.615** | **2.46 %** |

First run on the pre-final binary (loadavg 2.17 to 2.38, `probe_run1_prefinal_binary.jsonl`): P-521 C = 6.738 ms on A = 268.5 ms (2.51 %), the other rows within 0.1 to 0.5 percentage points. CPU time equals wall time to within 2 % in all rows of the final run (CPU columns in `analysis.txt`). Directly measured B vs A differs by less than the run-to-run noise (B's median is below A's in 2 of 8 HP rows in the final run, 4 of 8 in the first run), so the postcondition's cost is quoted from arm C, not from B - A. For the f64 `lll_reduce` the check costs 0.23 to 1.74 ms on the Coppersmith lattices (3x to 10x the f64 reduction, which takes 0.07 to 0.23 ms) and 1.8 ms / 3.8 ms on P-256 / P-384 (15 % of the 11 ms / 26 ms f64 reduction). Cost inside `bkz_reduce` (one exact Gram-Schmidt per insertion) was not measured separately.

## 3. Callers (`CALLERS.md`) and test results

- `cargo test --release --lib` (whole library, `--test-threads=2`, binary of the source before a last doc-comment-only edit): exit 0, 3585 passed, 0 failed, 115 ignored, 13 m 36 s wall (`full_lib_final.log`; loadavg 0.75 at start). An earlier whole-library run on the zero-row version before rustfmt gave the same counts (3585/0/115).
- Dependent modules, final source (`ml_dsa_leakage`, `xedni_lift`, `xedni_solver`, `mlwe`, `factoring::rsa_attacks`, `cli::ecdsa`): exit 0, 135 passed, 0 failed on the very last source (138 passed, 0 failed in the run before the doc-comment edit, which also matched `cryptanalysis::mod`) (`dependent_modules_test.log`).
- `cargo test --release --test curve_audit --test lll_degeneracy_probe` (built from the source before the last test-only edits; library code identical): exit 0, 5 + 2 passed.
- Ignored tests of `lattice::` and `hnp_ecdsa::` (`--ignored`, includes both BKZ-12 tests, the 16-bit-bias test and the 4000-bit compress test): exit 0, 4 passed in 20.5 s (`ignored_lattice_hnp.log`).
- P-521 fixtures (`tests/lll_degeneracy_probe.rs`, `#[ignore]`): `probe_p521_hp_timing` recovered the key (244 ms); `probe_p521_lll_hp`: HP recovered 3/3 (292, 225, 238 ms) with `Ok`; the f64 arm returned the new `Err` 3/3 in 45 to 48 ms (it recovered 0/3 before as well; the text of the failure changed from "LLL did not produce a recoverable short vector" to the new message); `probe_p521_hp_m16`: 3/3 recovered (907, 1197, 1126 ms). Logs: `p521_fixtures_run1.log`, `p521_m16_fixture.log`. These ran on a binary with the same library code (loadavg 0.9 to 2.4).
- No existing fixture started returning `Err` except through the findings below. The protected COPRSA binary (`suite/target/release/coprsa_panel`, sha256 `3e656238...1155`) was not rebuilt or touched: all builds used a separate `CARGO_TARGET_DIR` in the session scratchpad.

## 4. Findings (reported, the check was not weakened)

- **F1 (fixed, see D1).** BKZ depended on `lll_reduce` accepting a dependent generating set. Only one existing test (`sieve::progressive_bkz_...`) exercised a BKZ insertion and caught it; `bkz_tests` alone pass with the literal check.
- **F2: the f64 `lll_reduce` reaches `Ok` far outside its documented envelope and the check turns that into `Err`, including in cases where the unreduced output was still useful.** `coprsa_panel` re-run of the 72 reductions of `seeds_addendum.json` with the changed library (binary built from the working tree, sha256 `df07638a...d9e7`, 3.8 s wall, loadavg 2.2; `addendum_rerun.jsonl`, `addendum_compare.txt`): `lll_f64` previously returned `ok` 24/24 and recovered p in 6/24 (all six at 128-bit N, with an exactly unreduced basis); now `reduce_err` 24/24 and recovered 0/24. `lll_hp` changed only on the 384-bit m = 4 cells (3 cells: `ok`/not recovered before, `reduce_err` now; the other 21 HP rows and all 24 `compress` rows identical in status and recovery). `LatticeReduction::default()` is `Lll`, so `coppersmith_partial_p(.., LatticeReduction::default())` now reports no recovery on those 128-bit instances where it recovered p before. Whether that is wanted (the old "success" came from a basis that is not LLL-reduced) is the main session's call.
- **F3: same effect on HNP with the default f64 reducer.** On the P-384 panel (k_bits 288, m = 8, delta 0.75), the f64 `lll_reduce` output was exactly reduced in 2 of 3 instances; in the third (stream `coprsa/item4/hnp/p384/288/8/1`) it has exactly one size-reduction violation (|mu| = 0.5156, no Lovasz violation, so not rounding noise) and the recovery rule of `hnp_ecdsa` (row[m] = +-d*2^l mod n, replicated in the diagnostic, not the library function) finds d in that unchecked output (`f64_diagnostic.txt`). `hnp_recover_key` (f64 `Lll`) on that instance therefore now returns `Err` where the unchecked basis would have yielded d (inferred from the replicated rule; the old library function was not run on it). P-256 (3/3) were exactly reduced. This is one instance of three, a synthetic panel, not an existing fixture.
- **F4: callers that swallow the new `Err`.** `ml_dsa_leakage.rs:502` (`.ok()?`: the attack function returns `None`, indistinguishable from "no key") and `mlwe/sieve.rs:728` (`let _ =`: the basis is used as left, unchanged behaviour). Not edited (outside my paths).
- **F5: `crates/xedni-phase2/src/linalg_lll.rs` defines its own `lll_reduce_hp`**, not covered by this change (no code shared with the suite); its postcondition behaviour was not audited here.
- **F6: `xedni_lift.rs` audit (read-only).** `lll_reduce_hp` at lines 529, 1677, 2155 propagates `Err` with `.map_err(str::to_string)?`. The 3-D point lift (1677) has entries bounded by the bit length of the field prime, far inside the 1.5k-bit envelope unless p exceeds about 2^1500; the other two take caller-supplied integer lattices whose size is not bounded in the file. Its tests pass.

## 5. What was not done

- No before-state run of the whole suite (git stash/checkout/reset were not allowed): "every existing test passes unchanged" is established as the pass of the changed tree plus the one failure (F1) that was caused by the first version and fixed.
- Cost inside `bkz_reduce`; cost at dim above 10 on the HP path (the P-521 m = 16 fixture was not instrumented); no repetition of the probe beyond two runs.
- No reproduction of fplll comparisons, no pcc claim ids (all numbers `[pcc:unverified]`), no benchmark record, no commit.
- Not edited, per scope: `hnp_ecdsa.rs`, `xedni_lift.rs`, `rsa_attacks.rs`, `sieve.rs`, `ml_dsa_leakage.rs`, `coprsa_panel.rs`.

## Commands (all from `/home/user/cryptanalysis/suite` unless noted; `CARGO_TARGET_DIR=<scratchpad>/target4`, a copy of `suite/target`)

| command | exit |
|:--|--:|
| `python3 make_seeds.py` (in `item4/`) | 0 |
| `cargo test --release --lib --no-run` (several times, 4 min each) | 0 |
| first `cargo test --release --lib -- cryptanalysis::ml_dsa_leakage ... cli::ecdsa cryptanalysis::mod` (first version of the check) | nonzero, 1 failed (F1; cargo printed `error: test failed`; exit code not captured because of the pipe to grep) |
| `cargo test --release --lib -- cryptanalysis::lattice:: cryptanalysis::hnp_ecdsa::` (final) | 0 |
| test binary, dependent modules (final) | 0 |
| test binary, whole library (zero-row version, pre-rustfmt) | 0 (3585 passed, 0 failed, 115 ignored) |
| `cargo test --release --test curve_audit --test lll_degeneracy_probe` | 0 |
| `item4_postcondition_probe --ignored` (twice, ITEM4_SEEDS/ITEM4_OUT set) | 0, 0 (11.3 s and 10.0 s wall, user 11.2 s / 9.9 s) |
| `item4_f64_failure_diagnostic --ignored` | 0 |
| `cargo clippy --release --lib --tests` (twice) | 0, 0 |
| `rustfmt --edition 2021 --check suite/src/cryptanalysis/lattice.rs` | 0 |
| `cargo build --release --bin coprsa_panel` (scratch target) | 0 |
| `coprsa_panel run --seeds seeds_addendum.json --out item4/addendum_rerun.jsonl --timeout-secs 600` | 0 |
| ignored tests `lattice::`/`hnp_ecdsa::`; `probe_p521_hp_timing probe_p521_lll_hp`; `probe_p521_hp_m16` | 0, 0, 0 |

Final source sha256 `622078bf...1e598` after a last doc-comment-only edit (softening two doc sentences to "observed"); `final_binary_and_source.sha256` holds it and the sha256 of its test binary. After that edit I re-ran rustfmt --check (clean), clippy (exit 0, 0 lattice.rs warnings), the lattice/hnp_ecdsa test command (24 passed) and the dependent modules (135 passed); the probe, the whole-library run and the integration/ignored runs were on the earlier binary (library code identical; `probe_run.log` is from source sha256 `c65dbf0a...953c`). `lattice.rs` was edited only after `item3/binary.sha256` existed (it was present when this item started; the file the item-3 binary was built from has sha256 `7a1d81e1...` per `item3/binary.sha256`, which equalled the working tree file at the start of this item).

## Coordinator decision on F2/F3 (2026-11-29)

**Keep the strict postcondition on the public `lll_reduce` and `lll_reduce_hp`.** The contract restored here is that `Ok` means "LLL-reduced at the requested delta". The 6/24 f64 recoveries in F2 and the HNP instance in F3 came from bases that are not LLL-reduced: luck on a contract the function did not honour. An honest `Err` lets the caller fall back to `lll_compress` (reduced by construction) or to the HP reducer. `lll_reduce_unchecked` stays private (used by `bkz_reduce`'s insertion step, per D1). Behaviour change for users of the f64 defaults (`LatticeReduction::Lll`, `HnpReduction::Lll`): outside the documented envelope they now return `Err` instead of a silently unreduced basis. F4 (`ml_dsa_leakage.rs:502` maps `Err` to `None`; `mlwe/sieve.rs:728` ignores it) and F5 (`crates/xedni-phase2` has its own `lll_reduce_hp`) stay open in the problem record. All 3,585 library tests pass unchanged (`VERIFY-item4.md`).
