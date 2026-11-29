# `lll_reduce_hp` and `lll_reduce` return `Ok(())` on bases that are not LLL-reduced

- **Status:** `fixed in branch, pending CI` (F4 and F5 also handled, see history) (working tree, not yet committed; local development check, [pcc:unverified])
- **Kind:** implementation gap (missing postcondition check); latent correctness hazard
- **Affected work:** `suite/src/cryptanalysis/lattice.rs` (`lll_reduce`, `lll_reduce_hp`); callers in `hnp_ecdsa`; [COPRSA first local test](../research/rsa_classical_leads_20261129/coprsa/RESULTS.md) and its [verification](../research/rsa_classical_leads_20261129/coprsa/VERIFY.md) (b)6; red-team finding 11 in [RED_TEAM.md](../research/rsa_classical_leads_20261129/RED_TEAM.md)
- **Next action owner:** main session (commit, CI, decide F2/F3 below)
- **Last updated:** 2026-11-29 (item 4, [coprsa/item4/RESULTS.md](../research/rsa_classical_leads_20261129/coprsa/item4/RESULTS.md))

## Problem

We cannot trust an `Ok(())` from `lll_reduce_hp` or `lll_reduce` to mean the basis is LLL-reduced, because both return `Ok(())` with an unreduced basis once entries exceed about 1.5k bits; callers in `hnp_ecdsa` trust `Ok`. Nothing was changed in the PR that found this; the record exists so the hazard is not rediscovered. All numbers are a local development check, not a benchmark record, [pcc:unverified].

Instance family: Howgrave-Graham partial-p lattices (t = m, delta 0.99, m = 3..5, dim 7..11, entries 1.5k to 10k bits) built from RSA-155 and seeded synthetic semiprimes. The routines were built for ECDSA HNP lattices (P-521 envelope), not for this family; the defect is the missing exit check, not the use outside the envelope.

## Evidence and uncertainty

- **Observed:** at N of 511 bits and larger, `lll_reduce_hp` output is exactly LLL-reduced in 14 of 564 reductions, `lll_reduce` (f64) in 0 of 564, and `lll_compress` in 564 of 564 (`coprsa/RESULTS.md`, "H1, falsification clause"; recounted by the verifier from `results.jsonl`, `coprsa/VERIFY.md` (a)). Entries grew 4095 to 9180 bits (1024-bit N) and 8190 to 17398 bits (2048-bit N) with `Ok(())`. The routine works at N of 256 bits or less and fails at 384-bit N with m = 4 (0/3); the post-hoc addendum (`coprsa/seeds_addendum.json`) puts the HP envelope on this family at N <= 256 bits for both m and 384 bits at m = 3.
- **Identical on HEAD:** the verifier compiled HEAD's `lattice.rs` and the working-tree file side by side and got identical `lll_reduce_hp` outputs on 5 of 5 lattices (`coprsa/VERIFY.md` (b)6), so this is not an artefact of the refactor.
- **Derived or proved:** not established; no analysis of the precision at which the fixed-point Gram-Schmidt loses the Lovasz test.
- **Suspected explanation:** fixed-point precision in the Gram-Schmidt update is too small for the entry size, and the loop exits on a stale or inconsistent test instead of reporting failure (conjecture, not tested).
- **Missing capability:** a postcondition check on exit.
- **Does not establish:** that any existing `hnp_ecdsa` call is wrong. The P-521 HNP fixtures were not re-checked for reducedness here.

## What would unblock it

- [x] `lll_reduce_hp` and `lll_reduce` run the exact `is_lll_reduced` on exit (all-zero rows skipped, because `bkz_reduce` feeds a dependent generating set) and return `Err("basis not LLL-reduced at this precision")` when it fails; the basis is left as computed. Measured postcondition cost on the HP path: 1.3 to 2.5 % of the reduction (P-521 HNP, m = 8, dim 10: 5.6 ms on 228 ms; 384-bit N, m = 4: 2.2 ms on 92 ms); local development check, not a benchmark record.
- [x] The P-521 HNP fixtures (`tests/lll_degeneracy_probe.rs`, `#[ignore]`) and a seeded P-384/P-521/P-256 panel pass `is_lll_reduced` on the HP output (P-521: 3/3 fixtures, 3/3 panel; every checked HP result agreed with the exact test); all existing tests pass with the new `Err` path (full library run, `curve_audit`, `lll_degeneracy_probe`, ignored lattice/hnp tests). One existing test (`sieve::progressive_bkz_...`) failed on the first version of the check and led to the zero-row rule.
- [x] A regression test: `lattice::postcondition_tests::hp_rejects_unreduced_384bit_m4_coppersmith_lattice` (three pinned 384-bit-N, m = 4 lattices from `seeds_addendum.json`): `lll_reduce_hp` returns `Err`, `lll_compress` returns `Ok` with an exactly reduced basis; controls inside the envelope and a P-384 HNP lattice stay `Ok`.

## Next discriminating step

- **Action:** add the exit check and run the fixtures above; this is a small Rust change in a separate PR, not part of the COPRSA documentation PR.
- **Inputs and controls:** the five lattices in `coprsa/VERIFY.md` (b)6, plus the P-521 fixtures as the must-still-pass control.
- **Stop condition:** if a fixture that passes today starts returning `Err`, that fixture was already relying on an unreduced basis; record it here instead of loosening the check.
- **Recheck trigger:** any new caller of `lll_reduce_hp` outside `hnp_ecdsa`.

## Resolution and history

2026-11-29: opened from the COPRSA first local test and red-team finding 11; no code changed.

2026-11-29 (item 4, working tree only): exit postcondition added to `lll_reduce` and `lll_reduce_hp` in `suite/src/cryptanalysis/lattice.rs`, tests and callers audit in [coprsa/item4](../research/rsa_classical_leads_20261129/coprsa/item4/RESULTS.md). Status: fixed in branch, pending CI; nothing committed. Open consequences, none resolved here: (F2) the f64 `lll_reduce` now returns `Err` where its unreduced output was still useful: `coprsa_panel` addendum re-run recovered p in 0/24 `lll_f64` reductions against 6/24 before, all six at 128-bit N, and `LatticeReduction::default()` is `Lll`; (F3) on a seeded P-384 HNP panel one instance of three has an f64 output with a single size-reduction violation (|mu| 0.516) from which the key is still recoverable, so `hnp_recover_key` (f64) now returns `Err` there; (F4) `ml_dsa_leakage.rs:502` maps the `Err` to `None` and `mlwe/sieve.rs:728` ignores it; (F5) `crates/xedni-phase2` has a separate `lll_reduce_hp` that was not audited. Coordinator decision 2026-11-29: keep the strict postcondition on both public functions (see coprsa/item4/RESULTS.md, "Coordinator decision on F2/F3"); F4 and F5 remain open.

2026-11-29 (F4/F5 follow-up, working tree only, local development check, [pcc:unverified]):
- F4 closed in working tree. `ml_dsa_leakage::solve_hnp` now calls `reduce_embedding`: on `Err` from `lll_reduce` it restarts from the input and uses `lll_compress`; `None` only if both fail (so `None` still means "no key", never "unreduced basis used"). `mlwe::sieve::measure_gauss_scaling` calls `reduce_for_sieve`: same fallback, and the result is no longer discarded (reduction is only a speed-up for the sieve; on double failure the original basis is kept). Tests `ml_dsa_leakage::tests::reduce_embedding_falls_back_when_lll_reduce_errs` and `sieve::tests::reduce_for_sieve_handles_lll_reduce_err` use a 3000-bit q-ary lattice on which `lll_reduce` really returns `Err` (asserted), plus an injected `Err` and a both-fail case.
- F5 confirmed and fixed in working tree. `crates/xedni-phase2/src/linalg_lll.rs::lll_reduce_hp` had the same silent-`Ok` defect: before the change `Ok` was returned unconditionally after the loop. It now runs an exact integer `is_lll_reduced` (ported from the suite, zero rows skipped) and returns `Err("basis not LLL-reduced at this precision")`. Tests in `linalg_lll::postcondition_tests` include 3000- and 4000-bit q-ary inputs where the routine returns `Err` (asserted at least once) and every `Ok` is exactly reduced. No receipt pins this crate's sources (the only hash file under `experiments/xedni-phase2-20261119/formal/` pins `Phase2Obstructions.lean`). Not changed: `l4_selector.rs:708` still discards the result (`let _ =`), because it only uses the output as float coordinates for a heuristic selector.
