# Genus-four plane-trigonal seeded test stale after the lattice_index fix; no CI runs the Rust suite

- **Status:** `open` (`open`, `investigating`, `resolved`, or `superseded`)
- **Kind:** implementation gap (a stale fixed-seed test claim) + access/tool limit
  (no CI workflow executes the Rust suite's tests, so deterministic Rust-side
  regressions are invisible to CI)
- **Affected work:** `highgenus::plane_trigonal::tests::genus_four_plane_line_rows_feed_a_verified_dlp`
  (`suite/src/highgenus/plane_trigonal.rs`, panic at line 1611); the highgenus
  decomposition research thread that produced `66aae4523` and the 12-07/12-08
  WIP commits (`aad2daf86`, `2127e651b`, `4f00c75c7`, `334b6c71e`, `c21c36788`,
  `940bd475a`); every Rust-suite verification claim that relies on CI.
- **Next action owner:** the highgenus decomposition research thread (test
  re-aim); the repository owner (whether to add a suite-test CI job)
- **Last updated:** 2026-12-21

## Problem

The deterministic test
`genus_four_plane_line_rows_feed_a_verified_dlp` has failed on `main` since
commit `66aae4523` (2026-12-05 22:12, "highgenus: resumable multi-process
relation collection; independent-row minors in lattice_index"): the
`chart.direct_target_relation(&curve, &base, &smooth_target, &mut rng).unwrap()`
at `plane_trigonal.rs:1611` receives `None` for `smooth_target = 2·d1`. The
test's claim that "a separate subgroup target has degree-one normalized
support" is a property of the seeded index-calculus trajectory that existed
before `66aae4523`; the commit's intentional `lattice_index` fix (greedy
independent-row minors instead of raw random subsets) changed that trajectory.
The failing claim is stale, not evidence of a new bug — every assertion before
line 1611 (Hasse–Weil containment, `n > 7`, the k = 7 DLP with replay
verification) still passes at the culprit and at every descendant. Whether the
owning thread wants the test re-aimed at a searched smooth target, or reads
the trajectory shift as a signal about the new lattice behavior, is the
thread's decision; this record hands over the bisect and the mechanism so the
decision is one step away.

The record also documents the systemic reason the regression sat unnoticed for
three days (seven commits, including work committed this morning): **no CI
workflow runs the Rust suite's tests.** `suite/` (package `cryptanalysis-suite`)
is a standalone package outside every Cargo workspace; `ci.yml`'s build jobs
run `ctest` (the C suite); `bindings.yml` runs `cargo test --workspace` but
with `working-directory: bindings/rust` — the bindings workspace, not the
suite; `hashed-ecdl-tensor.yml` is path-filtered to `bindings/` and its
`-p cryptanalysis` is the bindings crate. The only continuous coverage of the
Rust suite has been session-local `cargo test --release --lib` discipline (the
cipher-registry session ran the full lib on every increment and reported this
failure as a known pre-existing one).

## Evidence and uncertainty

- **Observed:** bisect over `cargo test --release --lib
  highgenus::plane_trigonal::tests::genus_four_plane_line_rows` on detached
  checkouts (each result below is the recorded test outcome for that commit):

  | Commit | Date | Contains `66aae4523`? | Result |
  | --- | --- | --- | --- |
  | `75d888df3` | 12-01 23:41 | no | pass |
  | `e319620e9` | 12-05 20:08 | no | pass |
  | `997bc7049` | 12-05 21:37 | no (direct parent of the culprit; docs-only) | pass |
  | `66aae4523` | 12-05 22:12 | **is the culprit** | **fail** |
  | `a976ff3bd` | 12-06 16:00 | yes (main, via `0808c74ab`) | fail |
  | `c554dfcc6` | 12-07 01:07 | no (decomposition branch, pre-merge base) | pass |
  | `4fb98461d` | 12-07 01:14 | yes (merge; message "tests pending") | fail |
  | `aad2daf86` | 12-07 07:33 | yes | fail |
  | `4f00c75c7` | 12-07 11:43 | yes | fail |
  | `8bc926136` | 12-08 04:35 | yes (`940bd475a^`) | fail |
  | current `main` and the cipher-stack tips | 12-08 | yes | fail |

  The test was added 11-28 (`194438a8b`, "Verify genus-four seeded plane-line
  DLP") and was green at `75d888df3` (12-01), the last commit that touched
  `plane_trigonal.rs`. Guard instrumentation (temporary, reverted; not part of
  this record's diff): the first guard of `direct_target_relation` returning
  `None` is `curve.decompose(target, factor_base.bound, rng)` with
  `bound = 1`; `decompose` returns `None` when the target ideal's norm is not
  `bound`-smooth (`c34.rs` `decompose`: `!n.is_smooth(bound, k)`) or when a
  place above a support prime is not covered. The failure is deterministic
  (fixed seed `0x2026_04d1`, genus-4 superelliptic curve over F₁₇, n = 3) and
  reproduces on a clean tree. [pcc:unverified]

- **Derived or proved:** the mechanism. `66aae4523` changed `lattice_index`
  (`suite/src/highgenus/ic.rs`): the old code took a raw random subset of rows
  as a maximal minor — often singular when rows repeat or relations are few —
  and returned the gcd of the few nonsingular minors, which the commit message
  documents as a meaningless huge multiple (a 330-bit index on an 85% subset of
  a genus-23 curve whose index is 37 bits). The new code picks each minor from
  rows independent modulo 2⁶¹−1 (greedy elimination in a random order —
  nonsingular by construction) and returns `Err(Exhausted)` when the relations
  do not span the factor base. RNG consumption is unchanged (the same
  Fisher–Yates shuffle), but the chosen minors differ, so the lattice gcd
  differs, so the seeded index-calculus outputs (relations, order candidate,
  the `d1` derivation) differ, so `2·d1`'s norm is no longer 1-smooth and
  `decompose` returns `None`. The k = 7 DLP assertions still pass at the
  culprit, so within this instance the new lattice behavior is self-consistent.

- **Suspected explanation:** the owning thread regards the test re-aim as its
  own in-flight work — the 12-07/12-08 commits (including one this morning at
  04:51) landed with the test still failing, and the merge `4fb98461d` says
  "builds, tests pending". What would distinguish this from "the thread is
  unaware": the thread's own next commit touching `plane_trigonal.rs` or
  `lattice_index`.

- **Missing capability:** (1) the owning thread's intent decision on how to
  re-aim the test (or whether the trajectory shift signals an intended
  behavior change); (2) a CI job covering the Rust suite — proposed below, an
  owner decision, deliberately not applied here.

- **What this evidence does not establish:** it does not prove the new
  `lattice_index` correct in general (the test's k = 7 replay verifies on this
  one instance only); it does not establish whether the order candidate itself
  changed or only the `d1` derivation (the test asserts `within_hasse_weil`
  and `n > 7` before the failure, both pass); it does not establish whether
  the OpenSSL-header failure (`openssl_independent_binary_group_control_matches_first_witnesses`,
  the other known pre-existing full-lib failure) passes in a CI environment —
  untested, because no CI job runs it.

## What would unblock it

- [ ] The owning thread re-aims the test so it no longer asserts a
  trajectory-specific smoothness claim: e.g. search a small multiplier `k`
  (2, 3, 5, 7, …) — or re-derive `d1` — for which `k·d1` decomposes over the
  factor base with degree ≤ 1 support under the new `lattice_index`, and assert
  with the searched target; or stabilize the `d1` derivation against
  minor-selection changes (construct `d1` directly rather than through the
  relation-driven walk). Acceptance: `cargo test --release --lib
  highgenus::plane_trigonal::tests::genus_four_plane_line_rows` green on
  `main`, with the test still exercising `direct_target_relation` and the
  seeded second index-calculus run. If instead the order candidate shifted in
  an unintended way, revisit `lattice_index` (least likely: the k = 7 replay
  verifies).
- [ ] Owner decides on the CI gap. **Addendum 2026-12-21: the workflow already
  exists and is switched off, so this is a re-enable rather than a new job.**
  `.github/workflows/suite.yml` carries a `Test` step that runs exactly
  `cargo test --release --lib` with `working-directory: suite`, inside its
  `Rust MSRV 1.87` job, and it triggers on `push` and `pull_request` to `main`
  with no path filter. The GitHub API reports that workflow as
  `state: "disabled_manually"`, last updated `2026-10-12T22:02:45Z`, and its
  newest run of 4,492 total is `2026-10-12T21:58:23Z` — so nothing in it has
  run for over two months, which is the mechanism behind this record's
  "no CI workflow runs the Rust suite's tests". Two caveats before re-enabling.
  First, the step is `--lib` only, so re-enabling would still not run the
  suite's **binary** or **integration** tests; `make suite-test` runs a bare
  `cargo test --release`, which covers all targets, so the Makefile and CI
  disagree about what "the suite's tests" means. Second, `main` is carrying
  dozens of failing checks independently of this, so the job would go red at
  once and should land non-required, exactly as this item already advises.
  `[pcc:unverified]`

Meeting the first condition resolves the red test and removes the stale claim;
meeting the second makes any future deterministic Rust-side regression visible
without a session-local full-lib run. Neither condition retroactively
establishes the correctness of the new `lattice_index` beyond the instance the
test covers.

## Next discriminating step

- **Action or proof obligation:** the owning thread's choice among the three
  fix directions; for the CI gap, the owner's decision. No further bisect
  evidence is needed — the culprit is pinned to `66aae4523` with a passing
  direct parent and a failing culprit.
- **Inputs and controls:** the bisect table above; the test's fixed seed and
  curve identity (genus-4 superelliptic over F₁₇, n = 3, factor-base bound 1);
  the alternative explanation "the new `lattice_index` has a bug the test
  caught" is weakened by the k = 7 replay verifying but not eliminated.
- **Execution limits and stop condition:** none needed — the diagnosis is
  complete; the fix is the owning thread's research decision.
- **Outcomes and next actions:** a re-aimed test restores the green suite and
  this record resolves with a link to the fix commit; a `lattice_index`
  revisit that changes behavior would need its own trajectory checks; a "wontfix
  on the test" decision should be recorded here as a resolution note.
- **Recheck trigger:** new commits touching `suite/src/highgenus/` (the thread
  is active — last commit 12-08 04:51), or the owner's CI decision.

## Resolution and history

- 2026-12-08: recorded by the cipher-registry OpenCode session. Bisect
  evidence collected on detached checkouts (table above); guard instrumentation
  temporary and reverted (working tree clean of it); the test file gains only a
  pointer comment to this record in the same PR. No code behavior
  changed. Unresolved.

- 2026-12-15: **two statements in this record need reading alongside
  [the suite non-termination and profile-blindness record](suite-tests-non-termination-and-profile-blindness.md).**
  Its text above is preserved unchanged; the corrections are stated here rather
  than edited in. (1) "at recording time the known pre-existing failures are the
  one above and the OpenSSL-header one" holds for a **release** build only: a
  debug build of the lib test target at `51aa50890` has nine further failures at
  three sites (`cm_jacobi.rs:182`, 7 tests; `quartic.rs:1454`, 2 tests; both
  byte-identical on `origin/main`), which `cargo test --release` strips because
  they are `debug_assert!`s, plus an overflow panic at `fpext.rs:513`.
  (2) The CI proposal in "What would unblock it" — a workflow running
  `cargo test --release --lib` in `suite/` — would, as specified, **not surface
  any of those nine**. Whether it would also meet the two tests that never
  terminate in debug
  (`sym_techniques::trails::tests::{milp_present_bit_level_reaches_2_rounds_shortfall_vs_published_5,
  sat_agrees_with_value_engine_on_toyspn}`) is **not established**:
  non-termination was observed in debug only, and this record's own account
  above of the cipher-registry session's full-lib release runs suggests release
  may terminate. A full-lib release run to completion has not been done and
  would settle it. The profile question is therefore a decision with
  consequences, not a default, and is tracked in the companion record. This note changes no conclusion of this record: the `plane_trigonal`
  bisect to `66aae4523` stands, and a sibling's release run independently found
  that test red where the other ten were green, which is consistent with the
  bisect and makes it the profile-independent failure of the set.
  `[pcc:unverified]`
