# The Rust suite cannot act as a validation gate: two tests never terminate, and the documented gates strip the checks that fire

- **Status:** `open`
- **Kind:** implementation gap (two non-terminating tests; nine violated
  internal invariants) + access/tool limit (the gate commands the contract
  specifies cannot observe this class of defect)
- **Affected work:** `cryptanalysis-suite`'s library test target as a whole; the
  pinned `docs/ACTIVE.md` item "Unblock the IC suite tests"; the CI job proposed
  in [the plane-trigonal record](highgenus-plane-trigonal-seed-regression.md),
  which this record corrects; any claim resting on "the Rust suite is green",
  including the session-local `cargo test --release --lib` discipline that
  record describes as the only continuous coverage.
- **Next action owner:** the repository owner (whether a suite CI job is added,
  and in which profile); the owning threads of `sym_techniques::trails`,
  `highgenus::cm_jacobi`, `highgenus::quartic` and `highgenus::fpext` for their
  own tests
- **Last updated:** 2026-12-15

## Problem

We cannot establish that the Rust suite is green, or read why any part of it is
red, because **two tests never terminate** — so the run never prints
`test result:` and libtest never flushes the `failures:` block — and because the
gate commands the contract specifies (`cargo test --release`,
`cargo clippy --release`, AGENTS.md "Rust first") **compile out the checks that
are actually firing**. The two defects compound: the first makes failures
undiagnosable, the second makes nine of them invisible.

The instance is `cryptanalysis-suite`'s lib test target at commit `51aa50890`
(4,519 tests, 0 benchmarks), built debug (`cargo test --lib --no-run`) and run
from the binary directly. The two sites that matter for the second defect,
`cm_jacobi.rs:182` and `quartic.rs:1454`, are byte-identical on `origin/main`
(checked at `63ec19cff`), so the second defect is a property of current `main`
and not of a stale checkout.

This blocks the affected work in a specific way: the pinned item directs a
session to repair a build that already works, while the condition that actually
prevents the suite from reporting is absent from it. And the CI job the
plane-trigonal record proposes — `cargo test --release --lib` — would, as
specified, not surface any of the nine violated invariants. Whether it would
also meet the two non-terminating tests is **not established**: the hang was
observed in debug only (see the limits below).

## Evidence and uncertainty

- **Observed:**
  - **Non-termination, bounded by complement.** Two runs of the lib test binary
    `cryptanalysis_suite-e663c45beeb95358` (debug, `51aa50890`). Run 1 reported
    3,307 of 4,519 (3,174 ok / 116 ignored / 17 failed) before a 40-minute cap,
    with no `test result:` line. Run 2 was given the exact complement computed by
    `comm` against `--list` (1,280 names, of which 68 were already reported in
    run 1 — 55 `ignored, <reason>` and 13 `- should panic`, two name-formatting
    flaws in the extraction, all of them already ok or ignored and so unable to
    affect any failure count) and reported 1,278 of 1,280. Distinct reported
    across both runs: 3,307 + (1,278 − 68) = **4,517 of 4,519**. The two never
    reported are exactly:

        cryptanalysis::sym_techniques::trails::tests::milp_present_bit_level_reaches_2_rounds_shortfall_vs_published_5
        cryptanalysis::sym_techniques::trails::tests::sat_agrees_with_value_engine_on_toyspn

    This is the complement of what completed, not an inference from a stack or a
    profiler. `[pcc:unverified]`
  - **Failure output is destroyed by the hang.** Neither run's log contains a
    `failures:` block or a single panic line, because libtest buffers per-test
    output and emits it only at termination. Every failure in a full-suite run is
    therefore knowable by name and not by reason. `[pcc:unverified]`
  - **Nine debug-only assertion violations.** A terminating targeted run of ten
    named tests (`--exact`, 50 GB disk free, binary rebuilt to the identical
    fingerprint `e663c45beeb95358`) gave `test result: FAILED. 0 passed;
    10 failed; 0 ignored; 4509 filtered out; finished in 7.61s`, and — because it
    terminated — the panics:

        cm_jacobi.rs:182:50   debug_assert!((0..d).all(|k| num[k] == -q[k]))        7 tests
        quartic.rs:1454:17    debug_assert_eq!(b, 0)   (left: 1, right: 0)          2 tests
        fpext.rs:490:12       arithmetic in the lazy-path guard                     1 test

    Ten failures, three sites. `[pcc:unverified]`
  - **Profile dependence.** There is no `[profile]` section in `suite/Cargo.toml`
    or any root manifest, so Rust's defaults apply: `debug_assertions` and
    overflow checks on in dev/test, off in release. A sibling session's
    `cargo test --release` run of the 175-test `highgenus::` subset found the same
    tests **green**, terminating in 148.56 s, with only
    `plane_trigonal::tests::genus_four_plane_line_rows_feed_a_verified_dlp` red
    (the subject of the companion record). Red in debug, green in release, same
    tree. `[pcc:unverified]`
  - **Still present on `main`.** `cm_jacobi.rs:182` and `quartic.rs:1454` are
    byte-identical at `origin/main`. `quartic.rs:1454` is immediately followed by
    `if b == 0 {` — the code asserts the invariant and then branches on its
    negation, so the author treated `b != 0` as reachable.
  - **The `fpext` site is pre-existing, not the recent `--fast-fq-mul` work.**
    The panic line `if ((p - 1) as u128).pow(2) * (2 * k as u128) < (1u128 << 63)`
    sits at `fpext.rs:513` on `main` inside `pub fn mul_slices`, outside both
    hunks of `a0cab890a` (`@@ -17,11 +17,34 @@`, `@@ -540,11 +563,43 @@`, 55
    insertions and 0 deletions). Established by diff.

- **Derived or proved:** the overflow mechanism at `fpext.rs:513`. With `p: u64`,
  `((p-1) as u128).pow(2)` alone fits `u128`, but `× 2k` exceeds it once
  `(p-1)²·2k >= 2^128` — about `p >= 2^63` at `k = 2`, `p >= 2^60` at
  `k = MAX_K = 128`. Under release semantics the product **wraps**, and a wrapped
  value can land below `2^63`, so the guard returns true and the lazy path runs
  outside the validity domain its own comment states ("every accumulator stays
  below 2k·(p−1)² < 2^63"). This is a derivation about the expression, not an
  observation of a wrong result. `[pcc:unverified]`

- **Suspected explanation:** for the two non-terminating tests, unbounded MILP/SAT
  search rather than deadlock — conjecture only, from their names and subject
  matter. What would distinguish it: running either alone under a timeout and
  observing whether it makes progress (solver iteration counts) or blocks. Not
  done here.

- **Missing capability:** (1) a decision on which profile a suite CI job should
  run, since the two profiles observe disjoint defect sets; (2) a terminating
  suite, without which no CI job in any profile can report; (3) the owning
  threads' judgement on whether each fired assertion is a stale assertion or a
  real invariant violation — not determinable from the panic alone.

- **What this evidence does not establish:**
  - **It does not establish that release-mode output is wrong.** A fired
    `debug_assert` shows the asserted invariant does not hold at that point;
    release omits the check and execution proceeds. Whether any incorrect value
    reaches a result is **not** shown here and needs separate work.
  - It does not establish that the `fpext` overflow has ever been reached. It
    requires large `p` with `k >= 2`; the nearby F_{p²} study ran `p` = 101, 163,
    197, nowhere near the threshold. Whether anything in the repository exercises
    extension fields at `p >= 2^60` was not checked.
  - It does not establish a total failure count. 4,517 of 4,519 were reported;
    whatever the two non-terminating tests would report is unknown, permanently so
    for the runs described here.
  - The 28 distinct failures counted across the two runs are a **debug-profile**
    count and are not comparable with any release-profile figure, including the
    "5 real failures" in the pinned item, whose profile is not stated.
  - **It does not establish that the hang occurs under `--release`.** Both runs
    here were debug (`cargo test --lib --no-run`, no `--release`). No full-lib
    release run to completion has been done by this session or, as far as is
    known, by any session in this batch: a sibling's clean 148.56 s termination
    covered the `highgenus::` subset, which excludes `sym_techniques::trails`
    entirely. The companion record asserts at its lines 44-46 that the
    cipher-registry session ran the full lib under `cargo test --release --lib`
    on every increment as recently as 2026-12-08, which if accurate suggests
    release was terminating then. Two readings remain open and are not
    distinguished here: the hang is debug-specific, or it postdates 12-08. A
    full-lib release run to completion would settle it, and the profile decision
    above turns on the answer. Note also that the companion record's bisect was
    filtered to one test path, so it bears on termination not at all.
  - It does not establish when the nine began firing. No bisect was run.
  - Everything was measured at `51aa50890`, 84 commits behind `63ec19cff` at the
    time; this is immaterial for the two sites confirmed byte-identical on `main`
    and unverified for anything else.

## What would unblock it

- [ ] The two `sym_techniques::trails` tests terminate, or are bounded (an
      explicit iteration/time cap that fails rather than hangs), or are marked
      `#[ignore]` with a recorded reason. Acceptance: a full `cargo test --lib`
      run prints a `test result:` line and a `failures:` block. This is necessary
      before a **debug** CI job can report at all; whether a release job is
      affected is the open question below.
- [ ] The owner decides the profile question for a suite CI job, knowing the two
      profiles see disjoint defects: a release job sees the `plane_trigonal`
      regression but none of the nine; a debug job sees the nine but is slower and
      exercises paths release never takes. Acceptance: a workflow running
      `suite/` tests on PRs touching `suite/**`, with its profile recorded and the
      known-failing set enumerated at the time it lands. This supersedes the
      release-only proposal in the companion record.
- [ ] Each of the nine is classified by its owning thread as a stale assertion or
      a real invariant violation, with the three sites triaged separately rather
      than as nine independent failures. Acceptance: for each site, either the
      assertion is corrected with a reason, or a defect record is opened.
- [ ] `fpext.rs:513`'s guard is made overflow-safe (for example comparing
      `(p-1)²` against `2^63 / 2k`, or using `checked_mul`). Acceptance: a unit
      test at a `p` and `k` that currently wraps, asserting the slow path is
      chosen.

Meeting the first is necessary for any of the others to be observable in CI.
Meeting all four would make the suite capable of acting as a gate; it would
**not** retroactively validate any past "suite green" claim, since those were made
under a profile that could not see the nine and under a run that could not
terminate.

## Next discriminating step

- **Action or proof obligation:** run each of the two non-terminating tests alone
  under a timeout and record whether it progresses or blocks. This decides
  "unbounded search" against "deadlock", which determines whether the fix is a
  bound or a correctness fix, and it is the cheapest step that moves anything.
- **Inputs and controls:** the two test names above; the lib test binary at a
  recorded commit; a control of any fast `sym_techniques` test in the same run to
  show the harness itself is live. The alternative explanation — that the harness
  or the machine stalled rather than the tests — is weakened by 4,517 of 4,519
  completing around them, but is not eliminated for a single-test run.
- **Execution limits and stop condition:** one bounded run per test; stop at the
  timeout and record the outcome as inconclusive rather than extending it. No
  campaign.
- **Outcomes and next actions:** progress under timeout points at a bound as the
  fix and makes `#[ignore]` a stopgap; no progress points at deadlock and at a
  correctness fix; a harness-level stall would redirect to the harness and
  invalidate the "two tests" framing, which should then be corrected here.
- **Recheck trigger:** any commit touching `suite/src/cryptanalysis/sym_techniques/`,
  `suite/src/highgenus/{cm_jacobi,quartic,fpext}.rs`, or the addition of a suite
  CI workflow.

## Resolution and history

- 2026-12-15: recorded by a Claude Code session (`session_01QejjAx8igL9DcrF4s2bua9`)
  as a follow-up to the `--comb-once` feasibility null (PRs #2939, #2945, #2946),
  from measurements taken while verifying the pinned suite-tests item rather than
  from new research. The release-profile comparison and the `plane_trigonal`
  release result are a sibling session's measurements, credited as such. A
  consolidated note by the orchestrating session is at `26275f75f` on
  `claude/upbeat-darwin-pckteq`; this record is the tracked form and supersedes it
  where they differ. No test was fixed, no engine behaviour changed, and no
  bisect was run. Unresolved.
