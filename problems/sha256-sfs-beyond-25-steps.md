# SHA-256 semi-free-start collisions beyond 25 steps

- **Status:** `resolved` for the lab's >25-step acceptance criterion; 27-step paths remain open
- **Kind:** proved obstruction (for one 9-step local collision); empirical
  bottleneck (for the derived 27-step path)
- **Affected work:** R3b in `docs/ACTIVE.md`;
  `suite/src/cryptanalysis/sym_techniques/hash/dense_lc.rs`;
  `suite/src/cryptanalysis/sym_techniques/hash/semi_free_start.rs` (module
  docs, "Beyond 20 steps (WP9, round 3b)") `[pcc:unverified]`
- **Next action owner:** unassigned
- **Last updated:** 2026-12-26

## Problem

The lab's previously checked SHA-256 SFS count was 25 steps. A new
schedule-corrected 26-step pair on support `{3,11,12}` closes this acceptance
criterion; the derived 27-step path on `{4,12,13}` remains unsolved. One
9-step local collision cannot pass 25 steps, so the 26-step pair uses a
double perturbation.

Instance: SHA-256 compression reduced to `n` steps with feed-forward,
chaining value chosen by the attacker (published-benchmark setting, toy
target). Acceptance criterion: a pair colliding at `n > 25` and not at `n+1`,
checked through the IR, the crate `u32` reference and a standalone SHA-256.
The 26-step witness passes all three checks; PCC-20261226-d1126c awaits signed
standing `[pcc:unverified]`. This is an internal lab improvement, not a
published-world-record claim.

## Evidence and uncertainty

- **Observed:** the new 26-step pair in `[pcc:unverified]`
  `docs/results/sha256-sfs-26-local.json` passes the standalone Python,
  crate direct/IR and pinned test checks. The prior 25-step pair in
  `dense_lc.rs` (pinned test
  `pinned_dense_pair_collides_at_25_not_26`; construction 96 s,
  `construct_25_step_pair`). For the 27-step path with
  `delta = 0x27f42515` and register targets `tau5 = delta`,
  `tau6 = tau7 = 0`, `tau8 = -delta`: sampled rates about `2^-17`
  (`tau8`), `2^-15..2^-18` (`tau6`), `2^-7` (`tau7`), and zero joint hits of
  `tau6` or `tau7` among `2^20` and `2^24` pairs from lists meeting `tau5` and
  `tau8` (scratch C, not in the crate). SAT (`sat_path_27_double_perturbation`,
  `sat_local_27`, seed 1/2, 1M conflicts each): `Unknown` in all six runs.
  Calibration: the same SAT encoding solves the 25-step path in 13.9 s when its
  register values are given, and is `Unknown` at 1M conflicts without them.
- **Derived or proved:** for a message-difference support `S`, a schedule word
  `t >= 16` outside `S` with exactly one input in `S` must differ (`sigma0`,
  `sigma1` bijective). Exhaustive over single 9-step local collisions
  (`single_lc_bound`, tested): the bound is 25, so 26+ steps need at least two
  disturbances or a state difference spanning more than nine steps. For
  `{4, 12, 13}` the bound is 27 and register equality after step 13 forces
  `Delta A_4 = Delta A_5 = delta`.
- **Suspected explanation:** the chosen `tau` targets (which zero
  `Delta E_5..E_7`) are mutually inconsistent or nearly so; other targets with
  non-zero `Delta E_5..E_7` may be feasible. Unverified.
- **Missing capability for 27 steps:** a characteristic search that chooses
  the register differences of the `{4,12,13}` path and hands register values
  to the path-pinned SAT.
- **What this evidence does not establish:** that a 27-step pair exists or
  that `{4, 12, 13}` is infeasible. The 27-step SAT results are timeouts; the
  rate measurements are bounded samples.

## What would unblock it

- [ ] A register-difference assignment for `E_4..E_9`, `A_4, A_5` satisfying
  `d_5..d_11 = 0` (or a proof that none exists for some `delta`), checked by
  computing both messages through steps 4..13.
- [x] A 26-step pair with `{3,11,12}` passing the three-way check and
  differing at step 27. The separate 27-step `{4,12,13}` route remains open.

## Next discriminating step

- **Action:** test stronger joint register/carry propagation or search a new signed
  characteristic on the schedule-corrected `{4,12,13}` template, including
  deltas beyond the sigma0 fixed point. If a local solution appears, apply
  the `W_4` / `E_11` post-processing described in `dense_lc.rs`.
- **Inputs and controls:** the pinned 26-step pair now provides an additional
  positive control; retain the 25-step `dense_lc.rs` check.
- **Execution limits and stop condition:** under 4 GB RSS, shared 4-core host.
- **Outcomes and next actions:** a local solution leads straight to a 27-step
  attempt; a proof of infeasibility for the zero-`Delta E` targets narrows the
  search to non-zero targets; `Unknown` again leaves this open.
- **Recheck trigger:** a local pair, an exhaustive exact solve, or a solver
  variant that can retain refutations across restarts.

## Resolution and history

- 2026-12-26: a restricted E4/E5-equal carry-aware search found a 13-step
  local pair with `delta=1` on `{3,11,12}`. Actual schedule words W13..W25
  agree and W26 differs. Standalone Python SHA-256, crate direct and IR
  evaluators, and a pinned regression test confirm equal feed-forward outputs
  at 26 steps and unequal outputs at 27. The lab's local count is now 26.
  Witness and exact outputs: `docs/results/sha256-sfs-26-local.json`; frozen
  search and validation: `research/sha2_sfs_local27_20261226/GC13_E45_EQUAL_REPORT.md`
  and `VERIFY26_REPORT.md`. The 27-step route remains open. Claim
  PCC-20261226-d1126c is pending signed standing `[pcc:unverified]`.
- 2026-11-29: opened with the R3b results (25 steps reached; 27-step path
  derived, not constructed).
- 2026-12-26: a frozen 12-trial local-path panel and a separately frozen
  schedule-pinned `{4,12,13}` CNF run found no witness. The latter stopped
  `Unknown` at 5,000,000 CaDiCaL conflicts (458.345 s), with no model. See
  `research/sha2_sfs_local27_20261226/REPORT.md` and
  `research/sha2_sfs_local27_20261226/SCHEDULE_PIN_REPORT.md`. This adds
  bounded search evidence only; the 25-step lab baseline and open problem
  are unchanged.
- 2026-12-26: a separate shifted `{3,11,12}` CNF for a 26-step route also
  stopped `Unknown` at 5,000,000 conflicts (389.772 s), with no model. See
  `research/sha2_sfs_local27_20261226/SHIFT26_REPORT.md`. The 26-step
  route remains open; register-difference assignment is the next bottleneck.
- 2026-12-26: an invertible-prefix reduction removed four shared rounds
  from the `{4,12,13}` CNF (17,724 variables; 75,484 clauses). Its frozen
  solve again stopped `Unknown` at 5,000,000 conflicts (423.798 s), without
  a model. See `research/sha2_sfs_local27_20261226/SUFFIX27_REPORT.md`.
  This reduces encoding size while leaving the register path unsolved.
- 2026-12-26: replacing the last two local rounds with an exact E8/Ch
  correction equation reduced the CNF to 14,376 variables and 61,027
  clauses. Its frozen solve hit the 600-second wall cap before returning a
  verdict or conflict count; no model was produced. See
  `research/sha2_sfs_local27_20261226/REGISTER27_REPORT.md`.
- 2026-12-26: a carry-aware generalized-condition search added exact modular
  differences at A5, E9, W12 and W13. Frozen seed-1 StepOrder, seed-2 StepOrder
  and seed-1 Default probes stopped at 120, 300 and 120 seconds without a
  14-step pair. All three 9-step controls passed. Two retained terminal
  primary-bit branches exhausted on separate continuations; this does not
  refute the full `{4,12,13}` template. See
  `research/sha2_sfs_local27_20261226/GC14_MOD_REPORT.md`,
  `GC14_MOD_SEED2_REPORT.md`, `GC14_DEFAULT_REPORT.md`, and
  `GC14_DEFAULT_RESUME_REPORT.md` in that directory. A solver that retains
  branch refutations or an exact constrained bit-vector search is the next
  discriminating method.
- 2026-12-26: disabling phase-cross restarts in the carry-aware search still
  stopped at 120 seconds without a pair. Full and four-round-reduced Z3
  bit-vector encodings of the same local path both returned `unknown` on
  120-second internal timeouts. The controls passed and no infeasibility
  verdict or model was produced. See `GC14_NO_PHASE_RESTART_REPORT.md`,
  `GC14_Z3_REPORT.md` and `GC14_Z3_SUFFIX_REPORT.md` in
  `research/sha2_sfs_local27_20261226/`.
- 2026-12-26: an opt-in cache of fully refuted phase-1 assignments passed a
  focused matching test, but a strict-phase-order probe failed its 9-step
  positive control at 120 seconds. The 14-step target never entered phase 2,
  so no target no-good was learned or hit before its own 120-second budget.
  This probe is uncalibrated for finding a pair and does not settle the path.
  See `research/sha2_sfs_local27_20261226/GC14_LEARN_PHASE1_REPORT.md`.
- 2026-12-26: explicitly imposing the necessary first-perturbation
  differences `dA4=dE4=delta` in the 14-step carry-aware search still reached
  its 120-second budget without a pair; the 9-step control passed. A frozen
  root comparison found zero changed primary bit masks from these two added
  constraints, so they offered no observed pre-branch pruning. The full
  template remains open. See `GC14_EARLY_MOD_REPORT.md` and
  `GC14_ROOT_COMPARE_REPORT.md` in `research/sha2_sfs_local27_20261226/`.
- 2026-12-26: the shifted `{3,11,12}` 13-step carry-aware local search for
  a possible 26-step route passed its 9-step control but stopped `Budget`
  after 120 seconds and 209,799 decisions without a pair. Seven required
  modular differences remained individually compatible at the terminal
  branch; this does not establish their joint feasibility. See
  `research/sha2_sfs_local27_20261226/GC13_SHIFT26_REPORT.md`.
- 2026-12-26: schedule corrections for `{4,12,13}` allow arbitrary `delta`
  with `d12=-Delta sigma0(W4)` and `d13=-delta`; the fixed-point delta was
  a convenience. A frozen root screen selected `delta=1` from two
  alternatives. Its 14-step search passed the 9-step control and reached
  phase 3 once, but timed out without a pair. The traced phase-3 signed
  characteristic exhausted on a separately frozen, weaker parsed
  continuation after 36 decisions. This refutes that retained branch, not
  all delta-one paths. See `DELTA_ROOTS_REPORT.md`, `GC14_DELTA1_REPORT.md`,
  `GC14_DELTA1_TRACE_REPORT.md`, and `GC14_DELTA1_PHASE3_REPORT.md` in
  `research/sha2_sfs_local27_20261226/`.
- 2026-12-26: a second frozen delta root panel selected `delta=2` by fewest
  open primary bits. Its 14-step follow-up passed the 9-step control but
  stopped `Budget` after 120 seconds and 266,877 decisions, reaching phase 2
  without a pair. Lower root openness did not yield a deeper phase than the
  delta-one probe. The route remains open; root census alone is not a useful
  selection criterion for another sweep. See `DELTA_PANEL2_REPORT.md` and
  `GC14_DELTA2_REPORT.md` in `research/sha2_sfs_local27_20261226/`.
- 2026-12-26: deterministic root-level singleton probes of A5/E9 low bits,
  then all bits of seven constrained words, found no refuted pair value for
  either `delta=1` or `delta=2`. The complete panels tested 760 and 748
  allowed values. This exact root probe does not strengthen propagation;
  the next method needs phase-specific or joint register/carry constraints.
  See `GC14_PROBE_REPORT.md` and `GC14_PROBE_FULL_REPORT.md` in
  `research/sha2_sfs_local27_20261226/`.
- 2026-12-26: the retained delta-one phase-3 signed characteristic yielded
  82 refuted singleton pair values among 2,501 tested after parsing; both
  values of 35 equal bits were individually refuted. This independently
  refutes that one signed branch through failed-literal propagation, agreeing
  with its 36-decision continuation. A full literal scan cost 3.425 seconds,
  much more than the 0.050-second continuation, so an opt-in capped method
  needs a search-cost comparison before use. See
  `research/sha2_sfs_local27_20261226/GC14_PHASE3_LITERALS_REPORT.md`.
- 2026-12-26: an independently encoded, word-tracked Z3 check of that same
  retained signed branch returned `unknown` at a 30-second timeout and
  produced no core. This is a bounded solver outcome; the earlier
  generalized-condition refutation still applies only to that branch. See
  `research/sha2_sfs_local27_20261226/GC14_PHASE3_Z3_REPORT.md`.
- 2026-12-26: the shifted `{3,11,12}` 13-step route for a 26-step
  collision was retested with sparse `delta=1` and the exact schedule
  corrections `dW11=-sigma0(1)`, `dW12=-1`. Independent schedule expansion
  confirmed equality through W25 and difference at W26. The carry-aware
  target passed its 9-step control but stopped `Budget` after 120 seconds
  and 353,516 decisions in phase 2 without a pair. See
  `research/sha2_sfs_local27_20261226/GC13_DELTA1_SHIFT26_REPORT.md`.
- 2026-12-26: a sparse E-register subpath of the fixed delta-one 26-step
  route contradicted at root. An ablation isolated `E6` equality with
  `dE7=2` as the minimal contradictory added pair of conditions. Removing
  `dE7=2` left an `E4=E5=E6`-equal root that propagated but exhausted in
  six carry-aware search decisions, refuting that restricted subpath.
  Single-sign probes forced E3 and E8 bit 0 to `n`, but both signs together
  still propagated; the short exhaustive continuation remains the decisive
  result. The unrestricted route is open. See `GC13_SPARSE_E26_REPORT.md`,
  `GC13_SPARSE_E_ROOT_REPORT.md`, `GC13_E456_EQUAL_REPORT.md`,
  `GC13_E456_SIGN_REPORT.md` and `GC13_E456_JOINT_REPORT.md` in
  `research/sha2_sfs_local27_20261226/`.
