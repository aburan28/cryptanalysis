# Merge queue blocked: required `gate` context ungeneratable + required `records` red on pre-existing debt

- **Status:** `open` (`open`, `investigating`, `resolved`, or `superseded`)
- **Kind:** access/tool limit (ruleset configuration — no agent-side fix exists)
  + implementation gap (pre-existing record debt on `main`)
- **Affected work:** every pull request targeting `main` — in particular the
  session's 29 open cipher-registry / diagnosis PRs (#2502–#2532, all
  MERGEABLE-conflict-free with auto-merge enabled), whose landing is blocked.
- **Next action owner:** the repository owner (ruleset decision + records-debt
  decision)
- **Last updated:** 2026-12-08

## Problem

Every main-targeted pull request is blocked (`mergeable_state=blocked`;
29/29 verified) and cannot auto-merge, for two independent owner-level reasons:

1. The active ruleset ("main: pull request, analysis, merge commits", id
   25796910) requires the status contexts `store`, `gate`, `records` — but **no
   workflow in the repository can produce a context named `gate`** (exhaustive
   job-id and job-name enumeration across all workflows; the context appears on
   none of the 29 PRs, and no check-run named `gate` exists on any recent
   commit of the last merged PR #2501). A required check that never appears
   holds the PR indefinitely.
2. The required `records` check **fails repo-wide on pre-existing debt on
   `main`**: 706 raw-file-missing failures across 8 records from Nov 21–27,
   plus 1 "still open" failure for the Dec-4 record (another thread's
   explicitly in-progress work). The failing records' raw files are not in Git;
   the records cite content-addressed S3 keys, but the artifact store is
   unreachable from agent sessions (no `ARTIFACTS_AWS_*` credentials; the local
   profile 403s), so the debt cannot be honestly repaired from here.

The ruleset was updated at **2026-12-08 10:51:21 UTC — one second after #2501
merged** (the last merge), and the ruleset lists no bypass actors; the morning's
merges therefore happened under the previous configuration. The merge tooling
has been idle since 10:51 UTC. Even PRs whose `records` check reports
`skipping` are blocked (14 such PRs), so the missing `gate` context alone holds
them; `records=fail` additionally holds the other 15.

## Evidence and uncertainty

- **Observed:** ruleset API (`required_status_checks.contexts` =
  store/gate/records; `updated_at` 2026-12-08T10:51:21Z; `bypass_actors`
  empty); mergeable-state sweep of all 30 open PRs (29 `blocked`, 1
  `unstable` — the latter has a non-main base, outside the ruleset);
  check-run queries for #2532 (`store=success`, `records=failure`, no `gate`
  check-run or legacy status); workflow enumeration (no job id or display name
  `gate`; `bench-records.yml` has exactly one job, `records`; the gate-flavoured
  jobs are `research-gate`, `pcc-gate`, `analysis-gate-tests` — all pass on the
  queue, but none is named `gate`); `git diff origin/main...HEAD --
  benchmarks/` empty for the cipher-stack branches; the 8 failing records last
  touched 11-21 (`f5193e7fc`), 11-24/11-27 (`5699d9ada` and siblings), and the
  open one 12-04 (`46827c4a3`, "in progress, not a result"); referenced raw
  files absent from `origin/main`; records-failure breakdown per CI log:
  fp-m31-five-leads 297, fp-m31-local 126, m31-e2e-integrated 106,
  m31-e2e-m2 78, m31-native-local 42, mitm-coset-filter-ratchet 26,
  m31-coordinate-priority-local 19, fp-m31-degree16 11, pkm-rr-phase1-jobs1 1
  (open record); review-based blocking ruled out (#2512: no reviews, no
  unresolved threads, no comments; commits attributed). [pcc:unverified]
- **Derived or proved:** the `records` check runs repo-wide
  (`benchrec.py check --base origin/main` validates all records and the
  progress report, not just the PR diff), so every PR inherits the debt
  regardless of its content. CI runs the check without `--verify-s3` (no S3
  credentials in CI), so a passing `records` requires the raw files to be in
  Git, in a `.artifacts.json` manifest, or marked uploaded — none of which can
  be honestly established from an agent session for these records.
- **Suspected explanation:** the 10:51:21 UTC ruleset update (owner tooling)
  added or changed the required contexts, and the tooling went idle immediately
  after. Whether `gate` is a typo for one of the existing gate jobs, an
  intentional policy awaiting a records fix, or a leftover from a renamed
  workflow — unknown; the owner's context decides.
- **Missing capability:** `ARTIFACTS_AWS_*` credentials (to establish whether
  the 706 cited raw objects exist in S3 — i.e. whether the debt is repairable
  by manifest marking — or the data is lost); ruleset administration (not
  agent-side).
- **Local repairability checked (2026-12-08, recording host):** the cited raw
  files are NOT on this machine either —
  `suite/docs/ic/runs/m31-e2e-20261127/` exists (RESULTS.json, REPORT.md, the
  m2 protocol/runner files, tracked in Git) but the cited `m2/raw/` subtree is
  absent; `benchmarks/20261121-mitm-coset-filter-ratchet/` is absent entirely;
  `benchmarks/20261127-m31-e2e/` holds only rendered artifacts (SVG/PNG/PDF),
  not cited raw data. Combined with the absent `ARTIFACTS_AWS_*` credentials
  (local profile 403s on the artifact store), the records debt is unreachable
  from this machine by every sanctioned route (`benchrec.py upload` and
  `artifacts.py push` both need the files). The owner's options: recover the
  raw files from the original run hosts, or repair the records another way.
- **What this evidence does not establish:** it does not establish that the raw
  objects are absent from S3 (unverifiable from here); it does not establish
  the intent behind the ruleset change; it does not establish that the 8+1
  failing records are the complete future set (the debt grows with any record
  whose raw files are not stored).

## What would unblock it

- [ ] Owner: fix the ruleset's required contexts — remove `gate`, or point it
  at a context some workflow produces (`research-gate` / `pcc-gate` /
  `analysis-gate-tests` all pass on the queue) — or provide the workflow `gate`
  is meant to name.
- [ ] Owner (or the records' threads): resolve the `records` debt — upload the
  8 records' raw files from their original hosts, or write `.artifacts.json`
  manifests / mark them uploaded once S3 existence is verified — and close or
  complete the Dec-4 record — or drop `records` from the required contexts
  until the debt is resolved.
- Acceptance: a main-targeted PR with `store=pass` reaches
  `mergeable_state=clean` or `unstable` and auto-merge fires. These conditions
  are necessary and (together) sufficient; neither alone suffices while both
  causes are live.

## Next discriminating step

- **Action or proof obligation:** the owner's decision (ruleset + debt). No
  further agent-side evidence changes the picture — both causes are established
  with the evidence above.
- **Inputs and controls:** the ruleset API output, the mergeable-state sweep,
  the check-run queries, and the Git/S3 checks cited above. Alternative
  explanations ruled out: review-based blocking (none), my-branch-caused records
  failures (branches touch no `benchmarks/`), a passing-but-unseen `gate`
  (no such check-run exists anywhere).
- **Execution limits and stop condition:** none needed — this is a
  documentation handoff; the fix is the owner's.
- **Outcomes and next actions:** a ruleset fix unblocks the 29-PR queue
  immediately (auto-merge fires on the currently-green checks); a records repair
  additionally clears the 15 `records=fail` PRs; either record here as a
  resolution note with the fixing commit/ruleset change.
- **Recheck trigger:** a ruleset update, or new commits touching
  `benchmarks/records/` or `benchmarks/progress/`.

## Resolution and history

- 2026-12-08 (post-script, 00:0x UTC): **the queue was processed without the ruleset being fixed** — the owner's tooling woke at 23:37 UTC and merged #2502–#2538 (~20 PRs, incl. the whole cipher stack and the two diagnosis records) within ~2.5 hours, via merges that did not wait for the red/failing `records` check or the absent `gate` context (the same bypass behavior as #2500's 10:43 merge; the required contexts `store`/`gate`/`records` are unchanged, and a ruleset re-save at 00:05:39 UTC did not alter them). The registry-coverage guard (#2538, merged) confirms 40/40 modules registered on the merged `main`. **This record's two conditions therefore stand unmet but unblocked-in-practice**: the `gate` context is still ungeneratable by any workflow (the ruleset misconfiguration persists), and the `records` debt (706 raw-file-missing failures across the 8 records) is still red repo-wide — both remain owner decisions, now about hygiene rather than about landing work. The queue-processed event and the bypass observation are recorded in the 2026-12-08 session log.
- 2026-12-08: recorded by the cipher-registry OpenCode session while tracking
  the 29-PR queue (tooling idle since 10:51 UTC). **Correction of an earlier
  claim**: the session's earlier conclusion "the `records` gate is non-required
  (#2500 merged with records red at 10:43)" was evidence-based at the time but
  was superseded by the 10:51:21 UTC ruleset update — as of this record,
  `records` and `gate` are required and block every main-targeted PR.
  **Actions deliberately not taken**: adding a workflow job named `gate` to
  satisfy the check (deceptive branch-protection bypass — forbidden); closing
  other threads' records ("still open; close it with benchrec.py close" is
  their call); marking raw files uploaded without S3 verification (false
  attestation). Unresolved.