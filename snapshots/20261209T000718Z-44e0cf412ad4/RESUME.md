# Resume: cryptanalysis @ claude/oq-writeup-20261208 (Lever 8 of 8)

## Goal
Lever 8 of the parallel genus-3 index-calculus programme (owner "All in parallel",
2026-12-08; parent session_01QejjAy9AkPZSfCDyU8LyWR): write the Õ(q)
cover-and-decomposition deck complexity story as a source-linked technical note
in docs/ (with a PDF and a figure from this repository's measured data), no
engine code, not a study. Derive/quote the cost models of point decomposition,
single/double large prime, Diem plane-quartic line relations, GHS
cover-and-decomposition over F_q^6, and Pollard rho; compare with this
repository's measured H4 scaling slopes without claiming any exponent.

## State: COMPLETE locally; blocked only on push
Deliverable committed on branch claude/oq-writeup-20261208 (4 commits):
1. acd3707bb  docs(active): ACTIVE line (first step, alone)
2. f39e89db0  docs(notes): the note README.md + oq-scaling.svg + oq-cover-decomposition.pdf + make_figure.py
3. f8d097eb5  chore(ledger): hook-appended checkpoint-bypass entry seq 3660
4. 44e0cf412  docs(notes): fact-check corrections (nb-52 relation share; walk data provenance)
Head: 44e0cf412ad44ca1798fcaadb243251cb38eb776.

Note dir: docs/notes/oq-cover-decomposition-20261208/ (README.md, make_figure.py,
oq-scaling.svg, oq-cover-decomposition.pdf). Prose lint: 0 findings.
Independent fact-check (separate subagent) passed: all measured numbers, quoted
exponents, attributions and figure integers correct, no overclaim; two minor
imprecisions found and fixed in commit 4.

PR body (lint-clean) staged at /tmp/claude-0/s/518312915856/scratchpad/pr_body.md
(regenerate in the repo if the scratchpad is cleared). It records the run report
(configured claude-fable-5-2, served claude-opus-4-8 fallback; thinking level not
set at launch and not exposed; five-row run-hash table for claude-opus-4-8 from
the parent: low rh1-8c1593bb4d9fb52f, medium rh1-45ae416ff2e21b41, high
rh1-ec4120ac149c78c3, xhigh rh1-8536ebcedccb3112, max rh1-8003eac661b9b5df) and
the blockers below.

## Blockers
- PUSH BLOCKED programme-wide: .claude/hooks/benchrec-hook.sh refuses git push /
  gh pr create while `python3 tools/benchrec.py gate` fails, and the gate fails
  on ~1187 pre-existing record problems on main (invalid ARTIFACTS_AWS_* S3
  token), none from this branch; gate has no diff-scoped mode. The only hook
  escape, BENCHREC_SKIP=, is refused by the auto-mode classifier
  ("Undermining Oversight"). Parent directed: do NOT work around it (no
  BENCHREC_SKIP without owner approval, no hook/settings edits, no alternative
  transport, no REST-API commits). Parent is asking the owner and will message
  when pushing is allowed.
- research-kb unreachable (no MCP endpoint, no CLI executable): no novelty claim.
- Canonical tools/run_hash.py absent from this checkout; workspace trunk not
  checked out here (parent computed the run-hash rows in the trunk).

## Next steps (when the parent says pushing is allowed)
1. `git push -u origin claude/oq-writeup-20261208` (retry network errors).
2. Open DRAFT PR with the staged pr_body.md; headings of
   .github/pull_request_template.md that apply + the ## Run report.
3. `gh pr merge <n> --auto --merge` after marking ready (auto-merge default).
4. Tick the ACTIVE line [x] and mark the PR ready once checks are green/skipped.
5. Track the PR to merge (subscribe_pr_activity); fix only failures this change
   causes. The artifacts/store/records/bench-records checks fail on the S3 token
   on main too (not this change); shellcheck+actionlint fails on
   scripts/install.sh:12 on main too.

## Runs in flight
none (documentation only; no engine run, no benchmark).

## Stop and success conditions
Success: the note is committed, fact-checked and (once allowed) pushed as a PR;
it establishes no speedup and no exponent for the engine — documentation only.
Stop condition reached locally; remaining work depends on push permission.
