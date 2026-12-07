# Fresh-seed paired target-bearing Xedni relation selector: results (2026-12-02)

Protocol: [`PROTOCOL.md`](PROTOCOL.md), frozen 2026-11-18 in `FREEZE.json`
(git commit `941627f5c0`). Amendments A1 (binary rebuilt from the freeze
commit; the frozen binary no longer exists on any checkout) and A2 (one-line
runner argv plumbing repair) are recorded in
[`AMENDMENT-20261202.md`](AMENDMENT-20261202.md); both were made and hashed
before any outcome row existed. All numbers are producer-side
`[pcc:unverified]`.

## Verdict

* The frozen decision rule for a stage-level algorithmic improvement is
  **met**: at least one candidate-only recovery (2), zero baseline-only
  recoveries (0), equal certified-relation counts (61 = 61), and complete
  exact-check accounting (61 checks per arm, every check accounted).
* Target-priority candidate ordering raised end-to-end target recovery from
  24/1,219 to 26/1,219 `ok` rows on identical lifts and identical candidate
  sets. Both candidate-only events are at `r = 9` (6 -> 8 recoveries); at
  `r = 6,7,8` both arms recovered identical targets.
* This is a **stage-level selection improvement only**. It does not change
  the lift-success denominator, the certified-relation supply, or any
  asymptotic quantity; the classical `O(1/p)`-type obstruction (KR-IC-cd159a)
  is untouched. No timing or asymptotic claim is made from this ordinary
  local host (328.7 s wall for the complete panel against a 1,800 s cap; no
  row was censored).

## What ran

| item | value |
|:---|:---|
| freeze commit | `941627f5c0` "research: specify target-bearing xedni selector" |
| binary | rebuilt from the freeze commit, sha256 `ca225afa6a95…` (A1) |
| runner | amended per A2, sha256 `3ac8be3d2e0a…`; frozen analyzer/protocol/sweeps byte-identical to `FREEZE.json` |
| command | the frozen post-freeze command, verbatim, master seed `xedni-target-selector-20261118-v1` |
| rows | 1,600/1,600 complete; `ok` 1,219; `small_order` 379 (excluded per protocol); `no_integer_solution` 2 (reported, excluded) |
| invariant failures | 0 (`target_success = baseline_success` and `target_recovered >= baseline_recovered` on every row) |
| selftest gate | PASS before and after both amendments, identical control pair (baseline zero-target vs. target-bearing relation) |
| execution | detached worktree at the freeze commit, `/Volumes/SSD990/llm/tmp/opencode/xedni-freeze`, 2026-12-02, at the owner's direction; no S3 resume-checkpoint transport was available, so the complete raw rows and summary are retained in `run/` for independent replay |

## Counts (`ok` rows)

| r | baseline certified | target certified | baseline recovered | target recovered | candidate-only | baseline-only | neither |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 13 | 13 | 7 | 7 | 0 | 0 | 325 |
| 7 | 13 | 13 | 6 | 6 | 0 | 0 | 298 |
| 8 | 13 | 13 | 5 | 5 | 0 | 0 | 294 |
| 9 | 22 | 22 | 6 | 8 | 2 | 0 | 276 |
| all | 61 | 61 | 24 | 26 | 2 | 0 | 1,193 |

Full per-cell counts (prime x family x lift x r): [`run/summary.json`](run/summary.json).
Raw rows with per-arm relations, checks, and source certificates:
[`run/rows.jsonl`](run/rows.jsonl).
