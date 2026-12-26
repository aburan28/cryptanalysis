# Target-bearing relation selection for the nine-point Xedni lift

Date: 2026-11-18 (protocol frozen); executed 2026-12-02.

Status: executed to the frozen decision rule on a fresh-seed panel; a
stage-level algorithmic improvement is observed (2 candidate-only recoveries,
0 baseline-only, equal certified counts 61 = 61). Two pre-outcome amendments
(binary rebuild from the freeze commit; one-line runner argv repair) are in
[`AMENDMENT-20261202.md`](AMENDMENT-20261202.md); full outcome in
[`RESULTS.md`](RESULTS.md). The earlier
[`problems/xedni-affine-cvp-checkpoint-access.md`](../../problems/xedni-affine-cvp-checkpoint-access.md)
obstruction is superseded for this run by retaining the complete raw rows and
summary in-tree (`run/`) for independent replay, since the executing session
had no S3 resume-checkpoint transport either. `[pcc:unverified]`

The November 17 panel demonstrated exact bounded relations on optimized
plane-cubic lifts, but 44 of 67 selected relations had zero target coefficient.
This follow-up changes only the ordering of exact relation candidates: it tests
invertible target coefficients before minimum weight, while retaining the old
ordering as a paired baseline on the same fresh lift. [pcc:unverified]

See [`PROTOCOL.md`](PROTOCOL.md) for the frozen question, controls, budgets,
acceptance boundary, and exact command. [pcc:unverified]
