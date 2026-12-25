# Target-origin recovery frequency for the nine-point Xedni lift

Date: 2026-12-02 (protocol frozen); executed 2026-12-05.

Status: executed to the frozen decision rule on a fresh-seed panel; **the
rule is not met** — the target-dependent chord origin is a net loss of 5
end-to-end recoveries (42 -> 37 of 1,176 `ok` rows) with 2 origin-only
against 7 baseline-only recoveries, 65 vs 72 certified relations, and 7
degenerate origins. Complete exact-check accounting held throughout. Full
outcome and provenance (including the ENOSPC crash and byte-identical
resume): [`RESULTS.md`](RESULTS.md). `[pcc:unverified]`

The question, from the implemented-but-unmeasured channel of
[`research/xedni_target_origin_20261118`](../xedni_target_origin_20261118/README.md):
on natural optimized lifts, does the target-dependent chord origin (residual
of the chord through the lifted target and a designated known partner,
source multiplier `-(t + m_j)`, recovery through the effective coefficient
`n_t + S`) recover more targets than the frozen generic chord origin
(recovery through the explicit `n_t`), at unchanged lift, points, box, and
admission rules? The baseline arm is the unmodified frozen selector; the
intervention is only the origin and its recovery channel.

[`PROTOCOL.md`](PROTOCOL.md) holds the frozen question, controls, budgets,
and decision boundary; [`FREEZE.json`](FREEZE.json) the pins. This panel
measures recovery given certified relations only; the lift-success supply
and the classical `O(1/p)` obstruction are untouched, and the descriptive
union statistic (44 vs 42 recoveries) is not a preregistered claim.
`[pcc:unverified]`
