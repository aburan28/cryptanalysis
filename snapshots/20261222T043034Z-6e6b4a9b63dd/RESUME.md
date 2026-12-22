## Goal
Find an explicit classical cold single-target cube-root ECDLP algorithm on general ordinary prime-field curves by replacing the conditional six-summand oracle.

## Lead / hypothesis
Binary scalar-orbit factor base F_i=[2^i]H may keep six-sum support high while reducing unknown seed logs to one; known low-weight positional algorithms may still cost r^1/2.

## Spec
Frozen PROTOCOL.md, PANEL.json and SEEDS.json in research/prime_m6_binary_orbit_20261222, pushed at 6e6b4a9b63 before outcomes. Draft PR #3252.

## State
No benchmark outcomes yet. Conductor T-14074 claimed.

## Next steps
Implement minimal Rust support and per-test Fp cost harness, independent replay, record scoped result, run gates, push PR.

## Runs in flight
None.

## Stop and success conditions
Do not build solver plumbing unless cost_per_trial/p_rel times two useful rows can trend below r^1/2 and the full cold setup and memory can plausibly fit r^1/3.
