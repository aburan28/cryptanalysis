# Amendment 04 — CLI mutation error channel

Date: 2026-12-22. Pre-outcome correction after the real CLI development test and before any frozen panel.

The valid CLI construction and separate replay succeeded and the mutated report exited nonzero, but the test looked
for the rejection message on stderr. `ca-icx` serializes structured errors to stdout; the actual payload was
`operation="error"`, `status="error"`, and `message="mutated lifted target is not on the global curve"`, with empty
stderr. The test now asserts the nonzero exit and that stdout message. No production code, certificate, target,
seed, or quadratic-Chabauty admission rule changes. `[pcc:unverified]`
