# Dated cold-control retry correction

At `2026-12-22 19:18:12 UTC`, the first cold-control launcher had exited 1 after recovering 12 target logs. The 32-jump negation-aware rho exhausted its source-coded cap of 128 deterministic restarts on holdout `p=512009`, target 0. Its benchmark record is retained as invalid, including the command, exit and wall time. A diagnostic execution with the same source except for a 1024-restart cap found a verified collision at restart 139, after 26,754 walk step calls. [pcc:unverified]

The only corrected source change is `range(128)` to `range(1024)` in `solve_controls.py`; jump laws, seeds, target points, candidate source, frozen development decision, and holdout output are unchanged. The next controls run uses a new benchmark record and charges all failed restarts. The original failure is censoring from a control retry cap, not mathematical failure or evidence for candidate speed. [pcc:unverified]
