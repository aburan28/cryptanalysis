# Pre-Registered Predictions (`M6-PSEUDO-SLOPE-20261221`)

Frozen before any implementation or measurement on branch `research/prime-m6-pseudoslope-20261221` `[pcc:unverified]`.

- **P1 (exact triple-oracle SAT/UNSAT & witness agreement):** `100%` SAT/UNSAT classification agreement (`0` disagreements) between the pure-Rust multilinear Boolean Macaulay / PC solver, `msolve` 0.11.0 (on all uncensored cells), and exhaustive `[0, 2^b)^m` ground truth across all `160` Semaev targets (`(m, b) in {2, 3} x {3, 4, 5, 6, 7}`), with `100%` exact bit recovery (`linear_rank == m b`) on unique-witness SAT targets and `0` discrepancies between explicit static Macaulay Gaussian elimination and exact Mobius degree on all `N <= 10` UNSAT cells `[pcc:unverified]`.
- **P2 (planted linear-parity & quadratic-XOR positive control):** Both the linear odd-parity cycle and the degree-2 Boolean-XOR odd-parity cycle refute at constant degree `D_min in {1, 2}` (`D_pc = 1` for linear, `D_pc = 2` for quadratic XOR, `D_f4 = 2` in `msolve`) at every `b in {3, 4, 5, 6, 7}` for both `m = 2` and `m = 3`, giving exact fitted slope `0.0000/bit` `[pcc:unverified]`.
- **P3 (linear refutation-degree growth on `m = 2` and `m = 3` bit-encoded Semaev UNSAT targets):** On bit-encoded Semaev UNSAT targets across `b in {3, 4, 5, 6, 7}`, refutation degree `D_min(b)` grows linearly with `b` at fitted OLS slope `>= 0.10/bit` (specifically `D_pc(b)` slope in `[0.50, 2.00]/bit` at `m = 2`, `D_nss(b)` slope in `[1.50, 2.10]/bit` at `m = 2` and `[2.20, 3.10]/bit` at `m = 3`, and `D_pc` strictly exceeding `b = 3` constant degree on `m = 3` as `b` increases from `3` to `7`), with A/A `target_set` slope gap `<= 0.15/bit` `[pcc:unverified]`.

## Falsifier

If `D_min(b)` achieves fitted slope `<= 0.03/bit` across `b = 3..7` at `m = 2` or `m = 3` on UNSAT Semaev targets with all controls (P1 and P2) passing, the falsifier fires and flags `M6-PSEUDO-SLOPE` as an `O(1)` Boolean-refutation sub-rho breakthrough lead `[pcc:unverified]`.
