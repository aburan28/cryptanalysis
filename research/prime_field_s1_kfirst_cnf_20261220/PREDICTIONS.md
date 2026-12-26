# Pre-Registered Predictions (`PRIME-S1-KFIRST-CNF-20261220`)

Frozen before any solver run or measurement on branch `research/prime-s1-kfirst-cnf-20261220` `[pcc:unverified]`.

- **P1 (staged per-stage conflict scaling):** For `staged` (`j in {0, b/2}`), per-stage median conflicts grow at least as `2^{0.8 (b - j)}` across `b in {6, 8, 10, 12}` on both `p = 257` and `p = 641` for both CaDiCaL and Kissat `[pcc:unverified]`.
- **P2 (shadow and ordered gain ceiling and exponent):** Both `shadow` and `ordered` cut median conflicts by `< 2x` relative to `free` at `b = 10` and `b = 12` on both primes and both solvers, and retain fitted scaling exponent `s >= 0.9` in `conflicts ~ 2^{s b}` `[pcc:unverified]`.
- **P3 (exact scalar recovery verification):** `100%` of solved SAT instances across all arms, primes, bit-lengths, seeds, and solvers recover a scalar `k_hat` verified by `[k_hat]G == Q` (and `R_0 + [k_hat]G == Q'`) with `0` verification mismatches `[pcc:unverified]`.

## Falsifier

Any encoding (`free`, `shadow`, `ordered`, or `staged` at `j = 0`) achieving total conflicts `< 2^{0.5 b}` at both `b = 10` (`< 32` conflicts) and `b = 12` (`< 64` conflicts) on both primes (`p = 257` and `p = 641`) with `100%` verified recovery (`P3` passing) fires the falsifier and must be flagged immediately as an **OPEN BREAKTHROUGH LEAD** `[pcc:unverified]`.
