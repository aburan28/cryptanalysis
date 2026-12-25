# PREDICTIONS — Experiment S4: CDCL on Bit-Blasted Tower/QRS Decomposition Systems

- **Study ID:** `PRIME-S4-CDCL-TOWER-20261220`
- **Status:** Frozen prior to implementation and measurement (never edited after commit)

## Preregistered Predictions

### P1 — Exact SAT/UNSAT Bijection and Witness Soundness
Across 100% of non-timeout solver calls on CaDiCaL, Kissat, and `msolve` 0.11.0, the SAT/UNSAT verdict agrees with the exact `O(|V|^2)` exhaustive ground-truth oracle, cross-arm semantic parity holds (`kummer-qrs` == `kummer-direct` and `random-qrs` == `flat-qrs`), and 100% of decoded SAT witnesses `(x_1, x_2)` satisfy `x_1 in V`, `x_2 in V`, and `S_3(x_1, x_2, x_R) = 0 (mod p)` in direct `u64` arithmetic.

### P2 — CDCL Scaling vs `msolve` Dominance at `|V| = 16`
As `|V|` grows from `4` to `8` to `16`, CDCL conflict counts on the QRS polynomial encodings (`kummer-qrs`, `random-qrs`, `flat-qrs`) grow more steeply than `msolve` 0.11.0 wall time, and CDCL wall time (both CaDiCaL and Kissat) is dominated by `msolve` 0.11.0 at `|V| = 16`.

### P3 — Kummer-vs-Random CDCL Conflict Ratio
Measure and report the geometric-mean and median ratio of CDCL conflicts on `kummer-qrs` versus `random-qrs` (and compare against `flat-qrs` and `kummer-direct`) across `(p, |V|)` cells, to determine whether the conflict ratio stays within `+-10%` of `1.0` (indicating CDCL does not exploit the sparse Kummer squaring structure) or mirrors `#2827`'s F4 Kummer advantage (12–34% fewer F4 columns, or larger due to smaller CNF circuit size).

## Explicit Falsifier

The dominance hypothesis (P2) is **falsified** if CDCL (either CaDiCaL or Kissat) finishes in at least `2x` less median wall time than `msolve` 0.11.0 at `|V| = 16` (on `kummer-qrs` or `random-qrs`) on at least `2` of the `3` primes `p in {257, 641, 769}`.
