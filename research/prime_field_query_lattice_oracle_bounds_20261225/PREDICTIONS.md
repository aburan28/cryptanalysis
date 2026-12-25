# Pre-registered Predictions: QUERY-LATTICE-ORACLE-BOUNDS-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean 4 formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1A — Coordinate-Oracle Uniqueness vs Computational Cost (`LEAD-EXO-coordinate-revealing-oracles`):**
   - Across all `48 / 48` ordinary prime-order curves (`12b, 14b, 16b, 18b`), `2` `x`-coordinate queries `(x(P), x(Q))` will yield **exact `2` preimages** (`{k, N - k}`, **`0 / 48` non-sign collisions**).
   - Adding either `1` `y`-coordinate query `y(Q)` or `1` `x(P + Q)` query will break the `±1` ambiguity on **`48 / 48` (`100%`)** curves (**exact `1` preimage**).
   - `W = 16` `cyclefree_pollard_rho` will verify `[k]P == Q` on **`60 / 60` (`100%`)** curves across `12b..20b` with log-log local-work scaling slope in **`[0.45, 0.55]`** (centered near `0.50`), confirming the `O(1)`-query vs `Omega(sqrt(N))`-work separation.

2. **Panel 1B — Description-Length-Charged Degree-`D` Algebraic Query Game (`LEAD-EXO-low-degree-query-lower-bound`):**
   - The planted algebraic-relation positive control will hit in **`1` query on `384 / 384` (`100%`)** runs across `D in {1, 2, 4, 8, 16, 32}` and `14b..20b`.
   - On blind prime-order `E(F_p)`, direct random degree-`D` zero-tests (`98,304` polynomial evaluations) will have empirical hit rate `<= D / p` within finite-sample noise (`< 0.005` even at `D = 32, 14b`).
   - On blind collision-aided degree-`D` tests (`384 / 384` verified `[k]P == Q` solves), raw query count `Q(D)` will decrease approximately as `sqrt(N / D)` (`~1 / sqrt(D)` relative to `D = 1`), while description-length-charged work `W_DL(D) = Q(D) * D` will **increase** monotonically as `~sqrt(N * D)` (`~sqrt(D)` relative to `D = 1`, reaching `~5.5x` of `D = 1` at `D = 32`), never beating `D = 1` (`Omega(sqrt(N))`).

3. **Panel 2 — Lattice-Query Model Level-`2` (`SA-13c`) & `m >= 3` Barrier (`LEAD-EXO-lattice-query-lower-bound`):**
   - The planted Coppersmith small-root positive control (`|x_0| < p^{0.20}`) will achieve **`160 / 160` (`100%`)** exact recovery via our zero-dep Rust LLL + BKZ-4 oracle across `14b..22b`.
   - Across `1,920` blind prime-order `E(F_p)` coordinate lattices (`m in {2, 3, 4}`, `14b..22b`, `beta in {1/5, 1/4, 1/3, 2/5}`), LLL + BKZ-4 will show **`0%` non-trivial short-vector excess** over Minkowski's `det(L)^{1/d}` floor (`mean ||b_1|| / det(L)^{1/d}` near `~0.85..1.35`, with `0` short-vector Howgrave-Graham factor-base extractions below `beta <= 1/5`).
   - Charging factor-base success probability `(B / p)^m` / `C(B, m) / p` alongside lattice-oracle submission cost (`SA-13c`), fitted log-log scaling exponents will confirm:
     - `m = 2` level-`2` (`SA-13c`): slope `>= 0.85` (tracking `13/15 = 0.8667`),
     - `m = 3`: slope `>= 0.58` (tracking `3/5 = 0.6000`),
     - `m = 4`: slope `>= 0.56` (tracking `>= 4/7 = 0.5714` and `>= 0.60` under Semaev reach),
     - Matched `W = 16` `cyclefree_pollard_rho` (`160 / 160` verified solves across `14b..22b`): slope in `[0.45, 0.55]` (`~0.5000`), strictly lower than every lattice-query curve across all tested rungs.
   - `FALSIFIER-EXOTIC-QUERY-LATTICE-WIN` will **NOT** trigger (`falsifier_triggered = false`), with full Rust release wall time `< 20 s` (well below `40 s`).

4. **Panel 3 — Core Lean 4 Formalization (`lean/QueryLatticeOracleBounds.lean`):**
   - `lake build` under `leanprover/lean4:v4.34.1` will succeed with **`>= 26` kernel-checked theorems** (targeting `36`), **`0` sorry**, zero external dependencies, and standard axioms only.
