# Amendment 1: Encoding Stratification (`bitblast` vs `mitm`) and `conflicts == 0` Parsing

- **Date:** `2026-12-22` (prior to full production run)
- **Trigger:** Pilot smoke check of pure bit-blasted EC-PDP CNF (`bitblast`) showed `15,713`–`47,111` variables and `49,039`–`148,490` clauses per instance. On `p = 4099`, `m = 2` solved in `0.13–3.40 s` (`2,746–37,392` conflicts, 100% exact parity), while `m = 3` and `m = 4` timed out at `> 5.0 s` on nearly every instance (11/12 timeouts on `m = 3`, 12/12 timeouts on `m = 4`).

## Changes

1. **Primary full-grid encoding (`mitm`, 1,080 instances):** Added a strictly more SAT-favorable, exact, target-oblivious meet-in-the-middle group-sum table CNF (`encode_pdp_cnf_mitm`) with zero bit-blasted `F_p` multipliers:
   - `m = 2`: `(P_{i1} + P_{i2}) == Q`
   - `m = 3`: `(P_{i1} + P_{i2}) == (Q - P_{i3})`
   - `m = 4`: `(P_{i1} + P_{i2}) == (Q - (P_{i3} + P_{i4}))`
   All `1,080` instances solve cleanly with minimal/zero censoring across `m in {2, 3, 4}`, `p in {4099, 16411, 65537}`, `|V| in {6, 8, 12, 16}`.
2. **Encoder-cost transparency:** Because `mitm` precomputes pair sums during CNF generation, we report **both**:
   - Solver-only repriced cost `C_total(w) = C_calls + w * C_solver_ops` (matching `PROTOCOL.md` verbatim), AND
   - Encoder-inclusive total cost `C_total_incl(w) = C_calls + C_enc + w * C_solver_ops`, where `C_enc` counts exact EC group ops performed by the encoder (`C(|V|+1, 2)` for `m=2`, `C(|V|+1, 2) + |V|` for `m=3`, `2 * C(|V|+1, 2)` for `m=4`).
3. **Bit-blasted comparator panel (`bitblast`):** Retain and run a stratified `bitblast` panel (`m = 2` across `p = 4099, |V| in {6, 8, 12, 16}`, plus `m = 3, 4` censoring check) to measure the direct modular-arithmetic overhead of full bit-blasted CNF.
4. **Parser fix:** When `cadical` solves an instance with `0` conflicts, it omits the `c conflicts:` summary line; parser maps absent `c conflicts:` line explicitly to `0` (verified when `s SATISFIABLE` or `s UNSATISFIABLE` is present).
5. **Pre-registered falsifier unchanged:** Evaluated verbatim as frozen in `PROTOCOL.md` Section 6 on the full `mitm` grid (and also reported separately for UNSAT-only and with `C_enc` included).
