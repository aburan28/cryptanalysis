# Pre-registered Predictions: PRIME-GALOIS-DREG-PRESENTATION-INV-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean 4 formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1A — `EXP-DREG-b2e82f` Descended $S_3$ Exact Zero-Gap Galois & GL Control (`n in {13, 15, 17}`, `l in {4, 5}`, `120` Dual-Solver Runs + `24` Unmatched Confound Probes):**
   - `galois_zero_gap_ctrl` will achieve an exact **`0.00%` solving-degree gap** (`d_solv(E, V) == d_solv(E^{(2)}, V^{(2)})` on `24 / 24` pairs in both Rust Boolean F4 and `msolve 0.11.0`) AND an exact **`0` full-column Macaulay rank-profile gap** ($\max_d |r_d(E, V) - r_d(E^{(2)}, V^{(2)})| = 0$ on `24 / 24` pairs).
   - `gl_coord_change_ctrl` will preserve the exact full-column rank profile $r(d)$ (`0` rank gap on `24 / 24` pairs) and exhibit `0` systematic `d_solv` drop, establishing the exact grevlex order-noise floor $\nu$.
   - The `24` unmatched Galois-confound probes (`b -> b^2` keeping fixed $V$) will exhibit nonzero rank/unit-ideal discrepancies on `>= 50%` of planted instances, confirming `EXP-DREG-b2e82f` prediction P2 that naive unmatched coefficient variation is confounded by factor-base position.
   - `0` `DEGENERATE_UNIT` artifacts will occur across all `120` runs, `100%` of planted witnesses will be recovered, and Rust Boolean F4 will match `msolve 0.11.0` on `120 / 120` runs.

2. **Panel 1B — Chained `m = 3` Binary Vélu $\ell \in \{3, 5\}$ F4 Transport Ladder (`n in {13, 15, 17}`, `(m, l) in {(3, 4), (3, 5)}`, `120` `msolve` Runs + `20` Rust Cross-Check Runs):**
   - All `6` binary Vélu $\ell \in \{3, 5\}$ edges will pass 100% isogeny certification (`#E' == #E`, $b' \notin \{b^{2^k}\}$, $\phi(K) = \{\mathcal{O}\}$, homomorphism check).
   - `galois_zero_gap_ctrl` will achieve **`0.00%` solving-degree gap** (`24 / 24` exact `d_solv` ties with `source_curve_s3` and `100%` planted-witness recovery on all `12 / 12` planted-SAT pairs).
   - `velu_isogenous_target` will achieve **0** systematic `d_solv` drops below `source_curve_s3`, `gl_coord_change_ctrl`, and `random_enrichment_ctrl` (never `< d_solv` on `>= 75%` of UNSAT draws in any cell), with peak F4 matrix cells clustering within constant-factor `GL`/random noise (`~0.85x..1.20x`) plus strictly positive Vélu transport cost.
   - `0` `DEGENERATE_UNIT` artifacts will occur across all `120` runs, and the `20` chained `m = 3` Rust Boolean F4 cross-check runs at `(13, 3, 4)` will achieve `20 / 20` UNSAT/SAT and `d_solv` parity with `msolve 0.11.0`.

3. **Panel 2 — Prime-Field Special-`j` & Certified Vélu $\ell \in \{3, 5\}$ F4 Solving-Degree Invariance (`p in {307, 1009, 4099}`, `m = 3`, `|B| in {4, 6, 8}`, `180` `msolve` Runs):**
   - Exact `S_3` monomial support counts will verify **`9`** at $j = 0$ (`j0_a0`), **`10`** at $j = 1728$ (`j1728_b0`), and **`13`** on `generic_j_source` and both Vélu neighbors across all `9` cells.
   - `180 / 180` (`100%`) runs will achieve exact solution-set parity against exhaustive $O(|B|^3)$ group-law enumeration on $E(\mathbb{F}_p)$.
   - Neither `j0_a0`, `j1728_b0`, `velu_ell3_neighbor`, nor `velu_ell5_neighbor` will lower max F4 solving degree `d_solv` below `generic_j_source` (`d_solv` invariant across all `5` arms at each `(p, |B|)`), and `peak_f4_cells` ratios vs `generic_j_source` will remain within `< 1.15x` constant-factor sparsity noise (no `>= 1.25x` systematic reduction at `|B| = 8`).

4. **Panel 3 — Zero-Dependency Core Lean 4 Formalization (`lean/GaloisDregPresentationInv.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will succeed with **`>= 26`** kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
   - `FALSIFIER-PRESENTATION-DREG-DROP` will **NOT** trigger (`falsifier_triggered = false`), definitively closing `LEAD-ICE-curve-presentation-invariance` as **CLOSED_OBSTRUCTED**, with full clean-tree wall runtime `< 45 s`.
