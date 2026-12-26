# Pre-registered Predictions: BIN-QUADRATISED-CHAIN-CLOSURE-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean 4 formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 — Exhaustive Twist-Exclusion & Line-Norm Census (`n in {7, 9, 11}`, `12` curves):**
   - Across all `12` ordinary binary curves (`> 8.5 million` exhaustive `S_3` root triples), `0` mixed triples (`on_curve in {1, 2}`) will occur and `100.00%` of triples will satisfy `(on_curve == 3) <-> (Tr(x_a + x_b + x_U + a) == 0)` (`0` mismatches).
   - `100%` of sampled on-$E$ triples (`every 97th`) will lift to an actual curve sum $P_1 \pm P_2 = \pm P_3$ on $E_{a,b}(\mathbb{F}_{2^n})$, and `12,000 / 12,000` random collinear triples will satisfy all line-norm identities and the triangular involution $\mu = w + (x_a + x_b) x_U$.

2. **Panel 2 — Exact Algebraic Size & Support Census (`32` cells over `n in {13, 15, 17, 19} x m in {3, 4} x l in {4, 5} x a in {0, 1}`):**
   - In `32 / 32` (`100%`) cells, `arm3_geometric_mu_e2` will have the exact same `nvars`, `neqs`, `max_degree = 2`, and `distinct_monomials` as `arm2_generic_quad_w`, while carrying **`+30%` to `+45%` more terms** (`terms_ratio` in `[1.30, 1.50]`).
   - All `128 / 128` planted Boolean systems will vanish identically at their planted assignment, and single-bit flips will be detected in `>= 31 / 32` flips per system.

3. **Panel 3 — Zero-Dep Rust Boolean MutantXL-F4 Closure Degree (`D_close`) & Bitset RREF (`6` cells, `48` draws, `192` runs):**
   - **Pair A (`arm3_geometric_mu_e2` vs `arm2_generic_quad_w`):** `arm3_geometric_mu_e2` will achieve **equal** closure degree `D_close` to `arm2_generic_quad_w` on `>= 90%` (predicted `100%`) of UNSAT draws (never strictly lower on `>= 75%` of draws in any cell), while incurring **strictly higher** bit-XOR solver work (`ops_xor`) and denser/larger Macaulay matrices due to its `+30–45%` term bloat.
   - **Pair B (`arm4_chained_s3_plus_trace` vs `arm1_chained_s3_cubic`):** `arm4_chained_s3_plus_trace` will achieve **equal** closure degree `D_close` to `arm1_chained_s3_cubic` on `>= 75%` (predicted `100%`) of UNSAT draws, with no `>= 20%` solver-work breakthrough, confirming the trace equations are algebraically redundant inside the chain ideal.
   - **Cross-Pair (Quadratised vs Cubic):** Although both quadratised arms (`arm2`, `arm3`) reduce initial generator degree from `3` to `2` (and can close at `D_close = 3` where cubic `arm1` closes at `D_close = 3` or `4`), adding $n(m - 2)$ auxiliary variables will inflate peak Macaulay columns and `ops_xor` above `arm1_chained_s3_cubic`.
   - **Positive Controls:** `0 / 12` planted SAT draws will refute in any arm, and `100%` of echelon rows will vanish at the planted assignment.

4. **Panel 4 — Independent `msolve 0.11.0` Native Boolean F4 Cross-Check & `(l = 4, m = 4)` Scaling Ladder (`11` cells, `70` draws, `280` runs):**
   - `100%` (`192 / 192`) UNSAT/SAT agreement with Panel 3's Rust MutantXL-F4 closure engine and `100%` (`19 / 19` planted SAT draws, `76 / 76` solves) exact 4-arm outer factor-base witness set equality and elliptic-curve lift verification.
   - Across `l = 3` (`n in {13, 15, 17, 19}`), `l = 4` (`n in {11, 13, 15}`), and `m = 4` (`n in {11, 13}`), `arm3_geometric_mu_e2` will never beat `arm2_generic_quad_w` in `max_f4_degree` or `peak_f4_cells` (instead incurring strictly larger `peak_f4_cells` and higher density), `arm4_chained_s3_plus_trace` will never lower `max_f4_degree` or cut `peak_f4_cells` by `>= 20%` vs `arm1_chained_s3_cubic`, and cubic `arm1_chained_s3_cubic` will strictly dominate both quadratised arms in `peak_f4_cells` and `total_f4_cells`.

5. **Panel 5 — Zero-Dependency Core Lean 4 Formalization (`lean/BinQuadratisedChainClosure.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will succeed with `>= 24` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
   - `FALSIFIER-QUADRATISED-CHAIN-REDUCTION` will **NOT** trigger (`falsifier_triggered = false`), closing `LEAD-ICE-quadratised-chain-representation`, and full Panel 1–4 execution will complete cleanly in `< 40 s`.
