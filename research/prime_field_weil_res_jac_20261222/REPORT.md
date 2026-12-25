# REPORT: WEIL-RESTRICTION-JACOBIAN-CLASS-20261222

- **Experiment ID:** `WEIL-RESTRICTION-JACOBIAN-CLASS-20261222`
- **Lead:** `LEAD-TRF-weil-restriction-jacobian-class`
- **Branch:** `research/prime-weil-res-jac-20261222`
- **Commit 1 (Freeze):** `9bca82a64530ba0c4ba37a794a26beb60be1d7fb`
- **Commit 2 (Implement):** `1c639ac8d5e89047b1a2ada99e023abd6ee2f9be` (plus power-table optimization `1609e0837693defa0177d0f19c1246484140dee7`)
- **Pre-registered Falsifier Verdict:** **TRIGGERED** (`>= 10%` threshold exceeded at all three of `q in {2, 3, 5}`: `75.00%`, `80.00%`, `89.29%`) `[pcc:unverified]`
- **PCC Standing:** Every empirical number and claim in this report is `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## Executive Summary

Using an exact Frobenius $L$-polynomial census in zero-dependency `#![forbid(unsafe_code)]` Rust, we tested how often the Weil restriction $\mathrm{Res}_{\mathbb{F}_{q^n}/\mathbb{F}_q}(E)$ of an ordinary non-subfield elliptic curve $E/\mathbb{F}_{q^n}$ shares its $\mathbb{F}_q$-isogeny class with the Jacobian $\mathrm{Jac}(C)$ of a smooth genus-$n$ curve $C/\mathbb{F}_q$ `[pcc:unverified]`.

1. **Falsifier decisively triggered at `n = 3`:** Smooth genus-3 hyperelliptic curves and plane quartics realize **`3/4` (`75.00%`)** of ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_8/\mathbb{F}_2}(E)$ classes (exhaustive), **`8/10` (`80.00%`)** at `q = 3` (exhaustive), **`25/28` (`89.29%`)** at `q = 5` (exhaustive hyperelliptic + `2,000,000` sampled quartics), and **`56/58` (`96.55%`)** at `q = 7` (`1,000,000` sampled each) `[pcc:unverified]`.
2. **Hyperelliptic vs plane-quartic split (`n = 3`):** Hyperelliptic curves alone realize far fewer classes at odd `q` (`4/10 = 40.00%` at `q = 3` exhaustive, `8/28 = 28.57%` at `q = 5` exhaustive, `26/58 = 44.83%` at `q = 7` sampled), and every single matched trace $t_E$ across all three odd `q` values is **even** `[pcc:unverified]`. Smooth plane quartics show no such parity gap and carry the bulk of the realization rate (`7/10`, `25/28`, `55/58`) `[pcc:unverified]`.
3. **Sparse `(a_1 = 0, a_2 = 0)` slice density:** Despite forcing both $\#C(\mathbb{F}_q) = q + 1$ and $\#C(\mathbb{F}_{q^2}) = q^2 + 1$, the `(a_1 = 0, a_2 = 0)` slice shrinks smoothly from `10.51%` (`q = 2`) to `5.31%` (`q = 3`), `2.62%` (`q = 5`), and `1.50%` (`q = 7`) among smooth plane quartics `[pcc:unverified]`.
4. **Formal proof (`lean/WeilRestrictionLPoly.lean`):** Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, axioms `[propext, Quot.sound]` only) proves `weil_res_poly_closed_form`, `weil_res_a1_zero` ($n \ge 2$), `weil_res_a2_zero` ($n \ge 3$), `weil_res_an_eq_neg_trace`, `weil_res_eval_one` ($\#\mathrm{Jac}(C)(\mathbb{F}_q) = \#E(\mathbb{F}_{q^n}) = q^n + 1 - t$), `weil_res_genus2_summary`, `weil_res_genus3_summary`, `genus3_newton_point_counts`, and `weil_res_functional_eq_core` `[pcc:unverified]`.

Note on $L$-polynomial indexing: in standard notation $L_C(T) = 1 + a_1 T + a_2 T^2 + \dots + q^n T^{2n}$, $P_{\mathrm{Res}(E)}(T) = T^{2n} - t_E T^n + q^n$ gives $a_1 = 0, a_2 = -t_E$ at $n = 2$ and $a_1 = 0, a_2 = 0, a_3 = -t_E$ at $n = 3$.

## Primary Census Results

### Control: Genus `n = 2` (Exhaustive Hyperelliptic)

| `q` | Mode | Trials | Smooth Curves | Distinct `L`-Polys | `a_1 = 0` Slice | Target Matched | Subfield Matched | Elapsed (ms) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `2` | exhaustive | `1920` `[pcc:unverified]` | `768` `[pcc:unverified]` | `20` `[pcc:unverified]` | `176` `[pcc:unverified]` | `2/3` (`66.67%`) `[pcc:unverified]` | `0/1` `[pcc:unverified]` | `0` `[pcc:unverified]` |
| `3` | exhaustive | `1701` `[pcc:unverified]` | `1134` `[pcc:unverified]` | `50` `[pcc:unverified]` | `228` `[pcc:unverified]` | `4/6` (`66.67%`) `[pcc:unverified]` | `2/2` `[pcc:unverified]` | `0` `[pcc:unverified]` |
| `5` | exhaustive | `34375` `[pcc:unverified]` | `27500` `[pcc:unverified]` | `115` `[pcc:unverified]` | `4846` `[pcc:unverified]` | `10/12` (`83.33%`) `[pcc:unverified]` | `4/4` `[pcc:unverified]` | `10` `[pcc:unverified]` |
| `7` | exhaustive | `252105` `[pcc:unverified]` | `216090` `[pcc:unverified]` | `192` `[pcc:unverified]` | `35224` `[pcc:unverified]` | `17/19` (`89.47%`) `[pcc:unverified]` | `5/5` `[pcc:unverified]` | `108` `[pcc:unverified]` |

### Target: Genus `n = 3` (Hyperelliptic and Smooth Plane Quartics)

| `q` | Family | Mode | Trials | Smooth Curves | Distinct `L`-Polys | `(a_1, a_2) = (0, 0)` Slice | Distinct `a_3` in Slice | Target Matched | Subfield Matched | Elapsed (ms) |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | hyperelliptic | exhaustive | `15872` `[pcc:unverified]` | `6144` `[pcc:unverified]` | `68` `[pcc:unverified]` | `448` (`7.29%`) `[pcc:unverified]` | `5` `[pcc:unverified]` | `2/4` (`50.00%`) `[pcc:unverified]` | `0/2` `[pcc:unverified]` | `16` `[pcc:unverified]` |
| `3` | hyperelliptic | exhaustive | `15309` `[pcc:unverified]` | `10206` `[pcc:unverified]` | `297` `[pcc:unverified]` | `366` (`3.59%`) `[pcc:unverified]` | `9` `[pcc:unverified]` | `4/10` (`40.00%`) `[pcc:unverified]` | `2/4` `[pcc:unverified]` | `5` `[pcc:unverified]` |
| `5` | hyperelliptic | exhaustive | `859375` `[pcc:unverified]` | `687500` `[pcc:unverified]` | `1723` `[pcc:unverified]` | `13540` (`1.97%`) `[pcc:unverified]` | `21` `[pcc:unverified]` | `8/28` (`28.57%`) `[pcc:unverified]` | `8/8` `[pcc:unverified]` | `957` `[pcc:unverified]` |
| `7` | hyperelliptic | sampled | `1000000` `[pcc:unverified]` | `857674` `[pcc:unverified]` | `5231` `[pcc:unverified]` | `12198` (`1.42%`) `[pcc:unverified]` | `37` `[pcc:unverified]` | `26/58` (`44.83%`) `[pcc:unverified]` | `6/6` `[pcc:unverified]` | `2492` `[pcc:unverified]` |
| `2` | plane quartic | exhaustive | `32767` `[pcc:unverified]` | `10920` `[pcc:unverified]` | `73` `[pcc:unverified]` | `1148` (`10.51%`) `[pcc:unverified]` | `6` `[pcc:unverified]` | `2/4` (`50.00%`) `[pcc:unverified]` | `1/2` `[pcc:unverified]` | `42` `[pcc:unverified]` |
| `3` | plane quartic | exhaustive | `7174453` `[pcc:unverified]` | `4106700` `[pcc:unverified]` | `391` `[pcc:unverified]` | `218088` (`5.31%`) `[pcc:unverified]` | `13` `[pcc:unverified]` | `7/10` (`70.00%`) `[pcc:unverified]` | `1/4` `[pcc:unverified]` | `21431` `[pcc:unverified]` |
| `5` | plane quartic | sampled | `2000000` `[pcc:unverified]` | `1523630` `[pcc:unverified]` | `2473` `[pcc:unverified]` | `39962` (`2.62%`) `[pcc:unverified]` | `40` `[pcc:unverified]` | `25/28` (`89.29%`) `[pcc:unverified]` | `7/8` `[pcc:unverified]` | `106405` `[pcc:unverified]` |
| `7` | plane quartic | sampled | `1000000` `[pcc:unverified]` | `837493` `[pcc:unverified]` | `7359` `[pcc:unverified]` | `12522` (`1.50%`) `[pcc:unverified]` | `71` `[pcc:unverified]` | `55/58` (`94.83%`) `[pcc:unverified]` | `6/6` `[pcc:unverified]` | `398439` `[pcc:unverified]` |

### Union Coverage at `n = 3` (Falsifier Evaluation)

| `q` | Union Matched | Total Ordinary Non-Subfield | Fraction | vs `10%` Threshold |
|---:|---:|---:|---:|---|
| `2` | `3` `[pcc:unverified]` | `4` `[pcc:unverified]` | `75.00%` `[pcc:unverified]` | PASS (exceeds) `[pcc:unverified]` |
| `3` | `8` `[pcc:unverified]` | `10` `[pcc:unverified]` | `80.00%` `[pcc:unverified]` | PASS (exceeds) `[pcc:unverified]` |
| `5` | `25` `[pcc:unverified]` | `28` `[pcc:unverified]` | `89.29%` `[pcc:unverified]` | PASS (exceeds) `[pcc:unverified]` |
| `7` | `56` `[pcc:unverified]` | `58` `[pcc:unverified]` | `96.55%` `[pcc:unverified]` | PASS (exceeds, reference cell) `[pcc:unverified]` |

## Controls & Verification

- **Elliptic-curve realization check:** `ec_all_targets_verified = true` — every target trace in all 8 `(q, n)` sets was explicitly realized by a smooth elliptic curve $E/\mathbb{F}_{q^n}$ `[pcc:unverified]`.
- **Planted bielliptic positive control:**
  - `q = 3`: `y^2 = x^6 + x^4 + 2x^2 + 1`, `t_1 = 1, t_2 = -1, a_1 = 0, a_2 = 5, t_E = -5` (exact match) `[pcc:unverified]`.
  - `q = 5`: `y^2 = x^6 + 3x^2 + 2`, `t_1 = 1, t_2 = -1, a_1 = 0, a_2 = 9, t_E = -9` (exact match) `[pcc:unverified]`.
- **A/A replay:** Running `aa-q5` twice with seed `20261222051` (`2,000,000` trials) produced identical results excluding `elapsed_ms` (`AA_REPLAY_EXACT_MATCH: PASS`) `[pcc:unverified]`.
- **A/A independent replicate:** Running `aa-q5` with seed `20261222058` (`2,000,000` trials) matched the exact same `2,473` distinct $L$-polynomials, `40` distinct $a_3$ values in the `(a_1 = 0, a_2 = 0)` slice, and the identical `25/28` (`89.29%`) target traces `[pcc:unverified]`.
- **Rust quality gates:** `#![forbid(unsafe_code)]`, zero external dependencies, `4/4` unit tests passing in release mode (field irreducibility, field axioms, Klein/Fermat quartic smoothness, bielliptic control), `cargo clippy --all-targets -- -D warnings` exit `0` `[pcc:unverified]`.
- **Lean 4 proof:** `lake build` exit `0`, `0 sorry`, standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.
- **Otto audit note:** The `otto` CLI binary is not installed on this host, so `otto audit --reverify` could not be executed directly; `otto_lab/verify_lean.py` and `otto_lab/check_results.py` both run cleanly and exit `0` `[pcc:unverified]`.

## Interpretation & Limits

1. **Isogeny-class existence is NOT the bottleneck:** For `LEAD-TRF-weil-restriction-jacobian-class`, these small-field results indicate that smooth genus-3 Jacobians (especially plane quartics) exist in the overwhelming majority (`75%–97%`) of ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ isogeny classes `[pcc:unverified]`.
2. **Hyperelliptic restriction drops odd traces:** If a transfer restricts to genus-3 hyperelliptic models over odd prime fields, our exhaustive `q = 3, 5` and sampled `q = 7` runs show zero odd-trace matches `[pcc:unverified]`, making plane quartics essential for full isogeny-class coverage.
3. **Limits:** Results cover small prime fields `q in {2, 3, 5, 7}` and only establish matching Frobenius $L$-polynomials ($\mathbb{F}_q$-isogeny class), not an explicitly computable homomorphism or sub-exponential ECDLP transfer `[pcc:unverified]`.
