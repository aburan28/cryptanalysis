# Pre-registered Predictions: MONSKY-WASHNITZER-COLEMAN-HECKE-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean 4 formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 — Exact Monsky–Washnitzer `H^1_{MW}(E / Q_p)` Frobenius Matrix `M_F` (`p in [17..251]`, `56` Curves):**
   - Across all `56` curves (`48` ordinary non-anomalous prime-order curves + `8` anomalous curves), Kedlaya's exact overconvergent Frobenius algorithm mod `p^2` and mod `p^3` will achieve `56/56` (`100.0%`) exact agreement on `tr(M_F) == t_E mod p^2`, `tr(M_F) == t_E mod p^3`, `det(M_F) == p mod p^3`, Cayley–Hamilton `M_F^2 - t_E M_F + p I == 0 mod p^3`, and unit-root eigenvalue `alpha_unit^2 - t_E alpha_unit + p == 0 mod p^3` with nontrivial slope-0 eigenvector.
   - The cohomological invertibility factor `1 - alpha_unit` will have `v_p(1 - alpha_unit) == 0` (unit in `Z_p^x`) on all `48/48` non-anomalous ordinary curves and `v_p(1 - alpha_unit) == 1` (non-unit) on all `8/8` anomalous curves.

2. **Panel 2 — Coleman `p`-Adic Integration `I_Col(S) = int_O^S omega_0` (`mod p^3`, `10b..18b`):**
   - **Non-torsion `E(Q)` positive control (`48` curve-prime instances, `768` scalar multiples):** `48/48` (`100.0%`) will have `I_Col(G_Q) != 0 mod p^2`, `768/768` (`100.0%`) will satisfy `I_Col([k] G_Q) == k * I_Col(G_Q) mod p^3`, and `768/768` (`100.0%`) will recover `k mod p` exactly in `1` evaluation.
   - **Anomalous `#E(F_p) = p` positive control (`24` curves, `384` targets):** `384/384` (`100.0%`) will recover `x mod p` in `1` query via `I_Col([p] S_tilde) / p mod p` with `100.0%` lift-independence.
   - **Ordinary prime-order `E(F_p)[N]` (`50` curves, `1,600` canonical + `3,200` non-canonical lifts):** Canonical torsion lifts `S_hat` will vanish identically on `50/50` curves and `1,600/1,600` evaluations (`0` nonzero mod `p^3`). Both random and deterministic minimal-integer non-canonical lifts `S_tilde` will satisfy `I_Col(S_tilde) == log_E(z(S_tilde - S_hat)) mod p^3` on `3,200/3,200` (`100.0%`) evaluations and exhibit `~0.000` bits MI (`< 0.01` bits, `|Z| < 3.0`) about the hidden scalar `x`.

3. **Panel 3 — Modular Curve `X_0(ell)` & Hecke Correspondence `T_ell` Linearity (`ell in {2, 3, 5}`, `12b..18b`, `48` Curves):**
   - Exact modular polynomials will satisfy `Phi_2(j(E), j(E_i)) == 0` on `144/144` (`100.0%`) 2-isogenies and `Phi_3(j(E), j(E_i)) == 0` on `192/192` (`100.0%`) 3-isogenies.
   - All `624/624` (`100.0%`) explicit Vélu `ell`-isogenies (`144` deg-2, `192` deg-3, `288` deg-5) will satisfy `hat{phi}_i(phi_i(P)) == [ell] P`, and all `1,152/1,152` (`100.0%`) Hecke trace evaluations will satisfy `T_ell([x] P) == [((ell + 1) * ell) * x mod N] P` (`T_2 = [6], T_3 = [12], T_5 = [30]`) with `0` nonlinear relation generation.
   - Across `640/640` (`100.0%`) verified cold `12b..18b` ECDLP solves (`0` A/A drift on `direct_rho_w16`), every Hecke transfer and Hecke correspondence walk arm will strictly lose to direct cold `W = 16` `cyclefree_pollard_rho` (`> 1.0x` median `ops30` across every rung; active Hecke correspondence walks in the `~1.4x..6.8x` overhead band).

4. **Panel 4 — Zero-Dependency Core Lean 4 Formalization (`lean/MonskyWashnitzerColemanHecke.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will succeed with `>= 26` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
   - `FALSIFIER-MW-COLEMAN-HECKE` will **NOT** trigger (`falsifier_triggered = false`), and full Panel 1 + Panel 2 + Panel 3 execution will complete in `< 40 s`.
