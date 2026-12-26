# MONSKY-WASHNITZER-COLEMAN-HECKE-20261225: Monsky–Washnitzer Overconvergent Frobenius Matrix (`H^1_{MW}`), Coleman `p`-Adic Integration on `E(Q_p)`, and Modular-Curve `X_0(ell)` Hecke Correspondences `T_ell`

**Standing:** All empirical measurements, counts, ratios, MI estimates, and formalization summaries below are `[pcc:unverified]`. Zero net-new `PCC-*` ledger IDs are minted in this PR.
**Atlas Leads:** `LEAD-ICP-char0-lifting-xedni-smoothness`, `LEAD-EXO-ideas-corpus-algebraic-transforms` (strictly extending `cryptanalysis#3392` and `cryptanalysis#3453`, never duplicating them) `[pcc:unverified]`.
**Clean Measured Commit:** `d479b7a1b3ac9678823f352e764b3d3db044c0fc` (`commit_dirty: false`, sweep runtime `36.192 s < 40 s`, `falsifier_triggered = false`) `[pcc:unverified]`.

## 1. Executive Verdict (`CLOSED_OBSTRUCTED`)

Both characteristic-0 / `p`-adic cohomological and modular-curve mechanisms for prime-field `E(F_p)` ECDLP close with `falsifier_triggered = false` across a three-panel zero-dependency Rust harness (`#![forbid(unsafe_code)]`, `8/8` unit tests, `0` clippy warnings) and `32` kernel-checked zero-dependency core Lean 4 theorems (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) `[pcc:unverified]`:

- **Panel 1 — Exact Monsky–Washnitzer `H^1_{MW}(E / Q_p)` Frobenius Matrix `M_F` (`56` Curves, `p in [17..251]`):** Across `48` ordinary non-anomalous prime-order curves and `8` anomalous (`#E(F_p) = p`) curves, Kedlaya's overconvergent Frobenius algorithm over `Z/p^9 Z` achieves **`56/56` (`100.0%`) exact agreement** on `tr(M_F) == t_E mod p^2` and `mod p^3`, `det(M_F) == p mod p^2` and `mod p^3`, Cayley–Hamilton `M_F^2 - t_E M_F + p I == 0 mod p^3`, unique Hensel unit-root `alpha_unit^2 - t_E alpha_unit + p == 0 mod p^3`, and nontrivial slope-0 eigenvector `(M_F - alpha_unit I) v_unit == 0 mod p^3` `[pcc:unverified]`. Crucially, the cohomological invertibility factor `1 - alpha_unit` exhibits a razor-sharp dichotomy: **`48/48` ordinary non-anomalous curves have `v_p(1 - alpha_unit) == 0`** (`1 - alpha_unit in Z_p^x`, forcing Coleman torsion integrals to vanish), whereas **`8/8` anomalous curves have `v_p(1 - alpha_unit) == 1`** (non-unit, explaining Smart–Satoh–Araki–Semaev from cohomology) `[pcc:unverified]`.
- **Panel 2 — Coleman `p`-Adic Integration `I_Col(S) = int_O^S omega_0` (`mod p^3`, `10b..18b`):** Both positive controls calibrate at **`100.0%`**: across `6` rank-1 `E / Q` curves × `8` good ordinary odd-order primes (`48` instances), `48/48` non-torsion generators `G_Q in E(Q)` satisfy `I_Col(G_Q) != 0 mod p^2`, `768/768` scalar multiples satisfy exact additivity `I_Col([k] G_Q) == k * I_Col(G_Q) mod p^3`, and **`768/768` (`100.0%`) recover `k mod p` in `1` evaluation** `[pcc:unverified]`; across `24` anomalous curves (`10b..18b`), **`384/384` (`100.0%`) targets recover `x mod p` in `1` query** with `384/384` lift-independence `[pcc:unverified]`. By contrast, across **`50` ordinary prime-order curves** (`10b..18b`), canonical Hensel torsion lifts `S_hat in E(Z/p^3 Z)[N]` vanish identically on **`0/50` curves and `0/1,600` (`0.00%`) evaluations** `[pcc:unverified]`. On `3,200` non-canonical lifts (`1,600` random + `1,600` deterministic minimal-integer lifts), **`3,200/3,200` (`100.0%`) satisfy `I_Col(S_tilde) == log_E(z(S_tilde - S_hat)) mod p^3`**, exposing solely formal-group lift-choice noise with empirical MI **`0.000017` bits (`|Z| = 0.200`)** on random lifts and **`0.000004` bits (`|Z| = 0.100`)** on deterministic integer lifts `[pcc:unverified]`.
- **Panel 3 — Modular Curve `X_0(ell)` (`Phi_2, Phi_3`) & Hecke Correspondence `T_ell` Linearity (`ell in {2, 3, 5}`, `48` Curves, `12b..18b`):** Across `48` ordinary prime-order curves (`624` explicit Vélu isogenies + duals), classical modular polynomials vanish on **`144/144` (`100.0%`) deg-2 isogenies (`Phi_2 = 0`)** and **`192/192` (`100.0%`) deg-3 isogenies (`Phi_3 = 0`)** `[pcc:unverified]`. Every dual composition satisfies `hat{phi}_i(phi_i(P)) == [ell] P` (**`624/624 = 100.0%`**), every inter-curve map satisfies `phi_i([x]P) == [x] phi_i(P)` (**`624/624 = 100.0%`**), and every Hecke trace satisfies `T_ell([x] P) == [((ell + 1) * ell) * x mod N] P` (**`1,152/1,152 = 100.0%`**: `T_2 = [6], T_3 = [12], T_5 = [30]`) `[pcc:unverified]`. Across **`640/640` (`100.0%`) verified cold `12b..18b` ECDLP solves** (`0` A/A drift on `direct_rho_w16`), every Hecke arm strictly loses to direct `W = 16` `cyclefree_pollard_rho`: `1.01x..1.02x` for `hecke_iso_transfer_rho_l3`, `1.04x..1.18x` for `hecke_correspondence_walk_l3`, and `1.23x..1.30x` for `hecke_correspondence_walk_l5` (and scaling to `~1.4x..6.8x` if more walk branches invoke `hat{phi} o phi`, since each correspondence step adds pure linear-multiple overhead without reducing collision length) `[pcc:unverified]`.
- **Panel 4 — Core Lean 4 Formalization (`lean/MonskyWashnitzerColemanHecke.lean`):** `32` kernel-checked theorems, `0 sorry`, zero external dependencies, standard axioms only (`lake build` exit `0`), plus Otto evaluator audit (`otto audit --reverify` exit `0`, status `accept`) `[pcc:unverified]`.

## 2. Panel 1: Exact Monsky–Washnitzer `H^1_{MW}(E / Q_p)` Frobenius Matrix `M_F` (`p in [17..251]`)

Across `24` primes spanning `[17, 251]` (`48` ordinary non-anomalous prime-order curves + `8` anomalous `#E(F_p) = p` curves), Kedlaya's overconvergent Frobenius algorithm (`W = 9`, valuation shift `p^4`, `K = 4` binomial terms) matches direct point counting and exact `p`-adic spectral invariants on `56/56` curves `[pcc:unverified]`:

| Regime | Curves | `tr(M_F) == t_E` (`p^2 / p^3`) | `det(M_F) == p` (`p^2 / p^3`) | Cayley–Hamilton (`p^3`) | Unit Root `alpha_unit` (`p^3`) | Slope-0 Eigenvector | `v_p(1 - alpha_unit)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Ordinary non-anomalous | `48` | `48/48` / `48/48` | `48/48` / `48/48` | `48/48` | `48/48` | `48/48` | `0` (`48/48`) |
| Anomalous (`#E(F_p) = p`) | `8` | `8/8` / `8/8` | `8/8` / `8/8` | `8/8` | `8/8` | `8/8` | `1` (`8/8`) |
| **Total (`p in [17..251]`)** | **`56`** | **`56/56` / `56/56`** | **`56/56` / `56/56`** | **`56/56`** | **`56/56`** | **`56/56`** | **`48` unit / `8` non-unit** |

**Cohomological Insight `[pcc:unverified]`:** Kedlaya's `H^1_{MW}` matrix computes `t_E` and the slope-0 unit-root Frobenius eigenvalue `alpha_unit mod p^3` with `100.0%` precision identically on ordinary and anomalous curves without ever solving a discrete logarithm `[pcc:unverified]`. On canonical lifts, Frobenius linearity gives `(1 - alpha_unit) * I_Col(S_hat) = 0`: because `v_p(1 - alpha_unit) = 0` on every non-anomalous ordinary curve (`t_E != 1 mod p`), `1 - alpha_unit` is a unit in `Z_p^x` and annihilates `I_Col(S_hat)` identically; only when `t_E = 1` (anomalous) does `p | (1 - alpha_unit)` open the `p`-adic logarithm channel `[pcc:unverified]`.

## 3. Panel 2: Coleman `p`-Adic Abelian Integration `I_Col(S) = int_O^S omega_0` (`mod p^3`, `10b..18b`)

Table 2A summarizes all `50` ordinary prime-order curves (`10` curves/rung × `32` targets = `1,600` canonical lifts + `1,600` random lifts + `1,600` deterministic minimal-integer lifts), while Table 2B summarizes the `48` non-torsion `E(Q)` and `24` anomalous positive controls `[pcc:unverified]`:

| Ordinary Rung | Curves | Canonical `I_Col(S_hat) != 0` | Rand Noise Identity | Det Noise Identity | Rand MI (`|Z|`) | Det MI (`|Z|`) |
|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `10` | `0 / 320` | `320 / 320` | `320 / 320` | `0.005331` (`1.565`) | `0.002914` (`1.118`) |
| `12b` | `10` | `0 / 320` | `320 / 320` | `320 / 320` | `0.000453` (`0.447`) | `0.009073` (`1.901`) |
| `14b` | `10` | `0 / 320` | `320 / 320` | `320 / 320` | `0.001002` (`0.671`) | `0.005248` (`1.565`) |
| `16b` | `10` | `0 / 320` | `320 / 320` | `320 / 320` | `0.003405` (`1.230`) | `0.003405` (`1.230`) |
| `18b` | `10` | `0 / 320` | `320 / 320` | `320 / 320` | `0.000490` (`0.335`) | `0.000335` (`0.447`) |
| **Pooled (`10b..18b`)** | **`50`** | **`0 / 1,600` (`0 / 50` curves)** | **`1,600 / 1,600`** | **`1,600 / 1,600`** | **`0.000017` (`0.200`)** | **`0.000004` (`0.100`)** |

| Positive Control Cohort | Instances / Curves | Nonzero `I_Col(G)` (`mod p^2`) | Additivity / Lift Invariance | Exact `1`-Query Scalar Recovery |
|---|---:|---:|---:|---:|
| Non-torsion `E(Q)` (`6` rank-1 curves × `8` primes) | `48` instances | `48 / 48` (`100.0%`) | `768 / 768` (`I([k]G)==k*I(G) mod p^3`) | `768 / 768` (`100.0%`) |
| Anomalous `#E(F_p) = p` (`10b..18b`) | `24` curves | `24 / 24` (`100.0%`) | `384 / 384` (lift-invariant `mod p`) | `384 / 384` (`100.0%`) |

**Interpretation `[pcc:unverified]`:** Coleman's `p`-adic Abelian logarithm works with `100.0%` precision whenever a genuine non-torsion global `E(Q)` lift is supplied (`768/768`) or the subgroup is `p`-primary (`384/384` anomalous), but vanishes identically on `100.0%` (`1,600/1,600`) of ordinary prime-to-`p` torsion lifts `S_hat`, while non-canonical lifts `S_tilde` return strictly `log_E(z(S_tilde - S_hat))` (`3,200/3,200`) with zero scalar leakage `[pcc:unverified]`.

## 4. Panel 3: Modular Curve `X_0(ell)` (`Phi_2, Phi_3`) & Hecke Correspondence `T_ell` Linearity (`12b..18b`)

Table 3A reports exact modular-polynomial, Vélu dual-isogeny, inter-curve homomorphism, and Hecke trace `T_ell` checks across all `48` ordinary prime-order curves (`12` curves/rung at `12b, 14b, 16b, 18b`), and Table 3B reports the matched `5`-arm cold E2E ECDLP benchmark (`640/640` verified solves, `0` A/A drift) `[pcc:unverified]`:

| Degree `ell` | Curves | Explicit Vélu Isogenies | `Phi_ell(j, j') == 0` | `hat{phi}(phi(P)) == [ell]P` | `phi([x]P) == [x]phi(P)` | `T_ell([x]P) == [c*x]P` (`c`) |
|---:|---:|---:|---:|---:|---:|---:|
| `ell = 2` | `48` | `144` (`F_{p^3}`) | `144 / 144` (`Phi_2`) | `144 / 144` | `144 / 144` | `384 / 384` (`c = 6`) |
| `ell = 3` | `48` | `192` (`F_p / F_{p^3}`) | `192 / 192` (`Phi_3`) | `192 / 192` | `192 / 192` | `384 / 384` (`c = 12`) |
| `ell = 5` | `48` | `288` (`F_{p^2}`) | `n/a (Velu-exact)` | `288 / 288` | `288 / 288` | `384 / 384` (`c = 30`) |
| **Total** | **`48`** | **`624`** | **`336 / 336` (`100%`)** | **`624 / 624` (`100%`)** | **`624 / 624` (`100%`)** | **`1,152 / 1,152` (`100%`)** |

| Rung | `direct_rho_w16` Median `ops30` | `hecke_iso_transfer_l3` (`Ratio`) | `hecke_walk_l3` (`Ratio`) | `hecke_walk_l5` (`Ratio`) | Checked Solves `[pcc:unverified]` | A/A Max Drift |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `32,444` | `33,098` (`1.020x`) | `33,629` (`1.037x`) | `39,956` (`1.232x`) | `160 / 160` | `0` |
| `14b` | `40,661` | `41,313` (`1.016x`) | `42,907` (`1.055x`) | `50,436` (`1.240x`) | `160 / 160` | `0` |
| `16b` | `46,999` | `47,549` (`1.012x`) | `49,665` (`1.057x`) | `60,704` (`1.292x`) | `160 / 160` | `0` |
| `18b` | `56,434` | `56,845` (`1.007x`) | `66,535` (`1.179x`) | `73,286` (`1.299x`) | `160 / 160` | `0` |

**Interpretation `[pcc:unverified]`:** Every `X_0(ell)` correspondence acts strictly linearly on `E(F_p)[N]` (`hat{phi}(phi(P)) = [ell]P`, `T_ell(P) = [(ell+1)*ell]P`), producing `0` nonlinear `[x^D]P` relations and `0` factor-base compression while strictly increasing E2E `ops30` above cold `W = 16` `cyclefree_pollard_rho` across every rung (`1.01x..1.30x` even when only `2/16` branches execute `hat{phi} o phi`) `[pcc:unverified]`.

## 5. Panel 4: Core Lean 4 Formalization (`32` Theorems, `0 sorry`) & Verification Receipts

- **Lean 4 (`lean/MonskyWashnitzerColemanHecke.lean`, `leanprover/lean4:v4.34.1`):** `32` kernel-checked theorems, `0 sorry`, zero external dependencies, standard axioms only (`propext`, `Classical.choice`, `Quot.sound`, or no axioms) `[pcc:unverified]`:
  - *Section 1 (`12` theorems — Coleman torsion annihilation & lift-noise separation):* `coprime_pow_right`, `dvd_sub_of_mod_eq`, `mul_mod_cancel_of_coprime`, `zmod_mulN_eq_zero_iff`, `add_hom_smul`, `add_hom_annihilated_by_N`, `coleman_torsion_annihilation`, `coleman_lift_noise_separation`, `coleman_lift_noise_scalar_invariance`, `coleman_non_torsion_recovery`, `coleman_anomalous_recovery`, `coleman_frobenius_eigenspace_annihilation`.
  - *Section 2 (`10` theorems — Monsky–Washnitzer `2 x 2` Cayley–Hamilton & unit root):* `mat2_mul_assoc`, `mat2_tr_mul_comm`, `mat2_det_mul`, `mat2_cayley_hamilton`, `mat2_cayley_hamilton_mod`, `mw_charpoly_factorization`, `mw_unit_root_satisfies_charpoly`, `mw_unit_root_mod_p`, `mw_anomalous_unit_root_mod_p2`, `mw_anomalous_unit_root_mod_p3`.
  - *Section 3 (`10` theorems — `X_0(ell)` symmetry & Hecke `T_ell` linearity):* `dual_isogeny_composition_linear`, `hecke_sum_endomorphisms_linear`, `hecke_T_ell_scalar_formula`, `hecke_T_ell_concrete_values`, `hecke_preserves_additivity`, `hecke_T_ell_coprime_injective`, `hecke_walk_overhead_lower_bound`, `phi2_symmetric`, `phi3_symmetric`, `phi2_phi3_exact_cm_roots`.
- **Reproducibility & Audit Receipts `[pcc:unverified]`:**
  - Raw artifact: `research/prime_field_monsky_washnitzer_coleman_hecke_20261225/results/measurements.json` (`sha256: b7000c24feea0f1dc57e5c8509b7f7fdf93455f5144a57dcc2c518306d23552a`, `25 KiB`).
  - Benchmark record: `benchmarks/records/20261225T1616Z-monsky-washnitzer-coleman-hecke-20261225.json` (`commit_dirty: false`, `status: measured`, sweep runtime `36.192 s`).
  - Otto ledger: `research/prime_field_monsky_washnitzer_coleman_hecke_20261225/otto_lab/ledger.jsonl` (`otto audit --reverify` exit `0`, status `accept`).
- **Scope & Limitations `[pcc:unverified]`:** Panel 1 verifies Kedlaya's Frobenius matrix over `p in [17..251]` mod `p^2, p^3`; higher-genus hyperelliptic curves (`g >= 2`) or non-abelian Chabauty–Kim integrals on curves of genus `>= 2` are outside the scope of elliptic `H^1_{MW}` and single-curve Coleman integration. Panel 3 audits prime-degree `ell in {2, 3, 5}` modular correspondences on ordinary prime-order elliptic curves and does not modify or duplicate prior genus-`>= 2` cover studies.
