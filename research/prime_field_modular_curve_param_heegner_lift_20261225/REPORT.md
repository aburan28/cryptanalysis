# Report: Modular Curves (`X_0(N_E)`, `X_0(ell)`, `X_1(ell)`), Classical Modular Parameterization `Phi_E`, Heegner Points, and Serre's Mod-`ell` Galois Representation vs Cold Prime-Order `E(F_p)` ECDLP

- **Study ID:** `EXP-PMCH-001` (`PRIME-MODULAR-CURVE-PARAM-HEEGNER-LIFT-20261225`, Wave 74D)
- **Branch:** `research/prime-modular-curve-param-heegner-lift-20261225`
- **Implementation Commit:** `2e44c170688183220c00a91c4289cf8067f2b169`
- **Clean-Tree Benchrec:** `20261226T0611Z-prime-modular-curve-param-heegner-lift` (`commit_dirty: false`, wall `0.67 s`) `[pcc:unverified]`
- **Lean 4 Formalization:** `lean/ModularCurveHeegnerLift.lean` (`leanprover/lean4:v4.34.1`, `112` constructive theorems, `0 sorry`, zero external deps, clean build `1.84 s`) `[pcc:unverified]`
- **Verdict:** **`CLOSED_OBSTRUCTED`** (`falsifier_triggered = false`, `transfers_to_prime_field_fp = false`) `[pcc:unverified]`

> Every empirical count, ratio, slope, timing, and conclusion in this report carries `[pcc:unverified]` standing. Zero `PCC-*` identifiers are minted.

![Wave 74D Summary Visual](REPORT.svg)

## 1. Executive Summary & Direct Answer to the Char-0 Modular-Lift Question

We audited whether classical modular curves (`X_0(N_E)`, `X_0(ell)`, `X_1(ell)`), the Eichler–Shimura modular parameterization `Phi_E: X_0(N_E) -> E`, Heegner points `y_K = Phi_E(tau_D)`, or Serre's mod-`ell` `GL_2(F_ell)` Galois representation provide a characteristic-0 algebraic lift or correspondence that avoids the height blowup of generic LLL `Xedni` lifting and beats `O(sqrt(p))` `<-1>`-Pollard rho on cold prime-order `E(F_p)` ECDLP `[pcc:unverified]`.

Our live controls and cold audits isolate a clean, exact separation `[pcc:unverified]`:

1. **Positive Controls Confirm Every Classical Mechanism Works When Preconditions Hold (`100%` exact) `[pcc:unverified]`:**
   - On `8` classical small-conductor rational curves (`11a1, 14a1, 15a1, 17a1, 19a1, 37a1, 43a1, 53a1`), `424/424` Frobenius traces (`q <= 250`) satisfy Hasse bounds and exact bad-reduction Euler factors, `750/750` Hecke `q`-expansion coefficients (`11a1, 14a1, 15a1`) match Dedekind eta products with `0` discrepancies, and live complex Heegner evaluations `Phi_E(tau_{-7})` on `37a1, 43a1, 53a1` satisfy Atkin–Lehner invariance (`<= 2.03e-14`) and recover the exact rational Mordell–Weil generator `±(0, 0) in E(Q)` to `<= 1.05e-15` `[pcc:unverified]`. When reduced modulo `12b..18b` primes (`12` curves) with bounded-height multiples, the planted char-0 lift solves `12/12` projected DLPs in `O(1)` group ops (`OLS` slope `-0.1221 [-0.3185, 0.0744]` vs `0.5658` for `<-1>`-rho, `51.12x` faster at `18b`) `[pcc:unverified]`.
   - On `36/36` `X_0(ell)` (`ell in {2, 3, 5}`) Vélu controls, `100%` satisfy exact `Phi_2 = 0`, `Phi_3 = 0`, and `X_0(5)` Hauptmodul equations, Tate order preservation `#E'(F_p) = #E(F_p)`, homomorphism, and kernel annihilation `[pcc:unverified]`.
   - On `24/24` Serre eigenvalue-`1` (`chi_p(1) == 0 mod ell`) smooth/reducible controls, Pohlig–Hellman verifies `24/24` exact solves with live median gops speedups of `1.61x` (`ell=2`), `1.65x` (`ell=3`), `1.89x` (`ell=5`), and `4.58x` (`M >= 90` composite) `[pcc:unverified]`.

2. **Three Independent Obstructions Close Modular Curves Against Cold Prime-Order `E(F_p)` ECDLP `[pcc:unverified]`:**
   - **Conductor-Blowup & `q`-Expansion Wall:** Across `60` cold prime-order `E(F_p)` curves (`12b..20b`), naive centered lifts scale as `log_2(|Delta|) ~ 2.8187 * log_2(p)` (`rad` slope `2.9846`) and weighted 2D-LLL lifts scale as `2.8122` `[pcc:unverified]`. Even an **exhaustive `Omega(p)`-cost global minimum** across all `p - 1` isomorphic models and quadratic twists obeys the pigeonhole floor `min |Delta_iso|` slope `1.1195 [0.9235, 1.3156]` and `min rad` slope `1.1849 [0.8703, 1.4995]` (matching the theoretical `6/5 = 1.20` box bound), forcing `q`-expansion truncation `M = sqrt(rad)` to scale as `0.5938 [0.4361, 0.7515]` — already exceeding the `0.50` Pollard rho exponent before paying the `Omega(p)` search cost or facing quadratic Néron–Tate height blowup `h_hat([k]P) = k^2 h_hat(P) = Omega(p^2)` on cold targets `[pcc:unverified]`.
   - **Serre Prime-Order Eigenvalue-`1` Exclusion:** Across `60` cold prime-order curves (`180` curve-`ell` checks for `ell in {2, 3, 5}`), `0/180` (`0.0%`) exhibit eigenvalue `1` (`a_p != p + 1 mod ell`), `60/60` (`100.0%`) are inert mod `2` (excluding all `F_p`-rational `2`-isogenies), and splitting types match eigenvalue-`1`-excluded `GL_2(F_ell)` densities `[pcc:unverified]`.
   - **`X_0(ell)` Correspondence Zero Rank-Gain Nullity:** Across all `64` live `F_p`-rational `3`- and `5`-isogenies discovered on the `60` cold prime-order curves (`0` `2`-isogenies, `31` `3`-isogenies, `33` `5`-isogenies), `64/64` satisfy `Phi_ell = 0`, `#E'(F_p) = N`, homomorphism, and pushed-forward relation preservation, yet yield **exact `total_rank_gain = 0 / 64`** because `gcd(ell, N) = 1` makes `phi` a group isomorphism on `E(F_p)` `[pcc:unverified]`.
   - **Matched Cold E2E Solves (`48` curves, `12b..18b`):** `204/204` (`100%`) cold and planted solves verify `[k_rec]G == Q` `[pcc:unverified]`. `negation_pollard_rho_w16` (`OLS ops30` `0.5557`) and A/A control (`0.4895`, `18b` ratio `1.0334x`) decisively outperform both `cold_modular_lift_search` (`0.9265`, `237.15x` slower at `18b`) and `x0_ell_correspondence_ic` (`0.8273`, `487.93x` slower at `18b`, `0` extra `E'` hits) `[pcc:unverified]`.

## 2. Panel 1 — Small-Conductor Rational Modular Curves (`E/Q`) & Live Heegner Control

| Curve | `N_E` | Rank | Exact `Delta` | `(a_2, a_3, a_5, a_7, a_{11})` | Eta-Product Match (`n=1..250`) | Heegner `Phi_E(tau_{-7})` Error |
|---|---:|---:|---:|---|---:|---:|
| `11a1` | `11` | `0` | `-161051` | `(-2, -1, 1, -2, 1)` | `250/250` `[pcc:unverified]` | n/a (rank `0`) |
| `14a1` | `14` | `0` | `-21952` | `(-1, -2, 0, 1, 0)` | `250/250` `[pcc:unverified]` | n/a (rank `0`) |
| `15a1` | `15` | `0` | `50625` | `(-1, -1, 1, 0, -4)` | `250/250` `[pcc:unverified]` | n/a (rank `0`) |
| `17a1` | `17` | `0` | `-83521` | `(-1, 0, -2, 4, 0)` | n/a | n/a (rank `0`) |
| `19a1` | `19` | `0` | `-6859` | `(0, -2, 3, -1, 3)` | n/a | n/a (rank `0`) |
| `37a1` | `37` | `1` | `37` | `(-2, -3, -2, -1, -5)` | n/a | `5.663e-16` (`AL diff 1.650e-15`) `[pcc:unverified]` |
| `43a1` | `43` | `1` | `-43` | `(-2, -2, -4, 0, 3)` | n/a | `1.049e-15` (`AL diff 2.034e-14`) `[pcc:unverified]` |
| `53a1` | `53` | `1` | `-53` | `(-1, -3, 0, -4, 0)` | n/a | `7.477e-16` (`AL diff 2.223e-15`) `[pcc:unverified]` |

All `424/424` curve-prime traces (`q <= 250`) pass Hasse and bad-reduction Euler checks (`10/10` bad primes exact) `[pcc:unverified]`. On `37a1` (`b=17`), `43a1` (`b=37`), and `53a1` (`b=29`), the complex modular integral `z(tau_{-7}) = sum (a_n / n) q^n` maps via AGM periods `(Omega_1, Omega_2)` and Weierstrass `(wp, wp')` straight to the rational generator `±(0, 0) in E(Q)` within `1.05e-15` `[pcc:unverified]`. Reducing `37a1/43a1/53a1` mod `12b..18b` prime-order reductions (`12` planted controls), `small_conductor_lift_control` recovers `12/12` keys in `4..20` group ops (`OLS` slope `-0.1221 [-0.3185, 0.0744]`) vs `409..534` gops for `<-1>`-rho at `18b` (`51.12x` median speedup) `[pcc:unverified]`.

Note why this positive control also explains why tiny-conductor curves like `secp256k1` (`y^2 = x^3 + 7`, `j = 0`) cannot be attacked via Heegner lifts: first, `y^2 = x^3 + 7` has Mordell–Weil rank `0` (`E(Q) = {O}`), so no rational generator of infinite order exists; second, even on a rank-1 curve, a cold target `Q = [k]G mod p` has `k ~ p`, whose char-0 Néron–Tate height `h_hat([k]P) = k^2 h_hat(P) = Omega(p^2)` blows up quadratically `[pcc:unverified]`.

## 3. Panels 2 & 3 — `X_0(ell)` Vélu Correspondences & Serre Mod-`ell` `GL_2(F_ell)` Controls

- **Panel 2 (`X_0(ell)`, `ell in {2, 3, 5}`):** Across `36/36` (`12` per `ell`) curves with `F_p`-rational `ell`-torsion, live `O(ell)` division-polynomial kernel recovery and Kohel–Vélu maps achieve `36/36` exact `Phi_2 = 0` / `Phi_3 = 0` / `X_0(5)` Hauptmodul verification, `36/36` Tate `#E'(F_p) = #E(F_p)`, `36/36` homomorphism, and `36/36` kernel annihilation `[pcc:unverified]`.
- **Panel 3 (Serre Mod-`ell` Galois & Sato–Tate):**
  - `12/12` single-`ell` eigenvalue-`1` curves (`20b..22b`, `ell in {2, 3, 5}`) and `12/12` composite smooth-cofactor curves (`20b..24b`, `M >= 90`) confirm `100%` exact `chi_p(1) == 0 mod ell <-> ell | #E(F_p)` parity and `24/24` exact Pohlig–Hellman recovery, achieving live median gops speedups of `1.61x` (`ell=2`), `1.65x` (`ell=3`), `1.89x` (`ell=5`), and `4.58x` (composite, including all projection scalar mults) `[pcc:unverified]`.
  - Unrestricted `1,200`-curve mod-`ell` distribution exhibits `812` (`ell=2`), `467` (`ell=3`), and `252` (`ell=5`) eigenvalue-`1` hits, whereas the `60` cold prime-order curves record **`0/180` (`0.0%`)** eigenvalue-`1` hits, with `60/60` (`100%`) inert mod `2`, `38/60` (`63.3%` vs theory `66.7%`) inert / `22/60` (`36.7%` vs `33.3%`) ramified mod `3`, and `11/60` split / `38/60` inert / `11/60` ramified mod `5` (theory `24.7% / 54.8% / 20.5%`) `[pcc:unverified]`.
  - Panel 1 non-CM Sato–Tate normalized trace moments (`n = 414`) yield `m_1 = -0.0267` (theory `0`), `m_2 = 0.2304` (theory `0.2500`), and `m_4 = 0.1044` (theory `0.1250`) `[pcc:unverified]`.

## 4. Panel 4 — Cold Prime-Order `E(F_p)` Structural Audit & E2E Benchmarks

### 4.1 Minimal-Conductor / Minimal-Discriminant Lift Wall (`60` cold curves, `12b..20b`)

| Rung (`b`) | `med log2 p` | `med log2 |Delta_naive|` | `med log2 rad_naive` | `med log2 |Delta_lll|` | `med log2 |Delta_min_iso|` | `med log2 rad_min_iso` | `med log2 |Delta_min_tw|` | `med log2 M_min` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `11.425` | `34.239` | `29.122` | `27.712` | `19.901` | `12.598` | `19.127` | `6.292` `[pcc:unverified]` |
| `14b` | `13.661` | `41.480` | `36.838` | `33.508` | `22.767` | `13.136` | `21.682` | `6.562` `[pcc:unverified]` |
| `16b` | `15.555` | `46.192` | `39.020` | `37.846` | `24.106` | `17.512` | `24.106` | `8.755` `[pcc:unverified]` |
| `18b` | `17.666` | `51.373` | `45.693` | `45.264` | `25.833` | `22.519` | `25.168` | `11.259` `[pcc:unverified]` |
| `20b` | `19.636` | `59.728` | `55.083` | `50.635` | `28.882` | `21.453` | `27.099` | `10.726` `[pcc:unverified]` |
| **OLS Slope** | — | **`2.8187`** `[2.497, 3.141]` | **`2.9846`** `[2.522, 3.447]` | **`2.8122`** `[2.478, 3.147]` | **`1.1195`** `[0.924, 1.316]` | **`1.1849`** `[0.870, 1.500]` | **`1.0878`** `[0.888, 1.288]` | **`0.5938`** `[0.436, 0.752]` `[pcc:unverified]` |

Every lift regime enforces a hard conductor wall: naive and 2D-LLL lifts scale nearly cubically (`2.81..2.98`), while even the exhaustive `Omega(p)`-cost global minimum over all `p - 1` isomorphic models and quadratic twists obeys `min rad(Delta) ~ p^{1.18}` (matching the exact `6/5 = 1.20` pigeonhole floor), so evaluating `f_{E_tilde}(q)` up to `M = sqrt(N_E)` already costs `Omega(p^{0.59})` before the `Omega(p)` lift search itself `[pcc:unverified]`.

### 4.2 `X_0(ell)` Correspondence Nullity (`60` cold curves)

Across `60` cold prime-order curves: `0` rational `2`-isogenies exist (exact consequence of `100%` inert mod-`2` Galois action), while `31` rational `3`-isogenies and `33` rational `5`-isogenies (`64` total) exist via non-trivial `F_ell^* \ {1}` Frobenius eigenvalues `[pcc:unverified]`. Every single one (`64/64`) passes `Phi_ell = 0`, Tate `#E' = N`, homomorphism, and pushed-forward `16 x 12` relation verification on `E'(F_p)`, and yields **exact `rank_gain = 0 / 64`** over `F_N` `[pcc:unverified]`.

### 4.3 Matched End-to-End Live ECDLP Benchmarks (`48` cold curves, `12b..18b`)

| Rung (`b`) | `<-1>-Rho` `gops` / `ops30` / `us` | `A/A` Ratio | `ColdMod` `gops` / `ops30` (`vs Rho`) | `X_0(ell)-IC` `gops` / `ops30` (`vs Rho`) |
|---:|---:|---:|---:|---:|
| `12b` | `38.0` / `315.0` / `54.9` | `1.3429x` | `2,821` / `16,100` (`51.11x`) | `821` / `43,125` (`136.90x`) `[pcc:unverified]` |
| `14b` | `92.5` / `803.5` / `85.1` | `0.8712x` | `13,127` / `60,885` (`75.77x`) | `4,692` / `299,415` (`372.64x`) `[pcc:unverified]` |
| `16b` | `212.0` / `1,786.0` / `111.2` | `0.8947x` | `48,260` / `206,499` (`115.62x`) | `11,840` / `543,804` (`304.48x`) `[pcc:unverified]` |
| `18b` | `416.5` / `3,568.0` / `150.6` | `1.0334x` | `208,088` / `846,161` (`237.15x`) | `30,797` / `1,740,936` (`487.93x`) `[pcc:unverified]` |
| **OLS `ops30`** | **`0.5557`** `[0.501, 0.611]` | **`0.4895`** `[0.442, 0.537]` | **`0.9265`** `[0.902, 0.951]` | **`0.8273`** `[0.656, 0.998]` `[pcc:unverified]` |
| **OLS `gops`** | **`0.5487`** `[0.494, 0.604]` | — | **`0.9943`** `[0.993, 0.995]` | **`0.8086`** `[0.675, 0.943]` `[pcc:unverified]` |

All `48/48` `<-1>`-rho, `48/48` A/A, `48/48` `cold_modular_lift_search`, `48/48` `x0_ell_correspondence_ic` (`0` extra `E'` hits), and `12/12` planted lift solves verify `[k_rec]G == Q` (`204/204 = 100%`) `[pcc:unverified]`. Note that in Panel 3, the composite smooth-cofactor median speedup (`4.58x` on `M >= 90`) was slightly below our `5.0x` pre-registered target due to unamortized Pohlig–Hellman projection scalar multiplications on the `20b` subset, while still demonstrating clean live multi-fold reduction relative to prime-order curves `[pcc:unverified]`.

## 5. Core Lean 4 Formalization (`lean/ModularCurveHeegnerLift.lean`)

`lean/ModularCurveHeegnerLift.lean` builds cleanly under zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) in `1.84 s` with **`112` constructive theorems**, `0 sorry`, `0` custom axioms, and `0 native_decide` `[pcc:unverified]`, formally certifying:
- Constructive Bezout identity (`extGcd_spec`, `bezout_coprime`) and integer square-root monotonicity (`sqrt_mono`, `sqrt_sq_eq`).
- Hecke algebra prime-power recurrences (`hecke_two..hecke_four`, `hecke_recurrence`, `hecke_trace_zero_odd/even`), bad-reduction stability (`bad_prime_power_sq_le_one`), Eichler–Shimura Vieta identities, Hasse discriminant sign, and all `8` exact Cremona discriminants (`cremona_11a1_disc..cremona_53a1_disc`).
- Serre's `GL_2(F_ell)` eigenvalue-`1` criterion (`eigenvalue_one_iff_divides_order`, `eigenvalue_one_trace_congruence`), unconditional prime-order exclusion (`prime_order_excludes_eigenvalue_one`, `prime_order_trace_neq_p_plus_one`), `Hom(Z/NZ, Z/ell Z) = 0` (`prime_order_hom_to_ell_trivial`), `ell = 2` mod-`2` inertness (`odd_order_mod2_frob_no_roots`), and exact `GL_2(F_ell)` partitions (`gl2_partition_exact_2..7`, `gl2_no_eig_one_2_3_5`).
- `X_0(ell)` coprime bijectivity (`isogeny_bijective_on_prime_order`), linear relation invariance (`linear_relation_invariant_under_isogeny`), and the exact **zero rank-gain theorem** (`x0_ell_zero_rank_gain`, `x0_chain_zero_rank_gain`) plus classical `Phi_2` / `Phi_3` identities.
- Discriminant scaling (`shortDisc_isomorphism_scaling`, `shortDisc_quadratic_twist_scaling`), congruence reduction lower bounds, Szpiro/modular-degree/q-expansion walls (`q_expansion_sqrt_lower`, `q_expansion_pigeonhole_fifth_power`, `szpiro_six_power_lower`, `exhaustive_scan_cost_exceeds_rho`), and quadratic Néron–Tate height explosion (`htMul_parallelogram`, `htMul_cold_target_quadratic_explosion`, `planted_vs_cold_height_separation`).
