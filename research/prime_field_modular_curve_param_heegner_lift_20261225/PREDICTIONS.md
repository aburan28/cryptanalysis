# Predictions: PRIME-MODULAR-CURVE-PARAM-HEEGNER-LIFT-20261225

Frozen in Commit 1 prior to implementation or measurement. All numeric expectations below are pre-registered predictions (`[pcc:unverified]`). Zero `PCC-*` IDs are minted.

## Panel 1 — Small-Conductor Rational Modular Curves (`E/Q`) & Heegner Lifts
- **P1.1 (Exact Hecke & Eta-Product Parity):** Across all `8` Cremona curves (`11a1, 14a1, 15a1, 17a1, 19a1, 37a1, 43a1, 53a1`) and all `53` primes `q <= 250` (`424` curve-prime pairs), `100%` of Frobenius traces satisfy `|a_q| <= 2 sqrt(q)` at good primes, `100%` match exact bad-reduction Euler factors (`a_p in {-1, +1}`), and `11a1, 14a1, 15a1` match Dedekind eta products on `100%` of coefficients `n = 1..250` (`0` mismatches) `[pcc:unverified]`.
- **P1.2 (Live Heegner Generator & `O(1)` Lift Control):** On `37a1, 43a1, 53a1`, the live complex modular integral `Phi_E(tau_{-7})` satisfies `|z(tau) - z(w_N tau)| < 1e-10` and maps to the exact rational generator `P = (0, 0) in E(Q)` within `< 1e-8` error; reducing mod `p` across `12b..18b` (`12` curves), `small_conductor_lift_control` recovers `12/12` (`100%`) discrete logs in `O(1)` group ops (OLS slope in `[-0.08, +0.08]`, beating `<-1>`-rho at `18b` by `>= 20x` ops) `[pcc:unverified]`.

## Panel 2 — Modular Curves `X_0(ell)` (`ell in {2, 3, 5}`) & Vélu Correspondences
- **P2.1 (Exact `Phi_ell` & Tate Preservation):** Across `36/36` (`12` each for `ell in {2, 3, 5}`) positive-control curves with `F_p`-rational `ell`-torsion, live `O(ell)` kernel recovery and Kohel–Vélu maps achieve `100%` exact `Phi_2 = 0`, `Phi_3 = 0`, and `X_0(5)` Hauptmodul verification, `100%` `#E'(F_p) = #E(F_p)`, and `100%` homomorphism & kernel-annihilation verification `[pcc:unverified]`.

## Panel 3 — Serre's Mod-`ell` `GL_2(F_ell)` Galois Representation
- **P3.1 (Smooth/Eigenvalue-`1` Positive Control):** Across `24/24` reducible/smooth-cofactor curves (`12` single-`ell` + `12` composite `M >= 30`), `chi_p(1) == 0 (mod ell)` matches `ell | #E(F_p)` `100%` exactly, and Pohlig–Hellman recovers `24/24` exact discrete logs with live ops speedup `>= ell^{1/2}` (composite speedup `>= 5x`) `[pcc:unverified]`.
- **P3.2 (Prime-Order Exclusion & Chebotarev/Sato–Tate):** Across all `60` cold prime-order `E(F_p)` curves (`12b..20b`), `0/180` (`0.0%`) curve-`ell` pairs exhibit eigenvalue `1` (`a_p != p + 1 mod ell`), empirical `GL_2(F_ell)` splitting distributions match Chebotarev densities within sampling noise, and Panel 1 non-CM Sato–Tate second/fourth moments fall near `0.25` and `0.125` `[pcc:unverified]`.

## Panel 4 — Cold Prime-Order `E(F_p)` Conductor-Blowup Wall, `X_0(ell)` Nullity & E2E Benchmarks
- **P4.1 (Discriminant & Conductor Blowup Wall):** Across `60` cold prime-order `E(F_p)` curves (`12b..20b`):
  - Naive centered lifts scale as `log_2(|Delta_naive|) ~ 3.0 * log_2(p)` (OLS slope in `[2.75, 3.25]`) and `log_2(rad(Delta_naive))` slope in `[2.50, 3.25]` `[pcc:unverified]`.
  - Weighted 2D LLL short-box lifts remain `Omega(p^{1.5..3.0})` (OLS `log_2(|Delta_lll|)` slope `>= 1.50`) `[pcc:unverified]`.
  - Even the exhaustive `Omega(p)`-cost global minimum across all `(p - 1)` isomorphic models & twists obeys the pigeonhole floor `log_2(min |Delta_iso|)` OLS slope in `[1.05, 1.55]` (`>= 1.0`) and `log_2(min rad_iso)` slope `>= 1.00`, forcing modular parameterization `q`-truncation `M = ceil(sqrt(rad))` to scale `>= 0.50` even BEFORE charging the `Omega(p)` search `[pcc:unverified]`.
- **P4.2 (`X_0(ell)` Correspondence Nullity):** `0/60` cold prime-order curves admit an `F_p`-rational `2`-isogeny; across all `F_p`-rational `3`- and `5`-isogenies discovered on the `60` cold curves, `100%` verify `Phi_ell = 0`, `#E'(F_p) = N`, and homomorphism, while pushed-forward relation matrices yield **exact `rank_gain = 0 / total`** (`0` extra independent linear rank) `[pcc:unverified]`.
- **P4.3 (Matched E2E ECDLP Benchmarks, `12b..18b`):** `100%` of all live E2E solves (`48 x 4` cold + `12` planted controls = `204/204`) verify `[k_rec]G == Q`. `negation_pollard_rho_w16` and A/A control match within `[0.85, 1.15]` with OLS `gops` / `ops30` slope in `[0.44, 0.56]`. Both `cold_modular_lift_search` (OLS slope `>= 0.90`, `> 20x` slower than rho at `18b`) and `x0_ell_correspondence_ic` (OLS slope `>= 0.60`, strictly slower than rho at `18b`) strictly lose to `<-1>`-rho (`transfers_to_prime_field_fp = false`) `[pcc:unverified]`.

## Panel 5 — Core Lean 4 Formalization
- **P5.1:** `lean/ModularCurveHeegnerLift.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 75` constructive theorems, `0 sorry`, zero external dependencies, zero custom axioms, and zero `native_decide` `[pcc:unverified]`.

## Falsifiers
- **F1 (Sub-Conductor Cold Lift):** Discovery of any cold prime-order `E(F_p)` lift algorithm achieving `log_2(N_{E_tilde}) < 0.85 * log_2(p)` (with OLS slope `< 0.85`) without `Omega(p)` search cost.
- **F2 (`X_0(ell)` Rank Gain):** Any cold prime-order `E(F_p)` curve where pushing a relation matrix across a live `F_p`-rational `ell`-isogeny yields `rank_gain > 0`.
- **F3 (Cold Sub-Rho Breach):** Either `cold_modular_lift_search` or `x0_ell_correspondence_ic` beating `negation_pollard_rho_w16` in median `ops30` or `gops` at `18b` or achieving OLS scaling slope `< 0.45` (95% CI upper bound `< 0.50`).
