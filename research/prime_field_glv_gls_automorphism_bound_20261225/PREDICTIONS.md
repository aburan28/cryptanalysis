# Preregistered Predictions: `PRIME-AUTOMORPHISM-GLV-GLS-ENDOMORPHISM-SPEEDUP-BOUND-20261225` (`EXP-PGLV-001`)

Committed prior to implementation (Commit 1). All predicted values are empirical targets and tagged `[pcc:unverified]`.

- **P1 (Panel 1 — Exact GLV Endomorphism & 2D Gauss Positive Control A):**
  - Across all `24` curves (`12` `j = 0` + `12` `j = 1728`, `12b..22b`), `24,000/24,000` (`100.0%`) points satisfy exact `phi(P) == [lambda]P` (`j = 0`) and `psi(P) == [mu]P` (`j = 1728`), with exact orbit sizes `6` (`12,000/12,000`) and `4` (`12,000/12,000`) `[pcc:unverified]`.
  - Exact 2D Lagrange–Gauss lattice reduction achieves `24/24` determinant `|det| == N` and `24,000/24,000` (`100.0%`) Babai reconstructions `[k_1]G + [k_2]phi(G) == [k]G` (resp. `psi(G)`), with mean `max(|k_1|, |k_2|) / sqrt(N)` in `[0.35, 1.10]` and scalar bit-length ratio in `[0.45, 0.56]` `[pcc:unverified]`.

- **P2 (Panel 2 — Faulty Short-2D-GLV-Scalar Positive Control B):**
  - On `12` `j = 0` curves (`12b..22b`, `48` faulty targets with `|k_1|, |k_2| <= floor(N^{1/4})`), live 2D BSGS achieves `48/48` (`100.0%`) verified recovery with OLS exponent in `[0.20, 0.31]` (`<< 0.50`), beating matched `GLV-6` quotient rho (`48/48` verified, OLS in `[0.43, 0.57]`) by `>= 10.0x` at `22b` `[pcc:unverified]`.

- **P3 (Panel 3A — `|Aut(E)| in {2, 4, 6}` Constant-Factor Speedup Ceiling):**
  - On `28` cold curves (`12b..18b`), all `4`-seed primary solves (`40/40` `j = 0`, `40/40` `j = 1728`, `32/32` generic across all matched arms) and `16`-seed calibration solves verify `100.0%` `[pcc:unverified]`.
  - OLS slopes for bare, `<-1>`, `GLV-4`, and `GLV-6` quotient rho all remain locked near `0.50` (`[0.42, 0.58]`) with zero asymptotic exponent drop `[pcc:unverified]`.
  - Constant-factor step ratios concentrate around theoretical ceilings: `bare / neg2` in `[1.20, 1.65]` (theory `1.4142`), `bare / glv4` in `[1.70, 2.30]` (theory `2.0000`), and `bare / glv6` in `[2.05, 2.85]` (theory `2.4495`, saving `<= 1.35` bits empirically vs `1.2925` bits asymptotic ceiling) `[pcc:unverified]`.

- **P4 (Panel 3B & 3C — 2D Area-Conservation Wall & Generic `|Aut| = 2` Wall):**
  - Across `20,000` cold uniform `j = 0`/`j = 1728` scalars, mean `max(|k_1|, |k_2|) / sqrt(N)` stays `Theta(1)` (`[0.35, 1.10]`), short-box hit fraction matches exact random geometry `4/sqrt(N)` (`|Z| < 3.0`), ROC AUC stays in `[0.47, 0.53]`, and bias-corrected `MI_bc <= 0.010` bits `[pcc:unverified]`.
  - Across all `8` generic curves (`a != 0, b != 0`), exact enumeration confirms `8/8` have `|Aut(E)| == 2` (`0` extra automorphisms) and mean `|Delta_pi| / p` lies in `[1.8, 3.8]` (Sato–Tate expectation `3.0`) `[pcc:unverified]`.

- **P5 (Panel 4 — Live E2E Benchmarks & `secp256k1` Concrete Ceiling):**
  - `biased_glv_2d_box_bsgs_control` (`48/48`, `OLS ~ 0.25`) is the ONLY sub-rho arm; `j0_glv6_equivalence_rho` (`40/40`, `OLS ~ 0.50`, `O(1)` RAM), `j1728_glv4_equivalence_rho` (`40/40`, `OLS ~ 0.50`, `O(1)` RAM), and `generic_neg2_rho` (`32/32`, `OLS ~ 0.50`, `O(1)` RAM) all stay `Theta(sqrt(N))`, and `cold_glv_short_box_probe` solves `0/20` (`<= 1/20` under `4/sqrt(N)` random geometry) cold curves `[pcc:unverified]`.

- **P6 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/GlvGlsAutomorphismSpeedupWall.lean` compiles under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, `0` custom axioms, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.
