# Preregistered Predictions: `PRIME-BIRATIONAL-MODELS-MONTGOMERY-EDWARDS-HESSIAN-INVARIANCE-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Exact 4-Model Birational Isomorphism Calibration Positive Control A

- **P1.1 (100% round-trip & homomorphism parity across 4 models):** Across all `24` curves (`12` `Curve25519`/`Ed25519`-family `#E = 4*N` curves and `12` Hessian `#E = 3*N` curves, `12b..18b`) and `1,000` points per curve (`24,000` total points), exact birational round-trip inversion `Phi^{-1}(Phi(P)) == P` and group-homomorphism parity `Phi(P +_W Q) == Phi(P) +_{M/E/H} Phi(Q)` succeed on `24,000/24,000` (`100.0%`) points with zero exceptions [pcc:unverified].

## Panel 2 — Cofactor-Subgroup `k mod 4` / `k mod 3` Leak Positive Control B

- **P2.1 (100% cofactor leak on full group):** On the `12` `4*N` curves (`12,000` full-group targets), `O(1)` Pohlig–Hellman cofactor projection `[N]Q` recovers exact `k mod 2` and `k mod 4` on `12,000/12,000` (`100.0%`) targets; on the `12` `3*N` Hessian curves (`12,000` full-group targets), `[N]Q` recovers exact `k mod 3` on `12,000/12,000` (`100.0%`) targets [pcc:unverified].

## Panel 3 — Core Prime-Order Model-Invariance & Non-Existence Wall

- **P3.1 (Exact prime-order non-existence — Panel 3A):** Across all `28` cold prime-order `E(F_p)` curves (`12b..18b`, `#E = N` prime `> 5`), `0/28` admit an `F_p`-rational Montgomery model (`0` rational `2`-torsion), `0/28` admit a Twisted Edwards model (`0` rational `4`-torsion), and `0/28` admit a Hessian model (`0` rational `3`-torsion) [pcc:unverified].
- **P3.2 (`F_p`-BM linear complexity saturation — Panel 3B):** Across all `16` `4*N` curves (`p` in `9b..11b`, `N` prime), all `4` coordinate models (`W_x`, `M_u`, `Ed_x`, `Ed_y`: `16/16` each) and all `64/64` pole-free `PGL_2(F_p)` Möbius transforms saturate maximal `F_p`-BM linear complexity with mean `LC / N in [0.47, 0.53]`, OLS slope `d ln(LC) / d ln(N) in [0.95, 1.05]`, and `R^2 > 0.999`, while the `F_p^*` multiplicative positive control yields exact `LC == 1` on `16/16` primes [pcc:unverified].
- **P3.3 (Cross-model `13`-smoothness, `AUC`, and `MI_bc` invariance — Panel 3C):** Across `24,000` prime-order subgroup targets (`12` `4*N` curves + `12` `3*N` curves) and `14,000` cold targets (`28` curves x `4` Möbius transforms), every coordinate model's `13`-smoothness density matches uniform random (`mean |Z| < 1.5`), mean `ROC AUC` lies in `[0.48, 0.52]`, and mean bias-corrected `MI_bc <= 0.005` bits [pcc:unverified].

## Panel 4 — End-to-End Live Benchmarks

- **P4.1 (Invariant `Theta(sqrt(N))` Pollard rho exponent across all 4 models):** Across `704/704` verified (`[k_rec]G == Q`) live `W = 16` negation Pollard rho solves spanning `12b..18b`, every model (`Weierstrass`, `Montgomery`, `Twisted Edwards`, `Hessian`, and cold `Weierstrass`) exhibits OLS step-count slope `in [0.44, 0.56]` (`Theta(sqrt(N))`), and `0/28` cold curves achieve model transfer or a Möbius smoothness boost beating rho [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Lean 4 formalization):** `lean/BirationalModelsCoordInvarianceEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, no custom `axiom`, no `native_decide`, and standard axioms `[propext, Quot.sound]` only [pcc:unverified].
