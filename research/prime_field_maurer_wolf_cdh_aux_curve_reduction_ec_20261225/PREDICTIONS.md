# Preregistered Predictions: `PRIME-MAURER-WOLF-CDH-TO-ECDLP-AUXILIARY-CURVE-REDUCTION-EC-WALL-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A: Live Maurer–Wolf `CDH`-Oracle `->` `ECDLP` via Smooth Auxiliary Curve `E_aux(F_N)`

- **P1.1 (100% black-box `CDH`-oracle Maurer–Wolf recovery):** Across all `24` prime-order curves (`12..20b`, non-smooth `N - 1`), constructing a cyclic `37`-smooth auxiliary curve `E_aux(F_N)` (`q_max <= 37`) and running implicit-exponent lifting + implicit Pohlig–Hellman using ONLY black-box `CDH` oracle queries (ZERO access to `k` inside the solver) recovers `24/24` (`100.0%`) exact verified `[k_rec]G == Q` keys [pcc:unverified].
- **P1.2 (Polylog `CDH` query scaling smashes Pollard rho):** The log2 `CDH` query-count OLS slope across `12..20b` is strictly sub-rho (`OLS < 0.30 << 0.50`), beating matched `W = 16` Pollard rho at `20b` [pcc:unverified].

## Panel 2 — Positive Control B: Exact `CDH <=> SQDH` Polarization & Smooth `N - 1` Multiplicative Maurer Reduction

- **P2.1 (Exact `CDH <=> SQDH` equivalence):** Across `24` prime-order curves (`100` pairs/curve = `2,400` pairs), `[2^{-1} mod N]([(a+b)^2]G - [a^2]G - [b^2]G) == [a*b]G` holds on `2,400/2,400` (`100.0%`) pairs (`3` `SQDH` calls -> `1` `CDH` call), and `CDH(A, A) == SQDH(A)` holds on `2,400/2,400` (`100.0%`) pairs [pcc:unverified].
- **P2.2 (Direct multiplicative `F_N^*` Maurer reduction on smooth `N - 1`):** Across `16` prime-order curves (`12..20b`) with `37`-smooth `N - 1`, implicit Pohlig–Hellman in `F_N^*` using ONLY black-box `CDH` queries recovers `16/16` (`100.0%`) verified keys with polylog query OLS slope `< 0.30 << 0.50` [pcc:unverified].

## Panel 3A — Cold Auxiliary-Curve Abundance vs Black-Box `SQDH`/`CDH` Oracle-Circularity Wall

- **P3A.1 (100% smooth auxiliary-curve abundance on cold curves):** Across `28` unfiltered cold prime-order `E(F_p)` curves (`4`/bitwidth `12..18b`), cyclic `37`-smooth auxiliary curves `E_aux(F_N)` (`q_max <= 37`) are found and certified on `28/28` (`100.0%`) cold curves in milliseconds — proving the Maurer–Wolf obstacle is NOT finding `E_aux(F_N)` [pcc:unverified].
- **P3A.2 (Zero cold `SQDH`/`CDH` leakage & 0/28 cold Maurer–Wolf solves):** Across `28,000` cold targets (`1,000`/curve), coordinate-only `SQDH` probes match `[k^2]G` on `0/28` curves above random `1/N`, leak `LSB(k^2 mod N)` or `Legendre((k^3 + A*k + B)/N)` on `0/28` curves (`mean ROC-AUC in [0.49, 0.51]`, `mean MI_bc <= 0.005` bits, `max |Z| < 3.5`), and achieve `0/28` cold Maurer–Wolf solves [pcc:unverified].

## Panel 3B — Naive Coordinate-Space Auxiliary Curve `E_aux(x(Q))` Breakdown Wall

- **P3B.1 (Zero correlation from visible-coordinate `E_aux(x(Q))` lift):** Across all `28` cold curves (`28,000` targets), `28,000/28,000` (`100.0%`) explicit smooth `E_aux(F_N)` discrete logs `u_vis = dlog_{P_aux}(Lift(x(Q) mod N))` are computed, yet `0/28` curves correlate `u_vis` with `k` (`mean ROC-AUC in [0.49, 0.51]`, `mean MI_bc <= 0.005` bits, `max |Z| < 3.5`) and `0/28` cold solves occur [pcc:unverified].

## Panel 4 — E2E Head-to-Head Benchmark

- **P4.1 (Sharp oracle-aided vs cold boundary):** Live `W = 16` cycle-free negation Pollard rho recovers `112/112` (`100.0%`) verified cold targets across the `28` cold curves (`12..18b`) in `O(1)` RAM (`< 1 KiB`) with `OLS in [0.42, 0.58]` (`~ 0.50`), strictly dominating cold Maurer–Wolf (`0/28` solves) while oracle-aided Maurer–Wolf (`24/24` solves, `OLS << 0.50`) strictly dominates Pollard rho whenever a `CDH`/`SQDH` oracle is granted [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Core Lean 4 proof):** `lean/MaurerWolfCdhAuxCurveReductionEcWall.lean` builds under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 165` public constructive theorems, `0 sorry`, no custom `axiom`, no `native_decide`, standard axioms `[propext, Quot.sound]` only, certifying exact `CDH <=> SQDH` polarization, implicit-exponent arithmetic laws, the complete `ECDLP <=_p CDH <=_p SQDH <=_p ECDLP` circularity triangle + Shoup `Omega(sqrt(N))` transfer, and concrete `secp256k1` certification [pcc:unverified].
