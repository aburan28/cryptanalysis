# Pre-Registered Predictions (`PRIME-MARSAGLIA-HYPERPLANE-WEYL-DISCREPANCY-SPECTRAL-EC-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Marsaglia Hyperplane & Spectral Positive Control A):** Across all `24` primes (`12b..22b`), BOTH `F_p^+` additive progressions and `LCG`s (small-$a \in [2, 8]$ and random-$a$) achieve `24/24` (`100.0%`) exact dual-lattice Weyl phase coherence $|W(v^*)| = 1.0000$ (error $< 10^{-9}$) with short dual norms $\|v^*\| \le \sqrt{2/\sqrt{3}} \, p^{1/2}$, catastrophic 2D `16x16` grid collapse on `F_p^+` and small-$a$ `LCG`, and `24/24` (`100.0%`) exact $O(1)$ recovery with OLS `ops30` slope in `[-0.02, 0.02]` (`<< 0.50`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any control failing $|W(v^*)| > 0.999999$ or failing exact parameter/key recovery (`[pcc:unverified]`).

- **P2 (Panel 2 — Exact Algebraic `S_3` Curve-Incidence Positive Control B):** Across all `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`) $\times$ `1,000` consecutive pairs (`28,000` pairs), `S_3(x([k]G), x([k+1]G), x(G)) == 0 (mod p)` holds `28,000/28,000` (`100.0%`) AND $O(1)$ quadratic root solving recovers `{x([k-1]G), x([k+1]G)}` from `(x(Q), x(G))` alone `28,000/28,000` (`100.0%`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any non-zero `S_3` residual or any quadratic root set mismatch out of `28,000` pairs (`[pcc:unverified]`).

- **P3 (Panel 3A & 3B — Cold `E(F_p)` Equidistribution & Marsaglia Non-Existence Wall):** Across all `28` cold curves (`M = 1,000`), 1D star discrepancy $D_M^*(1\mathrm{D})$ matches the uniform KS baseline (mean in `[0.020, 0.040]`, `0/28` extreme collapse), 2D `8x8` grid occupancy hits `~100%` (`>= 95%` on `28/28`) and `16x16` occupancy matches Poisson `~98%` (`>= 90%` on `28/28`, vs `< 40%` on `F_p^+`), AND over all `288` 2D (`[-8, 8]^2 \ {0}`) and `728` 3D (`[-4, 4]^3 \ {0}`) dual vectors, `0/28` cold curves exhibit any Marsaglia peak (`max |W(h)|` sits in `[0.05, 0.16]`, achieving `> 25 sigma` separation below the `1.0000` control peak) (`[pcc:unverified]`).
  - *Falsification / positive lead:* If `>= 3/28` cold curves produced a reproducible dual-lattice peak `max |W(h)| > 0.25` or persistent 2D grid occupancy `< 85%` (`[pcc:unverified]`).

- **P4 (Panel 3C — Pure-`(G, Q)` Next-State Simulation & Zero `k`-Leakage):** Across `28,000` cold targets, pure-`(G, Q)` forward `S_3` chain simulation reproduces `(x([k]G), x([k+1]G), x([k+2]G))` `28,000/28,000` (`100.0%`) without reading `k`, while 2D/3D spectral features yield scalar-recovery `AUC` in `[0.48, 0.52]` and bias-corrected mutual information `MI_bc < 0.005` bits (`[pcc:unverified]`).
  - *Falsification / positive lead:* If `AUC > 0.54` or `MI_bc > 0.02` bits persisted across held-out curves (`[pcc:unverified]`).

- **P5 (Panel 4 — End-to-End Live Benchmarks):** `lcg_spectral_3output_o1_control` (`24/24`, OLS `~0.00`) and `fp_plus_1output_o1_control` (`24/24`, OLS `~0.00`) solve in $O(1)$; `cold_ec_pollard_rho_w16_neg` verifies `112/112` solves (`28` curves $\times$ `4` targets) with OLS `ops30` slope in `[0.44, 0.56]` and $O(1)$ peak memory (`< 2 KiB`); BOTH `cold_ec_marsaglia_spectral_probe` (`0/28`) and `cold_ec_s3_orbit_extrapolation_probe` (`0/28`) record `0` cold solves despite `100.0%` exact `S_3` orbit prediction (`[pcc:unverified]`).

- **P6 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):** `lean/MarsagliaWeylDiscrepancyEcWall.lean` compiles under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, zero custom axioms or `native_decide`, and `#print axioms` strictly within `[propext, Quot.sound]` (`[pcc:unverified]`).
