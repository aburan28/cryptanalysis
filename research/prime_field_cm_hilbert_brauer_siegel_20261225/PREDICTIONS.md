# Pre-Registered Predictions (`PRIME-CM-HILBERT-CLASS-POLY-BRAUER-SIEGEL-EC-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Exact Cornacchia, `H_D(X)`, & Live Atkin–Morain `ECPP`):** Exact Cornacchia (`4p = t^2 + |D| v^2`) and integer Hilbert class polynomials `H_D(X)` (`13` `h = 1` orders + `7` `h = 2` discriminants) construct `100/100` exact CM curves (`#E(F_p) = p + 1 +- t` verified by independent BSGS). Live Atkin–Morain `ECPP` proves primality for `20/20` primes (`20b..44b`) with `100%` independent certificate verification (`[m]P = O`, `[m/q]P != O`, `q > (ceil(N^{1/4}) + 1)^2`), mean curve trials per step `<= 15`, and logarithmic chain depth `<= 16` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed CM construction (`< 100/100`) or any failed independent ECPP certificate link (`< 20/20`) `[pcc:unverified]`.

- **P2 (Positive Control B — `j = 0 / 1728` CM Orbit-Rho & `2D-GLV` Planted-vs-Cold Split):** Across `24` matched CM curves (`12` `j = 0`, `12` `j = 1728`, `12b..18b`), `H_{-3}(0) == 0` and `H_{-4}(1728) == 0` hold `24/24`; `cm_orbit_rho_w16` achieves `96/96` verified solves with mean step speedup `~2.1x..2.6x` (`j = 0`, theory `sqrt(6) = 2.45x`) and `~1.8x..2.2x` (`j = 1728`, theory `sqrt(4) = 2.00x`) over unquotiented `std_rho_w16` (and `~1.4x..1.8x` over `neg_rho_w16`), while keeping OLS `fmul_eq` slope in `[0.45, 0.56]`. Planted `2D-GLV` short-box BSGS (`|k_i| <= N^{1/4}`) verifies `24/24` with OLS slope in `[0.22, 0.32]`, whereas cold uniform `2D-GLV` BSGS scales in `[0.46, 0.55]` (`[pcc:unverified]`).
  - *Falsification of constant-factor cap:* If `cm_orbit_rho_w16` achieved OLS `fmul_eq` slope `< 0.42` or speedup `> 3.0x` over unquotiented rho at `16b..18b` `[pcc:unverified]`.

- **P3 (Core Brauer–Siegel Cold Class-Number Growth & Small-`|D|` Avoidance):** Across `32` cold prime-order `E(F_p)` curves (`12b..20b`), `0/32` hit any small-`|D|` (`|D| <= 163`) Hilbert class polynomial. Exact OLS log-log slopes vs `log_2(p)` fall in:
  - `log_2(|D_0|)`: `[0.85, 1.15]` (theory `~ 1.00`, median conductor `v <= 4`),
  - `log_2(h(D_0))`: `[0.38, 0.62]` (Brauer–Siegel theory `0.50`),
  - `log_2(total_bits(H_{D_0}))`: `[0.88, 1.25]` (theory `>= 1.00`, `Omega(p log p)`),
  and Pearson correlation `|r|` between `h(D_0) / sqrt(p)` and normalized cold Pollard-rho work `S_rho` is `< 0.40` (consistent with `0`) (`[pcc:unverified]`).
  - *Falsification of Brauer–Siegel obstruction:* If `>= 3/32` cold curves hit `|D_0| <= 163` or `log_2(h(D_0))` OLS slope were `< 0.30` `[pcc:unverified]`.

- **P4 (Panel 4 — Head-to-Head End-to-End ECDLP Benchmarks):** Across `28` cold curves (`12b..18b`) and `24` CM curves (`12b..18b`), `100%` of DLP solvers verify `[k_rec]G == Q`:
  - `cold_pollard_rho_w16_neg` (`112/112`) and `cm_orbit_rho_w16` (`96/96`) both scale with OLS `fmul_eq` slope in `[0.45, 0.56]`,
  - `cm_class_group_form_enum_cost` (`28` curves) scales at OLS slope `>= 0.50` (`[0.50, 0.72]`) and produces `0/28` DLP relations,
  - `s3_ic_m2` (`28/28` verified solves, `100%` `S_3 = 0`) scales at OLS `fmul_eq` slope in `[0.76, 0.92]` (theory `5/6 = 0.833`) and loses strictly to `cold_pollard_rho_w16_neg` on `28/28` curves (`[pcc:unverified]`).

- **P5 (Core Lean 4 Formalization):** `lean/CmHilbertBrauerSiegel.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public `theorem`s, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only (`[propext, Classical.choice, Quot.sound]` at most), certifying Cornacchia/Hasse, `SL_2(Z)` BQF discriminant invariance, Goldwasser–Kilian–Atkin–Morain `ECPP` soundness, and the CM-vs-Rho complexity dichotomy (`[pcc:unverified]`).
