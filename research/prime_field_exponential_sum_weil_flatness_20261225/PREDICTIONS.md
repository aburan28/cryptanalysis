# Pre-Registered Predictions (`PRIME-EXPONENTIAL-SUM-KLOOSTERMAN-GAUSS-WEIL-BOUND-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Gauss, Kloosterman Weil Bound, & `F_p^+` Dirac Spike):**
  - Across `24` odd primes (`p in [11, 257]`), `24/24` (`100.0%`) quadratic Gauss sums satisfy `||G(p)|^2 - p| < 1e-9` `[pcc:unverified]`.
  - Across `2,400` `(a, b, p)` triples, `2,400/2,400` (`100.0%`) satisfy the Weil–Estermann bound `|Kl(a, b; p)| <= 2 * sqrt(p)` (`0` violations), with normalized `Kl / (2 sqrt(p))` matching Sato–Tate semicircular moments (`|mean| < 0.04`, `var in [0.22, 0.28]`) `[pcc:unverified]`.
  - Across `20` `F_p^+` instances (`10b..14b`), `20/20` (`100.0%`) exhibit exact normalized Dirac peak `1.0000` (`peak / sqrt(p) = sqrt(p) > 30 sigma`) and exact `k` recovery `[pcc:unverified]`.
  - *Instrument failure threshold:* Any Gauss error `>= 1e-9`, any Weil violation, or any `F_p^+` recovery miss `[pcc:unverified]`.

- **P2 (Positive Control B — Composite-Order Subgroup `d | #E(F_p)` Periodic Fourier Spikes):**
  - Across `16` composite-order curves (`10b..14b`, `d in {3, 5, 7, 11}`), `16/16` (`100.0%`) exhibit macroscopic harmonic spikes at `c = j * (#E / d)` exceeding `15 sigma` above flat Rayleigh null, exact `k mod d` recovery (`16/16`), and coset discrimination `AUC = 1.0000` `[pcc:unverified]`.
  - *Instrument failure threshold:* Fewer than `16/16` exact recoveries, any peak `<= 15 sigma`, or `AUC < 0.999` `[pcc:unverified]`.

- **P3 (Panel 3A — Cold Prime-Order `E(F_p)` Kohel–Shparlinski Cancellation & Parseval Flatness):**
  - Across `16` cold prime-order curves (`9b..12b`, `64` additive spectra + `16` Legendre spectra), `100.0%` satisfy exact Parseval `sum |S(a, c)|^2 == N * (N - 1)` to `< 1e-7` relative error `[pcc:unverified]`.
  - `max_c |S(a, c)| / sqrt(N)` stays tightly within `[2.0, 4.5]` (`0` macroscopic spikes `> 5 sqrt(N)`), and normalized peak `max_c |S| / N` decays with OLS log-log slope in `[-0.55, -0.38]` (centered near `-0.50`, with local `sqrt(ln N / N)` slope `~ -0.44`) `[pcc:unverified]`.
  - *Falsification of flatness / positive lead:* Any cold prime-order curve exhibiting a repeatable peak `max_c |S(a, c)| / sqrt(N) > 6.0` or normalized peak decay slope `> -0.30` `[pcc:unverified]`.

- **P4 (Panel 3B — `28,000`-Target Character-Observable `MI_bc` & Sub-Sampled `M = 128` SNR Collapse):**
  - Across `28` cold curves (`12b..18b`, `28,000` targets), Legendre `(x(Q)/p)`, Kloosterman `cos(2pi(x + x^{-1})/p)`, Walsh parity of `x(Q)`, and `M = 128` Monte-Carlo Fourier correlators all yield pooled `AUC in [0.493, 0.507]` and `MI_bc <= 0.0002` bits against `k` parity, MSB, and `k mod 3` `[pcc:unverified]`.
  - Empirical `M = 128` estimator variance remains flat near `1/M = 0.00781` across `12b..18b`, while SNR `(1/N) / emp_var` collapses toward `0` with OLS slope in `[-1.08, -0.92]` `[pcc:unverified]`.
  - *Falsification of flatness / positive lead:* Any observable achieving pooled `|AUC - 0.5| > 0.012` or `MI_bc > 0.001` bits on cold targets `[pcc:unverified]`.

- **P5 (Panel 4 — Live Benchmarks on `28` Cold Curves `12b..18b`, `100%` Exact `[pcc:unverified]`):**
  - `pollard_rho_w16_neg` (`112/112` verified, `O(1)` RAM `< 2 KiB`) and `character_partition_rho_w16` (`112/112` verified) both exhibit OLS `fmul`/`ops30` slopes in `[0.45, 0.56]` (`~0.50`), with `character_partition_rho_w16` incurring strict `> 1.5x` `fmul` overhead and zero asymptotic speedup `[pcc:unverified]`.
  - `spectral_correlator_scan` (`28/28` verified) scales with OLS slope in `[0.95, 1.05]` (`~1.00`), losing to `pollard_rho_w16_neg` on `28/28` curves and by `> 100x` at `18b` `[pcc:unverified]`.

- **P6 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/ExponentialSumWeilFlatness.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, zero external dependencies, and standard axioms only `[pcc:unverified]`.
