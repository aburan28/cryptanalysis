# Pre-Registered Predictions (`PRIME-VIETA-SLOPE-LINE-SIEVE-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Control 1A — Exact Vieta Slope-Sieve Completeness & Compression):** Across all `24` prime-order curves (`10..16b`, `480` targets at $m = 2$) and `12` curves (`10..12b` at $m = 3$), the $O(1)$-RAM Vieta slope sieve recovers **`100.0%`** of all genuine $\mathcal{B}^2$ relations and **`100.0%`** of all genuine $\mathcal{B}^3$ collinear triples (`0` false negatives, `0` false positives vs exhaustive ground truth), while achieving exact compression ratios $p / (2L - 1)$ (`~15x..160x` across `10..16b`) at $m = 2$ and $p^2 / (9 L^3)$ (`~15x..140x` across `10..12b`) at $m = 3$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any recall `< 100.0%` or any false positive (`> 0`) against exhaustive ground truth `[pcc:unverified]`.

- **P2 (Control 1B — Live $\mathbb{F}_p^*$ 2D Line Sieving Sub-Rho Smoothness):** Across all `10` safe primes (`24..32b`), both `line_sieve_2d_fp_star` and matched `pollard_rho_fp_star` verify `10/10` (`100%`) exact $g^{k_{\text{rec}}} \equiv h \pmod p$ solves. `line_sieve_2d_fp_star` achieves a strictly sub-`0.50` OLS `ops` scaling slope (expected `[0.15, 0.40]`) versus `[0.45, 0.56]` for `pollard_rho_fp_star`, and strictly beats `pollard_rho_fp_star` in `ops` on `30..32b` safe primes (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed discrete log recovery or `line_sieve_2d_fp_star` OLS `ops` slope `>= 0.45` `[pcc:unverified]`.

- **P3 (Panel 2 — Exact Last-Coefficient Wraparound & Conservation on Prime-Order `E(F_p)`):** Across all `24` prime-order curves (`12..18b`):
  - At $m = 2$ (`>= 200,000` Vieta-filtered slopes): $e_2(m) \bmod p$ is uniform on $[0, p-1]$ (chi-squared and KS `p > 0.05`), $\Pr[e_2(m) < L_2^2]$ matches $L_2^2 / p$ (`|Z| < 2.0`), genuine $\mathcal{B}^2$ relation yield matches $\sum L_2(L_2+1)/(2p)$ (`|Z| < 2.0`), and work per relation scales as $\Omega(p / L_2)$ (`[pcc:unverified]`).
  - At $m = 3$ (`>= 200,000` independent Vieta-filtered $(s, e_2)$ pairs): $e_3(m, b) \bmod p$ is uniform on $[0, p-1]$ (chi-squared and KS `p > 0.05`), $\Pr[e_3 < L_3^3]$ matches $L_3^3 / p$ (`|Z| < 2.0`), and genuine $\mathcal{B}^3$ hit probability per candidate line matches $\Theta(1/p)$ ($\Omega(p)$ candidates per relation) (`[pcc:unverified]`).
  - Direct small-$(m, b)$ box sieving (`1 <= m <= 12, |b| <= 120`, `69,408` lines) keeps $m^2 \le 144 < p$ small yet wraps $e_2, e_3 \bmod p$, yielding zero enrichment over matched `random_line_null` (`|Z| < 2.0`) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* Significant non-uniformity (`p < 0.001`) producing `>= 2x` relation enrichment (`Z > 3.0`) over the uniform conservation null `[pcc:unverified]`.

- **P4 (Panel 3 — Matched Cold ECDLP Shootout, `12..18b`, `64/64` Verified):** Across all `16` prime-order curves (`12..18b`), all `64/64` solves (`16` `vieta_slope_sieve_m2_ic` + `16` `mitm_hash_m2_ic` + `32` `pollard_rho_w16`) verify `[k_rec]G == Q`. `vieta_slope_sieve_m2_ic` scales at OLS `ops30` slope `>= 0.75` (expected `[0.90, 1.15]` reflecting $\Theta(N \log N)$) and loses strictly in `ops30` and wall time to BOTH `mitm_hash_m2_ic` (expected slope `[0.85, 1.10]`, `~10x..30x` faster) and matched $W = 16$ negation-map `pollard_rho_w16` (expected slope `[0.45, 0.56]`, `> 500x` faster at `18b`) on **`16/16`** curves (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If `vieta_slope_sieve_m2_ic` achieved OLS `ops30` slope `< 0.55` or beat `pollard_rho_w16` on any curve `[pcc:unverified]`.

- **P5 (Panel 4 — Zero-Dependency Core Lean 4 Formalization):** `lean/VietaSlopeLineSieve.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 55` constructive proved theorems, `0 sorry`, and standard axioms only (`propext`, `Classical.choice`, `Quot.sound` at most) (`[pcc:unverified]`).
