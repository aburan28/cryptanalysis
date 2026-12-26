# Pre-Registered Predictions (`PRIME-CYCLE-VOW-NIVASCH-BRENT-20261225`)

All quantitative predictions and thresholds below are frozen before implementation or measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Exact Functional-Graph Oracle Verification, `10..14b`, `512` Paired Starts):** All `6` cycle-finding algorithms (`floyd`, `brent`, `nivasch_k1`, `nivasch_k4`, `nivasch_k16`, `dp_single`) plus the ground-truth oracle achieve **`100.0%` (`512/512`)** exact cycle detection and cryptographically verified `[k_rec]G == Q` key recovery (`0` failures, `0` short-cycle traps under canonical `escape_full`) `[pcc:unverified]`. Mean empirical ratios match the exact analytic constants within sampling noise (`~ +-8%`):
  - Relative to ground-truth `rho = lambda + mu`: `dp_single` (`~1.03..1.10x`), `nivasch_k16` (`~1.02..1.05x`), `nivasch_k4` (`~1.08..1.14x`), `nivasch_k1` (`~1.21..1.29x`), `brent` (`~1.52..1.65x`), `floyd` (`~2.35..2.58x`) `[pcc:unverified]`.
  - Relative to `sqrt(M_eff)` (`M_eff = (N - 1)/2 + 1`, Brent 1980 / Nivasch 2004 normalization): `oracle` (`~1.25x`), `nivasch_k16` (`~1.29x`), `dp_single` (`~1.30..1.38x`), `nivasch_k4` (`~1.38x`), `nivasch_k1` (`~1.57x`), `brent` (`~1.98x`), `floyd` (`~3.09x`) `[pcc:unverified]`.
  - Nivasch `k = 1` mean peak stack size scales logarithmically near `ln(rho) + 0.58` (`~4..8` entries across `10..14b`) `[pcc:unverified]`.

- **P2 (Panel 2 — Single-Walk Shootout & `Omega(sqrt(N))` Invariance, `16..26b`, `640` Verified Solves):** Across all `16` prime-order curves (`16..26b`, `8` targets/curve $\times$ `5` algorithms = `640/640` verified `[k_rec]G == Q` solves):
  - Mean EC steps obey the strict ordering **`dp_vow_m1 (~1.04x rho) <= nivasch_k8 (~1.06x rho) < nivasch_k1 (~1.25x rho) < brent (~1.58x rho) < floyd (~2.47x rho)`** (with `brent < floyd`, `nivasch_k1 < brent`, and `dp_vow_m1 < floyd` on `16/16` curves, and `floyd / dp_vow_m1` in `[2.20, 2.65]`) `[pcc:unverified]`.
  - ALL five algorithms remain strictly locked to the $\Omega(\sqrt{N})$ exponent: every OLS scaling slope $\hat{\alpha}$ of $\log_2(\text{steps})$ vs $\log_2(N)$ falls in **`[0.46, 0.54]`** with `0.500` inside the `95%` confidence interval `[pcc:unverified]`.
  - Peak working-set RAM separates cleanly: `O(1)` (`< 256 B`) for `floyd` and `brent`, `O(ln N)` (`< 1 KiB`) for `nivasch_k1`, `O(k ln N)` (`< 4 KiB`) for `nivasch_k8`, and `O(theta * sqrt(N))` for `dp_vow_m1` `[pcc:unverified]`.

- **P3 (Panel 3a & 3b — Live `vOW` Parallel Latency Speedup & Total-Work Conservation, `576` Verified Solves):**
  - All `512/512` tuned-$\theta$ parallel `vOW` solves and `64/64` fixed-sparse-$\theta$ ablation solves verify `[k_rec]G == Q` (`100.0%`) `[pcc:unverified]`.
  - **Linear Latency Speedup (Panel 3a):** Across `M in {1, 4, 16, 64}` at tuned $\theta$, OLS slope of $\log_2(T_{\mathrm{wall}})$ vs $\log_2(M)$ lies in **`[-1.05, -0.90]`** (genuine `~3.8x / ~14-16x / ~48-62x` wall-round speedup at `24..26b`) `[pcc:unverified]`.
  - **Total-Work Conservation (Panel 3a):** Mean total work $W_{\mathrm{total}}(M) = M \cdot T_{\mathrm{wall}}(M)$ NEVER drops below the birthday floor: across `M in {4, 16, 64}`, the aggregate ratio $W_{\mathrm{total}}(M) / W_{\mathrm{total}}(1)$ satisfies **`>= 0.95`** (theory `>= 1.00`, rising gently to `~1.05..1.20` at `M = 64` from the `+ M / theta` DP tail), and the OLS exponent of $\log_2(W_{\mathrm{total}})$ vs $\log_2(N)$ stays in **`[0.46, 0.54]`** for EVERY `M in {1, 4, 16, 64}` `[pcc:unverified]`.
  - **Fixed-Sparse-$\theta$ Overhead Law (Panel 3b):** At `24..26b` with fixed $\theta = 2^{-8}$ (`1/theta = 256`), `W_total(64) / W_total(1)` inflates sharply (`> 2.5x`, matching `1 + 64*256 / sqrt(pi N / 4)`), confirming the exact `+ M / theta` DP-tail overhead penalty `[pcc:unverified]`.

- **P4 (Panel 3c — Golden-Collision vs Any-Collision Separation):** Across `b in {8, 10, 12, 14}` (`64` paired trials), any-collision search scales at OLS slope in **`[0.44, 0.56]`** ($\Theta(\sqrt{N})$) whereas planted golden-collision search (`w ~ sqrt(N)/4`) scales at OLS slope **`> 1.05`** (theory `1.25` for $N^{3/2}/\sqrt{w}$), exceeding any-collision by `> 100x` at `14b` `[pcc:unverified]`.

- **P5 (Panel 4 — Constructive Lean 4 Formalization):** `lean/CycleVowNivaschBrent.lean` compiles under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 55` theorems**, `0 sorry`, and standard axioms only, proving Floyd termination, Brent termination, Nivasch monotonic-stack invariant & detection, and `vOW` parallel total-work conservation `[pcc:unverified]`.
