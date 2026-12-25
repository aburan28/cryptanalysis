# Report: RHO-ADVICE-AND-GRUMPY-20261222

Date: 2026-12-22
Branch: `research/prime-rho-advice-grumpy-20261222`
Directory: `research/prime_field_rho_advice_grumpy_20261222/`
Leads: `LEAD-RHO-advice-table-variants`, `LEAD-RHO-grumpy-store-all-schedules`
Status: **Complete** — **3,000 / 3,000** exact blind scalar recoveries `[pcc:unverified]`; pre-registered falsifier **NOT triggered** `[pcc:unverified]`.

## Executive Summary

We benchmarked four prime-field elliptic-curve collision schedules (plus deterministic balanced BSGS as a diagnostic reference) across three verified prime-order curves `p in {65537, 262147, 1048583}` (`16..20` bits, full group without negation map `{X, -X}`), with `n = 100` blind `[x_secret]G = Q` solves per cell and an independent A/A' replicate seed stream (`3,000` total solves, `100%` exact recovery `[pcc:unverified]`):

1. **`grumpy_store_all`** (zero precomputation, store every visited point with no DP filter): `c = E[steps] / sqrt(r)` spans **`1.165–1.333`** (`1.333` on `c16`, `1.258` on `c18`, `1.165` on `c20` in Stream A; A' replicates `1.286`, `1.237`, `1.334`) with **`0.00` restarts**, matching the textbook birthday constant `sqrt(pi/2) ≈ 1.253` `[pcc:unverified]`. Peak memory equals total steps (`340.8 / 643.9 / 1192.8` entries on Stream A) `[pcc:unverified]`.
2. **`advice_table_bl`** (Bernstein–Lange precomputed DP table of `T_adv in {64, 128, 256}` entries reused across `K = 16` targets): online steps drop to **`c = 0.232 / 0.210 / 0.131`** (`59.4 / 107.4 / 134.6` steps) `[pcc:unverified]`. The exact TMD tradeoff product `T_online * sqrt(T_adv) / sqrt(r)` is **`1.859 / 2.374 / 2.103`** (Stream A; A' `2.038 / 2.089 / 1.984`), matching the `T^2 * S = Omega(r)` curve `[pcc:unverified]`. In charged `F_p` operations (`inv_w = 10`), `online_ops_w10 * sqrt(T_adv) / sqrt(r)` is **`24.17–30.87`** (nearly `50×` above the `0.50` falsifier floor) `[pcc:unverified]`. Amortized over `K = 16` targets (`W_off / 16 + T_online`), `c_amort = 1.140 / 0.851 / 1.609` (Stream A), lower than `plain_dp_rho` on all three curves `[pcc:unverified]`.
3. **`plain_dp_rho`** (`W = 16` Montgomery-batched cycle-free DP rho): `c = 1.901 / 1.916 / 1.612` (includes the `16`-lane parallel DP tail) with **`0.00` restarts**, **only `6.45–6.49` ops/step (`inv_w = 10`)** and **`7.71–7.76` ops/step (`inv_w = 30`)** (`2.0×–4.3×` cheaper per step than unbatched walks) `[pcc:unverified]`, and peak memory of only **`29.0 / 29.4 / 50.5` DP entries** `[pcc:unverified]`.
4. **`best_of_2_shared_pm_w16`** (`W = 16` shared-inversion `(P+R, P-R)` DP-first rho): **exact recovery stays `100/100`**, but stateless DP-first selection introduces severe cycle/self-collision restarts as `dp_bits` grows: **`2.10 / 5.01 / 15.89` restarts** (`c = 1.796 / 7.272 / 10.278` on Stream A; replicated on A' at `1.985 / 7.857 / 11.146`) `[pcc:unverified]`. Charged cost also rises to **`8.44–8.49` ops/step (`inv_w = 10`)** (`+30.8%` vs `plain_dp_rho`) `[pcc:unverified]`.
5. **Diagnostic `bsgs_balanced`** (no negation map, `M = floor(sqrt(r/2))`): `c = 1.342 / 1.368 / 1.415` (Stream A), matching `sqrt(2) ≈ 1.414`, with `0.00` restarts and peak memory `180 / 362 / 724` entries `[pcc:unverified]`.

Note on negation map: all four primary schedules operate on the full group of order `r` without canonical `±Y` equivalence. Enabling negation equivalence `{X, -X}` divides effective group size by `2` and scales collision constants by `1 / sqrt(2)`.

## Pre-registered Falsifier Verdict

- Condition 1 (`grumpy_store_all` achieves `E[steps] / sqrt(r) < 0.80`): **FALSE** (`min_grumpy_c = 1.164691` on `c20` Stream A) `[pcc:unverified]`.
- Condition 2 (`advice_table_bl` achieves `online_ops_w10 * sqrt(T_adv) < 0.50 * sqrt(r)`): **FALSE** (`min_advice_tmd_ops_w10 = 24.169820` on `c16` Stream A) `[pcc:unverified]`.
- Overall falsifier verdict: **NOT TRIGGERED (`false`)** `[pcc:unverified]`.

## Detailed Measurements (Stream A, `n = 100` Blind Solves/Cell)

| Curve | Schedule | Exact | `mean_steps` | `c = steps/sqrt(r)` | `ops10/step` | `ops30/step` | `mean_mem` | `restarts` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `c16` | `plain_dp_rho` | 100/100 `[pcc:unverified]` | 486.1 `[pcc:unverified]` | 1.901 `[pcc:unverified]` | 6.49 `[pcc:unverified]` | 7.76 `[pcc:unverified]` | 29.0 `[pcc:unverified]` | 0.00 `[pcc:unverified]` |
| `c16` | `best_of_2_shared_pm_w16` | 100/100 `[pcc:unverified]` | 459.3 `[pcc:unverified]` | 1.796 `[pcc:unverified]` | 8.49 `[pcc:unverified]` | 9.76 `[pcc:unverified]` | 37.8 `[pcc:unverified]` | 2.10 `[pcc:unverified]` |
| `c16` | `grumpy_store_all` | 100/100 `[pcc:unverified]` | 340.8 `[pcc:unverified]` | 1.333 `[pcc:unverified]` | 13.00 `[pcc:unverified]` | 33.00 `[pcc:unverified]` | 340.8 `[pcc:unverified]` | 0.00 `[pcc:unverified]` |
| `c16` | `advice_table_bl` (online) | 100/100 `[pcc:unverified]` | 59.4 `[pcc:unverified]` | 0.232 `[pcc:unverified]` | 13.00 `[pcc:unverified]` | 33.00 `[pcc:unverified]` | 64.0 `[pcc:unverified]` | 0.89 `[pcc:unverified]` |
| `c16` | `bsgs_balanced` (ref) | 100/100 `[pcc:unverified]` | 343.2 `[pcc:unverified]` | 1.342 `[pcc:unverified]` | 12.97 `[pcc:unverified]` | 32.91 `[pcc:unverified]` | 180.0 `[pcc:unverified]` | 0.00 `[pcc:unverified]` |
| `c18` | `plain_dp_rho` | 100/100 `[pcc:unverified]` | 980.8 `[pcc:unverified]` | 1.916 `[pcc:unverified]` | 6.46 `[pcc:unverified]` | 7.71 `[pcc:unverified]` | 29.4 `[pcc:unverified]` | 0.00 `[pcc:unverified]` |
| `c18` | `best_of_2_shared_pm_w16` | 100/100 `[pcc:unverified]` | 3723.1 `[pcc:unverified]` | 7.272 `[pcc:unverified]` | 8.44 `[pcc:unverified]` | 9.69 `[pcc:unverified]` | 43.7 `[pcc:unverified]` | 5.01 `[pcc:unverified]` |
| `c18` | `grumpy_store_all` | 100/100 `[pcc:unverified]` | 643.9 `[pcc:unverified]` | 1.258 `[pcc:unverified]` | 13.00 `[pcc:unverified]` | 33.00 `[pcc:unverified]` | 643.9 `[pcc:unverified]` | 0.00 `[pcc:unverified]` |
| `c18` | `advice_table_bl` (online) | 100/100 `[pcc:unverified]` | 107.4 `[pcc:unverified]` | 0.210 `[pcc:unverified]` | 13.00 `[pcc:unverified]` | 33.00 `[pcc:unverified]` | 128.0 `[pcc:unverified]` | 1.93 `[pcc:unverified]` |
| `c18` | `bsgs_balanced` (ref) | 100/100 `[pcc:unverified]` | 700.2 `[pcc:unverified]` | 1.368 `[pcc:unverified]` | 12.98 `[pcc:unverified]` | 32.96 `[pcc:unverified]` | 362.0 `[pcc:unverified]` | 0.00 `[pcc:unverified]` |
| `c20` | `plain_dp_rho` | 100/100 `[pcc:unverified]` | 1651.3 `[pcc:unverified]` | 1.612 `[pcc:unverified]` | 6.45 `[pcc:unverified]` | 7.71 `[pcc:unverified]` | 50.5 `[pcc:unverified]` | 0.00 `[pcc:unverified]` |
| `c20` | `best_of_2_shared_pm_w16` | 100/100 `[pcc:unverified]` | 10526.0 `[pcc:unverified]` | 10.278 `[pcc:unverified]` | 8.44 `[pcc:unverified]` | 9.69 `[pcc:unverified]` | 81.5 `[pcc:unverified]` | 15.89 `[pcc:unverified]` |
| `c20` | `grumpy_store_all` | 100/100 `[pcc:unverified]` | 1192.8 `[pcc:unverified]` | 1.165 `[pcc:unverified]` | 13.00 `[pcc:unverified]` | 33.00 `[pcc:unverified]` | 1192.8 `[pcc:unverified]` | 0.00 `[pcc:unverified]` |
| `c20` | `advice_table_bl` (online) | 100/100 `[pcc:unverified]` | 134.6 `[pcc:unverified]` | 0.131 `[pcc:unverified]` | 13.00 `[pcc:unverified]` | 33.00 `[pcc:unverified]` | 256.0 `[pcc:unverified]` | 1.15 `[pcc:unverified]` |
| `c20` | `bsgs_balanced` (ref) | 100/100 `[pcc:unverified]` | 1448.8 `[pcc:unverified]` | 1.415 `[pcc:unverified]` | 12.99 `[pcc:unverified]` | 32.98 `[pcc:unverified]` | 724.0 `[pcc:unverified]` | 0.00 `[pcc:unverified]` |

### `advice_table_bl` Offline & Multi-Target Amortization (`K = 16`, Stream A)

| Curve | `T_adv` | `dp_bits` | `mean_offline_steps` | `amortized_steps_k16` | `amortized_c_k16` | `tmd_prod_steps` | `tmd_prod_ops_w10` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `c16` | 64 | 5 | 3714.3 `[pcc:unverified]` | 291.6 `[pcc:unverified]` | 1.140 `[pcc:unverified]` | 1.859 `[pcc:unverified]` | 24.17 `[pcc:unverified]` |
| `c18` | 128 | 5 | 5253.4 `[pcc:unverified]` | 435.7 `[pcc:unverified]` | 0.851 `[pcc:unverified]` | 2.374 `[pcc:unverified]` | 30.87 `[pcc:unverified]` |
| `c20` | 256 | 6 | 24207.9 `[pcc:unverified]` | 1647.6 `[pcc:unverified]` | 1.609 `[pcc:unverified]` | 2.103 `[pcc:unverified]` | 27.34 `[pcc:unverified]` |

## A/A' Replicate Control

All 15 `(curve, schedule)` pairs reproduced between independent streams A and A' with `0.8%–14.5%` relative difference in `c = E[steps] / sqrt(r)` (well inside the pre-registered `25%` sampling-noise band for `n = 100` birthday solves) `[pcc:unverified]`:

- `plain_dp_rho`: `2.1%` (`c16`), `0.8%` (`c18`), `4.2%` (`c20`) `[pcc:unverified]`.
- `best_of_2_shared_pm_w16`: `10.5%` (`c16`), `8.0%` (`c18`), `8.4%` (`c20`) `[pcc:unverified]`.
- `grumpy_store_all`: `3.5%` (`c16`), `1.7%` (`c18`), `14.5%` (`c20`) `[pcc:unverified]`.
- `advice_table_bl`: `9.6%` (`c16`), `12.0%` (`c18`), `5.7%` (`c20`) `[pcc:unverified]`.
- `bsgs_balanced`: `5.1%` (`c16`), `5.6%` (`c18`), `3.6%` (`c20`) `[pcc:unverified]`.

## Lean 4 Formalization (`lean/TmdTradeoff.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`), `0 sorry`, standard axioms only (`[propext, Quot.sound]`):

- `balanced_store_all_am_gm`: `N ≤ M * T → 4 * N ≤ (M + T) * (M + T)` (`M + T ≥ 2 sqrt(N)`).
- `balanced_store_all_tight`: `4 * (M * M) = (M + M) * (M + M)`.
- `advice_amort_identity` / `advice_amort_exact`: `P + K * T_on = K * (P / K + T_on) + P % K`.
- `advice_amort_mono`: `0 < K1 → K1 ≤ K2 → P / K2 + T_on ≤ P / K1 + T_on`.
- `bl_tradeoff_floor`: `4 * (q * S * L) ≤ (q + L) * (q + L) * S` (`T_on^2 * S ≥ 4 * r`).

## Artifacts & Limits

- Raw measurements: `results/measurements.json` (`740 ms` release runtime, `0` errors `[pcc:unverified]`).
- Figures: `REPORT.svg` (`12.1 KiB`), `REPORT.pdf` (`42.1 KiB`).
- Limits: small `16..20`-bit prime-order curves; affine arithmetic only; no negation map in baseline comparison; `best_of_2_shared_pm_w16` cycle-escape tuning (e.g., non-stateless tie-breaker or cycle-free fallback) is left as follow-up work.
