# Graeffe Numeric Membership Pre-Filter (`GRAEFFE-FILTER-20261220`)

## Executive summary

We tested whether applying a numeric tower-membership pre-filter — comparing standard Graeffe (`graeffe_std`), symmetric Graeffe (`graeffe_sym`, the supplementary winner of PR #2884), and the quotient-ring tower (`qring` of PR #2794) — before Cantor-Zassenhaus root-finding (`cz`) cuts charged `F_p` operations per relation at `m in {3, 4}`, `t in {4, 5, 6}` on Kummer (`K1 p = 12289`, `K3 p = 40961`) and Dickson (`D1 p = 8191`) towers (addressing draft PR #2995 under `LEAD-ICP-shared-coefficient-membership`) `[pcc:unverified]`.

**Decision: positive component result** `[pcc:unverified]`. All three pre-filters deliver large, exact savings with zero squarefree mismatches, and `graeffe_sym_cz` is the cheapest pre-filter on every Kummer cell (`12/12` at both `1:20` and `1:200` ratios) and on Dickson `m = 4` (`3/3` at `1:200`) `[pcc:unverified]`:

- **P1 confirmed (exact bijection & repeated-root discriminator):** Across all `87,480` squarefree candidates (`18` cells x `2` ratios x `2` seed sets), all four arms agree with `0` verdict mismatches and `0` recovered-root-set mismatches, and `graeffe_sym` matches `graeffe_std` bit-for-bit on `100%` of inputs (`0` parity mismatches) `[pcc:unverified]`. On the `720` `sat_repeated` edge-case controls, `cz_unfiltered`, `graeffe_std_cz`, and `graeffe_sym_cz` accept `720/720` while `qring_cz` rejects `720/720`, reproducing the PR #2884 discriminator `[pcc:unverified]`.
- **P2 confirmed (`graeffe_sym_cz` cuts ops by >= 20% and beats `qring_cz` on Kummer):** Compared to `cz_unfiltered`, `graeffe_sym_cz` cuts charged `F_p` multiplications per relation by **`81.03%` to `86.78%`** at `1:20` (`18/18` cells) and **`87.72%` to `93.53%`** at `1:200` (`18/18` cells) `[pcc:unverified]`. On Kummer towers (`K1`, `K3`), `graeffe_sym_cz` beats `qring_cz` in **`12/12` cells at `1:20`** (`0.646x`–`0.789x` of `qring_cz` muls) and **`12/12` cells at `1:200`** (`0.510x`–`0.660x` of `qring_cz` muls — up to `49.0%` fewer multiplications than `qring_cz`) `[pcc:unverified]`.
- **P3 & controls (falsifier did not fire; A/A note):** No cell triggers the `< 5%` saving falsifier (minimum saving is `81.03%` at `1:20` and `87.72%` at `1:200`) `[pcc:unverified]`. In the Otto harness (`otto_lab/ledger.jsonl`, `28` entries, `otto audit` chain intact), the preregistered 5-seed `1:200` experiment is judged **`supported`** (`effect_ppm = 910213`, `91.02%` reduction; negative A/A control `effect_ppm = -44`, passed) `[pcc:unverified]`. On the per-cell `1:200` panel, the maximum A/A gap across all `18` cells and `4` arms is `2.60%` (`<= 5%`) `[pcc:unverified]`; on `1:20`, `7` of `72` arm-cell pairs slightly exceed `5%` (max `7.85%` at `K3 m=3 t=5`) due to randomized Cantor-Zassenhaus splitting variance over `n_sat = 20` accepted polynomials (the pre-filter itself is deterministic with `0%` variance) `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. This resolves draft PR #2995 with a concrete component measurement.

![GRAEFFE-FILTER saving vs unfiltered CZ and symmetric Graeffe to qring cost ratio at 1:200](REPORT.svg)

## Exact per-step cost formulas and Dickson crossover

Unit tests (`cargo test --release`, `3/3` passing, `cargo clippy --all-targets -- -D warnings` clean) confirm the exact dense multiplication counts per candidate `[pcc:unverified]`:

| Pre-filter | Kummer muls/step | Dickson muls/step (incl. Taylor shift) | `m = 3` (K / D) | `m = 4` (K / D) | Cold target `(x - c)^m` |
|---|---|---|---|---|---|
| `graeffe_std` | `(m + 1)^2` | `(m + 1)^2 + m(m + 1)/2` | `16 / 22` | `25 / 35` | `m(m + 1)/2` |
| `graeffe_sym` | `(m + 1) + floor(m^2 / 4)` | `(m + 1) + floor(m^2 / 4) + m(m + 1)/2` | `6 / 12` | `9 / 19` | `m(m + 1)/2` |
| `qring` | `(3 m^2 - m) / 2` | `(3 m^2 - m) / 2` | `12 / 12` | `22 / 22` | `0` |

This closed form explains the exact Kummer vs Dickson behavior `[pcc:unverified]`:
- On **Kummer**, `graeffe_sym` uses `6` vs `12` muls/step at `m = 3` and `9` vs `22` muls/step at `m = 4`, beating `qring` by `21%`–`49%` across all `12` cells `[pcc:unverified]`.
- On **Dickson (`D1`)**, the Taylor shift `x -> x + 2` adds `m(m + 1)/2` muls/step, so at `m = 3` both `graeffe_sym` and `qring` spend `12` muls/step and `qring_cz` edges out `graeffe_sym_cz` (`1.074x`–`1.114x` at `1:200`) due to the cold target build (`6` muls) `[pcc:unverified]`. At `m = 4`, `graeffe_sym` (`19` muls/step) already beats `qring` (`22` muls/step) in all `3/3` cells at `1:200` (`0.941x`–`0.984x`) `[pcc:unverified]`.

## Full 18-cell measurements (`ratio_1_200`, mean of seed sets 0 and 1)

| Instance | `m` | `t` | `cz_unfiltered` mul/rel | `graeffe_std_cz` mul/rel (save) | `graeffe_sym_cz` mul/rel (save) | `qring_cz` mul/rel (save) | `sym / qring` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `K1` (12289) | 3 | 4 | 88,066.3 | 14,754.8 (`83.25%`) | **6,778.4** (`92.30%`) | 10,346.1 (`88.25%`) | `0.655x` |
| `K1` (12289) | 4 | 4 | 148,698.1 | 23,356.1 (`84.29%`) | **10,580.8** (`92.88%`) | 19,001.3 (`87.22%`) | `0.557x` |
| `K1` (12289) | 3 | 5 | 87,130.9 | 18,003.0 (`79.34%`) | **7,935.9** (`90.89%`) | 12,777.0 (`85.34%`) | `0.621x` |
| `K1` (12289) | 4 | 5 | 147,391.5 | 28,408.8 (`80.73%`) | **12,355.3** (`91.62%`) | 23,332.1 (`84.17%`) | `0.530x` |
| `K1` (12289) | 3 | 6 | 88,393.8 | 21,177.1 (`76.04%`) | **9,146.2** (`89.65%`) | 15,172.0 (`82.84%`) | `0.603x` |
| `K1` (12289) | 4 | 6 | 149,309.2 | 33,433.3 (`77.61%`) | **14,151.9** (`90.52%`) | 27,768.5 (`81.40%`) | `0.510x` |
| `K3` (40961) | 3 | 4 | 98,958.4 | 14,826.6 (`85.02%`) | **6,838.7** (`93.09%`) | 10,359.6 (`89.53%`) | `0.660x` |
| `K3` (40961) | 4 | 4 | 164,866.7 | 23,485.8 (`85.75%`) | **10,666.8** (`93.53%`) | 19,068.0 (`88.43%`) | `0.559x` |
| `K3` (40961) | 3 | 5 | 97,937.6 | 18,145.7 (`81.47%`) | **7,988.4** (`91.84%`) | 12,811.4 (`86.92%`) | `0.624x` |
| `K3` (40961) | 4 | 5 | 165,836.5 | 28,635.5 (`82.73%`) | **12,376.9** (`92.54%`) | 23,502.4 (`85.83%`) | `0.527x` |
| `K3` (40961) | 3 | 6 | 98,952.3 | 21,292.9 (`78.48%`) | **9,166.3** (`90.74%`) | 15,272.2 (`84.57%`) | `0.600x` |
| `K3` (40961) | 4 | 6 | 166,536.0 | 33,540.4 (`79.86%`) | **14,232.4** (`91.45%`) | 27,881.7 (`83.26%`) | `0.510x` |
| `D1` (8191) | 3 | 4 | 136,482.4 | 20,103.2 (`85.27%`) | 12,042.3 (`91.18%`) | **10,810.1** (`92.08%`) | `1.114x` |
| `D1` (8191) | 4 | 4 | 235,220.5 | 32,159.5 (`86.33%`) | **19,447.4** (`91.73%`) | 19,763.6 (`91.60%`) | `0.984x` |
| `D1` (8191) | 3 | 5 | 136,434.2 | 24,460.5 (`82.07%`) | 14,357.8 (`89.48%`) | **13,100.2** (`90.40%`) | `1.096x` |
| `D1` (8191) | 4 | 5 | 233,929.8 | 39,308.8 (`83.20%`) | **23,113.2** (`90.12%`) | 24,106.3 (`89.69%`) | `0.959x` |
| `D1` (8191) | 3 | 6 | 136,735.6 | 28,793.3 (`78.94%`) | 16,796.0 (`87.72%`) | **15,641.0** (`88.56%`) | `1.074x` |
| `D1` (8191) | 4 | 6 | 234,408.8 | 46,234.9 (`80.28%`) | **27,012.7** (`88.48%`) | 28,694.8 (`87.76%`) | `0.941x` |

All entries are exact dense counts from `results-summary.json` (total runtime `0.312 s`, `0` mismatches) `[pcc:unverified]`. At `ratio_1_20`, `graeffe_sym_cz` saves `81.03%`–`86.78%` across all `18` cells and beats `qring_cz` in `12/12` Kummer cells (`0.646x`–`0.789x`) `[pcc:unverified]`.

## Lean reuse, Otto audit, and claim limits

- **Lean obligation:** Reuses the zero-`sorry` core Lean 4 Graeffe identity formalization of PR #2884 (`research/prime_field_graeffe_membership_20261214/lean/GraeffeMembership.lean`, `19` theorems, standard axioms only) `[pcc:unverified]`.
- **Otto audit:** `otto_lab/ledger.jsonl` (`28` entries, `29 KiB`) passes `otto audit` (`chain intact, every decision re-derived`, outcome `supported`) `[pcc:unverified]`.
- **Claim limits:** Toy primes (`p <= 40961`), degrees `m in {3, 4}`, depths `t in {4, 5, 6}`, and synthetic candidate streams (`1:20`, `1:200`) only. This measures the numeric membership pre-filter component prior to root-finding; it makes no end-to-end ECDLP, sub-rho, or NIST-size claim, and no `PCC-*` id is minted `[pcc:unverified]`.
