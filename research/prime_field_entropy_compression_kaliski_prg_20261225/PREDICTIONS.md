# Preregistered Predictions: Wave 67C (`PRIME-ENTROPY-COMPRESSION-KALISKI-PRG-20261225`)

All quantitative predictions below are locked prior to running the implementation and tagged `[pcc:unverified]`.

## Predictions

### P1 — Live Backdoored Dual-EC `E(F_p)` Trapdoor Recovery (Panel 1A)
- Across all `24` prime-order curves (`14..24b`) and `240` instances per truncation regime (`trunc in {0, 2, 4}` -> `720` total recoveries):
  - Exact internal state `s_1` recovery rate: **`240/240` (`100.0%`)** in `trunc = 0`, `trunc = 2`, and `trunc = 4` [pcc:unverified].
  - Exact 4-block forward prediction accuracy (`r_1, r_2, r_3, r_4`): **`100.0%`** (`960/960` blocks per regime) [pcc:unverified].
  - Mean trapdoor scalar multiplications remains `O(1)` (`<= 2.0` at `trunc = 0`, `<= 8.0` at `trunc = 2`, `<= 32.0` at `trunc = 4`, OLS scaling exponent vs `log2(N)` within `[-0.05, +0.05]`), vs `Omega(sqrt(N))` without the trapdoor [pcc:unverified].
- **Confidence:** `0.99`

### P2 — Structured-Stream Compressor & Berlekamp–Massey Positive Controls (Panel 1B)
- Every weak control (`24` streams each, `n = 2,048` bits) is detected at **`100%` (`24/24`)** and separates from the uniform null by **`>> 20 sigma`** [pcc:unverified]:
  - `lcg_modp_linear` (`s_{t+1} = (s_t + 3) mod p`, LSB): `LZ77` ratio `< 0.25`, `H_1 < 0.05`, `|Z_lz77| > 50 sigma` and `|Z_h1| > 50 sigma` [pcc:unverified].
  - `lfsr_deg16` (primitive deg-16 `F_2`-LFSR): **exact `L(s) == 16`** on `24/24` streams (`L(s)/(n/2) = 0.015625`), `|Z_bm| > 100 sigma` [pcc:unverified].
  - `small_order_{16,32,64}` (real `E(F_p)` subgroups of order `16, 32, 64`): `LZ77` ratio `< 0.30`, `BWT_MTF_H0` and `BWT_RLE_runs` collapse at `> 50 sigma`, and `BM` satisfies `L(s) <= ord(G)` (`> 100 sigma`) [pcc:unverified].
  - `biased_top_bit` (unnormalized top bit on `p ~ 1.20 * 2^{b-1}`): `|Z_mono| > 20 sigma`, `|Z_h1| > 20 sigma`, and `|Z_lz77| > 20 sigma` [pcc:unverified].
- **Confidence:** `0.99`

### P3 — Cold Prime-Order `E(F_p)` Incompressibility, Linear Complexity & Entropy Null (Panel 2)
- Across all `384` cold `E(F_p)` streams (`24` curves `x 4` schedules `x 4` projections, `n = 2,048` bits) vs `384` matched uniform `F_p` streams and `1,000`-stream uniform calibration:
  - `0` lossless decode mismatches on `LZ77` and `BWT` across all streams [pcc:unverified].
  - Mean `Order-1, 2, 3` conditional entropy rates `H_1, H_2, H_3` all lie in `[0.995, 1.000]` bits/bit [pcc:unverified].
  - Mean `F_2` Berlekamp–Massey normalized linear complexity `L(s) / (n/2)` lies in `[0.998, 1.002]` with `|pooled Z| < 2.0` [pcc:unverified].
  - Across all `12` monitored statistical channels (`LZ77_ratio`, `BWT_MTF_H0`, `BWT_RLE_runs`, `H_1`, `H_2`, `H_3`, `BM_L_ratio`, `BM_jumps`, `Monobit`, `Runs`, `Autocorr_max16`, `ApEn_m2`), **`0` channels** exhibit statistically significant deviation (`max |pooled Z| < 2.5`) on cold prime-order `E(F_p)` [pcc:unverified].
- **Confidence:** `0.96`

### P4 — Online `Order-k` PPM / `LZ78` Next-Bit Predictor & Cold `W = 16` Pollard Rho Baseline (Panel 3)
- Strictly out-of-sample next-bit accuracy on cold prime-order `E(F_p)` (`147,456` test bits per predictor across `24` curves and `3` projections) matches the `50.0%` coin-flip null for all `7` predictors (`PPM-1..6`, `LZ78`): accuracy in `[0.495, 0.505]` and **`max |Z| < 2.5`** (`0` advantage over random guessing) [pcc:unverified].
- On positive controls, `PPM-6` & `LZ78` achieve **`>= 95%`** accuracy on `small_order_32` and `lcg_modp_linear`, online `BM` achieves **`100.0%`** on `lfsr_deg16`, and trapdoor Dual-EC achieves **`100.0%`** across `240/240` instances [pcc:unverified].
- Live `W = 16` Pollard rho recovers **`64/64` (`100.0%`)** cold `14..24b` targets with verified `[k_rec]G == Q`, OLS exponent `alpha_rho in [0.43, 0.57]`, and `mean S_rho in [1.0, 4.0]`, confirming `Omega(sqrt(N))` remains completely unbroken [pcc:unverified].
- **Confidence:** `0.97`

### P5 — Zero-Dep Core Lean 4 Formalization
- `lean/EntropyCompressionKaliskiPrg.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 65` constructive theorems**, `0 sorry`, `0` custom axioms, and `0 native_decide` [pcc:unverified].
- **Confidence:** `0.99`

## Falsifiers
- Finding ANY cold prime-order `E(F_p)` schedule-projection cell with reproducible `|pooled Z| >= 3.5` compression gain, linear-complexity drop `L(s)/(n/2) < 0.99`, or out-of-sample next-bit prediction accuracy `>= 51.0%` (`|Z| >= 4.0`) across `14..24b` would falsify the incompressibility/indistinguishability null [pcc:unverified].
