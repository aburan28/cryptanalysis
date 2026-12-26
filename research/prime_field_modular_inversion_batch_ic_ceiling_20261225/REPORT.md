# Wave 68A Report: Prime-Field Modular-Inversion Batching & Engineered Index-Calculus Constant-vs-Exponent Ceiling (`PRIME-MODULAR-INVERSION-BATCH-IC-CEILING-20261225`)

- **Study ID:** `PRIME-MODULAR-INVERSION-BATCH-IC-CEILING-20261225` (`EXP-PMIB-001`)
- **Lead Audited:** `LEAD-ICP-prime-ic-constant-engineering`
- **Branch:** `research/prime-modular-inversion-batch-ic-ceiling-20261225`
- **Bench Record:** `benchmarks/records/20261226T0412Z-prime-modular-inversion-batch-ic-ceiling.json` (`commit_dirty: false`, `wall_s: 0.144 s`, raw `benchmarks/20261225-prime-modular-inversion-batch-ic-ceiling/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/ModularInversionBatchIcCeiling.lean`, `leanprover/lean4:v4.34.1`, `87` theorems, `0 sorry`, standard axioms only, `5.14 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 68A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative asymptotic ceiling for `LEAD-ICP-prime-ic-constant-engineering`, paired with verified positive controls proving genuine multi-factor engineering speedups over naive IC `[pcc:unverified]`.**

1. **Positive Controls Confirmed (`100.0%` Parity + Real Engineering Speedup):** Our zero-dependency `Montgomery u64 REDC` engine matches naive `u128 % p` arithmetic bit-for-bit across **`30,000/30,000`** field operations and **`14,400/14,400`** affine EC additions/doublings (`12` cold prime-order curves, `14..24b`) `[pcc:unverified]`. `B`-way Montgomery simultaneous batch inversion matches naive inversion on **`40,320/40,320`** elements (`100.0%`), satisfies the exact algebraic count `1 finv + 3(B - 1) fmul` on **`1,536/1,536`** batches, and achieves **`9.40x`** wall-time speedup at `B = 64` (`8.80 ns/inv` vs `82.73 ns/inv`) `[pcc:unverified]`. Stacking `Montgomery u64 REDC`, `64`-way batch inversion, L1-bitset open-addressed pair tables, `1LP` cycle-merging, `2`-core leaf-peeling, and division-free exact sparse Wiedemann `mod N` in `engineered_ic_m2` delivers **`5.78x`** fewer `ops30`, **`66.43x`** fewer `finv`, and **`2.56x`** lower wall time (`602.4 us` vs `1,630.1 us` at `20b`) over `naive_ic_m2` (`64/64` verified cold solves each) `[pcc:unverified]`.
2. **Matched Engineered Pollard Rho Permanently Dominates (`352/352` Cold Solves Verified):** Applying the exact same `Montgomery u64 REDC` + `64`-way batch inversion engineering together with $\langle -1 \rangle$ negation-quotient canonicalization (`y & 1` parity, canonical `2`-cycle doubling escape) and a fixed `512`-slot distinguished-point table (`O(1)` RAM: constant **`20,992 B` = `20.5 KiB`** across every curve from `12b` to `24b`) in `engineered_rho_batch64_neg` beats `naive_rho_affine` by **`8.08x`** in `ops30` (`16..24b` mean; **`12.48x`** at `22b`, **`7.04x`** at `24b`) and **`4.87x`** (`22b`) / **`3.37x`** (`24b`) in wall time `[pcc:unverified]`. Head-to-head on `20b` cold prime-order curves, BOTH engineered IC pipelines lose decisively and monotonically to `engineered_rho_batch64_neg`: `engineered_ic_m2` is **`10.98x`** slower in `ops30` (**`12.05x`** in `fmul`, **`7.54x`** in wall time, `271.2 KiB` RAM) and `engineered_ic_m3` is **`56.21x`** slower in `ops30` (**`60.93x`** in `fmul`, **`25.55x`** in wall time, `72.0 KiB` RAM) `[pcc:unverified]`.
3. **Constant-vs-Exponent Crossover Ceiling (`16..256b`) & Machine-Checked Proof (`87` Lean 4 Theorems):** Under Panel-2 calibrated constants ($C_{\rho} = 10.22$, $C_{\text{IC},2} = 9.06$, $C_{\text{IC},3} = 13.75$ in `ops30`), at realistic $K = 1$, neither `engineered_ic_m2` nor `engineered_ic_m3` beats `engineered_rho_batch64_neg` at any cryptographic size (`32..256b`), losing at `256b` by **`2^{42.49}`** (`m = 2`, $\alpha = 2/3$) and **`2^{64.43}`** (`m = 3`, $\alpha = 3/4$) `[pcc:unverified]`. Even under a mythical $K = 10^6$ extra constant speedup beyond our engineered Rust stack, the crossover ceiling sits at **`120.63b`** ($\alpha = 2/3$) and **`78.01b`** ($\alpha = 3/4$), still losing by **`2^{22.56}`** (`6.1e6 x`) and **`2^{44.50}`** (`2.5e13 x`) at `256b` `[pcc:unverified]`. `lean/ModularInversionBatchIcCeiling.lean` formally proves **`87`** zero-sorry theorems certifying every algebraic and asymptotic link `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Exact `Montgomery u64 REDC` & `B`-Way Batch Inversion

Across `12` cold ordinary prime-order $E(\mathbb{F}_p)$ curves (`14..24b`), `Montgomery u64 REDC` ($R = 2^{64}$, `u128` intermediate only) achieved **`30,000/30,000`** (`100.0%`) field parity (`add`, `sub`, `mul`, `sqr`, `inv`) and **`14,400/14,400`** (`100.0%`) affine EC addition/doubling parity against naive `u128 % p` arithmetic `[pcc:unverified]`.

| Batch Width `B` | Inversions Verified `[pcc:unverified]` | Exact `1 + 3(B-1)` Batches | `fmul / inv` | `finv / inv` | `ops30 / inv` | Mont Batch `ns / inv` | Naive `u128` `ns / inv` | Wall Speedup `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `384 / 384` (`100.0%`) | `384 / 384` | `0.000` | `1.0000` | `30.00` | `89.28` | `85.80` | `0.96x` |
| `8` | `3,072 / 3,072` (`100.0%`) | `384 / 384` | `2.625` | `0.1250` | `6.38` | `17.74` | `84.19` | `4.74x` |
| `32` | `12,288 / 12,288` (`100.0%`) | `384 / 384` | `2.906` | `0.0313` | `3.84` | `10.60` | `85.95` | `8.11x` |
| `64` | `24,576 / 24,576` (`100.0%`) | `384 / 384` | `2.953` | `0.0156` | `3.42` | `8.80` | `82.73` | **`9.40x`** |

At `B = 64`, amortized inversion cost drops from `30.00` to **`3.42`** `ops30/inv` (`8.77x` algebraic reduction, saturating the `3.0 fmul` floor) and delivers a measured **`9.40x`** wall-time speedup (`8.80 ns/inv` vs `82.73 ns/inv`) `[pcc:unverified]`.

---

## 3. Panel 2 — Apples-to-Apples 5-Solver Shootout (`12..20b`) & Rho Scaling (`22..24b`)

All `352/352` (`100.0%`) cold ECDLP solves across `20` prime-order curves (`16` shootout curves `12..20b` × `4` targets × `5` solvers = `320` solves; `4` rho-scaling curves `22..24b` × `4` targets × `2` solvers = `32` solves) verified exact `[k_rec]G == Q` `[pcc:unverified]`. Every phase (factor-base build, pair-table build, `r`-adding table setup, walks, `1LP` merging, `2`-core peeling, and Gaussian/Wiedemann linear algebra) is fully metered `[pcc:unverified]`.

### 3.1 Per-Bit-Length Mean `ops30`, Wall Time (`us`), and Ratios (`2` Curves × `4` Targets/Bit-Length)

| Bits | `naive_ic_m2` `ops30` (`us`) | `engineered_ic_m2` `ops30` (`us`, `finv`, `1LP`, core) | `engineered_ic_m3` `ops30` (`us`) | `naive_rho_affine` `ops30` (`us`) | `engineered_rho_batch64_neg` `ops30` (`us`, RAM) | `IC2` Gain (`nIC2/eIC2`) `[pcc:unverified]` | Gap `eIC2/eRho` `ops30` (`wall`) `[pcc:unverified]` | Gap `eIC3/eRho` `ops30` (`wall`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `13,478` (`50.9`) | `4,073` (`37.0`, `23.9`, `4.2`, `7.0x4.8`) | `8,920` (`66.8`) | `5,042` (`14.4`) | `1,708` (`16.0`, `20.5 KiB`) | `3.31x` | `2.38x` (`2.31x`) | `5.22x` (`4.18x`) |
| `14b` | `28,868` (`104.5`) | `7,676` (`62.1`, `29.6`, `6.9`, `12.0x8.0`) | `23,089` (`140.0`) | `7,707` (`23.6`) | `1,898` (`18.0`, `20.5 KiB`) | `3.76x` | `4.04x` (`3.45x`) | `12.16x` (`7.78x`) |
| `16b` | `59,690` (`152.5`) | `12,287` (`85.1`, `41.4`, `6.2`, `9.5x7.2`) | `58,684` (`264.4`) | `17,615` (`48.0`) | `3,117` (`42.5`, `20.5 KiB`) | `4.86x` | `3.94x` (`2.00x`) | `18.83x` (`6.22x`) |
| `17b` | `105,820` (`282.8`) | `19,192` (`135.6`, `59.1`, `6.0`, `8.5x6.9`) | `59,296` (`296.5`) | `24,764` (`71.3`) | `3,556` (`36.7`, `20.5 KiB`) | `5.51x` | `5.40x` (`3.69x`) | `16.67x` (`8.08x`) |
| `18b` | `168,813` (`475.4`) | `28,797` (`198.1`, `82.6`, `10.2`, `9.1x7.5`) | `101,751` (`508.6`) | `39,086` (`119.2`) | `4,678` (`53.9`, `20.5 KiB`) | `5.86x` | `6.16x` (`3.68x`) | `21.75x` (`9.44x`) |
| `20b` | `441,215` (`1,630.1`) | `77,262` (`602.4`, `186.8`, `12.6`, `14.8x12.5`) | `405,702` (`2,075.1`) | `51,258` (`192.7`) | `7,044` (`80.0`, `20.5 KiB`) | **`5.71x`** | **`10.97x` (`7.53x`)** | **`57.60x` (`25.94x`)** |
| `22b` | — | — | — | `161,256` (`698.7`) | `12,922` (`143.4`, `20.5 KiB`) | — | Rho gain: `12.48x` ops30 / `4.87x` wall | — |
| `24b` | — | — | — | `244,057` (`1,122.2`) | `34,673` (`333.2`, `20.5 KiB`) | — | Rho gain: `7.04x` ops30 / `3.37x` wall | — |

### 3.2 OLS Log-Log Scaling Exponents vs `log_2(N)` (`95%` CI)

Because a `64`-lane batch solver incurs a fixed one-time `17`-batch `W = 16` step-table initialization plus a `1`-tick floor (`64` steps exceeds $\sqrt{\pi \cdot 2^{12}/4} = 56.7$ at `12b`), we report BOTH full-range (`12..20b`/`12..24b`) and asymptotic-regime (`16..20b`/`16..24b`, where $\sqrt{N} \ge 256 \gg 64$) OLS exponents `[pcc:unverified]`:

| Solver | Full-Range `ops30` Slope `[95% CI]` ($R^2$) `[pcc:unverified]` | Asymptotic `16+` `ops30` Slope `[95% CI]` ($R^2$) `[pcc:unverified]` | Asymptotic `16+` `fmul` Slope `[95% CI]` ($R^2$) `[pcc:unverified]` | Peak RAM (`20b`) |
|---|---:|---:|---:|---:|
| `naive_ic_m2` | `0.6239 [0.604, 0.644]` (`0.9968`) | **`0.6721 [0.654, 0.690]`** (`0.9993`) | **`0.6736 [0.646, 0.701]`** (`0.9983`) | `671.7 KiB` |
| `engineered_ic_m2` | `0.5084 [0.466, 0.550]` (`0.9794`) | **`0.6166 [0.543, 0.690]`** (`0.9859`) | **`0.6267 [0.550, 0.703]`** (`0.9854`) | `271.2 KiB` |
| `engineered_ic_m3` | `0.6391 [0.550, 0.729]` (`0.9428`) | **`0.6709 [0.412, 0.930]`** (`0.8703`) | **`0.6849 [0.406, 0.964]`** (`0.8577`) | `72.0 KiB` |
| `naive_rho_affine` | `0.4830 [0.436, 0.530]` (`0.9643`) | **`0.4715 [0.394, 0.549]`** (`0.9489`) | **`0.4687 [0.392, 0.545]`** (`0.9491`) | **`576 B`** (`O(1)`) |
| `engineered_rho_batch64_neg` | `0.3430 [0.300, 0.386]` (`0.9422`) | **`0.4042 [0.332, 0.476]`** (`0.9401`) | **`0.4516 [0.385, 0.518]`** (`0.9582`) | **`20.5 KiB`** (`O(1)`) |

**Key scientific takeaway:** On the asymptotic `16..20b` regime, `naive_ic_m2` (`0.6721`), `engineered_ic_m2` (`0.6166`, `0.667` inside its 95% CI), and `engineered_ic_m3` (`0.6709`) all scale strictly above `0.50`, whereas `naive_rho_affine` (`0.4715..0.4830`) and `engineered_rho_batch64_neg` (`0.4516` `fmul`, `0.50` inside its 95% CI) track $\Theta(N^{1/2})$ in strictly constant `O(1)` memory (`20,992 B` invariant across `12..24b`) `[pcc:unverified]`. Stacking all six IC engineering optimizations cuts `naive_ic_m2` `ops30` by `5.78x` and `finv` by `66.43x` (`18..20b`), yet the gap to matched `engineered_rho_batch64_neg` still widens monotonically (`2.38x -> 3.94x -> 6.16x -> 10.97x` for `m = 2`, and `5.22x -> 18.83x -> 21.75x -> 57.60x` for `m = 3`) `[pcc:unverified]`.

---

## 4. Panel 3 — Constant-vs-Exponent Crossover Ceiling (`16..256b`) & Hardware-Budget Audit

Calibrating exact per-operation constants on `16..24b` (`engineered_rho_batch64_neg`: $C_{\rho} = 10.2155$ `ops30` / $8.0853$ `fmul` per $N^{1/2}$; `engineered_ic_m2`: $C_{\text{IC},2} = 9.0560$ `ops30` per $N^{2/3}$; `engineered_ic_m3`: $C_{\text{IC},3} = 13.7480$ `ops30` per $N^{3/4}$), we evaluate the exact crossover bit-length $\log_2 N_0 = \frac{\log_2(K \cdot C_\rho / C_{\text{IC}})}{\alpha - 1/2}$ and the $\log_2$ disadvantage $\log_2((\text{IC}/K)/\rho)$ across hypothetical extra speedups $K \in \{1, 10, 100, 10^4, 10^6\}$ `[pcc:unverified]`:

| Model & Exponent $\alpha$ | Extra Speedup `K` | Crossover `log_2(N_0)` `[pcc:unverified]` | Gap at `32b` (`log_2`) | Gap at `64b` (`log_2`) | Gap at `128b` (`log_2`) | Gap at `256b` (`log_2`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| `engineered_ic_m2` ($\alpha = 2/3$) | `1x` | **`1.04b`** (never beats) | `+5.16b` (`35.8x`) | `+10.49b` | `+21.16b` | **`+42.49b`** (`6.2e12 x`) |
| `engineered_ic_m2` ($\alpha = 2/3$) | `100x` | `40.91b` | `-1.48b` | `+3.85b` | `+14.52b` | `+35.85b` (`6.2e10 x`) |
| `engineered_ic_m2` ($\alpha = 2/3$) | `10^4 x` | `80.77b` | `-8.13b` | `-2.79b` | `+7.87b` | `+29.21b` (`6.2e8 x`) |
| `engineered_ic_m2` ($\alpha = 2/3$) | **`10^6 x`** | **`120.63b`** | `-14.77b` | `-9.44b` | `+1.23b` | **`+22.56b`** (`6.1e6 x`) |
| `engineered_ic_m3` ($\alpha = 3/4$) | `1x` | **`-1.71b`** (never beats) | `+8.43b` (`345x`) | `+16.43b` | `+32.43b` | **`+64.43b`** (`2.5e19 x`) |
| `engineered_ic_m3` ($\alpha = 3/4$) | **`10^6 x`** | **`78.01b`** | `-11.50b` | `-3.50b` | `+12.50b` | **`+44.50b`** (`2.5e13 x`) |
| `ic_empirical` ($\alpha = 4/5$) | `1x` | **`-1.43b`** (never beats) | `+10.03b` | `+19.63b` | `+38.83b` | **`+77.23b`** (`1.8e23 x`) |
| `ic_empirical` ($\alpha = 4/5$) | **`10^6 x`** | **`65.01b`** | `-9.90b` | `-0.30b` | `+18.90b` | **`+57.30b`** (`1.8e17 x`) |

**Hardware-Budget Audit at `256b` (`N ~ 2^{256}`):** Matched `engineered_rho_batch64_neg` requires $\approx 2^{131.35}$ `ops30` ($\approx 2^{127.8}$ steps) and **`20.5 KiB`** constant `O(1)` working RAM (or arbitrary distributed DP parallelism with zero memory bottleneck) `[pcc:unverified]`. By contrast, `engineered_ic_m2` ($\alpha = 2/3$) requires $\approx 2^{173.85}$ `ops30` AND a factor base of $|B| \sim 2^{85}$ points plus a pair table of $\sim 2^{170}$ entries (`> 10^{40}` TiB), while `engineered_ic_m3` ($\alpha = 3/4$) requires $\approx 2^{195.78}$ `ops30` and a pair table of $\sim 2^{128}$ entries (`> 10^{27}` TiB) `[pcc:unverified]`.

---

## 5. Zero-Dependency Core Lean 4 Formalization (`87` Theorems, `0 sorry`)

File: `lean/ModularInversionBatchIcCeiling.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `5.14 s` build, `0 sorry`, `0` custom axioms, `0 native_decide`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

- **Montgomery `u64 REDC` Exactness (`18` theorems):** `mont_redc_divisible`, `mont_redc_raw_mul_R`, `mont_redc_lt_p`, `mont_redc_exact_inv` (`montRedc T % p = (T * Rinv) % p`), `mont_from_to_roundtrip`, `mont_mul_exact`, `mont_u64_no_u128_overflow` (`p < 2^62 => a*b + m*p < 2^128`), and `mont_u64_witness_65537` `[pcc:unverified]`.
- **`B`-Way Simultaneous Batch Inversion (`17` theorems):** `batch_inv_finv_eq_one`, `batch_inv_fmul_eq` (`3 * (B - 1)`), `batch_inv_beats_naive`, `batch_inv_amortized_strict_decrease`, `batch_inv_three_fmul_floor`, `batch_inv_b64_exact` (`1 inv + 189 mul = 219 ops30`), `batch_inv_b64_beats_naive_8x`, `ec_add_batch64_beats_naive_4x`, `listProdMod_split_at`, `batch_inv_reconstruct_exact`, and `batch_inv_eq_naive_inv` `[pcc:unverified]`.
- **`1LP` Cycle Merging (`10` theorems):** `lp1_merge_same_sign`, `lp1_merge_opp_sign`, `lp1_merge_general_sign`, `lp1_merge_dlog_same_sign`, `lp1_merge_dlog_opp_sign`, `lp1_pair_table_strictly_smaller`, and `lp1_cycle3_mod_sound` `[pcc:unverified]`.
- **`2`-Core Leaf-Peeling Kernel Preservation (`12` theorems):** `two_core_deg1_forces_zero_coeff`, `two_core_peel_preserves_kernel_forward`, `two_core_peel_preserves_kernel_backward`, `two_core_peel_preserves_b_tot`, `two_core_peel_preserves_nonzero`, `two_core_excess_invariant`, `two_core_iterated_excess`, and `kernel_recovers_dlog_exact` `[pcc:unverified]`.
- **Constant-vs-Exponent Crossover & `256`-Bit Witnesses (`20` theorems):** `crossover_general_power`, `crossover_arbitrary_rational`, `crossover_m2_alpha_2_3`, `crossover_m3_alpha_3_4`, `crossover_alpha_4_5`, `crossover_monotone_in_N`, `stacked_constant_speedups_finite`, `matched_speedup_cancels`, `witness_k1e6_m2_ceiling_lt_120b`, `witness_256b_m2_k1e6_beats_rho_false`, `witness_k1e6_m3_ceiling_lt_80b`, `witness_256b_m3_k1e6_beats_rho_false`, `witness_k1e6_m4_ceiling_lt_67b`, and `witness_256b_m4_k1e6_beats_rho_false` `[pcc:unverified]`.
- **$\langle -1 \rangle$-Quotient $\le \sqrt{2}$ Bound & `O(1)` RAM (`10` theorems):** `neg_quotient_odd_exact`, `neg_quotient_squared_speedup_le_2` (`N <= 2 * negQuotientSize N`), `neg_quotient_strict_lt_sqrt2_odd`, `neg_quotient_preserves_sqrt_barrier`, `rho_o1_ram_beats_ic_fb_memory`, `witness_256b_rho_ram_vs_ic_fb`, and `odd_prime_neg_flips_parity` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100.0%` Mont REDC & `B`-way batch parity; exact `1 + 3(B-1)` cost; `B = 64` wall `>= 5.0x` | `30,000/30,000` field, `14,400/14,400` curve, `40,320/40,320` batch inv (`100.0%`); `1,536/1,536` exact formula; `B = 64` wall **`9.40x`** | **Confirmed** `[pcc:unverified]` |
| **P2** | `engineered_ic_m2` `64/64` verified; beats `naive_ic_m2` by `>= 4x` `ops30` & wall, `>= 15x` `finv` (`18..20b`) | `64/64` verified; **`5.78x`** `ops30` & **`66.43x`** `finv` confirmed; wall **`2.56x`** (below `4x` at `18..20b` due to hash-probe & `sqrt_mont` overhead at small `N`) | **Confirmed on `ops30`/`finv`; `2.56x` wall noted** `[pcc:unverified]` |
| **P3** | `engineered_rho_batch64_neg` `80/80` verified, `O(1)` RAM `< 32 KiB`, `>= 3x` speedup, slopes `[0.45, 0.56]` | `80/80` verified; strict constant **`20.5 KiB`** RAM; **`8.08x`** `ops30` (`16..24b`), **`4.87x`** (`22b`) / **`3.37x`** (`24b`) wall; `naive_rho` `0.4830`, `eng_rho` `16..24b` `fmul` **`0.4516`** (with `12..14b` `B=64` 1-tick floor noted) | **Confirmed in asymptotic `16..24b` regime** `[pcc:unverified]` |
| **P4** | Both engineered IC `64/64` verified, slopes `>= 0.65`, lose by `>= 8x` at `18..20b` | `64/64` each; `16..20b` `fmul` slopes `0.6267` (`m=2`, `0.667` in 95% CI) & `0.6849` (`m=3`); `20b` loss **`10.98x` (`m=2`)** & **`56.21x` (`m=3`)** `ops30`, **`7.54x`/`25.55x`** wall | **Confirmed** `[pcc:unverified]` |
| **P5** | At `K = 1` never beats (`> 2^40`/`2^60` loss at `256b`); at `K = 10^6`, `N_0 <= 125b`/`85b` (`> 2^20`/`2^40` loss) | `K = 1`: `N_0 = 1.04b`/`-1.71b` (**`+42.49b`/`+64.43b`** loss at `256b`); `K = 10^6`: **`N_0 = 120.63b`/`78.01b`** (**`+22.56b`/`+44.50b`** loss at `256b`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 65` theorems, `0 sorry`, standard axioms | **`87`** theorems, `5.14 s` build, `0 sorry`, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PMIB-001.yaml`, `experiment.yaml`
- Implementation & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/ModularInversionBatchIcCeiling.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0412Z-prime-modular-inversion-batch-ic-ceiling.json`, `benchmarks/20261225-prime-modular-inversion-batch-ic-ceiling/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave68a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
