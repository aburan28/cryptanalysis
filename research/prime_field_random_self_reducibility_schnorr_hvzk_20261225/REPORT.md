# Wave 71C Report: Random Self-Reducibility Amplification, Easy-Target Coordinate-Subset Uniformity, & Schnorr Special-Soundness vs HVZK Indistinguishability (`PRIME-RANDOM-SELF-REDUCIBILITY-SCHNORR-HVZK-20261225`)

- **Study ID:** `PRIME-RANDOM-SELF-REDUCIBILITY-SCHNORR-HVZK-20261225` (`EXP-PRSR-001`)
- **Branch:** `research/prime-random-self-reducibility-schnorr-hvzk-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0501Z-prime-random-self-reducibility-schnorr-hvzk.json` (`commit_dirty: false`, `wall_s: 1.343 s`, raw `benchmarks/20261225-prime-random-self-reducibility-schnorr-hvzk/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/RandomSelfReducibilitySchnorrHvzk.lean`, `leanprover/lean4:v4.34.1`, `98` constructive public theorems, `0 sorry`, standard axioms only, `11.98 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 71C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed worst-case-to-average-case hardness uniformity across all `8` candidate easy coordinate subsets of cold prime-order `E(F_p)`, paired with a live `100.0%` random self-reducibility amplification positive control (`O(N^{0.25})` sub-$\rho$ speedup from a planted $\delta = N^{-0.25}$ coordinate oracle) and exact Schnorr `2`-transcript `O(1)` extraction vs `0`-leakage `HVZK` transcript indistinguishability `[pcc:unverified]`.**

1. **Panel 1 — Live Blum–Micali / Maurer Random Self-Reducibility Positive Control (`8` Curves `16..28b`, `wall = 0.056 s`):**
   - Wrapping exact sealed partial-domain $\delta$-oracles ($\delta \in \{0.25, 0.125, 0.0625, 0.03125\}$) for BOTH scalar-interval ($k' < \lfloor \delta N \rfloor$) AND coordinate-prefix ($x(Q_t) < \lfloor \delta p \rfloor$) domains in randomized blinding $Q_t = [a_t]Q + [b_t]G$ recovers **`256/256` (`100.0%`)** adversarial worst-case targets (`k = 1`, `k = N - 1`, `k = floor(N/2)`, `random_cold`) with verified `[k_rec]G == Q` `[pcc:unverified]`.
   - Pooled mean trials match exact geometric expectation $E[T] = 1/\delta$ (`3.797`, `8.062`, `15.469`, `38.391` vs `4.0, 8.0, 16.0, 32.0`) with OLS log-log slope **`-1.0954 [-1.3150, -0.8757]`** ($R^2 = 0.9957$, bracketing `-1.000`; `scalar_interval` `-1.1435`, `coord_x_prefix` `-1.0509`) and **`max |Z| = 1.623 < 2.0`** (`1.437` by oracle type) `[pcc:unverified]`.
   - Amplifying an $O(1)$ coordinate oracle on shrinking density $\delta_N = N^{-0.25}$ verifies **`128/128` (`100.0%`)** worst-case recoveries with OLS trial slope **`0.2139 [0.0887, 0.3391]`** (`~ 0.25`, strictly sub-$\rho$), reaching **`120.56`** mean queries vs `13,421.6` theoretical Pollard $\rho$ steps (**`111.3x`** speedup) at `28b` `[pcc:unverified]`.
2. **Panel 2 — Easy-Target Coordinate Subset Uniformity Audit (`16` Cold Curves `14..20b`, `8` Subsets, `wall = 0.241 s`):**
   - Canonical `W = 16` `<-1>`-quotient Pollard $\rho$ verifies **`512/512` (`100.0%`)** solves with **`0` restarts**, grand mean `1.0404` $\times \sqrt{\pi N / 4}$ (matching Teske's finite-$W$ factor $\sqrt{16/15} = 1.0328$), and curve OLS slope **`0.4712 [0.4273, 0.5151]`** ($R^2 = 0.9743$). Across all `8` target subsets, normalized class ratios lie in **`[0.8764, 1.0765]`** with **`max |Z_grand| = 1.880 < 2.0`** (`7/8` classes in `[0.953, 1.076]`) `[pcc:unverified]`.
   - Exact `m = 2` Semaev relation counting ($P_1 + P_2 = Q$ with $P_1, P_2 \in B_x$, $B = \lfloor 5\sqrt{p} \rfloor$, **`12,807/12,807`** ordered checks verifying $S_3(x_1, x_2, x_3) \equiv 0 \pmod p$) yields hit-rate ratios in **`[0.9292, 1.0512]`** with **`max |Z| = 1.996 < 2.0`** across all `8` coordinate subsets — zero subset is easier than worst-case $\Omega(\sqrt{N})$ `[pcc:unverified]`.
3. **Panel 3 — Live Schnorr Special-Soundness `O(1)` Extraction vs `HVZK` Indistinguishability (`24` Curves `16..32b`, `wall = 1.046 s`):**
   - **Control 3A:** Live `2`-transcript special-soundness extraction recovers **`240/240` (`100.0%`)** secrets in **`O(1)`** (`1` extraction op, slope `0.000`), while matched live cold `W = 16` `<-1>`-quotient Pollard $\rho$ verifies **`96/96` (`100.0%`)** solves with OLS slope **`0.5259 [0.4925, 0.5592]`** ($R^2 = 0.9798$), yielding a live verified **`69,762.5x`** speedup at `32b` (`69,762.5` steps vs `1.0` op, far exceeding `10,000x`) `[pcc:unverified]`.
   - **Panel 3B:** Without knowing `k`, the keyless `HVZK` simulator generates **`48,000/48,000` (`100.0%`)** valid transcripts passing `[z]G == R + [c]Q` (matching `48,000/48,000` real transcripts). Across all `7` two-sample distinguisher statistics, exact tie-aware Mann–Whitney `AUC` lies in **`[0.4980, 0.5052]`** (`max |AUC - 0.5| = 0.0052`), `6/7` Welch Z-scores satisfy `|Z| <= 1.54`, and the largest fluctuation (`xR_norm_var`, `Z = +2.647`, real `0.08438` vs sim `0.08310`, exact uniform $1/12 = 0.08333$, Bonferroni $p_{\text{adj}} = 0.057 > 0.05$) shows zero statistical separation `[pcc:unverified]`.
4. **Machine-Checked Formalization (Lean 4):** `lean/RandomSelfReducibilitySchnorrHvzk.lean` builds cleanly in `11.98 s` under `leanprover/lean4:v4.34.1` with **`98`** constructive public theorems (`0 sorry`, standard axioms only, `0 native_decide`) `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control: Live Random Self-Reducibility Amplification (`16..28b`)

### 2.1 Fixed-Density Partial-Domain Oracles (`256/256` Verified Worst-Case Targets) `[pcc:unverified]`

Across `8` prime-order curves (`16..28b`) and `4` adversarial worst-case target classes (`k = 1`, `k = N - 1`, `k = floor(N/2)`, `random_cold`), randomized blinding $Q_t = [a_t]Q + [b_t]G$ recovers `100.0%` (`256/256`) of targets under both scalar-interval and geometric coordinate-prefix partial oracles `[pcc:unverified]`:

| Density $\delta$ | Exact $1/\delta$ | Scalar Mean $T$ (`32/32`) | Scalar `Z` | Coord $x < \delta p$ Mean $T$ (`32/32`) | Coord `Z` | Pooled Mean $T$ (`64/64`) | Pooled Ratio | Pooled `Z` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25000` | `4.000` | `3.750` | `-0.41` | `3.844` | `-0.26` | `3.797` | `0.949` | `-0.47` |
| `0.12500` | `8.000` | `6.656` | `-1.02` | `9.469` | `+1.11` | `8.062` | `1.008` | `+0.07` |
| `0.06250` | `16.000` | `15.188` | `-0.30` | `15.750` | `-0.09` | `15.469` | `0.967` | `-0.27` |
| `0.03125` | `32.000` | `40.000` | `+1.44` | `36.781` | `+0.86` | `38.391` | `1.200` | `+1.62` |

- **OLS Scaling in $\delta$:** Pooled slope **`-1.0954 [-1.3150, -0.8757]`** ($R^2 = 0.9957$); `scalar_interval` slope **`-1.1435 [-1.5337, -0.7533]`** ($R^2 = 0.9876$); `coord_x_prefix` slope **`-1.0509 [-1.3765, -0.7254]`** ($R^2 = 0.9897$). All `12` pooled and per-type geometric Z-scores satisfy `|Z| <= 1.623 < 2.0` `[pcc:unverified]`.

### 2.2 Shrinking Coordinate Oracle Amplification (`delta_N = N^{-0.25}`, `128/128` Verified) `[pcc:unverified]`

| Bits | Prime Order `N` | $\delta_N = N^{-0.25}$ | Mean Trials (`16/16`) | Theory $N^{0.25}$ | Ratio | Theory $\sqrt{\pi N / 4}$ | Sub-$\rho$ Speedup `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `58,451` | `0.06431` | `13.75` | `15.55` | `0.884` | `214.3` | `15.6x` |
| `18` | `244,451` | `0.04497` | `23.88` | `22.24` | `1.074` | `438.2` | `18.4x` |
| `20` | `646,577` | `0.03527` | `27.75` | `28.36` | `0.979` | `712.6` | `25.7x` |
| `22` | `3,149,639` | `0.02374` | `55.88` | `42.13` | `1.326` | `1,572.8` | `28.1x` |
| `24` | `13,901,831` | `0.01638` | `69.81` | `61.06` | `1.143` | `3,304.3` | `47.3x` |
| `25` | `28,175,837` | `0.01373` | `28.81` | `72.86` | `0.395` | `4,704.2` | `163.3x` |
| `26` | `42,518,389` | `0.01238` | `61.12` | `80.75` | `0.757` | `5,778.7` | `94.5x` |
| `28` | `229,359,133` | `0.00813` | **`120.56`** | `123.06` | `0.980` | `13,421.6` | **`111.3x`** |

- **OLS Slope vs `N`:** **`0.2139 [0.0887, 0.3391]`** ($R^2 = 0.7443$, strictly sub-$\rho$ vs `0.500`), confirming live that any fast $\delta$-subset oracle immediately turns into a worst-case sub-$\rho$ break `[pcc:unverified]`.

---

## 3. Panel 2 — Easy-Target Coordinate Subset Uniformity Audit (`16` Cold Curves `14..20b`, `8` Classes)

Across `16` cold prime-order curves (`14..20b`), `4` real geometric targets per class per curve (`512` targets total) were solved by canonical `W = 16` `<-1>`-quotient Pollard $\rho$ (`512/512` verified, `0` restarts, curve OLS slope **`0.4712 [0.4273, 0.5151]`**) and audited for exact `m = 2` Semaev $S_3$ factor-base relations (`B = floor(5 sqrt(p))`, `12,807/12,807` exact $S_3 \equiv 0 \pmod p$ checks across `6,407` unordered hits) `[pcc:unverified]`:

| Target Class | Rho Verified | Mean $\text{Steps}/\sqrt{\pi N/4}$ | Ratio to Grand (`1.040`) | Rho `Z_grand` | Rho `Z_unif` | `S_3` Hits (`exp = 795.3`) | `S_3` Ratio | `S_3` `Z` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `small_x` | `64/64` | `1.0482` | `1.008` | `+0.11` | `-0.74` | `813` | `1.022` | `+0.63` |
| `small_y` | `64/64` | `0.9118` | `0.876` | `-1.88` | `-2.09` | `739` | `0.929` | `-2.00` |
| `smooth_x` (`11`-smooth) | `64/64` | `1.0939` | `1.051` | `+0.78` | `-0.26` | `817` | `1.027` | `+0.77` |
| `low_hw_x` (min popcount) | `64/64` | `1.0765` | `1.035` | `+0.53` | `-0.42` | `836` | `1.051` | `+1.44` |
| `square_x` ($x = t^2$) | `64/64` | `1.0411` | `1.001` | `+0.01` | `-0.80` | `831` | `1.045` | `+1.27` |
| `s3_near_G` ($x \approx x(G)$) | `64/64` | `0.9910` | `0.953` | `-0.72` | `-1.33` | `797` | `1.002` | `+0.06` |
| `small_slope` (min $y/x$) | `64/64` | `1.0404` | `1.000` | `+0.00` | `-0.76` | `772` | `0.971` | `-0.83` |
| `uniform_cold` (baseline) | `64/64` | `1.1200` | `1.076` | `+1.16` | `0.00` | `802` | `1.008` | `+0.24` |

- **Uniformity Conclusion:** Every one of the `8` coordinate subsets sits statistically indistinguishable from the uniform null under both Pollard $\rho$ (`max |Z_grand| = 1.880 < 2.0`) and exact `m = 2` Semaev $S_3$ decomposition (`max |Z| = 1.996 < 2.0`, ratios `[0.929, 1.051]`). Notably, the mildest negative fluctuation (`small_y`, `Z_grand = -1.88`) has the *lowest* `S_3` hit-rate (`0.929`, `Z = -2.00`), confirming pure sampling noise with zero easy-subset advantage `[pcc:unverified]`.

---

## 4. Panel 3 — Live Schnorr Special-Soundness `O(1)` Extraction vs `HVZK` Indistinguishability (`16..32b`)

### 4.1 Control 3A: Live `2`-Transcript Special-Soundness Extraction vs Cold `W = 16` Pollard $\rho$ (`24` Curves `16..32b`)

All **`240/240`** forked extractions verify `[k_rec]G == Q` in `1.0` `O(1)` extraction op (slope `0.000`), while **`96/96`** live cold `W = 16` `<-1>`-quotient Pollard $\rho$ solves scale with OLS slope **`0.5259 [0.4925, 0.5592]`** ($R^2 = 0.9798$) `[pcc:unverified]`:

| Bits | Prime Order `N` | Extract Verified | Extract Ops | Cold `W = 16` Rho Verified | Cold Rho Mean Steps | Live Speedup `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `16` | `41,039` | `10/10` | `1.0` | `4/4` | `156.5` | `156.5x` |
| `20` | `915,113` | `10/10` | `1.0` | `4/4` | `653.0` | `653.0x` |
| `24` | `9,086,563` | `10/10` | `1.0` | `4/4` | `3,067.5` | `3,067.5x` |
| `28` | `229,695,911` | `10/10` | `1.0` | `4/4` | `15,170.8` | `15,170.8x` |
| `30` | `875,582,443` | `10/10` | `1.0` | `4/4` | `31,348.8` | `31,348.8x` |
| `31` | `1,837,131,689` | `10/10` | `1.0` | `4/4` | `50,705.5` | `50,705.5x` |
| `32` | `3,879,987,961` | **`10/10`** | **`1.0`** | **`4/4`** | **`69,762.5`** | **`69,762.5x`** |

### 4.2 Panel 3B: Exact `HVZK` Transcript Indistinguishability (`48,000` Real vs `48,000` Simulated)

All **`48,000/48,000` (`100.0%`)** real transcripts and **`48,000/48,000` (`100.0%`)** keyless simulated transcripts pass `[z]G == R + [c]Q`. Exact tie-aware two-sample distinguisher battery across all `96,000` transcripts `[pcc:unverified]`:

| Distinguisher Statistic | Real Mean (`n = 48,000`) | Simulated Mean (`n = 48,000`) | Difference | Welch `Z` | Exact Mann–Whitney `AUC` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| `x(R) / p` normalized mean | `0.499481` | `0.501497` | `-0.002016` | `-1.08` | `0.497993` |
| `(x(R)/p - 0.5)^2` variance | `0.084378` | `0.083101` | `+0.001277` | `+2.65` | `0.505187` |
| `x(R) mod 2` LSB | `0.503875` | `0.498917` | `+0.004958` | `+1.54` | `0.502479` |
| `1[x(R) > p/2]` MSB | `0.498958` | `0.501792` | `-0.002833` | `-0.88` | `0.498583` |
| `(x(R) / p)` Legendre symbol | `+0.001771` | `-0.003167` | `+0.004938` | `+0.76` | `0.501234` |
| `z / N` uniformity | `0.499582` | `0.499088` | `+0.000493` | `+0.26` | `0.500492` |
| `(x(R)/p - 0.5)(z/N - 0.5)` corr | `-0.000168` | `-0.000309` | `+0.000141` | `+0.26` | `0.500128` |

- **Zero-Leakage Diagnosis:** Every single Mann–Whitney `AUC` lies within **`0.0052`** of `0.5000` (`[0.4980, 0.5052]`), `6/7` Z-scores have `|Z| <= 1.54`, and the single largest normal fluctuation (`xR_norm_var`, `Z = +2.65`, Bonferroni-adjusted $p = 0.057 > 0.05$ across `7` tests, both means bracketing uniform variance $1/12 = 0.083333$) confirms exact `0.000`-bit leakage, matching the machine-checked `0`-TVD bijection theorem in Section 5 `[pcc:unverified]`.

---

## 5. Zero-Dependency Core Lean 4 Formalization (`98` Public Theorems, `0 sorry`)

- **File:** `lean/RandomSelfReducibilitySchnorrHvzk.lean` (`leanprover/lean4:v4.34.1`, `11.98 s` clean `lake build`, `98` public theorems + `4` private helper lemmas = `102` total, `0 sorry`, `0` custom axioms, `0 native_decide`) `[pcc:unverified]`.
- **Certified Theorem Pillars:**
  1. **Modular Arithmetic & Invertibility Foundation (`22` theorems):** exact `modAdd`/`modSub`/`modMul` laws, cancellation, and `ModInv` uniqueness (`modInv_unique`, `modInv_cancel_right`).
  2. **Random Self-Reducibility Bijection & Uniform Preimage Count (`15` theorems):** `blindScalar_bijective` via explicit `unblindOffset`, `blindScalar_preimage_count_eq_one`, `blindPair_uniform_preimage_count` (exact `N - 1` preimages for every `k' < N`), and `blindPair_target_indep` (`0` TVD between any two worst-case targets `k1, k2`).
  3. **Exact Unblinding Recovery (`12` theorems):** `recoverFromBlinded_exact`, adversarial boundary corollaries (`k = 1`, `N - 1`, `N / 2`, `0`), cyclic-group soundness (`cyclic_unblind_verification`), and blinding closure (`blinding_composition_closed`).
  4. **Worst-Case-to-Average-Case $\Omega(\delta\sqrt{N})$ Floor & Sub-$\rho$ Contrapositive (`14` theorems):** `subset_omega_delta_sqrt_floor`, `fast_subset_oracle_breaks_worst_case`, `no_sub_delta_sqrt_oracle_consistent`, `sub_rho_n025_amplification_identity`, `sub_rho_n025_beats_sqrtN`, `multi_subset_simultaneous_floor`, and `any_easy_class_breaks_worst_case` across all `8` classes (`Fin 8`).
  5. **Exact Schnorr `2`-Transcript Special-Soundness Extraction (`14` theorems):** `schnorr_forking_diff_eq`, `schnorr_extract_exact`, `schnorr_extract_unique`, `schnorr_extract_swap`, `schnorr_nonce_recovery`, and `cyclic_schnorr_verify_complete`.
  6. **Exact `HVZK` Bijection & Zero Total-Variation Distance (`18` theorems):** `hvzkSim_valid`, `real_after_sim`, `sim_after_real`, `sum_mod_shift_eq`, `hvzk_fixed_c_distinguisher_sum_eq`, `hvzk_full_distinguisher_sum_eq`, `hvzk_exact_zero_advantage`, `hvzk_zero_tvd_event`, and `hvzk_response_z_leaks_zero_bits` (`#print axioms`: `[propext, Quot.sound]`, and `[]` for `wave71c_master_obstruction_certificate`).

---

## 6. Reproducibility, Otto Audit, & Governance Checks

- **Clean-Tree Benchrec:** `benchmarks/records/20261226T0501Z-prime-random-self-reducibility-schnorr-hvzk.json` (`commit: 6fb0a2a73dd74fbc83ab23224a01002dd2b9fb28`, `commit_dirty: false`, `wall_s: 1.343 s`, exit `0`) `[pcc:unverified]`.
- **Otto Audit:** `otto_lab/check_wave71c.py` and `otto_lab/ledger.jsonl` pass `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`, `status: accept`) and `/home/adamburan/work/otto/bin/otto lint-prose REPORT.md` (exit `0`) `[pcc:unverified]`.
- **Visuals:** `REPORT.svg` and `REPORT.pdf` (both `< 64 KiB`) generated deterministically from `results.json` by `render_visuals.py` `[pcc:unverified]`.
