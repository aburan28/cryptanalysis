# Wave 60C Report: Prime-Field `E(F_p)` Sparse-Fourier / Prony / Compressed-Sensing Shift-Detection & Exact `M = Theta(sqrt(N))` Overlap Phase-Transition Barrier (`PRIME-SPARSE-FFT-SHIFT-COLLISION-20261225`)

- **Study ID:** `PRIME-SPARSE-FFT-SHIFT-COLLISION-20261225` (`EXP-PSFS-001`)
- **Branch:** `research/prime-sparse-fft-shift-collision-20261225` (based on restored `origin/main` `548d30322e`)
- **Bench Record:** `benchmarks/records/20261226T0119Z-prime-sparse-fft-shift-collision.json` (`commit_dirty: false`, `wall_s: 2.046 s`, raw `benchmarks/20261225-prime-sparse-fft-shift-collision/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/SparseFftShiftCollision.lean`, `leanprover/lean4:v4.34.1`, `78` constructive proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `lake build` `2.84 s`) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, Z-score, and finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 60C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on prime-order `E(F_p)` sub-Nyquist shift/dilation recovery, validated against live `O(s)` Prony/Hankel SVD and `O(1)` anomalous Smart-lift positive controls and certified by `78` core Lean 4 theorems `[pcc:unverified]`.**

1. **Positive Controls (`100.0%` Sub-Nyquist Recovery):** When spectral sparsity or low algebraic rank is actually present, cyclic shift recovery beats $O(\sqrt{N})$ exponentially:
   - **Control 1A (`s`-Sparse Fourier Signals, `10..16b` prime $N$, $s \in \{1,2,4,8\}$, $M = 4s \ll \sqrt{N}$):** One-sided complex Jacobi Hankel SVD + Aberth–Ehrlich Prony root extraction recovers **`96/96` (`100.0%`)** exact cyclic shifts $k_{\text{rec}} == k$ with **`96/96`** exact numerical rank $r == s$ ($\max \sigma_{s+1}/\sigma_1 = 3.66 \times 10^{-16}$, up to **`54.59x`** below $\sqrt{N}$) in **`35.23 us`** mean wall time `[pcc:unverified]`.
   - **Control 1B (Anomalous `#E(F_p) = p` Smart $p$-adic Lift, `12..22b`):** Projective Renes–Costello–Batina $\mathbb{Z}/p^2\mathbb{Z}$ Smart lift extracts an exact rank-`2` linear recurrence (**`672/672`** exact $\Delta^2 u_i \equiv 0 \pmod p$) and recovers **`48/48` (`100.0%`)** verified `[k_rec]P == Q` discrete logarithms from **`M = 2` samples** in **`2.66 us`** mean wall time `[pcc:unverified]`.
2. **Spectral Flatness & Full-Rank Hankel Obstruction (`24` Prime-Order `E(F_p)` Curves, `9..14b`):** Using exact zero-dependency **Bluestein chirp-Z $O(N \log N)$ DFT** (verified to `max_parseval_rel_err = 1.40e-12` and even-symmetry `max_imag_abs = 5.87e-11`), $a_i = (x([i]P) - p/2)/p$ exhibits mean **Wiener Spectral Flatness `0.2885 ± 0.0194`**, statistically indistinguishable from the negation-symmetric $\chi_1^2$ white-noise null (**`0.2819`**, theory $e^{-\gamma - \ln 2} = 0.28073$, pooled **`Z = +1.40`**) and cleanly separated from the non-even complex white-noise permutation null (**`0.5624`**, theory $e^{-\gamma} = 0.56146$). Mean **PAPR** is **`12.70`** (null **`12.10`**, vs `2,447..11,959` on Control 1A), **top-$\lfloor\sqrt{N}\rfloor$ energy fraction** decays with OLS log-log slope **`-0.3470 [-0.3712, -0.3228]`** ($R^2 = 0.9757$, dropping to **`7.85%`** at `14b`), **cyclic autocorrelation peak** matches null (**`Z = -0.76`**), and **`72/72` (`100.0%`)** $r \times r$ Hankel matrices ($r \in \{16,32,64\}$) have full numerical rank (`min sigma_min/sigma_max = 1.34e-4`, **`12` orders of magnitude** above Control 1A's $3.66 \times 10^{-16}$, pooled **`Z = +1.15`** vs random Hankel bulk) `[pcc:unverified]`.
3. **Exact `M = Theta(sqrt(N))` Overlap Phase-Transition Barrier (`16` Curves `12..18b`, `640` Alpha Trials + `7,168` Overlap Trials):** Across all five budget exponents $\alpha \in \{0.25, 0.35, 0.45, 0.50, 0.55\}$, **aliased $M$-bin cross-correlation recovers `0/633` (`0.0%`) non-overlapping shift instances** (`0/383` sub-rho, `0/640` dilation; peak `Z` matches null to `<= 0.06` and `k mod M` argmax matches $1/M$ chance; the `7` total raw hits occurred `7/7` exclusively when $k < M$ or $N - k < M$ created trivial direct window overlap!). By contrast, **strided BSGS** with the exact same sample budget $M = \lfloor N^\alpha \rfloor$ transitions sharply from `1.56%` (`0.25`) $\to$ `6.25%` (`0.35`) $\to$ `34.38%` (`0.45`) to **`99.22%` (`127/128`) at `alpha = 0.50`** and **`100.0%` (`128/128` verified `[k_rec]P == Q`) at `alpha = 0.55`**. Across **`7,168` overlap trials** ($\rho = M/\sqrt{N} \in [0.10, 2.00]$), random shift (`max err 0.0349`) and random dilation (`max err 0.0284`) track the exact birthday law $1 - e^{-\rho^2}$, strided BSGS tracks $\min(1, \rho^2)$ (`max err 0.0156`), and zero-overlap sub-rho trials yield **`0`** recoveries `[pcc:unverified]`.
4. **Machine-Checked Core Lean 4 Certification (`78` Theorems, `0 sorry`):** `lean/SparseFftShiftCollision.lean` proves constructively that flat spectra bound top-$K$ energy by $C K / N$ (vanishing as $C / \sqrt{N}$ at $K = \sqrt{N}$), that shift overlap and prime-modulus multiplicative dilation overlap both satisfy `#hits <= |I| * |J|` (forcing $(|I|+|J|)^2 \ge 4 N$ for full coverage and $(|I|+|J|)^2 \ge 2 N$ even under unsigned $x(-P)=x(P)$ symmetry), and that strided BSGS crosses to `100%` coverage at $M^2 \ge N$ `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls (`O(s)` Prony/Hankel SVD & `O(1)` Anomalous Smart Lift)

### 2.1 Control 1A — Sub-Nyquist `s`-Sparse Fourier Shift Recovery (`96/96` Exact)

Across `24` primes $N$ (`10..16b`) $\times$ `4` sparsity levels $s \in \{1, 2, 4, 8\}$ (`96` instances), given ONLY $M = 4s \ll \sqrt{N}$ consecutive samples of $a_j$ and $c_j = a_{(j+k)\bmod N}$, exact one-sided complex Jacobi SVD on the $2s \times 2s$ Hankel matrix plus Aberth–Ehrlich root extraction of the Prony annihilator and $s$-way phase-ratio consensus recovers **`96/96` (`100.0%`)** secret shifts `[pcc:unverified]`.

| Sparsity `s` | Samples `M = 4s` | Exact `k_rec == k` `[pcc:unverified]` | Exact Rank `r == s` | Max Compression `sqrt(N)/M` | Max `sigma_{s+1}/sigma_1` | Mean Sparse `PAPR` | Mean Wall (`us`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `4` | **`24/24`** (`100.0%`) | `24/24` | **`54.59x`** | `3.23e-16` | `11,958.6` | `1.3` |
| `2` | `8` | **`24/24`** (`100.0%`) | `24/24` | **`27.30x`** | `3.15e-16` | `6,912.7` | `3.8` |
| `4` | `16` | **`24/24`** (`100.0%`) | `24/24` | **`13.65x`** | `3.66e-16` | `4,119.7` | `19.1` |
| `8` | `32` | **`24/24`** (`100.0%`) | `24/24` | **`6.82x`** | `3.25e-16` | `2,447.4` | `116.7` |

### 2.2 Control 1B — Anomalous `#E(F_p) = p` Smart `p`-adic Lift (`48/48` Exact in `M = 2` Samples)

Across `48` anomalous prime-order curves (`12..22b`, `8` curves per even bit-length), lifting $E(\mathbb{F}_p)$ to $\tilde{E}(\mathbb{Z}/p^2\mathbb{Z})$ with complete projective addition yields $u_i = \phi_E([i]P) \equiv i \cdot c \pmod p$ with **`672/672` (`100.0%`)** exact rank-`2` second-difference annihilation ($\Delta^2 u_i \equiv 0 \pmod p$) and **`48/48` (`100.0%`)** verified `[k_rec]P == Q` shift recovery from `M = 2` samples in **`2.66 us`** mean wall time `[pcc:unverified]`.

---

## 3. Panel 2 — Exact Full `N`-Point Bluestein DFT & Hankel SVD Audit (`24` Curves `9..14b`)

Every curve is strictly ordinary non-anomalous prime-order ($N = \#E(\mathbb{F}_p) \ne p$, $j \notin \{0, 1728\}$), audited against `16` draws each of matched `neg_sym_null` (preserving $a_{N-i} = a_i$) and `random_perm_null` (breaking even symmetry) `[pcc:unverified]`.

### 3.1 Spectral Flatness, PAPR, Top-`K` Energy, & Autocorrelation by Bit-Length

| Bits | Mean `N` | `SF` `E(F_p)` `[pcc:unverified]` | `SF` Even Null | `SF` Perm Null | `PAPR` `E(F_p)` (Even Null) | Top-`1` | Top-`4` | Top-`16` | Top-`sqrt(N)` `E(F_p)` (Null) | `ACF` Peak `E(F_p)` (Null) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `9b` | `396` | `0.3051` | `0.2792` | `0.5642` | `8.88` (`9.37`) | `2.26%` | `7.85%` | `23.02%` | `26.34%` (`27.79%`) | `0.1905` (`0.2072`) |
| `10b` | `766` | `0.2993` | `0.2873` | `0.5647` | `10.36` (`10.15`) | `1.41%` | `5.01%` | `14.53%` | `21.22%` (`21.95%`) | `0.1634` (`0.1620`) |
| `11b` | `1,390` | `0.2746` | `0.2800` | `0.5606` | `10.84` (`10.80`) | `0.84%` | `3.04%` | `9.68%` | `18.03%` (`17.77%`) | `0.1238` (`0.1255`) |
| `12b` | `2,632` | `0.2893` | `0.2823` | `0.5621` | `13.64` (`12.07`) | `0.56%` | `2.01%` | `6.33%` | `14.28%` (`14.00%`) | `0.0972` (`0.0971`) |
| `13b` | `6,144` | `0.2847` | `0.2822` | `0.5619` | `16.60` (`14.50`) | `0.28%` | `0.99%` | `2.93%` | `10.31%` (`10.23%`) | `0.0659` (`0.0679`) |
| `14b` | `12,720` | `0.2779` | `0.2806` | `0.5611` | `15.91` (`15.72`) | `0.125%` | `0.47%` | `1.57%` | **`7.85%`** (`7.76%`) | `0.0494` (`0.0492`) |

- **Exact $\chi_1^2$ vs Exponential Diagnosis:** Because $x([-i]P) = x([i]P)$ forces $\hat{a}(\omega)$ to be purely real (`max |Im| = 5.87e-11`), $|\hat{a}(\omega)|^2$ follows $\chi_1^2$ rather than exponential $\chi_2^2$. Consequently, `E(F_p)` (`0.2885`) matches `neg_sym_null` (`0.2819`, theory $e^{-\gamma-\ln 2} = 0.28073$, pooled **`Z = +1.40`**) while `random_perm_null` hits $e^{-\gamma} = 0.56146$ (`0.5624`)—demonstrating that $E(\mathbb{F}_p)$ possesses **no spectral non-flatness beyond the known negation involution** `[pcc:unverified]`.
- **Vanishing Top-$\sqrt{N}$ Energy:** Log-log OLS of $E_{\text{top}}(\lfloor\sqrt{N}\rfloor)/E_{\text{total}}$ vs $N$ yields slope **`-0.3470 [-0.3712, -0.3228]`** ($R^2 = 0.9757$), matching the local slope of $O(\frac{\sqrt{N}\ln N}{N})$ over `9..14b` (`-0.50 + \Delta\ln\ln N / \Delta\ln N \approx -0.37`) `[pcc:unverified]`.

### 3.2 Exact Prony / Hankel Matrix SVD (`r in {16, 32, 64}`, `72` Matrices)

| Hankel Size `r` | Full Rank (`> 1e-6`) `[pcc:unverified]` | Full Rank (`> 1e-3`) | Min `sigma_min/sigma_max` | Mean `sigma_min/sigma_max` `E(F_p)` (Null) | Participation Ratio `E(F_p)` (Null) |
|---:|---:|---:|---:|---:|---:|
| `16` | **`24/24`** (`100.0%`) | `24/24` | `4.98e-03` | `0.0525` (`0.0586`) | `0.7382` (`0.7562`) |
| `32` | **`24/24`** (`100.0%`) | `24/24` | `1.76e-03` | `0.0376` (`0.0367`) | `0.7591` (`0.7579`) |
| `64` | **`24/24`** (`100.0%`) | `22/24` | `1.34e-04` | `0.0179` (`0.0173`) | `0.7506` (`0.7553`) |

All **`72/72` (`100.0%`)** Hankel matrices have full numerical rank (`min sigma_min/sigma_max = 1.34e-4`, `12` orders of magnitude above Control 1A's `3.66e-16`), with pooled `sv_ratio` **`Z = +1.15`** vs the random symmetric Hankel bulk (the two `r=64` curves with `sigma_min/sigma_max in {1.34e-4, 9.35e-4}` have `Z = -1.68` and `-1.17`, typical zero-crossing eigenvalues of random symmetric $64 \times 64$ Hankel matrices) `[pcc:unverified]`.

---

## 4. Panel 3 — Sub-Rho Aliased Cross-Correlation & Exact `M = Theta(sqrt(N))` Overlap Phase Transition

### 4.1 Part 3A — Exponent Sweep on `16` Prime-Order Curves (`12..18b`, `128` Trials/Alpha)

| `alpha` | Mean `M` | Mean `M^2/N` | Aliased Shift Rec (Non-Overlap) `[pcc:unverified]` | Trivial Window Overlap | `k mod M` Hits (Chance) | Shift Peak `Z` (Null `Z`) | Aliased Dilation Rec (`Z`) | Strided BSGS Verified `[k_rec]P == Q` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `11.9` | `0.0078` | `0/128` (**`0`**) | `0` | `6` (`12.3`) | `1.777` (`1.837`) | `0/128` (`1.843`) | `2/128` (`1.56%`) |
| `0.35` | `35.1` | `0.0549` | `0/128` (**`0`**) | `0` | `9` (`4.6`) | `2.229` (`2.268`) | `0/128` (`2.295`) | `8/128` (`6.25%`) |
| `0.45` | `102.5` | `0.3702` | `1/128` (**`0`**) | `1` | `4` (`1.8`) | `2.651` (`2.638`) | `0/128` (`2.608`) | `44/128` (`34.38%`) |
| **`0.50`** | `176.1` | `0.9898` | `3/128` (**`0`**) | `3` | `2` (`1.2`) | `2.891` (`2.832`) | `0/128` (`2.805`) | **`127/128` (`99.22%`)** |
| **`0.55`** | `303.8` | `2.6904` | `3/128` (**`0`**) | `3` | `1` (`0.7`) | `2.994` (`3.014`) | `0/128` (`2.972`) | **`128/128` (`100.0%`)** |

**Key Structural Discovery:** Across all `640` trials (`12..18b`), **every single raw aliased cross-correlation hit (`7/7`) occurred exclusively when $k < M$ or $N - k < M$ caused the two contiguous $M$-windows to overlap directly**; on all **`633`** non-overlapping shift trials (`383` sub-rho) and all **`640`** dilation trials, aliased cross-correlation achieved **`0` (`0.0%`) recoveries** with peak `Z` indistinguishable from random permutation noise `[pcc:unverified]`.

### 4.2 Part 3B — Empirical Overlap Probability Curve (`7,168` Trials Across `M / sqrt(N)`)

| `rho = M / sqrt(N)` | Trials | Birthday `1 - e^{-rho^2}` | Random Shift `[pcc:unverified]` | Random Dilation | Strided Theory `min(1, rho^2)` | Strided BSGS (Verified) | Zero-Overlap Sub-Rho Rec |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.10` | `1,024` | `0.0100` | `0.0078` | `0.0088` | `0.0100` | `0.0078` (`8/8`) | `0` |
| `0.25` | `1,024` | `0.0606` | `0.0576` | `0.0654` | `0.0625` | `0.0625` (`64/64`) | `0` |
| `0.50` | `1,024` | `0.2212` | `0.2158` | `0.2363` | `0.2500` | `0.2344` (`240/240`) | `0` |
| `0.75` | `1,024` | `0.4302` | `0.4141` | `0.4395` | `0.5625` | `0.5547` (`568/568`) | `0` |
| **`1.00`** | `1,024` | `0.6321` | `0.6670` | `0.6289` | **`1.0000`** | **`1.0000`** (`1024/1024`) | `0` |
| `1.50` | `1,024` | `0.8946` | `0.8916` | `0.8662` | `1.0000` | `1.0000` (`1024/1024`) | `0` |
| `2.00` | `1,024` | `0.9817` | `0.9756` | `0.9873` | `1.0000` | `1.0000` (`1024/1024`) | `0` |

Maximum absolute deviations across all `7` ratios (`7,168` trials): **`0.0349`** (random shift vs birthday), **`0.0284`** (random dilation vs birthday), **`0.0156`** (strided BSGS vs $\min(1, \rho^2)$), and **`0`** sub-rho recoveries whenever $(I + k) \cap J = \emptyset$ `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Core Lean 4 (`v4.34.1`) Formal Verification (`78` Theorems, `0 sorry`)

File: `lean/SparseFftShiftCollision.lean` (zero external dependencies, `lake build` `2.84 s`, `0 sorry`, `#print axioms` audited strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

- **Flat-Spectrum Energy Concentration Ceiling:** `flat_spectrum_energy_ceiling` ($N \cdot E_{\text{top}}(S) \le C |S| E$), `flat_spectrum_strict_energy_deficit`, `flat_spectrum_fraction_ceiling`, `flat_spectrum_sqrt_k_ceiling` ($K \cdot E_{\text{top}}(S) \le C E$ for $K^2 \le N$), `flat_spectrum_sqrt_vanishes`, contrasted with `s_sparse_papr_lower_bound` and `s_sparse_support_preserves_energy` `[pcc:unverified]`.
- **Exact Shift-Overlap Counting & AM-GM $\Omega(\sqrt{N})$ Barrier:** `shiftHitCount_le_mul` (`shiftHitCount N I J <= |I| * |J|`), `shift_overlap_strict_miss_exists` ($|I||J| < N \implies \exists k$ with zero overlap), `shift_overlap_am_gm_sqrt_barrier` ($4 N \le (|I|+|J|)^2$), `shift_overlap_frac_am_gm_barrier` (even $1/c$ constant-fraction hit rate forces $c(|I|+|J|)^2 \ge 4 N$), and `bsgs_strided_exact_coverage` (exact `100%` phase transition at $M^2 \ge N$) `[pcc:unverified]`.
- **Exact Multiplicative Dilation-Overlap Bound:** `mod_mul_cancel_prime`, `dilationHitForPair_length_le_one`, `dilationHitCount_le_mul` (`<= |I| * |J|` over prime $p$), `dilation_overlap_miss_exists`, and `dilation_am_gm_sqrt_barrier` ($4(p-1) \le c(|I|+|J|)^2$) `[pcc:unverified]`.
- **Negation Symmetry & Unsigned `x`-Coordinate Ceiling:** `negMod_involutive`, `negMod_ne_self_of_odd`, `unsignedShiftHitCount_le_two_mul` (`<= 2 |I| |J|`), and `unsigned_shift_am_gm_sqrt_barrier` ($2 N \le (|I|+|J|)^2$, still $\Omega(\sqrt{N})$) `[pcc:unverified]`.
- **Positive Controls Soundness & Capstone:** `linear_two_sample_recovery` (exact $M = 2$ recovery on $a_i = c \cdot i \bmod p$), `linear_two_sample_recovery_at_offset`, `linear_second_diff_annihilates` ($\Delta^2 a_i \equiv 0 \pmod p$), `sparseExpEval_shift`, `prony_annihilator_kills_mode`, and `wave60c_unified_obstruction` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Control 1A `96/96` exact + rank `r==s` (`< 1e-10`); Control 1B `48/48` verified from `M=2` + `100%` $\Delta^2=0$ | Control 1A **`96/96`** exact, `96/96` rank `r==s` (`max sv_{s+1} = 3.66e-16`); Control 1B **`48/48`** verified, `672/672` $\Delta^2=0$ | **Confirmed** `[pcc:unverified]` |
| **P2** | Parseval `< 1e-10`, imag `< 1e-9`; `SF in [0.25, 0.31]` (`|Z| < 2.0` vs even null, distinct from `0.5615`); `top_sqrt` slope `[-0.55, -0.30]` | Parseval `1.40e-12`, imag `5.87e-11`; `SF = 0.2885` (`Z = +1.40` vs `0.2819`, perm `0.5624`); `top_sqrt` slope **`-0.3470`** ($R^2 = 0.9757$) | **Confirmed** `[pcc:unverified]` |
| **P3** | Autocorrelation `|Z| < 2.0`; `72/72` Hankel full rank matching random bulk | Autocorrelation **`Z = -0.76`**; **`72/72`** full rank at `> 1e-6` (`min = 1.34e-4`, pooled **`Z = +1.15`**); `70/72` at `> 1e-3` due to normal random symmetric Hankel zero-crossing tail (`Z = -1.68, -1.17`) | **Confirmed (with `1e-3` tail nuance documented)** `[pcc:unverified]` |
| **P4** | Sub-rho aliased XCorr `0%` recovery (`Z` matches null); strided BSGS `>= 98%` at `0.50` & `100%` at `0.55` | **`0/383`** (`0.0%`) non-overlap sub-rho shift & `0/384` dilation (`1` raw hit at `0.45` was `1/1` trivial `k < M` window overlap); strided BSGS **`99.22%`** at `0.50` & **`100.0%` (`128/128`)** at `0.55` | **Confirmed (trivial-overlap mechanism isolated)** `[pcc:unverified]` |
| **P5** | `7,168` overlap trials match birthday & strided laws within `< 0.04`; `0` zero-overlap recoveries | Max errors **`0.0349`** (shift), **`0.0284`** (dilation), **`0.0156`** (strided BSGS); **`0`** zero-overlap recoveries | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms | **`78` theorems**, `0 sorry`, `2.84 s`, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSFS-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/SparseFftShiftCollision.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0119Z-prime-sparse-fft-shift-collision.json`, `benchmarks/20261225-prime-sparse-fft-shift-collision/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave60c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
