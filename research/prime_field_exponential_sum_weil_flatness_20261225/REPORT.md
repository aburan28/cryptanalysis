# Wave 84C Report: Character Sums, Kohel–Shparlinski / Bombieri–Weil Square-Root Cancellation, Spectral `L_2` Flatness of `x([k]G)`, and Spectral Detection Collapse on Cold Prime-Order `E(F_p)` (`PRIME-EXPONENTIAL-SUM-KLOOSTERMAN-GAUSS-WEIL-BOUND-20261225`)

- **Study ID:** `PRIME-EXPONENTIAL-SUM-KLOOSTERMAN-GAUSS-WEIL-BOUND-20261225` (`EXP-PKSW-001`)
- **Branch:** `research/prime-exponential-sum-weil-flatness-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0955Z-prime-exponential-sum-weil-flatness.json` (`commit_dirty: false`, `wall_s: 0.856 s`, raw `benchmarks/20261225-prime-exponential-sum-weil-flatness/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/{lib,ec,fft,prng,stats,main}.rs`, `5/5` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/ExponentialSumWeilFlatness.lean`, `leanprover/lean4:v4.34.1`, `152` public theorems, `0 sorry`, `3.37 s` build, standard axioms only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 84C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative spectral obstruction on cold prime-order `E(F_p)` ECDLP with dual exact positive controls and a 152-theorem zero-sorry Lean 4 formalization `[pcc:unverified]`.**

1. **Positive Control A (Gauss Sums, Kloosterman Weil Bound, & `F_p^+` Additive Dirac):** Our exact character-sum and Bluestein FFT engine verifies **`24/24`** (`100.0%`) quadratic Gauss sum magnitudes $|G(p)|^2 = p$ (`max_abs_err = 7.11e-14`), **`2,400/2,400`** (`100.0%`) Kloosterman Weil–Estermann bounds $|\operatorname{Kl}(a,b;p)| \le 2\sqrt{p}$ (`0` violations, `max |Kl|/(2 sqrt p) = 0.9827`, Sato–Tate semicircular variance `0.2524` vs `0.2500` theory and `m4 = 0.1253` vs `0.1250`), and **`20/20`** (`100.0%`) $\mathbb{F}_p^+$ additive DLP Dirac spikes (`|F|/p = 1.000000000`, `peak/sqrt(p) in [23.60, 125.77]`, Rayleigh `Z >= 49.03 sigma >> 30 sigma`, `20/20` single-peak `k` recovery) `[pcc:unverified]`.
2. **Positive Control B (Composite-Order Subgroup `d | #E(F_p)` Periodic Harmonics):** Across **`16`** composite-order curves (`10b..14b`, `d in {3, 5, 7, 11}`), the exact $\mathbb{Z}/\#E\mathbb{Z}$ DFT produces **`16/16`** (`100.0%`) macroscopic harmonic spikes exclusively at $c = j \cdot (\#E / d)$ (`min Z = 22.66 sigma` on $x$-coordinate subgroup projection, `min Z = 32.69 sigma` on coset indicator), recovering `k mod d` exactly on **`16/16`** curves with coset **`AUC = 1.0000`** across `3,200` targets `[pcc:unverified]`.
3. **Cold Prime-Order `E(F_p)` Spectral Audit (Kohel–Shparlinski Cancellation, Parseval Flatness, & SNR Collapse):**
   - **Panel 3A (`16` cold curves `9b..12b`, `64` additive + `16` Legendre exhaustive spectra):** **`64/64`** (`100.0%`) exact Parseval identity $\sum_{c=0}^{N-1} |S(a,c)|^2 = N(N-1)$ (`max_rel_err = 1.11e-13`, Bluestein vs direct DFT `max_err = 8.48e-12`). Every spectrum exhibits exact square-root cancellation: $\max_c |S(a,c)|/\sqrt{N} \in [2.514, 2.763]$ (tightly inside `[2.0, 4.5]`, `0` spikes `> 5 sqrt(N)`), $\max_c |L(c)|/\sqrt{N} \in [1.936, 2.037]$, and normalized peaks decay with OLS slope **`-0.4823 [-0.498, -0.466]`** (`R^2 = 0.9967`; mean amplitude slope **`-0.5001 [-0.502, -0.498]`**, `R^2 = 0.99993`) `[pcc:unverified]`.
   - **Panel 3B (`28` cold curves `12b..18b`, `28,000` cold targets):** Across all `12` `(observable, target)` pairs (Legendre, Kloosterman, Walsh parity, and `M = 128` Monte-Carlo Fourier correlator vs `k` parity, MSB, and `k mod 3`), pooled **`AUC in [0.4944, 0.5048]`** and **`max MI_bc = 0.000106` bits** (`<= 0.0002` bits; `7/12` cells `0.000000` bits). Empirical `M = 128` estimator variance remains flat at **`0.007963`** (`~ 1/M = 0.007812`) while SNR `(1/N)/Var` collapses toward `0` at exact OLS slope **`-0.9899 [-0.999, -0.981]`** (`R^2 = 0.9995`) `[pcc:unverified]`.
4. **End-to-End Live Benchmarks (`28` Cold Curves `12b..18b`, `100%` Exact `[k_rec]G == Q`):** `pollard_rho_w16_neg` (`112/112`, `800 B` RAM, `ops30` slope **`0.5269`**, steps slope `0.5280`) strictly defeats both `character_partition_rho_w16` (`112/112`, steps slope **`0.5467`**, zero walk speedup, strict **`12.30x`** mean / `11.05x` at `18b` `fmul` overhead) and `spectral_correlator_scan` (`28/28`, `ops30` slope **`1.0002`**, `R^2 = 1.0000`, losing on **`28/28`** curves and by **`120.2x`** `ops30` / **`123.7x`** steps at `18b`) `[pcc:unverified]`.
5. **Core Lean 4 Formalization:** `lean/ExponentialSumWeilFlatness.lean` compiles in **`3.37 s`** with **`152`** public theorems and **`0 sorry`**, certifying Walsh–Hadamard orthogonality, Parseval/Plancherel, Pigeonhole $L_\infty$ flat-spectrum `Omega(N)` sample complexity (`>> Omega(sqrt(N))`), general finite bijection $L_2$ / Parseval conservation, and exact Kloosterman symmetry & scaling invariance `[pcc:unverified]`.

---

## 2. Panel 1 & Panel 2 — Positive Controls (`100%` Fidelity)

### 2.1 Panel 1: Gauss Sums, Kloosterman Weil Bound, & `F_p^+` Additive Dirac
- **Exact Quadratic Gauss Sums (`24` odd primes `p in [11, 257]`):** `24/24` (`100.0%`) pass `||G(p)|^2 - p| < 1e-9`, with global `max_abs_err = 7.105e-14` and exact real/imaginary phase alignment by `p mod 4` `[pcc:unverified]`.
- **Exact Kloosterman Sums (`2,400` `(a, b, p)` triples):** `2,400/2,400` (`100.0%`) satisfy $|\operatorname{Kl}(a,b;p)| \le 2\sqrt{p}$ (`0` violations, `max |Kl|/(2 sqrt p) = 0.982695`, `max |Im Kl| = 1.432e-14`). Symmetry $\operatorname{Kl}(a,b)=\operatorname{Kl}(b,a)$ (`240/240`, `max_err = 2.84e-14`) and scaling invariance $\operatorname{Kl}(ac,bc^{-1})=\operatorname{Kl}(a,b)$ (`240/240`, `max_err = 2.49e-14`) hold to machine precision. Normalized angles $t = \operatorname{Kl}/(2\sqrt{p})$ match the Sato–Tate semicircular law (`mean = -0.0088`, `var = 0.2524` vs `0.2500`, `m4 = 0.1253` vs `0.1250`, `KS = 0.0181`) `[pcc:unverified]`.
- **Exact `F_p^+` Additive Fourier Dirac Control (`20` instances `10b..14b`):** `20/20` (`100.0%`) hit normalized peak `1.000000000` (`max_err = 6.94e-13`), `peak/sqrt(p) in [23.60, 125.77]` (Rayleigh `Z in [49.03, 269.6] sigma >> 30 sigma`), and `20/20` exact single-peak recovery `k_rec * g mod p == Q` `[pcc:unverified]`.

### 2.2 Panel 2: Composite-Order Subgroup `d | #E(F_p)` Periodic Fourier Spikes (`16` Curves `10b..14b`)
Across all `16` cyclic composite-order curves (`4` per `d in {3, 5, 7, 11}`, order `N = d * r` with prime `r >= 256`), exact Bluestein $\mathbb{Z}/N\mathbb{Z}$ DFTs recover `16/16` (`100.0%`) harmonic peaks at $c = j \cdot (\#E / d)$ (`min fx Z = 22.66 sigma`, `min coset Z = 32.69 sigma`, both `>> 15 sigma`), `16/16` exact `k mod d` from harmonic phase $\arg F(r)$, and **`AUC = 1.0000`** across `3,200` targets (`200`/curve) `[pcc:unverified]`.

---

## 3. Panel 3 — Cold Prime-Order `E(F_p)` Spectral Flatness & Sub-Sampled SNR Collapse

### 3.1 Panel 3A: Exhaustive Full-Group Exact Character-Sum Audit (`16` Cold Curves `9b..12b`)
All `64` additive spectra $S(a,c) = \sum_{k=1}^{N-1} e_p(a \cdot x([k]G)) e_N(ck)$ and `16` Legendre spectra $L(c) = \sum_{k=1}^{N-1} (x([k]G)/p) e_N(ck)$ were evaluated exhaustively over all $N$ frequencies via Bluestein FFT (cross-checked against direct $O(N \cdot K)$ DFT on `K = 256` frequencies, `max_err = 8.48e-12`) `[pcc:unverified]`.

| Metric (`16` Cold Curves `9b..12b`, `N in [500, 4100]`) | Observed Value (`[pcc:unverified]`) | Theoretical Flat / Weil Null |
|---|---:|---:|
| Exact Parseval `sum |S(a,c)|^2 == N*(N-1)` pass rate | **`64/64` (`100.0%`)** (`max_rel = 1.11e-13`) | `100.0%` (`< 1e-7`) |
| `max_c |S(a,c)| / sqrt(N)` range across all curves | **`[2.5142, 2.7630]`** (`0` spikes `> 5 sqrt(N)`) | Rayleigh/Gumbel `[2.47, 2.86]` |
| `max_c |L(c)| / sqrt(N)` range across all curves | **`[1.9358, 2.0371]`** | `O(sqrt(ln N))` |
| OLS slope of `log2(max |S| / N)` vs `log2(N)` | **`-0.4823`** `[-0.498, -0.466]` (`R^2 = 0.9967`) | `-0.50` (+`log` correction) |
| OLS slope of `log2(mean |S| / N)` vs `log2(N)` | **`-0.5001`** `[-0.502, -0.498]` (`R^2 = 0.99993`) | `-0.5000` (Parseval exact) |
| OLS slope of `log2(max |L| / N)` vs `log2(N)` | **`-0.4981`** `[-0.510, -0.487]` (`R^2 = 0.9984`) | `-0.50` |

### 3.2 Panel 3B: `28,000`-Target Character-Observable `MI_bc` & `M = 128` SNR Collapse (`28` Cold Curves `12b..18b`)

| Observable (`28,000` Cold Targets) | `k_parity` AUC | `k_parity` `MI_bc` (bits) | `k_msb` AUC | `k_msb` `MI_bc` (bits) | `k_mod3` AUC | `k_mod3` `MI_bc` (bits) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| **Legendre `(x(Q)/p)`** | `0.4949` | `0.000047` | `0.4976` | `0.000000` | `0.4986` | `0.000000` |
| **Kloosterman `cos(2pi(x+x^{-1})/p)`** | `0.4968` | `0.000000` | `0.5035` | `0.000000` | `0.4944` | `0.000019` |
| **Walsh parity `(-1)^popcount(x)`** | `0.4987` | `0.000000` | `0.5011` | `0.000000` | `0.5048` | `0.000016` |
| **MC Fourier (`M = 128`)** | `0.5022` | `0.000106` | `0.4977` | `0.000000` | `0.5006` | `0.000025` |

- **Sub-Sampled Variance vs Signal Power:** Across `12b..18b`, the empirical complex variance of the `M = 128`-sample Fourier correlator stays completely flat at mean **`0.007963`** (theoretical `1/M = 0.007812`), while the Parseval-flat per-frequency signal power `1/N` shrinks by `64x` (`2^-12` to `2^-18`), driving empirical `SNR = (1/N)/Var` to zero with OLS slope **`-0.9899 [-0.999, -0.981]`** (`R^2 = 0.9995`) `[pcc:unverified]`.

---

## 4. Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b`)

All five arms ran live on identical seeded instances with `100.0%` exact recovery `[pcc:unverified]`:

| Solver Arm | Corpus & Recovery | Steps Slope `[95% CI]` | `ops30` Slope `[95% CI]` | `fmul` Slope | Key Comparison (`[pcc:unverified]`) |
|---|---|---:|---:|---:|---|
| **`additive_fp_fourier_control`** | `20/20` (`10b..14b` `F_p^+`) | — | — | — | Exact single Dirac peak (`1.0000`, `>= 49.0 sigma`) |
| **`composite_subgroup_fft_control`** | `16/16` (`10b..14b` `d\|#E`) | — | — | — | Exact harmonic phase `k mod d` (`AUC = 1.0000`) |
| **`pollard_rho_w16_neg`** | **`112/112`** (`28` cold x `4`) | **`0.5280`** `[0.439, 0.617]` | **`0.5269`** `[0.438, 0.615]` | `0.5265` | Baseline winner (`800 B` `O(1)` RAM) |
| **`character_partition_rho_w16`** | **`112/112`** (`28` cold x `4`) | **`0.5467`** `[0.453, 0.640]` | **`0.5805`** `[0.488, 0.673]` | `0.6535` | Same `~0.50` steps, strict **`12.30x`** mean (`4.47x` min, `11.05x` at `18b`) `fmul` penalty |
| **`spectral_correlator_scan`** | **`28/28`** (`28` cold) | **`1.0001`** `[1.000, 1.000]` | **`1.0002`** `[1.000, 1.000]` | `1.0002` | Loses **`28/28`** to rho; **`120.2x`** `ops30` (`123.7x` steps) slower at `18b` |

- **Why `character_partition_rho_w16` pays a growing `fmul` overhead:** Computing exact Legendre symbols `(x/p)` via `x^((p-1)/2) mod p` adds `~1.5 log_2(p)` `fmul`s plus a Kloosterman `x^{-1}` inversion on every single walk step while providing zero reduction in step count (`0.5467` vs `0.5280` steps slope), turning `O(sqrt(N))` into `O(sqrt(N) log N)` field multiplications (`12.30x` mean `fmul` overhead) `[pcc:unverified]`.

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`152` Theorems, `0 sorry`)

File: `lean/ExponentialSumWeilFlatness.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `3.37 s` build, `152` public theorems, `0 sorry`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:
- **Walsh–Hadamard Orthogonality & Parseval (`BVec m` over exact `Int`):** `sumCube_whtChar_ne_zero`, `wht_orthogonality` (`<w_a, w_b> = 2^m * delta_{ab}`), `plancherel_identity`, `parseval_identity`, `parseval_pm_one`, `wht_involution`, `wht_dirac_spike`, `wht_shift_energy_invariant` `[pcc:unverified]`.
- **Finite Sums, Cauchy–Schwarz, & `Z/NZ` Character / Subgroup Harmonics:** `cauchy_schwarz_int`, `IntDomain.telescoping_geomSum`, `IntDomain.nontrivial_root_of_unity_sum_zero`, `IntDomain.geomSum_block_factor`, `IntDomain.subgroup_off_harmonic_vanishes`, `IntDomain.subgroup_on_harmonic_amplifies` `[pcc:unverified]`.
- **Pigeonhole `L_inf` Flat-Spectrum Energy & `Omega(N)` Sample-Complexity Lower Bound:** `pigeonhole_parseval_peak_lower_bound`, `flat_spectrum_energy_fraction`, `flat_spectrum_delocalized_support` (`N <= C * nonzeroCount E`), `monte_carlo_snr_sample_lower_bound` (`tau * N <= M * C`), `parseval_flat_forces_linear_samples`, `sub_sqrt_snr_vanishes`, `spectral_strictly_worse_than_rho` (`K * s < M`), and the master theorem `kohel_shparlinski_parseval_barrier` `[pcc:unverified]`.
- **Bijective Permutation `L_2` Conservation & Kloosterman / Legendre Symmetries:** `finSum_comp_bij`, `bij_preserves_L2_energy`, `bij_preserves_inner_product`, `bvecBij_preserves_wht_parseval_energy`, `FiniteAbelianGroup.kloosterman_symmetry` (`Kl(a,b) = Kl(b,a)`), `FiniteAbelianGroup.kloosterman_scaling_invariance` (`Kl(a*c, b*c^{-1}) = Kl(a,b)`), `FiniteAbelianGroup.kloosterman_product_reduction`, `FiniteAbelianGroup.quad_char_sum_zero`, and `FiniteAbelianGroup.quad_char_orthogonality` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` Gauss `<1e-9`; `2400/2400` Kloosterman Weil `0` viol + Sato–Tate var `[0.22,0.28]`; `20/20` `F_p^+` Dirac `1.0000`, `>30 sigma` | `24/24` (`7.1e-14`); `2400/2400` (`0` viol, var `0.2524`, `m4=0.1253`); `20/20` (`1.0000`, `>=49.0 sigma`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `16/16` composite curves `>15 sigma` harmonic spikes, `16/16` exact `k mod d`, `AUC=1.0000` | `16/16` spikes (`>=22.66 sigma` / `>=32.69 sigma`), `16/16` exact, `AUC=1.0000` (`3,200` targets) | **Confirmed** `[pcc:unverified]` |
| **P3** | `100%` Parseval `<1e-7`, `max|S|/sqrt(N) in [2.0,4.5]`, `0` spikes, peak decay slope `[-0.55,-0.38]` | `64/64` Parseval (`1.11e-13`), `[2.514,2.763]`, `0` spikes, slope `-0.4823` (mean `-0.5001`) | **Confirmed** `[pcc:unverified]` |
| **P4** | `28,000` cold targets `AUC in [0.493,0.507]`, `MI_bc<=0.0002` bits, `M=128` SNR slope `[-1.08,-0.92]` | `AUC in [0.4944,0.5048]`, `max MI_bc=0.000106` bits, var `0.00796`, SNR slope `-0.9899` | **Confirmed** `[pcc:unverified]` |
| **P5** | `112/112` rho & char-rho (`>1.5x` fmul overhead); `28/28` scan slope `[0.95,1.05]` losing `28/28` (`>100x` at `18b`) | `112/112` rho (`0.5269`, `800 B`), `112/112` char-rho (`12.30x` mean fmul), `28/28` scan (`1.0002`, `120.2x` at `18b`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>=105` theorems, `0 sorry`, `<15 s`, standard axioms | `152` theorems, `0 sorry`, `3.37 s`, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PKSW-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{lib,ec,fft,prng,stats,main}.rs`, `lean/ExponentialSumWeilFlatness.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0955Z-prime-exponential-sum-weil-flatness.json`, `benchmarks/20261225-prime-exponential-sum-weil-flatness/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave84c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
