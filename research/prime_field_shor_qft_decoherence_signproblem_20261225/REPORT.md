# Wave 71A Report: Shor `2D` `QFT` Statevector ECDLP, Phase-Decoherence Cliff, Classical Sign-Problem `L^1`-Norm Explosion, & 3-Way Quantum-Classical Hierarchy (`PRIME-SHOR-QFT-DECOHERENCE-SIGNPROBLEM-20261225`)

- **Study ID:** `PRIME-SHOR-QFT-DECOHERENCE-SIGNPROBLEM-20261225` (`EXP-PSQD-001`)
- **Branch:** `research/prime-shor-qft-decoherence-signproblem-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0442Z-prime-shor-qft-decoherence-signproblem.json` (`commit_dirty: false`, `wall_s: 0.496 s`, raw `benchmarks/20261225-prime-shor-qft-decoherence-signproblem/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.02 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/ShorQftDecoherenceSignProblem.lean`, `leanprover/lean4:v4.34.1`, `112` constructive theorems, `0 sorry`, standard axioms only, `7.80 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 71A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction against classicalizing or dequantizing Shor's `2D` `QFT` on prime-order `E(F_p)`, paired with a live `100.0%` exact statevector Shor positive control and exact `3`-way algorithmic separation `[pcc:unverified]`.**

1. **Panel 1 — Live Exact Statevector Shor `2D` `QFT` Positive Control (`12` Prime-Order Curves, `N in [13, 199]`):** Exact mod-$N$ `QFT_N x QFT_N` concentrates **`1.000000000000`** (`100.0%`) probability mass on the dual line $v \equiv u k \pmod N$ with maximum off-ridge probability **`2.51e-33`**, achieving **`12/12`** (`100.0%`) verified `[k_rec]G == Q` recovery in **`1.0271`** mean expected coherent oracle queries (`O(1)`). Standard power-of-$2$ radix-2 `FFT` `QFT_{2^m} x QFT_{2^m}` ($M_q = 2^{\lceil \log_2 N \rceil + 1} \in (2N, 4N]$) concentrates **`>= 81.52%`** (`0.8152..0.9034`, far exceeding $4/\pi^2 = 0.4053$) on the exact rounded dual ridge and **`>= 87.31%`** (`0.8731..0.9359`) within $\pm 1$ near-ridge bins, achieving **`12/12`** (`100.0%`) verified `[k_rec]G == Q` recovery in **`1.1416`** mean expected shots via continued-fraction and rounding post-processing `[pcc:unverified]`.
2. **Panel 2 — Exact Decoherence Cliff & Classical Sign-Problem `L^1`-Norm Explosion (`N in [13, 199]`):**
   - **Global Coset Depolarizing (`gamma in [0, 1]`):** Across all `96` curve-$\gamma$ points, exact dual-line visibility obeys $V(\gamma) = 1 - \gamma$ with maximum absolute deviation **`2.11e-15`**. At $\gamma = 1.0$ (pure classical coset mixture $I_{\text{coset}}/N$), the output collapses identically to flat $1/N^2$ uniform noise across all `12/12` curves (max TVD **`0.000000`**, max mutual information **`0.000000`** bits — zero distinguishing power!) `[pcc:unverified]`.
   - **Local Independent Per-Qubit Phase-Flip Noise (`p_z in [0, 0.50]`):** Across $m = \lceil \log_2 N \rceil \in [4, 8]$ qubits per register, exact parity coherence equals $(1 - 2 p_z)^m$ identically, live `2D` coset dual-line visibility decays exponentially in $m$ (OLS log-visibility slope at $p_z = 0.10$ is **`-0.1881 [-0.2187, -0.1575]`**, $R^2 = 0.9493$, tracking theory $\ln(0.80) = -0.2231$; at $N = 199, m = 8$, visibility collapses `1.0000 -> 0.4457 -> 0.1897 -> 0.0289 -> 0.0000`), and vanishes identically to `0.000000` at $p_z = 0.50$ on `12/12` curves `[pcc:unverified]`.
   - **Classical Monte-Carlo Sign-Problem Audit:** Unitary `QFT` `L^1`/`L^2` norm explodes identically as $\|U_{\text{QFT}_N}\|_1 / \|U_{\text{QFT}_N}\|_2 = \sqrt{N}$ (exact OLS slope **`0.500000`**, $R^2 = 1.000000$) and $\|U_{\text{QFT}_N}^{\otimes 2}\|_1 / \|U\|_2 = N$ (slope **`1.000000`**), while coset off-ridge Monte-Carlo variance matches $1/S$ (`mean emp/theory = 1.0299` across `36` cells). Without knowing $k$, classical single-bin Shor amplitude estimation explodes to **`Theta(N)`** samples (OLS mean slope **`0.9600 [0.8904, 1.0296]`**, $R^2 = 0.9895$; `410.1` samples at $N = 199$), and even optimal birthday-assisted marginal Fourier U-statistic post-processing hits the exact **`Omega(sqrt(N))`** birthday wall (OLS mean slope **`0.4564 [0.4166, 0.4961]`**, median **`0.4523 [0.4003, 0.5044]`**; zero sub-$\rho$ speedup!) `[pcc:unverified]`.
3. **Panel 3 — Exact 3-Way Algorithmic Hierarchy (`26` Curves `N in [13, 1,008,779]`, `304/304` Verified Rho Solves):** Live exact statevector Grover (`23/26` full $N$-amplitude statevectors through `18b` + exact 2D invariant subspace at `19..20b`, max error vs $\sin^2((2t^*+1)\theta)$ = **`5.12e-11`**) scales at **`0.5053 [0.5017, 0.5090]`** on the `8..20b` ladder (`0.5131` combined). Classical `W = 16` Pollard $\rho$ (`304/304` verified `[k_rec]G == Q`) scales at **`0.4994 [0.4567, 0.5421]`** on `8..20b` (`0.5011` combined), yielding a flat `O(1)` **`2.56x`** `Pollard Rho / Grover` ratio (ladder OLS slope **`-0.0060 [-0.0483, +0.0363]`**), whereas Shor collapses the scaling exponent to **`-0.0003`** (`O(1)`, `788x` fewer queries than Grover and `1,945x` fewer steps than Pollard $\rho$ at `20b`) `[pcc:unverified]`.
4. **Machine-Checked Formalization (Lean 4):** `lean/ShorQftDecoherenceSignProblem.lean` compiles cleanly in `7.80 s` under `leanprover/lean4:v4.34.1` with **`112`** constructive proved theorems (`0 sorry`, `0` custom axioms, `0 native_decide`) `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control: Live Exact Statevector Shor `2D` `QFT` (`N in [13, 199]`)

Every curve $E(\mathbb{F}_p)$ has exact prime order $N \ne p$, non-singular discriminant, and $j(E) \notin \{0, 1728\}$. Both exact mod-$N$ `QFT_N x QFT_N` and radix-2 `FFT` `QFT_{2^m} x QFT_{2^m}` ($M_q = 2^{\lceil \log_2 N \rceil + 1}$) entangle $(a, b)$ with live elliptic-curve points $[a]G + [b]Q$, collapse onto a concrete coset $R_0 = [c]G$, and verify `[k_rec]G == Q` on `12/12` curves `[pcc:unverified]`.

| `p` | Prime Order `N` | `m` | `M_q` | `k` | `QFT_N` Dual Mass | `QFT_N` Max Off-Ridge | `QFT_N` $E[\text{Q}]$ | `QFT_{2^m}` Rounded Mass | `QFT_{2^m}` Near Mass | `QFT_{2^m}` $E[\text{Q}]$ | Verified `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `19` | `13` | `4` | `32` | `2` | `1.000000` | `2.51e-33` | `1.0833` | `0.8235` | `0.8855` | `1.2374` | `2/2` |
| `11` | `17` | `5` | `64` | `7` | `1.000000` | `1.43e-33` | `1.0625` | `0.9034` | `0.9359` | `1.1399` | `2/2` |
| `19` | `23` | `5` | `64` | `20` | `1.000000` | `1.06e-33` | `1.0455` | `0.8485` | `0.8988` | `1.1695` | `2/2` |
| `37` | `31` | `5` | `64` | `16` | `1.000000` | `6.02e-34` | `1.0333` | `0.8168` | `0.8872` | `1.1699` | `2/2` |
| `37` | `41` | `6` | `128` | `2` | `1.000000` | `8.06e-34` | `1.0250` | `0.8791` | `0.9202` | `1.1163` | `2/2` |
| `59` | `53` | `6` | `128` | `2` | `1.000000` | `5.57e-34` | `1.0192` | `0.8213` | `0.8855` | `1.1541` | `2/2` |
| `59` | `67` | `7` | `256` | `63` | `1.000000` | `6.27e-34` | `1.0152` | `0.9024` | `0.9341` | `1.0879` | `2/2` |
| `89` | `83` | `7` | `256` | `25` | `1.000000` | `8.33e-34` | `1.0122` | `0.8734` | `0.9149` | `1.1076` | `2/2` |
| `109` | `101` | `7` | `256` | `65` | `1.000000` | `6.63e-34` | `1.0100` | `0.8300` | `0.8875` | `1.1394` | `2/2` |
| `139` | `127` | `7` | `256` | `9` | `1.000000` | `5.62e-34` | `1.0079` | `0.8152` | `0.8731` | `1.1558` | `2/2` |
| `163` | `157` | `8` | `512` | `81` | `1.000000` | `6.14e-34` | `1.0064` | `0.8867` | `0.9231` | `1.0908` | `2/2` |
| `173` | `199` | `8` | `512` | `80` | `1.000000` | `6.41e-34` | `1.0051` | `0.8321` | `0.8898` | `1.1302` | `2/2` |

---

## 3. Panel 2 — Exact Decoherence Cliff & Classical Sign-Problem Audit (`N in [13, 199]`)

### 3.1 Global Depolarizing vs Local Per-Qubit Phase-Flip Collapse (`N = 199`, `m = 8`)

| Global $\gamma$ | $P_{\text{ridge}}(\gamma)$ | Visibility $V(\gamma)$ | TVD to Uniform | Mutual Info `I` (bits) | Local $p_z$ | Live Coset $V(p_z)$ | Exact $(1 - 2 p_z)^8$ | Fourier Peak $(1 - p_z)^8$ `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.00` | `1.000000` | `1.000000` | `0.994975` | `7.598250` | `0.00` | `1.000000` | `1.000000` | `1.000000` |
| `0.05` | `0.950251` | `0.950000` | `0.945226` | `6.936711` | `0.02` | `0.727501` | `0.721390` | `0.850763` |
| `0.10` | `0.900503` | `0.900000` | `0.895477` | `6.377910` | `0.05` | `0.445678` | `0.430467` | `0.663420` |
| `0.25` | `0.751256` | `0.750000` | `0.746231` | `4.904817` | `0.10` | `0.189701` | `0.167772` | `0.430467` |
| `0.50` | `0.502513` | `0.500000` | `0.497487` | `2.826857` | `0.15` | `0.076532` | `0.057648` | `0.272491` |
| `0.75` | `0.253769` | `0.250000` | `0.248744` | `1.120505` | `0.20` | `0.028941` | `0.016796` | `0.167772` |
| `0.90` | `0.104523` | `0.100000` | `0.099497` | `0.319922` | `0.30` | `0.003132` | `0.000655` | `0.057648` |
| `1.00` | `0.005025` | `0.000000` | `0.000000` | **`0.000000`** | `0.50` | **`0.000000`** | **`0.000000`** | `0.003906` |

- **Why Per-Qubit Dephasing Collapses Exponentially:** Both $|\psi_{R_0}\rangle\langle\psi_{R_0}|$ and the classical mixture $I_{\text{coset}}/N$ share the exact same diagonal probabilities on the coset; Shor's entire speedup resides in the off-diagonal quantum coherences $|a, b\rangle\langle a', b'|$. Independent per-qubit $Z$-dephasing damps each coherence by $(1 - 2 p_z)^{d_H(a, a') + d_H(b, b')}$, where the average pairwise Hamming distance across the `2m`-qubit $(a, b)$ register is $\approx m$, producing exponential suppression $\approx (1 - 2 p_z)^m$ (measured OLS log-visibility slope across `12` curves at $p_z = 0.10$: **`-0.1881 [-0.2187, -0.1575]`**, $R^2 = 0.9493$ vs theory $\ln(0.80) = -0.2231$) `[pcc:unverified]`.

### 3.2 Classical Monte-Carlo Sign-Problem & `L^1`-Norm Explosion (`12` Curves, `N in [13, 199]`)

| Quantity | Theory Scaling | Measured OLS Slope `[95% CI]` (`n = 12`) | $R^2$ | `N = 13` Value | `N = 199` Value `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|
| 1D `||U_QFT_N||_1 / ||U_QFT_N||_2` | $\sqrt{N}$ (`0.5000`) | **`0.5000`** `[0.5000, 0.5000]` | `1.0000` | `3.6056` | `14.1067` |
| 2D `||U_{QFT_N x QFT_N}||_1 / ||U||_2` | $N$ (`1.0000`) | **`1.0000`** `[1.0000, 1.0000]` | `1.0000` | `13.0` | `199.0` |
| Single-Bin Classical MC `S_req` (Mean) | $\Theta(N)$ (`1.00`) | **`0.9600`** `[0.8904, 1.0296]` | `0.9895` | `28.4` | `410.1` |
| Single-Bin Classical MC `S_req` (Median) | $\Theta(N)$ (`1.00`) | **`0.9437`** `[0.8682, 1.0192]` | `0.9873` | `23.0` | `370.0` |
| Birthday-Assisted Marginal U-Stat `S_req` (Mean) | $\Omega(\sqrt{N})$ (`0.50`) | **`0.4564`** `[0.4166, 0.4961]` | `0.9850` | `5.2` | `17.9` |
| Birthday-Assisted Marginal U-Stat `S_req` (Median) | $\Omega(\sqrt{N})$ (`0.50`) | **`0.4523`** `[0.4003, 0.5044]` | `0.9740` | `5.0` | `17.0` |

- **Exact Coset Cancellation & Variance:** Across all `12` curves, off-ridge amplitudes have exact `L^1` term sum `1.000000` canceling to `<= 1.56e-16` (`100%` destructive interference), and empirical coset Monte-Carlo variance across `S in {16, 64, 256}` (`36` cells $\times$ `64` trials) matches $1/S$ with mean ratio **`1.0299`**. Crucially, even when a classical simulator marginalizes over all curve points via the optimal unbiased Fourier U-statistic $\hat{P}_S(u, v) = \binom{S}{2}^{-1} \sum_{i < j} \mathbf{1}_{R_i = R_j} \cos(\frac{2\pi}{N}(u(a_i - a_j) + v(b_i - b_j)))$, zero interference signal exists until a classical birthday collision $R_i = R_j$ occurs at $\Omega(\sqrt{N})$ queries `[pcc:unverified]`.

---

## 4. Panel 3 — Exact 3-Way Algorithmic Hierarchy (`Shor` vs `Grover` vs `W = 16` Pollard $\rho$)

Across `12` small curves ($N \in [13, 199]$, `192` Pollard $\rho$ solves) and `14` ladder curves (`8..20b`, `112` Pollard $\rho$ solves), all **`304/304`** classical `W = 16` Pollard $\rho$ solves verified `[k_rec]G == Q`, and live exact statevector Grover matched $\sin^2((2t^*+1)\theta)$ to max error **`5.12e-11`** `[pcc:unverified]`.

### 4.1 Representative `8..20b` Ladder Rows & Overall OLS Exponents

| Bits | Prime Order `N` | Shor $E[\text{Q}]$ | Grover `t*` | Grover $P_{\text{hit}}$ | Grover $E[\text{Q}]$ | Pollard $\rho$ Mean Steps | Ratio `Rho / Grover` | `Rho / sqrt(N)` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `8b` | `233` | `1.00431` | `11` | `0.996044` | `11.04` | `27.62` | `2.50x` | `1.810` |
| `10b` | `877` | `1.00114` | `23` | `0.999725` | `23.01` | `86.12` | `3.74x` | `2.908` |
| `12b` | `3,109` | `1.00032` | `43` | `0.999892` | `43.00` | `100.75` | `2.34x` | `1.807` |
| `14b` | `10,453` | `1.00010` | `80` | `0.999984` | `80.00` | `164.00` | `2.05x` | `1.604` |
| `16b` | `41,579` | `1.00002` | `160` | `0.999988` | `160.00` | `398.75` | `2.49x` | `1.956` |
| `18b` | `258,697` | `1.00000` | `399` | `1.000000` | `399.00` | `1,286.12` | `3.22x` | `2.529` |
| `20b` | `1,008,779` | **`1.00000`** | `788` | `1.000000` | **`788.00`** | **`1,945.12`** | **`2.47x`** | `1.937` |

| Algorithm | `8..20b` Ladder OLS Slope `[95% CI]` (`n = 14`) | Ladder $R^2$ | Combined `26`-Curve OLS Slope `[95% CI]` (`n = 26`) | Combined $R^2$ `[pcc:unverified]` |
|---|---:|---:|---:|---:|
| **Shor `2D` `QFT` (`O(1)`)** | **`-0.0003`** `[-0.0005, -0.0001]` | `0.5151` | **`-0.0038`** `[-0.0056, -0.0019]` | `0.4298` |
| **Grover (`(pi/4) sqrt(N)`)** | **`0.5053`** `[0.5017, 0.5090]` | `0.9999` | **`0.5131`** `[0.5058, 0.5203]` | `0.9989` |
| **Classical `W = 16` Pollard $\rho$** | **`0.4994`** `[0.4567, 0.5421]` | `0.9819` | **`0.5011`** `[0.4811, 0.5211]` | `0.9911` |
| **Ratio `Pollard Rho / Grover`** | **`-0.0060`** `[-0.0483, +0.0363]` | `0.0078` | **`-0.0119`** `[-0.0325, +0.0086]` | `0.0566` |

- **Key Takeaway:** Quantum superposition and amplitude amplification alone (`Grover`) yield **zero asymptotic exponent gain** over classical $O(1)$-memory Pollard $\rho$ on prime-order $E(\mathbb{F}_p)$ (`0.505` vs `0.499`, flat `2.56x` constant factor), while Shor's exponential collapse (`0.00`) depends exclusively on global coherent algebraic phase interference that vanishes immediately under decoherence or classical sampling `[pcc:unverified]`.

---

## 5. Zero-Dependency Core Lean 4 Formalization (`112` Theorems, `0 sorry`)

File: `lean/ShorQftDecoherenceSignProblem.lean` (`leanprover/lean4:v4.34.1`, `7.80 s` build, `112` proved theorems, `0 sorry`, `0` custom axioms, `#print axioms` strictly within standard `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key certified theorem families:
- **Shor `2D` Dual-Line Orthogonality & Interference:** `shor_coset_bilinear_phase_int`, `shor_dual_line_phase_const_int`, `shor_dual_line_phase_const_nat`, `shor_coset_param_mem`, `shor_coset_a_unique`, `geomSum_one`, `one_sub_mul_geomSum`, `destructive_interference_root_of_unity`, `shor_qft_amplitude_dichotomy`, and bidirectional `shor_qft_amplitude_nonzero_iff_on_ridge` `[pcc:unverified]`.
- **Exact `k` Recovery & `O(1)` Queries:** `shor_recover_k_exact`, `shor_recover_k_unique`, `coprime_of_prime_lt`, `shor_expected_queries_le_two`, and `shor_expected_queries_antitone` `[pcc:unverified]`.
- **Fourier `L^1`-vs-`L^2` Saturation & Classical Sign-Problem Bounds:** `cauchy_schwarz_nat_list`, `qft_1d_l1_sq_eq_n_mul_l2_sq`, `qft_2d_l1_sq_eq_n2_mul_l2_sq`, `single_bin_mc_sample_lower_bound`, `birthday_u_stat_requires_sqrt_n`, and `birthday_below_sqrt_n_subhalf` `[pcc:unverified]`.
- **Global Linear & Per-Qubit Exponential Decoherence Cliffs:** `depol_ridge_decomp`, `depol_excess_visibility_linear`, `depol_classical_gamma_one`, `depol_gamma1_uniform_every_bin`, `depol_gamma1_key_independent` (exact zero mutual information at $\gamma = 1$), `depol_total_prob_conservation`, `exp_decay_strict_mono`, `exp_decay_below_any_threshold`, `perQubitDampProd_eq_pow_hamming`, `binomial_theorem_nat`, and `per_qubit_fourier_peak_exact` `[pcc:unverified]`.
- **3-Way Algorithmic Separation:** `grover_amplitude_linear_bound`, `grover_quarter_prob_requires_sqrt_n`, `pollard_rho_requires_sqrt_n`, `grover_vs_rho_constant_ratio`, and `shor_beats_grover_and_rho_arbitrarily` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `QFT_N` `1.000000` mass, `< 1e-20` off-ridge, `12/12` recovery; `QFT_{2^m}` `>= 4/pi^2` exact, `>= 80%` near-ridge, `12/12` recovery | `QFT_N` `1.000000000000` mass, `2.51e-33` off-ridge, `12/12` (`1.027` queries); `QFT_{2^m}` `>= 0.8152` rounded, `>= 0.8731` near-ridge, `12/12` (`1.142` queries) | **Confirmed** `[pcc:unverified]` |
| **P2** | Depolarizing visibility `= 1 - gamma` (`< 1e-10`); `gamma = 1` gives `1/N` uniform and `0.000000` bits MI | Max deviation `2.11e-15`; at `gamma = 1.0`, max TVD `0.000000` and max MI `0.000000` bits on `12/12` curves | **Confirmed** `[pcc:unverified]` |
| **P3** | Per-qubit parity coherence `= (1 - 2 p_z)^m`, live coset visibility decays exponentially in `m`, `0` at `p_z = 0.50` | Exact `(1 - 2 p_z)^m` parity decay; live `p_z = 0.10` log-slope `-0.1881` ($R^2 = 0.9493$ vs `-0.2231`); max `0.000000` at `p_z = 0.50` | **Confirmed** `[pcc:unverified]` |
| **P4** | `||U_QFT||_1/||U||_2 = sqrt(N)` (`0.5000`), single-bin MC slope `[0.85, 1.15]`, birthday U-stat slope `[0.42, 0.58]` | `L^1/L^2` exact `0.5000` (1D) / `1.0000` (2D); coset MC var ratio `1.0299`; single-bin slope `0.9600`; birthday U-stat slope `0.4564` | **Confirmed** `[pcc:unverified]` |
| **P5** | Statevector Grover err `< 1e-10`, slope `[0.48, 0.52]`; `304/304` rho solves slope `[0.46, 0.54]`, flat ratio; Shor `[-0.05, 0.02]` | Grover max err `5.12e-11`, ladder slope `0.5053`; `304/304` rho solves, ladder slope `0.4994` (`2.56x` ratio, slope `-0.0060`); Shor `-0.0003` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 65` theorems, `0 sorry`, standard axioms only | `7.80 s` build, `112` theorems, `0 sorry`, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSQD-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/ShorQftDecoherenceSignProblem.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0442Z-prime-shor-qft-decoherence-signproblem.json`, `benchmarks/20261225-prime-shor-qft-decoherence-signproblem/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave71a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
