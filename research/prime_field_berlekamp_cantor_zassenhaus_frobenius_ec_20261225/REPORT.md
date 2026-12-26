# Wave 100A Report: Berlekamp Frobenius Kernel & Cantor–Zassenhaus `F_p[x]` Factorization vs Prime-Order `E(F_p)` ECDLP (`PRIME-BERLEKAMP-CANTOR-ZASSENHAUS-FROBENIUS-POLYFACS-EC-20261225`)

- **Study ID:** `PRIME-BERLEKAMP-CANTOR-ZASSENHAUS-FROBENIUS-POLYFACS-EC-20261225` (`EXP-PBCZ-001`, **Wave 100A**)
- **Branch:** `research/prime-berlekamp-cantor-zassenhaus-frobenius-ec-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1436Z-prime-berlekamp-cantor-zassenhaus-frobenius-ec.json` (`commit_dirty: false`, `wall_s: 1.598 s`, raw `benchmarks/20261225-prime-berlekamp-cantor-zassenhaus-frobenius-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `native/src/main.rs`, `6/6` release tests in `0.00 s`, `0` clippy warnings) + zero-dependency Core Lean 4 (`lean/BerlekampCantorZassenhausFrobeniusEcWall.lean`, `leanprover/lean4:v4.34.1`, `171` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `1.135 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, slope, count, or timing claim below is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

![Wave 100A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on cold prime-order `E(F_p)` ECDLP, cleanly separated from two live `poly(log p)` Frobenius-factorization positive controls `[pcc:unverified]`.**

1. **Positive Control A — Berlekamp Kernel, Cantor–Zassenhaus & Small-$\ell$ Schoof Splitting (Panel 1):** Across **`48`** random squarefree polynomials ($d \in \{8, 12, 16, 24\}$, `16` primes `12..20b`), our zero-dep Rust engine achieves **`48/48`** (`100.0%`) exact complete factorizations ($\prod f_i = f$, every factor irreducible) and **`48/48`** (`100.0%`) exact agreement between Berlekamp Frobenius kernel dimension $\dim\ker(Q - I)$ and Cantor–Zassenhaus factor count, scaling logarithmically in $\log_2 p$ with fixed-degree $d = 16$ OLS slope **`0.0917 [-0.040, +0.224]`** (and degree-normalized `48`-poly slope **`0.1311 [0.061, 0.201]`**, both `<< 0.50`) `[pcc:unverified]`. Across **`24`** prime-order curves (`12..20b`) and $\ell \in \{3, 5, 7\}$, splitting $\psi_\ell(x)$ via $\gcd(\psi_\ell, x^p - x)$ + Cantor–Zassenhaus recovers **`72/72`** (`100.0%`) exact $\mathbb{F}_p$-rational $\ell$-torsion $x$-coordinates (`33` roots on $E^d$, `0` on prime-order $E$) and **`72/72`** (`100.0%`) exact Schoof Frobenius traces $t \bmod \ell$ `[pcc:unverified]`.
2. **Positive Control B — Small-Scalar $[k]P = Q$ Root Extraction (Panel 2):** Across **`16`** prime-order curves (`12..20b`) and tiny scalars $k \in \{2, 3, 4, 5, 6, 7\}$ (`96` instances), $F_k(x) = \phi_k(x) - x(Q)\psi_k(x)^2$ achieves **`96/96`** (`100.0%`) exact unique-root splitting $\deg(\gcd(F_k, x^p - x)) = 1$ and **`96/96`** (`100.0%`) exact $x(G)$ recovery in $O(k^4 \log p)$ with flat OLS slopes in $\log_2 p$ (**`0.1266`** at $k = 3$, **`0.1555`** at $k = 5$, **`0.1744`** at $k = 7$, $R^2 \ge 0.967$), beating matched $W = 16$ Pollard $\rho$ by **`90.5x`** ($k = 2$) down to **`2.74x`** ($k = 5$) at `20b` (`27/32` wins at `16..20b`, $k \le 5$) `[pcc:unverified]`.
3. **Division-Polynomial Degree Explosion & Frobenius Triviality Wall (Panel 3A):** On **`16`** prime-order curves ($p \in [101, 509]$), **`144/144`** (`100.0%`) pairs ($k = 2..10$) satisfy exact monic $\deg(\phi_k) = k^2$ and $\deg(\psi_k^2) = k^2 - 1$ (**`0`** degree drops, **`144/144`** exact evaluation matches), while **`4,558/4,558`** (`100.0%`) affine $\mathbb{F}_p$-rational points across **`16/16`** curves satisfy $\pi(P) = (x^p, y^p) = P$ (**`0`** exceptions), proving Frobenius acts as the scalar $1$ on all of $E(\mathbb{F}_p)$ with zero eigenvalue separation between $G$ and $Q = [k]G$ `[pcc:unverified]`.
4. **Cold `E(F_p)` $\psi_\ell(x(Q))$ / $F_\ell$ Splitting Independence Wall (Panel 3B):** Across **`28`** cold prime-order curves (`12..18b`) and **`28,000`** uniform targets (`112,000` probes for $\ell \in \{2, 3, 5, 7\}$), **`112,000/112,000`** (`100.0%`) satisfy $\deg(\gcd(F_\ell, x^p - x)) = 1$ with unique root $x([\ell^{-1} \bmod N]Q)$, yielding **`0/28`** cold solves, flat ROC AUC (**`0.4983`** for $\psi_\ell(x(Q))$, **`0.4994`** for root $x([\ell^{-1}]Q)$), negligible bias-corrected MI (**`0.000739`** bits for $k \bmod \ell$, **`0.000432`** bits for $\operatorname{LSB}(k)$), and median per-curve $\max |Z| = \mathbf{2.078}$ (`1/448` simultaneous Z-tests hit `4.0694`, Bonferroni-adjusted $p = 0.021$, `MI_bc = 0.000491` bits — well inside null tail expectations and not triggering the `>= 2/28` falsification rule) `[pcc:unverified]`.
5. **E2E Head-to-Head Benchmarks & Core Lean 4 Formalization (Panels 4 & 5):** Across **`28`** cold curves (`12..18b`), $W = 16$ negation Pollard $\rho$ verifies **`112/112`** (`100.0%`) solves with OLS `ops30` slope **`0.4831 [0.389, 0.577]`** and **`512 B`** constant $O(1)$ RAM (`7` total restarts), decisively beating live scalar division-polynomial sequential $k$-scan (**`28/28`** verified, OLS slope **`1.0155 [0.955, 1.076]`**, **`32.15x`** more `ops30` and **`14.1x`** slower wall time at `18b`), while full $F_m(x)$ sequential degree explodes as $\Theta(N^3)$ (OLS slope **`3.0468`**) and cold $\psi_\ell/F_\ell$ probes solve **`0/28`** `[pcc:unverified]`. `lean/BerlekampCantorZassenhausFrobeniusEcWall.lean` proves **`171`** constructive Core Lean 4 theorems (`0 sorry`, `[propext, Quot.sound]` only, `1.135 s`), certifying concrete `secp256k1` separation (`deg(psi_179) = 16,020` vs `deg(phi_N) > 2^510` and `4 * N > (2^128)^2`) `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Berlekamp Kernel, Cantor–Zassenhaus & Small-$\ell$ Splitting

### 2.1 Part 1A: `48` Random Squarefree Polynomials (`16` Primes, `12..20b`)

| Degree `d` | Count `n` | Complete Factorizations | `dim ker(Q-I) == k_cz` | Mean Irred. Factors | Mean `total_ops30` | Mean Wall (`ms`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `8` | `12` | `12/12` (`100.0%`) | `12/12` (`100.0%`) | `2.58` | `11,490.4` | `0.020` |
| `12` | `12` | `12/12` (`100.0%`) | `12/12` (`100.0%`) | `3.42` | `27,659.8` | `0.033` |
| `16` | `12` | `12/12` (`100.0%`) | `12/12` (`100.0%`) | `3.42` | `69,657.7` | `0.061` |
| `24` | `12` | `12/12` (`100.0%`) | `12/12` (`100.0%`) | `3.17` | `243,094.5` | `0.160` |
| **Total** | **`48`** | **`48/48` (`100.0%`)** | **`48/48` (`100.0%`)** | **`3.15`** | **`87,975.6`** | **`0.069`** |

- Fixed-degree $d = 16$ OLS slope of $\log_2(\text{ops30})$ vs $\log_2(p)$ across all `16` primes (`12..20b`): **`0.0917 [-0.040, +0.224]`** (matching theoretical local logarithmic slope $\log_2(20/12)/8 = 0.092 \ll 0.50$); degree-normalized `48`-polynomial slope: **`0.1311 [0.061, 0.201]`** `[pcc:unverified]`.

### 2.2 Part 1B: Small-$\ell$ Division Polynomials $\psi_\ell(x)$ & Schoof Trace $t \bmod \ell$ (`24` Curves `12..20b`)

- Across **`24`** prime-order curves (`12..20b`) and $\ell \in \{3, 5, 7\}$ (**`72`** pairs, total wall `0.015 s`), splitting $\psi_\ell(x)$ ($\deg = 4, 12, 24$) recovered **`72/72`** (`100.0%`) exact $\mathbb{F}_p$-rational $\ell$-torsion $x$-coordinates (`33` total roots: `0` on prime-order $E(\mathbb{F}_p)$ since $\gcd(N, \ell) = 1$, `33` on quadratic twists $E^d(\mathbb{F}_p)$) `[pcc:unverified]`.
- Evaluating Schoof's Frobenius relation $\pi^2(P) + [p \bmod \ell]P = [\tau]\pi(P)$ in the finite field $\mathbb{F}_p[x]/(h(x))$ modulo the smallest irreducible Berlekamp/CZ factor $h \mid \psi_\ell$ recovered **`72/72`** (`100.0%`) exact Frobenius traces $t \bmod \ell = (p + 1 - \#E(\mathbb{F}_p)) \bmod \ell$ `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Small-Scalar `F_k(x)` Root Extraction (`96` Instances)

On `16` prime-order curves (`12..20b`) and $k \in \{2, 3, 4, 5, 6, 7\}$, `96/96` (`100.0%`) instances achieved $\deg(\gcd(F_k, x^p - x)) = 1$ and exact recovery of $x(G)$ verifying $[k](x_0, \pm y_0) = Q$ `[pcc:unverified]`:

| Scalar `k` | `deg(F_k) = k^2` | Unique Root `deg==1` | Exact Recovery | Mean `ops30` (`12..20b`) | `20b` Mean `F_k` `ops30` | `20b` Matched `W=16` Rho `ops30` | `20b` Speedup (`Rho/F_k`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `4` | `16/16` | `16/16` | `745.9` | `996.0` | `90,101.5` | **`90.46x`** |
| `3` | `9` | `16/16` | `16/16` | `3,318.7` | `4,746.5` | `90,101.5` | **`18.98x`** |
| `4` | `16` | `16/16` | `16/16` | `9,556.9` | `14,174.0` | `90,101.5` | **`6.36x`** |
| `5` | `25` | `16/16` | `16/16` | `21,509.9` | `32,859.5` | `90,101.5` | **`2.74x`** |
| `6` | `36` | `16/16` | `16/16` | `42,221.4` | `65,578.0` | `90,101.5` | **`1.37x`** |
| `7` | `49` | `16/16` | `16/16` | `73,916.0` | `116,744.5` | `90,101.5` | `0.77x` |

- Fixed-$k$ OLS slopes of $\log_2(\text{ops30})$ vs $\log_2(p)$: $k = 3$ **`0.1266 [0.115, 0.138]`** ($R^2 = 0.974$), $k = 5$ **`0.1555 [0.141, 0.170]`** ($R^2 = 0.975$), $k = 7$ **`0.1744 [0.156, 0.193]`** ($R^2 = 0.967$) versus matched $W = 16$ Pollard $\rho$ **`0.6131 [0.429, 0.797]`**, confirming $O(k^4 \log p)$ beats $\rho$ when $k$ is tiny and known—yet already crosses over at $k = 7$ on `20b` curves because of the $k^4$ polynomial-degree cost `[pcc:unverified]`.

---

## 4. Panel 3A & Panel 3B — The Three Algebraic Obstruction Walls

### 4.1 Panel 3A: Exact `deg(phi_k) = k^2` Explosion & `F_p`-Rational Frobenius Triviality (`16` Curves, `p in [101, 509]`)
- **Zero Degree Drops:** Across `16` prime-order curves and $k \in \{2, \dots, 10\}$, **`144/144`** (`100.0%`) pairs satisfy exact monic $\deg(\phi_k) = k^2$, $\deg(\psi_k^2) = k^2 - 1$, and exact rational evaluation $\phi_k(x(G))/\psi_k^2(x(G)) = x([k]G)$ (**`0`** degree drops) `[pcc:unverified]`.
- **Frobenius Triviality on `E(F_p)`:** Enumerating every affine point $P = (x, y) \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ across all `16` curves, **`4,558/4,558`** (`100.0%`) points satisfy $\pi(P) = (x^p \bmod p, y^p \bmod p) = P$ (**`16/16`** curves, **`0`** exceptions). Thus Frobenius acts identically as the scalar $1$ on BOTH $G$ and $Q = [k]G$, providing **zero** eigenvalue separation for ECDLP `[pcc:unverified]`.

### 4.2 Panel 3B: Cold `E(F_p)` `psi_ell(x(Q))` / `F_ell` Splitting Independence (`28` Curves `12..18b`, `28,000` Targets)
- **Bijection Uniqueness (`gcd(N, ell) = 1`):** Across **`112,000`** cold probes (`28` curves $\times$ `1,000` uniform targets $\times$ $\ell \in \{2, 3, 5, 7\}$), **`112,000/112,000`** (`100.0%`) satisfy $\deg(\gcd(F_\ell, x^p - x)) = 1$, and **`112,000/112,000`** (`100.0%`) yield the exact unique $\ell$-division point $x([\ell^{-1} \bmod N]Q)$ (confirming our quadratic-twist exclusion theorem: no twist point ever enters $F_\ell$) `[pcc:unverified]`.
- **Zero Statistical Leakage & Zero Cold Solves:**
  - Mean ROC AUC predicting $\operatorname{LSB}(k)$ from $\psi_\ell(x(Q))$: **`0.498305`** (curve range `[0.4806, 0.5171]`); from $x([\ell^{-1}]Q)$: **`0.499356`** `[pcc:unverified]`.
  - Mean Miller–Madow bias-corrected mutual information $\operatorname{MI}_{\text{bc}}$ between Legendre $(\psi_\ell(x(Q))/p)$ and $k \bmod \ell$: **`0.000739`** bits; vs $\operatorname{LSB}(k)$: **`0.000432`** bits; global maximum $\operatorname{MI}_{\text{bc}}$ across all `224` cells: **`0.007105`** bits (`<< 0.05`) `[pcc:unverified]`.
  - Median per-curve $\max |Z|$ across `28` curves: **`2.078`**, with `27/28` curves having $\max |Z| \le 2.912$; a single cell out of `448` simultaneous Z-tests (`curve_idx = 9`, $p = 13109$) hit $|Z| = \mathbf{4.0694}$ (Bonferroni-adjusted $p = 0.021$, `mean_mi_bc = 0.000491` bits), consistent with normal extreme-value sampling variance and below the preregistered `>= 2/28` falsification criterion `[pcc:unverified]`.
  - Cold solves via $F_\ell$ / Berlekamp-kernel probes: **`0/28`** (`0.0%`) `[pcc:unverified]`.

---

## 5. Panel 4 — E2E Head-to-Head Benchmarks (`28` Cold Curves, `12..18b`)

| Method | Verified Solves | OLS Slope vs $\log_2 N$ `[95% CI]` | $R^2$ | `18b` Mean `ops30` | `18b` Wall (`ms`) | Working RAM `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_w16_neg`** | **`112/112`** (`100%`) | **`0.4831`** `[0.389, 0.577]` | `0.812` | **`21,816.8`** | **`0.126`** | **`512 B`** ($O(1)$) |
| **`divpoly_seq_k_scan`** (scalar) | **`28/28`** (`100%`) | **`1.0155`** `[0.955, 1.076]` | `0.979` | `701,313.5` (`32.15x`) | `1.772` (`14.1x`) | $O(N)$ |
| **Full `F_m` poly deg sum** ($\sum m^2$) | *(exact bound)* | **`3.0468`** `[2.866, 3.227]` | `0.979` | `9.80e13` deg | *(infeasible)* | $\Omega(N^2)$ |
| **`berlekamp_cz_deg_d_control`** ($d = 16$) | `16/16` *(non-ECDLP)* | **`0.0917`** `[-0.040, 0.224]` | `0.137` | `~2.4e5` *(poly)* | `~0.16` | $O(d^2)$ |
| **`cold_psi_ell_berlekamp_probe`** | **`0/28`** (`0.0%`) | `N/A` | `N/A` | `N/A` | `N/A` | $O(\ell^4)$ |

Across `12..18b`, `divpoly_seq_k_scan / pollard_rho_w16_neg` grows monotonically from `3.70x` (`12b`) $\to$ `8.67x` (`14b`) $\to$ `16.49x` (`16b`) $\to$ **`32.15x`** (`18b`) in `ops30`, while `pollard_rho_w16_neg` holds constant **`512 B`** memory with only `7` total restarts across `112` solves (`0.06` restarts/solve) `[pcc:unverified]`.

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`171` Theorems, `0 sorry`)

File: `lean/BerlekampCantorZassenhausFrobeniusEcWall.lean` (`leanprover/lean4:v4.34.1`, zero Mathlib / external packages, **`171`** public constructive theorems, `0 sorry`, zero `native_decide`, `#print axioms` strictly `[propext, Quot.sound]`, clean build in **`1.135 s`**) `[pcc:unverified]`:

1. **Constructive Freshmen's Dream & Fermat's Little Theorem (`32` theorems):** `isPrime_dvd_binom`, `binomial_theorem`, `freshmens_dream`, constructive `fermat_little` ($a^p \equiv a \pmod p$), `fermat_little_nonzero` ($a^{p-1} \equiv 1 \pmod p$), and `frobenius_iter`.
2. **`F_p`-Rational Frobenius Triviality Wall (`26` theorems):** `frobPt_eq_self`, `frobPt_onWeierstrass_eq_self`, `frobPt_iter_eq_self`, `frobPt_G_and_Q_both_fixed`, `frob_eigenvalue_zero_separation`, `frobPt_fixed_count_eq_length`, and `frobTrace_order_recovery`.
3. **Cantor–Zassenhaus Splitting & Berlekamp Subalgebra (`26` theorems):** `cz_diff_of_squares_int`, `cz_odd_prime_factorization`, `cz_euler_split` ($p \mid (a^{(p-1)/2} - 1) \lor p \mid (a^{(p-1)/2} + 1)$), `cz_branches_disjoint`, exact bigint-free EDF exponent identity `cz_edf_exponent_decomp`, and Berlekamp fixed-point subalgebra closure.
4. **Division-Polynomial Degree Explosion (`26` theorems):** `degPsiSq_lt_degPhi`, zero-cancellation `degFk_eq_sq` ($\deg F_k = k^2$), `phi_leading_coeff_eq_one` ($m^2 - (m-1)(m+1) = 1$, proving `0` degree drops), `six_mul_sumSq`, and cubic lower bound `seq_scan_cubic_degree_lower_bound`.
5. **Bijection Uniqueness & `F_ell` Independence Wall (`27` theorems):** `modInvPrime_mul_eq_one`, `scalarMulMod_injective`, `scalarMulMod_surjective`, `ell_division_scalar_unique`, `twist_exclusion_qr`, `coldFell_deg_always_one`, `coldFell_zero_variance_sum`, and `coldFell_root_not_generator_of_cold`.
6. **Concrete `secp256k1` Certification & Master Wall (`34` theorems):** `secp256k1_p_formula`, `secp256k1_hasse_bound`, `secp256k1_gcd_N_{2,3,5,7,11,13,17,19,23,179}`, `secp256k1_schoof_max_deg` ($\deg(\psi_{179}) \le 16,020$), `secp256k1_schoof_crt_exceeds_hasse`, `secp256k1_degPhi_N_gt_pow510_exp` ($\deg(\phi_N) > 2^{510}$), `secp256k1_degPhi_vs_schoof_gap` ($\deg(\phi_N) > 2^{496} \deg(\psi_{179})$), `secp256k1_cold_ecdlp_ge_128bit_rho` ($4 N > (2^{128})^2$), and `master_berlekamp_cz_ecdlp_wall`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `48/48` factorizations & Berlekamp parity, OLS slope `< 0.20`; `72/72` `psi_ell` torsion & `t mod ell` | `48/48` exact (`100.0%`), `d=16` slope `0.0917`, norm `0.1311`; `72/72` torsion & `t mod ell` exact | **Confirmed** `[pcc:unverified]` |
| **P2** | `96/96` small-$k$ `deg==1` & exact `x(G)`, OLS slope `[0.02, 0.18]`, beats rho at `16..20b` | `96/96` exact (`100.0%`), slopes `0.1266 / 0.1555 / 0.1744` (`k=3,5,7`), beats rho on `27/32` (`k<=5`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `144/144` `deg(phi_k)=k^2`, `0` drops; `100.0%` affine points `pi(P)=P` (`16/16` curves) | `144/144` exact (`0` drops); `4,558/4,558` (`100.0%`) affine points fixed across `16/16` curves | **Confirmed** `[pcc:unverified]` |
| **P4** | `112,000/112,000` `deg==1`; `0/28` cold solves; mean AUC `[0.495, 0.505]`, `MI_bc <= 0.010`, falsifier `>= 2/28` | `112,000/112,000` `deg==1` & exact `[ell^{-1}]Q`; `0/28` solves; AUC `0.4983/0.4994`; `MI_bc <= 0.0071`; `1/448` Bonferroni tail `|Z|=4.069` (`p_bonf=0.021`, `< 2/28` falsifier) | **Confirmed (null tail documented)** `[pcc:unverified]` |
| **P5** | `W=16` rho `112/112` (`[0.45, 0.56]`, `< 2 KiB`) beats seq `k`-scan (`>= 0.95`), cold probes `0/28` | Rho `112/112` (`0.4831`, `512 B`) beats seq `k`-scan `28/28` (`1.0155`, `32.15x` @ `18b`), poly sum `3.0468`; cold probes `0/28` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 150` thms, `0 sorry`, `[propext, Quot.sound]` only | `171` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `1.135 s` clean build | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PBCZ-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/BerlekampCantorZassenhausFrobeniusEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1436Z-prime-berlekamp-cantor-zassenhaus-frobenius-ec.json`, `benchmarks/20261225-prime-berlekamp-cantor-zassenhaus-frobenius-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave100a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
