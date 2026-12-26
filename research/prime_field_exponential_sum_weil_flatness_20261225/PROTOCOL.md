# Protocol: Character Sums, Kohel–Shparlinski / Bombieri–Weil Square-Root Cancellation, Spectral `L_2` Flatness of `x([k]G)`, and Spectral Detection Collapse on Cold Prime-Order `E(F_p)` (`PRIME-EXPONENTIAL-SUM-KLOOSTERMAN-GAUSS-WEIL-BOUND-20261225`)

- **Study ID:** `PRIME-EXPONENTIAL-SUM-KLOOSTERMAN-GAUSS-WEIL-BOUND-20261225`
- **Expspec ID:** `EXP-PKSW-001`
- **Branch:** `research/prime-exponential-sum-weil-flatness-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, threshold, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, `>= 105` public theorems), public synthetic primes and prime-order / composite-order curves only.

## 1. Research Questions

We test whether discrete Fourier analysis (over $\mathbb{Z}/N\mathbb{Z}$ or $\mathbb{Z}/p\mathbb{Z}$), Walsh–Hadamard transforms, or additive/multiplicative character-sum correlations (Gauss, Kloosterman, Legendre) expose any macroscopic spectral peak on cold prime-order elliptic-curve sequences $k \mapsto x([k]G)$ — or whether Kohel–Shparlinski / Bombieri–Weil square-root cancellation ($\max_c |S(a, c)| = O(\sqrt{N \log N})$) enforces exact Parseval $L_2$ flatness that drives sub-$\sqrt{N}$ spectral estimators to zero SNR and forces $\Omega(N)$ query complexity ($\gg \Omega(\sqrt{N})$):

- **Q1 (Positive Control A — Exact Gauss Sums, Kloosterman Weil Bound, & `F_p^+` Dirac Spike):** Do our zero-dependency Rust character-sum and Bluestein FFT engines verify `24/24` exact quadratic Gauss sum magnitudes $|G(p)|^2 = p$ (`< 1e-9` error), `2,400/2,400` exact Kloosterman Weil–Estermann bounds $|\operatorname{Kl}(a, b; p)| \le 2\sqrt{p}$ (`0` violations) matching the Sato–Tate semicircular law, and `20/20` exact $\mathbb{F}_p^+$ additive DLP Dirac spikes (`|F|/p = 1.0000`, `peak/sqrt(p) = sqrt(p) > 30 sigma`, `20/20` exact `k` recovery) `[pcc:unverified]`?
- **Q2 (Positive Control B — Composite-Order Subgroup `d | #E(F_p)` Periodic Fourier Spikes):** On `16` composite-order curves (`10b..14b`, `d | #E` with `d in {3, 5, 7, 11}`), does the exact $\mathbb{Z}/\#E\mathbb{Z}$ DFT of the $d$-periodic subgroup projection and coset indicator produce `16/16` macroscopic harmonic spikes at $c = j \cdot (\#E / d)$ (`> 15 sigma` above flat Rayleigh null), recovering $k \bmod d$ exactly (`16/16`, `AUC = 1.0000`) `[pcc:unverified]`?
- **Q3 (Core Cold Prime-Order `E(F_p)` Spectral Audit — Kohel–Shparlinski Cancellation, Parseval Flatness, & Sub-Sampled SNR Collapse):**
  - **3A (`16` cold prime-order curves `9b..12b`, `N in [500, 4100]`):** Does exhaustive exact $\mathbb{Z}/N\mathbb{Z}$ DFT of mixed exponential sums $S(a, c) = \sum_{k=1}^{N-1} e_p(a \cdot x([k]G)) e_N(c k)$ and multiplicative Legendre sums $L(c) = \sum_{k=1}^{N-1} (x([k]G)/p) e_N(c k)$ verify `100.0%` exact Parseval identity $\sum_{c=0}^{N-1} |S(a, c)|^2 = N(N-1)$ (`< 1e-7` relative error), keep $\max_c |S(a, c)|/\sqrt{N}$ tightly inside `[2.0, 4.5]` (matching Rayleigh/Gumbel extreme value $\sqrt{\ln N}$), and drive normalized peaks $\max_c |S|/N$ down with OLS slope `~ -0.50` in $\log_2 N$ (`0` macroscopic spikes) `[pcc:unverified]`?
  - **3B (`28` cold prime-order curves `12b..18b`, `1,000` targets/curve = `28,000` targets):** Do Legendre symbol $(x(Q)/p)$, Kloosterman observable $\cos(2\pi(x(Q)+x(Q)^{-1})/p)$, Walsh parity of $x(Q)$, and $M = 128$-sample Monte-Carlo Fourier correlators all yield `AUC in [0.493, 0.507]`, bias-corrected mutual information `MI_bc <= 0.0002` bits against `k` parity / MSB / `k mod 3`, and empirical sub-sampled estimator variance `~ 1/M >> (C / sqrt(N))^2` (`SNR -> 0` at slope `-1.0` in $\log_2 N$) `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks on `28` Cold Curves `12b..18b`, `100%` Verified `[k_rec]G == Q`):** How do `additive_fp_fourier_control` (`20/20`), `composite_subgroup_fft_control` (`16/16`), `pollard_rho_w16_neg` (`28 x 4 = 112` solves), `character_partition_rho_w16` (`112` solves), and `spectral_correlator_scan` (`28` solves) compare head-to-head in exact `fmul`, `ops30`, wall time, memory, and OLS scaling exponents `[pcc:unverified]`?
- **Q5 (Machine-Checked Zero-Dependency Lean 4 Formalization):** Can we certify finite-group / Walsh–Hadamard character orthogonality, exact Parseval/Plancherel identity, Pigeonhole $L_\infty$ flat-spectrum energy & $\Omega(N)$ sample-complexity lower bound ($\gg \Omega(\sqrt{N})$), bijective permutation $L_2$ energy conservation, and Kloosterman symmetry & scaling involution invariance in zero-dependency core Lean 4 (`v4.34.1`, `>= 105` public theorems, `0 sorry`, `< 15 s` build) `[pcc:unverified]`?

## 2. Panel 1 — Positive Control A (Gauss Sums, Kloosterman Weil Bound, & `F_p^+` Dirac Spike)

### 2.1 Exact Quadratic Gauss Sums (`24` Odd Primes `p in [11, 257]`)
Evaluate $G(p) = \sum_{x=1}^{p-1} (x/p)\, e_p(x)$ on `24` odd primes listed in `SEEDS.json`:
`[11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 131, 257]`.
Verify `24/24` (`100.0%`) exact identity $\big||G(p)|^2 - p\big| < 10^{-9}$ and exact sign/phase alignment ($\operatorname{Im} G(p) = 0$ for $p \equiv 1 \pmod 4$, $\operatorname{Re} G(p) = 0$ for $p \equiv 3 \pmod 4$).

### 2.2 Exact Kloosterman Sums (`2,400` Triples `(a, b, p)`)
Across the same `24` odd primes, deterministically sample `100` pairs $(a, b) \in \mathbb{F}_p^* \times \mathbb{F}_p^*$ per prime (`2,400` total triples) from `SEEDS.json` (`panel1_kloosterman`). Compute $\operatorname{Kl}(a, b; p) = \sum_{x=1}^{p-1} e_p(a x + b x^{-1})$:
- Verify `2,400/2,400` (`100.0%`) Weil–Estermann bound $|\operatorname{Kl}(a, b; p)| \le 2\sqrt{p}$ (`0` violations) and real-valuedness ($|\operatorname{Im}\operatorname{Kl}| < 10^{-9}$).
- Compute normalized values $t = \operatorname{Kl}(a, b; p) / (2\sqrt{p}) \in [-1, 1]$ and verify Sato–Tate semicircular moments ($\mathbb{E}[t] \approx 0$, $\mathbb{E}[t^2] \approx 0.25$, $\mathbb{E}[t^4] \approx 0.125$) and 10-bin semicircular distribution fit.
- Verify exact Kloosterman symmetry $\operatorname{Kl}(a, b; p) = \operatorname{Kl}(b, a; p)$ and scaling invariance $\operatorname{Kl}(a c, b c^{-1}; p) = \operatorname{Kl}(a, b; p)$.

### 2.3 Exact `F_p^+` Additive Fourier Dirac Spike (`20` Instances `10b..14b`)
Deterministically sample `20` primes across `[10, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14]`, each with generator $g \in \mathbb{F}_p^*$ and secret $k \in [2, p-2]$, target $Q = k \cdot g \bmod p$.
Compute the exact length-$p$ DFT of $v_j = e_p(j \cdot g)$ via exact Bluestein FFT (cross-checked against direct $O(p^2)$ DFT in unit tests):
- Verify `20/20` exact normalized Dirac peak $|F(c^*)| / p = 1.0000$ (`< 1e-9` error), `peak / sqrt(p) = sqrt(p) > 30 sigma` on all `20/20` instances, and exact single-peak recovery $k_{\text{rec}} = Q \cdot (c^*)^{-1} \bmod p$ satisfying $k_{\text{rec}} \cdot g \equiv Q \pmod p$ (`20/20`).

## 3. Panel 2 — Positive Control B (Composite-Order Subgroup `d | #E(F_p)` Periodic Fourier Spikes)

Deterministically sample `16` cyclic composite-order curves $E(\mathbb{F}_p)$ (`10b..14b`, `4` curves for each prime subgroup factor $d \in \{3, 5, 7, 11\}$, order $N = d \cdot r$ with $r$ prime, $\gcd(d, r) = 1$, and $N / d \ge 256$), generator $G$ of exact order $N$, and secret target $Q = [k]G$.
Compute exact $\mathbb{Z}/N\mathbb{Z}$ DFT (via exact Bluestein FFT) of:
1. The $d$-periodic subgroup $x$-coordinate additive character $f_x(k) = e_p(x([r][k]G))$ (with $f_x(k) = 1$ at $\mathcal{O}$), verifying non-DC macroscopic spikes exclusively at harmonics $c = j \cdot (N / d)$ (`> 15 sigma` above flat Rayleigh null on `16/16` curves).
2. The scalar-blind $d$-coset indicator $g_Q(k) = \mathbf{1}_{[r][k]G = [r]Q}$, verifying exact harmonic magnitude $r = N/d$ at $c = N/d$ (`> 15 sigma`) and exact phase recovery $k_{\text{rec}} \bmod d = \operatorname{round}\!\big(\frac{-d}{2\pi}\arg F_{g_Q}(N/d)\big) \bmod d$ (`16/16` exact).
3. Across `200` random targets per curve (`3,200` targets), verify exact coset-discrimination `AUC = 1.0000` on `16/16` curves.

## 4. Panel 3 — Core Cold Prime-Order `E(F_p)` Spectral Audit

### 4.1 Subpanel 3A — Full-Group Exact Character-Sum Audit (`16` Cold Curves `9b..12b`, `N in [500, 4100]`)
Deterministically sample `16` cold prime-order non-anomalous ($N \ne p$, $j \notin \{0, 1728\}$) curves (`4` per bit-length `9, 10, 11, 12`).
Using exact Bluestein FFT over all $N$ frequencies (cross-checked against direct $O(N \cdot K)$ DFT over $K = 256$ frequencies to `< 1e-10`), evaluate for `4` multipliers $a \in \mathbb{F}_p^*$ per curve (`64` additive spectra) and the multiplicative Legendre sum (`16` Legendre spectra):
- $S(a, c) = \sum_{k=1}^{N-1} e_p(a \cdot x([k]G))\, e_N(c k)$ for all $c \in \{0, \dots, N-1\}$,
- $L(c) = \sum_{k=1}^{N-1} (x([k]G)/p)\, e_N(c k)$ for all $c \in \{0, \dots, N-1\}$.
Verify:
- `100.0%` exact Parseval identity $\sum_{c=0}^{N-1} |S(a, c)|^2 = N(N-1)$ (`< 1e-7` relative error on all `64/64` spectra),
- Exact Kohel–Shparlinski square-root cancellation: $\max_c |S(a, c)| / \sqrt{N}$ stays tightly in `[2.0, 4.5]` (matching Rayleigh/Gumbel $\sqrt{\ln N}$),
- Normalized peak $\max_c |S|/N$ decays with OLS log-log slope `~ -0.50` in $\log_2 N$ (`0` macroscopic spikes above $5\sqrt{N}$).

### 4.2 Subpanel 3B — Sub-Sampled `M`-Query Spectral Estimator & `MI_bc` Audit (`28` Cold Curves `12b..18b`, `28,000` Targets)
Deterministically sample `28` cold prime-order non-anomalous curves (`4` per bit-length `12, 13, 14, 15, 16, 17, 18`), `1,000` scalar-blind targets $Q = [k]G$ per curve (`28,000` total targets). Evaluate `4` scalar-blind observables per target:
1. Legendre symbol $\chi_2(x(Q)) = (x(Q)/p)$,
2. Kloosterman observable $\kappa(Q) = \cos(2\pi (x(Q) + x(Q)^{-1} \bmod p) / p)$,
3. Walsh parity $(-1)^{\operatorname{popcount}(x(Q))}$,
4. $M = 128$-sample Monte-Carlo Fourier correlator $\hat{C}_M(Q; c) = \frac{1}{M}\sum_{m=1}^{M} e_p(x(Q + [s_m]G)) e_N(c s_m)$ (real part and squared magnitude).
Evaluate ROC-AUC and Miller–Madow bias-corrected mutual information `MI_bc` (bits) against `k_parity` ($k \bmod 2$), `k_msb` ($k \ge N/2$), and `k_mod3` ($k \bmod 3$), plus empirical variance $\operatorname{Var}(\hat{C}_M) \approx 1/M$ vs theoretical signal power $1/N$ and SNR decay slope in $\log_2 N$.

## 5. Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b`)

Using a shared counted $\mathbb{F}_p$ arithmetic model (`fmul`, `finv`, `ops30 = fmul + 30 * finv`, `wall_ms`, `peak_bytes`), compare `5` live solvers (`[pcc:unverified]`):
1. `additive_fp_fourier_control` (`20/20` `F_p^+` instances, exact single-peak recovery) `[pcc:unverified]`,
2. `composite_subgroup_fft_control` (`16/16` composite curves, exact `k mod d` recovery) `[pcc:unverified]`,
3. `pollard_rho_w16_neg` (`28` cold curves $\times$ `4` seeds = `112` solves, 2-cycle-free `W = 16` `<-1>`-quotient Brent rho, `O(1)` RAM) `[pcc:unverified]`,
4. `character_partition_rho_w16` (`112` solves on identical `(E, G, Q)` targets using Legendre `(x/p)` + Kloosterman `x + x^{-1}` sign in the `W = 16` `<-1>` partition) `[pcc:unverified]`,
5. `spectral_correlator_scan` (`28` cold curves, exact full-domain matched-filter correlator scan over $k \in \{1, \dots, (N-1)/2\}$, `28/28` exact `[k_rec]G == Q`) `[pcc:unverified]`.
Fit OLS log-log slopes with `95%` CIs on `fmul`, `ops30`, and steps across `12b..18b`.

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization

- File: `lean/ExponentialSumWeilFlatness.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `>= 105` public theorems, `0 sorry`, `< 15 s` build, standard axioms only).
- Targets machine-checked proofs of: (1) inductive Walsh–Hadamard orthogonality `<w_a, w_b> = 2^m * delta_{ab}`, exact Parseval/Plancherel identity, involution, and Dirac spike; (2) finite-sum character cancellation and `d`-periodic subgroup harmonic factorization; (3) Pigeonhole `L_inf` flat-spectrum energy bound, delocalized support lower bound, and `M >= N / C` (`Omega(N)`) sample-complexity lower bound strictly worse than `O(sqrt(N))` Pollard rho; (4) general finite bijection sum & `L_2` / Parseval energy conservation; (5) Kloosterman symmetry `Kl(a, b) = Kl(b, a)`, scaling involution invariance `Kl(a c, b c^{-1}) = Kl(a, b)`, and quadratic-character orthogonality `[pcc:unverified]`.

## 7. Invalidating & Censoring Conditions
- Any Panel 1 Gauss sum error `>= 1e-9`, any Kloosterman Weil bound violation, or any `F_p^+` recovery failure invalidates Panel 1.
- Any Panel 2 subgroup harmonic recovery failure (`!= 16/16`) or `AUC < 1.0` invalidates Panel 2.
- Any Bluestein FFT vs direct DFT discrepancy `>= 1e-8` or Parseval relative error `>= 1e-7` invalidates Panel 3A.
- Any Panel 4 solver failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
