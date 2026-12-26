# Protocol: Prime-Field `E(F_p)` Sparse-Fourier / Prony / Compressed-Sensing Shift-Detection & Exact `M = Theta(sqrt(N))` Overlap Phase-Transition Barrier

- **Study ID:** `PRIME-SPARSE-FFT-SHIFT-COLLISION-20261225`
- **Experiment Spec:** `EXP-PSFS-001` (`EXP-PSFS-001.yaml`, identical to `experiment.yaml`)
- **Branch:** `research/prime-sparse-fft-shift-collision-20261225`
- **Frozen Seed Manifest:** `SEEDS.json` (immutable after Commit 1)
- **PCC Hygiene:** Every empirical quantity, ratio, exponent, Z-score, and finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Question & Signal-Processing Formulation

On a prime-order elliptic curve $E(\mathbb{F}_p)$ of prime order $N = \#E(\mathbb{F}_p)$ with generator $P$ and target $Q = [k]P$ ($k \in \{1, \dots, N-1\}$), define the centered normalized coordinate signal on $\mathbb{Z}/N\mathbb{Z}$:
$$a_i = \begin{cases} 0 & i \equiv 0 \pmod N \\ \dfrac{x([i]P) - p/2}{p} & i \not\equiv 0 \pmod N \end{cases}$$
The shifted target trajectory and multiplicative target trajectory satisfy two exact deterministic signal identities:
1. **Cyclic Shift:** $c_i = \tilde{x}(Q + [i]P) = a_{(i + k) \bmod N}$ is an exact cyclic shift of $a$ by the secret discrete logarithm $k$.
2. **Multiplicative Dilation:** $b_i = \tilde{x}([i]Q) = a_{(k \cdot i) \bmod N}$ is an exact multiplicative dilation of $a$ by $k \in (\mathbb{Z}/N\mathbb{Z})^\times$.
3. **Negation Evenness:** Since $x([-i]P) = x([i]P)$, $a_{N-i} = a_i$ for all $1 \le i \le N-1$, forcing the exact $N$-point DFT $\hat{a}(\omega) = \sum_{j=0}^{N-1} a_j e^{-2\pi i j \omega / N}$ to be **purely real** ($\operatorname{Im}(\hat{a}(\omega)) = 0$).

In classical signal processing and compressed sensing, cyclic shift recovery between two $N$-periodic signals $a$ and $c_i = a_{(i+k)\bmod N}$ does **not** always require $\Omega(\sqrt{N})$ samples: if $a$ is $s$-sparse in the Fourier domain (or satisfies a rank-$r$ linear recurrence), Prony / ESPRIT / Hankel SVD recovers $k \bmod N$ from $M = O(s) \ll \sqrt{N}$ samples in $O(s^3 + s\log N)$ time. This study rigorously tests whether any sub-Nyquist sparse-Fourier, Prony/Hankel SVD, or aliased cross-correlation detector can recover $k$ from $M \ll \sqrt{N}$ samples of prime-order $E(\mathbb{F}_p)$, and characterizes the exact $M = \Theta(\sqrt{N})$ overlap phase-transition barrier both empirically and in machine-checked core Lean 4.

## 2. Four-Panel Experimental Architecture

All empirical panels are executed by a single zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, zero external crates, compiled with `--release`, unit tests `< 2 s`, end-to-end benchrec `< 20 s`).

### Panel 1 — Positive Controls (Sub-Nyquist `O(s)` & Anomalous `O(1)` Shift Recovery)
- **Control 1A (`s`-Sparse Trigonometric / Bandlimited Signals on $\mathbb{Z}/N\mathbb{Z}$):**
  - `24` prime moduli $N$ spanning `10..16` bits (`panel1a_prime_bits` in `SEEDS.json`) $\times$ `4` sparsity levels $s \in \{1, 2, 4, 8\}$ = **`96` instances**.
  - Each instance generates an exact $s$-sparse Fourier signal $a_j = \sum_{m=1}^s \alpha_m e^{2\pi i \omega_m j / N}$ (with separated active frequencies $\omega_m \in \{1, \dots, N-1\}$ satisfying the standard Prony separation condition $\min_{m \ne l} d_{\mathbb{Z}/N}(\omega_m, \omega_l) \ge \max(1, \lfloor N / (4s) \rfloor)$, complex amplitudes $|\alpha_m| \in [0.5, 1.5]$) and shifted signal $c_j = a_{(j+k)\bmod N}$ for uniform secret $k \in \{1, \dots, N-1\}$.
  - Using ONLY $M = 4s \ll \sqrt{N}$ consecutive samples of $a$ and $c$:
    1. Build the $L \times L$ Hankel matrix $H_{u,v} = a_{u+v}$ ($L = 2s$) and compute exact Hermitian SVD via Jacobi eigendecomposition of $H^* H$; verify exact numerical rank $r = s$ ($\sigma_s / \sigma_1 > 10^{-3}$ and $\sigma_{s+1} / \sigma_1 < 10^{-10}$).
    2. Extract the annihilating Prony polynomial of degree $s$ from the $(s+1)$-th right singular vector of the $(2s) \times (s+1)$ Hankel matrix and find all $s$ roots $z_m = e^{2\pi i \omega_m / N}$ via Aberth–Ehrlich iteration to recover exact integer frequencies $\omega_m$.
    3. Solve the $M \times s$ Vandermonde least-squares systems for amplitudes $\alpha_m$ and shifted amplitudes $\beta_m = \alpha_m e^{2\pi i \omega_m k / N}$, extract $r_m = \operatorname{round}(\frac{N}{2\pi}\arg(\beta_m/\alpha_m)) \bmod N$, invert $k_m = r_m \omega_m^{-1} \bmod N$, check $s$-way consensus, and verify exact $k_{\text{rec}} == k$.
- **Control 1B (Anomalous Curve `#E(F_p) = p` Smart $p$-adic Lift):**
  - `48` anomalous prime-order curves $E(\mathbb{F}_p)$ with $\#E(\mathbb{F}_p) = p$ spanning `12..22` bits (`panel1b_anomalous_bits`), constructed deterministically via class-number-1 CM discriminants $D \in \{7, 11, 19, 43, 67, 163\}$ with $4p = D v^2 + 1$ and twist selection verifying $[p]P = \mathcal{O}$ and $[1]P \ne \mathcal{O}$.
  - Compute the exact Smart (1999) $p$-adic elliptic logarithm $\phi_E([i]P) \equiv i \cdot c \pmod p$ in $\mathbb{Z}/p^2\mathbb{Z}$ (`u128` arithmetic).
  - Verify exact rank-2 linear recurrence ($\Delta^2 u_i = u_{i+2} - 2 u_{i+1} + u_i \equiv 0 \pmod p$ for $i = 0, \dots, 61$) and recover $k_{\text{rec}} = (v_0 - u_0)(u_1 - u_0)^{-1} \bmod p$ from **`M = 2` samples** ($u_0, u_1$ and $v_0, v_1$) in $O(1)$ time, verifying `[k_rec]P == Q` on **`48/48` (`100.0%`)** curves.

### Panel 2 — Exact Full `N`-Point Bluestein Chirp-Z DFT Spectral Flatness & Prony/Hankel SVD Audit (`24` Curves `9..14b`)
- `24` strictly non-anomalous ordinary prime-order curves $E(\mathbb{F}_p)$ ($N = \#E(\mathbb{F}_p)$ prime, $N \ne p$, $j \notin \{0, 1728\}$), `4` curves per bit-length `9, 10, 11, 12, 13, 14` (`panel2_curve_bits`).
- **Exact Zero-Dep Bluestein Chirp-Z `O(N log N)` DFT** (for prime $N$):
  - Verified against naive $O(N^2)$ DFT on unit-test primes (`max abs err < 1e-10`), and verified on all `24/24` curves via Parseval's identity ($\frac{1}{N}\sum |\hat{a}|^2 = \sum a_j^2$, error $< 10^{-10}$) and even-symmetry reality ($\max_\omega |\operatorname{Im}(\hat{a}(\omega))| < 10^{-9}$).
- **Matched Null Ensembles (`16` draws per curve each):**
  - `neg_sym_null`: random permutation of the $(N-1)/2$ negation pairs $\{a_j, a_{N-j}\}$ (preserving the exact value multiset AND $a_{N-i} = a_i$, giving purely real Gaussian spectrum $\hat{a}(\omega)$ with theoretical $\chi_1^2$ Wiener Spectral Flatness $e^{-\gamma - \ln 2} \approx 0.28073$).
  - `random_perm_null`: random permutation of $\{a_1, \dots, a_{N-1}\}$ breaking negation symmetry (complex circular Gaussian spectrum with theoretical exponential/Rayleigh Wiener Spectral Flatness $e^{-\gamma} \approx 0.56146$).
- **Measured Diagnostics (AC bins $\omega \in \{1, \dots, N-1\}$):**
  1. **Wiener Spectral Flatness** $\text{SF} = \exp(\text{mean}\ln |\hat{a}(\omega)|^2) / \text{mean}(|\hat{a}(\omega)|^2)$ + per-curve and pooled Z-scores vs `neg_sym_null` (and separation from `random_perm_null`).
  2. **PAPR** $\max_{\omega \ge 1} |\hat{a}(\omega)|^2 / \text{mean}_{\omega \ge 1} |\hat{a}(\omega)|^2$ (vs $N / s$ on Control 1A).
  3. **Top-$K$ Spectral Energy Concentration** $E_{\text{top}}(K) / E_{\text{total}}$ for $K \in \{1, 4, 16, \lfloor\sqrt{N}\rfloor\}$, with log-log OLS slope of $E_{\text{top}}(\lfloor\sqrt{N}\rfloor) / E_{\text{total}}$ vs $N$.
  4. **Exact Cyclic Autocorrelation Peak** $\max_{\tau \ne 0} |R_{aa}(\tau)| / R_{aa}(0)$ computed via inverse Bluestein DFT of $|\hat{a}(\omega)|^2$, with Z-score vs `neg_sym_null`.
  5. **Exact Prony / Hankel Matrix SVD** ($r \times r$ symmetric Hankel $H_{u,v} = a_{(1+u+v)\bmod N}$ for $r \in \{16, 32, 64\}$ via exact Jacobi eigendecomposition): effective rank (count of $\sigma_i / \sigma_1 > 10^{-3}$), $\sigma_{\min} / \sigma_{\max}$, and spectral participation ratio compared to `neg_sym_null` Hankel bulk.

### Panel 3 — Sub-Rho Aliased Cross-Correlation & Shift-Collision Phase Transition (`16` Curves `12..18b`)
- `16` strictly ordinary prime-order curves $E(\mathbb{F}_p)$ spanning `12..18` bits (`panel3_curve_bits`).
- **Part 3A — Exponent Sweep (`alpha in {0.25, 0.35, 0.45, 0.50, 0.55}`, `8` secret targets/curve = `128` trials/alpha, `640` total):**
  With sample budget $M = \lfloor N^\alpha \rfloor$:
  1. **Aliased/Folded $M$-Bin Cross-Correlation** on $a_0..a_{M-1}$ and $c_0..c_{M-1}$ (plus multiplicative dilation $b_1..b_M = a_{(k i)\bmod N}$): measure peak Z-score $Z_{\max}$ vs null, `k mod M` argmax accuracy vs $1/M$ chance, and exact `[k_rec]P == Q` recovery rate.
  2. **Strided Overlap / BSGS Phase Transition** on $I = \{0..M-1\}$ and $J = \{0, M, \dots, (M-1)M\}$ (exact same sample budget $M$ each!): measure exact directed overlap recovery rate (every hit verified `[k_rec]P == Q`!).
- **Part 3B — Empirical Overlap Probability Curve (`7,168` trials total, `>= 4,096`):**
  Across `7` normalized budgets $\rho = M / \sqrt{N} \in \{0.10, 0.25, 0.50, 0.75, 1.00, 1.50, 2.00\}$ (`1,024` trials per ratio across the `16` curves):
  - Measure exact **random-subset shift overlap** $(I + k) \cap J \ne \emptyset$ vs birthday law $1 - e^{-\rho^2}$,
  - Measure exact **random-subset dilation overlap** $(k \cdot I) \cap J \ne \emptyset$ vs birthday law $1 - e^{-\rho^2}$,
  - Measure exact **strided BSGS overlap** vs linear ramp $\min(1, \rho^2)$ (verifying `[k_rec]P == Q` on every hit and `0` sub-rho recovery on every zero-overlap trial!).

### Panel 4 — Constructive Core Lean 4 (`v4.34.1`) Formal Verification (`>= 55` Theorems, `0 sorry`)
Zero external dependencies (`lean/SparseFftShiftCollision.lean`), standard axioms only (`#print axioms` verified), `< 15 s` `lake build`:
1. Exact flat-spectrum energy concentration ceiling ($|\hat{a}(\omega)|^2 \le C E / N \implies N \cdot E_{\text{top}}(K) \le C K E$ and strict sub-energy bounds for $K = o(N)$ and $K \le \sqrt{N}$).
2. Exact shift-overlap counting theorem (`countHits N I J <= |I| * |J|`), uniform probability bound $\le |I||J|/N$, strict miss existence for $|I||J| < N$, AM-GM $\Omega(\sqrt{N})$ query barrier ($(|I|+|J|)^2 \ge 4 N$), and strided BSGS exact `100%` coverage at $M^2 \ge N$.
3. Exact multiplicative dilation-overlap counting theorem over prime $p$ (`dilationCountHits p I J <= |I| * |J|`), $\le |I||J|/(p-1)$ probability bound, and AM-GM $\Omega(\sqrt{p-1})$ barrier.
4. Negation-symmetry involution and unsigned $x$-coordinate factor-2 collision ceiling (`<= 2 |I| |J|`, still $\Omega(\sqrt{N})$).
5. Soundness of positive controls: exact `M = 2` linear recovery & $\Delta^2 = 0$ on $a_i = c \cdot i \bmod p$, and algebraic shift-phase / rank-$s$ annihilation for $s$-sparse exponential sums.

## 3. Reproducibility & Verification Gates
- Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSFS-001.yaml`, `experiment.yaml`, and `docs/ACTIVE.md` (`[ ]`).
- Commit 2 adds zero-dep Rust (`native/`, `cargo clippy --all-targets -- -D warnings`, `cargo test --release` `< 2 s`) and Lean 4 (`lean/`, `>= 55` theorems, `0 sorry`, `lake build` `< 15 s`).
- Commit 3 executes clean-tree `benchrec.py` (`commit_dirty: false`, `< 20 s`), pins an Otto certificate verifier (`otto audit --reverify` exit `0`), passes `otto lint-prose REPORT.md` (exit `0`), renders vector `REPORT.svg` & `REPORT.pdf` (`< 64 KiB` each), removes `native/target/` and `lean/.lake/`, and passes `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
