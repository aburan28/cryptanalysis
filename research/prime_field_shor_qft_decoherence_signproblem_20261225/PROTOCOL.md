# Protocol: Shor `2D` `QFT` Statevector ECDLP, Phase-Decoherence Cliff, Classical Sign-Problem `L^1`-Norm Explosion, & 3-Way Quantum-Classical Hierarchy on Prime-Order `E(F_p)` (`PRIME-SHOR-QFT-DECOHERENCE-SIGNPROBLEM-20261225`)

- **Study ID:** `PRIME-SHOR-QFT-DECOHERENCE-SIGNPROBLEM-20261225`
- **Expspec ID:** `EXP-PSQD-001`
- **Branch:** `research/prime-shor-qft-decoherence-signproblem-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only), public synthetic prime-order curves only.

## 1. Core Scientific Question

Shor's `2D` quantum period-finding algorithm solves prime-field $E(\mathbb{F}_p)$ ECDLP in $O(1)$ coherent oracle queries ($O(\log^3 N)$ quantum gates) via global phase interference ($|a, b\rangle \mapsto |a, b, [a]G + [b]Q\rangle$ followed by `2D` `QFT`), whereas classical algorithms (and even Grover's unstructured quantum search) hit $\Omega(\sqrt{N})$. We test rigorously whether ANY classical Monte-Carlo, importance-sampling, dequantized, or low-coherence approximation of Shor's `2D` `QFT` circuit can inherit even a fractional sub-$\rho$ ($< O(\sqrt{N})$) speedup on prime-order $E(\mathbb{F}_p)$, and quantify:

- **Q1 (Panel 1 — Positive Control: Live Exact Statevector Shor `2D` `QFT` ECDLP Recovery on Prime-Order `E(F_p)`):** Across `12` synthetic prime-order curves $E(\mathbb{F}_p)$ with exact prime orders $N \in [13, 199]$, does our exact complex-amplitude statevector simulator recover `[k_rec]G == Q` at `100.0%` (`12/12`) under BOTH exact mod-$N$ `QFT_N x QFT_N` (`1.000000` dual-line constructive probability mass on $v \equiv u k \pmod N$) AND standard power-of-$2$ radix-2 `FFT` `QFT_{2^m} x QFT_{2^m}` (`>= 4/\pi^2` exact rounded ridge and `>= 80%` near-ridge mass with continued-fraction / rounding post-processing) in $O(1)$ coherent oracle queries `[pcc:unverified]`?
- **Q2 (Panel 2 — Exact Depolarizing / Per-Qubit Phase-Decoherence Cliff & Classical Monte-Carlo Sign-Problem `L^1`-Norm Explosion):** Under global coset depolarizing $\rho(\gamma) = (1 - \gamma)|\psi_{R_0}\rangle\langle\psi_{R_0}| + \gamma I_{\text{coset}}/N$ ($\gamma \in \{0.0, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00\}$) and local independent per-qubit $Z$-dephasing ($p_z \in \{0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50\}$ across $m = \lceil \log_2 N \rceil$ qubits), does the dual-line excess visibility decay linearly as $(1 - \gamma)$ (collapsing to flat $1/N$ uniform noise with `0.000000` mutual information at $\gamma = 1.0$) and exponentially as $(1 - 2 p_z)^m$ under local dephasing? And under classical unbiased Monte-Carlo importance sampling of Shor's `QFT` amplitude/spectrum, does the unitary `L^1`/`L^2` norm explode as $\|U_{\text{QFT}_N}\|_1 / \|U_{\text{QFT}_N}\|_2 = \sqrt{N}$ (exact `0.5000` slope, `1.0000` in 2D) while empirical sample complexity explodes to $\Theta(N)$ (OLS slope `~1.00`) for single-bin amplitude estimation and $\Omega(\sqrt{N})$ (OLS slope `~0.50`) even for optimal birthday-assisted marginal Fourier U-statistic post-processing `[pcc:unverified]`?
- **Q3 (Panel 3 — Exact 3-Way Algorithmic Hierarchy: Shor `O(1)` vs Grover $(\pi/4)\sqrt{N}$ vs Classical `W = 16` Pollard $\rho$ `O(\sqrt{N})`):** Across the `12` prime-order curves ($N \in [13, 199]$) and an extended `14`-curve prime-order ladder (`8..20b`), do live exact statevector Grover (`t* = floor((pi/4) sqrt(N))`, matching $\sin^2((2t^*+1)\theta) \to 1.000$ to `< 10^{-11}`) and classical `W = 16` Pollard $\rho$ (`100%` verified `[k_rec]G == Q` across `304` solves) share the exact same `0.50` asymptotic scaling exponent (constant $O(1)$ ratio), proving quantumness without algebraic period-finding interference gives zero asymptotic exponent gain over classical Pollard $\rho$, while Shor collapses the exponent to `0.00` `[pcc:unverified]`?
- **Q4 (Machine-Checked Formalization):** Can Shor's `2D` dual-line orthogonality, constructive vs destructive root-of-unity cancellation, exact $k = v u^{-1} \bmod N$ recovery, `L^1`-vs-`L^2` Fourier norm explosion, global linear & per-qubit exponential $(1 - 2p)^m$ decoherence decay, classical mixed-state $\gamma = 1$ zero mutual information, and the exact 3-way `Shor O(1)` vs `Grover O(\sqrt{N})` vs `Pollard \rho O(\sqrt{N})` separation be proved constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1: Positive Control — Live Exact Statevector Shor `2D` `QFT` ECDLP (`12` Curves, `N in [13, 199]`)

### 2.1 Synthetic Prime-Order Curve Corpus (`12` Curves)
Deterministically generated from `SEEDS.json` (`panel1_curve_gen`) targeting exact prime orders:
`N in {13, 17, 23, 31, 41, 53, 67, 83, 101, 127, 157, 199}`.
For each target prime $N$, search deterministically over primes $p$ within the Hasse interval $[N - 2\lfloor\sqrt{N}\rfloor + 1, N + 2\lfloor\sqrt{N}\rfloor + 1]$ ($p \ne N$, non-anomalous) and short-Weierstrass curves $E: y^2 = x^3 + A x + B \pmod p$ with non-singular discriminant $4 A^3 + 27 B^2 \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\}$, and exact point count $\#E(\mathbb{F}_p) = N$. Select a generator $G \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ and scalar-blind secret $k \in [2, N - 2]$ with $Q = [k]G$.

### 2.2 Live Exact Complex-Amplitude Statevector Simulators
1. **Exact Mod-`N` `2D` `QFT_N x QFT_N`:**
   - Entangle the full $N \times N$ register $(a, b) \in [0, N)^2$ with exact EC points $R(a, b) = [a]G + [b]Q \in E(\mathbb{F}_p)$.
   - Measure a concrete curve point $R_0 = [c]G$, collapsing the $N^2$-entry complex statevector to $|\psi_{R_0}\rangle = \frac{1}{\sqrt{N}} \sum_{[a]G + [b]Q = R_0} |a, b\rangle$ (verifying exact coset cardinality $N$, exact affine relation $a + k b \equiv c \pmod N$, and unit norm $\|\psi_{R_0}\|_2^2 = 1$).
   - Apply exact `2D` `QFT_N x QFT_N` ($\omega_N = e^{2\pi i / N}$) to the full $N \times N$ complex statevector.
   - Verify:
     - Exact dual-line probability mass $\sum_{u=0}^{N-1} |\hat{\psi}(u, u k \bmod N)|^2 = 1.000000$ (within $10^{-11}$),
     - Maximum off-ridge probability $\max_{v \not\equiv u k} |\hat{\psi}(u, v)|^2 < 10^{-20}$,
     - Single-shot recovery probability $(N - 1)/N$, expected coherent oracle queries $N / (N - 1) = O(1)$, and `12/12` verified `[k_rec]G == Q` via $k_{\text{rec}} = v \cdot u^{-1} \bmod N$.
2. **Standard Power-of-`2` Radix-2 `FFT` `QFT_{2^m} x QFT_{2^m}` with Continued-Fraction & Rounding Post-Processing:**
   - Set $m_{\text{fft}} = \lceil \log_2 N \rceil + 1$ so $M_q = 2^{m_{\text{fft}}} \in (2N, 4N]$ (max $M_q = 512$ for $N = 199$).
   - Build the full $M_q \times M_q$ entangled coset statevector $|\psi_{R_0}^{(M_q)}\rangle$ over $\{(a, b) \in [0, M_q)^2 : [a]G + [b]Q = R_0\}$ and apply exact 2D radix-2 Cooley–Tukey `FFT` (`QFT_{M_q} x QFT_{M_q}`).
   - Measure exact probability mass on:
     - Exact dual-lattice rounded ridge $\{(u, v) : \text{round}(v N / M_q) \equiv k \cdot \text{round}(u N / M_q) \pmod N\}$,
     - Near-ridge $\pm 1$ neighborhood (`|round(v N / M_q) - k * round(u N / M_q)|_N <= 1`),
     - Continued-fraction + $\pm 1$-neighbor candidate extraction from sampled shots $(u, v)$, verifying `12/12` (`100.0%`) exact `[k_rec]G == Q` recovery in $O(1)$ shots.

## 3. Panel 2: Exact Phase-Decoherence Cliff & Classical Monte-Carlo Sign-Problem Audit (`12` Curves, `N in [13, 199]`)

### 3.1 Global Depolarizing & Local Per-Qubit Phase-Flip Decoherence Sweep
1. **Global Coset Depolarizing (`gamma in {0.0, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00}`):**
   - Evolve $\rho(\gamma) = (1 - \gamma)|\psi_{R_0}\rangle\langle\psi_{R_0}| + \gamma I_{\text{coset}}/N$ under exact `2D` `QFT_N` conjugation $\rho'(\gamma) = U_{\text{QFT}} \rho(\gamma) U_{\text{QFT}}^\dagger$.
   - Record exact dual-line probability mass $P_{\text{ridge}}(\gamma)$, normalized visibility $V(\gamma) = (P_{\text{ridge}}(\gamma) - 1/N) / (1 - 1/N)$, peak-to-off-ridge contrast, total variation distance to uniform, and exact Shannon mutual information $I((U, V); K \mid \gamma)$ in bits.
   - Verify exact linear decay $V(\gamma) = 1 - \gamma$ (max error $< 10^{-12}$) and complete collapse at $\gamma = 1.0$ ($P_{\text{ridge}} = 1/N$, $V = 0$, $I = 0.000000$ bits).
2. **Local Independent Per-Qubit Phase-Flip Noise (`p_z in {0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50}`):**
   - On each curve ($m = \lceil \log_2 N \rceil \in [4, 8]$ qubits per register), apply exact independent per-qubit $Z$-dephasing across the $2m$-qubit $(a, b)$ register, damping every coset coherence $|a, b\rangle\langle a', b'|$ by exact $(1 - 2 p_z)^{d_H(a, a') + d_H(b, b')}$, AND compute exact `2D` `QFT_N` output dual-line probability $P_{\text{ridge}}(p_z)$, normalized visibility $V_{\text{coset}}(p_z)$, and exact $m$-qubit parity coherence $(1 - 2 p_z)^m$ plus $m$-qubit Fourier peak $(1 - p_z)^m$.
   - Fit $\log V_{\text{coset}}(p_z)$ vs $m$ at fixed $p_z > 0$ to confirm exact exponential decay with qubit count $m$, and exact collapse to uniform $1/N$ at $p_z = 0.50$.

### 3.2 Exact Classical Monte-Carlo Sign-Problem & `L^1`-Norm Negativity Audit
Across all `12` curves ($N \in [13, 199]$):
1. **Unitary `L^1`/`L^2` Norm Explosion:** Compute exact 1D $\|U_{\text{QFT}_N}\|_1 / \|U_{\text{QFT}_N}\|_2 = \sqrt{N}$ (OLS slope `0.5000`), 2D $\|U_{\text{QFT}_N}^{\otimes 2}\|_1 / \|U\|_2 = N$ (OLS slope `1.0000`), and exact off-ridge phase cancellation ($\sum_{b=0}^{N-1} |\omega_N^{b(v - uk)}|/N = 1$ vs $|A(u, v)| = 0$).
2. **Coset Importance-Sampling Variance Audit:** Draw $S \in \{16, 64, 256\}$ random coset samples $b_1, \dots, b_S$ across `64` independent trials per curve and measure empirical off-ridge Monte-Carlo estimator variance $\text{Var}(\hat{A}_S(u, v))$ vs exact theoretical $1/S$.
3. **Classical Single-Bin Shor Amplitude Estimation (Without Knowing `k`):** Draw uniform pairs $(a_j, b_j) \in [0, N)^2$, evaluate live EC oracle $R_j = [a_j]G + [b_j]Q$, and compute $\hat{\alpha}_S(u, v, R_0) = \frac{1}{S}\sum_{j=1}^S \mathbf{1}_{R_j = R_0} \omega_N^{u a_j + v b_j}$. Measure exact minimal sample count $S_{\text{req}}^{\text{single}}$ required for the true ridge bin $v^* = u k \bmod N$ to achieve `>= 50%` top-1 identification across `64` trials, and fit OLS log-log slope vs $N$ (expected `~1.00`, $\Theta(N)$).
4. **Classical Birthday-Assisted Marginal Shor Spectrum U-Statistic (Without Knowing `k`):** Compute the exact unbiased U-statistic $\hat{P}_S(u, v) = \binom{S}{2}^{-1} \sum_{i < j} \mathbf{1}_{R_i = R_j} \cos(\frac{2\pi}{N}(u(a_i - a_j) + v(b_i - b_j)))$ over all observed EC collisions $R_i = R_j$. Measure exact minimal sample count $S_{\text{req}}^{\text{bday}}$ required for `>= 50%` top-1 dual-ridge identification across `64` trials, and fit OLS log-log slope vs $N$ (expected `~0.50`, $\Omega(\sqrt{N})$).

## 4. Panel 3: Exact 3-Way Algorithmic Hierarchy (`Shor O(1)` vs `Grover (pi/4) sqrt(N)` vs Classical `W = 16` Pollard $\rho$)

1. **Matched Small-`N` Corpus (`12` Panel 1 curves, `N in [13, 199]`):**
   - Live exact statevector Shor `2D` `QFT_N` (`Q_Shor = N / (N - 1)`) and `QFT_{2^m}` expected shots,
   - Live exact statevector Grover over $\mathbb{C}^N$ (`t* = floor((pi/4) sqrt(N))`, exact reflection $D O_f$, verifying live hit probability against $\sin^2((2t^*+1)\theta)$ to `< 10^{-11}` and expected queries $Q_{\text{Grover}} = t^* / P_{\text{hit}}$),
   - Live classical `W = 16` Teske Pollard $\rho$ with Brent cycle detection (`16` targets/curve = `192` verified `[k_rec]G == Q` solves).
2. **Extended Scaling Ladder (`14` prime-order curves, `8..20b`):**
   - Deterministically sampled from `SEEDS.json` (`panel3_curve_gen`) across bit-lengths `[8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 20]`.
   - Live exact statevector Grover on all `8..18b` curves (and exact 2D invariant-subspace Grover cross-checked against full statevector on `8..18b` and evaluated through `20b`),
   - Live classical `W = 16` Pollard $\rho$ across `8` deterministic targets/curve (`112/112` verified `[k_rec]G == Q` solves; `304/304` total rho solves across both corpora),
   - Exact Shor `Q_Shor = N / (N - 1)` coherent query curve.
   - Fit OLS log-log scaling exponents with exact `95%` CIs for Shor (`~0.00`), Grover (`~0.50`), and Classical Pollard $\rho$ (`~0.50`), plus the `Pollard Rho / Grover` ratio slope (`~0.00`).

## 5. Zero-Dependency Core Lean 4 Formalization

- File: `lean/ShorQftDecoherenceSignProblem.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms (`#print axioms` strictly within standard axioms).

## 6. Invalidating & Censoring Conditions
- Any Panel 1 Shor `QFT_N` or `QFT_{2^m}` recovery failing `[k_rec]G == Q` or any `QFT_N` dual-line mass differing from `1.0` by `> 10^{-9}` invalidates Panel 1.
- Any Panel 2 depolarizing visibility differing from `1 - gamma` by `> 10^{-9}`, or $\gamma = 1$ mutual information $> 10^{-9}$, or per-qubit $p_z = 0.5$ failing to collapse to uniform $1/N$, invalidates Panel 2.
- Any Panel 3 statevector Grover hit probability differing from $\sin^2((2t^*+1)\theta)$ by `> 10^{-9}`, or any Pollard $\rho$ solve failing `[k_rec]G == Q`, invalidates Panel 3.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates the Lean 4 formalization.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
