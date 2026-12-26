# Protocol: Abelian HSP, Exact Shor `QFT_{N x N}` Interference, Phase Decoherence Collapse, & Classical Statevector `Omega(N^2)` vs Pollard-Rho `Omega(sqrt(N))` Wall on Prime-Field `E(F_p)` (`PRIME-ABELIAN-HSP-SHOR-QFT-DECOHERENCE-VS-CLASSICAL-20261225`)

- **Study ID:** `PRIME-ABELIAN-HSP-SHOR-QFT-DECOHERENCE-VS-CLASSICAL-20261225`
- **Expspec ID:** `EXP-PQHS-001`
- **Branch:** `research/prime-abelian-hsp-shor-qft-decoherence-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` public theorems, `0 sorry`), public synthetic prime-order `E(F_p)` curves only.

## 1. Core Scientific Question

Shor's quantum algorithm solves the prime-order elliptic-curve discrete logarithm problem (`ECDLP`) by reducing it to the **Abelian Hidden Subgroup Problem (`HSP`)** for $f(a, b) = [a]G + [b]Q$ on $(\mathbb{Z}/N\mathbb{Z})^2$, whose hidden subgroup is $H_k = \{(a, b) : a + b k \equiv 0 \pmod N\}$. A coherent 2D Quantum Fourier Transform (`QFT_{N x N}`) over any measured coset $C_r = \{(a, b) : a + b k \equiv r \pmod N\}$ concentrates `100.0%` of probability mass onto the dual line $v \equiv k u \pmod N$, recovering $k$ in `1` quantum oracle query (`O(log^3 N)` quantum gates).

We investigate rigorously why this exact quantum mechanism yields **zero classical sub-rho speedup** on prime-order $E(\mathbb{F}_p)$:

- **Q1 (Positive Control A — Exact `QFT_{N x N}` Constructive Interference):** On `16` genuine prime-order $E(\mathbb{F}_p)$ curves ($N \in \{17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 61, 67, 73, 89, 101, 127\}$), does exact zero-dependency classical statevector simulation of `QFT_{N x N}` over live EC cosets $C_r$ achieve `16/16` exact unitarity (`|sum P - 1| < 1e-10`), exact `100.0%` dual-line concentration (`max` off-line probability `< 1e-12`), and `16/16` exact `1`-shot key recovery (`P_recover = (N - 1)/N`) `[pcc:unverified]`?
- **Q2 (Positive Control B — Power-of-2 `QFT_{2^m x 2^m}` & Continued-Fraction Recovery):** Under realistic power-of-2 registers ($M_{2D} = 2^m \ge 4 N$ full 2D radix-2 FFT on live EC cosets AND $M_{1D} = 2^m > 2 N^2$ 1D phase-estimation QFT with pure Legendre continued-fraction convergent extraction of $k / N$), do all `16/16` curves verify exact `[k_rec]G == Q` recovery with single-shot success probability `> 80%`, matching the exact Dirichlet-kernel (`4 / pi^2` single-bin, `8 / pi^2` two-bin) peak law `[pcc:unverified]`?
- **Q3 (Core Classical-vs-Quantum Obstruction — Decoherence, Sub-Sampled `K`-Query Classical QFT, & `Omega(N^2)` Wall):**
  - *(3A)* Under continuous phase decoherence $\rho_\gamma = (1 - \gamma)|C_r\rangle\langle C_r| + \gamma \frac{1}{N} I_{C_r}$ ($\gamma \in \{0.0, 0.2, 0.4, 0.6, 0.8, 1.0\}$) across all `16` curves, does numerical $P_{\text{dual}}(\gamma)$ match $(1 - \gamma) + \gamma / N$ to `< 1e-12`, collapsing strictly from `1.0000` at $\gamma = 0$ to uniform `1 / N` at classical $\gamma = 1$ `[pcc:unverified]`?
  - *(3B)* On `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`), do sub-sampled classical QFT probes using $K \in \{32, 64, 128, 256\}$ non-colliding classical oracle queries $(a_j, b_j, f(a_j, b_j))$ yield `0/28` key recoveries, `AUC in [0.493, 0.507]`, and bias-corrected mutual information `MI_bc <= 0.0002` bits `[pcc:unverified]`?
  - *(3C)* Does classical statevector `QFT_{N x N}` simulation scale as $\Omega(N^2)$ amplitudes (`OLS = 2.000`) and $\Theta(N^3)$ direct phase ops (`OLS = 3.000`, measured wall OLS `2.0..3.0`), losing to `O(sqrt(N))` Pollard rho by `100x..10,000x+` already on `5b..7b` curves and by `~2^393x` at `256b` versus polynomial `O(n^3 log n)` quantum gates (Roetteler et al. / Haener et al.) `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks):** On `16` small `5b..7b` curves (`64/64` rho solves) and `28` cold `12b..18b` curves (`112/112` rho solves), does $W = 16$ negation-map Pollard rho verify `100%` `[k_rec]G == Q` with `OLS ~ 0.50` and `O(1)` memory (`< 2 KiB`), crushing classical QFT simulation on `5b..7b` and facing `0/28` cold recoveries from `classical_k256_qft_probe` on `12b..18b` `[pcc:unverified]`?
- **Q5 (Machine-Checked Lean 4 Formalization):** Can we formally prove the HSP coset phase factorization identity, dual-line constructive interference & unique key recovery, off-line cyclotomic destructive cancellation, continuous decoherence collapse from `1` to `1/N`, continued-fraction denominator separation, and exact `Nat` statevector-vs-birthday separation ($N^4 > N$ for $N \ge 2$) in zero-dependency core Lean 4 (`v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` build) `[pcc:unverified]`?

## 2. Corpus Design (Immutable via `SEEDS.json`)

### 2.1 Small Exact-QFT Prime-Order Corpus (`16` Curves, `5b..7b`)
Exact target prime orders:
`N in [17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 61, 67, 73, 89, 101, 127]`.
For each $N$, deterministically search primes $p \ne N$ inside the Hasse interval $(N - 2\sqrt{N}, N + 2\sqrt{N})$ and short-Weierstrass coefficients $(A, B) \in \mathbb{F}_p^2$ with $4A^3 + 27B^2 \not\equiv 0 \pmod p$ until exact brute-force point count $\#E(\mathbb{F}_p) = N$. Sample generator $G \ne \mathcal{O}$, secret $k \in [2, N-2]$, $Q = [k]G$, and coset shift $r \in [0, N-1]$.

### 2.2 Cold Prime-Order Corpus (`28` Curves, `12b..18b`)
Deterministically sample `4` prime-order curves at each bit-length $b \in \{12, 13, 14, 15, 16, 17, 18\}$ (`28` curves total): prime $p$ with $2^{b-1} < p < 2^b$, prime order $N = \#E(\mathbb{F}_p)$ with $N \ne p$, non-singular $4A^3 + 27B^2 \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\}$, generator $G$, primary secret $k \in [2, N-2]$, and `4` deterministic targets per curve for matched `W = 16` negation-map Pollard rho (`112` total cold rho solves).

## 3. Experimental Panels

### Panel 1 — Positive Control A (Exact `QFT_{N x N}` Statevector Simulation)
- Construct the live oracle table $f(a, b) = [a]G + [b]Q$ across all $N^2$ pairs $(a, b) \in (\mathbb{Z}/N\mathbb{Z})^2$ via elliptic-curve arithmetic; extract the exact coset $C_r = \{(a, b) : f(a, b) == [r]G\}$ without using $k$, verifying $|C_r| = N$ and `100%` `[a]G + [b]Q == P_meas`.
- Compute the exact $N \times N$ 2D QFT amplitudes $\alpha(u, v) = \frac{1}{N}\sum_{(a,b)\in C_r} e^{2\pi i (ua + vb)/N}$ and probabilities $P(u, v) = |\alpha(u, v)|^2$ for all $N^2$ frequencies.
- Record unitarity error $|\sum P(u,v) - 1|$, dual-line mass $\sum_u P(u, ku \bmod N)$, max off-line probability, single-shot recovery probability $\sum_{u=1}^{N-1} P(u, ku \bmod N)$ vs $(N-1)/N$, exact `k_rec` verification `[k_rec]G == Q`, exact `classical_sim_qft_2d_ops` ($N^3$ phase-accumulation steps and $N^2$ statevector amplitudes), and measured wall time (`ms`).

### Panel 2 — Positive Control B (Power-of-2 `QFT_{2^m x 2^m}` + Continued-Fraction Recovery)
- **2D Power-of-2 Register:** Set $M_{2D} = 2^m$ as the smallest power of 2 with $M_{2D} \ge 4 N$ (max $M_{2D} = 512$ for $N = 127$). Populate the exact $M_{2D} \times M_{2D}$ coset statevector $\psi(a, b) = |C_r^{(M_{2D})}|^{-1/2} \mathbf{1}_{f(a \bmod N, b \bmod N) = P_{\text{meas}}}$ and apply a zero-dependency radix-2 2D FFT. Verify exact unitarity, compute exact single-shot key-recovery probability via nearest-peak decoding (`(u, v) -> (j, s) -> s * j^{-1} mod N`), and verify `16/16` `[k_rec]G == Q`.
- **1D Power-of-2 Register + Pure Continued Fractions:** Set $M_{1D} = 2^m$ as the smallest power of 2 with $M_{1D} > 2 N^2$ (max $M_{1D} = 32,768$ for $N = 127$). Apply zero-dependency radix-2 1D FFT to the exact phase-estimation eigenstate $\frac{1}{\sqrt{M_{1D}}} \sum_{t=0}^{M_{1D}-1} e^{-2\pi i t k / N} |t\rangle$ (and equivalently to the periodic coset indicator on $M_{1D}$). Compute exact probabilities at the nearest bin (Dirichlet peak $\ge 4/\pi^2 \approx 0.4053$) and bracketing two bins ($\ge 8/\pi^2 \approx 0.8106$), run exact **Continued-Fraction Convergent Recovery** on $u / M_{1D}$ to extract $k / N$ directly without using $N$ in the convergent loop, and verify `16/16` `[k_rec]G == Q` with single-shot CF recovery probability `> 80%`.

### Panel 3 — Core Cold Classical-vs-Quantum Obstruction Audit
- **3A (Continuous Decoherence Sweep):** For all `16` curves and $\gamma \in \{0.0, 0.2, 0.4, 0.6, 0.8, 1.0\}$ (`96` evaluations), compute numerical $P_\gamma(u, v)$ from $\rho_\gamma = (1-\gamma)|C_r\rangle\langle C_r| + \gamma \frac{1}{N} I_{C_r}$ (cross-checking the explicit $O(N^4)$ density-matrix trace on small $N \le 43$), verify `max |P_dual_num - ((1 - gamma) + gamma/N)| < 1e-12`, and document the collapse of $P_{\text{dual}}$ from `1.0000` to `1/N`.
- **3B (Sub-Sampled `K`-Query Classical QFT Probe on `28` Cold Curves):** For each of the `28` cold curves (`12b..18b`) and each $K \in \{32, 64, 128, 256\}$, draw $K$ distinct non-colliding queries $(a_j, b_j, f(a_j, b_j))$ (`100%` distinct EC points). Evaluate classical empirical Fourier power $S_{\text{emp}}(u, v) = |\frac{1}{K}\sum_{j=1}^K w(P_j) e^{2\pi i (u a_j + v b_j)/N}|^2$ (with $x$-coordinate phase weights $w(P_j) = e^{2\pi i x(P_j)/p}$ and uniform weights $w = 1$) across `1,024` true dual-line pairs vs `1,024` off-line pairs per `(curve, K)` (`28,672` pos + `28,672` neg per $K$). Compute exact Mann-Whitney `AUC`, `8`-bin Miller-Madow bias-corrected `MI_bc` (bits), and scalar-blind `K = 256` top-peak key recovery (`0/28` expected).
- **3C (Scaling & `256b` Resource Audit):** Fit OLS log-log exponents with `95%` CIs for `classical_sim_qft_2d_ops`, `classical_statevector_amplitudes`, `classical_sim_qft_2d_wall_ms`, and `pollard_rho_w16_neg`. Emit the exact Roetteler et al. (`9n + 2 log_2 n + 10` logical qubits, `448 n^3 log_2 n + 4090 n^3` Toffolis) and Haener et al. (`8n + 10.2 log_2 n - 1` qubits) polynomial resource table vs classical Pollard rho (`sqrt(pi N / 4)`) and classical `QFT_{N x N}` statevector (`N^2` amplitudes) for $n \in \{12, 18, 32, 64, 128, 192, 224, 256\}$.

### Panel 4 — End-to-End Live Benchmarks
- On `16` small `5b..7b` curves: compare `shor_exact_qft_query_count` (`1` quantum query) vs `classical_sim_qft_2d_ops` vs `classical_pollard_rho_w16_neg` (`64/64` verified solves across `4` targets/curve).
- On `28` cold `12b..18b` curves: compare `pollard_rho_w16_neg` (`112/112` verified solves, `OLS ~ 0.50`, `O(1)` RAM) vs `classical_k256_qft_probe` (`0/28` cold recoveries).

### Panel 5 — Core Lean 4 Formalization
- `lean/AbelianHspShorQftDecoherence.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `>= 105` public theorems, `0 sorry`, standard axioms only, `< 15 s` build).

## 4. Invalidating & Censoring Conditions
- Any Panel 1 curve failing exact prime order, exact coset verification `[a]G + [b]Q == P_meas`, unitarity `< 1e-10`, dual-line mass `< 1e-10`, off-line max `< 1e-12`, or `16/16` key recovery invalidates Panel 1.
- Any Panel 2 curve failing radix-2 FFT parity against naive DFT, unitarity `< 1e-10`, `16/16` `[k_rec]G == Q` recovery, or single-shot success rate `<= 0.80` invalidates Panel 2.
- Any Panel 3A curve/gamma mismatch `>= 1e-12` or Panel 4 Pollard rho verification failure (`< 64/64` small or `< 112/112` cold) invalidates the study.
- Any `sorry`, custom axiom, or `native_decide` in Lean 4 invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
