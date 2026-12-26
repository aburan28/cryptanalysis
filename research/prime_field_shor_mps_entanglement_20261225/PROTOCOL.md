# Pre-Registered Protocol: Classical MPS / Tensor-Network Simulation Barrier for Shor's Prime-Field `E(F_p)` State (`PRIME-SHOR-MPS-ENTANGLEMENT-20261225`)

**Study ID:** `PRIME-SHOR-MPS-ENTANGLEMENT-20261225` (Wave 54D)  
**Target:** Public synthetic prime-order elliptic curves $E(\mathbb{F}_p)$ (`6..18b`); no challenge curves, no secret data.  
**Implementation Contract:** Zero-dependency `#![forbid(unsafe_code)]` Rust using exact symmetric / Hermitian Jacobi eigendecomposition on Gram matrices $G = M M^\dagger$ (with exact connected-component block decomposition for sparse bipartite states) and strict bounded loop caps (`cargo test --release < 3 s`, `benchrec < 45 s`), plus zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only).

---

## 1. Scientific Question

Shor's quantum algorithm solves prime-order $E(\mathbb{F}_p)$ ECDLP in polynomial quantum time by preparing the entangled oracle state
$$|\psi_E\rangle = \frac{1}{\sqrt{N}} \sum_{a=0}^{N-1} |a\rangle_A \, |x([a]G)\rangle_B$$
(and its $b$-qubit phase-oracle projection $|\phi_E\rangle = \frac{1}{\sqrt{N}} \sum_{a=0}^{N-1} e^{2\pi i x([a]G)/p} |a\rangle$), and—upon measuring a point $R = [r]G$ after computing $[a]G + [b]Q$—collapsing onto Shor's post-measurement linear-coset state
$$|\psi_{\text{coset}}(k)\rangle = \frac{1}{\sqrt{N}} \sum_{a=0}^{N-1} |a\rangle_A \, |(r - k a) \bmod N\rangle_B$$
where $Q = [k]G$.

We test whether a classical **Matrix-Product-State (`MPS`) / Tensor-Network** simulator can compress $|\psi_E\rangle$, $|\phi_E\rangle$, or $|\psi_{\text{coset}}(k)\rangle$ at small bond dimension $\chi \ll \sqrt{N}$ to obtain a classical sub-$\rho$ ECDLP algorithm (`[pcc:unverified]`).

---

## 2. Exact State Encodings, Bipartitions, and Spectral Observables

For each prime-order curve $E(\mathbb{F}_p)$ with prime order $N = \#E(\mathbb{F}_p)$ and bit-length $b$, we select primes $p$ and curves $E/\mathbb{F}_p$ such that both $p < 2^b$ and $N \in (2^{b-1}, 2^b)$ (`[pcc:unverified]`). We encode affine coordinates $x([a]G) \in \{0, \dots, p-1\}$ and the point at infinity $x(\mathcal{O}) = p \in \{0, \dots, 2^b - 1\}$ so every input $a$ and output $y$ fits strictly in $b$ bits without colliding with any affine abscissa.

### Panel 1 (`b in {6, 7, 8, 9, 10}`, `20` prime-order `E(F_p)` curves = `4` per bit-length)

1. **1A — $2b$-Qubit Interleaved & Register-Cut Oracle State $|\psi_E\rangle$:**
   - **Interleaved bit ordering** $(a_0, y_0, a_1, y_1, \dots, a_{b-1}, y_{b-1})$ (LSB-first): for every cut $c \in \{1, \dots, b-1\}$, the Left subsystem holds the $2c$ qubits $(a_{\text{lo}}, y_{\text{lo}}) = (a \bmod 2^c, y \bmod 2^c)$ and the Right subsystem holds the $2(b-c)$ qubits $(a_{\text{hi}}, y_{\text{hi}}) = (\lfloor a/2^c\rfloor, \lfloor y/2^c\rfloor)$.
   - **Full register cut $A|B$:** splits all $b$ input qubits $|a\rangle$ from all $b$ output qubits $|y\rangle$.
2. **1B — $2b$-Qubit Shor Post-Measurement Linear-Coset State $|\psi_{\text{coset}}(k)\rangle$:**
   - Evaluated under BOTH interleaved bit ordering ($c = 1 \dots b-1$) and split-register $A|B$ ordering for:
     - **Full-width secret key $k_{\text{rand}} \in (N/4, 3N/4)$** (`coset_rand_k`), and
     - **Low-bit-width secret key $k = 3$** (`coset_small_k`), quantifying carry-width dependence and contrasting with the unavoidable nonlinear $|\psi_E\rangle$ state preparation wall.
3. **1C — $b$-Qubit Phase-Oracle State $|\phi_E\rangle = \frac{1}{\sqrt{N}} \sum_{a=0}^{N-1} e^{2\pi i x([a]G)/p} |a\rangle$:**
   - Evaluated across input-bit cuts $c \in \{1, \dots, b-1\}$ (specifically midpoint $c = \lfloor b/2 \rfloor$, left Hilbert space dimension $D_L = 2^{\lfloor b/2 \rfloor} \approx \sqrt{N}$), directly probing the Page-law $2^{b/2}$ ceiling.

### Exact Spectral Computation & Invariants

For every state and cut $c$, we form the bipartite amplitude matrix $M^{(c)}$ and compute its exact squared singular values $\lambda_i = \sigma_i^2$ ($\lambda_1 \ge \lambda_2 \ge \dots \ge 0$) via exact symmetric Jacobi eigendecomposition on $G = M M^T$ (or $M^T M$ on the smaller side of each exact bipartite connected component) for real states, and exact Hermitian Jacobi eigendecomposition on $G = M M^\dagger$ for complex phase states (`[pcc:unverified]`). Every decomposition MUST verify:
- Normalization invariant: $|\sum_i \sigma_i^2 - 1.0| < 10^{-11}$,
- Residual off-diagonal invariant: $\max_{p < q} |G_{pq}| < 10^{-12}$.

From $\{\sigma_i^2\}$ we extract:
- **Exact Schmidt rank** $\chi(c) = |\{i : \sigma_i > 10^{-10}\}|$,
- **von Neumann entanglement entropy** $S_1(c) = -\sum_i \sigma_i^2 \log_2(\sigma_i^2)$,
- **Rényi-2 entanglement entropy** $S_2(c) = -\log_2(\sum_i \sigma_i^4)$,
- **Exact Eckart–Young optimal MPS truncation fidelity** $F(\chi) = \sum_{i=1}^{\chi} \sigma_i^2$ at $\chi \in \{2, 4, 8, 16, 32\}$,
- **Minimum bond dimensions** $\chi_{0.5}$ ($F(\chi) \ge 0.50$) and $\chi_{0.99}$ ($F(\chi) \ge 0.99$).

### Positive & Null Controls (Panel 1)

1. **`pow2_period_ctrl`:** $y(a) = (a + s) \bmod 2^b$ on $N = 2^b$ (with $s$ chosen odd and non-zero across all cuts): exact carry-bit bound $\chi_{\max} = 2$, $S_1(c) \le 1.000$ bits, $F(\chi=2) = 1.000000$ across ALL interleaved cuts $c = 1 \dots b-1$; and for its $b$-qubit phase state $e^{2\pi i (a+s)/2^b}$, exact product state $\chi = 1$, $S_1 = 0$, $F(\chi=1) = 1.000000$ (`[pcc:unverified]`).
2. **`anomalous_linear_ctrl`:** True anomalous curves $E_{\text{anom}}(\mathbb{F}_p)$ with $\#E(\mathbb{F}_p) = p$ (`2` curves per bit-length `6..10b` = `10` curves), evaluating Smart's $p$-adic additive lift $\psi([a]G) = (a \cdot c_{\text{an}}) \bmod p$ at both $c_{\text{an}} = 1$ (exact product state $\chi = 1$) and $c_{\text{an}} = 3$ (constant $b$-independent carry-bounded $\chi$), contrasted against the un-lifted affine $x([a]G)$ on the same anomalous curves (`[pcc:unverified]`).
3. **`random_bijection_null`:** `3` independent SplitMix64 Fisher–Yates random bijections $\pi : \{0, \dots, N-1\} \to \{0, \dots, N-1\}$ per curve of identical size $N$ (`[pcc:unverified]`).

---

## 3. Panel 2 — Classical MPS Truncated-Simulation Cost vs Matched `W = 16` Pollard Rho (`10..18b`)

Across `9` bit-lengths $b \in \{10, 11, 12, 13, 14, 15, 16, 17, 18\}$ (`4` prime-order curves per bit-length = `36` curves):
1. Compute the **exact** midpoint Schmidt spectrum of the $b$-qubit phase-oracle state $|\phi_E\rangle$ via Hermitian Jacobi on $D_L \times D_L$ ($D_L = 2^{\lfloor b/2 \rfloor} \le 512$) and `2` matched `random_bijection_null` replicates per bit-length, extracting exact $\chi_{0.5}$, $\chi_{0.99}$, $S_1$, $S_2$, and $F(\chi)$ (`[pcc:unverified]`). Also record the exact $A|B$-cut lower bound $\chi_{0.5}^{(A|B)} = \lceil (N-1)/4 \rceil + 1$ for $|\psi_E\rangle$.
2. Price classical MPS simulation at $\chi = \chi_{0.5}$:
   - Single-bond contraction lower bound: $C_{\text{quad}} = \chi_{0.5}^2$,
   - Single-bond SVD lower bound: $C_{\text{svd}} = \chi_{0.5}^3$,
   - Single $b$-site MPS sweep SVD FLOPs: $C_{\text{sweep}} = b \cdot \chi_{0.5}^3$,
   - Canonical MPS memory (complex128): $M_{\text{MPS}} = 2 b \cdot \chi_{0.5}^2 \cdot 16$ bytes.
3. Run matched **$W = 16$ cycle-free Pollard $\rho$** (`4` random targets $Q = [k]G$ per curve = `144` total instances across `10..18b`), verifying `[x_rec]G == Q` on every solve and measuring $S_\rho = T_\rho / \sqrt{N}$ (`[pcc:unverified]`).
4. Fit OLS log-log exponents of $\chi_{0.5}$, $\chi_{0.99}$, $C_{\text{quad}}$, $C_{\text{svd}}$, and $T_\rho$ against $b$ (equivalently $\log_2 N$).

---

## 4. Panel 3 — Zero-Dependency Core Lean 4 Formalization

Formalize in `lean/ShorMpsEntanglementBarrier.lean` (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only, `lake build < 5 s`, `>= 35` theorems):
1. Exact Eckart–Young top-$\chi$ truncation bounds for flat and bounded spectra (`F(chi) >= 1/2` requires `chi >= D / 2` for flat rank-$D$ spectra and `4 * chi >= N` for 2-to-1 spectra),
2. Exact bijection-state Schmidt rank (`chi = N`) and 2-to-1 elliptic $x$-coordinate Schmidt rank (`chi >= (N + 1) / 2`) via fiber orthogonality of $M_{A|B}^T M_{A|B}$,
3. Exact carry-bit $\le 2$ bond-dimension bound for binary addition (`a + s mod 2^b`) and carry/quotient bounds for small-multiplier linear maps,
4. Exact classical MPS contraction lower bounds ($\chi \ge c \sqrt{N} \implies \chi^2 = \Omega(N), \chi^3 = \Omega(N^{3/2})$) strictly dominating $O(\sqrt{N})$ Pollard $\rho$ past explicit finite bit-length thresholds (`[pcc:unverified]`).

---

## 5. Invalidation & Abort Rules

The study is invalidated if any of the following occurs:
- Any Jacobi eigendecomposition violates $|\sum \sigma_i^2 - 1| \ge 10^{-11}$ or $\max_{p < q} |G_{pq}| \ge 10^{-12}$.
- `pow2_period_ctrl` exhibits $\chi_{\max} \ne 2$ or $S_1 > 1.0 + 10^{-12}$ or $|F(\chi=2) - 1.0| > 10^{-11}$ on any cut.
- `anomalous_linear_ctrl` at $c_{\text{an}} = 1$ exhibits $\chi \ne 1$ on any curve or cut.
- Any of the `144` Pollard $\rho$ solves fails `[x_rec]G == Q` verification.
- Any `sorry`, `axiom`, or `native_decide` appears in `lean/ShorMpsEntanglementBarrier.lean`.
