# Protocol: Prime-Field `E(F_p)` Linear-Recurrence `ECDSA`, Biased-Nonce `HNP` Lattice Cliff, Multi-Target Kuhn–Struik Scaling, & Montgomery Batch Inversion vs Cold ECDLP (`PRIME-ECDSA-LATTICE-RECURRENCE-VS-COLD-20261225`)

- **Study ID:** `PRIME-ECDSA-LATTICE-RECURRENCE-VS-COLD-20261225`
- **Expspec ID:** `EXP-PELR-001`
- **Branch:** `research/prime-ecdsa-lattice-recurrence-vs-cold-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only), synthetic non-anomalous prime-order `E(F_p)` curves (`16..32b`) only.

## 1. Core Scientific Questions

Real-world prime-field `E(F_p)` cryptanalysis regularly achieves `O(1)` or polynomial-time secret-key recovery against `ECDSA` when nonces follow linear congruential recurrences (`k_{i+1} = a k_i + b mod N`) or leak even a few top bits (`HNP` via `LLL` + Babai nearest-plane `CVP`), while multi-target Kuhn–Struik Pollard $\rho$ and Montgomery simultaneous batch inversion deliver real practical speedups. We map the exact algebraic and information-theoretic cliff separating polynomial-time `ECDSA` side-channel/PRNG breaks from cold coordinate-only prime-order `E(F_p)` ECDLP:

- **Q1 (Positive Controls — Live `O(1)` Linear-Recurrence `ECDSA` & Live `LLL`+Babai-`CVP` Biased-Nonce `HNP`):**
  - *(1A)* Across `24` prime-order `E(F_p)` curves (`16..32b`, `5` targets/curve = `120` instances), do BOTH known-`(a, b)` `2`-signature linear elimination and unknown-`(a, b)` `4`-signature exact quadratic elimination achieve `120/120` (`100.0%`) verified `[d_rec]G == Q` recovery in flat `O(1)`/`O(log N)` ops (`slope ~ 0.00`), beating matched cold `W = 16` Pollard $\rho$ by `>> 100x..10,000x` `[pcc:unverified]`?
  - *(1B)* Across `16` prime-order `E(F_p)` curves (`16..28b`, `4` instances/curve = `64` instances per $\ell$), does our zero-dep exact-integer-row-op `LLL` ($\delta = 0.99$) + Babai nearest-plane `CVP` + Kannan $(m+2)\times(m+2)$ `HNP` lattice solver achieve `100%` (or near-`100%`) verified `[d_rec]G == Q` recovery in polynomial time across top-bit leakages $\ell \in \{6, 4, 3\}$ `[pcc:unverified]`?
- **Q2 (The Exact $\ell \to 0$ `HNP` Leakage Cliff & Cold Multi-Target `L`-Instance Kuhn–Struik Scaling):**
  - *(2A)* Sweeping $\ell \in \{6, 4, 3, 2, 1, 0\}$ across `16` curves (`16..28b`, `64` instances per $\ell$), does `HNP` recovery undergo a sharp phase transition right at the Minkowski/Gaussian-Heuristic boundary $\|v_{\text{target}}\|_2 / \text{GH}(L) = 1$, collapsing to **`0/64` (`0.0%`)** verified recoveries with $\|v_{\text{target}}\|_2 / \text{GH}(L) > 1$ on `64/64` cold uniform-nonce ($\ell = 0$) instances `[pcc:unverified]`?
  - *(2B)* Across `8` cold prime-order curves (`16..22b`, `8` trials/curve, $L \in \{1, 4, 16, 64\}$), does live `W = 16` `r`-adding multi-target Pollard $\rho$ confirm: (a) exact Kuhn–Struik $1/\sqrt{L}$ first-target parallel depth speedup (`~2x, 4x, 8x`) while total group ops stay $\ge \Omega(\sqrt{N})$, (b) exact $\Theta(\sqrt{L N})$ sequential Kuhn–Struik all-$L$-target total work (amortized $\Theta(\sqrt{N / L})$ per target, OLS $\alpha_N \approx 0.50$), and (c) exact `~1.00x` fixed-target $Q_1$ invariance in the presence of $L - 1$ decoys `[pcc:unverified]`?
- **Q3 (Simultaneous Montgomery `B`-Way Batch Inversion vs $\Omega(\sqrt{N})$ Exponent Invariance & Core Lean 4 Certification):**
  - *(3A)* Across `10` cold prime-order curves (`16..24b`, `4` targets/curve = `40` targets $\times$ `4` batch sizes $B \in \{1, 4, 16, 64\}$ = `160` verified solves), does exact Montgomery simultaneous `B`-way batch inversion (`1` inv + `3(B-1)` muls, `100%` cross-checked against $B$ individual inversions) cut amortized `ops30` and wall-time per step by `~3x..6x` at $B = 64$ while preserving the exact $\Omega(\sqrt{N})$ group-operation scaling exponent ($\alpha_N \approx 0.50$ across all $B$) `[pcc:unverified]`?
  - *(3B)* Can we formally prove all five structural mechanisms in zero-dep core Lean 4 (`v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only, `lake build < 15 s`) `[pcc:unverified]`?

## 2. Shared Curve Generation & Cost Model

- **Curve Corpus:** Every curve $E: y^2 = x^3 + A x + B_c \pmod p$ is generated deterministically from `SEEDS.json` (`splitmix64-v1`) with exact prime $p$ of bit-length $b$, non-singular discriminant $4 A^3 + 27 B_c^2 \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\}$, exact prime order $N = \#E(\mathbb{F}_p)$ certified via Hasse-interval BSGS + deterministic Miller–Rabin (`N != p`, non-anomalous), and verified generator $G \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ with $[N]G = \mathcal{O}$.
- **Shared Field-Op Cost Model:** Exact counted $\mathbb{F}_p$ (and $\mathbb{F}_N$) arithmetic tracking `fmul` (modular multiplications/squarings), `finv` (modular inversions), and `ops30 = fmul + 30 * finv`, alongside median wall time (`wall_ms`).

## 3. Panel 1 — Positive Controls: Linear-Recurrence `ECDSA` & Biased-Nonce `HNP`

### 3.1 Control 1A — Live Linear-Recurrence `ECDSA` (`24` Curves `16..32b`, `120` Targets)
- Curves: `24` prime-order curves `[16, 16, 18, 18, 20, 20, 22, 22, 24, 24, 25, 25, 26, 26, 27, 27, 28, 28, 29, 29, 30, 30, 32, 32]`, `5` secret keys $d \in [2, N-2]$ per curve (`120` instances).
- For each instance, sample LCG parameters $(a, b)$ and initial nonce $k_0$, generate `4` valid verified ECDSA signatures $(r_i, s_i, z_i)$ with $k_{i+1} = (a k_i + b) \bmod N$, and run BOTH attacks:
  1. **Known-`(a, b)` `2`-signature linear recovery:**
     $$d_{\text{rec}} = (a s_1 z_0 - s_0 z_1 + b s_0 s_1) \cdot (s_0 r_1 - a s_1 r_0)^{-1} \bmod N.$$
  2. **Unknown-`(a, b)` `4`-signature exact algebraic elimination:**
     Set $u_i = z_i s_i^{-1}$, $v_i = r_i s_i^{-1}$, $\alpha_i = u_{i+1} - u_i$, $\beta_i = v_{i+1} - v_i$ ($i = 0, 1, 2$). Eliminating $b$ ($\Delta k_1 = a \Delta k_0, \Delta k_2 = a \Delta k_1$) and $a$ ($\Delta k_0 \Delta k_2 - \Delta k_1^2 = 0$) yields the exact quadratic $C_2 d^2 + C_1 d + C_0 \equiv 0 \pmod N$ with $C_2 = \beta_0 \beta_2 - \beta_1^2$, $C_1 = \alpha_0 \beta_2 + \alpha_2 \beta_0 - 2 \alpha_1 \beta_1$, $C_0 = \alpha_0 \alpha_2 - \alpha_1^2$, solved via Tonelli–Shanks mod $N$ and disambiguated by $[d_{\text{rec}}]G == Q$.
- **Matched Cold Baseline:** Run `2` live verified `W = 16` Pollard $\rho$ solves per curve (`48` total across `16..32b`) to measure exact speedup ratios `rho_ops30 / rec_ops30` and OLS scaling slopes.

### 3.2 Control 1B — Live Biased-Nonce `HNP` via Zero-Dep `LLL` + Babai Nearest-Plane `CVP` (`16` Curves `16..28b`)
- Curves: `16` prime-order curves `[16, 16, 18, 18, 20, 20, 22, 22, 24, 24, 25, 26, 26, 27, 28, 28]`, `4` independent instances per curve (`64` instances per leakage $\ell$).
- Signature count: $m = \lceil (b + 10) / 3 \rceil + 3$ (`12` at `16b` to `16` at `28b`), ensuring $m \ell > \log_2 N + 6$ for all $\ell \in \{6, 4, 3\}$.
- Nonce generation: uniform $k_i \in [1, N-1]$ with known top $\ell$-bit prefix $c_i = \lfloor k_i / B_\ell \rfloor B_\ell$ ($B_\ell = \lceil N / 2^\ell \rceil$) and unknown remainder $\tilde{k}_i = k_i - c_i \in [0, B_\ell - 1]$. Centering $e_i = \tilde{k}_i - \lfloor B_\ell / 2 \rfloor$ gives $|e_i| \le B_\ell / 2 \approx N / 2^{\ell+1}$ and $t_i d + w_i \equiv e_i \pmod N$.
- **Lattice Solver:** Exact `i128` row-operation `LLL` ($\delta = 0.99$, `f64` Gram–Schmidt recomputed from exact `i128` rows with exact integer size reductions and Lovász swaps) executing BOTH:
  - **Boneh–Venkatesan $(m+1)\times(m+1)$ lattice + Babai Nearest-Plane `CVP`** on target $u = (-S w_0, \dots, -S w_{m-1}, -N)$ (with column $m$ scaled by $2$, $S = 2^{\ell+1}$), and
  - **Kannan $(m+2)\times(m+2)$ embedded `HNP` lattice** $B \in \mathbb{Z}^{(m+2)\times(m+2)}$ with exact $\det(L) = S^m \cdot 2 \cdot N^{m+1}$ (or $S^m N^{m+1}$ unscaled $d$-column), recording exact $\|v_{\text{target}}\|_2$, $\text{GH}(L) = \sqrt{\frac{m+2}{2\pi e}} (\det L)^{1/(m+2)}$, ratio $\|v_{\text{target}}\|_2 / \text{GH}(L)$, `LLL` swaps, and verified `[d_rec]G == Q`.

## 4. Panel 2 — The $\ell \to 0$ `HNP` Leakage Cliff & Cold Multi-Target Kuhn–Struik Scaling

### 4.1 Panel 2A — Leakage Cliff Sweep ($\ell \in \{6, 4, 3, 2, 1, 0\}$)
- Reuses the `16` prime-order curves (`16..28b`, `4` instances/curve = `64` instances per $\ell$, `384` total `HNP` lattice runs).
- At $\ell = 0$, $B_0 = N$, $c_i = 0$, and $k_i \in [1, N-1]$ is a completely uniform cold ECDSA nonce (`64/64` cold instances).
- Records per-$\ell$ exact key recovery rate, Babai-CVP recovery rate, Kannan-SVP recovery rate, mean/min/max $\|v_{\text{target}}\|_2 / \text{GH}(L)$, and fraction of instances with $\|v_{\text{target}}\|_2 / \text{GH}(L) > 1$.

### 4.2 Panel 2B — Live Multi-Target `L`-Instance Pollard $\rho$ Shootout (`16..22b`, $L \in \{1, 4, 16, 64\}$)
- Curves: `8` prime-order curves `[16, 16, 18, 18, 20, 20, 22, 22]`, `8` independent trials per `(curve, L)` (`256` total multi-target runs, `100%` verified `[k_rec]G == Q_j`).
- Two complementary live `W = 16` `r`-adding protocols on identical cold target sets $\{Q_1, \dots, Q_L\}$:
  1. **Simultaneous Lockstep Multi-Target Rho (`1` base walker on $G$ + $L$ target walkers on $Q_1, \dots, Q_L$, pure $G$-steps $M_w = [u_w]G$):**
     - Measures **(a) First-target hit depth (rounds per walker)** verifying exact $1/\sqrt{L}$ speedup (`~2x, 4x, 8x` for $L = 4, 16, 64$) alongside total group operations $(L+1)\cdot r_{\text{first}} \ge \Omega(\sqrt{N})$, and
     - Measures **(c) Fixed-target $Q_1$ hit depth** in the presence of $L - 1$ independent decoy targets, verifying exact `~1.00x` invariance (`0%` gain for a fixed target).
  2. **Sequential Kuhn–Struik (2001) All-$L$-Target Rho (shared growing known-log table):**
     - Measures **(b) All-$L$-targets total group steps** verifying exact $\Theta(\sqrt{L N})$ scaling (`~sqrt(L)` inflation vs $L = 1$) and **amortized steps per target** $\Theta(\sqrt{N / L})$ (`~2x, 4x, 8x` asymptotic amortization) with OLS exponent $\alpha_N \approx 0.50$ in $N$ across all $L \in \{1, 4, 16, 64\}$.

## 5. Panel 3 — Simultaneous Montgomery `B`-Way Batch Inversion vs $\Omega(\sqrt{N})$ Invariance (`16..24b`)

- Curves: `10` prime-order curves `[16, 16, 18, 18, 20, 20, 22, 22, 24, 24]`, `4` cold targets per curve (`40` targets $\times$ `4` batch sizes $B \in \{1, 4, 16, 64\}$ = `160` verified `[k_rec]G == Q` solves, `3` timing repeats each).
- **Exactness Cross-Check:** `256` random batches per curve per $B \in \{1, 4, 16, 64\}$ verifying `montgomery_batch_inv` matches $B$ individual modular inversions bit-for-bit and obeys exact `1 inv + 3(B - 1) mul` field-operation count.
- **Parallel `B`-Lane `W = 16` Pollard $\rho$:** Advances $B$ independent lanes simultaneously per batch using one shared flat open-addressed collision table (zero DP tail bias), measuring exact `group_steps`, `fmul`, `finv`, `ops30`, median `wall_ms`, `ops30/step`, `ns/step`, speedup vs $B = 1$, and OLS scaling exponent $\alpha_N$ of `group_steps`, `ops30`, and `wall_ms` vs $N$ for every $B \in \{1, 4, 16, 64\}$.

## 6. Lean 4 Formalization (`lean/EcdsaLatticeRecurrenceVsCold.lean`)

- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only, `lake build < 15 s`), formalizing:
  1. Exact `ECDSA` verification & nonce-reuse collapse over any abstract field `FieldLike F`,
  2. Linear-recurrence algebraic elimination for BOTH known-`(a, b)` (`2` signatures, closed-form unique `d`) AND unknown-`(a, b)` (`4` signatures, exact quadratic $C_2 d^2 + C_1 d + C_0 = 0$ + back-recovery of $(a, b)$ + at-most-2-roots bound),
  3. `HNP` lattice inclusion, exact lower-triangular determinant $\det(L) = S^m N^{m+1}$, centered target-norm bound $\|v_{\text{target}}\|^2 \le (m + 2) N^2$, and the $\ell = 0$ Minkowski non-separation / zero-information-gain inequality,
  4. Kuhn–Struik multi-target work conservation (parallel $1/\sqrt{L}$ depth, GGM $\Omega(\sqrt{N})$ first-target total-work AM-GM lower bound, all-$L$ telescoping $\Omega(\sqrt{L N})$ total work, and fixed-target $Q_1$ invariance),
  5. Constructive Montgomery `B`-way simultaneous batch inversion exactness (`montBatchInv zs` satisfies `inv_i * z_i = 1` for all $i$), exact `3(B - 1)` muls + `1` inv operation count, strict amortization bound $\in (3M, I)$, and $\Omega(\sqrt{N})$ group-op exponent invariance.

## 7. Invalidating & Censoring Conditions
- Any curve failing primality of $p$ or $N = \#E(\mathbb{F}_p)$ or $[N]G \ne \mathcal{O}$ invalidates the corpus.
- Any ECDSA signature failing verification or any Panel 1A recovery failing `[d_rec]G == Q` invalidates Panel 1A.
- Any Panel 1B/2A recovered key failing `[d_rec]G == Q` or any non-integer drift in LLL unimodular row operations invalidates `HNP`.
- Any Panel 2B or Panel 3 ECDLP solve failing `[k_rec]G == Q` or any Montgomery batch inversion mismatch vs individual `mod_inv` invalidates Panels 2B/3.
- Any `sorry`, custom axiom, or `native_decide` invalidates the Lean 4 formalization.
- Any benchmark command exceeding wall timeout is recorded censored and never silently dropped.
