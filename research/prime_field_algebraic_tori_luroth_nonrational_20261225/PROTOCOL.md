# Protocol: Algebraic Tori (`T_2(F_p)` LUC Cayley Map & `T_6(F_p)` XTR/CEILIDH Birational Rationality) vs Genus-`1` Prime-Field `E(F_p)` Lüroth Non-Rationality & Maximal `F_p`-Linear-Complexity Wall (`PRIME-ALGEBRAIC-TORI-T2-T6-LUROTH-NONRATIONAL-EC-20261225`)

- **Study ID:** `PRIME-ALGEBRAIC-TORI-T2-T6-LUROTH-NONRATIONAL-EC-20261225`
- **Expspec ID:** `EXP-PXT6-001`
- **Branch:** `research/prime-algebraic-tori-luroth-nonrational-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, AUC, MI, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` theorems, `0 sorry`), public synthetic primes and ordinary prime-order curves only.

## 1. Core Scientific Question

Algebraic tori $T_2(\mathbb{F}_p) \subset \mathbb{F}_{p^2}^*$ (order $p + 1$) and $T_6(\mathbb{F}_p) \subset \mathbb{F}_{p^6}^*$ (order $p^2 - p + 1$) are cryptographically used cyclic groups that live naturally inside multiplicative extension fields. Because they are **rational algebraic varieties** ($\mathbb{A}^1 \dashrightarrow T_2$ via the Cayley map; $\mathbb{A}^2 \dashrightarrow T_6$ via Rubin–Silverberg `CEILIDH`), their elements admit lossless birational compression (`2x` for $T_2$, `3x` for $T_6$), their Frobenius traces obey **constant-order linear recurrences** (`LC = 2` Lucas for $T_2$, `LC = 3` `XTR` for $T_6$), and their prime-order subgroups fall to **sub-rho index calculus** via small-norm Gaussian/number-field lifts.

By contrast, a genus-$1$ elliptic curve $E(\mathbb{F}_p)$ of prime order $N$ admits **no non-constant rational map** $\mathbb{P}^1 \to E$ (Lüroth / Riemann–Hurwitz obstruction). We test and formally prove how this geometric rationality chasm separates algebraic tori from prime-order $E(\mathbb{F}_p)$ across five linked panels:

- **Q1 (Positive Control A — `T_2(F_p)` Rationality, `LC = 2` Lucas, & Live Sub-Rho `Z[i]` Index Calculus):** Across `20` primes (`12b..22b`, $p \equiv 3 \pmod 4$) with large prime-order subgroup $N \mid (p + 1)$, does our zero-dep Rust engine verify `100.0%` (`2,000/2,000`) exact Cayley birational bijection, `100.0%` exact `2`-term Lucas trace recurrence with exact $\mathbb{F}_p$-Berlekamp–Massey `LC == 2`, and `20/20` (`100.0%`) live `Z[i]` smooth-norm index-calculus solves achieving OLS scaling exponent `< 0.35 << 0.50` versus matched $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ (`~0.50`) `[pcc:unverified]`?
- **Q2 (Positive Control B — `T_6(F_p)` `XTR` `LC = 3` & Rubin–Silverberg `CEILIDH` `3x` Birationality):** Across `16` primes (`8b..14b`, $p \equiv 2 \pmod 3$), does our zero-dep $\mathbb{F}_{p^6}$ tower verify `100.0%` exact `XTR` `3`-term $\mathbb{F}_{p^2}$-linear trace recurrence across `> 1,000` powers with exact $\mathbb{F}_{p^2}$-Berlekamp–Massey `LC == 3`, and `100.0%` (`1,600/1,600`) exact Rubin–Silverberg `CEILIDH` birational compression $\psi: \mathbb{A}^2(\mathbb{F}_p) \leftrightarrow T_6(\mathbb{F}_p)$ (`3x` compression, $\psi(u, v)^{p^2 - p + 1} = 1$) `[pcc:unverified]`?
- **Q3 (Core Cold `E(F_p)` Non-Rationality & Maximal `F_p`-Linear-Complexity Wall):** On `16` exhaustive prime-order curves (`9b..11b`, $N \in [500, 2053]$), does exact $\mathbb{F}_p$-Berlekamp–Massey on the full nonzero abscissa period $x_k = x([k]G)$ ($k = 1, \dots, N-1$) saturate `LC / N in [0.49, 0.51]` (`OLS ~ 1.00`, `R^2 > 0.999`) on `16/16` curves? And on `28` cold prime-order curves (`12b..18b`, `28,000` points), do low-order linear recurrences ($d \in \{2, 3, 4, 8\}$) fail on `0/28` curves (`~1/p` random next-term hit rate) while Cayley-style trace embeddings into $T_2(\mathbb{F}_p)$ leak zero discrete-log information (`AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits) `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks):** Head-to-head across `20` $T_2(\mathbb{F}_p)$ subgroups and `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`), does live $T_2$ `Z[i]` index calculus (`20/20`, `OLS < 0.35`) beat $T_2$ $W = 16$ Pollard $\rho$ (`~0.50`), while on cold $E(\mathbb{F}_p)$ curves $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ (`112/112` verified across `4` seeds/curve, `OLS ~ 0.50`, $O(1)$ RAM) beats both `ec_xtr_recurrence_probe` (`0/28` recoveries) and `ec_t2_cayley_transfer_probe` (`0/28` recoveries) `[pcc:unverified]`?
- **Q5 (Zero-Dependency Core Lean 4 Formalization):** Can we machine-check `>= 105` constructive theorems (`0 sorry`, zero external deps, `leanprover/lean4:v4.34.1`, `< 15 s` build) certifying the $T_2$ Cayley norm-$1$ algebraic identities, $T_2$ Lucas `2`-term recurrence, $T_6$ `XTR` `3`-term Vieta recurrence and `CEILIDH` quadric norm-$1$ theorem, Riemann–Hurwitz / Lüroth non-rationality of genus-$1$ curves, and the linear-complexity vs constant-order recurrence separation wall `[pcc:unverified]`?

## 2. Panel 1 — Positive Control A: `T_2(F_p)` Cayley Bijection, Lucas `LC = 2`, & Live Sub-Rho `Z[i]` Index Calculus

### 2.1 Corpus (`20` Primes `12b..22b`)
Deterministically sampled from `SEEDS.json` (`panel1_t2_primes`) at bit-lengths `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 22]`.
Each prime $p$ satisfies:
- $p \equiv 3 \pmod 4$, so $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$ and $T_2(\mathbb{F}_p) = \{a + b i : a^2 + b^2 \equiv 1 \pmod p\}$ has order $p + 1$,
- $N = (p + 1) / 4$ is strictly prime (prime-order subgroup $\langle g \rangle \subset T_2(\mathbb{F}_p)$ with cofactor $c = 4$, ensuring $4 \mid c$ so Gaussian units $\{\pm 1, \pm i\}$ and the ramified prime $1 + i$ vanish identically under $(\cdot)^c$).

### 2.2 Sub-Checks & Solvers
1. **Cayley Bijection (`2,000` points):** Across `20` primes $\times$ `100` random $t \in \mathbb{F}_p$, compute $(a, b) = \text{Cayley}(t) = ((t^2 - 1)/(t^2 + 1), 2t/(t^2 + 1)) \bmod p$. Verify $a^2 + b^2 \equiv 1 \pmod p$ and inverse recovery $t_{\text{rec}} = b / (1 - a) \equiv t \pmod p$ (`2,000/2,000` required).
2. **Lucas `2`-Term Linear Recurrence & `LC_{F_p} = 2`:** On generator $g$ of order $N$, compute trace $t_n = \text{Tr}(g^n) = 2 a_n \in \mathbb{F}_p$ for $n = 0, \dots, 127$. Verify $t_{n+1} \equiv t_1 t_n - t_{n-1} \pmod p$ for all $1 \le n \le 126$ (`2,520/2,520`), and run exact $\mathbb{F}_p$ Berlekamp–Massey on $t_0, \dots, t_{63}$ verifying `LC == 2` on `20/20` primes.
3. **Live `Z[i]` Smooth-Norm Index Calculus (`t2_torus_zi_ic_control`):**
   - Factor base $\mathcal{FB}(B)$ consists of split primes $q \equiv 1 \pmod 4$, $q \le B$ with Gaussian prime factor $\pi_q = a_q + b_q i$ ($a_q^2 + b_q^2 = q$) and smoothness bound $B = \max(37, \lceil \exp(0.62 \sqrt{\ln p \cdot \ln \ln p}) \rceil)$.
   - For random exponents $r$, compute $\gamma = g^r \in T_2(\mathbb{F}_p)$ and its exact Cayley coordinate $t = -b / (1 - a) \in \mathbb{F}_p$ so $\varphi(t + i) = (t - i)/(t + i) = \gamma$.
   - Run 2D Gauss lattice reduction on $\{(p, 0), (t, 1)\}$ to obtain a shortest vector $(u, v)$ with $u \equiv t v \pmod p$, divide out $d = \gcd(|u|, |v|)$ (preserving $\varphi(u + vi) = \gamma$), giving Gaussian norm $u^2 + v^2 = O(p)$ free of inert primes $q \equiv 3 \pmod 4$.
   - Factor $u^2 + v^2$ over $\{2\} \cup \mathcal{FB}(B)$; on full smoothness, record the sparse linear relation $\sum_j s_j e_j x_j \equiv 4 r \pmod N$.
   - Solve the resulting sparse linear system mod $N$ via minimum-weight pivot Gaussian elimination for $x_j = \log_g(\varphi(\pi_j)^4) \bmod N$, then descend target $h = g^{k_{\text{secret}}}$ via $h \cdot g^r$ to recover exact $k_{\text{rec}}$ and verify $g^{k_{\text{rec}}} == h$.
   - Measure total IC steps (relation trials + descent trials + sparse elimination pivots/ops) and `group_equiv_ops` vs matched $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ (`t2_torus_pollard_rho`, `20` primes $\times$ `4` seeds = `80` verified solves).

## 3. Panel 2 — Positive Control B: `T_6(F_p)` `XTR` `LC = 3` & `CEILIDH` `3x` Birationality

### 3.1 Corpus (`16` Primes `8b..14b`)
Deterministically sampled from `SEEDS.json` (`panel2_t6_primes`) at bit-lengths `[8, 8, 9, 9, 10, 10, 10, 11, 11, 11, 12, 12, 12, 13, 13, 14]`, all satisfying $p \equiv 2 \pmod 3$ ($p > 3$, so $-3$ is strictly a quadratic non-residue mod $p$).
- Construct $\mathbb{F}_{p^2} = \mathbb{F}_p[\sigma]/(\sigma^2 + 3)$ ($\sigma^p = -\sigma$),
- Find the smallest irreducible depressed cubic $f_3(x) = x^3 + r x + s$ over $\mathbb{F}_p$, defining $\mathbb{F}_{p^3} = \mathbb{F}_p[x]/(f_3(x))$,
- Construct the compositum $\mathbb{F}_{p^6} = \mathbb{F}_{p^3}[\sigma]/(\sigma^2 + 3)$ (`6` $\mathbb{F}_p$-coordinates).

### 3.2 Sub-Checks
1. **Rubin–Silverberg `CEILIDH` Birational Map (`1,600` points):** For `16` primes $\times$ `100` valid $(u, v) \in \mathbb{A}^2(\mathbb{F}_p)$ with $\eta = 1 + u x + v x^2 \in \mathbb{F}_{p^3}$ having $\text{Tr}(\eta) \ne 0$ and $S_2(\eta) \ne 0$:
   - Compute $\lambda = -2\,\text{Tr}(\eta) / S_2(\eta) \in \mathbb{F}_p^*$, $\beta = 1 + \lambda \eta \in \mathbb{F}_{p^3}$ (verifying $S_2(\beta) = 3$), and $\psi(u, v) = (\beta + \sigma)/(\beta - \sigma) \in \mathbb{F}_{p^6}^*$.
   - Verify $\psi(u, v)^{p^2 - p + 1} == 1$, $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^3}}(\psi(u, v)) == 1$, $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^2}}(\psi(u, v)) == 1$, and exact inverse recovery $\psi^{-1}(\psi(u, v)) == (u, v)$ via $\beta = \sigma(\gamma + 1)/(\gamma - 1)$, $u = a_1 / (a_0 - 1)$, $v = a_2 / (a_0 - 1)$ (`1,600/1,600`, `3x` compression `6 -> 2` $\mathbb{F}_p$-elements).
2. **`XTR` `3`-Term Recurrence & `LC_{F_{p^2}} = 3`:** For each of the `16` primes, choose $g \in T_6(\mathbb{F}_p)$ with $g \notin \mathbb{F}_{p^2}^*$, $g \notin \mathbb{F}_{p^3}^*$, and distinct $\mathbb{F}_{p^2}$-conjugates $\{g, g^{p^2}, g^{p^4}\}$. Compute $c_n = \text{Tr}_{\mathbb{F}_{p^6}/\mathbb{F}_{p^2}}(g^n) = g^n + g^{n p^2} + g^{n p^4} \in \mathbb{F}_{p^2}$ for $n = 0, \dots, 79$ (`1,280` powers; `1,232` recurrence checks). Verify $c_{n+3} == c_1 c_{n+2} - c_1^p c_{n+1} + c_n$ in $\mathbb{F}_{p^2}$ (`100.0%`) and exact $\mathbb{F}_{p^2}$-field Berlekamp–Massey `LC == 3` on `16/16` primes.

## 4. Panel 3 — Core Cold Prime-Field `E(F_p)` Non-Rationality & `F_p`-Linear-Recurrence Wall Audit

### 4.1 Panel 3A: Exhaustive Full-Period $\mathbb{F}_p$-Berlekamp–Massey (`16` Prime-Order Curves, `9b..11b`, $N \in [500, 2053]$)
- Sample `16` ordinary prime-order curves $E(\mathbb{F}_p)$ ($N = \#E(\mathbb{F}_p)$ prime, $N \ne p$, $j \notin \{0, 1728\}$) spanning the `16` order bands in `SEEDS.json` (`N in [500, 2053]`).
- Compute the full nonzero abscissa sequence $x_k = x([k]G) \in \mathbb{F}_p$ ($k = 1, \dots, N - 1$) and run exact $\mathbb{F}_p$-Berlekamp–Massey.
- Measure `LC_{F_p}(x_k)`, ratio `LC / N`, and OLS log-log slope of `LC` vs $N$ (with $R^2$).

### 4.2 Panel 3B: Low-Order Recurrence & Rational Cayley-Embedding Leakage Audit (`28` Cold Curves `12b..18b`, `28,000` Points)
- Sample `28` cold ordinary prime-order curves ($4$ per bit-length `12..18b`, $p \equiv 3 \pmod 4$, $N$ prime, $N \ne p$, $j \notin \{0, 1728\}$).
- **Low-order recurrence test ($d \in \{2, 3, 4, 8\}$):** On `1,000` consecutive multiples per curve (`28,000` points total), solve the unique $d$-term $\mathbb{F}_p$-recurrence on a non-singular $2d$-term window and measure exact next-term prediction hits across the remaining points. Compare against the `~1/p` random baseline and verify `0/28` curves obey any recurrence of order $d \in \{2, 3, 4, 8\}$.
- **Cayley rational-embedding leakage test (`28,000` cold targets):** For `1,000` scalar-blind targets $Q_m = [k_m]G$ per curve (`28,000` total), map $x(Q_m) \mapsto \gamma_m = \text{Cayley}(x(Q_m)) \in T_2(\mathbb{F}_p)$, compute ROC-AUC of normalized Cayley trace $\text{Tr}(\gamma_m)/p$ against $\text{LSB}(k_m)$ and Miller–Madow bias-corrected mutual information $\text{MI}_{\text{bc}}$ across `8` trace bins and the $T_2$ quadratic parity character $((a + 1)/p)$ (calibrated against the $T_2(\mathbb{F}_p)$ positive control where $((a+1)/p)$ recovers $T_2$ parity with `MI = 1.000` bit).

## 5. Panel 4 — End-to-End Live Benchmarks (`20` `T_2` Controls + `28` Cold `E(F_p)` Curves)

Five head-to-head arms:
1. `t2_torus_zi_ic_control`: `20/20` prime-order $T_2(\mathbb{F}_p)$ subgroup solves via live `Z[i]` smooth-norm index calculus (`100%` verified $g^{k_{\text{rec}}} = h$).
2. `t2_torus_pollard_rho`: `20` $T_2(\mathbb{F}_p)$ subgroups $\times$ `4` seeds = `80/80` verified matched $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ solves.
3. `cold_ec_pollard_rho_w16_neg`: `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`) $\times$ `4` seeds = `112/112` verified $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ solves ($O(1)$ RAM).
4. `ec_xtr_recurrence_probe`: Attempts to fit a `3`-term `XTR`-style linear recurrence on $x([k]G)$ across `28` cold curves and recover $k$ from recurrence-based characteristic/index stepping (`0/28` expected).
5. `ec_t2_cayley_transfer_probe`: Embeds $(G, Q) \mapsto (\text{Cayley}(x(G)), \text{Cayley}(x(Q))) \in T_2(\mathbb{F}_p)$, solves the induced $T_2(\mathbb{F}_p)$ DLP with our live `Z[i]` IC engine, and tests $[\pm k_{T_2}]G == Q$ across all `28` cold curves (`0/28` expected).

## 6. Panel 5 — Core Lean 4 Formalization (`lean/AlgebraicToriLurothNonRationalityWall.lean`)

- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 105` public theorems, `0 sorry`, standard axioms only, `< 15 s` build.
- Formalizes: (1) $T_2$ Cayley norm-$1$ identities & inverse birationality, (2) $T_2$ Lucas `2`-term trace recurrence, (3) $T_6$ `XTR` `3`-term Vieta recurrence & `CEILIDH` quadric norm-$1$ theorem, (4) Riemann–Hurwitz / Lüroth non-rationality of genus-$1$ curves (no non-constant $\mathbb{P}^1 \to E$), (5) maximal `LC >= N/2` vs constant-order recurrence separation wall, and (6) `Z[i]` Gauss-norm halving & generic square-root barrier.

## 7. Invalidation & Censoring Conditions
- Any Cayley bijection failure, Lucas/`XTR` recurrence failure, `CEILIDH` compression/order failure, or `T_2`/`E(F_p)` DLP verification failure (`g^k != h` or `[k]G != Q`) invalidates the corresponding panel.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 5.
- Any step exceeding timeout is recorded censored and never silently dropped.
