# Protocol: Prime-Field `E(F_p)` Multivariate MinRank, Kipnis–Shamir Kernel Linearization & Support-Minors Obstruction (`PRIME-MULTIVARIATE-MINRANK-KIPNIS-SHAMIR-SUPPORT-MINORS-EC-20261225`)

- **Study ID:** `PRIME-MULTIVARIATE-MINRANK-KIPNIS-SHAMIR-SUPPORT-MINORS-EC-20261225`
- **Expspec ID:** `EXP-PMQR-001`
- **Branch:** `research/prime-minrank-kipnis-shamir-support-minors-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only), public synthetic prime-order curves and synthetic matrix pencils only.

## 1. Research Question

MinRank ($\operatorname{rank}(M_0 + \sum_{i=1}^K x_i M_i) \le r$) breaks HFE, Rainbow, and low-rank bilinear quadratic systems via **Kipnis–Shamir (`KS`) kernel linearization** and **Bardet–Briaud–Bros–Gaborit–Neiger–Ruatta–Tillich Support-Minors (`SM`) modeling**. We test rigorously whether encoding prime-order $E(\mathbb{F}_p)$ scalar multiplication $[k]G = Q$ (via Semaev $S_3$ symmetric quadratic-form pencils, coordinate Hankel/moment pencils $H_m(k)$, or target-coupled coordinate pencils) drops the matrix rank below full rank ($r \ll n$) to enable a Support-Minors or Kipnis–Shamir sub-$\rho$ attack—or whether cold prime-order $E(\mathbb{F}_p)$ preserves full rank ($\operatorname{rank} = m$, zero MinRank defect) with exponential $\binom{n}{r}$ Support-Minors blowup `[pcc:unverified]`:

- **Q1 (Panel 1 — Live Support-Minors `r = 1, 2` & Kipnis–Shamir Positive Control A):** Across `24` primes (`12b..20b`), does our zero-dep exact Support-Minors (`SM`) engine recover `24/24` (`100.0%`) planted rank-`1` (`n = 5, K = 4`, `50 x 25`) and `24/24` (`100.0%`) planted rank-`2` (`n = 6, K = 4`, `120 x 75`) secrets $x^*$ in $O(1)$ (`OLS` slope $\approx 0.00 \ll 0.50$ in $\log_2 p$) with `48/48` (`100.0%`) Kipnis–Shamir (`KS`) kernel verification $M(x^*) v = 0, v \ne 0$ `[pcc:unverified]`?
- **Q2 (Panel 2 — Live $\mathbb{F}_p^+$ Additive-DLP Rank-`1` & HFE-Style Symmetric Rank-`2` Positive Control B):** Across `24` primes (`12b..20b`), do (i) the $\mathbb{F}_p^+$ additive-DLP rank-`1` pencil (`det [[G, Q], [1, k]] = 0` and $3 \times 3$ rank-`1` Support-Minors recovery) and (ii) HFE-style symmetric rank-`2` quadratic-form pencils (`n = 6, K = 4`) achieve `24/24` + `24/24` (`100.0%`) exact $O(1)$ secret recovery (`OLS` slope $\approx 0.00 \ll 0.50$) `[pcc:unverified]`?
- **Q3 (Panel 3 — Cold Prime-Order `E(F_p)` Full-Rank Pencil & Support-Minors Wall):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`), do (3A) `28,000` Semaev $S_3$ $4 \times 4$ symmetric quadratic-form matrices exhibit `0` secret-$k$-specific rank drops (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits), (3B) `84/84` (`100.0%`) coordinate Hankel pencils $H_m(k)$ ($m \in \{6, 8, 12\}$) maintain full rank $m$ with `0/28` curves admitting any non-trivial Support-Minors $r \le 2$ kernel, and (3C) exact Support-Minors system dimensions across $n \in \{6, 8, 10, 12, 16, 20\}$ confirm exponential $2^n$ blowup at $r = n/2$ and degree-1 underdetermination at $r = n - 2$ `[pcc:unverified]`?
- **Q4 (Panel 4 — End-to-End Live Benchmarks):** Comparing `minrank_sm_r1_control`, `minrank_sm_r2_hfe_control`, `cold_ec_pollard_rho_w16_neg` (`112/112` solves), `cold_ec_support_minors_pencil_probe`, and `cold_ec_hankel_minrank_probe`, do the controls solve `100%` in $O(1)$ while both cold EC MinRank probes solve `0/28` and Pollard $\rho$ remains the exact $O(\sqrt{N})$ (`OLS ~ 0.50`), $O(1)$-RAM baseline `[pcc:unverified]`?
- **Q5 (Panel 5 — Machine-Checked Core Lean 4 Formalization):** Can we prove `>= 120` constructive zero-dependency theorems (`0 sorry`, `[propext, Quot.sound]` only, `lake build < 15 s`) in `lean/MinRankKipnisShamirSupportMinorsEcWall.lean` covering `2x2` & `3x3` determinant multilinearity, outer-product rank-`1` vanishing, exact `3x3` Laplace/Support-Minors syzygy, Kipnis–Shamir kernel singularity, $\mathbb{F}_p^+$ rank-`1` collapse vs full-rank non-singularity wall, constructive $4^m \le (2m+1)\binom{2m}{m}$ Support-Minors exponential blowup, $\Omega(\sqrt{N})$ generic wall, and $2^{256}$ secp256k1 arithmetic certification `[pcc:unverified]`?

## 2. Panel 1: Live Support-Minors `r = 1, 2` & Kipnis–Shamir Positive Control A (`24` Primes `12b..20b`)

### 2.1 Prime Corpus (`24` Primes)
Deterministically sampled from `SEEDS.json` (`panel1_prime_gen`) across bit-lengths:
`[12, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18, 19, 19, 20, 20]` (`24` distinct primes).

### 2.2 Support-Minors Modeling & Kipnis–Shamir Verification
For a matrix pencil $M(x) = M_0 + \sum_{k=1}^K x_k M_k \in \mathbb{F}_p^{n \times n}$ with planted secret $x^* \in \mathbb{F}_p^K$ and $\operatorname{rank}(M(x^*)) = r$:
1. **Rank-`1` Control (`n = 5, K = 4`):** Plant $M(x^*) = u v^T$ ($u, v \in (\mathbb{F}_p^*)^5$) by setting $M_0 = u v^T - \sum_{k=1}^4 x^*_k M_k$. Form the exact Support-Minors linear system over $(K+1)\binom{5}{1} = 25$ unknowns $(z_{0,T}, z_{1,T}, \dots, z_{4,T})$ and $5\binom{5}{2} = 50$ equations:
   $$\sum_{t=0}^{r} (-1)^t \left( (M_0)_{i, j_t} z_{0, J \setminus \{j_t\}} + \sum_{k=1}^K (M_k)_{i, j_t} z_{k, J \setminus \{j_t\}} \right) = 0.$$
   Extract the unique 1D right kernel via exact Gaussian elimination over $\mathbb{F}_p$, recover $x^{\text{rec}}_k = z_{k, T^*} / z_{0, T^*}$, verify $x^{\text{rec}} = x^*$ (`24/24`), verify exact $\operatorname{rank}(M(x^{\text{rec}})) = 1$, and verify a non-zero Kipnis–Shamir kernel vector $M(x^{\text{rec}}) v = 0, v \ne 0$ (`24/24`).
2. **Rank-`2` Control (`n = 6, K = 4`):** Plant $M(x^*) = u_1 v_1^T + u_2 v_2^T$ (linearly independent $u_1, u_2$ and $v_1, v_2$). Form the exact Support-Minors linear system over $(K+1)\binom{6}{2} = 75$ unknowns and $6\binom{6}{3} = 120$ equations, extract the unique 1D kernel, recover $x^{\text{rec}} = x^*$ (`24/24`), verify $\operatorname{rank}(M(x^{\text{rec}})) = 2$, and verify a non-zero Kipnis–Shamir kernel vector $M(x^{\text{rec}}) v = 0, v \ne 0$ (`24/24`).
3. Measure exact `fmul`, `finv`, `ops30 = fmul + 30 * finv`, `wall_ms`, and OLS log-log slope vs $\log_2(p)$ (expected $\approx 0.00 \ll 0.50$).

## 3. Panel 2: Live $\mathbb{F}_p^+$ Additive-DLP Rank-`1` & HFE-Style Symmetric Rank-`2` Control B (`24` Primes `12b..20b`)

Across the same `24` primes (`12b..20b`):
1. **$\mathbb{F}_p^+$ Additive-DLP Rank-`1` Pencil:** Given public $G \in \mathbb{F}_p^*$ and $Q = k G \pmod p$ (secret $k \in [2, p-2]$):
   - Verify exact $2 \times 2$ canonical collapse $\det \begin{pmatrix} G & Q \\ 1 & k \end{pmatrix} = 0$ and Kipnis–Shamir kernel $v = (-k, 1)^T$.
   - Form the public-only $3 \times 3$ rank-`1` pencil $M(x) = (G \cdot u v^T - Q \cdot M_1) + x (G \cdot M_1)$ (using $\mathbb{F}_p$-ring bilinearity on public $G, Q$), solve via exact Support-Minors `r = 1` (`9 x 6` linear system -> unique 1D kernel), recover $k^{\text{rec}} = k$ (`24/24`), and verify $k^{\text{rec}} G \equiv Q \pmod p$ in $O(1)$.
2. **HFE-Style Symmetric Rank-`2` Quadratic-Form Pencil (`n = 6, K = 4`):** Construct symmetric matrices $M_1, \dots, M_4 \in \operatorname{Sym}_6(\mathbb{F}_p)$ and symmetric rank-`2` form $R = u_1 u_1^T + \lambda u_2 u_2^T$, setting $M_0 = R - \sum_{k=1}^4 x^*_k M_k \in \operatorname{Sym}_6(\mathbb{F}_p)$. Solve via exact Support-Minors `r = 2` (`120 x 75` -> unique 1D kernel), verify `24/24` exact $x^*$, symmetry $M(x^*)^T = M(x^*)$, $\operatorname{rank}(M(x^*)) = 2$, Kipnis–Shamir kernel $M(x^*) v = 0$, and OLS `ops30` slope $\approx 0.00 \ll 0.50$.

## 4. Panel 3: Cold Prime-Order `E(F_p)` Full-Rank Pencil & Support-Minors Wall (`28` Cold Curves `12b..18b`)

### 4.1 Cold Prime-Order Curve Corpus (`28` Curves)
Deterministically sampled from `SEEDS.json` (`panel3_curve_gen`): `4` distinct prime-order curves at each bit-length $b \in \{12, 13, 14, 15, 16, 17, 18\}$ (`28` total), each non-anomalous ($N \ne p$), $4a^3 + 27b^2 \not\equiv 0$, $j(E) \notin \{0, 1728\}$, with exact prime order $N = \#E(\mathbb{F}_p)$ certified via Hasse-interval BSGS + `[N]G == O` + deterministic Miller–Rabin.

### 4.2 Sub-Panels 3A, 3B, 3C
- **3A (Semaev `S_3` Symmetric Quadratic-Form Pencil Audit, `28,000` Cold Targets):** On `28` curves $\times$ `1,000` scalar-blind cold targets $Q = [k]G$, construct the exact $4 \times 4$ symmetric matrix $M_{S_3}(x_Q)$ in basis $[1, x_1, x_2, x_1 x_2]$ such that $v^T M_{S_3}(x_Q) v \equiv S_3(x_1, x_2, x_Q)$ (verified identically on `28,000/28,000` targets). Audit:
  - Exact $\operatorname{rank}(M_{S_3}(x_Q))$ and $\det(M_{S_3}(x_Q))$, confirming zero secret-$k$-specific rank drops (determinant depends solely on public $(a, b, x_Q)$ and is identically invariant under $k \mapsto N - k$).
  - Receiver-operating `AUC` of $\det(M_{S_3}(x_Q))/p$ predicting $\operatorname{lsb}(k)$ and $k < N/2$ (null `0.500`), plus Miller–Madow bias-corrected mutual information `MI_bc` (bits) between $(\det \bmod 8,\, \text{Legendre}(\det))$ and $(k \bmod 8,\, \operatorname{msb}(k))$ (null `0.000` bits).
- **3B (Cold `E(F_p)` Coordinate Hankel/Moment Pencil $H_m(k)$ & Target-Coupled Pencil Full-Rank Wall):**
  - For $m \in \{6, 8, 12\}$ across all `28` cold curves (`84` pencils), construct $H_m(k)_{i,j} = x([k + i + j]G)$ and compute exact $\mathbb{F}_p$ rank. Verify `84/84` (`100.0%`) full rank ($\operatorname{rank} = m$, `0` MinRank defects, `0` non-trivial Kipnis–Shamir kernels).
  - For each of the `28` cold curves, construct the $6 \times 6$ target-coupled shifted coordinate pencil $M_0 + \sum_{t=1}^4 x_t M_t$ where $(M_0)_{i,j} = x(Q + [i+j]G)$ and $(M_t)_{i,j} = x([17t + i + j]G)$, and run exact Support-Minors at `r = 1` (`90 x 30`) and `r = 2` (`120 x 75`). Verify `0/28` curves admit ANY non-trivial Support-Minors kernel (`100%` full column rank).
- **3C (Support-Minors Combinatorial Blowup Calibration):** Compute exact `u128` system dimensions $\text{cols} = (K+1)\binom{n}{r}$ and $\text{rows} = n\binom{n}{r+1}$ across $n \in \{6, 8, 10, 12, 16, 20\}$ (with $K = n$) at $r = n/2$ (exponential $2^n$ blowup) and $r = n - 2$ (strict degree-1 underdetermination $\text{rows} < \text{cols}$).

## 5. Panel 4: End-to-End Live Benchmarks

Compare live under the shared `ops30 = fmul + 30 * finv` and wall-time harness:
1. `minrank_sm_r1_control` (`24/24` verified, $O(1)$ in $\log_2 p$)
2. `minrank_sm_r2_hfe_control` (`24/24` verified, $O(1)$ in $\log_2 p$)
3. `cold_ec_pollard_rho_w16_neg` (`112/112` verified across `28` curves $\times$ `4` targets, $O(\sqrt{N})$, $O(1)$ RAM)
4. `cold_ec_support_minors_pencil_probe` (`0/28` cold solves — full rank, zero kernel)
5. `cold_ec_hankel_minrank_probe` (`0/28` cold solves — `84/84` full rank)

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

File `lean/MinRankKipnisShamirSupportMinorsEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `>= 120` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `lake build < 15 s`).

## 7. Invalidating & Censoring Conditions
- Any Panel 1 or Panel 2 positive control failing `100%` exact secret recovery or Kipnis–Shamir kernel verification invalidates the MinRank engine.
- Any `S_3` quadratic-form identity mismatch ($v^T M_{S_3}(x_Q) v \ne S_3(x_1, x_2, x_Q)$) or Pollard $\rho$ solve failing $[k_{\text{rec}}]G = Q$ invalidates Panel 3/4.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates Panel 5.
- Any step exceeding its timeout is recorded censored and never silently dropped.
