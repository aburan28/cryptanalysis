# Protocol: Complex Multiplication Hilbert Class Polynomials `H_D(X)`, Endomorphism Discriminant `D = t^2 - 4p`, Brauer–Siegel Class-Number Growth `h(D_0) ~ sqrt(p)`, and the `ECPP`-vs-`ECDLP` Complexity Asymmetry on Prime-Field `E(F_p)` (`PRIME-CM-HILBERT-CLASS-POLY-BRAUER-SIEGEL-EC-20261225`)

- **Study ID:** `PRIME-CM-HILBERT-CLASS-POLY-BRAUER-SIEGEL-EC-20261225`
- **Expspec ID:** `EXP-PCMH-001`
- **Branch:** `research/prime-cm-hilbert-brauer-siegel-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` public theorems, `0 sorry`), deterministic synthetic prime-field curves and primes only.

## 1. Core Scientific Question

Why do small-$|D|$ Complex Multiplication (CM) Hilbert class polynomials $H_D(X)$ and Cornacchia's algorithm ($4p = t^2 + |D| v^2$) enable polynomial-time $\tilde{O}(\log^4 p)$ Elliptic Curve Primality Proving (`ECPP` / Atkin–Morain) and constant-factor `GLV` speedups, yet fail to yield any sub-$\rho$ exponent advantage for ECDLP on cold prime-order $E(\mathbb{F}_p)$?

We test both halves of the structural dichotomy simultaneously:
1. **Cold Brauer–Siegel Class-Number Blowup:** Cold prime-order $E(\mathbb{F}_p)$ curves exhibit Frobenius endomorphism discriminants $D = t^2 - 4p = v^2 D_0$ with small conductor $v = O(1)$, fundamental discriminant $|D_0| = \Theta(p)$, and exact reduced-form class number $h(D_0) = \Theta(\sqrt{p})$, forcing $\deg(H_{D_0}) = h(D_0) = \Omega(\sqrt{p})$ and integer bit-size $\Omega(p \log p)$ — strictly avoiding every small-$|D|$ Hilbert class polynomial (`|D| <= 163`) and rendering any CM class-group or $H_{D_0}$ computation at least as expensive as Pollard $\rho$ while yielding zero DLP relations `[pcc:unverified]`.
2. **Small-$|D|$ Automorphism Cap (`h(D) = 1`):** Even when $h(D) = 1$ ($|D| \in \{3, 4\}$, $j \in \{0, 1728\}$), CM automorphisms $|\mathrm{Aut}(E)| \in \{4, 6\}$ compress Pollard $\rho$ by at most a strict constant factor $\le \sqrt{6} \approx 2.449\times$ (`~2.0x..2.45x` vs unquotiented $\rho$, `~1.41x..1.73x` vs $\langle -1 \rangle$-$\rho$) with an identical $\sim 0.50$ scaling exponent on cold uniform scalars, while `2D-GLV` reaches $O(N^{1/4})$ strictly on planted short-box scalars ($|k_i| \le N^{1/4}$) and collapses back to $\Theta(N^{1/2})$ on cold uniform scalars `[pcc:unverified]`.
3. **`ECPP` vs `ECDLP` Asymmetry:** `ECPP` succeeds in polynomial time because the prover is *free to choose* small-$|D|$ CM curves $E/\mathbb{F}_p$ via Cornacchia and $H_D(X) \bmod p$ until a smooth cofactor $m = c \cdot q$ appears with $q > (p^{1/4} + 1)^2$, whereas an ECDLP solver is given a *fixed* cold prime-order $E(\mathbb{F}_p)$ with immutable $|D_0| = \Theta(p)$ and $h(D_0) = \Theta(\sqrt{p})$ `[pcc:unverified]`.

## 2. Panel 1 — Positive Control A: Exact Cornacchia `4p = t^2 + |D| v^2`, Exact Hilbert Class Polynomials `H_D(X)` (`h = 1, 2`), & Live Atkin–Morain `ECPP` Certificate Chains

### 2.1 Exact Cornacchia & Hilbert Class Polynomial Corpus (`100` Exact CM Prime Constructions across `20` Discriminants)
- Implement exact zero-dependency Cornacchia's algorithm solving $4p = t^2 + |D| v^2$ in `u128` via Tonelli–Shanks square root mod $p$, parity alignment $x_0 \equiv D \pmod 2$, and Euclidean reduction below $2\sqrt{p}$.
- Encode exact integer Hilbert class polynomials $H_D(X) \in \mathbb{Z}[X]$ for:
  - **All `13` class-number-`1` imaginary quadratic orders:** $D \in \{-3, -4, -7, -8, -11, -12, -16, -19, -27, -28, -43, -67, -163\}$ (`H_D(X) = X - j_D`),
  - **`7` class-number-`2` fundamental discriminants:** $D \in \{-15, -20, -24, -35, -40, -51, -52\}$ (`H_D(X) = X^2 + c_1 X + c_0`).
- Sample `5` distinct splitting primes (`14b..20b`, deterministic from `SEEDS.json`) per discriminant (`13 * 5 + 7 * 5 = 100` primes, well above `60+`). For every prime $p$:
  1. Solve $4p = t^2 + |D| v^2$ via Cornacchia and verify exact integer identity.
  2. Find root $j \in \mathbb{F}_p$ of $H_D(X) \equiv 0 \pmod p$ (linear for $h = 1$, quadratic via Tonelli–Shanks for $h = 2$).
  3. Construct $E_j / \mathbb{F}_p$ and its twists, compute exact $\#E(\mathbb{F}_p)$ via independent exact BSGS point counting, and verify `100/100` exact CM trace match $\#E(\mathbb{F}_p) \in \{p + 1 \pm t\}$ (or the 4/6 CM twist traces for $D \in \{-4, -3\}$).

### 2.2 Live Atkin–Morain `ECPP` Primality Proving (`20` Primes, `20b..44b`)
- Deterministic prime bit-lengths from `SEEDS.json`:
  `[20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 41, 41, 42, 42, 43, 43, 44, 44, 44]`.
- For each prime $p$, run live Atkin–Morain `ECPP` down to deterministic trial-division base primes $\le 10{,}000$:
  - Iterate over the `20` small-$|D|$ discriminants (`h = 1, 2`), solve $4N = t^2 + |D| v^2$, test candidate orders $m$ for largest prime factor $q$ satisfying strict descent $q < N$ and the exact Goldwasser–Kilian bound $q > (\lceil N^{1/4} \rceil + 1)^2$.
  - Construct $E / \mathbb{F}_N$ from $H_D(X) \bmod N$, find $P \in E(\mathbb{F}_N)$ with $[m]P = \mathcal{O}$ and $[m/q]P \ne \mathcal{O}$, emit the certificate link $(N, D, A, B, m, q, P)$, and recurse on $q$.
- Run an independent `verify_ecpp_chain` auditor over all `20` certificate chains verifying `100%` of links (`P in E`, `[m]P == O`, `[m/q]P != O`, `q | m`, `q > (ceil(N^{1/4}) + 1)^2`, chain continuity `q_i == N_{i+1}`, and deterministic base prime).
- Record chain depth ($O(\log p)$), discriminant/curve trials per step ($O(\mathrm{polylog}\,p)$), and total prove/verify wall time.

## 3. Panel 2 — Positive Control B: Small-`|D|` CM Curves `j = 0` (`D = -3`, `h = 1`) and `j = 1728` (`D = -4`, `h = 1`)

### 3.1 Matched CM Curve Corpus (`24` Curves, `12b..18b`)
- **`12` curves with `j = 0` ($E: y^2 = x^3 + b$, $D = -3$, $h = 1$):** bit-lengths `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 18]`, $p \equiv 1 \pmod 3$, strictly prime curve order $N = \#E(\mathbb{F}_p)$ (cofactor `1`), exact order-3 automorphism $\phi(x, y) = (\beta x, y)$ with eigenvalue $\lambda^2 + \lambda + 1 \equiv 0 \pmod N$, $|\mathrm{Aut}(E)| = 6$ ($\mu_6$).
- **`12` curves with `j = 1728` ($E: y^2 = x^3 + a x$, $D = -4$, $h = 1$):** bit-lengths `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 18]`, $p \equiv 1 \pmod 4$, exact minimal cofactor `2` (because $(0, 0) \in E(\mathbb{F}_p)[2]$ for every $y^2 = x^3 + a x$) with strictly prime subgroup order $N = \#E(\mathbb{F}_p) / 2$ ($N \equiv 1 \pmod 4$), exact order-4 automorphism $\psi(x, y) = (-x, i y)$ preserving $E[N]$ with eigenvalue $\lambda^2 + 1 \equiv 0 \pmod N$, $|\mathrm{Aut}(E)| = 4$ ($\mu_4$).
- Verify `24/24` exact `H_{-3}(0) == 0`, `H_{-4}(1728) == 0`, and $\phi(G) == [\lambda]G$ / $\psi(G) == [\lambda]G$.

### 3.2 Measurements on the `24` CM Curves
1. **Exact Orbit-Rho Speedup (`4` seeds/curve = `96` verified solves per solver):**
   - `std_rho_w16`: unquotiented Teske $W = 16$ Pollard $\rho$ (reference `1.0x`),
   - `neg_rho_w16`: $\langle -1 \rangle$-orbit canonicalized Teske $W = 16$ Pollard $\rho$ with deterministic 2-cycle guard (expected `~1.41x` vs `std_rho_w16`),
   - `cm_orbit_rho_w16`: $\mu_6$-orbit (`j = 0`) / $\mu_4$-orbit (`j = 1728`) canonicalized Teske $W = 16$ Pollard $\rho$ with deterministic 2-cycle guard (expected `~2.45x` on `j = 0` and `~2.00x` on `j = 1728` vs `std_rho_w16`, and `~1.73x` / `~1.41x` vs `neg_rho_w16`), all with identical `~0.50` OLS scaling slope and `100%` `[k_rec]G == Q` verification.
2. **`2D-GLV` Planted Short-Box vs Cold Uniform Control (`24` curves):**
   - **Planted short-box scalar:** $k_{\text{short}} = (k_1 + k_2 \lambda) \bmod N$ with $k_1, k_2 \in [1, \lfloor N^{1/4} \rfloor]$ solved by exact `2D-GLV` BSGS in $O(N^{1/4})$ steps (`OLS ~ 0.25`).
   - **Cold uniform scalar:** $k_{\text{cold}} \xleftarrow{\$} [2, N-2]$ solved by exact Babai-decomposed `2D-GLV` BSGS ($|k_1|, |k_2| \le \lceil \sqrt{N} \rceil$) in $\Theta(N^{1/2})$ steps (`OLS ~ 0.50`), confirming zero exponent gain on cold scalars even at $h(D) = 1$.

## 4. Panel 3 — Core Cold Prime-Field `E(F_p)` Fundamental Discriminant `D_0`, Exact Class Number `h(D_0)` Brauer–Siegel Audit, & Small-`|D|` Avoidance (`32` Cold Prime-Order Curves, `12b..20b`)

- Sample `32` cold prime-order $E(\mathbb{F}_p)$ curves across `[12x4, 13x4, 14x4, 15x4, 16x4, 17x4, 18x4, 19x2, 20x2]` bits (`28` curves at `12b..18b` + `4` curves at `19b..20b`) with random nonsingular $(a, b)$ and NO filter on $j(E)$ or $|D|$.
- For each curve:
  1. Compute exact Frobenius trace $t = p + 1 - N$, discriminant $D = t^2 - 4p < 0$, and exact fundamental factorization $D = v^2 D_0$ (maximal conductor $v \ge 1$, fundamental discriminant $D_0 < 0$).
  2. Enumerate **all** reduced primitive positive-definite binary quadratic forms $(a, b, c)$ of discriminant $D_0$ (`b^2 - 4ac = D_0`, `-a < b <= a <= c`, `b >= 0` when `a = c`, `gcd(a, |b|, c) = 1`) to obtain the **exact class number $h(D_0)$** and exact Enge height sum $S_{\text{inv}}(D_0) = \sum (1/a)$.
  3. Compute exact Hilbert class polynomial degree $\deg(H_{D_0}) = h(D_0)$, mod-$p$ storage lower bound $h(D_0) \log_2 p$, and integer coefficient bit-size estimate $h(D_0) \cdot \frac{\pi \sqrt{|D_0|}}{\ln 2} S_{\text{inv}}(D_0)$.
  4. Audit small-$|D|$ hits (`|D| <= 163`, and `|D_0| <= 163`) and fit exact OLS log-log slopes (`95%` bootstrap CIs, `2000` resamples) of $\log_2 |D_0|$, $\log_2 h(D_0)$, $\log_2(h(D_0) \log_2 p)$, and $\log_2(\text{total\_bits}(H_{D_0}))$ vs $\log_2 p$.
  5. Compute Pearson correlation $r$ between $h(D_0)/\sqrt{p}$ and normalized empirical Pollard-$\rho$ work $S_\rho = \text{steps}/\sqrt{N}$ across the `28` cold curves (`12b..18b`).

## 5. Panel 4 — End-to-End Live ECDLP Benchmarks (`28` Cold `12b..18b` + `24` Matched CM `12b..18b`)

Shared field-operation cost model: `fmul_eq = fmul + 30 * finv` (`I = 30 M`), plus exact wall time (`ms`) and `100%` verification `[k_rec]G == Q`. Compare head-to-head:
1. **`cold_pollard_rho_w16_neg`** (`28` cold curves $\times$ `4` seeds = `112` verified solves; plus unquotiented `cold_pollard_rho_w16_std` `112` solves as reference): `OLS ~ 0.50`.
2. **`cm_orbit_rho_w16`** (`24` `j = 0/1728` CM curves $\times$ `4` seeds = `96` verified solves): `~2.0x..2.45x` constant speedup over unquotiented $\rho$ (`~1.41x..1.73x` over $\langle -1 \rangle$-$\rho$), identical `~0.50` OLS slope.
3. **`cm_class_group_form_enum_cost`** (`28` cold curves): exact counted arithmetic cost of full $h(D_0)$ reduced-form enumeration + balanced product-tree degree-$h(D_0)$ polynomial construction for $H_{D_0}(X) \bmod p$ — scales at `>= 0.50` with massive overhead and produces `0/28` DLP relations.
4. **`s3_ic_m2`** (`28` cold curves, `28` verified solves): genuine prime-field Semaev $S_3$ $m = 2$ index calculus with unknown-log factor base $|\mathcal{F}| = \lceil 2 N^{1/3} \rceil$, batched subtraction/Semaev-$S_3$ probing (verifying $S_3(x_i, x_j, x_R) = 0$ on every relation), and exact signed-graph potential union-find cycle closure (`OLS ~ 5/6 = 0.833`, losing `28/28` to Pollard $\rho$).

Report exact OLS log-log slopes with `2000`-resample bootstrap `95%` CIs (`[pcc:unverified]`), `fmul_eq`, wall time, and win rates.

## 6. Panel 5 — Core Lean 4 Formalization (`lean/CmHilbertBrauerSiegel.lean`)

- Zero external dependencies, `leanprover/lean4:v4.34.1`, `>= 105` public `theorem`s, `0 sorry`, `0 axiom`, `0 native_decide`, `< 15 s` build time.
- Certifies: (1) Cornacchia `4*p = t^2 + d*v^2`, Hasse bound `t^2 < 4*p`, and twist/conductor algebra; (2) exact `SL_2(Z)` discriminant invariance of binary quadratic forms under `S`, `T_k`, and general `Mat2` with `det = +-1`, plus reduced-form positivity & bound `3*a^2 <= |D_0|`; (3) constructive integer Goldwasser–Kilian / Atkin–Morain `ECPP` primality-certificate soundness and multi-step certificate-chain induction (`p_0` prime); (4) `|Aut(E)| <= 6` orbit-rho compression cap (`<= sqrt(6)`), `2D-GLV` planted-vs-cold AM-GM dichotomy, and Brauer–Siegel `H_{D_0}` degree/bit-size blowup vs `ECPP` halving depth.

## 7. Invalidating & Censoring Conditions
- Any failed Cornacchia identity, failed CM `#E(F_p)` match (`< 100/100`), or failed independent `ECPP` certificate link (`< 20/20`) invalidates Panel 1.
- Any failed `H_D(j) == 0`, failed endomorphism check, or failed `[k_rec]G == Q` solve across Panels 2 or 4 invalidates the respective panel.
- Any class-number unit-test mismatch against known Heegner (`h = 1`) and `h = 2, 3, 4, 5` discriminants invalidates Panel 3.
- Any `sorry`, custom `axiom`, `native_decide`, or build failure invalidates Panel 5.
