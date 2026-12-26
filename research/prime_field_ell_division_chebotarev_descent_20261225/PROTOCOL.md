# Protocol: Prime-Field `E(F_p)` Explicit `ell`-Division Polynomial `F_ell(X; x(Q))`, Kummer `ell`-Descent & Frobenius/Chebotarev Splitting Rigidity (`PRIME-ELL-DIVISION-CHEBOTAREV-DESCENT-20261225`)

- **Study ID:** `PRIME-ELL-DIVISION-CHEBOTAREV-DESCENT-20261225`
- **Expspec ID:** `EXP-PEDC-001`
- **Branch:** `research/prime-ell-division-chebotarev-descent-20261225`
- **Base Commit:** `1def102cee`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` constructive theorems, `0 sorry`, standard axioms only), public synthetic curves only.

## 1. Research Questions

For a short Weierstrass curve $E: y^2 = x^3 + A x + B$ over $\mathbb{F}_p$ ($p > 7$ prime) and small prime $\ell \in \{2, 3, 5, 7\}$, the exact $\ell$-division fiber polynomial at an affine point $Q = (x_Q, y_Q) \in E(\mathbb{F}_p)$ is the monic degree-$\ell^2$ univariate polynomial
$$F_\ell(X; x_Q) = \phi_\ell(X) - x_Q \cdot \psi_\ell(X)^2 \in \mathbb{F}_p[X],$$
whose roots in $\overline{\mathbb{F}_p}$ are $\{x(Q_0 + T) : T \in E[\ell]\}$ whenever $Q \notin E[2]$ and $[\ell]Q_0 = Q$. We test rigorously whether exact distinct-degree factorization (`DDF`) of $F_\ell(X; x_Q)$ over $\mathbb{F}_p[X]$, scalar invariants of its residual nonlinear factor $G_\ell(X; x_Q) = F_\ell(X; x_Q)/(X - x([\ell^{-1}]Q))$, or $\ell$-division tree walks / pullback factor bases leak discrete-log information or accelerate relation collection on prime-order $E(\mathbb{F}_p)$:

- **Q1 (Panel 1 — Positive Controls: Exact Kummer $\ell$-Descent & Blind $[1/\ell]Q$ Inversion):**
  - *Control 1A:* On `24` non-prime-order curves (`14..20b`, `6` curves per $\ell \in \{2, 3, 5, 7\}$) with $\ell \mid \#E(\mathbb{F}_p)$, does counting $\mathbb{F}_p$-rational roots via $\deg \gcd(X^p - X, F_\ell(X; x_Q))$ achieve `100.0%` precision and `100.0%` recall for classifying $k \equiv 0 \pmod \ell$ (yielding $\ell$ rational roots when $E[\ell](\mathbb{F}_p) \cong \mathbb{Z}/\ell\mathbb{Z}$ or $\ell^2$ when $E[\ell] \subset E(\mathbb{F}_p)$, versus `0` roots whenever $k \not\equiv 0 \pmod \ell$), and `100.0%` full $k \bmod \ell$ recovery via shifted tests $Q - [r]P$ across `1,440` targets `[pcc:unverified]`?
  - *Control 1B:* On `32` prime-order curves (`12..20b`, $\gcd(2\ell, N) = 1$) across all $\ell \in \{2, 3, 5, 7\}$ and `1,280` targets, is $\gcd(X^p - X, F_\ell(X; x_Q))$ ALWAYS linear ($\deg = 1$) with its unique root matching $x([\ell^{-1} \bmod N]Q)$ on `100.0%` of targets without knowing $N$ `[pcc:unverified]`?
- **Q2 (Panel 2 — Prime-Order Frobenius/Chebotarev Splitting Rigidity & Factor-Invariant Pseudorandomness):**
  - *2A:* Across `32` prime-order curves (`12..20b`), $\ell \in \{2, 3, 5, 7\}$, and `64` distinct points $Q = [k]P$ per `(curve, ell)` (`8,192` exact DDF factorizations of degree `4, 9, 25, 49`), is the irreducible degree partition of $G_\ell(X; x_Q)$ `100.0000%` identical across all $Q$ on the same curve (`0` variance, `0.000000` bits mutual information with $k$), AND does it match `100.0000%` of the time the exact **unsign-quotiented $\mathrm{GL}_2(\mathbb{F}_\ell)$** Frobenius orbit lengths on $E[\ell] \setminus \{\mathcal{O}\}$ computed solely from $(E, \psi_\ell, t, p)$ independent of $Q$ `[pcc:unverified]`?
  - *2B:* Across `4,096` points `[k]P` (`8` prime-order curves `14..18b` $\times$ `512` consecutive scalars $k = 1, \dots, 512$, evaluated for all $\ell \in \{2, 3, 5, 7\}$ = `16,384` evaluations), do deterministic scalar invariants of the smallest-degree nonlinear DDF block $H_{d_{\min}}(X)$ of $G_\ell(X; x_Q)$—its trace $\operatorname{tr}(H_{d_{\min}})$, discriminant $\operatorname{disc}(H_{d_{\min}}) \bmod p$, Legendre symbol of the trace $\left(\frac{\operatorname{tr}}{p}\right)$, and Stickelberger discriminant Legendre symbol $\left(\frac{\operatorname{disc}}{p}\right)$—show zero discrete-log leakage (Pearson $r$, binned MI, and length-`512` Walsh-Hadamard peak all within $|Z| < 2.0$ of the `200`-trial permutation null, plus `100.0%` Stickelberger constancy of $\left(\frac{\operatorname{disc}}{p}\right)$) `[pcc:unverified]`?
- **Q3 (Panel 3 — $\ell$-Division Walks & $\ell$-Fiber Pullback Factor Bases vs $W = 16$ Pollard $\rho$, `12..18b`):**
  - What is the exact $\mathbb{F}_p$ `fmul` / `ops30` cost of a blind $[1/\ell]Q$ division step via $\gcd(X^p - X, F_\ell(X; x_Q))$ versus standard affine EC addition across all `32` curves and $\ell \in \{2, 3, 5, 7\}$?
  - What is the exact multiplicative order $\operatorname{ord}_N(\ell)$ across all `32` prime-order curves (confirming $\operatorname{ord}_N(\ell) = \Theta(N)$ with zero short-cycle orbit compression)?
  - On `16` curves (`12..18b`, `16,384` queries each for $m = 2$ and $m = 3$), do $\ell$-pullback (`x([1/ell]P) < L`) or `G_ell` small-trace factor bases yield any relation-rate lift over standard `x`-interval or random bases (`|Z| < 2.0` parity), and on `64/64` matched cold ECDLP targets (`16` curves $\times$ `4` targets), how do an $N$-blind $\ell$-division-augmented Pollard $\rho$ walk (`ell_div_walk_rho`) and an $\ell$-pullback $m = 2$ solver (`ell_pullback_m2`) compare in counted `fmul`, `ops30`, and wall time against matched $W = 16$ Pollard $\rho$ `[pcc:unverified]`?
- **Q4 (Panel 4 — Constructive Lean 4 Formal Verification):**
  - Can we prove `>= 55` constructive theorems (`0 sorry`, zero external dependencies, standard axioms only, `lake build < 15 s` on `leanprover/lean4:v4.34.1`) certifying: (i) Exact $Q_0$-translation Frobenius equivariance and orbit-length invariance across all $Q$, (ii) Exact negation-collision avoidance ($\gcd(2\ell, N) = 1 \implies Q_0 + T \ne -(Q_0 + T')$ and quadratic-twist root exclusion), (iii) Exact Kummer $\ell$-descent soundness ($\ell \mid \#E \implies Q \in [\ell]E \iff \ell \mid k$) vs prime-order index-1 collapse, and (iv) Exact $\ell$-division automorphism conservation for $m$-summand factor-base relations `[pcc:unverified]`?

## 2. Exact Division Polynomials & DDF Engine

For $E: y^2 = f(X) = X^3 + A X + B$ over $\mathbb{F}_p$ ($p > 7$):
- Reduced division polynomials $g_n(X) \in \mathbb{F}_p[X]$ satisfy $\psi_n = g_n$ (odd $n$) and $\psi_n = 2Y g_n$ (even $n$), with $g_0 = 0$, $g_1 = g_2 = 1$, $g_3 = 3 X^4 + 6 A X^2 + 12 B X - A^2$, $g_4 = 2(X^6 + 5 A X^4 + 20 B X^3 - 5 A^2 X^2 - 4 A B X - 8 B^2 - A^3)$, and standard recurrences for $g_5, g_6, g_7, g_8$.
- Univariate numerators and squared denominators:
  - $\ell = 2$: $\psi_2^2 = 4 f(X)$, $\phi_2 = X \psi_2^2 - g_3 = X^4 - 2 A X^2 - 8 B X + A^2$.
  - Odd $\ell \in \{3, 5, 7\}$: $\psi_\ell^2 = g_\ell^2$, $\phi_\ell = X g_\ell^2 - 4 f(X) g_{\ell+1} g_{\ell-1}$.
- Exact fiber polynomial: $F_\ell(X; x_Q) = \phi_\ell(X) - x_Q \psi_\ell(X)^2$, always monic of exact degree $\ell^2 \in \{4, 9, 25, 49\}$.
- Exact Distinct-Degree Factorization (`DDF`) over $\mathbb{F}_p[X]$: computes $u(X) = X^p \bmod G(X)$ and builds the Frobenius map matrix $R_j(X) = u(X)^j \bmod G(X)$ to evaluate $h \mapsto h^p \bmod G$ exactly at every step $d = 1, 2, \dots, \lfloor \deg(g)/2 \rfloor$, extracting $H_d = \gcd(h - X, g)$ (with exact cross-check against direct binary-powering DDF in release unit tests).

## 3. Panels 1–4 Experimental Design

### 3.1 Panel 1 — Positive Controls
- **Control 1A (Kummer $\ell$-Descent, `24` curves, `1,440` targets):** For each $\ell \in \{2, 3, 5, 7\}$, sample `6` non-singular curves over primes of bit-lengths `[14, 15, 16, 17, 18, 20]` with $\ell \mid \#E(\mathbb{F}_p)$ and a base point $P \in E(\mathbb{F}_p)$ of maximal $\ell$-power order (so $P \notin [\ell]E(\mathbb{F}_p)$ and $\operatorname{ord}(P) > 4\ell$). Sample `60` non-2-torsion targets $Q = [k]P$ per curve (`30` with $k \equiv 0 \pmod \ell$, `30` with $k \not\equiv 0 \pmod \ell$). Count $r_Q = \deg \gcd(X^p - X, F_\ell(X; x_Q))$. Verify `r_Q >= ell <=> k % ell == 0` (`100.0%` precision and recall) AND full `k mod ell` recovery by testing $Q - [r]P$ for $r \in \{0, \dots, \ell - 1\}$ (`100.0%` exact recovery).
- **Control 1B (Blind `[1/ell]Q` Inversion, `32` prime-order curves, `1,280` targets):** On all `32` prime-order curves (`12..20b`, bit-lengths `4` each of `{12, 13, 14, 15, 16, 17, 18, 20}`), all $\ell \in \{2, 3, 5, 7\}$, and `10` random targets $Q$ per `(curve, ell)`, compute $h(X) = \gcd(X^p - X, F_\ell(X; x_Q))$ without using $N$. Verify $\deg(h) = 1$ and its unique root equals $x([\ell^{-1} \bmod N]Q)$ on `1,280/1,280` targets.

### 3.2 Panel 2 — Prime-Order Frobenius/Chebotarev Splitting Rigidity & Factor-Invariant Audit
- **2A (Exact Splitting-Pattern Invariance & $\mathrm{GL}_2(\mathbb{F}_\ell)$ Oracle Parity):** On all `32` prime-order curves, all $\ell \in \{2, 3, 5, 7\}$, and `64` distinct points $Q = [k]P$ (`8,192` full DDFs):
  1. Divide $F_\ell(X; x_Q)$ by $(X - x([\ell^{-1}]Q))$ to obtain exact monic $G_\ell(X; x_Q)$ of degree $\ell^2 - 1$.
  2. Run full DDF on $G_\ell(X; x_Q)$ to extract the exact sorted multiset of irreducible factor degrees.
  3. Verify `0` within-curve variance (`100.0000%` identical degree partition across all `64` points, `0.000000` bits MI with $k$).
  4. Independently compute the theoretical **unsign-quotiented $\mathrm{GL}_2(\mathbb{F}_\ell)$** Frobenius orbit-length multiset from $\chi_\ell(\lambda) = \lambda^2 - t\lambda + p \pmod \ell$ (disambiguating repeated-root scalar vs Jordan block strictly from $\psi_\ell(X) \mid (X^{p^d} - X)$, completely independent of $Q$), and verify `8,192/8,192` (`100.0000%`) exact agreement.
- **2B (Factor-Coefficient & Discriminant Pseudorandomness Audit):** On `8` prime-order curves (`14..18b`) and `512` consecutive scalars $k = 1, \dots, 512$ (`4,096` points per $\ell$, `16,384` total evaluations across $\ell \in \{2, 3, 5, 7\}$), extract from the smallest-degree nonlinear DDF block $H_{d_{\min}}(X)$ of $G_\ell(X; x([k]P))$:
  1. `trace_min`: sum of roots of $H_{d_{\min}}(X) \bmod p$,
  2. `disc_mod_p`: exact discriminant $(-1)^{D(D-1)/2} \operatorname{Res}(H_{d_{\min}}, H'_{d_{\min}}) \bmod p$,
  3. `disc_legendre`: Legendre symbol $\left(\frac{\operatorname{disc}(H_{d_{\min}})}{p}\right)$ (cross-checked `100.0%` against Stickelberger $(-1)^{D - r}$),
  4. `trace_legendre`: Legendre symbol $\left(\frac{\operatorname{tr}(H_{d_{\min}})}{p}\right) \in \{-1, 0, +1\}$.
  Compute Pearson $|r|$, `16x16`-binned mutual information `MI(inv, k)`, and exact length-`512` Walsh-Hadamard transform peak on the `sign`/`MSB` sequence, calibrated against `200` random permutations of $k$ (`|Z| < 2.0` confirming zero leakage).

### 3.3 Panel 3 — $\ell$-Division Walks & $\ell$-Pullback Factor Bases vs $W = 16$ Pollard $\rho$
- **3A (Cost Audit):** Across all `32` prime-order curves and $\ell \in \{2, 3, 5, 7\}$ (`16` samples each), count exact `fmul`, `finv`, `ops30 = fmul + 30 * finv` for one blind `[1/ell]Q` step (`gcd(X^p - X, F_ell)` + `y`-sign recovery) vs one affine EC addition (`3 fmul + 1 finv = 33 ops30`).
- **3B (Multiplicative Order Audit):** Across all `32` curves and $\ell \in \{2, 3, 5, 7\}$, compute exact $\operatorname{ord}_N(\ell)$ and index $(N - 1)/\operatorname{ord}_N(\ell)$ via exact factorization of $N - 1$.
- **3C (`m = 2, 3` Pullback Relation Rates & `64/64` Cold Solves on `12..18b`):**
  - On `16` curves (`12..18b`), build four matched-size factor bases (`random`, `x_interval`, `ell2_pullback`, `g2_trace`) of exact size $B_2 = \lfloor \sqrt{N} \rfloor$ (for $m = 2$) and $B_3 = \lfloor 1.5 N^{1/3} \rfloor$ (for $m = 3$), plus `ell3_pullback` and `g3_trace`, and evaluate `1,024` random targets per curve (`16,384` queries each) with pooled two-proportion $Z$-scores (`|Z| < 2.0`).
  - On `64` cold ECDLP targets (`16` curves $\times$ `4` targets), run and verify `[k_rec]G == Q` for: (1) `pollard_rho_w16`, (2) `ell_div_walk_rho` ($W = 16$ walk replacing 1 bucket with blind `[1/2]R` polynomial GCD), and (3) `ell_pullback_m2` ($m = 2$ relation solver with `x([1/2]P) < L` pullback base), comparing counted `fmul`, `ops30`, and wall time.

### 3.4 Panel 4 — Zero-Dependency Core Lean 4 Formalization
- File: `lean/PrimeEllDivisionChebotarevDescent.lean` (`leanprover/lean4:v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only, `lake build < 15 s`).

## 4. Invalidating & Censoring Conditions
- Any Control 1A misclassification (`< 100.0%` precision/recall or `< 100.0%` `k mod ell` recovery) or Control 1B inversion error invalidates Panel 1.
- Any Frobenius-matrix DDF vs direct binary-powering DDF discrepancy, or any curve-level $\mathrm{GL}_2(\mathbb{F}_\ell)$ oracle mismatch, invalidates Panel 2.
- Any failed `[k_rec]G == Q` verification among the `192` cold solves (`64` targets $\times$ `3` solvers) invalidates Panel 3.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
