# Protocol: Prime-Field Schoof–Elkies `ell`-Torsion Asymmetry (`PRIME-SCHOOF-ELKIES-TORSION-ASYMMETRY-20261225`)

- **Study ID:** `PRIME-SCHOOF-ELKIES-TORSION-ASYMMETRY-20261225`
- **Expspec ID:** `EXP-PSET-001`
- **Branch:** `research/prime-schoof-elkies-torsion-asymmetry-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 65` theorems, `0 sorry`), public synthetic curves only.

## 1. Core Scientific Question

Schoof–Elkies–Atkin (`SEA`) computes the exact group order $\#E(\mathbb{F}_p) = p + 1 - t_E$ of **any** prime-field elliptic curve in polynomial time $O(\log^4 p)$ by recovering $t_E \bmod \ell$ for small primes $\ell \in \{2, 3, 5, 7, 11, 13, \dots\}$ inside the division-polynomial ring $R_\ell = \mathbb{F}_p[x]/(\tilde\psi_\ell(x))$ and splitting Elkies eigenfactors $f_\ell(x) \mid \tilde\psi_\ell(x)$ of degree $(\ell - 1)/2$. Why can the exact same polynomial-time $\ell$-torsion machinery ($\tilde\psi_\ell$, $R_\ell$, Elkies eigenfactors $f_\ell(x)$) **not** recover $k \bmod \ell$ for a prime-order ECDLP target $Q = [k]G$ (and solve ECDLP via CRT in polynomial time)?

We address this question with three preregistered empirical panels and a zero-dependency Lean 4 formalization:

- **Q1 (Positive Controls — Live Schoof/Elkies `t_E mod ell` & Composite Pohlig–Hellman `k mod ell`):** Does our zero-dependency Rust Schoof engine recover exact $t_E \bmod \ell$ across $\ell \in \{2, 3, 5, 7, 11, 13\}$, exact CRT group order $\#E(\mathbb{F}_p) = p + 1 - t_E$ on `24/24` prime-order curves (`12..20b`), and `120/120` exact Elkies–Atkin splitting correspondence; AND on `16` cyclic composite-order curves (`14..20b`) with $15{,}015 = 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \mid \#E(\mathbb{F}_p)$, do both Pohlig–Hellman (`160/160`) and the $\ell$-division root-count detector (`deg gcd(x^p - x, phi_ell - x(Q) psi_ell^2)`) recover $k \bmod \ell$ and detect $k \equiv 0 \pmod \ell$ with `100.0%` accuracy `[pcc:unverified]`?
- **Q2 (Prime-Order `E(F_p)` $\ell$-Division Preimage Rigidity & Elkies Eigenfactor Statistical Blindness):** On cold prime-order $E(\mathbb{F}_p)$ (`24` curves `12..20b`, $\gcd(N, \ell) = 1$ for all $\ell \in \{2, 3, 5, 7, 11, 13\}$), does the degree-$\ell^2$ $\ell$-multiplication equation $\phi_\ell(x) - x(Q)\psi_\ell^{\mathrm{den}}(x) = 0$ have **exact root count `1`** (equal to $x([\ell^{-1} \bmod N]Q)$) on `100.0%` of `1,968` targets spanning all residue classes $k \bmod \ell$, AND do `6` observables derived from $\psi_\ell(x(Q))$, Elkies eigenfactors $f_\ell(x(Q))$, Legendre symbols, and $x([\ell]Q) - x(Q)$ across `24,576` points (`1,024`/curve) exhibit zero mutual information (`MI ~ 0.000`), null $\chi^2$/$Z$-scores, and `AUC ~ 0.500` `[pcc:unverified]`?
- **Q3 (Polynomial-Time `SEA`/Schoof vs $\Omega(\sqrt{N})$ Cold Pollard $\rho$ Scaling Contrast & Lean 4 Obstruction):** Across `12..20b`, how sharply does the polylogarithmic scaling of live Schoof point-counting contrast against matched cold $W = 16$ Pollard $\rho$ (`64/64` verified `[k_rec]G == Q`, OLS slope $\hat\alpha_\rho \approx 0.50$), and can we certify the complete algebraic mechanism (`Hom(Z/NZ, Z/ell Z) = 0`, `k + N` residue non-invariance, unique $\ell$-division preimage rigidity, Elkies discriminant splitting criterion, and Schoof CRT trace uniqueness) in zero-dependency core Lean 4 `v4.34.1` with `>= 65` theorems and `0 sorry` `[pcc:unverified]`?

## 2. Panel 1: Positive Controls — Live Schoof/Elkies & Composite Pohlig–Hellman

### 2.1 Control 1A — Live Zero-Dep Schoof $\ell$-Torsion Trace Recovery & Elkies Splitting (`24` Prime-Order Curves `12..20b`)
Deterministically sampled from `SEEDS.json` (`panel1a_prime_curves`) across bit-lengths:
`[12, 12, 13, 13, 14, 14, 14, 15, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18, 18, 19, 19, 20, 20, 20]`.
Each curve $E: y^2 = x^3 + A x + B$ over $\mathbb{F}_p$ ($p$ prime of exact bit-length $b$, $4A^3 + 27B^2 \not\equiv 0 \pmod p$, $j \notin \{0, 1728\}$) has strictly prime group order $N = \#E(\mathbb{F}_p) > 13$ (hence $\gcd(N, \ell) = 1$ for all $\ell \in \{2, 3, 5, 7, 11, 13\}$), independently verified by exact naive/BSGS point counting.

For every curve:
1. Compute reduced division polynomials $\tilde\psi_m(x)$ ($m \le 15$) and multiplication numerators/denominators $\phi_m(x), \tilde\omega_m(x)$ over $\mathbb{F}_p[x]$ from scratch (verified against affine scalar multiplication $[m]P$ in unit tests).
2. For $\ell = 2$: compute $\gcd(x^p - x \bmod F(x), F(x))$ where $F(x) = x^3 + Ax + B$; $t_E \equiv 0 \pmod 2$ iff degree $\ge 1$.
3. For each odd $\ell \in \{3, 5, 7, 11, 13\}$: work inside $R_\ell = \mathbb{F}_p[x]/(\tilde\psi_\ell(x))$ ($\deg \tilde\psi_\ell = (\ell^2 - 1)/2 \le 84$), compute $\pi(x, y) = (x^p, F^{(p-1)/2} y)$ and $\pi^2(x, y) = (x^{p^2}, y^{p^2})$, and solve $\pi^2(P) + [p_\ell]P = [t_\ell]\pi(P)$ in $R_\ell$ to recover $t_E \bmod \ell$.
4. Reconstruct $t_E \in [-2\sqrt{p}, 2\sqrt{p}]$ via CRT modulo $M = \prod_{\ell \in \{2,3,5,7,11,13\}} \ell = 30{,}030 > 4\sqrt{p}$ (valid for all $p < 2^{25}$) and verify `#E_schoof == p + 1 - t_E == N_exact` on **`24/24`** (`100.0%`) curves.
5. **Elkies–Atkin Splitting Criterion (`120` `(curve, odd ell)` pairs):** For every odd $\ell \in \{3, 5, 7, 11, 13\}$, compute $\Delta_\ell = (t_E^2 - 4p) \bmod \ell$ and its Legendre symbol $\chi_\ell = \left(\frac{\Delta_\ell}{\ell}\right) \in \{-1, 0, +1\}$:
   - When $\chi_\ell = +1$ (split Elkies): extract both distinct monic $\mathbb{F}_p$-rational Elkies eigenfactors $f_{\ell, 1}(x), f_{\ell, 2}(x) \mid \tilde\psi_\ell(x)$ of exact degree $(\ell - 1)/2$ via $\gcd(\pi - [\lambda_i], \tilde\psi_\ell)$ and verify $f_{\ell, 1} \cdot f_{\ell, 2} \mid \tilde\psi_\ell$ and $\gcd(f_{\ell, 1}, f_{\ell, 2}) = 1$.
   - When $\chi_\ell = 0$ (ramified/scalar Elkies): extract an $\mathbb{F}_p$-rational Elkies eigenfactor $f_\ell(x) \mid \tilde\psi_\ell(x)$ of exact degree $(\ell - 1)/2$.
   - When $\chi_\ell = -1$ (Atkin inert): perform exact Distinct-Degree Factorization of $\tilde\psi_\ell(x)$ over $\mathbb{F}_p$ and verify **zero** $\mathbb{F}_p$-rational factors of degree $(\ell - 1)/2$ (all irreducible factors share a single degree $d \nmid (\ell - 1)/2$).
   Verify `120/120` (`100.0%`) exact agreement between $\chi_\ell \in \{0, +1\}$ and existence of an $\mathbb{F}_p$-rational Elkies eigenfactor $f_\ell(x)$ of degree $(\ell - 1)/2$ (and `100.0%` exact split-Elkies `chi == +1 <=> 2 distinct eigenfactors`).

### 2.2 Control 1B — Live Composite-Order $\ell \mid \#E$ Pohlig–Hellman & $\ell$-Divisibility Detector (`16` Composite Curves `14..20b`, `160/160` Verified)
Deterministically sampled from `SEEDS.json` (`panel1b_composite_curves`) across bit-lengths:
`[14, 14, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18, 19, 19, 20, 20]`.
Each composite curve $E(\mathbb{F}_p)$ satisfies $15{,}015 = 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \mid \#E(\mathbb{F}_p)$, has cyclic $E[\ell](\mathbb{F}_p) \cong \mathbb{Z}/\ell\mathbb{Z}$ for all $\ell \in \{3, 5, 7, 11, 13\}$, and has a verified generator $G$ of full group order $N_c = \#E(\mathbb{F}_p)$ (ensuring $\ell \mid \mathrm{ord}(G)$).

For each of the `16` curves and each $\ell \in \{3, 5, 7, 11, 13\}$ (`80` pairs), sample `2` deterministic targets $Q = [k]G$ with $y(Q) \neq 0$ (`160` targets total: `80` with $k \equiv 0 \pmod \ell$ and `80` with $k \not\equiv 0 \pmod \ell$):
1. **Pohlig–Hellman `k mod ell`:** Compute $G_\ell = [N_c / \ell]G$ and $Q_\ell = [N_c / \ell]Q$, solve $Q_\ell = [r]G_\ell$ in $O(\sqrt{\ell})$ via BSGS, and verify `r == k mod ell` on **`160/160`** (`100.0%`) targets.
2. **$\ell$-Division Root-Count Detector:** Compute $d_{\text{roots}} = \deg \gcd(x^p - x \bmod P_{\ell, Q}(x),\; P_{\ell, Q}(x))$ where $P_{\ell, Q}(x) = \phi_\ell(x) - x(Q)\tilde\psi_\ell(x)^2$ (degree $\ell^2$). Verify **`d_roots == ell` on `80/80` (`100.0%`) targets with $k \equiv 0 \pmod \ell$** and **`d_roots == 0` on `80/80` (`100.0%`) targets with $k \not\equiv 0 \pmod \ell$**.

## 3. Panel 2: Prime-Order `E(F_p)` $\ell$-Division Preimage Rigidity & Elkies Blindness Audit

Evaluated on the exact same **`24` cold prime-order curves** (`12..20b`, $\gcd(N, \ell) = 1$ for all $\ell \in \{2, 3, 5, 7, 11, 13\}$):

### 3.1 Panel 2A — Unique $\ell$-Division Preimage Rigidity (`1,968` Targets)
For every curve (`24`), every $\ell \in \{2, 3, 5, 7, 11, 13\}$, and every residue class $r \in \{0, \dots, \ell - 1\}$, sample `2` targets $Q = [k]G$ with $k \equiv r \pmod \ell$ (`24 * 41 * 2 = 1,968` targets). Form the degree-$\ell^2$ $\ell$-multiplication polynomial $P_{\ell, Q}(x)$ ($\phi_2(x) - 4 x(Q) F(x)$ for $\ell = 2$; $\phi_\ell(x) - x(Q)\tilde\psi_\ell(x)^2$ for odd $\ell$) and compute $g(x) = \gcd(x^p - x \bmod P_{\ell, Q}(x),\; P_{\ell, Q}(x))$:
- Verify **`deg(g) == 1`** on **`1,968 / 1,968` (`100.0%`)** targets regardless of whether $k \equiv 0 \pmod \ell$ or $k \not\equiv 0 \pmod \ell$.
- Extract the unique $\mathbb{F}_p$-root $x_{\text{root}} = -g_0 / g_1 \bmod p$ and verify **`x_root == x([ell^{-1} mod N]Q)`** on **`1,968 / 1,968` (`100.0%`)** targets.

### 3.2 Panel 2B — Elkies Eigenfactor & $\psi_\ell$ Statistical Blindness (`24,576` Points, `6` Observables)
For every curve (`24`), sample `1,024` deterministic points $Q = [k]G$ ($k \in [1, N-1]$; **`24,576` total points** `> 16,384`). For each $\ell \in \{2, 3, 5, 7, 11, 13\}$, evaluate `6` binary observables (and raw scalar values for continuous ROC AUC):
1. `psi_legendre`: Legendre symbol $\left(\frac{\psi_\ell^{\mathrm{eval}}(Q)}{p}\right) == +1$ (where $\psi_\ell^{\mathrm{eval}}(Q) = 2y(Q)$ for $\ell = 2$ and $\tilde\psi_\ell(x(Q))$ for odd $\ell$).
2. `psi_lsb`: parity bit $\psi_\ell^{\mathrm{eval}}(Q) \bmod 2$.
3. `elkies_f_legendre`: Legendre symbol $\left(\frac{f_\ell(x(Q))}{p}\right) == +1$ using the extracted monic $\mathbb{F}_p$-rational Elkies eigenfactor $f_\ell(x)$ of degree $(\ell - 1)/2$ on every Elkies pair ($\chi_\ell \in \{0, +1\}$), and an irreducible factor of $\tilde\psi_\ell(x)$ (or $F(x)$ for $\ell = 2$) on Atkin pairs; Elkies-only pooled metrics are reported explicitly alongside all-curve pooled metrics.
4. `elkies_f_lsb`: parity bit $f_\ell(x(Q)) \bmod 2$.
5. `mul_diff_legendre`: Legendre symbol $\left(\frac{(x([\ell]Q) - x(Q)) \bmod p}{p}\right) == +1$.
6. `mul_diff_lsb`: parity bit $((x([\ell]Q) - x(Q)) \bmod p) \bmod 2$.

For every `(observable, ell)` cell (pooled across `24,576` points, and Elkies-only subset for `elkies_f_*`), compute:
- Empirical mutual information $I(Y; k \bmod \ell)$ in bits,
- Pearson $\chi^2$ (`df = ell - 1`) and standardized normal score $Z_{\chi^2} = (\chi^2 - \mathrm{df})/\sqrt{2\,\mathrm{df}}$,
- Two-proportion $Z$-score comparing $k \equiv 0 \pmod \ell$ vs $k \not\equiv 0 \pmod \ell$,
- ROC `AUC` for predicting $k \equiv 0 \pmod \ell$ vs $k \not\equiv 0 \pmod \ell$ from raw observable values.

## 4. Panel 3: Polynomial-Time `SEA`/Schoof vs $\Omega(\sqrt{N})$ Cold Pollard $\rho$ Scaling Contrast

Across all `24` prime-order curves (`12..20b`):
- Measure exact `fmul`, `finv`, `ops30 = fmul + 30 * finv`, and median `wall_ms` (`3` repeats) for full Schoof `#E(F_p)` recovery ($\ell \in \{2, 3, 5, 7, 11, 13\}$ + CRT).
- Run matched cold Teske $W = 16$ Pollard $\rho$ (Brent cycle detection, `O(1)` memory) on `64` deterministic targets (`2` targets on curves `0..15`, `4` targets on curves `16..23`), verifying **`64/64` (`100.0%`)** `[k_rec]G == Q`.
- Fit OLS log-log scaling $\log_2(\text{ops30}) = \hat\alpha \log_2(N) + \hat\beta$ (with `95%` CIs, $t_{0.975, \mathrm{df}=22} = 2.0739$) for BOTH Schoof point-counting and cold Pollard $\rho$, plus exact crossover projection.

## 5. Formal Verification (Zero-Dependency Core Lean 4 `v4.34.1`)

File: `lean/SchoofElkiesTorsionAsymmetry.lean` (`>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, `lake build < 15 s`), formalizing:
1. **Hom-Vanishing Theorem (`Hom(Z/NZ, Z/ell Z) = 0`)** when $\gcd(N, \ell) = 1$, contrasted with the canonical surjective homomorphism when $\ell \mid N$.
2. **`k + N` Residue Non-Invariance & Full-Residue Realization Theorems:** `(k + N) % N = k % N` while `(k + N) % ell != k % ell`, and every residue $r \in \{0, \dots, \ell-1\}$ is realized by $k + mN$ representing the exact same group element $[k]G$, proving no well-defined function of $[k]G$ computes $k \bmod \ell$.
3. **Unique $\ell$-Division Preimage Rigidity:** `[ell]` is bijective on $\mathbb{Z}/N\mathbb{Z}$ with unique preimage for every element when $\gcd(N, \ell) = 1$, collapsing the composite $\ell$-divisibility detector to a constant `True` predicate.
4. **Elkies Discriminant Splitting Criterion:** $\lambda^2 - t\lambda + p \equiv 0 \pmod \ell$ has roots mod odd $\ell$ iff $t^2 - 4p$ is a quadratic residue mod $\ell$, with distinct roots when $t^2 - 4p \not\equiv 0 \pmod \ell$ and no roots when $t^2 - 4p$ is a non-residue.
5. **Schoof CRT Trace Reconstruction Theorem:** $\prod \ell > 4\sqrt{p}$ (specifically $2\cdot 3\cdot 5\cdot 7\cdot 11\cdot 13 = 30{,}030 > 4\sqrt{p}$ for $p < 2^{25}$) uniquely determines $t_E \in [-2\sqrt{p}, 2\sqrt{p}]$ from $\{t_E \bmod \ell\}$.

## 6. Invalidating & Censoring Conditions
- Any Schoof trace or `#E(F_p)` mismatch on any of the `24` prime-order curves invalidates Panel 1A.
- Any Elkies–Atkin splitting discrepancy across the `120` `(curve, odd ell)` pairs invalidates Panel 1A.
- Any Pohlig–Hellman failure or composite $\ell$-division root-count mismatch across `160` targets invalidates Panel 1B.
- Any prime-order $\ell$-division root count `!= 1` or root mismatch `!= x([ell^{-1} mod N]Q)` invalidates Panel 2A.
- Any Pollard $\rho$ solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom axiom, or `native_decide` in Lean 4 invalidates the formalization.
