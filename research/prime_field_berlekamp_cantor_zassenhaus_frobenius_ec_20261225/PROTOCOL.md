# Protocol: Berlekamp Frobenius Kernel & Cantor–Zassenhaus `F_p[x]` Factorization vs Prime-Order `E(F_p)` ECDLP (`PRIME-BERLEKAMP-CANTOR-ZASSENHAUS-FROBENIUS-POLYFACS-EC-20261225`)

- **Study ID:** `PRIME-BERLEKAMP-CANTOR-ZASSENHAUS-FROBENIUS-POLYFACS-EC-20261225`
- **Expspec ID:** `EXP-PBCZ-001`
- **Wave:** `Wave 100A`
- **Branch:** `research/prime-berlekamp-cantor-zassenhaus-frobenius-ec-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, slope, count, or timing claim in prose is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only), public synthetic primes and synthetic prime-order curves only.

## 1. Scientific Objective & Research Questions

Univariate polynomial factorization over $\mathbb{F}_p[x]$ via Berlekamp's Frobenius kernel $\ker(Q - I)$ (where $Q$ encodes $x \mapsto x^p \bmod f$) and Cantor–Zassenhaus equal-degree splitting $\gcd(f, (x+a)^{(p-1)/2} - 1)$ runs in polynomial time $O(d^2 \log p)$. This exact machinery enables Schoof/SEA to split small-$\ell$ division polynomials $\psi_\ell(x)$ and compute $\#E(\mathbb{F}_p) = p + 1 - t$ in $\operatorname{poly}(\log p)$, and also solves tiny-scalar $[k]P = Q$ via $F_k(x) = \phi_k(x) - x(Q)\psi_k(x)^2$.

We methodically test and formally separate **why** this exact Frobenius-splitting factorization machinery succeeds in $\operatorname{poly}(\log p)$ on $\#E(\mathbb{F}_p)$ and small-$k$ root extraction yet yields **zero** sub-$\rho$ shortcut on cold prime-order $E(\mathbb{F}_p)$ ECDLP:

- **Q1 (Positive Control A — Live Berlekamp Frobenius Kernel & Cantor–Zassenhaus + Small-$\ell$ Division Polynomials):** Does our zero-dep Rust engine factor `48/48` (`100.0%`) random squarefree polynomials ($d \in \{8, 12, 16, 24\}$ across `16` primes `12..20b`) with `48/48` exact agreement between $\dim\ker(Q - I)$ and Cantor–Zassenhaus factor count and strictly logarithmic OLS slope in $\log_2 p$ (`<< 0.50`), and split $\psi_\ell(x)$ ($\ell \in \{3, 5, 7\}$) on `24` curves (`12..20b`) with `100.0%` exact recovery of all $\mathbb{F}_p$-rational $\ell$-torsion $x$-coordinates and Frobenius trace $t \bmod \ell$ `[pcc:unverified]`?
- **Q2 (Positive Control B — Small-Scalar $[k]P = Q$ Root Extraction):** For $k \in \{2, 3, 4, 5, 6, 7\}$ across `16` prime-order curves (`12..20b`, `96` instances), does $\gcd(F_k, x^p - x)$ + Cantor–Zassenhaus recover `96/96` (`100.0%`) exact $x(G)$ with unique root $\deg(\gcd(F_k, x^p - x)) = 1$ in $O(k^4 \log p)$ (flat OLS slope in $\log_2 p$ `~ 0.08 << 0.50`, beating $W = 16$ Pollard $\rho$ when $k$ is tiny and known) `[pcc:unverified]`?
- **Q3 (Degree Explosion & Frobenius Triviality Wall — Panel 3A):** On `16` prime-order curves ($p \in [101, 509]$), do exact division polynomials satisfy $\deg(\phi_k) = k^2$ and $\deg(\psi_k^2) = k^2 - 1$ for $k = 2..10$ (`144/144`, `0` degree drops), AND does Frobenius $\pi(x, y) = (x^p, y^p)$ fix `100.0%` of $\mathbb{F}_p$-rational points (`16/16` curves), acting as the scalar $1$ with zero eigenvalue separation between $G$ and $Q = [k]G$ `[pcc:unverified]`?
- **Q4 (Cold `E(F_p)` $\psi_\ell(x(Q))$ / $F_\ell$ Independence Wall — Panel 3B):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`) and `28,000` cold targets (`1,000`/curve, `112,000` curve-target-$\ell$ probes for $\ell \in \{2, 3, 5, 7\}$), do `112,000/112,000` (`100.0%`) satisfy $\deg(\gcd(F_\ell, x^p - x)) = 1$ (unique $[\ell^{-1} \bmod N]Q$), with `0/28` curves leaking $k$, $k \bmod \ell$, or $\operatorname{LSB}(k)$ ($\text{mean AUC} \approx 0.50$, $\operatorname{MI}_{\text{bc}} \approx 0.000$ bits, $\max |Z| < 3.5$) and `0/28` cold solves via $F_\ell$ / Berlekamp-kernel probes `[pcc:unverified]`?
- **Q5 (E2E Benchmarks & Core Lean 4 Formalization — Panels 4 & 5):** In E2E benchmarks on `28` cold curves (`12..18b`), does $W = 16$ negation Pollard $\rho$ (`112/112` solves, OLS `~ 0.50`, $O(1)$ RAM) decisively beat division-polynomial sequential $k$-scan (`OLS >= 1.00`) while cold $\psi_\ell/F_\ell$ probes solve `0/28`, AND does `lean/BerlekampCantorZassenhausFrobeniusEcWall.lean` certify the complete mechanism in `>= 150` public constructive Core Lean 4 theorems (`0 sorry`, `[propext, Quot.sound]` only, `lake build < 15 s`), including concrete `secp256k1` certification `[pcc:unverified]`?

## 2. Panel Specifications

### Panel 1: Positive Control A — Berlekamp Frobenius Kernel, Cantor–Zassenhaus & Small-$\ell$ Division Polynomials
- **1A (`48` Squarefree Polynomials):** `16` primes across bit-lengths `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 20, 20]` sampled deterministically from `SEEDS.json`. For each prime, sample `3` monic squarefree polynomials over $\mathbb{F}_p[x]$ covering $d \in \{8, 12, 16, 24\}$ (`12` polynomials per degree = `48` total, plus `16` matched `d = 16` polynomials for clean fixed-degree OLS in $\log_2 p$).
  - Compute Berlekamp matrix $Q - I$ ($Q_{i,j} = [x^j](x^{ip} \bmod f)$) and exact $\mathbb{F}_p$-rank via Gaussian elimination $\implies \dim\ker(Q - I) = d - \operatorname{rank}(Q - I)$.
  - Run full Cantor–Zassenhaus factorization (DDF via $h_i = x^{p^i} \bmod f^*$ + EDF via $\gcd(g, a^{(p^i - 1)/2} - 1)$).
  - Verify `48/48` exact product $\prod f_j = f$, irreducibility of every factor, `48/48` exact equality `k_cz == dim ker(Q - I)`, and OLS slope of $\log_2(\text{ops})$ vs $\log_2(p)$ strictly `<< 0.50`.
- **1B (`24` Curves $\times$ $\ell \in \{3, 5, 7\}$):** `24` prime-order curves (`3` per bit-length in `[12, 13, 14, 15, 16, 17, 18, 20]`). Compute exact $\psi_\ell(x)$ ($\deg = 4, 12, 24$), extract $\mathbb{F}_p$-rational roots via $\gcd(\psi_\ell, x^p - x)$ + Cantor–Zassenhaus, verify `100.0%` exact recovery of all $\mathbb{F}_p$-rational $\ell$-torsion $x$-coordinates (on $E$ and $E^d$), and compute Frobenius trace $t \bmod \ell$ via Schoof's relation modulo an irreducible Berlekamp/CZ factor of $\psi_\ell(x)$, verifying `72/72` (`100.0%`) exact agreement with $(p + 1 - \#E(\mathbb{F}_p)) \bmod \ell$.

### Panel 2: Positive Control B — Small-Scalar $[k]P = Q$ Division-Polynomial Root Extraction
- `16` prime-order curves (`2` per bit-length in `[12, 13, 14, 15, 16, 17, 18, 20]`) $\times$ $k \in \{2, 3, 4, 5, 6, 7\}$ (`96` instances).
- Construct exact $F_k(x) = \phi_k(x) - x(Q)\psi_k(x)^2 \in \mathbb{F}_p[x]$ ($\deg F_k = k^2$), compute $g_1 = \gcd(F_k, x^p - x)$ and extract root(s) via Cantor–Zassenhaus.
- Verify `96/96` (`100.0%`) satisfy $\deg(g_1) = 1$, $x_0 = x(G)$, and $[k](x_0, \pm y_0) = Q$. Measure exact field ops, wall time, OLS slope in $\log_2(p)$ (expected `~ 0.08 << 0.50`), and direct speedup over matched $W = 16$ Pollard $\rho$.

### Panel 3A: Exact Division-Polynomial Degree Explosion & `F_p`-Rational Frobenius Triviality Wall
- `16` prime-order curves with $p \in [101, 509]$.
- For $k = 2..10$ (`144` pairs): construct exact $\phi_k(x)$ and $\psi_k^2(x)$, verify $\deg(\phi_k) = k^2$ (monic) and $\deg(\psi_k^2) = k^2 - 1$ (`144/144`, `0` degree drops), and verify rational evaluation $\phi_k(x(P)) / \psi_k^2(x(P)) = x([k]P)$.
- Enumerate every single affine point $P = (x, y) \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ across all `16` curves; compute $\pi(P) = (x^p \bmod p, y^p \bmod p)$ explicitly and verify $\pi(P) = P$ on `100.0%` of points (`16/16` curves, `0` exceptions), confirming $\pi = \mathrm{id}$ on $E(\mathbb{F}_p)$ with zero eigenvalue separation between $G$ and $Q = [k]G$.

### Panel 3B: Cold `E(F_p)` Division-Polynomial $\psi_\ell(x(Q))$ / $F_\ell$ Splitting Independence Wall
- `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4` per bit-length in `[12, 13, 14, 15, 16, 17, 18]`), `1,000` cold uniform targets $Q = [k]G$ per curve (`28,000` targets total).
- For every `(curve, target, ell)` with $\ell \in \{2, 3, 5, 7\}$ (`112,000` probes):
  - Evaluate $\psi_\ell(x(Q)) \bmod p$, $\phi_\ell(x(Q)) \bmod p$, Legendre symbol $(\psi_\ell(x(Q))/p)$, and $\deg(\gcd(F_\ell, x^p - x))$ where $F_\ell(x) = \phi_\ell(x) - x(Q)\psi_\ell(x)^2$.
  - Verify `112,000/112,000` (`100.0%`) have $\deg(\gcd(F_\ell, x^p - x)) = 1$ with unique root $x([\ell^{-1} \bmod N]Q)$.
  - Compute per-curve ROC `AUC` for predicting $\operatorname{LSB}(k)$ from $\psi_\ell(x(Q))$ and $x([\ell^{-1}]Q)$, Miller–Madow bias-corrected mutual information $\operatorname{MI}_{\text{bc}}$ (bits) between Legendre / binned $\psi_\ell(x(Q))$ and $k \bmod \ell$ & $\operatorname{LSB}(k)$, and standardized correlation $Z$-scores across all `28` curves.
  - Record cold solve rate via $F_\ell$ / Berlekamp-kernel probes (`0/28`).

### Panel 4: E2E Head-to-Head Benchmarks (`28` Cold Curves `12..18b`)
- **`pollard_rho_w16_neg`:** $W = 16$ negation Pollard $\rho$ on `4` cold targets per curve (`112/112` verified `[k_rec]G == Q`), $O(1)$ working memory (`< 2 KiB`), OLS slope `~ 0.50`.
- **`berlekamp_cz_deg_d_control`:** Panel 1 fixed-degree $d = 16$ Berlekamp/CZ factorization across `12..20b`, OLS slope `~ 0.08 << 0.50`.
- **`divpoly_seq_k_scan`:** Live exact sequential $k$-scan checking $\phi_m(x(G)) - x(Q)\psi_m^2(x(G)) = 0$ for $m = 1, 2, \dots, k$ on all `28` curves (`28/28` verified `[k_rec]G == Q`, OLS slope `>= 1.00`, orders of magnitude slower than $W = 16$ $\rho$ at `18b`), alongside exact cumulative polynomial-degree bound $\sum_{m=1}^k m^2 = \Theta(k^3)$.
- **`cold_psi_ell_berlekamp_probe`:** Cold $\psi_\ell / F_\ell$ Berlekamp/CZ probes (`0/28` solves).

### Panel 5: Zero-Dependency Core Lean 4 Formalization
- File: `lean/BerlekampCantorZassenhausFrobeniusEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `[propext, Quot.sound]` only, `lake build < 15 s`).
- `>= 150` public constructive theorems covering:
  1. Binomial Freshmen's Dream mod prime $p$ and constructive Fermat's Little Theorem $x^p \equiv x \pmod p$;
  2. Exact Frobenius triviality $\pi(P) = P$ on every $\mathbb{F}_p$-rational point of $E(\mathbb{F}_p)$ (zero eigenvalue separation between $G$ and $[k]G$);
  3. Exact Cantor–Zassenhaus splitting identity $(a^m - 1)(a^m + 1) = a^{2m} - 1$ for $m = (p-1)/2$, Euler criterion splitting, and Berlekamp fixed-point subalgebra properties;
  4. Exact division-polynomial degree identities $\deg(\phi_k) = k^2$, $\deg(\psi_k^2) = k^2 - 1$, zero-cancellation $\deg(F_k) = k^2$, and cumulative sequential blowup;
  5. Exact $\gcd(N, \ell) = 1$ bijection uniqueness of $[\ell^{-1} \bmod N]Q$, twist exclusion, and constant root-count independence of $k$;
  6. Concrete `secp256k1` certification: Schoof/SEA factors $\psi_\ell$ for $\ell \le 179$ ($\deg \le 16,020$), $\gcd(\text{secp256k1\_N}, \ell) = 1$ for $\ell \in \{2, 3, 5, 7, 11, 13\}$, yet $\deg(\phi_N) > 2^{510}$ and cold ECDLP remains $\ge 2^{128}$.

## 3. Invalidating & Censoring Conditions
- Any Panel 1A factorization mismatch ($\prod f_i \ne f$ or `k_cz != dim ker(Q - I)`) or Panel 1B torsion / trace $t \bmod \ell$ discrepancy invalidates Panel 1.
- Any Panel 2 small-$k$ root extraction failing $\deg(\gcd(F_k, x^p - x)) = 1$ or $[k]P \ne Q$ invalidates Panel 2.
- Any Panel 3A degree drop or Frobenius fixed-point exception invalidates Panel 3A.
- Any Panel 3B probe with $\deg(\gcd(F_\ell, x^p - x)) \ne 1$ (on valid prime-order $N > 7$, $Q \notin E[2]$) invalidates Panel 3B.
- Any Panel 4 solver failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom axiom, `native_decide`, or `< 150` theorems invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
