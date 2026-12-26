# PROTOCOL: Cyclotomic Gaussian Periods, Subfield Norm Descent, and the Balasubramanian–Koblitz `E[N]` Torsion-Field Wall on Prime-Field `E(F_p)` (`EXP-PCYC-001`) `[pcc:unverified]`

- **Study Tag:** `PRIME-CYCLOTOMIC-GAUSSIAN-PERIODS-BALASUBRAMANIAN-KOBLITZ-EC-20261225`
- **Experiment ID:** `EXP-PCYC-001`
- **Branch:** `research/prime-cyclotomic-bk-torsion-field-20261225`
- **Owner:** Antigravity Wave 95A
- **Date:** 2026-12-25
- **Seeds File:** `research/prime_field_cyclotomic_bk_torsion_field_20261225/SEEDS.json` (immutable after Commit 1)
- **Claim Policy:** Zero `PCC-*` IDs minted; all empirical figures, ratios, exponents, and findings carry `[pcc:unverified]`.

---

## 1. Research Question

Cyclotomic fields $\mathbb{F}_p(\mu_m)$, Gaussian periods $\eta_j = \sum_{s \in H} \zeta_m^{g^j s}$, and subfield norm descents $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^2}}$ and $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^3}}$ exploit abelian Galois structure ($\operatorname{Gal} \cong (\mathbb{Z}/m\mathbb{Z})^\times$) to collapse multiplicative discrete logarithm problems into smaller subfields or subexponential $L_p[1/2]$ factor bases `[pcc:unverified]`. Meanwhile, the **Balasubramanian–Koblitz Theorem (1998)** establishes that for a prime $N \mid \#E(\mathbb{F}_p)$ with $\gcd(N, p - 1) = 1$, the full $N$-torsion field $\mathbb{F}_p(E[N])$ coincides with the cyclotomic extension $\mathbb{F}_p(\mu_N) = \mathbb{F}_{p^k}$ of exact degree $k = \operatorname{ord}_N(p)$ `[pcc:unverified]`.

This study performs a five-panel preregistered verification contrasting live cyclotomic norm descent and small-$k$ full-torsion $E[N] \subset E(\mathbb{F}_{p^k})$ splitting against cold prime-order elliptic curves $E(\mathbb{F}_p)$ (`12b..18b`), establishing both empirically and constructively in core Lean 4 why cold prime-order $E(\mathbb{F}_p)$ forces an exponential torsion-field degree $k = \Theta(N)$ ($\Omega(N \log p)$ bits to represent a single field element) and exact triviality of subfield norms and Gaussian-period projections `[pcc:unverified]`.

---

## 2. Five-Panel Experimental Design

### Panel 1: Live Cyclotomic Gaussian Periods & Subfield Norm-Descent Positive Control A `[pcc:unverified]`
1. **Part 1A (Exact Gaussian Periods — `20` Primes `10b..18b`):**
   - `20` deterministic primes `p` (`4` each at `10, 12, 14, 16, 18` bits, all with `6 | (p - 1)`).
   - For quadratic conductors $m \in \{5, 7, 13, 17, 19\}$ (`100` pairs) and cubic conductors $m \in \{7, 13, 19\}$ (`60` pairs):
     - Factor $\Phi_m(X)$ over $\mathbb{F}_p$ to obtain an irreducible factor $f(X)$ of exact degree $d = \operatorname{ord}_m(p)$, build the genuine finite field $\mathbb{F}_{p^d} = \mathbb{F}_p[X]/(f(X))$ with primitive $m$-th root $\zeta_m = X \bmod f(X)$, and compute exact Gaussian periods $\eta_j = \sum_{s \in H} \zeta_m^{g^j s}$.
     - Verify `100.0%` exact period trace sum ($\sum_j \eta_j = -1$), exact quadratic minimal polynomials ($\eta^2 + \eta - (m-1)/4 = 0$ for $m \equiv 1 \pmod 4$, $\eta^2 + \eta + (m+1)/4 = 0$ for $m \equiv 3 \pmod 4$), exact cubic minimal polynomials ($\eta^3 + \eta^2 - 2\eta - 1 = 0$ for $m=7$, $\eta^3 + \eta^2 - 4\eta + 1 = 0$ for $m=13$, $\eta^3 + \eta^2 - 6\eta - 7 = 0$ for $m=19$), and exact Galois-fixed $\mathbb{F}_p$-rationality iff $p$ lies in the corresponding residue subgroup `[pcc:unverified]`.
2. **Part 1B (Exact Subfield Norm Descent in $\mathbb{F}_{p^6}^\times$ + Live $\mathbb{F}_p^\times$ Sub-Rho $L_p[1/2]$ Control):**
   - `20` finite fields $\mathbb{F}_{p^6} = \mathbb{F}_p[X]/(X^6 - \xi)$ (`p` in `6b..10b`, `|F_{p^6}^*| ~ 36b..60b`), `100` random `(g, k)` pairs per field (`2,000` total):
     - Evaluate $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^2}}(\alpha) = \alpha^{1 + p^2 + p^4}$ and $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^3}}(\alpha) = \alpha^{1 + p^3}$.
     - Verify `2,000/2,000` (`100.0%`) exact subfield landing ($\mathbb{F}_{p^2} = \mathbb{F}_p[X^3]$, $\mathbb{F}_{p^3} = \mathbb{F}_p[X^2]$) and exact norm homomorphism $N(g^k) = N(g)^k$.
     - Execute `20/20` live norm-descent CRT subgroup DLP solves collapsing $\mathbb{F}_{p^6}^\times$ targets into $\mathbb{F}_{p^2}^\times$ and $\mathbb{F}_{p^3}^\times$ `[pcc:unverified]`.
   - `20` safe primes $p = 2q + 1$ (`14b..26b`, `4` per rung at `14, 17, 20, 23, 26` bits): execute live $B$-smooth $\mathbb{F}_p^\times$ index-calculus DLP solves (`20/20` verified $g^{k_{\mathrm{rec}}} \equiv h \pmod p$) and measure exact OLS scaling exponent (`< 0.35 << 0.50`) vs subgroup size $q$ `[pcc:unverified]`.

### Panel 2: Live Balasubramanian–Koblitz `E[N] subset E(F_{p^k})` Small-`k` Positive Control B (`16` Curves) `[pcc:unverified]`
- `8` `k = 2` curves ($y^2 = x^3 + x$, $p = 4N - 1 \equiv 3 \pmod 4$, $\#E(\mathbb{F}_p) = 4N$, $\gcd(N, p-1) = 1$, $\operatorname{ord}_N(p) = 2$) + `8` distinct-prime ordinary `k = 3` MNT prime-order curves ($p = 12\ell^2 - 1$, $N = 12\ell^2 \pm 6\ell + 1$, $\gcd(N, p-1) = 1$, $\operatorname{ord}_N(p) = 3$).
- On each of the `16` curves, construct $\mathbb{F}_{p^k}$ explicitly, find an independent $N$-torsion basis $(P, Q)$ with $P \in E(\mathbb{F}_p)[N]$ ($\pi(P) = P$) and $Q \in E(\mathbb{F}_{p^k})[N]$ ($\pi(Q) = [p]Q \neq Q$, $\pi^k(Q) = Q$), and compute the exact Weil pairing $e_N(P, Q)$ via Miller's algorithm.
- Verify `16/16` (`100.0%`) full-torsion splitting ($[N]P = \mathcal{O}$, $[N]Q = \mathcal{O}$, $\pi^k(Q) = Q$), exact upper-triangular/diagonal Frobenius matrix $\begin{pmatrix}1 & 0\\ 0 & p\end{pmatrix}$ with $p^k \equiv 1 \pmod N$, non-trivial Weil pairing $e_N(P, Q) \neq 1$ with $e_N(P, Q)^N = 1$, bilinearity, and live MOV/BK DLP transfer $e_N([s]P, Q) = e_N(P, Q)^s$ `[pcc:unverified]`.

### Panel 3: Core Prime-Field Cold `E(F_p)` Balasubramanian–Koblitz Torsion-Degree Wall & Norm-Triviality (`28` Curves `12b..18b`, `28,000` Targets) `[pcc:unverified]`
- `28` unfiltered deterministic cold prime-order curves $E(\mathbb{F}_p)$ (`4` per rung at `12, 13, 14, 15, 16, 17, 18` bits, $N = \#E(\mathbb{F}_p)$ prime, $N \neq p$, $j \notin \{0, 1728\}$), with `1,000` deterministic targets $Q = [s]P$ per curve (`28,000` targets total).
- **3A (Exponential `F_p(E[N])` Degree Wall):** Verify $\gcd(N, p - 1) = 1$, compute exact $k = \operatorname{ord}_N(p)$, count $k \le 32$, measure median $k/N$, OLS slope of $\log_2 k$ vs $\log_2 N$, and OLS slope of single-element bit size $k \lceil \log_2 p \rceil$ vs $\log_2 N$ `[pcc:unverified]`.
- **3B (Exact Norm Triviality & Zero Gaussian-Period Leakage):** Across all `28,000` cold targets $x(Q) \in \mathbb{F}_p$, verify `28,000/28,000` (`100.0%`, `112,000/112,000` evaluations) satisfy $N_{\mathbb{F}_{p^d}/\mathbb{F}_p}(x(Q)) = x(Q)^d \bmod p$ for $d \in \{2, 3, 5, 6\}$. Measure AUC and Miller–Madow bias-corrected mutual information ($\mathrm{MI}_{\mathrm{bc}}$ in bits) predicting secret scalar bits from quadratic/cyclotomic-coset projections of $x(Q)$ `[pcc:unverified]`.
- **3C (Exact Cyclotomic Divisibility $\Phi_d(p) \bmod N$):** Check all `28 * 12 = 336` pairs $(E, d)$ for $d \in \{1..12\}$ for $N \mid \Phi_d(p)$ `[pcc:unverified]`.

### Panel 4: End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + Positive Controls) `[pcc:unverified]`
Compare five arms:
1. `cyclotomic_norm_descent_fp6_control`: `20/20` $\mathbb{F}_{p^6}^\times$ norm-descent solves + `20/20` $\mathbb{F}_p^\times$ sub-rho $L_p[1/2]$ solves (`OLS < 0.35`).
2. `bk_small_k_full_torsion_control`: `16/16` small-$k$ ($k \in \{2, 3\}$) exact $E[N] \subset E(\mathbb{F}_{p^k})$ splitting + non-trivial Weil pairing + MOV transfer.
3. `cold_ec_pollard_rho_w16_neg`: `112/112` (`4` cold targets/curve across `28` curves) verified solves $[k_{\mathrm{rec}}]P = Q$ using $W=16$ negation-map Pollard $\rho$ ($O(\sqrt{N})$, $O(1)$ RAM).
4. `cold_ec_bk_torsion_field_element_floor`: exact single-element representation floor $k \lceil \log_2 p \rceil$ bits (and arithmetic-op floor) for $\mathbb{F}_p(E[N])$ vs matched `cold_ec_pollard_rho_w16_neg` across `28/28` curves.
5. `cold_ec_gaussian_period_probe`: matched-budget Gaussian-period / cyclotomic-coset & norm-descent attack probe across `28` cold curves (`0/28` solves).

### Panel 5: Zero-Dependency Core Lean 4 Formalization (`>= 120` Public Theorems, `0 sorry`) `[pcc:unverified]`
Formalize in `lean/CyclotomicBkTorsionFieldEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`):
1. Exact cyclotomic polynomial identities ($\Phi_1..\Phi_{12}$, MNT $k=3$ identity, Gaussian quadratic/cubic period identities).
2. Constructive proof of the **Balasubramanian–Koblitz Upper-Triangular Frobenius Matrix Power Theorem**: for `Frob(c, p) = [[1, c], [0, p]]`, prove inductively `Frob(c, p)^k = [[1, c * geomSum(p, k)], [0, p^k]]` and `(p - 1) * geomSum(p, k) = p^k - 1`, hence when `Nat.Coprime N (p - 1)`, `Frob(c, p)^k ≡ I (mod N) ↔ p^k ≡ 1 (mod N)`.
3. Exact $\mathbb{F}_p$-element norm triviality ($x^{1 + p + \dots + p^{d-1}} \equiv x^d \pmod p$ via Fermat's little theorem) and norm transitivity in $\mathbb{F}_{p^6}/\mathbb{F}_{p^2}/\mathbb{F}_p$ and $\mathbb{F}_{p^6}/\mathbb{F}_{p^3}/\mathbb{F}_p$.
4. Exact torsion-field element-size wall ($k \log_2 p \gg \sqrt{N}$ when $k \ge N/4$), generic $\Omega(\sqrt{N})$ collision lower bound, and explicit `secp256k1` ($2^{256}$) certification (`gcd(N, p - 1) = 1`, $N \nmid \Phi_d(p)$ for $d = 1..12$, element-size wall) `[pcc:unverified]`.

---

## 3. Implementation, Timeout, & Audit Gates

- **Zero-dependency Rust crate (`native/`):** `#![forbid(unsafe_code)]`, empty `[dependencies]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `timeout 15 cargo test --release` `< 2 s`.
- **Single benchmark run under `tools/benchrec.py`:** clean tree (`commit_dirty: false`), `timeout 30` around binary, total `wall_s < 5 s` (strictly `< 20 s`).
- **Otto V0 ledger (`otto_lab/`):** `/home/adamburan/work/otto/bin/otto verify` + `otto audit --reverify` exit `0`; `otto lint-prose REPORT.md` exit `0`.
- **Artifacts:** `REPORT.md`, `REPORT.svg`, `REPORT.pdf` all `< 64 KiB`; delete `native/target/` and `lean/.lake/` before Commit 3; `tools/prepush_research_gate.py --base origin/main` returns `STATUS: OK`.
