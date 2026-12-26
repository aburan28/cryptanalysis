# Protocol: Composite-Degree Binary `c2pnb` Gaudry–Diem & GHS Weil Descent vs Prime-Field `E(F_p)` (`n = 1`) Immunity (`BIN-PRIME-COMPOSITE-C2PNB-WEIL-DESCENT-VS-FP-20261225`)

- **Study ID:** `BIN-PRIME-COMPOSITE-C2PNB-WEIL-DESCENT-VS-FP-20261225`
- **Expspec ID:** `EXP-BPCW-001`
- **Lead Audited:** `LEAD-ICB-composite-degree-c2pnb` (ANSI X9.62 composite-degree binary curves `c2pnb176 / 208 / 272 / 304 / 368` vs prime-field `E(F_p)` `n = 1` immunity)
- **Branch:** `research/bin-prime-composite-c2pnb-weil-descent-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, `0` custom axioms). Clean-tree `benchrec` wall time `< 20 s`.

---

## 1. Core Scientific Question

Why do **composite-degree binary elliptic curves $E(\mathbb{F}_{2^{k \cdot n}})$** — specifically the standardized ANSI X9.62 curves **`c2pnb176` (`11*16`), `c2pnb208` (`13*16`), `c2pnb272` (`17*16`), `c2pnb304` (`19*16`), and `c2pnb368` (`23*16`)** — fall strictly below the $O(2^{b/2})$ Pollard $\rho$ security curve via **Gaudry–Diem subfield-factor-base Weil descent ($\mathbb{F}_{2^k}$ factor base + binary Semaev $S_m$ descent)** and **GHS genus-$g$ cover descent**, while **prime-field $E(\mathbb{F}_p)$ ($n = 1$)** and **prime-degree binary $E(\mathbb{F}_{2^q})$** remain `100%` immune?

- **Q1 (Panel 1 — Live Composite-Degree Binary $E(\mathbb{F}_{2^{k \cdot n}})$, $n = 3, 4$, `12..20b`):** Does our zero-dependency Rust binary tower engine with exact binary Semaev $S_3$ ($m = 2$) and $S_4$ ($m = 3$) Weil-descended relation finding recover `100.0%` exact relations $P_1 + \dots + P_m = R$ and `100.0%` verified `[k_rec]G == Q` discrete logarithms across all `15` composite-degree curves (`9` curves for $n = 3$ at `12b, 15b, 18b`; `6` curves for $n = 4$ at `12b, 16b, 20b`), exhibiting strictly sub-`0.50` Gaudry–Diem scaling (`< 0.50 b` for $n = 3$ total `ops` and relation/target scaling, and `O(2^{0.25 b})` / `O(2^{0.375 b})` factor-base & 2-LP scaling for $n = 4$) versus `~0.50 b` matched Pollard $\rho$ `[pcc:unverified]`?
- **Q2 (Panel 2 — Complete ANSI X9.62 `c2pnb176 / 208 / 272 / 304 / 368` Audit):** Across all `5` standardized ANSI X9.62 composite binary curves and all `8` proper composite factorizations $(k, n)$ per curve (`40` rows total), do both Gaudry $m = n$ subfield index calculus (at $n = 4$, asymptotic `0.375 b` and Panel-1 / Frobenius-reduced calibrated `c_trial`) and GHS/Diem genus-$g$ cover descent ($g \in \{4, 5, 6, 8\}$) strictly break the `b/2` Pollard $\rho$ security curve (`66 < 88`, `78 < 104`, `102 < 136`, `114 < 152`, `138 < 184` asymptotic; `> 2^{20}x` theoretical sub-rho gap on `c2pnb176..368`), while `n = 8` hits the $n!$-and-$2^n$ Gröbner solving-degree ceiling `[pcc:unverified]`?
- **Q3 (Panel 3 — Prime-Field $E(\mathbb{F}_p)$ ($n = 1$) & Prime-Degree Binary $E(\mathbb{F}_{2^q})$ Immunity):** Across `10` prime-field curves $E(\mathbb{F}_p)$ (`12..20b`) and `6` prime-degree binary curves $E(\mathbb{F}_{2^q})$ ($q \in \{13, 17, 19\}$) with `64/64` verified cold $W = 16$ Pollard $\rho$ solves (`4` targets/curve), do all prime fields and prime-degree binary fields possess strictly `0` proper intermediate subfields, and does attempting Gaudry's $m = 2$ ($S_3$) index calculus on $E(\mathbb{F}_p)$ without a composite extension degenerate directly to $\Omega(p^{2/3})$ (`> p^{1/2}` Pollard $\rho$) `[pcc:unverified]`?
- **Q4 (Lean 4 Formalization):** Can we formally prove the complete $n \ge 3$ composite-extension win vs $n = 1$ prime-field immunity dichotomy in zero-dependency core Lean 4 (`v4.34.1`, `>= 65` constructive theorems, `0 sorry`, `0` custom axioms, `lake build < 15 s`) `[pcc:unverified]`?

---

## 2. Panel 1 — Positive Control: Live Zero-Dep Composite-Degree Binary $E(\mathbb{F}_{2^{k \cdot n}})$ ($n = 3, 4$, `12..20b`)

### 2.1 Exact Binary Extension-Tower Arithmetic & Curve Corpus (`15` Curves)
Implemented in zero-dependency `#![forbid(unsafe_code)]` Rust:
- Base field $\mathbb{F}_{2^k}$ ($k \in \{3, 4, 5, 6\}$) via verified irreducible binary polynomials over $\mathbb{F}_2$.
- Degree-$n$ extension tower $\mathbb{F}_{2^{k \cdot n}} = \mathbb{F}_{2^k}[t] / (P_n(t))$ with verified irreducible monic $P_n(t) \in \mathbb{F}_{2^k}[t]$:
  - **$n = 3$ (`9` curves):** $k \in [4, 4, 4, 5, 5, 5, 6, 6, 6] \implies b = 3k \in \{12, 15, 18\}$ (`3` deterministic curves per rung from `SEEDS.json`).
  - **$n = 4$ (`6` curves):** $k \in [3, 3, 4, 4, 5, 5] \implies b = 4k \in \{12, 16, 20\}$ (`2` deterministic curves per rung from `SEEDS.json`), also supporting the intermediate quadratic tower $\mathbb{F}_{2^k} \subset \mathbb{F}_{2^{2k}} \subset \mathbb{F}_{2^{4k}}$.
- Ordinary binary elliptic curves $E: y^2 + x y = x^3 + a_2 x^2 + a_6$ over $\mathbb{F}_{2^{k \cdot n}}$ with $a_6 \in \mathbb{F}_{2^{k \cdot n}} \setminus \mathbb{F}_{2^k}$, exact point-counted group order $\#E(\mathbb{F}_{2^{k \cdot n}}) = h \cdot r$ with small cofactor $h \in \{2, 4\}$ and verified large prime subgroup order $r$ ($\log_2 r \ge b - 2$), deterministic generator $G$ of exact order $r$, and scalar-blind target $Q = [k_{\text{secret}}]G$.

### 2.2 Subfield Factor Base & Exact Binary Semaev $S_3$ / $S_4$ Weil Descent
- **Subfield Factor Base:** $\mathcal{B} = \{P = (x, y) \in E(\mathbb{F}_{2^{k \cdot n}}) : x \in \mathbb{F}_{2^k} \setminus \{0\}\}$ (up to $\pm P$ equivalence, $|\mathcal{B}_x| \approx 2^{k-1}$).
- **Exact Binary Semaev Polynomials (Characteristic 2):**
  - $S_3(X_1, X_2, z) = e_2^2 + e_1^2 z^2 + e_2 z + a_6 = 0$ ($e_1 = X_1 + X_2$, $e_2 = X_1 X_2$). Setting $(u_1, u_2) = (e_1^2, e_2)$ and splitting over a degree-2 basis yields `2` equations over the subfield: exact linear elimination of $u_1$ produces a single quadratic in $u_2$ over the subfield. Used live on the quadratic layer $\mathbb{F}_{2^{4k}} / \mathbb{F}_{2^{2k}}$ of all `6` $n = 4$ curves (`100%` verified $P_1 + P_2 = R$ relations, confirming the exact $n = 2$ rho-tie boundary $2 - 2/2 = 1.0$).
  - $S_4(X_1, X_2, X_3, z) = a_6^2 u_1^2 + (z a_6 u_3 + z^2 u_3^2) u_1 + z^4 u_2^2 + (z^2 a_6 + z^3 u_3) u_2 + (u_3^4 + z u_3^3 + (z^4 + a_6) u_3^2 + z^3 a_6 u_3 + z^4 a_6^2) = 0$ where $(u_1, u_2, u_3) = (e_1^2, e_2^2, e_3) \in (\mathbb{F}_{2^k})^3$.
    - **For $n = 3$ ($\mathbb{F}_{2^{3k}} / \mathbb{F}_{2^k}$):** Splitting over the `3`-dim $\mathbb{F}_{2^k}$-basis yields `3` equations over $\mathbb{F}_{2^k}$. Exact $3 \times 2$ elimination of $(u_1^2, u_2^2)$ gives one linear relation $L_0(u_1, u_2; u_3) = 0$ and two quadratic equations $L_1, L_2$; substituting $L_0$ and taking the exact $2 \times 2$ Sylvester resultant in $u_1$ produces a **single univariate polynomial $\mathrm{Res}(u_3) \in \mathbb{F}_{2^k}[u_3]$ of degree $\le 18$** (independent of $k$!). Exact $\mathbb{F}_{2^k}$ root finding (`gcd(Res, X^{2^k} + X)` + Cantor–Zassenhaus) recovers $(u_3, u_1, u_2) \to (e_1, e_2, e_3) \to$ roots of $T^3 + e_1 T^2 + e_2 T + e_3 = 0$ in $\mathbb{F}_{2^k} \to (P_1, P_2, P_3) \in \mathcal{B}^3$ with `100.0%` verified $\pm P_1 \pm P_2 \pm P_3 = R$.
    - **For $n = 4$ ($\mathbb{F}_{2^{4k}} / \mathbb{F}_{2^k}$):** Splitting $S_4(u_1, u_2, u_3; x(R - P_4)) = 0$ over the `4`-dim $\mathbb{F}_{2^k}$-basis yields `4` equations in `(u_1^2, u_1, u_2^2, u_2)`: exact $4 \times 2$ elimination of $(u_1^2, u_2^2)$ gives `2` linear equations in $(u_1, u_2)$, solved by exact $2 \times 2$ Cramer's rule and substituted into one remaining equation to yield a univariate polynomial of degree $\le 10$ in $u_3$ over $\mathbb{F}_{2^k}$. Recovers `100.0%` verified $m = 4$ relations $\pm P_1 \pm P_2 \pm P_3 \pm P_4 = R$. (We honestly report BOTH the exact $O(2^{0.25 b})$ target-trial / factor-base scaling and the $O(q)$-per-target $P_4$-sweep trade-off vs constant-in-$q$ $D_{\text{red}} = 512$ F4/FGLM, which dominates for $q \gg 2^{28}$ such as `c2pnb176..368`.)
- **Sparse Linear System `mod r` & Full Recovery:** Collect `|\mathcal{B}_x| + 8` independent relations on each curve, solve the sparse homogeneous/inhomogeneous linear system modulo the exact prime subgroup order $r$ (projecting out cofactor $h$ automatically mod $r$), recover $k_{\text{rec}} \bmod r$, and assert `[k_rec]G == Q` (`100.0%` required).
- **Matched Pollard $\rho$ Control:** Run cold $W = 16$ Teske Pollard $\rho$ (`4` deterministic targets per curve = `60` total solves) on the exact same `15` composite-degree curves, counting exact $\mathbb{F}_{2^k}$-operations (`f2k_ops`) and EC steps, verifying `[k_rec]G == Q` on `60/60`.

---

## 3. Panel 2 — Complete ANSI X9.62 `c2pnb176 / 208 / 272 / 304 / 368` Security Audit

For all `5` standardized ANSI X9.62 composite binary curves:
- `c2pnb176v1` ($b = 176 = 11 \cdot 16$, $t = 147$, $h = 65390$, $\log_2 r \approx 160.00$),
- `c2pnb208w1` ($b = 208 = 13 \cdot 16$, $t = 441$, $h = 65096$, $\log_2 r \approx 192.01$),
- `c2pnb272w1` ($b = 272 = 17 \cdot 16$, $t = 251$, $h = 65286$, $\log_2 r \approx 256.01$),
- `c2pnb304w1` ($b = 304 = 19 \cdot 16$, $t = 467$, $h = 65070$, $\log_2 r \approx 288.01$),
- `c2pnb368w1` ($b = 368 = 23 \cdot 16$, $t = 145$, $h = 65392$, $\log_2 r \approx 352.00$),

we enumerate all `8` proper composite factorizations $(k, n)$ with $k \cdot n = b$, $k \ge 2$, $n \ge 2$ (`40` rows total) and compute:
1. **Pollard $\rho$ Baselines:** generic field-degree `b/2` (`88, 104, 136, 152, 184` bits), prime-subgroup $\log_2\sqrt{\pi r / 2}$, and $\langle \pi_{16}, -1 \rangle$-quotiented matched $\rho$.
2. **Gaudry $m = n$ Subfield Index Calculus:**
   - Asymptotic 2-LP exponent $(2 - 2/n) k$ bits (e.g., `n = 4`: `0.375 b` = `66, 78, 102, 114, 138` bits; `n = 8`: `0.21875 b` = `38.5..80.5` bits),
   - Calibrated 2-LP rebalanced total cost $\log_2(\text{EC-ops})$ incorporating $n!$-factor, optimal $|\mathcal{B}| = q^{\alpha^*}$, and calibrated per-trial algebraic cost $c_{\text{trial}}(n, k)$ (from Panel 1 for $n = 2, 3$; Frobenius-reduced $D_{\text{red}} = 512$ and unreduced $D = 4096$ F4/FGLM constants for $n = 4$; and the $2^n$-exponential Gröbner solving-degree ceiling $D_{\text{red}}(n) \ge 2^{n(n-1)/2 + \dots}$ for $n \ge 8$, proving why $n = 4$ is the practical sweet spot while $n = 8$ hits the Gröbner wall).
3. **GHS / Diem Genus-$g$ Cover Descent Ceiling:** $(2 - 2/g) k$ bits for $g \in \{4, 5, 6, 8\}$ at $n = 4$ and $n = 8$, documenting why every `c2pnb` curve with $4 \mid b$ admits strictly sub-rho classical attacks (`< b/2` bits, `> 2^{20}x` theoretical sub-rho break on `c2pnb176..368`).

---

## 4. Panel 3 — Prime-Field $E(\mathbb{F}_p)$ ($n = 1$) & Prime-Degree Binary $E(\mathbb{F}_{2^q})$ Immunity Contrast (`12..20b`)

1. **Corpus (`16` Curves, `64/64` Verified Cold $W = 16$ Pollard $\rho$ Solves):**
   - `10` prime-order prime-field curves $E(\mathbb{F}_p)$ across bits `[12, 12, 14, 14, 16, 16, 18, 18, 20, 20]` (`4` deterministic targets/curve = `40` verified solves),
   - `6` prime-degree binary curves $E(\mathbb{F}_{2^q})$ with $q \in [13, 13, 17, 17, 19, 19]$ and large prime subgroup order $r$ (`4` targets/curve = `24` verified solves).
2. **Exact Subfield-Lattice Audit:** Verify `0` proper intermediate subfields for all `10` prime fields ($[\mathbb{F}_p : \mathbb{F}_p] = 1$), all `6` prime-degree binary fields ($\mathrm{divisors}(q) = \{1, q\}$), and `8` deployed standards (`secp256k1`, `NIST-P256`, `NIST-P384`, `NIST-P521`, `c2tnb191v1`, `c2tnb239v1`, `c2tnb359v1`, `c2tnb431r1`).
3. **Live Prime-Field $m = 2$ ($S_3$) Without Composite Subfield ($\Omega(p^{2/3})$ Degeneration):**
   - On `8` prime-field curves (`12..18b`), run live $m = 2$ index calculus with optimal subset factor base $|\mathcal{B}| = \lceil p^{1/3} \rceil$, verifying `100%` exact prime-field $S_3(x_1, x_2, x_R) = 0$ and `100%` exact `[k_rec]G == Q` recovery.
   - Measure BOTH the idealized-$O(1)$-oracle lower bound ($\text{trials} + |\mathcal{B}|^2$, scaling at OLS slope $\approx 0.67 \approx 2/3 > 0.50$) and actual non-oracle `ops` ($\Omega(p)$), proving strict loss against matched $W = 16$ Pollard $\rho$ ($\approx 0.50$).

---

## 5. Lean 4 Formalization (`lean/CompositeC2pnbWeilDescentVsFp.lean`)

- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms (`#print axioms` checked).
- Formalizes:
  1. Gaudry–Diem Composite-Extension Win Theorem: $4(n - 1) < n^2 \iff n \ge 3$ for $n \ge 2$ (`n = 2` exact tie `4 = 4`; `n = 3` strict win `8 < 9`, i.e. `4/9 < 1/2`; `n = 4` strict win `12 < 16`, i.e. `3/8 < 1/2`), plus non-LP threshold (`n >= 4`),
  2. Exact ANSI X9.62 `c2pnb176 / 208 / 272 / 304 / 368` composite factorizations (`4 | b`, `8 | b`, `16 | b`) and strict `< b/2` sub-rho witnesses (`66 < 88`, `78 < 104`, `102 < 136`, `114 < 152`, `138 < 184`) plus GHS genus $g \in \{4, 5, 6, 8\}$ sub-rho bounds,
  3. Prime-degree divisor-triviality ($\mathrm{IsPrimeNat}\ q \implies \forall n,\ 2 \le n < q \implies n \nmid q$) and concrete primality witnesses (`13, 17, 19, 163, 191, 233, 239, 283`),
  4. Prime-field $n = 1$ immunity: $0$ proper subfields, GHS genus-$g$ impossibility over $\mathbb{F}_p$ ($2 - 2/g \ge 1 > 1/2$ for all $g \ge 2$), and the exact $\Omega(p^{2/3})$ degeneration theorem ($T \cdot B \ge p \land L \ge B^2 \implies (\max T L)^3 \ge p^2$, strictly beating Pollard $\rho$ by $\ge p^{1/6}$ in the wrong direction!),
  5. Characteristic-2 Frobenius-squaring & binary Semaev $S_3$ / $S_4$ structural identities and cofactor-projection invariance mod $r$.

---

## 6. Invalidation & Censoring Conditions
- Any Panel 1 relation failing exact $\pm P_1 \pm \dots \pm P_m = R$ on $E(\mathbb{F}_{2^{k \cdot n}})$ or any solve failing `[k_rec]G == Q` invalidates Panel 1.
- Any Panel 3 Pollard $\rho$ solve failing `[k_rec]G == Q` (target `64/64`) or any prime-field $m = 2$ solve failing $S_3 = 0$ or `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom axiom, `native_decide`, or theorem count `< 65` invalidates the Lean 4 formalization.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
