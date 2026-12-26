# Experimental Protocol: Universal `m`-Arity Prime-Field Index-Calculus Exponent Dichotomy (`PRIME-GENERAL-M-ARITY-MITM-SEMAEV-EXPONENT-WALL-20261225`)

- **Study ID:** `PRIME-GENERAL-M-ARITY-MITM-SEMAEV-EXPONENT-WALL-20261225`
- **Experiment Spec:** `EXP-GMMS-001` (`EXP-GMMS-001.yaml`, `experiment.yaml`)
- **Date:** `2026-12-26`
- **Branch:** `research/prime-general-m-arity-mitm-semaev-20261225`
- **Status:** Pre-registered before implementation and measurement (`[pcc:unverified]`)

---

## 1. Scientific Question & Structural Hypothesis

In prime-field elliptic-curve index calculus on a prime-order curve $E(\mathbb{F}_p)$ of order $N = \#E(\mathbb{F}_p) \approx p$, an $m$-arity factor-base decomposition attempts to express randomized targets $R = [\alpha]G + [\beta]Q$ as signed sums of $m$ points from a coordinate-only factor base $B = \{\pm P_0, \dots, \pm P_{|B|-1}\}$ of size $|B|$:
$$\sum_{j=1}^{m} \epsilon_j P_{i_j} = \pm R, \qquad \epsilon_j \in \{+1, -1\}.$$

This study audits the **exact universal exponent dichotomy** separating idealized relation finding from every coordinate-only Meet-in-the-Middle (MITM) and algebraic Semaev $S_{m+1}$ relation solver across all arities $m \ge 2$ (`[pcc:unverified]`):

1. **Idealized Free-Oracle Escape ($m \ge 4$):** If an idealized $O(1)$ relation oracle returns a valid $m$-split of $R$ in $B$ at unit cost $1$ per target $R$, then collecting $\sim |B|$ relations requires $\Theta\!\left(\frac{m!}{2^m} \frac{N}{|B|^{m-1}}\right)$ oracle queries, while sparse weight-$m$ Wiedemann linear algebra modulo $N$ costs $\Theta(m |B|^2)$ field operations. Balancing these two phases at $|B|^*_{\text{oracle}} \asymp N^{1/(m+1)}$ yields total complexity:
   $$W^*_{\text{oracle}}(m) = \Theta\!\left(N^{\frac{2}{m+1}}\right),$$
   which crosses strictly below the Pollard-rho barrier $O(N^{1/2})$ **if and only if $m \ge 4$** ($m=2: 0.667$, $m=3: 0.500$, **$m=4: 0.400 < 0.500$**, **$m=5: 0.333 < 0.500$**) (`[pcc:unverified]`).

2. **Universal MITM `m`-Cancellation Wall (All $m \ge 2$, $1 \le a < m$):** Without a free oracle, any genuine coordinate-only MITM solver splits $m = a + (m - a)$ by precomputing a table $T_a$ of all non-cancelling signed $a$-sums ($|T_a| = \Theta(|B|^a / a!)$, costing $\Theta(|B|^a)$ build ops and $\Theta(|B|^a)$ RAM) and probing $R - S \in T_a$ over signed $(m-a)$-sums $S$ (stopping on the first hit per target $R$). Because each probe hits $T_a$ with probability $q_a = |T_a| / (N/2) \approx \frac{2^a}{a!} |B|^a / N$, finding $|B|$ relations requires $|B| / q_a \approx \frac{a!}{2^a} \frac{N}{|B|^{a-1}}$ probes — **completely independent of $m$** (the exponent of $|B|$ cancels identically: $1 - m + (m - a) = -(a - 1)$). Minimizing $|B|^a + N / |B|^{a-1}$ via Weighted AM-GM at $|B|^*_{\text{MITM}} \asymp N^{1/(2a-1)}$ forces:
   $$W^*_{\text{MITM}}(m, a) = \Omega\!\left(N^{\frac{a}{2a - 1}}\right) > \Omega\!\left(N^{1/2}\right) \qquad \forall\, m \ge 2, \; 1 \le a < m,$$
   with strict positive excess $\frac{a}{2a-1} - \frac{1}{2} = \frac{1}{4a-2} > 0$ AND exponential working memory $\Theta(N^{a/(2a-1)}) > \Omega(N^{1/2})$ (`[pcc:unverified]`).

3. **Semaev $S_{m+1}$ Algebraic Degree & Macaulay Explosion:** Over a prime field $\mathbb{F}_p$ (which admits no proper subfield for Weil descent), replacing MITM with algebraic root-finding on the Semaev summation polynomial $S_{m+1}(x_1, \dots, x_m, x_Q) = 0$ faces exponential partial degree $\deg_{x_i}(S_{m+1}) = 2^{m-1}$, total degree $\deg_{\text{tot}}(S_{m+1}) = m \cdot 2^{m-1}$, and factor-base membership polynomials $F_B(x_i) = \prod_{u \in B} (x_i - u)$ of degree $|B|$, driving the Fröberg–Bardet semi-regularity degree $d_{\text{reg}} = \lceil (m(|B|-1) + \deg_{\text{tot}})/2 \rceil$ and Macaulay dimension $\binom{m + d_{\text{reg}}}{m}$ far above both Pollard rho and MITM (`[pcc:unverified]`).

---

## 2. Experimental Panels & Verification Gates

All seeds and curve bit-lengths are frozen in `SEEDS.json` (`splitmix64-v1`). All implementations are zero-dependency Rust (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` clean) and zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`).

### Curve Corpus
- `27` cold prime-order ordinary non-anomalous short-Weierstrass curves $E(\mathbb{F}_p): y^2 = x^3 + a x + b$ (`3` independent curves per bit size across `12, 13, 14, 15, 16, 17, 18, 19, 20` bits; exact prime order $N = \#E(\mathbb{F}_p)$ verified by Hasse-interval BSGS and primality test, $N \ne p$, $t = p+1-N \ne 0$, generator $G$ verified of exact order $N$, target $Q = [k_{\text{true}}]G$).
- Coordinate-only factor base $B = \{P_0, \dots, P_{|B|-1}\}$: the $|B|$ smallest valid curve $x$-coordinates in $[0, p)$ with canonical representative $y_i \le (p-1)/2$. Relations use non-cancelling signed multisets $\sum_{j=1}^m \epsilon_j P_{i_j} = \pm R$ modulo $\langle -1 \rangle$.

### Panel 1 — Live Positive Control A: Exact Counted Free-Oracle `m = 2, 3, 4, 5`
- Curves: all `27` curves (`12..20b`).
- Arities: `m in {2, 3, 4, 5}` (`108` total end-to-end DLP solves).
- Optimal factor base size $|B| = \max\!\left(m, \operatorname{round}\!\left(\left(\frac{(m-1)(m-1)!}{2^{m+1}} N\right)^{1/(m+1)}\right)\right)$.
- Idealized $O(1)$ oracle: pre-indexes all non-cancelling signed $m$-multisets of $B$ into a canonical $x$-coordinate lookup map (unbilled oracle setup), then charges **exactly `1` oracle query op** per randomized target $R = [\alpha]G + [\beta]Q$. Every returned $m$-split is independently verified on-curve ($\sum \epsilon_j P_{i_j} = \pm R$).
- Linear algebra: genuine iterative `2`-core singleton-column pruning followed by genuine sparse Wiedemann (Berlekamp–Massey over $\mathbb{F}_N$) kernel recovery (cross-checked against exact sparse Gaussian elimination in unit tests), charging exact asymptotic weight-`m` Wiedemann cost $m \cdot |B|^2$ (and logging live matvec counts).
- Integrity gate: `108/108` (`100%`) exact `[k_rec]G == Q` recovery. Fit OLS log-log slopes of total free-oracle ops (`oracle_queries + m * |B|^2`) vs $\log_2 N$.

### Panel 2 — Core Cold Audit: Honest Coordinate-Only MITM `(m, a)` vs Matched `W = 16` `<-1>`-Rho
- Curves: the `21` curves in `12..18b` (`3` per bit size).
- MITM configurations: `(m, a) in {(2, 1), (3, 2), (4, 2), (4, 3), (5, 3)}` (`105` total end-to-end DLP solves, ZERO oracle).
- For `a = 1`, $|B| = \max(6, \operatorname{round}(N^{1/3}))$. For `a >= 2`, $|B| = \max\!\left(5, \operatorname{round}\!\left(\left(\frac{a-1}{a} \frac{(a!)^2}{2^{2a-1}} N\right)^{1/(2a-1)}\right)\right)$ — depending ONLY on `(a, N)`, testing `m`-cancellation directly.
- Honest MITM execution:
  1. Build table $T_a$ of all non-cancelling signed $a$-multisets (charging `1` op per entry and measuring peak table RAM bytes).
  2. For each randomized target $R = [\alpha]G + [\beta]Q$, probe signed $(m-a)$-multisets $S$ against $T_a$ (checking $x(R - S) \in T_a$, charging `1` op per probe) and **stop on the first hit** per target $R$. Every hit is independently verified on-curve.
  3. Solve via `2`-core pruning + sparse Wiedemann mod $N$ (charging $m \cdot |B|^2$ LA ops) and verify `[k_rec]G == Q`.
- Matched cold baseline: `W = 16`-lane Montgomery-batched `r = 16`-adding cycle-free `<-1>`-negation Pollard rho on all `27` curves (`4` targets/curve = `108` verified solves, `84` on Panel 2's `21` curves), recording mean EC-step ops and constant `O(1)` working RAM (`< 2 KiB`).
- Integrity gate: `105/105` MITM solves + `108/108` rho solves verify `[k_rec]G == Q` (`100%`), `0` unescaped traps.

### Panel 3 — Constructive Semaev `S_{m+1}` Degree & Macaulay Explosion + `256`-Bit `secp256k1` Crossover Audit
- Constructively build $S_3(x_1, x_2, x_3)$ and $S_4(x_1, x_2, x_3, x_4) = \operatorname{Res}_X(S_3(x_1, x_2, X), S_3(x_3, x_4, X))$ and evaluate $S_5(x_1, \dots, x_5) = \operatorname{Res}_X(S_4(x_1, x_2, x_3, X), S_3(x_4, x_5, X))$ over $\mathbb{F}_{10007}$ (`y^2 = x^3 + 3x + 7`):
  - Certify exact partial degrees $\deg_{x_i}(S_{m+1}) = 2^{m-1}$ (`2, 4, 8`) and total degrees $\deg_{\text{tot}}(S_{m+1}) = m \cdot 2^{m-1}$ (`4, 12, 32`) via exact monomial inspection and Newton finite differences along generic lines.
  - Verify `64/64` random on-curve $m$-tuples per arity (`192/192` total) satisfy exact vanishing $S_{m+1}(x(P_1), \dots, x(P_m), x(P_1 + \dots + P_m)) = 0 \pmod{10007}$.
- Compute the exact `256`-bit `secp256k1` comparison table across `<-1>`-rho (`127.83b`, `O(1)` RAM), free-oracle `m = 2..8`, honest MITM `a in {1, 2, 3, 4, 5, 10}`, and algebraic Semaev $S_{m+1}$ Macaulay/F5 (`m = 2..8`).

### Panel 4 — Zero-Dependency Core Lean 4 `v4.34.1` Formalization
- File: `lean/GeneralMArityMitmSemaev.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build, `>= 80` constructive `0-sorry` theorems, standard axioms only).
- Formalizes: exact MITM super-rho strict inequality `2a > 2a - 1` and exact gap `1/(4a-2)` + strict monotonicity; general constructive integer Weighted AM-GM for ALL `u, v >= 1` and universal MITM lower bound `(a-1)^(a-1) * a^a * (B^a + T)^(2a-1) >= (2a-1)^(2a-1) * p^a` + `(B^a + T)^2 > p` for ALL `a >= 2, B >= 1, p >= 1`; exact `m`-cancellation identities; free-oracle crossover dichotomy `2/(m+1) < 1/2 <-> m >= 4` and strict MITM-vs-oracle separation for all `1 <= a < m`; Semaev `2^{m-1}` degree explosion and `256`-bit security margins (`[pcc:unverified]`).

---

## 3. Reproducibility & Audit Requirements

- Benchmark run executed via `tools/benchrec.py` on a clean Commit 2 tree (`commit_dirty: false`, `< 20 s`), writing `benchmarks/20261225-prime-general-m-arity-mitm-semaev/results.json`.
- Pinned Otto certificate verifier `otto_lab/check_wave80a.py` + `otto audit --reverify` (exit `0`) + `otto lint-prose REPORT.md` (exit `0`).
- Vector publication figures `REPORT.svg` and `REPORT.pdf` (`< 64 KiB` each), generated deterministically from `results.json`.
- All empirical claims tagged `[pcc:unverified]`; zero `PCC-*` IDs minted.
