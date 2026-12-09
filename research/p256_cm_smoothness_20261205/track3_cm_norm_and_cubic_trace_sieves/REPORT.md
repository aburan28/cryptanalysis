# Track 3 Report: Auxiliary Imaginary-Quadratic CM-Norm Reconstruction, Cubic 2-Torsion Étale Trace/Norm Sieves, and Semicubical Weierstrass Lift Barriers on NIST P-256

**Project:** Complex Multiplication Notions of Smoothness for ECDLP on NIST P-256  
**Scope & Compliance:** Strictly non-special ordinary curves ($j(E) \not\equiv 0, 1728 \pmod p$, $D_0(t^2-4p) \notin \{-3, -4\}$, and $D_0(D_{\text{aux}}) \notin \{-3, -4\}$) and **100% Pure Algebraic Index Calculus** (zero BSGS, zero Pollard $\rho$/kangaroo/DP walks, zero generic collision search).

---

## 1. Candidate CM-Norm & Cubic-Semaev Smoothness Notions Investigated

Even though NIST P-256's intrinsic Frobenius order $\mathcal{O}_K = \mathbb{Z}[\pi_{256}]$ has huge discriminant $|\Delta_{\text{CM},256}| \approx 2^{258}$, all five non-special class-number-1 imaginary quadratic UFDs
$$D \in \{-11, -19, -43, -67, -163\} \qquad (D_0(D) = D \notin \{-3, -4\})$$
**split completely in $\mathbb{F}_{p_{256}}$** ($\left(\frac{D}{p_{256}}\right) = +1$, $(p_{256}) = \mathfrak{p}_D \bar{\mathfrak{p}}_D$ in $\mathcal{O}_D$). Track 3 tests four distinct algebraic smoothness hypotheses built from $\mathcal{O}_D$ and Semaev's cubic 2-torsion algebra $\mathcal{A} = \mathbb{F}_{p_{256}}[\alpha]/(\alpha^3 - 3\alpha + b_{256})$:

1. **Rank-4 $\mathcal{O}_D$-Rational Reconstruction (`Model A` $\bmod\, p \mathcal{O}_D$ vs. `Model B` $\bmod\, \mathfrak{p}_D$):**  
   Replacing $\mathbb{Z}$-rational reconstruction $a \equiv x b \pmod p$ ($|a|, |b| \sim p^{1/2}$) by $\alpha \equiv x \beta$ in the UFD $\mathcal{O}_D$, hoping for smaller algebraic norms $N_{K/\mathbb{Q}}(\alpha), N_{K/\mathbb{Q}}(\beta)$ or lifted Semaev $S_3$ vanishing in $\mathcal{O}_D$.
2. **Cubic 2-Torsion Kummer / Étale Norm Smoothness (`Theorems 1–3`):**  
   Using Semaev's single-trace identity $S_3(x_1, x_2, x_3) = \operatorname{Tr}_{\mathcal{A}/\mathbb{F}_p}\!\left(-\frac{q_\alpha(x_1) q_\alpha(x_2) q_\alpha(x_3)}{2(3\alpha^2 + a)}\right)$ over $\mathcal{A} = \mathbb{F}_{p_{256}^3}$ ($\alpha^3 - 3\alpha + b_{256}$ verified irreducible over $\mathbb{F}_{p_{256}}$), either via cubic 2-descent $x(P) - \alpha \bmod (\mathbb{F}_{p^3}^\times)^2$ or by ranking factor-base points via $N_{\mathcal{A}/\mathbb{F}_p}(q_\alpha(x))$.
3. **Isomorphic Short-Weierstrass Lifts to $\mathbb{Z}[X]$ (`Theorem 7a`):**  
   Searching over all $\mathbb{F}_{p_{256}}$-isomorphisms $(x, y) \mapsto (u^2 x, u^3 y)$ ($u \in \mathbb{F}_{p_{256}}^\times$) for a small-coefficient integer cubic $X^3 + A_0 X + B_0 \in \mathbb{Z}[X]$ ($A_0 \equiv -3 u^4, B_0 \equiv b_{256} u^6 \pmod{p_{256}}$) to build a number-field sieve over $\mathbb{Q}[T]/(T^3 + A_0 T + B_0)$.
4. **Koblitz–Silverman Global CM Elliptic Smoothness (`Xedni-CM`):**  
   Lifting tuples of points from $E(\mathbb{F}_p)$ to global CM curves $E_D^{(d)}/\mathbb{Q}$ of small discriminant $D \in \{-11, -19, -43, -67, -163\}$. `[pcc:unverified]`

---

## 2. Exact Theorems & Live 256-Bit NIST P-256 Audit (`cm_norm_cubic_audit.gp`)

Executed in [`cm_norm_cubic_audit.gp`](cm_norm_cubic_audit.gp) and exported to [`cm_norm_audit.json`](cm_norm_audit.json):

### 2.1 Tensor Degeneracy & Prime-Ideal Conservation (`Theorem 7b`)
- **Model A ($\alpha \equiv x \beta \pmod{p_{256}\mathcal{O}_D}$, $\det = p_{256}^2$):**  
  For every non-special $D < -4$, $\Lambda_D(x) = L_{\mathbb{Z}}(x) \otimes_{\mathbb{Z}} \mathcal{O}_D$ satisfies $N_{K/\mathbb{Q}}(v_0 + \omega_D v_1) \ge \frac{|D|}{4}\|v_1\|^2 > \|v_0\|^2$. Across **50/50** multiples $[k]G_{256}$ on real NIST P-256 (`D = -11` and `D = -19`), LLL finds a **100% pure-$\mathbb{Z}$ shortest vector** (`50/50` have zero $\omega_D$-component!) with mean $\log_{p_{256}} \max(N(\alpha), N(\beta)) = \mathbf{0.9936}$.
- **Model B ($\alpha \equiv x \beta \pmod{\mathfrak{p}_D}$, $\det = p_{256}$):**  
  Working modulo a single split prime ideal $\mathfrak{p}_D \mid (p_{256})$ gives $\log_{p_{256}} \max(N(\alpha), N(\beta)) = \mathbf{0.4962}$ ($D=-11$) and $\mathbf{0.4978}$ ($D=-19$), **but** the joint norm product $N(\alpha) N(\beta)$ satisfies $\log_{p_{256}}(N(\alpha)N(\beta)) = \mathbf{0.9850}$ ($D=-11$) and $\mathbf{0.9871}$ ($D=-19$) — identical to standard $\mathbb{Z}$-rational reconstruction ($|a|\cdot|b| \sim p_{256}$). Worse, across **25 collinear triples** $[k]G_{256} + [k+1]G_{256} + (-[2k+1]G_{256}) = \mathcal{O}$, the cleared Semaev polynomial $S_3^{\text{cleared}}(\alpha_i, \beta_i) \in \mathfrak{p}_D \setminus \{0\}$ has non-zero algebraic norm $\Theta(p_{256}^{3.47})$, preventing unreduced $\mathcal{O}_D$ polynomial lifting.

### 2.2 Cubic Doubling-Square Law, 4-Division Norm & Prime-Order 2-Descent Triviality (`Theorems 1–3`)
- In $\mathcal{A} = R[\alpha]/(\alpha^3 + a\alpha + b)$, $q_\alpha(x) = (x^2 - a) - 2x\alpha - 2\alpha^2$ satisfies:
  $$q_\alpha(x)^2 = (x^4 - 2ax^2 - 8bx + a^2) - 4(x^3 + ax + b)\alpha = 4 y^2 \big(x([2]P) - \alpha\big),$$
  $$\operatorname{Tr}_{\mathcal{A}/R}(q_\alpha(x)) = 3x^2 + a, \qquad N_{\mathcal{A}/R}(q_\alpha(x)) = \frac{\psi_4(x, y)}{4y} = x^6 + 5ax^4 + 20bx^3 - 5a^2x^2 - 4abx - a^3 - 8b^2.$$
- Because $n_{256}$ is odd prime, writing $P = [2]Q$ with $Q = [(n_{256}+1)/2]P$ gives $x_P - \alpha = \big(q_\alpha(x_Q)/(2y_Q)\big)^2 \in (\mathbb{F}_{p_{256}^3}^\times)^2$ for **100% of $P \in E_{256}(\mathbb{F}_{p_{256}})\setminus\{\mathcal{O}\}$**: the cubic Schaefer/2-descent homomorphism vanishes identically on $E_{256}(\mathbb{F}_{p_{256}})$.

### 2.3 Semicubical Isomorphic Lift Floor $|\Delta| = \Omega(p^{6/5})$ (`Theorem 7a`)
- Any isomorphic short-Weierstrass lift $X^3 + A_0 X + B_0 \in \mathbb{Z}[X]$ satisfies $b_{256}^2 A_0^3 + 27 B_0^2 \equiv 0 \pmod{p_{256}}$. Balancing $|A_0| \le p^a, |B_0| \le p^b$ ($a + b \ge 1$) forces $\max(3a, 2b) \ge 6/5$ ($|\Delta_{\min}| = \Omega(p_{256}^{6/5}) \approx 2^{307.2}$).
- On real 256-bit NIST P-256:
  - **0 hits** across all continued-fraction convergents of $-27 b_{256}^{-2} \bmod p_{256}$ and across 17 weighted LLL reductions targeting $|A_0|, |B_0| < 2^{80}$;
  - Exhaustive 4th/6th-root search over $|A_0| \le 50{,}000$ yields $\min |B_0| = 2^{240.67} > 2^{80}$, and over $|B_0| \le 10{,}000$ yields $\min |A_0| = 2^{242.51} > 2^{80}$.

### 2.4 Koblitz–Silverman Global CM Lift Audit
- `0/7` non-special class-number-1 CM $j$-invariants match $j(E_{256}) \bmod p_{256}$, and even when $j(E) \equiv j_D \pmod p$ is artificially forced on 5 prime-order scaled curves, simultaneous rational lifting of $r \in \{3, 4, 5\}$ points across twists $|d| \le 50$ achieves **`0/50`** hits.

---

## 3. Multi-Scale Pure-IC C Benchmark (`L = 14 .. 21` Bits, `160/160` Verified DLs)

Implemented in [`cm_norm_ic_bench.c`](cm_norm_ic_bench.c) and exported to [`results.json`](results.json) on prime-order $a = -3$ curves where $D = -11$ splits in $\mathbb{F}_p$ (`5` targets/curve, zero BSGS, zero $\rho$):

| Bits $L$ | $p$ | $B = \lfloor p^{1/3} \rceil$ | `IC0_Int` Samples | `IC0_Int` Total Ops | `IC1_CM_Norm / IC0` Ops | `IC2_SplitRatio / IC0` Ops | `IC3_Fp3_4DivNorm / IC0` Ops | Verified DLs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 8,209 | 20 | 307 | 157,940 | `1.92x` | `1.21x` | `2.02x` | `20/20` |
| 15 | 16,417 | 25 | 496 | 275,157 | `1.00x` | `0.63x` | `1.74x` | `20/20` |
| 16 | 32,783 | 32 | 1,300 | 799,507 | `0.82x` | `0.58x` | `0.61x` | `20/20` |
| 17 | 65,563 | 40 | 1,738 | 1,254,321 | `0.79x` | `1.36x` | `0.75x` | `20/20` |
| 18 | 131,101 | 51 | 1,795 | 1,490,116 | `1.56x` | `1.91x` | `1.99x` | `20/20` |
| 19 | 262,271 | 64 | 5,982 | 6,208,605 | `0.75x` | `1.05x` | `0.66x` | `20/20` |
| 20 | 524,309 | 81 | 9,066 | 10,832,696 | `1.00x` | `0.53x` | `0.80x` | `20/20` |
| 21 | 1,048,589 | 102 | 16,681 | 24,884,021 | `0.63x` | `0.88x` | `1.19x` | `20/20` |

- **OLS Scaling Slopes ($\log_2 \text{ops} / \log_2 n$, $L = 14..21$):** `IC0` = `1.0347`, `IC1_CM_NormForm` = `0.9067`, `IC2_CM_SplitIdeal_Ratio` = `1.0176`, `IC3_Fp3_4DivNorm` = `0.9250`.

---

## 4. Cryptanalytic Verdict on Track 3

- **Status:** **Algebraically Closed (Negative for Sub-Baseline ECDLP Speedup on NIST P-256).**
- Auxiliary split CM orders $\mathcal{O}_D$ ($D \in \{-11, -19, -43, -67, -163\}$) suffer exact tensor degeneracy modulo $p\mathcal{O}_D$, Dickman norm-product conservation + $\Theta(p^{3.47})$ degree-6 Semaev modular wrap modulo $\mathfrak{p}_D$, trivial prime-order $\mathbb{F}_{p^3}$ 2-descent, and an $\Omega(p^{6/5}) \approx 2^{307.2}$ discriminant barrier on isomorphic Weierstrass lifts. `[pcc:unverified]`
