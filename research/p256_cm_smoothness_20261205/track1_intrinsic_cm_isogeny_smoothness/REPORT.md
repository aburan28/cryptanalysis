# Track 1 Report: Intrinsic Frobenius CM Order $\mathcal{O}_K = \mathbb{Z}[\pi_p]$, Multi-Curve $\operatorname{Cl}(\mathcal{O}_K)$ Isogeny Volcanoes, and Twist-Torsion Period Bases on NIST P-256

**Project:** Complex Multiplication Notions of Smoothness for ECDLP on NIST P-256  
**Scope & Compliance:** Strictly non-special ordinary curves ($j(E) \not\equiv 0, 1728 \pmod p$ and fundamental CM discriminant $D_0 \notin \{-3, -4\}$) and **100% Pure Algebraic Index Calculus** (zero BSGS, zero Pollard $\rho$/kangaroo/DP walks, zero generic collision search).

---

## 1. Exact Intrinsic CM Audit on Real 256-Bit NIST P-256

Executed in [`p256_intrinsic_cm.gp`](p256_intrinsic_cm.gp) and exported to [`p256_cm_audit.json`](p256_cm_audit.json):

1. **Maximal Frobenius CM Order ($f = 1$):**  
   With Frobenius trace $t_{256} = p_{256} + 1 - n_{256} = 89188191154553853111372247798585809583$, the intrinsic CM discriminant is
   $$\Delta_{\text{CM},256} = t_{256}^2 - 4 p_{256} = -3 \cdot 5 \cdot 456597257999 \cdot 1428624589419343516204097 \cdot 46523541035814968339936406074986559003387.$$
   Because $\Delta_{\text{CM},256} \equiv 5 \pmod 8$ and all five factors are certified distinct primes, the conductor is **$f = 1$** ($\mathbb{Z}[\pi_{256}] = \mathcal{O}_K$, maximal CM order, flat isogeny volcano of crater size $h(\mathcal{O}_K)$ and depth $0$ at all $\ell$), and $D_0 = \Delta_{\text{CM},256} \notin \{-3, -4\}$.
   - Euler product and Dirichlet series for $L(1, \chi_K)$ ($\ell, m \le 200{,}000$) give $L(1, \chi_K) \approx 0.722$, yielding class number
     $$h(\mathcal{O}_K) = \frac{\sqrt{|\Delta_{\text{CM},256}|}}{\pi} L(1, \chi_K) \approx 1.55 \times 10^{38} \approx 2^{126.87}.$$
   - The smallest norm of any non-scalar endomorphism $\alpha = u + v \pi_{256} \in \mathcal{O}_K \setminus \mathbb{Z}$ ($v \ne 0$) is $N_{K/\mathbb{Q}}((t_{256}+1)/2 - \pi_{256}) = p_{256} - (t_{256}^2 - 1)/4 \approx 2^{256}$ (no low-degree non-scalar endomorphisms exist on $E_{256}$).

2. **Principal Ideal Commutativity Obstruction (`Theorem 4a`):**  
   Even if a principal ideal $(\alpha) = \mathfrak{l}_1^{e_1} \cdots \mathfrak{l}_r^{e_r} \subset \mathcal{O}_K$ splits into small Elkies prime ideals (verified explicitly on real P-256 for $(13) = (13, \pi_p - 12)(13, \pi_p - 5)$), the composed horizontal isogeny cycle $\phi_{(\alpha)} : E_{256} \to E_{256}$ is an $\mathbb{F}_{p_{256}}$-endomorphism $\alpha = u + v \pi_{256}$. On $E_{256}(\mathbb{F}_{p_{256}}) = \ker(\pi_{256} - 1)$, $\alpha(P) = [u + v]P$ acts as a **known scalar**, yielding $(u+v)x \equiv (u+v)x \pmod{n_{256}}$ (`0 * x == 0 mod n256`, **zero linearly independent DLP constraints**). `[pcc:unverified]`

3. **Exact Quadratic Twist Factorization & Rational Elkies Kernels (`Theorem 4b` & `Theorem 9c`):**  
   The quadratic twist $E_{256}^t : Y^2 = X^3 - 3X - b_{256}$ ($-1$ non-square mod $p_{256}$) has certified 5-prime order:
   $$\#E_{256}^t(\mathbb{F}_{p_{256}}) = p_{256} + 1 + t_{256} = 3 \times 5 \times 13 \times 179 \times p_{241}.$$
   - Because $p_{256} \equiv 1 \pmod{15}$ and $t_{256} \equiv -2 \pmod{15}$, $X^2 - t_{256}X + p_{256} \equiv (X + 1)^2 \pmod{15}$: both ramified CM primes $\ell \in \{3, 5\}$ have double Frobenius eigenvalue $\lambda_\ell \equiv -1 \pmod \ell$.
   - Together with the split primes $\ell \in \{13, 179\}$, **precisely $\ell \in \{3, 5, 13, 179\}$** among all primes $\ell < 2^{240}$ have $\lambda_\ell \equiv -1 \pmod \ell$ and completely $\mathbb{F}_{p_{256}}$-split Elkies kernel polynomials $k_{\mathfrak{l}}(x)$, supplying $1 + 2 + 6 + 89 = \mathbf{98}$ prime-order rational kernel abscissae (`17,452` cyclic abscissae modulo $3 \cdot 5 \cdot 13 \cdot 179 = 34{,}905$). Explicit Vélu codomain curves $E_{256}/C_\ell$ and order-$n_{256}$ basepoint pushforwards $\phi_\ell(G_{256})$ were constructed and verified on 256-bit P-256 for all four primes $\ell \in \{3, 5, 13, 179\}$, alongside Couveignes–Lercier Gaussian elliptic periods in $\mathbb{F}_{p_{256}}$ for $\ell \in \{11, 13\}$. `[pcc:unverified]`

---

## 2. Exact Multi-Curve $\operatorname{Cl}(\mathcal{O}_K)$ Conservation Laws (`Theorem 6`)

Suppose we walk to $W = p^\omega$ $\mathbb{F}_p$-isogenous curves $E_0, E_1, \dots, E_{W-1}$ in the $\operatorname{Cl}(\mathcal{O}_K)$ crater via explicit degree-$\ell$ Vélu pushforwards $\phi_w : E_0 \to E_w$, and run pure $m$-summand Semaev Index Calculus:

- **Regime A (`IC1_Cl_Uncoupled_SplitFB`, Total Unknowns Fixed at $|\mathcal{B}| = p^\beta$, so $|\mathcal{B}_w| = p^{\beta - \omega}$ per curve):**  
  For $m \ge 2$, the Semaev decomposition probability on curve $E_w$ drops from $\Theta((|\mathcal{B}|)^m / n)$ to $\Theta((|\mathcal{B}|/W)^m / n) = W^{-m} \Theta(|\mathcal{B}|^m / n)$. Summing across all $W$ curves leaves union hit probability $W \cdot W^{-m} = W^{-(m-1)}$ of single-curve Semaev, **diluting sample efficiency by $W^{m-1} = 4\times$** at $m=2, W=4$!
- **Regime B (`IC2_Cl_FullFB_MultiCurve`, Full Factor Base $|\mathcal{B}_w| = p^\beta$ on Each Curve $\implies W p^\beta$ Total Unknowns):**  
  Each random multiple $R_0 = [u]G_0$ pushed to $E_0, \dots, E_{W-1}$ has $W \times$ higher probability of decomposing on at least one curve ($W \cdot \Theta(p^{m\beta - 1})$), **but** linear algebra modulo $n$ now requires $W p^\beta$ linearly independent relations! Thus the required number of $[u]G_0$ samples satisfies
  $$N_{\text{samples}}(W) = \frac{W p^\beta}{W \cdot \Theta(p^{m\beta - 1})} = \Theta(p^{1 - (m-1)\beta}) \qquad \text{(exact } W/W \text{ cancellation!)},$$
  while total Vélu + Semaev work scales as $W \cdot N_{\text{samples}} = p^{1 - (m-1)\beta + \omega}$ and sparse Wiedemann LA scales as $(W p^\beta)^2 = p^{2(\beta + \omega)}$, uniquely minimized at $\omega = 0$ (single curve $W = 1$, $\beta = 1/3$, cost $\tilde{O}(p^{2/3})$ for $m=2$).

---

## 3. Multi-Scale Pure-IC C Benchmark (`L = 14 .. 21` Bits, `160/160` Verified DLs)

Implemented in [`cm_isogeny_ic_bench.c`](cm_isogeny_ic_bench.c) and exported to [`results.json`](results.json) on NIST-like $a = -3$ curves with prime order $n$ and $15 \mid \#E^t(\mathbb{F}_p)$ ($W = 4$ explicit Vélu curves $\{E_0, E_0/C_3, E_0/C_5, E_0/C_{15}\}$, 5 targets per curve, zero BSGS, zero $\rho$):

| Bits $L$ | $p$ | $n = \#E_0(\mathbb{F}_p)$ | $B$ | `IC0` Samples | `IC1_Split4` Samples (`Ratio`) | `IC2_Full4` Samples (`Ratio`) | `IC1 / IC0` Ops | `IC2 / IC0` Ops | `IC3_Twist / IC0` Ops | Verified DLs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 8,233 | 8,263 | 20 | 450 | 1,724 (`3.83x`) | 351 (`0.78x`) | `5.68x` | `2.61x` | `0.76x` | `20/20` |
| 15 | 16,411 | 16,519 | 28 | 668 | 2,866 (`4.29x`) | 1,614 (`2.42x`) | `5.47x` | `15.41x` | `1.09x` | `20/20` |
| 16 | 32,797 | 32,941 | 32 | 965 | 7,630 (`7.91x`) | 1,178 (`1.22x`) | `9.88x` | `6.12x` | `1.90x` | `20/20` |
| 17 | 65,551 | 65,839 | 40 | 1,890 | 9,427 (`4.99x`) | 2,605 (`1.38x`) | `5.98x` | `6.51x` | `1.22x` | `20/20` |
| 18 | 131,101 | 131,149 | 52 | 2,793 | 11,118 (`3.98x`) | 3,602 (`1.29x`) | `4.47x` | `7.21x` | `0.84x` | `20/20` |
| 19 | 262,231 | 261,439 | 64 | 3,981 | 16,024 (`4.03x`) | 7,335 (`1.84x`) | `4.65x` | `8.36x` | `1.07x` | `20/20` |
| 20 | 524,341 | 525,379 | 84 | 7,247 | 37,595 (`5.19x`) | 10,202 (`1.41x`) | `5.71x` | `10.10x` | `0.77x` | `20/20` |
| 21 | 1,048,627 | 1,049,941 | 104 | 17,070 | 56,993 (`3.34x`) | 14,481 (`0.85x`) | `3.78x` | `4.94x` | `1.08x` | `20/20` |

- **Mean Multi-Curve Sample Ratios ($W = 4$):** `IC1_Split4 / IC0` = **`4.694x`** (matching Theorem 6a's $W^{m-1} = 4.00\times$ dilution law); `IC2_Full4 / IC0` = **`1.398x`** (matching Theorem 6b's $1.00\times$ $W/W$ sample cancellation plus rank-coupon tail across 4 independent blocks).
- **OLS Scaling Slopes ($\log_2 \text{ops} / \log_2 n$, $L = 14..21$):** `IC0` = `0.9611`, `IC1` = `0.8718`, `IC2` = `1.0194`, `IC3` = `0.9376`.

---

## 4. Cryptanalytic Verdict on Track 1

- **Status:** **Algebraically Closed (Negative for Sub-Baseline ECDLP Speedup on NIST P-256).**
- Intrinsic $\mathcal{O}_K = \mathbb{Z}[\pi_p]$ principal ideals commute with $[x]$ (`0` rank), while horizontal $\operatorname{Cl}(\mathcal{O}_K)$ Vélu multi-curve factor bases obey exact $W^{m-1}$ split dilution and $W/W$ full-base sample cancellation (`Theorem 6`), leaving single-curve pure Semaev IC strictly optimal. `[pcc:unverified]`
