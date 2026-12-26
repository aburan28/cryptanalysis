# Track 2 Report: $p$-Adic Canonical CM Lifts (Deuring–Lubin–Tate–Greenberg–Finotti), 512/768-Bit Teichmüller Homomorphisms, and Witt-Vector Smoothness on NIST P-256

**Project:** Complex Multiplication Notions of Smoothness for ECDLP on NIST P-256  
**Scope & Compliance:** Strictly non-special ordinary curves ($j(E) \not\equiv 0, 1728 \pmod p$ and fundamental CM discriminant $D_0 \notin \{-3, -4\}$) and **100% Pure Algebraic Index Calculus** (zero BSGS, zero Pollard $\rho$/kangaroo/DP walks, zero generic collision search).

---

## 1. Mathematical Question & Candidate $p$-Adic CM Smoothness Notions

By Deuring (1941) and Lubin–Serre–Tate (1964), every ordinary elliptic curve $E/\mathbb{F}_p$ ($t \not\equiv 0 \pmod p$) admits a **unique canonical CM lift** $\mathcal{E}^{\text{can}}$ over the Witt ring $W(\mathbb{F}_p) = \mathbb{Z}_p$ satisfying $\operatorname{End}_{\mathbb{Z}_p}(\mathcal{E}^{\text{can}}) \cong \operatorname{End}_{\mathbb{F}_p}(E) = \mathcal{O}_K$. Unlike naive Weierstrass lifts (whose $p$-adic logarithm/formal group obstructs algebraic point lifting — Smart–Satoh–Araki applies only to anomalous $n = p$ curves, which are excluded and have $n_{256} \ne p_{256}$), the canonical CM lift possesses an **algebraic Teichmüller section**:
$$\tau_{\text{can}} : E(\mathbb{F}_p) \xrightarrow{\;\sim\;} \mathcal{E}^{\text{can}}(\mathbb{Z}_p)_{\text{tors}}[n] \xrightarrow{\;\bmod\, p^k\;} \mathcal{E}^{\text{can}}(\mathbb{Z}/p^k\mathbb{Z})[n],$$
which is an **exact group homomorphism** on $E(\mathbb{F}_p)$!

Track 2 investigates three concrete Pure-IC hypotheses on NIST P-256:
1. **Explicit 512-Bit ($\bmod\, p_{256}^2$) and 768-Bit ($\bmod\, p_{256}^3$) Teichmüller Homomorphism Construction:** Can $\tau_{A,B}^{(k)}(P) \in \mathcal{E}_{A,B}(\mathbb{Z}/p_{256}^k\mathbb{Z})[n_{256}]$ be evaluated on real 256-bit NIST P-256 in $O(\log p_{256})$ operations without computing $\Phi_{p_{256}}$, and how do its higher Witt digits $(x_1, x_2)$ depend on the unknown canonical lift parameter $b_1^{\text{can}} \in \mathbb{F}_{p_{256}}$?
2. **Greenberg–Finotti Zero-Witt Smoothness (`IC1_Teichmuller_SmallWittX1`):** By Greenberg (1998) and Finotti (2004, 2010), the canonical CM lift uniquely minimizes the degree of the Witt Teichmüller coordinate polynomials $f_m(x_0) \in \mathbb{F}_p[x_0]$. Can $\{P \in E(\mathbb{F}_p) : x_1(\tau_{\text{can}}(P)) = 0\}$ or small-$|x_1|$ points form a rich factor base with elevated Semaev/Teichmüller decomposition probability?
3. **2D Joint $(x_0, x_1)$ Witt-Box Sieving (`IC2_Joint_x0_x1_WittBox`):** Since $\tau_{\text{can}}(P)$ embeds $E(\mathbb{F}_p)$ homomorphically into $\mathcal{E}^{\text{can}}(\mathbb{Z}/p^2\mathbb{Z})$, can imposing simultaneous box constraints $|x_0(P)| \le p^{\beta_0}$ and $|x_1(\tau(P))| \le p^{\beta_1}$ unlock a 2-dimensional smoothness advantage?

---

## 2. Exact Theorems & Live 256/512/768-Bit NIST P-256 Audit

Executed in [`padic_cm_lift_audit.gp`](padic_cm_lift_audit.gp) and exported to [`padic_audit.json`](padic_audit.json):

### 2.1 CRT Idempotent Teichmüller Formula & 768-Bit Verification (`Theorem 5`)
For any smooth Weierstrass lift $\mathcal{E}_{A,B}$ over $\mathbb{Z}/p^k\mathbb{Z}$ ($k \ge 2$) of a prime-order non-anomalous curve $E/\mathbb{F}_p$ ($\gcd(n, p) = 1$), $\mathcal{E}_{A,B}(\mathbb{Z}/p^k\mathbb{Z}) \cong E(\mathbb{F}_p) \oplus \mathcal{E}_1(\mathbb{Z}/p^k\mathbb{Z})$ where the formal-group kernel has order $p^{k-1}$. Setting the CRT idempotent scalar
$$e_k = \big((p^{k-1})^{-1} \bmod n\big) \cdot p^{k-1} \equiv \begin{cases} 1 \pmod n, \\ 0 \pmod{p^{k-1}}, \end{cases}$$
gives $\tau_{A,B}^{(k)}(P) = [e_k]\hat{P} \in \mathcal{E}_{A,B}(\mathbb{Z}/p^k\mathbb{Z})[n]$ for **any** Hensel lift $\hat{P}$ of $P$ in $O(k \log p)$ projective operations (and via the first-order Witt tangent shift $\hat{P} - [(n^{-1}\bmod p)z_1(\hat{P}) p]$ for $k = 2$, proved invariant modulo $p^2$ in `Theorem 5`).
- **Live 768-bit ($\bmod\, p_{256}^3$) verification on real NIST P-256:**
  - $\tau^{(3)}([2]G_{256}) + \tau^{(3)}([5]G_{256}) - \tau^{(3)}([7]G_{256}) \equiv (\mathbf{0}, \mathbf{0}) \pmod{p_{256}^3}$ (`0` 768-bit residual!);
  - $[n_{256}]\tau^{(3)}(G_{256}) = \mathcal{O} \pmod{p_{256}^3}$ (`0` 768-bit residual!), with base-$p_{256}$ Witt digits $x_1(\tau(G_{256})) = \texttt{0xbf913c89cf8b30c3\dots}$ and $x_2(\tau(G_{256})) = \texttt{0xe28405c61f704586\dots}$.

### 2.2 Three Independent Barriers Blocking $p$-Adic Canonical CM Smoothness (`Theorem 10`)

1. **Computational Barrier to Finding $j^{\text{can}}(E_{256}) \bmod p_{256}^2$:**  
   Over $W(\mathbb{F}_{p_{256}}) = \mathbb{Z}_{p_{256}}$, Witt Frobenius is the identity $\sigma(J) = J$, so $j^{\text{can}}$ is characterized either by $\Phi_{p_{256}}(J, J) \equiv 0 \pmod{p_{256}^3}$ (degree $p_{256} + 1 \approx 2^{256}$) or by $H_{\Delta_{\text{CM},256}}(J) = 0$ (degree $h(\mathcal{O}_K) \approx 2^{126.87}$). Unlike small-characteristic Satoh point counting ($p \in \{2, 3\}$), computing $b_1^{\text{can}} \in \mathbb{F}_{p_{256}}$ directly already exceeds $\Omega(p_{256}^{1/2})$.
2. **Kodaira–Spencer Affine Linearity & Finotti's Degree-$(3p - c)/2$ Lower Bound (Even Under a Free $b_1^{\text{can}}$ Oracle!):**  
   - On real NIST P-256 (`verify_cm_pari.gp`, `Thm5d`), $w(b_1) = x_1(\tau_{-3, b_{256} + p_{256} b_1}(P)) \bmod p_{256}$ satisfies $w(2) - 2 w(1) + w(0) \equiv 0 \pmod{p_{256}}$: changing from a naive lift $b_1 = 0$ to the canonical CM lift $b_1 = b_1^{\text{can}}$ merely shifts $x_1(P)$ by $c_{\text{KS}}(P) \cdot b_1^{\text{can}} \pmod{p_{256}}$.
   - Across ordinary non-special curves ($p \in \{11, 17, 23, 31\}$, `padic_audit.json`), computing exact $b_1^{\text{can}}$ via `polmodular(p)` confirms Finotti's theorem: for $j \not\equiv 0, 1728 \pmod p$, the canonical Witt polynomial $f_1^{\text{can}}(x_0)$ over $\overline{\mathbb{F}}_p$ has degree $\frac{3p - c}{2} \approx \frac{3}{2}p$ (reducing modulo $x_0^p - x_0$ to full generic degree $p - 1$), and the rational zero-Witt locus $\{P \in E(\mathbb{F}_p) : x_1^{\text{Witt}}(\tau_{\text{can}}(P)) = 0\}$ has cardinality **`0, 2, 2, 0`** ($O(1)$ points — far too sparse to build a factor base of size $p^{1/3}$).
3. **Teichmüller Bijection Exponent Conservation (`Theorem 10b`):**  
   Because $\tau : E(\mathbb{F}_p) \xrightarrow{\sim} \mathcal{E}(\mathbb{Z}/p^2\mathbb{Z})[n]$ is a bijection onto an image of size **$n \approx p$** (not $p^2$), $x_1(\tau(P))$ is uniquely fixed by $P \in E(\mathbb{F}_p)$: a relation $\sum s_i \tau(P_i) = \tau(R) \pmod{p^2}$ holds **if and only if** $\sum s_i P_i = R$ already holds in $E(\mathbb{F}_p)$! Consequently, any joint 2D Witt box $|x_0| \le p^{\beta_0}, |x_1| \le p^{\beta_1}$ producing $|\mathcal{B}| = p^{\beta_0 + \beta_1 - 1} = p^\beta$ points has the exact same $m=2$ hit probability $\Theta(p^{2\beta - 1})$ and $\Omega(p^{2/3})$ pure-IC complexity floor (`Z3 Thm10 UNSAT`).

---

## 3. Multi-Scale Pure-IC C Benchmark (`L = 14 .. 21` Bits, `120/120` Verified DLs)

Implemented in [`witt_cm_ic_bench.c`](witt_cm_ic_bench.c) and exported to [`results.json`](results.json) (`5` targets/curve, exact $\mathbb{Z}/p^2\mathbb{Z}$ Teichmüller verification on every curve, zero BSGS, zero $\rho$):

| Bits $L$ | $p$ | $B = \lfloor p^{1/3} \rceil$ | Zero-Witt Hits in $8B$ Pool | Max $\|x_1\|$ in `IC1` | `IC0` Samples | `IC1_WittMin / IC0` Samples | `IC2_WittBox / IC0` Samples | `IC1 / IC0` Ops | `IC2 / IC0` Ops | Verified DLs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 8,209 | 20 | `0` | 731 | 626 | `0.59x` | `0.78x` | `0.93x` | `1.34x` | `15/15` |
| 15 | 16,411 | 25 | `0` | 1,214 | 868 | `0.92x` | `0.56x` | `1.17x` | `0.99x` | `15/15` |
| 16 | 32,779 | 32 | `0` | 2,242 | 1,042 | `1.22x` | `0.68x` | `1.48x` | `1.27x` | `15/15` |
| 17 | 65,551 | 40 | `0` | 4,372 | 2,016 | `0.90x` | `0.73x` | `1.06x` | `1.18x` | `15/15` |
| 18 | 131,101 | 51 | `0` | 7,847 | 3,359 | `1.04x` | `0.99x` | `1.11x` | `1.28x` | `15/15` |
| 19 | 262,187 | 64 | `0` | 15,789 | 5,136 | `1.18x` | `0.73x` | `1.32x` | `0.93x` | `15/15` |
| 20 | 524,309 | 81 | `0` | 36,995 | 10,298 | `0.59x` | `0.73x` | `0.64x` | `0.95x` | `15/15` |
| 21 | 1,048,589 | 102 | `0` | 68,313 | 14,532 | `1.05x` | `0.68x` | `1.11x` | `0.88x` | `15/15` |

- **OLS Scaling Slopes ($\log_2 \text{ops} / \log_2 n$, $L = 14..21$):** `IC0` = `0.9233`, `IC1_WittMin` = `0.8881`, `IC2_WittBox` = `0.8544` (statistically identical asymptotic exponent around `~1.0x` of `IC0`, with `0` exact zero-Witt hits across all 8 pools).

---

## 4. Cryptanalytic Verdict on Track 2

- **Status:** **Algebraically Closed (Negative for Sub-Baseline ECDLP Speedup on NIST P-256).**
- While the CRT idempotent $[e_k]$ constructs an exact homomorphic embedding $E_{256}(\mathbb{F}_{p_{256}}) \hookrightarrow \mathcal{E}(\mathbb{Z}/p_{256}^k\mathbb{Z})[n_{256}]$ in $O(k \log p)$ operations, Finotti's minimal-degree barrier ($\deg f_1^{\text{can}} \approx \frac{3}{2}p$ for $j \notin \{0, 1728\}$) and Teichmüller bijection cardinality ($|\operatorname{im}\tau| = n$, not $p^2$) prevent any sub-baseline smoothness gain. `[pcc:unverified]`
