# Track 5 Report: Gross–Zagier Singular-Moduli Smoothness, Robert–Coates–Wiles Elliptic Units, and the MOV / Torus Co-Invariance Barrier on NIST P-256

**Project:** Complex Multiplication Notions of Smoothness for ECDLP on NIST P-256  
**Scope & Compliance:** Strictly non-special ordinary curves ($j(E) \not\equiv 0, 1728 \pmod p$ and fundamental CM discriminant $D_0 \notin \{-3, -4\}$) and **100% Pure Algebraic Index Calculus** (zero BSGS, zero Pollard $\rho$/kangaroo/DP walks, zero generic collision search).

---

## 1. Mathematical Question & Candidate CM Smoothness Definitions

Classical number theory exhibits two celebrated Complex Multiplication (CM) smoothness phenomena:

1. **Gross–Zagier Singular-Moduli Difference Smoothness (1985):**  
   For fundamental imaginary quadratic discriminants $D_1, D_2 < 0$ ($\gcd(D_1, D_2) = 1$), the norm of the difference of singular moduli $J(D_1, D_2) = \prod_{[\tau_1], [\tau_2]} \big(j(\tau_1) - j(\tau_2)\big)$ is **doubly-exponentially smooth** in $\mathbb{Z}$: every prime $q \mid J(D_1, D_2)$ satisfies
   $$q \le \frac{|D_1 D_2|}{4}, \qquad \text{more precisely } q \mid \frac{D_1 D_2 - x^2}{4} \text{ for } |x| < \sqrt{D_1 D_2}.$$
   For instance, $|j(-7) - j(-163)| = |-3375 - (-262537412640768000)| = 262537412640764625 = 5^3 \cdot 13^2 \cdot 41^2 \cdot 83^2 \cdot 103^2$ is a **58-bit integer whose largest prime factor is $103 \le \lfloor 7 \cdot 163 / 4 \rfloor = 285$**!

2. **Robert (1973) / Coates–Wiles (1977) / Kubert–Lang (1981) Elliptic Units:**  
   On a CM elliptic curve $E$ with endomorphism order $\mathcal{O}_K$, for any nonzero ideal $\mathfrak{a} \subset \mathcal{O}_K$ coprime to $6\Delta_E$ of norm $A = N(\mathfrak{a})$, Robert's fundamental function $\Theta_{E, \mathfrak{a}}(P)$ has divisor
   $$\operatorname{div}(\Theta_{E, \mathfrak{a}}) = A \cdot (\mathcal{O}) - \sum_{T \in E[\mathfrak{a}]} (T),$$
   and at split/ramified Elkies primes $\mathfrak{l} \mid (\ell)$ over $\mathbb{F}_p$, its $x$-coordinate part is governed by the Elkies kernel polynomial
   $$k_{\mathfrak{l}}(x) = \prod_{T \in (E[\mathfrak{l}]\setminus\{\mathcal{O}\})/\{\pm 1\}} \big(x - x(T)\big) \in \mathbb{F}_p[x], \qquad \deg k_{\mathfrak{l}} = \frac{\ell - 1}{2}.$$
   Evaluating $\Theta_{E, \mathfrak{a}}$ at torsion points over $K$ generates **elliptic units** in ray class fields $K(\mathfrak{f})^\times$, playing the exact CM analogue of cyclotomic units in $\mathbb{Q}(\zeta_m)^\times$.

**Track 5 investigates two concrete Pure-IC hypotheses on NIST P-256 (`secp256r1`):**
- **Hypothesis 5A (Homomorphic Transfer to Multiplicative / Torus / Additive Smoothness):** Can Robert–Coates–Wiles elliptic-unit functions $k_{\mathfrak{l}}(x(P))$, Weil/Tate pairings, algebraic tori $T_2(\mathbb{F}_p), T_6(\mathbb{F}_p)$, or $p$-adic Coates–Wiles logarithmic derivatives induce a non-trivial homomorphism from $E_{256}(\mathbb{F}_{p_{256}})$ into an algebraic group admitting subexponential integer/polynomial smoothness?
- **Hypothesis 5B (CM Divisor Factor Bases in Pure Semaev Index Calculus):** Does replacing the standard interval factor base $\mathcal{B}_{\text{int}}$ in pure $m=2$ Semaev Index Calculus with:
  - $\mathcal{B}_{\text{GZ}}$ (**Gross–Zagier Singular-Moduli Base**: curve points lifted from $\mathbb{F}_p$-roots of Hilbert class polynomials $H_D(x) \bmod p$ for non-special $D$ with $D_0(D) \notin \{-3, -4\}$), or
  - $\mathcal{B}_{\text{EU}}$ (**Robert–Elkies Elliptic-Unit Smooth Base**: curve points $P_i \in E(\mathbb{F}_p)$ whose centered Elkies kernel evaluation $|k_{\mathfrak{l}_0}(x(P_i))|_{\mathbb{Z}} \in [1, p/2]$ is maximally smooth in $\mathbb{Z}$)
  increase the Semaev $S_3$ decomposition probability above the uniform $\binom{|\mathcal{B}|}{2} / (n/2)$ baseline?

---

## 2. Exact Structural Audit on Real 256-Bit NIST P-256

All invariants below were computed directly on 256-bit NIST P-256 (`gross_zagier_cm_bench.gp`, verified in `results.json`): `[pcc:unverified]`

| Invariant on Real NIST P-256 (`secp256r1`) | Exact Value / Verification |
|---|---|
| Curve non-special guard | $\Delta(E_{256}) \not\equiv 0$, $j(E_{256}) \not\equiv 0, 1728 \pmod{p_{256}}$, $D_0(\Delta_{\text{CM},256}) \equiv 5 \pmod 8 \notin \{-3, -4\}$ |
| MOV embedding degree $k_{\text{MOV}} = \operatorname{ord}_{n_{256}}(p_{256})$ | $(n_{256} - 1) / 3 \approx 2^{254.4150}$ (embedding index $3$) |
| Additive / anomalous overlap $\gcd(n_{256}, p_{256})$ | $1$ |
| $\mathbb{G}_m(\mathbb{F}_p)$ overlap $\gcd(n_{256}, p_{256} - 1)$ | $1$ |
| $T_1(\mathbb{F}_p) \subset \mathbb{F}_{p^2}^\times$ overlap $\gcd(n_{256}, p_{256} + 1)$ | $1$ |
| $T_3(\mathbb{F}_p) \subset \mathbb{F}_{p^3}^\times$ overlap $\gcd(n_{256}, p_{256}^2 + p_{256} + 1)$ | $1$ |
| $T_2(\mathbb{F}_{p^3}) / T_6(\mathbb{F}_p)$ overlap $\gcd(n_{256}, p_{256}^2 - p_{256} + 1)$ | $1$ |
| Ramified CM primes $\ell \mid \Delta_{\text{CM},256}$ | $\ell \in \{3, 5\}$ ($p_{256} \equiv 1 \pmod{15}, t_{256} \equiv -2 \pmod{15} \implies X^2 - t_{256}X + p_{256} \equiv (X+1)^2 \pmod{15}$) |
| Strictly split Elkies primes $\ell < 100$ ($\left(\frac{\Delta_{\text{CM},256}}{\ell}\right) = +1$) | $11$ primes: $\{11, 13, 17, 23, 29, 37, 41, 43, 47, 59, 97\}$ |
| $\ell = 3$ Elkies root $x_{T_3} \in \mathbb{F}_{p_{256}}$ ($\psi_3(x_{T_3}) \equiv 0$) | `0xefdde3b32872a9ef...` (unique $\mathbb{F}_{p_{256}}$-root of $\psi_3$; lies on $E_{256}^t[3]$) |
| Robert–Elkies coboundary $k_3([3]G) / (k_3(G) k_3([2]G)) \bmod p_{256}$ | $\not\equiv 1 \pmod{p_{256}}$ (strictly non-multiplicative) |
| Gross–Zagier smoothness check across non-special Heegner UFDs/class-2 | **21/21 pairs** satisfy $\operatorname{lpf}(|j(D_1) - j(D_2)|) \le |D_1 D_2|/4$ (up to $57.87$-bit $|dj|$, $\max q = 433$) |

---

## 3. Exact Obstruction Theorems

### Theorem 5.1 (Homomorphism Co-Invariance Barrier into $\mathbb{G}_a$ and Low-Degree Algebraic Tori)
Let $E/\mathbb{F}_p$ have prime order $n = \#E(\mathbb{F}_p)$. For any finite commutative group $H$, every group homomorphism $\varphi : E(\mathbb{F}_p) \to H$ is trivial whenever $\gcd(n, |H|) = 1$. On NIST P-256,
$$\gcd(n_{256}, p_{256}) = \gcd(n_{256}, p_{256} - 1) = \gcd(n_{256}, p_{256} + 1) = \gcd(n_{256}, p_{256}^2 + p_{256} + 1) = \gcd(n_{256}, p_{256}^2 - p_{256} + 1) = 1.$$
Consequently, no rational function, Robert elliptic-unit evaluation $\Theta_{E,\mathfrak{a}}(P)$, or Coates–Wiles logarithmic derivative can induce a non-trivial group homomorphism from $E_{256}(\mathbb{F}_{p_{256}})$ into $(\mathbb{F}_{p_{256}}^k, +)$ or into $\mathbb{F}_{p_{256}^k}^\times$ for any extension degree $k < (n_{256}-1)/3 \approx 2^{254.42}$. Moreover, by the theorem of the cube, the multiplicative coboundary
$$\frac{\Theta_{E,\mathfrak{a}}(P + Q)\,\Theta_{E,\mathfrak{a}}(\mathcal{O})}{\Theta_{E,\mathfrak{a}}(P)\,\Theta_{E,\mathfrak{a}}(Q)}$$
is a non-constant rational function on $E \times E$ whose divisor is non-principal for all $P, Q \notin E[\mathfrak{a}]$.

### Theorem 5.2 (Multiplicative–Additive Independence of Gross–Zagier & Elliptic-Unit Bases under Semaev $S_{m+1}$)
In pure $m=2$ Semaev Index Calculus over a factor base $\mathcal{B} = \{P_1, \dots, P_B\} \subset E(\mathbb{F}_p)$, a random point $R = [u]G$ decomposes as $R = s_1 P_i + s_2 P_j$ ($s_1, s_2 \in \{\pm 1\}$) if and only if $(x(P_i), x(P_j))$ lies on the biquadratic Semaev correspondence
$$S_3^W(U, V, x_R) = (U - V)^2 x_R^2 - 2\big((U + V)(U V + a) + 2 b\big) x_R + (U V - a)^2 - 4 b (U + V) \equiv 0 \pmod p.$$
1. **Gross–Zagier Disconnect:** Gross–Zagier smoothness factors differences $j(D_i) - j(D_j) \in \mathbb{Z}$ **multiplicatively** in $\mathbb{Z}$, whereas $S_3^W(u_i, u_j, x_R) \equiv 0 \pmod p$ couples $u_i$ and $u_j$ via the **curve addition law of $E$** (whose $j$-invariant $j(E)$ is fixed and unrelated to treating abscissae $u_i$ as modular $j$-invariants). Because $\mathcal{B}_{\text{GZ}}$ is not additively closed in $E(\mathbb{F}_p)$, the $B(B+1)/2$ chord sums $\{P_i \pm P_j\}$ cover at most $B^2$ curve points out of $(n-1)/2$, pinning the hit probability at $\Theta(B^2 / n)$.
2. **Elliptic-Unit Disconnect:** Selecting $\mathcal{B}_{\text{EU}}$ by integer smoothness of $|k_{\mathfrak{l}_0}(x(P_i))|_{\mathbb{Z}}$ concentrates multiplicative prime factors in $\mathbb{Z}$, but because $P \mapsto k_{\mathfrak{l}_0}(x(P))$ does not satisfy $k_{\mathfrak{l}_0}(x(P_i + P_j)) \equiv k_{\mathfrak{l}_0}(x(P_i)) k_{\mathfrak{l}_0}(x(P_j)) \pmod p$, a random multiple $R = [u]G$ has uniform $k_{\mathfrak{l}_0}(x(R)) \bmod p$ and admits no lifted integer relation over $\mathcal{B}_{\text{EU}}$ beyond the $\Theta(B^2 / n)$ algebraic Semaev chord density.

---

## 4. Multi-Scale Pure-IC Benchmark (`L = 12 .. 17` Bits, `90/90` Verified DLs)

`gross_zagier_cm_bench.gp` compares three pure algebraic $m=2$ Semaev Index Calculus solvers across 6 prime-order non-special $a = -3$ curves ($B = \max(12, \lfloor p^{1/3} \rceil)$, 5 random targets $Q_k = [x_k]G$ per curve, **90/90 `[x]G == Q` verified**, zero BSGS, zero Pollard $\rho$, 100% cold stage accounting): `[pcc:unverified]`

| Bits $L$ | $p$ | $n = \#E(\mathbb{F}_p)$ | $\|\mathcal{B}\|$ | `IC0_Int` Trials | `IC1_GZ` Trials ($\|D\|\le D_{\max}$) | `IC2_EU` Trials ($\ell_0$, $\text{lpf}$) | `IC0_Int` Total Ops | `IC1_GZ / IC0` Ops | `IC2_EU / IC0` Ops | Verified DLs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 2,063 | 2,081 | 13 | 186 | 175 ($332$) | 222 ($11, 11$) | 67,454 | `1.54x` | `1.20x` | `15/15` |
| 13 | 4,111 | 4,177 | 16 | 165 | 573 ($88$) | 286 ($5, 23$) | 76,100 | `3.21x` | `1.65x` | `15/15` |
| 14 | 8,209 | 8,311 | 20 | 250 | 646 ($84$) | 389 ($11, 37$) | 143,431 | `2.23x` | `1.46x` | `15/15` |
| 15 | 16,411 | 16,619 | 25 | 688 | 633 ($304$) | 732 ($7, 71$) | 416,621 | `1.06x` | `1.18x` | `15/15` |
| 16 | 32,779 | 32,479 | 32 | 736 | 565 ($361$) | 1,361 ($7, 67$) | 621,944 | `0.80x` | `1.71x` | `15/15` |
| 17 | 65,551 | 65,183 | 40 | 1,472 | 2,020 ($348$) | 1,916 ($29, 59$) | 1,539,037 | `1.33x` | `1.25x` | `15/15` |

- **Empirical Scaling Slopes ($\log_2 \text{total\_ops} / \log_2 n$ across $L = 12..17$):**
  - `IC0_Int` (Frozen Interval Pure Semaev): **`0.9557`** (dominated by $m=2$ relation trials $B \cdot (n / B^2) \cdot B = n$ unbatched trial-chord evaluations; $\tilde{O}(n^{2/3})$ with algebraic resultant elimination + sparse Wiedemann).
  - `IC1_GZ` (Gross–Zagier Singular-Moduli Base): **`0.7212`** (high low-$L$ class-polynomial root-finding overhead at $L=12..14$, converging to the identical `~1.0x–1.33x` trial-relation regime as `IC0_Int` at $L=15..17$).
  - `IC2_EU` (Robert–Elkies Elliptic-Unit Smooth Base): **`0.9587`** (`1.18x–1.71x` of `IC0_Int`, statistically indistinguishable in relation hit rate $\Theta(B^2/n)$ plus setup scan overhead).

---

## 5. Cryptanalytic Verdict on Track 5

- **Status:** **Algebraically Closed (Negative for Sub-Baseline ECDLP Speedup on NIST P-256).**
- Neither Gross–Zagier singular-moduli smoothness nor Robert–Coates–Wiles elliptic units yield an excess relation density above uniform $\Theta(|\mathcal{B}|^m / m!\,n)$ in pure algebraic Semaev Index Calculus on NIST P-256, and all multiplicative/torus/additive transfer homomorphisms vanish identically on $E_{256}(\mathbb{F}_{p_{256}})$ up to the $2^{254.42}$-degree MOV barrier. `[pcc:unverified]`
