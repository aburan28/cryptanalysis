# Protocol: NON-SEMAEV-RR-VOLCANO-20261222

## Objective
Test two non-Semaev prime-field ECDLP relation-discovery and endomorphism-coordinate mechanisms strictly over $\mathbb{F}_p$ ($j \notin \{0, 1728\}$) across $p \in \{16, 18, 20, 22\}$ bits on blind Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve):

1. **Arm Family A — High-Degree Riemann–Roch Osculating / Padé Section Splitting ($\mathcal{L}(d\cdot\mathcal{O})$, zero Semaev polynomials):**
   - For $d \in \{4, 5, 6, 8, 10\}$ on $E/\mathbb{F}_p : y^2 = W(x) = x^3 + a x + b$, represent $f(x, y) = u(x) + y v(x) \in \mathcal{L}(d\cdot\mathcal{O})$ with $\deg u \le \lfloor d/2 \rfloor$ and $\deg v \le \lfloor (d-3)/2 \rfloor$ ($\dim_{\mathbb{F}_p} \mathcal{L}(d\cdot\mathcal{O}) = d$).
   - Impose prescribed vanishing orders $m_1, \dots, m_k \ge 1$ ($K = \sum_{j=1}^k m_j < d$) at known probe combinations $R_j = [a_j]G + [b_j]Q$ via local Hensel–Taylor expansion of $y(x_j + t) \bmod t^{m_j}$ and Gaussian elimination over $\mathbb{F}_p$ in $O(d^3)$ field operations (zero Semaev summation polynomials, zero $2^{m-2}$ degree blowup).
   - Strip $\gcd(u, v)$, form the exact degree-$d$ norm $N(x) = u(x)^2 - W(x)v(x)^2$, divide out $\prod_{j=1}^k (x - x(R_j))^{m_j}$ to obtain monic residual $g(x)$ of degree $\delta = d - K$, and test complete splitting of $g(x)$ over the factor-base $x$-coordinate polynomial $F_B(X) = \prod_{P \in B}(X - x(P))$ in $O(\delta^2 \log |B|)$ amortized operations via subproduct-tree polynomial remainder and batch GCD $\gcd(g(X), F_B(X))$ (zero brute-force tuple enumeration).
   - On every split, determine each root's exact sign $\epsilon_i \in \{+1, -1\}$ in $O(1)$ directly from $u(x_i) + \epsilon_i y_i v(x_i) \equiv 0 \pmod p$ (zero $2^d$ sign search), yielding a verified $d$-term principal-divisor relation $\sum_{j=1}^k m_j R_j + \sum_i \epsilon_i \mu_i P_i = \mathcal{O}$ in $E(\mathbb{F}_p)$.

2. **Arm Family B — Small-$|D|$ Isogeny-Volcano Endomorphism Coordinates ($|D| \in \{7, 8, 11, 19\}$, $j \notin \{0, 1728\}$):**
   - Construct explicit $\mathbb{F}_p$-rational non-automorphism volcano-crater endomorphisms $\phi_D : E \to E$ via Vélu isogeny composed with crater Weierstrass isomorphism $(X, Y) \mapsto (X/u^2, Y/u^3)$:
     - $D = 7$ ($j \equiv -3375 \pmod p$, $\deg \phi_7 = 2$, $\lambda^2 - \lambda + 2 \equiv 0 \pmod r$, minimal 2-split cofactor $h = 4$, prime subgroup $r = \#E(\mathbb{F}_p)/4$),
     - $D = 8$ ($j \equiv 8000 \pmod p$, $\deg \phi_8 = 2$, $\lambda^2 + 2 \equiv 0 \pmod r$, minimal 2-ramified cofactor $h = 2$, prime subgroup $r = \#E(\mathbb{F}_p)/2$),
     - $D = 11$ ($j \equiv -32768 \pmod p$, $\deg \phi_{11} = 3$, $\lambda^2 - \lambda + 3 \equiv 0 \pmod r$, strict prime curve order $h = 1, r = \#E(\mathbb{F}_p)$),
     - $D = 19$ ($j \equiv -884736 \pmod p$, $\deg \phi_{19} = 5$, $\lambda^2 - \lambda + 5 \equiv 0 \pmod r$, strict prime curve order $h = 1, r = \#E(\mathbb{F}_p)$).
   - Verify $[\lambda]P = \phi_D(P)$ and Gauss 2D $\mathcal{O}_K = \mathbb{Z}[\lambda]$ short-lattice scalar decomposition $s \equiv a + b\lambda \pmod r$ ($|a|, |b| \lesssim \sqrt{r}$).
   - Benchmark **(i)** $\phi_D$-invariant factor-base column folding (`{P_i, φ_D(P_i)}` of size $|B| = 2 m_B$ folded into $m_B = |B|/2$ `SparseEchelon` columns via $\phi_D(P_i) \mapsto \lambda \cdot \operatorname{col}(i)$) against unfolded RR Padé (`|B|` columns), and **(ii)** `volcano_orbit_dp_rho` (`{±P, ±φ_D(P)}` volcano DP rho) and `volcano_glv2d_kangaroo` (2D $\mathbb{Z}[\lambda]$ short-lattice Gaudry–Schost GLV Kangaroo) against standard `cyclefree_pollard_rho`.

## Experimental Panels & Arms

### Panel 1: Splitting Probability & Osculating Smoothness-per-Mul Census
- Sweeps $d \in \{4, 5, 6, 8, 10\}$, multi-probe counts $k \in \{1, 2, 3\}$ ($m_0 = 1$), and single-probe Hermite osculating orders $m_0 \in \{1, 2, 3\}$ ($k = 1$) across the 4 generic curves ($16, 18, 20, 22$ bits; $4096$ trials/cell on Stream A + $2048$ trials/cell on Stream A' at calibrated density $|B| = \min(1024, \max(16, \operatorname{round}(p / 16)))$).
- Compares empirical $\Pr[g_{\text{RR}} \text{ splits in } B]$ against matched uniform random monic degree-$\delta$ polynomials over $\mathbb{F}_p$ and theoretical $\frac{1}{\delta!}(|B|/p)^\delta$ vs $\frac{2^\delta}{\delta!}(r/p)(|B|/p)^\delta$, and records verified divisor relations per $10^6$ field multiplications.

### Panel 2: Generic Ordinary Prime-Order Curves (`j != 0, 1728`, `16..22` bits) — Full Cold Blind DLP Solves
- Curves (`a = 1`, $j \notin \{0, 1728\}$, prime order $r = \#E(\mathbb{F}_p) \ne p$):
  - `gen_b16`: $p = 32771, a = 1, b = 26, r = 32831, G = (2, 32765), \text{dp\_bits} = 4$
  - `gen_b18`: $p = 131101, a = 1, b = 27, r = 131113, G = (2, 18908), \text{dp\_bits} = 5$
  - `gen_b20`: $p = 524309, a = 1, b = 73, r = 524053, G = (2, 335714), \text{dp\_bits} = 6$
  - `gen_b22`: $p = 2097169, a = 1, b = 1, r = 2098321, G = (1, 1275790), \text{dp\_bits} = 7$
- Cold blind DLP arms (`|B| = max(8, 2 * round(p^{1/4} / 2))` for RR Padé arms; `|B| = max(4, round(p^{1/5}))` for `semaev_m5_asym_3_2`):
  1. `rr_pade_d4_m1` ($d = 4, m_0 = 1, k = 3, \delta = 1$)
  2. `rr_pade_d4_m2` ($d = 4, m_0 = 2$ Hermite osculating at $R_1$ + $m_1 = 1$ at $R_2$, $\delta = 1$)
  3. `rr_pade_d5_m1` ($d = 5, m_0 = 1, k = 4, \delta = 1$)
  4. `rr_pade_d5_m2` ($d = 5, m_0 = 2$ pure 2-probe Hermite osculating, $\delta = 1$)
  5. `rr_pade_d6_m1` ($d = 6, m_0 = 1, k = 5, \delta = 1$)
  6. `rr_pade_d6_m2` ($d = 6, m_0 = 2$ Hermite osculating at $R_1, R_2$ + $m_2 = 1$ at $R_3$, $\delta = 1$)
  7. `rr_pade_d8_m1` ($d = 8, m_0 = 1, k = 7, \delta = 1$)
  8. `rr_pade_d8_m2` ($d = 8, m_0 = 2$ Hermite osculating at $R_1, R_2, R_3$ + $m_3 = 1$ at $R_4$, $\delta = 1$)
  9. `semaev_m5_asym_3_2` (engineered `m = 5` `(3+2)` Semaev MITM, zero miss-collision cache)
  10. `cyclefree_pollard_rho` (cold blind Montgomery-batched `W = 16`, `r_steps = 32` DP Pollard rho)
- Sub-panel 2b (`gen_b16`, `gen_b18`, `4` targets/curve): degree-$\delta = 2$ quadratic-splitting cold blind DLP arms `rr_pade_d4_deg2_m1` ($d = 4, k = 2, m_0 = 1, \delta = 2$) vs `rr_pade_d4_deg2_m2` ($d = 4, k = 1, m_0 = 2, \delta = 2$, $|B| = \operatorname{round}(2 p^{1/2})$) to measure the empirical $\delta = 2$ super-linear slope ($2 - \alpha \approx 1.50$).

### Panel 3: Small-$|D|$ Volcano Endomorphism Suite (`|D| in {7, 8, 11, 19}`, `16..22` bits) — Full Cold Blind DLP Solves
- Runs across all `16` frozen CM volcano curves (`cmD{7,8,11,19}_b{16,18,20,22}` in `SEEDS.json`, `8` Stream A + `4` Stream A' blind targets per curve):
  1. `rr_pade_d4_m2_unfolded` ($|B| = 2 m_B$ unknown `SparseEchelon` columns)
  2. `rr_pade_d4_m2_phi_folded` ($\phi_D$-invariant factor base $\{P_i, \phi_D(P_i)\}$ of size $|B| = 2 m_B$ folded into $m_B = |B|/2$ `SparseEchelon` columns via $\phi_D(P_i) \mapsto \lambda \cdot \operatorname{col}(i)$)
  3. `volcano_orbit_dp_rho` (batched Vélu + crater isomorphism `{±P, ±φ_D(P)}` DP rho, `W = 16`)
  4. `volcano_glv2d_kangaroo` (Gauss-reduced 2D $\mathbb{Z}[\lambda]$ lattice Gaudry–Schost Kangaroo solving $Q = [u_0]G + [u_1]\phi_D(G)$, `W = 16`)
  5. `cyclefree_pollard_rho` (standard baseline `W = 16`, `r_steps = 32`)

## Metrics & Correctness Gates
- Every blind solve must recover $x \in [0, r)$ satisfying `[x]G == Q` (`100%` verification required).
- Charged operations `ops30 = fp_mul + fp_sqr + fr_mul + 30*(fp_inv + fr_inv) + table_ops` (`inv_weight = 30`), phase timings (`tb_ns`, `search_ns`, `la_ns`, `total_ns`), `echelon_pivots`, `full_relations`, `trials_or_steps`, `peak_rss_kb`, and consecutive local log-log slopes across `[16->18, 18->20, 20->22]` bits.

## Frozen Numeric Falsifier
**Any RR osculating Padé `(d, m_0)` arm or `φ_D`-folded RR arm achieves sub-rho local slope `< 0.48` AND beats `cyclefree_pollard_rho` in cold `ops30` and wall `ns/solve` at `20–22` bits with `100%` `[x]G == Q`.**

## Freeze Discipline
`PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` are committed in Commit 1 and never edited thereafter.
