# PROTOCOL — HUMBERT-G5-2LP-GTTD-20261222

- **Experiment ID:** `HUMBERT-G5-2LP-GTTD-20261222` (`EXP-HUMBERT-G5-2LP-GTTD-001`)
- **Atlas Lead Executed:** `LEAD-TRF-quartic-genus5-humbert-cover` (`disposition: open_next_step`)
- **Prior Reference:** PR `#3271` (`ODD-GHS-AND-HUMBERT-G5-20261222`), which tested `0LP` genus-5 twisted-Humbert covers over `F_{q^4}` at `q in {7, 11, 13, 17, 19}` and lost `9.61x–22.55x` to `cyclefree_pollard_rho` (`O(q^2)` vs `O(q^2)`).
- **Directory:** `research/prime_field_humbert_g5_2lp_gttd_20261222/`
- **Branch:** `research/prime-humbert-g5-2lp-gttd-20261222`
- **Status:** FROZEN in Commit 1 (do not edit after Commit 1).

## 1. Scientific Question

For strictly ordinary non-special elliptic curves $E / \mathbb{F}_{q^4}$ ($q$ odd prime, $j(E) \neq 0, 1728$, $\mathbb{F}_q$-Galois $j$-orbit size $4$, prime subgroup order $r \sim q^4 / \mathrm{cof}$ with $4 \le \mathrm{cof} \le 32$) descending via the degree-$8$ map $\pi_0 : C \to E$ to the non-hyperelliptic genus-$5$ twisted Humbert $(\mathbb{Z}/2\mathbb{Z})^4$ curve $C \subset \mathbb{P}^4_{\mathbb{F}_q}$ ($\operatorname{Jac}(C) \sim \operatorname{Res}_{\mathbb{F}_{q^4}/\mathbb{F}_q}(E) \times D$), `cyclefree_pollard_rho` requires $O(\sqrt{r}) = O(q^{2.00})$ group operations ($0.50$ in $\log r$), whereas **Gaudry–Thériault–Thomé–Diem (GTTD) double-large-prime (`2LP`) index calculus** on a genus-$g = 5$ curve over $\mathbb{F}_q$ has theoretical asymptotic complexity $\widetilde{O}(q^{2 - 2/g}) = \widetilde{O}(q^{1.60})$ ($0.40 < 0.50$ in $\log r$).

Does adding a signed gain-graph `2LP` cycle-combination collector (`humbert_2lp_gttd`) over an $\iota$-folded factor base $B$ of GTTD size $|B| = \operatorname{round}(0.80 \cdot q^{4/5})$ and rational large-prime pool $L = (C(\mathbb{F}_q)/\langle\iota\rangle) \setminus B$ under strict Pure-IC ($2|B \cup L| / \sqrt{r} < 0.45$) yield:
1. positive closed balanced `2LP` cycle counts across all tested primes $q$,
2. strictly lower cold `ops30` than matched-base `0LP` (`humbert_0lp`) and `1LP` $2$-core (`humbert_1lp_2core`),
3. a monotonically falling `IC / cyclefree_pollard_rho` `ops30` ratio crossing $< 1.00\times$ at toy scale with empirical OLS slope $< 0.48$ in $\log r$, and
4. $100\%$ exact blind discrete-logarithm recovery $[x]G = Q$ on $E(\mathbb{F}_{q^4})[r]$?

**Mandatory Non-Transfer Boundary:** Any sub-rho exponent on $E(\mathbb{F}_{q^4})$ relies structurally on subfield Weil descent $\mathbb{F}_{q^4} \to \mathbb{F}_q$ where $\#C(\mathbb{F}_q) = \Theta(q) = \Theta(r^{1/4})$. It **does NOT transfer** to prime-field $E(\mathbb{F}_p)$ (no quartic subfield; a genus-$5$ cover over $\mathbb{F}_p$ costs $\widetilde{O}(p^{8/5}) \gg O(p^{1/2})$) or to prime-degree binary fields $E(\mathbb{F}_{2^{131}})$ ($131$ prime).

## 2. Explicit Mathematical Construction & Solver Arms

### 2.1 Twisted Humbert $(\mathbb{Z}/2\mathbb{Z})^4$ Genus-5 Curve $C / \mathbb{F}_q$
- Let $\mathbb{F}_{q^4} = \mathbb{F}_q[t]/(m(t))$ for a monic irreducible quartic $m(t) \in \mathbb{F}_q[t]$, $\alpha = t$, $\lambda_i = \alpha^{q^i}$ ($i = 0,1,2,3$), and $\eta \in \mathbb{F}_{q^4}^\times$ with quadratic character $\chi_{\mathbb{F}_{q^4}}(\eta) = +1$ and $\mu \in \mathbb{F}_{q^4}^\times$ satisfying $\mu^2 = \eta_1 \eta_2$ ($\eta_i = \eta^{q^i}$).
- Source elliptic curve $E / \mathbb{F}_{q^4}$:
  $$E : Y^2 = (X - \eta \lambda_0)(X - \eta \lambda_1)(X - \eta \lambda_2) = X^3 + a_2 X^2 + a_4 X + a_6.$$
- Descended curve $C / \mathbb{F}_q$ (intersection of three diagonal quadrics in $\mathbb{P}^4$, genus $g = 1 + 2^{4-2}(5 - 4) = 5$, branched over $\{\lambda_0, \lambda_1, \lambda_2, \lambda_3, \infty\}$):
  $$w_i^2 = \eta_i (x - \lambda_i) \quad (i = 0,1,2,3), \qquad \Phi(x, w_0, w_1, w_2, w_3) = (x^q, w_3^q, w_0^q, w_1^q, w_2^q).$$
- Degree-$8$ projection $\pi_0 : C \to E$ via $(X, Y) = (\eta x, \eta w_0 w_1 w_2 / \mu)$, with pushforward $\pi_{0*}(T(P)) = [8]P$ on $E$ and Jacobian isogeny $\operatorname{Jac}(C) \sim \operatorname{Res}_{\mathbb{F}_{q^4}/\mathbb{F}_q}(E) \times D$ where $D / \mathbb{F}_q : y^2 = N_{\mathbb{F}_{q^4}/\mathbb{F}_q}(\eta)\, m(x)$ has genus $1$.
- Involution $\iota(x, w) = (x, -w)$ pairs every affine $\mathbb{F}_q$-point into $n_x$ $\iota$-orbits ($2 n_x$ affine rational points), folding point logs via $Y_j^+ + Y_j^- \equiv c \pmod r$ and $X_\infty \equiv 4c \pmod r$.

### 2.2 Panel 1 — Algebraic Geometry & Iso-Decomposition Sanity Panel
- Across $q \in \{17, 19, 23\}$, enumerate exact point counts $\#C(\mathbb{F}_{q^k})$ for $k = 1, \dots, 5$, derive the degree-$10$ $L$-polynomial $L_C(T)$ via Newton–Girard identities, and verify:
  1. $L_C(T) = L_E(T^4) \cdot L_D(T)$ and $\#\operatorname{Jac}(C)(\mathbb{F}_q) = L_C(1) = \#E(\mathbb{F}_{q^4}) \cdot \#D(\mathbb{F}_q)$,
  2. Negative control: replacing $a_E$ by $-a_E$ (quadratic twist $E^{\mathrm{tw}}$) yields $L_{E^{\mathrm{tw}}}(T^4) L_D(T) \neq L_C(T)$.
- Across $q \in \{17, 19, 23, 29, 31\}$, verify exact divisor pushforward $\pi_{0*}(T(P)) = [8]P$ over $\mathbb{F}_{q^8}$.

### 2.3 Panel 2 — Main Blind Pure-IC Scaling Matrix
- **Odd primes:** $q \in \{127, 191, 283, 419, 619, 907, 1327\}$ ($7$ primes spanning $26.0$-bit to $39.5$-bit prime subgroup orders $r$).
- **Curve gates:** smooth, $j(E) \neq 0, 1728$, $\mathbb{F}_q$-orbit size of $j(E)$ equal to $4$, strictly ordinary ($a_E \bmod q \neq 0$), largest prime factor $r$ of $\#E(\mathbb{F}_{q^4})$ satisfying $4 \le \#E(\mathbb{F}_{q^4})/r \le 32$, $r^2 \nmid \#E(\mathbb{F}_{q^4})$, $r \nmid \#D(\mathbb{F}_q)$, and $n_x \ge (q - 1)/2$.
- **GTTD Pure-IC Partition:** $|B| = \min(n_x - 4, \operatorname{round}(0.80 \cdot q^{4/5}))$ deterministic seeded $\iota$-orbits; large-prime pool $L = (C(\mathbb{F}_q)/\langle\iota\rangle) \setminus B$ ($|L| = n_x - |B|$). Strict Pure-IC requires un-folded ratio $2(|B| + |L|) / \sqrt{r} < 0.45$ (and $\iota$-folded $(|B| + |L|) / \sqrt{r} < 0.45$).
- **Streams:** Stream A (`stream_a_seed`) and independent Stream A' (`stream_ap_seed`), yielding $14$ blind `(curve, G, Q, r)` cells.
- **Five Cold Blind Solvers** (each given only `(setup_curve, G, Q, r)`, counting all setup + relation search + graph/2-core reduction + linear algebra + individual-log descent operations in `ops30`, plus release wall-clock `ns/solve`, with bounded cycle/stall escape on every walk):
  1. `humbert_0lp`: GTTD factor base $B$ ($|B| \sim 0.80 q^{0.8}$), $0$ outside points allowed ($L = \emptyset$), closed-form $6$-node hyperplane norm relation search (with automatic $L(2D_\infty)$ quadric switch if $200$-window duplicate rate $> 50\%$), $\mathbb{Z}/r\mathbb{Z}$ kernel solve (dense Gaussian for $\le 140$ cols, Montgomery-/scalar-counted Lanczos with verification otherwise), and $7$-node fast $L(2D_\infty)$ quadric descent of $T(mG), T(mQ)$ into $B$.
  2. `humbert_1lp_2core`: Same $B$ plus large-prime pool $L$, accepting $0\text{LP}$ and $1\text{LP}$ relations with streaming $2$-core leaf pruning / collision elimination ($2$-hit large primes emit eliminated $B$-relations; $1\text{LP}$ pivots back-substitute into known logs for descent).
  3. `humbert_2lp_gttd`: Same $B$ plus large-prime pool $L$, accepting $0\text{LP}$, $1\text{LP}$, and $2\text{LP}$ relations via a signed $\mathbb{Z}/r\mathbb{Z}$ gain-graph union-find with potentials ($1\text{LP}$ edges connect to virtual root $\star$; $2\text{LP}$ edges connect $(u, v) \in L^2$; balanced cycles $c_1 + c_2 = 0$ cancel the root large prime identically over $\mathbb{Z}$ to emit a full $B$-relation; odd-gain cycles $c_1 = c_2$ pin $2 Y_{\mathrm{root}} \in \operatorname{span}(B)$ via $2^{-1} \bmod r$ to $\star$; fixed-point back-substitution populates known logs in $L$ for descent).
  4. `humbert_0lp_full`: Reference full-rational-base `iota` $0\text{LP}$ control ($B_{\mathrm{full}} = C(\mathbb{F}_q)/\langle\iota\rangle$, $|B_{\mathrm{full}}| = n_x$, $L = \emptyset$).
  5. `cyclefree_pollard_rho`: Cold blind $16$-branch distinguished-point Pollard rho on $E(\mathbb{F}_{q^4})[r]$ with stateless doubling escape on self-loops/stalls and bounded deterministic restarts ($32$ restarts max).

### 2.4 Operation Accounting (`ops30`)
Every solver charges base-field $\mathbb{F}_q$ and scalar $\mathbb{Z}/r\mathbb{Z}$ multiplications uniformly:
- $1$ $\mathbb{F}_q$ mul/sqr $= 1$, $1$ $\mathbb{F}_{q^4}$ mul/sqr $= 28$ ($16$ products $+ 12$ modular reduction products), $1$ $\mathbb{F}_{q^4}$ Frobenius $= 16$, $1$ $\mathbb{F}_q$ or $\mathbb{Z}/r\mathbb{Z}$ inversion $= 30$ (or exact table-build products $+ 1$ per table lookup), and $1$ $\mathbb{Z}/r\mathbb{Z}$ mulmod in graph reduction or linear algebra $= 1$.

## 3. Controls

1. **Panel 1 Exact Zeta & Wrong-Twist Negative Control:** $3/3$ exact degree-$10$ $L_C(T) = L_E(T^4) L_D(T)$ matches, $3/3$ wrong-twist rejections, and $5/5$ $\pi_{0*}(T(P)) = [8]P$ pushforward checks.
2. **Planted Scalar Positive Control:** $x_{\mathrm{planted}} = 42$ at $q = 127$ solved cold by all $5$ arms with exact $[42]G = Q$.
3. **A/A Determinism Control:** Re-running `humbert_0lp`, `humbert_1lp_2core`, and `humbert_2lp_gttd` at $q = 283$ with identical seeds yields bit-identical `ops30`, `balanced_cycles`, and `x_recovered`.

## 4. Pre-Registered Numeric Falsifier

The GTTD $q^{1.6}$ toy-scale exponent hypothesis on $E(\mathbb{F}_{q^4})$ is **`SUPPORTED`** (falsifier triggered against the constant-factor-only null of `LEAD-TRF-quartic-genus5-humbert-cover`) if and only if **all five** criteria hold simultaneously:
1. **Exact Recovery & Controls:** $100\%$ ($70/70$) blind solves verify $[x_{\mathrm{recovered}}]G = Q$ on $E(\mathbb{F}_{q^4})[r]$, and all Panel 1, planted, and A/A controls pass.
2. **Strict Pure-IC:** Un-folded $2(|B| + |L|) / \sqrt{r} < 0.45$ (and $\iota$-folded $|B \cup L| / \sqrt{r} < 0.45$) across all $14$ cells.
3. **Active `2LP` Cycle Elimination & Ablation Win:** `humbert_2lp_gttd` closes $> 0$ balanced `2LP` cycles in every cell ($14/14$) and achieves strictly lower Stream A+A' mean `ops30` than both `humbert_0lp` and `humbert_1lp_2core` at every one of the top $4$ primes ($q \in \{419, 619, 907, 1327\}$).
4. **Falling `IC / rho` Trend & Crossover:** `humbert_2lp_gttd`'s Stream A+A' mean `ops30` ratio `humbert_2lp_gttd / cyclefree_pollard_rho` decreases strictly monotonically across $q = 419 \to 619 \to 907 \to 1327$ **and** reaches $< 1.00\times$ at $q = 1327$.
5. **Sub-Rho Empirical Scaling Exponent:** The OLS slope of $\log(\text{mean ops30})$ vs $\log(r)$ for `humbert_2lp_gttd` is $< 0.48$ both across all $7$ primes and across the top $4$ primes ($q \in \{419, 619, 907, 1327\}$).

Otherwise the verdict is **`FALSIFIED`**. In either outcome, the report must state explicitly that quartic Weil-descent Humbert covers over $\mathbb{F}_{q^4}$ **do not transfer** to prime-field $E(\mathbb{F}_p)$ or $E(\mathbb{F}_{2^{131}})$.
