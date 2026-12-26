# Protocol: SPLIT-GRAPH-SECANT-E2E-20261222

## Objective & Atlas Lead Context (`LEAD-ICP-split-graph-secant-presentation`)
Close open prime-field index-calculus atlas lead **`LEAD-ICP-split-graph-secant-presentation`** by measuring the **complete end-to-end operational pipeline** — split-graph factor-base construction (charging all rejected proposals), native iterative F4 Macaulay/Gröbner elimination degree and matrix width, zero-dimensional FGLM + Cantor–Zassenhaus operational triangular root extraction (zero coordinate-cube assignment search), independent mod-$r$ relation rank, complete `ops30` field-operation counts, and cold blind ECDLP wall-clock `ns/solve` — across $p \in \{101, 257, 641, 1601, 4093\}$ and split-graph degrees $d \in \{3, 4, 5, 8\}$ on blind Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve).

Prior work (`crypto:research/prime_factor_base_degree_20261031/SECANT_GRAPH.md` and `parallel_20261031/RESULTS.md`) proved that for a completely split degree-$d$ ordinate graph $h(T)^2 - f(T) = a_d^2 \prod_{v \in V}(T - v)$ ($|V| = 2d$), the 2-summand secant presentation lowers the homogeneous first-vanishing generator degree from $2d + 1$ (dense $x$-only Semaev) down to $d + 1$, and observed stock-F4 handled degrees $d + 1$ vs $2d + 2$ on $\mathbb{F}_{17}\dots\mathbb{F}_{127}$ panels (with 26 retained coordinate-cube extraction caps at $\mathbb{F}_{127}, d = 5$), **yet left operational triangular/FGLM root extraction, complete field-operation pricing, wall-clock timing, independent relation rank, and cold blind ECDLP scaling vs MITM and Pollard rho unmeasured.**

## Frozen Curve Panel ($j \notin \{0, 1728\}$, Prime Subgroup Order $r = \#E(\mathbb{F}_p) \ne p$)
All five curves are ordinary short-Weierstrass curves $E/\mathbb{F}_p : y^2 = f(x) = x^3 + a x + b$ with $a = 1$, $j(E) \notin \{0, 1728\}$, and strict prime curve order $r = \#E(\mathbb{F}_p) \ne p$:

| Curve ID | $p$ | $\lceil \log_2 p \rceil$ | $a$ | $b$ | $r = \#E(\mathbb{F}_p)$ | Generator $G = (x_G, y_G)$ | Rho `dp_bits` |
|---|---:|---:|---:|---:|---:|---|---:|
| `p101` | 101 | 7 | 1 | 46 | 109 | `(2, 37)` | 2 |
| `p257` | 257 | 9 | 1 | 7 | 281 | `(1, 254)` | 2 |
| `p641` | 641 | 10 | 1 | 20 | 661 | `(0, 473)` | 3 |
| `p1601` | 1601 | 11 | 1 | 48 | 1553 | `(1, 1213)` | 3 |
| `p4093` | 4093 | 12 | 1 | 22 | 4049 | `(4, 1121)` | 4 |

## Factor-Base Construction & Cold Accounting Boundary ($d \in \{3, 4, 5, 8\}$, $|V| = 2d$)
- For each $(p, d) \in \{101, 257, 641, 1601, 4093\} \times \{3, 4, 5, 8\}$ ($20$ matrix cells), construct an exact completely split degree-$d$ ordinate graph $h(x) \in \mathbb{F}_p[x]$ ($\deg h = d$, $h_d \ne 0$) satisfying:
  $$h(T)^2 - (T^3 + a T + b) = h_d^2 \prod_{v \in V} (T - v), \qquad |V| = 2d,\quad V \subset \mathbb{F}_p,\quad \forall v \in V,\; h(v) \ne 0.$$
- **Operational sub-$p$ construction (zero $O(p)$ root scan after proposal):** Sample $d + 1$ distinct non-2-torsion curve points $(x_i, \pm y_i)$ from the curve point pool via domain-separated SplitMix64 stream, compute the unique degree-$d$ Newton divided-difference interpolant $h(x)$, divide $h(x)^2 - f(x)$ by $\prod_{i=1}^{d+1}(x - x_i)$ via exact Horner synthetic division to obtain the degree-$(d - 1)$ quotient $q(x)$, test complete $\mathbb{F}_p$-splitting via $X^p \equiv X \pmod{q(X)}$ and $\gcd(q(X), q'(X)) = 1$, and extract the remaining $d - 1$ rational abscissae via Cantor–Zassenhaus equal-degree splitting ($\gcd((X + c)^{(p-1)/2} - 1, q(X))$), rejecting any proposal that collides with $\{x_1, \dots, x_{d+1}\}$ or hits a 2-torsion point $h(v) = 0$.
- Every rejected Newton interpolation, polynomial modular exponentiation, and Cantor–Zassenhaus step (`fb_attempts`, `fb_ops30`, `fb_ns`) is **charged in full** to cold blind solve cost (`total_ops30`, `total_ns`) for all four factor-base arms.
- The signed factor base $F = \{(v_i, +h(v_i)), (v_i, -h(v_i)) : i \in \{0, \dots, 2d-1\}\}$ has $4d$ signed points folded into $|V| = 2d$ `ModEchelon` columns via $-(v_i, h(v_i)) \mapsto -\operatorname{col}(i) \pmod r$, plus the deterministic principal-divisor relation $\sum_{i=0}^{2d-1} (v_i, h(v_i)) = \mathcal{O}$ of $\operatorname{div}(y - h(x))$.

## Experimental Panels & Compared Arms

### Panel 1: End-to-End Cold Blind ECDLP Pipeline (`5` Primes $\times$ `4` Degrees $\times$ `12` Blind Targets $\times$ `5` Arms = `1,200` Blind Solves)
Challenge scalars $x \in \{1, \dots, r-1\}$ are generated on Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) and held strictly in evaluator custody; every solver receives only $(E, G, Q)$ where $Q = [x]G$. All four factor-base arms share the exact same domain-separated cycle-escaped incremental probe sequence $R_k = [a_k]G + [b_k]Q$ (16-entry mixed jump table reseeded deterministically every `256` probes, bounded cap `100,000` probes):

1. **`split_graph_secant_elim`** — Ordinate-substituted 3-variable split-graph secant system in $(\lambda, x_1, x_2)$ across all **4 mandatory sign branches** $(\varepsilon_1, \varepsilon_2) \in \{+1, -1\}^2$ for finite probe target $R_k = (x_R, y_R)$:
   $$g_1 = \lambda^2 - x_1 - x_2 - x_R = 0,\qquad g_2 = x_1 x_2 - x_R(x_1 + x_2) - 2 x_R^2 - a - 2\lambda y_R = 0,$$
   $$q_1 = \varepsilon_1 h(x_1) - \lambda(x_1 - x_R) + y_R = 0,\qquad q_2 = \varepsilon_2 h(x_2) - \lambda(x_2 - x_R) + y_R = 0.$$
   Solved via native Gebauer–Möller iterative F4 in grevlex ($\lambda > x_1 > x_2$, homogeneous first-vanishing degree $d + 1$, handled F4 degree $d + 1$), exact zero-dimensional FGLM conversion ($\text{grevlex} \to \text{lex}$), Cantor–Zassenhaus univariate splitting on $u(x_2) \in \mathbb{F}_p[x_2]$ + triangular back-substitution for $(x_1, \lambda)$, exact EC curve replay $(x_1, \varepsilon_1 h(x_1)) + (x_2, \varepsilon_2 h(x_2)) == R_k$, and incremental mod-$r$ `ModEchelon` until $\log_G Q \bmod r$ is isolated.
2. **`split_graph_secant_explicit5`** — Explicit 5-variable slope+ordinate tree system $(y_1, y_2, \lambda, x_1, x_2)$ keeping `+2` explicit ordinate variables ($y_1 - \varepsilon_1 h(x_1) = 0$, $y_2 - \varepsilon_2 h(x_2) = 0$) alongside the degree-2 secant gate equations ($y_1 - \lambda(x_1 - x_R) + y_R = 0$, $y_2 - \lambda(x_2 - x_R) + y_R = 0$, $g_1 = 0$, $g_2 = 0$) under the exact same F4 + FGLM + Cantor–Zassenhaus triangular pipeline, directly measuring the operational Macaulay width and `ops30` overhead of `+2` auxiliary wire variables.
3. **`dense_semaev_elim`** — Matched 2-variable dense $x$-only Semaev system $\langle F_V(x_1), F_V(x_2), S_3(x_1, x_2, x_R) \rangle$ ($F_V(T) = \prod_{v \in V}(T - v)$ of degree $2d$, homogeneous first-vanishing degree $2d + 1$, handled F4 degree $2d + 2$) on the **exact same factor base $V$ and probe targets $R_k$**, solved via the exact same native F4 + FGLM + Cantor–Zassenhaus triangular back-solve engine + curve-ordinate sign disambiguation $(x_1, \pm h(x_1)) + (x_2, \pm h(x_2)) == R_k$ + mod-$r$ `ModEchelon`.
4. **`engineered_mitm`** — Matched-FB $x$-addition MITM chord table solver on the **exact same factor base $F$ and probe targets $R_k$**: precomputes all pairwise sums $P_i + P_j$ over the $4d$ signed factor-base points into a sorted/indexed $x$-lookup table in $O(d^2)$ setup operations, then decomposes each probe $R_k$ in $O(1)$ table lookup + exact ordinate verification into `ModEchelon`.
5. **`cyclefree_pollard_rho`** — Cold blind Montgomery-batched `W = 16` distinguished-point Pollard rho baseline with bounded `r_steps = 32` Brent cycle detection and deterministic mixed-generator cycle-escape reseeding (hard cap `100,000` batches).

### Panel 2: Multi-Gate Binary Tree Auxiliary-Variable Macaulay Width Census (`p = 257`, `d in {3, 4, 5, 8}`)
Measures theoretical homogeneous degree $D$, ambient Macaulay binomial $\binom{n_{\text{vars}} + D}{D}$, actual F4 handled degree, peak F4 Macaulay matrix columns/rows, and `ops30/probe` across:
- `dense_semaev_m2` ($n_{\text{vars}} = 2$, $D_{\text{hom}} = 2d + 1$, $D_{\text{F4}} = 2d + 2$),
- `secant_elim_m2_3var` ($n_{\text{vars}} = 3$, $D_{\text{hom}} = d + 1$, $D_{\text{F4}} = d + 1$),
- `secant_explicit_m2_5var` ($n_{\text{vars}} = 5$, $+2$ ordinate vars, $D_{\text{hom}} = d + 1$),
- `secant_tree_m3_7var` ($m = 3$ 2-gate addition binary tree $(P_1 + P_2) + P_3 = R$ with intermediate chord point $(x_{12}, y_{12})$ and slopes $(\lambda_1, \lambda_2)$: $n_{\text{vars}} = 7$ vs $4$-variable factored Semaev $S_3$ tree, adding `+2` auxiliary variables $(\lambda_1, y_{12})$ at the internal secant gate plus `+1` root slope $\lambda_2$).

## Metrics, Operational Pricing & Correctness Gates
- **Exactness gate:** `100%` of blind ECDLP solves across all arms, primes, degrees, and streams must recover $x \in [0, r)$ satisfying `[x]G == Q` (`exact_recovery_rate == 1.0`), with zero timeouts or extraction caps.
- **Complete field-operation count (`ops30`):** `ops30 = fp_mul + fp_sqr + fr_mul + 30 * (fp_inv + fr_inv) + table_ops` (`inv_weight = 30`), decomposed into `fb_ops30` (graph construction + MITM table setup), `elim_ops30` (F4 symbolic/matrix RREF + FGLM + Cantor–Zassenhaus triangular back-solve + walk steps), and `la_ops30` (`ModEchelon` mod-$r$ linear algebra).
- **Elimination & rank diagnostics:** `max_f4_deg`, `max_f4_cols`, `max_f4_rows`, `reduced_pairs`, `probes_or_steps`, `verified_relations`, `echelon_rank` (required $2d + 1$ full independent rank including target column), `total_ns`, `peak_rss_kb`, and OLS log-log scaling slopes $\beta = \operatorname{cov}(\ln p, \ln \text{ops30}) / \operatorname{var}(\ln p)$ across $p \in \{101, 257, 641, 1601, 4093\}$.

## Frozen Numeric Falsifier
**`split_graph_secant_elim` achieves empirical cold scaling slope `< 0.50` (`log ops30 / log p` across `p in {101, 257, 641, 1601, 4093}`) AND beats both `engineered_mitm` and `cyclefree_pollard_rho` in cold `ops30` and wall-clock `ns/solve` at the largest tested prime (`p = 4093`) with `100%` `[x]G == Q`.**

## Freeze Discipline
`PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` are committed in Commit 1 prior to solver implementation or timed benchmarking and are never modified thereafter.
