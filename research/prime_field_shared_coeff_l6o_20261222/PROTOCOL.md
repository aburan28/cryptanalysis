# Protocol: SHARED-COEFF-MEMBERSHIP-L6O-20261222

## Objective & Atlas Lead (`LEAD-ICP-shared-coefficient-membership`)
Evaluate and close the `open_unexamined` prime-field index-calculus atlas lead **`LEAD-ICP-shared-coefficient-membership`** (*Shared divisor-coefficient circuits for high-degree implicit factor-base membership*) over prime fields $\mathbb{F}_p$ ($j \notin \{0, 1728\}$) across $6$ primary Proth primes $p = h \cdot 2^{v_2} + 1 > 2^{15}$ ($15.3\text{–}19.6$ bits, all satisfying $2^{13} \mid (p - 1)$) plus $1$ auxiliary end-to-end Gröbner F4 blind-DLP prime ($p = 3329 = 13 \cdot 2^8 + 1$) on blind Stream A and independent Stream A'.

## Exact Algebraic Mechanism: Canonical Monic $\mathcal{L}((k+1)\mathcal{O})$ Chart
For $E(\mathbb{F}_p) : Y^2 = W(X) = X^3 + a X + b$, probe point $R = (x_R, y_R) \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$, and arity $k \in \{2, 3, 4, 5\}$ ($\dim_{\mathbb{F}_p}\mathcal{L}((k+1)\mathcal{O}) = k + 1$), define the canonical monic affine Weierstrass chart $\mathcal{C}_k(R) \subset \mathcal{L}((k+1)\mathcal{O}) \setminus \mathcal{L}(k\mathcal{O})$ of sections $f_s(X, Y) = A_s(X) + Y B_s(X)$ vanishing at $R$ with highest-pole monomial normalized to $1$, parameterized by $k - 1$ free affine parameters $s = (s_1, \dots, s_{k-1}) \in \mathbb{F}_p^{k-1}$:
- **$k = 2$ ($\mathcal{L}(3\mathcal{O})$, negative control, $1$ variable $s_1$):** $A_s(X) = -y_R + s_1(X - x_R)$, $B_s(X) = 1$, $-N_s(X) = W(X) B_s(X)^2 - A_s(X)^2 = (X - x_R) U_s(X)$.
- **$k = 3$ ($\mathcal{L}(4\mathcal{O})$, $2$ variables $s_1, s_2$):** $A_s(X) = (X^2 - x_R^2) + s_1(X - x_R) - s_2 y_R$, $B_s(X) = s_2$, $+N_s(X) = A_s(X)^2 - W(X) B_s(X)^2 = (X - x_R) U_s(X)$.
- **$k = 4$ ($\mathcal{L}(5\mathcal{O})$, $3$ variables $s_1, s_2, s_3$):** $A_s(X) = s_2(X^2 - x_R^2) + s_1(X - x_R) - (x_R + s_3) y_R$, $B_s(X) = X + s_3$, $-N_s(X) = W(X) B_s(X)^2 - A_s(X)^2 = (X - x_R) U_s(X)$.
- **$k = 5$ ($\mathcal{L}(6\mathcal{O})$, headline `L6O`, $\deg A_s = 3, \deg B_s \le 1$, $4$ variables $s_1, s_2, s_3, s_4$):** $A_s(X) = (X^3 - x_R^3) + s_2(X^2 - x_R^2) + s_1(X - x_R) - (s_4 x_R + s_3) y_R$, $B_s(X) = s_4 X + s_3$, $+N_s(X) = A_s(X)^2 - W(X) B_s(X)^2 = (X - x_R) U_s(X)$.

In every case, $U_s(X) = X^k + u_{k-1}(s) X^{k-1} + \dots + u_0(s)$ is **identically monic of degree $k$** over $\mathbb{A}^{k-1}_{\mathbb{F}_p}$ (zero rational denominators) with coefficients $u_j(s) \in \mathbb{F}_p[s_1, \dots, s_{k-1}]$ of total degree $\le 2$, and on the coprime locus $\gcd(A_s(X), B_s(X)) = 1$ ($B_s \not\equiv 0$), every root $\xi \in \mathbb{F}_p$ of $U_s(X)$ automatically satisfies $B_s(\xi) \ne 0$ and $W(\xi) = (-A_s(\xi)/B_s(\xi))^2 \in (\mathbb{F}_p)^2$ (curve-rational point $Q_\xi = (\xi, -A_s(\xi)/B_s(\xi)) \in E(\mathbb{F}_p)$) with principal-divisor Abel relation $R + \sum_{i=1}^k Q_i = \mathcal{O}$.

For each `(curve, t)` with $2^t \mid (p - 1)$, the multiplicative coset $B = \{x \in \mathbb{F}_p^\times : x^{2^t} = c_0\}$ ($|B| = 2^t$, $M_B(X) = X^{2^t} - c_0$) uses the deterministic coset $c_0 = g_{\mathbb{F}_p}^{2^t j_0} \bmod p$ maximizing usable curve $x$-coordinates $|B_E| = \#\{b \in B : W(b) \in (\mathbb{F}_p^\times)^2\}$ across $j_0 \in \{0, \dots, 15\}$ (guaranteeing $|B_E| \ge 6 \ge 5$ distinct usable $x$ for all $t \ge 3$ on all $6$ primary curves).

## Experimental Panels & Arms

### Panel 1: Chart Correspondence & Shared-Coefficient Circuit Census (`6` primary primes, `k in {2, 3, 4, 5}`, `t in {3, 4, 5}`)
Evaluates `256` Stream A + `128` Stream A' trials per `(curve, k, t)` cell across five stratified classes (`sat_squarefree`, `sat_repeated` in a separate arm, `spoof_noncoprime` for $k \in \{3, 4, 5\}$ using twist roots $\xi \in B \setminus x(B_E)$ with $(X - \xi) \mid \gcd(A_s, B_s)$, `unsat_random`, and the `k = 2` $\mathcal{L}(2\mathcal{O})$ empty squarefree-chart negative control) on four circuits:
1. **`per_root_pkm`**: Cantor–Zassenhaus $\mathbb{F}_p$-root splitting of $U_s(X)$ + per-root membership $x_i^{2^t} = c_0$ ($M_B(x_i) = 0$) + coprimality check $\gcd(A_s, B_s) = 1$.
2. **`quotient_mod_u`**: Shared quotient-ring remainder $(X^{2^t} - c_0) \bmod U_s(X) = 0$ in $\mathbb{F}_p[X]/(U_s(X))$ via binary squaring (zero factoring, zero $k!$ permutation symmetry; enforces the strictly squarefree chart).
3. **`graeffe_tower`**: Shared Cauchy-convolution Graeffe root-squaring tower $U_s^{(0)} \to \dots \to U_s^{(t)}$ via $U^{(j+1)}(X^2) = (-1)^k U^{(j)}(X) U^{(j)}(-X)$ testing $U_s^{(t)}(X) = (X - c_0)^k$ in $O(t \cdot k^2)$ ops + explicit coprimality/rationality guard $\gcd(A_s, B_s) = 1$ (also records raw unguarded Graeffe false positives on `spoof_noncoprime`).
4. **`graeffe_sym`**: Parity-split symmetric Graeffe tower ($(k + 1) + \lfloor k^2 / 4 \rfloor$ muls/step) + $\gcd(A_s, B_s) = 1$.

Records exact per-call `fp_mul`, `fp_sqr`, `fp_inv`, `ops30`, wall `ns`, verdict agreement/separation matrices, and verifies `0` Abel-sum violations across all accepted coprime sections.

### Panel 2: Symbolic $(k-1)$-Parameter Expansion & `msolve_f4_shared` Gröbner F4 PDP Scaling (`6` primary primes, `k in {2, 3, 4, 5}`)
Expands both $(k-1)$-variable polynomial systems over $\mathbb{F}_p[s_1, \dots, s_{k-1}]$:
- `msolve_f4_graeffe`: $U_s^{(t)}(X) - (X - c_0)^k = 0$ ($k$ equations in $k - 1$ unknowns, degree $2 \cdot 2^t = 2|B|$),
- `msolve_f4_quotient`: $(X^{2^t} - c_0) \bmod U_s(X) = 0$ ($k$ equations in $k - 1$ unknowns, degree $2(2^t - k + 1)$ for $2^t \ge k$),
and solves them via `/home/adamburan/.local/bin/msolve -v 2 --signature-f4 0` (hard `4000 ms` per-call censoring cap) across all `6` primary primes (`c15_40961`..`c20_786433`) for $k = 2$ ($t \in \{1, 2, 3, 4\}$), $k = 3$ ($t \in \{1, 2, 3, 4\}$), $k = 4$ ($t \in \{1, 2\}$), and $k = 5$ ($t \in \{1, 2\}$) on planted squarefree SAT probes and blind natural probes (Stream A + Stream A').
- Measures exact F4 solving degree `d_reg`, max Macaulay matrix rows & `matrix_width` (`max_cols`), estimated F4 elimination ops $\sum_{\text{rd}} \text{rows} \cdot \text{cols}^2$, zero-dimensional ideal degree (`1` on non-degenerate SAT vs `k!` in `per_root_pkm`), `0` Abel-sum violations, and wall-clock `ns`.
- Fits empirical PDP scaling exponent $e$ (`cost ~ |B|^e = 2^{e t}`) and compares directly against single-probe `engineered_mitm` (`a_setup`, `e_query`) and the strict sub-rho index-calculus gates **`a < k/2`** and **`e < k/2 - 1`** ($s = \frac{1}{k}\log_2 p$).

### Panel 3: Complete Cold Blind ECDLP Recovery (`100%` `[x]G == Q` across all `6` primary primes + Sub-Panel 3b F4 E2E)
- **Panel 3a (`6` primary primes `c15_40961`..`c20_786433`, `8` Stream A + `4` Stream A' = `12` blind targets/prime):**
  1. `per_root_pkm_l6o_dlp`: Cold blind $\mathcal{L}(6\mathcal{O})$ ($k = 5$, $\deg A \le 3, \deg B \le 1$) Hermite-$[3]R + R_2$ osculating section collector ($\deg U = 2$, coset depth $t = \min(16, v_2(p - 1) - 2)$) via Cantor–Zassenhaus root-finding + per-root PKM + $O(1)$ sign recovery $y_i = -A(x_i)/B(x_i)$ + `SparseEchelon` mod $r$.
  2. `quotient_mod_u_l6o_dlp`: Matched cold blind $\mathcal{L}(6\mathcal{O})$ collector using shared quotient-ring remainder $(X^{2^t} - c_0) \bmod U(X) = 0$ in $\mathbb{F}_p[X]/(U(X))$ + `SparseEchelon` mod $r$.
  3. `graeffe_tower_l6o_dlp`: Matched cold blind $\mathcal{L}(6\mathcal{O})$ collector using shared symmetric Graeffe root-squaring tower $U^{(t)}(X) = (X - c_0)^2$ + coprimality guard $\gcd(A, B) = 1$ + `SparseEchelon` mod $r$.
  4. `engineered_mitm_l6o_dlp`: Cold blind engineered $\mathcal{L}(6\mathcal{O})$ ($k = 5$) asymmetric $(3+2)$ factor-base MITM over $B_E \subset B$ at index-calculus scale $t_{\text{ic}} = 4$ ($|B| = 16$, $a_{\text{setup}} = 2 < 2.5 = 5/2$, Montgomery-batched inversions $W = 64$, zero miss-collision cache) + `SparseEchelon` mod $r$, verifying every discovered $6$-point relation on the full degree-$5$ $\mathcal{L}(6\mathcal{O})$ Graeffe and quotient-ring circuits.
  5. `cyclefree_pollard_rho`: Cold blind Montgomery-batched ($W = 16$, `r_steps = 32`) distinguished-point cycle-free Pollard rho.
- **Sub-Panel 3b (`c12_3329`, `p = 3329`, `k = 3`, `t = 3`, `|B| = 8`, `2` Stream A + `2` Stream A' blind targets):**
  `msolve_f4_shared_dlp` end-to-end cold blind ECDLP solver calling `/home/adamburan/.local/bin/msolve` F4 on the unpinned $2$-variable $\mathcal{L}(4\mathcal{O})$ Graeffe system $U_{s_1, s_2}^{(3)}(X) = (X - c_0)^3$ for natural blind probes $R = [\alpha]G + [\beta]Q$ until `SparseEchelon` mod $r$ recovers $x = \log_G Q$, compared directly against matched `engineered_mitm_k3_dlp` and `cyclefree_pollard_rho`.

## Metrics & Correctness Gates
- `100%` of blind ECDLP solves across Panel 3a (`360` solves) and Sub-Panel 3b (`12` solves) must verify `[x]G == Q`, and `100%` of accepted coprime sections across Panels 1–3 must verify `0` Abel-sum violations.
- Charged operations `ops30 = fp_mul + fp_sqr + fr_mul + 30*(fp_inv + fr_inv) + table_ops + f4_la_ops` (`inv_weight = 30`), wall `ns/solve`, F4 `d_reg`, `matrix_width`, fitted PDP exponent $e$, and total benchmark runtime `< 90 s`.

## Frozen Numeric Falsifier
**`graeffe_tower` or `quotient_mod_u` algebraic solve achieves `e < k/2 - 1` AND beats both engineered MITM and `cyclefree_pollard_rho` in cold `ops30` and wall `ns/solve` at the largest tested prime (`c20_786433`, `p = 786433`) with `100%` `[x]G == Q`.**

## Freeze Discipline
`PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` are committed in Commit 1 and never edited thereafter.
