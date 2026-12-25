# Protocol: SEMAEV-SOLVING-DEGREE-LB-20261222

## 1. Objective & Atlas Lead Context (`LEAD-ICE-semaev-solver-degree-lower-bound`)
Close open prime-field index-calculus engine lead **`LEAD-ICE-semaev-solver-degree-lower-bound`** by testing whether prime-field Semaev point-decomposition polynomial systems over $\mathbb{F}_p$ exhibit **any non-trivial syzygy or first-fall / solving degree drop** below the **Bardet–Faugère–Salvy (BFS) semi-regular degree $d_{\mathrm{SR}}$** and Macaulay regularity bound
$$d_{\mathrm{Mac}}(m, d) = \deg_S + m(d - 1) - (m - 1) = \deg_S + m d - 2 m + 1$$
across summation arities $m \in \{2, 3, 4\}$ ($S_3, S_4, S_5$), factor-base degrees $d = |B| \in \{2, 3, 4, 5, 6, 7, 8\}$, ordinary curves ($j \notin \{0, 1728\}$) and special CM curves ($j = 0$ and $j = 1728$), `6` primes $p \in \{4093, 6133, 8209, 12289, 16417, 28657\}$ (all $p \equiv 1 \pmod{12}$ so full $\mathbb{F}_p$-rational $\mu_6$ and $\mu_4$ CM automorphisms exist on $j = 0$ and $j = 1728$), both decomposing (`SAT`) and non-decomposing (`UNSAT`) curve targets $R \in E(\mathbb{F}_p)$, and two independent deterministic PRNG streams (`Stream A` and `Stream A'`), within `< 90 s` total wall-clock compute.

## 2. Exact Polynomial Systems & Control Arms

Given a short-Weierstrass elliptic curve $E/\mathbb{F}_p : y^2 = x^3 + a x + b$ ($\Delta(E) \not\equiv 0 \pmod p$), a factor base of $d = |B|$ distinct non-2-torsion rational abscissae $B = \{b_1, \dots, b_d\} \subset \pi_x(E(\mathbb{F}_p))$ with monic vanishing polynomial
$$M_B(X) = \prod_{j=1}^d (X - b_j) \in \mathbb{F}_p[X] \qquad (\deg M_B = d),$$
and a target curve point $R = (x_R, y_R) \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ ($x_R \ne 0$):

1. **`unsym_semaev` (Unsymmetrized $(m+1)$-equation system in $x_1, \dots, x_m$):**
   $$S_{m+1}(x_1, \dots, x_m, x_R) = 0, \qquad M_B(x_1) = 0, \;\dots,\; M_B(x_m) = 0,$$
   where $S_3(x_1, x_2, x_R)$ has individual degree $2^1 = 2$ and total degree $4$; $S_4(x_1, x_2, x_3, x_R) = \operatorname{Res}_u(S_3(x_1, x_2, u), S_3(x_3, x_R, u))$ has individual degree $2^2 = 4$ and total degree $12$; and $S_5(x_1, x_2, x_3, x_4, x_R) = \operatorname{Res}_u(S_4(x_1, x_2, x_3, u), S_3(x_4, x_R, u))$ has individual degree $2^3 = 8$ and total degree $32$ ($m \cdot 2^{m-1}$).
   To prevent raw univariate powers $x_i^{2^{m-1}}$ ($2^{m-1} \ge d$) from masking post-reduction behaviour when $d \le 2^{m-1}$, we measure **both** raw `unsym_semaev` (`d_solv_raw`) and quotient-reduced `unsym_semaev` (`d_solv`, reducing $S_{m+1} \bmod \langle M_B(x_1), \dots, M_B(x_m)\rangle$ to individual degrees $\min(2^{m-1}, d - 1)$ before F4 S-pair degree tracking, plus exact quotient-ring $Q_B = \mathbb{F}_p[x]/\langle M_B\rangle$ XL interpolation degree `d_XL`).
2. **`sym_semaev` (Elementary-symmetric $(m+1)$-equation system in $e_1, \dots, e_m$):**
   $$\operatorname{Sym}_m(e_1, \dots, e_m; x_R) = 0, \qquad E_B^{(1)}(e_1, \dots, e_m) = 0, \;\dots,\; E_B^{(m)}(e_1, \dots, e_m) = 0,$$
   where $e_k = \sum_{1 \le i_1 < \dots < i_k \le m} x_{i_1} \cdots x_{i_k}$ under standard unweighted grading $\deg(e_k) = 1$:
   - $\operatorname{Sym}_m(e_1, \dots, e_m; x_R)$ is the exact Fundamental-Theorem-of-Symmetric-Polynomials decomposition of $S_{m+1}(x_1, \dots, x_m, x_R)$, collapsing unweighted total degree from $m \cdot 2^{m-1} \in \{4, 12, 32\}$ down to $\deg(\operatorname{Sym}_m) = 2^{m-1} \in \{2, 4, 8\}$;
   - $E_B^{(k)}(e_1, \dots, e_m) = e_k\bigl(M_B(x_1), \dots, M_B(x_m)\bigr) \in \mathbb{F}_p[e_1, \dots, e_m]$ ($k = 1, \dots, m$) are the elementary symmetric evaluations of $(M_B(x_1), \dots, M_B(x_m))$, i.e., coefficients of $\prod_{i=1}^m (Y - M_B(x_i)) = Y^m + \sum_{k=1}^m (-1)^k E_B^{(k)}(e) Y^{m-k}$, which vanish over $\overline{\mathbb{F}_p}$ iff $\{x_1, \dots, x_m\} \subset B$ as a multiset (valid for all $m \in \{2,3,4\}$ and all $d \in \{2..8\}$, including $d < m$ and repeated points) and each have exact unweighted total degree $\deg E_B^{(k)} = d$.
3. **`semi_regular_random_ctrl` (Matched semi-regular null benchmark for $d_{\mathrm{SR}}$):**
   $m + 1$ dense random polynomials $(g_0, g_1, \dots, g_m) \in \mathbb{F}_p[z_1, \dots, z_m]^{m+1}$ of the **exact matched total degrees** $(2^{m-1}, d, \dots, d)$ (matching `sym_semaev`) with uniform non-zero coefficients in $\mathbb{F}_p^\times$ drawn from a domain-separated SplitMix64 stream.
4. **`planted_syzygy_ctrl` (Positive control — planted overdetermined curve-derived quadratic syzygy):**
   Appends two genuine **degree-2 curve-derived Riemann–Roch divisor equations** $(Q_{\mathrm{RR},1}(e), Q_{\mathrm{RR},2}(e))$ to `sym_semaev` derived from the unique curve section $A(X) + Y B(X) \in \mathcal{L}((m+1)\mathcal{O})$ vanishing on the curve decomposition $P_1 + \dots + P_m + R_{\mathrm{ref}} = \mathcal{O}$ ($R_{\mathrm{ref}} = R$ on `SAT`, preserving `100%` exact root $e = e^*$; independent curve tuple on `UNSAT`, preserving `UNSAT`). Because $Q_{\mathrm{RR},1}^{\mathrm{top}}$ and $Q_{\mathrm{RR},2}^{\mathrm{top}}$ share the curve divisor linear factor $L_{\mathrm{RR}}^{\mathrm{top}}(e)$ (and at $m = 2$, $Q_{\mathrm{RR},1}^{\mathrm{top}}(e) = (e_2 - x_R e_1)^2 = \operatorname{Sym}_2^{\mathrm{top}}(e; x_R)$ directly), they satisfy an exact low-degree homogeneous syzygy that must be detected immediately by both the Rust Macaulay profiler (`d_FF <= 3`) and `msolve` F4 (`d_solv < d_SR`).

## 3. Dual Profiling Instruments

1. **Zero-Dep Rust Exact Macaulay Matrix Rank/Nullity & Degree-of-Regularity Profiler (`#![forbid(unsafe_code)]`):**
   - **Homogeneous top-degree Macaulay syzygy profiler:** At each degree $D \ge \min_i \delta_i$, builds the sparse homogeneous Macaulay matrix $\mathcal{M}_D^{\mathrm{hom}}(F) : \bigoplus_{i} R_{D - \delta_i} \to R_D$ over $\mathbb{F}_p$, computes exact mod-$p$ RREF rank and nullity, compares against the BFS Koszul series $H_{\mathrm{SR}}(t) = (\prod_{i} (1 - t^{\delta_i})) / (1 - t)^m$, records non-trivial syzygy dimension $\operatorname{syz}_{\mathrm{nontriv}}(D)$, and extracts the **exact Macaulay first-fall degree $d_{\mathrm{FF}}(m, d)$** (smallest $D$ with $\operatorname{syz}_{\mathrm{nontriv}}(D) > 0$).
   - **Quotient & affine Macaulay solving/refutation degree profiler:** Computes exact quotient-ring $Q_B = \mathbb{F}_p[x]/\langle M_B\rangle$ (`dim = d^m <= 4096`) Macaulay interpolation/refutation degree $d_{\mathrm{XL}}(m, d)$ across all $(m, d)$, plus full affine Macaulay RREF solving/refutation degree $d_{\mathrm{PC}}(m, d)$ (`1 in RowSpan(M_{<=D})` on `UNSAT`, staircase stabilization on `SAT`) on all tractable cells ($\binom{m+D}{m} \le 5000$).
2. **`msolve` F4 Gröbner Profiler (`/home/adamburan/.local/bin/msolve -v 2 --signature-f4 0`):**
   - Records exact F4 solving degree $d_{\mathrm{solv}}(m, d)$ (max handled F4 step/generator degree on quotient-reduced `unsym_semaev`, `sym_semaev`, `semi_regular_random_ctrl`, and `planted_syzygy_ctrl`, alongside raw unreduced `d_solv_raw` for `unsym_semaev`), first F4 zero-reduction degree, peak Macaulay matrix size (`max_rows x max_cols`), verification of `SAT` root recovery (`e^*` / `x^*` satisfies all equations) and `UNSAT` refutation (`[-1]:`), and wall-clock runtime.

## 4. Experimental Panels (`< 90 s` Total Compute)

- **Panel 1 — Complete `(m, d)` Degree & Syzygy Ladder across Ordinary, $j = 0$, and $j = 1728$ Curves at $p = 4093$:**
  - Curves at $p = 4093$: `p4093_ord` ($y^2 = x^3 + x + 2$, $j = 3570$), `p4093_j0` ($y^2 = x^3 + 7$, $j = 0$), `p4093_j1728` ($y^2 = x^3 + 5 x$, $j = 1728$).
  - Grid: all $m \in \{2, 3, 4\} \times d \in \{2, 3, 4, 5, 6, 7, 8\}$ (`21` `(m, d)` cells) $\times$ `3` curve classes $\times$ `{SAT, UNSAT}` $\times$ `{Stream A, Stream A'}` $\times$ `4` arms = **`1,008` dual-profiled runs**.
- **Panel 2 — Multi-Prime & Special-Curve Invariance Sweep across `6` Primes ($p \equiv 1 \pmod{12}$):**
  - Primes: $p \in \{4093, 6133, 8209, 12289, 16417, 28657\}$ (`6` primes) $\times$ `3` curve classes (`ord`, `j0`, `j1728`) = `18` curves.
  - Across the `5` additional primes $p \in \{6133, 8209, 12289, 16417, 28657\}$: `3` curve classes $\times$ $m \in \{2, 3, 4\}$ $\times$ $d \in \{3, 5, 8\}$ $\times$ `{SAT, UNSAT}` $\times$ `{Stream A, Stream A'}` $\times$ `3` core arms (`unsym_semaev`, `sym_semaev`, `semi_regular_random_ctrl`) = **`1,620` dual-profiled runs** (`2,628` total runs across `6` primes).

## 5. Correctness Gates & Frozen Numeric Falsifier

- **Exactness gates:**
  1. `100%` of `SAT` instances on `unsym_semaev`, `sym_semaev`, and `planted_syzygy_ctrl` evaluate to $0 \pmod p$ at the planted curve decomposition $(P_1, \dots, P_m)$ ($P_1 + \dots + P_m + R = \mathcal{O}$ on $E(\mathbb{F}_p)$) and are confirmed satisfiable by `msolve`.
  2. `100%` of `UNSAT` instances are verified decomposition-free over $\pi_x^{-1}(B)^m$ and refuted (`[-1]:`) by `msolve`.
  3. `planted_syzygy_ctrl` exhibits an immediate first-fall drop ($d_{\mathrm{FF}} \le 3 < d_{\mathrm{SR}}$) and F4 solving-degree drop ($d_{\mathrm{solv}} < d_{\mathrm{SR}}$) across all $m \in \{2, 3, 4\}$ at $d \in \{4..8\}$.
- **Frozen Numeric Falsifier:**
  **`d_{solv}(m, d)` for `unsym_semaev` or `sym_semaev` achieves sub-linear OLS slope `< 0.80` vs `d` across `d = 3..8` at `m = 3` or `m = 4` (beating `semi_regular_random_ctrl` by growing sub-linearly in `d`), OR `sym_semaev` exhibits any genuine degree drop `d_{solv}(sym_semaev) < d_{solv}(semi_regular_random_ctrl)` across `d = 3..8`.**

## 6. Governance & Freeze Discipline
Strict 3-commit protocol: Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, and top `docs/ACTIVE.md` bullet (`PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` are never edited after Commit 1); Commit 2 implements zero-dep Rust + zero-dep core Lean 4 (`0 sorry`, standard axioms only); Commit 3 records `results/measurements.json`, closed `benchrec.py` record, Otto audit (`otto audit --reverify` exit `0`), and `REPORT.{md,svg,pdf}` (`< 64 KiB`), with every empirical number/claim tagged `[pcc:unverified]` and zero `PCC-*` IDs minted.
