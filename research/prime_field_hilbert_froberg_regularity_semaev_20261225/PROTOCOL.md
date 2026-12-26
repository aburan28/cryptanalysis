# Study Protocol: Prime-Field `E(F_p)` Semaev Ideals — Exact Hilbert Functions `HF(d)`, Koszul / Fröberg Semi-Regularity & Castelnuovo–Mumford Regularity Barrier (`PRIME-HILBERT-FROBERG-REGULARITY-SEMAEV-20261225`)

- **Study ID:** `PRIME-HILBERT-FROBERG-REGULARITY-SEMAEV-20261225`
- **Experiment Spec:** `EXP-PHFR-001` (`EXP-PHFR-001.yaml`, mirrored in `experiment.yaml`)
- **Branch:** `research/prime-hilbert-froberg-regularity-semaev-20261225`
- **Owner:** `antigravity-wave64b`
- **Evidence Hygiene:** Every empirical quantity, exponent, ratio, count, or conclusion in this study is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Research Objective

Index-calculus attacks on prime-field elliptic curves $E(\mathbb{F}_p)$ attempt to decompose a target $x$-coordinate $x_Q$ into a sum of $m$ factor-base points $P_1, \dots, P_m \in \mathcal{B}$ ($|\mathcal{B}| = D$) by solving the Semaev summation ideal
$$I_m = \langle S_{m+1}(x_1, \dots, x_m, x_Q),\; P_{\mathcal{B}}(x_1),\; \dots,\; P_{\mathcal{B}}(x_m) \rangle \subset R = \mathbb{F}_p[x_1, \dots, x_m],$$
where $P_{\mathcal{B}}(X) = \prod_{b \in \mathcal{B}} (X - b)$ is the univariate degree-$D$ factor-base vanishing polynomial and $S_{m+1}$ is Semaev's $(m+1)$-th summation polynomial. Unlike extension-field Weil-descent attacks over $\mathbb{F}_{p^n}$ (which split $x_i$ into $n$ low-degree coordinates over $\mathbb{F}_p$ so $P_{\mathcal{B}}$ collapses to linear/quadratic constraints), over a **prime field $\mathbb{F}_p$** the factor-base constraint remains an unsplit univariate polynomial $P_{\mathcal{B}}(x_i)$ of full degree $D = |\mathcal{B}|$.

This study executes an end-to-end exact algebraic, `msolve 0.11.0` F4, and machine-checked Lean 4 audit to answer:
1. Does the exact affine Macaulay-matrix $\mathbb{F}_p$-rank Hilbert function `HF(d)` match the Koszul complete-intersection series $((1 - t^D)/(1 - t))^m$ on $J_{\mathcal{B}}$ and detect non-semi-regular reducible/zero-divisor controls with `100%` fidelity (`Panel 1`) `[pcc:unverified]`?
2. On prime-order $E(\mathbb{F}_p)$, does $I_2 = \langle S_3, P_{\mathcal{B}}(x_1), P_{\mathcal{B}}(x_2) \rangle$ exhibit **exact Fröberg semi-regularity parity** with generic bi-degree `(2, 2)` systems and linear solving-degree scaling $d_{\text{solv}} = D + 2 = \Omega(|\mathcal{B}|)$ (`Panel 2`) `[pcc:unverified]`?
3. On prime-order $E(\mathbb{F}_p)$ with $m = 3$, does $S_3$-symmetrization ($I_3^{\text{sym}}$ in elementary symmetric variables $e_1, e_2, e_3$) only compress the quotient ring by the constant factor $3! = 6\times$ while preserving the linear $d_{\text{solv}} = \Omega(|\mathcal{B}|)$ barrier, and how does this compare to exact MITM/BSGS and matched $W = 16$ Pollard $\rho$ (`Panel 3`) `[pcc:unverified]`?
4. Can the exact Koszul Hilbert series, the unconditional generator-entry degree floor $d_{\text{solv}} \ge |\mathcal{B}|$ (and $|\mathcal{B}| - 2$ after $S_3$-symmetrization), and the Macaulay column barrier $\binom{m + |\mathcal{B}|}{m} \ge |\mathcal{B}|^m / m! \ge N / m! = \Omega(N) \gg \Omega(\sqrt{N})$ be formalized constructively in zero-dependency core Lean 4 `v4.34.1` with $\ge 55$ theorems and `0 sorry` (`Panel 4`) `[pcc:unverified]`?

---

## 2. Exact Mathematical Definitions & Instrumentation

### 2.1 Macaulay Matrix & Exact Graded Hilbert Function
For an ideal $I = \langle f_1, \dots, f_s \rangle \subset \mathbb{F}_p[x_1, \dots, x_m]$ and total degree $d \ge 0$:
- Let $\mathcal{M}_{\le d}$ be the $\binom{m + d}{m}$ monomials of total degree $\le d$ (ordered by graded reverse lexicographical order, DRL).
- Let $M_{\le d}(I)$ be the **affine Macaulay matrix** over $\mathbb{F}_p$ whose rows are all multiples $u \cdot f_j$ with $\deg(u) + \deg(f_j) \le d$.
- Define:
  - **Affine Macaulay quotient dimension:** $V_{\le d}(I) = \binom{m + d}{m} - \operatorname{rank}_{\mathbb{F}_p}(M_{\le d}(I))$.
  - **Incremental Hilbert function:** $HF(d) = V_{\le d}(I) - V_{\le d-1}(I)$ (with $V_{\le -1} = 0$).
  - Because $M_{\le d}$ strictly extends $M_{\le d-1}$ by degree-$d$ shifts, our zero-dependency Rust engine maintains an exact sparse $\mathbb{F}_p$ row-echelon basis incrementally across $d = 0, 1, \dots, d_{\max}$, cross-checked against fresh from-scratch Gaussian elimination in release unit tests.
- For homogeneous generator degrees $(d_1, \dots, d_s)$, the **Fröberg semi-regularity series** is the truncation at the first non-positive coefficient:
  $$H_{\text{Fröb}}(t) = \left[ \frac{\prod_{j=1}^s (1 - t^{d_j})}{(1 - t)^m} \right]_+, \qquad d_{\text{reg}}^{\text{Fröb}} = \min\{d \ge 0 : [t^d]\frac{\prod (1 - t^{d_j})}{(1 - t)^m} \le 0\}.$$
  For $m = 2$ and degrees $(4, D, D)$ ($D \ge 4$), $[t^d](1 - t^4)(1 - t^D)^2/(1 - t)^2$ equals $d + 1$ for $d \le 3$, $4$ for $4 \le d \le D - 1$, $2$ at $d = D$, and $0$ at $d = D + 1$, giving exact $d_{\text{reg}}^{\text{Fröb}} = D + 1$.

### 2.2 Live `msolve 0.11.0` F4 Instrumentation
Every live Gröbner basis measurement invokes `/home/adamburan/.local/bin/msolve` (`0.11.0`) with deterministic pure F4 flags:
`msolve -g 2 -v 2 --signature-f4 0 --random-seed 1337 -f <in.ms> -o <out.ms>`
with a strict per-call wall-clock timeout (`2.0 s` for Panels 1B and 2, `3.0 s` for Panel 3) enforced via watchdog termination so no single solver call can stall the benchmark. From `msolve` verbose F4 logs we parse:
- `d_solv`: maximum F4 round degree across all reduction rounds;
- `f4_rounds`: total number of F4 degree rounds;
- `peak_rows`, `peak_cols`, `peak_cells = peak_rows * peak_cols`: largest Macaulay matrix dimensions encountered;
- `zero_reductions`: `#zero reductions`;
- `gb_size` and `unsat` (`[1]:` vs nontrivial Gröbner basis).

### 2.3 Curve Generation, Semaev Polynomials & Symmetrization
- **Curves (Panels 2 & 3):** `24` prime-order short-Weierstrass curves $E: y^2 = x^3 + Ax + B$ over prime fields $\mathbb{F}_p$ (`4` curves each at `12, 13, 14, 15, 16, 18` bits), verified non-singular ($4A^3 + 27B^2 \not\equiv 0 \pmod p$), prime order $N = \#E(\mathbb{F}_p)$ via exact point counting / BSGS + deterministic Miller–Rabin, and non-anomalous ($N \ne p$).
- **$S_3(x_1, x_2, x_Q)$:** Explicit bidegree `(2, 2)` polynomial:
  $$S_3(x_1, x_2, x_Q) = (x_1 - x_2)^2 x_Q^2 - 2\big((x_1 + x_2)(x_1 x_2 + A) + 2B\big) x_Q + (x_1 x_2 - A)^2 - 4B(x_1 + x_2).$$
- **$S_4(x_1, x_2, x_3, x_Q)$:** Computed exactly over $\mathbb{F}_p[x_1, x_2, x_3]$ as the Sylvester resultant $\operatorname{Res}_Z(S_3(x_1, x_2, Z), S_3(x_3, x_Q, Z))$ (`125` monomials, multidegree `(4, 4, 4)`, total degree `12`).
- **$S_3$-Symmetrization $I_3^{\text{sym}}$:**
  - $S_4^{\text{sym}}(e_1, e_2, e_3; x_Q)$ obtained by exact symmetric polynomial rewriting in elementary symmetric variables $e_1 = x_1 + x_2 + x_3$, $e_2 = x_1 x_2 + x_1 x_3 + x_2 x_3$, $e_3 = x_1 x_2 x_3$ (`35` terms, total degree `4`).
  - Factor-base ideal $J_{\mathcal{B}}^{\text{sym}} = \langle R_0, R_1, R_2 \rangle$ obtained by exact Euclidean reduction $P_{\mathcal{B}}(X) \equiv R_2 X^2 + R_1 X + R_0 \pmod{X^3 - e_1 X^2 + e_2 X - e_3}$, where $\deg(R_j) = D - 2$ and $\dim_{\mathbb{F}_p}(\mathbb{F}_p[e_1, e_2, e_3]/J_{\mathcal{B}}^{\text{sym}}) = \binom{D}{3}$.

---

## 3. Experimental Panels

1. **Panel 1 — Positive Controls:**
   - **Control 1A:** Exact Macaulay `HF(d)` vs Koszul formula $((1 - t^D)/(1 - t))^m$ for `m in {2, 3}`, `D in {3, 4, 5, 6}`, `d = 0..m*D` (`p = 65521`).
   - **Control 1B:** `24` instances (`8` each at `D in {6, 8, 10}`, `p = 65521`) comparing generic bi-degree `(2, 2)` `G22` against (i) planted zero-divisor $G_{\text{zd}} = (x_1 - b_1) H_{1,2}$ (identical bi-degree `(2, 2)`), (ii) completely split $G_{\text{split}} = (x_1 - b_1)(x_1 - b_2)(x_2 - b_3)(x_2 - b_4)$ (identical bi-degree `(2, 2)`), (iii) factor-cancelled degree-3 $H_{1,2}$, and (iv) univariate divisor $G_{\text{univ}} = \prod_{j < 4}(x_1 - b_j)$ in both exact Macaulay rank and live `msolve 0.11.0` F4.
2. **Panel 2 — Prime-Field `S_3` (`m = 2`, `D in {4, 6, 8, 10, 12}`, `24` Curves = `120` Instances):**
   - Exact Macaulay `HF(d)` (`d = 0..2D+2`) and live `msolve 0.11.0` F4 on `S3_UNSAT`, `S3_SAT`, matched generic bi-degree `(2, 2)` `G22`, matched dense total-degree `4` `G4`, plus theoretical Fröberg series `[(1 - t^4)(1 - t^D)^2/(1 - t)^2]_+`.
3. **Panel 3 — Prime-Field `S_4` (`m = 3`) Raw vs `S_3`-Symmetrized + MITM & Pollard Rho (`64/64` Solves):**
   - **Panel 3A (`8` curves):** Live `msolve 0.11.0` F4 & exact quotient dimensions on raw `S_4` (SAT & UNSAT) vs generic `(4, 4, 4)` `G444` (`D in {3, 4, 5}`) and `S_3`-symmetrized $I_3^{\text{sym}}$ (`D in {3, 4, 5, 6, 7, 8}`).
   - **Panel 3B (`16` curves $\times$ `4` targets = `64` solves, `12..18b`):** Exact MITM/BSGS and matched `W = 16` cycle-free Brent Pollard $\rho$ (`O(1)` working memory), verified `[k_rec]G == Q` on `64/64` targets, computing OLS log-log `ops` scaling slopes and contrasting against the $\Omega(|B|^m / m!) = \Omega(N)$ Macaulay column lower bound.
4. **Panel 4 — Constructive Lean 4 (`v4.34.1`) Formalization (`>= 55` Theorems, `0 sorry`):**
   - Zero-dependency `lean/HilbertFrobergSemaev.lean` verified by `lake build` (`< 15 s`), `0 sorry`, standard axioms only.

---

## 4. Reproducibility & Invalidation Criteria

- All PRNG seeds are frozen in `SEEDS.json` (`splitmix64-v1`) in Commit 1 and never modified thereafter.
- Clean-tree benchmark run via `tools/benchrec.py` (`commit_dirty: false`, wall time `< 20 s`), verified by `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`), `otto lint-prose REPORT.md` (exit `0`), and `python3 tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
- Any Control 1A discrepancy, any failed `S_3`/`S_4` algebraic vanishing check, any failed `[k_rec]G == Q` verification, any uncaught `msolve` error/timeout, or any `sorry`/custom axiom/`native_decide` in Lean invalidates the run.
