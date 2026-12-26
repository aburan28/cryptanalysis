# Preregistered Protocol — Wave 75A (`PRIME-F5-SIGNATURE-SYZYGY-KOSZUL-SEMAEV-20261225`)

- **Study ID:** `PRIME-F5-SIGNATURE-SYZYGY-KOSZUL-SEMAEV-20261225` (`EXP-F5KS-001`)
- **Branch:** `research/prime-f5-signature-syzygy-koszul-semaev-20261225`
- **Owner:** Antigravity Wave 75A (`2026-12-25`)
- **Scope:** Rigorous scientific audit of Faugère's F5 signature-based Gröbner basis pruning, Koszul principal-syzygy exactness, elementary-symmetric $S_3 / S_4$ coordinate compression, and Castelnuovo–Mumford degree of regularity ($d_{\mathrm{reg}}$) on prime-field $E(\mathbb{F}_p)$ Semaev relation systems versus composite-extension $\mathbb{F}_{p^n}$ (`n = 2, 3`) Weil-descent controls `[pcc:unverified]`.
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, count, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Research Questions

1. **Q1 (Positive Control A — Exact F5 Signature Engine & Koszul Principal-Syzygy Elimination over $\mathbb{F}_p$):**
   Does a zero-dependency exact polynomial-ring $\mathbb{F}_p[x_1, \dots, x_m]$ (`m = 2, 3, 4`) incremental F5 solver (tracking POT signatures $(i, \tau)$, F5 syzygy criterion $\tau \in \langle \mathrm{LM}(G_{<i}) \rangle$, Rewritten criterion, and exact zero-reduction counter) match classic Buchberger on `100%` of reduced Gröbner bases and exact roots while eliminating `100%` of trivial Koszul principal-syzygy zero reductions (`f_j * f_i - f_i * f_j = 0`) on regular quadratic/cubic systems (cutting Buchberger zero-reductions by `>= 5x..50x`) and correctly handling degenerate/planted-ideal controls `[pcc:unverified]`?

2. **Q2 (Positive Control B — Composite-Extension $\mathbb{F}_{p^n}$ (`n = 2, 3`) Weil-Descent Bilinear Structure & Live Sub-Rho Scaling):**
   When $S_3(x_1, x_2, x_3) = 0$ is expanded over an $\mathbb{F}_p$-basis of $\mathbb{F}_{p^n}$ (`n = 2, 3`) with subfield factor base $x_i \in \mathbb{F}_p$ (`n` equations in `2` or `3` $\mathbb{F}_p$-variables, degree `<= 2` in each variable), does exact Macaulay / F5 solving attain constant degree of regularity `d_reg <= 4` independent of $p$ with `100%` Koszul syzygy pruning, and does live Gaudry–Semaev $\mathbb{F}_{p^3}$ Weil-descent relation solving + ECDLP recovery achieve sub-rho scaling (`slope < 0.50` vs $\log_2(p^3)$) against matched cold `<-1>`-rho (`W = 16`) `[pcc:unverified]`?

3. **Q3 (Cold Prime-Field $E(\mathbb{F}_p)$ Regularity Wall & F5 Efficiency vs Regularity Dichotomy):**
   Across cold prime-order $E(\mathbb{F}_p)$ curves (`12b..20b`), when $S_3(x_1, x_2, x_Q) = 0$ (and $S_3(x_1, x_2, x_3) = 0$ / $S_4$) is coupled with coordinate factor-base vanishing polynomials $P_B(x_i) = \prod_{b \in B} (x_i - b) = 0$ (`|B| = 4..12`) and algebraic factor-base slices $g_i(x_i) = 0$ (`deg = 2..6`), does F5 eliminate `~100%` of redundant Koszul zero reductions yet **never** lower $d_{\mathrm{reg}}$ below the exact Fröberg–Bardet semi-regular prediction $\left[\prod_i (1 - t^{d_i}) / (1 - t)^m\right]_+$ across `grevlex`, `lex`, weighted `(2, 2, 2)`, and elementary symmetric coordinates `(e_1, e_2)` / `(e_1, e_2, e_3)` (`d_reg(cold E(F_p)) == d_semi_reg` on `100%` of trials, with symmetric `(e_1, e_2)` still scaling as `d_reg = |B| - 1 = Omega(|B|)`) `[pcc:unverified]`?

4. **Q4 (End-to-End Live ECDLP Benchmarks, `12b..18b`):**
   On `14` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`, `100%` verified `[k_rec]G == Q`), how do `f5_semaev_fp_ic`, `buchberger_semaev_fp_ic`, and `symmetric_e1e2_semaev_fp_ic` compare against matched cold `<-1>`-rho (`W = 16`) and live `f5_weil_descent_fp3_control` in exact field multiplications, zero reductions avoided, wall-clock nanoseconds, and OLS log-log scaling exponents `[pcc:unverified]`?

5. **Q5 (Zero-Dependency Core Lean 4 Formalization):**
   Can Koszul complex exactness ($d_1 \circ d_2 = 0$, $d_2 \circ d_3 = 0$), F5 signature-criterion soundness, exact Hilbert series / Macaulay bound / Bézout product / Fröberg–Bardet semi-regular truncation theorems, the exact Weierstrass symmetric identity $S_3(x_1, x_2, x_3) = (e_2 - A)^2 - 4 e_1 (e_3 + B)$, Vieta degree conservation, the prime-field `m = 2` oracle barriers (`|B| + p / |B|^2 >= 3 (p/4)^{1/3}` and `|B|^2 + p / |B| >= 3 (p/2)^{2/3}`), and the F5-Non-Lowering Theorem (`d_reg(I)` invariant under F5 vs Buchberger) be machine-checked in pure core Lean 4 `v4.34.1` with `>= 80` constructive theorems, `0 sorry`, zero external dependencies, and `< 15 s` build time `[pcc:unverified]`?

---

## 2. Experimental Design & Frozen Controls

All curve parameters, targets, random polynomials, and walks are generated deterministically from `SEEDS.json` (`splitmix64-v1`). Zero parameters are tuned after inspecting results.

### Panel 1 — Live Positive Control A: Exact F5 vs Buchberger on Regular & Degenerate $\mathbb{F}_p[x_1, \dots, x_m]$ Systems
- **Regular Quadratic & Cubic Systems (`18` systems over $p = 10007$ and $p = 65521$):**
  - `m = 2`: regular quadratic `(2, 2)` and cubic `(3, 3)` systems (`6` instances).
  - `m = 3`: regular quadratic `(2, 2, 2)` and mixed `(2, 2, 3)` systems (`6` instances).
  - `m = 4`: regular quadratic `(2, 2, 2, 2)` systems (`6` instances).
- **Degenerate / Planted-Ideal Controls (`6` systems):**
  - Linearly dependent generator (`f_3 = c_1 f_1 + c_2 f_2`) and planted-root ideals with non-trivial syzygies (`m = 2, 3`).
- **Metrics:** Exact reduced `grevlex` GB parity (`G_F5 == G_Buchberger`), exact root parity (`100%`), Buchberger zero reductions vs F5 zero reductions, Koszul pruning ratio, exact Macaulay matrix rank/nullity and Hilbert function `HF(d)` up to `d_reg`, and exact field multiplications `[pcc:unverified]`.

### Panel 2 — Live Positive Control B: Composite-Extension $\mathbb{F}_{p^n}$ (`n = 2, 3`) Weil-Descent Controls
- **Part 2A — Structural Weil-Descent `S_3` Bilinear Audit (`n = 2, 3`):**
  - Expand $S_3(x_1, x_2, x_Q) = 0$ over an $\mathbb{F}_p$-basis of $\mathbb{F}_{p^2}$ (`6` primes `p in {19, 31, 61, 101, 251, 509}`): both raw `(x_1, x_2)` and symmetric `(e_1, e_2)` (`2` equations in `2` variables, degree `<= 2`, exact `d_reg = 3 <= 4`).
  - Expand $S_3(x_1, x_2, x_Q) = 0$ and $S_3(x_1, x_2, x_3) = 0$ over an $\mathbb{F}_p$-basis of $\mathbb{F}_{p^3}$ (`6` primes `p in {13, 19, 31, 43, 67, 103}`): `3` equations in `2` variables `(e_1, e_2)` (`d_reg = 2 <= 4`) and `3` equations in `3` variables `(e_1, e_2, e_3)` (`d_solv = 2 <= 4`).
  - Verify exact Macaulay rank, `HF(d)`, `d_reg <= 4`, and `100%` F5 Koszul zero-reduction elimination.
- **Part 2B — Live Sub-Rho $\mathbb{F}_{p^3}$ Weil-Descent Relation-Solving & ECDLP Control (`f5_weil_descent_fp3_control`):**
  - `8` curves $E/\mathbb{F}_{p^3}$ across primes $p \in \{13, 19, 23, 29, 31, 37, 43, 53\}$ (subgroup order $N \approx p^3$ spanning `10.8b..17.2b`), with subfield factor base $\mathcal{F} = \{P \in E(\mathbb{F}_{p^3}) : x(P) \in \mathbb{F}_p\}$ (`|\mathcal{F}| \approx p/2 \approx N^{1/3}`).
  - For random targets $R_j = [a_j]G + [b_j]Q$, solve the $\mathbb{F}_p$-Weil-descent system for $P_1 + P_2 + P_3 = R_j$ via exact F5/Macaulay + univariate root extraction + Vieta cubic splitting, verify every curve relation $P_1 + P_2 + P_3 = \pm R_j$, collect $|\mathcal{F}| + 4$ independent relations, and solve the sparse linear system mod $N$ to recover the exact discrete logarithm `[k_rec]G == Q` (`8/8` verified!).
  - Compare live relation-solving & full-solve field muls against matched `<-1>`-rho (`W = 16`) on the exact same $E(\mathbb{F}_{p^3})$ curves to verify live sub-rho scaling (`slope < 0.50` vs $\log_2 N$) `[pcc:unverified]`.

### Panel 3 — Cold Prime-Field $E(\mathbb{F}_p)$ Regularity Wall Audit (`12b..20b`)
- `9` cold prime-order $E(\mathbb{F}_p)$ curves spanning `12, 13, 14, 15, 16, 17, 18, 19, 20b` (`N = #E(F_p)` prime, $N \ne p$).
- **Sweep 3A (`S_3` + Coordinate Factor-Base Vanishing Ideal):** `{S_3(x_1, x_2, x_Q), P_B(x_1), P_B(x_2)}` for `|B| in {4, 6, 8, 10, 12}` across `9` curves (`45` systems), tested under `grevlex`, `lex`, and weighted `(2, 2, 2)`. Measure exact `HF(d)`, exact `d_reg`, Macaulay rank/nullity, Buchberger vs F5 zero reductions, and exact match to Fröberg–Bardet `d_semi_reg = |B| + 1`.
- **Sweep 3B (Elementary Symmetric `(e_1, e_2)` Compression):** `{S_3^sym(e_1, e_2; x_Q), R_1(e_1, e_2), R_0(e_1, e_2)}` for `|B| in {4, 6, 8, 10, 12}` across `9` curves (`45` systems), verifying degree compression `4 -> 2` of $S_3$ yet `d_reg == d_semi_reg = |B| - 1 = Omega(|B|)` on `100%` of trials.
- **Sweep 3C (Trivariate `S_3(x_1, x_2, x_3)` & `S_4` + Algebraic Factor-Base Slices):** `{S_3(x_1, x_2, x_3), g_1(x_1), g_2(x_2), g_3(x_3)}` for slice degrees `d in {2, 3, 4, 5, 6}` (plus symmetric `(e_1, e_2, e_3)` and `S_4` slices `d in {2, 3}`), verifying exact `HF(d)` and `d_reg == d_semi_reg` across `grevlex`, `lex`, and weighted `(2, 2, 2)`.

### Panel 4 — End-to-End Live ECDLP Benchmarks (`12b..18b`)
- `14` cold prime-order $E(\mathbb{F}_p)$ curves (`2` per bit-length at `12, 13, 14, 15, 16, 17, 18b`).
- Five live solvers compared on exact field multiplications, zero reductions avoided, wall-clock ns, and OLS scaling exponents:
  1. `pollard_rho_neg_w16` (matched cold `<-1>`-rho, `W = 16`, `4` targets/curve = `56` verified solves).
  2. `buchberger_semaev_fp_ic` (exact Buchberger Semaev $S_3$ + $P_B$ decomposition, `B = ceil(N^{1/5})`, `14/14` verified solves).
  3. `f5_semaev_fp_ic` (exact F5 signature-based Semaev $S_3$ + $P_B$ decomposition on the identical factor base and shifts, `14/14` verified solves).
  4. `symmetric_e1e2_semaev_fp_ic` (exact F5 on symmetric `(e_1, e_2)` Semaev $S_3^{\mathrm{sym}}$ + Vieta ideal on the identical factor base and shifts, `14/14` verified solves).
  5. `f5_weil_descent_fp3_control` (Panel 2B live $\mathbb{F}_{p^3}$ Weil-descent ECDLP control across `10.8b..17.2b`, `8/8` verified solves).

---

## 3. Invalidation & Runtime Gates

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate, `0` `cargo clippy --all-targets -- -D warnings` warnings, `cargo test --release < 2 s`.
- Zero-dependency core Lean 4 `v4.34.1`, `>= 80` constructive theorems, `0 sorry`, standard axioms only, `lake build < 15 s`.
- Clean-tree `tools/benchrec.py` `< 20 s` (`commit_dirty: false`).
- Any GB mismatch between F5 and Buchberger, any root verification failure, any failed `[k_rec]G == Q` check, or any `sorry` / custom axiom invalidates the run `[pcc:unverified]`.
