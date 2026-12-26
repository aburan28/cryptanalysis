# Preregistered Protocol — Wave 81B (`PRIME-FGLM-RUR-MULTIPLICATION-MATRIX-QUOTIENT-DIM-20261225`)

- **Study ID:** `PRIME-FGLM-RUR-MULTIPLICATION-MATRIX-QUOTIENT-DIM-20261225` (`EXP-FGLMRUR-001`)
- **Branch:** `research/prime-fglm-rur-multiplication-matrix-20261225`
- **Owner:** Antigravity Wave 81B (`2026-12-25`)
- **Scope:** Rigorous scientific audit of `FGLM` (`1993`, `grevlex -> lex` `O(m D^3)` basis conversion), exact `D x D` quotient-algebra multiplication matrices `M_{x_i}`, and Rouillier `RUR` (`1999`, Rational Univariate Representation via Sparse Wiedemann Krylov/Berlekamp–Massey `chi(t)` + rational parameterization `x_i = g_i(t) / chi'(t)` + Cantor–Zassenhaus) on zero-dimensional Semaev `S_3` relation ideals over prime fields `E(F_p)` (`D = 2 |B|` quotient-dimension wall) versus composite extensions `E(F_{p^3})` (`D = O(1)` sub-rho positive control) `[pcc:unverified]`.
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, count, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Research Questions

1. **Q1 (Positive Control A — Exact Zero-Dep `FGLM`, Multiplication Matrices `M_{x_i}`, & Sparse Wiedemann `RUR` Engine):**
   Does our zero-dependency Rust quotient-algebra engine `A = F_p[x_1, ..., x_m] / I` extract the exact staircase monomial basis `B_I` of dimension `D = dim_{F_p}(A)`, construct exact `D x D` multiplication matrices `M_{x_i}` satisfying `100.0%` exact pairwise commutativity `M_{x_i} M_{x_j} == M_{x_j} M_{x_i}` and Stickelberger eigenvalue containment, and achieve `100.0%` exact root parity across `FGLM` (`O(m D^3)`), Sparse Wiedemann `RUR` (`O(D^2)` for sparse `M_t`), and direct `lex`-Buchberger across regular quadratic/cubic benchmark ideals (`D in {4, 6, 8, 9, 12, 16}`), while confirming `RUR`'s asymptotic speedup over `FGLM` and direct `lex`-Buchberger `[pcc:unverified]`?

2. **Q2 (Positive Control B — Composite-Extension `F_{p^3}` Weil-Descent Constant Quotient Dimension `D = O(1)` & Live Sub-Rho):**
   When Semaev `S_3` (and `S_3`-chained `S_4^{sym}`) is expanded over an `F_p`-basis of `F_{p^3}` (`p in {11..47}`, `10.4b..16.7b`) with subfield factor base `x_i in F_p`, does the quotient dimension `D` remain strictly `O(1)` independent of `p` with `100.0%` exact `M_{x_i} M_{x_j} == M_{x_j} M_{x_i}` and `100.0%` `FGLM` vs `RUR` root parity on every target, and do live end-to-end `E(F_{p^3})` ECDLP solves (`100%` verified `[k_rec]G == Q`) achieve live sub-rho scaling (`alpha < 0.40 << 0.50 = alpha_rho`) against matched cold `<-1>`-rho (`W = 16`) `[pcc:unverified]`?

3. **Q3 (Core Cold Prime-Field `E(F_p)` Audit — The `D = 2 |B|` Quotient-Dimension Wall):**
   Across `28` cold prime-order `E(F_p)` curves (`12b..18b`) and `|B| in {4, 6, 8, 10, 12, 16, 20}`, does the always-zero-dimensional Semaev slice ideal `I_slice(Q, B) = <S_3(x_1, x_2, x_Q), P_B(x_1)>` exhibit `100.0%` exact quotient dimension `D == 2 |B|` (exact staircase `{x_1^i x_2^j : 0 <= i < |B|, 0 <= j < 2}`, `0` quotient collapses), `100.0%` exact `M_{x_1} M_{x_2} == M_{x_2} M_{x_1}`, `100.0%` exact Stickelberger eigenvalue containment and `FGLM` vs `Sparse-RUR` vs direct root parity, exact `FGLM` `fmul` power-law slope `~ 3.00` in `|B|` (`O(D^3)`), and exact `Sparse-RUR` `fmul` power-law slope `~ 2.00` in `|B|` (`O(D^2)`) `[pcc:unverified]`?

4. **Q4 (End-to-End Live ECDLP Benchmarks, `12b..18b`):**
   Across `28` cold prime-order `E(F_p)` curves (`12b..18b`, `100%` verified `[k_rec]G == Q`), how do `fglm_s3_slice_ic` (`O(D^3)` per target), `sparse_rur_s3_slice_ic` (`O(D^2)` per target), and `direct_s3_eval_ic` (`O(|B|)` per target) compare against matched cold `<-1>`-rho (`W = 16`, `O(1)` RAM) and live `fglm_weil_descent_fp3_control` (`D = O(1)` sub-rho) in exact field multiplications, wall-clock nanoseconds, and OLS log-log scaling exponents `[pcc:unverified]`?

5. **Q5 (Zero-Dependency Core Lean 4 `v4.34.1` Formalization):**
   Can commutative quotient-algebra multiplication-matrix theory (`mul_op a ∘ mul_op b = mul_op b ∘ mul_op a`, `mul_op (a * b) = mul_op a ∘ mul_op b`, Stickelberger's Eigenvalue Theorem `p(M_a) = M_{p(a)}`, RUR rational parameterization soundness), exact Semaev slice quotient dimension `D = 2 * B` (and `4 * B^2` for `S_4`), the `FGLM` (`16 p B^2 >= 16 p`) and `Sparse-RUR` (`8 p B >= 8 p`) prime-field `Omega(p)` walls, and the composite-extension `D = O(1)` sub-rho separation theorem be machine-checked in pure core Lean 4 `v4.34.1` with `>= 80` constructive theorems, `0 sorry`, zero external dependencies, and `< 15 s` build time `[pcc:unverified]`?

---

## 2. Experimental Design & Frozen Controls

All curve parameters, targets, regular ideals, factor bases, and walks are generated deterministically from `SEEDS.json` (`splitmix64-v1`). Zero parameters are tuned after inspecting results.

### Panel 1 — Live Positive Control A: Exact `FGLM`, Multiplication Matrices `M_{x_i}`, & Sparse Wiedemann `RUR` Engine (`100%` Root Parity)
- **Benchmark Ideals (`18` zero-dimensional regular complete-intersection systems over `p = 65521` with planted `F_p`-rational roots preserving exact regularity):**
  - `D = 4`: `m = 2`, degrees `(2, 2)` (`3` systems).
  - `D = 6`: `m = 2`, degrees `(2, 3)` (`3` systems).
  - `D = 8`: `m = 3`, degrees `(2, 2, 2)` (`3` systems).
  - `D = 9`: `m = 2`, degrees `(3, 3)` (`3` systems).
  - `D = 12`: `m = 2`, degrees `(3, 4)` (`3` systems).
  - `D = 16`: `m = 2`, degrees `(4, 4)` (`3` systems).
- **Algorithms & Checks:**
  1. Compute reduced `grevlex` Gröbner basis `G`, extract exact staircase basis `B_I`, verify `D = |B_I| == prod d_i`.
  2. Build exact `D x D` multiplication matrices `M_{x_i}` and verify `100.0%` exact `M_{x_i} M_{x_j} == M_{x_j} M_{x_i}`.
  3. Run exact `FGLM` (`grevlex -> lex`, `O(m D^3)`), exact Sparse Wiedemann `RUR` (`chi(t)` + rational parameterization `x_i = g_i(t) / chi'(t)` + Cantor–Zassenhaus), and direct `lex`-Buchberger.
  4. Verify `100.0%` exact root parity across all three solvers, `100.0%` exact Stickelberger left-eigenvector equations `v_r^T M_{x_i} == r_i v_r^T`, and measure exact `fmuls` and wall time for `RUR` vs `FGLM` vs direct `lex`-Buchberger `[pcc:unverified]`.

### Panel 2 — Live Positive Control B: Composite-Extension `F_{p^3}` Weil-Descent `D = O(1)` & Live Sub-Rho ECDLP
- **Part 2A — Structural `S_3` Quotient-Dimension Check (`F_{p^2}` and `F_{p^3}`):**
  - Expand `S_3^{sym}(e_1, e_2; x_Q)` over `F_{p^2}` (`6` primes `p in {19, 31, 61, 101, 251, 509}`): verify constant `D = 4` independent of `p`, exact `M_{e_1} M_{e_2} == M_{e_2} M_{e_1}`, and `100.0%` `FGLM == RUR` root parity.
  - Expand `S_3^{sym}(e_1, e_2, e_3)` over `F_{p^3}` (`8` primes `p in {11, 13, 19, 23, 29, 31, 37, 47}`): verify constant `D = 1` independent of `p`, exact commutativity, and `100.0%` `FGLM == RUR` root parity.
- **Part 2B — Live End-to-End `E(F_{p^3})` ECDLP (`p in {11, 13, 19, 23, 29, 31, 37, 43, 47}`, `9` curves spanning `10.4b..16.7b`):**
  - On each curve `E / F_{p^3}` with prime subgroup order `N ~ p^3` and subfield factor base `F = {P in E(F_{p^3}) : x(P) in F_p}` (`|F| ~ p/2 ~ N^{1/3}`):
  - For every random target `R_j = [a_j]G + [b_j]Q`, build the `3`-equation `F_p[e_1, e_2, e_3]` Weil-descent system for `S_4^{sym}(e_1, e_2, e_3; x(R_j)) = Res_u(S_3(x_1, x_2, u), S_3(u, x_3, x(R_j))) = 0`, compute its exact `grevlex` GB and exact staircase dimension `D = O(1)` (strictly independent of `p`), build exact `D x D` multiplication matrices `M_{e_1}, M_{e_2}, M_{e_3}` with `100%` commutativity check, run BOTH live `FGLM` and live `RUR` root extraction (verifying `100%` `FGLM == RUR` parity on every target!), split the Vieta cubic over `F_p`, collect `|F| + 4` verified curve relations, solve the linear system mod `N`, and verify `[k_rec]G == Q` (`9/9` curves!).
  - Compare live `fglm_weil_descent_fp3_control` and `rur_weil_descent_fp3_control` against matched cold `<-1>`-rho (`W = 16`, `4` targets/curve = `36` verified solves) on the exact same `E(F_{p^3})` curves to verify live sub-rho scaling (`alpha < 0.40 << 0.50 = alpha_rho`) `[pcc:unverified]`.

### Panel 3 — Core Cold Prime-Field `E(F_p)` Audit: The `D = 2 |B|` Quotient-Dimension Wall (`28` Prime-Order Curves, `12b..18b`)
- `28` cold prime-order `E(F_p)` curves (`4` per bit-length at `12, 13, 14, 15, 16, 17, 18b`, `#E(F_p) = N` prime, `N != p`).
- Sweep `|B| in {4, 6, 8, 10, 12, 16, 20}` (`28 * 7 = 196` cold Semaev slice ideals `I_slice(Q, B) = <S_3(x_1, x_2, x_Q), P_B(x_1)>` with `x_Q not in B`):
  - Verify `100.0%` (`196/196`) exact quotient dimension `D == 2 |B|` and exact staircase `{x_1^i x_2^j : 0 <= i < |B|, 0 <= j < 2}` (`0` collapses, cross-checked against `grevlex` GB on `|B| <= 8`).
  - Build exact `D x D` multiplication matrices `M_{x_1}, M_{x_2}`, verify `100.0%` (`196/196`) exact `M_{x_1} M_{x_2} == M_{x_2} M_{x_1}` and `100.0%` exact `apply_sparse == dense_matvec` parity.
  - Run exact `FGLM` (`lex(x_2 > x_1) -> lex(x_1 > x_2)`, `O(D^3)`) and exact Sparse Wiedemann `RUR` (`O(D^2)` structured matvecs + Berlekamp–Massey + Rouillier rational parameterization + Cantor–Zassenhaus) on every slice ideal.
  - Verify `100.0%` exact root parity (`FGLM == Sparse-RUR == direct S_3`), `100.0%` exact Stickelberger left-eigenvector containment (`v_r^T M_{x_i} == r_i v_r^T`, `chi_{x_2}(r_2) == 0`), and measure OLS power-law slopes of `FGLM` (`~ 3.00`) and `Sparse-RUR` (`~ 2.00`) `fmuls` vs `|B|` `[pcc:unverified]`.

### Panel 4 — End-to-End Live ECDLP Benchmarks (`28` Cold Prime-Order `E(F_p)` Curves, `12b..18b`)
- On all `28` cold prime-order `E(F_p)` curves (`4` per bit-length `12..18b`), compare five live solvers (`100%` verified `[k_rec]G == Q`):
  1. `pollard_rho_neg_w16`: matched cold `<-1>`-rho (`W = 16`, `O(1)` RAM, `4` targets/curve = `112` verified solves).
  2. `fglm_s3_slice_ic`: `I_slice(R_t, B)` with known-log cold factor base `|B| = max(6, round(0.40 * N^{1/3}))`, solving each target via exact `FGLM` (`O(D^3)`) + CZ (`28/28` verified solves).
  3. `sparse_rur_s3_slice_ic`: identical `B` and identical shift sequence `R_t`, solving each target via exact Sparse Wiedemann `RUR` (`O(D^2)`) + CZ (`28/28` verified solves).
  4. `direct_s3_eval_ic`: identical `B` and identical shift sequence `R_t`, evaluating `S_3(b, x_2, x(R_t)) = 0` directly for each `b in B` (`O(|B|)` per target, `28/28` verified solves).
  5. `fglm_weil_descent_fp3_control`: Panel 2B live `E(F_{p^3})` Weil-descent `FGLM` + `RUR` control (`9/9` verified solves, `10.4b..16.7b`, `D = O(1)` sub-rho).

---

## 3. Invalidation & Runtime Gates

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate, `0` `cargo clippy --all-targets -- -D warnings` warnings, `cargo test --release < 2 s`.
- Zero-dependency core Lean 4 `v4.34.1`, `>= 80` constructive theorems, `0 sorry`, standard axioms only, `lake build < 15 s`.
- Clean-tree `tools/benchrec.py < 20 s` (`commit_dirty: false`).
- Any `M_{x_i} M_{x_j} != M_{x_j} M_{x_i}` failure, any `FGLM` vs `RUR` vs `direct` root mismatch, any failed `[k_rec]G == Q` verification, or any Lean `sorry` / custom axiom invalidates the run `[pcc:unverified]`.
