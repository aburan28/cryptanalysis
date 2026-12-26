# Wave 99D Protocol: Valiant Algebraic Circuit (`VP` vs `VNP`), `Det` vs `Perm`, and Forward-to-Inverse `E(F_p)` Wall

- **Campaign Slug:** `PRIME-VALIANT-ALGEBRAIC-CIRCUIT-DET-PERM-FORWARD-INVERSE-EC-20261225`
- **Experiment ID:** `EXP-PVAL-001`
- **Branch:** `research/prime-valiant-circuit-det-perm-ec-20261225`
- **Date:** 2026-12-26
- **Owner:** Antigravity (Wave 99D)

## 1. Scientific Question & Motivation

Forward elliptic-curve scalar multiplication `(k, G) |-> [k]G` over a prime field `F_p` admits a compact algebraic Straight-Line Program (SLP) of depth `O(log N)` and size `O(log N)` via either double-and-add or the Brier–Joye `x`-only Montgomery ladder. In Valiant's algebraic complexity framework (`VP` vs `VNP`), the determinant `Det(A)` lies in `VP` (`O(n^3)` Gaussian elimination over `F_p`), whereas the permanent `Perm(A)` is `#P`-hard (`VNP`, Ryser `O(n 2^n)`).

This experiment rigorously tests whether **Valiant algebraic-circuit compression, Baur–Strassen Jacobian/gradient linearization, low-width matrix branching programs / determinant embeddings, or small-degree SLP inversion** yields any sub-rho (`< O(sqrt(N))`) inversion of the `O(log N)` forward `E(F_p)` circuit on cold prime-order curves.

## 2. Experimental Architecture (5 Panels)

All deterministic streams are frozen in `SEEDS.json` (`splitmix64-v1`, master seed `202612259904`) prior to implementation.

### Panel 1 — Positive Control A: Exact `VP` vs `VNP` Separation over `F_p` (`Det` vs `Perm`)
- Over the 61-bit Mersenne prime `p_mat = 2^61 - 1 = 2305843009213693951` (strictly greater than `18! = 6.40e15`, ensuring zero modular wraparound for `0/1` matrices up to `n = 18`):
  - Implement exact `F_p` Gaussian elimination `Det(A)` (`O(n^3)`) and exact Gray-code Ryser `Perm(A)` (`O(n 2^n)`) in zero-dep `#![forbid(unsafe_code)]` Rust.
  - Across `n in {2, 4, 6, 8, 10, 12, 14, 16, 18}` (highlighting both the core range `{2..14}` and full range `{2..18}`):
    1. Verify exact `Det(A) == Perm(A) mod 2` across binary matrices over `F_2` (`100%` exact parity);
    2. Verify exact `Perm(J_n) == n! mod p` vs `Det(J_n) == 0` for all `n >= 2`;
    3. Verify exact `Perm(D_n) == Det(D_n) == prod d_i mod p` for random diagonal matrices;
    4. Measure exact `fmul` and total field-op scaling: polynomial `O(n^3)` for `Det` vs exponential `O(n 2^n)` (`log2(ops)` slope `~ 1.0` in `n`) for Ryser `Perm`, crossing `> 1,000x` exact Gray-code `fmul` penalty by `n = 18` (and cross-checking non-Gray direct Ryser at `n = 14`).

### Panel 2 — Positive Control B: Exact `O(log N)` Forward `E(F_p)` SLP & `O(1)` Baur–Strassen / Möbius Inversion
- On `24` cold prime-order `E(F_p)` curves spanning `12..22b` (`4` curves each at `b in {12, 14, 16, 18, 20, 22}`):
  - Evaluate `100` random nonzero scalars `k in [1, N-1]` per curve (`2,400` total) using both affine/Jacobian double-and-add SLP and `x`-only Brier–Joye Montgomery-ladder SLP.
  - Verify `2,400/2,400` (`100%`) exact `x([k]G)` agreement and logarithmic `ops30` scaling (`OLS ~ 0.08..0.10` in `log2(N)`).
- On the same `24` primes (`100` trials each, `2,400` total):
  - Test invertible degree-`1` Möbius rational circuits `y = (a*k + b)/(c*k + d) mod p` (`ad - bc != 0`) with exact reverse-mode Baur–Strassen Jacobian `f'(k) = (ad - bc)/(c*k + d)^2` and `O(1)` algebraic inversion `k = (d*y - b)/(a - c*y) mod p`.
  - Test additive `F_p^+` circuits `y = k*g mod p` with `O(1)` inversion `k = y*g^{-1} mod p`.
  - Verify `24/24` (`2,400/2,400`) exact `100%` recovery with `OLS = 0.0000 << 0.50`.

### Panel 3A — Exact Forward-Depth-vs-Symbolic-Degree Explosion & Full-Rank Inverse Hankel/SLP Wall
- On `16` small prime-order curves `E(F_p)` (`p in [101, 509]`):
  1. Compute exact reduced division polynomials `tilde_psi_k(x)` and rational maps `x([k]P) = phi_k(x) / den_k(x)` in `F_p[x]` for `k = 1..16` (`256` curve-scalar pairs).
     - Verify `deg(phi_k) == k^2`, `deg(den_k) == k^2 - 1`, `gcd(phi_k, den_k) == 1`, and exact evaluation `phi_k(x(G)) / den_k(x(G)) == x([k]G)` (`256/256`).
     - Confirm `d` doubling steps (`k = 2^d`, `d = 0..4`) saturate exact symbolic degree `4^d` (`1, 4, 16, 64, 256`).
  2. Exhaustively interpolate `DLP_G : x([k]G) |-> k` over the `M = (N - 1)/2` distinct `x`-coordinates in `F_p` via exact Newton/Lagrange interpolation; verify `100%` exact point reconstruction and measure interpolating degree `deg(P_inv)` vs `M - 1`.
  3. Compute exact `F_p` Hankel matrix ranks (`L x L`, `L = floor(M/2)`) for both the `x`-sorted inverse map `H_inv` and the forward `x`-orbit `H_seq`, alongside a linear/Möbius positive control (Hankel rank `<= 2`).

### Panel 3B — Cold `E(F_p)` Finite-Difference Jacobian, Low-Degree SLP, & Determinant-Trace Probe Wall
- Across `28` cold prime-order curves (`12..18b`, `4` curves per bit-size `b in {12..18}`) and `28,000` cold targets (`1,000` per curve):
  1. Compute discrete Jacobian finite-difference slopes `D1(Q) = (x(Q+G) - x(Q))/x(G)`, second difference `D2(Q) = (x(Q+2G) - 2x(Q+G) + x(Q))/x(G)^2`, and secant Jacobian `lambda(Q, G) = (y(Q+G) - y(Q))/(x(Q+G) - x(Q))`. Verify linear/quadratic positive controls achieve `AUC = 1.000`.
  2. Fit exact over `F_p` degree-`d` (`d in {2, 4, 8, 16}`) univariate SLP polynomials and `2x2` (degree-`2` bivariate, `6` monomials) / `3x3` (degree-`3` bivariate, `10` monomials, spanning every `Det(A_0 + x A_1 + y A_2)`) determinant-trace predictors on training pairs `(G, [1]G..[m]G)` (`0` training residual).
  3. Evaluate all predictors on the `1,000` held-out cold targets per curve (and the `4` Panel 4 benchmark targets per curve = `112` targets): record exact solves `[k_hat]G == Q`, `MSB(k)` ROC-AUC, Miller–Madow bias-corrected mutual information `MI_bc` (`8` bins), and normal `Z`-score.

### Panel 4 — E2E Head-to-Head Benchmarks
- Across the `28` cold prime-order curves (`12..18b`, `112` cold targets, `4` per curve):
  - `W = 16` negation Pollard rho (`O(1)` RAM, exact `[k_rec]G == Q` verification, `ops30` OLS slope);
  - `O(log N)` forward `E(F_p)` SLP (double-and-add & Montgomery ladder);
  - `O(1)` Möbius / linear algebraic circuit inversion (positive control vs cold `E(F_p)`);
  - Cold SLP (`d in {2, 4, 8, 16}`) & `2x2`/`3x3` determinant-trace inversion probes.

### Panel 5 — Pure Core Lean 4 Formalization
- `lean/ValiantCircuitDetPermEcWall.lean` targeting `leanprover/lean4:v4.34.1` (zero Mathlib, zero `sorry`, zero `native_decide`, standard axioms `[propext, Quot.sound]` only, `>= 140` public constructive theorems, `lake build < 15 s`).

## 3. Verification, Hygiene, & Falsification Gates

- **Falsifier (`FALSIFIER-SUB-RHO-VALIANT-SHORTCUT`):** Triggered if ANY cold prime-order `E(F_p)` curve exhibits low inverse interpolation degree (`< 0.8 * M`), low Hankel rank (`< 0.8 * floor(M/2)`), cold circuit predictor recovery (`>= 1/112` exact solve or `|Z| >= 3.5` across `>= 3/28` curves), or any algebraic circuit inversion beating `W = 16` Pollard rho on `12..18b` curves.
- **Invalidation:** Any Panel 1 `F_2` / `J_n` / diagonal identity mismatch, any Panel 2 forward SLP or Möbius inversion mismatch, any Panel 3A division-polynomial degree/gcd/eval mismatch or interpolation mismatch, any Panel 4 unverified Pollard rho solve, any Rust clippy warning, any Lean `sorry` or non-standard axiom, or `benchrec` wall time `>= 20 s`.
- **Epistemic Hygiene:** All empirical numbers, slopes, ratios, counts, and timings carry `[pcc:unverified]`; zero `PCC-*` IDs are minted.
