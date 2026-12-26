# Protocol — Sudan & Guruswami–Sudan List Decoding Beyond Half Minimum Distance vs Prime-Field `E(F_p)` Johnson-Radius Collapse & Elliptic AG-Code Wall

Frozen before code or timing outcomes: 2026-12-25. Study `PRIME-GURUSWAMI-SUDAN-LIST-DECODING-JOHNSON-EC-WALL-20261225` (`EXP-PGRS-001`, Wave 90B).
Seed manifest: `SEEDS.json` (immutable after Commit 1). Predictions: `PREDICTIONS.md`.
Public synthetic prime-order `E(F_p)` toy curves (`8..18b`) and synthetic `F_p` Reed–Solomon / additive-group instances only; zero private keys or external targets.
All empirical findings, metrics, and pre-registered claims in this study carry `[pcc:unverified]`.

## Research Question

We investigate why **Sudan (`1997`, multiplicity `m = 1`)** and **Guruswami–Sudan (`1999`, multiplicity `m = 2`)** bivariate list decoding shatter the unique-decoding barrier `(n - k) / 2` on low-rate Reed–Solomon codes over `F_p` — recovering low-degree polynomials in polynomial time even when `62.5%..78.1%` of evaluations are arbitrarily corrupted — yet fail completely on prime-field elliptic curve discrete logarithms `E(F_p)` across both coordinate-to-scalar interpolation `P_{DLP}(x)` and `w`-split elliptic AG-code relation syndromes (`w in {2, 3}`) `[pcc:unverified]`:

1. **Q1 (Beyond-Unique RS & Noisy `F_p^+` Positive Controls):** Does exact zero-dependency `F_p` bivariate Hasse-derivative interpolation (`Q(x_i, y_i) = 0` to multiplicity `m in {1, 2}`) paired with exact Roth–Ruckenstein (`2000`) + Cantor–Zassenhaus root-factorization recover `100%` of planted low-degree polynomials strictly beyond the Berlekamp–Welch unique radius `(n - k) / 2` (`62.5%..78.1%` corruption) and `100%` of `65.6%`-corrupted `F_p^+` additive-DLP / quadratic-oracle maps in polynomial time (`OLS < 0.15 << 0.50`) `[pcc:unverified]`?
2. **Q2 (Cold `E(F_p)` Rate-`1` Johnson-Radius Collapse & Direct GS Coordinate Probe):** Does `deg(P_{DLP}) >= M - 2` (`M = (N - 1)/2`) force the rate `R = k / M -> 1` and collapse the exact Guruswami–Sudan Johnson radius `floor(M - sqrt(M * k))` identically to `0` on `16/16` exhaustive prime-order `E(F_p)` curves (`8..10b`), while live Sudan (`m = 1`) and Guruswami–Sudan (`m = 2`) probes on `28` cold prime-order `E(F_p)` curves (`12..18b`, `10` trials/curve = `280` runs) yield `0/280` generalizing low-degree list members (`AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits) `[pcc:unverified]`?
3. **Q3 (Elliptic AG-Code `w`-Split Beyond-Johnson Wall & E2E Cold Benchmark):** For `w in {2, 3}` on all `28` cold prime-order curves (`12..18b`), does Guruswami–Sudan's asymptotic `m -> infinity` Johnson radius `n - sqrt(n * (n - (w + 1)))` stay strictly below the `w`-split syndrome weight `w + 1` (`0/28` curves enter the Johnson regime), leaving `W = 16` negation-map Pollard rho (`O(sqrt(N))`, `O(1)` RAM) undefeated on all cold EC arms `[pcc:unverified]`?

## Experimental Matrix (Five Panels)

### Panel 1 — Positive Control A: Exact Sudan (`m = 1`) & Guruswami–Sudan (`m = 2`) Beyond-Unique RS List Decoding
- **Matrix:** `48` low-rate Reed–Solomon instances over `F_p` across `4` bit sizes `b in {12, 14, 16, 18}` (`2` deterministic primes per bit size x `6` `(n, k)` geometries: `(24, 2), (32, 2), (32, 3), (32, 4), (40, 3), (40, 4)`).
- **Algorithms:**
  1. Exact `F_p` weighted `(1, k - 1)`-degree bivariate interpolation matrix with Hasse derivatives `Q^{[a, b]}(x_i, y_i) = 0` for `a + b < m` (`m in {1, 2}`), selecting minimal weighted degree `D` such that `N_mon(D, k - 1) > n * m * (m + 1) / 2`, and extracting a nonzero nullspace vector `Q(x, y)` via exact `F_p` Gaussian elimination.
  2. Exact Roth–Ruckenstein (`2000`) recursive `y - f(x)` root extraction using exact Cantor–Zassenhaus univariate root finding in `F_p[y]` (`gcd(g, y^p - y)` + deterministic quadratic-residue splitting), returning all degree-`< k` polynomials `f` with `Q(x, f(x)) == 0` and agreement count `>= tau`.
  3. Exact Berlekamp–Welch (`1986`) unique decoder (`e = floor((n - k)/2)`, `N(x_i) - y_i E(x_i) = 0`, exact polynomial division `N / E`) as direct contrast.
- **Regimes per instance:**
  - Unique regime (`t = floor((n - k)/2) - 1`): verify `100.0%` (`48/48`) exact `1`-element list recovery for BW, Sudan `m = 1`, and GS `m = 2`.
  - Beyond-unique Sudan regime (`t = t_Sudan`, `59.4%..75.0%` corruption): verify Sudan `m = 1` (`48/48`) and GS `m = 2` (`48/48`) recover planted `f in L`, while BW fails (`0/48`).
  - Beyond-unique GS `m = 2` regime (`t = t_GS2`, `62.5%..78.1%` corruption, strictly exceeding Sudan `m = 1` on `32/48` instances): verify GS `m = 2` recovers `48/48` (`100.0%`) with `|L| in [1, 4]`, while BW fails `0/48`.

### Panel 2 — Positive Control B: Noisy `F_p^+` Additive DLP & Quadratic Oracle Recovery at `65.6%` Corruption
- **Matrix:** `24` primes spanning `b in {12, 14, 16, 18}` (`6` primes per bit size), `n = 32` queries with `t = 21` arbitrary corruptions (`65.625%` noise, `tau = 11` valid evaluations).
- **Oracles:**
  - `F_p^+` additive DLP (`k = 2`, `f(x) = g^{-1} x mod p`, recovering secret scalar `s = f(h)` where `h = g * s mod p`).
  - Quadratic secret polynomial map (`k = 3`, `f(x) = c_0 + c_1 x + c_2 x^2 mod p`).
- **Verification:** Live GS `m = 2` recovery rate (`24/24` on both oracles), Berlekamp–Welch failure rate (`0/24`), exact verification of recovered secrets, and OLS log-log slope of field ops vs `p` (`< 0.12 << 0.50`).

### Panel 3 — Core Cold Prime-Field `E(F_p)` Johnson-Radius Collapse & Beyond-Johnson Syndrome Audit
- **Sub-panel 3A (Rate `R -> 1` Collapse & Exhaustive `P_{DLP}` Degree Audit):**
  - Exact rate sweep `R = k / n in {0.10, 0.25, 0.50, 0.75, 0.90, 0.99}` comparing asymptotic GS Johnson error fraction `1 - sqrt(R)` against unique fraction `(1 - R)/2`.
  - Exact Newton-divided-difference Lagrange interpolation of `P_{DLP}(x) in F_p[x]` across all `M = (N - 1)/2` canonical `x`-coordinates (`y([k]G) < p/2`) on `16` exhaustive prime-order `E(F_p)` curves (`8..10b`), verifying exact interpolation on all `M` points, `deg(P_{DLP}) >= M - 2`, and exact Johnson tolerance `floor(M - sqrt(M * (deg(P_{DLP}) + 1))) == 0` (`16/16`).
- **Sub-panel 3B (Live Sudan & GS Probe on `28` Cold `E(F_p)` Curves `12..18b`):**
  - `28` cold prime-order ordinary curves `E(F_p)` (`7` curves per bit size `b in {12, 14, 16, 18}`), `10` random trials/curve (`280` runs total), `n = 32` cold `(x(Q_i), k_i)` pairs per run, testing `k in {2, 3, 4}` with exact Sudan (`m = 1`) and GS (`m = 2`).
  - Count generalizing list hits (`deg(f) < k` agreeing on `> k` points), and evaluate out-of-sample accuracy, MSB/LSB `AUC`, and Miller–Madow bias-corrected mutual information `MI_bc` across `2,000` held-out test points per curve (`56,000` pooled pairs).
- **Sub-panel 3C (Exact Elliptic AG-Code `w`-Split Beyond-Johnson Verification):**
  - On all `28` cold curves (`12..18b`) and `w in {2, 3}`, construct explicit planted `w`-split relations `P_1 + ... + P_w = Q`, build the exact Riemann–Roch `L((w + 1) O)` evaluation matrix on `D union {-Q}` (both fixed `|D| = 32` and balanced factor base `|D| = floor(sqrt(N))`), verify exact Abel–Jacobi rank drop at `m_pole = w + 1` and orthogonality breakdown at `m_pole = w + 2`, and verify exact asymptotic Johnson radius `J_GS = n_code - sqrt(n_code * (n_code - (w + 1))) < w + 1` (`0/28` curves enter the Johnson decoding regime).

### Panel 4 — End-to-End Live Benchmarks (`5` Head-to-Head Arms)
1. `gs_m2_beyond_unique_rs_control` (`48` RS instances past `(n - k)/2`, `62.5%..78.1%` corruption, OLS slope vs `p`),
2. `bw_unique_control_past_radius` (same `48` RS instances, exact failure contrast),
3. `noisy_fp_add_gs_control` (`24` primes at `65.6%` corruption, OLS slope vs `p`),
4. `cold_ec_pollard_rho_w16_neg` (`28` cold curves x `4` seeds = `112` targets, `W = 16` negation-map cycle-free Pollard rho, `100%` verified `[k]G == Q`, OLS slope vs `N`),
5. `cold_ec_gs_list_decode_probe` (`28` cold curves, `280` live Sudan/GS runs, `0/28` cold recoveries).

### Panel 5 — Core Lean 4 Formalization
Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) in `lean/GuruswamiSudanJohnsonEcWall.lean` with `>= 105` public constructive theorems covering weighted-degree interpolation dimension, bivariate vanishing & `(y - f(x)) ∣ Q(x, y)` factor divisibility, list-size bound `|L| <= deg_y(Q) <= floor(D / (k - 1))`, exact Johnson-beats-unique inequality `(n + k)^2 > 4 n k`, exact rate-`1` Johnson-radius collapse `floor(n - sqrt(n * (n - 1))) = 0`, and the elliptic AG-code `w`-split beyond-Johnson obstruction (`w = 2, 3`) `[pcc:unverified]`.

## Guardrails & Reproducibility

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`), `cargo clippy --all-targets -- -D warnings` (`0` warnings), `timeout 15 cargo test --release` (`< 2 s`), deterministic bit-identical non-timing replay check.
- Strict 3-commit protocol; `SEEDS.json` immutable after Commit 1; clean-tree `benchrec` (`commit_dirty: false`, `< 20 s` wall time); Otto `verify` + `audit --reverify` exit `0`; `otto lint-prose REPORT.md` exit `0`; `REPORT.{md,svg,pdf}` `< 64 KiB` each; `tools/prepush_research_gate.py --base origin/main` passes (`STATUS: OK`).
