# Protocol: Singular-Curve `t`-Homotopy Semaev Continuation (`G33-004`) and Public-Score Elliptic AG List-Decoder Cost (`G33-001`) (`HOMOTOPY-AND-AGSCORE-SEMAEV-20261221`)

- **Study ID:** `HOMOTOPY-AND-AGSCORE-SEMAEV-20261221`
- **Branch:** `research/prime-homotopy-agscore-20261221`
- **Leads Addressed:**
  - **Part A (`G33-004`):** `LEAD-ICE-homotopy-semaev` (singular-curve `p`-adic / algebraic `t`-homotopy continuation and precommitted moving-coordinate cover branch selector for prime-field Semaev `S_3`).
  - **Part B (`G33-001`):** `LEAD-ICP-public-score-list-decoder` (unknown-word public non-histogram reliability scores and full charged Guruswami–Sudan / Koetter elliptic AG list-decoder cost versus direct point-join).
- **Standing:** Public synthetic prime-order curves only (`p <= 65537`) `[pcc:unverified]`. Every empirical measurement, count, ratio, and fitted slope carries `[pcc:unverified]`. Zero `PCC-*` ledger claims are minted.

## 1. Scientific Questions

1. **Part A (`G33-004` / `LEAD-ICE-homotopy-semaev`):**
   On the cuspidal Weierstrass deformation `E_t : y^2 = x^3 + t a x + t b` from `E_0 : y^2 = x^3` (whose smooth locus carries the additive group law `u_1 +- u_2 +- u_3 = 0` under `u = x / y`, `x = u^-2`) to smooth target `E_1 : y^2 = x^3 + a x + b` over `F_p`:
   - **(i) Fixed-base and cusp-series obstructions:** Do fixed `t`-independent factor-base coordinates `x_i in V` fail `S_3(x_1, x_2, x_3; 0, 0) = 0` (and vanish identically in `t` for `0` triples whenever `a != 0`), and does the formal `F_p[[t]] / (t^K)` Newton power-series lift `x_3(t) = sum_{k >= 0} c_k t^k` exhibit full truncated degree `K - 1`, `t^p` denominator vanishing at `K > p`, and failure to converge to valid `E_1(F_p)` roots when evaluated at `t = 1`?
   - **(ii) Moving-coordinate covers and charged continuation vs direct point-join:** Does any precommitted moving-coordinate cover — either (a) an affine-interpolated moving cover `x_i(t) = u_i^-2 (1 - t) + v_i t` connecting an additive `t = 0` progression `u_i = i` to the smooth `t = 1` factor base `V` with finite-field predictor-corrector step homotopy / algebraic branch selection across all `B^2` start branches, or (b) a true global rational `t = s^2` cusp-passing section cover `S_i(s) in E_{s^2}(F_p(s))` — produce valid novel `m = 3` target relations on `E_1(F_p)` at fewer charged `F_p` operations per relation than direct `E_1(F_p)` Meet-in-the-Middle (MITM) point-join?

2. **Part B (`G33-001` / `LEAD-ICP-public-score-list-decoder`):**
   On the Cheng / Zhang–Liu elliptic AG evaluation code over Riemann–Roch spaces `L(k O)` (`k = 3` monic `L(4 O - (-R))` direct `m = 3` code with received word `w_i = -x(P_i)^2` on the signed factor base `P = {+-P_1, ..., +-P_n}` of size `N = 2 n`, plus the `k = 2` `1`-parameter line subcode `f_u(P) = (y(P) + y_{R'}) - u (x(P) - x_{R'})` of size `p`), can any compact public target-dependent non-histogram reliability score `W(P_i, R)` — tested across:
   - **Score 1 (`quad_char_semaev`):** quadratic-character Semaev-discriminant and coset alignment score on `R - P_i` against `V`,
   - **Score 2 (`weierstrass_proximity`):** low-degree rational / Weierstrass abscissa-proximity weight on `x(R - P_i)` relative to `V`,
   - **Score 3 (`uniform_gs`):** uniform Guruswami–Sudan multiplicity baseline,
   - **Control (`oracle_posterior`):** positive control assigning high multiplicity to the planted `m = 3` relation support —
   achieve both positive strict-score relation yield and lower total charged `F_p` operations per valid relation (Koetter/linear-algebra bivariate interpolation + message-space resultant/GCD/Cantor–Zassenhaus root extraction + signed-point source verification) than direct `E(F_p)` point-sum join?

## 2. Exact Field-Operation Accounting Model

All arms in Part A and Part B call the same instrumented `FpCounter` over `F_p`:
- `add`, `sub`, `neg`: `1` `F_p` op each.
- `mul`, `sqr`: `1` `F_p` op each.
- `inv`: exact binary-exponentiation `x^(p - 2) mod p` multiplication/squaring count; Montgomery batch inversion of `m` nonzero elements charges `3 (m - 1)` multiplications plus `1` single `inv`.
- `legendre` and `sqrt` (Euler criterion and Tonelli–Shanks / `p = 3 mod 4` exponentiation): exact internal `mul`/`sqr`/`add` counts accumulated in `FpCounter`.
- Hash / bitmap abscissa table lookups in `F_p` are `O(1)` table probes while every curve addition, doubling, polynomial operation, Gaussian elimination pivot/row operation, Sylvester resultant, polynomial `gcd(R(u), u^p - u)`, Cantor–Zassenhaus split, and curve relation check is charged in full.

## 3. Experimental Panels and Arms

### Part A Panel (`G33-004`)
- **Primes:** Calibration `p in {101, 151}`; Held-out `p in {1009, 16411, 65537}`.
- **Factor-base sizes:** `B = |V| in {8, 16, 24, 32}` (`20` `(p, B)` cells, `16` deterministic coordinate-only targets `R_t` per cell = `320` target evaluations per arm, plus `320` A/A replicate evaluations on an independent seeded curve/target stream) `[pcc:unverified]`.
- **Arms:**
  1. `A0_direct_join`: MITM direct point-join on `E_1(F_p)` (`2 B` target shifts `R +- P_k` into an abscissa lookup table, `C(B, 2)` shared-chord pair additions/subtractions `P_i +- P_j` + `B` doublings `2 P_i` batched via Montgomery inversion, and exact signed relation verification `+-P_{i_1} +- P_{i_2} +- P_{i_3} = R`).
  2. `A1_fixed_newton_series`: Fixed-base check of all `E_1` homogeneous `S_3` triples at `t = 0` and identically in `t`, plus `F_p[[t]] / (t^K)` Newton power-series lifting of `S_3(x_1, x_2, x_3(t); t a, t b) = 0` at `K in {8, 16, 32, 64}` across `B^2` factor-base pairs (and `K = p + 1` on `p in {101, 151}` to test `t^p` denominator vanishing), evaluating both `S_3 mod t^K == 0` and endpoint specialization `x_3(1) = sum_{k=0}^{K-1} c_k mod p` on `E_1`.
  3. `A2_moving_interp_homotopy`: Precommitted affine moving-coordinate cover `x_i(t) = i^-2 (1 - t) + v_i t` (`i = 1..B`) starting from exact additive `G_a` progression `u_i = i` at `t = 0` and ending at `x_i(1) = v_i in V`, with discrete finite-field predictor-corrector step homotopy (`M in {1, 4}` steps in `F_p`) and quadratic branch selection across all `B^2` start branches for each target `R` (via moving target cover `x_R(t)`).
  4. `A3_moving_rational_s2`: Exact rank-2 global rational section cover on `E_{s^2} : y^2 = x^3 + s^2 (a x + b)` generated by cusp-passing sections `Q_0(s) = (0, beta s)` and `Q_1(s) = (x_1 s + (a^2 / b) s^2, beta s - (3 a x_1 / (2 beta)) s^2 - (a^3 / beta^3) s^3)` (`x_1^2 = -4 a`, `beta^2 = b`). Verifies `100%` noncancelling endpoint specialization of planted section relations at `s = 1` (positive control), records exact rational polynomial degree `deg_s`, measures novel coordinate-only target relation yield outside the pre-known section span, and charges polynomial continuation/evaluation ops.

### Part B Panel (`G33-001`)
- **Primes:** Calibration `p = 101` (including the exact prime-order `r = 107` curve calibration of the `100` nonzero line slopes in `L(3 O - (-R))`) plus fresh held-out prime-order curves at `p in {257, 1009, 4099}`.
- **Factor-base sizes:** `n = |V| in {12, 16, 24, 32}` (`N = 2 n` signed evaluation points; `16` `(p, n)` cells, `12` held-out coordinate-only targets `R_t` per cell = `192` evaluations per arm, plus `192` A/A replicate evaluations and `4` planted `oracle_posterior` positive controls per cell = `64` positive-control decodes) `[pcc:unverified]`.
- **Arms:**
  1. `B0_direct_join`: Direct `E(F_p)` MITM point-sum join baseline on the same `(E, V, R_t)` instances.
  2. `B1_quad_char_semaev`: Public quadratic-character Semaev-discriminant reliability score `W_1(P_i, R)` driving weighted Koetter / linear-algebra bivariate interpolation `Q(P, Y) = sum_{j=0}^l Q_j(P) Y^j` (`Q_j in L((D_w - 3 j) O)` via local-uniformizer Hasse derivatives), tested in both concentrated top-support mode (`l = 3`, `D_w = 11`) and full-base weighted mode, plus the `1`-parameter line subcode root-list census (`l >= p` ideal-member regime).
  3. `B2_weierstrass_proximity`: Public low-degree rational / Weierstrass abscissa-proximity reliability score `W_2(P_i, R)` driving the same full charged interpolation + resultant/GCD/Cantor–Zassenhaus root extraction + source verification pipeline.
  4. `B3_uniform_gs`: Uniform Guruswami–Sudan multiplicity baseline `m_i = 1` across `P` (`m_{-R} = 2`), charging full interpolation + root extraction + verification and verifying the Johnson/Singleton strict-score gap `m_{-R} + 3 m_i <= D_w` for `n >= 12`.
  5. `B4_oracle_posterior` (positive control): Planted-support oracle assigning `m_i = 3` on the `3` true signed relation points and `m_{-R} = 3` (`24` Hasse-derivative equations, `D_w = 11`, `l = 3`, `dim Q = 26`, strict score `12 > 11`), required to recover `100%` of planted `m = 3` relations via pure interpolation and algebraic root extraction.

## 4. Controls and Pre-Registered Falsifier

- **Positive controls:** (Part A) `A3_moving_rational_s2` planted section-sum relations survive specialization at `s = 1` with `100%` validity; `A1` formal Newton series satisfies `S_3 == 0 (mod t^K)` on `100%` of QR-admissible non-degenerate pairs. (Part B) `B4_oracle_posterior` recovers `100%` (`64/64`) of planted `m = 3` relations across `p in {101, 257, 1009, 4099}`.
- **Negative / obstruction controls:** `A1` `t`-invariant fixed-triple count is `0` whenever `a != 0`; `B3_uniform_gs` achieves `0` strict-score (`Score > D_w`) `m = 3` relations across all `n in {12, 16, 24, 32}`.
- **A/A controls:** Independent seeded replicate stream (`stream 1` vs `stream 0`) for `A0_direct_join` and `B0_direct_join` ops per target cell.
- **Pre-registered Falsifier:** Either a precommitted moving-coordinate `t`-homotopy cover achieves valid endpoint `E_1(F_p)` target relations at **fewer** charged `F_p` operations per relation than direct point-join across `p = 1009..65537`, OR any public non-oracle AG reliability score achieves both positive strict-score relation yield AND lower total charged `F_p` ops/relation (interpolation + root extraction + verification) than direct point-join on held-out primes `p >= 257`.

## 5. Core Lean 4 Obligation (`lean/HomotopyAgScore.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, no Mathlib, `0 sorry`, standard axioms only) `[pcc:unverified]`:
1. **Singular-limit `t = 0` Semaev `S_3` and cuspidal `G_a` correspondence:** Formalize over any commutative ring `R` that `S_3(x_1, x_2, x_3; 0, 0) = (x_1 x_2 + x_1 x_3 + x_2 x_3)^2 - 4 x_1 x_2 x_3 (x_1 + x_2 + x_3)`, establish the cleared cuspidal identity `(u_1 u_2 u_3)^4 * S_3(x_1, x_2, x_3; 0, 0) = (u_1 + u_2 + u_3)(u_1 + u_2 - u_3)(u_1 - u_2 + u_3)(u_1 - u_2 - u_3)` whenever `x_i * u_i^2 = 1`, and deduce that `u_1 + u_2 + u_3 = 0` implies `S_3(x_1, x_2, x_3; 0, 0) = 0` when `u_1 u_2 u_3` is invertible (plus the `t = s^2` cusp-passing polynomial section identity on `E_{s^2}`) `[pcc:unverified]`.
2. **Guruswami–Sudan weighted-degree root-count and list-inspection bound:** Formalize polynomial root-factor multiplicity / degree contribution (`deg_Y Q <= l` with `k` distinct linear factors `Y - f_i` dividing `Q` implies `k <= l`, each factor contributing `>= 1` to `deg_Y`), the strict score threshold (`score > D_w` forces evaluation vanishing, while `N >= 5` prevents uniform `m_{-R} + 3 mu > D_w` under `D_w^2 >= 3 m_{-R}^2 + 3 N mu^2`), and the list-inspection lower bound (`|M_{pass}| <= |Roots(Q)| <= l`, so whenever `|M_{pass}|` candidate words pass the strict score condition, root extraction must inspect at least `|M_{pass}|` roots including all passing non-relation words) `[pcc:unverified]`.
