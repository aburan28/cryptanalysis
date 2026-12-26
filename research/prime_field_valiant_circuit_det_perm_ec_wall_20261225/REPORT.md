# Wave 99D Report: Valiant Algebraic Circuits (`VP` vs `VNP`), `Det` vs `Perm`, and the Forward-to-Inverse Prime-Field `E(F_p)` Wall

- **Campaign Slug:** `PRIME-VALIANT-ALGEBRAIC-CIRCUIT-DET-PERM-FORWARD-INVERSE-EC-20261225`
- **Experiment ID:** `EXP-PVAL-001`
- **Verdict:** **`CLOSED_OBSTRUCTED_VALIANT_CIRCUIT_WALL`** (`falsifier_triggered = false`) `[pcc:unverified]`
- **Clean-Tree Benchrec:** `20261226T1431Z-prime-valiant-circuit-det-perm-ec` (`commit = 58c4e1a996`, `commit_dirty = false`, `wall_s = 0.222 s`) `[pcc:unverified]`
- **Core Lean 4 Formalization:** `lean/ValiantCircuitDetPermEcWall.lean` (`219` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `1.54 s` build on `leanprover/lean4:v4.34.1`) `[pcc:unverified]`

![Wave 99D 4-panel summary](./REPORT.svg)

## 1. Executive Summary

Forward scalar multiplication `(k, G) |-> [k]G` on a prime-order elliptic curve `E(F_p)` admits an algebraic Straight-Line Program (SLP) of depth `O(log N)` and size `O(log N)` via double-and-add or the Brier–Joye `x`-only Montgomery ladder — superficially reminiscent of `Det(A) in VP` (`O(n^3)`), whereas `Perm(A)` is `#P`-hard (`VNP`, Ryser `O(n 2^n)`). Across `5` preregistered panels, we tested whether Valiant algebraic-circuit compression, Baur–Strassen reverse-mode Jacobian linearization, low-width matrix branching programs / determinant embeddings, or low-degree SLP inversion can invert `[k]G` in sub-rho (`< O(sqrt(N))`) time on cold prime-order `E(F_p)` curves `[pcc:unverified]`.

**Core finding:** Every positive control succeeds at `100.0%`, while every cold `E(F_p)` algebraic-circuit inversion mechanism hits an exponential symbolic-degree and full-rank inverse wall (`0/112` solves across `28` cold curves `12..18b`) `[pcc:unverified]`:
1. **Panel 1 (`VP` vs `VNP` over `F_p`):** Exact Gaussian `Det(A)` scales polynomially (`log2(fmul)` vs `log2(n)` slope `2.9319`, `R^2 = 0.999911`) while Gray-code Ryser `Perm(A)` scales exponentially (`log2(fmul)` vs `n` tail slope `1.1269`, `R^2 = 0.999779`), reaching `230.50x` Gray-code `fmul` (`1,044.99x` direct Ryser ops) at `n = 14` and `2,278.34x` Gray-code `fmul` at `n = 18`, with `70/70` exact `F_2` parity, `9/9` `J_n`, `9/9` diagonal, and `7/7` direct-vs-Gray matches `[pcc:unverified]`.
2. **Panel 2 (`O(log N)` Forward `E(F_p)` SLP & `O(1)` Möbius/Linear Controls):** Across `24` prime-order curves (`12..22b`), double-and-add and Brier–Joye Montgomery-ladder SLPs agree on `2,400/2,400` (`100.0%`) targets with logarithmic `ops30` OLS slopes `0.1007` and `0.0919`, while invertible degree-`1` Möbius circuits (`2,400/2,400` Baur–Strassen AD Jacobian & algebraic inverse) and `F_p^+` additive circuits (`2,400/2,400`) invert in exact `O(1)` (`35.0` and `31.0` `ops30`, `OLS = 0.0000`) `[pcc:unverified]`.
3. **Panel 3A (Symbolic Degree Explosion & Full-Rank Inverse Hankel Wall):** Across `16` small prime-order curves (`p in [101, 443]`), `256/256` (`100.0%`) division polynomials (`k = 1..16`) satisfy `deg(phi_k) = k^2`, `deg(den_k) = k^2 - 1`, `gcd(phi_k, den_k) = 1`, and exact evaluation (`d = 0..4` doublings achieve exact degree `[1, 4, 16, 64, 256] = 4^d`). Exhaustive `F_p` inverse interpolation `DLP_G : x([k]G) |-> k` saturates **exact maximum degree `M - 1`** on `16/16` curves (`OLS = 1.0095`, `R^2 = 0.999996`), and exact Hankel matrices saturate **full rank `floor(M/2)`** on `16/16` curves for both `H_inv` and `H_seq` (`0/16` compressions vs exact rank `2` on `16/16` linear controls) `[pcc:unverified]`.
4. **Panel 3B (Cold Jacobian, SLP, & Determinant-Trace Wall):** Across `28` cold prime-order curves (`12..18b`) and `28,000` cold targets (`1,000` per curve), `9` algebraic predictors (`jacobian_d1`, `jacobian_d2`, `secant_lambda`, `slp_deg2/4/8/16`, `det2x2_trace`, `det3x3_trace`) achieve `0/112` held-out solves (`0/28` curves), overall mean ROC-AUC `0.5015`, mean Miller–Madow `MI_bc = 0.00129` bits, and pooled Stouffer `|Z| <= 1.212`, while the quadratic finite-difference positive control recovers `28/28` curves (`28,000/28,000`, `AUC = 1.000`) `[pcc:unverified]`.
5. **Panel 4 (E2E Head-to-Head):** `W = 16` cycle-free negation Pollard rho verifies `112/112` exact cold solves across `28` curves (`12..18b`) with `ops30` OLS slope `0.5026 [0.4317, 0.5735]` in `720 B` (`O(1)`) RAM, while `O(log N)` forward SLP scales at `0.1050..0.1124`, `O(1)` Möbius solves `0/112` on cold `E(F_p)`, and cold SLP/determinant probes solve `0/112` `[pcc:unverified]`.
6. **Panel 5 (Core Lean 4 Formalization):** `219` constructive theorems (`0 sorry`, `[propext, Quot.sound]` only) prove circuit depth-to-degree upper bounds (`<= 2^d`), exact Lattès doubling explosion (`4^d`), `2x2` & `3x3` `Det`/`Perm` identities (`det == perm mod 2`), `VP`/`VNP` operation separation (`2^n > n^3` for `n >= 10`), Möbius `O(1)` invertibility, inverse counting/Hankel/ABP lower bounds, and concrete `secp256k1` certification (`<= 512` forward steps vs `deg([N-1]P) > 2^510` and generic barrier `2^127 < sqrt(N) < 2^128`) `[pcc:unverified]`.

---

## 2. Panel 1: Exact `VP` vs `VNP` Separation over `F_p` (`Det` vs `Perm`)

Measured over the `61`-bit Mersenne prime `p = 2^61 - 1 = 2305843009213693951` (`> 18!`), guaranteeing zero modular wraparound for `0/1` matrices up to `n = 18` `[pcc:unverified]`.

| `n` | `Det` `fmul` | Gray Ryser `Perm` `fmul` | Gray `Perm/Det` `fmul` | Direct Ryser / `Det` ops | `F_2` parity | `J_n` & `Diag` |
|---:|---:|---:|---:|---:|---:|:---:|
| `2` | `4.0` | `3.0` | `0.75x` | `2.33x` | `10/10` | Exact |
| `4` | `24.0` | `45.0` | `1.88x` | `4.59x` | `10/10` | Exact |
| `6` | `76.0` | `315.0` | `4.14x` | `11.25x` | `10/10` | Exact |
| `8` | `176.0` | `1,785.0` | `10.14x` | `31.68x` | `10/10` | Exact |
| `10` | `340.0` | `9,207.0` | `27.08x` | `96.89x` | `10/10` | Exact |
| `12` | `584.0` | `45,045.0` | `77.13x` | `312.49x` | `10/10` | Exact |
| `14` | `924.0` | `212,979.0` | `230.50x` | `1,044.99x` | `6/6` | Exact |
| `16` | `1,376.0` | `983,025.0` | `714.41x` | — | `2/2` | Exact |
| `18` | `1,956.0` | `4,456,431.0` | `2,278.34x` | — | `2/2` | Exact |

All `70/70` binary matrices satisfy exact `Det_{F_2}(A) == Perm_{F_p}(A) mod 2`, all `9/9` all-ones matrices satisfy `Det(J_n) = 0` vs `Perm(J_n) = n! mod p`, all `9/9` diagonal matrices satisfy `Det(D_n) = Perm(D_n)`, and all `7/7` direct-vs-Gray Ryser cross-checks (`n <= 14`) match bit-for-bit `[pcc:unverified]`.

---

## 3. Panel 2: Exact `O(log N)` Forward `E(F_p)` SLP & `O(1)` Möbius / Linear Inversion

Across `24` prime-order curves (`4` each at `12, 14, 16, 18, 20, 22b`, `100` random scalars per curve = `2,400` trials) `[pcc:unverified]`:
- **Forward Double-and-Add vs Brier–Joye Montgomery-Ladder SLP:** `2,400/2,400` (`100.0%`) exact `x([k]G)` agreement; `ops30` grows logarithmically from `578.3` / `389.3` at `12b` to `1,179.6` / `743.3` at `22b`, yielding OLS slopes `0.1007 [0.0959, 0.1055]` (`R^2 = 0.9882`) for double-and-add and `0.0919 [0.0877, 0.0960]` (`R^2 = 0.9894`) for Montgomery ladder `[pcc:unverified]`.
- **Invertible Degree-`1` Möbius Circuit Control (`y = (a k + b)/(c k + d)`):** `24/24` primes (`2,400/2,400` trials) achieve `100.0%` reverse-mode Baur–Strassen Jacobian agreement `f'(k) = (a d - b c)/(c k + d)^2` and `100.0%` exact `O(1)` algebraic recovery in `35.0` `ops30` (`OLS = 0.0000`, `R^2 = 1.0000`) `[pcc:unverified]`.
- **`F_p^+` Additive Circuit Control (`y = k g mod p`):** `24/24` primes (`2,400/2,400` trials) invert in exact `O(1)` (`31.0` `ops30`, `OLS = 0.0000`, `R^2 = 1.0000`) `[pcc:unverified]`.

---

## 4. Panel 3A: Symbolic Degree Explosion (`deg([k]P) = k^2`) & Full-Rank Inverse Hankel Wall

On `16` small prime-order curves (`p in [101, 443]`, `N in [107, 479]`, distinct `x`-coordinates `M = (N - 1)/2 in [53, 239]`) `[pcc:unverified]`:
- **Formal Division Polynomials (`k = 1..16`):** `256/256` (`100.0%`) curve-scalar pairs verify exact `deg(phi_k) = k^2`, `deg(den_k) = k^2 - 1`, `gcd(phi_k, den_k) = 1`, and exact evaluation `phi_k(x(G))/den_k(x(G)) = x([k]G)`. Doubling depths `d in {0, 1, 2, 3, 4}` hit exact degrees `[1, 4, 16, 64, 256] = 4^d` on `16/16` curves, demonstrating how `O(log N)` circuit depth explodes algebraic degree to `Theta(N^2)` `[pcc:unverified]`.
- **Exhaustive Inverse Interpolation (`DLP_G : x([k]G) |-> k`):** Every single curve (`16/16`) reconstructs `100.0%` of points and saturates **exact maximum degree `M - 1`** (`interp_deg / (M - 1) = 1.0000` across all `16` curves; OLS slope of `log2(deg)` vs `log2(M)` is `1.0095 [1.0083, 1.0106]`, `R^2 = 0.999996`) `[pcc:unverified]`.
- **Exact Hankel Rank Wall (`L x L`, `L = floor(M/2)`):** Every single curve (`16/16`) achieves **exact full rank `L`** for both the `x`-sorted inverse map `H_inv` (`min rank/L = 1.0000`) and the forward `x`-orbit `H_seq` (`min rank/L = 1.0000`), giving `0/16` low-rank matrix-branching-program compressions versus exact rank `2` on `16/16` `F_p^+` linear controls `[pcc:unverified]`.

---

## 5. Panel 3B: Cold Jacobian, Low-Degree SLP, & Determinant-Trace Probe Wall

Across `28` cold prime-order curves (`12..18b`, `4` per bit-size) and `28,000` held-out cold targets (`1,000` per curve, strictly disjoint from training scalars `1..17`), all fitted circuits verified `0` training residual on `[1]G..[m]G` (`6`-dim Riemann–Roch quotient basis `{1, x, y, x^2, xy, x^3}` for `2x2` determinants and `9`-dim basis `{1, x, y, x^2, xy, x^3, x^2 y, x^4, x^3 y}` for `3x3` determinants) `[pcc:unverified]`:

| Predictor | Cold Solves (`112` targets) | Mean `MSB(k)` ROC-AUC | Mean `MI_bc` (bits) | Pooled Stouffer `Z` | Max Single-Cell `|Z|` (`28` curves) |
|:---|---:|---:|---:|---:|---:|
| Quadratic `D1` positive control | `28/28` curves (`100.0%`) | `1.00000` | — | — | — |
| `jacobian_d1` | `0/112` | `0.50324` | `0.00203` | `+0.938` | `3.732` (1/252 Bonferroni tail) |
| `jacobian_d2` | `0/112` | `0.50346` | `0.00067` | `+1.001` | `2.283` |
| `secant_lambda` | `0/112` | `0.50338` | `0.00232` | `+0.978` | `2.555` |
| `slp_deg2` | `0/112` | `0.49968` | `0.00077` | `-0.091` | `1.494` |
| `slp_deg4` | `0/112` | `0.50169` | `0.00101` | `+0.489` | `1.628` |
| `slp_deg8` | `0/112` | `0.50054` | `0.00064` | `+0.158` | `2.068` |
| `slp_deg16` | `0/112` | `0.49594` | `0.00085` | `-1.175` | `1.674` |
| `det2x2_trace` | `0/112` | `0.50165` | `0.00255` | `+0.476` | `2.166` |
| `det3x3_trace` | `0/112` | `0.50418` | `0.00076` | `+1.212` | `2.169` |

Across all `252` curve-predictor cells (`28 x 9`), `251/252` have `|Z| <= 2.555` and the single tail cell (`p = 3359`, `jacobian_d1`, `Z = +3.732`) corresponds to Bonferroni-adjusted `p = 252 * 0.00019 = 0.048`, while pooled Stouffer `|Z| <= 1.212`, overall mean `AUC = 0.50153`, mean `MI_bc = 0.00129` bits, and exact cold solves remain `0/112` (`0/28` curves) `[pcc:unverified]`.

---

## 6. Panel 4: E2E Head-to-Head Benchmarks (`12..18b`, `112` Cold Targets)

| Method | Target Class | Solves (`[pcc:unverified]`) | `ops30` OLS Slope (`log2(N)`) | `95%` CI | Peak RAM |
|:---|:---|---:|---:|:---|---:|
| `W = 16` cycle-free negation Pollard rho | Cold `E(F_p)` (`12..18b`) | `112/112` (`100.0%`) | `0.5026` | `[0.4317, 0.5735]` | `720 B` (`O(1)`) |
| Forward `E(F_p)` DAA SLP | Cold `E(F_p)` (`12..18b`) | `112/112` forward | `0.1124` | `[0.0916, 0.1332]` | `O(1)` |
| Forward `E(F_p)` Montgomery SLP | Cold `E(F_p)` (`12..18b`) | `112/112` forward | `0.1050` | `[0.0904, 0.1196]` | `O(1)` |
| `O(1)` Möbius algebraic inverse | Control `F_p` (`12..22b`) | `24/24` (`2,400/2,400`) | `0.0000` | `[0.0000, 0.0000]` | `O(1)` |
| `O(1)` Möbius cross-ratio fit | Cold `E(F_p)` (`12..18b`) | `0/112` (`0/28` curves) | — | — | `O(1)` |
| Cold SLP (`deg 2..16`) & `Det` (`2x2, 3x3`) | Cold `E(F_p)` (`12..18b`) | `0/112` (`0/28` curves) | — | — | `O(d^2)` |

At `18b`, `W = 16` Pollard rho averages `518.1` steps (`21,124.9` `ops30`), `22.98x` the `920.8` `ops30` of the forward double-and-add SLP — widening exponentially at slope `~ 0.50 - 0.10 = 0.40` per bit `[pcc:unverified]`.

---

## 7. Panel 5: Core Lean 4 Formalization (`219` Constructive Theorems)

[ValiantCircuitDetPermEcWall.lean](file:///home/adamburan/work/wt-prime-valiant-circuit-det-perm-ec-20261225/research/prime_field_valiant_circuit_det_perm_ec_wall_20261225/lean/ValiantCircuitDetPermEcWall.lean) compiles cleanly under `leanprover/lean4:v4.34.1` (zero Mathlib, `0` warnings, `0 sorry`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only across all `219/219` theorems) `[pcc:unverified]`:
- **Circuit depth vs degree (`25` theorems):** `circuit_deg_le_two_pow_depth` (`degBound c <= 2 ^ c.depth`), `iterSquare_var_tight`, and `lattesDeg_eq_four_pow` (`d` doublings reach exact degree `4^d = (2^d)^2`) `[pcc:unverified]`.
- **Division-polynomial degree explosion (`18` theorems):** `divPolyPhiDeg_double`, `divPolyPhiDeg_two_pow`, and `degree_exceeds_forward_steps` `[pcc:unverified]`.
- **`2x2` & `3x3` `Det` vs `Perm` & `VP`/`VNP` separation (`54` theorems):** `det2_mul`, `perm2_not_multiplicative`, `det2_eq_perm2_mod2`, `det3_eq_perm3_mod2`, `permOnes_gt_detOnes`, `two_pow_gt_cube` (`n^3 < 2^n` for `n >= 10`), `ryser_strictly_dominates_gauss`, `ryser_gt_200x_gauss_at_14`, and `ryser_gt_2000x_gauss_at_18` `[pcc:unverified]`.
- **Möbius `O(1)` invertibility & Baur–Strassen (`20` theorems):** `mobius_exact_inversion_identity`, `mobius_inv_den_eq_det`, `mobius_baur_strassen_jacobian_num`, `quadratic_first_diff_linear`, and `additive_circuit_mod_inv` `[pcc:unverified]`.
- **Inverse counting, Hankel rank, ABP, Cayley–Hamilton, & `secp256k1` certification (`102` theorems):** `polyCount_lt_funcCount`, `lowRankHankel_lt_funcCount`, `circuit_depth_lower_bound_from_deg`, `mat2_cayley_hamilton`, `abp_width3_det_embed_for_secp256k1`, and `secp256k1_valiant_wall_certified` (`forwardDaaSteps 256 = 512`, `2^510 < divPolyPhiDeg (secp256k1_n - 1)`, `(2^127)^2 < secp256k1_n < (2^128)^2`) `[pcc:unverified]`.

---

## 8. Conclusion & Closure

The preregistered falsifier `FALSIFIER-SUB-RHO-VALIANT-SHORTCUT` did **not** trigger (`falsifier_triggered = false`) `[pcc:unverified]`. Because `d` doubling gates of an `O(log N)` elliptic-curve SLP compose degree-`4` Lattès rational maps to reach exact irreducible degree `4^d = Theta(N^2)`, inverting `[k]G` over `F_p` saturates full univariate interpolation degree `M - 1` and full Hankel rank `floor(M/2)`, resisting Baur–Strassen Jacobian linearization, low-degree SLPs, and determinant-trace/ABP embeddings (`0/112` solves vs `112/112` `W = 16` Pollard rho) `[pcc:unverified]`. Wave 99D (`EXP-PVAL-001`) closes as **`CLOSED_OBSTRUCTED_VALIANT_CIRCUIT_WALL`** `[pcc:unverified]`.
