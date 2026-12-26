# Wave 87D Report: Prime-Field `E(F_p)` Berlekamp Frobenius Matrix `ker(Q - I)` & Cantor–Zassenhaus Factorization vs Unknown-`k` Elliptic Division-Polynomial Degree Explosion (`PRIME-BERLEKAMP-CZ-DIVPOLY-FACTORIZATION-WALL-20261225`)

- **Study ID:** `PRIME-BERLEKAMP-CZ-DIVPOLY-FACTORIZATION-WALL-20261225` (`EXP-PBCZ-001`)
- **Bench Record:** `20261226T1118Z-prime-berlekamp-cz-divpoly-wall` (`commit_dirty: false`, `wall_s: 2.194 s`, `commit: f2d66acebc`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-berlekamp-cz-divpoly-wall/results.json` (`12,070 B`, SHA-256 `2fac0b14f35a77246ac382ac8041389124dee19014a3a2b20ca9ea52cd875c00`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/BerlekampCzDivPolyWall.lean` (`leanprover/lean4:v4.34.1`, `150` public theorems, `0 sorry`, standard axioms only, `lake build` `2.140 s`) [pcc:unverified]
- **Verdict:** **CLOSED OBSTRUCTION** on cold prime-order `E(F_p)` ECDLP — exact `F_p[X]` polynomial factorization solves small-known-`k` curve division `[k]^{-1} Q` without `#E(F_p)` in `O(log p)` time, yet hits three simultaneous algebraic walls on unknown-`k` ECDLP: quadratic single-degree explosion `deg(F_k) = k^2`, cubic batching explosion `sum_{j=1}^M j^2 = M(M+1)(2M+1)/6 = Theta(M^3)`, and exact Frobenius-orbit `Q`-invariance leaking `0.000000` bits within every curve [pcc:unverified].

---

## Executive Summary

1. **Panel 1 — Positive Control A (Exact Berlekamp Frobenius Matrix `Q - I` & Cantor–Zassenhaus Parity over `F_p[X]`):**
   - Across `96` planted square-free polynomials (`deg d in {4, 8, 12, 16, 24}`, `12b..20b` primes), zero-dependency Berlekamp (`ker(Q^T - I)`) and Cantor–Zassenhaus (`DDF + EDF`) achieve **`96/96` (`100.0%`)** exact sorted irreducible-factor parity, **`96/96`** exact `dim ker(Q - I) == num_irreducible_factors`, **`96/96`** exact `v(X)^p == v(X) mod f` kernel-basis verification, and **`96/96`** exact monic product reconstruction [pcc:unverified].
   - Fixed-degree OLS scaling slopes of `log_2(fmul)` vs `log_2(p)` average **`0.0833`** for Berlekamp (`max = 0.1079 < 0.12 << 0.50`) and **`0.1088`** for Cantor–Zassenhaus (`<< 0.50`), certifying polynomial `O(log p)` complexity [pcc:unverified].
2. **Panel 2 — Positive Control B (Live `N`-Free Small-Known-`k` Curve Division `[k]^{-1} Q`):**
   - Across `28` cold prime-order `E(F_p)` curves (`12b..18b`) and `4` multipliers `k in {2, 3, 5, 7}` (`112` curve-multiplier pairs, `10` random targets each = `1,120` tests), solving `[k]P = Q` purely via `F_p`-root finding on `F_k(x) = phi_k(x) - x(Q) psi_k(x)^2` (using **zero** knowledge of `#E(F_p) = N`) achieves **`1,120/1,120` (`100.0%`)** exact unique `F_p`-rational root `x(P) == x([k^{-1} mod N]Q)` and verified `[k]P == Q` [pcc:unverified].
   - Exact polynomial degrees equal `k^2` (`4, 9, 25, 49`) on `1,120/1,120` tests, and full-cost `fmul` OLS slopes average **`0.1007`** (`0.0372` for `k = 2`, `0.0821` for `k = 3`, `0.1309` for `k = 5`, `0.1526` for `k = 7`, all `<< 0.50`) [pcc:unverified].
3. **Panel 3 — Core Cold Prime-Field `E(F_p)` Audit (`28` Curves `12b..18b`, `14,000` Cold Targets, `42,000` Factorizations):**
   - **Panel 3A (Exact Frobenius-Orbit `Q`-Invariance & Zero Key Leakage):** Across all `14,000` cold targets x `k in {2, 3, 5}` (`42,000` exact Berlekamp matrices and `DDF` degree partitions), **`42,000/42,000` (`100.0%`)** have exact `1` linear factor `(x - x([k^{-1}]Q))` with **`0`** extra `E(F_p)` or quadratic-twist roots, **`42,000/42,000`** match `DDF` count to `dim ker(Q - I)`, and **`42,000/42,000`** satisfy exact **`Tr(Q) == 1 mod p`** [pcc:unverified].
   - Because translation `T |-> x(P_0 + T)` is a Frobenius-equivariant bijection from `E[k]` onto the `k^2` roots of `F_k(x)` (`pi^m(P_0 + T) = P_0 + pi^m(T)`), `dim ker(Q - I)` and the entire irreducible degree partition are **`100.0%` constant within every curve (`84/84` `(curve, k)` pairs)**, giving exact within-curve **`AUC = 0.500000`** and **`MI_bc = 0.000000` bits** against `dlog_G(Q)` (`MSB`, `LSB`, `dlog mod 3`), while pooled Miller–Madow `MI_bc` across all `24` feature-label tests (including `Q`-varying matrix entry `Q[1][0]`) stays **`<= 0.000135` bits** (`<= 0.0002` bits) [pcc:unverified].
   - **Panel 3B (Quadratic & Cubic Degree Wall):** Direct construction for `k = 1..15` verifies `15/15` exact `deg(F_k) == k^2` (`1..225`, OLS `= 2.000000`), `15/15` exact root vanishing `F_k(x(P)) == 0`, and `15/15` exact cumulative batch degree `D_cum(M) = sum_{j=1}^M j^2 = M(M+1)(2M+1)/6` (`1..1,240`, tail `M = 4..15` OLS slope `= 2.8229`, `R^2 = 0.9999`), forcing `Omega(N^3)` degree for full-range ECDLP batching [pcc:unverified].
4. **Panel 4 — End-to-End Live Benchmarks (`28` Curves `12b..18b`, `112` Solves per Arm, `100%` Checked) [pcc:unverified]:**
   - `small_k_divpoly_cz_control` (`k = 3`, `N`-free) verifies **`112/112`** (`28/28` curves) at **`OLS = 0.0819 +/- 0.0073 << 0.50`** (`5,089` fmuls at `18b`) [pcc:unverified].
   - `pollard_rho_w16_neg` (`O(1)`-RAM Brent `<-1>` walk) verifies **`112/112`** solves at **`steps OLS = 0.4588 +/- 0.0378`** (`mean S = 1.4457`, `575.6` steps / `11,185` fmuls at `18b`), winning **`28/28`** curves against both cold competitors [pcc:unverified].
   - `berlekamp_splitting_guided_rho` verifies **`112/112`** solves with matching step slope **`0.5024 +/- 0.0541`** while paying **`264.15x`** mean Berlekamp Frobenius-matrix `fmul` overhead (`min = 81.71x > 50x` on every curve, **`430.07x`** at `18b`) [pcc:unverified].
   - `divpoly_sequential_cz_scan` verifies **`112/112`** solves with **`steps OLS = 1.0202 +/- 0.0412`**, losing **`28/28`** curves to `pollard_rho_w16_neg` by **`227.83x`** in steps and **`121.10x`** in `fmul`s at `18b` [pcc:unverified].
5. **Panel 5 — Core Lean 4 Formalization (`lean/BerlekampCzDivPolyWall.lean`):**
   - Machine-checks **`150` public theorems** (`leanprover/lean4:v4.34.1`, `0 sorry`, zero external dependencies, standard axioms only, `2.140 s` build) covering Cantor–Zassenhaus half-exponent factorization and `EDF` exponent decomposition, Frobenius linear-map & matrix `ker(Q - I)` subspace closure, constructive Bézout prime-order unique `k`-division bijection and twist exclusion, translation-orbit Frobenius equivariance, exact `6 * sum_{j=1}^M j^2 = M(M+1)(2M+1)` induction, and `k^2`/`Omega(M^3)` vs `sqrt(N)` complexity separation [pcc:unverified].

---

## 1. Panel 1: Exact Berlekamp `ker(Q - I)` & Cantor–Zassenhaus Parity (`96` Polynomials)

All values tagged `[pcc:unverified]`:

| Degree `d` | Count | Parity | `dim ker == r` | Berlekamp OLS (`+/- SE`) | CZ OLS (`+/- SE`) | Berl `12b -> 20b` fmuls | CZ `12b -> 20b` fmuls |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 20 | 20/20 | 20/20 | `0.1079 +/- 0.0413` | `0.1509 +/- 0.0914` | `1,963 -> 4,121` | `1,120 -> 2,600` |
| 8 | 20 | 20/20 | 20/20 | `0.0864 +/- 0.0238` | `0.1013 +/- 0.0511` | `7,830 -> 12,717` | `7,253 -> 10,648` |
| 12 | 20 | 20/20 | 20/20 | `0.0611 +/- 0.0195` | `0.0944 +/- 0.0574` | `21,706 -> 30,666` | `19,649 -> 31,354` |
| 16 | 20 | 20/20 | 20/20 | `0.0842 +/- 0.0123` | `0.0964 +/- 0.0193` | `29,613 -> 46,950` | `28,679 -> 49,268` |
| 24 | 16 | 16/16 | 16/16 | `0.0771 +/- 0.0191` | `0.1009 +/- 0.0151` | `95,175 -> 136,445` | `86,958 -> 150,998` |
| **Total / Mean** | **96** | **96/96** | **96/96** | **`0.0833`** | **`0.1088`** | `O(d^3 + d^2 log p)` | `O~(d^2 log p)` |

Every single kernel basis vector `v` in `ker(Q^T - I)` passed direct `v(X)^p == v(X) mod f` verification (`96/96`), and every reconstructed product equaled `f` (`96/96`) [pcc:unverified].

---

## 2. Panel 2: Live `N`-Free Small-Known-`k` Curve Division (`1,120` Tests)

Across `28` cold prime-order `E(F_p)` curves (`4` curves each at `b in {12..18}`), solving `[k]P = Q` without knowing `#E(F_p) = N` via `gcd(X^p - X, phi_k(x) - x(Q) psi_k(x)^2)` and Tonelli–Shanks lifting succeeds on every single trial [pcc:unverified]:

| Multiplier `k` | `deg(F_k) = k^2` | Checked `[k]P == Q` | Unique `F_p` Root | Full `fmul` OLS (`+/- SE`) | `R^2` | Mean fmuls `12b` | Mean fmuls `18b` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 280/280 | 280/280 | `0.0372 +/- 0.0047` | 0.7102 | `1,769.1` | `2,068.7` |
| 3 | 9 | 280/280 | 280/280 | `0.0821 +/- 0.0072` | 0.8341 | `3,513.5` | `5,089.5` |
| 5 | 25 | 280/280 | 280/280 | `0.1309 +/- 0.0098` | 0.8726 | `15,325.3` | `27,985.3` |
| 7 | 49 | 280/280 | 280/280 | `0.1526 +/- 0.0102` | 0.8963 | `48,178.9` | `95,946.0` |
| **Total / Mean** | **`k^2` exact** | **1,120/1,120** | **1,120/1,120** | **`0.1007` (`<< 0.50`)** | — | — | — |

The slight increase in finite-range OLS slope from `k = 2` (`0.0372`) to `k = 7` (`0.1526`) reflects the monomial warm-up of binary exponentiation `X^p mod F_k`: for `deg(F_7) = 49`, the first `5` squarings (`X -> X^{32}`) do not trigger modular reduction, so dense reductions grow from `6` rounds at `12b` to `12` rounds at `18b` while remaining strictly `O(log p)` asymptotically [pcc:unverified].

---

## 3. Panel 3: Cold Prime-Field `E(F_p)` Splitting-Pattern Zero Leakage & Degree Wall

### 3.1 Panel 3A: Exact Frobenius-Orbit `Q`-Invariance (`42,000` Factorizations)

All values tagged `[pcc:unverified]`:

| `k` | `deg(F_k)` | Targets | Single Linear Root | `Tr(Q) == 1` | Within-Curve `AUC` (`MSB`/`LSB`/`mod 3`) | Within-Curve `MI_bc` (bits) | Pooled `MI_bc` Max (bits) | Observed Degree Partitions Across `28` Curves |
|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 2 | 4 | 14,000 | 14,000/14,000 | 14,000/14,000 | `0.500000` | `0.000000` | `0.000135` | `1+3` (`28/28` curves, `dim = 2`) |
| 3 | 9 | 14,000 | 14,000/14,000 | 14,000/14,000 | `0.500000` | `0.000000` | `0.000000` | `1+8` (`11`), `1+2+6` (`8`), `1+4+4` (`7`), `1+2+2+2+2` (`2`) |
| 5 | 25 | 14,000 | 14,000/14,000 | 14,000/14,000 | `0.500000` | `0.000000` | `0.000042` | `1+4^6` (`7`), `1+24` (`6`), `1+12^2` (`3`), `1+4+20` (`3`), `1+2^2+4^5` (`3`), `1+3^8` (`2`), `1+2^2+10^2` (`2`), `1+6^4` (`1`), `1+8^3` (`1`) |

Two exact algebraic invariants govern every cold prime-order curve (`gcd(k, N) = 1`, `N` odd prime):
1. **Unique `F_p`-rational root and exact twist exclusion:** Every quadratic-twist point `P' in E^d(F_p)` satisfies `pi(P') = -P'`, hence `pi([k]P') = -[k]P'`, so `[k]P'` cannot equal `+-Q` for non-`2`-torsion `Q in E(F_p)`. Thus `F_k(x)` has exact `1` linear factor `(x - x([k^{-1}]Q))` and `0` extra `E(F_p)` or twist roots (`42,000/42,000`) [pcc:unverified].
2. **Exact Frobenius-orbit `Q`-invariance & `Tr(Q) == 1`:** Since `pi(P_0) = P_0` for `P_0 = [k^{-1}]Q`, the `p`-Frobenius acts on `{x(P_0 + T) : T in E[k]}` via `pi^m(x(P_0 + T)) = x(P_0 + pi^m(T))`. The orbit structure depends solely on `pi|_{E[k]} in GL_2(Z/kZ)` and carries **zero** dependence on `Q` or `dlog_G(Q)` (`84/84` `(curve, k)` pairs `100.0%` constant; `42,000/42,000` `Tr(Q) == 1 mod p`). Even the `Q`-varying Frobenius-matrix entry `Q[1][0]` remains noise-level (`MI_bc <= 0.000135` bits) [pcc:unverified].

### 3.2 Panel 3B: Exact Quadratic `deg(F_k) = k^2` & Cubic Batching `Omega(M^3)` Wall (`k = 1..15`)

All values tagged `[pcc:unverified]`:

| `k` / `M` | `1` | `2` | `3` | `5` | `7` | `10` | `12` | `15` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Exact `deg(F_k) = k^2` | 1 | 4 | 9 | 25 | 49 | 100 | 144 | 225 |
| Cumulative `D_cum(M) = sum_{j=1}^M j^2` | 1 | 5 | 14 | 55 | 140 | 385 | 650 | 1,240 |
| Closed Form `M(M+1)(2M+1)/6` | 1 | 5 | 14 | 55 | 140 | 385 | 650 | 1,240 |
| `F_k(x(P)) == 0` Checked | yes | yes | yes | yes | yes | yes | yes | yes |

All `15/15` degrees match `k^2` (`OLS = 2.000000`) and all `15/15` cumulative sums match `M(M+1)(2M+1)/6` (`M = 4..15` OLS slope `= 2.8229 +/- 0.0095`, `R^2 = 0.9999`, asymptotically `3.0000`). For unknown `k` on a `256`-bit curve (`secp256k1`, `k ~ 2^{255}`), a single `F_k` has degree `~ 2^{510}` and batching `M = 2^{255}` candidates requires cumulative degree `>= 2^{763}` versus Pollard rho's `2^{128}` steps [pcc:unverified].

---

## 4. Panel 4: End-to-End Live Benchmarks (`28` Curves `12b..18b`, `112` Solves per Arm)

All values tagged `[pcc:unverified]`:

| Bits `b` | Mean `N` | `small_k=3` fmuls (`N`-free) | `pollard_rho_w16_neg` steps / fmuls | `berlekamp_guided_rho` steps / fmuls | `divpoly_seq_scan` steps / fmuls | Berl/Rho fmuls | Scan/Rho steps | Scan/Rho fmuls |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 3,690 | `3,519` | `81.6` / `2,385` | `85.6` / `355,288` | `1,886` / `42,041` | `149.0x` | `23.1x` | `17.6x` |
| 13 | 7,317 | `3,885` | `137.2` / `3,403` | `183.3` / `878,658` | `3,752` / `64,902` | `258.2x` | `27.3x` | `19.1x` |
| 14 | 14,484 | `3,940` | `173.7` / `4,155` | `138.4` / `664,253` | `7,416` / `103,248` | `159.9x` | `42.7x` | `24.9x` |
| 15 | 27,604 | `4,107` | `282.5` / `6,162` | `208.9` / `1,032,271` | `14,950` / `180,058` | `167.5x` | `52.9x` | `29.2x` |
| 16 | 55,402 | `4,314` | `379.0` / `7,815` | `440.1` / `2,281,171` | `25,053` / `283,784` | `291.9x` | `66.1x` | `36.3x` |
| 17 | 109,836 | `4,689` | `416.6` / `8,790` | `477.8` / `2,634,493` | `66,410` / `700,997` | `299.7x` | `159.4x` | `79.8x` |
| **18** | **247,019** | **`5,089`** | **`575.6` / `11,185`** | **`776.4` / `4,810,073`** | **`131,142` / `1,354,447`** | **`430.1x`** | **`227.8x`** | **`121.1x`** |

- **Verified accuracy:** `112/112` (`100.0%`) across all four arms (`448/448` total verified recoveries) [pcc:unverified].
- **Fitted OLS exponents (`log_2` cost vs `log_2 N`):**
  - `small_k_divpoly_cz_control`: **`0.0819 +/- 0.0073`** (`<< 0.50`, known-`k` polynomial-time division) [pcc:unverified].
  - `pollard_rho_w16_neg`: **`0.4588 +/- 0.0378`** steps (`mean S = 1.4457`, `O(1)` RAM), winning **`28/28`** curves against both cold arms [pcc:unverified].
  - `berlekamp_splitting_guided_rho`: **`0.5024 +/- 0.0541`** steps (zero asymptotic gain over `pollard_rho_w16_neg`) with **`264.15x`** mean `fmul` overhead (`min = 81.71x > 50x` across all `28` curves, `430.07x` at `18b`) [pcc:unverified].
  - `divpoly_sequential_cz_scan`: **`1.0202 +/- 0.0412`** steps (`Theta(N)`), losing **`28/28`** curves to `pollard_rho_w16_neg` by **`227.83x`** in steps and **`121.10x`** in `fmul`s at `18b` [pcc:unverified].

---

## 5. Panel 5: Core Lean 4 Formalization (`lean/BerlekampCzDivPolyWall.lean`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` `2.140 s`, **`150` public theorems**, `0 sorry`, no custom `axiom`, no `native_decide`; axioms limited to `[propext, Quot.sound, Classical.choice]`) [pcc:unverified]:

| Section | Core Machine-Checked Theorems | Key Result |
|:---|:---|:---|
| 1. Cantor–Zassenhaus Algebra | `cz_diff_of_squares`, `cz_half_exp_factorization`, `cz_half_exp_dichotomy`, `cz_geomSum_identity`, `cz_edf_half_exp_decomp` | Exact `a^{2m} = 1 -> (a^m - 1)(a^m + 1) = 0` and `(p^i - 1)/2 = ((p-1)/2) * geomSum(p, i)` |
| 2. Frobenius `ker(Q - I)` | `berlekamp_ker_zero`, `berlekamp_ker_add`, `berlekamp_ker_smul`, `berlekamp_ker_iter`, `frobenius_matrix_ker_subspace_add`, `frobenius_add_mod2`, `frobenius_add_mod3` | Exact `F_p`-subspace closure of `ker(Q - I)` for any linear map and explicit `d x d` Frobenius matrix `Q` |
| 3. Unique `k`-Division & Twist Exclusion | `egcd_spec`, `coprime_mul_inv_exists`, `prime_order_k_div_unique`, `twist_scalar_preserves_minus`, `twist_preimage_excluded_from_fk` | Constructive Bézout proof of `gcd(k, N) = 1 -> forall Q, ExistsUnique P, [k]P = Q` and exact twist root exclusion |
| 4. Translation-Orbit Equivariance | `translation_orbit_equivariance`, `translation_orbit_independent_of_target`, `translation_fixed_root_unique`, `frob_trace_unique_linear_factor` | Exact proof that Frobenius orbit periods on `{P_0 + T : T in E[k]}` are `100%` independent of `Q` and `Tr(Q) = 1` |
| 5. Cubic Batching Degree | `sumSq_formula`, `sumSq_cubic_lower`, `sumSq_cubic_upper`, `divpoly_deg_fk_exact` | Exact induction proof `6 * sum_{j=1}^M j^2 = M(M+1)(2M+1)` and `3 * sumSq M >= M^3` |
| 6. `k^2` / `M^3` vs `sqrt(N)` Wall | `divpoly_deg_exceeds_N_above_sqrt`, `berlekamp_rref_deg_k_sq`, `divpoly_batch_exp_bits`, `secp256k1_deg_wall_gt_rho`, `small_k3_beats_rho_all_large` | Exact separation between small-known-`k` `O(k^4 log p)` division and unknown-`k` `Omega(N^3)` / `2^{510}` wall |

---

## 6. Reproducibility & Audit Trail

- **Preregistration Commit:** `b0d86de35a` (`PROTOCOL.md`, `PREDICTIONS.md`, immutable `SEEDS.json`, `expspec`-validated `EXP-PBCZ-001.yaml`, `experiment.yaml`).
- **Implementation & Formalization Commit:** `f2d66acebc` (zero-dep `#![forbid(unsafe_code)]` Rust crate, `0` clippy warnings, `5/5` release unit tests in `0.00 s`; `150`-theorem zero-dep Lean 4 formalization in `2.140 s`).
- **Clean-Tree Benchrec Run:** `benchmarks/records/20261226T1118Z-prime-berlekamp-cz-divpoly-wall.json` (`commit_dirty: false`, `wall_s: 2.194 s`) [pcc:unverified].
- **Otto Certificate Audit:** Verified via `otto_lab/check_wave87d.py` (`otto verify`, `otto audit --reverify`, `otto lint-prose REPORT.md` exit `0`) [pcc:unverified].
