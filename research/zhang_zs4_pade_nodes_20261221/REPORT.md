# Padé vs Lagrange Interpolation Node Degree of Zhang's Elliptic-Net Sphere Sums (`ZS4-PADE-NODE-DEGREE-20261221`)

## Executive summary

We executed `ZS4-PADE-NODE-DEGREE-20261221` to test the **`linear-degree-weight`** (`N_0: Theta(Y^2) -> Theta(Y)`) interpolation-node axis of K. Zhang's *Elliptic Curve Discrete Logarithms in L[1/2] Time* (December 2026 preprint), following PR #2964 (`Stage A`), PR #2970 (`constant-map`), and PR #2973 (`ZS-2`) `[pcc:unverified]`. After `ZS-2` closed `smooth-cutoffs` on uncorrelated forms, every surviving route in PR #2970 strictly below `sqrt(6) = 2.4495` (`fast-series + linear-degree-weight + tuple-pruning(Y)` at `c = 2.1213` or `c = 2.3094`) required `linear-degree-weight`: reducing the Section 7.4 interpolation node count `N_0` from `Theta(Y^2)` to `Theta(Y)` `[pcc:unverified]`.

Across all `42` `(p, rep, Y)` cells (`p in {1009, 4099, 16411}`, section-preserving `rep = 0` and generic-pencil `rep = 1`, `Y in {4, 6, 8, 12, 16, 24, 32}`), **the `<= 1.25` slope falsifier did NOT fire** (minimum measured node-count slope `1.9802`; `0` parity mismatches across `126/126` arm evaluations; positive, negative, and A/A controls all passed) `[pcc:unverified]`:

- **P1 confirmed (100% exact `t = 0` recovery parity):** Direct `E_0` elliptic-net recurrence, affine Weierstrass scalar multiplication `[v]P_0`, symbolic `F_p(t)` specialization `Num(0)/Den(0)`, multipoint Lagrange / Cauchy–Padé interpolation over smooth non-pole nodes `t_k in F_p \ {0}`, and shifted-jet Sugiyama–Padé / Berlekamp–Massey reconstruction around `t_base != 0` agree with `0` mismatches across all `42/42` cells `[pcc:unverified]`.
- **P2 confirmed (`Theta(Y^2)` single-term degree):** The normalized division polynomial `bar_W_Y(t)` of `[Y]P_t` on `E_t: y^2 = x^3 + (A_0 + t) x + (B_0 + c t)` has exact degree `floor((Y^2 - 1) / 4)` (`3, 8, 15, 35, 63, 143, 255` for `Y = 4..32`), with OLS log-log slope `2.0416` (`R^2 = 0.999933`) over `Y = 8..32` `[pcc:unverified]`. Single-term rational quotient reconstruction (`Arm C`, `v = Y`) requires `N_pade(Y) = 15..1023` (`rep = 0`, slope `2.0101`, `R^2 = 0.999996`) and `16..1024` (`rep = 1`, slope `2.0000`, `R^2 = 1.000000`) `[pcc:unverified]`.
- **P3 confirmed (no `O(Y)` collapse; un-cleared rational LCM inflates `N_pade` to `Theta(Y^3)`):**
  - **Denominator-cleared regularised sum (`Arm A`, Zhang Section 3.5 / 3.9 / Section 7 "interpolation before division"):** `S_Y^{(poly)}(t)` has exact reduced degree `(deg_num, deg_den) = (Y^2 / 2, 0)` on every cell, requiring `N_poly(Y) = N_pade_opt(Y) = Y^2 / 2 + 1` (`9, 19, 33, 73, 129, 289, 513`; slope `1.9802`, `R^2 = 0.999985`; diagonal `1:1` Padé `N_pade_bal(Y) = Y^2 = 16..1024`, slope `2.0000`) `[pcc:unverified]`. Neither symmetric sphere/ball summation nor Padé rational approximation compresses `N_0` below `Theta(Y^2)` `[pcc:unverified]`.
  - **Un-cleared rational elliptic-net sum (`Arm B`, `sum_{1 <= |v| <= Y} W_t(v+1) W_t(v-1) / W_t(v)^2`):** Pairwise-coprime primitive torsion factors `Phi_d(t)` (`1 <= d <= Y`) experience zero cancellation against the summed numerator, forcing `deg_den(Y) = 2 sum_{d=1}^Y deg(Phi_d) = 10, 34, 82, 262, 610, 2014, 4750` (`+1` on `rep = 1` from linear `Z_2(t)`) and `N_pade_opt(Y) = 23, 71, 167, 527, 1223, 4031, 9503` (`rep = 0`, slope `2.9183`, `R^2 = 0.999905`; `rep = 1` `24..9504`, slope `2.9144`, `R^2 = 0.999890`) — **cubic `Theta(Y^3)` growth** `[pcc:unverified]`. At `p = 16411` (`|V_p| = 16,375`), multipoint Cauchy–Padé over `F_p \ {0}` matches `N_pade_mp_opt = 23..9503` identically through `Y = 32`, whereas multipoint polynomial Lagrange fails to stabilize before exhausting the field on all `42/42` cells `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. These measurements refute `linear-degree-weight` on prime-field Weierstrass deformation pencils `E_t` and explain structurally why Zhang's Section 7 must clear denominators before interpolating (`Theta(Y^2)` polynomial nodes vs `Theta(Y^3)` rational Padé nodes) `[pcc:unverified]`.

![Exact Padé vs Lagrange evaluation node scaling across Y = 4..32](REPORT.svg)

## Exact degree and node-count ladder

Values below are exact across all three primes `p in {1009, 4099, 16411}` (`rep = 0` section-preserving `c = -x_0 mod p`; on `rep = 1` generic `c != -x_0 mod p`, `Arm A` is identical while `Arm B` and `Arm C` add `+1` to `deg_den` and `+1` to `N_pade_opt` from the degree-1 `2`-torsion factor `Z_2(t)`) `[pcc:unverified]`:

| `Y` | `deg(W_Y)` | Arm A `(deg_num, deg_den)` | Arm A `N_poly` / `N_pade_opt` / `N_pade_bal` | Arm C single `(deg_num, deg_den)` | Arm C `N_pade_opt` | Arm B summed `(deg_num, deg_den)` | Arm B `N_bm_opt` (`N_pade_mp_opt` @ `16411`) | Arm B `N_poly_mp` |
|---:|---:|---|---|---|---:|---|---:|---|
| 4 | 3 | `(8, 0)` | `9 / 9 / 16` | `(8, 6)` | 15 | `(12, 10)` | `23` (`23`) | exhausted |
| 6 | 8 | `(18, 0)` | `19 / 19 / 36` | `(18, 16)` | 35 | `(36, 34)` | `71` (`71`) | exhausted |
| 8 | 15 | `(32, 0)` | `33 / 33 / 64` | `(32, 30)` | 63 | `(84, 82)` | `167` (`167`) | exhausted |
| 12 | 35 | `(72, 0)` | `73 / 73 / 144` | `(72, 70)` | 143 | `(264, 262)` | `527` (`527`) | exhausted |
| 16 | 63 | `(128, 0)` | `129 / 129 / 256` | `(128, 126)` | 255 | `(612, 610)` | `1,223` (`1,223`) | exhausted |
| 24 | 143 | `(288, 0)` | `289 / 289 / 576` | `(288, 286)` | 575 | `(2016, 2014)` | `4,031` (`4,031`) | exhausted |
| 32 | 255 | `(512, 0)` | `513 / 513 / 1,024` | `(512, 510)` | 1,023 | `(4752, 4750)` | `9,503` (`9,503`) | exhausted |

At `p = 1009` (`|V_p| = 972..973`), multipoint Cauchy–Padé matches `N_bm_opt` through `Y = 12` (`527 <= 972`) before base-field node exhaustion at `Y >= 16` (`1223 > 972`); at `p = 4099` (`|V_p| = 4055..4070`), it matches through `Y = 24` (`4031 <= 4070`) before base-field exhaustion at `Y = 32` (`9503 > 4070`); at `p = 16411` (`|V_p| = 16375..16390`), multipoint Cauchy–Padé completes without exhaustion across the entire grid `Y = 4..32` `[pcc:unverified]`.

### Fitted log-log exponents (`Y in {8, 12, 16, 24, 32}`) and controls

| Observable / Arm | `rep = 0` slope (`R^2`) | `rep = 1` slope (`R^2`) | A/A gap | Preregistered band | Standing |
|---|---|---|---|---|---|
| Single division poly `deg(bar_W_Y)` | `2.0416` (`0.99993`) | `2.0416` (`0.99993`) | `0.0000` | P2 `[1.85, 2.15]` | P2 confirmed `[pcc:unverified]` |
| Arm C single quotient `N_pade_opt(Y)` | `2.0101` (`1.00000`) | `2.0000` (`1.00000`) | `0.0101` | P2 `[1.85, 2.15]` | P2 confirmed `[pcc:unverified]` |
| Arm A cleared `N_poly(Y) = N_pade_opt(Y)` | `1.9802` (`0.99999`) | `1.9802` (`0.99999`) | `0.0000` | P3 `>= 1.80` (`[1.85, 2.15]`) | P3 confirmed `[pcc:unverified]` |
| Arm A diagonal `1:1` Padé `N_pade_bal(Y)` | `2.0000` (`1.00000`) | `2.0000` (`1.00000`) | `0.0000` | `>= 1.80` | `Theta(Y^2)` `[pcc:unverified]` |
| Arm B summed rational `N_bm_opt(Y)` | `2.9183` (`0.99991`) | `2.9144` (`0.99989`) | `0.0039` | P3 `>= 1.80` (`[2.70, 3.10]`) | P3 confirmed `[pcc:unverified]` |
| Arm B multipoint `N_pade_mp_opt(Y)` (`p=16411`) | `2.9183` (`0.99991`) | `2.9144` (`0.99989`) | `0.0039` | P3 `>= 1.80` (`[2.70, 3.10]`) | P3 confirmed `[pcc:unverified]` |

Every replicate recovered `N_pade = 5` on the `(2, 2)` synthetic rational positive control (`6/6`) and produced `0` false 8-point stability plateaus on the PRNG-shuffled negative control (`6/6`), with maximum A/A slope gap `0.0101 <= 0.10`, confirming **P4** `[pcc:unverified]`.

## Otto harness (`otto_lab/`) and Lean 4 formalization (`lean/PadeDegree.lean`)

- **Otto ledger (`otto_lab/ledger.jsonl`):** `24` hash-chained entries (`otto audit --reverify` exits `0`: `chain intact, every decision re-derived`, head `sha256:c5dbc250be84ba9b8cea96d8ae4393fa2c4063bf091e87240a2cfda70fc298a6`) `[pcc:unverified]`. Hypothesis `H1` (`bdc6f7f16e16`, sub-quadratic `<= 1.25` compression on cleared regularised sphere sums) is judged **`refuted`** (`slope_ppm`: `2,010,147 -> 1,980,171`, `14,912 ppm` vs `250,000 ppm` kill line; negative A/A control `5,047 ppm <= 50,000 ppm` passed). Hypothesis `H2` (`476c1ff8270d`, common-denominator LCM cubic inflation on un-cleared rational sums) is judged **`supported`** and **`corroborated`** by a `9/9` zero-mismatch independent replay (`slope_ppm`: `2,010,147 -> 2,918,286`, `+451,777 ppm`; `n_pade_y32`: `1,023 -> 9,503`, `+8,289,345 ppm`) `[pcc:unverified]`.
- **Core Lean 4 (`lean/PadeDegree.lean`):** Zero external dependencies (`leanprover/lean4:v4.34.1`, `lake build` and `lean PadeDegree.lean` exit `0`, `0` incomplete proofs, `#print axioms` reports only standard axioms `propext, Classical.choice, Quot.sound`):
  - `crossProduct_degBound` & `poly_zero_of_degBound_vanishesModT`: proves `deg(P_1 Q_2 - P_2 Q_1) <= m + k` and that any polynomial of degree `<= n` vanishing modulo `t^{n+1}` has all coefficients zero.
  - `pade_series_cross_product_unique` & `pade_series_match_unique`: proves exact power-series `(m, k)` Padé cross-product uniqueness modulo `t^{m+k+1}` over any commutative ring.
  - `polyEval_zero_of_distinct_roots`, `cauchy_pade_multipoint_unique`, & `cauchy_pade_target_zero_unique`: proves via explicit Bézout linear division (`hornerQuot`) that two `(m, k)` rational approximants matching at `m + k + 1` pairwise-distinct nodes over an integral domain have identically zero cross-product and yield identical target value at `t = 0`.

## Scope limits

All measurements are restricted to prime-field short-Weierstrass deformation pencils `E_t` over `F_p(t)` (`p in {1009, 4099, 16411}`, `Y <= 32`), testing whether algebraic cancellation or rational Padé reconstruction lowers the Section 7 node exponent `e_node` on elliptic-net weights `[pcc:unverified]`. While this closes rational/Padé node compression on Weierstrass deformation pencils, an alternative non-elliptic-net weight construction redesigning Section 5 entirely is outside this scope. No curve security statement is made and no `PCC-*` claim is minted `[pcc:unverified]`.
