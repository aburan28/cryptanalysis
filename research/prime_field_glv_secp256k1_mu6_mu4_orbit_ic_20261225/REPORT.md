# Wave 75B Report — `PRIME-GLV-SECP256K1-MU6-MU4-ORBIT-IC-20261225` (`EXP-PGLV-001`)

- **Study ID:** `PRIME-GLV-SECP256K1-MU6-MU4-ORBIT-IC-20261225`
- **Experiment Spec:** [EXP-PGLV-001.yaml](file:///home/adamburan/work/wt-prime-glv-secp256k1-mu6-mu4-orbit-ic-20261225/research/prime_field_glv_secp256k1_mu6_mu4_orbit_ic_20261225/EXP-PGLV-001.yaml)
- **Protocol & Predictions:** [PROTOCOL.md](file:///home/adamburan/work/wt-prime-glv-secp256k1-mu6-mu4-orbit-ic-20261225/research/prime_field_glv_secp256k1_mu6_mu4_orbit_ic_20261225/PROTOCOL.md), [PREDICTIONS.md](file:///home/adamburan/work/wt-prime-glv-secp256k1-mu6-mu4-orbit-ic-20261225/research/prime_field_glv_secp256k1_mu6_mu4_orbit_ic_20261225/PREDICTIONS.md)
- **Immutable Seeds:** [SEEDS.json](file:///home/adamburan/work/wt-prime-glv-secp256k1-mu6-mu4-orbit-ic-20261225/research/prime_field_glv_secp256k1_mu6_mu4_orbit_ic_20261225/SEEDS.json)
- **Raw Measured Evidence:** [results.json](file:///home/adamburan/work/wt-prime-glv-secp256k1-mu6-mu4-orbit-ic-20261225/benchmarks/20261225-prime-glv-secp256k1-mu6-mu4-orbit-ic/results.json) (`sha256: 63a0dd0211def9f8a54797923d048ba05a49a60b06ba9d96d8459d5be3b19912`, end-to-end Rust zero-dep probe wall time `0.883 s`, clean-tree `benchrec.py` `commit_dirty: false`) `[pcc:unverified]`
- **Visual Summary:** [REPORT.svg](file:///home/adamburan/work/wt-prime-glv-secp256k1-mu6-mu4-orbit-ic-20261225/research/prime_field_glv_secp256k1_mu6_mu4_orbit_ic_20261225/REPORT.svg) (`12,464 B`), [REPORT.pdf](file:///home/adamburan/work/wt-prime-glv-secp256k1-mu6-mu4-orbit-ic-20261225/research/prime_field_glv_secp256k1_mu6_mu4_orbit_ic_20261225/REPORT.pdf) (`4,208 B`) `[pcc:unverified]`
- **Formal Verification:** [PrimeGlvOrbitObstruction.lean](file:///home/adamburan/work/wt-prime-glv-secp256k1-mu6-mu4-orbit-ic-20261225/research/prime_field_glv_secp256k1_mu6_mu4_orbit_ic_20261225/lean/PrimeGlvOrbitObstruction.lean) (`119` constructive `0-sorry` theorems, pure core Lean 4 `v4.34.1`, zero external dependencies, `lake build` `3.13 s`) `[pcc:unverified]`

## Executive Verdict

Across three live experimental panels (`60` base prime-order curves `12b..20b`, `12` extended `24b..32b` curves, `3,840` verified automorphism-orbit points, `2,880` Panel 1 Pollard rho solves, `13,312` exact 2D GLV Gauss lattice decompositions, `360` live 2D-BSGS solves, `20,000` Semaev `S_3` triples, `192` end-to-end orbit-quotient `S_3` index calculus solves with `14,876` verified `S_3 = 0` relations, and `119` constructive Lean 4 theorems), we find **complete structural confirmation that `secp256k1`-family `j = 0` (`mu_6`) and `j = 1728` (`mu_4`) complex-multiplication automorphisms yield strictly `O(1)` constant-factor reductions on uniform prime-field ECDLP and confer zero asymptotic escape from `Omega(sqrt(N))`** `[pcc:unverified]`:

1. **Panel 1 (Orbit-Quotient `W = 16` Pollard Rho):** `100%` (`3,840/3,840`) exact automorphism/orbit/invariant algebra and `100%` (`2,880/2,880`) verified `[k_rec]G == Q` solves (`O(1)` RAM, `800 B`) show `j = 0` `mu_6`-rho beats raw rho by `2.218x` (`~sqrt(6) = 2.449x`) and `mu_2`-rho by `1.898x` (`~sqrt(3) = 1.732x`) at OLS scaling exponent `alpha = 0.503 [0.470, 0.535]` (`R^2 = 0.983`), while `j = 1728` `mu_4`-rho beats raw rho by `2.049x` (`~sqrt(4) = 2.000x`) and `mu_2`-rho by `1.632x` (`~sqrt(2) = 1.414x`) at `alpha = 0.480 [0.450, 0.510]` (`R^2 = 0.984`) `[pcc:unverified]`.
2. **Panel 2 (2D GLV Gauss Lattice Decomposition & Short-Box vs Cold Uniform 2D-BSGS):** `100%` (`13,312/13,312`) exact `k == k_1 + k_2 * lambda mod N` with `max(|k_1|, |k_2|) <= sqrt(N)` confirms that **planted short-box keys** (`|k_1|, |k_2| <= ceil(N^{1/4})`) are broken at `O(N^{1/4})` (`alpha = 0.266` for `j = 0`, `0.282` for `j = 1728`, `200/200` verified, beating cold `mu_6`-rho by `25.4x` at `24b`, `85.1x` at `28b`, and `859.7x` at `32b`), whereas **cold uniform keys** fill the `Theta(sqrt(N)) x Theta(sqrt(N))` box (`mean fill 0.339 / 0.342`), forcing cold 2D-BSGS back to `alpha = 0.488` (`j = 0`) / `0.485` (`j = 1728`) with `Theta(sqrt(N))` RAM (`28.3 KiB` vs `800 B` at `20b`) and strictly more ops than `mu_6`-rho `[pcc:unverified]`.
3. **Panel 3A (Semaev `S_3` Invariant-Descent Obstruction):** For `j = 0`, `S_3(x_1, x_2, x_3)` obeys exact **diagonal** `mu_3`-covariance `S_3(beta x_1, beta x_2, beta x_3) = beta * S_3(x_1, x_2, x_3)` (`10,000/10,000` triples, since `beta^4 = beta` when `beta^3 = 1`) but violates independent `mu_3^3` orbit invariance on `9,998/10,000` (`99.98%`) triples; forming the exact `mu_3^2`-norm resultant in `u = x^3` **inflates** univariate degree `3x` from `deg_{x_3} = 2` to `deg_{u_3} = 6` (`deg_x = 18`, total `u`-degree `12`, total `x`-degree `36`, `20/20` curves exact) `[pcc:unverified]`. Symmetrically, `j = 1728` obeys exact diagonal `mu_2`-invariance `S_3(-x_1, -x_2, -x_3) = S_3(x_1, x_2, x_3)` (`10,000/10,000`), fails independent invariance on `9,998/10,000` (`99.98%`), and inflates `v = x^2` resultant degree `2x` from `2` to `4` (`deg_x = 8`, total `v`-degree `8`, total `x`-degree `16`, `20/20` curves exact) `[pcc:unverified]`.
4. **Panel 3B (Live Orbit-Quotient `S_3` Index Calculus vs Matched Orbit Pollard Rho):** Across `48` curves (`12b..18b`, `192/192` verified `[k_rec]G == Q` for unquotiented IC, orbit-quotient IC, and matched rho; `14,876/14,876` relations verified `S_3 == 0 mod p`), `mu_6`-quotienting (`|B_orb| = |B|/3`) compresses prime-field `m = 2` IC by an exact constant `2.914x` (`3.06x` at `18b`) and `mu_4`-quotienting (`|B_orb| = |B|/2`) by `1.977x` (`1.98x` at `18b`), yet both remain locked at `Omega(p^{2/3})` (`alpha_j0_mu6_ic = 0.638`, `alpha_j0_unq = 0.663`, `alpha_j1728_mu4_ic = 0.640`, `alpha_generic = 0.664`), losing strictly to matched orbit Pollard rho on **`48/48` curves** (`min ratio = 2.34x`, widening to `5.68x` for `j = 0` and `6.74x` for `j = 1728` at `18b`) and projecting a **`+42.65`-bit deficit** at `secp256k1` `256b` (`2^{127.21}` `W = 16` `mu_6`-rho vs `>= 2^{169.86}` AM-GM lower bound for idealized `m = 2` `mu_6`-IC) `[pcc:unverified]`.

---

## 1. Panel 1 — Exact `mu_6` / `mu_4` Automorphism Algebra & Orbit-Quotient `W = 16` Pollard Rho (`12b..20b`)

We generated `60` deterministic curves (`4` per rung across `12b, 14b, 16b, 18b, 20b` for each of three families):
- **`j = 0` (`y^2 = x^3 + B`, `secp256k1`-family):** `p == 1 mod 3`, cofactor `h = 1`, prime order `N == 1 mod 3`, primitive cube root `beta^3 == 1 mod p` (`beta != 1`), eigenvalue `lambda^2 + lambda + 1 == 0 mod N`, `phi(x, y) = (beta * x, y) = [lambda]P`, order-`6` orbit `{(beta^a x, +-y)}`, invariant `u = x^3` `[pcc:unverified]`.
- **`j = 1728` (`y^2 = x^3 + A x`):** `p == 1 mod 4`, quadratic non-residue `A` yielding minimal cofactor `h = 2` (`(0, 0)` is a fixed `2`-torsion point, `#E(F_p) = 2 N`, prime subgroup order `N == 1 mod 4`), `i^2 == -1 mod p`, `lambda^2 + 1 == 0 mod N`, `psi(x, y) = (-x, i * y) = [lambda]P` on `G_N = 2 E(F_p)`, order-`4` orbit `{(+-x, +-i^a y)}`, invariant `v = x^2` `[pcc:unverified]`.
- **Generic (`j not in {0, 1728}`):** `A, B != 0`, cofactor `h = 1`, prime order `N`, negation-only `mu_2` orbit `{(x, +-y)}` `[pcc:unverified]`.

All `3,840/3,840` deterministic test points (`64` per curve) passed exact automorphism equality `phi/psi(P) == [lambda]P`, exact orbit cardinality (`6`, `4`, `2`), and exact orbit-invariant constancy (`u = x^3`, `v = x^2`, `x`) `[pcc:unverified]`. Every target (`16` per curve x `60` curves x `3` walk modes = `2,880/2,880`) was solved and verified (`[k_rec]G == Q`) using `O(1)`-RAM (`800 B`) Brent cycle detection on a `W = 16` Teske mixed walk with deterministic `1/16`-gated `2`-cycle escape `[pcc:unverified]`.

| Family | Rung | Raw Rho Ops | `mu_2` Rho Ops | Orbit Rho Ops | Gain vs Raw | Gain vs `mu_2` | Orbit `fmul` | Orbit Wall (us) | RAM (B) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `j=0 (mu_6)` | `12b` | `122.2` | `92.2` | `50.7` | `2.41x` | `1.82x` | `774.6` | `35.6` | `800` |
| `j=0 (mu_6)` | `14b` | `202.2` | `163.7` | `98.7` | `2.05x` | `1.66x` | `1,507.5` | `50.1` | `800` |
| `j=0 (mu_6)` | `16b` | `469.3` | `381.7` | `203.2` | `2.31x` | `1.88x` | `3,097.8` | `77.0` | `800` |
| `j=0 (mu_6)` | `18b` | `790.0` | `755.9` | `361.5` | `2.19x` | `2.09x` | `5,514.5` | `111.9` | `800` |
| `j=0 (mu_6)` | `20b` | `1,575.3` | `1,509.8` | `789.8` | `1.99x` | `1.91x` | `12,047.2` | `180.3` | `800` |
| `j=1728 (mu_4)` | `12b` | `72.2` | `57.9` | `41.5` | `1.74x` | `1.40x` | `634.0` | `30.1` | `800` |
| `j=1728 (mu_4)` | `14b` | `151.2` | `138.1` | `81.1` | `1.87x` | `1.70x` | `1,235.6` | `46.4` | `800` |
| `j=1728 (mu_4)` | `16b` | `314.7` | `276.7` | `156.9` | `2.01x` | `1.76x` | `2,393.4` | `66.2` | `800` |
| `j=1728 (mu_4)` | `18b` | `667.5` | `474.9` | `300.6` | `2.22x` | `1.58x` | `4,585.4` | `96.2` | `800` |
| `j=1728 (mu_4)` | `20b` | `1,492.0` | `1,082.7` | `672.1` | `2.22x` | `1.61x` | `10,256.9` | `162.7` | `800` |
| `generic (mu_2)` | `12b` | `120.7` | `98.5` | `98.5` | `1.22x` | `1.00x` | `1,506.7` | `43.9` | `800` |
| `generic (mu_2)` | `14b` | `196.6` | `174.7` | `174.7` | `1.13x` | `1.00x` | `2,666.8` | `74.6` | `800` |
| `generic (mu_2)` | `16b` | `476.4` | `354.5` | `354.5` | `1.34x` | `1.00x` | `5,413.5` | `107.0` | `800` |
| `generic (mu_2)` | `18b` | `875.1` | `904.0` | `904.0` | `0.97x` | `1.00x` | `13,801.5` | `197.2` | `800` |
| `generic (mu_2)` | `20b` | `1,863.2` | `1,523.5` | `1,523.5` | `1.22x` | `1.00x` | `23,272.9` | `295.1` | `800` |

*All Panel 1 entries `[pcc:unverified]`.*

**Panel 1 OLS Exponents (`log2(ops)` vs `log2(N)`, `n = 20` curves per family):**
- `j = 0` raw rho: `0.473 [0.445, 0.502]` (`R^2 = 0.985`); `j = 0` `mu_6`-rho: `0.503 [0.470, 0.535]` (`R^2 = 0.983`); mean speedups `2.218x` vs raw and `1.898x` vs `mu_2` `[pcc:unverified]`.
- `j = 1728` raw rho: `0.526 [0.492, 0.560]` (`R^2 = 0.983`); `j = 1728` `mu_4`-rho: `0.480 [0.450, 0.510]` (`R^2 = 0.984`); mean speedups `2.049x` vs raw and `1.632x` vs `mu_2` `[pcc:unverified]`.
- `generic` `mu_2`-rho: `0.520 [0.481, 0.560]` (`R^2 = 0.977`); mean speedup `1.216x` vs raw `[pcc:unverified]`.

This confirms **P1**: CM automorphism orbits produce an exact constant-factor shift (`<= 1.29` bits vs raw, `<= 0.79` bits vs negation-rho for `mu_6`; `1.00` bit vs raw, `0.50` bit vs negation-rho for `mu_4`) while leaving the asymptotic `0.50` birthday slope untouched `[pcc:unverified]`.

---

## 2. Panel 2 — Exact `2D` GLV Gauss Lattice Decomposition & Planted Short-Box `O(N^{1/4})` vs Cold Uniform `k`

Using exact `i128` 2D Gauss-Lagrange reduction on `L = Z (N, 0) + Z (-lambda, 1)` plus `3 x 3`-neighbor Babai `L_inf` minimization, every single tested uniform scalar across `12b..32b` (`13,312 / 13,312`, `100%`) reconstructed `k == k_1 + k_2 * lambda mod N` with `max(|k_1|, |k_2|) <= sqrt(N)` `[pcc:unverified]`. Mean normalized coordinate fill `E[max(|k_1|, |k_2|) / sqrt(N)]` stayed flat at `0.339` (`j = 0`) and `0.342` (`j = 1728`) across all rungs `12b..32b`, confirming that uniform scalars densely fill the `Theta(sqrt(N)) x Theta(sqrt(N))` fundamental region of area `Theta(N)` `[pcc:unverified]`.

| Family | Rung | Gauss Exact | Fill `/sqrt(N)` | Short-Box 2D-BSGS Ops | Short-Box RAM (B) | Cold Orbit-Rho Ops | Short-Box Gain | Cold Uniform 2D-BSGS Ops | Cold 2D-BSGS RAM (B) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `j=0 (mu_6)` | `12b` | `1,024/1,024` | `0.335` | `11.4` | `256` | `41.8` | `3.7x` | `75.5` | `1,888` |
| `j=0 (mu_6)` | `14b` | `1,024/1,024` | `0.342` | `18.8` | `320` | `107.6` | `5.7x` | `127.3` | `3,776` |
| `j=0 (mu_6)` | `16b` | `1,024/1,024` | `0.338` | `25.9` | `480` | `213.4` | `8.2x` | `310.6` | `8,096` |
| `j=0 (mu_6)` | `18b` | `1,024/1,024` | `0.338` | `38.3` | `672` | `439.2` | `11.5x` | `606.8` | `14,912` |
| `j=0 (mu_6)` | `20b` | `1,024/1,024` | `0.343` | `49.7` | `960` | `785.6` | `15.8x` | `1,019.9` | `28,288` |
| `j=0 (mu_6)` | `24b` | `512/512` | `0.337` | `120.6` | `1,888` | `3,057.9` | `25.4x` | — | — |
| `j=0 (mu_6)` | `28b` | `512/512` | `0.346` | `241.5` | `3,552` | `20,560.2` | `85.1x` | — | — |
| `j=0 (mu_6)` | `32b` | `512/512` | `0.332` | `463.0` | `8,128` | `398,030.8` | `859.7x` | — | — |
| `j=1728 (mu_4)` | `12b` | `1,024/1,024` | `0.337` | `9.6` | `192` | `33.1` | `3.4x` | `46.9` | `1,248` |
| `j=1728 (mu_4)` | `14b` | `1,024/1,024` | `0.334` | `14.7` | `288` | `88.9` | `6.1x` | `112.8` | `2,592` |
| `j=1728 (mu_4)` | `16b` | `1,024/1,024` | `0.353` | `24.9` | `416` | `124.5` | `5.0x` | `199.8` | `5,792` |
| `j=1728 (mu_4)` | `18b` | `1,024/1,024` | `0.339` | `33.6` | `576` | `289.7` | `8.6x` | `397.7` | `11,360` |
| `j=1728 (mu_4)` | `20b` | `1,024/1,024` | `0.347` | `47.6` | `832` | `619.0` | `13.0x` | `720.5` | `22,144` |
| `j=1728 (mu_4)` | `24b` | `512/512` | `0.345` | `114.5` | `1,600` | `3,369.5` | `29.4x` | — | — |
| `j=1728 (mu_4)` | `28b` | `512/512` | `0.343` | `201.5` | `3,360` | `21,553.8` | `107.0x` | — | — |
| `j=1728 (mu_4)` | `32b` | `512/512` | `0.336` | `537.5` | `6,720` | `103,230.2` | `192.1x` | — | — |

*All Panel 2 entries `[pcc:unverified]` (`200/200` short-box BSGS, `200/200` short-box rho, `160/160` cold uniform BSGS verified).*

**Panel 2 OLS Exponents:**
- **Planted short-box 2D-BSGS (`12b..32b`):** `j = 0` slope `0.266 [0.254, 0.278]` (`R^2 = 0.998`), `j = 1728` slope `0.282 [0.265, 0.299]` (`R^2 = 0.996`) — clean `O(N^{1/4})` recovery beating cold `mu_6`-rho by `25.4x..859.7x` across `24b..32b` `[pcc:unverified]`.
- **Cold uniform 2D-BSGS (`12b..20b`):** `j = 0` slope `0.488 [0.408, 0.569]` (`R^2 = 0.992`), `j = 1728` slope `0.485 [0.419, 0.551]` (`R^2 = 0.995`) — matches Pollard rho in exponent `0.50` while requiring `Theta(sqrt(N))` RAM (`28.3 KiB` vs `800 B` at `20b`) and strictly more group ops (`1,019.9` vs `802.5` at `20b`) `[pcc:unverified]`.

This confirms **P2**: the `2D` GLV decomposition is an `O(N^{1/4})` weapon strictly against biased short-box scalar generation (`|k_1|, |k_2| <= N^{1/4}`), and conserves full `Theta(sqrt(N))` hardness on uniform keys `[pcc:unverified]`.

---

## 3. Panel 3A — Semaev `S_3` Invariant-Descent Audit (`u = x^3` for `j = 0`, `v = x^2` for `j = 1728`)

For `y^2 = x^3 + A x + B`, the third Semaev summation polynomial is `S_3(x_1, x_2, x_3) = (x_1 x_2 + x_2 x_3 + x_3 x_1 - A)^2 - 4(x_1 + x_2 + x_3)(x_1 x_2 x_3 + B)`:

- **`j = 0` (`A = 0`, `beta^3 = 1 mod p`):** Under the **diagonal** action `(beta x_1, beta x_2, beta x_3)`, `e_1 -> beta e_1`, `e_2 -> beta^2 e_2`, `e_3 -> e_3`, so `e_2^2 -> beta^4 e_2^2 = beta e_2^2` and `-4 e_1 (e_3 + B) -> -4 beta e_1 (e_3 + B)`, yielding exact diagonal covariance `S_3(beta x_1, beta x_2, beta x_3) = beta * S_3(x_1, x_2, x_3)` (and `S_3(beta^2 x_1, beta^2 x_2, beta^2 x_3) = beta^2 * S_3(x_1, x_2, x_3)`). Across all `20` `j = 0` curves (`10,000` random triples), diagonal covariance held on **`10,000 / 10,000` (`100%`)** triples, while independent orbit action `(beta x_1, x_2, x_3)` broke both invariance and covariance on **`9,998 / 10,000` (`99.98%`)** triples `[pcc:unverified]`. Because `S_3` does not factor through `(u_1, u_2, u_3) = (x_1^3, x_2^3, x_3^3)`, descending to orbit invariants requires taking the `mu_3^2`-norm product `R_3^{(j=0)}(u_1, u_2, u_3) = prod_{a_2, a_3 in {0,1,2}} S_3(x_1, beta^{a_2} x_2, beta^{a_3} x_3)`. Explicit `F_p[x_3]` polynomial expansion across all **`20 / 20`** `j = 0` curves verified `100%` vanishing of all non-multiple-of-3 powers of `x_3` and exact degree inflation from `(deg_{x_3} = 2, deg_tot = 4)` to **`(deg_{x_3} = 18, deg_{u_3} = 6, deg_tot(u) = 12, deg_tot(x) = 36)`** — a **`3x` algebraic degree inflation** `[pcc:unverified]`.
- **`j = 1728` (`B = 0`, `x -> -x`):** Under the diagonal action `(-x_1, -x_2, -x_3)`, `S_3(-x_1, -x_2, -x_3) = S_3(x_1, x_2, x_3)` holds identically (`10,000 / 10,000`, `100%`), while independent action `(-x_1, x_2, x_3)` fails invariance on **`9,998 / 10,000` (`99.98%`)** triples `[pcc:unverified]`. Explicit `F_p[x_3]` expansion of the `mu_2^2`-norm product `R_3^{(j=1728)}(v_1, v_2, v_3) = prod_{s_2, s_3 in {+1,-1}} S_3(x_1, s_2 x_2, s_3 x_3)` across all **`20 / 20`** `j = 1728` curves verified `100%` vanishing of all odd powers of `x_3` and exact degree inflation from `(deg_{x_3} = 2, deg_tot = 4)` to **`(deg_{x_3} = 8, deg_{v_3} = 4, deg_tot(v) = 8, deg_tot(x) = 16)`** — a **`2x` algebraic degree inflation** `[pcc:unverified]`.

This confirms **P3**: quotienting Semaev `S_3` by the CM invariants `u = x^3` or `v = x^2` yields **zero** algebraic degree reduction and strictly inflates root-finding degree (`2 -> 6` and `2 -> 4`) `[pcc:unverified]`.

---

## 4. Panel 3B — Live Orbit-Quotient `S_3` Index Calculus vs Matched Orbit Pollard Rho (`12b..18b`)

We executed live end-to-end pairwise-table `m = 2` (`S_3`) index calculus (`|B_orb| = round((18 N / c^3)^{1/3})`, pseudorandom factor-base orbit representatives, `2`-core leaf peeling, exact sparse Wiedemann `M_core^T D M_core` Berlekamp-Massey `mod N`) against matched `W = 16` canonical-orbit Pollard rho across `48` curves (`12b..18b`, `192` targets). Every single solve (`192/192` unquotiented `mu_2`-IC, `192/192` orbit-quotient IC, `192/192` matched orbit rho) recovered `[k_rec]G == Q` (`100%`), and every single collected IC relation (`14,876 / 14,876`, `100%`) satisfied exact `S_3(x_i, x_j', x_T') == 0 mod p` `[pcc:unverified]`.

| Family | Rung | FB `|B| -> |B_orb|` | Unq `mu_2`-IC Ops | Orbit IC Ops | Matched Rho Ops | IC Compression | Orbit IC / Rho | Orbit IC `la_muls` | Core Cols (Peeled) | Orbit IC RAM (B) | Orbit IC / Rho Wall (us) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `j=0 (mu_6)` | `12b` | `19.2 -> 6.5` | `471.5` | `177.2` | `54.0` | `2.66x` | `3.28x` | `3,159` | `7.8 (0.7)` | `8,952` | `51.3 / 36.6` |
| `j=0 (mu_6)` | `14b` | `29.8 -> 9.8` | `1,125.3` | `372.7` | `91.2` | `3.02x` | `4.09x` | `4,627` | `10.1 (1.7)` | `22,656` | `86.3 / 50.2` |
| `j=0 (mu_6)` | `16b` | `50.0 -> 16.8` | `3,118.4` | `1,078.5` | `256.2` | `2.89x` | `4.21x` | `7,949` | `13.8 (5.0)` | `57,144` | `215.2 / 93.9` |
| `j=0 (mu_6)` | `18b` | `75.2 -> 25.0` | `7,155.1` | `2,336.3` | `411.5` | `3.06x` | `5.68x` | `13,663` | `17.9 (9.1)` | `137,784` | `415.8 / 114.6` |
| `j=1728 (mu_4)` | `12b` | `14.5 -> 7.0` | `278.5` | `145.7` | `40.8` | `1.91x` | `3.58x` | `3,359` | `8.2 (0.8)` | `6,000` | `45.0 / 30.9` |
| `j=1728 (mu_4)` | `14b` | `23.8 -> 12.0` | `743.3` | `373.1` | `81.4` | `1.99x` | `4.58x` | `5,234` | `11.1 (2.9)` | `21,768` | `82.4 / 45.0` |
| `j=1728 (mu_4)` | `16b` | `38.5 -> 19.0` | `1,890.4` | `938.8` | `139.6` | `2.01x` | `6.73x` | `8,050` | `13.8 (7.2)` | `58,896` | `176.8 / 65.0` |
| `j=1728 (mu_4)` | `18b` | `58.5 -> 29.2` | `4,326.2` | `2,181.1` | `323.6` | `1.98x` | `6.74x` | `18,343` | `20.8 (10.5)` | `148,824` | `376.8 / 96.3` |
| `generic (mu_2)` | `12b` | `19.2 -> 19.2` | `459.4` | `459.4` | `63.6` | `1.00x` | `7.23x` | `8,757` | `14.6 (6.7)` | `26,040` | `94.0 / 37.1` |
| `generic (mu_2)` | `14b` | `30.8 -> 30.8` | `1,191.4` | `1,191.4` | `193.8` | `1.00x` | `6.15x` | `17,967` | `20.4 (12.3)` | `72,144` | `206.5 / 68.8` |
| `generic (mu_2)` | `16b` | `48.8 -> 48.8` | `2,985.2` | `2,985.2` | `399.9` | `1.00x` | `7.46x` | `41,210` | `30.9 (19.8)` | `189,984` | `472.4 / 103.3` |
| `generic (mu_2)` | `18b` | `76.8 -> 76.8` | `7,389.7` | `7,389.7` | `709.6` | `1.00x` | `10.41x` | `97,257` | `47.7 (31.1)` | `455,976` | `1,160.8 / 177.2` |

*All Panel 3B entries `[pcc:unverified]`.*

**Panel 3B OLS Exponents & `secp256k1` (`256b`) Projection:**
- **Mean IC orbit compression:** `j = 0` `mu_6`-IC achieves **`2.914x`** (`~3.00x`) over unquotiented `mu_2`-IC; `j = 1728` `mu_4`-IC achieves **`1.977x`** (`~2.00x`) `[pcc:unverified]`.
- **OLS ops exponents (`12b..18b`, `n = 16` curves per family):**
  - `j = 0`: `mu_6`-IC `0.638 [0.625, 0.651]` (`R^2 = 0.999`), unq `mu_2`-IC `0.663 [0.652, 0.674]` (`R^2 = 0.999`), matched `mu_6`-rho `0.515 [0.420, 0.610]` `[pcc:unverified]`.
  - `j = 1728`: `mu_4`-IC `0.640 [0.626, 0.654]` (`R^2 = 0.999`), unq `mu_2`-IC `0.654 [0.643, 0.665]` (`R^2 = 0.999`), matched `mu_4`-rho `0.470 [0.371, 0.570]` `[pcc:unverified]`.
  - `generic`: `mu_2`-IC `0.664 [0.651, 0.678]` (`R^2 = 0.999`), matched `mu_2`-rho `0.580 [0.483, 0.676]` `[pcc:unverified]`.
- **Head-to-head outcome:** Orbit-quotient `S_3` IC loses strictly to matched orbit Pollard rho on **`48 / 48` curves** (`min ratio = 2.336x`, widening to `5.68x` at `18b` while consuming `137.8 KiB` vs `800 B` RAM) `[pcc:unverified]`.
- **`secp256k1` (`256b`) projection:**
  - Raw Pollard rho: `2^{128.33}` ops (`O(1)` RAM) `[pcc:unverified]`.
  - `mu_2` negation rho: `2^{127.83}` ops (`O(1)` RAM) `[pcc:unverified]`.
  - `mu_6` orbit rho (`W = 16`): **`2^{127.21}` ops** (`2^{127.03}` ideal, `O(1)` RAM) `[pcc:unverified]`.
  - Idealized `m = 2` `mu_6`-orbit IC AM-GM lower bound: **`>= 2^{169.86}` ops** (`~2^{168.08}` pairwise-table entries / `2^{87.75}` B factor base), a **`+42.65`-bit deficit** against `mu_6`-rho `[pcc:unverified]`.

---

## 5. Core Lean 4 `v4.34.1` Formalization (`119` Constructive Theorems, `0 sorry`)

[PrimeGlvOrbitObstruction.lean](file:///home/adamburan/work/wt-prime-glv-secp256k1-mu6-mu4-orbit-ic-20261225/research/prime_field_glv_secp256k1_mu6_mu4_orbit_ic_20261225/lean/PrimeGlvOrbitObstruction.lean) compiles cleanly under `leanprover/lean4:v4.34.1` in `3.13 s` with zero external libraries, **`119` constructive theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, and only standard core axioms (`s3J0_no_factorization_through_cubes` and `s3J1728_no_factorization_through_squares` use literally zero axioms) `[pcc:unverified]`:

1. **Modular congruence & primitive roots (`mu_3`, `mu_6`, `mu_4`):** exact proofs of `beta^4 = beta`, `beta^6 = 1`, `beta^9 = 1`, `lambda^3 = 1`, `(-lambda)^6 = 1`, `i^4 = 1`, and `lambda^4 = 1` `[pcc:unverified]`.
2. **`j = 0` (`y^2 = x^3 + B`) `mu_6` & `j = 1728` (`y^2 = x^3 + A x`) `mu_4` curve/orbit algebra:** exact curve preservation by `phi`, `psi`, and negation; exact order `6` and `4` actions; `u = x^3` and `v = x^2` orbit invariance; `(0, 0)` universal `2`-torsion fixed point on `j = 1728` (`h >= 2`); and constructive pairwise-distinct `6`-orbit / `4`-orbit witnesses `[pcc:unverified]`.
3. **Semaev `S_3` diagonal covariance & non-factorization impossibility:** exact polynomial identity `S3J0 B (beta*x1) (beta*x2) (beta*x3) - beta * S3J0 B x1 x2 x3 = (beta^3 - 1) * (...)`, exact `S3J1728 A (-x1) (-x2) (-x3) = S3J1728 A x1 x2 x3`, constructive non-invariance witnesses over `F_7`, `F_{13}` (`B = 7`), and `F_5`, formal proof that neither `S3J0` nor `S3J1728` can factor through `(x_1^3, x_2^3, x_3^3)` or `(x_1^2, x_2^2, x_3^2)`, and exact resultant degree-inflation certificates (`2 -> 6` in `u`, `4 -> 12` total; `2 -> 4` in `v`, `4 -> 8` total) `[pcc:unverified]`.
4. **2D GLV lattice & constant-factor birthday bounds:** exact Babai lattice decomposition `k_1 + k_2 * lambda == k mod N`, determinant shear invariance, box-area covering lower bound `(2M+1)^2 >= N`, exact integer bit-savings bounds `6^5 < 2^{13}` (`< 1.3` bits vs raw) and `3^5 < 2^8` (`< 0.80` bits vs `mu_2`), and `secp256k1` birthday lower bounds `T >= 2^{126}` (`mu_6`) and `T >= 2^{127}` (`mu_4`) `[pcc:unverified]`.
5. **Exact AM-GM `Omega(p^{2/3})` orbit-IC lower bound & `>= 41`-bit `secp256k1` separation:** constructive algebraic identity `4(X + Y)^3 - 27 X Y^2 = (2X - Y)^2 (X + 4Y) >= 0` proving `144 W_orb^3 >= 27 p^2` (`mu_6`) and `64 W_orb^3 >= 27 p^2` (`mu_4`), strict separation `W_orb > T_rho` for all `p >= 2^{24}`, and certified `W_orb >= 2^{169} >= 2^{41} * T_rho` for `secp256k1` (`p >= 2^{255}`, `T_rho <= 2^{128}`) `[pcc:unverified]`.

---

## 6. Prediction Scorecard & Closure

| Prediction | Preregistered Criterion | Measured Result | Status |
|---|---|---|---|
| **P1** | `100%` algebra & rho; `mu_6` in `[2.0x, 2.9x]` / `[1.45x, 2.05x]`; `mu_4` in `[1.65x, 2.35x]` / `[1.20x, 1.65x]`; `alpha` in `[0.45, 0.55]` | `3,840/3,840` alg, `2,880/2,880` rho; `mu_6` `2.218x / 1.898x` (`0.503`); `mu_4` `2.049x / 1.632x` (`0.480`) | **CONFIRMED** `[pcc:unverified]` |
| **P2** | `100%` Gauss `<= sqrt(N)`; short-box slope `[0.21, 0.29]` beating `mu_6`-rho `>= 20x` at `28b..32b`; cold BSGS `[0.45, 0.55]` | `13,312/13,312` exact; short-box `0.266 / 0.282`, `85.1x..859.7x` at `28b..32b`; cold BSGS `0.488 / 0.485` | **CONFIRMED** `[pcc:unverified]` |
| **P3** | `100%` `S_3` diagonal covariance, `> 99%` independent non-inv, exact resultant deg `(6, 12, 36)` & `(4, 8, 16)` | `20,000/20,000` diagonal, `19,996/20,000` (`99.98%`) non-inv, `40/40` curves exact resultant degree | **CONFIRMED** `[pcc:unverified]` |
| **P4** | `100%` IC & `S_3=0`; `mu_6` `[2.2x, 3.8x]`, `mu_4` `[1.5x, 2.6x]`; `alpha_ic` in `[0.62, 0.78]`; loses `48/48`; `>= 42b` gap at `256b` | `192/192` IC, `14,876/14,876` `S_3=0`; `2.914x` / `1.977x`; `0.638 / 0.640 / 0.664`; loses `48/48`; `+42.65b` at `256b` | **CONFIRMED** `[pcc:unverified]` |
| **P5** | Pure core Lean 4 `v4.34.1` `< 15 s`, `>= 80` theorems, `0 sorry` | `119` constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, `3.13 s` | **CONFIRMED** `[pcc:unverified]` |

**Conclusion:** Study `PRIME-GLV-SECP256K1-MU6-MU4-ORBIT-IC-20261225` closes with **all 5 preregistered predictions confirmed** (`falsifier_triggered = false`; zero `PCC-*` IDs minted) `[pcc:unverified]`.
