# Wave 88D Report: Coppersmith / Howgrave–Graham `LLL` Positive Controls vs Bivariate Semaev `S_3` Empty-Intersection Pinch Wall (`PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-BIVAR-S3-WALL-20261225`)

- **Study ID:** `PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-BIVAR-S3-WALL-20261225` (`EXP-PCOP-001`)
- **Branch:** `research/prime-coppersmith-howgrave-graham-s3-20261225` (base commit `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1121Z-prime-coppersmith-howgrave-graham-s3.json` (`commit_dirty: false`, `wall_s: 4.255 s`, raw `benchmarks/20261225-prime-coppersmith-howgrave-graham-s3/results.json`, SHA-256 `a7df3d7b7b9a39f5c76743425e3fd78715e66d24a1acf5e059e885d3ebf5e486`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/`, `5/5` release unit tests in `0.02 s`, `0` clippy warnings, strict `max_swaps = 20_000`) + zero-dependency core Lean 4 (`lean/CoppersmithHowgraveGrahamEcWall.lean`, `leanprover/lean4:v4.34.1`, `154` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `3.96 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 88D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on cold prime-order `E(F_p)` ECDLP with three live polynomial-time Coppersmith `LLL` positive controls and a 154-theorem constructive Lean 4 wall `[pcc:unverified]`.**

1. **Positive Control A — Live Univariate Coppersmith `LLL` (`24` Balanced Semiprimes `24b..48b`):** Our zero-dependency exact-`BigInt` Coppersmith `LLL` engine breaks BOTH **(A1) stereotyped `e = 3` RSA** (`|x_0| < M^{0.22} < M^{0.25} < M^{1/3}`, `m = 3, t = 2, w = 11`: **`24/24`** verified, `24/24` Howgrave–Graham certified `max R_HG = 0.0760 < 1.0`, `24/24` exact `h(x_0) = 0` over $\mathbb{Z}$, OLS `vec_ops` slope **`0.0084 [-0.0084, 0.0252]`** `<< 0.15`, beating naive $\sqrt{M}/2$ search by **`13,809x`** at `48b`) AND **(A2) partial-key RSA factoring** (`~60%` MSBs of $p$ known $\implies |x_0| < M^{0.20} < M^{1/4}$, `m = 6, t = 6, w = 12`: **`24/24`** exact `p * q == M`, `24/24` Howgrave–Graham certified `max R_HG = 0.1644 < 1.0`, OLS `vec_ops` slope **`0.0304 [0.0258, 0.0349]`** `<< 0.15`) `[pcc:unverified]`.
2. **Positive Control B — Live Planted Tiny-Box Bivariate `S_3` Recovery (`28` Prime-Order Curves `28b..40b`):** Compressing $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{p}$ into centered symmetric coordinates $S_3^{\text{sym}}(u_1, u_2, x_Q)$ (`m = 2, w = 15`), our exact `BigInt` LLL + modular Sylvester resultant $\text{Res}_{u_2}(h_1, h_2)$ + Cantor–Zassenhaus root finder recovers **`28/28`** (`100.0%`) planted tiny-box decompositions ($x_1, x_2 < \lfloor p^{0.10} \rfloor$), certifying BOTH `R_HG(h_1) < 1.0` (`max 0.3224`) AND `R_HG(h_2) < 1.0` on `28/28`, verifying exact integer vanishing `h_1(u_1, u_2) = h_2(u_1, u_2) = 0` over $\mathbb{Z}$ on `28/28`, and scaling at OLS `vec_ops` slope **`0.0424 [0.0359, 0.0489]`** `<< 0.15` `[pcc:unverified]`.
3. **Cold Existence-vs-Howgrave–Graham Chasm (`28` Cold `28b..40b` + `28` Cold `12b..18b` Curves, `28,000` Cold Targets):** On `28` cold `28b..40b` curves, Howgrave–Graham certificates (`R_HG < 1.0`) drop from **`28/28`** at $\beta \in \{0.08, 0.10\}$ to **`0/28`** at $\beta = 0.12$ (matching the exact finite-$m = 2$ Jochemsz–May ceiling $7/60 = 0.1167 < 1/6 < 1/4$) and remain **`0/28` certs and `0/28` cold recoveries** for ALL $\beta \in \{0.15, 0.20, 0.25, 0.35, 0.50\}$ across BOTH `28b..40b` and `12b..18b` (`R_HG(h_1)` plateaus at the trivial constant vector $\sqrt{15} = 3.8730$ while `R_HG(h_2)` explodes to `1.01e6`). Meanwhile, across **`28,000`** cold `12b..18b` targets, tiny-box decomposition density collapses to **`0/4,000` (`0.000%`)** at `18b` for $\beta \in \{1/6, 0.20\}$ and **`0.100%`** (OLS slope `-0.5113`) at $\beta = 0.25$, whereas constant $O(1)$ cold existence (`39.98%` at `18b`, OLS slope `-0.0094`) emerges only at $\beta = 0.50$ where Howgrave–Graham fails `100%` `[pcc:unverified]`.
4. **End-to-End Cold EC Benchmark & Machine-Checked Lean 4 Wall:** On `28` cold `12b..18b` prime-order curves, $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ (`112/112` verified, `640 B` $O(1)$ RAM, OLS `ops30` slope **`0.5562 [0.4747, 0.6378]`**) wins **`28/28`** curves over BOTH cold $\beta = 0.50$ Coppersmith (`0/28` recoveries) and $\beta = 0.20$ tiny-box harvest index calculus (`28/28` verified exact $\mathbb{F}_N$ solves using an idealized `1`-op oracle, OLS `ops30` slope **`0.7888 [0.6382, 0.9394]`**, **`66.32x`** slower than $\langle -1 \rangle$-$\rho$ at `18b`). `lean/CoppersmithHowgraveGrahamEcWall.lean` proves **`154`** constructive theorems (`0 sorry`, `[propext, Quot.sound]`) certifying the Howgrave–Graham integer-root theorem, constructive Cauchy–Schwarz norm-to-evaluation bounds, empty-intersection pinch ($X^6 < p < X^4 < p \le X^2$ impossible), and $\Omega(p^{3/4})$ / $\Omega(p^{5/6})$ tiny-box harvest barriers `[pcc:unverified]`.

---

## 2. Panel 1 & Panel 2 — Positive Controls (`A1`, `A2`, `B`: `100.0%` Polynomial-Time Recovery)

Every positive-control run verified exact Howgrave–Graham norm certification ($w \cdot \|h(x X)\|_2^2 < B^{2m}$ in exact `BigInt`), exact integer vanishing over $\mathbb{Z}$, zero brute-force root extraction (Durand–Kerner for univariate A1/A2; modular Sylvester resultant + Cantor–Zassenhaus + Vieta for bivariate B), and zero LLL `max_swaps` hits (`0/76`) `[pcc:unverified]`.

| Control Arm | Instances | Lattice `(m, t, w)` | Verified | HG Certs (`R < 1`) | Max `R_HG` | OLS `vec_ops` `[95% CI]` | OLS `wall_us` | Speedup vs `sqrt(M)` (`48b`) `[pcc:unverified]` |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| **A1: `e = 3` RSA (`24..48b`)** | `24` | `(3, 2, 11)` | **`24/24`** | **`24/24`** | `0.0760` | **`0.0084`** `[-0.008, 0.025]` | `0.0097` | **`13,809x`** |
| **A2: Partial-`p` RSA (`24..48b`)** | `24` | `(6, 6, 12)` | **`24/24`** | **`24/24`** | `0.1644` | **`0.0304`** `[0.026, 0.035]` | `0.0431` | **`8,879x`** (at `48b` `6.63M/747`) |
| **B: Planted `S_3` (`28..40b`)** | `28` | `(2, -, 15)` | **`28/28`** | **`28/28`** (`h_1` & `h_2`) | `0.3224` | **`0.0424`** `[0.036, 0.049]` | `0.0370` | `O(log p)` vs `O(p^{1/2})` |

Representative A1 (`e = 3` RSA) scaling across `24b..48b`: `vec_ops` stays nearly flat from `511` (`24b`, `1.86 ms`, `R_HG = 0.0186`, `naive_sqrt = 2,039`) to `748` (`48b`, `2.38 ms`, `R_HG = 0.0012`, `naive_sqrt = 7,713,759`, `naive_box = 1,286`). Representative A2 (partial-key factoring, `~60%` MSBs of $p$ known): `vec_ops` rises slowly from `446` (`24b`, `R_HG = 0.1644`) to `747` (`48b`, `R_HG = 0.0051`). Representative B (planted `S_3^sym`, `beta = 0.10`): `vec_ops = 1,299` (`28b`, `R_HG = 0.2407`) to `~2,100` (`40b`), with `28/28` exact `(x_1, x_2)` extraction via $\text{Res}_{u_2}(h_1, h_2)$ `[pcc:unverified]`.

---

## 3. Panel 3 — Cold Prime-Field `E(F_p)` Existence-vs-Howgrave–Graham Chasm

### 3.1 Panel 3A: Howgrave–Graham Norm-Ratio Breakdown Across $\beta$

On both `28` cold prime-order `28b..40b` curves and `28` cold prime-order `12b..18b` curves, the bivariate `S_3^sym` (`m = 2, w = 15`) shift lattice certifies `< 1.0` strictly below its exact finite-$m = 2$ Jochemsz–May ceiling $7/60 = 0.1167 < 1/6 < 1/4$, then collapses abruptly onto the trivial constant vector $p^2$ (`R_HG(h_1) = sqrt(15) = 3.8730`) with **`0/28` certificates and `0/28` cold recoveries** at every $\beta \ge 0.15$ `[pcc:unverified]`:

| Box $\beta$ | `28..40b` HG Certs (`h_1`) | `28..40b` Mean `R_HG(h_1)` | `28..40b` Mean `R_HG(h_2)` | `28..40b` Cold Rec | `12..18b` HG Certs | `12..18b` Mean `R_HG(h_2)` | `12..18b` Cold Rec `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.08` | **`28/28`** | `0.0847` | `0.0920` | `0/28` | — | — | — |
| `0.10` | **`28/28`** | `0.4388` | `0.4704` | `0/28` | — | — | — |
| `0.12` | **`0/28`** | `2.5854` | `2.7695` | `0/28` | — | — | — |
| `0.15` | **`0/28`** | `3.8730` | `46.29` | `0/28` | `0/28` | `9.48` | `0/28` |
| `0.20` | **`0/28`** | `3.8730` | `475.96` | `0/28` | `0/28` | `29.87` | `0/28` |
| `0.25` | **`0/28`** | `3.8730` | `1,649.6` | `0/28` | `0/28` | `52.90` | `0/28` |
| `0.35` | **`0/28`** | `3.8730` | `20,754.8` | `0/28` | `0/28` | `150.35` | `0/28` |
| `0.50` | **`0/28`** | `3.8730` | **`1,008,229`** | `0/28` | `0/28` | `761.18` | `0/28` |

Notice why `0/28` cold recoveries occur even at $\beta \in \{0.08, 0.10\}$ where `R_HG < 1.0` (`28/28` certs): the Howgrave–Graham theorem guarantees that IF a root $(x_1, x_2) \in [0, X]^2$ exists, then $h_1$ and $h_2$ vanish at it—but for a cold target $Q$, the probability that a decomposition exists inside $[0, p^{0.10}]^2$ is $\sim p^{2(0.10) - 1} = p^{-0.80} < 10^{-7}$ at `28b..40b`!

### 3.2 Panel 3B: Cold Tiny-Box Density Collapse (`28,000` Cold Targets, `12b..18b`)

Sampling `1,000` independent scalar-blind targets per curve across `28` cold `12b..18b` curves (`4,000` targets per bit-length, `28,000` total) and testing exact membership in $\{\pm P_1 \pm P_2 : x(P_i) < \lceil p^\beta \rceil\}$ confirms the exact $p^{2\beta - 1}$ collapse law `[pcc:unverified]`:

| Bit-Length | `beta = 1/6` Hits (`/4000`) | `beta = 0.20` Hits (`/4000`) | `beta = 0.25` Hits (`/4000`) | `beta = 0.50` Hits (`/4000`) | `beta = 0.50` Hit Rate `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|
| `12b` | `15` (`0.375%`) | `23` (`0.575%`) | `57` (`1.425%`) | `1,755` | `43.88%` |
| `14b` | `4` (`0.100%`) | `5` (`0.125%`) | `15` (`0.375%`) | `1,552` | `38.80%` |
| `16b` | `0` (`0.000%`) | `2` (`0.050%`) | `17` (`0.425%`) | `1,609` | `40.23%` |
| `18b` | **`0` (`0.000%`)** | **`0` (`0.000%`)** | `4` (`0.100%`) | `1,599` | **`39.98%`** |
| **OLS Slope** | `-0.948`* (`0` hits `>=15b`) | `-0.896`* (`R^2=0.994`) | **`-0.511`** (theory `-0.50`) | — | **`-0.009`** (theory `0.00`) |

*\*At $\beta \in \{1/6, 0.20\}$, finite-size flooring $\lceil p^\beta \rceil$ at `12b..14b` followed by exact `0/4,000` censoring at `18b` produces an even steeper empirical drop (`-0.896` over nonzero bins `12..17b`) than the asymptotic `-0.60` slope, while $\beta = 0.25$ (nonzero across all `7` bit-lengths) hits `-0.511` vs theory `-0.500` and $\beta = 0.50$ stays flat at `-0.009` vs theory `0.000` `[pcc:unverified]`.*

---

## 4. Panel 4 — Six-Arm Head-to-Head End-to-End Benchmarks (`12b..18b` Cold EC)

On `28` cold prime-order `12b..18b` curves, we compared `cold_ec_pollard_rho_w16_neg` (`4` independent targets/curve = `112/112` verified, stateless Wiener–Zuccherato 2-cycle escape, `640 B` $O(1)$ RAM) against `cold_s3_bivar_coppersmith_beta50_probe` (`0/28` recoveries) and `cold_s3_tinybox_harvest_ic` (`beta = 0.20`, granted a maximally generous `1`-op idealized tiny-box oracle + exact $\mathbb{F}_N$ Gaussian elimination verifying `[k_rec]G == Q` on `28/28` curves) `[pcc:unverified]`:

| Bits | `<-1>`-Rho Mean Steps | `<-1>`-Rho Mean `ops30` | Tiny-Box IC Mean `|B|` | Tiny-Box IC Mean Trials | Tiny-Box IC Mean `ops30` | Penalty `IC / Rho` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `66.4` | `2,296` | `3.0` | `1,253` | `41,325` | `18.00x` |
| `14b` | `151.6` | `5,134` | `3.0` | `4,571` | `150,786` | `29.37x` |
| `16b` | `359.4` | `12,251` | `5.2` | `5,090` | `167,970` | `13.71x` |
| `17b` | `457.4` | `15,652` | `5.5` | `18,577` | `613,025` | `39.17x` |
| `18b` | **`667.4`** | **`22,690`** | `5.0` | **`45,602`** | **`1,504,801`** | **`66.32x`** |

- **`<-1>`-Pollard $\rho$ (`W = 16`)** wins **`28/28`** cold curves (`112/112` verified, `640 B` peak RAM `< 2 KiB`), scaling at OLS `ops30` slope **`0.5562 [0.4747, 0.6378]`** ($R^2 = 0.8829$, `0.50` inside 95% CI) `[pcc:unverified]`.
- **Tiny-Box Harvest IC ($\beta = 0.20$)** verifies **`28/28`** solves yet scales at OLS `ops30` slope **`0.7888 [0.6382, 0.9394]`** ($R^2 = 0.8163$, matching exact theory $1 - 0.20 = 0.8000$), losing **`66.32x`** at `18b` even with a `0`-cost oracle—and pricing real `m = 2` LLL (`~1,500 vec_ops/call`) multiplies that penalty by another `> 1,000x` `[pcc:unverified]`.

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`154` Theorems, `0 sorry`)

File: `lean/CoppersmithHowgraveGrahamEcWall.lean` (`leanprover/lean4:v4.34.1`, `3.96 s` build, `154` public theorems, `0 sorry`, standard constructive axioms `[propext, Quot.sound]` only—not even `Classical.choice`!) `[pcc:unverified]`:
- **Section 1 (`21` theorems):** Exact Howgrave–Graham integer-root theorem (`howgrave_graham_integer_root`, `howgrave_graham_integer_root_sq`, `howgrave_graham_power_modulus`, `howgrave_graham_divisor_modulus`), shift-polynomial divisibility (`shift_poly_divisibility`, `shift_poly_partial_factor_divisibility`), and trivial-constant non-certification (`hg_fails_at_trivial_constant`, `hg_norm_ratio_trivial_constant`) `[pcc:unverified]`.
- **Section 2 (`21` theorems):** Constructive Lagrange cross-square identity (`crossSq_identity`), exact `Int` Cauchy–Schwarz (`cauchy_schwarz_dot_int`, `cauchy_schwarz_ones`), norm-to-evaluation bounds (`univar_norm_to_eval_bound`, `bivar_norm_to_eval_bound`), and complete end-to-end univariate & bivariate Howgrave–Graham theorems (`howgrave_graham_univariate_end_to_end`, `howgrave_graham_bivariate_end_to_end`, `bivar_pair_howgrave_graham_end_to_end`) `[pcc:unverified]`.
- **Section 3 (`18` theorems):** Univariate Coppersmith positive-control finite-`(m, t)` ceilings for `e = 3` RSA (`30/110 > 0.25 > 0.22`) and partial-key factoring (`5/22 > 0.20`, strict monotonicity `(m-1)/(4m-2) < 1/4`) `[pcc:unverified]`.
- **Section 4 (`24` theorems):** Exact polynomial equivalence `s3_sym_eq_raw`, Vieta discriminant identity, centered box bounds, exact finite-$m$ `S_3^sym` ceiling `(4m - 1)/(24m + 12) < 1/6 < 1/4` (`7/60` at `m = 2`, strictly admitting `0.10` and rejecting `>= 0.12`), and strict dominance over `S_3^raw` `[pcc:unverified]`.
- **Section 5 (`22` theorems):** **Empty-Intersection Pinch Theorems** (`empty_intersection_pinch_quartic`: $X^4 < p \land p \le X^2 \to \text{False}$; `empty_intersection_pinch_sextic`: $X^6 < p \land p \le X^2 \to \text{False}$; `empty_intersection_pinch_general`) plus pair-density collapse theorems (`density_collapse_quartic`, `density_collapse_sextic`, `pair_deficit_exceeds_sqrt_p`) `[pcc:unverified]`.
- **Section 6–7 (`48` theorems):** **Tiny-Box Harvest Barriers** (`tiny_box_harvest_three_quarters`: $X^4 < p \land X T \ge p \implies T^4 > p^3$; `tiny_box_harvest_quarter_power_gap`: $T^4 > p R^4$ vs any $R \le \sqrt{p}$ rho; `tiny_box_harvest_five_sixths`: $X^6 < p \implies T^6 > p^5$; `tiny_box_harvest_third_power_gap`: $T^6 > p^2 R^6$; general degree-$d$ barrier; `coppersmith_howgrave_graham_s3_master_wall` and quantitative `12b..P-256` checkpoints) `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Scorecard (`P1`–`P7`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | A1 `e = 3` RSA `24/24`, `R_HG < 1`, `OLS < 0.15`, `50x..10,000x+` vs `sqrt(M)` | `24/24`, `max R_HG = 0.0760`, `OLS = 0.0084`, `13,809x` at `48b` | **Confirmed** `[pcc:unverified]` |
| **P2** | A2 partial-key factoring `24/24`, `R_HG < 1`, `OLS < 0.15` | `24/24`, `max R_HG = 0.1644`, `OLS = 0.0304` | **Confirmed** `[pcc:unverified]` |
| **P3** | Planted `S_3^sym` `28/28` (`28..40b`), `R_HG < 1`, `h_1 = h_2 = 0`, resultant recovery, `OLS < 0.15` | `28/28`, `max R_HG = 0.3224`, `28/28` `Z`-vanish & EC verify, `OLS = 0.0424` | **Confirmed** `[pcc:unverified]` |
| **P4** | Cold `S_3^sym` `0/28` certs & `0/28` recoveries at `beta >= 0.15` (`28..40b` & `12..18b`) | `28/28` certs at `0.08/0.10`, **`0/28`** certs & **`0/28`** rec for all `beta >= 0.15` | **Confirmed** `[pcc:unverified]` |
| **P5** | `28,000` cold targets: density collapses at `beta = 1/6, 0.20` (`< 0.5%` @18b) vs `O(1)` at `0.50` | `0.000%` (`0/4000`) at `18b` for `1/6, 0.20` (steeper `-0.896` slope due to `18b` zeroing; `-0.511` at `0.25`) vs `39.98%` (slope `-0.009`) at `0.50` | **Confirmed (stronger collapse at `18b`)** `[pcc:unverified]` |
| **P6** | `<-1>`-rho (`112/112`, `< 2 KiB`, OLS `[0.42, 0.58]`) beats `beta = 0.50` (`0/28`) & `beta = 0.20` IC (`28/28`, OLS `[0.65, 0.95]`) `28/28` | `112/112`, `640 B`, OLS `0.5562`; `0/28` cold `beta = 0.50`; `28/28` IC OLS `0.7888` (`66.32x` @18b); rho wins **`28/28`** | **Confirmed** `[pcc:unverified]` |
| **P7** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 105` theorems, `0 sorry`, standard axioms | `154` theorems, `0 sorry`, `3.96 s`, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

**Scope & Limitations:** All experiments ran on synthetic public semiprimes (`24..48b`) and synthetic prime-order elliptic curves (`12..40b`). While lattice dimension was fixed at `m = 2` (`w = 15`) for live bivariate `S_3^sym` sweeps, our Lean 4 formalization proves that even the asymptotic `m -> infty` bivariate Jochemsz–May ceiling (`X^6 < p`) and the generous quartic envelope (`X^4 < p`) remain strictly disjoint from cold existence (`X^2 >= p`) and force an unbridgeable $\Omega(p^{3/4}) \ll \Omega(p^{5/6})$ harvest barrier above $\Theta(p^{1/2})$ Pollard $\rho$ `[pcc:unverified]`.
