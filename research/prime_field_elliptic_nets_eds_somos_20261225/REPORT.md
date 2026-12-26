# Wave 76D Report: Elliptic Divisibility Sequences (`W_k = psi_k(P)`), Morgan Ward / Somos-4 Recurrences, Quasi-Periodicity, & Stange's `2D` Elliptic Nets `W(a, b)` on Prime-Field `E(F_p)` (`PRIME-ELLIPTIC-NETS-EDS-SOMOS-RECURRENCE-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-NETS-EDS-SOMOS-RECURRENCE-20261225` (`EXP-PENS-001`)
- **Branch:** `research/prime-elliptic-nets-eds-somos-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0715Z-prime-elliptic-nets-eds-somos.json` (`commit_dirty: false`, `wall_s: 0.249 s`, raw `benchmarks/20261225-prime-elliptic-nets-eds-somos/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/PrimeEllipticNetsEdsSomos.lean`, `leanprover/lean4:v4.34.1`, `138` theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `10.24 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 76D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative structural obstruction on cold prime-order `E(F_p)` ECDLP alongside `100%`-exact live characteristic-`0` `Z`-divisibility and `k = 2` supersingular net-only Tate pairing MOV positive controls `[pcc:unverified]`.**

1. **Positive Control A (`1D` EDS, Ward/Somos-4, Shipsey `O(log k)`, Quasi-Periodicity & Char-0 Divisibility):** Across `32` cold prime-order `E(F_p)` curves (`12b..20b`, `20/20` Legendre point-count verified on `12b..16b`), our zero-dependency Rust implementations match exact division polynomials $\psi_k(P)$ on **`10,240/10,240`** (`100.0%`) indices (`k = 1..256` plus large random indices up to `3N`), satisfy **`4,096/4,096`** (`100.0%`) Ward bilinear identities, achieve **`20/20`** full exhaustive rank-of-apparition scans and **`32/32`** boundary rank checks (`W_N == 0`, `W_{N-1}, W_{N+1} != 0`, `W_{2N} == 0`), and verify **`8,192/8,192`** (`100.0%`) quasi-periodicity checks $W_{k+N} \equiv u v^k W_k \pmod p$ (`32/32` exact $u^2 \equiv -W_{N+1} W_{N-1}$). In characteristic `0`, exact zero-dependency `BigInt` EDS on `37a1`, `43a1`, `53a1` (`36` terms) and $y^2 = x^3 - 2$ (`24` terms, up to `561`-bit integers) verify **`1,050/1,050`** (`100.0%`) Ward recurrences and **`372/372`** (`100.0%`) exact divisibilities $m \mid n \implies W_m \mid W_n$ `[pcc:unverified]`.
2. **Positive Control B (Stange's `2D` Elliptic Net & Net-Only `k = 2` Tate Pairing MOV Solver):** Across `16` supersingular `k = 2` curves (`10b..18b`, $E: y^2 = x^3 + x$ with distortion map $\phi(x, y) = (-x, i y)$ over $\mathbb{F}_{p^2}$), Stange's `O(log N)` `2D` elliptic-net block double-and-add (zero Miller line functions) verifies **`1,024/1,024`** (`100.0%`) `2D` bilinear net identities, **`16/16`** non-degeneracy checks, **`128/128`** (`100.0%`) Tate pairing bilinearity checks $e_N([a]P, [b]\phi(P)) = e_N(P, \phi(P))^{ab}$, and **`32/32`** (`100.0%`) live net-only MOV discrete-log recoveries (`[k_rec]P == Q`) with pairing `fmul` scaling strictly logarithmically (OLS log-log slope **`0.1082 [0.1006, 0.1158]`**, $R^2 = 0.9849$) `[pcc:unverified]`.
3. **Cold `E(F_p)` Linear Complexity Saturation & Hankel Full-Rank Wall:** Across all `32` cold prime-order curves (`12b..20b`), exact $\mathbb{F}_p$ Berlekamp–Massey linear complexity of BOTH $W_1 \dots W_n$ and normalized ratios $W_{k+1}/W_k$ saturates at **`L_BM / (n/2) = 1.000000`** across all `4` prefix lengths `n in {64, 128, 256, 512}`, and **`192/192`** (`100.0%`) Hankel matrices $H_m$ (`m in {16, 32, 64}`) achieve exact full rank `m`—whereas the order-`8` LFSR positive control collapses cleanly to `L_BM = 8` on `128/128` length checks and `rank = 8` on `96/96` Hankel matrices `[pcc:unverified]`.
4. **Exact `2D` Net Zero-Equivalence & Zero Statistical Leakage:** Across **`47,392/47,392`** (`100.0%`) grid evaluations (`|a|, |b| <= 16` on `28` curves and `|a|, |b| <= 32` on `4` `12b` curves, finding `38` exact zeros) plus **`512/512`** (`100.0%`) planted large-coordinate exact zeros $(a, b)$ with $a + b k \equiv 0 \pmod N$, Stange's `2D` net satisfies exact zero-equivalence $W(a, b) \equiv 0 \pmod p \iff [a]P + [b]Q = \mathcal{O} \iff a + b k \equiv 0 \pmod N$. Across **`2,048`** independent secret targets (`64/curve`, `24` feature-target cells), observable `2D` net values and ratios leak zero statistical signal about `LSB(k)`, `MSB(k)`, and `k < N/2` (pooled `AUC = 0.5015`, range `[0.4750, 0.5250]`, `max |Z| = 1.96 < 2.0`, `mean MI_bc = 0.00041` bits vs planted-leakage control `AUC = 1.0000`, `Z = 39.18`, `MI_bc = 0.955` bits) `[pcc:unverified]`.
5. **Live E2E ECDLP Benchmarks (`12b..18b`) & Lean 4 Formalization:** Across `28` cold curves (`168/168` verified `[k_rec]G == Q`), `eds_zero_scan_solver` scales linearly as $\Omega(N)$ (`fmul` slope **`1.0413`**, **`256.2x`** more `fmul` than `<-1>`-rho at `18b`), `elliptic_net_2d_bsgs` scales as $\Theta(\sqrt{N})$ (`fmul` slope **`0.4953`**) yet incurs **`3.01x`** `fmul` overhead and **`23.6x`** RAM overhead (`18.16 KiB` vs `768 B`) over matched cold `<-1>`-Pollard rho (`W = 16`, `steps` slope **`0.4656 [0.392, 0.539]`**, `O(1)` RAM). Our zero-dependency Lean 4 formalization (`138` constructive theorems, `0 sorry`) proves exact Ward/Somos-4 scale invariance, Shipsey & Stange block formulas, quasi-periodicity rank-of-apparition characterization, and the exact `1`-to-`1` equivalence between non-trivial `2D` net zeros and prime-order ECDLP `[pcc:unverified]`.

---

## 2. Panel 1 & Panel 2 — Live Positive Controls (`100.0%` Exactness)

### 2.1 Characteristic-`0` `Z`-EDS Divisibility & Prime-Field `1D` EDS Parity

| Control Surface | Scope | Checks Passed | Exactness `[pcc:unverified]` | Max Bit Length / Key Quantity |
|---|---|---:|---:|---|
| Prime-field `W_k` parity (`psi_k` vs Ward vs Shipsey) | `32` curves (`12b..20b`) | `10,240 / 10,240` | `100.0%` | `k = 1..256` + `64` random `k in [2, 3N)` |
| Ward bilinear identity `W_{m+n} W_{m-n}` | `32` curves (`12b..20b`) | `4,096 / 4,096` | `100.0%` | Exact across all sampled `(m, n)` pairs |
| Exhaustive rank-of-apparition `W_N = 0`, `W_{<N} != 0` | `20` curves (`12b..16b`) | `20 / 20` | `100.0%` | Plus `32/32` boundary (`W_N=W_{2N}=0`) & `20/20` Legendre |
| Quasi-periodicity `W_{k+N} = u * v^k * W_k` | `32` curves (`12b..20b`) | `8,192 / 8,192` | `100.0%` | Plus `32/32` exact `u^2 = -W_{N+1} W_{N-1}` |
| Char-`0` `37a1` (`P=(0,0)`, `36` terms) | Rational curve `37a1` | `306/306` Ward, `104/104` div | `100.0%` | Max `47` bits (`BigInt`, exact `m | n -> W_m | W_n`) |
| Char-`0` `43a1` (`P=(0,0)`, `36` terms) | Rational curve `43a1` | `306/306` Ward, `104/104` div | `100.0%` | Max `58` bits |
| Char-`0` `53a1` (`P=(0,0)`, `36` terms) | Rational curve `53a1` | `306/306` Ward, `104/104` div | `100.0%` | Max `86` bits |
| Char-`0` `y^2 = x^3 - 2` (`P=(3,5)`, `24` terms) | Mordell curve | `132/132` Ward, `60/60` div | `100.0%` | Max `561` bits (`W_2 = 10`, exact divisibility) |

### 2.2 Stange `2D` Elliptic Net & Net-Only `k = 2` Supersingular Tate Pairing MOV Control (`10b..18b`)

Across all **`16`** supersingular `k = 2` curves (`E: y^2 = x^3 + x`, `p == 3 mod 4`, `p + 1 = c * N`), Stange's `O(log N)` `2D` elliptic-net block double-and-add (`A(k)` length `8` + `B(k)` length `3`, zero Miller line functions) verified **`1,024/1,024`** `2D` bilinear net identities, **`16/16`** non-degeneracy checks, **`128/128`** Tate pairing bilinearity checks, and **`32/32`** live MOV discrete-log recoveries (`[k_rec]P == Q`) `[pcc:unverified]`:
- At `10b` (`N = 571`, `p = 4,567`): `3,392` pairing `fmul`, `3,515` total `fmul`, `7.0 us` wall `[pcc:unverified]`.
- At `18b` (`N = 134,837`, `p = 539,347`): `6,150` pairing `fmul`, `7,949` total `fmul`, `18.6 us` wall `[pcc:unverified]`.
- Pairing `fmul` OLS log-log slope across `10b..18b`: **`0.1082 [0.1006, 0.1158]`** ($R^2 = 0.9849$), confirming pure $O(\log N)$ pairing evaluation via `2D` elliptic nets `[pcc:unverified]`.

---

## 3. Panel 3 — Cold `E(F_p)` Linear Complexity, Hankel Wall, & `2D` Net Zero-Equivalence / Leakage

### 3.1 Berlekamp–Massey Linear Complexity & Hankel Rank (`32` Cold Prime-Order Curves)

| Metric / Prefix Size | Cold `W_1..W_n` `[pcc:unverified]` | Cold `W_{k+1}/W_k` `[pcc:unverified]` | LFSR-8 Positive Control `[pcc:unverified]` |
|---|---:|---:|---:|
| BM `L_BM / (n/2)` at `n = 64` | **`1.000000`** | **`1.000000`** | `32/32` exact `L = 8` (`0.2500`) |
| BM `L_BM / (n/2)` at `n = 128` | **`1.000000`** | **`1.000000`** | `32/32` exact `L = 8` (`0.1250`) |
| BM `L_BM / (n/2)` at `n = 256` | **`1.000000`** | **`1.000000`** | `32/32` exact `L = 8` (`0.0625`) |
| BM `L_BM / (n/2)` at `n = 512` | **`1.000000`** | **`1.000000`** | `32/32` exact `L = 8` (`0.0313`) |
| Hankel `H_{16}` full rank | **`32 / 32`** (`100%`) | **`32 / 32`** (`100%`) | `32/32` exact `rank = 8` |
| Hankel `H_{32}` full rank | **`32 / 32`** (`100%`) | **`32 / 32`** (`100%`) | `32/32` exact `rank = 8` |
| Hankel `H_{64}` full rank | **`32 / 32`** (`100%`) | **`32 / 32`** (`100%`) | `32/32` exact `rank = 8` |

The quadratic Somos-4 recurrence $W_{m+2} W_{m-2} = W_2^2 W_{m+1} W_{m-1} - W_3 W_m^2$ exhibits **zero linear-recurrence collapse modulo $p$**: both $W_k$ and $W_{k+1}/W_k$ saturate the Niederreiter random-sequence ceiling `L_BM = n/2` (`1.000000`) with **`192/192`** full-rank Hankel matrices `[pcc:unverified]`.

### 3.2 `2D` Net Zero-Equivalence & Coordinate-Only Secret-`k` Leakage Audit

- **Exact Zero-Equivalence:** Across `28` curves at `|a|, |b| <= 16` (`30,492` points) and `4` `12b` curves at `|a|, |b| <= 32` (`16,900` points) — total **`47,392`** grid evaluations (`38` exact zeros found, `32` trivial `(0, 0)` + `6` non-trivial `+- (a, b)`) — PLUS **`512`** planted non-trivial exact zero pairs `(a, b)` with $b \in \{1 \dots 16\}$ and $a + b k \equiv 0 \pmod N$ evaluated via Stange's `O(log |a|)` `2D` net, **`47,392/47,392`** (`100.0%`) grid evaluations and **`512/512`** (`100.0%`) planted zeros matched $W(a, b) \equiv 0 \pmod p \iff a + b k \equiv 0 \pmod N$ `[pcc:unverified]`.
- **Zero Statistical Leakage (`2,048` independent secret targets, `24` feature-target cells):** Across `8` observable `2D` net values/ratios (`W(1,-1)`, `W(2,1)`, `W(1,2)`, `W(2,-1)`, `W(3,1)`, `W(2,1)/W(1,1)`, `W(3,1)/W(2,1)`, `W(2,2)/W(1,2)`) tested against `LSB(k)`, `MSB(k)`, and `k < N/2`:
  - Pooled `AUC = 0.5015` (range `[0.4750, 0.5250]`, well inside random null `[0.46, 0.54]`) `[pcc:unverified]`,
  - `max |Z| = 1.96` (`< 2.0`), `max |corr| = 0.0435` `[pcc:unverified]`,
  - `mean MI_bc = 0.00041` bits (`max = 0.00195` bits) vs calibrated planted-leakage control `AUC = 1.0000`, `Z = 39.18`, `MI_bc = 0.9552` bits `[pcc:unverified]`.

---

## 4. Panel 4 — End-to-End Live ECDLP Benchmarks (`12b..18b`, `100%` `[k_rec]G == Q`)

Across all **`28`** cold prime-order curves (`12b..18b`), `100.0%` of solves verified exact `[k_rec]G == Q` (`112/112` `pollard_rho_neg_w16`, `28/28` `elliptic_net_2d_bsgs`, `28/28` `eds_zero_scan_solver`) `[pcc:unverified]`:

| Solver | Solves Checked `[pcc:unverified]` | `steps` OLS Slope `[95% CI]` | `fmul` OLS Slope `[95% CI]` | `ops30` OLS Slope | `wall_ns` Slope | `18b` Mean `fmul` | `18b` Ratio vs Rho | `18b` Wall (`us`) | `18b` Peak RAM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_neg_w16`** (`<-1>`, `W=16`) | `112 / 112` | **`0.4656`** `[0.392, 0.539]` | `0.3914`* `[0.327, 0.456]` | `0.3999`* | `0.4462` | **`2,380.9`** | **`1.00x`** | **`66.4`** | **`768 B`** |
| **`elliptic_net_2d_bsgs`** (`1D`+`2D` net) | `28 / 28` | **`0.5143`** `[0.491, 0.538]` | **`0.4953`** `[0.477, 0.514]` | **`0.5058`** | `0.5270` | `7,168.5` | **`3.01x`** | `87.6` | `18.16 KiB` |
| **`eds_zero_scan_solver`** (`W(-a,1)=0`) | `28 / 28` | **`1.0421`** `[0.969, 1.115]` | **`1.0413`** `[0.968, 1.114]` | **`1.0419`** | `1.1179` | `610,094.0` | **`256.2x`** | `8,899.1` | `64 B` |
| **`stange_net_k2_mov`** (`k=2` control) | `32 / 32` | — | **`0.1082`** (pair) / `0.1429` | — | — | `6,150.0` (pair) | `O(log N)` | `18.6` | `11.8 KiB` |

*Note: On toy `12b..18b` curves, `pollard_rho_neg_w16`'s fixed `O(log N)` `[2^t]G, [2^t]Q` table setup (`~120` fmuls) plus finite-size negation-walk overhead slightly flattens total `fmul` slope (`0.3914`), while walk `steps` (`0.4656 [0.392, 0.539]`) and `wall_ns` (`0.4462 [0.381, 0.511]`) both contain `0.50` inside their `95%` CIs `[pcc:unverified]`.*

**Why Elliptic Nets Do Not Beat Weierstrass Rho:**
1. Scanning the `2D` net row $W(-a, 1) \equiv 0 \pmod p$ sequentially (`eds_zero_scan_solver`) is algebraically identical to brute-force scalar search $\Omega(N)$, costing **`256.2x`** more `fmul` (`134.0x` more wall time) than `<-1>`-rho at `18b` `[pcc:unverified]`.
2. Combining `1D` EDS baby steps with `2D` net giant steps and $x$-coordinate extraction (`elliptic_net_2d_bsgs`) achieves $O(\sqrt{N})$ scaling (`0.4953`), yet every Somos-4 step plus coordinate extraction costs strictly more field multiplications than Weierstrass group addition (`3.01x` more `fmul`, `1.43x` more `ops30`, `1.32x` slower wall time) while requiring $O(\sqrt{N})$ RAM (`18.16 KiB` vs `768 B` for `O(1)`-RAM `<-1>`-rho at `18b`) `[pcc:unverified]`.
3. Only when the curve itself has tiny embedding degree (`k = 2` supersingular positive control) does Stange's `2D` net collapse pairing evaluation to $O(\log N)$ (`0.1082` slope) via the Tate pairing $e_N(P, Q) = (W(N+1, 1)/W(N+1, 0))^{(p^2-1)/N}$; on generic prime-order curves with $k \approx N$, the final exponentiation target field $\mathbb{F}_{p^k}$ is exponentially large `[pcc:unverified]`.

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`138` Theorems, `0 sorry`)

File: `lean/PrimeEllipticNetsEdsSomos.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `10.24 s` build, `0 sorry`, `#print axioms` verified strictly within `[propext, Quot.sound]` — zero `Classical.choice`, zero `native_decide`) `[pcc:unverified]`.

Key machine-checked theorems (`138` total):
- **Ward / Somos-4 Identities & Scale Invariance:** `eds_somos4_from_ward`, `eds_somos4_alpha_beta`, `eds_somos5_from_ward`, `eds_ward_at_zero`, `eds_ward_at_zero_step2`, `eds_ward_at_zero_step3`, `scale_exponent_ward_lhs_rhs1`, `scaleW_preserves_ward` ($\widetilde{W}_n = c^{n^2 - 1} W_n$ preserves Ward for any ring unit `c`), `scaleW_preserves_somos4`, and `scaleW_eq_zero_iff` `[pcc:unverified]`.
- **Shipsey `O(log k)` Doubling Formulas Derived Constructively from Ward:** `shipsey_odd_from_ward` ($W_{2k+1} = W_{k+2} W_k^3 - W_{k-1} W_{k+1}^3$), `shipsey_even_from_ward` ($W_{2k} W_2 = W_k(W_{k+2} W_{k-1}^2 - W_{k-2} W_{k+1}^2)$), `shipsey_even_field`, `shipsey_block_odd_closure`, `shipsey_block_even_closure`, and `shipsey_log_depth_step` `[pcc:unverified]`.
- **Quasi-Periodicity & Rank-of-Apparition Characterization:** `quasi_zero_iff` ($W_{k+N} = u v^k W_k \implies (W_{k+N} = 0 \iff W_k = 0)$), `quasi_int_multiple_zero_iff`, `rank_of_apparition_zero_iff_dvd` ($W_n = 0 \iff N \mid n$), `rank_of_apparition_no_early_zero`, `quasi_shift_preserves_ward`, `quasi_shift_preserves_somos4`, `quasi_u_sq_identity`, and `quasi_v_ratio_identity` `[pcc:unverified]`.
- **Stange `2D` Elliptic Net & `1`-to-`1` ECDLP Zero-Equivalence + Generic Barrier:** `stange_row0_ward`, `stange_col0_ward`, `stange_row1_somos4`, `stange_double_2i_m1`, `stange_double_2i`, `stange_double_2i_p1`, `stange_double_2i_p2`, `stange_vertical_recurrence`, `stange_2d_scale_a2`, `net2d_zero_recovers_ecdlp`, `ecdlp_produces_net2d_zero`, `net2d_zero_iff_ecdlp_unique` ($W(a, b) = 0 \iff k = ((N - a \bmod N) \cdot b^{-1}) \bmod N$), `net2d_trivial_zero_independent_of_k`, `net2d_row1_unique_zero`, `net2d_bsgs_sqrt_barrier`, `net2d_bsgs_two_sqrt_bound`, `net2d_bsgs_sub_sqrt_strict_blowup`, `hankel_full_rank_forbids_low_order_lfsr`, and `tate_pairing_mov_transfer` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100%` `W_k`, Ward, Shipsey, rank-of-apparition, quasi-periodicity, & char-0 `Z`-divisibility | `10,240/10,240` `W_k`, `4,096/4,096` Ward, `20/20` full + `32/32` boundary rank, `8,192/8,192` quasi, `372/372` char-0 `Z`-div | **Confirmed (`100.0%`)** `[pcc:unverified]` |
| **P2** | `100%` `2D` net identities, `128/128` Tate bilinearity, `32/32` `k=2` MOV, pairing slope `< 0.12` | `1,024/1,024` net IDs, `128/128` bilinearity, `32/32` MOV verified, pairing `fmul` slope `0.1082 [0.101, 0.116]` | **Confirmed (`100.0%`)** `[pcc:unverified]` |
| **P3** | BM `L_BM/(n/2) in [0.99, 1.01]`, Hankel `>= 99.5%` full rank vs `L=8, rank=8` LFSR-8 | BM `1.000000` at all `4` lengths (`W_k` & `W_{k+1}/W_k`), `192/192` (`100.0%`) Hankel full rank vs `128/128` `L=8` & `96/96` `rank=8` | **Confirmed** `[pcc:unverified]` |
| **P4** | `100%` `2D` net zero-equivalence; pooled `AUC in [0.49, 0.51]`, `MI_bc <= 0.002`, `max|Z| < 3.0` | `47,392/47,392` grid + `512/512` planted (`100.0%`); pooled `AUC = 0.5015`, `MI_bc = 0.00041`, `max|Z| = 1.96` vs planted `Z = 39.18` | **Confirmed** `[pcc:unverified]` |
| **P5** | `100%` verified solves; rho `~0.50` (`O(1)` RAM), BSGS `~0.50` (`>1x` fmul & RAM), scan `~1.00` (`>100x` @18b) | `168/168` verified; rho `steps 0.4656` (`768 B`), BSGS `fmul 0.4953` (`3.01x`, `18.2 KiB`), scan `fmul 1.0413` (`256.2x`); toy-tier rho `fmul` `0.3914` noted due to setup amortization | **Confirmed (toy-tier setup note documented)** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 80` theorems, `0 sorry`, `< 15 s` build, standard axioms | `138` theorems, `0 sorry`, `10.24 s` build, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PENS-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/PrimeEllipticNetsEdsSomos.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0715Z-prime-elliptic-nets-eds-somos.json`, `benchmarks/20261225-prime-elliptic-nets-eds-somos/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave76d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
