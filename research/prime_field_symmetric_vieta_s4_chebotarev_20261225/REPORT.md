# Wave 79A Report: Prime-Field `E(F_p)` `S_4` Elementary-Symmetric Vieta Compression, Cauchy Box Wrap-Around Collapse, Chebotarev `1/6` Cubic-Splitting Density, and Exact `m = 3` Free-Oracle AM-GM Ceiling

- **Study ID:** `PRIME-SYMMETRIC-VIETA-S4-CHEBOTAREV-BOX-WRAP-20261225`
- **Verdict:** **`CLOSED_OBSTRUCTED`** (`falsifier_triggered = false`, `0/24` Vieta-IC wins over `W = 16` negation-map Pollard rho, `0` Vieta-box smoothness shortcuts across `128,000` live `S_4^{sym}` solves, and `113` zero-sorry Lean 4 `v4.34.1` theorems) `[pcc:unverified]`
- **Implementation Commit:** `694dfba5984ccd4e92387252e8b30d01efd2150b` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261226T0746Z-prime-symmetric-vieta-s4-chebotarev.json` (`wall_s = 1.566 s` `< 20 s`) `[pcc:unverified]`
- **Artifacts:** `REPORT.svg`, `REPORT.pdf`, `results/measurements.json`, `lean/SymmetricVietaS4.lean`, `otto_lab/ledger.jsonl`

![Summary visual](REPORT.svg)

---

## 1. Executive Summary

We audited whether compressing Semaev's fourth summation polynomial $S_4(x_1, x_2, x_3, x_4)$ into elementary symmetric Vieta coordinates $(e_1, e_2, e_3)$ of $(x_1, x_2, x_3)$ with fixed $x_4 = x_Q$ yields any mod-$p$ Archimedean localization, cubic-splitting enrichment above Chebotarev `1/6`, factor-base smoothness shortcut, or sub-`sqrt(p)` prime-field ECDLP speedup over `W = 16` negation-map Pollard rho `[pcc:unverified]`.

Four independent walls close the mechanism completely `[pcc:unverified]`:
1. **Exact Symbolic Degree & Structure Finding:** Exact symbolic symmetrization of $\operatorname{Res}_u(S_3(x_1, x_2, u), S_3(x_3, x_4, u))$ reduces `S_4` from total degree `12` (`540` monomials) in `(x_1, x_2, x_3, x_4)` to total degree `4` (`51` monomials) in `(E_1, E_2, E_3, E_4)` (`10.59x` monomial reduction) `[pcc:unverified]`. Crucially, in `(e_1, e_2, e_3, x_Q)` coordinates, `S_4^{sym}` is an **irreducible monic quartic (`deg_{e_3} = 4`, NOT quadratic)** corresponding geometrically to the `4` sign-branches $\pm P_1 \pm P_2 \pm P_3 = Q$ and the degree-`4` parabola parameter $w = c_2^2$ `[pcc:unverified]`.
2. **Mod-`p` Vieta Wrap-Around & Small-Box Anti-Wrap Depletion:** Over `224,000` triples across `32` cold prime-order curves (`12..20b`), `Pr[e_3 >= p]` jumps from `0.0000` for `alpha <= 0.33` (`B^3 < p`) to `0.3129` (`alpha = 0.36`), `0.7014` (`alpha = 0.40`), and `0.8938` (`alpha = 0.45`) `[pcc:unverified]`. Across `128,000` direct quartic `S_4^{sym}(e_1, e_2, e_3, x_Q) = 0` solves (`64,000` uniform + `64,000` small Archimedean box `(e_1, e_2) in [0, 3B) x [0, 3B^2)` at `B = floor(p^{0.25})`), solved `e_3 mod p` stays uniform in `[0, p)` in BOTH regimes (`chi2 Z = +0.715` uniform, `+0.128` small-box) because `x_Q ~ p` wraps `S_4^{sym}` completely modulo `p` `[pcc:unverified]`. Worse, pinning `e_1 < 3B` actively **depletes** `[0, 0.25 p)` triples to `0 / 63,744` (`Z = -12.90`, anti-wrap obstruction) because `x_1 + x_2 + x_3 < 3p/4` cannot wrap modulo `p` `[pcc:unverified]`.
3. **Chebotarev `1/6` Splitting & Automatic Curve-Lift Parity:** Vieta cubics `t^3 - e_1 t^2 + e_2 t - e_3 = 0` on `S_4^{sym} = 0` split into `(1,1,1)` at exact Chebotarev rate `0.1681` (`Z = +1.097` uniform) and `0.1668` (`Z = +0.194` small-box) vs Hasse-corrected `(N/p)^2 / 6 = 0.1665` `[pcc:unverified]`. Because every $\mathbb{F}_p$-point on `S_4^{sym} = 0` for $Q \in E(\mathbb{F}_p)$ defines an $\mathbb{F}_p$-rational parabola $y = c_2 x^2 + c_1 x + c_0$, `100.00%` (`21,333 / 21,333`) of completely-split triples lift automatically to `E(F_p)` (`0` twist) `[pcc:unverified]`.
4. **Live `12..18b` E2E Loss & Constructive `m = 3` Free-Oracle AM-GM Ceiling:** Across `24/24` cold prime-order curves (`72/72` verified `[k_rec]G == Q` solves), `W = 16` Brent negation-map Pollard rho (`OLS step slope = 0.4784`, `O(1)` RAM) beats live `vieta_s4_sym_ic` on `24/24` (`100.0%`) curves by `9.9x..94.9x` (`geomean = 32.4x`, `18b mean = 60.6x` in `fmul`) `[pcc:unverified]`. Furthermore, our `113`-theorem zero-dep Lean 4 `v4.34.1` proof (`0 sorry`) certifies constructively that even a **free `O(1)` `S_4`-oracle** obeys `(3 B^4 + 6 p)^2 >= 72 p B^4 > 64 p B^4`, i.e., `cost >= 6 sqrt(2p) = 8.485 sqrt(p)` — unconditionally `>= 6.77x` slower than standard Pollard rho (`1.253 sqrt(p)`) for every `B >= 1, p >= 1` `[pcc:unverified]`.

---

## 2. Panel 1: Live Positive Controls (`100.0%` Pass Rate `[pcc:unverified]`)

| Control | Trials | Passed | Metric / Calibration | Verdict `[pcc:unverified]` |
|---|---:|---:|---|---|
| Exact `S_4^{sym}(e_1,e_2,e_3,x_4) == Res_u == quartic(e_3)` | `24,000` | `24,000` (`100.0%`) | `0` mismatches across `32` curves (`12..20b`) | Exact identity `[pcc:unverified]` |
| Full `S_4` permutation invariance (`1,000` tuples × `24` perms) | `24,000` | `24,000` (`100.0%`) | `0` discrepancies across all `24` permutations | Exact symmetry `[pcc:unverified]` |
| EC group-law vanishing `S_4^{sym}(e_1,e_2,e_3,x(P_1+P_2+P_3)) = 0` | `23,998` | `23,998` (`100.0%`) | `100.0%` vanishing on all affine EC 4-tuples | Exact curve law `[pcc:unverified]` |
| Archimedean Cauchy box over `Z` (`B^3 < p`) | `24,000` | `24,000` (`100.0%`) | `0` wraps (`e_1<3B, e_2<3B^2, e_3<B^3, max x_i<=e_1`) | Exact over `Z` `[pcc:unverified]` |
| Random monic cubics Chebotarev calibration (`F_p[t]`) | `120,000` | `119,982` non-rep | `(1,1,1)=0.1661 (Z=-0.50)`, `(2,1)=0.5017 (Z=+1.14)`, `(3)=0.3322 (Z=-0.81)` | `max |Z| = 1.143 < 2` `[pcc:unverified]` |

---

## 3. Panel 2: Cold Prime-Field `E(F_p)` Wrap-Around & Vieta-Space Solver Audit (`32` Curves, `12..20b` `[pcc:unverified]`)

### 3.1 Panel 2A — Vieta Box Wrap-Around Phase Transition (`224,000` Triples)

| Box Exponent `alpha` (`B = floor(p^alpha)`) | Triples | `Pr[e_3 >= p]` (Wrap) | `Mean(e_3 mod p / p)` | `16`-Bin `chi^2` | `chi^2` Normal `Z` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|
| `0.20` | `32,000` | `0.000000` | `0.001683` | `480,000.0` | `+252.74` `[pcc:unverified]` |
| `0.25` | `32,000` | `0.000000` | `0.015607` | `480,000.0` | `+252.74` `[pcc:unverified]` |
| `0.30` | `32,000` | `0.000000` | `0.093523` | `117,908.1` | `+155.26` `[pcc:unverified]` |
| `0.33` | `32,000` | `0.000000` | `0.265925` | `24,579.6` | `+88.77` `[pcc:unverified]` |
| `0.36` | `32,000` | `0.312906` | `0.388949` | `6,298.8` | `+53.43` `[pcc:unverified]` |
| `0.40` | `32,000` | `0.701406` | `0.452906` | `1,024.7` | `+25.49` `[pcc:unverified]` |
| `0.45` | `32,000` | `0.893750` | `0.481936` | `228.1` | `+12.26` `[pcc:unverified]` |

Once `B` crosses `p^{1/3}`, integer wrap-around `e_3 >= p` surges rapidly to `89.38%` at `alpha = 0.45`, driving `E[e_3 mod p / p]` toward the uniform `0.500` limit `[pcc:unverified]`.

### 3.2 Panel 2B — Direct Quartic `S_4^{sym}(e_1, e_2, e_3, x_Q) = 0` Vieta-Space Solves (`128,000` Queries)

| Metric | Uniform `(e_1, e_2) in F_p^2` | Small Cauchy Box `(e_1, e_2) in [0, 3B) x [0, 3B^2)` (`B = p^{0.25}`) | Interpretation `[pcc:unverified]` |
|---|---:|---:|---|
| Queries / Solved `e_3` Roots | `64,000` / `63,641` (`0.9944`/q) | `64,000` / `63,744` (`0.9960`/q) | Exact `~1.00` root/query `[pcc:unverified]` |
| `Mean(e_3 mod p / p)` | `0.500684` | `0.502100` | Completely uniform in `F_p` `[pcc:unverified]` |
| `e_3 mod p` `16`-Bin `chi^2` (`Z`) | `18.49` (`Z = +0.715`) | `15.03` (`Z = +0.128`) | `x_Q ~ p` destroys box localization `[pcc:unverified]` |
| `(1,1,1)` Splitting Rate (Exp / `Z`) | `0.16815` (`0.16653` / `Z = +1.097`) | `0.16679` (`0.16651` / `Z = +0.194`) | Exact Chebotarev `1/6` null `[pcc:unverified]` |
| `(2,1)` / `(3)` Splitting Rates | `0.49861` / `0.33293` | `0.49804` / `0.33506` | Exact Chebotarev `(1/2, 1/3)` `[pcc:unverified]` |
| Automatic `E(F_p)` Lift (`liftE / split`) | `10,701 / 10,701` (`100.0%`) | `10,632 / 10,632` (`100.0%`) | `0` twist (`F_p`-parabola theorem) `[pcc:unverified]` |
| All `3` Roots in `[0, 0.25 p)` (Exp / `Z`) | `162` (`165.59` / `Z = -0.280`) | `0` (`165.86` / `Z = -12.896`) | Uniform exact; small-box depleted `[pcc:unverified]` |
| All `3` Roots in `[0, 0.15 p)` (Exp / `Z`) | `26` (`35.76` / `Z = -1.632`) | `0` (`35.81` / `Z = -5.986`) | Anti-wrap depletion (`e_1 < 3B`) `[pcc:unverified]` |
| All `3` Roots in `[0, p^{1/3})` (Exp) | `0` (`0.0003`) | `0` (`0.0003`) | Zero Vieta-box shortcut `[pcc:unverified]` |

---

## 4. Panel 3: Live `12..18b` E2E ECDLP Benchmarks & Exact `m = 3` Free-Oracle AM-GM Ceiling (`24` Curves `[pcc:unverified]`)

All `24/24` cold prime-order curves (`6` each at `12b, 14b, 16b, 18b`) achieved `100.0%` (`72/72`) exact `[k_rec]G == Q` verification, `581/581` exact `S_4^{sym} == 0` relation checks, `581/581` exact live Vieta cubic root recoveries, and `658/658` exact `S_3 == 0` relation checks `[pcc:unverified]`.

| Bits | Mean `N` | `rho_neg_w16` Steps (`fmul`) | `vieta_s4_sym_ic` `B_s` / Trials (`t/rel` vs `6N/B^3`) | `vieta_s4_sym_ic` `fmul` (`vs rho`) | `s3_m2_ic` `fmul` | Free-Oracle AM-GM `6 sqrt(2N)` (`vs std / live rho`) `[pcc:unverified]` |
|---:|---:|---:|---|---:|---:|---|
| `12b` | `3,518` | `109.2` (`1,903`) | `16.0` / `151.8` (`8.44` vs `5.15`) | `57,102` (`32.1x`) | `100,733` | `502.5` (`6.77x` / `5.66x`) `[pcc:unverified]` |
| `14b` | `13,360` | `168.8` (`3,601`) | `22.7` / `226.8` (`10.67` vs `6.85`) | `97,444` (`39.9x`) | `197,845` | `977.9` (`6.77x` / `9.91x`) `[pcc:unverified]` |
| `16b` | `48,111` | `619.2` (`7,441`) | `30.3` / `286.0` (`11.37` vs `10.21`) | `146,102` (`25.5x`) | `457,254` | `1,851.8` (`6.77x` / `3.60x`) `[pcc:unverified]` |
| `18b` | `224,378` | `925.0` (`11,396`) | `44.7` / `621.3` (`19.21` vs `14.98`) | `360,608` (`60.6x`) | `1,306,327` | `4,007.0` (`6.77x` / `9.45x`) `[pcc:unverified]` |

- **OLS Exponents (`log2(cost)` vs `log2(N)`):** `rho_neg_w16` steps `0.4784`, `vieta_s4_sym_ic` `fmul` `0.4322` (over `12..18b` finite-`B` overhead; asymptotic pair-sum table is `Omega(p^{2/3})`), `s3_m2_ic` `fmul` `0.6300` (`Omega(p^{2/3})`) `[pcc:unverified]`.
- **Win Rate & Ratios:** `vieta_s4_sym_ic` wins `0/24` (`0.0%`) curves in `fmul`, losing across the full range `9.95x..94.93x` (`geomean = 32.37x`, `18b mean = 60.59x`) `[pcc:unverified]`. Even an idealized free `O(1)` `S_4`-oracle (`3 B^2 + 6 N / B^2 >= 6 sqrt(2 N) = 8.485 sqrt(N)`) loses unconditionally to standard Pollard rho (`1.253 sqrt(N)`) by `>= 6.77x` on `24/24` curves and to live `W = 16` Brent negation-map rho by `geomean = 5.45x` (`9.45x` at `18b`) `[pcc:unverified]`.
- **Finite-`B` Ratio `trials/rel` vs `6N/B^3`:** Mean ratio `1.408x` (`1.64x` at `12b` converging to `1.28x` at `18b`), reflecting the exact strict combinatorial inequality `6 * binom(B, 3) < B^3` proved in Lean 4 `[pcc:unverified]`.

---

## 5. Panel 4: Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization (`113` Theorems, `0 sorry` `[pcc:unverified]`)

`lean/SymmetricVietaS4.lean` builds cleanly in `1.742 s` under `leanprover/lean4:v4.34.1` with zero external packages, **`113` constructive theorems**, **`0` `sorry`**, and standard axioms only (`[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:
- **Sections 1–2 (`45` theorems):** Exact Vieta cubic & quartic expansions (`vieta_cubic_expansion`, `vieta_quartic_expansion`), root annihilation, full `S_3` permutation invariance of `(e_1, e_2, e_3)` and `S_3_raw = S_3_sym = (e_2 - A)^2 - 4 e_1 (e_3 + B)`, Coxeter-generator `S_4` invariance of `(E_1, E_2, E_3, E_4)` and any factored `S_4(E_1, E_2, E_3, E_4)`, and degree/monomial compression `12 = 3 * 4`, `51 * 10 < 540` `[pcc:unverified]`.
- **Section 3 (`18` theorems):** Archimedean Cauchy bounds (`e_1 <= 3B`, `e_2 <= 3B^2`, `e_3 <= B^3`, strict `<` forms, `max x_i <= e_1`), faithful mod-$p$ embedding when `B^3 <= p` (`archimedean_no_wrap_e3`), and wrap-around breakdown witness (`wrap_around_witness_e3`) when `p <= (B-3)(B-2)(B-1)` `[pcc:unverified]`.
- **Section 4 (`16` theorems):** Exact `6 | B(B-1)(B-2)`, `6 * binom3(B) = B(B-1)(B-2) < B^3`, `S_3` Chebotarev partition `1 + 3 + 2 = 6`, expected root count `1*3 + 3*1 + 2*0 = 6`, and `|S_4| = 24 = 6 * 4` `[pcc:unverified]`.
- **Section 5 (`34` theorems):** Exact integer `m = 3` free-oracle AM-GM identity `(3 B^4 + 6 p)^2 = (3 B^4 - 6 p)^2 + 72 p B^4`, constructive bounds `amgm_m3_ceiling_nat` (`>= 72 p B^4`), `amgm_m3_strict_gt_8_sqrt_p` (`> 64 p B^4`, i.e., `> 8 sqrt(p)`), `amgm_m3_beats_std_rho_by_6_78x` (`46 * 25 * p * B^4 < 16 * (3 B^4 + 6 p)^2`), full-Wiedemann `12 sqrt(p)` bound, charged-oracle monotonicity, cubic AM-GM `amgm3_int`, `m = 2` (`S_3`) and `m = 3` pair-table `Omega(p^{2/3})` ceilings, and `master_vieta_s4_amgm_obstruction` `[pcc:unverified]`.

---

## 6. Preregistered Prediction Audit

| Prediction | Forecast | Measured Outcome `[pcc:unverified]` | Status |
|---|---|---|---|
| **P1** | `100%` `S_4^{sym} == Res_u`, `S_4` perm, EC vanish, ArchBox, Cheb `max |Z| < 2` | `24k/24k`, `24k/24k`, `23,998/23,998`, `24k/24k` (`0` wraps), `max |Z| = 1.143` `[pcc:unverified]` | Confirmed |
| **P2** | `Pr[e_3 >= p]` `0.000` (`alpha <= 0.30`) -> `> 0.85` (`alpha = 0.45`) | `0.0000` (`<= 0.33`) -> `0.3129` (`0.36`) -> `0.7014` (`0.40`) -> `0.8938` (`0.45`) `[pcc:unverified]` | Confirmed |
| **P3** | Uniform `e_3` (`|Z| < 2.5`), Cheb `1/6` (`|Z| < 2.5`), no Vieta-box hit excess | `e3Z = +0.715/+0.128`, `splitZ = +1.097/+0.194`, `hit25Z = -0.280` (unif) & `-12.90` depletion (small-box) `[pcc:unverified]` | Confirmed |
| **P4** | `24/24` verified, `0/24` IC wins, `>= 20x` loss, free-oracle `>= 6.77x` std rho | `24/24` verified, `0/24` wins, `gm = 32.4x` (`60.6x` @ `18b`), free-oracle `>= 6.77x` std rho `[pcc:unverified]` | Confirmed |
| **P5** | Lean 4 `v4.34.1` `< 15 s`, `>= 80` theorems, `0 sorry` | `1.742 s`, `113` theorems, `0 sorry`, standard axioms only `[pcc:unverified]` | Confirmed |
