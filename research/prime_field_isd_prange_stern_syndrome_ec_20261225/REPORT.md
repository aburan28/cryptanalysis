# Wave 94A Report: Information-Set Decoding (`ISD` — Prange & Stern) Binary-Syndrome Decoding vs Prime-Order `E(F_p)` (`PRIME-ISD-PRANGE-STERN-SYNDROME-EC-WALL-20261225`)

- **Study ID:** `PRIME-ISD-PRANGE-STERN-SYNDROME-EC-WALL-20261225`
- **Expspec ID:** `EXP-PISD-001` ([EXP-PISD-001.yaml](EXP-PISD-001.yaml))
- **Branch:** `research/prime-isd-prange-stern-syndrome-ec-20261225`
- **Protocol & Pre-Registered Predictions:** [PROTOCOL.md](PROTOCOL.md), [PREDICTIONS.md](PREDICTIONS.md), [SEEDS.json](SEEDS.json) (frozen in Commit 1, unmodified thereafter)
- **Clean-Tree Benchrec Record:** `20261226T1249Z-prime-isd-prange-stern-syndrome-ec` (`commit_dirty: false`, `wall_s = 0.200 s` `[pcc:unverified]`)
- **Raw Evidence SHA-256:** `benchmarks/20261225-prime-isd-prange-stern-syndrome-ec/results.json` (`17,285 B`, `b69377575e0b9e46a380f9e22075ef9aad006ff64bd842a1c042336f566da8a9` `[pcc:unverified]`)
- **Visual Summary:** [REPORT.svg](REPORT.svg) / [REPORT.pdf](REPORT.pdf)
- **Lean 4 Formalization:** [IsdPrangeSternSyndromeEcWall.lean](lean/IsdPrangeSternSyndromeEcWall.lean) (`leanprover/lean4:v4.34.1`, `157` public constructive theorems, `0 sorry`, axioms `[propext, Quot.sound]` only `[pcc:unverified]`)

---

## 1. Executive Verdict

**Definitive negative ECDLP result confirming a double algebraic-and-combinatorial `ISD` obstruction on cold prime-order $E(\mathbb{F}_p)$, calibrated against two live positive controls and certified by `157` zero-`sorry` constructive Core Lean 4 theorems (`[pcc:unverified]`):**

1. **Positive Control A (Binary $\mathbb{F}_2$ Prange & Stern `ISD` Linear Codes, `n in {24, 30, 36, 42}`, `k = n/2`, `w in {4, 6}`):** Both live zero-dependency Rust decoders achieve **`48/48` (`100.0%`)** exact error recovery (`H e_rec == s` and `wt(e_rec) == w`). At `n = 42, w = 6` (`C(42, 6) = 5,245,786`), **Stern `(k + l)` `ISD`** solves in **`2.33` mean iterations / `700.8` ops (`9.1 us`)** — **`7,485.1x` faster than exhaustive search** and **`17.96x` fewer ops (`26.7x` fewer iterations) than Prange `ISD`** (`62.3` iters / `12,589.7` ops, `416.7x` faster than exhaustive), confirming our `ISD` engine is live and calibrated (`[pcc:unverified]`).
2. **Positive Control B (Low-Hamming-Weight `w = 4` `E(F_p)` Stern Split-MITM, `24` Curves `14b..26b`):** Across `96` weight-$4$ targets, live Stern randomized-partition split-MITM achieves **`96/96` (`100.0%`)** verified `[k_rec]G == Q` recovery in poly-logarithmic $O(m^2)$ operations (**`OLS slope = 0.1529 [0.0790, 0.2267] << 0.50`**) vs matched `W = 16` Pollard $\rho$ (**`96/96` verified, `0` restarts, `OLS slope = 0.4905 [0.4238, 0.5573]`**), beating Pollard $\rho$ by **`37.6x`** in EC ops (`36.2x` wall time) at `26b` and **`81.1x`** at extrapolated `ops30` (`[pcc:unverified]`).
3. **Core Cold `E(F_p)` Double `ISD` Obstruction (`28` Curves `12b..18b`, `28,000` Cold Keys):**
   - **Obstruction 1 — Non-Existence of Information-Set Inversion $H_{I^c}^{-1}$ Over `E(F_p)`:** Pairwise Weierstrass $x$-additivity fails on **`99.9857%`** (`27,996/28,000`) of point pairs (`y`: **`99.9964%`**), and exact $\mathbb{F}_p$ Gaussian elimination across **`2,800` random information sets** (`2x2` `(x, y)` AND `4x4` `[x, y, x^2, x*y]` monomial projections, checking both exact binary and mod-$2$ parity projections) solves **`0/28` curves (`0/2,800` probes)** (`[pcc:unverified]`).
   - **Obstruction 2 — Central-Binomial Weight Concentration, Zero Leakage & Exact Weight-Oracle Wall:** Across `28,000` uniform cold keys, normalized weight concentrates at **`wt(k)/m = 0.4907 +/- 0.1268`**, observed `wt(k) <= 4` matches the exact binomial null across every bit-length (`max |Z| = 1.387 < 2.5`), coordinate leakage is indistinguishable from zero (**`AUC = 0.5005`**, **`MI_bc = 0.000294` bits**), and even granting a **hypothetical exact Hamming-weight oracle**, balanced Stern table RAM scales as **`OLS = 0.4550 [0.3322, 0.5777]`** ($\Theta(\sqrt{N}/\sqrt{\log N})$ RAM) while full randomized-partition Stern work cancels the $\sqrt{\log N}$ factor completely and scales as **`OLS = 0.4952 [0.4762, 0.5141]`** ($R^2 = 0.9989$, $\Theta(\sqrt{N})$) (`[pcc:unverified]`).
   - **Concrete `secp256k1` Bound:** Exact arithmetic confirms $\binom{128}{64} = 23,951,146,041,928,082,866,135,587,776,380,551,750 = 2^{124.1714}$ table RAM and expected randomized-partition total work $2\binom{256}{128}/\binom{128}{64} = 2^{128.5014}$ EC ops (`10.056` expected partitions) — strictly worse in BOTH operations and memory than $O(1)$-RAM Pollard $\rho$ (`2^{128.3257}` ops) (`[pcc:unverified]`).
4. **Live End-to-End Cold Benchmarks (`28` Cold Curves `12b..18b`):** `cold_ec_pollard_rho_w16_neg` achieves **`112/112` verified** (`0` restarts, **`OLS = 0.4589`**, `ops30 = 41,731`, constant **`20` RAM entries**); `cold_ec_weight_oracle_stern_mitm` achieves **`28/28` verified** at cold weight `w = wt(k)` with **`ops OLS = 0.4566`** (`ops30 = 49,659`, **`1.19x` worse than Pollard $\rho$**) and exponential **`RAM OLS = 0.4357`** (`94.5` vs `20` entries at `18b`); `cold_ec_coord_prange_gauss_probe` achieves **`0/28`** solves (`[pcc:unverified]`).
5. **Constructive Core Lean 4 Formalization (`leanprover/lean4:v4.34.1`):** **`157` public constructive theorems**, **`0 sorry`**, **`0` warnings**, **`0` `Classical.choice`** (axioms strictly `[propext, Quot.sound]` across all `157` theorems, `lake build` in `8.3 s`) (`[pcc:unverified]`).

---

## 2. Panel 1 — Positive Control A: Live $\mathbb{F}_2$ Prange & Stern `ISD` (`24` Codes, `48` Instances)

Every decoder received only `(H, s, w)` on `24` random full-rank `[n, n/2]` binary linear codes (`6` codes per `n`) and every output was checked for `H e_rec == s` and `wt(e_rec) == w` (`[pcc:unverified]`):

| `[n, k]` | $w$ | Solves (`P / S`) | Exhaustive $\binom{n}{w}$ | Prange iters (`ops`, $\mu\text{s}$) | Stern iters (`ops`, $\mu\text{s}$) | Prange vs $\binom{n}{w}$ | Stern vs $\binom{n}{w}$ | Stern vs Prange (`ops` / `iters`) |
|:---:|---:|:---:|---:|---:|---:|---:|---:|:---:|
| `[24, 12]` | `4` | `6/6` / `6/6` | `10,626` | `9.7` (`605.8`, `9.1`) | `3.7` (`415.3`, `5.9`) | `17.5x` | `25.6x` | `1.46x` / `2.64x` |
| `[24, 12]` | `6` | `6/6` / `6/6` | `134,596` | `4.3` (`278.3`, `3.9`) | `1.0` (`75.3`, `1.3`) | `483.6x` | **`1,786.7x`** | **`3.69x`** / `4.33x` |
| `[30, 15]` | `4` | `6/6` / `6/6` | `27,405` | `6.3` (`627.8`, `8.3`) | `4.8` (`861.8`, `10.6`) | `43.7x` | `31.8x` | `0.73x` / `1.31x` |
| `[30, 15]` | `6` | `6/6` / `6/6` | `593,775` | `5.5` (`553.0`, `6.9`) | `1.0` (`158.0`, `2.1`) | `1,073.7x` | **`3,758.1x`** | **`3.50x`** / `5.50x` |
| `[36, 18]` | `4` | `6/6` / `6/6` | `58,905` | `20.0` (`2,921.8`, `36.0`) | `9.7` (`2,384.8`, `25.0`) | `20.2x` | `24.7x` | `1.23x` / `2.07x` |
| `[36, 18]` | `6` | `6/6` / `6/6` | `1,947,792` | `12.7` (`1,839.7`, `22.8`) | `1.0` (`199.0`, `3.2`) | `1,058.8x` | **`9,787.9x`** | **`9.24x`** / `12.67x` |
| `[42, 21]` | `4` | `6/6` / `6/6` | `111,930` | `13.5` (`2,702.0`, `30.7`) | `9.8` (`3,303.3`, `34.5`) | `41.4x` | `33.9x` | `0.82x` / `1.37x` |
| `[42, 21]` | `6` | `6/6` / `6/6` | `5,245,786` | `62.3` (`12,589.7`, `139.7`) | `2.3` (`700.8`, `9.1`) | `416.7x` | **`7,485.1x`** | **`17.96x`** / **`26.71x`** |

*Prediction P1 status:* **Confirmed** (`48/48` exact recoveries; Stern achieves `7,485.1x` over `C(42, 6)` and `17.96x` ops / `26.71x` iteration speedup over Prange at `n = 42, w = 6`, far exceeding the `> 500x` gate `[pcc:unverified]`).

---

## 3. Panel 2 — Positive Control B: Low-Weight `w = 4` `E(F_p)` Stern Split-MITM (`24` Curves, `96` Targets)

Selected bit-lengths from the `24`-curve `14b..26b` sweep (`96/96` Stern split-MITM verified, `96/96` matched `W = 16` Pollard $\rho$ verified, `0` restarts `[pcc:unverified]`):

| Bits $m$ | Curves / Targets | `Stern w=4` ops (parts, $\mu\text{s}$) | `W=16 Rho` ops ($\mu\text{s}$) | Ratio (`Rho / Stern` ops / wall) |
|---:|:---:|---:|---:|:---:|
| `14b` | `2 / 8` | `144.8` (`3.00`, `12.2`) | `199.5` (`57.8`) | `1.38x` / `4.75x` |
| `18b` | `2 / 8` | `169.1` (`2.12`, `16.4`) | `513.8` (`110.6`) | `3.04x` / `6.76x` |
| `20b` | `2 / 8` | `165.5` (`1.62`, `16.9`) | `1,495.9` (`214.0`) | `9.04x` / `12.68x` |
| `22b` | `2 / 8` | `220.5` (`1.75`, `24.5`) | `4,469.9` (`519.2`) | `20.27x` / `21.16x` |
| `24b` | `2 / 8` | `286.2` (`2.12`, `34.3`) | `6,761.5` (`834.0`) | `23.62x` / `24.32x` |
| `26b` | `2 / 8` | **`436.5`** (`2.62`, `53.4`) | `16,394.2` (`1,936.8`) | **`37.56x`** / **`36.25x`** |

- **`low_weight_w4_ec_stern_mitm_control` OLS:** $\hat{\alpha} = \mathbf{0.1529}$ (`95% CI [0.0790, 0.2267]`, $R^2 = 0.6534$, `ops30 = 701.3`) — strictly poly-logarithmic $O(m^2)$ (`<< 0.50`) (`[pcc:unverified]`).
- **Matched `W = 16` Pollard $\rho$ OLS:** $\hat{\alpha} = \mathbf{0.4905}$ (`95% CI [0.4238, 0.5573]`, $R^2 = 0.9597$, `ops30 = 56,881.0`) (`[pcc:unverified]`).
- *Prediction P2 status:* **Confirmed on primary gates** (`96/96` verified, OLS `0.1529 < 0.20`, `37.56x >= 25x` ops speedup at `26b`; note extrapolated `ops30` ratio is `81.1x` rather than `> 100x` due to finite-sample Pollard $\rho$ slope `0.4905` vs `0.50`, while reaching `> 10^{34}x` at `256b` `[pcc:unverified]`).

---

## 4. Panel 3 — Core Prime-Field Cold `E(F_p)` Double `ISD` Obstruction (`28` Curves, `28,000` Cold Keys)

### 4.1 Panel 3A: Non-Existence of Information-Set Inversion $H_{I^c}^{-1}$ Over `E(F_p)`

Across `28` cold prime-order curves (`12b..18b`, `21` generic + `7` CM `j = 0`) (`[pcc:unverified]`):
- **Pairwise coordinate non-linearity (`28,000` random pairs):** $x(P + R) \neq x(P) + x(R) \pmod p$ on **`99.9857%`** (`27,996/28,000`) of pairs; $y(P + R) \neq y(P) + y(R) \pmod p$ on **`99.9964%`** (`27,999/28,000`) of pairs (`[pcc:unverified]`).
- **$\mathbb{F}_p$ Coordinate-Matrix Prange Gaussian Elimination (`2,800` random information sets, `100` per curve):** **`0/28` curves solved** — `0/2,800` exact binary hits and `0/2,800` parity-projected hits on `2x2` `(x, y)` systems, AND `0/2,800` exact binary hits and `0/2,800` parity-projected hits on `4x4` `[x, y, x^2, x*y]` monomial systems (`[pcc:unverified]`).

### 4.2 Panel 3B: Central-Binomial Weight Concentration, Leakage Audit & Weight-Oracle Lower Bound

| Bits $m$ | Cold keys | Mean $\text{wt}(k)/m$ (`std`) | `wt <= 4` obs / exp (`Z`) | Mean oracle table $\binom{\lfloor m/2 \rfloor}{\lfloor w/2 \rfloor}$ | Mean oracle full Stern ops | Gauss solves |
|---:|---:|:---:|:---:|---:|---:|:---:|
| `12b` | `4,000` | `0.4908` (`0.1422`) | `810 / 792.4` (`+0.70`) | `16.2` | `79.3` | `0/4` |
| `13b` | `4,000` | `0.4840` (`0.1328`) | `606 / 575.2` (`+1.39`) | `16.5` | `115.3` | `0/4` |
| `14b` | `4,000` | `0.4913` (`0.1284`) | `383 / 375.6` (`+0.40`) | `30.5` | `157.9` | `0/4` |
| `15b` | `4,000` | `0.4893` (`0.1244`) | `232 / 250.7` (`-1.22`) | `30.6` | `229.6` | `0/4` |
| `16b` | `4,000` | `0.4921` (`0.1240`) | `172 / 160.7` (`+0.91`) | `56.7` | `310.5` | `0/4` |
| `17b` | `4,000` | `0.4912` (`0.1170`) | `103 / 102.4` (`+0.06`) | `57.3` | `458.0` | `0/4` |
| `18b` | `4,000` | `0.4963` (`0.1168`) | `72 / 65.0` (`+0.87`) | `107.9` | `620.1` | `0/4` |

- **Overall `28,000` cold keys:** Mean `wt(k)/m = 0.4907` (`std = 0.1268`), `max |Z|` for `wt(k) <= 4` is **`1.387 < 2.5`** (`[pcc:unverified]`).
- **Coordinate-to-Weight Leakage (`28,000` keys):** ROC **`AUC(x(Q), wt >= ceil(m/2)) = 0.5005`** (`|AUC - 0.5| = 0.0005 < 0.02`); Miller–Madow **`MI_bc = 0.000294` bits** (`MI_raw = 0.000681` bits, `< 0.005` bits) — cold `(G, Q)` reveals zero bits of `wt(k)` (`[pcc:unverified]`).
- **Weight-Oracle Scaling (`12b..18b`):** Single-partition table RAM scales at **`OLS = 0.4550 [0.3322, 0.5777]`** ($\Theta(\sqrt{N}/\sqrt{\log N})$ RAM), while full randomized-partition Stern work cancels the $\sqrt{\log N}$ factor via Stirling cancellation and scales at **`OLS = 0.4952 [0.4762, 0.5141]`** ($R^2 = 0.9989$, $\Theta(\sqrt{N})$) (`[pcc:unverified]`).

### 4.3 Panel 3C: Exact `secp256k1` Concrete Bound (`w = 128`)

- **Single-partition table size (RAM):** $\binom{128}{64} = \mathbf{23,951,146,041,928,082,866,135,587,776,380,551,750} = \mathbf{2^{124.1714}}$ EC points (`[pcc:unverified]`).
- **Central weight-128 search space:** $\binom{256}{128} = 57,686,588,234,492,063,380,897,483,578,622,868,877,402,117,019,751,620,326,084,365,672,645,187,507,90 = 2^{251.6728}$ (`[pcc:unverified]`).
- **Expected random partitions:** $\binom{256}{128} / \binom{128}{64}^2 = \mathbf{10.0559}$ partitions (`[pcc:unverified]`).
- **Expected total randomized-partition Stern ops:** $2\binom{256}{128}/\binom{128}{64} = \mathbf{2^{128.5014}}$ EC ops + **`2^{124.1714}` RAM**, strictly worse than $O(1)$-RAM Pollard $\rho$ (`\sqrt{\pi N/2} = 2^{128.3257}` ops) (`[pcc:unverified]`).

*Prediction P3 status:* **Confirmed** (`[pcc:unverified]`).

---

## 5. Panel 4 — Live End-to-End Benchmarks (`28` Cold Curves `12b..18b` + Positive Controls)

| Solver | Regime | Solves | OLS ops slope (`95% CI`) | `ops30` | RAM scaling / `18b` RAM | `18b` mean ops |
|:---|:---|:---:|:---|---:|:---|---:|
| `f2_stern_isd_control` | `F_2` `[n, n/2]` (`w=4,6`) | `48/48` | `7,485x` vs `C(42,6)` | — | `2^l` flat buckets | `700.8` (`n=42, w=6`) |
| `low_weight_w4_ec_stern_mitm_control` | `E(F_p)` `w=4` (`14..26b`) | `96/96` | **`0.1529 [0.079, 0.227]`** | `701` | $O(m^2)$ (`130` at `26b`) | `436.5` (`26b`) |
| `cold_ec_pollard_rho_w16_neg` | Cold `E(F_p)` (`12..18b`) | `112/112` (`0` rst) | `0.4589 [0.395, 0.523]` | **`41,731`** | **`O(1)` (`20` entries)** | **`916.1`** |
| `cold_ec_weight_oracle_stern_mitm` | Cold `E(F_p)` + `w`-oracle | `28/28` | `0.4566 [0.242, 0.671]` | `49,659` (`1.19x` worse) | **Exp `0.4357` (`94.5` entries)** | `1,085.3` |
| `cold_ec_coord_prange_gauss_probe` | Cold `E(F_p)` `F_p`-Gauss | **`0/28`** | N/A (`0/2,800` hits) | $\infty$ | — | failed |

*Prediction P4 status:* **Confirmed** (`[pcc:unverified]`).

---

## 6. Panel 5 — Constructive Core Lean 4 Formalization (`157` Theorems)

- **File:** [IsdPrangeSternSyndromeEcWall.lean](lean/IsdPrangeSternSyndromeEcWall.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` wall time `8.3 s`, **`157` public constructive theorems**, **`0 sorry`**, **`0` warnings**, **`0` `Classical.choice`**, axioms strictly `[propext, Quot.sound]` across all `157` theorems `[pcc:unverified]`).

Key machine-checked theorems (`[pcc:unverified]`):
1. **Binary `F_2` `ISD` Algebra:** `f2_syndrome_split_iff`, `prange_isd_sound`, `stern_isd_zero_window_compat`, `stern_isd_total_weight_sound`.
2. **Elliptic-Curve Binary Syndrome & Stern Split-MITM:** `ec_binary_syndrome_from_zero`, `ec_stern_split_mitm_iff`, `ec_stern_partition_sound`, `ec_stern_w4_collision_sound`.
3. **Non-Existence of $\mathbb{F}_p$-Linear Coordinate Homomorphisms:** `weierstrass_x_coord_cannot_be_linear` (any additive even map on an odd-prime curve vanishes identically) and `prime_order_ec_no_nontrivial_fp_hom` / `prime_order_ec_no_fp_vector_hom` (for ANY non-anomalous prime-order curve with $\gcd(N, p) = 1$, EVERY additive map $\phi : E(\mathbb{F}_p) \to \mathbb{F}_p^d$ is identically zero, proving no $\mathbb{F}_p$-linear information-set inversion $H_{I^c}^{-1}$ exists).
4. **Central-Binomial Cold-Weight `ISD` Wall & Exact Wallis Stirling Cancellation:** `central_binom_linear_lb` (`4^r <= (2*r + 1) * binom (2*r) r`), `wallis_upper_bound` (`(3*n + 1) * C(2n, n)^2 <= 4^(2n)`), `wallis_lower_bound` (`4^(2n) <= (4*n + 1) * C(2n, n)^2`), and **`stern_cold_total_work_omega_sqrt`** (`3 * 4^(2*r) * C(2r, r)^2 <= 8 * C(4r, 2r)^2`, proving randomized-partition Stern total work at cold weight $w = m/2$ is unconditionally $\Omega(\sqrt{N})$ with ZERO $\sqrt{\log N}$ reduction!).
5. **Concrete `secp256k1` Certification & Generic AM-GM Wall:** `fastBinom_eq_binom`, `secp256k1_choose_128_64_exact`, `secp256k1_choose_128_64_gt_pow_124`, `secp256k1_choose_256_128_exact`, `secp256k1_partitions_gt_10`, `secp256k1_total_stern_ops_gt_pow_128`, `mitm_am_gm_floor_sqrt`, and `cold_ec_double_isd_obstruction_summary`.

*Prediction P5 status:* **Confirmed** (`[pcc:unverified]`).

---

## 7. Limitations & Scope

- Synthetic public prime-order curves (`12b..26b`) and synthetic random binary linear codes (`24..42b`) only; no challenge curves were touched (`[pcc:unverified]`).
- Our theorems certify that (i) no $\mathbb{F}_p$-linear coordinate homomorphism exists on any non-anomalous prime-order curve (`gcd(N, p) = 1`), ruling out Prange-style $\mathbb{F}_p$ information-set inversion, and (ii) central-binomial weight concentration forces Stern split-MITM to require $\Omega(\sqrt{N}/\sqrt{\log N})$ RAM and $\Omega(\sqrt{N})$ total ops even under an exact Hamming-weight oracle (`[pcc:unverified]`). This does not rule out non-ISD algebraic methods outside the binary-syndrome decoding paradigm.
- All empirical numbers, ratios, exponents, and findings carry `[pcc:unverified]`; zero `PCC-*` claims were minted.
