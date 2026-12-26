# Wave 73D Report: Binary Koblitz Setup-Phase Cost vs Matched `2n`-Frobenius Pollard Rho & Prime-Field `E(F_p)` Comparison

**Experiment ID:** `BIN-PRIME-KOBLITZ-SETUP-PHASE-VS-RHO-20261225` (`EXP-BPKS-001`)  
**Audited Lead:** `LEAD-ICB-koblitz-setup-phase-cost` (`oracle_class: engineering`)  
**Verdict:** **`CLOSED_ONE_TARGET_SETUP_DOMINATED`** (`falsifier_triggered = false`, `transfers_to_prime_field_fp = false`) `[pcc:unverified]`  
**Benchrec:** Clean-tree `commit_dirty: false`, `elapsed_s = 0.5204 s < 20 s`, `368/368` (`100.0%`) verified ECDLP solves `[pcc:unverified]`  
**Formal Verification:** `lean/KoblitzSetupPhaseVsRho.lean` — **`106` constructive proved Lean 4 `v4.34.1` theorems**, `0 sorry`, `0` custom axioms, `lake build` `< 10 s` `[pcc:unverified]`  
**Visuals:** [REPORT.svg](REPORT.svg) | [REPORT.pdf](REPORT.pdf)

---

## 1. Executive Summary

This study directly audits every sub-question of `LEAD-ICB-koblitz-setup-phase-cost`—which isolates the reusable target-independent setup phase (`98.5%–99.7%` of one-target cold cost `S` in Table A) as the dominant bottleneck of binary Koblitz index calculus—and contrasts binary Koblitz curves $E_a(\mathbb{F}_{2^n})$ directly against prime-field elliptic curves $E(\mathbb{F}_p)$ ($n = 1$) `[pcc:unverified]`:

1. **Panel 1 (Positive Control — Frobenius-Orbit Compression & Setup Engineering Speedup):** Across all 6 exact almost-prime Koblitz curves ($n \in \{13, 17, 19, 23\}$, $a \in \{0, 1\}$, $r \in [2{,}003, 4{,}196{,}903]$), Frobenius endomorphism laws $\tau^2 - \mu\tau + 2 = 0$ and $\tau(P) = [\lambda_\tau]P$ pass `384/384` (`100.00%`), factor-base dimension compresses by exact `2n` (`26x..46x`), and `engineered_koblitz_setup` (`2n`-orbit compression + `1LP` orbit-merged cycle harvesting + `2`-core leaf-peeling + exact sparse Wiedemann $\bmod r$) beats `naive_koblitz_setup` (unquotiented $|\mathcal{B}| = 2n K_{\text{orb}}$ + dense Gaussian elimination) by **`50.64x..311.71x`** in total counted operations, **`28.46x..49.68x`** in harvest operations, and **`15.80x..43.17x`** in wall time, with `96/96` (`100.0%`) verified `[k_rec]G == Q` `[pcc:unverified]`.
2. **Panel 2 (One-Target Setup Dominance vs Matched `2n`-Frobenius Pollard Rho & Multi-Target Break-Even `L*`):** Even after all four setup-engineering optimizations, reusable setup accounts for **`98.36%–99.50%`** of one-target cold cost (directly reproducing Table A's `98.5%–99.7%` phase share), while single-target descent runs at `0.037x–0.064x` rho (`alpha_descent = 0.3751`) `[pcc:unverified]`. Crucially, setup cost scales strictly super-`0.50` (`alpha_harvest = 0.5580`, `alpha_setup = 0.5272` across all 6 curves and `alpha_setup = 0.6166` across $n \in \{17, 19, 23\}$) vs matched `2n`-Frobenius-quotiented `W = 16` Pollard rho (`alpha_rho = 0.4569` at $n \in \{17, 19, 23\}$, `O(1)` RAM `608–688 B`, `0` restarts, `48/48` verified solves), causing one-target cold Koblitz IC to lose strictly on **`6/6` curves (`3.045x..7.455x`)** and across **`24/24` `K`-retune configurations (`min = 2.181x`)** `[pcc:unverified]`. Multi-target amortization requires **`L* > 2^{19.64}..2^{20.63}` (`0.81M–1.62M` targets) at `ECC2K-130`**, **`L* > 2^{24.86}..2^{26.08}` (`30M–71M`) at `K-163`**, and **`L* > 2^{35.80}..2^{37.49}` (`6.0e10–1.9e11`) at `K-233`** `[pcc:unverified]`.
3. **Panel 3 (Prime-Field `E(F_p)` `n = 1` Zero Frobenius Compression):** Across 8 matched `13..23b` prime-order $E(\mathbb{F}_p)$ curves (`64/64` verified cold IC solves + `64/64` verified negation Pollard rho solves), Frobenius is `100.00%` (`512/512`) trivial (`Frob(P) = P`, orbit size `1`), collapsing symmetry from `2n` to `2.00x` negation-only `[pcc:unverified]`. At matched prime order $r$, prime-field setup costs **`6.87x` (`17b`), `7.80x` (`19b`), and `13.02x` (`23b`) more** than binary Koblitz setup, scales at **`alpha_setup_fp = 0.7147`** vs **`alpha_rho_fp = 0.5288`**, and loses strictly to matched negation Pollard rho on **`8/8` curves (`4.459x..22.264x`)** using up to `1.86 MB` vs `720 B` RAM (`transfers_to_prime_field_fp = false`) `[pcc:unverified]`.

---

## 2. Panel 1 — Binary Koblitz Frobenius-Orbit Compression & Setup Engineering Reduction `[pcc:unverified]`

Every Koblitz curve $E_a(\mathbb{F}_{2^n}): y^2 + x y = x^3 + a x^2 + 1$ ($a \in \{0, 1\}$, $\mu = (-1)^{1-a}$) exhibits exact Frobenius law $\tau^2 - \mu\tau + 2 = 0$, exact eigenvalue $\lambda_\tau \bmod r$ with $\lambda_\tau^n \equiv 1 \pmod r$, exact divisibility $2n \mid (r - 1)$, and exact `2n`-fold factor-base collapse $|\mathcal{B}| / |\mathcal{B}_{\text{orb}}| = 2n$ `[pcc:unverified]`.

| Curve | `n` | `a` | Prime Order `r` | `2n` | `K_orb` | `|B|` | Peel / Core | Naive Harvest | Naive Dense LA | Eng Harvest | Eng Wiedemann LA | Total Ops Gain `[pcc:unverified]` | Harvest Gain | Wall Gain | Solves OK |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `K13_a0` | 13 | 0 | `2,003` | `26x` | 6 | 156 | `0 / 6` | `2,021` | `53,151` | `71` | `995` | **`50.64x`** | `28.46x` | `15.80x` | `16/16` |
| `K17_a1` | 17 | 1 | `65,587` | `34x` | 9 | 306 | `3 / 6` | `18,471` | `322,102` | `445` | `1,182` | **`206.55x`** | `41.51x` | `43.17x` | `16/16` |
| `K19_a0` | 19 | 0 | `130,873` | `38x` | 11 | 418 | `2 / 9` | `27,870` | `526,782` | `581` | `2,232` | **`193.88x`** | `47.97x` | `39.03x` | `16/16` |
| `K19_a1` | 19 | 1 | `262,543` | `38x` | 13 | 494 | `2 / 11` | `41,689` | `648,255` | `1,057` | `3,229` | **`159.86x`** | `39.44x` | `30.26x` | `16/16` |
| `K23_a0` | 23 | 0 | `2,095,853` | `46x` | 20 | 920 | `5 / 15` | `163,383` | `2,453,257` | `3,289` | `8,071` | **`228.89x`** | `49.68x` | `33.04x` | `16/16` |
| `K23_a1` | 23 | 1 | `4,196,903` | `46x` | 24 | 1,104 | `10 / 14` | `249,552` | `3,306,112` | `5,329` | `6,018` | **`311.71x`** | `46.83x` | `33.19x` | `16/16` |

*All Panel 1 counts, ratios, and wall-time speedups carry `[pcc:unverified]`. Frobenius exactness: `384/384` (`100.00%`); factor-base compression: `6/6` exact `2n`; verified solves: `96/96` (`48/48` naive + `48/48` engineered) `[pcc:unverified]`.*

---

## 3. Panel 2 — One-Target Koblitz Setup+Descent vs Matched `2n`-Frobenius Pollard Rho

For each Koblitz curve, 8 independent cold IC runs (`setup_harvest + setup_la_gae + descent`, zero uncharged phases; `1 GAE = 25 mod_r_ops`) are benchmarked head-to-head against 8 matched `2n`-Frobenius-quotiented `W = 16` Teske mixed adding+doubling Pollard rho solves (`O(1)` RAM, Brent cycle detection, stateless 2-cycle escape) on the exact same 48 targets `[pcc:unverified]`.

| Curve | `N_orb` | Harvest Ops | LA GAE | Setup GAE | Descent Ops | Cold GAE | `2n`-Rho Ops | Setup Share | Cold / Rho | Online / Rho | Live `L*` | RAM (IC / Rho) | Solves OK `[pcc:unverified]` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `K13_a0` | `77` | `105.5` | `36.8` | `142.3` | `2.4` | `144.6` | `47.5` | `98.36%` | **`3.045x`** | `0.050x` | `3.15` | `1.7 KiB / 608 B` | `8/8` |
| `K17_a1` | `1,929` | `460.0` | `55.3` | `515.3` | `7.6` | `522.9` | `147.1` | `98.54%` | **`3.554x`** | `0.052x` | `3.69` | `10.1 KiB / 640 B` | `8/8` |
| `K19_a0` | `3,444` | `672.5` | `93.9` | `766.4` | `9.2` | `775.7` | `145.5` | `98.81%` | **`5.331x`** | `0.064x` | `5.63` | `14.5 KiB / 656 B` | `8/8` |
| `K19_a1` | `6,909` | `1,027.0` | `110.7` | `1,137.7` | `12.0` | `1,149.7` | `208.6` | `98.96%` | **`5.511x`** | `0.058x` | `5.79` | `23.2 KiB / 656 B` | `8/8` |
| `K23_a0` | `45,562` | `3,383.8` | `258.4` | `3,642.1` | `18.2` | `3,660.4` | `491.0` | `99.50%` | **`7.455x`** | `0.037x` | `7.70` | `77.6 KiB / 688 B` | `8/8` |
| `K23_a1` | `91,237` | `5,258.5` | `412.1` | `5,670.6` | `43.6` | `5,714.2` | `811.2` | `99.24%` | **`7.044x`** | `0.054x` | `7.39` | `121.9 KiB / 688 B` | `8/8` |

*All Panel 2 means, shares, ratios, and exponents carry `[pcc:unverified]`. Verified solves: `48/48` IC + `48/48` rho (`0` rho restarts) `[pcc:unverified]`.*

- **Scaling Exponents vs `log(N_orb)`:** `alpha_harvest = 0.5580`, `alpha_setup = 0.5272` (`0.6166` in the asymptotic $n \in \{17, 19, 23\}$ regime), `alpha_cold = 0.5256`, `alpha_descent = 0.3751` (sub-`0.50` online win), vs `alpha_rho = 0.3914` (`0.4569` at $n \in \{17, 19, 23\}$) `[pcc:unverified]`.
- **Factor-Base `K`-Retune Audit (`LEAD-ICB-koblitz-setup-phase-cost` lever):** Sweeping `K_orb` across `{0.5, 1.0, 1.5, 2.0} x K_orb` (`24` configurations, `48/48` verified) confirms that **no `K` choice beats matched `2n`-Frobenius Pollard rho** (`min cold_over_rho = 2.181x` at `K17_a1` `0.5x`; at `K23_a1`, `0.5x -> 3.718x`, `1.0x -> 6.159x`, `1.5x -> 7.840x`, `2.0x -> 13.336x`) `[pcc:unverified]`. This directly matches our Lean 4 No-`K`-Retune Escape Theorem (`no_k_retune_escape_all_k`, `owner_ruling_k4_setup_gap`) `[pcc:unverified]`.

### Multi-Target Amortization Threshold `L* = Cost_setup / Cost_rho` `[pcc:unverified]`

| Standardized Curve | `n` | `log2(r)` | `log2(N_orb)` | Koblitz `log2(Setup)` (Asym / Emp) | Koblitz `log2(Rho)` (Asym / Emp) | Koblitz `log2(L*)` (Asym / Emp) | Koblitz `L*` Targets (Asym / Emp) | Matched `E(F_p)` `log2(L*)` (`n=1`) | `F_p` Setup Penalty |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ECC2K-130` | 131 | `129.0` | `120.97` | `81.44b / 76.89b` | `60.81b / 57.25b` | **`20.63b / 19.64b`** | **`1.62e6 / 8.15e5`** | `21.80b` (`3.65e6`) | `+4.69 bits` (`25.8x`) |
| `K-163` | 163 | `162.0` | `153.65` | `103.23b / 97.05b` | `77.15b / 72.19b` | **`26.08b / 24.86b`** | **`7.07e7 / 3.04e7`** | `27.30b` (`1.65e8`) | `+4.90 bits` (`29.9x`) |
| `K-233` | 233 | `231.0` | `222.14` | `148.88b / 139.28b` | `111.39b / 103.48b` | **`37.49b / 35.80b`** | **`1.93e11 / 5.99e10`** | `38.80b` (`4.79e11`) | `+5.24 bits` (`37.8x`) |

*All extrapolated bit counts and break-even target counts carry `[pcc:unverified]`. One-target (`L = 1`) Koblitz IC sits `19.6–37.5` bits below its multi-target break-even threshold `[pcc:unverified]`.*

---

## 4. Panel 3 — Prime-Field `E(F_p)` (`n = 1`) Comparison: Zero Frobenius Compression

Eight ordinary prime-order $E(\mathbb{F}_p)$ curves spanning `13..23b` (`64/64` verified cold IC solves + `64/64` verified matched negation-only `W = 16` Pollard rho solves) directly prove that prime-field curves lose the entire $n$-fold Frobenius setup compression (`2n -> 2` negation-only) `[pcc:unverified]`.

| Curve | Bits | Prime `p` | Order `r` | `N_orb = (r-1)/2` | Frob Trivial | Comp | Setup GAE | Descent Ops | Neg-Rho Ops | Setup Share | Cold / Rho | RAM (IC / Rho) | Solves OK `[pcc:unverified]` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `FP13_1` | `13b` | `5,003` | `5,081` | `2,540` | `64/64` | `2.00x` | `632.3` | `12.1` | `141.0` | `98.12%` | **`4.570x`** | `13.2 KiB / 720 B` | `8/8` |
| `FP13_2` | `13b` | `7,919` | `7,933` | `3,966` | `64/64` | `2.00x` | `796.8` | `7.4` | `180.4` | `99.08%` | **`4.459x`** | `16.9 KiB / 720 B` | `8/8` |
| `FP17_1` | `17b` | `65,701` | `65,713` | `32,856` | `64/64` | `2.00x` | `3,542.1` | `22.0` | `332.6` | `99.38%` | **`10.715x`** | `75.2 KiB / 720 B` | `8/8` |
| `FP17_2` | `17b` | `98,317` | `97,987` | `48,993` | `64/64` | `2.00x` | `4,603.2` | `22.5` | `431.8` | `99.51%` | **`10.714x`** | `98.0 KiB / 720 B` | `8/8` |
| `FP19_1` | `19b` | `262,543` | `262,541` | `131,270` | `64/64` | `2.00x` | `8,869.2` | `33.1` | `1,141.8` | `99.63%` | **`7.797x`** | `192.2 KiB / 720 B` | `8/8` |
| `FP19_2` | `19b` | `393,241` | `393,847` | `196,923` | `64/64` | `2.00x` | `12,661.0` | `26.8` | `1,009.4` | `99.79%` | **`12.570x`** | `272.4 KiB / 720 B` | `8/8` |
| `FP23_1` | `23b` | `4,196,903` | `4,198,111` | `2,099,055` | `64/64` | `2.00x` | `73,828.4` | `70.0` | `6,325.6` | `99.91%` | **`11.682x`** | `1,564 KiB / 720 B` | `8/8` |
| `FP23_2` | `23b` | `5,242,883` | `5,241,319` | `2,620,659` | `64/64` | `2.00x` | `86,909.3` | `178.1` | `3,911.5` | `99.80%` | **`22.264x`** | `1,815 KiB / 720 B` | `8/8` |

*All Panel 3 counts, ratios, and exponents carry `[pcc:unverified]`. Prime-field OLS slopes: `alpha_setup_fp = 0.7147` vs `alpha_rho_fp = 0.5288`; matched prime-order setup penalty `FP/Koblitz = 6.87x (17b), 7.80x (19b), 13.02x (23b)` `[pcc:unverified]`.*

---

## 5. Formal Verification Summary (`lean/KoblitzSetupPhaseVsRho.lean`)

Zero-dependency core Lean 4 (`v4.34.1`, `lake build` `< 10 s`, **`106` proved theorems**, `0 sorry`, `0` custom axioms, standard axioms `[propext, Classical.choice, Quot.sound]` only) formalizes `[pcc:unverified]`:

1. **Koblitz Frobenius Algebra & $\mathbb{Z}[\tau]$ Norm Ring:** `ztau_char_poly_eq_zero`, `ztau_norm_mul`, `ztau_norm_nonneg`, `ztau_norm_zero_iff` (`4 N(a + b\tau) = (2a + \mu b)^2 + 7 b^2`).
2. **Exact Lucas Group Orders & Orbit Divisibility:** `koblitz_order_K13_a0` through `koblitz_order_K23_a1`, `orbit_div_K13_a0` through `orbit_div_K23_a1`, and `eig_char_*` / `eig_ord_*` across all 6 study curves.
3. **`2n`-Orbit Compression, Log Transport & `1LP` Merge Soundness:** `fb_compression_ratio_exact`, `logTransport_step`, `logTransport_compose`, `logTransport_periodic`, `orbit_merge_1lp_sound`, `direct_smooth_hit_sound`, `descent_recovery_sound`.
4. **`2`-Core Leaf-Peeling, Sparse Wiedemann & Dense LA Compression:** `leaf_peel_backsub_sound`, `wiedemann_minpoly_inversion`, `dense_naive_la_cubic`, `dense_vs_sparse_la_speedup` ($\ge 8 n^3$ linear-algebra compression ratio) `[pcc:unverified]`.
5. **One-Target Super-`0.50` Dominance & No-`K`-Retune Escape:** `setup_balance_am_gm`, `no_k_retune_escape_all_k`, `owner_ruling_k4_setup_gap`, `super_half_dominates_sqrt`, `koblitz_two_thirds_beats_any_constant_times_sqrt`, `constant_cut_cannot_overcome_super_half`, `setup_share_99_pct` `[pcc:unverified]`.
6. **Multi-Target Threshold `L*` & Prime-Field `n = 1` Triviality:** `amortization_iff`, `l_star_diverges_unboundedly`, `l_star_bound_ecc2k130/k163/k233`, `prime_field_compression_ratio`, `fp_orbit_space_inflation`, `fp_frob_trivial_FP13_1..FP23_2`, `fermat_trivial_frob_small_primes`, and `wave73d_unified_synthesis` `[pcc:unverified]`.

---

## 6. Resolution of `LEAD-ICB-koblitz-setup-phase-cost` & Prediction Scorecard `[pcc:unverified]`

| Prediction | Outcome | Measured Evidence `[pcc:unverified]` |
| :--- | :---: | :--- |
| **P1** (Frobenius law & `2n` compression) | **CONFIRMED** | `384/384` (`100.00%`) Frobenius exact; `6/6` exact `2n` compression (`26x..46x`) `[pcc:unverified]`. |
| **P2** (`engineered` vs `naive` setup gain) | **CONFIRMED** | `50.64x..311.71x` total ops, `28.46x..49.68x` harvest, `15.80x..43.17x` wall; `96/96` solved `[pcc:unverified]`. |
| **P3** (Setup share, super-`0.50` scaling, `K`-retune) | **CONFIRMED** | `98.36%–99.50%` setup share; `alpha_setup = 0.5272` (`0.6166` at $n=17..23$); `6/6` curves & `24/24` `K`-retunes strictly slower than `2n`-rho (`min = 2.181x`) `[pcc:unverified]`. |
| **P4** (Multi-target threshold `L*`) | **CONFIRMED** | `ECC2K-130`: `L* > 8.15e5` (`19.64b..20.63b`); `K-163`: `L* > 3.04e7` (`24.86b..26.08b`); `K-233`: `L* > 5.99e10` (`35.80b..37.49b`) `[pcc:unverified]`. |
| **P5** (Prime-field `E(F_p)` `n=1` zero transfer) | **CONFIRMED** | `512/512` (`100.00%`) trivial Frobenius, `2.00x` compression only, `alpha_setup_fp = 0.7147`, `8/8` curves lose to negation rho (`4.459x..22.264x`), `64/64` solved `[pcc:unverified]`. |
| **P6** (Lean 4, runtime, Otto audit & lint) | **CONFIRMED** | `106` Lean 4 theorems (`0 sorry`), `0.5204 s < 20 s` clean-tree benchrec, Otto audit exit `0`, lint-prose exit `0` `[pcc:unverified]`. |

**Disposition for `LEAD-ICB-koblitz-setup-phase-cost`:** Constant-factor setup engineering genuinely cuts naive Koblitz setup by orders of magnitude (`50.6x–311.7x` ops) `[pcc:unverified]`, but cannot alter the super-`0.50` setup exponent (`alpha_setup > 0.50` vs `alpha_rho ~ 0.50`) `[pcc:unverified]`. Consequently, one-target (`L = 1`) Koblitz IC remains strictly dominated by matched `O(1)`-RAM `2n`-Frobenius Pollard rho at all sizes and under all factor-base `K` retunes, with the gap widening to `L* > 10^6..10^{11}` targets at standardized Koblitz sizes and worsening further on prime-field `E(F_p)` where Frobenius compression vanishes completely `[pcc:unverified]`.
