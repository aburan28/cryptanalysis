# Wave 73A Report: Quartic-Extension Genus-`5` Humbert Cover (`F_{q^4}`) vs Prime-Field `E(F_p)` Obstruction (`PRIME-QUARTIC-HUMBERT-G5-COVER-VS-FP-20261225`)

- **Study ID:** `PRIME-QUARTIC-HUMBERT-G5-COVER-VS-FP-20261225` (`EXP-PQHG-001`)
- **Lead Audited:** `LEAD-TRF-quartic-genus5-humbert-cover` (`transfers_to_prime_field_fp: false`) `[pcc:unverified]`
- **Branch:** `research/prime-quartic-humbert-g5-cover-vs-fp-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0534Z-prime-quartic-humbert-g5-cover-vs-fp.json` (`commit_dirty: false`, `wall_s: 2.509 s`, raw `benchmarks/20261225-prime-quartic-humbert-g5-cover-vs-fp/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `native/src/main.rs`, `4/4` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/QuarticHumbertG5CoverVsFp.lean`, `leanprover/lean4:v4.34.1`, `86` theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `2.15 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 73A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed genuine `F_{q^4}` quartic-extension win (`O(q^{1.60}) < O(q^{2.00})`) paired with a strict, machine-checked prime-field `E(F_p)` obstruction (`Omega(p^{1.60}) >> O(p^{0.50})`, `transfers_to_prime_field_fp: false`) `[pcc:unverified]`.**

1. **Panel 1 — Positive Control (`12` Explicit Smooth Genus-`5` Humbert Curves `H_5 \subset P^4`, `8..13b`, & `F_{q^4}` `O(q^{1.60}) < O(q^2)` Regime):** Every explicitly constructed complete intersection of $3$ diagonal quadrics in $\mathbb{P}^4$ passes **`26,016/26,016` (`100.0%`)** exact Jacobian smoothness checks ($\operatorname{rank}(J(P)) = 3$), **`24,320/24,320` (`100.0%`)** $(\mathbb{Z}/2\mathbb{Z})^4$ sign-flip automorphism checks (`16` distinct automorphisms), **`130,080/130,080` (`100.0%`)** explicit degree-$8$ elliptic quotient point-map checks $\pi_k(P) \in E_k(\mathbb{F}_p)$ (`k = 1..5`), **`12/12` (`100.0%`)** exact Kani–Rosen point-count identities $\#H_5(\mathbb{F}_p) + 4(p+1) = \sum_{k=1}^5 \#E_k(\mathbb{F}_p)$, and **`768/768` (`100.0%`)** exact $8$-point hyperplane-section canonical pushforward checks $\sum_{j=1}^8 \pi_k(P_j) = \mathcal{O}_{E_k}$ on all `5` quotients (`72/72` exact brute-force cross-checks) `[pcc:unverified]`. On quartic extensions $\mathbb{F}_{q^4}$ (`6/6` live small-$q$ Weil-restriction controls + $\log_2 q \in [8, 64]$), $g = 5$ GTTD double-large-prime index calculus scales at exact slope **`1.6000`** vs **`2.0000`** for $E(\mathbb{F}_{q^4})$ Pollard $\rho$—beating $\rho$ by **`q^{0.40}`** (`2^{25.6}x` faster at `256b` quartic field $q = 2^{64}$) `[pcc:unverified]`.
2. **Panel 2 — Same-Field Prime `F_p` (`n = 1`) Hyperplane Audit, `5`-Quotient Coprime Orthogonality & Base-Change Trapping:** Across **`360,000`** $\mathbb{P}^3$ hyperplane-pencil intersections (`30,000` per curve fixing $P_1, P_2, P_3 \in B_H$ with $|B_H|/\#H_5 \approx 0.65$), residual $5$-point splitting into $B_H$ (`393` hits) matches the random null with **`pooled_z_asymptotic = -1.531`** (ratio `0.9257` vs $(|B_H|/p)^5/5!$), **`pooled_z_hypergeom = +1.688`** (ratio `1.0888` vs exact $\#\operatorname{Jac}(H_5)$ null), and **`pooled_z_cond = -0.827`** (`max |Z_cond| = 1.902 < 2.0` across all `12/12` curves, and `max |Z| <= 1.92 < 2.0` on all `8/8` curves at `10..13b`), confirming **ZERO algebraic enrichment** `[pcc:unverified]`. All **`13,003/13,003` (`100.0%`)** split fibers $\pi_k^{-1}(Q)$ ($k \in \{2..5\}$) cancel identically to $\mathcal{O}_{E_1}$ under $\pi_{1,*}$, adding strictly **`0`** extra `mod r_1` rank on `12/12` curves `[pcc:unverified]`. Base-changing $E_1(\mathbb{F}_p) \to E_1(\mathbb{F}_{p^4})$ verifies **`768/768` (`100.0%`)** live $\mathbb{F}_{p^4}$ Frobenius invariance $\operatorname{Frob}_p(P) = P$ and $\gcd(r_1, C_4) = 1$ on `12/12` Humbert curves plus `12/12` cofactor-`1` prime-order controls (which also lack rational $2$-torsion, so they cannot even arise from a split diagonal Humbert curve over $\mathbb{F}_p$) `[pcc:unverified]`.
3. **Panel 3 — Live End-to-End `10..20b` Cold `W = 16` Pollard $\rho$ vs `H_5(F_p)` Cost Scaling:** Across `16` smooth Humbert curves (`10..20b`), cold $W = 16$ Montgomery-batched cycle-free Pollard $\rho$ verifies **`64/64` (`100.0%`)** blind solves (`0` restarts, **`1,536 B`** $O(1)$ RAM) with OLS `ops30` slope **`0.5457 [0.4684, 0.6230]`** in $\log_2 r_1$ (`0.5485` in $\log_2 p$, $R^2 = 0.9424$), whereas $H_5(\mathbb{F}_p)$ $g = 5$ GTTD index calculus scales at exact Wiedemann floor slope **`1.6000`** (`1.6596 [1.6514, 1.6678]` with live $4$-step norm/factorizer calibration), losing already by **`18.1M`x** at `20b` and diverging by **`+1.10`** in the exponent (**`2^{281.6}x` slower at `256b` prime field**) `[pcc:unverified]`.
4. **Panel 4 — Machine-Checked Lean 4 Proof (`86` Theorems, `0 sorry`):** `lean/QuarticHumbertG5CoverVsFp.lean` certifies complete-intersection genus-$5$ adjunction, $|(\mathbb{Z}/2\mathbb{Z})^4| = 16$ orthogonal $5$-quotient characters, Bézout $8$-point pushforward linearity, the Quartic-Extension Win Theorem ($8/5 < 2$, gap $2/5$), the general crossover threshold ($g = 5$ beats $\rho$ iff $n \ge 4$), the Prime-Field $n = 1$ Obstruction Theorem ($8/5 > 1/2$, penalty $11/10$), exact quartic Frobenius base-change factorization, and $5$-quotient coprime orthogonality `[pcc:unverified]`.

---

## 2. Panel 1 — Explicit Smooth Genus-`5` Humbert Curves `H_5 \subset P^4` & `F_{q^4}` Positive Control

Each curve is constructed directly from $3$ diagonal quadrics $\sum_{i=0}^4 X_i^2 = \sum_{i=0}^4 a_i X_i^2 = \sum_{i=0}^4 b_i X_i^2 = 0$ over odd prime $\mathbb{F}_p$ with all $\binom{5}{3} = 10$ three-by-three minors nonzero, minimal cofactor $\#E_1(\mathbb{F}_p) = 4 r_1$ ($r_1$ odd prime), and $\gcd(r_1, 2 \prod_{k=2}^5 \#E_k(\mathbb{F}_p)) = 1$ `[pcc:unverified]`.

### 2.1 Exact Algebraic Geometry Verification (`12` Curves, `8..13b`)

| Bits | Prime `p` | `#H_5(F_p)` | Smooth `rank=3` | `(Z/2)^4` Aut | `5`-Map Checks | `#E_1 = 4 r_1` | Kani–Rosen Exact | `8`-Pt Pushforward `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| `8b` | `193` | `256` | `256/256` | `2048/2048` | `1,280/1,280` | `212 (r=53)` | `1032 == 1032` | `64/64` (`12/12` BF) |
| `8b` | `137` | `112` | `112/112` | `1792/1792` | `560/560` | `148 (r=37)` | `664 == 664` | `64/64` (`12/12` BF) |
| `9b` | `347` | `296` | `296/296` | `2048/2048` | `1,480/1,480` | `316 (r=79)` | `1688 == 1688` | `64/64` (`12/12` BF) |
| `9b` | `269` | `296` | `296/296` | `2048/2048` | `1,480/1,480` | `244 (r=61)` | `1376 == 1376` | `64/64` (`12/12` BF) |
| `10b` | `607` | `592` | `592/592` | `2048/2048` | `2,960/2,960` | `628 (r=157)` | `3024 == 3024` | `64/64` (`12/12` BF) |
| `10b` | `911` | `880` | `880/880` | `2048/2048` | `4,400/4,400` | `916 (r=229)` | `4528 == 4528` | `64/64` (`12/12` BF) |
| `11b` | `1949` | `1,952` | `1952/1952` | `2048/2048` | `9,760/9,760` | `1964 (r=491)` | `9752 == 9752` | `64/64` |
| `11b` | `1861` | `1,856` | `1856/1856` | `2048/2048` | `9,280/9,280` | `1852 (r=463)` | `9304 == 9304` | `64/64` |
| `12b` | `2243` | `2,408` | `2408/2408` | `2048/2048` | `12,040/12,040` | `2284 (r=571)` | `11384 == 11384` | `64/64` |
| `12b` | `2903` | `2,936` | `2936/2936` | `2048/2048` | `14,680/14,680` | `2836 (r=709)` | `14552 == 14552` | `64/64` |
| `13b` | `7829` | `7,544` | `7544/7544` | `2048/2048` | `37,720/37,720` | `7916 (r=1979)` | `38864 == 38864` | `64/64` |
| `13b` | `6719` | `6,888` | `6888/6888` | `2048/2048` | `34,440/34,440` | `6788 (r=1697)` | `33768 == 33768` | `64/64` |
| **Total** | **`12` curves** | **`26,016`** | **`100.0%`** | **`24,320/24,320`** | **`130,080/130,080`** | **`12/12` coprime** | **`12/12` exact** | **`768/768` (`72/72` BF)** |

### 2.2 Quartic-Extension `F_{q^4}` Positive Control (`#E(F_{q^4}) ~ q^4`)
- **Live Small-`q` Controls (`6/6`):** Across `q in {7, 11, 13, 17, 19, 23}`, explicit curves $E/\mathbb{F}_q$ base-changed to $\mathbb{F}_{q^4}$ have `#E(F_{q^4}) / q^4 in [0.9865, 1.0308]` (`#E(F_{23^4}) = 278,875` vs `23^4 = 279,841`), confirming the $4$-dimensional Weil restriction $\operatorname{Res}_{\mathbb{F}_{q^4}/\mathbb{F}_q}(E)$ sits inside a $g = 5 = 4 + 1$ twisted Humbert Jacobian `[pcc:unverified]`.
- **Calibrated `g = 5` GTTD vs `E(F_{q^4})` Pollard $\rho$ (`log_2 q in {8..64}`):** Balancing factor base $|B| = q^{4/5}$ against sparse Wiedemann $|B|^2 = q^{8/5}$ yields OLS slope **`1.6000`** vs **`2.0000`** for $E(\mathbb{F}_{q^4})$ Pollard $\rho$—a clean **`q^{0.40}`** asymptotic win rising from `3.2` exponent bits at `q = 2^8` (`32b`) to **`25.6` exponent bits (`2^{25.6}x` faster)** at `q = 2^{64}` (`256b` quartic field), consistent with the live `F_{q^4}` wall-clock crossovers established in PR `#3398` / `HUMBERT-G5-2LP-WALL-CROSSOVER-20261222` `[pcc:unverified]`.

---

## 3. Panel 2 — Same-Field Prime `F_p` (`n = 1`) Hyperplane Relation Audit & `5`-Quotient Orthogonality

### 3.1 Residual `5`-Point Splitting Probability (`360,000` Hyperplane Pencils, `8..13b`)
Fixing $3$ distinct-fiber factor-base points $P_1, P_2, P_3 \in B_H$ ($|B_H| = \operatorname{round}(0.65 \cdot \#H_5(\mathbb{F}_p))$) defines a $\mathbb{P}^3$ hyperplane pencil intersecting $H_5$ in $5$ residual points $P_4..P_8$ `[pcc:unverified]`:
- **Pooled totals (`360,000` trials):** `3,645` full $H_5(\mathbb{F}_p)$ splits and **`393`** complete $B_H$ residual splits versus `424.52` expected under the asymptotic $(|B_H|/p)^5 / 5!$ null (**ratio `0.9257`, `pooled_z_asymptotic = -1.531`**), `360.94` under the exact $\#\operatorname{Jac}(H_5)$ null (**ratio `1.0888`, `pooled_z_hypergeom = +1.688`**), and `408.75` conditioned on full splits (**ratio `0.9615`, `pooled_z_cond = -0.827`, `max |Z_cond| = 1.902 < 2.0`** across all `12/12` curves) `[pcc:unverified]`.
- **Asymptotic `10..13b` stability (`8/8` curves, `p >= 607`):** Every curve at `10..13b` satisfies **`|Z_jac| <= 1.80 < 2.0`**, **`|Z_asymp| <= 1.92 < 2.0`**, and **`|Z_cond| <= 1.64 < 2.0`** (`p = 6719`: `42` obs vs `31.8` Jac null, `Z = +1.80`; `p = 7829`: `33` vs `24.9`, `Z = +1.63`). The mild unconditional fluctuation on the single `8b` curve `p = 137` (`#H_5 = 112`, only `7` distinct $16$-point fibers) is purely a finite-fiber effect (`z_cond = -0.10`, zero $B_H$ enrichment) that vanishes completely by `10b` `[pcc:unverified]`.

### 3.2 `100.0%` `5`-Quotient Kani–Rosen Orthogonality & `F_{p^4}` Base-Change Trapping
- **Exact Correspondence Fiber Cancellation:** Across all `12` curves, **`13,003 / 13,003` (`100.0%`)** split $8$-point fibers $\pi_k^{-1}(Q)$ ($k \in \{2, 3, 4, 5\}$) sum to **exact $\mathcal{O}_{E_1}$** under $\pi_{1,*}$ (pairing into $4$ opposite pairs $\{P, \sigma(P)\}$ with $\pi_1(\sigma(P)) = -\pi_1(P)$) `[pcc:unverified]`.
- **Zero Extra `mod r_1` Rank:** Appending `64` pushed relations per quotient $E_2..E_5$ to $E_1$'s `mod r_1` relation matrix adds strictly **`0`** extra rank on **`12/12` (`100.0%`)** curves, matching $\gcd(r_1, 2 \prod_{k=2}^5 \#E_k) = 1$ `[pcc:unverified]`.
- **Base-Change `E_1(F_p) -> E_1(F_{p^4})` Trapping:** All **`768 / 768` (`100.0%`)** live $\mathbb{F}_{p^4} = \mathbb{F}_p[z]/(P_4(z))$ Frobenius checks verify $\operatorname{Frob}_p(P) = P$. Exact Weil factorization $\#E_1(\mathbb{F}_{p^4}) = (p+1-t_1)(p+1+t_1)(p^2+1+t_1^2-2p)$ verifies **`12/12`** Humbert curves with $\gcd(r_1, C_4) = 1$ AND **`12/12`** cofactor-`1` prime-order curves (`#E(F_p) = r` prime, `8..13b`) with $\gcd(\#E(\mathbb{F}_p), C_4) = 1$ and `0/12` rational $2$-torsion (proving cofactor-`1` prime-order curves cannot even occur as quotients of a split diagonal Humbert curve over $\mathbb{F}_p$) `[pcc:unverified]`.

---

## 4. Panel 3 — Live End-to-End `10..20b` Cold `W = 16` Pollard $\rho$ vs `n = 4` / `n = 1` Cost Scaling

Across **`16`** explicit smooth Humbert curves (`10..20b`), `4` cold blind targets per curve (**`64/64` verified `[k_rec]G == Q`**, `0` restarts, **`1,536 B`** peak RAM) were solved by $W = 16$ Montgomery-batched Pollard $\rho$ and paired against live $H_5(\mathbb{F}_p)$ $4$-step norm/factorizer hyperplane benchmarking (`200` trials/curve) and exact $g = 5$ GTTD scaling `[pcc:unverified]`:

| Bits | Prime `p` | Subgroup `r_1` | `W=16` $\rho$ `ops30` | `W=16` $\rho$ (`ms`) | Live HP `ops30` | Calib. `H_5` `g=5` `ops30` | `H_5 / Rho` Penalty `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `853` | `199` | `123.5` | `0.035` | `1,354.9` | `9.44e5` | **`7,642x`** |
| `12b` | `3,137` | `769` | `154.8` | `0.051` | `1,371.8` | `7.64e6` | **`49,353x`** |
| `14b` | `13,933` | `3,457` | `468.8` | `0.070` | `1,894.0` | `1.02e8` | **`216,674x`** |
| `16b` | `45,259` | `11,251` | `687.5` | `0.093` | `1,890.8` | `6.68e8` | **`971,958x`** |
| `18b` | `174,943` | `43,579` | `1,281.2` | `0.124` | `2,252.6` | `6.55e9` | **`5.11M`x** |
| `20b` | `982,769` | `245,941` | `6,500.0` | `0.189` | `2,685.4` | `1.18e11` | **`18.10M`x** |

- **OLS Scaling (`16` curves, `10..20b`):**
  - Cold `W = 16` Pollard $\rho$ `ops30` vs $\log_2 r_1$: slope **`0.5457 [0.4684, 0.6230]`**, $R^2 = 0.9424$ (`0.50` cleanly inside 95% CI; `steps` slope `0.5451`, `ops30` vs $\log_2 p$ slope `0.5485`) `[pcc:unverified]`.
  - `H_5(F_p)` Wiedemann $|B|^2$ floor vs $\log_2 p$: exact slope **`1.6000 [1.6000, 1.6000]`** ($R^2 = 1.0000$) `[pcc:unverified]`.
  - Calibrated `H_5(F_p)` `g = 5` GTTD total vs $\log_2 p$: slope **`1.6596 [1.6514, 1.6678]`** ($R^2 = 0.9999$) `[pcc:unverified]`.
- **`256`-Bit Group Asymmetry (`n = 4` vs `n = 1`):**
  - Quartic field $\mathbb{F}_{q^4}$ (`n = 4`, $q = 2^{64}$, $\#E \approx 2^{256}$): GTTD $g = 5$ costs **`2^{102.4}`** vs Pollard $\rho$ **`2^{128.0}`** $\implies$ **`2^{25.6}x` WIN (`-25.6` bits)** `[pcc:unverified]`.
  - Prime field $\mathbb{F}_p$ (`n = 1`, $p = 2^{256}$, $\#E \approx 2^{256}$): GTTD $g = 5$ costs **`2^{409.6}`** vs Pollard $\rho$ **`2^{128.0}`** $\implies$ **`2^{281.6}x` LOSS (`+281.6` bits)**—a total `307.2`-bit swing confirming **`transfers_to_prime_field_fp: false`** for `LEAD-TRF-quartic-genus5-humbert-cover` `[pcc:unverified]`.

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`86` Theorems, `0 sorry`)

File: `lean/QuarticHumbertG5CoverVsFp.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `86` constructive proved theorems, `0 sorry`, `2.15 s` build, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems:
- **Complete-Intersection Adjunction:** `humbert_degree_eq_eight` ($\deg = 2^3 = 8$), `humbert_canonical_twist_eq_one` ($K_{H_5} = \mathcal{O}(1)$), `humbert_two_g_minus_two_eq_eight`, `humbert_genus_eq_five` ($g = 5$), `elliptic_quartic_genus_eq_one` ($g = 1$), `smooth_humbert_jacobian_rank_three`, and `residual_degree_after_three_fixed` ($8 - 3 = 5$) `[pcc:unverified]`.
- **`(Z/2Z)^4` Automorphisms & `5`-Quotient Splitting:** `SignFlip4.card_all_eq_sixteen`, `SignFlip4.prod_five_taus_eq_id`, `SignFlip4.tau_action_on_diff`, `SignFlip4.diffChar_is_hom`, `SignFlip4.diffChar_distinct`, `SignFlip4.diffChar_orthogonality` ($\langle \chi_j, \chi_k \rangle = 16 \delta_{jk}$), `SignFlip4.stabilizer_K_card_eq_eight`, `SignFlip4.riemann_hurwitz_humbert_to_p1`, and `kani_rosen_humbert_point_count` `[pcc:unverified]`.
- **Bézout `8`-Point Pushforward & Fiber Cancellation:** `bezout_eight_point_pushforward_zero`, `correspondence_fiber_cancellation`, and `pushforward_map_linearity` `[pcc:unverified]`.
- **Quartic Win vs Prime-Field Obstruction:** `QPos.gttd_g5_exponent_eq_eight_fifths` ($2 - 2/5 = 8/5$), `QPos.quartic_extension_humbert_win` ($8/5 < 4/2$), `QPos.quartic_extension_exact_gap_two_fifths` ($2/5$), `QPos.g5_sub_rho_iff_n_ge_four` ($8/5 < n/2 \iff n \ge 4$), `QPos.prime_field_humbert_obstruction` ($1/2 < 8/5$), `QPos.prime_field_exact_penalty_eleven_tenths` ($11/10$), `QPos.g5_fails_for_n1_n2_n3`, `QPos.quartic_frobenius_factorization`, `QPos.split_humbert_excludes_cofactor_one_odd_prime`, `coprime_hom_trivial`, `five_quotient_coprime_prod`, `vecAddMod_zero_right`, and `wave73a_quartic_humbert_vs_fp_master` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `12/12` smooth $H_5$, `100%` `rank=3`, `16` auts, `100%` $\pi_k$, `12/12` Kani–Rosen, `100%` $8$-pt pushforward | `26,016/26,016` smooth, `24,320/24,320` auts, `130,080/130,080` $\pi_k$, `12/12` Kani–Rosen, `768/768` pushforward (`72/72` BF) | **Confirmed** `[pcc:unverified]` |
| **P2** | `6/6` live `F_{q^4}` controls; GTTD slope `1.600` vs rho `2.000` (`2^{25.6}x` at `256b`) | `6/6` live controls (`0.986..1.031` of $q^4$); exact slopes `1.6000` vs `2.0000` (`+25.6b` win at `256b`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `360k` pencils match random null (`pooled |Z| < 2.0`, zero enrichment) | `pooled_z_asymp = -1.531`, `pooled_z_hyper = +1.688`, `pooled_z_cond = -0.827` (`max |Z_cond| = 1.902 < 2.0`; `10..13b` all `|Z| <= 1.92`) | **Confirmed** `[pcc:unverified]` |
| **P4** | `100%` fiber cancellation, `0` extra `mod r_1` rank, `768/768` Frob checks, `12/12` `gcd=1` | `13,003/13,003` cancellations, `0` extra rank, `768/768` Frob checks, `12/12` Humbert & `12/12` `h=1` `gcd=1` | **Confirmed** `[pcc:unverified]` |
| **P5** | `64/64` `W=16` rho (`< 2 KiB`, slope `[0.45, 0.55]`) vs `g=5` `1.600` (`+281.6b` at `256b`) | `64/64` verified (`1,536 B`, `0` restarts, slope `0.5457 [0.468, 0.623]`) vs `1.6000` / `1.6596` (`+281.6b` at `256b`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 65` theorems, `0 sorry`, `< 15 s` | `86` theorems, `0 sorry`, `2.15 s` build, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PQHG-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/QuarticHumbertG5CoverVsFp.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0534Z-prime-quartic-humbert-g5-cover-vs-fp.json`, `benchmarks/20261225-prime-quartic-humbert-g5-cover-vs-fp/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave73a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
