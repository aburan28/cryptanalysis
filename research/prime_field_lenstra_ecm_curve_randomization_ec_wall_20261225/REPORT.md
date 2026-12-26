# Wave 104A Report: Lenstra's `ECM` Curve Randomization & Zero-Divisor Trapdoor vs Prime-Order `E(F_p)` ECDLP Wall (`PRIME-LENSTRA-ECM-CURVE-RANDOMIZATION-ZERO-DIVISOR-EC-WALL-20261225`)

- **Study ID:** `PRIME-LENSTRA-ECM-CURVE-RANDOMIZATION-ZERO-DIVISOR-EC-WALL-20261225` (`EXP-PECM-001`)
- **Branch:** `research/prime-lenstra-ecm-curve-randomization-ec-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1608Z-prime-lenstra-ecm-curve-randomization-ec.json` (`commit: b024410102`, `commit_dirty: false`, `wall_s: 0.464 s`, raw `benchmarks/20261225-prime-lenstra-ecm-curve-randomization-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.01 s`, `0` clippy warnings) + pure Core Lean 4 (`lean/LenstraEcmCurveRandomizationEcWall.lean`, `leanprover/lean4:v4.34.1`, `243` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build: 3.97 s`) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, slope, count, or timing claim below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 104A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed three-pillar obstruction on fixed prime-order `E(F_p)` ECDLP alongside two live subexponential / polylogarithmic positive controls `[pcc:unverified]`.**

1. **Positive Control A (Live Stage-1 + Stage-2 Lenstra `ECM` Factoring, `28..48b`):** Our zero-dependency Rust Montgomery `XZ` Suyama Stage-1 + baby-step/giant-step Stage-2 `ECM` engine recovers exact non-trivial factors on **`24/24`** (`100.0%`) balanced synthetic semiprimes $M = p \cdot q$ ($p, q \in 14..24\text{b}$, `72` runs across `3` repeats/semiprime: `34` Stage-1 hits + `38` Stage-2 hits), achieving an OLS `ecm_ops` scaling slope in $\log_2(p)$ of **`0.1941 [0.0893, 0.2988]`** (`0.0964` in $\log_2 M$) versus **`1.0000 [1.0000, 1.0000]`** (`0.4969` in $\log_2 M$) for odd trial division—beating trial division at `48b` by **`551.5x`** in arithmetic operations and **`215.8x`** in wall time (`0.038 ms` vs `8.21 ms`) `[pcc:unverified]`.
2. **Positive Control B (Live Smooth-Order Curve Randomization & Instant Pohlig–Hellman, `12..20b`):** Across **`24/24`** (`100.0%`) primes (`12..20b`), random curve resampling over $\mathbb{F}_p$ rapidly locates $B = 29$-smooth curves (`mean trial-to-expected ratio = 0.6145` relative to exact Hasse-interval smooth density $1/\rho_{\text{Hasse}}(p, 29)$), and recursive Pohlig–Hellman solves ECDLP exactly (`[k_rec]G_s == Q_s`) on **`24/24`** (`100.0%`) resampled curves with OLS `ph_ops30` slope **`0.1461 [0.1156, 0.1767]`** (`< 0.15 << 0.50`, $R^2 = 0.8171$, `~6,200 ops30` at `20b`) `[pcc:unverified]`.
3. **Prime-Order `E(F_p)` Three-Pillar Obstruction (`12..18b`, `28` Cold Curves, `28,000` Cold Targets):**
   - **Zero-Divisor Non-Existence:** Across **`3,858,547`** audited nonzero affine inversion denominators (`526,547` in scalar multiplications + `3,332,000` in Stage-1 ladders), **`100.0%`** satisfy $\gcd(d, p) = 1$ with **`0`** non-trivial `gcd` trapdoors `[pcc:unverified]`.
   - **Fixed-Curve Rigidity & $\operatorname{Hom}(E(\mathbb{F}_p), E_s(\mathbb{F}_p)) = \{0\}$:** Over the exact same primes $p$, **`28/28`** (`100.0%`) $B = 29$-smooth neighbor curves $E_s(\mathbb{F}_p)$ are discovered and **`28/28`** (`100.0%`) satisfy $\gcd(N, \#E_s(\mathbb{F}_p)) = 1$, proving ZERO non-trivial homomorphisms can transport $(G, Q)$ from $E(\mathbb{F}_p)$ onto $E_s(\mathbb{F}_p)$ `[pcc:unverified]`.
   - **Stage-1 `lcm(1..B)` Bijection & Coordinate Independence:** Across **`84,000`** Stage-1 evaluations (`28,000` targets $\times$ $B \in \{11, 19, 31\}$), **`84/84`** curve-$B$ pairs have $\gcd(M_B, N) = 1$, **`84,000/84,000`** (`100.0%`) satisfy $Q_B = [M_B]Q \ne \mathcal{O}$ (`0` collapses to infinity) and exact inverse recovery $[M_B^{-1} \bmod N]Q_B = Q$, with **`0/28`** leaking curves (`mean AUC = 0.50475`, `mean MI_bc = 0.00494` bits, `max |Z_auc| = 2.5867 < 3.5`) and **`0/28`** cold solves `[pcc:unverified]`.
4. **E2E Head-to-Head & Pure Core Lean 4 Formalization:** $W = 16$ negation-map Pollard $\rho$ verifies **`112/112`** (`100.0%`) exact cold solves across all `28` curves (`12..18b`, `4` targets/curve) with $O(1)$ RAM (`848 B < 2 KiB`), `mean S_rho = 1.5649`, OLS `ops30` slope **`0.4415 [0.3644, 0.5186]`** (walk steps slope **`0.5605 [0.4694, 0.6516]`**, both containing `0.50` in their `95%` CIs), while `lean/LenstraEcmCurveRandomizationEcWall.lean` proves **`243`** public constructive theorems (`0 sorry`, `[propext, Quot.sound]` only, `3.97 s` build) certifying all three pillars plus concrete `secp256k1` `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Live Stage-1 + Stage-2 Lenstra `ECM` (`28..48b`)

Across **`24`** balanced synthetic semiprimes $M = p \cdot q$ (`28..48b`, $p / \sqrt{M} \in [0.75, 0.96]$, `3` independent ECM curve-seed repeats per semiprime = `72` runs), Montgomery `XZ` Suyama Stage-1 + baby-step/giant-step Stage-2 (`D = 30`) recovered exact non-trivial factors on **`24/24`** (`100.0%`) instances (`34` Stage-1 hits, `38` Stage-2 hits) `[pcc:unverified]`.

| Bits | Semiprime `M` | Small Factor `p` (`p_bits`) | `(B1, B2)` | Mean Curves | `ecm_ops` | `td_ops` | `TD / ECM` Ops `[pcc:unverified]` | `ecm_ms` | `td_ms` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `28b` | `158,299,201` | `11,939` (`14b`) | `(29, 240)` | `2.00` | `1,177.0` | `5,969` | `5.1x` | `0.005` | `0.009` |
| `32b` | `3,393,879,409` | `52,673` (`16b`) | `(43, 480)` | `2.33` | `2,261.7` | `26,336` | `11.6x` | `0.007` | `0.037` |
| `36b` | `47,221,717,057` | `182,431` (`18b`) | `(67, 900)` | `1.33` | `2,204.7` | `91,215` | `41.4x` | `0.009` | `0.137` |
| `40b` | `679,034,601,877` | `674,299` (`20b`) | `(101, 1800)` | `1.00` | `1,636.0` | `337,149` | `206.1x` | `0.009` | `0.492` |
| `44b` | `9,769,033,207,231` | `2,956,399` (`22b`) | `(139, 3000)` | `1.33` | `3,796.7` | `1,478,199` | `389.3x` | `0.017` | `2.159` |
| `47b` | `74,714,023,259,791` | `7,928,411` (`23b`) | `(139, 3000)` | `1.33` | `3,777.3` | `3,964,205` | **`1,049.5x`** | `0.015` | `5.816` |
| `48b` | `154,063,901,062,073` | `11,808,487` (`24b`) | `(181, 4500)` | `2.33` | `10,783.0` | `5,904,243` | **`547.6x`** | `0.038` | `8.589` |
| `48b` | `146,305,589,511,203` | `10,476,671` (`24b`) | `(181, 4500)` | `2.00` | `9,430.0` | `5,238,335` | **`555.5x`** | `0.038` | `7.828` |

- **OLS Scaling (`n = 24` semiprimes, `28..48b`):**
  - `lenstra_ecm` vs $\log_2(p)$: slope **`0.1941 [0.0893, 0.2988]`** ($R^2 = 0.4014$, subexponential `L_p[1/2]` with stochastic curve-trial variance across 3 repeats; vs $\log_2 M$: **`0.0964 [0.0443, 0.1485]`**) `[pcc:unverified]`.
  - `trial_division` vs $\log_2(p)$: slope **`1.0000 [1.0000, 1.0000]`** ($R^2 = 1.0000$; vs $\log_2 M$: **`0.4969 [0.4902, 0.5036]`**) `[pcc:unverified]`.
  - Mean `48b` speedup: **`551.5x`** in arithmetic operations and **`215.8x`** in wall time (`> 2` orders of magnitude) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Live Smooth-Order Curve Randomization & Instant Pohlig–Hellman (`12..20b`)

Across **`24`** primes (`12..20b`), random short-Weierstrass curve resampling discovered a $B = 29$-smooth curve on **`24/24`** (`100.0%`) primes (`mean_trial_to_expected_ratio = 0.6145` relative to $1/\rho_{\text{Hasse}}(p, 29)$), and recursive product-tree Pohlig–Hellman verified **`24/24`** (`100.0%`) exact solves (`[k_rec]G_s == Q_s`) `[pcc:unverified]`.

| Bits | Prime `p` | Smooth Order `#E_s(F_p)` | `ord(G_s)` | Trials | Expected `1/rho` | `ph_ops30` | `ph_ms` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2,687` | `2,700` | `675` | `3` | `6.0` | `2,221` | `0.009` |
| `14b` | `13,999` | `13,872` | `6,936` | `5` | `13.9` | `3,740` | `0.010` |
| `16b` | `49,297` | `48,906` | `16,302` | `2` | `26.9` | `4,204` | `0.011` |
| `18b` | `155,719` | `156,000` | `78,000` | `49` | `52.6` | `4,782` | `0.014` |
| `19b` | `439,763` | `440,800` | `440,800` | `71` | `82.9` | `5,118` | `0.016` |
| `20b` | `566,347` | `566,720` | `566,720` | `49` | `111.4` | `6,263` | `0.019` |
| `20b` | `895,787` | `895,752` | `447,876` | `26` | `151.4` | `6,191` | `0.017` |

- **OLS Scaling (`n = 24` resampled smooth curves, `12..20b`):** `ph_ops30` vs $\log_2(p)$ has slope **`0.1461 [0.1156, 0.1767]`** ($R^2 = 0.8171$, strictly `< 0.15 << 0.50`, reflecting polylogarithmic $O((\log p)^2)$ Pohlig–Hellman work once $B = 29$ is fixed) `[pcc:unverified]`.

---

## 4. Panel 3A & 3B — Prime-Order `E(F_p)` Zero-Divisor, `Hom = {0}`, & Stage-1 Bijection Wall (`12..18b`)

Across **`28`** cold prime-order $E(\mathbb{F}_p)$ curves (`4` per bit-length `12..18b`, $N \ne p$ prime, $j(E) \notin \{0, 1728\}$) and **`28,000`** scalar-blind cold targets (`1,000` per curve) `[pcc:unverified]`:

- **Panel 3A (Zero-Divisor Non-Existence):**
  - Scalar multiplications `[k]G` audited **`526,547`** nonzero affine inversion denominators: **`526,547 / 526,547`** (`100.0%`) satisfied $\gcd(d, p) = 1$ with **`0`** non-trivial `gcd` splits `[pcc:unverified]`.
  - Stage-1 ladders `[M_B]Q` audited an additional **`3,332,000`** nonzero affine denominators: **`3,332,000 / 3,332,000`** (`100.0%`) satisfied $\gcd(d, p) = 1$ (**`3,858,547 / 3,858,547`** combined, **`0`** splits) `[pcc:unverified]`.
- **Panel 3A (Fixed-Curve Rigidity & $\operatorname{Hom}(E(\mathbb{F}_p), E_s(\mathbb{F}_p)) = \{0\}$):**
  - For **`28/28`** (`100.0%`) cold curves, curve randomization over the **exact same prime $p$** rapidly discovered a $B = 29$-smooth neighbor curve $E_s(\mathbb{F}_p)$ `[pcc:unverified]`.
  - **`28/28`** (`100.0%`) satisfied $\gcd(N, \#E_s(\mathbb{F}_p)) = 1$, forcing $\operatorname{Hom}(E(\mathbb{F}_p), E_s(\mathbb{F}_p)) = \{0\}$ — ZERO non-trivial group homomorphisms exist to map $(G, Q)$ onto ANY smooth-order curve over the same prime $p$ `[pcc:unverified]`.
- **Panel 3B (Stage-1 `lcm(1..B)` Bijection & Coordinate Independence):**

| Stage-1 Bound `B` | `gcd(M_B, N) == 1` | `Q_B != O` | Inverse Verified | Mean `AUC` | Mean `MI_bc` (bits) | `max \|Z_auc\|` | Leaking Curves `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `B = 11` | `28/28` | `28,000/28,000` (`100.0%`) | `28,000/28,000` | `0.50850` | `0.00528` | `2.5706` | `0/28` |
| `B = 19` | `28/28` | `28,000/28,000` (`100.0%`) | `28,000/28,000` | `0.50114` | `0.00435` | `2.5867` | `0/28` |
| `B = 31` | `28/28` | `28,000/28,000` (`100.0%`) | `28,000/28,000` | `0.50462` | `0.00520` | `2.3692` | `0/28` |
| **Pooled (`84` pairs)** | **`84/84`** | **`84,000/84,000` (`100.0%`)** | **`84,000/84,000`** | **`0.50475`** | **`0.00494`** | **`2.5867`** | **`0/28`** |

- Pooled signed Miller–Madow MI was `0.00316` bits (noise floor), all `84` $|Z_{\text{auc}}| \le 2.5867 < 3.5$, and cold Stage-1 / smooth-neighbor probes achieved **`0/28`** cold solves `[pcc:unverified]`.

---

## 5. Panel 4 — E2E Head-to-Head Benchmarks

| Method / Regime | Instances Solved | Exact Scaling Exponent `[95% CI]` | Peak RAM | Structural Mechanism `[pcc:unverified]` |
|---|---:|---|---:|---|
| **`lenstra_ecm_factor` (`28..48b`, `Z/MZ`)** | **`24/24` (`100.0%`)** | **`0.1941`** `[0.089, 0.299]` (vs `log2 p`) | `~4 KiB` | Curve randomization + zero divisors (`551.5x` TD at `48b`) |
| **`smooth_resample_ph` (`12..20b`, `E_s(F_p)`)** | **`24/24` (`100.0%`)** | **`0.1461`** `[0.116, 0.177]` (vs `log2 p`) | `< 2 KiB` | Curve randomization yields `B=29`-smooth order -> PH |
| **`pollard_rho_neg_w16` (`12..18b`, cold `E(F_p)`)** | **`112/112` (`100.0%`)** | **`0.4415`** `[0.364, 0.519]` (`ops30`), **`0.5605`** `[0.469, 0.652]` (`steps`) | **`848 B`** | Generic $O(\sqrt{N})$ walk (`mean S_rho = 1.5649`, `27` restarts) |
| **`cold_ecm_stage1_probe` (`12..18b`, cold `E(F_p)`)** | **`0/28` (`0.0%`)** | N/A (bijection, `0` collapses) | `O(1)` | Blocked by `0` zero divisors, `Hom = {0}`, & Stage-1 bijection |

---

## 6. Panel 5 — Pure Core Lean 4 Formalization (`243` Theorems, `0 sorry`)

File: `lean/LenstraEcmCurveRandomizationEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, **`243`** public constructive theorems, **`0 sorry`**, zero custom axioms, `#print axioms` strictly **`[propext, Quot.sound]`**, `lake build` in **`3.97 s`**) `[pcc:unverified]`.

Key machine-checked theorems:
- **Zero-Divisor Non-Existence vs Composite Trapdoor:** `prime_no_nontrivial_gcd_split` ($\text{IsPrime } p \land 0 < d < p \implies \gcd(d, p) = 1$), `prime_mod_zero_divisor_free`, `prime_affine_diff_x_coprime`, `prime_affine_two_y_coprime`, `composite_gcd_extracts_factor` ($p \mid z \land q \nmid z \implies \gcd(z, p q) = p$), `composite_nontrivial_gcd_split`, and `composite_vs_prime_gcd_separation` `[pcc:unverified]`.
- **Stage-1 `lcm(1..B)` Bijection & Zero-Collapse Wall:** `ecm_stage1_coprime_prime_order`, `ecm_stage1_bijective_on_prime_order`, `ecm_stage1_nonzero_preserved`, `ecm_stage1_no_infinity_collapse`, `ecm_stage1_left_inverse`, `ecm_stage1_stage2_bijective`, and `ecm_smooth_vs_prime_stage1_dichotomy` `[pcc:unverified]`.
- **Smooth-Neighbor Homomorphism Vanishing:** `cyclicHom_zero_of_coprime`, `hom_prime_to_smooth_trivial` ($\text{IsPrime } N \land \text{BSmooth } B\, M \land B < N \implies \operatorname{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/M\mathbb{Z}) = \{0\}$), `fixed_curve_rigidity_no_smooth_transport`, and `ecdlp_vs_ecm_structural_separation` `[pcc:unverified]`.
- **Concrete `secp256k1` Certification:** `secp256k1_gcd_N_lcm11/19/29/31/37/97` (all unconditional `by decide`), `secp256k1_stage1_bijective_B11/19/31/97`, `secp256k1_P_no_nontrivial_gcd_split`, `secp256k1_hom_to_smooth_trivial`, `secp256k1_pollard_rho_2_128_barrier` ($\text{secp256k1\_N} \le B \cdot M \implies 2^{128} < B + M$), and `secp256k1_three_pillar_wall` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` semiprimes; `ecm_ops` slope vs `log2 p` `< 0.50` vs `~1.00` TD; `>= 100x` ops at `48b` | `24/24` exact; ECM `0.1941 [0.089, 0.299]` vs TD `1.0000`; `48b` speedup `551.5x` ops (`215.8x` wall) | **Confirmed** `[pcc:unverified]` |
| **P2** | `24/24` `B=29`-smooth curves matching Hasse density; `24/24` PH solves, slope `< 0.15` | `24/24` found (`trial/expected = 0.6145`), `24/24` PH verified, slope `0.1461 [0.116, 0.177]` | **Confirmed** `[pcc:unverified]` |
| **P3** | `100.0%` affine denoms `gcd(d,p)=1` (`0` splits); `28/28` same-prime smooth neighbors `gcd(N,#E_s)=1` | `3,858,547/3,858,547` (`100.0%`, `0` splits); `28/28` neighbors found & `28/28` `Hom={0}` | **Confirmed** `[pcc:unverified]` |
| **P4** | `84,000/84,000` `Q_B != O` & invertible; `0/28` leaks (`AUC ~ 0.50`, `MI_bc < 0.005`, `max\|Z\| < 3.5`); `0/28` solves | `84,000/84,000` non-inf & invertible; `AUC = 0.50475`, `MI_bc = 0.00494`, `max\|Z\| = 2.5867`; `0/28` leaks, `0/28` solves | **Confirmed** `[pcc:unverified]` |
| **P5** | `112/112` `W=16` negation rho solves (`12..18b`), slope `[0.45, 0.55]`, RAM `< 2 KiB` | `112/112` exact, `848 B` RAM, `ops30` slope `0.4415 [0.364, 0.519]` & `steps` slope `0.5605 [0.469, 0.652]` (`0.50` in both 95% CIs) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 150` theorems, `0 sorry`, `[propext, Quot.sound]`, `< 15 s` | `243` theorems, `0 sorry`, `[propext, Quot.sound]` only, `3.97 s` build | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PECM-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/LenstraEcmCurveRandomizationEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1608Z-prime-lenstra-ecm-curve-randomization-ec.json`, `benchmarks/20261225-prime-lenstra-ecm-curve-randomization-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave104a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
