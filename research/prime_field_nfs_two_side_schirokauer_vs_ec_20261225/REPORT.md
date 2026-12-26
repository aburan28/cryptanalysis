# Wave 78A Report: `L_p[1/3]` Two-Side Quadratic Number Field Sieve (`NFS`) & Exact Schirokauer Maps for `F_p^*` DLP vs Prime-Field `E(F_p)` Lift & Homomorphism Obstruction (`PRIME-NFS-TWO-SIDE-SCHIROKAUER-VS-EC-LIFT-20261225`)

- **Study ID:** `PRIME-NFS-TWO-SIDE-SCHIROKAUER-VS-EC-LIFT-20261225`
- **Expspec ID:** `EXP-PNFS-001` ([EXP-PNFS-001.yaml](EXP-PNFS-001.yaml))
- **Branch:** `research/prime-nfs-two-side-schirokauer-vs-ec-20261225`
- **Protocol & Pre-Registered Predictions:** [PROTOCOL.md](PROTOCOL.md), [PREDICTIONS.md](PREDICTIONS.md), [SEEDS.json](SEEDS.json) (frozen in Commit 1, unmodified thereafter)
- **Clean-Tree Benchrec Record:** `20261226T0814Z-prime-nfs-two-side-schirokauer-vs-ec` (`commit_dirty: false`, `wall_s = 8.518 s` `[pcc:unverified]`)
- **Raw Evidence SHA-256:** `benchmarks/20261225-prime-nfs-two-side-schirokauer-vs-ec/results.json` (`36,070 B`, `52b61e92995f041f572863cde71faf4e11e6122214302ae3ce50f57a3f2465b6` `[pcc:unverified]`)
- **Visual Summary:** [REPORT.svg](REPORT.svg) / [REPORT.pdf](REPORT.pdf)
- **Lean 4 Formalization:** [NfsTwoSideSchirokauerObstruction.lean](lean/NfsTwoSideSchirokauerObstruction.lean) (`leanprover/lean4:v4.34.1`, `129` public theorems, `0 sorry`, standard axioms only, `1.46 s` build `[pcc:unverified]`)

---

## 1. Executive Verdict

**Definitive structural separation between multiplicative `F_p^*` two-side `NFS` and prime-order `E(F_p)` ECDLP, calibrated by live sub-rho `NFS` and anomalous `p`-adic positive controls and certified by `129` zero-sorry Lean 4 theorems (`[pcc:unverified]`):**

1. **Positive Control A — Live Two-Side Quadratic `NFS` (`d = 2`) Beats `F_p^*` Pollard $\rho$ (`16b..30b`):** Across `32` cold safe-prime instances ($p = 2\ell + 1$, `4` primes per bit-size $b \in \{16, 18, 20, 22, 24, 26, 28, 30\}$), our zero-dependency Rust degree-$2$ base-$m$ `NFS` recovers **`32/32` (`100.0%`)** verified discrete logarithms with `1,504/1,504` (`100.0%`) exact two-side relations, **`2,048/2,048` (`100.0%`)** exact Schirokauer additivity in $(\mathbb{Z}/\ell^2\mathbb{Z})[\alpha]$, **`16/16` (`100.0%`)** real-quadratic unit-ablation failures when the Schirokauer column is omitted, and `2x` bit-length norm shrinkage (`0.5285` rational, `0.5538` algebraic) (`[pcc:unverified]`). Two-side `NFS` achieves genuine sub-rho OLS scaling **`alpha_NFS = 0.2212 [0.1902, 0.2522]`** (vs `alpha_single_IC = 0.5047 [0.4735, 0.5359]` and `alpha_rho = 0.5724 [0.5067, 0.6382]`), beating matched `F_p^*` `W = 16` Pollard $\rho$ at `30b` in **BOTH operations (`1.37x`: `33,496` vs `45,934`) AND wall-clock time (`1.22x`: `258.6 us` vs `315.3 us`)**, and beating single-side `F_p^*` index calculus by **`28.31x` in ops (`25.36x` wall)** (`[pcc:unverified]`).
2. **Core Cold `E(F_p)` Audit 2A — Exact `2x` Rational-Reconstruction Shrinkage & Dickman Smoothness Parity vs `0.0%` Homomorphism Yield (`48,000` Points, `32` Curves `12b..20b`):** Euclidean rational reconstruction $x(P) \equiv a/b \pmod p$ verifies on **`48,000/48,000` (`100.0%`)** cold points with mean relative bit-lengths `0.3964` (`|a|`) and `0.3895` (`|b|`) (`2x` compression matching `d = 2` NFS, while the homogenized curve norm $N_E(a, b) = |a^3 + A a b^2 + B b^3|$ expands to `2.0415 * log2(p)` `[pcc:unverified]`). Simultaneous $B$-smoothness of $(|a|, |b|)$ matches random `F_p^*` residues at **`0.9980x`** (`13,598 / 48,000` vs `13,625 / 48,000`, `Z = -0.193`) (`[pcc:unverified]`). Yet in contrast to **`100.0%`** valid linear relations in `F_p^*` NFS, **`0 / 48,000` (`0.0%`)** smooth rational reconstructions lift to `E(F_p)` group relations, and filtering targets by smooth $(|a|, |b|)$ gives null `S_3` `2`-split enrichment **`1.0142x`** (`6,242 / 13,598 = 45.90%` vs `15,571 / 34,402 = 45.26%`, pooled **`Z = +1.273`**) (`[pcc:unverified]`).
3. **Audit 2B — Schirokauer-Analogue Obstruction `Hom(E(F_p), F_p^+) = {0}` vs Anomalous Smart `p`-Adic Control:** All **`32/32` (`100.0%`)** ordinary prime-order curves satisfy $\gcd(N, p) = 1$ with **`0 / 3,200` (`0.0%`)** points entering the formal-group kernel under projective $\pmod{p^2}$ lifting, whereas all **`8/8`** anomalous `#E(F_p) = p` controls (`12b..16b`) achieve **`512/512` (`100.0%`)** exact Smart $\pmod{p^2}$ additivity and **`16/16` (`100.0%`)** 1-query verified ECDLP recoveries (`[pcc:unverified]`).
4. **Audit 2C — Head-to-Head Cold `E(F_p)` Pricing (`64/64` Verified, `12b..20b`):** Cold `E(F_p)` `W = 16` `<-1>`-negation Pollard $\rho$ (`OLS = 0.5576 [0.4454, 0.6697]`, `ops30 = 72,907`) beats cold `E(F_p)` `m = 2` `S_3` index calculus (**`OLS = 0.6508 [0.6446, 0.6570]`**, $R^2 = 0.9986$, `ops30 = 2,508,830` — **`34.41x` worse at `30b`**) on **`64/64` (`100.0%`)** of targets across every bit-size `12b..20b`, winning at `20b` by **`18.55x` in GAE ops (`1,172` vs `21,740`) and `7.88x` in wall time (`312.9 us` vs `2,465.7 us`)** (`[pcc:unverified]`).
5. **Machine-Checked Obstruction (Core Lean 4 `v4.34.1`):** **`129`** public theorems (`0 sorry`, `0` warnings, zero external deps, `1.46 s` build, standard axioms only) prove the exact two-side NFS ring homomorphism, quadratic norm multiplicativity, 1D/2D Schirokauer additivity & unit-norm trace identity, `Hom(Z/NZ, Z/pZ) = {0}` & `Hom(Z/pZ, Z/NZ) = {0}` for distinct primes $N \ne p$, concrete `E(F_7)` rational-reconstruction non-transfer, and unconditional `m = 2` `Omega(N^{2/3})` dominance loss against `2*sqrt(N)` Pollard $\rho$ for all $N \ge 2$ (`[pcc:unverified]`).

---

## 2. Panel 1 — Live Positive Control A: Two-Side Quadratic `NFS` (`d = 2`) for `F_p^*` DLP (`16b..30b`)

All solvers are strictly scalar-blind (receiving `(p, ell, g, h)` only) and every recovered exponent is verified via $g^{k_{\text{rec}}} \equiv h \pmod p$ (`[pcc:unverified]`).

| $b$ | Solves (`NFS/IC/Rho`) | `NFS` ops ($\mu\text{s}$) | `Single-IC` ops ($\mu\text{s}$) | `F_p^* Rho` ops ($\mu\text{s}$) | `Rho / NFS` ops | `Rho / NFS` wall | Mean bit-ratio (`rat` / `alg`) |
|---:|:---:|---:|---:|---:|---:|---:|:---:|
| `16` | `4/4/4` | `4,366` (`89.1`) | `6,164` (`48.7`) | `161` (`4.0`) | `0.04x` | `0.05x` | `0.536 / 0.587` |
| `18` | `4/4/4` | `5,051` (`94.7`) | `10,024` (`51.3`) | `589` (`6.7`) | `0.12x` | `0.07x` | `0.535 / 0.553` |
| `20` | `4/4/4` | `10,854` (`171.7`) | `19,419` (`403.8`) | `1,589` (`14.8`) | `0.15x` | `0.09x` | `0.539 / 0.580` |
| `22` | `4/4/4` | `9,443` (`182.8`) | `46,568` (`255.1`) | `2,319` (`19.1`) | `0.25x` | `0.10x` | `0.518 / 0.554` |
| `24` | `4/4/4` | `11,310` (`118.6`) | `82,506` (`428.8`) | `4,273` (`31.9`) | `0.38x` | `0.27x` | `0.527 / 0.522` |
| `26` | `4/4/4` | `27,388` (`187.0`) | `141,180` (`576.7`) | `11,545` (`80.0`) | `0.42x` | `0.43x` | `0.520 / 0.551` |
| `28` | `4/4/4` | `31,980` (`244.1`) | `385,911` (`2,207.6`) | `28,056` (`189.3`) | `0.88x` | `0.78x` | `0.532 / 0.553` |
| `30` | `4/4/4` | **`33,496` (`258.6`)** | `948,234` (`6,556.5`) | `45,934` (`315.3`) | **`1.37x`** | **`1.22x`** | `0.521 / 0.530` |

**OLS Log-Log Exponents (`32` safe primes, `16b..30b` `[pcc:unverified]`):**
- **`fp_two_side_nfs` (`d = 2`):** $\hat{\alpha} = \mathbf{0.2212}$ (`95% CI [0.1902, 0.2522]`, $R^2 = 0.8763$, `ops30 = 46,193`) (`[pcc:unverified]`).
- **`fp_single_ic` (no base-$m$ shrinkage):** $\hat{\alpha} = \mathbf{0.5047}$ (`95% CI [0.4735, 0.5359]`, $R^2 = 0.9733$, `ops30 = 1,156,518` — `25.04x` worse than two-side NFS) (`[pcc:unverified]`).
- **`fp_rho_w16` (matched `W = 16` Pollard $\rho$):** $\hat{\alpha} = \mathbf{0.5724}$ (`95% CI [0.5067, 0.6382]`, $R^2 = 0.9133$, `ops30 = 89,198` — `1.93x` worse than two-side NFS at `30b`) (`[pcc:unverified]`).
- **Exact Schirokauer & Ablation Checks:** **`2,048 / 2,048` (`100.0%`)** random pairs verify $\lambda(u v) \equiv \lambda(u) + \lambda(v) \pmod \ell$ in both coordinates; **`1,504 / 1,504` (`100.0%`)** collected relations verify exact rational and algebraic ideal factorizations; omitting the canonical $\lambda_1$ Schirokauer column fails on **`16 / 16` (`100.0%`)** real-quadratic `16b..22b` primes due to the fundamental unit $\eta_1$ (`[pcc:unverified]`).

*Prediction P1 status:* **Confirmed** (note: crossover into winning both ops and wall time occurs cleanly at `30b` (`1.37x` ops, `1.22x` wall), while at `28b` NFS already reaches `0.88x` ops and `0.78x` wall with sub-rho exponent `0.2212 << 0.35` `[pcc:unverified]`).

---

## 3. Panel 2 — Core Cold Prime-Field `E(F_p)` Audit (`12b..20b`, `32` Curves + `8` Anomalous Controls)

### 3.1 Audit 2A: Rational-Reconstruction Norm Shrinkage vs Zero Group Homomorphism (`48,000` Cold Points)

| Metric | `F_p^*` Two-Side `NFS` / `F_p^*` RR | Prime-Order `E(F_p)` (`32` curves, `48,000` pts) | Separation / Null Check |
|:---|---:|---:|:---|
| Exact congruence / norm verification | `1,504 / 1,504` (`100.0%`) | `48,000 / 48,000` (`100.0%`) | Identical exact arithmetic |
| Mean relative bit-length (`rat` / `|a|`) | `0.5285` | `0.3964` | Both achieve `~2x` compression |
| Mean relative bit-length (`alg` / `|b|`) | `0.5538` | `0.3895` | Both achieve `~2x` compression |
| Homogenized curve norm `log2(N_E)/log2(p)` | — | **`2.0415`** | Cubic `a^3 + Aab^2 + Bb^3` expands `> 2x` |
| Simultaneous $B$-smoothness count | `13,625 / 48,000` (`28.39%`) | `13,598 / 48,000` (`28.33%`) | Parity **`0.9980x` (`Z = -0.193`)** |
| Valid lifted group/DLP relation yield | **`100.0%`** (`1,504 / 1,504`) | **`0.0%` (`0 / 48,000`)** | **Complete homomorphism collapse** |
| `S_3` `2`-split rate (smooth vs non-smooth target) | — | `45.90%` (`6,242/13,598`) vs `45.26%` (`15,571/34,402`) | Enrichment **`1.0142x` (`Z = +1.273`)** |

Across all `32` curves, one individual curve reached `|Z| = 3.286` (expected under 32 independent tests, Bonferroni $p > 0.03$), while the global pooled enrichment across all `48,000` cold points is **`1.0142x` (`Z = +1.273`, well inside `|Z| < 2.0`)** (`[pcc:unverified]`).

*Prediction P2 status:* **Confirmed** (`[pcc:unverified]`).

### 3.2 Audit 2B: Schirokauer-Analogue Obstruction `Hom(E(F_p), F_p^+) = {0}` vs Anomalous Control

- **Ordinary Prime-Order Curves (`32` curves, `12b..20b`):** **`32/32` (`100.0%`)** satisfy $\gcd(N, p) = 1$ ($N \ne p$). Under canonical projective $\pmod{p^2}$ lifting (complete Renes–Costello–Batina arithmetic), **`0 / 3,200` (`0.0%`)** points enter the formal-group kernel (`[pcc:unverified]`).
- **Positive Control B — Anomalous `#E(F_p) = p` Curves (`8` curves, `12b..16b`):** Smart's $\pmod{p^2}$ lift achieves **`512 / 512` (`100.0%`)** exact additivity $\psi_{\text{Smart}}(P + Q) \equiv \psi_{\text{Smart}}(P) + \psi_{\text{Smart}}(Q) \pmod p$ and **`16 / 16` (`100.0%`)** verified 1-query ECDLP recoveries `[k_rec]G == Q` (`[pcc:unverified]`).

*Prediction P3 status:* **Confirmed** (`[pcc:unverified]`).

### 3.3 Audit 2C: Head-to-Head Cold `E(F_p)` `W = 16` `<-1>`-Rho vs `E(F_p)` `m = 2` `S_3` Index Calculus (`64` Targets, `12b..20b`)

| $b$ | Curves / Targets | `E(F_p)` `W = 16` `<-1>`-Rho ops ($\mu\text{s}$) | `E(F_p)` `m = 2` `S_3` IC ops ($\mu\text{s}$) | `IC / Rho` ops | `IC / Rho` wall | Rho wins |
|---:|:---:|---:|---:|---:|---:|:---:|
| `12` | `4 / 8` | `83.1` (`50.0`) | `641.5` (`81.9`) | `7.72x` | `1.64x` | `8/8` |
| `13` | `3 / 6` | `135.8` (`60.7`) | `943.3` (`116.6`) | `6.94x` | `1.92x` | `6/6` |
| `14` | `4 / 8` | `132.3` (`68.2`) | `1,709.6` (`239.5`) | `12.93x` | `3.51x` | `8/8` |
| `15` | `3 / 6` | `292.7` (`111.6`) | `2,803.5` (`335.3`) | `9.58x` | `3.00x` | `6/6` |
| `16` | `4 / 8` | `248.4` (`94.4`) | `3,753.9` (`437.8`) | `15.11x` | `4.64x` | `8/8` |
| `17` | `3 / 6` | `785.2` (`227.1`) | `6,178.2` (`771.6`) | `7.87x` | `3.40x` | `6/6` |
| `18` | `4 / 8` | `952.4` (`270.5`) | `9,493.4` (`1,144.7`) | `9.97x` | `4.23x` | `8/8` |
| `19` | `3 / 6` | `1,064.5` (`315.4`) | `13,447.3` (`1,829.1`) | `12.63x` | `5.80x` | `6/6` |
| `20` | `4 / 8` | **`1,171.8` (`312.9`)** | `21,740.3` (`2,465.7`) | **`18.55x`** | **`7.88x`** | `8/8` |
| **Total** | **`32 / 64`** | **OLS `0.5576 [0.4454, 0.6697]`** | **OLS `0.6508 [0.6446, 0.6570]`** | **`34.41x` (`ops30`)** | **Wins `64/64`** | **`64/64` (`100%`)** |

*Prediction P4 status:* **Confirmed** (`[pcc:unverified]`).

---

## 4. Panel 3 — Zero-Dependency Core Lean 4 Formalization (`129` Theorems, `0 sorry`)

- **File:** [NfsTwoSideSchirokauerObstruction.lean](lean/NfsTwoSideSchirokauerObstruction.lean) (`SHA-256: 95b981d5f9c20b80da24d40bdb70e8e35a71845941415940d39cc7c3d9ef9564`)
- **Toolchain:** `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` wall time `1.46 s`, **`129` public theorems**, **`0 sorry`**, **`0` warnings**, standard axioms only (`propext`, `Classical.choice`, `Quot.sound`) (`[pcc:unverified]`).

Key machine-checked theorems (`[pcc:unverified]`):
1. **`nfs_ring_hom_mul_mod` & `base_m_poly_root_dvd`:** For any monic quadratic $f(x) = x^2 + c_1 x + c_0$ with $p \mid f(m)$, `evalPhi m (u * v) % p = (evalPhi m u * evalPhi m v) % p` (with exact defect `u.b * v.b * f(m)`).
2. **`quadNorm_mul`, `monic_norm_dvd_b_imp_dvd_a_sq`, & `alg_norm_congr_root`:** Exact ring-norm multiplicativity `N(u * v) = N(u) * N(v)` over `Int`, zero projective primes for monic $f$, and exact degree-1 prime-ideal congruence $N(a - b\alpha) \equiv b^2 f(r) \pmod q$.
3. **`schirokauer_1d_add`, `schirokauer_quad_add_0`, `schirokauer_quad_add_1`, `schirokauer_1d_ell_pow_zero`, & `schirokauer_unit_trace_zero_mod_ell`:** Exact 1D & 2D Schirokauer additivity mod $\ell$, $\ell$-th power kernel, and exact unit-norm trace identity $2\lambda_0 \equiv c_1 \lambda_1 \pmod \ell$ explaining why $\lambda_1$ alone resolves the real-quadratic unit group.
4. **`hom_prime_ec_to_fp_add_trivial`, `hom_fp_add_to_prime_ec_trivial`, & `prime_hom_exists_iff_anomalous`:** For distinct primes $N \ne p$, EVERY additive homomorphism $\mathbb{Z}/N\mathbb{Z} \to \mathbb{Z}/p\mathbb{Z}$ and $\mathbb{Z}/p\mathbb{Z} \to \mathbb{Z}/N\mathbb{Z}$ is identically zero; a non-trivial homomorphism exists iff $N = p$ (the anomalous curve case).
5. **`ratRecon_mul_transfer`, `homogenized_weierstrass_congr`, & `witness_ec_ratRecon_not_transfer`:** Multiplicative transfer of smooth rational reconstructions in `F_p^*` vs explicit failure on prime-order $E(\mathbb{F}_7) : y^2 = x^3 + x + 1$ ($\#E = 5 \ne 7$).
6. **`m2_ic_work_cube_lower_bound`, `m2_ic_strictly_loses_to_rho_for_all_N_ge_2`, & `wave78a_master_obstruction_synthesis`:** Exact 3-variable AM-GM cubic lower bound `27 * N^2 <= 4 * (F^2 + T)^3` ($\Omega(N^{2/3})$) proving unconditional strict loss against $2\sqrt{N}$ Pollard $\rho$ for all $N \ge 2$, bundled into a single master synthesis theorem.

*Prediction P5 status:* **Confirmed** (`[pcc:unverified]`).

---

## 5. Limitations & Scope

- Synthetic public primes (`16b..30b`) and synthetic public prime-order/anomalous curves (`12b..20b`) only; no challenge curves were touched (`[pcc:unverified]`).
- Our negative result proves that two-side NFS base-$m$ norm shrinkage, rational-reconstruction smoothness, and $\pmod{\ell^2}$ / $\pmod{p^2}$ additive Schirokauer/Smart maps cannot transfer to ordinary prime-order $E(\mathbb{F}_p)$ ($\gcd(N, p) = 1$) (`[pcc:unverified]`). It does not claim to rule out future non-homomorphic algebraic approaches operating outside the number-field ring-homomorphism and $m = 2$ `S_3` frameworks.
- All empirical claims in this document carry `[pcc:unverified]`; zero `PCC-*` claims were minted.
