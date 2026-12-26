# Wave 107A Report: Residue Number System (`RNS`), Chinese Remainder Theorem (`CRT`) & Garner Decomposition Wall on Prime-Order `E(F_p)` (`PRIME-RESIDUE-NUMBER-SYSTEM-CRT-GARNER-DECOMPOSITION-EC-WALL-20261225`)

- **Study ID:** `PRIME-RESIDUE-NUMBER-SYSTEM-CRT-GARNER-DECOMPOSITION-EC-WALL-20261225` (`EXP-PRNS-001`)
- **Branch:** `research/prime-rns-crt-garner-decomposition-ec-20261225` (based on `2ac5167a27`)
- **Bench Record:** `benchmarks/records/20261226T1712Z-prime-rns-crt-garner-decomposition-ec.json` (`commit_dirty: false`, `wall_s: 0.782 s`, raw `benchmarks/20261225-prime-rns-crt-garner-decomposition-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.00 s`, `0` clippy warnings) + pure core Lean 4 (`lean/RnsCrtGarnerDecompositionEcWall.lean`, `leanprover/lean4:v4.34.1`, `224` public constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, Z-score, exponent, and conclusion below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 107A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed structural obstruction on prime-order `E(F_p)`: CRT / RNS / Garner decomposition cannot break the $\Omega(\sqrt{N})$ Pollard rho barrier at the group level, the coordinate level, or via naive integer-lift reduction `[pcc:unverified]`.**

1. **Panel 1 — Positive Control A (Composite-Order Group-Order CRT / Garner Pohlig–Hellman, `24` Smooth Curves `12..20b`, `q_max <= 37`):**
   - Exact Pohlig–Hellman + Garner mixed-radix CRT reconstruction recovers **`24/24` (`100.0%`)** exact `[k_rec]G == Q` solves (matching `24/24` full-order `W = 16` negation Pollard rho solves) with strongly sub-rho OLS ops slope **`0.1532 [0.1188, 0.1875]`** ($R^2 = 0.7759$) vs full-order Pollard rho OLS slope **`0.6438 [0.4954, 0.7923]`**, achieving **`6.59x`** step/op speedup and **`18.12x`** wall-clock speedup (`33.21 us` vs `601.99 us`) at `20b` `[pcc:unverified]`.
2. **Panel 2 — Positive Control B (Exact Coordinate-Level `RNS` / Garner Arithmetic on `F_p` & `E(F_p)`, `24` Primes `12..18b`):**
   - With pairwise coprime channel moduli satisfying $M = \prod m_j > 2 p^2$ and exact Garner mixed-radix reconstruction back to $\mathbb{Z}$ followed by mod-$p$ reduction, RNS arithmetic matches native `u128` arithmetic on **`24,000/24,000` (`100.0%`)** field additions, **`24,000/24,000` (`100.0%`)** field subtractions, **`24,000/24,000` (`100.0%`)** field multiplications, and **`2,400/2,400` (`100.0%`)** elliptic-curve point additions and scalar multiplications `[pcc:unverified]`.
3. **Panel 3A — Cold Prime-Order `E(F_p)` Group-Order Indivisibility & RNS-Channel Zero-Information Wall (`28` Cold Curves `12..18b`, `28,000` Distinct Targets):**
   - Across all `28` cold non-CM prime-order curves and `15` small primes $q \in \{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47\}$, **`420/420` (`100.0%`)** satisfy $\gcd(N, q) = 1$ and **`420/420` (`100.0%`)** verify explicit bijection `[q]([q^{-1} mod N]P) == P`, proving $E(\mathbb{F}_p)/q E(\mathbb{F}_p) = \{\mathcal{O}\}$ (**`0/28`** non-trivial CRT quotients, **`0/28`** Pohlig–Hellman splits) `[pcc:unverified]`.
   - Across **`28,000`** distinct cold targets (`1,000`/curve) and RNS residue channels $m_j \in \{3, 5, 7, 11, 13, 17\}$, **`0/28`** curves leak scalar information: mean `LSB(k)` `ROC-AUC` is **`0.5005`** ($x$-channel) / **`0.5000`** ($y$-channel), mean Miller–Madow `MI_bc` is **`0.00451`** bits ($x$) / **`0.00384`** bits ($y$), exact match rates track $1/m_j$ across all six moduli, **`max |Z|_pooled = 1.666 < 3.5`**, and **`max |Z|_curve_pooled = 2.576 < 3.5`** `[pcc:unverified]`.
4. **Panel 3B — Naive Ring-Lift Coordinate Reduction `E(Z/pZ) -/-> E(Z/m_i Z)` Homomorphism Breakdown (`28` Cold Curves, `28,000` Distinct Targets, `133,000` Non-Singular Checks):**
   - Lifting affine coordinates into $\mathbb{Z}^2$ and reducing modulo non-singular small primes $m_i \in \{5, 7, 11, 13, 17\}$ fails catastrophically on **`28/28` (`100.0%`)** curves (`> 90%` mismatch on every curve): minimum curve mismatch **`99.20%`**, mean homomorphism mismatch **`99.77%`**, mean off-curve failure rate **`88.43%`**, conditioned-on-valid-$G$ mismatch **`98.15%`**, and **`0/28`** CRT-lift solvable curves `[pcc:unverified]`.
5. **Panel 4 — E2E Head-to-Head Native vs Exact RNS-Backed `W = 16` Negation Pollard Rho (`112` Targets Across `28` Cold Curves):**
   - Both arms verify **`112/112` (`100.0%`)** exact `[k_rec]G == Q` solves with **exact `1.000000x` step-count identity** (**`112/112`** exact step parity, **`Welch Z = 0.0000`**, identical OLS step slope **`0.5243 [0.4413, 0.6073]`**, mean `S_rho = 1.5640`, `O(1)` working memory **`720 B`** native / **`648 B`** RNS `< 1 KiB`), while RNS incurs **`31.54x`** wall-clock overhead (`461.38 ms` vs `14.63 ms`, `35.15` RNS Garner field ops per curve step) and yields **`0/28`** cold sub-rho solves `[pcc:unverified]`.
6. **Panel 5 — Pure Core Lean 4 Formalization (`224` Constructive Theorems, `[propext, Quot.sound]` Only):**
   - `lean/RnsCrtGarnerDecompositionEcWall.lean` proves **`224`** public constructive theorems (`0 sorry`, `0` custom axioms, `0` `native_decide`, zero `Classical.choice`) formalizing 2- and 3-modulus CRT/Garner bijections, prime-order indivisibility and quotient triviality, the exact zero-ring-homomorphism theorem $\mathbb{Z}/p\mathbb{Z} \not\to \mathbb{Z}/q\mathbb{Z}$, Pollard-rho collision step representation invariance, and concrete `secp256k1` theorems for all primes $q \le 97$ `[pcc:unverified]`.

---

## 2. Panel 1 & Panel 2 — Positive Controls (`100.0%` Verified `[pcc:unverified]`)

### 2.1 Panel 1 — Smooth Composite-Order Group-Order CRT / Garner Pohlig–Hellman (`24` Curves `12..20b`)

| Solver (`24` Smooth Curves, `q_max <= 37`, `>= 3` Distinct Primes) | Exact Solves `[pcc:unverified]` | OLS Log-Log Slope `[95% CI]` | $R^2$ | `20b` Mean Cost | `20b` Speedup vs Full Rho |
|---|---:|---|---:|---:|---:|
| **Pohlig–Hellman + Garner CRT** | **`24/24` (`100.0%`)** | **`0.1532 [0.1188, 0.1875]`** | `0.7759` | `308.7` EC ops (`33.21 us`) | **`6.59x` ops / `18.12x` wall** |
| **Full-Order `W = 16` Negation Pollard Rho** | **`24/24` (`100.0%`)** | **`0.6438 [0.4954, 0.7923]`** | `0.7666` | `2,045.3` steps (`601.99 us`) | `1.00x` (baseline) |

Because composite smooth orders decompose $E(\mathbb{F}_p) \cong \bigoplus_i E(\mathbb{F}_p)[q_i^{e_i}]$, Garner mixed-radix CRT drops complexity strictly below the `0.50` generic exponent to `0.1532`, confirming that our Pohlig–Hellman and Garner CRT implementation is live and sharp `[pcc:unverified]`.

### 2.2 Panel 2 — Exact Multi-Channel Coordinate `RNS` / Garner Arithmetic (`24` Primes `12..18b`)

| Arithmetic Domain (`24` Primes `12..18b`, `M = prod m_j > 2 p^2`) | Checks `[pcc:unverified]` | Exact Parity vs Native `u128` | Error Rate |
|---|---:|---:|---:|
| **Field Addition `(a + b) mod p`** | `24,000` | **`24,000/24,000` (`100.0%`)** | `0.0000%` |
| **Field Subtraction `(a - b) mod p`** | `24,000` | **`24,000/24,000` (`100.0%`)** | `0.0000%` |
| **Field Multiplication `(a * b) mod p`** | `24,000` | **`24,000/24,000` (`100.0%`)** | `0.0000%` |
| **Elliptic-Curve Point Add & Scalar Mul on `E(F_p)`** | `2,400` | **`2,400/2,400` (`100.0%`)** | `0.0000%` |

---

## 3. Panel 3A & Panel 3B — Cold Prime-Order `E(F_p)` Walls (`28` Cold Curves `12..18b`)

### 3.1 Panel 3A — Group-Order Indivisibility (`420/420`) & RNS-Channel Zero-Information Wall (`28,000` Distinct Targets)

Across `28` cold non-CM prime-order curves (`4` per bitwidth `12..18b`) and `15` small primes $q \in \{2..47\}$, **`420/420` (`100.0%`)** verify $\gcd(N, q) = 1$ and **`420/420`** verify live bijection `[q]([q^{-1} mod N]P) == P`, yielding **`0/28`** non-trivial CRT quotients and **`0/28`** Pohlig–Hellman splits `[pcc:unverified]`.

Across `28,000` distinct cold targets $Q = [k]G$ (`1,000` without-replacement targets per curve, eliminating birthday-duplicate contingency inflation on `12..13b` curves), every RNS residue channel matches the uniform null `[pcc:unverified]`:

| RNS Channel `m_j` | Null Match `1/m_j` | Obs `x(Q)%m == k%m` `[pcc:unverified]` | Obs `y(Q)%m == k%m` `[pcc:unverified]` | `ROC-AUC_x` (`LSB(k)`) | `ROC-AUC_y` (`LSB(k)`) | `MI_bc_x` (bits) | Pooled `Z_match_x` | Pooled `Z_auc_x` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`3`** | `0.3333` | `0.3362` | `0.3307` | `0.4975` | `0.5054` | `-0.00021` | `+1.010` | `-0.711` |
| **`5`** | `0.2000` | `0.1999` | `0.1996` | `0.5032` | `0.4973` | `+0.00033` | `-0.045` | `+0.922` |
| **`7`** | `0.1429` | `0.1427` | `0.1438` | `0.5004` | `0.4971` | `+0.00091` | `-0.068` | `+0.117` |
| **`11`** | `0.0909` | `0.0898` | `0.0905` | `0.4992` | `0.5026` | `+0.00301` | `-0.654` | `-0.244` |
| **`13`** | `0.0769` | `0.0766` | `0.0746` | `0.4967` | `0.4945` | `+0.00356` | `-0.221` | `-0.962` |
| **`17`** | `0.0588` | `0.0579` | `0.0596` | `0.5057` | `0.5033` | `+0.01945` | `-0.687` | `+1.666` |
| **Mean / Max** | — | — | — | **`0.5005`** | **`0.5000`** | **`0.00451`** | **`max \|Z\| = 1.666`** | **`0/28` leaking** |

### 3.2 Panel 3B — Naive Ring-Lift Coordinate Reduction `E(Z/pZ) -/-> E(Z/m_i Z)` Homomorphism Breakdown (`133,000` Checks)

| Lift Modulus `m_i` | Non-Singular Curves | Total Checks `[pcc:unverified]` | `Q mod m_i` Off-Curve Rate | Scalar Homomorphism Mismatch Rate | CRT-Lift Solvable Curves |
|---:|---:|---:|---:|---:|---:|
| **`5`** | `25` | `25,000` | `76.92%` | **`99.13%`** | `0` |
| **`7`** | `27` | `27,000` | `87.21%` | **`99.71%`** | `0` |
| **`11`** | `28` | `28,000` | `91.00%` | **`99.96%`** | `0` |
| **`13`** | `26` | `26,000` | `92.00%` | **`99.98%`** | `0` |
| **`17`** | `27` | `27,000` | `94.22%` | **`99.99%`** | `0` |
| **Cohort (`28` Curves)** | **`133` pairs** | **`133,000`** | **`88.43%`** | **`99.77%` (min `99.20%`, valid-`G` `98.15%`)** | **`0/28`** |

Because $\gcd(p, m_i) = 1$, there exists no ring homomorphism $\mathbb{Z}/p\mathbb{Z} \to \mathbb{Z}/m_i\mathbb{Z}$: every modular reduction wrap $a + b - p$ or Weierstrass lift residual $y^2 - x^3 - ax - b = k p$ shifts residues mod $m_i$ by $k p \bmod m_i \not\equiv 0$, immediately breaking both curve membership (`88.43%` off-curve) and scalar multiplication (`99.77%` mismatch; `98.15%` even when $G \bmod m_i$ happens by chance to lie on $E(\mathbb{F}_{m_i})$) `[pcc:unverified]`.

---

## 4. Panel 4 — E2E Native vs Exact RNS-Backed `W = 16` Negation Pollard Rho (`112` Targets)

| Arm (`28` Cold Curves `12..18b`, `4` Targets/Curve) | Verified `[pcc:unverified]` | Step Parity vs Native | Step Ratio & Welch `Z` | OLS Log-Log Step Slope `[95% CI]` | Mean `S_rho` | Peak RAM | Total Wall (`112` Solves) |
|---|---:|---:|---|---:|---:|---:|---:|
| **Native `u128` `W = 16` Negation Rho** | **`112/112` (`100%`)** | `112/112` (ref) | `1.000000x` (ref) | **`0.5243 [0.4413, 0.6073]`** | `1.5640` | `720 B` | **`14.63 ms`** (`1.00x`) |
| **Exact RNS/Garner `W = 16` Negation Rho** | **`112/112` (`100%`)** | **`112/112` (`100%`)** | **`1.000000x` (`Z = 0.0000`)** | **`0.5243 [0.4413, 0.6073]`** | `1.5640` | `648 B` | **`461.38 ms`** (**`31.54x`**) |

Every RNS curve step performs `35.15` RNS Garner field operations (including pure RNS Fermat inversion `a^{p-2}`), incurring a **`31.54x`** constant-factor wall slowdown while changing **zero** group-operation steps (`112/112` identical trajectories, `0/28` cold sub-rho solves) `[pcc:unverified]`.

---

## 5. Panel 5 — Pure Core Lean 4 Formalization (`224` Constructive Theorems)

File: `lean/RnsCrtGarnerDecompositionEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, **`224`** public constructive theorems, **`0 sorry`**, **`0`** custom axioms, **`0`** `native_decide`; `#print axioms` verified strictly within **`[propext, Quot.sound]`** with zero `Classical.choice`) `[pcc:unverified]`:
- **Constructive 2-Modulus & 3-Modulus CRT / Garner Bijections:** `crt2_left_inv`, `crt2_right_inv`, `crt2_bijective`, `rns2_add_mod_p_exact`, `rns2_mul_mod_p_exact`, `crt3_left_inv`, `crt3_right_inv`, `crt3_bijective`, `rns3_add_mod_p_exact`, `rns3_mul_mod_p_exact`, plus kernel-verified concrete instances `garner2_example_251_257` and `garner3_example_251_257_263` `[pcc:unverified]`.
- **Prime-Order Indivisibility & Zero Pohlig–Hellman Split:** Constructive finite pigeonhole (`finite_inj_implies_surj`), `prime_coprime_small_divisor`, `prime_mul_d_bijective`, `prime_order_quotient_trivial` ($E(\mathbb{F}_p)/d E(\mathbb{F}_p) = \{\mathcal{O}\}$), `prime_order_zero_nontrivial_quotients`, and `prime_no_nontrivial_crt_split` `[pcc:unverified]`.
- **Zero Ring-Homomorphism Obstruction:** `ring_hom_char_zero`, `ring_hom_exists_iff_dvd`, `no_ring_hom_distinct_primes`, `no_ring_hom_prime_to_smaller`, `carry_wrap_breaks_mod`, `mod_p_add_wrap_breaks_mod_m`, and `weierstrass_lift_residual_breaks_curve_eq` `[pcc:unverified]`.
- **Pollard-Rho Representation Invariance:** `WalkIso`, `walkIso_iter_comm`, `walkIso_collision_iff`, `walkIso_brent_step_iff`, `walkIso_first_collision_equal`, `transportWalkIso_step_parity`, and `walkIso_rns_strict_overhead` `[pcc:unverified]`.
- **Concrete `secp256k1` Bounds & Master Wall:** `secp256k1N_coprime_all_small_primes_le_97` (all `25` primes $q \le 97$ via `O(1)` modular-inverse witnesses), `secp256k1N_mul_bijective_le_97`, `secp256k1_no_ring_hom_le_97`, `secp256k1_no_ring_hom_all_lt`, `secp256k1_rns_carry_wrap_breaks_le_97`, and synthesis theorem `wave107a_rns_crt_garner_master_wall` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P7`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` smooth PH+Garner (`q_max <= 37`), OLS `< 0.25`, `> 10x` at `20b` vs rho | `24/24` verified, OLS `0.1532`, `20b` speedup `18.12x` wall (`6.59x` EC ops) vs rho (`0.6438`) | **Confirmed (`18.12x` wall; `6.59x` ops)** `[pcc:unverified]` |
| **P2** | `24,000/24,000` RNS field add/mul & `2,400/2,400` curve parity | `24,000/24,000` add/sub/mul & `2,400/2,400` EC ops (`100.0%`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `420/420` `gcd(N, q) = 1`, `0/28` CRT quotients & PH splits | `420/420` `gcd=1` & bijection verified, `0/28` quotients/splits | **Confirmed** `[pcc:unverified]` |
| **P4** | `0/28` leaking curves (`28,000` targets, `AUC ~ 0.50`, `max |Z| < 3.5`) | `0/28` leaking, `AUC_x = 0.5005`, `AUC_y = 0.5000`, `max|Z|_pooled = 1.666` (`curve = 2.576`) | **Confirmed** `[pcc:unverified]` |
| **P5** | `> 90%` lift breakdown on `28/28` curves, `0/28` CRT-lift solves | `28/28` curves `>= 99.20%` (mean `99.77%`, off-curve `88.43%`), `0/28` solves | **Confirmed** `[pcc:unverified]` |
| **P6** | `112/112` solves, `1.000000x` parity (`Z=0.0000`), OLS `[0.42, 0.58]`, `< 1 KiB`, `> 1x` wall | `112/112` verified, `112/112` parity (`1.000000x`, `Z=0.0000`), OLS `0.5243`, `720B/648B`, `31.54x` wall | **Confirmed** `[pcc:unverified]` |
| **P7** | Core Lean 4 `v4.34.1`, `>= 165` theorems, `0 sorry`, `[propext, Quot.sound]` | `224` public constructive theorems, `0 sorry`, `0` custom axioms, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PRNS-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/RnsCrtGarnerDecompositionEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1712Z-prime-rns-crt-garner-decomposition-ec.json`, `benchmarks/20261225-prime-rns-crt-garner-decomposition-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave107a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
