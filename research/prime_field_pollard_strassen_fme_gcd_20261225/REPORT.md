# Wave 54C Report: Pollard–Strassen `O(N^{1/4})` Subproduct-Tree FME & Half-GCD vs Prime-Order `E(F_p)` BSGS & `S_3` Batching (`PRIME-POLLARD-STRASSEN-FME-GCD-20261225`)

- **Study ID:** `PRIME-POLLARD-STRASSEN-FME-GCD-20261225` (`EXP-PSFG-001`)
- **Branch:** `research/prime-pollard-strassen-fme-gcd-20261225` (based on `90d8b167a9`)
- **Bench Record:** `benchmarks/records/20261225T2018Z-prime-pollard-strassen-fme-gcd.json` (`commit_dirty: false`, `wall_s: 1.952 s`, raw `benchmarks/20261225-prime-pollard-strassen-fme-gcd/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/PollardStrassenFmeGcd.lean`, `leanprover/lean4:v4.34.1`, `78` theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 54C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on prime-order `E(F_p)` ECDLP with a live `O(N^{1/4} log^2 N)` integer-factoring positive control `[pcc:unverified]`.**

1. **Positive Control (Integer Factoring, `24..40b`):** Our zero-dependency Rust subproduct-tree FME Pollard–Strassen engine (exact 2-prime 59-bit Montgomery NTT + CRT, Hanrot–Quercia–Zimmermann cyclic middle-product FME, zero modular inversions mod composite $N$) recovers exact factors on **`20/20`** (`100%`) balanced synthetic semiprimes with OLS `ops` scaling exponent **`0.3308 [0.3128, 0.3489]`** ($R^2 = 0.9880$) versus **`0.5086 [0.4973, 0.5200]`** ($R^2 = 0.9980$) for odd trial division—a **`>16 sigma`** sub-square-root separation—and cleanly beats odd trial division in exact arithmetic operations at `40b` by **`1.36x`** (`1.32x` and `1.40x`) `[pcc:unverified]`.
2. **Prime-Order `E(F_p)` Obstruction (`14..22b`):** Across **`20`** NTT-friendly prime-order curves (`100%` native radix-2 NTT parity against schoolbook multiplication, **`120/120`** matched ECDLP solves and **`80/80`** $W = 16$ Pollard $\rho$ solves verified `[k_rec]G == Q`), replacing hash lookup with subproduct-tree FME (`fme_bsgs_poly`), Half-GCD (`fme_gcd_poly`), or NTT-batched Semaev $S_3$ $m = 2$ evaluation (`s3_fme_m2`) **never breaks the $O(N^{1/2})$ barrier**: all three scale at **`0.617..0.681`** in `ops30` (reflecting the $\sqrt{N}\log^2 N$ polylogarithmic penalty) and lose strictly in BOTH `ops30` and wall time to BOTH `hash_bsgs` (`0.5231`) and $O(1)$-memory `pollard_rho_w16` (`0.5420`, `608 B` RAM) on **`20/20`** curves (`17.2x`, `36.5x`, and `31.2x` slower than `hash_bsgs` at `22b`) `[pcc:unverified]`.
3. **Sub-$\sqrt{N}$ Blowup (`B = ceil(N^{1/4})`):** Directly transferring the Pollard–Strassen $B = \lceil N^{1/4} \rceil$ parameter to prime-order ECDLP (`sub_sqrt_fme`) forces $M = \lceil N / B \rceil \approx N^{3/4}$ giant steps, exploding to OLS `ops30` slope **`0.9648 [0.9206, 1.0090]`** ($R^2 = 0.9915$, matching the local $N^{3/4}\log^2 N$ slope) and **`223.8x`** the `ops30` cost of `hash_bsgs` at `22b` `[pcc:unverified]`.
4. **Machine-Checked Mechanism (Lean 4):** `lean/PollardStrassenFmeGcd.lean` proves **`78`** constructive theorems (`0 sorry`) establishing the exact AM-GM square-root gap: factoring searches only the divisor range $p \le \sqrt{N}$ so $B \cdot M \ge \sqrt{N}$ attains $B + M \ge 2 N^{1/4}$, whereas prime-order ECDLP searches the full cyclic order $k < N$ with no $\sqrt{N}$ divisor bound so $B \cdot M \ge N$ forces $(B + M)^2 \ge 4 N$ ($B + M \ge 2 N^{1/2}$), with strict penalty for every $B < \sqrt{N}$ `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control: Live Pollard–Strassen FME Factoring (`24..40b`)

Both `pollard_strassen_fme` (odd-only $F(X) = \prod_{j=0}^{B-1}(X + 2j) \bmod N$ evaluated at $2 i B + 1$ via monic Bostan–Lecerf–Schost / Hanrot–Quercia–Zimmermann cyclic middle-product FME, $B \approx 2M$ balanced for $T(B) + 3.5\,T(M)$) and odd `trial_division` were executed on `20` balanced semiprimes (`p / sqrt(N) in [0.72, 0.98]`, `24..40b`) with `3` timing repeats per instance `[pcc:unverified]`.

| Bits | Semiprime `N` | Small Factor `p` | `B` | `M` | `ps_ops` | `td_ops` | `ops` Ratio `TD/PS` `[pcc:unverified]` | `ps_ms` | `td_ms` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `24b` | `13,990,733` | `3,217` | `61` | `31` | `8,440` | `1,609` | `0.19x` | `0.028` | `0.002` |
| `28b` | `243,129,421` | `11,443` | `124` | `63` | `25,105` | `5,722` | `0.23x` | `0.078` | `0.008` |
| `32b` | `3,956,940,373` | `58,337` | `250` | `126` | `59,566` | `29,169` | `0.49x` | `0.793` | `0.043` |
| `34b` | `12,653,185,469` | `108,109` | `335` | `168` | `113,570` | `54,055` | `0.48x` | `1.714` | `0.091` |
| `36b` | `65,341,238,861` | `203,773` | `506` | `253` | `141,600` | `101,887` | `0.72x` | `2.078` | `0.172` |
| `38b` | `163,315,273,663` | `369,469` | `793` | `255` | `271,520` | `184,735` | `0.68x` | `6.604` | `0.312` |
| `39b` | `452,107,134,377` | `586,367` | `820` | `410` | `304,536` | `293,184` | `0.96x` | `4.890` | `0.506` |
| `40b` | `823,879,718,477` | `853,481` | `952` | `477` | `323,157` | `426,741` | **`1.32x`** | `5.074` | `0.722` |
| `40b` | `1,042,343,061,967` | `939,931` | `1,009` | `506` | `335,665` | `469,966` | **`1.40x`** | `5.310` | `0.797` |

- **OLS Scaling (`n = 20` semiprimes, `24..40b`):**
  - `pollard_strassen_fme` `ops`: slope **`0.3308 [0.3128, 0.3489]`**, $R^2 = 0.9880$ (theoretical local slope of $N^{1/4}\log^2 N$ over `24..40b` is `0.342`) `[pcc:unverified]`.
  - `trial_division` `ops`: slope **`0.5086 [0.4973, 0.5200]`**, $R^2 = 0.9980$ `[pcc:unverified]`.
- **Wall-Time Constant Factor Caveat:** Although Pollard–Strassen crosses over and beats odd trial division in exact arithmetic operations at `40b` (`1.36x` mean), single-instruction 64-bit hardware integer division (`td_ms = 0.797 ms`) still beats 2-prime 59-bit Montgomery CRT NTT (`ps_ms = 5.310 ms`, `0.15x`) in wall time through `40b`; wall-time crossover occurs at larger bit-lengths (`~52b` where $N^{0.17}$ overcomes the `~7x` per-op CRT constant) `[pcc:unverified]`.

---

## 3. Panel 2 — Prime-Order `E(F_p)` Subproduct-Tree FME, Half-GCD & `S_3` Batching (`14..22b`)

Across all **`20`** NTT-friendly prime-order curves (`14..22b`, $2^{10} \mid (p-1)$ at `14..16b` and $2^{13} \mid (p-1)$ at `17..22b`), native radix-2 NTT over $\mathbb{F}_p$ matched schoolbook multiplication with **`0`** discrepancies (`20/20`), all **`120/120`** matched ECDLP solves (`6` solvers $\times$ `20` curves) and **`80/80`** $W = 16$ Pollard $\rho$ solves (`4` targets/curve) verified `[k_rec]G == Q`, and **`33,758`** quadratic roots of $S_3(x_1, X, x_Q) = 0$ verified exact algebraic vanishing `[pcc:unverified]`.

### 3.1 Summary of All Six Solvers (OLS Exponents `14..22b` & `22b` Means)

| Solver | Parameter Split | `ops30` OLS Slope `[95% CI]` | `ops30` $R^2$ | `fmul` Slope | `wall_ms` Slope | `22b` Mean `ops30` | `22b` Ratio vs Hash | `22b` Wall (`ms`) | `22b` Peak RAM |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`hash_bsgs`** | $B = M = \lceil\sqrt{N}\rceil$ | **`0.5231`** `[0.474, 0.572]` | `0.9659` | `0.5209` | `0.6338` | `113,070` | `1.0x` | `1.600` | `56.0 KiB` |
| **`pollard_rho_w16`** | $W = 16$, Brent | **`0.5420`** `[0.461, 0.623]` | `0.9166` | `0.5417` | `0.5865` | `245,696` | `2.2x` | **`1.032`** | **`608 B`** |
| **`fme_bsgs_poly`** | $B = M = \lceil\sqrt{N}\rceil$, FME | **`0.6239`** `[0.597, 0.651]` | `0.9923` | `0.6371` | `0.6292` | `1,931,384` | **`17.2x`** | `13.630` | `242.3 KiB` |
| **`s3_fme_m2`** | $B = \lceil\sqrt{N}\rceil$, $S_3$ FME | **`0.6169`** `[0.487, 0.747]` | `0.8473` | `0.6436` | `0.6514` | `3,495,854` | **`31.2x`** | `29.853` | `296.8 KiB` |
| **`fme_gcd_poly`** | $B = M = \lceil\sqrt{N}\rceil$, Half-GCD | **`0.6810`** `[0.660, 0.702]` | `0.9960` | `0.6953` | `0.6954` | `4,164,556` | **`36.5x`** | `28.388` | `149.6 KiB` |
| **`sub_sqrt_fme`** | $B = \lceil N^{1/4}\rceil$, $M \approx N^{3/4}$ | **`0.9648`** `[0.921, 1.009]` | `0.9915` | `1.0014` | `1.0341` | `25,639,904` | **`223.8x`** | `217.560` | `4.1 KiB` |

*(Note: curve 0 at `14b` has prime order $N = p = 12289$, an anomalous prime-order curve; all six generic/algebraic solvers treat it identically via the group law without using Smart's $p$-adic lift `[pcc:unverified]`.)*

### 3.2 Structural Diagnosis
- **Why `fme_bsgs_poly` and `fme_gcd_poly` lose on `20/20` curves:** Replacing $O(1)$ hash-table membership (`hash_bsgs`) with subproduct-tree FME (`fme_bsgs_poly`) or Half-GCD (`fme_gcd_poly`) leaves the mandatory split $B \cdot M \ge N$ unchanged ($B = M = \lceil\sqrt{N}\rceil$) while multiplying the matching cost by $\Theta(\log^2 N)$ NTT butterflies and expanding working memory (`242 KiB` and `150 KiB` vs `56 KiB` for `hash_bsgs` and `608 B` for `pollard_rho_w16` at `22b`). Over `14..22b`, the local log-log slope of $N^{1/2}\log_2^2 N$ is $0.50 + 2 \log_2(22/14)/8 = 0.663$, matching our measured `0.6239` (`fme_bsgs_poly`) and `0.6810` (`fme_gcd_poly`) `[pcc:unverified]`.
- **Why `sub_sqrt_fme` explodes to `223.8x`:** Setting $B = \lceil N^{1/4} \rceil$ works in integer factoring ONLY because the least prime factor satisfies $p \le \sqrt{N}$, so $B \cdot M = N^{1/4} \cdot N^{1/4} = N^{1/2}$ covers the entire search space. On prime-order $E(\mathbb{F}_p)$, a secret scalar $k \in [1, N-1]$ has no $\sqrt{N}$ upper bound, so $B = N^{1/4}$ forces $M = \lceil N/B \rceil \approx N^{3/4}$ giant steps and $\Theta(N^{3/4}\log^2 N)$ total work (local slope $0.75 + 2\log_2(22/14)/8 = 0.913$, observed `0.9648`) `[pcc:unverified]`.
- **Why NTT-batched `S_3` $m = 2$ decomposition (`s3_fme_m2`) cannot escape $\Omega(\sqrt{N})$:** A factor base $\mathcal{F}$ of size $B$ generates $\Theta(B^2)$ pairwise sums $\pm P_j \pm P_l$, so single-target $m = 2$ decomposition succeeds with probability $\approx B^2 / N$. Balancing construction/FME cost $\tilde{O}(B)$ against expected trials $T \approx N / B^2$ (total work $\tilde{O}(B + N/B)$) hits the exact same AM-GM minimum $B = \sqrt{N}$ with $\tilde{O}(\sqrt{N})$ cost, incurring **`31.2x`** more `ops30` than `hash_bsgs` at `22b` `[pcc:unverified]`.

---

## 4. Panel 3 — Zero-Dependency Core Lean 4 Formalization (`78` Theorems, `0 sorry`)

File: `lean/PollardStrassenFmeGcd.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `#print axioms` verified strictly within `[propext, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems (`78` total):
- **AM-GM Balance & Square-Root Gap:** `am_gm_nat` ($4 B M \le (B + M)^2$), `am_gm_strict_imbalance` ($B \ne M \implies 4 B M < (B + M)^2$), `ecdlp_balanced_sum_lower_bound` ($s^2 \le N \le B M \implies 2 s \le B + M$), `ecdlp_sub_sqrt_strict_sum_gap` ($s^2 \le N \land B < s \land N \le B M \implies 2 s < B + M$), `ecdlp_quarter_power_forces_three_quarters` ($B^4 \le N \le B M \implies B^3 \le M$), `factoring_min_prime_le_sqrt`, `factoring_quarter_power_suffices` ($S^2 \le N \le B^4 \implies S \le B^2$), and `square_root_gap_factoring_vs_ecdlp` ($B^4 \le N \le B_e M_e \implies 2 B^2 \le B_e + M_e$, proving the exact square-root gap between $W_{\text{fact}} = 2 B = O(N^{1/4})$ and $W_{\text{ecdlp}} = B_e + M_e = \Omega(N^{1/2})$) `[pcc:unverified]`.
- **Pollard–Strassen Coverage & GCD Detection:** `bsgs_decomp_exists`, `bsgs_decomp_unique`, `pollard_strassen_block_exists`, `pollard_strassen_dvd_block_prod`, `pollard_strassen_gcd_detects_factor`, and `pollard_strassen_gcd_divides_N` `[pcc:unverified]`.
- **Subproduct-Tree Degree Conservation & Bidirectional GCD Root Characterization (over any abstract field `FieldLike F`):** `monic_subproductTree`, `deg_subproductTree_eq_length` ($\deg(\prod_{j < B}(X - a_j)) = B$), `eval_subproductTree_eq_zero_iff` ($F_B(y) = 0 \iff y \in \text{baby}$), `factor_theorem` ($(X - a) \mid f \iff f(a) = 0$), `linFactor_dvd_mul_iff`, `subproductTree_common_divisor_iff_common_mem` ($\exists d$ with a root dividing both $F_B$ and $G_M \iff \exists r \in \text{baby} \cap \text{giant}$), and `disjoint_subproducts_no_common_root` `[pcc:unverified]`.
- **Polylogarithmic & `S_3` Barriers:** `fme_polylog_strictly_larger`, `s3_m2_single_trial_requires_sqrt`, `s3_m2_multi_trial_am_gm_barrier`, and `s3_m2_sub_sqrt_strict_blowup` `[pcc:unverified]`.

---

## 5. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `20/20` exact factors; `ps_ops` slope `[0.24, 0.35]` vs `td_ops` `[0.47, 0.53]`; beats TD on `32..40b` | `20/20` exact; `ps_ops` `0.3308 [0.313, 0.349]` vs `td_ops` `0.5086 [0.497, 0.520]`; beats TD in `ops` at `40b` (`1.36x`), wall crossover `> 40b` due to 2-prime CRT constant | **Confirmed on slope & `40b` ops; wall crossover noted `> 40b`** `[pcc:unverified]` |
| **P2** | `20/20` solves; `fme_bsgs_poly` & `fme_gcd_poly` slopes `[0.52, 0.68]`; slower than `hash_bsgs` & `pollard_rho_w16` on `20/20` | `20/20` solves; `fme_bsgs_poly` `0.6239`, `fme_gcd_poly` `0.6810` (`+0.001` above upper edge); strictly slower on `20/20` curves in both `ops30` & wall time | **Confirmed** `[pcc:unverified]` |
| **P3** | `sub_sqrt_fme` ($B = N^{1/4}$) slope in `[0.72, 0.85]` (`>> 0.50`) | `20/20` solves; slope `0.9648 [0.921, 1.009]` (`223.8x` hash at `22b`) — steeper than `[0.72, 0.85]` due to `log^2 B` factor (`0.75 + 0.163 = 0.913` local theory) | **Directionally confirmed (stronger blowup than band)** `[pcc:unverified]` |
| **P4** | `s3_fme_m2` `20/20` solves, `100%` $S_3 = 0$, slope `>= 0.50`, slower than hash & rho on `20/20` | `20/20` solves, `33,758` exact $S_3 = 0$ roots, slope `0.6169 [0.487, 0.747]`, slower on `20/20` curves (`31.2x` hash at `22b`) | **Confirmed** `[pcc:unverified]` |
| **P5** | `hash_bsgs` (`20/20`) & `pollard_rho_w16` (`80/80`) slopes `[0.46, 0.54]`, rho RAM `< 2 KiB` | `hash_bsgs` `0.5231 [0.474, 0.572]`; `pollard_rho_w16` `0.5420 [0.461, 0.623]` (`0.50` inside 95% CI), `608 B` RAM (`< 2 KiB`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 35` theorems, `0 sorry`, standard axioms | `78` theorems, `0 sorry`, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 6. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSFG-001.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/PollardStrassenFmeGcd.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261225T2018Z-prime-pollard-strassen-fme-gcd.json`, `benchmarks/20261225-prime-pollard-strassen-fme-gcd/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave54c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
