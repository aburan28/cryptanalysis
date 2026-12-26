# Wave 103A Report: Coppersmith's Method & Howgrave-Graham Small-Roots `LLL` Wall on Prime-Order `E(F_p)` (`PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-SMALL-ROOTS-LLL-EC-WALL-20261225`)

- **Study ID:** `PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-SMALL-ROOTS-LLL-EC-WALL-20261225` (`EXP-PCOP-001`)
- **Branch:** `research/prime-coppersmith-howgrave-graham-small-roots-ec-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1529Z-prime-coppersmith-howgrave-graham-ec.json` (`commit_dirty: false`, `wall_s: 2.218 s`, raw `benchmarks/20261225-prime-coppersmith-howgrave-graham-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `7/7` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency Core Lean 4 (`lean/CoppersmithHowgraveGrahamEcWall.lean`, `leanprover/lean4:v4.34.1`, `233` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, slope, AUC, MI, or timing claim below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 103A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative structural obstruction on cold prime-order `E(F_p)` ECDLP alongside three live `100.0%` polynomial-time Coppersmith / Howgrave-Graham positive controls `[pcc:unverified]`.**

1. **Positive Control A (`e = 3` Stereotyped RSA, `36..54b`):** Our zero-dependency Rust `BigInt` + `f64` Gram–Schmidt `LLL` + Rolle integer root-finder (`m = 3, t = 3, w = 12`) satisfies the exact `BigInt` Howgrave-Graham norm inequality `w * ||h(xX)||_2^2 < M^{2m}` on **`24/24`** (`100.0%`, max norm ratio **`0.1975 < 1.0`**) and recovers exact `x_rec == x_0` over $\mathbb{Z}$ on **`24/24`** (`100.0%`) moduli with polynomial-time `LLL` ops OLS slope **`0.0349 [0.0269, 0.0429]`** ($R^2 = 0.7896$, `<< 0.50`) versus exponential brute force (`0.2157`) `[pcc:unverified]`.
2. **Positive Control B (Partial-Factor RSA & Bivariate Small-Root Congruences, `36..54b`):** The same Howgrave-Graham engine factors **`24/24`** (`100.0%`) RSA moduli given high bits of $p = p_0 + x_0$ ($|x_0| < M^{1/4 - 0.05}$, `m = 5, t = 5, w = 10`, `24/24` norm satisfaction, OLS slope **`0.0174 [0.0075, 0.0273]`** `<< 0.50`) and recovers **`24/24`** (`100.0%`) planted small-root bivariate modular congruences $a x + b y + c \equiv 0 \pmod p$ ($|x_0|, |y_0| < p^{1/3}$, `24/24` dual-vector Howgrave-Graham norm satisfaction) `[pcc:unverified]`.
3. **Panel 3A (Exact Prime-Field `E(F_p)` Univariate Degree Collapse & Bivariate `S_3` Contradiction Wall):**
   - **Univariate `P_{DLP}` wall:** Across `16/16` small prime-order curves ($p \in [101, 443]$, $N < p$, `100%` Lagrange interpolation parity), $P_Q(k) \equiv x([k]G) - x(Q) \pmod p$ has degree $d \ge 0.979 (N - 1)$, collapsing Coppersmith's root bound $N^{1/d}$ to at most **`1.0499 < 2`** (`0/16` curves yield any nontrivial recoverable root) `[pcc:unverified]`.
   - **Bivariate Semaev `S_3` threshold-vs-smoothness contradiction (`28` cold curves, `12..18b`):** Live bivariate Howgrave-Graham shift lattices for $S_3(x_1, x_2; x_Q) \equiv 0 \pmod p$ violate the norm threshold on **`28/28`** cold curves (`0/28` valid non-trivial short vectors) at $B = \lceil p^{1/3} \rceil$ (min norm ratio **`395.3x`** in `9x9` and **`527.0x`** in `16x16`, rising to `4,575.7x` at `18b`) and at $B = \lceil p^{1/4} \rceil$ (`0/28`). Even granting an optimistic Coppersmith oracle at $B = \lceil p^{1/4} \rceil$ ($X \cdot Y = p^{1/2}$), exact smoothness matches $B^2/(2p)$ (`28,000` cold targets: `119` obs vs `113.58` exp, ratio **`1.0477`**), and bare relation-harvesting work $|S|/p_{\text{exact}} \sim p / B \ge p^{3/4}$ scales at OLS slope **`0.8079 [0.7144, 0.9014]`** ($R^2 = 0.9239$, `>> 0.50`) `[pcc:unverified]`.
4. **Panels 3B & 4 (Residual Independence & Head-to-Head vs `W = 16` Negation Pollard $\rho$):** Across `28,000` cold targets (`28` curves), `0/28` curves show small-coordinate $x(Q) \le p^{1/3}$ excess (`max |Z| = 3.27 < 3.5`). Across `5,600` live `9x9` `S_3` LLL reductions (`200`/curve), non-trivial short-vector log-norms leak zero folded-scalar information (`mean AUC = 0.5059`, `mean MI_bc = 0.0069` bits, `max |Z| = 2.57 < 3.5`, `0/28` significant curves). `W = 16` negation Pollard $\rho$ verifies **`112/112`** (`100.0%`) exact cold solves with OLS `ops30` slope **`0.5319 [0.4530, 0.6109]`** (`768 B` $O(1)$ RAM) and strictly beats cold `S_3` Coppersmith on **`28/28`** cold curves (`721.5x` faster at `12b`, **`2,191.1x`** faster at `18b`) `[pcc:unverified]`.
5. **Panel 5 (Core Lean 4 Formalization):** `lean/CoppersmithHowgraveGrahamEcWall.lean` proves **`233`** constructive theorems (`0 sorry`, `[propext, Quot.sound]` only) certifying discrete Cauchy–Schwarz, univariate and bivariate Howgrave-Graham over $\mathbb{Z}$, univariate high-degree collapse, the bivariate `S_3` threshold-vs-smoothness dichotomy ($W^4 \ge p^3$ and Jochemsz–May $W^6 \ge p^5$), and concrete `secp256k1` certification: optimistic $B \le 2^{64} \implies W \ge 2^{192}$ (**`+64` bits worse than `2^{128}` Pollard $\rho$**), and exact Jochemsz–May $W > 2^{213}$ (**`+85` bits worse**) `[pcc:unverified]`.

---

## 2. Panels 1 & 2 — Live Positive Controls (`72/72` Exact Recoveries, `100.0%`)

| Control Panel | Instances (`36..54b`) | Lattice Dim `w` | HG Norm Satisfied | Exact Recovery | Max HG Norm Ratio | `LLL` Ops OLS `[95% CI]` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| **Panel 1:** `e = 3` Stereotyped RSA (`|x_0| < M^{1/3-0.08}`) | `24` | `12` (`m=3, t=3`) | **`24/24`** (`100%`) | **`24/24`** (`100%`) | `0.1975` (`< 1.0`) | **`0.0349`** `[0.027, 0.043]` |
| **Panel 2A:** Partial-Factor RSA (`|x_0| < M^{1/4-0.05}`) | `24` | `10` (`m=5, t=5`) | **`24/24`** (`100%`) | **`24/24`** (`100%`) | `0.1318` (`< 1.0`) | **`0.0174`** `[0.008, 0.027]` |
| **Panel 2B:** Bivariate Linear `ax+by+c=0 mod p` (`< p^{1/3}`) | `24` | `3` (dual short) | **`24/24`** (`100%`) | **`24/24`** (`100%`) | `0.0417` (`< 1.0`) | `~0.03` (`< 0.01 ms`/inst) |

Representative `e = 3` RSA (`54b`, `M = 14,461,921,965,410,461`, `X = 12,414`, `x_0 = 10,089`): exact `BigInt` Howgrave-Graham norm ratio **`0.0496`**, recovered `x_rec = 10,089` in `4.38 ms`. Representative partial-factor RSA (`54b`, `M = 14,403,490,827,932,299`, `p = 129,371,629`, `X = 1,704`): norm ratio **`0.0260`**, exact factorization recovered in `0.86 ms` `[pcc:unverified]`.

---

## 3. Panel 3A, 3B & 4 — Prime-Field `E(F_p)` Obstruction & Head-to-Head (`12..18b`)

### 3.1 Univariate `P_{DLP}` Interpolation Collapse (`16` Small Curves, `p in [101, 443]`)
All `16/16` prime-order curves ($N < p$) passed `100%` Lagrange evaluation parity across all $N - 1$ scalars; representative curves: `p = 101, N = 97 -> d = 94, N^{1/d} = 1.0499`; `p = 199, N = 193 -> d = 190, N^{1/d} = 1.0281`; `p = 317, N = 307 -> d = 304, N^{1/d} = 1.0190`; `p = 443, N = 431 -> d = 428, N^{1/d} = 1.0143` (`0/16` reach `X = 2`) `[pcc:unverified]`.

### 3.2 Cold Prime-Order `E(F_p)` Summary by Bit-Length (`28` Curves, `28,000` Cold Targets, `5,600` Live `S_3` LLL Audits, `112` Pollard $\rho$ Solves)

| Bits | Curves | Mean `B_3` | Mean `B_4` | Min `S_3` `9x9` HG Ratio (`B_3`) | Mean `B_4` Rel-Work `|S|/p_split` | Mean `W=16` Rho `ops30` | Mean `S_3 / Rho` Ratio `[pcc:unverified]` | Mean LLL `AUC` | Mean LLL `MI_bc` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4` | `15.0` | `8.0` | `395.3x` (`0/4`) | `427.1` | `6,041` | `721.5x` | `0.5250` | `0.0148` |
| `13b` | `4` | `18.5` | `9.2` | `510.6x` (`0/4`) | `717.5` | `8,417` | `791.2x` | `0.5035` | `0.0052` |
| `14b` | `4` | `23.2` | `10.8` | `1,115.0x` (`0/4`) | `1,477.4` | `15,927` | `814.9x` | `0.5336` | `0.0039` |
| `15b` | `4` | `28.5` | `12.5` | `1,609.1x` (`0/4`) | `2,704.1` | `22,861` | `1,187.3x` | `0.5231` | `0.0061` |
| `16b` | `4` | `39.0` | `16.0` | `2,481.4x` (`0/4`) | `4,935.0` | `24,573` | `1,996.0x` | `0.4697` | `0.0076` |
| `17b` | `4` | `46.0` | `18.2` | `2,899.4x` (`0/4`) | `6,977.2` | `41,368` | `1,906.9x` | `0.4924` | `0.0095` |
| `18b` | `4` | `56.8` | `21.0` | `4,575.7x` (`0/4`) | `11,712.1` | `51,849` | **`2,191.1x`** | `0.4939` | `0.0014` |

- **Empirical vs Theoretical Smoothness (`28,000` cold targets):** At $B_4 = \lceil p^{1/4} \rceil$, `119` observed splits vs `113.58` expected (`obs/exp = 1.0477`, `mean exact/theo = 0.8450` reflecting small-$B$ discrete rounding); at $B_3 = \lceil p^{1/3} \rceil$, `542` observed vs `521.58` expected (`obs/exp = 1.0392`) `[pcc:unverified]`.
- **Why no factor-base choice `B` can break the wall:** For $S_3(x_1, x_2; x_Q)$ (degree `2` in each variable, square Newton polygon $[0,2]^2$), the exact Jochemsz–May asymptotic Howgrave-Graham threshold is $B < p^{1/6}$ (`X*Y < p^{1/3}`), forcing $W_{\text{rel}} \ge p / B \ge p^{5/6}$. Even under the generous optimistic bound $X \cdot Y \le p^{1/2}$ ($B \le p^{1/4}$), collecting $|S| \approx B/2$ relations at density $B^2/(2p)$ requires $W_{\text{rel}} \ge p / B \ge p^{3/4} \gg p^{1/2}$, scaling empirically at OLS **`0.8079`** (`2,191x` slower than `W = 16` Pollard $\rho$ at `18b`) `[pcc:unverified]`.

---

## 4. Panel 5 — Core Lean 4 Formalization (`233` Theorems, `0 sorry`)

File: `lean/CoppersmithHowgraveGrahamEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `233` public constructive theorems, `0 sorry`, `#print axioms` verified strictly within `[propext, Quot.sound]` — zero `Classical.choice`!) `[pcc:unverified]`.

Key machine-checked theorems:
- **Discrete Cauchy–Schwarz & Constructive Howgrave-Graham:** `cauchy_schwarz_int`, `sumAbsInt_sq_le_len_mul_normSq`, `howgrave_graham_zero_over_Z`, `howgrave_graham_univariate_theorem`, `howgrave_graham_univariate_pow`, `howgrave_graham_divisor_pow`, `howgrave_graham_bivariate_theorem`, `shift_poly_divisible`, `divisor_shift_divisible`, `lll_certifies_hg_norm`, `rsa_e3_m3_t3_threshold`, `rsa_partial_m5_t5_threshold`, `biv_2x2_unique_solution` `[pcc:unverified]`.
- **Univariate High-Degree Collapse:** `coppersmith_high_degree_trivial`, `coppersmith_root_bound_le_one`, `dlp_interpolation_collapses_coppersmith`, `dlp_half_degree_collapses`, `secp256k1_univariate_dlp_collapse` `[pcc:unverified]`.
- **Bivariate `S_3` Contradiction & Dichotomy:** `bivariate_coppersmith_s3_wall` ($B^4 \le p \land W B \ge p \implies W^4 \ge p^3$), `bivariate_coppersmith_s3_wall_factor2` ($W^4 \ge 16 p^3$), `jochemsz_may_s3_wall` ($B^6 \le p \land W B \ge p \implies W^6 \ge p^5$), `bivariate_s3_strictly_worse_than_rho`, `coppersmith_smoothness_dichotomy` ($\forall B,\, p < B^4 \lor p^3 \le W^4$), `sub_rho_violates_b4_by_factor_p`, `s3_end_to_end_work_wall`, `m_variate_semaev_worse_than_rho` `[pcc:unverified]`.
- **Concrete `secp256k1` & Standard-Curve Certification:** `secp256k1_coppersmith_optimistic_B_bound` ($B \le 2^{64}$), `secp256k1_coppersmith_s3_work_ge_192_bits` ($W \ge 2^{192}$), `secp256k1_coppersmith_64_bits_worse_than_rho` (`+64` bits worse than `2^{128}` Pollard $\rho$), `secp256k1_jm_85_bits_worse_than_rho` (`+85` bits worse), `p256_coppersmith_64_bit_gap`, `p384_coppersmith_96_bit_gap`, `p521_coppersmith_work_gt_390_bits`, `ed25519_coppersmith_work_gt_191_bits`, and `wave103a_secp256k1_master_certification` `[pcc:unverified]`.

---

## 5. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` `e = 3` RSA norm & root recovery; OLS `<= 0.15 << 0.50` | `24/24` norm (`max 0.1975`), `24/24` exact recovery, OLS `0.0349 [0.027, 0.043]` | **Confirmed** `[pcc:unverified]` |
| **P2** | `24/24` partial-factor RSA (OLS `<= 0.15`) + `24/24` bivariate linear | `24/24` factors (OLS `0.0174 [0.008, 0.027]`), `24/24` bivariate exact | **Confirmed** `[pcc:unverified]` |
| **P3** | `16/16` `P_DLP` `N^{1/d} < 2`; `0/28` `S_3` HG at `B_3`; `B_4` rel work OLS `>= 0.72` | `16/16` (`max 1.0499`); `0/28` (`min 395.3x` / `527.0x`); `B_4` `obs/exp = 1.048`, OLS `0.8079 [0.714, 0.901]` | **Confirmed** `[pcc:unverified]` |
| **P4** | `0/28` small-`x` & LLL norm leakage (`AUC [0.48, 0.52]`, `MI_bc <= 0.02`, `max |Z| < 3.5`) | `0/28` small-`x` (`max |Z| = 3.27`); `0/28` LLL (`mean AUC = 0.5059`, `MI_bc = 0.0069`, `max |Z| = 2.57`) | **Confirmed** `[pcc:unverified]` |
| **P5** | `112/112` `W = 16` negation rho (`OLS [0.44, 0.56]`, `< 2 KiB`), beats `S_3` on `28/28` | `112/112` verified, OLS `0.5319 [0.453, 0.611]`, `768 B` RAM, beats `S_3` on `28/28` (`2,191x` at `18b`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 150` theorems, `0 sorry`, `[propext, Quot.sound]` only | `233` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 6. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PCOP-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/CoppersmithHowgraveGrahamEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1529Z-prime-coppersmith-howgrave-graham-ec.json`, `benchmarks/20261225-prime-coppersmith-howgrave-graham-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave103a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
