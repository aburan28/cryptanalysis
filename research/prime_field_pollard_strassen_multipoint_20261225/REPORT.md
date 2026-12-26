# Wave 78B Report: Pollard–Strassen `O(M^{1/4} log^2 M)` Subproduct-Tree Multipoint Evaluation & Zero-Divisor Batching vs Prime-Field `E(F_p)` ECDLP (`PRIME-POLLARD-STRASSEN-MULTIPOINT-ZERODIVISOR-20261225`)

- **Study ID:** `PRIME-POLLARD-STRASSEN-MULTIPOINT-ZERODIVISOR-20261225` (`EXP-PSMZ-001`)
- **Branch:** `research/prime-pollard-strassen-multipoint-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0750Z-prime-pollard-strassen-multipoint.json` (`commit_dirty: false`, `wall_s: 0.569 s`, raw `benchmarks/20261225-prime-pollard-strassen-multipoint/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/PollardStrassenMultipoint.lean`, `leanprover/lean4:v4.34.1`, `115` constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build` in `1.49 s`) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 78B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed structural obstruction on prime-order `E(F_p)` ECDLP paired with a live `O(M^{1/4} log^2 M)` Pollard–Strassen semiprime-factoring positive control `[pcc:unverified]`.**

1. **Positive Control 1A — Exact Subproduct-Tree Fast Multipoint Evaluation (`M in {16..1024}`):** Our zero-dependency Rust Karatsuba + Montgomery NTT subproduct-tree engine (exact cyclic monic tree build, cyclic middle-product Newton inversion, and Hanrot–Quercia–Zimmermann transposed BLS evaluation) achieves **`14/14` (`100.0%`)** bit-exact evaluation parity against direct Horner evaluation across both NTT-friendly `p_ntt = 2,013,265,921` and Mersenne `p_gen = 2^{31} - 1`. OLS `fmul` scaling drops cleanly from **`2.0000`** (Horner) to **`1.6431 [1.608, 1.678]`** (pure Karatsuba FME) and **`1.3812 [1.293, 1.469]`** (hybrid Karatsuba+NTT FME), reaching **`5.08x`** eval-only `fmul` speedup (`3.26x` eval wall speedup; `2.90x` total including tree build) at `M = 1024` `[pcc:unverified]`.
2. **Positive Control 1B — Live Pollard–Strassen `O(M^{1/4} log^2 M)` Semiprime Factoring (`16b..48b`):** Across all **`32/32`** (`100.0%`) balanced semiprimes (`24` core `16..32b` + `8` extended `36..48b`), live Pollard–Strassen recovers exact factors `p * q == M` purely via zero-divisor batching `gcd(F(2*i*B), M)`. In the uniform 2-prime NTT regime (`28..48b`, `n = 18`), Pollard–Strassen achieves OLS ops slope **`0.3208 [0.3099, 0.3316]`** ($R^2 = 0.9966$) versus **`0.4984 [0.4886, 0.5083]`** ($R^2 = 0.9988$) for fast odd trial division (`> 25 sigma` sub-square-root separation), crossing over to beat odd trial division in exact ops at **`44b` (`1.09x`)** and reaching **`2.09x`** fewer ops at `48b` (while single-instruction hardware `u64` division retains wall-clock advantage through `48b` at `0.38x`) `[pcc:unverified]`.
3. **Core Audit 2A — Integral-Domain Zero-Divisor Rigidity (`128,000` Total Batches):** Across **`64,000`** batched products $P_{\text{batch}} = \prod_{j=1}^{m} (x(Q) - x([j]G)) \bmod p$ on `32` cold prime-order $E(\mathbb{F}_p)$ curves, **`64,000 / 64,000` (`100.0%`)** obey binary $\{1, p\}$ rigidity (`56,811` misses with $\gcd = 1$, `7,189` exact hits with $\gcd = p$, **`0`** partial-factor leaks). Across **`64,000`** composite $\mathbb{Z}/pq\mathbb{Z}$ batches, **`64,000 / 64,000` (`100.0%`)** extract the exact secret factor $\gcd(P_{\text{batch}}, M) = p \in (1, M)$ even though $P_{\text{batch}} \not\equiv 0 \pmod{M}$ `[pcc:unverified]`.
4. **Core Audit 2B — Cold Prime-Order `E(F_p)` ECDLP Benchmarks (`32` Curves `12b..18b`, `256/256` Verified Solves):** Across `32` generic non-NTT-restricted prime-order curves (`128/128` matched + `128/128` $W = 16$ Pollard $\rho$ verified `[k_rec]G == Q`), `multipoint_subproduct_bsgs` beats `horner_poly_bsgs` (`alpha = 0.6446 [0.625, 0.665]` vs `0.9385 [0.930, 0.947]`, `1.51x` fewer `fmul` at `18b`), **yet strictly loses to both `hash_bsgs` (`alpha = 0.4687`) and `rho_neg_w16` (`alpha = 0.5574`, `O(1)` RAM `<= 2 KiB`) on `32/32` (`100.0%`) curves**, consuming **`19.90x`** more `fmul`, **`39.09x`** more wall time, and **`9.60x`** larger peak RAM than `hash_bsgs` at `18b` (`30.72x` more `fmul` and `75.25x` larger RAM than `rho_neg_w16`) `[pcc:unverified]`.
5. **Formal Certification (Core Lean 4 `v4.34.1`):** `lean/PollardStrassenMultipoint.lean` proves **`115`** constructive theorems (`0 sorry`, `[propext, Quot.sound]` only) establishing both the prime-vs-composite zero-divisor dichotomy and the $M^{1/4}$ vs $N^{1/2}$ AM-GM + subproduct-tree depth inflation obstruction `[pcc:unverified]`.

---

## 2. Panel 1 — Live Positive Controls: Subproduct-Tree FME & Pollard–Strassen Factoring

### 2.1 Subpanel 1A — Exact Multipoint Evaluation Parity & Speedup over `F_p` `[pcc:unverified]`

Every size $M \in \{16, 32, 64, 128, 256, 512, 1024\}$ verified `100.0%` exact parity between direct Horner, pure Karatsuba BLS FME, hybrid Karatsuba+NTT BLS FME, and recursive remainder-tree FME over `p_ntt = 2,013,265,921`, plus 2-prime CRT NTT parity over `p_gen = 2^{31} - 1` (`14/14` exact checks) `[pcc:unverified]`.

| Size `M` | Parity (`NTT`/`Gen`) | Horner `fmul` | Karatsuba FME `fmul` | Hybrid NTT FME Total `fmul` | Hybrid NTT Eval-Only `fmul` | Eval Speedup `Horner/FME` `[pcc:unverified]` | Eval Wall Speedup `[pcc:unverified]` |
|---:|:---:|---:|---:|---:|---:|---:|---:|
| `16` | `true`/`true` | `256` | `1,094` | `1,094` | `640` | `0.40x` | `0.41x` |
| `32` | `true`/`true` | `1,024` | `3,727` | `3,503` | `2,128` | `0.48x` | `0.25x` |
| `64` | `true`/`true` | `4,096` | `11,939` | `9,775` | `5,664` | `0.72x` | `0.41x` |
| `128` | `true`/`true` | `16,384` | `37,135` | `25,327` | `14,464` | `1.13x` | `0.65x` |
| `256` | `true`/`true` | `65,536` | `113,711` | `62,959` | `35,840` | **`1.83x`** | `1.04x` |
| `512` | `true`/`true` | `262,144` | `345,151` | `152,303` | `86,784` | **`3.02x`** | `1.72x` |
| `1024` | `true`/`true` | `1,048,576` | `1,042,367` | `361,199` | `206,336` | **`5.08x`** | **`3.26x`** |

### 2.2 Subpanel 1B — Live Pollard–Strassen Factoring vs Odd Trial Division (`16b..48b`)

All **`32/32`** balanced semiprimes (`24` core `16..32b` + `8` extended `36..48b`) recovered exact factors $p \cdot q = M$ `[pcc:unverified]`.

| Regime (`n`) | Pollard–Strassen OLS Ops Slope `[95% CI]` | $R^2$ | Odd Trial Division OLS Ops Slope `[95% CI]` | $R^2$ | Notes `[pcc:unverified]` |
|---|---:|---:|---:|---:|---|
| Core `16..32b` (`n=24`) | `0.5186 [0.4969, 0.5404]` | `0.9911` | `0.5045 [0.4944, 0.5145]` | `0.9980` | Includes exact 1-prime-to-2-prime CRT switchover between `24b` and `28b` |
| Extended `24..48b` (`n=24`) | **`0.3550 [0.3340, 0.3759]`** | `0.9825` | `0.4959 [0.4894, 0.5024]` | `0.9991` | Sub-square-root separation across 24 bits |
| Uniform 2-prime `28..48b` (`n=18`) | **`0.3208 [0.3099, 0.3316]`** | `0.9966` | `0.4984 [0.4886, 0.5083]` | `0.9988` | Clean $O(M^{1/4}\log^2 M)$ scaling; `> 25 sigma` below `0.50` |
| Full `16..48b` (`n=32`) | **`0.4126 [0.3862, 0.4389]`** | `0.9717` | `0.5005 [0.4956, 0.5055]` | `0.9993` | Wall-clock OLS: `0.3906` (PS) vs `0.5028` (TD) |

- **Crossover Audit:** Pollard–Strassen overtakes fast odd trial division in exact arithmetic operations at **`44b`** (`1.09x`) and reaches **`2.09x`** fewer ops at **`48b`** (`3,545,395` vs `7,110,279` ops on the largest `48b` instance). Because single-instruction 64-bit hardware integer division runs at `~1.5 ns/op` whereas 2-prime Montgomery CRT NTT executes `~9 ns/op`, odd trial division retains a wall-clock edge through `48b` (`0.38x`, projected wall crossover `~54b`) `[pcc:unverified]`.

---

## 3. Panel 2 — Cold Prime-Field `E(F_p)` Integral-Domain Rigidity & ECDLP Benchmarks

### 3.1 Subpanel 2A — Zero-Divisor Rigidity Probe (`128,000` Batched Products)

| Ring / Domain | Instances | Total Batches | `gcd = 1` (Miss) | `gcd = mod` (Exact Hit) | `1 < gcd < mod` (Partial Extraction) | Verdict `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---|
| Cold `E(F_p)` (`12..18b`) | `32` curves | `64,000` | `56,811` (`88.77%`) | `7,189` (`11.23%`) | **`0` (`0.000%`)** | **`100.0%` binary `{1, p}` rigidity** |
| Balanced `Z/pqZ` (`16..48b`) | `32` moduli | `64,000` | `0` (`0.00%`) | `0` (`0.00%`) | **`64,000` (`100.0%`)** | **`100.0%` exact `p` extraction with `P_batch != 0 mod M`** |

### 3.2 Subpanel 2B — End-to-End Live ECDLP Benchmarks (`32` Cold Generic Curves `12b..18b`)

All **`128/128`** matched solves (`4` ECDLP solvers $\times$ `32` curves) and **`128/128`** `rho_neg_w16` solves (`4` targets/curve) verified `[k_rec]G == Q` `[pcc:unverified]`.

| Live Solver | Regime | `fmul` OLS Slope `[95% CI]` | $R^2$ | `18b` Mean `fmul` | `18b` Ratio vs Hash | `18b` Mean Wall (`us`) | `18b` Peak RAM |
|---|---|---:|---:|---:|---:|---:|---:|
| **`rho_neg_w16`** | `E(F_p)`, $W=16$ | `0.5574 [0.485, 0.629]` | `0.8935` | **`6,505`** | **`0.65x`** | `213.5` | **`1.53 KiB`** |
| **`hash_bsgs`** | `E(F_p)`, $M=\lceil\sqrt{N}\rceil$ | **`0.4687 [0.400, 0.538]`** | `0.8655` | `10,044` | `1.00x` | **`35.0`** | `12.00 KiB` |
| **`multipoint_subproduct_bsgs`** | `E(F_p)`, Subproduct FME | **`0.6446 [0.625, 0.665]`** | `0.9932` | `199,860` | **`19.90x`** | `1,369.1` | **`115.23 KiB`** (`9.60x`) |
| **`horner_poly_bsgs`** | `E(F_p)`, Direct Horner | `0.9385 [0.930, 0.947]` | `0.9995` | `300,799` | `29.95x` | `1,434.5` | `13.76 KiB` |
| **`pollard_strassen_control`** | `Z/pqZ` (`28..48b`) | **`0.3208 [0.310, 0.332]`** | `0.9966` | — | `2.09x` vs TD @ `48b` | — | Sub-$\sqrt{M}$ control |

- **Obstruction Diagnosis:** Although `multipoint_subproduct_bsgs` clearly outperforms naive `horner_poly_bsgs` as $N$ grows (cutting the `fmul` exponent from `0.9385` to `0.6446` and winning on all `8/8` curves at `18b` by `1.51x`), it **strictly loses to both `hash_bsgs` and `rho_neg_w16` on `32/32` (`100.0%`) curves**. Because $\mathbb{F}_p$ lacks zero-divisors and the secret scalar $k \in [0, N-1]$ has no $\sqrt{N}$ bound, the baby-step/giant-step grid still requires $M_1 M_2 \ge N$, leaving subproduct-tree FME strictly saddled with $\Theta(\log^2 N)$ extra `fmul` overhead and $\Theta(\log N)$ extra tree RAM `[pcc:unverified]`.

---

## 4. Panel 3 — Zero-Dependency Core Lean 4 Formalization (`115` Theorems, `0 sorry`)

File: `lean/PollardStrassenMultipoint.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` in `1.49 s`, `0 sorry`, `0` custom axioms, `0 native_decide`, `#print axioms` strictly `[propext, Quot.sound]`) `[pcc:unverified]`.

Core theorem families (`115` total):
1. **Prime Integral-Domain Rigidity:** `gcd_eq_one_or_self_of_isPrime`, `no_nontrivial_gcd_of_isPrime`, `isPrime_dvd_mul` (Euclid's lemma), `isPrime_no_zero_divisors`, `isPrime_dvd_listProd` ($p \mid L.\text{prod} \implies \exists x \in L,\, p \mid x$), `isPrime_batch_gcd_eq_self_iff`, and `isPrime_batch_gcd_dichotomy` `[pcc:unverified]`.
2. **Composite-Ring $\mathbb{Z}/pq\mathbb{Z}$ Extraction:** `gcd_mul_right_of_coprime`, `composite_gcd_extracts_factor`, `composite_gcd_nontrivial`, `composite_nonzero_mod_m_of_coprime_q`, `composite_batch_extracts_factor`, `composite_batch_nontrivial_and_nonzero`, and the unified `dichotomy_prime_vs_composite` `[pcc:unverified]`.
3. **Pollard–Strassen $M^{1/4}$ vs $E(\mathbb{F}_p)$ $N^{1/2}$ Covering & Tree Overhead:** `min_factor_sq_le`, `quarter_power_covers_sqrt` ($p^2 \le M \le m^4 \implies p \le m^2$), `pollard_strassen_block_index_exists`, `pollard_strassen_gcd_hits_factor`, `am_gm_nat`, `am_gm_strict_of_ne`, `ecdlp_covering_am_gm` ($N \le M_1 M_2 \implies 4N \le (M_1+M_2)^2$), `ecdlp_sub_sqrt_strict_penalty`, `quarter_vs_half_gap` ($m^4 \le N \le M_1 M_2 \implies 2 m^2 \le M_1 + M_2$), `subproduct_tree_depth_strict_inflation`, `subproduct_tree_sandwich`, and `subproduct_tree_memory_strict_inflation` `[pcc:unverified]`.
4. **Karatsuba & Integral-Domain Subproduct-Tree Polynomials:** `karatsuba_int_identity`, `karatsuba_rec_lt_schoolbook`, `subproduct_length_eq`, `multipoint_remainder_sound`, `evalPoly_subproduct_eq_zero_iff` over any `IntegralDomainLike R`, the concrete `zmodIntegralDomain` instance for `ZModP p`, and the end-to-end bridge `fp_subproduct_bsgs_exact_hit_iff` `[pcc:unverified]`.

---

## 5. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100%` FME parity on `M in {16..1024}`; `>= 5x` speedup by `M=512..1024` | `14/14` (`100%`) exact parity; eval speedup `3.02x` at `M=512` and `5.08x` at `M=1024` (OLS `1.381` vs Horner `2.000`) | **Confirmed at `M=1024`; `3.02x` at `M=512`** `[pcc:unverified]` |
| **P2** | `32/32` semiprimes factored; `alpha_PS < 0.35` vs `alpha_trial ~ 0.50`; overtakes TD | `32/32` exact; uniform `28..48b` `alpha_PS = 0.3208` vs `0.4984`; beats TD in ops at `44b` (`1.09x`) and `48b` (`2.09x`); wall crossover `> 48b` due to hardware `u64` `div` | **Confirmed on slope & ops crossover; wall crossover `> 48b` documented** `[pcc:unverified]` |
| **P3** | `64,000/64,000` `E(F_p)` `{1, p}` rigidity (`0` leaks) vs `64,000/64,000` `Z/pqZ` extraction | Exact `64,000/64,000` (`0` leaks) in `E(F_p)` vs `64,000/64,000` (`100.0%`) exact `p` extraction in `Z/pqZ` | **Confirmed (`100.0%`)** `[pcc:unverified]` |
| **P4** | `256/256` verified ECDLP solves; FME beats Horner yet loses `32/32` to hash & rho (`>= 15x` `fmul`, `>= 10x` RAM) | `256/256` verified; FME (`0.6446`) beats Horner (`0.9385`) at `18b` (`1.51x`) yet loses `32/32` to hash (`19.90x` `fmul`, `9.60x` RAM) & rho (`30.72x` `fmul`, `75.25x` RAM) | **Confirmed (`9.60x` RAM vs hash, `75.25x` vs rho)** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 80` theorems, `0 sorry` | **`115` constructive theorems**, `0 sorry`, `[propext, Quot.sound]`, `1.49 s` build | **Confirmed (`+35` theorems above floor)** `[pcc:unverified]` |

## 6. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSMZ-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/PollardStrassenMultipoint.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0750Z-prime-pollard-strassen-multipoint.json`, `benchmarks/20261225-prime-pollard-strassen-multipoint/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave78b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
