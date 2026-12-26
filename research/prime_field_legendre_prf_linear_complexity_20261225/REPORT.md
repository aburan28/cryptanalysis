# Wave 86D Report: Shifted Legendre PRF Multiplicative Equivariance & `LFSR` Berlekamp–Massey Collapse vs Prime-Order `E(F_p)` Legendre Sequence Linear Complexity (`PRIME-LEGENDRE-PRF-LINEAR-COMPLEXITY-VS-EC-20261225`)

- **Study ID:** `PRIME-LEGENDRE-PRF-LINEAR-COMPLEXITY-VS-EC-20261225` (`EXP-PQRP-001`)
- **Branch:** `research/prime-legendre-prf-linear-complexity-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1047Z-prime-legendre-prf-linear-complexity.json` (`commit_dirty: false`, `wall_s: 0.788 s`, raw `benchmarks/20261225-prime-legendre-prf-linear-complexity/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/LegendrePrfLinearComplexityEc.lean`, `leanprover/lean4:v4.34.1`, `146` constructive theorems, `0 sorry`, `1.24 s` build, standard axioms only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 86D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on prime-order `E(F_p)` Legendre sequences, sharply separated from two live positive controls (`shifted Legendre PRF` and `F_2 LFSR`) `[pcc:unverified]`.**

1. **Positive Control A (Shifted Legendre PRF Equivariance & Khovratovich / Beullens Sub-$\sqrt{p}$ Recovery, `24` Primes `12b..20b`):** Exact multiplicative equivariance `((c*a + c*k)/p) == (c/p)*((a + k)/p)` and square invariance `((s^2*a + s^2*k)/p) == ((a + k)/p)` hold on **`2,400/2,400`** (`100.0%`) triples. Our zero-dep Khovratovich / Beullens square-shifted table-collision attack (`legendre_prf_mult_table_control`, key-independent table `T = ceil(p^{2/3})`, `L = 24`-bit windows) recovers **`24/24`** primes (`96/96` key trials) with online scaling **`OLS = 0.3084 [0.177, 0.440]`** (`< 0.38`, beating naive `O(p)` scan `OLS = 0.9623` by **`181.0x`** mean at `20b`, max `211.9x`, and beating `O(sqrt(p))` on online work); zero-precomputation Khovratovich balanced recovery also achieves **`24/24`** (`96/96`) exact recoveries with `O(p^{1/4})` queries (`OLS = 0.1993`) `[pcc:unverified]`.
2. **Positive Control B (`F_2` Berlekamp–Massey: `LFSR` Collapse vs Full-Period `E(F_p)` Legendre Sequence):** Exact zero-dep `F_2` Berlekamp–Massey recovers **`16/16`** (`100.0%`) minimal `LFSR` feedback polynomials (`d in {8, 12, 16, 20}`) from `2d` bits with exact degree `LC = d = O(1)` and **`100.0%`** next-bit prediction (`min AUC = 1.0000`). On **`16/16`** prime-order `E(F_p)` curves (`9b..11b`, `N in [500, 2053]`), full-period Legendre sequences `s_k = (1 + (x([k]G)/p))/2` (`k = 1..N-1`) saturate maximal Mérai–Winterhof / Shparlinski complexity with **`LC(s) / N in [0.4930, 0.5043]`** (mean **`0.4984`**, `16/16` inside `[0.47, 0.53]`, **`0`** collapses), `log_2(LC)` vs `log_2(N)` OLS slope **`1.0044 [0.9993, 1.0095]`** ($R^2 = 0.999921$), and half-split prediction **`AUC = 0.4954`** `[pcc:unverified]`.
3. **Core Cold `E(F_p)` Audit (`28` Cold Curves `12b..18b`):** Multiplicative equivariance fails identically at `c = -1` on all `14` `p == 3 mod 4` curves with **`0/14,000`** (`0.0%`) agreement (`100.0%` exact contradiction via `x(-Q) = x(Q)`), and collapses to random coin-flip agreement **`13,968/28,000 = 49.89%`** across `28,000` random `(c, Q)` pairs (`pooled Z = -0.38`, `max |Z|_curve = 1.52 < 2.0`, `MI_bc = 0.000000` bits). Across `28,000` cold `24`-bit Legendre windows `W_{24}(Q)`, Hamming weight, `8`-bit prefix, and transition counts yield **`AUC in [0.4993, 0.5020]`** and **`max MI_bc = 0.000072 <= 0.0002`** bits against `k_msb` and `k_lsb` `[pcc:unverified]`.
4. **End-to-End Live Benchmarks (`28` Cold Curves `12b..18b`):** `pollard_rho_w16_neg` verifies **`112/112`** solves (`OLS fmul = 0.5490 [0.471, 0.627]`, `ops30 = 0.5501 [0.472, 0.628]`, **`800 B` `O(1)` RAM**), strictly beating `ec_legendre_window_bsgs` (`28/28` verified, `OLS fmul = 0.5484`, **`31.8x`** mean `fmul` overhead, **`35.7x`** at `18b`, `21.1 KiB` RAM) in `fmul` on **`28/28`** curves (`min = 3.93x`) and in `ops30` on `27/28` curves, while `ec_mult_equivariance_probe` achieves **`0/28`** cold recoveries `[pcc:unverified]`.
5. **Machine-Checked Mechanism (Lean 4):** `lean/LegendrePrfLinearComplexityEc.lean` proves **`146`** constructive theorems (`0 sorry`, `1.24 s` build, standard axioms only) certifying shifted Legendre PRF equivariance and square invariance, constructive elliptic negation equivariance impossibility (`chi(x([-1]P)) = chi(x(P)) != -chi(x(P))` for every `p == 3 mod 4`), Khovratovich / Beullens amplification, `F_2` LFSR uniqueness and `2^d` state-space / period bounds, and the Window-Hash Birthday Overhead theorem `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Shifted Legendre PRF Equivariance & Table-Collision (`12b..20b`)

Across all `24` odd primes (`12b..20b`, alternating `p == 3 mod 4` and `p == 1 mod 4`), `2,400/2,400` (`100.0%`) triples satisfied exact multiplicative equivariance and square invariance, and all `24/24` primes (`96/96` trials each) recovered exact secret keys under TMD square-shift (`legendre_prf_mult_table_control`), zero-precomputation Khovratovich (`khov_balanced_no_precomp`), and naive scan (`naive_scan_control`) `[pcc:unverified]`.

| Bits | Prime `p` | `p mod 4` | Table `T` | TMD Probes | TMD Online Ops | Khov Queries `M` | Naive Ops | TMD Speedup `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `3,343` | `3` | `224` | `13.0` | `312` | `53` | `1,358` | `4.4x` |
| `14b` | `14,341` | `1` | `591` | `11.2` | `270` | `76` | `7,269` | `26.9x` |
| `16b` | `41,549` | `1` | `1,200` | `20.8` | `498` | `99` | `19,729` | `39.6x` |
| `18b` | `240,349` | `1` | `3,866` | `34.5` | `828` | `154` | `175,439` | **`211.9x`** |
| `19b` | `305,839` | `3` | `4,540` | `43.0` | `1,032` | `163` | `186,342` | **`180.6x`** |
| `20b` | `761,623` | `3` | `8,340` | `45.2` | `1,086` | `205` | `175,680` | **`161.8x`** |
| `20b` | `820,969` | `1` | `8,768` | `101.8` | `2,441` | `209` | `488,844` | **`200.2x`** |

- **OLS Scaling (`n = 24` primes, `12b..20b`):**
  - `tmd_online_probes`: slope **`0.3076 [0.176, 0.439]`**, `tmd_online_ops`: slope **`0.3084 [0.177, 0.440]`** (`< 0.38`, matching theoretical `1/3 = 0.3333`) `[pcc:unverified]`.
  - `khov_queries`: slope **`0.1993 [0.196, 0.203]`** ($R^2 = 0.9984$); `naive_scan_ops`: slope **`0.9623 [0.890, 1.034]`** ($R^2 = 0.9722$) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: `F_2` Berlekamp–Massey (`16` LFSRs vs `16` `E(F_p)` Curves)

| Family | Instances | Exact Recovery / Band | `LC` Range | `LC / N` Mean | `log2(LC)` OLS Slope | Prediction `AUC` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| **`F_2` Primitive LFSRs (`d in {8,12,16,20}`)** | `16` | `16/16` (`100.0%` exact poly from `2d` bits) | `8..20` | `0.0137` (`O(1)`) | `0.0000` (fixed `d`) | **`1.0000`** (`min 1.0000`) |
| **Prime-Order `E(F_p)` (`9b..11b`, `N in [500, 2053]`)** | `16` | `16/16` in `[0.47, 0.53]` (`0` collapses) | `249..966` | **`0.4984`** (`[0.4930, 0.5043]`) | **`1.0044`** `[0.999, 1.010]` ($R^2 = 0.9999$) | **`0.4954`** (half-split) |

- Every `F_2` Berlekamp–Massey connection polynomial passed `100%` exact sequence-annihilation verification (`verify_bm_annihilation`). Despite palindromic symmetry `s_{N-k} = s_k` from `x(-P) = x(P)`, full-period prime-order `E(F_p)` Legendre sequences exhibit zero linear recurrence collapse `[pcc:unverified]`.

---

## 4. Panel 3 — Cold Prime-Field `E(F_p)` Audit (`28` Curves, `12b..18b`)

- **3A. Multiplicative-Equivariance Failure:**
  - At `c = -1` on the `14` `p == 3 mod 4` curves (`14,000` nonzero-`x` points): **`0/14,000` (`0.0%`)** agreement, **`100.0%`** exact algebraic contradiction (`chi(x(-Q)) = chi(x(Q)) = -chi(-1) * chi(x(Q))`) `[pcc:unverified]`.
  - Across `28,000` random `(c, Q)` pairs (`28` curves): **`13,968/28,000 = 49.89%`** agreement (`pooled Z = -0.38`, `max |Z|_bit = 1.71`, `max |Z|_curve = 1.52 < 2.0`, Miller–Madow **`MI_bc = 0.000000` bits**) `[pcc:unverified]`.
- **3B. `24`-Bit Legendre Window `W_{24}(Q)` Zero-Leakage (`28,000` Cold Targets):**

| Window Observable (`W_{24}(Q)`) | Target Predicate | Exact ROC `AUC` | Miller–Madow `MI_bc` (bits) `[pcc:unverified]` |
|---|---|---:|---:|
| `hamming_weight` (`0..24`) | `k_msb` (`k >= N/2`) | `0.5001` | `0.000000` |
| `hamming_weight` (`0..24`) | `k_lsb` (`k & 1`) | `0.4993` | `0.000000` |
| `prefix_8bit` (`0..255`) | `k_msb` (`k >= N/2`) | `0.5019` | `0.000000` |
| `prefix_8bit` (`0..255`) | `k_lsb` (`k & 1`) | `0.5014` | `0.000072` |
| `transition_count` (`0..23`) | `k_msb` (`k >= N/2`) | `0.5003` | `0.000000` |
| `transition_count` (`0..23`) | `k_lsb` (`k & 1`) | `0.5020` | `0.000050` |

All six observables stay tightly within `AUC in [0.4993, 0.5020]` (`⊂ [0.493, 0.507]`) and `MI_bc <= 0.000072 <= 0.0002` bits `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + `24` PRF Controls)

| Solver Arm | Target Domain | Verified Solves | Scaling OLS `[95% CI]` | Mean Overhead vs Rho | Peak Working RAM `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|
| **`legendre_prf_mult_table_control`** | `24` Primes `12..20b` | **`24/24`** (`96/96` trials) | **`0.3084`** `[0.177, 0.440]` | `181.0x` speedup over naive (`20b`) `[pcc:unverified]` | `T = ceil(p^{2/3})` table |
| **`pollard_rho_w16_neg`** | `28` Cold `E(F_p)` `12..18b` | **`112/112`** (`4` seeds/curve) | **`0.5490`** `[0.471, 0.627]` (`fmul`) | **`1.0x`** (wins `28/28` `fmul`) `[pcc:unverified]` | **`800 B` (`O(1)`)** |
| **`ec_legendre_window_bsgs` (`L=16`)** | `28` Cold `E(F_p)` `12..18b` | **`28/28`** | **`0.5484`** `[0.349, 0.748]` (`fmul`) | **`31.8x`** mean (**`35.7x`** at `18b`) `[pcc:unverified]` | `21.1 KiB` (`Theta(sqrt N)`) |
| **`ec_mult_equivariance_probe`** | `28` Cold `E(F_p)` `12..18b` | **`0/28`** (`0.0%`) | Fails cold recovery | N/A `[pcc:unverified]` | `Theta(N^{2/3})` table |

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`146` Theorems, `0 sorry`)

File: `lean/LegendrePrfLinearComplexityEc.lean` (`leanprover/lean4:v4.34.1`, `1.24 s` build, `0 sorry`, zero external dependencies, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked results (`146` public theorems total):
- **Shifted Legendre PRF Equivariance:** `legendrePRF_mult_equivariance`, `legendrePRF_square_invariance`, `khovratovich_stride_extraction`, `legendreWindow_inv_query_equivariance`, and `legendreWindow_square_invariance` `[pcc:unverified]`.
- **Elliptic Negation Impossibility:** `ec_neg_chi_invariant`, `ec_neg_equivariance_impossible`, `no_mult_equivariant_ec_legendre`, `neg_one_pow_p_mod4_eq3`, `ec_neg1_batch_zero_agreement`, `ec_sequence_palindromic`, and `exact_separation_prf_vs_ec_at_neg1` `[pcc:unverified]`.
- **Khovratovich / Beullens Tradeoffs:** `khov_quadratic_amplification`, `tmd_cube_root_strictly_lt_sqrt`, `tmd_speedup_over_naive`, and `khov_balanced_beats_naive` `[pcc:unverified]`.
- **`F_2` LFSR & Berlekamp–Massey:** `lfsr_state_unique`, `lfsr_out_unique`, `lfsrStep_zeroState`, `nat_pigeonhole`, `lfsr_must_repeat_within_pow2`, `lfsr_nonzero_repeats_within_pow2_sub_1`, `lfsr_distinct_states_bound`, `bmNextL_double_ge_succ`, and `high_lc_incompressible` `[pcc:unverified]`.
- **Window-Hash Birthday Overhead:** `am_gm_nat`, `ec_bsgs_sqrt_lower_bound`, `window_hash_birthday_overhead_sq`, `window_hash_rebalanced_sqrtL_overhead`, `window_hash_balanced_linear_L_overhead`, `window16_rebalanced_ge_4x`, and `rho_ram_beats_bsgs_ram` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `2,400/2,400` PRF equivariance; `24/24` keys, online `OLS < 0.38`, `50x..1,000x+` vs naive | `2,400/2,400` exact; `24/24` (`96/96`), online `OLS = 0.3084`, `181.0x` mean at `20b` (`max 211.9x`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `16/16` LFSRs (`LC=d`, `AUC=1.0000`); `16/16` EC `LC/N in [0.47, 0.53]`, OLS `~1.00` | `16/16` LFSR (`AUC=1.0000`); `16/16` EC `LC/N in [0.4930, 0.5043]`, OLS `1.0044`, `0` collapses | **Confirmed** `[pcc:unverified]` |
| **P3** | `0/14,000` `c=-1` (`p==3 mod 4`); `~50%` rand-`c` (`|Z|<2`, `MI<=0.0002b`); `W_24` `AUC in [0.493, 0.507]`, `MI<=0.0002b` | `0/14,000`; `49.89%` (`Z=-0.38`, `max |Z|_curve=1.52`, `MI=0.000000`); `W_24` `AUC in [0.4993, 0.5020]`, `max MI=0.000072` | **Confirmed** `[pcc:unverified]` |
| **P4** | `pollard_rho_w16_neg` (`112/112`, `O(1)` RAM) beats `ec_legendre_window_bsgs` (`28/28`, `>10x` fmul); probe `0/28` | `112/112` rho (`800 B`, `OLS 0.5490`, `0.50` in 95% CI) beats `28/28` win-BSGS (`31.8x` mean / `35.7x` `18b` fmul, `28/28` fmul wins); probe `0/28` | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` build | `146` theorems, `0 sorry`, `1.24 s` build, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PQRP-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/LegendrePrfLinearComplexityEc.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1047Z-prime-legendre-prf-linear-complexity.json`, `benchmarks/20261225-prime-legendre-prf-linear-complexity/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave86d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
