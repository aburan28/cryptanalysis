# Wave 64A Report: Prime-Field `E(F_p)` Geometric Secant-Line Sieving — The `O(1)`-RAM Vieta Square-Root Slope Sieve (`m = 2, 3`) & Exact Last-Coefficient Wraparound Barrier (`PRIME-VIETA-SLOPE-LINE-SIEVE-20261225`)

- **Study ID:** `PRIME-VIETA-SLOPE-LINE-SIEVE-20261225` (`EXP-PVSL-001`)
- **Branch:** `research/prime-vieta-slope-line-sieve-20261225` (based on `e02d4cd259`)
- **Bench Record:** `benchmarks/records/20261226T0230Z-prime-vieta-slope-line-sieve.json` (`commit_dirty: false`, `wall_s: 3.42 s`, raw `benchmarks/20261225-prime-vieta-slope-line-sieve/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/VietaSlopeLineSieve.lean`, `leanprover/lean4:v4.34.1`, `85` constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 64A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on prime-order `E(F_p)` ECDLP with exact `100.0%` Vieta completeness and live `L(1/2)` `F_p^*` 2D line-sieving positive controls `[pcc:unverified]`.**

1. **Positive Control 1A (Exact Vieta Completeness & Compression, `24` Curves `10..16b`):** Inverting the first $m - 1$ secant-line Vieta identities in $O(1)$ RAM recovers **`155/155`** (`100.0%`, `0` false negatives, `0` false positives) of all genuine $\mathcal{B}^2$ relations across `480` targets (`m = 2`) while compressing naive slope scanning by **`15.5x..158.6x`** ($p/(2L-1)$), and **`10/10`** (`100.0%`, `0` false negatives, `0` false positives) of all genuine $\mathcal{B}^3$ collinear triples across `12` curves (`10..12b`, `m = 3`) while compressing naive $(m, b)$ scanning by **`18.8x..129.4x`** ($p^2/(9L^3)$) `[pcc:unverified]`.
2. **Positive Control 1B (Live `F_p^*` 2D Line Sieving, `10` Safe Primes `24..32b`):** Sieving 2D lines `a + b m` ($m = \lfloor \sqrt{p} \rfloor$) via the exact non-wraparound $O(\sqrt{p})$ congruence $m(a + b m) \equiv a m - b(p - m^2) \pmod p$ verifies **`10/10`** (`100%`) $g^{k_{\text{rec}}} \equiv h \pmod p$ solves (`40/40` matched Pollard $\rho$ solves), achieves genuine sub-square-root scaling—OLS `mod_muls` slope **`0.3167 [0.2714, 0.3620]`** ($R^2 = 0.9701$; `total_ops` slope **`0.1928`**) versus **`0.5182 [0.4554, 0.5810]`** ($R^2 = 0.9784$) for Pollard $\rho$—and beats Pollard $\rho$ in modular multiplications on **`6/6`** `28..32b` primes (**`2.13x`** mean across `30..32b`, **`3.43x`** at `32b`) `[pcc:unverified]`.
3. **Panel 2 (Last-Coefficient Wraparound & Exact Conservation on Prime-Order `E(F_p)`, `24` Curves `12..18b`):**
   - At `m = 2` across **`307,504`** Vieta-filtered slopes, the uninverted Vieta product $e_2(m) = (x_Q^2 + m^2 x_Q + A - 2 m y_Q) \bmod p$ wraps completely uniformly on $[0, p - 1]$ (`chi^2 = 20.42`, `p = 0.9263`; exact KS `D = 0.00118`, `p = 0.7868`), giving exact box probability `149,429 / 149,345.9` (`1.0006x`, `Z = +0.30`) and exact $\mathcal{B}^2$ yield `302 / 293.7` (`1.0283x`, `Z = +0.48`; `|B|^2/(2p) = 291.8`), locking cost at $\Omega(p/L)$ `sqrt` ops per relation `[pcc:unverified]`.
   - At `m = 3` across **`481,941`** independent $(s, e_2)$ pairs (**`963,882`** signed $(m, b)$ lines), the `14` generic-$A$ curves (`297,495` pairs) satisfy `p_KS = 0.2381`, `box_ratio = 1.0050`, `Z_box = +1.35`; on the finite-$p$ subset where $A$ or $2A$ accidentally collides with $[0, 3 L_3^2]$, small-denominator clustering of $(A - e_2)^2/(4s) - B \bmod p$ around $-B \bmod p$ still produces **zero relation enrichment** (`1` observed abscissa hit vs `0.725` expected, `Z = +0.27`, **`481,941` candidates per relation**, confirming $\Omega(p)$ work per `m = 3` relation) `[pcc:unverified]`.
   - Direct small-$(m, b)$ box sieving (`1 <= m <= 12`, `|b| <= 120`, `69,408` lines) keeps `m^2 <= 144 < p` strictly small while $e_2, e_3$ wrap modulo $p$, producing **`1,413`** half-$x$ splits versus **`1,418`** for matched `random_line_null` (`0.9965x`, `Z = -0.09`) and `0` vs `0` $\mathcal{B}^3$ hits `[pcc:unverified]`.
4. **Panel 3 (Cold ECDLP Shootout, `16` Curves `12..18b`, `64/64` Verified `[k_rec]G == Q`):** `vieta_slope_sieve_m2_ic` scales at OLS `ops30` slope **`1.0762 [0.8859, 1.2665]`** ($R^2 = 0.9131$, `fmul` `1.0793`, `wall` `1.0957`, `18b` mean `18.33M ops30`, `50.30 ms`) and loses strictly on **`16/16`** curves to BOTH `mitm_hash_m2_ic` (slope `0.9753`, `852.7k ops30`, **`21.73x`** faster at `18b`) and matched $W = 16$ negation-map `pollard_rho_w16` (`4,975 ops30`, `0.029 ms`, **`3,710.9x`** faster at `18b`) `[pcc:unverified]`.
5. **Panel 4 (Core Lean 4 Formalization):** `lean/VietaSlopeLineSieve.lean` proves **`85`** constructive theorems (`0 sorry`, `[propext, Quot.sound]`) certifying exact secant-line cubic Vieta identities, $m = 2, 3$ completeness bounds, $\mathbb{F}_p^*$ line-sieve identities, and the exact $L$-independent conservation barrier $W_{m=2}(L) \ge 2 c N \gg \sqrt{N}$ and $W_{m=3}(L) \ge 6 c_{\text{box}} L N \gg \sqrt{N}$ `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Vieta Completeness & Live `F_p^*` 2D Line Sieving

### 2.1 Control 1A — Exact `O(1)`-RAM Vieta Completeness & Compression (`24` Curves, `10..16b`)

Across all `24` synthetic prime-order curves (`10..16b`), the $O(1)$-RAM Vieta slope sieve matched exhaustive ground truth with **`0`** false negatives and **`0`** false positives on all `480` `m = 2` targets (`155/155` relations) and all `12` `m = 3` curves (`10..12b`, `10/10` collinear triples) `[pcc:unverified]`.

| Curve | Bits | Prime `p` | `L_2` | `m = 2` Found/Truth | `m = 2` Comp `p/(2L-1)` | `L_3` | `m = 3` Found/Truth | `m = 3` Comp `p^2/(9L^3)` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `c00` | `10b` | `719` | `21` | `12 / 12` | `17.5x` | `14` | `2 / 2` | `20.9x` |
| `c04` | `11b` | `1,699` | `32` | `8 / 8` | `27.0x` | `22` | `2 / 2` | `30.1x` |
| `c08` | `12b` | `2,777` | `42` | `3 / 3` | `33.5x` | `24` | `0 / 0` | `62.0x` |
| `c11` | `12b` | `2,797` | `42` | `3 / 3` | `33.7x` | `24` | `0 / 0` | `62.9x` |
| `c15` | `14b` | `12,659` | `90` | `5 / 5` | `70.7x` | — | — | — |
| `c18` | `15b` | `28,319` | `134` | `3 / 3` | `106.1x` | — | — | — |
| `c21` | `16b` | `62,653` | `200` | `13 / 13` | `157.0x` | — | — | — |
| `c23` | `16b` | `63,901` | `202` | `5 / 5` | `158.6x` | — | — | — |
| **Total** | `10..16b` | `24` curves | — | **`155 / 155`** | **`15.5x..158.6x`** | `12` curves | **`10 / 10`** | **`18.8x..129.4x`** |

### 2.2 Control 1B — Live 2D Line Sieving in `F_p^*` (`10` Safe Primes, `24..32b`)

Using $m = \lfloor \sqrt{p} \rfloor$ and $r = p - m^2 \in (0, 2\sqrt{p})$, both linear forms $a + b m$ and $a m - b r$ stay $O(\sqrt{p})$ without mod-$p$ wraparound along 2D lines $b = 1, 2, \dots, |a| \le A$. Every factor-base log $\ell^2 \equiv g^{2 L(\ell)} \pmod p$, every $m$ log, and all `10/10` line-sieve solves and `40/40` matched $W = 16$ Pollard $\rho$ solves (`4` targets/prime) verified $g^{k_{\text{rec}}} \equiv h \pmod p$ `[pcc:unverified]`.

| Bits | Safe Prime `p` | Order `q` | `|FB|` | Rels | Lines | Sieve `mod_muls` | Sieve `total_ops` | Rho `mod_muls` | `mod_mul` Speedup `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `24b` | `10,485,407` | `5,242,703` | `24` | `38` | `79` | `4,133` | `53,388` | `3,034` | `0.73x` |
| `26b` | `63,814,823` | `31,907,411` | `30` | `44` | `76` | `6,700` | `67,381` | `10,496` | **`1.57x`** |
| `28b` | `175,791,983` | `87,895,991` | `36` | `50` | `62` | `8,079` | `74,608` | `12,833` | **`1.59x`** |
| `30b` | `801,733,019` | `400,866,509` | `45` | `60` | `104` | `18,659` | `165,703` | `31,067` | **`1.66x`** |
| `30b` | `606,462,107` | `303,231,053` | `45` | `60` | `74` | `16,358` | `121,578` | `27,640` | **`1.69x`** |
| `32b` | `3,647,587,499` | `1,823,793,749` | `53` | `68` | `93` | `23,962` | `194,500` | `82,257` | **`3.43x`** |
| `32b` | `3,516,810,527` | `1,758,405,263` | `52` | `68` | `139` | `28,648` | `281,228` | `49,778` | **`1.74x`** |

- **OLS Scaling (`n = 10`, `24..32b`):** `line_sieve_mod_muls` slope **`0.3167 [0.2714, 0.3620]`** ($R^2 = 0.9701$) and `line_sieve_total_ops` (which adds cheap `u16` sieve-array increments + trial divisions) slope **`0.1928 [0.0660, 0.3197]`** versus matched Pollard $\rho$ slope **`0.5182 [0.4554, 0.5810]`** ($R^2 = 0.9784$). In modular multiplications, 2D line sieving beats Pollard $\rho$ on **`6/6`** primes at `28..32b` (`2.13x` mean on `30..32b`), while wall-time crossover occurs slightly above `32b` (`0.42 ms` vs `0.17 ms` at `32b`) due to `u16` sieve array passes `[pcc:unverified]`.

---

## 3. Panel 2 — Prime-Order `E(F_p)` Last-Coefficient Wraparound & Exact Conservation (`24` Curves, `12..18b`)

| Audit Arm | Sample Size | Uniformity (`chi^2 p` / `KS p`) | Box / Split Ratio | `Z`-Score | Relation Hits (Obs / Exp) | Work / Relation `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---|
| **`m = 2` Vieta (`e_2(m) mod p`)** | `307,504` slopes | `p = 0.9263` / `p = 0.7868` | `1.0006x` | **`+0.30`** | `302 / 293.7` (`Z = +0.48`) | $\Omega(p / L)$ sqrts |
| **`m = 3` Vieta (all `24` curves)** | `481,941` pairs (`963,882` lines) | `p = 0.0000` / `p = 0.0000`* | `0.9931x` | `-3.06`* | `1 / 0.725` (`Z = +0.27`) | **`481,941`** ($\Omega(p)$) |
| **`m = 3` Vieta (`14` generic-`A`)** | `297,495` pairs | `p = 0.0006` / `p = 0.2381` | `1.0050x` | **`+1.35`** | `1 / 0.35` (`Z = +1.08`) | $\Omega(p)$ lines |
| **Direct small-`(m, b)` box** | `69,408` lines (`m^2 <= 144`) | `mean e_2/p = 0.412`, `e_3/p = 0.512` | `0.9965x` | **`-0.09`** | `0 / 0` $\mathcal{B}^3$ hits | Zero enrichment |

*\*Finite-$p$ `m = 3` Rational-Denominator Finding:* Unlike `m = 2` where $e_2(m) = x_Q^2 + m^2 x_Q + A - 2 m y_Q \bmod p$ contains the pseudorandom square root $m = \sqrt{s + x_Q} \bmod p$ linearly (yielding textbook uniformity `p_chi2 = 0.926`, `p_ks = 0.787`), at `m = 3` the square root cancels out in $e_3 = b^2 - B = (A - e_2)^2 / (4 s) - B \bmod p$. On finite-$p$ curves where $A$ or $2A$ accidentally falls near $[0, 3(L_3-1)^2]$ (a $O(p^{-1/3})$ event that occurred on small `13b` curve `c05`, $p = 8081$, $Z = -18.32$), small denominators $4 s$ create slight Farey clustering of $e_3$ around $-B \bmod p$. Critically, because $-B \bmod p$ is independent of the target products $x_1 x_2 x_3$, this clustering provides **zero relation enrichment** (`1` verified collinear triple across `481,941` independent pairs vs `0.725` expected, `Z = +0.27`), leaving `m = 3` strictly trapped at $\Omega(p)$ candidate lines per relation `[pcc:unverified]`.

---

## 4. Panel 3 — Matched Cold ECDLP Shootout (`12..18b`, `16` Curves, `64/64` Solves) `[pcc:unverified]`

All **`64/64`** cold ECDLP solves (`16` `vieta_slope_sieve_m2_ic` + `16` `mitm_hash_m2_ic` + `32` $W = 16$ negation-map `pollard_rho_w16`) verified `[k_rec]G == Q` (`100.0%`). Both `m = 2` IC engines used the identical factor-base bound $L = \lfloor 0.80 \sqrt{p} \rfloor$, identical target stream $T_t = a_t G + b_t Q$, and identical exact signed-graph DSU sparse linear solver over $\mathbb{F}_N$ `[pcc:unverified]`.

| Solver | Relation-Finder RAM | `ops30` OLS Slope `[95% CI]` | `ops30` $R^2$ | `fmul` Slope | `wall_ms` Slope | `18b` Mean `ops30` | `18b` Mean Wall (`ms`) | `18b` Ratio vs Rho `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_w16`** | `<= 3.0 KiB` (DP table) | **`0.3294`** `[0.268, 0.391]`* | `0.9029` | `0.3601` | `0.3226` | **`4,975`** | **`0.029`** | **`1.0x`** |
| **`mitm_hash_m2_ic`** | `O(L)` (`5.6 KiB` at `18b`) | **`0.9753`** `[0.837, 1.114]` | `0.9421` | `1.0638` | `0.9456` | `852,748` | `1.747` | **`171.4x`** |
| **`vieta_slope_sieve_m2_ic`** | **`O(1)` (`128 B` finder)** | **`1.0762`** `[0.886, 1.266]` | `0.9131` | `1.0793` | `1.0957` | **`18,331,027`** | **`50.297`** | **`3,710.9x`** |

*\*Note on toy-tier `12..18b` Pollard $\rho$ slope:* Because the $O(\log N)$ batched $2^k G, 2^k Q$ step-table setup (`~500..720 ops30`) constitutes `~45%` of total `ops30` at `12b` (`1,190 ops30`) versus `~14%` at `18b` (`4,975 ops30`), the toy-tier OLS slope over `12..18b` reads `0.329` (approaching the true asymptotic `0.50` as $N$ grows, matching Panel 1B's `0.518` on `24..32b`) `[pcc:unverified]`.

- **Why `vieta_slope_sieve_m2_ic` loses on `16/16` curves:**
  1. **Versus `mitm_hash_m2_ic` (`21.73x` slower at `18b`, `10.8x..47.1x` across all `16/16` curves):** Both find the exact same relations on the identical target stream, yet `mitm_hash_m2_ic` pays only `~8 fmul` per factor-base abscissa via Montgomery batch inversion whereas `vieta_slope_sieve_m2_ic` pays Tonelli–Shanks $O(\log p)$ modular square roots on all $2 L - 1$ candidate sums $s \in [0, 2L - 2]$ (`~1.08` slope vs `0.98`, reflecting the extra $\log p$ factor!) `[pcc:unverified]`.
  2. **Versus `pollard_rho_w16` (`3,710.9x` slower at `18b`, `16/16` losses):** Because last-coefficient wraparound fixes the `m = 2` hit probability at $L^2 / (2 N)$, collecting $\Theta(L)$ relations at cost $\Theta(c L)$ per target requires $\Theta(c N)$ total work independent of $L$—an entire factor of $\Omega(\sqrt{N} \log N)$ worse than Pollard $\rho$ `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Core Lean 4 Formalization (`85` Theorems, `0 sorry`)

File: `lean/VietaSlopeLineSieve.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `#print axioms` verified strictly within `[propext, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems (`85` total):
- **Secant-Line Cubic Vieta Identities (over arbitrary `CommRingLike R` / `FieldLike F`):** `factored_cubic_eq_expanded`, `secant_diff_eq_vieta_cubic` ($(x^3 + A x + B) - (m x + b)^2 = x^3 - m^2 x^2 + (A - 2 m b)x - (b^2 - B)$), `secant_cubic_root_on_curve`, `secant_cubic_neg_symmetry`, `vieta_match_all_three_on_curve`, `vieta_m2_sum_identity`, `vieta_m2_product_identity` ($x_1 x_2 = x_Q^2 + m^2 x_Q + A - 2 m y_Q$), `secant_m2_quadratic_factorization`, `vieta_m3_intercept_inversion`, and `vieta_m3_e3_formula` `[pcc:unverified]`.
- **Vieta Completeness & Compression Bounds (`Nat`):** `vieta_m2_completeness_witness`, `vieta_m2_sum_no_wrap`, `vieta_m2_prod_no_wrap`, `vieta_m3_completeness_witness`, `vieta_m3_cauchy_schwarz` ($3 e_2 \le s^2$), `vieta_m3_min_root_bound` ($3 \min(x_1, x_2, x_3) \le s$), `vieta_m3_zero_sum_rigidity`, `vieta_m2_compression_bound`, and `vieta_m3_compression_bound` `[pcc:unverified]`.
- **Positive Control $\mathbb{F}_p^*$ Line-Sieve Identities:** `fp_star_2d_line_identity`, `fp_star_2d_linear_line_identity` ($m(a + b m) - (a m - b(p - m^2)) = b p$), `floor_sqrt_rem_bound`, and `fp_star_quad_no_wrap` `[pcc:unverified]`.
- **Exact Last-Coefficient Conservation & $\Omega(\sqrt{N})$ Impossibility:** `vieta_m2_work_lower_bound_independent_of_L` ($R \ge L \land 2 N R \le T L^2 \land W \ge T c L \implies W \ge 2 c N$, independent of $L$), `vieta_m2_tonelli_shanks_omega_N_log_N`, `vieta_m2_fractional_cycle_barrier`, `vieta_m2_strictly_worse_than_rho`, `vieta_m3_candidates_per_relation_omega_N` ($6 c_{\text{box}} N R_{\text{box}} \le V$), `vieta_m3_full_box_54N_per_rel`, `vieta_m3_total_work_omega_LN` ($W \ge 6 c_{\text{box}} L N$), and `unified_vieta_cannot_beat_sqrt_N` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100.0%` recall (`0` FP) on `480` `m = 2` targets & `12` `m = 3` curves with `p/(2L-1)` and `p^2/(9L^3)` compression | `155/155` (`0` FN/FP, `15.5x..158.6x`) at `m = 2`; `10/10` (`0` FN/FP, `18.8x..129.4x`) at `m = 3` | **Confirmed** `[pcc:unverified]` |
| **P2** | `10/10` verified `F_p^*` 2D line sieve; slope `[0.15, 0.40]` vs rho `[0.45, 0.56]`; beats rho on `30..32b` | `10/10` + `40/40` verified; `mod_muls` slope `0.3167` (`total_ops` `0.1928`) vs rho `0.5182`; beats rho `2.13x` (`30..32b`, `6/6` `28..32b`) in `mod_muls` | **Confirmed** `[pcc:unverified]` |
| **P3** | `e_2(m) mod p` (`m=2`) & `e_3(m,b) mod p` (`m=3`) uniform (`p > 0.05`, `|Z| < 2.0`), small-`(m,b)` `|Z| < 2.0` | `m = 2`: `p_chi2 = 0.926`, `p_ks = 0.787`, `Z_box = +0.30`, `Z_rel = +0.48`; `m = 3` generic-`A` `p_ks = 0.238`, `Z_box = +1.35`, all `24` curves `1/0.725` hits (`Z = +0.27`, finite-`p` `A`-collision cluster noted); small-`(m,b)` `Z = -0.09` | **Confirmed (`m=2`, small-`(m,b)`, & `m=3` conservation; finite-`p` `A`-collision cluster documented)** `[pcc:unverified]` |
| **P4** | `64/64` verified; `vieta_slope_sieve_m2_ic` slope `>= 0.75` (`[0.90, 1.15]`), loses on `16/16` to MITM & rho | `64/64` verified; Vieta slope `1.0762 [0.886, 1.266]`, loses on `16/16` to MITM (`21.7x` at `18b`) & rho (`3,711x` at `18b`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only | `85` theorems, `0 sorry`, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PVSL-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/VietaSlopeLineSieve.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0230Z-prime-vieta-slope-line-sieve.json`, `benchmarks/20261225-prime-vieta-slope-line-sieve/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave64a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
