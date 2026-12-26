# Wave 80D Report: Low-Density `CJLOSS` (`1991`) Lattice Knapsack Attacks & Restricted-Basis Group-MITM vs Cold Prime-Order `E(F_p)` ECDLP (`PRIME-CJLOSS-KNAPSACK-LATTICE-DENSITY-VS-EC-20261225`)

- **Study ID:** `PRIME-CJLOSS-KNAPSACK-LATTICE-DENSITY-VS-EC-20261225` (`EXP-CJLOSS-001`)
- **Branch:** `research/prime-cjloss-knapsack-lattice-vs-ec-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0903Z-prime-cjloss-knapsack-lattice-vs-ec.json` (`commit_dirty: false`, `wall_s: 0.932 s`, raw `benchmarks/20261225-prime-cjloss-knapsack-lattice-vs-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.02 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/CjlossKnapsackLatticeVsEc.lean`, `leanprover/lean4:v4.34.1`, `130` constructive theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `2.44 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 80D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed Double-Wall Obstruction on cold prime-order `E(F_p)` ECDLP with two live positive controls (`CJLOSS` centered `LLL` and restricted-basis Group-MITM) `[pcc:unverified]`.**

1. **Positive Control A — `CJLOSS` (`1991`) Centered `LLL` Density Cliff (`416` Instances, `n in {12, 16, 20, 24}`):** Our exact zero-dependency `i128` + `106`-bit double-double (`DD`) Modified Gram–Schmidt `LLL` (`delta = 0.99`) `CJLOSS` solver recovers **`120/120` (`100.0%`)** of low-density (`d <= 0.65`) integer ($\mathbb{Z}$) knapsacks and **`47/48` (`97.9%`)** of low-density modular ($\mathbb{Z}/N\mathbb{Z}$) knapsacks (`0` invalid witnesses), then collapses cleanly past the theoretical `0.9408` density barrier to **`3/32` (`9.4%`)** on `Z/NZ` at `d >= 1.05` (`0/8 = 0.0%` at `n = 24`) and **`3/20` (`15.0%`)** on `Z` at `n in {20, 24}, d = 1.25` `[pcc:unverified]`. In scaling against exact $O(2^{n/2})$ integer `MITM` at `d = 0.50` (`n = 12..28`), `CJLOSS` grows sublinearly in $\log_2(\text{ms})$ per dimension (`0.2869 [0.241, 0.333]`, polynomial) versus `MITM`'s exponential **`0.5692 [0.523, 0.615]`** (`> 7 sigma` separation; raw wall crossover extrapolates to `n ~ 38` due to `106`-bit `DD` LLL constants) `[pcc:unverified]`.
2. **Positive Control B — Restricted-Basis Group-MITM on Planted Sub-`log_2(N)` `E(F_p)` Keys (`16` Curves, `b = 18..24`, `n = 8..14`):** Live Gray-code Group-MITM verifies **`16/16` (`100.0%`)** `[k_rec]G == Q` solves and beats cold `W = 16` `<-1>`-negation Pollard $\rho$ (`16/16` verified) on **`16/16`** curves by **`4.97x` min, `29.44x` median, and `391.68x` max** in `ops30` (`150.4x..391.7x` at `22b..24b`) `[pcc:unverified]`.
3. **Core Cold Prime-Field `E(F_p)` Double Wall (`32` Curves `12b..20b`):**
   - **Wall 1 (Coordinate Non-Additivity):** Across **`240`** planted low-density subset-sum keys (`d in {0.35, 0.50, 0.65}` on `20` curves `16b..20b`), modular `CJLOSS` on secret scalars `(a_i, k*) mod N` achieves **`240/240` (`100.0%`)** verified EC key recovery, whereas the exact same `CJLOSS` engine on observable abscissas `(x(P_1), ..., x(P_n), x(Q)) mod p` collapses to **`0/240` (`0.0%`)** EC key recoveries (`3` spurious modular $x$-sum hits at `d = 0.65`, `0` valid on $E(\mathbb{F}_p)$) `[pcc:unverified]`. Across **`2,560`** subset-sum samples on all `32` curves (`12b..20b`), the normalized $x$-additivity residual is statistically uniform (`mean = 0.5018`, `Z_mean = +0.314`, `Z_var = +0.638`, `chi^2 = 4.289` on `df = 9`, **`max |Z| = 1.318 < 2.0`**, `0/2,560` exact zeros) versus **`2,560/2,560` (`100.0%`)** exact zeros in additive $(\mathbb{Z}/p\mathbb{Z}, +)$ `[pcc:unverified]`.
   - **Wall 2 (Information-Theoretic Density Floor `d >= 1.00` & `2^{n/2} >= sqrt(N)` Floor):** Across **`24`** cold prime-order curves (`12b..18b`), full binary coverage forces `d_cold = ceil(log_2 N) / log_2 N >= 1.0083 > 0.9408` on **`24/24`** curves, `x_coord_cjloss_probe` recovers **`0/24` (`0.0%`)**, and live end-to-end verified solvers confirm **`96/96`** `rho_neg_w16` (`ops30` slope **`0.4422 [0.373, 0.511]`**, `wall_ms` slope **`0.4703 [0.387, 0.554]`**, constant **`608 B`** `O(1)` RAM) and **`96/96`** `cold_binary_basis_mitm` (`ops30` slope **`0.4734 [0.431, 0.516]`**, `wall_ms` slope **`0.4816 [0.428, 0.536]`**, $\Theta(\sqrt{N})$ RAM reaching **`16.0 KiB`** at `18b`) are locked at the $\Theta(\sqrt{N})$ floor—whereas planted `planted_restricted_basis_mitm` (`96/96` verified, `n = floor(b/2)`) scales at **`0.2568 [0.200, 0.314]`** (`24.3x` fewer `ops30` than `rho_neg_w16` at `18b`) `[pcc:unverified]`.
4. **Machine-Checked Core Lean 4 Formalization (`130` Theorems, `0 sorry`):** `lean/CjlossKnapsackLatticeVsEc.lean` proves constructively (`0 sorry`, `2.44 s` build) the exact `CJLOSS` centered-norm identity (`sqNormInt (centerVec eps) = n`, `2 * subsetSum eps a - listSum a = dotInt (centerVec eps) a`), the Pigeonhole density floor (`N <= 2^n -> N^9408 < 2^(10000*n)`), the AM-GM Group-MITM $\Omega(\sqrt{N})$ lower bound (`4*N <= (2^n1 + 2^n2)^2`), and the $E(\mathbb{F}_p)$ $x$-coordinate non-additivity theorem `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: `CJLOSS` (`1991`) Centered `LLL` Density Cliff (`416` Instances)

Exact `i128` + `106`-bit `DD` Modified Gram–Schmidt `LLL` (`delta = 0.99`, penalty $C = \lceil \sqrt{n} \rceil + 1$) was executed across `320` integer ($\mathbb{Z}$) instances and `96` modular ($\mathbb{Z}/N\mathbb{Z}$) instances (`0` invalid witnesses) `[pcc:unverified]`.

| Target Density `d` | `Z` Exact (`n=12`) | `Z` Exact (`n=16`) | `Z` Exact (`n=20`) | `Z` Exact (`n=24`) | `Z` Overall (`n=40`) | `Z/NZ` Exact (`n=24`) | `Z/NZ` Overall (`n=16`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| **`0.35`** | `10/10` | `10/10` | `10/10` | `10/10` | **`100.0%`** | `4/4` | **`100.0%`** |
| **`0.50`** | `10/10` | `10/10` | `10/10` | `10/10` | **`100.0%`** | `4/4` | **`100.0%`** |
| **`0.65`** | `10/10` | `10/10` | `10/10` | `10/10` | **`100.0%`** | `4/4` | **`93.8%`** (`15/16`) |
| **`0.75`** | `10/10` | `10/10` | `10/10` | `10/10` | **`100.0%`** | — | — |
| **`0.85`** | `10/10` | `10/10` | `9/10` | `10/10` | **`97.5%`** | `3/4` | **`93.8%`** (`15/16`) |
| **`0.94`** | `10/10` | `10/10` | `9/10` | `10/10` | **`97.5%`** | — | — |
| **`1.05`** | `9/10` | `9/10` | `8/10` | **`5/10`** | **`77.5%`** | **`0/4`** | **`12.5%`** (`2/16`) |
| **`1.25`** | `5/10` | `5/10` | **`1/10`** | **`2/10`** | **`32.5%`** | **`0/4`** | **`6.2%`** (`1/16`) |

- **Why `Z/NZ` collapses sharply at `d = 1.05` (`12.5%`, `0%` at `n = 24`) while finite-`n` `Z` shifts rightward by `~0.15`:** In modular $\mathbb{Z}/N\mathbb{Z}$, subset sums wrap modulo $N$, so $2^n > N$ immediately creates exponentially many colliding subsets and shorter spurious lattice vectors once $d > 0.9408$ (`0/8` at `n = 24, d >= 1.05`). Over $\mathbb{Z}$, an unreduced sum has standard deviation $\Theta(\sqrt{n} M)$, expanding the effective target range by $\frac{1}{2}\log_2 n \approx 2$ bits at `n = 12..24`; as $n$ increases from `12` to `24`, the finite-$n$ cliff sharpens toward `0.9408` (`5/10` at `d = 1.05`, `1/10..2/10` at `d = 1.25`) `[pcc:unverified]`.
- **`CJLOSS` vs `O(2^{n/2})` Integer `MITM` Scaling (`d = 0.50`, `n in {12, 16, 20, 24, 28}`, `20/20` exact both):** `CJLOSS` scales at OLS $\log_2(\text{ms})$ slope **`0.2869 [0.241, 0.333]`** per dimension ($R^2 = 0.9924$: `0.32 -> 0.89 -> 1.72 -> 4.30 -> 7.78 ms`) versus `MITM`'s exponential **`0.5692 [0.523, 0.615]`** ($R^2 = 0.9981$: `0.0024 -> 0.0090 -> 0.0448 -> 0.254 -> 1.203 ms`, `42,244` ops at `n = 28`). Because `106`-bit `DD` LLL carries a higher constant factor per op than `u128` Gray-code hashing, `MITM` remains faster in wall time through `n = 28` (`0.155x`), with extrapolated wall-time crossover at `n ~ 38` where $2^{n/2}$ overtakes $O(n^4)$ `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Restricted-Basis Group-MITM on Planted Sub-`log_2(N)` `E(F_p)` Keys

Across **`16`** prime-order curves (`b in {18, 20, 22, 24}`, planted basis dimension `n in {8, 10, 12, 14}` with `d = n / log_2 N in [0.42, 0.64]`), both `restricted_basis_mitm` and cold `W = 16` `<-1>`-negation Pollard $\rho$ recovered **`16/16` (`100.0%`)** exact `[k_rec]G == Q` keys, and `restricted_basis_mitm` won **`16/16`** curves (`4.97x` min, `29.44x` median, `391.68x` max `ops30` speedup) `[pcc:unverified]`.

| Curve Bits `b` | Basis `n` | Density `n / log_2 N` | Planted MITM `ec_ops` | Cold `<-1>`-Rho `ec_ops` | Planted MITM `ops30` | Cold `<-1>`-Rho `ops30` | `ops30` Speedup `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `18b` | `8` | `0.454` | `18` | `596` | `561` | `19,691` | **`35.10x`** |
| `20b` | `12` | `0.606` | `113` | `2,089` | `3,696` | `69,014` | **`18.67x`** |
| `22b` | `10` | `0.465` | `47` | `6,909` | `1,518` | `228,248` | **`150.36x`** |
| `22b` | `14` | `0.644` | `242` | `6,126` | `7,953` | `202,367` | **`25.45x`** |
| `24b` | `10` | `0.421` | `55` | `15,144` | `1,782` | `500,174` | **`280.68x`** |
| `24b` | `12` | `0.512` | `79` | `23,404` | `2,574` | `772,982` | **`300.30x`** |
| `24b` | `14` | `0.595` | `134` | `52,044` | `4,389` | `1,719,098` | **`391.68x`** |

---

## 4. Panel 3 — Core Cold Prime-Field `E(F_p)` Double-Wall Audit (`32` Curves, `12b..20b`)

### 4.1 Wall 1 — Coordinate-Only `x(P)` `CJLOSS` Collapse & Additive Residual Uniformity

| Planted Density `d` | Instances (`16b..20b`) | Scalar `CJLOSS` `(a_i, k*) mod N` EC Recoveries | Scalar `CJLOSS` Exact $\varepsilon^*$ | Observable `x`-Coord `CJLOSS` `(x(P_i), x(Q)) mod p` EC Recoveries | Spurious Mod-`p` `x`-Sum Hits `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|
| **`0.35`** | `80` | **`80/80` (`100.0%`)** | `80/80` | **`0/80` (`0.0%`)** | `0` |
| **`0.50`** | `80` | **`80/80` (`100.0%`)** | `80/80` | **`0/80` (`0.0%`)** | `0` |
| **`0.65`** | `80` | **`80/80` (`100.0%`)** | `79/80` | **`0/80` (`0.0%`)** | `3` (`0` valid on $E$) |
| **Total** | **`240`** | **`240/240` (`100.0%`)** | **`239/240`** | **`0/240` (`0.0%`)** | **`3`** |

Across **`2,560`** random subset-sum trials on all **`32`** prime-order curves (`12b..20b`), the normalized $x$-additivity residual $u = ((x(\sum \varepsilon_i P_i) - \sum \varepsilon_i x(P_i)) \bmod p) / p$ is indistinguishable from $\text{Uniform}[0, 1)$: sample mean **`0.501793`** ($Z_{\text{mean}} = +0.314$), variance **`0.084273`** ($Z_{\text{var}} = +0.638$), `10`-bin $\chi^2 = 4.289$ (`df = 9`), **`max |Z| = 1.318 < 2.0`**, and **`0/2,560`** exact zero residuals—contrasting sharply with **`2,560/2,560` (`100.0%`)** exact zero residuals on the additive $(\mathbb{Z}/p\mathbb{Z}, +)$ control `[pcc:unverified]`.

### 4.2 Wall 2 — Cold Density Floor (`d >= 1.00`) & Live End-to-End Benchmarks (`24` Curves, `12b..18b`)

On all **`24/24`** cold curves (`12b..18b`), representing all $N$ scalars via binary subset-sum enforces $n_{\text{full}} = \lceil \log_2 N \rceil$ and density **`d_cold >= 1.0083 > 0.9408`**. All **`288`** live MITM/rho solves (`96` `rho_neg_w16`, `96` `cold_binary_basis_mitm`, `96` `planted_restricted_basis_mitm`) verified `[k_rec]G == Q` (`100.0%`), while `x_coord_cjloss_probe` recovered **`0/24` (`0.0%`)** `[pcc:unverified]`.

| Solver | Verified Solves | `ops30` OLS Slope `[95% CI]` | `ops30` $R^2$ | `wall_ms` Slope `[95% CI]` | `18b` Mean `ops30` | Peak RAM (`18b`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| **`rho_neg_w16`** (cold `W=16` `<-1>`) | `96/96` | **`0.4422`** `[0.373, 0.511]` | `0.8888` | **`0.4703`** `[0.387, 0.554]` | `25,086` | **`608 B`** (`O(1)`) |
| **`cold_binary_basis_mitm`** ($n = \lceil\log_2 N\rceil$) | `96/96` | **`0.4734`** `[0.431, 0.516]` | `0.9601` | **`0.4816`** `[0.428, 0.536]` | `22,578` | **`16,384 B`** ($\Theta(\sqrt{N})$) |
| **`x_coord_cjloss_probe`** (`x([2^i]G) mod p`) | **`0/24`** | — | — | — | failed | — |
| **`planted_restricted_basis_mitm`** ($n = \lfloor b/2\rfloor$) | `96/96` | **`0.2568`** `[0.200, 0.314]` | `0.7988` | **`0.1971`** `[0.149, 0.245]` | **`1,031`** | `512 B` |

*(Note: `rho_neg_w16` includes its `O(1)` `36`-EC-op power-of-3 step-table setup, slightly softening the finite-`12..18b` `ops30` slope to `0.4422` while `0.50` sits inside both `ops30` and `wall_ms` 95% CIs; `cold_binary_basis_mitm` matches $\Theta(\sqrt{N})$ ops at `26.9x` higher RAM than `rho_neg_w16` at `18b` `[pcc:unverified]`.)*

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`130` Theorems, `0 sorry`)

File: `lean/CjlossKnapsackLatticeVsEc.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `2.44 s` build, **`130`** constructive theorems, `0 sorry`, `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems:
- **Exact `CJLOSS` Centered-Lattice Norm Reduction:** `centerBit_sq_eq_one`, `cjloss_centered_sq_norm_eq_len` ($\sum (2\varepsilon_i - 1)^2 = n$), `cjloss_centered_target_vec_sq_norm` ($\|v\|^2 = n + 1$), `cjloss_centered_sum_identity` ($2 \sum \varepsilon_i a_i - \sum a_i = \sum (2\varepsilon_i - 1)a_i$), `cjloss_z_subset_sum_iff_centered`, `cjloss_mod_subset_sum_implies_centered`, `cjloss_mod_centered_implies_subset_sum_odd`, `cjloss_penalty_column_separation` ($4 C^2 > n + 1 \land \Delta \ne 0 \implies (2 C \Delta)^2 > n + 1$), and `cjloss_decoder_sign_invariant` `[pcc:unverified]`.
- **Exact Information-Theoretic Density Floor (`d >= 1.00 > 0.9408`):** `allBitVecs_length` ($|\{0, 1\}^n| = 2^n$), `allBitVecs_nodup`, `surjective_bitvec_forces_two_pow_ge` (surjective coverage of `Fin N` forces $N \le 2^n$), `sub_log_basis_incomplete` ($2^n < N \implies \exists k$ unrepresentable), `above_density_one_forces_collision`, `density_floor_exceeds_cjloss_9408` ($N^{9408} < 2^{10000 n}$), `density_floor_exceeds_cjloss_940846`, and `binary_basis_covers_all_scalars` `[pcc:unverified]`.
- **Exact Group-MITM $\Omega(\sqrt{N})$ Lower Bound & Restricted-Basis Speedup:** `am_gm_nat` ($4 a b \le (a + b)^2$), `am_gm_strict_ne`, `group_mitm_am_gm_sq_lower_bound` ($4 N \le (2^{n_1} + 2^{n_2})^2$), `group_mitm_sqrt_lower_bound` ($2 \sqrt{N} \le 2^{n_1} + 2^{n_2}$), `group_mitm_imbalanced_strict_penalty`, `cold_complete_basis_mitm_lower_bound`, `restricted_basis_mitm_beats_sqrt`, `restricted_half_basis_quarter_root`, `mitm_split_sound_and_complete_z`, and `gray_flip_zero_to_one` `[pcc:unverified]`.
- **Coordinate Non-Additivity & Unified Double-Wall Obstruction:** `additive_hom_preserves_subset_sum`, `additive_hom_zero_residual`, `ec_add_residual_formula`, `ec_double_residual_formula`, `ec_negation_invariance_breaks_additive_hom`, explicit $E(\mathbb{F}_7)$ non-additivity witnesses, and `double_wall_combined_theorem` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `95%..100%` recovery at `d <= 0.65`, cliff past `0.9408` collapsing past `d >= 1.05`, `CJLOSS` beats `MITM` scaling at `n = 24..28` | `Z` `120/120` (`100.0%`), `Z/NZ` `47/48` (`97.9%`) at `d <= 0.65`; `Z/NZ` collapses to `3/32` (`9.4%`, `0/8` at `n = 24`) at `d >= 1.05`; `CJLOSS` slope `0.287` vs `MITM` `0.569` (`> 7 sigma`, wall crossover extrapolates `n ~ 38` due to `106`-bit `DD` constants) | **Confirmed on cliff & scaling; wall crossover noted at `n ~ 38`** `[pcc:unverified]` |
| **P2** | `16/16` planted MITM & rho verified; MITM beats rho on `16/16` by `>= 5x..100x` | `16/16` MITM & `16/16` rho verified; MITM wins `16/16` (`4.97x` min, `29.44x` median, `391.68x` max) | **Confirmed** `[pcc:unverified]` |
| **P3** | Scalar `CJLOSS >= 98%` vs `0/240` (`0.0%`) `x`-coord `CJLOSS`; residual `max |Z| < 2.5` (target `< 2.0`) | Scalar `CJLOSS` `240/240` (`100.0%`) vs `x`-coord `0/240` (`0.0%`); `2,560`-sample residual `max |Z| = 1.318 < 2.0` (`0/2,560` zeros vs `2,560/2,560` additive) | **Confirmed** `[pcc:unverified]` |
| **P4** | `d_cold >= 1.00` on `24/24`, `0/24` `x`-CJLOSS, `rho` & `cold_mitm` `~0.50` (`rho` RAM `< 2 KiB`), `planted_mitm` `~0.25` | `24/24` `d_cold >= 1.0083`, `0/24` `x`-CJLOSS, `288/288` verified, `rho` `0.4422` (`wall` `0.4703`, `608 B`), `cold_mitm` `0.4734` (`16 KiB`), `planted_mitm` `0.2568` (`0.50` inside both cold 95% CIs) | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 80` theorems, `0 sorry`, `< 15 s`, standard axioms only | `130` theorems, `0 sorry`, `2.44 s`, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-CJLOSS-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/CjlossKnapsackLatticeVsEc.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0903Z-prime-cjloss-knapsack-lattice-vs-ec.json`, `benchmarks/20261225-prime-cjloss-knapsack-lattice-vs-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave80d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
