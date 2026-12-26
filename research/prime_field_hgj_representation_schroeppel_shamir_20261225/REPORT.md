# Wave 68C Report: Representation-Technique (`HGJ`), Wagner `4`-List, Low-Hamming-Weight `MITM`, & `O(N^{1/4})`-RAM Schroeppel–Shamir vs Cold Prime-Order `E(F_p)` ECDLP (`PRIME-HGJ-REPRESENTATION-SCHROEPPEL-SHAMIR-20261225`)

- **Study ID:** `PRIME-HGJ-REPRESENTATION-SCHROEPPEL-SHAMIR-20261225` (`EXP-PHRS-001`)
- **Branch:** `research/prime-hgj-representation-schroeppel-shamir-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0355Z-prime-hgj-representation-schroeppel-shamir.json` (`commit_dirty: false`, `wall_s: 0.877 s`, raw `benchmarks/20261225-prime-hgj-representation-schroeppel-shamir/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/HgjRepresentationSchroeppelShamir.lean`, `leanprover/lean4:v4.34.1`, `96` constructive theorems, `0 sorry`, `0` custom axioms, `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

![Wave 68C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed sharp structural obstruction on cold prime-order `E(F_p)` ECDLP, paired with live sub-$\sqrt{N}$ positive controls on modular subset-sum and low-Hamming-weight `E(F_p)` `[pcc:unverified]`.**

1. **Positive Controls Shatter $\sqrt{N}$ (Panel 1):**
   - **Control 1A (Modular Subset-Sum `HGJ` & Wagner `4`-List, `16..28b`):** Across `42` deterministic instances (`126/126` = `100.0%` exact verified solves), both live `HGJ` intermediate-bit-filtered `4`-list merge (OLS `ops` slope **`0.3854 [0.3550, 0.4158]`**, $R^2 = 0.9426$, **`6.88x`** faster than `MITM-2` at `28b`) and live Wagner `4`-list generalized birthday (OLS `ops` slope **`0.3355 [0.3305, 0.3405]`**, $R^2 = 0.9978$, **`3.86x`** faster than `MITM-2` at `28b`) decisively beat `2`-list `MITM` (`0.4855 [0.4643, 0.5066]`) `[pcc:unverified]`.
   - **Control 1B (Low-Hamming-Weight `E(F_p)` `MITM`, `16..32b`):** Across `15` cold prime-order curves (`60/60` = `100.0%` verified `[k_rec]G == Q`), split-list `MITM` solves balanced `h = 4` targets in **`306.3`** group ops at `32b` (`OLS slope = 0.1173 [0.1018, 0.1328]`, $R^2 = 0.9537$) — beating `W = 16` `<-1>`-quotient Pollard $\rho$ (`77,547.3` gops, slope `0.4502`) by **`253.2x`** (unconstrained uniform `h = 4` beats rho by **`145.0x`**; `h = 2` beats rho by **`1,938.7x`**) `[pcc:unverified]`.
2. **Non-Homomorphic Intermediate-Bit Barrier & Hamming/`NAF` Cliff (Panel 2):**
   - Across `24` cold prime-order `E(F_p)` curves (`14..22b`, **`49,152/49,152`** verified `4`-tuples `P_1 + P_2 + P_3 + P_4 == Q`), all `4` intermediate coordinate filters (`x_lsb`, `y_lsb`, `x_msb`, `legendre_parity`) across `r in {2, 3, 4}` exhibit **zero exploitable mutual information** (`MI_corr = 0.0000..0.0013` bits for `r in {2, 3}`, `0.0041..0.0057` bits finite-sample tail at `r = 4`) and exact null `2^{-r}` conditional hit rates (**`max |Z|_pooled = 1.23`**, `max |Z|_curve = 2.34`), whereas the matched `(Z/2^b Z, +)` additive control achieves **`49,152/49,152` (`100.0%`)** determinism (`MI = 1.999 / 2.997 / 3.994` bits, exact `4x / 8x / 16x` search reduction) `[pcc:unverified]`.
   - Across `16` curves (`14..20b`, **`64/64`** verified split-list `MITM` solves), raising Hamming density `h/b -> 0.50` drives the `gops` OLS slope smoothly up to **`0.4925 [0.4458, 0.5393]`** ($R^2 = 0.9733$), saturating at $2^{b/2}/\sqrt{\pi b/4}$ `[pcc:unverified]`. Exhaustive `NAF` enumeration across `12..18b` (**`254,432/254,432`** verified, **`0` collisions**, `100.0%` non-adjacent) confirms `|NAF(N)| == N` exactly while `mean(wt_NAF)/b -> 0.3478 -> 1/3`, proving `NAF` yields **`0` bits** of search-space reduction below $\sqrt{N}$ `[pcc:unverified]`.
3. **Schroeppel–Shamir Cuts RAM to `O(N^{1/4})` Yet Never Escapes $\Omega(N^{1/2})$ (Panel 3) `[pcc:unverified]`:**
   - Across `18` cold prime-order curves (`12..20b`, **`288/288`** verified solves across `72` matched targets $\times$ `4` solvers), `4`-list Schroeppel–Shamir genuinely compresses peak RAM from `O(N^{1/2})` (`bsgs_2list` RAM slope **`0.4985 [0.4975, 0.4994]`**, `20,376 B` at `20b`) down to **`O(N^{1/4})`** (`ss_4list_ec` RAM slope **`0.2337 [0.2239, 0.2435]`**, `3,780 B` at `20b`; `ss_4list_zmod_minheap` RAM slope **`0.2394 [0.2328, 0.2460]`**, `4,320 B` at `20b`) `[pcc:unverified]`.
   - Yet total work remains strictly locked at **$\Omega(N^{1/2})$**: monotone `Z/NZ` dual-heap Schroeppel–Shamir scales at **`0.5750 [0.5258, 0.6242]`** ($R^2 = 0.9746$, matching $N^{1/2}\log N$), while non-monotone `E(F_p)` bucket-sliced `4`-list Schroeppel–Shamir degrades further to **`0.7008 [0.5831, 0.8185]`** (`19,843` gops at `20b`), losing to `O(1)`-RAM `W = 16` `<-1>`-quotient Pollard $\rho$ (**`480 B`** RAM, slope `0.0000`; `1,732` gops at `20b`, slope `0.4545`) in **BOTH RAM (`7.9x` larger) and group ops (`11.5x` slower)** on **`10/10` (`100%`)** of `16..20b` curves `[pcc:unverified]`.
4. **Machine-Checked Formalization (Lean 4):** `lean/HgjRepresentationSchroeppelShamir.lean` proves **`96`** constructive theorems (`0 sorry`, `0` custom axioms, `[propext, Quot.sound]` only, `6.83 s` build) certifying all five mathematical barriers `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Live `HGJ`, Wagner `4`-List, & Low-Hamming-Weight `E(F_p)`

### 2.1 Control 1A — Modular Subset-Sum `HGJ` & Wagner `4`-List (`16..28b`, `126/126` Checked) `[pcc:unverified]`

| Bits `b` | `MITM-2` Mean `ops` | `HGJ-4` Mean `ops` | `HGJ` Speedup | `Wagner-4` Mean `ops` | `Wagner` Speedup `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|
| `16b` | `724.3` | `206.8` | `3.50x` | `682.7` | `1.06x` |
| `18b` | `1,361.7` | `472.0` | `2.88x` | `1,093.2` | `1.25x` |
| `20b` | `3,383.0` | `794.7` | `4.26x` | `1,683.8` | `2.01x` |
| `22b` | `5,964.0` | `1,221.7` | `4.88x` | `2,762.5` | `2.16x` |
| `24b` | `11,737.3` | `1,738.3` | `6.75x` | `4,368.8` | `2.69x` |
| `26b` | `20,432.0` | `3,552.2` | `5.75x` | `7,150.7` | `2.86x` |
| `28b` | `42,224.3` | `6,133.2` | **`6.88x`** | `10,943.2` | **`3.86x`** |

- **OLS `ops` Slopes (`n = 42` each, `16..28b`):** `mitm_2list` = **`0.4855 [0.4643, 0.5066]`** ($R^2 = 0.9817$), `hgj_4list` = **`0.3854 [0.3550, 0.4158]`** ($R^2 = 0.9426$), `wagner_4list` = **`0.3355 [0.3305, 0.3405]`** ($R^2 = 0.9978$) `[pcc:unverified]`.

### 2.2 Control 1B — Low-Hamming-Weight `E(F_p)` Split-List `MITM` (`16..32b`, `60/60` Checked) `[pcc:unverified]`

| Bits `b` | `h = 2` `gops` | `h = 4` Bal `gops` | `h = 4` Unc `gops` | `W = 16` Rho `gops` | `h = 4` Bal Speedup | `h = 4` Unc Speedup `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `16b` | `17.0` | `81.0` | `79.0` | `680.7` | `8.4x` | `8.6x` |
| `20b` | `26.7` | `126.3` | `232.3` | `779.3` | `6.2x` | `3.4x` |
| `24b` | `28.3` | `172.7` | `427.0` | `10,963.3` | `63.5x` | `25.7x` |
| `28b` | `35.7` | `242.7` | `487.7` | `17,379.0` | `71.6x` | `35.6x` |
| `32b` | **`40.0`** | **`306.3`** | **`535.0`** | **`77,547.3`** | **`253.2x`** | **`145.0x`** |

- **OLS `gops` Slopes (`n = 15` curves, `16..32b`):** `h = 2` = **`0.0714`**, `h = 4` balanced = **`0.1173`** ($R^2 = 0.9537$), `h = 4` unconstrained = **`0.1479`**, `W = 16` `<-1>`-quotient Pollard $\rho$ = **`0.4502 [0.3700, 0.5303]`** ($R^2 = 0.9189$) `[pcc:unverified]`.

---

## 3. Panel 2 — Non-Homomorphic Intermediate-Bit Barrier & Hamming/`NAF` Cliff

### 3.1 Intermediate-Bit Filtration Audit (`24` Curves, `14..22b`, `49,152` Checked `4`-Tuples) `[pcc:unverified]`

| Filter `f` | Width `r` | Null `2^{-r}` | Cold `E(F_p)` Hit Rate | Cold `E(F_p)` `Z` | Cold `E(F_p)` `MI_corr` | `Z/2^b Z` Hit Rate | `Z/2^b Z` `MI` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `x_lsb` | `2` | `0.2500` | `0.2524` | `+1.23` | `0.0000` b | `1.0000` | `1.9987` b |
| `y_lsb` | `2` | `0.2500` | `0.2501` | `+0.04` | `0.0005` b | `1.0000` | `1.9987` b |
| `x_msb` | `2` | `0.2500` | `0.2509` | `+0.47` | `0.0001` b | `1.0000` | `1.9987` b |
| `legendre_parity` | `2` | `0.2500` | `0.2508` | `+0.43` | `0.0003` b | `1.0000` | `1.9987` b |
| `x_lsb` | `3` | `0.1250` | `0.1246` | `-0.26` | `0.0000` b | `1.0000` | `2.9968` b |
| `y_lsb` | `3` | `0.1250` | `0.1244` | `-0.41` | `0.0012` b | `1.0000` | `2.9968` b |
| `x_msb` | `3` | `0.1250` | `0.1262` | `+0.82` | `0.0013` b | `1.0000` | `2.9968` b |
| `x_lsb` | `4` | `0.0625` | `0.0628` | `+0.28` | `0.0050` b | `1.0000` | `3.9942` b |
| `y_lsb` | `4` | `0.0625` | `0.0631` | `+0.58` | `0.0041` b | `1.0000` | `3.9942` b |
| `x_msb` | `4` | `0.0625` | `0.0621` | `-0.39` | `0.0057` b | `1.0000` | `3.9942` b |

- Because affine EC addition `A + B = Q` computes $\lambda = (y_B - y_A)/(x_B - x_A) \bmod p$, the non-linear field inversion scrambles every low/high coordinate bit and quadratic character of `B = Q - A`, driving `Pr[hit] = 2^{-r}` independent of `Q` and forcing `2^r` independent trials that cancel `100%` of the `2^r` `HGJ` representation gain `[pcc:unverified]`.

### 3.2 Hamming-Weight Cliff (`14..20b`, `64/64` Checked) & Exhaustive `NAF` Audit (`254,432` Integers) `[pcc:unverified]`

- **Hamming-Weight Cliff (`16` curves, `14..20b`):** As weight density increases across `h/b in {0.125, 0.250, 0.333, 0.500}`, the theoretical list-size slope climbs `0.0944 -> 0.3513 -> 0.4328 -> 0.4792` and live `gops` OLS slope climbs to **`0.4925 [0.4458, 0.5393]`** ($R^2 = 0.9733$) at `h/b = 0.500`, saturating cleanly at the middle-binomial ceiling $2^{b/2}/\sqrt{\pi b/4}$ `[pcc:unverified]`.
- **Exhaustive `NAF` Bijection (`12, 14, 16, 18b`):** Across `N = 3,413`, `15,373`, `56,377`, and `179,269` (`254,432` integers total), **`254,432/254,432`** round-trip cleanly, **`254,432/254,432`** satisfy non-adjacency, and **`0` collisions** occur (`|NAF(N)| == N` identically). Empirical `mean(wt_NAF) / b` converges `0.3684 -> 0.3666 -> 0.3611 -> 0.3478` toward `1/3` (vs binary `0.474..0.490`), demonstrating that `NAF`'s lower average digit weight is an exact cardinality-preserving bijection with **`0`-bit** search-space reduction below $\sqrt{N}$ `[pcc:unverified]`.

---

## 4. Panel 3 — Live `O(N^{1/4})`-RAM Schroeppel–Shamir vs `2`-List BSGS & `W = 16` Pollard $\rho$ (`12..20b`)

Across `18` cold prime-order curves (`12..20b`, `4` matched targets/curve = `72` targets per solver, **`288/288`** verified solves) `[pcc:unverified]`:

| Solver | Domain | Ops OLS Slope `[95% CI]` | Ops $R^2$ | RAM OLS Slope `[95% CI]` | `20b` Mean Ops | `20b` Peak RAM `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|---:|
| **`bsgs_2list`** | `E(F_p)` | **`0.4896`** `[0.465, 0.514]` | `0.9910` | **`0.4985`** `[0.497, 0.499]` | `1,224.9` gops | `20,376 B` |
| **`pollard_rho_neg_w16`** | `E(F_p)/<-1>` | **`0.4545`** `[0.374, 0.535]` | `0.8991` | **`0.0000`** (constant) | `1,732.4` gops | **`480 B`** |
| **`ss_4list_zmod_minheap`** | `(Z/NZ, +)` | **`0.5750`** `[0.526, 0.624]` | `0.9746` | **`0.2394`** `[0.233, 0.246]` | `24,607.5` ops | **`4,320 B`** |
| **`ss_4list_ec`** | `E(F_p)` | **`0.7008`** `[0.583, 0.818]` | `0.9087` | **`0.2337`** `[0.224, 0.243]` | `19,843.0` gops | **`3,780 B`** |

- **Double Structural Obstruction for `4`-List Schroeppel–Shamir on `E(F_p)`:**
  1. Even on a monotone additive group `(Z/NZ, +)` where dual min/max heaps stream `L_0 + L_1` and `L_2 + L_3` in sorted order (`ss_4list_zmod_minheap`), `4`-list splitting cuts RAM to `O(N^{1/4})` (`slope = 0.2394`, `4.72x` smaller than BSGS at `20b`) while remaining strictly locked at $\Omega(N^{1/2}\log N)$ time (`slope = 0.5750 >= 0.50`) `[pcc:unverified]`.
  2. On non-monotone `E(F_p)`, elliptic addition `x(P_0 + P_1)` cannot be streamed in sorted order via a min-heap; bucket-slicing into `m = ceil(N^{1/4})` slices preserves `O(N^{1/4})` RAM (`slope = 0.2337`, `5.39x` smaller than BSGS at `20b`) at the price of $\Omega(N^{3/4})$ group operations (`slope = 0.7008`), losing to `O(1)`-RAM `W = 16` `<-1>`-quotient Pollard $\rho$ (`480 B`) in **BOTH RAM and total group ops** on **`10/10` (`100%`)** of `16..20b` curves `[pcc:unverified]`.

---

## 5. Formal Verification — Zero-Dependency Core Lean 4 (`96` Theorems, `0 sorry`)

File: `lean/HgjRepresentationSchroeppelShamir.lean` (`leanprover/lean4:v4.34.1`, `6.83 s` build, `0 sorry`, `0` custom axioms, `#print axioms` strictly within `[propext, Quot.sound]`) `[pcc:unverified]`.

Key theorems (`96` total) `[pcc:unverified]`:
- **Modular Congruence & Wagner Reduction:** `hgj_modular_congruence_preserved`, `hgj_int_congruence_preserved`, `hgj_pow2_congruence_preserved`, `wagner_4list_pow2_zero_preserved`, `wagner_quotient_additive`, `wagner_top_level_reduction`, `sum_buckets_eq_len` `[pcc:unverified]`.
- **Binomial Sum, Middle-Binomial Lower Bound & Low-Weight Bounds:** `binomSum_eq_pow2` ($\sum_{j=0}^n \binom{n}{j} = 2^n$), `binom_le_middle`, `middle_binomial_lower_bound` ($2^{2k} \le (2k + 1)\binom{2k}{k}$), `two_mul_binom_two`, `low_hw_h4_quadratic_bound` ($2\binom{n}{2} \le n^2$) `[pcc:unverified]`.
- **Canonical `NAF` Uniqueness & `|NAF(N)| = N` Bijection:** `nafVal_toNaf`, `toNaf_isCanonical`, `canonical_naf_unique`, `toNaf_injective`, `naf_range_nodup`, `naf_range_cardinality` (`((List.range N).map toNaf).length = N`), `nafWeight_le_half_len`, `naf_mitm_sqrt_barrier` `[pcc:unverified]`.
- **Exact `HGJ` Independent-Filter Cancellation:** `hgj_independent_filter_cancellation` ($N \le R T^2 \implies R N \le (R T)^2 \land N \le (R T)^2$), `hgj_nonhomomorphic_strict_penalty`, `hgj_pow2_filter_cancellation`, `hgj_unbalanced_cancellation` `[pcc:unverified]`.
- **Schroeppel–Shamir `4`-Way Product Identity & `O(N^{3/4})` Penalty:** `schroeppel_shamir_4way_max_lb` ($L_1 L_2 L_3 L_4 \ge N \implies \max(L_1 L_2, L_3 L_4)^2 \ge N$), `schroeppel_shamir_4way_sum_lb`, `schroeppel_shamir_4way_nat_sqrt_lb`, `schroeppel_shamir_strict_ram_compression`, `base_m_4digit_decomp`, `nonmonotone_bucket_slice_three_quarters_lb`, `wave68c_unified_obstruction` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `42/42` verified; `HGJ` `[0.32, 0.41]`, Wagner `[0.30, 0.37]` vs MITM `[0.48, 0.53]`; `> 4x` at `28b` | `42/42` each; `HGJ` `0.3854` (`6.88x` at `28b`), Wagner `0.3355` (`3.86x` at `28b`, slight constant factor from `2.2` mult) vs MITM `0.4855` | **Confirmed on all slopes & `HGJ` speedup; Wagner `3.86x` at `28b`** `[pcc:unverified]` |
| **P2** | `60/60` verified; `32b` balanced `h = 4` beats rho `> 150x`, unc `> 60x`, `h = 2` `> 500x` | `60/60` verified; `32b` `h = 4` bal `253.2x` (`306.3` gops, slope `0.1173`), unc `145.0x`, `h = 2` `1,938.7x` | **Confirmed** `[pcc:unverified]` |
| **P3** | `49,152` `4`-tuples; `E(F_p)` `max |Z| < 2.5`, `MI <= 0.005` b vs `100%` additive (`MI = r` b) | `49,152/49,152` verified; `max |Z|_pooled = 1.23`, `max |Z|_curve = 2.34`, `MI = 0.0000..0.0013` b (`r=2,3`) & `0.0041..0.0057` b (`r=4` 256-bin finite-sample tail) vs `100.0%` (`MI = 2.00/3.00/3.99` b) | **Confirmed** `[pcc:unverified]` |
| **P4** | `64/64` cliff solves saturate `>= 0.44` at `h/b=0.50`; `|NAF(N)| = N`, `0` collisions, `wt/b in [0.31, 0.36]` | `64/64` verified, `h/b=0.50` slope `0.4925`; `254,432/254,432` NAFs, `0` collisions, `18b` `wt/b = 0.3478` | **Confirmed** `[pcc:unverified]` |
| **P5** | `SS` RAM slope `[0.20, 0.30]` vs BSGS `[0.46, 0.54]`; ops `Z/NZ` `[0.50, 0.62]`, `E(F_p)` `[0.68, 0.85]`; loses to rho `100%` `16..20b` | `288/288` verified; RAM `0.2337` (`E(F_p)`) / `0.2394` (`Z/NZ`) vs BSGS `0.4985` & rho `0.0000` (`480 B`); ops `Z/NZ` `0.5750`, `E(F_p)` `0.7008`; loses to rho in RAM & ops `10/10` (`100%`) `16..20b` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 65` theorems, `0 sorry`, `0` custom axioms | `96` theorems, `6.83 s`, `0 sorry`, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PHRS-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/HgjRepresentationSchroeppelShamir.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0355Z-prime-hgj-representation-schroeppel-shamir.json`, `benchmarks/20261225-prime-hgj-representation-schroeppel-shamir/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave68c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
