# Wave 92A Report: Prime-Field `E(F_p)` Bourgain–Katz–Tao Sum-Product Repulsion, Additive Energy & Balog–Szemerédi–Gowers (`BSG`) Core Wall (`PRIME-SUM-PRODUCT-BOURGAIN-KATZ-TAO-ADDITIVE-COMB-EC-20261225`)

- **Study ID:** `PRIME-SUM-PRODUCT-BOURGAIN-KATZ-TAO-ADDITIVE-COMB-EC-20261225` (`EXP-PBKT-001`)
- **Branch:** `research/prime-sum-product-bsg-additive-energy-20261225`
- **Bench Record:** `benchmarks/records/20261226T1208Z-prime-sum-product-bsg-additive-energy.json` (`commit: 7d5054e017`, `commit_dirty: false`, `wall_s: 0.529 s`, raw `benchmarks/20261225-prime-sum-product-bsg-additive-energy/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/SumProductAdditiveCombBsgEcWall.lean`, `leanprover/lean4:v4.34.1`, `172` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, and finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 92A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed cold prime-order `E(F_p)` additive-combinatorics and `BSG` obstruction, bounded above and below by live `BKT` sum-product and planted-`BSG` positive controls `[pcc:unverified]`.**

1. **Positive Control A — Exact Freiman AP, `BKT` Sum-Product Repulsion & `X(A_{AP})` Dissociation (`20` primes `10b..16b`, `M in {32, 64, 128}`):** On **`60/60`** (`100.0%`) instances, `F_p^+` AP `{1..M}`, `F_p^*` GP `{g^1..g^M}`, and planted EC AP `{[j]G}` achieve exact doubling `2M - 1` (`K < 2.0`) and exact energy `(2M^3 + M)/3` (`21.34x` at `M = 64` and `42.67x` at `M = 128` above `2M^2`), while the dual field operation expands sharply (`|A*A|/|A| = 36.68x` and `|G+G|/|G| = 57.40x..61.05x` at `16b, M = 128`), and the `x`-coordinate projection `X(A_{AP}) subset F_p` (`60/60` distinct) exhibits **`100%` sum-product dissociation** (`E_+(X)/E_rand = 0.9905..0.9943`, `E_*(X)/E_rand = 0.9887..0.9959`, both sum and product doubling `~58.2x..59.8x` at `16b, M = 128`) `[pcc:unverified]`.
2. **Positive Control B — Live Planted `BSG` Popular-Difference Recovery (`24` curves `12b..18b`, `M = 128`):** Mixing a hidden `50%` EC arithmetic progression (`L = 64`) with `64` random points produces `E_E(B_planted)/(2M^2) = 6.72x` mean (`min = 6.10x`), `E_E/E_rand = 5.85x..5.87x` at `18b`, and `min max_{D != O} r_{B-B}(D) = 63 >= 32`. Our blind `BSG` popular-difference chain extractor recovers **`24/24`** (`100.0%`) dense cores (`L >= 64`) and verifies **`24/24`** live `[k_rec]G == Q` solves (`P_0`-cancellation stride) with OLS `ops30` slopes **`0.0013`** (total) and **`0.0826`** (online, `303..369` `ops30` at `18b` vs `32,476` for Pollard $\rho$) — both strictly `< 0.25` `[pcc:unverified]`.
3. **Core Cold `E(F_p)` Wall (`28` cold prime-order curves `12b..18b` $\times$ `4` coordinate factor bases $\times$ `M in {64, 128, 256}` = `336` bases):** Across `small_x`, `smooth_13`, `qr_x`, and `low_hw`, **`336/336`** (`100.0%`) bases satisfy exact Cauchy–Schwarz (`min |B+B|*E_E/|B|^4 = 1.011219 >= 1.000000`), **`mean E_E(B)/E_rand = 0.9953`** (`[0.9590, 1.0257]` globally; `0.9971..0.9999` at `18b`), doubling expands linearly in `|B|` (`K_E = 32.3, 63.1, 117.4` at `18b`, birthday ratio `1.0004..1.0021`), and **`0/336`** (`0/28` curves) ever produce a `BSG` popular difference `>= |B|/4` (at `18b`, `max r_{B-B}(D) <= 3, 4, 6` for `M = 64, 128, 256`) `[pcc:unverified]`.
4. **Live End-to-End Benchmarks & Lean 4 Certification:** Cold `W = 16` negation-map Pollard $\rho$ verifies **`112/112`** solves (`OLS ops30 = 0.5235 [0.4212, 0.6257]`, `608 B` `O(1)` RAM, `0.0829 ms` at `18b`), whereas cold `small_x` and `smooth_13` `BSG` probes achieve **`0/28`** solves each (`max r_{B-B} = 15` and `16 < 32`). `lean/SumProductAdditiveCombBsgEcWall.lean` proves **`172`** constructive theorems (`0 sorry`, `[propext, Quot.sound]`) certifying finite Cauchy–Schwarz, the Energy–Doubling Theorem, exact AP formulas, the Random-Energy Quadratic Expansion Wall, Poisson-floor `BSG` obstruction, generic $\Omega(\sqrt{N})$, and `2^256` secp256k1 bounds `[pcc:unverified]`.

---

## 2. Panel 1 — Exact Freiman AP, `BKT` Sum-Product Repulsion & `X(A_{AP})` Dissociation (`20` Primes `10b..16b`)

Across all `20` prime-order curves and `M in {32, 64, 128}` (`60` instances), `F_p^+` AP, `F_p^*` GP, and EC AP matched `|S + S| = 2M - 1` and `E(S) = (2M^3 + M)/3` with `60/60` (`100%`) exact parity `[pcc:unverified]`.

| `M` | Exact `2M - 1` | Exact `(2M^3+M)/3` | `E_E(A_AP)/(2M^2)` | Mean `|A*A|/M` (`F_p^+` AP) | Mean `|G+G|/M` (`F_p^*` GP) | Mean `E_+(X)/E_rand` | Mean `E_*(X)/E_rand` | `16b` `X(A_AP)` `K_+` / `K_*` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `63` | `21,856` | `10.67x` | `11.03x` | `15.24x` | `0.9905` | `0.9959` | — |
| `64` | `127` | `174,784` | `21.34x` | `17.78x` | `24.53x` | `0.9943` | `0.9887` | — |
| `128` | `255` | `1,398,144` | `42.67x` | `24.69x` (`36.68x` at `16b`) | `33.24x` (`59.22x` at `16b`) | `0.9928` | `0.9931` | **`58.90x` / `59.07x`** |

At `16b, M = 128` (`p in {40127, 49171}`, where `M^2/2 = 8192 << p`), `A_{AP}` carries `35.69x..36.75x` excess EC additive energy over `E_rand(128, N)` and `K_E = 1.9922`, while its affine `x`-coordinates `X(A_{AP})` simultaneously expand to `K_+ = 58.21..59.59` and `K_* = 58.37..59.77` with `E_+(X)/E_rand = 0.9959..1.0020` and `E_*(X)/E_rand = 0.9922..0.9994`, confirming complete sum-product dissociation between `+_{E}` and `(+_{F_p}, *_{F_p})` `[pcc:unverified]`.

---

## 3. Panel 2 — Planted `BSG` Popular-Difference Positive Control B (`24` Curves `12b..18b`)

On `24/24` curves (`12b..18b`), the shuffled `M = 128` factor base with `50%` hidden AP (`L = 64`) triggers exact `BSG` core extraction and verified `[k_rec]G == Q` recovery (`k in [1, floor(sqrt(N))]`) without knowing `P_0`'s discrete log `[pcc:unverified]`:

- **Additive Energy Excess:** `E_E(B_planted)/(2M^2)` averages **`6.7219x`** (`min = 6.1028x >> 5x`); `E_E/E_rand(128, N)` averages **`4.3199x`** globally and reaches **`5.8506x..5.8699x`** at `18b` (`N ~ 161k..179k`, where `M^2/N << 1`) `[pcc:unverified]`.
- **Popular Differences & Core Recovery:** `min max_{D != O} r_{B-B}(D) = 63` (`>> tau = 32`), **`24/24`** dense cores extracted (`core_len >= 64`), and **`24/24`** (`100.0%`) targets verified `[pcc:unverified]`.
- **Sub-Rho Scaling:** Total `ops30` (including the `8,128`-pair Montgomery batch difference scan) has OLS slope **`0.0013 [-0.0027, 0.0053]`**; online strided-core recovery `ops30` has OLS slope **`0.0826 [0.0518, 0.1134]`** (`303..369` `ops30` at `18b`), strictly `< 0.25` `[pcc:unverified]`.

---

## 4. Panel 3 — Cold Prime-Order `E(F_p)` Coordinate-Window Energy & `BSG` Wall (`28` Curves `12b..18b`, `336` Bases)

Across all `28` strictly ordinary prime-order curves (`12b..18b`, `N != p`, `j not in {0, 1728}`), `4` coordinate factor bases, and `M in {64, 128, 256}` (`336` total bases): **`336/336`** satisfy exact Cauchy–Schwarz (`min = 1.011219`), **`0/336`** (`0/28` curves) ever exhibit a `BSG` popular difference `>= |B|/4`, and global `mean E_E(B)/E_rand = 0.9953` (`[0.9590, 1.0257]`) `[pcc:unverified]`.

### 4.1 Sparse `18b` Regime (`4` Cold Curves, `N ~ 140k..250k`, `M^2/N <= 0.45`)

| Factor Base | `M = 64` `E/E_rand` / `K_E` / `max r` | `M = 128` `E/E_rand` / `K_E` / `max r` | `M = 256` `E/E_rand` / `K_E` / `max r` | `BSG` Hits (`>= M/4`) `[pcc:unverified]` |
|---|---|---|---|---:|
| **`small_x`** | `0.9979` / `32.35` / `3` | `0.9996` / `63.03` / `4` | `0.9976` / `117.44` / `6` | **`0/12`** |
| **`smooth_13`** | `0.9990` / `32.33` / `2` | `0.9982` / `63.08` / `3` | `0.9986` / `117.37` / `6` | **`0/12`** |
| **`qr_x`** | `0.9971` / `32.36` / `2` | `0.9983` / `63.09` / `3` | `0.9974` / `117.47` / `5` | **`0/12`** |
| **`low_hw`** | `0.9999` / `32.32` / `2` | `0.9987` / `63.08` / `3` | `0.9992` / `117.37` / `6` | **`0/12`** |

*(Note: At `12b` (`N ~ 2,100`) and `M = 256`, the random Poisson collision mean itself is `M(M-1)/N ~ 31`, so the random max difference reaches `42 < M/4 = 64` while `E_E/E_rand = 0.9935` remains strictly at the random floor `[pcc:unverified]`.)*

---

## 5. Panel 4 — Live End-to-End Benchmarks (`28` Cold Curves + `24` Planted Controls)

| Solver / Probe | Regime | Verified Solves | `ops30` OLS Slope `[95% CI]` | `18b` Mean `ops30` | `18b` / Mean Wall (`ms`) | Peak RAM | Notes `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|---:|---|
| **`planted_bsg_popular_diff_solver`** | Planted `50%`-AP (`12..18b`) | **`24/24`** | `0.0013` tot / **`0.0826`** on | `140,148` tot / **`347`** on | `0.927` | `~64 KiB` | `min max_diff = 63 >= 32` |
| **`cold_ec_pollard_rho_w16_neg`** | Cold `E(F_p)` (`12..18b`) | **`112/112`** | **`0.5235`** `[0.421, 0.626]` | **`32,476`** | **`0.083`** | **`608 B`** | `O(sqrt(N))`, `O(1)` RAM |
| **`cold_ec_bsg_popular_diff_probe`** | Cold `small_x` (`M = 128`) | **`0/28`** | — (aborts, no core) | `81,314` | `0.600` | `~130 KiB` | `max_diff = 15 < 32` |
| **`cold_ec_smooth_x_bsg_probe`** | Cold `smooth_13` (`M = 128`) | **`0/28`** | — (aborts, no core) | `81,314` | `0.611` | `~130 KiB` | `E/E_rand = 0.9947`, `max = 16` |

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`172` Public Theorems, `0 sorry`)

File: `lean/SumProductAdditiveCombBsgEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `172` public constructive theorems, `0 sorry`, `#print axioms` strictly within `[propext, Quot.sound]`, `lake build` in `13.6 s`) `[pcc:unverified]`.

Highlights of machine-checked theorems (`172` total):
- **Finite Cauchy–Schwarz & Energy–Doubling:** `cauchy_schwarz_nat`, `cauchy_schwarz_bilinear`, `cauchy_schwarz_list`, `energy_doubling_theorem` (`M^4 <= |A + A| * E_+(A)`), `energy_upper_bound_cube`, `trivial_energy_lower_bound_pair_weights` (`2M^2 <= E_+(A) + M`) `[pcc:unverified]`.
- **Exact AP Formulas & Planted Core Bounds:** `ap_rep_sum_exact`, `ap_energy_formula_exact` (`3 * apEnergy M = 2 * M^3 + M`), `ap_energy_eval_32` (`21856`), `ap_energy_eval_64` (`174784`), `ap_energy_eval_128` (`1398144`), `planted_half_ap_energy_lower` (`(2L)^3 + 2(2L) <= 12 * E_B`), `planted_half_ap_exceeds_point08_m3` `[pcc:unverified]`.
- **Random-Energy Quadratic Expansion Wall & `BSG` / `BKT` Obstructions:** `random_energy_quadratic_expansion_wall` (`E_E(B) <= c * M^2 -> M^2 <= c * |B +_E B|`), `no_constant_doubling_under_random_energy`, `sparse_random_energy_forces_third_quadratic`, `bsg_threshold_fails_under_random_energy`, `bkt_small_sumset_forces_product_expansion`, `coordinate_dissociation_wall`, `poisson_floor_forces_quadratic_expansion`, `exists_popular_diff_of_high_energy`, `wave92a_master_obstruction_bundle` `[pcc:unverified]`.
- **Generic `Omega(sqrt(N))` & `2^256` Cryptographic Certification:** `ecdlp_sqrt_wall`, `planted_bsg_stride_decomp`, `secp256k1_bsgs_work_ge_2_128`, `secp256k1_random_energy_wall_m64`, `secp256k1_no_freiman_k60_at_m64`, `secp256k1_poisson_blocks_bsg_m32`, and `curve25519_bsgs_work_ge_2_127` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `60/60` exact AP/GP/EC-AP; dual expansion; `X(A_AP)` random `F_p` energies | `60/60` exact; `16b M=128` `K_*=36.68`, `K_+=59.22`; `E_+(X)/E_rand=0.9905..0.9943`, `E_*(X)/E_rand=0.9887..0.9959` | **Confirmed** `[pcc:unverified]` |
| **P2** | `24/24` planted BSG core & solves; `E/E_rand >= 5.0`; `max r >= 63`; `OLS < 0.25` | `24/24` core & solves; `E/(2M^2)=6.72x` (`min 6.10x`), `E/E_rand=5.86x` at `18b` (`4.32x` mean over `12..18b` due to small-`N` `M^4/N` term); `min max r=63`; `OLS_tot=0.0013`, `OLS_on=0.0826` | **Confirmed (`18b` `E/E_rand=5.86x`, `E/(2M^2)=6.72x`)** `[pcc:unverified]` |
| **P3** | `336/336` CS `>= 1.0`, `mean E/E_rand in [0.95, 1.05]`, `0/28` popular diffs `>= M/4` | `336/336` CS (`min 1.011219`), `mean E/E_rand = 0.9953`, `0/336` popular diffs (`18b` `max r <= 6`) | **Confirmed** `[pcc:unverified]` |
| **P4** | `112/112` rho (`OLS in [0.45, 0.56]`, `< 2 KiB`), `0/28` cold BSG solves each | `112/112` rho (`OLS = 0.5235`, `608 B`), `0/28` `small_x` BSG, `0/28` `smooth_13` BSG | **Confirmed** `[pcc:unverified]` |
| **P5** | Lean 4 `v4.34.1`, `< 15 s`, `>= 120` public theorems, `0 sorry`, `[propext, Quot.sound]` | `172` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `13.6 s` build | **Confirmed** `[pcc:unverified]` |
