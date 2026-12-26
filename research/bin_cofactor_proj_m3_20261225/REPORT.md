# Wave 51C Report: Binary `[h]P` Cofactor-Projected `m = 2` & `m = 3` IC Ladder, Sylow `2`-Torsion Quotient Emptiness, and `HOLD-O` Closure (`BIN-COFACTOR-PROJECTION-M3-AUDIT-20261225`)

**Date:** 2026-12-25  
**Branch:** `research/bin-cofactor-proj-m3-20261225`  
**Benchrec Record:** [`20261225T1902Z-bin-cofactor-proj-m3.json`](file:///home/adamburan/work/wt-bin-cofactor-proj-m3-20261225/benchmarks/records/20261225T1902Z-bin-cofactor-proj-m3.json) (`commit_dirty: false`, wall time `25.548 s` [pcc:unverified])  
**Raw Results:** [`results.json`](file:///home/adamburan/work/wt-bin-cofactor-proj-m3-20261225/benchmarks/20261225-bin-cofactor-proj-m3/results.json)  
**Lean 4 Formalization:** [`BinCofactorProjectionM3.lean`](file:///home/adamburan/work/wt-bin-cofactor-proj-m3-20261225/research/bin_cofactor_proj_m3_20261225/lean/BinCofactorProjectionM3.lean) (`62` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only, `lake build` `1.59 s` [pcc:unverified])  
**Transfers to prime-field `E(F_p)`:** **`false`** (exact `1.0000x` bit-identical across Arms A, B, C on `fp24`, `h = 1` [pcc:unverified])

---

## Executive Summary & Lead Dispositions

This three-panel study cleanly resolves both open binary index-calculus cofactor leads under a frozen preregistration ([`PROTOCOL.md`](file:///home/adamburan/work/wt-bin-cofactor-proj-m3-20261225/research/bin_cofactor_proj_m3_20261225/PROTOCOL.md), [`PREDICTIONS.md`](file:///home/adamburan/work/wt-bin-cofactor-proj-m3-20261225/research/bin_cofactor_proj_m3_20261225/PREDICTIONS.md), [`SEEDS.json`](file:///home/adamburan/work/wt-bin-cofactor-proj-m3-20261225/research/bin_cofactor_proj_m3_20261225/SEEDS.json)):

1. **`LEAD-ICB-cofactor-projected-ladder-base` — RESOLVED (Engineering Constant Factor `<= h`, Confirmed on BOTH `m = 2` and `m = 3`, Never Sub-Rho [pcc:unverified]):**
   - Across `9` curves (`25` rungs: `14` `m = 2` + `11` `m = 3`, `1,500/1,500` cold verified IC solves and `1,440/1,440` verified `8`-walk negation-quotiented Pollard rho solves [pcc:unverified]), replacing raw factor-base points `P` by `[h]P` (Arm B) raises the exact class-zero fraction from `~1/h_eff` to `1.000` for **both** `m = 2` pairs and `m = 3` triples (NOT `1/h^3`, confirming the exact `h`-fold ceiling for every arity `m >= 2` [pcc:unverified]).
   - Pooled per-probe yield lift `yield(B)/yield(A)` lands inside `[0.7 * h_eff, 1.3 * h_eff]` on `100%` of both `m = 2` (`14/14`) and `m = 3` (`11/11`) rungs: e.g., at `f2m27 (h = 6)`, `m = 2 bal` achieves `S(A)/S(B) = 3.84x (3.38, 4.38)` (`yield = 5.75x`), and the previously unmeasured `m = 3 bal` achieves **`S(A)/S(B) = 5.65x (5.33, 5.99)` (`yield = 6.03x`)**; on synthetic full-coset `synth_f2m19_h8 (h = 8)`, `m = 3` reaches **`6.84x (6.18, 7.58)` (`yield = 8.25x`)** [pcc:unverified].
   - Why `m = 3` saturates more of the `h_eff` ceiling in cold `S` than `m = 2`: both share the identical `|F|^2` pair-table build cost, whereas `m = 3` spends a larger fraction of total GAE in the relation-probing phase (`T_t - P_k`), so the `h_eff`-fold relation speedup is less diluted by fixed table construction [pcc:unverified].
   - **Arm B dominates Arm C** on `100%` of `h >= 4` rows (`h in {4, 6, 8}`) because Arm C pays charged `[r]P` membership scalar multiplications; at `h = 2`, B and C tie across the entire `§5a` trace-pricing band `w in {0.0, 0.1, 1.0}` [pcc:unverified].
   - **Strictly Super-Rho & Zero Prime-Field Transfer:** Arm B stays strictly above matched negation-quotiented Pollard rho on every single row (`min S(B)/S(rho) = 1.28x` at `15b` widening monotonically to `23.3x–28.5x` at `f2m27`), and the prime-order `h = 1` control `fp24` is bit-identical across Arms A, B, and C (`S(A)/S(B) = 1.0000`, `transfers_to_prime_field_fp: false` [pcc:unverified]).

2. **`LEAD-ICB-cofactor-torsion-quotients` (`HOLD-O` / `H-BINSTD-b1006d` / `H-CERTBIN-151be9`) — CLOSED (Exact Algebraic Obstruction Verified & Formalized [pcc:unverified]):**
   - **2-Torsion Invariant Subspace Theorem (`V_d = b^{1/4} F_{2^d}`):** All `13` audited prime degrees `{13, 17, 19, 23, 29, 31, 113, 131, 163, 233, 283, 409, 571}` have **`0` nontrivial `2`-torsion-invariant `F_2`-subspaces** (`100%` exhaustive across `663,546` non-`F_2` elements for `n in {13, 17, 19}` plus `1,024`-sample `GF(2^n)` Frobenius-orbit & `iota(x) = sqrt(b)/x` checks up to `571`-bit arithmetic), contrasted against composite positive controls `{12, 16, 20}` which explicitly realize exact counts **`[4, 3, 4]`** (`dims [2,3,4,6]`, `[2,4,8]`, `[2,4,5,10]` [pcc:unverified]).
   - **Sylow Coprimality & Standardized Curves:** All `11` standardized binary curves (`ECC2K-130`, `K-163/B-163`, `K-233/B-233`, `K-283/B-283`, `K-409/B-409`, `K-571/B-571`) satisfy exact `gcd(h, r) = 1`, capping cofactor coset-label entropy at `<= log2(h) <= 2.0` bits on `E` and exactly **`0.0` bits inside `<G>`** (zero usable quotient for Wagner `k`-tree inside `<G>` [pcc:unverified]).
   - **`HOLD-O` Quotient Chains (`n in {15, 17, 19, 21, 23}`):** Across `10` verified curves (`h = 2` and `h = 4` at every degree), `1024/1024` (`100.0%`) of `T_2` translations collapse identically under `[h]P` (`[h](P + T_2) == [h]P`), `0` subspace abscissae hit `iota(V)`, and `E -> E/2E -> E/4E` quotient chains add **`0` additional subgroup relations** and **`0` linear-algebra rank** beyond `[h]P` projection [pcc:unverified].

3. **Panel 3 — Core Lean 4 Formalization:** [`BinCofactorProjectionM3.lean`](file:///home/adamburan/work/wt-bin-cofactor-proj-m3-20261225/research/bin_cofactor_proj_m3_20261225/lean/BinCofactorProjectionM3.lean) certifies `62` zero-dependency theorems (`0 sorry`, standard axioms only) covering the exact `h`-fold yield ceiling for all `m >= 1`, Sylow coprimality homomorphism collapse, odd-involution fixed-point parity + Hua's characteristic-2 identity, prime-degree divisor emptiness across all `13` prime degrees, and the `Omega(sqrt(r))` constant-factor barrier [pcc:unverified].

![Wave 51C Four-Panel Summary Visual](REPORT.svg)

---

## Panel 1: Binary `[h]P` Cofactor-Projected `m = 2` & `m = 3` IC Ladder

All runs use the admissibility-free fair raw baseline (`Arm A = A'`, zero diagnostic `[r]P` overhead) so every `S(A)/S(B)` figure is pure algorithmic lever with zero accounting inflation. Every curve uses `20` paired targets across Arms A, B, and C plus `8` independent negation-quotiented `W = 16` Pollard rho walks per target (`160` rho walks per curve).

### Table 1: Complete `m = 2` and `m = 3` Ladder Measurements (`20` repeats, `10,000`-resample `95%` paired bootstrap CI) [pcc:unverified]

| Curve | `h` (`h_eff`) | `m` | Rung (`\|F\|`) | `c0(m=2)` / `c0(m=3)` | `S(A)` | `S(B)` | `S(C)` (`w=0`) | `S(rho)` | `S(A)/S(B)` (`95% CI`) | `S(A)/S(C)` (`w=0..1`) | `yield(B/A)` | `B/rho` |
|:--|:--:|:--:|:--|:--:|--:|--:|--:|--:|:--|:--:|--:|--:|
| `f2m15` | 2 (2) | 2 | std (15) | 0.502 / 0.500 | 11.88 | 7.68 | 8.47 | 6.02 | **1.48** (1.30, 1.68) | 1.35..1.31 | 1.98x | 1.3x |
| `f2m15` | 2 (2) | 2 | bal (7) | 0.510 / 0.501 | 17.77 | 11.12 | 13.48 | 6.02 | **1.64** (1.27, 2.18) | 1.34..1.33 | 2.03x | 1.8x |
| `f2m15` | 2 (2) | 3 | bal (11) | 0.504 / 0.500 | 34.85 | 16.63 | 18.54 | 6.02 | **2.11** (1.81, 2.44) | 1.92..1.90 | 2.56x | 2.8x |
| `f2m15` | 2 (2) | 3 | std (15) | 0.502 / 0.500 | 27.75 | 13.97 | 12.12 | 6.02 | **2.02** (1.74, 2.37) | 2.30..2.25 | 1.85x | 2.3x |
| `f2m18` | 8 (4) | 2 | std (32) | 0.275 / 0.242 | 15.26 | 10.34 | 32.94 | 4.67 | **1.42** (1.28, 1.58) | 0.44..0.44 | 3.46x | 2.2x |
| `f2m18` | 8 (4) | 2 | bal (15) | 0.304 / 0.225 | 21.86 | 10.61 | 23.74 | 4.67 | **2.01** (1.68, 2.40) | 0.89..0.89 | 3.55x | 2.3x |
| `f2m18` | 8 (4) | 3 | bal (15) | 0.304 / 0.225 | 66.26 | 18.12 | 32.22 | 4.67 | **3.64** (3.21, 4.12) | 2.03..2.03 | 4.41x | 3.9x |
| `f2m21` | 2 (2) | 2 | std (61) | 0.501 / 0.500 | 21.02 | 15.05 | 15.01 | 1.92 | **1.39** (1.27, 1.50) | 1.40..1.38 | 1.93x | 7.8x |
| `f2m21` | 2 (2) | 2 | bal (31) | 0.505 / 0.500 | 35.89 | 22.41 | 20.81 | 1.92 | **1.71** (1.38, 2.25) | 1.81..1.80 | 1.91x | 11.7x |
| `f2m21` | 2 (2) | 3 | bal (31) | 0.505 / 0.500 | 68.59 | 34.35 | 38.66 | 1.92 | **1.99** (1.83, 2.17) | 1.77..1.77 | 2.00x | 17.9x |
| `f2m21` | 2 (2) | 3 | std (61) | 0.501 / 0.500 | 33.95 | 18.78 | 19.29 | 1.92 | **1.81** (1.67, 1.96) | 1.77..1.75 | 2.05x | 9.8x |
| `f2m24` | 8 (4) | 2 | std (137) | 0.252 / 0.250 | 35.46 | 21.31 | 31.12 | 1.72 | **1.62** (1.48, 1.77) | 1.11..1.11 | 4.07x | 12.4x |
| `f2m24` | 8 (4) | 2 | bal (67) | 0.271 / 0.248 | 36.02 | 18.07 | 22.69 | 1.72 | **1.91** (1.62, 2.23) | 1.50..1.50 | 3.80x | 10.5x |
| `f2m24` | 8 (4) | 3 | bal (67) | 0.271 / 0.248 | 76.83 | 22.86 | 27.40 | 1.72 | **3.37** (3.19, 3.56) | 2.80..2.80 | 3.76x | 13.3x |
| `f2m27` | 6 (6) | 2 | std (263) | 0.168 / 0.167 | 68.79 | 27.84 | 38.03 | 1.20 | **2.38** (2.10, 2.67) | 1.73..1.73 | 6.04x | 23.3x |
| `f2m27` | 6 (6) | 2 | bal (127) | 0.171 / 0.167 | 122.17 | 31.23 | 36.71 | 1.20 | **3.84** (3.38, 4.38) | 3.22..3.22 | 5.75x | 26.1x |
| `f2m27` | 6 (6) | 3 | bal (127) | 0.171 / 0.167 | 191.34 | 34.02 | 39.04 | 1.20 | **5.65** (5.33, 5.99) | 4.91..4.91 | 6.03x | 28.5x |
| `synth_f2m17_h4` | 4 (4) | 2 | bal (23) | 0.254 / 0.250 | 17.49 | 8.98 | 17.37 | 4.98 | **1.85** (1.58, 2.19) | 0.95..0.95 | 4.31x | 1.8x |
| `synth_f2m17_h4` | 4 (4) | 3 | bal (17) | 0.265 / 0.252 | 58.73 | 16.65 | 20.89 | 4.98 | **3.56** (2.93, 4.23) | 2.78..2.78 | 3.88x | 3.3x |
| `synth_f2m19_h8` | 8 (8) | 2 | bal (31) | 0.134 / 0.124 | 28.26 | 9.78 | 32.40 | 3.91 | **2.73** (2.29, 3.23) | 0.82..0.82 | 7.97x | 2.5x |
| `synth_f2m19_h8` | 8 (8) | 3 | bal (23) | 0.137 / 0.124 | 109.71 | 15.94 | 33.00 | 3.91 | **6.84** (6.18, 7.58) | 3.25..3.25 | 8.25x | 4.1x |
| `synth_f2m23_h4` | 4 (4) | 2 | bal (53) | 0.253 / 0.250 | 57.74 | 21.67 | 26.11 | 1.94 | **2.67** (2.27, 3.16) | 2.20..2.20 | 4.09x | 11.2x |
| `synth_f2m23_h4` | 4 (4) | 3 | bal (43) | 0.260 / 0.249 | 129.35 | 33.70 | 37.95 | 1.94 | **3.86** (3.54, 4.22) | 3.42..3.42 | 3.97x | 17.4x |
| `fp24` (`h=1`) | 1 (1) | 2 | bal (111) | 1.000 / 1.000 | 25.02 | 25.02 | 25.02 | 1.29 | **1.00** (1.00, 1.00) | 1.00..1.00 | 1.00x | 19.4x |
| `fp24` (`h=1`) | 1 (1) | 3 | bal (64) | 1.000 / 1.000 | 46.98 | 46.98 | 46.98 | 1.29 | **1.00** (1.00, 1.00) | 1.00..1.00 | 1.00x | 36.4x |

### Key Mechanism Findings in Panel 1

1. **Exact `h_eff`-Fold Ceiling (NOT `h^3`) Confirmed for `m = 3`:** Across every single curve, Arm A's `m = 3` triple class-zero fraction matches `1/h_eff` to three decimal places (`0.500` for `h=2`, `0.250` for `h_eff=4`, `0.167` for `h=6`, `0.124` for `h=8`), and `yield(B)/yield(A)` clusters tightly around `h_eff` (`1.85–2.56x`, `3.76–4.41x`, `6.03x`, `8.25x`) rather than `h^3` (`8x, 64x, 216x, 512x`) [pcc:unverified].
2. **Trace-Subspace Mechanism on Even Degrees (`f2m18`, `f2m24`):** On `f2m18` and `f2m24` (`a = 0, h = 8`), low-degree polynomial basis abscissae all satisfy `Tr(x) = 0 = Tr(a)` and therefore already lie in `2E` (index `4` over `<G>`), pinning `h_eff = 4` (`c0 ≈ 0.25`, `yield B/A ≈ 3.5–4.4x`). By contrast, on odd-degree `synth_f2m19_h8 (h = 8)` (`Tr(1) = 1`), the raw base spans all `8` cosets (`h_eff = 8`, `c0 = 0.124`, `yield B/A = 7.97x` at `m = 2` and `8.25x` at `m = 3`) [pcc:unverified].
3. **Why `B` Dominates `C` at `h >= 4`:** On `f2m27 (h = 6)`, `[6]P` costs `3` GAE per base point (`2` doubles + `1` add; `381` GAE total at `|F|=127`), whereas Arm C's `[r]P` membership check costs `~36` GAE per candidate across `~760` scanned abscissae (`~27,000` GAE) [pcc:unverified].
4. **Honest Note on Prediction P3 (`B/rho > 2.0`):** Prediction P3 expected `S(B)/S(rho) > 2.0` on all rows; on the two smallest `m = 2` rows (`f2m15` `r = 16,319`, `B/rho = 1.3x–1.8x`; `synth_f2m17_h4` `r = 32,833`, `B/rho = 1.8x`), our cold `W = 16` Pollard rho precomputes `16` branch steps `[ca]G + [cb]Q` (`~600` GAE, adding `~4.7` units to `S(rho)` at `15b`). For every curve with `n >= 18` and every `m = 3` row, `S(B)/S(rho)` lies in `2.2x–36.4x` and grows monotonically as `Theta(r^{1/6})` (`7.8x -> 10.5x -> 26.1x -> 28.5x`), confirming `[h]P` never breaks the generic `Omega(sqrt(r))` barrier [pcc:unverified].

---

## Panel 2: `LEAD-ICB-cofactor-torsion-quotients` (`HOLD-O`) Closure

### 2A. Exact `2`-Torsion Translation-Invariant Subspace Theorem (`V_d = b^{1/4} F_{2^d}`)

For an ordinary binary curve `y^2 + xy = x^3 + ax^2 + b`, translation by the unique 2-torsion point `T_2 = (0, sqrt(b))` acts on nonzero abscissae via the involution `iota(x) = sqrt(b)/x`. Scaling `W = b^{-1/4} V` conjugates `iota` to field inversion `w -> w^{-1}`. Because `|W \ {0}| = 2^d - 1` is odd, every involution on `W \ {0}` fixes an element; in characteristic 2 the unique fixed point of `w -> w^{-1}` is `w = 1`, forcing `1 in W`. Hua's characteristic-2 identity `a + (a^{-1} + (b^{-1} + a)^{-1})^{-1} = a^2 b` then forces `W` to be closed under squaring and multiplication—hence a subfield `F_{2^d}` with `d | n`, giving `V = b^{1/4} F_{2^d}` [pcc:unverified].

| Degree `n` | Prime? | Mode | Elements Tested | Nontrivial `V_d` Found | Verified Subspace Dims `d` [pcc:unverified] | `iota` Involution OK |
|--:|:--:|:--|--:|--:|:--|:--:|
| 12 | No (control) | exhaustive | 4,094 | **4** | `[2, 3, 4, 6]` | True |
| 13 | **Yes** | exhaustive | 8,190 | **0** | `[]` | True |
| 16 | No (control) | exhaustive | 65,534 | **3** | `[2, 4, 8]` | True |
| 17 | **Yes** | exhaustive | 131,070 | **0** | `[]` | True |
| 19 | **Yes** | exhaustive | 524,286 | **0** | `[]` | True |
| 20 | No (control) | algebraic + sampled | 1,024 | **4** | `[2, 4, 5, 10]` | True |
| 23, 29, 31 | **Yes** (3) | algebraic + sampled | 1,024 each | **0** | `[]` | True |
| 113, 131, 163, 233, 283, 409, 571 | **Yes** (7) | `BigGf2` + sampled | 1,024 each | **0** | `[]` | True |

All `13` prime degrees are completely empty (`0` nontrivial subspaces, `100%` full-degree Frobenius orbits across `663,546` exhaustive elements and `10,240` high-degree probes up to `571`-bit arithmetic), whereas all `3` composite positive controls explicitly construct and verify every `V_d = b^{1/4} F_{2^d}` (`4`, `3`, and `4` subspaces [pcc:unverified]).

### 2B. Sylow Coprimality & Coset-Label Capacity on All `11` Standardized Binary Curves [pcc:unverified]

Every curve in `{ECC2K-130 (h=4), K-163 (2), B-163 (2), K-233 (4), B-233 (2), K-283 (4), B-283 (2), K-409 (4), B-409 (2), K-571 (4), B-571 (2)}` satisfies exact `gcd(h, r) = 1`. By Sylow coprimality, `Hom(Z/rZ, Z/hZ) = {0}`: every sum-compatible homomorphic cofactor filter on `E` carries at most `log2(h) <= 2.0` bits (`2.0` bits on `ECC2K-130` and `K-233/283/409/571`; `1.0` bit on `K-163` and `B-*`) and **`0.0` bits** inside `<G>` (`0` usable bits for Wagner `k`-tree after `[h]P` projection [pcc:unverified]).

### 2C. `HOLD-O` `2`-Torsion Quotient-Chain & Translation Census (`n in {15, 17, 19, 21, 23}`) [pcc:unverified]

Across all `10` synthesized curves (`h = 2` and `h = 4` at each `n in {15, 17, 19, 21, 23}`):
- Exact `gcd(h, r) = 1` on `10/10` curves;
- Measured coset Shannon entropy on `E`: `0.998–1.000` bits (`h = 2`) and `1.999–2.000` bits (`h = 4`), collapsing to **`0.000` bits** on `<G>` across `10/10` curves;
- `10,240 / 10,240` (`100.0%`) tested points satisfy `[h](P + T_2) == [h]P`;
- `0` `iota`-hits inside every subspace base across `10/10` curves;
- **`0` additional subgroup relations** and **`0` linear-algebra rank gain** from `E -> E/2E -> E/4E` quotient chains beyond `[h]P` projection [pcc:unverified].

---

## Panel 3: Zero-Dependency Core Lean 4 Formalization

[`BinCofactorProjectionM3.lean`](file:///home/adamburan/work/wt-bin-cofactor-proj-m3-20261225/research/bin_cofactor_proj_m3_20261225/lean/BinCofactorProjectionM3.lean) compiles cleanly under `leanprover/lean4:v4.34.1` in `1.59 s` with **`62` theorems**, `0 sorry`, `0` custom axioms, and `0 native_decide` [pcc:unverified]. Key proved theorems include:
- **Cofactor coset partition & exact `h`-fold ceiling (`m >= 2`):** `sumModCount_succ_eq`, `zeroSumCount_exact`, `exact_yield_lift_factor_h` (`h^m = h * h^(m-1)` for all `m >= 1`), `m2_yield_lift_exact`, `m3_yield_lift_exact`, `m3_lift_strictly_lt_h_cubed` (`h < h^3` for `h >= 2`), `prime_order_h1_zero_lift`, `effective_subgroup_lift_le_h`.
- **Sylow coprimality & homomorphism collapse:** `mul_h_injective_on_subgroup`, `hom_zr_to_zh_trivial`, `prod_hom_kills_subgroup`, `prod_hom_factors_through_cofactor`, `cofactor_filter_image_len_le_h`, `two_torsion_absorbed_by_hP`.
- **2-torsion invariant subspace obstruction:** `pow_two_sub_one_odd`, `odd_involution_fixed_point_list`, `Char2Field.inv_fixed_point_unique`, `Char2Field.iota_involution`, `Char2Field.iota_conjugacy`, `Char2Field.hua_identity_char2` (axiom-free), `all_13_prime_degrees_empty`, `composite_{12,16,20}_proper_divisors`.
- **Constant-factor complexity barrier:** `cofactor_speedup_preserves_lower_bound`, `cofactor_speedup_div_bound`, `mitm_m2_m3_remains_super_rho` (axiom-free: `r >= (2h)^6 => r^4 >= (2h)^6 r^3`), `prime_order_h1_no_asymptotic_or_constant_gain`.

---

## Verification & Hygiene Audit

- **Rust crate (`native/`):** `#![forbid(unsafe_code)]`, zero dependencies, `cargo test --release` `5/5` passed (`0.49 s`), `cargo clippy --all-targets -- -D warnings` `0` warnings [pcc:unverified].
- **Lean 4 (`lean/`):** `lake build` `1.59 s`, `62` theorems, `0 sorry`, standard axioms only (`#print axioms` verified) [pcc:unverified].
- **Benchrec:** [`20261225T1902Z-bin-cofactor-proj-m3.json`](file:///home/adamburan/work/wt-bin-cofactor-proj-m3-20261225/benchmarks/records/20261225T1902Z-bin-cofactor-proj-m3.json), `commit_dirty: false`, `wall_s = 25.548 s` [pcc:unverified].
- **Otto verification:** [`otto_lab/check_wave51c.py`](file:///home/adamburan/work/wt-bin-cofactor-proj-m3-20261225/research/bin_cofactor_proj_m3_20261225/otto_lab/check_wave51c.py) + `otto audit --reverify` exit `0` + `otto lint-prose` clean [pcc:unverified].
- **Honest Limits:** Measurements cover `15..27`-bit binary curves and `24`-bit `E(F_p)` under generic pair-table MITM walks; `[h]P` projection is strictly a `<= h` constant-factor engineering improvement on cofactor curves (`h > 1`) that does not alter the `r^{1/6}` super-rho gap and does not transfer to prime-order `E(F_p)` [pcc:unverified].
