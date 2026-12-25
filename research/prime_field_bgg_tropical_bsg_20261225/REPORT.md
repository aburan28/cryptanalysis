# Prime-Field `E(F_p)` Structural Probe: Rectangular BGG / Tate-Resolution Exterior Kernel (`IDEA-152`), Tropical / BKK Mixed Volume of `S_3, S_4`, and BSG Additive-Energy Audit (`PRIME-BGG-TROPICAL-BSG-20261225`)

- **Verdict**: `CLOSED_OBSTRUCTED` (`falsifier_triggered = false`; zero sub-rho collapse across all three mechanisms; all three positive controls separate cleanly) `[pcc:unverified]`
- **Scope**: Public synthetic prime-order `E(F_p)` curves (with minimal-cofactor prime-subgroup `j = 1728` curves in Panel 1 since `y^2 = x^3 + ax` always contains 2-torsion `(0, 0)` and hence even order `2 | |E(F_p)|`). Zero secret keys, zero private curves, zero `PCC-*` claims minted.
- **Reproducibility**: Implementation commit `e7b3e1caed` (`commit_dirty: false`), clean-tree `benchrec` wall time `41.218 s` (`< 45 s`, internal runtime `41.201 s`), Otto audit `accept`, and `52` zero-sorry theorems in [`lean/BggTropicalBsgEnergy.lean`](lean/BggTropicalBsgEnergy.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies) `[pcc:unverified]`.

![PRIME-BGG-TROPICAL-BSG-20261225 Summary](REPORT.svg)

## 1. Executive Summary

We audited three untouched algebraic-geometric and additive-combinatorics mechanisms on prime-field elliptic curves `E(F_p)`:

1. **Panel 1 — Rectangular BGG / Tate-Resolution Exterior Kernel (`IDEA-152`, exact `F_p` linear algebra)**: Across `32` elliptic curves spanning `10..18` bits (`8` `j = 0`, `8` `j = 1728`, `16` `generic j`), all `6,848 / 6,848` (`100.0%`) constructed exterior differential compositions satisfy exact chain-complex annihilation `d_{k+1, j-1} o d_{k, j} = 0` over `F_p` `[pcc:unverified]`. Every `E(F_p)` Semaev ideal (`s3_hypersurface`, `s3_fb_ci`, `s4_sym_hypersurface`, `s4_sym_ci`, and `s4_raw_fb_ci`) reproduces the exact Castelnuovo–Mumford regularity (`3`, `5`, `3`, `4`, `13`) and full graded Betti table of its matched `generic_null` (`0 / 32` regularity drops; `32 / 32` exact Betti matches), whereas the positive control `planted_reducible_ctrl` (shared common linear factor `L` of identical generator degrees) drops regularity by `1` (`5 -> 4` and `4 -> 3`) on `32 / 32` (`100%`) curves `[pcc:unverified]`.
2. **Panel 2 — Tropical Hypersurface / BKK Exact Mixed Volume & `msolve 0.11.0` Monomial-Order Audit**: Exact `i128` 3D/4D Beneath–Beyond convex hulls, Cayley-trick regular-subdivision mixed cells, and Minkowski inclusion–exclusion agree on `27 / 27` (`100%`) cells across `p in {307, 1009, 4099}`, `|B| in {4, 6, 8}`, and `j in {0, 1728, generic}` `[pcc:unverified]`. While the sparse degree-`8` toric positive control collapses `64.0x` (`MV = 8` vs dense Bézout `512`, confirmed by `8` exact `msolve 0.11.0` torus roots), prime-field Semaev systems exhibit only constant-factor `MV / Bezout` ratios (`0.500` for raw `S_3`, `0.333` for raw `S_4`, `0.389..0.500` for symmetric `S_3_sym`), preserving `Theta(|B|^m)` root counts and `O(|B|^m)` F4 scaling across all tested monomial orders with `27 / 27` (`100%`) overdetermined solution-set parity `[pcc:unverified]`.
3. **Panel 3 — Additive-Combinatorics Elliptic Additive Energy `E_+(A)` & BSG Approximate-Subgroup Audit**: Across `48` strictly prime-order `E(F_p)` curves (`12..20` bits), all `48 / 48` `F_p`-rational Vélu `3`-isogenies certify exact group homomorphisms and all `48 / 48` matched `W = 16` cycle-free Brent Pollard rho solves recover verified discrete logs with mean cost `S = 2.0677` (`min 0.3566`, `max 6.1054`) `[pcc:unverified]`. Every coordinate-defined factor base (`interval_x`, `arith_prog_x`, `qr_subgroup_x`, `small_y`, `velu_isogeny_image`) exhibits maximal doubling (`K / (B/2) = 1.021..1.023` at `B ~ N^{1/3}` and birthday-saturated `0.792..0.793` at `B ~ N^{1/2}`, matching `random_subset_null` to `3` decimals) and random-null excess additive energy (`max |Z| = 1.704 < 2.5`) `[pcc:unverified]`. By contrast, the positive control `planted_group_ap` matches the exact closed forms `|A +_E A| = 2B - 1` (`max K = 1.999 < 2.0`) and `3 E_+(A) = 2 B^3 + B` on `96 / 96` cells, separating from `random_subset_null` by `2,322.3x` at `B ~ N^{1/3}` and `251.3x` at `B ~ N^{1/2}` (`min` single-cell separation `39.1x` at `12b, B = sqrt(N)`, matching the closed-form ceiling `2N / (3B) = 42.7x`) `[pcc:unverified]`.
4. **Panel 4 — Zero-Dependency Core Lean 4 Formalization**: [`lean/BggTropicalBsgEnergy.lean`](lean/BggTropicalBsgEnergy.lean) kernel-checks `52` theorems (`0 sorry`, standard axioms only) establishing exterior wedge anticommutativity, exact BGG chain-complex annihilation `d^2 = 0` over `Int` and `mod p`, complete-intersection regularity and reducible syzygy drops, BKK constant-factor bounds, constructive Cauchy–Schwarz `|A|^4 <= |A + A| E_+(A)` over `Nat`, the trivial-diagonal lower bound `2 B^2 - B <= E_+(A)`, exact AP doubling and energy, and random-null birthday/BSG collision obstructions `[pcc:unverified]`.

## 2. Panel 1 — Rectangular BGG / Tate-Resolution Exterior Kernel (`IDEA-152`)

Exact resultant expansion confirms that affine `S_3(x_1, x_2, x_3)` has degree `2` per variable and total degree `4` (`13` / `9` / `10` terms for `generic` / `j = 0` / `j = 1728`), whereas affine `S_4(x_1, x_2, x_3, x_4) = Res_z(S_3(x_1,x_2,z), S_3(x_3,x_4,z))` has degree `4` per variable and total degree `12` (`439` / `191` / `225` terms) with unweighted degree `4` (`43` / `18` / `20` terms) in elementary symmetric variables `(e_1, e_2, e_3, e_4)` `[pcc:unverified]`.

| Ideal Family | Ring Vars `N` | Generator Degrees | Curves Tested | Observed `reg(S/I)` | Matched `generic_null` `reg` | Exact Betti Match | Regularity Drop |
|---|---:|---|---:|---:|---:|---:|---:|
| `s3_hypersurface` | 4 | `(4)` | 32 | 3 | 3 | 32 / 32 `[pcc:unverified]` | 0 / 32 `[pcc:unverified]` |
| `s3_fb_ci` | 4 | `(4, 2, 2)` | 32 | 5 | 5 | 32 / 32 `[pcc:unverified]` | 0 / 32 `[pcc:unverified]` |
| `s4_sym_hypersurface` | 5 | `(4)` | 32 | 3 | 3 | 32 / 32 `[pcc:unverified]` | 0 / 32 `[pcc:unverified]` |
| `s4_sym_ci` | 5 | `(4, 2)` | 32 | 4 | 4 | 32 / 32 `[pcc:unverified]` | 0 / 32 `[pcc:unverified]` |
| `s4_raw_fb_ci` | 4 | `(12, 2, 2)` | 32 | 13 | 13 | 32 / 32 `[pcc:unverified]` | 0 / 32 `[pcc:unverified]` |
| `planted_reducible_ctrl` (`S_3` degs) | 4 | `(4, 2, 2)` | 32 | **4** | 5 | — (early `H_{3,2}`) | **32 / 32** (`-1`) `[pcc:unverified]` |
| `planted_reducible_ctrl` (`S_4` degs) | 5 | `(4, 2)` | 32 | **3** | 4 | — (early `H_{3,2}`) | **32 / 32** (`-1`) `[pcc:unverified]` |

Exact chain-complex verification passed on `6,848 / 6,848` (`100.0%`) differential products across all `32` curves (`8` `j = 0`, `8` `j = 1728`, `16` `generic`) `[pcc:unverified]`. Thus the BGG / Tate-resolution exterior kernel reveals zero hidden low-regularity syzygy collapse on `E(F_p)` (`IDEA-152` closed obstructed).

## 3. Panel 2 — Tropical / BKK Exact Mixed Volume & `msolve 0.11.0` Audit

### Newton Polytope Geometry (`p = 1009`, identical across all primes `p > 3`)

| Newton Polytope | `j`-Class | Dim | Support | Hull Vertices | Total Deg | Normalized Vol `d! * vol` | Dense Simplex Vol `d^n` | Vol Ratio `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `NP(S3_raw)` | `generic` / `j0` / `j1728` | 3 | 13 / 9 / 10 | 7 / 6 / 4 | 4 | 28 / 27 / 16 | 64 | `0.4375` / `0.4219` / `0.2500` |
| `NP(S3_sym)` | `generic` / `j0` / `j1728` | 3 | 5 / 3 / 4 | 4 / 3 / 4 | 2 | 2 / 0 / 0 | 8 | `0.2500` / `0.0000` / `0.0000` |
| `NP(S4_raw)` | `generic` / `j0` / `j1728` | 4 | 439 / 191 / 225 | 24 / 20 / 8 | 12 | 5423 / 5391 / 4096 | 20736 | `0.2615` / `0.2600` / `0.1975` |
| `NP(S4_sym)` | `generic` / `j0` / `j1728` | 4 | 43 / 18 / 20 | 11 / 9 / 6 | 4 | 203 / 153 / 128 | 256 | `0.7930` / `0.5977` / `0.5000` |

### Exact BKK Mixed Volume, Cayley Cells, and `msolve 0.11.0` F4 Scaling (`p = 1009`, identical across `p in {307, 1009, 4099}` and `j in {0, 1728, generic}`)

| System | `|B|` | Dense Bézout | Exact BKK `MV` | `MV / Bezout` `[pcc:unverified]` | `msolve` Roots | `d_solv` (ord 1 / ord 2) | Peak F4 Cells (ord 1 / ord 2) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `toric_sparse_ctrl` (deg 8) | — | 512 | **8** | **0.0156** (`64.0x`) | **8** | — | — |
| Raw `S_3` + `f_B(x_1), f_B(x_2)` | 4 | 64 | 32 | `0.500` | 28 (`2B^2-B`) | 9 / 9 | 4,187 / 3,243 |
| Raw `S_3` + `f_B(x_1), f_B(x_2)` | 6 | 144 | 72 | `0.500` | 66 (`2B^2-B`) | 12 / 12 | 28,560 / 15,312 |
| Raw `S_3` + `f_B(x_1), f_B(x_2)` | 8 | 256 | 128 | `0.500` | 120 (`2B^2-B`) | 15 / 15 | 133,419 / 54,418 |
| Sym `S_3` + `c_1, c_2` | 4 | 8 | 4 | `0.500` | 4 | 4 / 4 | 96 / 96 |
| Sym `S_3` + `c_1, c_2` | 6 | 32 | 13 | `0.406` | 13 | 7 / 7 | 1,050 / 620 |
| Sym `S_3` + `c_1, c_2` | 8 | 72 | 28 | `0.389` | 28 | 9 / 9 | 1,995 / 2,065 |
| Raw `S_4` + `f_B(x_1..x_3)` | 4 / 6 / 8 | 768 / 2,592 / 6,144 | 256 / 864 / 2,048 | `0.333` | — | — | — |

Cayley-trick mixed cells and Minkowski inclusion–exclusion agreed on `27 / 27` cells, and overdetermined `msolve 0.11.0` solves matched exhaustive `B^3` (raw `S_4`) and distinct-triple `C(|B|, 3)` (symmetric `S_3`) ground truth on `27 / 27` cells `[pcc:unverified]`. Special-$j$ sparsity shrinks the Newton polytope of `S_3` (`28 -> 16`) and `S_4` (`5423 -> 4096`) by at most a small constant factor while leaving `MV` of the factor-base systems invariant (`2 |B|^2` and `4 |B|^3`), and variable permutations leave `d_solv` invariant while shifting matrix cells by at most `~2.4x` constant factor — never below `Theta(|B|^m)` or Pollard rho `O(sqrt(p))`.

## 4. Panel 3 — Elliptic Additive Energy `E_+(A)` & BSG Approximate-Subgroup Audit

Across `48` strictly prime-order curves (`10` each at `12, 14, 16, 18` bits, `8` at `20` bits), every `F_p`-rational Vélu `3`-isogeny certified exact homomorphic evaluation (`48 / 48`) and every matched `W = 16` Pollard rho solve verified `[k] G = Q` (`48 / 48`, mean `S = 2.0677`) `[pcc:unverified]`.

| Regime | Factor-Base Family | Mean `K / (B/2)` `[pcc:unverified]` | Mean Doubling `K` | Mean Excess Ratio `(E_+ - (2B^2-B)) / (B^4/N)` | Aggregate `Z` vs Null `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|
| `B ~ N^{1/3}` | `interval_x` | `1.0225` | 24.35 | `0.879` | `-0.078` |
| `B ~ N^{1/3}` | `arith_prog_x` | `1.0221` | 24.35 | `0.927` | `+0.555` |
| `B ~ N^{1/3}` | `qr_subgroup_x` | `1.0213` | 24.34 | `1.018` | `+1.700` |
| `B ~ N^{1/3}` | `small_y` | `1.0222` | 24.35 | `0.912` | `-0.010` |
| `B ~ N^{1/3}` | `velu_isogeny_image` | `1.0229` | 24.36 | `0.877` | `-0.223` |
| `B ~ N^{1/3}` | `random_subset_null` | `1.0230` | 24.36 | `0.844` | `-0.787` |
| `B ~ N^{1/3}` | **`planted_group_ap` (ctrl)** | **`0.1187`** | **`1.97`** | **`1,959.290`** (`2,322x`) | **`+40,680.5`** |
| `B ~ N^{1/2}` | `interval_x` | `0.7926` | 146.61 | `0.978` | `+1.704` |
| `B ~ N^{1/2}` | `arith_prog_x` | `0.7923` | 146.67 | `0.979` | `-0.157` |
| `B ~ N^{1/2}` | `qr_subgroup_x` | `0.7933` | 146.67 | `0.974` | `+0.200` |
| `B ~ N^{1/2}` | `small_y` | `0.7928` | 146.65 | `0.978` | `+1.421` |
| `B ~ N^{1/2}` | `velu_isogeny_image` | `0.7927` | 146.66 | `0.979` | `+1.014` |
| `B ~ N^{1/2}` | `random_subset_null` | `0.7933` | 146.69 | `0.975` | `-0.332` |
| `B ~ N^{1/2}` | **`planted_group_ap` (ctrl)** | **`0.0246`** | **`1.99`** | **`244.995`** (`251x`) | **`+379,053.8`** |

At `B ~ N^{1/2}`, `K / (B/2) = 0.793` matches the exact birthday-saturation occupancy constant `2(1 - exp(-1/2)) = 0.787` on every coordinate-defined factor base. All `5` coordinate-defined families lie within `|Z| <= 1.704 < 2.5` of `random_subset_null`, decisively ruling out Balog–Szemerédi–Gowers approximate-subgroup compression on coordinate-defined subsets of `E(F_p)`.

## 5. Panel 4 — Core Lean 4 Formalization

[`lean/BggTropicalBsgEnergy.lean`](lean/BggTropicalBsgEnergy.lean) builds cleanly under `leanprover/lean4:v4.34.1` with zero dependencies, `0 sorry`, standard axioms only, and `52` verified theorems `[pcc:unverified]`:
- **BGG & Exterior Algebra (`16` theorems)**: `wedge2Coeff_self_zero`, `wedge2Coeff_anticomm`, `wedge11_anticomm`, `bgg_d1_comp_d2_zero`, `bgg_d2_comp_d3_pure_zero`, `bgg_d1_comp_d2_mod_p_zero`, `bgg_d2_comp_d3_mod_p_zero`, `ciReg_s3_fb_ci`, `ciReg_s4_raw_fb_ci`, `reducible_syzygy_degree_drop`, `reducible_regularity_strict_drop`, and helpers.
- **Tropical / BKK Bounds (`10` theorems)**: `s3_bkk_mv_half_bezout`, `s3_affine_roots_formula`, `s3_affine_roots_le_bkk_mv`, `s4_bkk_mv_third_bezout`, `toric_ctrl_exact_64x`, `toric_ctrl_exceeds_10x`, `bkk_const_factor_preserves_scaling`, `m2_coverage_barrier`.
- **Additive Energy & BSG Obstruction (`26` theorems)**: `cauchy_schwarz_nat`, `additive_energy_cauchy_schwarz`, `doubling_forces_cubic_energy`, `trivial_diagonal_energy_lower_bound`, `apHist_length_exact`, `apHist_doubling_lt_two`, `apHist_sum_exact`, `apHist_energy_exact`, `random_null_pair_sum_work_birthday`, `random_null_energy_collision_implies_sqrt_work`, `random_null_direct_collision_sqrt_N`, and `random_null_bsg_obstruction`.

## 6. Limitations & Artifacts

- Synthetic toy primes (`10..20` bits) suffice to falsify structural regularity drops, BKK mixed-volume scaling, and BSG additive-energy bias because all three are algebraic/combinatorial invariants; asymptotic extrapolation to cryptographic sizes (`256` bits) rests on the proved Lean 4 obstructions plus exact finite-field scaling `[pcc:unverified]`.
- Raw measurements: [`results/measurements.json`](results/measurements.json); Otto ledger: [`otto_lab/ledger.jsonl`](otto_lab/ledger.jsonl); Lean proofs: [`lean/BggTropicalBsgEnergy.lean`](lean/BggTropicalBsgEnergy.lean); frozen seeds: [`SEEDS.json`](SEEDS.json).
