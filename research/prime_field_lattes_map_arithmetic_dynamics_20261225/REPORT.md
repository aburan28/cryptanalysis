# Wave 82A Report: Arithmetic Dynamics of Elliptic Lattès Rational Maps (`f_2(x)` & `f_3(x)` on `P^1(F_p)`) (`PRIME-LATTES-MAP-ARITHMETIC-DYNAMICS-ORBIT-20261225`)

- **Study ID:** `PRIME-LATTES-MAP-ARITHMETIC-DYNAMICS-ORBIT-20261225` (`EXP-PLAD-001`)
- **Bench Record:** `20261226T0857Z-prime-lattes-map-arithmetic-dynamics` (`commit_dirty: false`, `wall_s: 1.322 s`, `commit: 483ef6bec2`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-lattes-map-arithmetic-dynamics/results.json` (`36,536 B`, SHA-256 `c91a48f2a0a00bc12623b0c720745d1d9964615ca6f7a63a045cd10f65a52862`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated directly from `results.json` via `render_visuals.py`, `< 64 KiB` each)
- **Lean 4 Formalization:** `lean/LattesMapArithmeticDynamics.lean` (`leanprover/lean4:v4.34.1`, `98` constructive theorems, `0 sorry`, standard axioms only, `lake build` `2.333 s`) [pcc:unverified]
- **Verdict:** **Negative cold-ECDLP obstruction verdict** — exact Lattès rational maps `f_2` (deg `4`) and `f_3` (deg `9`) yield a sharp functional-graph diagnostic separating prime-order `E(F_p)` (`0.0%` tail, uniform cycle length `L_2`) from even-order `2`-Sylow preperiodic trees (`e`-depth binary trees) and random degree-`4` maps (`154.5 sigma` at `14b`, `422.4 sigma` pooled), and recover planted on-orbit targets `Q = [+-2^t]G` up to `4,443.4x` faster than Pollard rho, but provide **zero cold prime-order ECDLP advantage** (zero collisions under pure `f_2`, exact `0`-branching `2`-adic preimage collapse, disjoint orbit partition `(N-1)/2 = num_orbits * L_2` collapsing cold hit probability to `2*L_2/(N-1)`, zero orbital bit leakage with `AUC in [0.492, 0.508]`, and `1.755x` field-multiplication overhead when mixed into `W = 16` `<-1>`-Pollard rho) [pcc:unverified].

---

## Executive Summary

1. **Panel 1 — Exact `f_2(x)` & `f_3(x)` Functional-Graph Signature (`10b..14b` Exhaustive Graphs):**
   - Exact algebraic parity holds on **`24,000/24,000` (`100.0%`)** random points for `f_2(x(P)) == x([2]P)` and **`24,000/24,000` (`100.0%`)** random points for `f_3(x(P)) == x([3]P)` (`0` mismatches) [pcc:unverified].
   - On all **`20/20`** prime-order curves `E(F_p)` (`10b..14b`), `f_2` is a **`100.0%` pure bijection (`0` tail nodes, `0` merges, `max_tail = 0`)** on `X(E)`, on its odd-order quadratic twist `X(E')` (forced odd by `#E + #E' = 2(p + 1)`), and on all of `P^1(F_p)`, with `100.0%` of non-identity points on `X(E)` having uniform cycle length `L_2 = ord_{(Z/NZ)^*/{+-1}}(2)` (and `L_3` under `f_3`) [pcc:unverified].
   - On all **`20/20`** matched same-prime even-order curves & even-order quadratic twists `(E_even(F_p), E'_even(F_p))` with cyclic `2`-Sylow subgroup (`v_2(#E_even) in [2, 4]`), `f_2` produces exact `e`-depth and `e'`-depth binary preperiodic trees (`max_tail == v_2(#E_even)` and `max_tail_twist == v_2(#E'_even)` on `20/20` pairs, `78.2%..89.1%` tail fraction) [pcc:unverified].
   - Across **`80`** matched random degree-`4` rational maps `g(x) = P_4(x) / Q_3(x)`, mean tail fraction reaches **`97.28%`** overall and **`98.92% +/- 0.64%`** at `14b` (Flajolet–Odlyzko mean ratio **`0.936`**), separating from prime-order Lattès `f_2` (`0.0%`) by **`154.53 sigma`** at `14b` and **`422.44 sigma`** pooled [pcc:unverified].
2. **Panel 2 — Planted On-Orbit & Small-`ord_N(2)` Controls vs Disjoint-Cycle Partition Trap (`12b..20b` + `24b/31b` Showcase):**
   - On `8` small-`L_2` prime-order curves (`12b..20b`, `L_2 in [13, 33]`), `2` showcase curves (`24b` `N = 15,790,321, L_2 = 28`; `31b` Mersenne `M_31 = 2^31 - 1, L_2 = 31`), and `8` generic curves (`12b..20b`), exact orbit partitioning `(N - 1) / 2 == num_orbits * L_2` holds on **`18/18`** curves [pcc:unverified].
   - On **`136/136` (`100.0%`)** planted on-orbit targets `Q = [+-2^t]G`, `x`-only Lattès recovery verifies `[k_rec]G == Q` in `O(L_2)` steps (vs **`136/136`** verified `W = 16` cycle-free `<-1>`-Pollard rho), achieving **`91.80x`** speedup at `19b` (`M_19`), **`94.06x`** at `20b`, **`253.71x`** at `24b`, and **`4,443.36x`** at `31b` (`M_31`) [pcc:unverified].
   - Across **`16,384`** cold random targets on the `8` small-`L_2` curves, empirical on-orbit hits equal **`32 / 16,384`** vs exact theoretical expectation **`29.95`** (`sum 2*L_2/(N - 1)`, `0/2,048` hits at `17b..20b`), confirming the disjoint-orbit partition trap [pcc:unverified].
   - Across **`32,768`** cold random targets (`16,384` small-`L_2` + `16,384` generic, `40` pooled observable-label cells), Lattès orbit observables (`x(f_2^t(Q))`, `f_2^t(x) & 1`, `Legendre(f_2^t(x))` vs `LSB(k_c)`, `MSB(k_c)`, `LSB(k)`, `MSB(k)`) stay in **`AUC in [0.4921, 0.5079]`**, **`MI_bc <= 0.00013` bits**, and **`max |Z| = 1.98 < 2.0`**, whereas the calibrated `F_p^*` Legendre positive control fires at **`AUC = 1.0000`, `MI_bc = 1.0000` bits, `Z = 128.0 sigma`** [pcc:unverified].
3. **Panel 3 — Core Cold `12b..18b` Audit (Pure Non-Collision, `2`-Adic Arboreal Collapse, & Lattès-Mixed Pollard Walk):**
   - Pure `f_2` iteration across **`448`** cold trajectories (`166,400` total steps) produces **`0` collisions** and **`0/448` (`0.0%`)** cold ECDLP solves [pcc:unverified].
   - Exact Cantor–Zassenhaus quartic preimage inversion `N_2(u) - x * D_2(u) = 0` over depths `t = 1..16` across `14` prime-order curves (`1,792` inversions) finds **`1,792/1,792` (`100.0%`)** unique `F_p`-rational roots (`0` branching, `1,792/1,792` exact match to `x([2^{-t} mod N]Q)`), contrasted against **`96/96` (`100.0%`) `2`-way binary branching** on matched even-order curves [pcc:unverified].
   - Across **`14`** prime-order curves (`12b..18b`, `448` cold targets per solver = **`1,344/1,344` (`100.0%`)** verified `[k_rec]G == Q` in `1,360 B` `O(1)` RAM), `standard_rho_w16` (`alpha_gops = 0.5094 +/- 0.0239`), `lattes_mixed_rho_w16` (`alpha_gops = 0.5002 +/- 0.0218`), and `tangent_mixed_rho_w16` (`alpha_gops = 0.5333 +/- 0.0214`) share identical `~0.50` scaling, while `lattes_mixed_rho_w16` pays **`1.107x`** more `gops` and **`1.755x`** more `fmul+fsqr` (and `tangent_mixed_rho_w16` pays **`1.074x`** `gops` and **`1.163x`** `fmul+fsqr`) vs `standard_rho_w16` [pcc:unverified].
4. **Panel 4 — Zero-Dependency Lean 4 Formalization (`98` Theorems, `0 sorry`):**
   - [`lean/LattesMapArithmeticDynamics.lean`](lean/LattesMapArithmeticDynamics.lean) compiles in **`2.333 s`** under `leanprover/lean4:v4.34.1` with **`98` constructive theorems**, `0 sorry`, zero external dependencies, and standard axioms only [pcc:unverified].

---

## 1. Panel 1: Exact Lattès `f_2` & `f_3` Functional-Graph Signature (`10b..14b`)

All values tagged `[pcc:unverified]`:

| `b` | Prime Curves | `f_2`/`f_3` Parity | Prime `E` & Twist `E'` Tail | Prime Uniform `L_2`/`L_3` | Matched `E_even` `v_2(#E_even)` | `E_even` Tail Frac (Exact Trees) | Rand Deg-`4` Tail Frac (`4x/p`) | Rand Deg-`4` FO Ratio `mu/sqrt(pi p/8)` |
|---:|---:|:---:|:---:|:---:|:---:|---:|---:|---:|
| 10 | 4 | 4,800/4,800 | `0.0%` (`0` tail) | 4/4 | `[2, 3]` | `84.52%` (4/4) | `95.24%` | `1.127` |
| 11 | 4 | 4,800/4,800 | `0.0%` (`0` tail) | 4/4 | `[2, 3]` | `78.19%` (4/4) | `96.40%` | `0.891` |
| 12 | 4 | 4,800/4,800 | `0.0%` (`0` tail) | 4/4 | `[2, 4]` | `82.84%` (4/4) | `97.47%` | `0.881` |
| 13 | 4 | 4,800/4,800 | `0.0%` (`0` tail) | 4/4 | `[2, 4]` | `82.83%` (4/4) | `98.37%` | `0.868` |
| 14 | 4 | 4,800/4,800 | `0.0%` (`0` tail) | 4/4 | `[3, 4]` | `89.07%` (4/4) | `98.92%` | `0.914` |
| **Total** | **20** | **24,000/24,000** | **`0.0%` (20/20)** | **20/20** | **`[2, 4]`** | **20/20 exact `e` & `e'`** | **`97.28%` (`154.5 sigma` at `14b`)** | **`0.936`** |

- **Quadratic-Twist Parity Note:** For every prime-order curve `E(F_p)` (`#E = N` odd prime), `#E(F_p) + #E'(F_p) = 2(p + 1)` forces `#E'(F_p)` to also be odd (`0` rational `2`-torsion points), so `f_2` is a `100.0%` pure bijection on all of `P^1(F_p) = X(E) U X(E') U {inf}` (`0` tail nodes, `0` merges on `20/20` curves). Even-order preperiodic trees appear on matched same-prime even-order pairs `(E_even(F_p), E'_even(F_p))`, where both `X(E_even)` and `X(E'_even)` exhibit exact `e`-depth and `e'`-depth binary trees (`20/20` exact match) [pcc:unverified].

---

## 2. Panel 2: Planted On-Orbit & Small-`ord_N(2)` Controls vs Disjoint-Orbit Partition Trap

### 2.1 Small-`ord_N(2)` Curves (`12b..20b`) & High-Bit Showcase (`24b`, `31b`)

All values tagged `[pcc:unverified]`:

| `b` | Prime Order `N` | Field Prime `p` | `L_2` | Disjoint Orbits `(N-1)/(2 L_2)` | Planted `f_2` Mean `gops` | Matched `W=16` Rho `gops` | Planted Ratio `[pcc:unverified]` | Cold Hits (`n=2,048`) | Theory Hit `2*L_2/(N-1)` | Hit `Z` |
|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|---:|
| 12 | 2,731 | 2,729 | 13 | 105 | 6.2 | 66.2 | `10.59x` | 20 | `0.00952` | `+0.11` |
| 13 | 8,191 | 8,179 | 13 | 315 | 6.2 | 124.1 | `20.05x` | 7 | `0.00317` | `+0.20` |
| 16 | 43,691 | 43,753 | 17 | 1,285 | 8.2 | 361.2 | `43.78x` | 4 | `0.00078` | `+1.91` |
| 17 | 65,537 | 65,479 | 16 | 2,048 | 7.2 | 442.2 | `61.00x` | 1 | `0.00049` | `+0.00` |
| 17 | 131,071 | 131,149 | 17 | 3,855 | 7.8 | 575.1 | `74.21x` | 0 | `0.00026` | `-0.73` |
| 18 | 174,763 | 174,877 | 19 | 4,599 | 13.2 | 539.0 | `40.68x` | 0 | `0.00022` | `-0.67` |
| 19 | 524,287 | 524,257 | 19 | 13,797 | 8.6 | 791.8 | **`91.80x`** | 0 | `0.00007` | `-0.39` |
| 20 | 599,479 | 599,513 | 33 | 9,083 | 14.3 | 1,346.2 | **`94.06x`** | 0 | `0.00011` | `-0.47` |
| 24 | 15,790,321 | 15,789,559 | 28 | 281,970 | 18.2 | 4,630.2 | **`253.71x`** | — | `3.55e-06` | — |
| 31 | 2,147,483,647 | 2,147,486,527 | 31 | 34,636,833 | 15.2 | 67,761.2 | **`4,443.36x`** | — | `2.89e-08` | — |

- All `136/136` planted on-orbit solves and `136/136` matched `W = 16` cycle-free `<-1>`-rho solves verified `[k_rec]G == Q` (`100.0%`). All `18/18` curves (including `8` generic `12b..20b` curves) satisfied `(N - 1) / 2 == num_orbits * L_2` exactly [pcc:unverified].

### 2.2 Cold-Target Orbital Observables (`32,768` Targets, `40` Pooled Cells)

All values tagged `[pcc:unverified]`:

| Arm / Positive Control | Sample Size `n` | Cells | ROC-AUC Range | Max `MI_bc` (bits) | Max `|Z|` | Signal Detected? |
|:---|---:|---:|:---:|---:|---:|:---:|
| **`F_p^*` Legendre Positive Control** | 16,384 | 1 | **`1.0000`** | **`1.0000`** | **`128.00`** | **YES (exact)** |
| Small-`ord_N(2)` Cold `E(F_p)` (`5` obs x `4` labels) | 16,384 | 20 | `[0.4936, 0.5060]` | `0.000128` | `1.978` | **NO (null)** |
| Generic Cold `E(F_p)` (`5` obs x `4` labels) | 16,384 | 20 | `[0.4921, 0.5079]` | `0.000044` | `1.416` | **NO (null)** |

---

## 3. Panel 3: Pure Lattès Non-Collision, `2`-Adic Arboreal Collapse, & Live Lattès-Mixed Pollard Rho (`12b..18b`)

### 3.1 Pure Non-Collision & `2`-Adic Arboreal Preimage Collapse

- **Pure `f_2` Non-Collision:** Across `14` prime-order curves (`12b..18b`, `448` trajectories, `166,400` steps), distinct-point collisions equal **`0`** and cold ECDLP solve rate equals **`0.0%` (`0/448`)** [pcc:unverified].
- **`2`-Adic Arboreal Preimage Collapse (`t = 1..16`):** Exact Cantor–Zassenhaus root-finding on `N_2(u) - x * D_2(u) = 0` over `1,792` inversions (`14` curves x `8` targets x `16` depths) yields **`1,792/1,792` (`100.0%`)** unique `F_p`-rational root (`0` branching, `1,792/1,792` exact match to `x([2^{-t} mod N]Q)`), while matched even-order curves exhibit **`96/96` (`100.0%`) `2`-way binary branching** [pcc:unverified].

### 3.2 Live 3-Way `W = 16` `<-1>`-Pollard Rho Comparison (`448/448` Checked Each, `1,360 B` `O(1)` RAM) `[pcc:unverified]`

All values tagged `[pcc:unverified]`:

| `b` | `standard_rho_w16` Mean `gops` | `lattes_mixed_rho_w16` Mean `gops` | `tangent_mixed_rho_w16` Mean `gops` | `standard` Mean `fmul+fsqr` | `lattes_mixed` Mean `fmul+fsqr` (`Ratio`) | `tangent_mixed` Mean `fmul+fsqr` (`Ratio`) |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | 79.8 | 98.0 | 77.5 | 239.1 | 462.9 (`1.936x`) | 252.7 (`1.057x`) |
| 13 | 102.9 | 121.4 | 119.0 | 308.6 | 580.4 (`1.881x`) | 386.7 (`1.253x`) |
| 14 | 168.8 | 162.7 | 157.6 | 506.3 | 773.0 (`1.527x`) | 513.0 (`1.013x`) |
| 15 | 230.3 | 247.6 | 254.0 | 691.1 | 1,174.0 (`1.699x`) | 823.4 (`1.192x`) |
| 16 | 307.6 | 298.1 | 303.2 | 923.0 | 1,411.6 (`1.529x`) | 984.7 (`1.067x`) |
| 17 | 416.3 | 486.0 | 480.6 | 1,249.4 | 2,322.2 (`1.859x`) | 1,562.5 (`1.251x`) |
| 18 | 558.2 | 649.1 | 609.8 | 1,675.3 | 3,088.7 (`1.844x`) | 1,983.5 (`1.184x`) |
| **OLS `alpha`** | **`0.5094 +/- 0.0239`** | **`0.5002 +/- 0.0218`** | **`0.5333 +/- 0.0214`** | **`1.000x` (`1,360 B`)** | **`1.755x` (`1.107x` gops)** | **`1.163x` (`1.074x` gops)** |

---

## 4. Panel 4: Zero-Dependency Lean 4 Formalization (`98` Theorems, `0 sorry`)

File: [`lean/LattesMapArithmeticDynamics.lean`](lean/LattesMapArithmeticDynamics.lean) (`leanprover/lean4:v4.34.1`, `lake build` `2.333 s`, zero external dependencies, standard axioms `[propext, Classical.choice, Quot.sound]` only) [pcc:unverified]:
- **Section 1 — Lattès `f_2` Derivation & Projective Non-Vanishing (`20` theorems):** `lattes_tangent_algebraic_identity`, `lattes_phi2_eq_num`, `lattes_doubling_cross_mul`, `lattes_doubling_y_sign_invariance`, `lattes_quadratic_twist_cross_mul`, `lattes_den_nonvanishing_mod_prime`, `lattes_projective_no_affine_poles`.
- **Section 2 — Odd-Modulus Pure Periodicity (`mu = 0`) & Arboreal Collapse (`26` theorems):** `doubleMod_halfMod`, `halfMod_doubleMod`, `odd_doubleMod_injective`, `odd_doubleMod_surjective`, `odd_doubleMod_unique_preimage`, `odd_iterDouble_unique_preimage`, `odd_pure_periodicity_zero_tail`, `canonMod_double_eq_iff`.
- **Section 3 — Uniform Cycle Length `L_2` & Orbit-Partition Counting (`24` theorems):** `uniform_period_plus_iff`, `uniform_period_minus_iff`, `uniform_proj_cycle_length_iff`, `sameLattesOrbit_refl`, `sameLattesOrbit_trans`, `sameLattesOrbit_symm_of_period`, `orbit_partition_scalar_count`, `cold_hit_ratio_eq_inv_num_orbits`, `small_L2_forces_many_disjoint_orbits`, plus concrete Mersenne/Fermat certificates (`8191`, `65537`, `131071`, `524287`, `599479`).
- **Section 4 — Twist Parity Conservation & Even-Order `e`-Depth Preperiodic Trees (`16` theorems):** `quadratic_twist_odd_of_prime_order`, `even_doubleMod_merge`, `even_order_exact_tail_depth_e`, `even_order_valuation_enters_periodic_at_e_sub_r`, `even_order_valuation_not_periodic_before_e_sub_r`, `even_group_x_coord_count`, `even_tail_fraction_ge_half`.
- **Section 5 — Bijection Zero-Collision & Mixed-Walk Overhead (`12` theorems):** `injective_step_zero_collisions`, `pure_lattes_zero_trajectory_merges`, `pure_lattes_no_rho_tail_entry`, `mixed_walk_strict_fmul_overhead`, `lattes_quarter_branch_exact_ratio`, `tangent_quarter_branch_exact_ratio`, `mixed_walk_double_penalty`.

---

## 5. Preregistered Prediction Scorecard

- **P1.1 / P1.2 / P1.3 / P1.4:** **Confirmed** (`24,000/24,000` exact `f_2` & `f_3`; `20/20` prime-order pure bijection + uniform `L_2`/`L_3`; `20/20` matched even-order exact `e`/`e'` binary trees; `80` random deg-`4` maps separate by `154.53 sigma` at `14b` and `422.44 sigma` pooled) [pcc:unverified].
- **P2.1 / P2.2 / P2.3:** **Confirmed** (`136/136` planted + `136/136` rho verified, `91.80x` at `19b` and `4,443.36x` at `31b`; `18/18` exact orbit partition; `32` vs `29.95` cold hits; all `40` cold observable cells in `AUC in [0.4921, 0.5079]`, `MI_bc <= 0.00013` bits, `max |Z| = 1.98 < 2.0`; `F_p^*` control `AUC = 1.0000, Z = 128 sigma`) [pcc:unverified].
- **P3.1 / P3.2 / P3.3:** **Confirmed** (`0` pure `f_2` collisions across `448` trajectories; `1,792/1,792` unique `2`-adic preimage collapse vs `96/96` even-order binary branching; `1,344/1,344` live rho solves at `alpha_gops ~ 0.50..0.53`, with `lattes_mixed_rho_w16` paying `1.755x` `fmul+fsqr` and `tangent_mixed_rho_w16` paying `1.163x` vs `standard_rho_w16`) [pcc:unverified].
- **P4.1:** **Confirmed** (`98` theorems `>= 80`, `0 sorry`, zero external deps, standard axioms only, `2.333 s` `lake build`) [pcc:unverified].
