# REPORT: WEIL-TORELLI-DIHEDRAL-PRYM-20261225

- **Experiment ID:** `EXP-WEIL-TORELLI-DIHEDRAL-PRYM-001`
- **Leads Addressed:** `LEAD-TRF-weil-restriction-jacobian-class` (`IDEA-20261024-a29e53`) and `LEAD-TRF-same-field-genus-g-embedding`
- **Branch:** `research/prime-weil-torelli-dihedral-prym-20261225`
- **Commit 1 (Preregistration Freeze):** `ad97c2d433ca0c543817fa70c5b50bbde2450cea`
- **Commit 2 (Rust + Lean 4 Implementation):** `c9fab228d685cac382c406904eb86863fdd237b3`
- **Benchrec Record:** `benchmarks/records/20261225T1837Z-prime-weil-torelli-dihedral-prym-20261225.json` (`commit_dirty: false`, `wall_s: 17.218`) `[pcc:unverified]`
- **Lean 4 Verification:** `39` kernel-checked theorems, `0` sorries, standard axioms only (`lean/WeilTorelliDihedralPrym.lean`, `leanprover/lean4:v4.34.1`) `[pcc:unverified]`
- **Verdict:** **RESOLVED & OBSTRUCTED** (`falsifier_triggered = false`, `transfers_to_prime_field_fp = false`) `[pcc:unverified]`
- **PCC Standing:** Every empirical count, ratio, exponent, or finding in this report is `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

![Summary Chart](REPORT.svg)

## Executive Summary

We executed two connected algebraic-geometry investigations in zero-dependency `#![forbid(unsafe_code)]` Rust (`7/7` release tests, `0` clippy warnings, `17.22 s` clean-tree `benchrec` wall time) paired with a `39`-theorem, zero-sorry core Lean 4 formalization `[pcc:unverified]`:

1. **Arm A resolves `LEAD-TRF-weil-restriction-jacobian-class` (`IDEA-20261024-a29e53`):**
   - **Exhaustive `n = 2` controls (`q in {2, 3, 5, 7}`):** `100%` of irreducible `{t, -t}` twist pairs are hit (`1/1`, `2/2`, `5/5`, `7/7`), while single-sign coverage is `2/3`, `4/6`, `10/12`, `17/19`; every small-`q` missed class is accounted for by the exact Newton bound `2 t <= q^2 - q` (`t = +3` at `q = 2`; `t in {+4, +5}` at `q = 3`) or the Howe–Nart–Ritzenthaler `(0, 1 - 2q)` obstruction (`t = 9` at `q = 5`, `t = 13` at `q = 7`) `[pcc:unverified]`.
   - **Exhaustive `n = 3` census at `q = 2` and `q = 3`:** Smooth genus-3 curves (hyperelliptic + plane quartic) realize **`2/2` (`100%`)** of irreducible `{t, -t}` twist pairs at exhaustive `q = 2` (`3/4` single-sign; `t = +3` strictly impossible by `N_3 = 0 < 3 = N_1`, with `2` `PGL_3(F_2)`-orbits at `t = -3`, `1` at `t = -1`, `0` at `t = +1` rescued by `96` hyperelliptic curves; `0` brute-force vs canonical-orbit discrepancy) and **`5/5` (`100%`)** of irreducible `{t, -t}` twist pairs at exhaustive `q = 3` (`8/10` single-sign; `218,088` exact smooth quartics in the `(a_1, a_2) = (0, 0)` slice across all `7,174,453` projective quartics via 3 canonical `PGL_3(F_3)` 4-point orbits, `0` degree-4 singularities) `[pcc:unverified]`.
   - **Parity wall & explicit `F_q`-isogeny degree gap:** Across all odd `q in {3, 5, 7}`, hyperelliptic curves (`0/6`, `0/18`, `0/32`) and diagonal Ciani quartics (`0/6`, `0/18`, `0/32`) hit **`0`** odd-`t_E` (odd-`#E(F_{q^3})`) classes, whereas non-hyperelliptic plane quartics hit `4/6` (`q = 3`), `15/18` (`q = 5`), and `26/32` (`q = 7`), with moduli curves-per-class log-log slope **`2.7079`** (within `IDEA-20261024-a29e53`'s `3.0 +/- 0.7`) `[pcc:unverified]`. Existence does NOT supply an efficient transfer: for odd `#E(F_{q^3})`, `E[2](F_{q^3}) = {0}` forbids rational `(2,2,2)` Ciani degree-`8` gluing, forcing odd-prime `(ell, ell, ell)` isogeny degree `>= ell^3 >= 27` `[pcc:unverified]`.
2. **Arm B establishes and empirically measures a sharp two-regime same-field `F_p` Prym obstruction (`48` prime-order curves, `12..18b`) `[pcc:unverified]`:**
   - **100% explicit correspondence verification (`192/192`):** Every curve passes exact pullback/pushforward homomorphisms and `phi_*(phi^*(P)) = [deg phi] P` across **B1** bielliptic `C_2` (`deg 2, g = 2`), **B2a** non-cyclic `S_3` trigonal quintic `C_{S_3} : v^2 = -4(3 u^2 + 4 A)(u^3 + A u + B)` (`deg 3, g = 2`), **B2b** dihedral `D_6 = S_3 x C_2` unramified octic `C_{D_6}` (`deg 6, g = 3`), and **B2c** dihedral `D_4` cover `C_{D_4}` (`deg 4, g = 4`) `[pcc:unverified]`.
   - **Zero smooth-divisor splitting excess:** `phi_{S_3}^*(E(F_p))` splits over `F_p` at `0.4972–0.5030` vs random `Jac(C_{S_3})(F_p)` at `0.4963–0.5024` (exact Chebotarev `1/2`), and `D_6` / `D_4` average `F_p`-fiber sizes sit at `0.969–1.052` / `1.002–1.016` `[pcc:unverified]`.
   - **Two-regime same-field cost loss (`204/204` exact solves) `[pcc:unverified]`:**
     - **Full ambient Jacobian (`bielliptic_g2_jac_ic`):** exact Gaudry `O(p^{2 - 2/2}) = O(p^1)` floor with OLS slope **`0.9870` (`95% CI [0.9455, 1.0285]`, `R^2 = 0.9804`)**, losing to matched cycle-free `W = 16` Pollard rho by **`980.12x`** in `ops30` (`2,409x` wall time) at `18b` `[pcc:unverified]`.
     - **Subgroup-restricted non-cyclic `S_3` (`s3_trigonal_g2_jac_ic`):** exact structural discovery — `phi_{S_3}^*(E(F_p)) = ker(psi_*)` partitions the `2`-LP relation graph into **disjoint `K_3` Prym-fiber triangles** (`deg <= 2`, component size `3` on unramified fibers), forcing the **3-way birthday `O(p^{2/3})` floor** (OLS slope **`0.7366` (`95% CI [0.6495, 0.8237]`, `R^2 = 0.8629`)**), still strictly worse than Pollard rho (`O(p^{1/2})`, OLS **`0.5547` `[0.4341, 0.6753]`**) by **`34.70x`** in `ops30` (`85.2x` wall time) at `18b` `[pcc:unverified]`.

---

## Arm A: Exhaustive `q = 2, 3` Weil-Restriction Torelli Census (`n = 2` Control & `n = 3`)

### 1. `n = 2` Exhaustive Control (`q in {2, 3, 5, 7}`)

| `q` | Trials | Smooth | `a_1 = 0` Slice | Irred Matched | `{t, -t}` Pairs | Subfield Matched | Missed Irred Classes (Obstruction) | Time (ms) |
|---:|---:|---:|---:|---:|---:|---:|---|---:|
| `2` | `1,920` `[pcc:unverified]` | `768` `[pcc:unverified]` | `160` `[pcc:unverified]` | `2/3` (`66.7%`) `[pcc:unverified]` | `1/1` (`100%`) `[pcc:unverified]` | `0/1` `[pcc:unverified]` | `t = +3` (`N_2 = -1 < 3 = N_1`) `[pcc:unverified]` | `0` `[pcc:unverified]` |
| `3` | `1,944` `[pcc:unverified]` | `1,296` `[pcc:unverified]` | `258` `[pcc:unverified]` | `4/6` (`66.7%`) `[pcc:unverified]` | `2/2` (`100%`) `[pcc:unverified]` | `2/2` `[pcc:unverified]` | `t = +4, +5` (`N_2 < N_1`) `[pcc:unverified]` | `0` `[pcc:unverified]` |
| `5` | `37,500` `[pcc:unverified]` | `30,000` `[pcc:unverified]` | `5,252` `[pcc:unverified]` | `10/12` (`83.3%`) `[pcc:unverified]` | `5/5` (`100%`) `[pcc:unverified]` | `4/4` `[pcc:unverified]` | `t = +8, +9` (`HNR (0, 1-2q)`) `[pcc:unverified]` | `11` `[pcc:unverified]` |
| `7` | `268,912` `[pcc:unverified]` | `230,496` `[pcc:unverified]` | `37,408` `[pcc:unverified]` | `17/19` (`89.5%`) `[pcc:unverified]` | `7/7` (`100%`) `[pcc:unverified]` | `5/5` `[pcc:unverified]` | `t = +12, +13` (`HNR (0, 1-2q)`) `[pcc:unverified]` | `98` `[pcc:unverified]` |

All ordinary target traces across all `q in {2, 3, 5, 7}` passed explicit smooth elliptic-curve realization over `F_{q^2}` (`ec_realized_all = true`) `[pcc:unverified]`.

### 2. `n = 3` Exhaustive (`q = 2, 3`) & Fixed-Seed (`q = 5, 7`) Census Summary

| `q` | Hyper Mode | Quartic Mode | Hyper Irred | Quartic Irred | Union Irred | `{t, -t}` Pairs | Odd-`t` Hyper | Odd-`t` Quartic | Odd-`t` Ciani | Time (ms) |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | exhaustive (`15,872`) | exhaustive (`32,767` + `PGL_3(F_2)`) | `2/4` `[pcc:unverified]` | `2/4` `[pcc:unverified]` | `3/4` (`75.0%`) `[pcc:unverified]` | `2/2` (`100%`) `[pcc:unverified]` | `2/4` `[pcc:unverified]` | `2/4` `[pcc:unverified]` | `0` `[pcc:unverified]` | `51` `[pcc:unverified]` |
| `3` | exhaustive (`17,496`) | exhaustive (`7,174,453` via 3 orbits) | `4/10` `[pcc:unverified]` | `7/10` `[pcc:unverified]` | `8/10` (`80.0%`) `[pcc:unverified]` | `5/5` (`100%`) `[pcc:unverified]` | `0/6` `[pcc:unverified]` | `4/6` `[pcc:unverified]` | `0` `[pcc:unverified]` | `138` `[pcc:unverified]` |
| `5` | exhaustive (`937,500`) | sampled (`100,000`) | `8/28` `[pcc:unverified]` | `25/28` `[pcc:unverified]` | `25/28` (`89.3%`) `[pcc:unverified]` | `14/14` (`100%`) `[pcc:unverified]` | `0/18` `[pcc:unverified]` | `15/18` `[pcc:unverified]` | `0` `[pcc:unverified]` | `439` `[pcc:unverified]` |
| `7` | sampled (`100,000`) | sampled (`40,000`) | `26/58` `[pcc:unverified]` | `47/58` `[pcc:unverified]` | `52/58` (`89.7%`) `[pcc:unverified]` | `28/29` (`96.6%`) `[pcc:unverified]` | `0/32` `[pcc:unverified]` | `26/32` `[pcc:unverified]` | `0` `[pcc:unverified]` | `764` `[pcc:unverified]` |

- **Controls:** `f2_orbit_crosscheck_exact = true` (`0` discrepancy between brute-force `32,767` sweep and canonical `7 + 28 = 35` 3-point-set weighting); `q5_aa_replay_exact = true` (independent seed `20261225052` also matches `25/28`); `deg4_singular_filtered = 0` inside the `(a_1, a_2) = (0, 0)` slice at `q = 3` (and `42` degree-4-only two-conic singularities filtered outside the slice on `F_2`), confirming `thm37_quartic_n1_forbids_two_conic_deg4_orbit` `[pcc:unverified]`.
- **Density Heuristic Check (`IDEA-20261024-a29e53` H1):** Moduli-normalized smooth plane quartics per irreducible class yield OLS log-log slope **`2.7079`** vs predicted `e(3) = 3.0 +/- 0.7` `[pcc:unverified]`.

### 3. Exhaustive Class-by-Class Table & Explicit `F_q`-Isogeny Pricing (`q = 2` & `q = 3`)

| `q` | `t_E` | Odd `t_E` | `#E(F_{q^3})` (`mod 4`) | Hyper Hits | Quartic Hits | `PGL_3(F_2)` Orbits | Obstruction / Notes | Min Explicit `F_q`-Isogeny Deg |
|---:|---:|---|---:|---:|---:|---:|---|---:|
| `2` | `-3` | yes | `12` (`0`) | `0` `[pcc:unverified]` | `336` `[pcc:unverified]` | `2` `[pcc:unverified]` | Non-hyperelliptic plane quartics only `[pcc:unverified]` | `8` (`(2,2,2)` admissible) `[pcc:unverified]` |
| `2` | `-1` | yes | `10` (`2`) | `96` `[pcc:unverified]` | `168` `[pcc:unverified]` | `1` `[pcc:unverified]` | Hit by both hyperelliptic & quartic `[pcc:unverified]` | `>= 27` (no `4 \| #E`) `[pcc:unverified]` |
| `2` | `+1` | yes | `8` (`0`) | `96` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | Rescued by hyperelliptic (Serre twist asymmetry) `[pcc:unverified]` | `8` (`(2,2,2)` admissible) `[pcc:unverified]` |
| `2` | `+3` | yes | `6` (`2`) | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | **Obstructed:** `N_3 = 0 < 3 = N_1` (`thm16`) `[pcc:unverified]` | `>= 27` (pair rescued by `t=-3`) `[pcc:unverified]` |
| `3` | `-7` | yes | `35` (`3`) | `0` `[pcc:unverified]` | `28,080` `[pcc:unverified]` | `n/a` | Odd `#E`; quartic only `[pcc:unverified]` | `>= 27` (`ell^3`, `ell >= 3`) `[pcc:unverified]` |
| `3` | `-5` | yes | `33` (`1`) | `0` `[pcc:unverified]` | `11,232` `[pcc:unverified]` | `n/a` | Odd `#E`; quartic only `[pcc:unverified]` | `>= 27` (`ell^3`, `ell >= 3`) `[pcc:unverified]` |
| `3` | `-4` | no | `32` (`0`) | `120` `[pcc:unverified]` | `28,080` `[pcc:unverified]` | `n/a` | Even `#E`; `4 \| #E` `[pcc:unverified]` | `8` (`(2,2,2)` admissible) `[pcc:unverified]` |
| `3` | `-2` | no | `30` (`2`) | `24` `[pcc:unverified]` | `11,232` `[pcc:unverified]` | `n/a` | Even `#E`; `2 mod 4` `[pcc:unverified]` | `>= 27` (no `4 \| #E`) `[pcc:unverified]` |
| `3` | `-1` | yes | `29` (`1`) | `0` `[pcc:unverified]` | `16,848` `[pcc:unverified]` | `n/a` | Prime `#E = 29`; quartic only `[pcc:unverified]` | `>= 27` (`ell^3`, `ell >= 3`) `[pcc:unverified]` |
| `3` | `+1` | yes | `27` (`3`) | `0` `[pcc:unverified]` | `28,080` `[pcc:unverified]` | `n/a` | Odd `#E = 27`; quartic only `[pcc:unverified]` | `>= 27` (`ell^3`, `ell >= 3`) `[pcc:unverified]` |
| `3` | `+2` | no | `26` (`2`) | `24` `[pcc:unverified]` | `5,616` `[pcc:unverified]` | `n/a` | Even `#E`; `2 mod 4` `[pcc:unverified]` | `>= 27` (no `4 \| #E`) `[pcc:unverified]` |
| `3` | `+4` | no | `24` (`0`) | `120` `[pcc:unverified]` | `0` `[pcc:unverified]` | `n/a` | Rescued by hyperelliptic (`0` quartics) `[pcc:unverified]` | `8` (`(2,2,2)` admissible) `[pcc:unverified]` |
| `3` | `+5` | yes | `23` (`3`) | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `n/a` | Prime `#E = 23`; pair rescued by `t=-5` `[pcc:unverified]` | `>= 27` (`ell^3`, `ell >= 3`) `[pcc:unverified]` |
| `3` | `+7` | yes | `21` (`1`) | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `n/a` | Odd `#E = 21`; pair rescued by `t=-7` `[pcc:unverified]` | `>= 27` (`ell^3`, `ell >= 3`) `[pcc:unverified]` |

---

## Arm B: Same-Field `F_p` Bielliptic & Non-Cyclic Dihedral (`S_3`, `D_6`, `D_4`) Prym Correspondences

### 1. Exact Correspondence Verification (`48` Prime-Order Curves, `12b..18b`)

| Family | Model over `F_p` | Degree / Monodromy | Genus | Checked Curves | Homomorphism & `[deg] P` Pass Rate |
|---|---|---:|---:|---:|---:|
| **B1** (`C_2`) | `y^2 = f_3(x^2)` (balanced Mumford) | `2` / `C_2` | `2` | `48/48` `[pcc:unverified]` | `100.0%` (`phi_{1,*}(phi_1^*(P)) = [2]P`) `[pcc:unverified]` |
| **B2a** (`C_{S_3}`) | `v^2 = -4(3 u^2 + 4 A)(u^3 + A u + B)` | `3` / `S_3` (non-cyclic) | `2` | `48/48` `[pcc:unverified]` | `100.0%` (`phi_{S_3,*}(phi_{S_3}^*(P)) = [3]P`) `[pcc:unverified]` |
| **B2b** (`C_{D_6}`) | `W^2 = -4 Q(t)(P^3 + A P Q^2 + B Q^3)` | `6` / `D_6` (non-cyclic) | `3` | `48/48` `[pcc:unverified]` | `100.0%` (smooth `g = 3`, exact fiber map) `[pcc:unverified]` |
| **B2c** (`C_{D_4}`) | `u^2 = g_3(x), v^2 = -g_3(-x)` | `4` / `D_4` (non-cyclic) | `4` | `48/48` `[pcc:unverified]` | `100.0%` (exact `g_3 h_3 = f_3(x^2)` & fibers) `[pcc:unverified]` |

### 2. Matched Cold E2E Solves (`ops30` & Wall Time) and Smooth-Divisor Splitting Audit

| Rung | Median `p` | Rho `W=16` `ops30` | Rho A/A Ratio | Bielliptic `g=2` IC `ops30` (`x` rho) | `S_3` `K_3`-Subgroup IC `ops30` (`x` rho) | `S_3` Pullback vs Rand Split | `D_6` / `D_4` Avg Fiber |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4,219` | `4,142` (`38 us`) `[pcc:unverified]` | `0.717` `[pcc:unverified]` | `560,441` (`135.3x`, `5.1 ms`) `[pcc:unverified]` | `51,055` (`12.3x`, `1.2 ms`) `[pcc:unverified]` | `0.4995` vs `0.4970` `[pcc:unverified]` | `1.040` / `1.016` `[pcc:unverified]` |
| `14b` | `16,547` | `6,485` (`52 us`) `[pcc:unverified]` | `1.430` `[pcc:unverified]` | `2,199,333` (`339.2x`, `16.7 ms`) `[pcc:unverified]` | `175,095` (`27.0x`, `2.2 ms`) `[pcc:unverified]` | `0.5016` vs `0.5024` `[pcc:unverified]` | `0.998` / `1.004` `[pcc:unverified]` |
| `16b` | `65,599` | `24,486` (`108 us`) `[pcc:unverified]` | `0.847` `[pcc:unverified]` | `8,131,014` (`332.1x`, `67.9 ms`) `[pcc:unverified]` | `454,878` (`18.6x`, `5.4 ms`) `[pcc:unverified]` | `0.5030` vs `0.4981` `[pcc:unverified]` | `1.052` / `1.003` `[pcc:unverified]` |
| `18b` | `262,331` | `33,594` (`123 us`) `[pcc:unverified]` | `1.124` `[pcc:unverified]` | `32,925,996` (`980.1x`, `296.4 ms`) `[pcc:unverified]` | `1,165,624` (`34.7x`, `10.5 ms`) `[pcc:unverified]` | `0.4972` vs `0.4963` `[pcc:unverified]` | `0.969` / `1.002` `[pcc:unverified]` |

- **OLS Log-Log Exponents (`48` curves, `ops30` vs `p`):**
  - `cyclefree_pollard_rho`: **`0.5547`** (`95% CI [0.4341, 0.6753]`, `R^2 = 0.6508`) `[pcc:unverified]`
  - `cyclefree_pollard_rho_aa`: **`0.6630`** (`95% CI [0.4993, 0.8266]`, `R^2 = 0.5911`) `[pcc:unverified]`
  - `bielliptic_g2_jac_ic` (full ambient `Jac(C_2)`): **`0.9870`** (`95% CI [0.9455, 1.0285]`, `R^2 = 0.9804`, saturating `2 - 2/2 = 1.00`) `[pcc:unverified]`
  - `s3_trigonal_g2_jac_ic` (subgroup `phi_{S_3}^*(E)` disjoint `K_3` clique partition): **`0.7366`** (`95% CI [0.6495, 0.8237]`, `R^2 = 0.8629`, saturating the `2/3` 3-way birthday floor plus `O(log p)` sqrt cost) `[pcc:unverified]`
- **Verification & Positive Control:** `48/48` rho, `48/48` rho A/A, `48/48` bielliptic IC, `48/48` `S_3` IC, and `12/12` planted smooth-divisor `Jac(C_{S_3})` linear-algebra controls verified `[x_rec]G == Q` (`204/204 = 100.0%`) `[pcc:unverified]`.

### 3. Structural Mechanism: The Disjoint `K_d` Prym-Fiber Clique Partition

For any same-field `F_p` degree-`d` split genus-2 cover `phi : C -> E` with `Jac(C) ~ E x E''` and complementary degree-`d` map `psi : C -> E''`, restricting a `2`-LP signed-graph relation collector to the order-`N` pullback subgroup `phi^*(E(F_p)) = ker(psi_*)` enforces `psi(P_1) +_{E''} psi(P_2) = O_{E''}`. Every unramified fiber `psi^{-1}(+-Q)` therefore forms a completely disconnected `d`-clique `K_d` (`test_s3_pullback_graph_is_disjoint_k3_triangles` passes `100%`):
- At `d = 2` (bielliptic `C_2`): `K_2` has **zero cycles** (disjoint edges), forcing mixing into the full ambient `p^2`-size Jacobian and the `O(p^{2 - 2/2}) = O(p^1)` Gaudry floor (`980.1x` rho at `18b`) `[pcc:unverified]`.
- At `d = 3` (non-cyclic `S_3` `C_{S_3}`): `K_3` consists of `~p/6` **disjoint triangles** (`330` disjoint triangles on `p = 4099`). Solving requires hitting all `3` edges of one triangle — the **3-way birthday `O(p^{2/3})` floor** (`thm38_s3_k3_triple_birthday_worse_than_rho`, `34.7x` rho at `18b`, scaling as `p^{1/6}` worse than Pollard rho!) `[pcc:unverified]`.

---

## Lean 4 Formalization (`lean/WeilTorelliDihedralPrym.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` exit `0`, **`39` theorems**, **`0` sorries**, standard axioms `[propext, Classical.choice, Quot.sound]` only) formalizes `[pcc:unverified]`:
- **Theorems 1–10:** Weil-restriction polynomial `P_E(T^n)` evaluation (`#Jac(C)(F_q) = #E(F_{q^n})`), palindromic symmetry, Newton point-count identities (`N_1 = q + 1`, `N_2 = q^2 + 1`, `N_3 = q^3 + 1 - 3 t_E`), and exact `n = 2, 3` subfield factorizations.
- **Theorems 11–22:** Exact `n = 2` (`2 t <= q^2 - q`) and `n = 3` (`3 t <= q^3 - q`) Torelli defect obstructions (`t = +3` at `q = 2` proved impossible; `t = -3` twist-pair rescue), odd-`q` parity equivalence (`#E(F_{q^3})` odd iff `t_E` odd), and `ell^3 >= 27 > 8` odd-prime isogeny-degree lower bound `[pcc:unverified]`.
- **Theorems 23–39:** Same-field `F_p` ambient-inflation gap `2 - 2/g >= 1 > 1/2` (strictly increasing in `g`, gap `>= 1/2` above rho), Riemann–Hurwitz for `C_2`, `C_{S_3}`, `C_{D_6}`, `C_{D_4}`, exact birational polynomial identities for `C_{S_3}` and `C_{D_4}`, DLP equivalence `gcd(d, N) = 1`, degree-4 two-conic exclusion in the `N_1 = q + 1` slice (`thm37`), and the disjoint `K_d` Prym-fiber clique 3-way birthday floor `2/3 > 1/2` (`thm38`, `thm39`).

## Interpretation & Limits

1. `LEAD-TRF-weil-restriction-jacobian-class` (`IDEA-20261024-a29e53`): `100%` `{t, -t}` genus-3 Jacobian existence is confirmed exhaustively at `q = 2, 3`, refuting any claim that odd-`#E(F_{q^3})` isogeny classes lack genus-3 Jacobians; however, existence is strictly weaker than an explicit low-degree `F_q`-isogeny, and odd-`#E(F_{q^3})` classes require odd-prime `(ell, ell, ell)` isogenies of degree `>= 27` (`ell >= 3`) `[pcc:unverified]`.
2. `LEAD-TRF-same-field-genus-g-embedding`: Same-field `F_p` embeddings into bielliptic `C_2`, non-cyclic `S_3`, `D_6`, or `D_4` Prym Jacobians are doubly obstructed — `O(p^{2 - 2/g}) >= O(p^1)` in the full Jacobian and `O(p^{2/3})` even in the subgroup-restricted `K_d` Prym-fiber clique graph — strictly worse than `O(p^{1/2})` Pollard rho (`transfers_to_prime_field_fp = false`). All benchmarks use synthetic toy curves only (`q <= 7`, `12..18b`).
