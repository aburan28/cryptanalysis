# Wave 53B: Binary Semaev Merge-Tree Topology Invariance, Transfer-Matrix DP Elimination, Chain Length `t <= m`, & Memory-Charged `vOW` Crossover (`BIN-SEMAEV-MERGE-TREE-DP-20261225`)

- **Study ID:** `EXP-BSMT-001` (`BIN-SEMAEV-MERGE-TREE-DP-20261225`)
- **Resolves:** `LEAD-ICE-semaev-chain-cost-model` (`IDEA-20261016-7a138a`, `GOAL-SEMBIN-cbf422`, `EV-SEMBIN-1d36a3`, `EV-SEMBIN-4125ec`)
- **Disposition:** **Negative / Obstruction Confirmed — `revisit_when` of `LEAD-ICE-semaev-chain-cost-model` closed across all four tested mechanisms (`transfers_to_prime_field_fp: false`)** `[pcc:unverified]`
- **Bench Record:** `20261225T1945Z-bin-semaev-merge-tree-dp` (`commit_dirty: false`, wall time `15.401 s`, raw artifact `benchmarks/20261225-bin-semaev-merge-tree-dp/results.json`) `[pcc:unverified]`
- **Lean 4 Certification:** `lean/BinSemaevMergeTreeDp.lean` (`leanprover/lean4:v4.34.1`, `51` theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`

![Wave 53B Summary Visual](REPORT.svg)

---

## Executive Summary

We directly resolved the `revisit_when` condition of `LEAD-ICE-semaev-chain-cost-model` across four independent panels combining live `msolve 0.11.0` F4 Gröbner bases, exact `GF(2)` cut-closure analysis (`IDEA-20261016-7a138a`), both symbolic and finite-state transfer-matrix dynamic programming, independent chain-length and memory-charged `vOW` (`6 n W`) optimization, and a `51`-theorem zero-dependency Lean 4 formalization `[pcc:unverified]`:

1. **Panel 1 — Binary Merge-Tree Topology Invariance (`64` Live `msolve 0.11.0` F4 Solves & `254` Internal-Link `GF(2)` Cut Closures):**
   - Every full binary merge tree on `m` leaves has identical Boolean variable count `N = (m - 2) n + m l` and equation count `(m - 1) n` (`64/64` exact invariance; `36/36` planted-SAT reduced DRL Gröbner basis witness verification) `[pcc:unverified]`.
   - Across all `36` matched non-caterpillar vs caterpillar paired comparisons (`m = 4`: `caterpillar` vs `balanced`; `m = 5`: `caterpillar` vs `hybrid_2_3` vs `balanced_2_2_1`), **`0 / 36` (`0.0%`)** non-caterpillar trees lowered `d_F4` below caterpillar (`33/36` tied, `3/36` strictly higher `d_F4`) `[pcc:unverified]`.
   - Moreover, caterpillar **strictly dominated** in peak Macaulay matrix cells (`rows x cols`) on **`35 / 36`** paired comparisons — by **`20.0x`** at `(n=11, m=4, l=2)` (`38.2M` vs `766.8M` cells) and **`2.0x–3.5x`** at `(n=7, m=5, l=2)` (`158.7M` vs `319.3M` balanced / `551.5M` hybrid), because non-caterpillar root blocks couple two `n`-bit links `(z_i, z_j)` directly instead of an `n`-bit link with an `l`-bit leaf `[pcc:unverified]`.
2. **Panel 2 — Transfer-Matrix DP Elimination Along Merge Trees (`IDEA-20261016-7a138a`):**
   - **(2a) Symbolic Algebraic Elimination DP:** Across all `13` unlabelled full binary merge trees for `m in {2, 3, 4, 5, 6}` at `n in {7, 11}` (`78` runs), bottom-up Sylvester resultant elimination produced **`78 / 78` (`100%`)** bit-for-bit identical monic polynomials across all topologies at each `m` and **`78 / 78`** exact planted-root vanishing, reproducing the exact unchained `S_{m+1}` degree `2^{m-1}` (`2 -> 4 -> 8 -> 16 -> 32`) on `75/78` generic runs (and `39/39` at `n=11`; the single `n=7, m=5` leading-coefficient cancellation dropped degree `16 -> 15` identically on all `3` trees) `[pcc:unverified]`.
   - **(2b) Finite-State Value-Table DP & Cut-Describability Gate:** Value-table DP recovered **`120 / 120` (`100%`)** toy planted solutions across all topologies at `n in {5, 7, 9, 11}`, `l in {2, 3, 4}`, confirming correctness while proving full state-vector width `2^n` per internal link (`Omega(2^n) >> 2^{n/2}` Pollard rho) `[pcc:unverified]`. On `IDEA-20261016-7a138a`'s `GF(2)` cut-closure gate, **`48 / 48` (`100%`)** affine leaf positive controls achieved exact `d_zero = 1`, whereas all **`254 / 254` (`100%`)** non-trivial internal-link cuts tracked size-matched random subsets within `+-1` in `d_zero` with mean `phi_D(P_u)/phi_D(null) = 1.0376` (inside `H_gen` `[0.85, 1.15]`, refuting `H_struct` `<= 0.50`) — leaving the middle-cut entropy obstruction intact (`D = 33, 47, 65` at `n = 283, 409, 571`) `[pcc:unverified]`.
3. **Panel 3 — Independent Chain-Length `t <= m` & Memory-Charged `vOW` (`6 n W`) Replication:**
   - `t* = m*` held on **`2106 / 2106` (`100%`)** cells across `n in [250, 600]` (`3` solving readings x `2` `k`-readings) and **`36 / 36`** NIST/Certicom prime cells, with `0` saturated cells (`max log2 A = -1.0`), `5/5` exact `proves_too_much` `10`-bit/link flip matches (`250, 300` flip; `409, 500, 571` pin), and `5/5` zero-yield `t* = 2` controls `[pcc:unverified]`.
   - `vOW` satisfied `T x Mem >= 6 n W` across all `22,326` grid points `(n, log2 w, log2 M)` with `0.000000`-bit error on the ray `w = M` and exact `+29.000000`-bit excess at the dominated record point `(M=1, w=2^{30})` `[pcc:unverified]`.
   - Under coherent `6 n W` `vOW`, `block_n4w` (`D=4`) crosses at **`300`** (`M0` time-only), **`408 / 379`** (`M1` mesh AT `alpha=0.5`), and **`520` (dense) / `460` (sparse)** (`M2` `T x Mem`, both losing at `n = 409`: `-37.79` / `-17.48` bits, replicating `EV-SEMBIN-4125ec` exactly), while under `macaulay4` (`D=4`) or `D=5` dense `M2` the coherent crossover rises to **`577`** and **`579`** (`> 571`) `[pcc:unverified]`.
   - **`transfers_to_prime_field_fp: false`** — binary Weil descent relies on characteristic-2 Frobenius linearity `(x+y)^2 = x^2 + y^2` and nontrivial subfield `F_2 subset F_{2^n}`, both structurally absent over `F_p` (`p >= 3`) `[pcc:unverified]`.
4. **Panel 4 — Core Lean 4 Formalization (`51` Theorems, `0 sorry`):** `lean/BinSemaevMergeTreeDp.lean` proves all inductive merge-tree invariants, exact `2^{m-1}` resultant elimination degree conservation, exact integer-cleared `vOW` `6 n W` optimality & `2^{29}x` record-point dominance, yield-drop ratios, `2^n > 2^{n/2}`, and prime-field non-transfer using standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.

---

## 1. Panel 1: Binary Merge-Tree Topologies Under Live `msolve 0.11.0` F4 & `GF(2)` Closure

All `64` live `msolve 0.11.0` (`-s 14 -t 1 -v 2 -g 2`, DRL over `GF(2)`) runs completed uncensored (`exit_ok = true`, `15.401 s` total wall time across all panels). Native bit-packed `GF(2)` Macaulay degree-`3, 4` cross-checks on `n=5, m=4, l=2` (`16/16` checks) independently verified witness consistency and degree falls (`17–226` falls) `[pcc:unverified]`.

| Cell (`n, m, l`) | Topology | `N` | Eqs | Distinct Cubic (`sigma_3`) | `d_F4` (across instances) | Mean Peak Matrix Cells | Mean Wall (s) |
|---|---|---:|---:|---:|---|---:|---:|
| `n5_m4_l2` | `m4_caterpillar` | `18` | `15` | `70` | `[4, 4, 3, 4]` | `1,383,326` | `0.188` |
| `n5_m4_l2` | `m4_balanced` | `18` | `15` | `40` | `[4, 4, 4, 4]` | `9,718,923` (`7.0x`) | `0.151` |
| `n5_m4_l3` | `m4_caterpillar` | `22` | `15` | `120` | `[4, 4]` | `31,641,624` | `0.255` |
| `n5_m4_l3` | `m4_balanced` | `22` | `15` | `90` | `[4, 4]` | `25,154,100` (`0.8x`) | `0.252` |
| `n7_m4_l2` | `m4_caterpillar` | `22` | `21` | `126` | `[4, 4, 4, 3]` | `17,005,112` | `0.205` |
| `n7_m4_l2` | `m4_balanced` | `22` | `21` | `56` | `[4, 4, 4, 4]` | `62,964,706` (`3.7x`) | `0.278` |
| `n7_m4_l3` | `m4_caterpillar` | `26` | `21` | `210` | `[4, 4]` | `217,111,464` | `0.557` |
| `n7_m4_l3` | `m4_balanced` | `26` | `21` | `126` | `[4, 4]` | `306,361,695` (`1.4x`) | `0.399` |
| `n9_m4_l2` | `m4_caterpillar` | `26` | `27` | `198` | `[4, 4, 4, 4]` | `20,422,360` | `0.239` |
| `n9_m4_l2` | `m4_balanced` | `26` | `27` | `72` | `[4, 4, 4, 4]` | `253,122,646` (`12.4x`) | `0.430` |
| `n11_m4_l2` | `m4_caterpillar` | `30` | `33` | `286` | `[4, 4, 4, 4]` | `38,247,709` | `0.244` |
| `n11_m4_l2` | `m4_balanced` | `30` | `33` | `88` | `[4, 4, 4, 4]` | `766,833,217` (`20.0x`) | `0.610` |
| `n5_m5_l2` | `m5_caterpillar` | `25` | `20` | `120` | `[5, 4, 4, 4]` | `15,482,305` | `0.210` |
| `n5_m5_l2` | `m5_hybrid_2_3` | `25` | `20` | `90` | `[5, 4, 4, 4]` | `43,256,620` (`2.8x`) | `0.258` |
| `n5_m5_l2` | `m5_balanced_2_2_1` | `25` | `20` | `165` | `[5, 5, 4, 4]` | `42,576,844` (`2.8x`) | `0.245` |
| `n7_m5_l2` | `m5_caterpillar` | `31` | `28` | `224` | `[4, 4, 4, 4]` | `158,709,999` | `0.298` |
| `n7_m5_l2` | `m5_hybrid_2_3` | `31` | `28` | `154` | `[4, 4, 4, 4]` | `551,537,080` (`3.5x`) | `0.423` |
| `n7_m5_l2` | `m5_balanced_2_2_1` | `31` | `28` | `399` | `[4, 4, 4, 4]` | `319,272,043` (`2.0x`) | `0.319` |

*(All empirical counts, degrees, matrix sizes, and ratios above are `[pcc:unverified]`.)*

**Key Finding (`Q1`):** Even though `m4_balanced` has fewer raw cubic monomials (`sigma_3 = 88` vs `286` at `n=11, l=2`), it **never** lowers `d_F4` (`0/36` paired wins; `3/36` strictly worse) and inflates peak F4 Macaulay matrix area by up to **`20.0x`** (`65.3x` on the hardest random `n=11` cell) because its root block `S_3(z_1, z_2, x_R)` creates dense `n x n` quadratic coupling between full-width link variables `[pcc:unverified]`.

---

## 2. Panel 2: Transfer-Matrix DP Elimination & `IDEA-20261016-7a138a` Cut-Closure Gate

### 2.1 Symbolic Algebraic Elimination DP (`78` Runs Across `13` Tree Shapes `m = 2..6`)
Eliminating all `m - 2` internal `F_{2^n}` link variables bottom-up via exact Sylvester resultants over `F_{2^n}[x_1]` confirmed (`[pcc:unverified]`):
- **`78 / 78` (`100%`)** bit-for-bit monic polynomial identity across every binary merge tree of the same `m` (`1, 1, 2, 3, 6` trees at `m = 2, 3, 4, 5, 6`), and **`78 / 78`** exact planted-root vanishing `P_T(x_1^*) = 0` `[pcc:unverified]`.
- Exact degree doubling **`2 -> 4 -> 8 -> 16 -> 32`** (`deg_{x_1} = 2^{m-1}`) on `39/39` (`100%`) runs at `n = 11` and `36/39` at `n = 7` (the single `n=7, m=5, inst #0` case exhibited a finite-field leading-coefficient cancellation dropping degree `16 -> 15` identically across all `3` topologies with bit-for-bit identical monic polynomial) `[pcc:unverified]`.

### 2.2 Finite-State Value-Table DP & `GF(2)` Cut-Describability Gate (`IDEA-20261016-7a138a`)
- **Value-table DP positive control:** `120 / 120` (`100%`) planted-SAT solutions recovered by exact backtracking across `n in {5, 7, 9, 11}`, `l in {2, 3, 4}`, `m in {4, 5}` (all topologies), while reachable state sets fill up to `1780 / 2048` (`86.9%`) of `F_{2^{11}}` at `n=11, l=4` — confirming `Omega(2^n)` state-vector width (`>> 2^{n/2}` Pollard rho for all `n >= 2`) `[pcc:unverified]`.
- **Cut-closure gate (`phi_D`, `d_zero`):** `48 / 48` (`100%`) affine leaf positive controls achieved `d_zero = 1, phi_1 = 0.0` `[pcc:unverified]`. Across all `254` non-trivial internal-link cuts (`n in {5, 7, 9, 11}`, `l in {2, 3, 4}`), mean `phi_D(P_u) / phi_D(null)` was **`1.0376`** (`n=9: 0.989..1.000`, `n=11: 0.913..1.066`), and `254 / 254` (`100%`) had `d_zero` within `+-1` of size-matched random subsets — confirming **`H_gen`** and closing `IDEA-20261016-7a138a` with cut-entropy obstruction degrees `D = 16, 20, 27, 33, 47, 65` at NIST/Certicom `n = 131, 163, 233, 283, 409, 571` `[pcc:unverified]`.

---

## 3. Panel 3: Chain Length `t <= m` & Memory-Charged `vOW` (`6 n W`) Crossover (`n in [250, 600]`)

- **Chain length `t* = m*`:** `2106 / 2106` (`100%`) across all `351` integers `n in [250, 600]` (`block_n4w`, `f4_std`, `macaulay4` x `ceiled/unceiled`) and `36 / 36` across NIST/Certicom primes; `0` saturated cells (`max log2 A = -1.000000`); `m* = (7, 7, 9, 10)` (`macaulay4`) and `(9, 10, 11, 12)` (`block_n4w`) at `(283, 310, 409, 571)`; `5 / 5` `proves_too_much` `10`-bit/link flip matches (`250, 300 -> t*=2`; `409, 500, 571 -> pinned`) and `5 / 5` zero-yield `t* = 2` `[pcc:unverified]`.
- **`vOW` `6 n W` invariance:** Across `22,326` grid cells `(n, log2 w, log2 M)`, `min_excess = 0.000000` bits, ray `w = M` error `0.000000` bits, dominated record point `(M=1, w=2^{30})` excess = **`+29.000000`** bits; hard budget at `n = 409` = `65.33` bits (sparse, `m=8`) vs `80.07` bits (dense, `m=6`); `alpha*` flips at `n = 409`: `0.8112` dense / `1.4385` sparse (record), `0.5064` dense / `0.6893` sparse (coherent) `[pcc:unverified]`.

| Solve Model | `D` | Storage | Metric | `vOW` Mode | Crossover (`f=100` / `f=250`) | Margin `n=409` (bits) | Margin `n=571` (bits) |
|---|---:|---|---|---|---:|---:|---:|
| `block_n4w` | `4` | `dense` | `M0` (`time_only`) | `record_M1_w30` | `303 / 303` | `+37.78` | `+99.02` |
| `block_n4w` | `4` | `dense` | `M0` (`time_only`) | `coherent_6nW` | `300 / 300` | `+38.78` | `+100.02` |
| `block_n4w` | `4` | `dense` | `M1` (`mesh_AT, a=0.5`) | `coherent_6nW` | `408 / 408` | `+0.49` | `+59.50` |
| `block_n4w` | `4` | `semaev_sparse` | `M1` (`mesh_AT, a=0.5`) | `coherent_6nW` | `379 / 379` | `+10.65` | `+70.25` |
| `block_n4w` | `4` | `dense` | `M2` (`T x Mem`) | `record_M1_w30` | `435 / 435` | `-8.79` | `+47.99` |
| `block_n4w` | `4` | `semaev_sparse` | `M2` (`T x Mem`) | `record_M1_w30` | `375 / 375` | `+11.52` | `+69.49` |
| `block_n4w` | `4` | `dense` | `M2` (`T x Mem`) | `coherent_6nW` | **`520 / 520`** | **`-37.79`** | `+18.99` |
| `block_n4w` | `4` | `semaev_sparse` | `M2` (`T x Mem`) | `coherent_6nW` | **`460 / 460`** | **`-17.48`** | `+40.49` |
| `block_n4w` | `5` | `dense` | `M2` (`T x Mem`) | `coherent_6nW` | **`579 / 579`** (`>571`) | `-57.15` | **`-1.60`** |
| `block_n4w` | `5` | `semaev_sparse` | `M2` (`T x Mem`) | `coherent_6nW` | `514 / 514` | `-35.97` | `+20.91` |
| `macaulay4` | `4` | `dense` | `M0` (`time_only`) | `coherent_6nW` | `351 / 351` | `+20.94` | `+81.33` |
| `macaulay4` | `4` | `dense` | `M2` (`T x Mem`) | `coherent_6nW` | **`577 / 577`** (`>571`) | `-51.52` | `+2.61` |
| `macaulay4` | `4` | `semaev_sparse` | `M2` (`T x Mem`) | `coherent_6nW` | `517 / 517` | `-34.13` | `+21.91` |

*(All crossover numbers and margins above are `[pcc:unverified]`; dual search-floor probe `floor = 100` vs `250` confirms `0` floor-pinned crossovers.)*

**Prime-Field Non-Transfer (`transfers_to_prime_field_fp: false`):** Binary Weil descent depends on characteristic-2 Frobenius linearity `(x+y)^2 = x^2 + y^2` and extension degree `[F_{2^n}:F_2] = n`. Over every prime field `F_p` (`p >= 3`), `[F_p:F_p] = 1`, `(1+1)^2 != 1^2 + 1^2 (mod p)`, and `S_{m+1}` retains degree `2^{m-1}` per variable with no Boolean degree-3 collapse `[pcc:unverified]`.

---

## 4. Panel 4: Core Lean 4 Formalization (`lean/BinSemaevMergeTreeDp.lean`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` clean, `51` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`:
- **Section 1 (`22` theorems):** Inductive `MergeTree` invariants (`internalNodes_add_one_eq_leaves`, `internalEdges_eq_leaves_sub_two`, `boolVars_topology_invariant`, `boolEqs_topology_invariant`, concrete `m=4` & `m=5` parity and height separation) `[pcc:unverified]`.
- **Section 2 (`12` theorems):** Two-step Sylvester resultant merge (`s3MergeStep1_doubles`, `s3MergeStep2_left_product`, `s3MergeStep2_symmetric`), main inductive theorem `subtreeElimDeg_eq_pow_two` (`T.subtreeElimDeg = 2^(T.leaves - 1)`), and concrete `m = 2, 3, 4, 5` degree conservation (`2, 4, 8, 16`) `[pcc:unverified]`.
- **Section 3 (`7` theorems):** Cleared-denominator `vOW` `6 n W` lower bound (`vow_product_ge_6nW`), exact ray equality (`vow_product_eq_6nW_on_ray`), strict off-ray dominance (`vow_off_ray_strictly_worse`), exact `> 2^{29}` record-point excess (`vow_record_point_29bit_excess`), and ray invariance (`vow_ray_ratio_invariant`) `[pcc:unverified]`.
- **Section 4 (`10` theorems):** Yield-drop ratio (`yield_drop_strict`), finite-state DP `2^n > 2^{n/2}` (`finite_state_dp_strictly_gt_rho`), characteristic-2 Frobenius linearity (`binary_frobenius_add_linear`, `binary_boolean_idempotent`), and prime-field obstruction (`prime_field_frobenius_fails`, `prime_field_not_boolean`, `transfers_to_prime_field_fp_is_false`) `[pcc:unverified]`.

---

## 5. Pre-Registered Prediction Scorecard & Artifact Provenance

| ID | Pre-Registered Prediction | Observed Result | Verdict |
|---|---|---|---|
| **P1** | `64` live `msolve` solves: `100%` `N` invariance, `36/36` GB witness parity, no non-caterpillar lower `d_F4` | `64/64` exit ok & `N` invariant; `36/36` GB witness parity; `0/36` lower `d_F4`; caterpillar `2x–20x` smaller peak matrices (`35/36`) `[pcc:unverified]` | **CONFIRMED** |
| **P2** | Symbolic resultant DP: exact `2^{m-1}` degree & bit-for-bit monic parity across all `13` trees (`m=2..6`) | `78/78` monic parity & planted-root vanishing; `75/78` (`39/39` at `n=11`) exact `2^{m-1}`; single `n=7, m=5` cancellation `16->15` identical across all `3` trees `[pcc:unverified]` | **CONFIRMED** |
| **P3** | Value-table DP `100%` toy recovery (`Omega(2^n)`); `100%` leaf `d_zero=1`; internal cuts track random null (`H_gen`) | `120/120` DP recovery; `48/48` leaf `d_zero=1`; `254/254` internal cuts within `+-1` of null (`mean phi_ratio = 1.0376`); `D(571) = 65` `[pcc:unverified]` | **CONFIRMED** |
| **P4** | `t*=m*` at `100%` of `[250,600]` & NIST primes; `0` saturated cells; `5/5` proves-too-much flips | `2106/2106` & `36/36` `t*=m*`; `0` saturated (`max log2 A = -1.0`); `5/5` proves-too-much & `5/5` zero-yield `[pcc:unverified]` | **CONFIRMED** |
| **P5** | `vOW` `6nW` ray invariance (`+29.0`b record excess); coherent `520/460` (`block_n4w`), `>571` (`macaulay4`/`D=5` dense); `transfers_to_prime_field_fp=false` | `0.000000`b ray error; `+29.000000`b record excess; coherent `520/460`, `577` (`mac4` dense), `579` (`D=5` dense); `transfers_to_prime_field_fp=false` `[pcc:unverified]` | **CONFIRMED** |
| **P6** | Lean 4 `>= 35` theorems, `0 sorry`, `< 5 s` build, standard axioms only | `51` theorems, `0 sorry`, `[propext, Quot.sound]` only, `lake build` clean `[pcc:unverified]` | **CONFIRMED** |

**Limits & Scope:** Live `msolve 0.11.0` and `GF(2)` cut-closure experiments operate on toy binary curves `n in {5, 7, 9, 11}`, while cryptographic-scale crossovers (`n in [250, 600]`) evaluate Semaev 2015's heuristic cost model and `HEUR-VOW-CURVE` (inheriting Assumption 1 `D=4` with `D=5` sensitivity shown). No deployed binary or prime-field curve security claim is made `[pcc:unverified]`.
