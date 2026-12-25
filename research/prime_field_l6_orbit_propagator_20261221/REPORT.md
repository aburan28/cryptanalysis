# Equivariant Boolean Macaulay Orbit Propagator for Prime-Field `m = 3` Semaev Systems (`L6-ORBIT-PROPAGATOR-20261221`)

- **Study ID:** `L6-ORBIT-PROPAGATOR-20261221` (`crossmath-leadmix-20261220/L6-orbit-propagator`) `[pcc:unverified]`
- **Branch:** `research/prime-l6-orbit-propagator-20261221` `[pcc:unverified]`
- **Verdict:** **FALSIFIED / NEGATIVE (`C5` kill gate triggered)** — equivariant `G`-orbit clause learning (`G = S_3` and `G = S_3 x Z/BZ`) fires `2.51x` to `798.18x` (`>= 1.5x` in `48/48` cells) more valid target-transferable Macaulay clauses per conflict than `c5_plain_macaulay` at matched budget `K` and cuts CDCL conflicts by `2.46x` to `3.43x`, **but** `0%` of `x_R`-dependent Semaev clauses transfer across targets and `Z/BZ` index shifts are algebraically obstructed for fixed `x_R`, leaving pooled conflict exponent `e_norm = 0.9806` (`95%` CI `[0.9294, 1.0298]`, lower CI `>= 0.70`) and `D = 3` amortized operations at `798.69x` to `13,951.63x` `direct_semaev_enum` (`>= 100x`) `[pcc:unverified]`.

## 1. Executive Summary & Pre-Registered Falsifier Outcome

We tested lead `L6` (`crossmath-leadmix-20261220/L6-orbit-propagator`), which proposed equipping `C5 / MOON-2` ("Boolean Macaulay span as CDCL propagator") with an equivariant `G`-orbit canonizer and stabilizer-quotient propagator (`G = S_3` on general factor bases `V`, and `G = S_3 x Z/BZ` on arithmetic-progression / stride factor bases `P_j = [s_0 + j d] G`) on `m = 3` prime-field Semaev point-decomposition systems `S_3^(4)(x(P_{i_1}), x(P_{i_2}), x(P_{i_3}), x_R) = 0 (mod p)` `[pcc:unverified]`.

Across `24` frozen `(p, B, fb_mode)` cells (`p in {65537, 131101, 262147}`, `B in {8, 12, 16, 20}`, `D in {2, 3}`, `K in {16, 32, 64}`, `N_train = 16` training targets and `40` held-out evaluation targets per cell = `960` held-out target evaluations per `(D, K)` arm) `[pcc:unverified]`:

1. **Exact soundness & external `/usr/bin/cadical` parity (`P1` met):** `plain_cdcl`, `c5_plain_macaulay`, and `l6_orbit_equivariant` achieved `100%` (`960/960` per configuration, `0` mismatches) SAT/UNSAT parity with `direct_semaev_enum`, `100%` SAT witness verification `S_3^(4) == 0 (mod p)`, and `192/192` (`100%`) agreement with `/usr/bin/cadical` on exported DIMACS CNFs. Independent `A/A` seed replication gave conflict ratios `1.002624` (`plain_cdcl`) and `1.000255` (`l6_orbit_equivariant`) `[pcc:unverified]`.
2. **Positive control validation (`P4` met):** On `planted_symmetric_control` (where the 3-slot circular-distance constraint is genuinely `S_3 x Z/BZ`-invariant), `l6_orbit_equivariant` (`K = 16`) collapsed total CDCL conflicts by `16.69x` (`B = 8`), `37.63x` (`B = 12`), `37.15x` (`B = 16`), and `33.45x` (`B = 20`) vs `plain_cdcl` (`>= 5.0x` gate met at `4/4` sizes) with `160/160` (`100%`) SAT/UNSAT soundness `[pcc:unverified]`.
3. **Equal-budget propagator firing gain (`P3` met):** At matched model budget `K in {16, 32, 64}`, `l6_orbit_equivariant` fired `2.51x` to `798.18x` more valid target-transferable Macaulay clauses per conflict than `c5_plain_macaulay` across all `48/48` `(B, fb_mode, D, K)` cells (`6.10x` to `56.35x` at `K = 16` on `general_fb`; `10.83x` to `798.18x` at `K = 16` on `stride_fb`, where `floor(B/2) <= 10` orbit representatives cover `100%` of the `3 C(B, 2)` intra-slot At-Most-One syzygies) `[pcc:unverified]`.
4. **Why `L6` fails the `C5` kill gate (`P2`, `P5`, `P6` confirmed):**
   - **Zero cross-target `S_3` clause transfer:** `0` (`0.0%`) cross-slot `x_R`-dependent Semaev clauses are universally valid across distinct targets `x_R` (in both one-hot and binary-index encodings, where `383` and `3,954` empirical `16`-target survivors at `B = 8, 16` had `0` universally sound clauses). Unseparated `D = 3` empirical transfer accumulated `22,971` spurious clauses across the `24` cells and caused `217/480` (`45.21%`) false-UNSAT errors on held-out planted SAT targets `[pcc:unverified]`.
   - **`Z/BZ` shift obstruction on fixed `x_R`:** Applying `Z/BZ` shifts to fixed-target Semaev conflict nogoods caused `261/480` (`54.38%`) false-UNSAT failures on held-out SAT targets, empirically confirming our core Lean 4 obstruction theorem (`cyclic_shift_orbit_sound_for_all_targets_iff_x_constant`) `[pcc:unverified]`.
   - **Enumerative conflict exponent (`e_norm >= 0.70`):** Because only `S_3` slot symmetry (`|S_3| = 6`, independent of `B`) is sound on fixed-target nogoods, `l6_orbit_equivariant` cuts conflicts by a constant `2.46x` to `3.43x`, leaving pooled conflict exponent `e_norm = 0.9806` (`95%` CI `[0.9294, 1.0298]`, `general_fb` `1.0097` `[0.9563, 1.0681]`, `stride_fb` `0.9430` `[0.8560, 1.0299]`) and raw factor-base exponent `e_B = 2.7293` `[2.5868, 2.8662]` — well above the `< 0.70` threshold `[pcc:unverified]`.
   - **Operation overhead vs `direct_semaev_enum`:** Even at `D = 2`, `l6_orbit_equivariant` costs `3.26x` to `12.15x` online charged ops (`5.15x` to `17.46x` amortized) vs `direct_semaev_enum` (`c5_plain_macaulay` costs `11.11x` to `48.18x`); at `D = 3`, sparse `F_p` Macaulay RREF pushes amortized cost to `798.69x`–`13,951.63x` `direct_semaev_enum` (`>= 100x` kill gate) `[pcc:unverified]`.

## 2. Held-Out Scaling & Propagator Firing Results (`24` Cells, `120` Targets / Row)

Each row pools the `3` prime-order curves (`p in {65537, 131101, 262147}`, `r in {65167, 131113, 262111}`) at `40` held-out targets (`20` planted SAT + `20` random UNSAT) per curve (`120` targets per `(B, fb_mode)` row) at `K = 32` (and `K = 16` firing ratios shown alongside) `[pcc:unverified]`.

| B | Factor Base | plain_cdcl conflicts | C5 (D=2,K=32) conflicts | L6 (D=2,K=32) conflicts | plain / L6 gain | Fired/conf L6 / C5 (K=16) | Fired/conf L6 / C5 (K=32) | L6 D=2 amort ops / direct | L6 D=3 amort ops / direct |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `general_fb` | `37,588` | `36,008` | `15,303` | `2.46x` | `6.10x` | `4.90x` | `5.33x` | `798.87x` |
| `8` | `stride_fb` | `31,720` | `31,655` | `12,867` | `2.47x` | `10.83x` | `5.08x` | `5.76x` | `801.62x` |
| `12` | `general_fb` | `122,668` | `122,159` | `44,233` | `2.77x` | `16.10x` | `12.13x` | `7.38x` | `2,852.44x` |
| `12` | `stride_fb` | `104,794` | `105,023` | `35,311` | `2.97x` | `78.48x` | `30.32x` | `9.05x` | `2,999.14x` |
| `16` | `general_fb` | `296,955` | `295,451` | `102,999` | `2.88x` | `34.36x` | `8.55x` | `9.85x` | `6,746.21x` |
| `16` | `stride_fb` | `250,569` | `252,602` | `78,285` | `3.20x` | `314.71x` | `43.74x` | `12.73x` | `6,880.72x` |
| `20` | `general_fb` | `589,150` | `605,026` | `200,996` | `2.93x` | `56.35x` | `11.44x` | `13.21x` | `13,544.22x` |
| `20` | `stride_fb` | `485,078` | `484,384` | `141,590` | `3.43x` | `798.18x` | `102.65x` | `17.46x` | `13,951.63x` |

All table entries above achieved `120/120` (`100%`) SAT/UNSAT soundness against `direct_semaev_enum` `[pcc:unverified]`.

## 3. Conflict Scaling Exponents & Positive Control Contrast

| Arm / Configuration | e_norm vs C(B+2, 3) | 95% Bootstrap CI (e_norm) | e_B vs B | 95% Bootstrap CI (e_B) | C5 Gate (below 0.70) |
|:---|---:|:---|---:|:---|:---|
| `plain_cdcl` | `1.0754` | `[1.0242, 1.1318]` | `2.9937` | `[2.8512, 3.1505]` | **KILLED** `[pcc:unverified]` |
| `c5_plain_macaulay` (`D=2, K=32`) | `1.0893` | `[1.0337, 1.1432]` | `3.0324` | `[2.8775, 3.1826]` | **KILLED** `[pcc:unverified]` |
| `l6_orbit_equivariant` (`general_fb`) | `1.0097` | `[0.9563, 1.0681]` | `2.8101` | `[2.6609, 2.9721]` | **KILLED** `[pcc:unverified]` |
| `l6_orbit_equivariant` (`stride_fb`) | `0.9430` | `[0.8560, 1.0299]` | `2.6248` | `[2.3844, 2.8664]` | **KILLED** `[pcc:unverified]` |
| `l6_orbit_equivariant` (`pooled`) | `0.9806` | `[0.9294, 1.0298]` | `2.7293` | `[2.5868, 2.8662]` | **KILLED** `[pcc:unverified]` |

**Contrast with `planted_symmetric_control` (`G = S_3 x Z/BZ` invariant, `40` instances per `B`):**

| B | plain_cdcl conflicts | C5 (K=16) conflicts | L6 (K=16) conflicts | plain / L6 collapse | Soundness |
|---:|---:|---:|---:|---:|---:|
| `8` | `10,680` | `9,260` | `640` | `16.69x` | `40/40` `[pcc:unverified]` |
| `12` | `36,120` | `33,560` | `960` | `37.63x` | `40/40` `[pcc:unverified]` |
| `16` | `84,700` | `84,240` | `2,280` | `37.15x` | `40/40` `[pcc:unverified]` |
| `20` | `164,560` | `164,240` | `4,920` | `33.45x` | `40/40` `[pcc:unverified]` |

When the underlying 3-slot constraint is genuinely `S_3 x Z/BZ`-invariant, every learned clause expands across up to `6 B` group images (`48` to `120` triples per orbit at `B = 8..20`), collapsing conflicts by `16.69x` to `37.63x` `[pcc:unverified]`. On prime-field `S_3^(4)(x(P_{i_1}), x(P_{i_2}), x(P_{i_3}), x_R) = 0`, even when `P_j = [s_0 + j d] G` is a discrete-log progression, the rational map `j -> x([s_0 + j d] G) mod p` is non-constant and nonlinear, destroying `Z/BZ` invariance of `S_3^(4) = 0` for fixed `x_R` `[pcc:unverified]`.

## 4. Formal Verification (Core Lean 4) & Otto Audit

- **Core Lean 4 (`lean/EquivariantPropagator.lean`, `leanprover/lean4:v4.34.1`, zero Mathlib, `0` sorry, `21` theorems verified with standard axioms only):**
  1. `evalLit_equivariant` & `evalClause_equivariant`: proves `evalClause (actClause A g c) v = evalClause c (actAssign A (A.inv g) v)` (zero axioms).
  2. `orbit_propagation_sound`, `semaev3_swap12`, `semaev3_swap23`, `elemSym_swap12`, `elemSym_swap23`, and `semaev_s3_orbit_sound`: proves full `G`-orbit propagation soundness for any `G`-invariant system and instantiates `S_3` slot-permutation soundness on `m = 3` Boolean indicator Semaev systems.
  3. `forbidIndex_sound_iff`, `cyclic_shift_orbit_sound_iff_pred_constant`, and `cyclic_shift_orbit_sound_for_all_targets_iff_x_constant`: proves that cyclic index-shift clause orbits `i -> (i + 1) mod B` are sound for fixed-target matching across `x_R` if and only if the coordinate map `i -> x(P_i)` is constant on `Fin B`.
- **Otto Lab (`otto_lab/`):** `40` hash-chained ledger entries covering `question`, corroborated `hypothesis_firing` (`supported` + zero-mismatch validator replay), `hypothesis_killgate` (`refuted` under passing positive and negative controls), accepted `V0-certificate` (`lake build` + `21`-theorem axiom audit) and `V1-lean` (`equivariant_orbit_sound`, zero axioms) claims, and distilled `observation` + `dead_end` facts (`otto audit --reverify` exit `0`) `[pcc:unverified]`.

## 5. Pre-Registered Prediction Scorecard & Closure

- **P1 (`100%` soundness & CaDiCaL parity):** **CONFIRMED** (`960/960` per arm, `192/192` CaDiCaL) `[pcc:unverified]`.
- **P2 (`0%` cross-slot Semaev transfer & `Z/BZ` obstruction):** **CONFIRMED** (`0` universal cross-slot Semaev clauses; `217/480` unseparated `D=3` false-UNSATs; `261/480` `Z/BZ`-shift false-UNSATs) `[pcc:unverified]`.
- **P3 (`>= 1.5x` transferable clauses fired per conflict at equal `K`):** **CONFIRMED** (`2.51x` to `798.18x` across `48/48` cells) `[pcc:unverified]`.
- **P4 (`>= 5.0x` positive control collapse):** **CONFIRMED** (`16.69x` to `37.63x`) `[pcc:unverified]`.
- **P5 (`e_norm` lower CI `>= 0.70`, `C5` kill gate fires):** **CONFIRMED** (pooled `e_norm` lower CI `0.9294 >= 0.70`) `[pcc:unverified]`.
- **P6 (`D = 3` amortized ops `>= 100x` direct enum & `A/A` inside `[0.85, 1.15]`):** **CONFIRMED** (`798.69x` to `13,951.63x` at `D = 3`; `A/A = 1.0026` / `1.0003`) `[pcc:unverified]`.

**Decision:** Close `crossmath-leadmix-20261220/L6-orbit-propagator` as **negative / dead end** for prime-field ECDLP decomposition (`direct_semaev_enum` remains `3.26x` to `12.15x` cheaper than online `L6` and avoids the `O(B^3)` enumerative conflict wall only via algebraic change of model, not Boolean group-orbit CDCL propagation) `[pcc:unverified]`.
