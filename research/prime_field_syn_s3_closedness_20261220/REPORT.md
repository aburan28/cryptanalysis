# SYN-S3 Report: No-Wrap Closedness Screen Across Six Factor-Base Presentations (`SYN-S3-20261220`)

- **Study ID:** `SYN-S3-20261220`
- **Branch:** `research/prime-syn-s3-closedness-20261220`
- **Verdict:** **Instrument confirmation (no sub-degree-4 closure lead); falsifier NOT fired** `[pcc:unverified]`.
- **Standing:** Public synthetic toy curves over `F_2689` and `F_6529` only. Every empirical rank, kernel dimension, and closedness depth carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted (no coordinate-input ECDLP solver is built).

## 1. Executive Summary

We executed the frozen protocol (`PROTOCOL.md`) and predictions (`PREDICTIONS.md`, frozen at commit `a74feeba05`) for `LEAD-SYN-S3`, measuring exact Gaussian-elimination rank, left-kernel dimension, and variable-multiplication closedness of the no-wrap ideal space `W_D` for the `m = 2` Semaev summation polynomial `S_3(x_1, x_2, x_R) = 0` across all six presentations (`kummer`, `coset`, `dense_t0`, `map_image`, `dickson`, `random`), factor-base depths `t in {3, 4, 5}` (`|V| in {8, 16, 32}`, `|Z_cl| in {64, 256, 1024}`), degrees `D in {2, 3, 4, 5}`, two primes `p in {2689, 6529}` (`128 | (p - 1)`), and two independent seeded target abscissae per cell (`288` primary cells plus `64` control cells) `[pcc:unverified]`.

**Key findings:**
1. **All four tower presentations (`kummer`, `coset`, `dickson`, `map_image`) stay strictly non-closed through `D = 5` at `t = 3, 4, 5`** (`0` closed cells in `192` tower cells; **P1 confirmed**, falsifier **not fired**) `[pcc:unverified]`.
2. **Exact Boolean-cube combinatorial law with zero prime/seed/presentation variance:** Across every prime (`2689`, `6529`), every seed (`0`, `1`), and all four tower presentations — as well as the random degree-2 `null_ctrl_kummer` control — the evaluation matrix `M_D` has exact rank `sum_{k=0}^{D-2} C(2t, k)` and variable-multiplication rank gain `C(2t, D - 1)` `[pcc:unverified]`. At `t = 5` (`2t = 10`, `|Z_cl| = 1024`), `rank(M_D) = 1, 11, 56, 176` and `rank_gain = 10, 45, 120, 210` for `D = 2, 3, 4, 5`, leaving `848` dimensions unspanned at `D = 5` and forcing closure only at `D_close = 2t + 2 = 12` `[pcc:unverified]`.
3. **Exact closing-equation kernel signature (`P3 confirmed`):** All four tower presentations exhibit `kernel_dim = 0` at `D in {2, 3}`, `kernel_dim = 2` at `D = 4` (from the two omitted degree-2 top-level closing equations `y_{1,t-1}^2 = c_top` and `y_{2,t-1}^2 = c_top`), and `kernel_dim = 4t + 2` at `D = 5` (`14, 18, 22` for `t = 3, 4, 5`) `[pcc:unverified]`.
4. **`dense_t0` and `random` (`P2 confirmed`):** At the `t = 0` (`|V| = 1`) positive control, `dense_t0` closes at `D = 4` (`rank = 1`, `rank_gain = 0`) `[pcc:unverified]`. For `t in {3, 4, 5}`, both `dense_t0` and `random` have `rank = 0` (`D = 2, 3`), `rank = 1` (`D = 4`, `rank_gain = 2`), `rank = 3` (`D = 5`, `rank_gain = 3`), `kernel_dim = 0`, and stay non-closed through `D = 5` (tracking the Macaulay bound `4 + 2(|V| - 1)`) `[pcc:unverified]`.
5. **All controls, Otto audit, and Lean 4 formalization pass:** `0` identity violations across all `352` cells; both positive controls (`dense_t0` at `t = 0`, `kummer` at `t = 1`) close at `D = 4`; Otto harness `judge` returns `supported` with `otto audit` passing (`60` entries, chain intact); and core Lean 4 `lean/NowrapClosed.lean` builds cleanly with `0 sorry` and standard axiom `[Quot.sound]` only `[pcc:unverified]`.

## 2. Synthetic Curves & Frozen Parameters

| Prime `p` | `(p - 1) / 128` | Curve `y^2 = x^3 + 3x + b` | Prime order `n = #E(F_p)` | Ordinary (`n != p`) | Non-special (`j != 0, 1728`) |
| --- | --- | --- | --- | --- | --- |
| `2689` | `21` | `y^2 = x^3 + 3x + 19` | `2731` | yes | yes |
| `6529` | `51` | `y^2 = x^3 + 3x + 3` | `6469` | yes | yes |

All `288` primary cells (`6` presentations x `3` depths x `4` degrees x `2` primes x `2` seeds) and `64` control cells had `0` step-equation or Semaev evaluation identity violations `[pcc:unverified]`.

## 3. Exact Evaluation-Matrix Results (`p in {2689, 6529}`, `seed_idx in {0, 1}`)

Every `(presentation, t, D)` entry below is bit-for-bit identical across both primes (`2689`, `6529`) and both independent target seeds (`0`, `1`) `[pcc:unverified]`.

### 3.1 Tower Presentations (`kummer`, `coset`, `dickson`, `map_image`) — Identical Exact Ranks

| Depth `t` (`|Z_cl|`) | Degree `D` | Rows `|W_D|` | `rank(M_D)` | `kernel_dim` | `expanded_rank` | `rank_gain` | `is_closed` | Exact Formula |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `3` (`64`) | `2` | `1` | `1` | `0` | `7` | `6` | `false` | `C(6,0) = 1`, gain `C(6,1) = 6` |
| `3` (`64`) | `3` | `7` | `7` | `0` | `22` | `15` | `false` | `sum_{k<=1} C(6,k) = 7`, gain `15` |
| `3` (`64`) | `4` | `24` | `22` | `2` | `42` | `20` | `false` | `sum_{k<=2} C(6,k) = 22`, ker `2` |
| `3` (`64`) | `5` | `56` | `42` | `14` | `57` | `15` | `false` | `sum_{k<=3} C(6,k) = 42`, ker `14` |
| `4` (`256`) | `2` | `1` | `1` | `0` | `9` | `8` | `false` | `C(8,0) = 1`, gain `C(8,1) = 8` |
| `4` (`256`) | `3` | `9` | `9` | `0` | `37` | `28` | `false` | `sum_{k<=1} C(8,k) = 9`, gain `28` |
| `4` (`256`) | `4` | `39` | `37` | `2` | `93` | `56` | `false` | `sum_{k<=2} C(8,k) = 37`, ker `2` |
| `4` (`256`) | `5` | `111` | `93` | `18` | `163` | `70` | `false` | `sum_{k<=3} C(8,k) = 93`, ker `18` |
| `5` (`1024`) | `2` | `1` | `1` | `0` | `11` | `10` | `false` | `C(10,0) = 1`, gain `C(10,1) = 10` |
| `5` (`1024`) | `3` | `11` | `11` | `0` | `56` | `45` | `false` | `sum_{k<=1} C(10,k) = 11`, gain `45` |
| `5` (`1024`) | `4` | `58` | `56` | `2` | `176` | `120` | `false` | `sum_{k<=2} C(10,k) = 56`, ker `2` |
| `5` (`1024`) | `5` | `198` | `176` | `22` | `386` | `210` | `false` | `sum_{k<=3} C(10,k) = 176`, ker `22` |

### 3.2 Unfactored Presentations (`dense_t0`, `random`) and Calibration Controls

| Arm / Control | Depth `t` (`|Z_cl|`) | `D = 2` rank | `D = 3` rank | `D = 4` rank (`gain`, `ker`) | `D = 5` rank (`gain`, `ker`) | First Closure `D_close` |
| --- | --- | --- | --- | --- | --- | --- |
| `dense_t0` | `3, 4, 5` (`64..1024`) | `0` | `0` | `1` (`2`, `0`) | `3` (`3`, `0`) | `> 5` (Macaulay `4 + 2(|V|-1)`) |
| `random` | `3, 4, 5` (`64..1024`) | `0` | `0` | `1` (`2`, `0`) | `3` (`3`, `0`) | `> 5` (Macaulay `4 + 2(|V|-1)`) |
| `pos_ctrl_dense_t0` | `0` (`1`) | `0` | `0` | `1` (`0`, `0`) | `1` (`0`, `2`) | **`4`** (positive control pass) |
| `pos_ctrl_kummer_t1` | `1` (`4`) | `1` | `3` | `4` (`0`, `2`) | `4` (`0`, `6`) | **`4`** (positive control pass) |
| `null_ctrl_kummer` | `5` (`1024`) | `1` | `11` | `56` (`120`, `2`) | `176` (`210`, `22`) | `> 5` (matches `S_3` exactly) |

## 4. Otto Harness Verification & Lean 4 Formalization

- **Otto Lab (`otto_lab/`):** Recorded `question` (`sha256:8e2320ec...`), pinned `run_arm.py` (`sha256:78b00c77...`), executed `28` completed runs across `7` arms (`dense_t0`, `kummer`, `coset`, `dickson`, `map_image`, `random`, `aa_control`) x `4` seeds, judged `supported` (`decision_id: sha256:4a218570...`; negative control `aa_control` `effect_ppm = 0`; all four towers `effect_ppm = +69000000`, `840` vs `12`), and passed `otto audit` (`60 entries`, chain intact, every decision re-derived) `[pcc:unverified]`.
- **Lean 4 (`lean/NowrapClosed.lean`):** Core Lean 4 (`v4.34.1`, zero external dependencies, `0 sorry`). Formalizes `varClosed_imp_monoClosed` (induction on monomial degree `m.length`), `varClosed_imp_ideal` (closure under all polynomials `P`), and `varClosed_imp_powClosed` (closure under variable powers `x_i^k`). Axiom check reports `[Quot.sound]` only `[pcc:unverified]`.

## 5. Interpretation & Scope Limits

On the tested `m = 2` Semaev `S_3` systems over `F_2689` and `F_6529`, none of the four algebraic tower presentations (`kummer`, `coset`, `dickson`, `map_image`) exhibits any rank collapse relative to a generic degree-2 polynomial (`null_ctrl_kummer`). Their no-wrap evaluation spaces match the exact Boolean-cube rank `sum_{k<=D-2} C(2t, k)` with `rank_gain = C(2t, D - 1) > 0` through `D = 5`, so the closure-free necessary criterion is satisfied without triggering the low-degree closure falsifier `[pcc:unverified]`. This experiment is a finite toy-field structural screen only and makes no claim on cryptographic-size ECDLP or sub-rho solving cost `[pcc:unverified]`.
