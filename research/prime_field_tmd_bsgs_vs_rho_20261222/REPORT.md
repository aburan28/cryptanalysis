# Report: TMD-BSGS-VS-RHO-20261222

Date: 2026-12-22
Branch: `research/prime-tmd-bsgs-vs-rho-20261222`
Directory: `research/prime_field_tmd_bsgs_vs_rho_20261222/`
Status: **Complete** (Otto-audited, Lean-4-proved, falsifier **TRIGGERED** at `24–26` bits `[pcc:unverified]`)

## 1. Executive Summary

We mapped the exact empirical memory-time tradeoff curve `T(M)` for **cold single-instance ECDLP** (zero precomputed advice table, full prime-order group without negation map `{X, -X}`) across four ordinary (`j != 0, 1728`) prime-order curves `p in {20, 22, 24, 26}` bits (`48` blind solves/cell × `2` independent streams `A` and `A'` = **`1,920` blind solves total** `[pcc:unverified]`). All five arms shared the exact same `W = 16` Montgomery batch inversion over affine Weierstrass points.

- **Exact recovery:** **`1,920 / 1,920`** (`100.000%` `[pcc:unverified]`) verified `[x]G == Q` across all `40` cells.
- **Pre-registered falsifier verdict:** **TRIGGERED** `[pcc:unverified]`. At both `24` and `26` bits, **`bsgs_m1_4`** (`M = floor(sqrt(n) / 4)`) beat `cyclefree_pollard_rho` (`W = 16`) in **both** pooled cold `ops30` and wall-clock `ns/solve` with `100%` `[x]G == Q`:
  - `c24` `bsgs_m1_4`: `72,318.6` vs `158,188.0` `ops30` (**`0.457x`** `[pcc:unverified]`), `397.2 us` vs `569.2 us` (**`0.698x`** `[pcc:unverified]`).
  - `c26` `bsgs_m1_4`: `142,973.0` vs `223,699.9` `ops30` (**`0.639x`** `[pcc:unverified]`), `775.7 us` vs `907.3 us` (**`0.855x`** `[pcc:unverified]`).
  - `bsgs_m1_16` (`M = floor(sqrt(n) / 16)`) did **not** trigger at `24` bits (`1.617x` `ops30`, `2.542x` wall `[pcc:unverified]`) or `26` bits (`2.274x` `ops30`, `3.122x` wall `[pcc:unverified]`).
- **Root-cause mechanism:** Cold single-instance `cyclefree_pollard_rho` must construct its `32`-branch `r`-adding table `R_k = [u_k]G + [v_k]Q` and `W = 16` lane starts (`96` full scalar multiplications `~ 90k–115k ops30` `[pcc:unverified]`), inflating effective cold `ops30/step` from `~7.7` steady-state to **`62.03` (`c20`), `36.22` (`c22`), `24.44` (`c24`), and `16.26` (`c26`)** `[pcc:unverified]`. In pure walk steps (`c = E[steps] / sqrt(n)`), `cyclefree_pollard_rho` (**`1.580–1.689`** `[pcc:unverified]`) already outperforms `bsgs_m1_4` (**`2.241–2.361`** `[pcc:unverified]`) at every tested curve, and the `ops30` ratio `bsgs_m1_4 / rho` rises monotonically (`0.186x -> 0.309x -> 0.457x -> 0.639x` `[pcc:unverified]`), crossing `1.0x` shortly above `26` bits.
- **`T * M` invariance:** Giant-step product `T_giant * M / n` holds constant at **`0.496–0.527`** `[pcc:unverified]` across all four `c_M in {1/16, 1/4, 1, 4}` and all four curves (theory `0.500`). Total-step product `T_total * M / n` tracks `0.50 + c_M^2` (`0.502–0.531`, `0.560–0.589`, `1.497–1.526`, `16.492–16.511` `[pcc:unverified]`).
- **Balanced BSGS AM-GM minimum:** `bsgs_m1` (`c_M = 1`) achieves the lowest `mean_steps`, `mean_ops30`, and `mean_wall_ns` among all four BSGS arms at every bit size (`c = 1.497–1.526` `[pcc:unverified]`, matching theory `1.500`).

## 2. Pooled Empirical Results (Stream A + Stream A', `n = 96` solves/row)

| Curve | Arm | `M` / `dp` | `c = steps/sqrt(n)` | `ops30` | `ops30/rho` | `ops30/step` | Wall (`us/solve`) | `wall/rho` | Mem (`B`) | `TM_g / n` | `TM_t / n` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `c20` | `bsgs_m1_16` | `64` | `8.027` `[pcc:unverified]` | `64,342.6` `[pcc:unverified]` | `0.635x` `[pcc:unverified]` | `7.83` `[pcc:unverified]` | `379.0` `[pcc:unverified]` | `1.212x` `[pcc:unverified]` | `1,536` `[pcc:unverified]` | `0.498` `[pcc:unverified]` | `0.502` `[pcc:unverified]` |
| `c20` | `bsgs_m1_4` | `256` | `2.241` `[pcc:unverified]` | `18,859.6` `[pcc:unverified]` | `0.186x` `[pcc:unverified]` | `8.22` `[pcc:unverified]` | `103.9` `[pcc:unverified]` | `0.332x` `[pcc:unverified]` | `6,144` `[pcc:unverified]` | `0.498` `[pcc:unverified]` | `0.560` `[pcc:unverified]` |
| `c20` | `bsgs_m1` | `1024` | `1.497` `[pcc:unverified]` | `13,085.1` `[pcc:unverified]` | `0.129x` `[pcc:unverified]` | `8.53` `[pcc:unverified]` | `55.1` `[pcc:unverified]` | `0.176x` `[pcc:unverified]` | `24,576` `[pcc:unverified]` | `0.497` `[pcc:unverified]` | `1.497` `[pcc:unverified]` |
| `c20` | `bsgs_m4` | `4096` | `4.123` `[pcc:unverified]` | `33,823.5` `[pcc:unverified]` | `0.334x` `[pcc:unverified]` | `8.01` `[pcc:unverified]` | `130.0` `[pcc:unverified]` | `0.416x` `[pcc:unverified]` | `98,304` `[pcc:unverified]` | `0.496` `[pcc:unverified]` | `16.492` `[pcc:unverified]` |
| `c20` | `cyclefree_pollard_rho` | `dp=5` | `1.596` `[pcc:unverified]` | `101,360.9` `[pcc:unverified]` | `1.000x` `[pcc:unverified]` | `62.03` `[pcc:unverified]` | `312.7` `[pcc:unverified]` | `1.000x` `[pcc:unverified]` | `1,605` `[pcc:unverified]` | — | — |
| `c22` | `bsgs_m1_16` | `127` | `8.559` `[pcc:unverified]` | `136,112.9` `[pcc:unverified]` | `1.086x` `[pcc:unverified]` | `7.76` `[pcc:unverified]` | `793.9` `[pcc:unverified]` | `1.782x` `[pcc:unverified]` | `3,048` `[pcc:unverified]` | `0.527` `[pcc:unverified]` | `0.531` `[pcc:unverified]` |
| `c22` | `bsgs_m1_4` | `511` | `2.361` `[pcc:unverified]` | `38,664.4` `[pcc:unverified]` | `0.309x` `[pcc:unverified]` | `8.00` `[pcc:unverified]` | `214.6` `[pcc:unverified]` | `0.482x` `[pcc:unverified]` | `12,264` `[pcc:unverified]` | `0.527` `[pcc:unverified]` | `0.589` `[pcc:unverified]` |
| `c22` | `bsgs_m1` | `2047` | `1.526` `[pcc:unverified]` | `25,651.5` `[pcc:unverified]` | `0.205x` `[pcc:unverified]` | `8.21` `[pcc:unverified]` | `110.1` `[pcc:unverified]` | `0.247x` `[pcc:unverified]` | `49,128` `[pcc:unverified]` | `0.527` `[pcc:unverified]` | `1.526` `[pcc:unverified]` |
| `c22` | `bsgs_m4` | `8188` | `4.130` `[pcc:unverified]` | `66,707.9` `[pcc:unverified]` | `0.532x` `[pcc:unverified]` | `7.89` `[pcc:unverified]` | `305.7` `[pcc:unverified]` | `0.686x` `[pcc:unverified]` | `196,512` `[pcc:unverified]` | `0.526` `[pcc:unverified]` | `16.511` `[pcc:unverified]` |
| `c22` | `cyclefree_pollard_rho` | `dp=6` | `1.689` `[pcc:unverified]` | `125,327.9` `[pcc:unverified]` | `1.000x` `[pcc:unverified]` | `36.22` `[pcc:unverified]` | `445.4` `[pcc:unverified]` | `1.000x` `[pcc:unverified]` | `1,698` `[pcc:unverified]` | — | — |
| `c24` | `bsgs_m1_16` | `256` | `8.085` `[pcc:unverified]` | `255,835.8` `[pcc:unverified]` | `1.617x` `[pcc:unverified]` | `7.72` `[pcc:unverified]` | `1,446.9` `[pcc:unverified]` | `2.542x` `[pcc:unverified]` | `6,144` `[pcc:unverified]` | `0.501` `[pcc:unverified]` | `0.505` `[pcc:unverified]` |
| `c24` | `bsgs_m1_4` | `1024` | `2.256` `[pcc:unverified]` | `72,318.6` `[pcc:unverified]` | `0.457x` `[pcc:unverified]` | `7.83` `[pcc:unverified]` | `397.2` `[pcc:unverified]` | `0.698x` `[pcc:unverified]` | `24,576` `[pcc:unverified]` | `0.501` `[pcc:unverified]` | `0.564` `[pcc:unverified]` |
| `c24` | `bsgs_m1` | `4096` | `1.501` `[pcc:unverified]` | `48,634.8` `[pcc:unverified]` | `0.307x` `[pcc:unverified]` | `7.91` `[pcc:unverified]` | `216.3` `[pcc:unverified]` | `0.380x` `[pcc:unverified]` | `98,304` `[pcc:unverified]` | `0.501` `[pcc:unverified]` | `1.501` `[pcc:unverified]` |
| `c24` | `bsgs_m4` | `16384` | `4.125` `[pcc:unverified]` | `131,322.9` `[pcc:unverified]` | `0.830x` `[pcc:unverified]` | `7.77` `[pcc:unverified]` | `655.2` `[pcc:unverified]` | `1.151x` `[pcc:unverified]` | `393,216` `[pcc:unverified]` | `0.501` `[pcc:unverified]` | `16.496` `[pcc:unverified]` |
| `c24` | `cyclefree_pollard_rho` | `dp=6` | `1.580` `[pcc:unverified]` | `158,188.0` `[pcc:unverified]` | `1.000x` `[pcc:unverified]` | `24.44` `[pcc:unverified]` | `569.2` `[pcc:unverified]` | `1.000x` `[pcc:unverified]` | `3,200` `[pcc:unverified]` | — | — |
| `c26` | `bsgs_m1_16` | `511` | `8.054` `[pcc:unverified]` | `508,647.4` `[pcc:unverified]` | `2.274x` `[pcc:unverified]` | `7.71` `[pcc:unverified]` | `2,832.4` `[pcc:unverified]` | `3.122x` `[pcc:unverified]` | `12,264` `[pcc:unverified]` | `0.499` `[pcc:unverified]` | `0.502` `[pcc:unverified]` |
| `c26` | `bsgs_m1_4` | `2047` | `2.245` `[pcc:unverified]` | `142,973.0` `[pcc:unverified]` | `0.639x` `[pcc:unverified]` | `7.78` `[pcc:unverified]` | `775.7` `[pcc:unverified]` | `0.855x` `[pcc:unverified]` | `49,128` `[pcc:unverified]` | `0.499` `[pcc:unverified]` | `0.561` `[pcc:unverified]` |
| `c26` | `bsgs_m1` | `8191` | `1.498` `[pcc:unverified]` | `96,109.4` `[pcc:unverified]` | `0.430x` `[pcc:unverified]` | `7.83` `[pcc:unverified]` | `495.2` `[pcc:unverified]` | `0.546x` `[pcc:unverified]` | `196,584` `[pcc:unverified]` | `0.498` `[pcc:unverified]` | `1.498` `[pcc:unverified]` |
| `c26` | `bsgs_m4` | `32764` | `4.124` `[pcc:unverified]` | `261,541.9` `[pcc:unverified]` | `1.169x` `[pcc:unverified]` | `7.74` `[pcc:unverified]` | `1,487.4` `[pcc:unverified]` | `1.639x` `[pcc:unverified]` | `786,336` `[pcc:unverified]` | `0.498` `[pcc:unverified]` | `16.497` `[pcc:unverified]` |
| `c26` | `cyclefree_pollard_rho` | `dp=7` | `1.680` `[pcc:unverified]` | `223,699.9` `[pcc:unverified]` | `1.000x` `[pcc:unverified]` | `16.26` `[pcc:unverified]` | `907.3` `[pcc:unverified]` | `1.000x` `[pcc:unverified]` | `3,384` `[pcc:unverified]` | — | — |

## 3. Falsifier Evaluation (`24–26` bits, Pooled Stream A + Stream A')

Frozen rule (`PROTOCOL.md` §6): *Any `bsgs` arm with `M <= sqrt(n)/4` beats `cyclefree_pollard_rho` in pooled cold `ops30` AND wall-clock `ns/solve` at `24–26` bits with `100%` `[x]G == Q`.*

| Curve | BSGS Arm | `pooled_bsgs_ops30` | `pooled_rho_ops30` | Ratio | `pooled_bsgs_wall_us` | `pooled_rho_wall_us` | Ratio | Recovery | Triggered |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `c24` | `bsgs_m1_16` | `255,835.8` `[pcc:unverified]` | `158,188.0` `[pcc:unverified]` | `1.617x` `[pcc:unverified]` | `1,446.9` `[pcc:unverified]` | `569.2` `[pcc:unverified]` | `2.542x` `[pcc:unverified]` | `96/96` `[pcc:unverified]` | `false` |
| `c24` | `bsgs_m1_4` | `72,318.6` `[pcc:unverified]` | `158,188.0` `[pcc:unverified]` | `0.457x` `[pcc:unverified]` | `397.2` `[pcc:unverified]` | `569.2` `[pcc:unverified]` | `0.698x` `[pcc:unverified]` | `96/96` `[pcc:unverified]` | **`true`** |
| `c26` | `bsgs_m1_16` | `508,647.4` `[pcc:unverified]` | `223,699.9` `[pcc:unverified]` | `2.274x` `[pcc:unverified]` | `2,832.4` `[pcc:unverified]` | `907.3` `[pcc:unverified]` | `3.122x` `[pcc:unverified]` | `96/96` `[pcc:unverified]` | `false` |
| `c26` | `bsgs_m1_4` | `142,973.0` `[pcc:unverified]` | `223,699.9` `[pcc:unverified]` | `0.639x` `[pcc:unverified]` | `775.7` `[pcc:unverified]` | `907.3` `[pcc:unverified]` | `0.855x` `[pcc:unverified]` | `96/96` `[pcc:unverified]` | **`true`** |

## 4. Lean 4 Formalization (`lean/BsgsAmGm.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` clean, `0 sorry`, standard axioms only: `[propext, Quot.sound]`):

1. `am_gm_gap_nat_le`: `(M^2 + n)^2 = 4 * M^2 * n + (M^2 - n)^2` for `n <= M^2`.
2. `am_gm_gap_nat_ge`: `(M^2 + n)^2 = 4 * M^2 * n + (n - M^2)^2` for `M^2 <= n`.
3. `am_gm_bsgs`: `4 * M^2 * n <= (M^2 + n)^2` for all `M, n : Nat` (i.e., `M + n/M >= 2 * sqrt(n)`).
4. `am_gm_eq_iff`: `(M^2 + n)^2 = 4 * M^2 * n <-> M^2 = n`.
5. `imbalanced_strictly_worse`: `M^2 != n -> 4 * M^2 * n < (M^2 + n)^2`.
6. `sub_quarter_strictly_suboptimal`: `0 < M -> 16 * M^2 <= n -> 4 * M^2 * n < (M^2 + n)^2`.
7. `am_gm_bsgs_avg`: `8 * M^2 * n <= (2 * M^2 + n)^2` (average-case BSGS floor `M + n/(2M) >= sqrt(2n)`).

## 5. Reproducibility & Artifacts

- **Frozen Commit 1:** `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `docs/ACTIVE.md`.
- **Rust harness:** `native/src/main.rs` (`#![forbid(unsafe_code)]`, zero deps, `cargo test --release` 4/4 pass, `cargo clippy --all-targets -- -D warnings` 0 warnings).
- **Raw measurements:** `results/measurements.json` (`1,920 / 1,920` verified `[pcc:unverified]`).
- **Otto audit:** `otto_lab/` checked by `/home/adamburan/work/otto/bin/otto audit --reverify` (`status: accept`, `score: 1920` `[pcc:unverified]`).
- **Figure & PDF:** `REPORT.svg` and `REPORT.pdf` (both `< 64 KiB`), rendered by `render_report.py`.
- Zero `PCC-*` IDs minted; all empirical figures tagged `[pcc:unverified]`.
