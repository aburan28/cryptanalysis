# BIN-HYBRID-GUESS-E8-20261225: Binary Hybrid Guess-and-Determine `k*(l)` Scaling Audit & Stretch Cell `E8 = (3, 22, 8)`

**Lead:** `LEAD-ICE-hybrid-guess-determine-l7` | **Study ID:** `BIN-HYBRID-GUESS-E8-20261225` | **Verdict:** `S_LIN_LEAD_CLOSED` `[pcc:unverified]`
**Prime-field transfer:** `transfers_to_prime_field_fp: false` | **Controls:** `100%` passed (`22/22` live `msolve 0.11.0` parity, `0/9` false-UNSAT) `[pcc:unverified]`

## 1. Executive Decision

This study resolves the binary decision gate on `LEAD-ICE-hybrid-guess-determine-l7` (`dreg_hybrid_e8_20261118` stretch cell `E8 = (m, n, l) = (3, 22, 8)`). Using a zero-dependency `#![forbid(unsafe_code)]` Rust degree-4 Boolean F4 refutation engine cross-verified against `msolve 0.11.0` over `F_2[x]/(x^2 + x)`, we measured the exact minimum number of fixed variables `k*` required under rule `R1+ = [l-1, 2l-1, 3l-1, l-2, 2l-2, 3l-2]` so every branch of an UNSAT chained `m = 3` Weil-descended binary Semaev system refutes at degree `<= 4` across `l in {4, 5, 6, 7, 8}` `[pcc:unverified]`.

- **Measured scaling ladder `kappa(l) = max k*(l)`:** `kappa(4) = 0`, `kappa(5) = 0`, `kappa(6) = 0`, `kappa(7) = 2`, and **`kappa(8) >= 4`** (`7/8` UNSAT draws at `E8 = (3, 22, 8)` fail all `k <= 3`, with `mean >= 3.50`, `median >= 4.0`, and empirical slope `2.0` fixed variables per `+1` bit of `l` from `l = 6` to `l = 8`) `[pcc:unverified]`.
- **Outcome of the binary gate:** Hypothesis `S_const` (`kappa(8) <= 2`) is rejected in favour of growing `k*(l)` (`S_lin`), moving the `ECC2K-130` (`m = 4`) hybrid model from `+8.43` bits over matched Koblitz rho (`2^60.81`) to **`+30.72` bits** (conservative slope `kappa = 1`) and **`+58.27` bits** (empirical slope `kappa = 2`, or `+84.82` bits at `kappa >= 3`) at `w = 1`, and `+60.26..+112.86` bits at `w = 2` `[pcc:unverified]`.
- **Unconditional floor and non-transfer:** Even under the rejected constant-`k` regime, the `ECC2K-130` `m = 4` hybrid cost remains `>= +7.62` bits above Koblitz rho (`+8.43` bits at `k = 2`), and the attack mechanism does not transfer to prime fields (`transfers_to_prime_field_fp: false`) `[pcc:unverified]`. `LEAD-ICE-hybrid-guess-determine-l7` is permanently closed.

## 2. Panel 1: Exact `GF(2)` Degree-4 Refutation Oracle & `msolve 0.11.0` Verification

The native Rust crate (`native/src/f4_bool.rs`) implements exact degree-4-truncated Boolean F4 over `F_2[x]/(x^2 + x)` with DRL ordering on `u64` bitmasks, native field self-pairs `(x_v + 1) * g` for `deg(g) < 4`, Gebauer-Moeller criteria, dual-direction cache-line-striped Faugere-Lachartre Schur complements (`(C * A^{-1}) * B` with 64x64 bit-matrix transpose when `n_c < num_non_piv`, else `C * (A^{-1} * B)`), and M4RI (`k in {4, 6, 8}`) dense `GF(2)` echelonization `[pcc:unverified]`.

| Verification Check | Scope | Result | Status |
| :--- | :--- | :--- | :--- |
| Live `msolve 0.11.0` (`boolean` ring) parity | `16` UNSAT + `6` SAT draws across `l in {4, 5, 6}` | `22 / 22` (`100.0%`) exact agreement `[pcc:unverified]` | PASS |
| Planted-SAT witness verification | `9` SAT controls across `l in {4, 5, 6, 7, 8}` | `84 / 84` (`100.0%`) exact solutions verified `[pcc:unverified]` | PASS |
| Planted-SAT false-UNSAT audit | `9` solution-bearing branches (`l = 4..8`, incl. `E8` draw `1`) | `0 / 9` (`0.0%`) false refutations `[pcc:unverified]` | PASS |
| Historical `(3, 19, 7)` baseline reproduction | `m3-19-7f.jsonl` draws `0` and `1` | Both exact `k* = 2` (`2 / 2`) `[pcc:unverified]` | PASS |
| Frozen `E8 = (3, 22, 8)` reproduction | `m3-22-8.jsonl` UNSAT `0, 3, 5, 6` & SAT `1` (`6` sols) | `d0, d3, d5`: `k* >= 4`; `d6`: `k* = 0`; `d1`: `6/6` sols `[pcc:unverified]` | PASS |
| Rust unit tests & lints | `cargo test --release`, `cargo clippy -- -D warnings` | `7 / 7` tests pass, `0` warnings, `#![forbid(unsafe_code)]` `[pcc:unverified]` | PASS |

## 3. Panel 2: Scaling Ladder (`l = 4..8`), Stretch Cell `E8 = (3, 22, 8)`, and Controls

All `46` primary UNSAT draws, `9` planted-SAT controls, `16` `random_var_order` draws, and `16` support-matched `semi_regular_null` draws (`87` total systems) were evaluated from frozen `SEEDS.json` (`sha256: 68e13ab0...c4c34b`) with zero resource caps triggered (`any_capped = false`) `[pcc:unverified]`. Exact `x_1 <-> x_2` automorphism symmetry of `S_3(x_1, x_2, u)` and Lean Theorem 21 (`nonrefute_at_k2_implies_all_lower_fail`) eliminate redundant lower-level branches without approximation.

### 3.1 Primary Rule `R1+` Scaling Ladder

| Cell `(m, n, l)` | `N` Vars | UNSAT Draws | `k* = 0` | `k* <= 3` | `k* >= 4` | Mean `k*` LB `[95% CI]` | Median | `kappa(l)` | `C(N, <= 4)` | `C(N, <= 5)` |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | ---: | ---: | ---: | ---: |
| `(3, 10, 4)` | `22` | `8` | `8` | `8` | `0` | `0.00` `[0.00, 0.00]` `[pcc:unverified]` | `0.0` | `0` `[pcc:unverified]` | `9,109` | `35,443` |
| `(3, 13, 5)` | `28` | `10` | `10` | `10` | `0` | `0.00` `[0.00, 0.00]` `[pcc:unverified]` | `0.0` | `0` `[pcc:unverified]` | `24,158` | `122,438` |
| `(3, 16, 6)` | `34` | `10` | `10` | `10` | `0` | `0.00` `[0.00, 0.00]` `[pcc:unverified]` | `0.0` | `0` `[pcc:unverified]` | `52,956` | `331,212` |
| `(3, 19, 7)` | `40` | `10` | `0` | `10` | `0` | `1.70` `[1.40, 2.00]` `[pcc:unverified]` | `2.0` | `2` `[pcc:unverified]` | `102,091` | `760,099` |
| **`(3, 22, 8)` (`E8`)** | **`46`** | **`8`** | **`1`** | **`1`** | **`7`** | **`>= 3.50` `[2.52, 4.48]` `[pcc:unverified]`** | **`>= 4.0`** | **`>= 4` `[pcc:unverified]`** | **`179,447`** | **`1,550,201`** |

At `(3, 19, 7)`, `3/10` draws resolve at `k* = 1` (`l7_fresh_u0, u1, u7`, with measured hybrid/degree-5 work ratio `0.0050..0.0051` at `e = 3` `[pcc:unverified]`) and `7/10` resolve at `k* = 2` (including both historical draws `l7_hist_d0` and `l7_hist_d1`) `[pcc:unverified]`.

### 3.2 Stretch Cell `E8 = (3, 22, 8)` Per-Draw Table

| Draw ID | Source | `k = 0` | Exact `k*` | Certified LB | `k = 4 b0` Probe | Branches | Total Word Ops (`10^9`) | Peak Cols | Peak Rows |
| :--- | :--- | :---: | :---: | :---: | :---: | ---: | ---: | ---: | ---: |
| `e8_frozen_d0` | `m3-22-8.jsonl` draw `0` | `false` | `> 3` | `>= 4` `[pcc:unverified]` | **`true`** `[pcc:unverified]` | `2` | `23.52` `[pcc:unverified]` | `110,971` | `93,594` |
| `e8_frozen_d3` | `m3-22-8.jsonl` draw `3` | `false` | `> 3` | `>= 4` `[pcc:unverified]` | `n/a` | `1` | `11.93` `[pcc:unverified]` | `111,492` | `91,133` |
| `e8_frozen_d5` | `m3-22-8.jsonl` draw `5` | `false` | `> 3` | `>= 4` `[pcc:unverified]` | `n/a` | `1` | `11.46` `[pcc:unverified]` | `108,699` | `95,943` |
| `e8_frozen_d6` | `m3-22-8.jsonl` draw `6` | `true` | `0` | `0` `[pcc:unverified]` | `n/a` | `2` | `21.44` `[pcc:unverified]` | `148,299` | `103,292` |
| `e8_fresh_u0` | SplitMix64 fresh `0` | `false` | `> 3` | `>= 4` `[pcc:unverified]` | `n/a` | `1` | `11.41` `[pcc:unverified]` | `109,457` | `97,106` |
| `e8_fresh_u1` | SplitMix64 fresh `1` | `false` | `> 3` | `>= 4` `[pcc:unverified]` | `n/a` | `1` | `10.75` `[pcc:unverified]` | `109,438` | `94,401` |
| `e8_fresh_u2` | SplitMix64 fresh `2` | `false` | `> 3` | `>= 4` `[pcc:unverified]` | `n/a` | `1` | `11.60` `[pcc:unverified]` | `109,092` | `91,790` |
| `e8_fresh_u3` | SplitMix64 fresh `3` | `false` | `> 3` | `>= 4` `[pcc:unverified]` | `n/a` | `1` | `10.35` `[pcc:unverified]` | `109,514` | `94,766` |

One pre-registered prediction detail (`P3`) expected `k = 0` to fail on `8/8` `E8` draws with frozen draw `6` at `k* <= 3`. In exact measurement, `7/8` (`87.5%`) failed `k = 0` and `k <= 3` (`k* >= 4`), while frozen draw `6` refuted directly at `k* = 0 <= 3` (ratio `0.00155` vs degree-5) `[pcc:unverified]`. The diagnostic `k = 4` branch-0 probe on `e8_frozen_d0` refuted at degree `4`, confirming that `E8` does eventually collapse at higher `k >= 4` `[pcc:unverified]`.

### 3.3 Matched Control Arms (`4` Draws per `l`)

| `l` | `random_var_order` (`k <= 3`, Mean LB, Max LB) | `semi_regular_null` (`k <= 3`, Mean LB, Analytic `d_reg(k=0, k=3)`) |
| ---: | :--- | :--- |
| `5` | `4/4`, `0.00`, `0` `[pcc:unverified]` | `0/4`, `>= 4.00`, `d_reg = (7, 7)` `[pcc:unverified]` |
| `6` | `4/4`, `0.00`, `0` `[pcc:unverified]` | `0/4`, `>= 4.00`, `d_reg = (8, 8)` `[pcc:unverified]` |
| `7` | `4/4`, `1.25`, `2` `[pcc:unverified]` | `0/4`, `>= 4.00`, `d_reg = (9, 9)` `[pcc:unverified]` |
| `8` | `1/4` (`d6` at `k=0`), `>= 3.00`, `>= 4` `[pcc:unverified]` | `0/4`, `>= 4.00`, `d_reg = (10, 9)` `[pcc:unverified]` |

Both rule `R1+` and `random_var_order` transition from `k* = 0` (`l <= 6`) to `k* <= 2` (`l = 7`) and `k* >= 4` (`l = 8`), showing that the growth of `k*(l)` is intrinsic to the Semaev-Weil ideal rather than a variable-ordering defect `[pcc:unverified]`. By contrast, `0/16` support-matched `semi_regular_null` systems refute at degree `<= 4` (`k <= 3`), matching their analytic Boolean semi-regular `d_reg in {7, 8, 9, 10}` `[pcc:unverified]`.

## 4. Panel 3: `ECC2K-130` (`m = 4`) Cost Table & Prime-Field Non-Transfer

Plugging the measured `k*(l)` scaling into the `ECC2K-130` (`n = 131`, matched Koblitz Pollard rho `2^60.81`) cost model `T(l) = 2^{n - 4l + 1} * 2^{k(l)} * C(4l + 2n - k(l), <= D)^w + 4 * 2^{2l}` reproduces the program reference benchmarks and establishes the closing margin `[pcc:unverified]`:

| `ECC2K-130` (`m = 4`) Scenario | Best `l` (`w=1`) | `k(l*)` (`w=1`) | Total `log2` (`w=1`) | Margin vs Rho (`w=1`) | Total `log2` (`w=2`) | Margin vs Rho (`w=2`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Degree-4 `k = 0` floor (contradicted) | `33` | `0` | `68.43` `[pcc:unverified]` | `+7.62` bits `[pcc:unverified]` | `93.91` `[pcc:unverified]` | `+33.10` bits `[pcc:unverified]` |
| `S_const` `k = 1` (rejected) | `33` | `1` | `68.76` `[pcc:unverified]` | `+7.95` bits `[pcc:unverified]` | `94.88` `[pcc:unverified]` | `+34.07` bits `[pcc:unverified]` |
| `S_const` `k = 2` (rejected by `E8`) | `33` | `2` | `69.24` `[pcc:unverified]` | `+8.43` bits `[pcc:unverified]` | `95.85` `[pcc:unverified]` | `+35.04` bits `[pcc:unverified]` |
| Degree-5 `k = 0` unspecialised baseline | `34` | `0` | `71.13` `[pcc:unverified]` | `+10.32` bits `[pcc:unverified]` | `106.52` `[pcc:unverified]` | `+45.71` bits `[pcc:unverified]` |
| **`S_lin` `kappa = 1` (conservative)** | **`34`** | **`28`** | **`91.53` `[pcc:unverified]`** | **`+30.72` bits `[pcc:unverified]`** | **`121.07` `[pcc:unverified]`** | **`+60.26` bits `[pcc:unverified]`** |
| **`S_lin` `kappa = 2` (empirical `l=6..8` fit)** | **`34`** | **`56`** | **`119.08` `[pcc:unverified]`** | **`+58.27` bits `[pcc:unverified]`** | **`148.16` `[pcc:unverified]`** | **`+87.35` bits `[pcc:unverified]`** |
| **`S_lin` `kappa >= 3` (reverts to `l = 6`)** | **`6`** | **`0`** | **`145.63` `[pcc:unverified]`** | **`+84.82` bits `[pcc:unverified]`** | **`173.67` `[pcc:unverified]`** | **`+112.86` bits `[pcc:unverified]`** |

**Prime-field non-transfer (`transfers_to_prime_field_fp: false`):** The hybrid guess-and-determine mechanism depends on Weil restriction of `S_3` over a composite binary extension `F_{2^n} / F_2` of degree `n` and Boolean field equations `x_i^2 + x_i = 0` that bound Macaulay columns by `sum_{j <= 4} C(N - k, j)`. Over a prime field `F_p`, the extension degree over the prime subfield is `1`, no nontrivial Weil descent exists, and the resulting `S_m` system lives in `m` high-degree coordinates over `F_p` rather than a Boolean polynomial ring.

## 5. Panel 4: Core Lean 4 Formalization (`lean/BinHybridGuessE8.lean`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`) formalizes the branching semantics, monotonicity, and Macaulay complexity bounds across **44 proved theorems** (`0 sorry`, `0 native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`:

- **Binary branching soundness & completeness:** `unsat_iff_both_branches_unsat`, `unsat_iff_all_branches_unsat`, `allBitVecs_length` (`2^k` branches), and `planted_sat_branch_never_refutes`.
- **Exact degree-`D` refutation monotonicity:** `levelRefutes_mono_k`, `nonrefute_at_k2_implies_all_lower_fail` (justifying our `E8` 1-branch certification of `k* >= 4`), and `min_k_lower_bound`.
- **Boolean Macaulay shrinkage vs branching:** Closed-form `macaulayCols` identities up to degree `5` (`N = 22..398`), `macaulayCols_mono_N`, `hybrid_never_beats_degD_floor_w1`, `e8_macaulay_d4_eq` (`179,447`), and `e8_macaulay_d5_eq` (`1,550,201`).
- **`ECC2K-130` (`m = 4`) crossover and rho-floor theorems:** `ecc2k130_m4_l34_w1_breakeven` (`k = 7` crosses degree `5` at `N = 398`), `ecc2k130_m4_slin_k28_exceeds_deg5_by_20bits`, and `ecc2k130_m4_hybrid_never_reaches_rho` (proving `12 * 2^33 * hybridCost 394 k 1 + 4 * 2^66 > 2^68 + 2^66` for all `k <= 394`).

## 6. Compute Accounting & Reproducibility

Clean-tree `benchrec` record `20261225T1830Z-bin-hybrid-guess-e8` ran commit `3981864281` (`commit_dirty: false`) on `wrx90` (AMD Ryzen Threadripper PRO 9975WX, 32 physical Zen 5 cores / 64 hardware threads) in `84.60 s` wall time (`84.78 s` launcher wall) and `17,411.5 MiB` peak RSS across `24` concurrent workers while the shared host sustained `load average ~600` (~`10` effective cores; `~550` core-seconds total CPU work, corresponding to `~18..25 s` unloaded) `[pcc:unverified]`. All frozen artifacts (`PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`), `experiment.yaml`, `results/measurements.json`, and `otto_lab/` certificate ledger pass `otto audit --reverify` and `tools/prepush_research_gate.py --base origin/main`.
