# LATTICE-IC-LEMMA-T-20261221: Lemma T Floor, Gauss/LLL Short-Vector & Newton-Shift Relation Pipeline

- **Study ID:** `LATTICE-IC-LEMMA-T-20261221`
- **Lead:** `LEAD-ICP-lattice-ic-relation-construction`
- **Status:** Measured (pre-registered falsifier triggered on core `density_ppm` via incremental point-addition amortization; `gauss_lll_sv` strictly dominated everywhere; `0/4` scaling rungs beat `cyclefree_pollard_rho`) [pcc:unverified]
- **Freeze Commit:** `dfa9744e9601364c0a8cb5bf6c163db99d0a4473`
- **Measurement Commit:** `b4d838221c597e0ac03509f99e216c24312208fa` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261222T0410Z-prime-lattice-ic-lemmat.json`
- **Otto Lab:** `otto_lab/` (`26` entries, `audit --reverify` exit `0`, head `ef0ad4a1` -> `8220bcbde3e8`) [pcc:unverified]

## 1. Executive Summary

This experiment tests the Lemma T target-free relation-source cost floor alongside concrete `2D` Gauss / `3D` LLL short-vector (`gauss_lll_sv`) and Newton-shift perturbation (`newton_shift`) relation constructors over prime cyclic elliptic-curve subgroups `F_{43}, F_{97}, F_{101}`, scaling rungs `p in {1009, 4099, 16411, 65537}`, and a rank-2 non-cyclic negative control `E(F_{25})` (`Z/2 x Z/12`).

1. **Formal Proof (Lean 4, zero dependencies):** `lean/LemmaTFloor.lean` (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]`) proves both `4r <= (B + T)^2` (`lemma_t_am_gm_nat`) and `r^2 <= (B^2 + T)^3` / `4r^2 <= (B^2 + T)^3` (`lemma_t_quadratic_la_nat`, `lemma_t_quadratic_la_tight_nat`) whenever `r <= BT`. Empirical verification passes `72/72` runs [pcc:unverified].
2. **Pre-registered Falsifier Verdict — Strictly Triggered on Core `density_ppm`:** Under the frozen falsifier, `newton_shift` exceeded `native_s3_pure_ic` in `density_ppm` on all `3/3` core primes: `F_43` `2732` vs `1515` ppm, `F_97` `1039` vs `1035` ppm (`+4` ppm, well inside A/A spread `1035` vs `1292` ppm), and `F_101` `1410` vs `1207` ppm [pcc:unverified]. The mechanism is incremental `pa +- G` stepping (one point addition per perturbation vs a full `scalar_mul(k, G)`), **not** higher relation yield: `newton_shift` produced fewer independent relations on `F_97` (`13` vs `21`) and `F_101` (`18` vs `27`) [pcc:unverified].
3. **Gauss/LLL Short-Vector Constructor (`gauss_lll_sv`):** Strictly dominated on every prime and in the Otto lab (`-773986` ppm / `-77.4%` vs `native_s3_pure_ic` on `F_97`, outcome `refuted`; A/A negative control passed at `99162` ppm) [pcc:unverified].
4. **Scaling Rungs (`p in {1009, 4099, 16411, 65537}`):** Neither `gauss_lll_sv` nor `newton_shift` beats `cyclefree_pollard_rho` on any scaling rung (`0/4` beats) [pcc:unverified]. At `p = 65537`, cold DLP ops are `18848` (`cyclefree_pollard_rho`), `213723` (`native_s3_pure_ic`, `11.34x`), `276058` (`newton_shift`, `14.65x`), and `1033914` (`gauss_lll_sv`, `54.86x`) [pcc:unverified].
5. **Rank-2 Negative Control (`E(F_{25})`):** Curve `y^2 = x^3 + tx + (1 + 4t)` over `F_25 = F_5[t]/(t^2 - 2)` has group size `24`, max point order `12`, structure `Z/2 x Z/12`, and `12` unsolvable targets outside `<G>`. The cycle-order / rank-2 gate rejected it with `0` false solves [pcc:unverified].
6. **Planted Control:** `21/21` (`100%`) planted discrete-log targets recovered identically [pcc:unverified].

## 2. Core Primes (`F_{43}, F_{97}, F_{101}`)

Averages over `3` seeded targets per prime (`root_seed = 2026122101`). Sums are total independent mod-`r` relations across the `3` targets [pcc:unverified].

| p | r | B | `native_s3` (ppm) | A/A (ppm) | `gauss_lll` (ppm) | `newton_shift` (ppm) | Indep Rels (S3 / LLL / NW) | Avg Charged Ops (S3 / LLL / NW / Rho) |
|---|---|---|---|---|---|---|---|---|
| `43` | `47` | `7` | `1515` [pcc:unverified] | `1581` [pcc:unverified] | `382` [pcc:unverified] | `2732` [pcc:unverified] | `18 / 20 / 20` [pcc:unverified] | `3997 / 17413 / 2444 / 2518` [pcc:unverified] |
| `97` | `97` | `10` | `1035` [pcc:unverified] | `1292` [pcc:unverified] | `207` [pcc:unverified] | `1039` [pcc:unverified] | `21 / 16 / 13` [pcc:unverified] | `6742 / 25569 / 4168 / 3338` [pcc:unverified] |
| `101` | `101` | `11` | `1207` [pcc:unverified] | `1239` [pcc:unverified] | `300` [pcc:unverified] | `1410` [pcc:unverified] | `27 / 24 / 18` [pcc:unverified] | `7486 / 26500 / 4332 / 3201` [pcc:unverified] |

Extra charged `2D` Gauss / `3D` LLL ops averaged `12292` (`p=43`), `16378` (`p=97`), and `17464` (`p=101`), dominating `gauss_lll_sv` cost [pcc:unverified].

## 3. Scaling Rungs (`p in {1009, 4099, 16411, 65537}`)

Full cold DLP total charged ops (collection + LLL/shift + target descent) vs `cyclefree_pollard_rho` across `3` seeded targets per prime (`rho_solved = 3/3` at every rung) [pcc:unverified].

| p | r | B | `cyclefree_pollard_rho` | `native_s3_pure_ic` | `newton_shift` | `gauss_lll_sv` | Slowdown vs Rho (S3 / NW / LLL) |
|---|---|---|---|---|---|---|---|
| `1009` | `1013` | `32` | `5893` [pcc:unverified] | `11200` [pcc:unverified] | `8735` [pcc:unverified] | `27278` [pcc:unverified] | `1.90x / 1.48x / 4.63x` [pcc:unverified] |
| `4099` | `4049` | `64` | `8111` [pcc:unverified] | `28871` [pcc:unverified] | `25241` [pcc:unverified] | `66422` [pcc:unverified] | `3.56x / 3.11x / 8.19x` [pcc:unverified] |
| `16411` | `16657` | `130` | `11718` [pcc:unverified] | `98653` [pcc:unverified] | `91458` [pcc:unverified] | `172545` [pcc:unverified] | `8.42x / 7.80x / 14.72x` [pcc:unverified] |
| `65537` | `65537` | `257` | `18848` [pcc:unverified] | `213723` [pcc:unverified] | `276058` [pcc:unverified] | `1033914` [pcc:unverified] | `11.34x / 14.65x / 54.86x` [pcc:unverified] |

## 4. Figure: Scaling Cold DLP Ops vs Prime Size

![Scaling cold DLP charged ops and core relation density](REPORT.svg)

## 5. Formal Verification & Otto Audit

- **Lean 4 (`lean/LemmaTFloor.lean`):** Zero-dependency core Lean 4 (`v4.34.1`), `lake build` exit `0`, `0 sorry`. `#print axioms` reports only `[propext, Quot.sound]` for `lemma_t_am_gm_nat`, `lemma_t_quadratic_la_nat`, `lemma_t_quadratic_la_tight_nat`, and `concrete_check_65537` [pcc:unverified].
- **Otto Lab (`otto_lab/`):** `26` ledger entries, hash chain intact, `otto audit --reverify` exit `0` [pcc:unverified].
  - Hypothesis `a04f4c36eb1c` (`gauss_lll_sv` vs `native_s3_pure_ic` on `F_97`, `6` seeds): **`refuted`** (`-773986` ppm; A/A negative control passed at `99162` ppm) [pcc:unverified].
  - Objective `e16d097be551` (pinned `verify_lemma_t.py` running `lean LemmaTFloor.lean`): **`accept`** (`V0-certificate`, `0 sorry`) [pcc:unverified].
  - Distilled dead-end fact `875f9a111497`: **`observed`** [pcc:unverified].
