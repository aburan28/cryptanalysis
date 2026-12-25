# Pre-registered Predictions: GRUMPY-ADVICE-SCHEDULE-LADDER-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 — `EXP-GRUMPY-eb8675` Certified Exhaustive Grumpy-Giants Constant Ladder (`2^10..2^20`, Plain & Negation Arms):**
   - **Exact M1 agreement and `EXP-GRUMPY-eb8675` controls pass:** On `l in {1031, 4099}`, the independent Covered-Set Counter and exhaustive Per-Target Simulator will agree with **exact `0` integer discrepancy** across all `16` `(l, schedule, arm)` checks; `NULL-B` (`l = 2062`) will exhibit non-unique recovery (`gcd(2, 2062) = 2`); `POS-BSGS` (`1g` plain) will stay within `2 / sqrt(l)` of `4/3 = 1.3333` on all `6` primes; `POS-CLASSICAL` will stay within `1 / sqrt(l)` of `0.5625` at `n = 1.5 * sqrt(l)` on all `6` primes; and `BL-PIN` (`2g` plain) will achieve coverage `>= 23/32 - 1/sqrt(l)` (`~0.719..0.728`) at `n = 1.5 * sqrt(l)` on all `6` primes.
   - **Per-target Monte Carlo agreement:** Across all `48` cells (`2^10..2^20` × `4` schedules × `2` arms, `2,048` random targets/cell = `98,304` targets), `100%` of targets will verify exact recovery and Monte Carlo means will track exact covered-set means within normal sampling spread (pooled `|z| < 2.0`, mean `|z| ~ 0.8`).
   - **Monotonic constant ladder & `bsgs.negation` beat:**
     - **Plain arm (`2^20` asymptotes):** `bsgs_standard -> 1.500`, `grumpy_giants_1g -> 1.333`, `grumpy_giants_2g -> ~1.195`, `grumpy_giants_3g_tiered -> ~1.188..1.192` (strictly below `1.500`, `1.333`, and random-walk `sqrt(pi/2) = 1.253`).
     - **Negation-map arm (`±x mod l`, `2^20` asymptotes):** `bsgs_standard -> 1.061`, `grumpy_giants_1g -> 0.943`, `grumpy_giants_2g -> ~0.920`, `grumpy_giants_3g_tiered -> ~0.902` — certifying deterministic store-all constants strictly below `bsgs.negation`'s `1.061` / `1.10` floor in group operations at toy scale.
   - **Zero sub-`sqrt(l)` exponent break:** All `8` `(schedule, arm)` tracks will have OLS log-log exponent `0.500 ± 0.005` across `2^10..2^20`, with peak stored memory strictly `Theta(sqrt(l))` (`1.4x–2.8x sqrt(l)`).

2. **Panel 2 — Independent Elliptic-Curve `E(F_p)` Replication of `EV-ECDLP-f6b3f5` (`T_sel in {0.65 T, 0.75 T}`, `20b, 22b, 24b`):**
   - **100% exact E2E verification:** All `7,680 / 7,680` (`100.0%`) solves across `6` prime-order curves × `256` targets × `5` arms will independently verify `[x]P == Q`, with per-admission working pool strictly obeying `S_peak <= 2 * S_base`.
   - **`EV-ECDLP-f6b3f5` curve replication (`T_sel in {0.65 T, 0.75 T}`):**
     - Initial offline precomputation for `bl_reselected_065T` and `bl_reselected_075T` will be `~35%` and `~25%` lower than `bl_standard_advice` (`1.00 T`).
     - By steady state (Round 3), basin reselection from solved online walks will allow `bl_reselected_075T` (and close to it at `0.65 T`) to match or slightly beat static `bl_standard_advice` in steady-state online `ops30` / steps and `eps_4` hit rate, replicating `EV-ECDLP-f6b3f5`'s constant-level effect on genuine `E(F_p)` walks (while paying working-pool peak storage `S_peak > S_sel`).
     - `bl_random_null` (uniform random DPs without basin size-bias) will suffer near-zero table hit rate (`eps_4 < 5%`) and lose by `> 3x` in online `ops30` to `bl_standard_advice`, confirming basin size-bias as the mechanism.
   - **Corrigan-Gibbs–Kogan `S * T^2 = Omega(N)` preserved across all `T_sel`:** Across all three rungs (`20b, 22b, 24b`) and all three active advice arms (`1.00 T, 0.65 T, 0.75 T`), both nominal `S_eff * T_on_steps^2 / N` and peak `S_peak * T_on_steps^2 / N` will stay strictly bounded above `c_TMD > 0.5` (`>> 0.10` falsifier floor), and total charged `P + T` will remain strictly `Omega(N^{1/2})` (single-target cold `P + T` larger than cold rho; `U = 256`-amortized lower than cold rho at constant-factor level).

3. **Panel 3 — Core Zero-Dependency Lean 4 Formalization (`lean/GrumpyAdviceScheduleLadder.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will compile with `>= 24` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
   - `FALSIFIER-SUBSQRT-OR-TMD-BREACH` will **NOT** trigger (`falsifier_triggered = false`), and full Panel 1 + Panel 2 release execution will finish in `< 40 s`.
