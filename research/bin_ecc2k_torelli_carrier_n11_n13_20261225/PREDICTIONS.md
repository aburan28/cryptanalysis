# Pre-registered Predictions: BIN-ECC2K-TORELLI-CARRIER-N11-N13-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 — Calibration Controls (`n = 5`, `n = 7`, Random Recovery, Early-Exit Audit):**
   - **Exact exhaustive reproduction:** Exhaustive hyperelliptic enumeration will reproduce the exact smooth model counts `49,152` (`hyp4`), `393,216` (`hyp5`), `3,145,728` (`hyp6`), and `25,165,824` (`hyp7`), with **`0`** carriers of $A_{0,5}, A_{1,5}$ across `g = 4..7`, **`0`** carriers of $A_{0,7}, A_{1,7}$ at `g = 6`, and **exact `1,536` carriers of $A_{0,7}$ and `1,536` carriers of $A_{1,7}$ at `g = 7`** (mass `0.5` each, all realizing $W_{a,7}$).
   - **Random-sampler positive control:** Across `262,144` independent random smooth `hyp7` curves, our random sampler will recover `>= 5` genuine carriers for each of $A_{0,7}$ and $A_{1,7}$ (expected `16.0` per sign at density `1,536 / 25,165,824 = 6.10e-5`).
   - **Early-exit equivalence:** Across `10,000` un-pruned full `k = 1..10` curves (`g = 10`), `10,000` un-pruned full `k = 1..12` curves (`g = 12`), and `262,144` `g = 7` curves, early-exit screening will exhibit **`0.00%`** false-negative rate (`100%` exact parity with full $L_C(T)$ divisibility), and early-exit pruning will eliminate `> 99.9%` of random curves by `k <= 4`.

2. **Panel 2 — Faithful Prime Rungs `n = 11` (`g = 10..12`) and `n = 13` (`g = 12..14`) Hyperelliptic Census:**
   - **Exact-genus arms (`g = 10` at `n = 11`, `g = 12` at `n = 13`, `2,000,000` smooth curves per `(a, n)`):** **`0`** carriers found across all `8,000,000` sampled curves (with `a = 1` additionally obstructed unconditionally by $N_2(A_{1,n}) = 2 < 4 = N_1(A_{1,n})$, so `0` curves survive `k = 2`!), establishing an exact Clopper–Pearson 95% upper density bound of `1.498e-6` per `(a, n)` arm (`3.74e-7` pooled across `8,000,000` curves), ruling out any `n = 7`-like structured excess (`6.10e-5`) by `> 40x`.
   - **Excess-genus arms (`g = 11, 12` at `n = 11` and `g = 13, 14` at `n = 13`, `50,000` smooth curves per `(a, n, g)`):** **`0`** carriers found across all `400,000` full un-pruned $L_C(T)$ curves (`100%` passing Newton–Girard integrality), establishing an exact Clopper–Pearson 95% upper density bound of `5.99e-5` per `(a, n, g)` arm (`7.49e-6` pooled across `400,000` excess-genus hyperelliptic curves).

3. **Panel 3 — Non-Hyperelliptic Smooth Trigonal / $C_{3, m}$ Family Census (`g = 10..12`):**
   - Across `50,000` smooth $C_{3, 11}$ curves (`g = 10`), `50,000` smooth Hirzebruch $\mathbb{F}_3$-trigonal curves (`g = 11`), and `50,000` smooth $C_{3, 13}$ curves (`g = 12`) (`150,000` provably non-hyperelliptic curves, `100%` passing Newton–Girard integrality), **`0`** carriers of $A_{0,11}, A_{1,11}, A_{0,13}, A_{1,13}$ will be found (Clopper–Pearson 95% upper density bound `5.99e-5` per genus-sign arm, `2.00e-5` pooled across `150,000` non-hyperelliptic curves).

4. **Panel 4 — Lean 4 Formalization & Runtime Budget:**
   - `lean/Ecc2kTorelliCarrier.lean` will compile cleanly under `leanprover/lean4:v4.34.1` with `>= 24` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
   - `FALSIFIER-FAITHFUL-RUNG-CARRIER-FOUND` will **NOT** trigger (`falsifier_triggered = false`), closing `LEAD-ICB-ecc2k130-jacobian-carrier` with empirical data across both faithful prime rungs `n = 11` and `n = 13` plus formal proofs, with total release runtime strictly `< 35 s`.
