# Preregistered Predictions & Falsifiers (`EXP-PMWK-001`)

- **Campaign Slug:** `PRIME-P-ADIC-COHOMOLOGY-MONSKY-WASHNITZER-KEDLAYA-EC-WALL-20261225`
- **Experiment ID:** `EXP-PMWK-001`
- **Wave:** `102A`
- **Preregistration Status:** Frozen prior to implementation and measurement.

## Quantitative Predictions

| ID | Panel | Preregistered Prediction | Quantitative Target | Confidence |
| --- | --- | --- | --- | --- |
| `P1A` | Panel 1A | Exact Deuring Hasse invariant `A_p` matches exact Frobenius trace `t mod p` on all `24` curves (`p in [101, 2003]`), separating `5/5` supersingular (`A_p = 0`) and `5/5` anomalous (`A_p = 1`) with `0` errors [pcc:unverified]. | `24/24` (`100.0%`) exact `A_p == t mod p`; `5/5` SS, `5/5` anom [pcc:unverified] | `0.99` |
| `P1B` | Panel 1B | Exact `Z/p^2 Z` Kedlaya Monsky–Washnitzer `2 x 2` Frobenius matrix `M_F` recovers exact `Tr(M_F) == t mod p^2` and `det(M_F) == p mod p^2` on all `16` curves (`p in [11, 59]`) [pcc:unverified]. | `16/16` (`100.0%`) exact trace & det mod `p^2` [pcc:unverified] | `0.99` |
| `P2` | Panel 2 | All `16` anomalous `12..20b` curves satisfy `A_p == 1 mod p` and `t == 1 mod p`; Smart `Z/p^2 Z` Coleman / formal log solves `64/64` (`100.0%`) exact ECDLPs in `O(log p)` (`OLS <= 0.15 << 0.50`), beating `W = 16` Pollard rho by `> 10x` at `20b` [pcc:unverified]. | `16/16` `A_p == 1`, `64/64` exact Smart & rho solves, Smart OLS `<= 0.15`, `20b` speedup `> 10x` [pcc:unverified] | `0.99` |
| `P3A` | Panel 3A | Across `28` cold prime-order `12..18b` curves (`28,000` targets), `28/28` have `gcd(N, p) = 1`, `0/28` anomalous/supersingular, `28,000/28,000` (`100.0%`) Teichmüller lifts satisfy `int_O^{Q_Teich} omega_0 == 0 mod p`, and both random and zero-shift non-Teichmüller lifts leak `0` bits (`mean AUC in [0.49, 0.51]`, `mean MI_bc <= 0.01` bits, `max |Z| < 3.8`, `0/28` solves) [pcc:unverified]. | `28,000/28,000` (`100.0%`) annihilation; `0/28` cold solves; `mean |AUC - 0.5| < 0.01` [pcc:unverified] | `0.98` |
| `P3B` | Panel 3B | Across `28` cold prime-order `12..18b` curves (`28,000` targets), Monsky–Washnitzer basis 1-form evaluations `u_0(Q), u_1(Q), u_2(Q)` and their Legendre symbols match uniform independence (`mean AUC in [0.49, 0.51]`, `mean MI_bc <= 0.01` bits, `max |Z| < 3.8`, `0/28` cold solves) [pcc:unverified]. | `0/28` leaking curves, `max |Z| < 3.8`, `0/28` cold solves [pcc:unverified] | `0.97` |
| `P4` | Panel 4 | E2E `W = 16` negation Pollard rho verifies `112/112` (`100.0%`) cold solves across `28` curves (`12..18b`) with OLS slope in `[0.42, 0.58]` and `O(1)` memory, while all three MW/Coleman/1-form mechanisms achieve `0/28` cold solves [pcc:unverified]. | `112/112` rho solves, OLS in `[0.42, 0.58]`, `0/28` MW/Coleman/1-form cold solves [pcc:unverified] | `0.98` |
| `P5` | Panel 5 | Pure Core Lean 4 (`v4.34.1`, zero Mathlib) formalization proves `>= 150` public constructive theorems with `0 sorry`, standard axioms `[propext, Quot.sound]` only, and builds in `< 15 s` [pcc:unverified]. | `>= 150` theorems, `0 sorry`, `< 15 s` `lake build` [pcc:unverified] | `0.99` |

## Explicit Falsifiers

The obstruction verdict (`CLOSED_OBSTRUCTED`) is **falsified** (`falsifier_triggered = true`) if ANY of the following occur:

1. **Non-Anomalous Teichmüller Leakage:** Any cold prime-order curve (`gcd(N, p) = 1`) produces a nonzero `N`-torsion Teichmüller Coleman integral `psi([N] Q_Teich) != 0 mod p` [pcc:unverified].
2. **Non-Teichmüller Lift Leakage:** Either random non-Teichmüller lifts or zero-shift lifts achieve `|Z| >= 4.0` or `AUC >= 0.56` on any cold curve (`>= 1` out of `28`) or recover a cold discrete log [pcc:unverified].
3. **MW Basis 1-Form Leakage:** Any of `u_0(Q), u_1(Q), u_2(Q)` or their Legendre symbols achieves `|Z| >= 4.0` (Bonferroni-guarded across `28 x 6 = 168` cells) or solves `>= 1` cold curve faster than `W = 16` Pollard rho [pcc:unverified].
4. **Control Breakdown:** Either Positive Control A (`A_p` or `M_F`) or Positive Control B (anomalous Smart Coleman break) fails to reproduce exact theory [pcc:unverified].
