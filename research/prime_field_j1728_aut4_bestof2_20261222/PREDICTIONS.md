# Predictions: `J1728-AUT4-BESTOF2-20261222`

**Status:** FROZEN (Commit 1). Do not edit after Commit 1.

All numeric predictions are pre-registered hypotheses `[pcc:unverified]`:

1. **P1 (`aut4_only` vs `rho_plain_no_aut` speedup):**
   By the `μ_4` orbit factor of `4`, `aut4_only` should reduce steps to approximately `1 / sqrt(4) = 0.50x` of `rho_plain_no_aut` (plus small finite-sample / DP-segment / walk-mixing overhead, expected range `0.50x–0.65x`, roughly `0.62–0.78 * sqrt(n)` steps). `[pcc:unverified]`
2. **P2 (`aut4_bestof2_canon` step reduction):**
   Because `best_of_2` with canonical abscissa `min(x, p - x)` scoring avoids DP-heavy/bad-hash candidates at 0 extra muls, `aut4_bestof2_canon` should achieve `< 0.94x` steps vs `aut4_only` (expected `0.88x–0.93x`). `[pcc:unverified]`
3. **P3 (`aut4_bestof3_canon` step reduction):**
   Evaluating 3 candidates (`P + S_0`, `P - S_0`, `P + S_1`) should further cut steps below `aut4_bestof2_canon` (expected `0.78x–0.86x` of `aut4_only`). `[pcc:unverified]`
4. **P4 (0-mul scoring wall-clock payoff):**
   Because `j = 1728` abscissa canonicalization `min(x, p - x)` requires **0 field multiplications** (unlike `j = 0`'s 1-mul `omega * x`), `aut4_bestof2_canon` should achieve `< 0.97x` pooled wall-clock `ns/solve` vs `aut4_only` at `22–24` bits (upper 95% CI `< 1.00`). For `aut4_bestof3_canon`, extra fused `dx_1` muls and branching may trade off against the stronger step cut; it is tested against the same `< 0.97x` wall-clock threshold. `[pcc:unverified]`
5. **P5 (Exactness and restarts):**
   All `4,800 / 4,800` blind solves recover `[x_hat]G == Q`, with mean `restarts < 1.0` per solve across every `(bits, arm)` cell. `[pcc:unverified]`
