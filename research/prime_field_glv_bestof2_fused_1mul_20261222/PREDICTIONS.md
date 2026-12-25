# Predictions: `GLV-BESTOF2-FUSED-1MUL-20261222`

**Status:** FROZEN (Commit 1). Do not edit after Commit 1.

All numeric predictions carry `[pcc:unverified]` until measured and audited.

- **P1 (Canonical-orbit step win retained):** `glv6_bestof2_fused_1mul` produces the exact same canonical abscissa `cx_±` as `glv6_bestof2_full` on every curve (`ω^2 x = -(x + ωx) mod p`), so its pooled `{24, 26}`-bit step ratio vs `glv6_only` matches `glv6_bestof2_full` near `0.90x–0.93x` and clears `< 0.94x` (upper 95% CI `< 0.98`) `[pcc:unverified]`.
- **P2 (Ops30 reduction over `full`):** Replacing 2-mul canonicalization on both branches with 1-mul canonicalization (`-2` muls/step vs `full`) plus pre-negated `s.neg_y` reduces pooled `ops30` vs `glv6_bestof2_full` by `~10–15%` `[pcc:unverified]`.
- **P3 (Wall-clock vs `glv6_only`):** Because `glv6_only` also uses the 1-mul identity here, `fused_1mul` pays `+2` extra muls (`lam_-`, `canon_x(x_-)`) and `+1` extra sqr (`x_-`) per step against `~8–9%` fewer steps; wall-clock `ns/solve` may hover near `0.95x–1.01x` at `{24, 26}` bits (uncertain whether upper 95% CI clears `< 1.00`) `[pcc:unverified]`.
- **P4 (`k = 3` trade-off):** `glv6_bestof2_fused_1mul_k3` lowers `steps/sqrt(n)` further (toward `~0.50–0.53 * sqrt(n)` at 26b) at the cost of extra `dx` batch-inversion muls (`+3` muls/step) and a third candidate evaluation, so wall-clock is likely slightly slower than `fused_1mul` `[pcc:unverified]`.
- **P5 (Exactness and stability):** `6,400 / 6,400` (`100.0%`) solves satisfy `[x_hat]G == Q` with mean `restarts < 0.1` across every `(bits, arm)` cell `[pcc:unverified]`.
