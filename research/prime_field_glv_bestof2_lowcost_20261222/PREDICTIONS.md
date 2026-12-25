# Predictions: `GLV-BESTOF2-LOWCOST-20261222`

**Status:** FROZEN (Commit 1). Do not edit after Commit 1.
All empirical expectations are pre-registered hypotheses carrying `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

1. **P1 (Step reduction preserved):** Both `glv6_bestof2_cheap_x` and `glv6_bestof2_shared_batch` preserve a ~`7–9%` step reduction relative to `glv6_only` at `22–24` bits (ratio `~0.91–0.93`) because scoring raw `x_+` vs `x_-` on a canonical `P` remains a deterministic hash-min selector on the GLV-6 quotient walk `[pcc:unverified]`.
2. **P2 (Ops30 reduction over `full`):** Avoiding dual GLV-6 canonicalization saves `2` muls/step in `cheap_x` and an additional `1` mul/step via `omega^2 * x = -(x + omega * x) mod p` in `shared_batch`, lowering `ops30` sharply relative to `glv6_bestof2_full` `[pcc:unverified]`.
3. **P3 (Wall-clock crossover):** `glv6_bestof2_full` stays near parity (`~0.98–1.02x` of `glv6_only`), while `glv6_bestof2_cheap_x` and especially `glv6_bestof2_shared_batch` move meaningfully below `1.0x`; the pre-registered falsifier tests whether either clears `< 0.96x` pooled wall-clock `ns/solve` at `22–24` bits with upper 95% CI `< 0.99` `[pcc:unverified]`.
4. **P4 (Stability & Exactness):** All 4 arms achieve `4,800 / 4,800` (`100.0%`) exact `[x_hat]G == Q` recoveries and mean `restarts < 1.0` per solve across `20, 22, 24` bits `[pcc:unverified]`.
