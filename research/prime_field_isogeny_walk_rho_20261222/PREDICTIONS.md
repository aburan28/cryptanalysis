# ISOGENY-WALK-RHO-20261222 — Frozen Predictions

These predictions are frozen prior to implementing or running any benchmark.

## P1 — Exact Correctness
- **Prediction:** All 3 arms (`rho_neg_single`, `rho_velu_transport_only`, `rho_iso_dual_walk`) achieve `100%` verified `[x]G == Q` across all 9,600 blind solves (8 curves $\times$ 2 streams $\times$ 3 arms $\times$ 200 solves/cell).

## P2 — Step Ratio (No Extra Collision Equivalence)
- **Prediction:** Because a Vélu $\ell$-isogeny $\varphi: E \to E'$ restricted to the prime-order subgroup $E(\mathbb{F}_p)[r]$ is a group isomorphism (a bijection onto $E'(\mathbb{F}_p)[r]$), neither `rho_velu_transport_only` nor `rho_iso_dual_walk` creates any extra collision-class equivalence beyond negation ($\{\pm 1\}$).
- Therefore, pooled `steps` ratios vs `rho_neg_single` at 20–22 bits will stay near `1.00x` (within `[0.93, 1.07]` for 95% CIs), and **neither** arm will achieve `< 0.90x` pooled steps.

## P3 — Wall-Clock Overhead of Dual Walk
- **Prediction:** `rho_velu_transport_only` pays only a one-time Vélu transport of $(G, Q)$ (amortized to ~0 at 20–22 bits), so its pooled wall-clock `ns/solve` ratio vs `rho_neg_single` will be near `1.00x`.
- **Prediction:** `rho_iso_dual_walk` pays a Vélu evaluation $\varphi(P)$ on every step of the $E$-half of the walk, so its pooled `field_muls` and wall-clock `ns/solve` ratios vs `rho_neg_single` will be strictly **`> 1.00x`** (worse than baseline).

## P4 — Falsifier Verdict
- **Prediction:** Falsifier will **NOT** fire; null hypothesis (no collision-class speedup from small-degree $\ell$-isogeny transport/dual-walk) will be retained.

## P5 — Stream Consistency
- **Prediction:** Independent Stream A and Stream A' will agree in direction and magnitude (step ratios centered near `1.00x` on both streams).
