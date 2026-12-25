# Pre-Registered Predictions (`ZS3-TUPLE-PRUNING`)

Frozen before any implementation or measurement on branch `research/zhang-zs3-tuple-pruning-20261221` `[pcc:unverified]`.

- **P1 (Calibration controls and exact Fourier reconstruction):**
  1. The equal-mass flat-spectrum positive calibration control (`Control Pos`) requires `K_eps = ceil((1 - eps) N_f)` in `8/8` `(B, g)` cells at every `eps in {2^-10, 2^-20, 2^-30}`, yielding `gamma_1, gamma_2, gamma_fe in [3.95, 4.02]` (reflecting the exact `+ 1` offset in `P_0(B) = 8 (floor(4 B^2 / 3) + 1)`) and period-normalized `gamma_nf in [3.999, 4.001]` `[pcc:unverified]`.
  2. The single-spike frequency-delta negative control (`Control Neg`) requires `K_eps = 1` in `8/8` `(B, g)` cells at every `eps`, yielding `gamma_1 = gamma_2 = gamma_fe = gamma_nf = 0.000000` `[pcc:unverified]`.
  3. Full `2g`-dimensional Fourier inversion reproduces the exact multi-level periodic indicator `Phi(u_1, ..., u_{2g})` to max absolute error `< 1e-12`, and the exact meet-in-the-middle `2g = 4` counter agrees with naive exhaustive `N_f`-tuple enumeration with `0` count mismatches `[pcc:unverified]`.

- **P2 (Multi-level damped-congruence and integer-resolving Gaussian tuple scaling at `eps = 2^-20`):**
  1. **Primary `H0` prediction (`gamma >= 3.2`):** For Zhang's exact Section 8.2 damped-congruence periodic window (`Arm A`, `P_f = 24`), its undamped congruence ablation (`Arm A0`, `P_f = 0`), and the integer-resolving Gaussian-smoothed periodic indicator (`Arm B`, `sigma = 0.5`), the fitted scaling exponents at `eps = 2^-20` satisfy **`gamma_1 >= 3.2`, `gamma_2 >= 3.2`, and `gamma_fe >= 3.2`** (in both `l_1` primary `K_eps` and Parseval `l_2` `K_{eps, l2}`) `[pcc:unverified]`.
  2. **Mechanism diagnostic (`Arm C`, coarse non-admissible `sigma = B`):** Blurring `O(B)` adjacent integer norms together reduces effective per-level bandwidth to `O(B)`, yielding `gamma_1, gamma_2, gamma_fe in [1.80, 2.25]` (`O(Y^2)`) at the cost of violating Lemma 6.1's simultaneous residue identity (`max_z |sum_j w_j a_j(z) - 1| > 0.1`) `[pcc:unverified]`.

## Falsifier

If any integer-resolving multi-level window (`Arm A`, `Arm A0`, or `Arm B`) achieves **`gamma <= 2.2`** across `g = 1, 2` (`gamma_1 <= 2.2` and `gamma_2 <= 2.2`) at `eps = 2^-20` with all `P1` calibration controls passing, `H0` is falsified: flag `tuple-pruning` as an **OPEN SUB-EXPONENTIAL LEVER** and compute the updated `L_q[1/2, c]` constant and Pollard-rho bit crossovers (`asymptotic`, `rule (4.1)`, and `tuned`) via PR #2970's cost-map formula `[pcc:unverified]`. Conversely, if `gamma >= 3.2` holds across `g = 1, 2` with calibration passing, `tuple-pruning` is closed on integer-resolving congruence windows, and we report the resulting cost-map read-back showing that no surviving cell of PR #2970's 72-cell option lattice reaches strictly below `sqrt(6) = 2.4495` `[pcc:unverified]`.
