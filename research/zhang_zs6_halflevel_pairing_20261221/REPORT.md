# Two-Branch Carry-Coupled Radix-`B` Kernel Rank and Level-Collapse Audit (`ZS6-HALF-LEVEL-PAIRING`)

## Executive summary

We tested the `fewer-levels` lever (`2g -> g` frequency axes, dropping Proposition 8.1's tuple factor from `Theta(Y^4)` to `Theta(Y^2)` so `e_node: 6 -> 4` in PR #2970's constant map `c = 2 sqrt(e_node / rho)` when `e_out <= 2 e_node`, else `e_out / sqrt(rho (e_out - e_node))`) of K. Zhang's `L_q[1/2, sqrt(12)]` sphere-sum ECDLP schedule across `A in {2, 3, 4}` (`B = A^2 + 1 in {5, 10, 17}`) and `g in {1, 2}` (`Y = B^g in {5, 10, 17, 25, 100, 289}`) `[pcc:unverified]`. Across all `6` exact `(B, g)` cells, `4` primary seeds plus `4` disjoint `A/A` seeds, and `28/28` audited Otto runs, **the `O(Y^{<= 0.50})` falsifier did not fire (`falsifier_fired = false`)** `[pcc:unverified]`:

- **Two-argument `(u, v)` SVD rank stays `Theta(Y^1)` (`P3` confirmed, Otto `refuted` on rank collapse):** Direct complex one-sided Hestenes-Jacobi SVD (`eps = 1e-9`, max reconstruction error `1.406e-13 < 1e-12`) gives `eta_mean = 0.985054` (`eta_fe = 0.977035`, `A/A` gap `0.001619`, Otto median `eta_milli = 1000` with `R_eps = 289` on seeds `102..104` and `215` on seed `101` from near-`7/11` rational frequency-arc clustering on `T`) on the full-box integer quadratic-congruence phase `K_box(u, v) = exp(2 pi i a ((u + v)^2 mod M) / M)` (`Arm C`), and `eta_mean = 1.037171` (`eta_fe = 1.068583`, `A/A` gap `0.000000`, ranks `[4, 10, 16, 22, 100, 286]`) on `carry_coupled_sphere` (`Arm D`), wrapped modulo-`P_0(B)` irrational phase `carry_coupled_wrapped_irr` (`Arm D-wrap`), and Zhang's Section 5.3/6.1 two-branch parallelogram congruence + Lemma 6.1 weight-table kernel `two_branch_net_parallelogram` (`Arm E`) `[pcc:unverified]`.
- **Exact `3^g` carry-conditioning separation holds across digit levels on digit-additive kernels (`P2a` confirmed) and fails as a `<= 3^g (1 + g B^2)` `(u, v)` rank-1 decomposition (`P2b` confirmed):** Across all `94,560` `(u, v)` pairs per seed, balanced radix-`B` carries lie strictly in `{-1, 0, +1}` with `0` range, partition, or transfer violations `[pcc:unverified]`. For the digitwise-additive carry-coupled norm kernel `K_digit(u, v)` (`Arm B`), conditioning on the boundary carry `c_0 in {-1, 0, +1}` decomposes the `g = 2` level-unfolded matrix `K_lvl((u_0, v_0), (u_1, v_1))` into **`3` exact Kronecker terms** across `B = 5, 10, 17` with relative Frobenius error `<= 7.624e-16 < 1e-12` (`<= 8.003e-16` with `(c_0, J_0)` norm conditioning under sphere cutoff), and adding a **`g`-axis** 1D DFT over `w_l = u_l + v_l` (`2 B - 1` modes per level) yields an exact rank-1 `(u, v)` expansion with error `<= 8.876e-15 < 1e-12` (`Theta(Y^{2 + log_B 3})` tuples in Proposition 8.1) `[pcc:unverified]`. Without per-level Fourier modes, optimal rank-1 `(u, v)` approximation per `(c, J_u)` slice (`3..340` terms) leaves `0.3941..0.8492` relative Frobenius error because each single level's carry-window indicator and `2 u_l v_l` cross-term have `(u_l, v_l)` rank `B` `[pcc:unverified]`.
- **Cross-level `2 B d_0 (d_1 + B c_1)` and two-branch `(u + v, u - v)` coupling break `O(3^g)` level separation (`P3` mechanism):** At `g = 2` across `B in {5, 10, 17}`, the across-level unfolding rank jumps from `1, 1, 1` (`Arm A` polarized) and `3, 3, 3` (`Arm B` `K_digit`) to **`9, 19, 33` (`= 2 B - 1 = Theta(B)`)** on `Arm C` (`K_box`), `13, 38, 100` (`Theta(B^2)`) on `Arm D` (`K_full`), and **`21, 100, 286` (`Theta(B^2)`)** on `Arm E` (`K_net`), obstructing `2g -> g` Fourier-axis collapse `[pcc:unverified]`.
- **PR #2970 constant-map closure:** Reading the obstructed `2g`-axis scaling back through PR #2970 leaves `e_node = 6.0000` and `c = sqrt(12) = 3.464102` (`424`-bit asymptotic crossover at `D_star = 1`, against hypothetical `fewer-levels` `c = 2.886751` single-tape / `2.828427` RAM) `[pcc:unverified]`. Following `ZS-1a` (#2969), `ZS-2` (#2973), `ZS-4` (#3172), and `ZS-3` (#3178), closing `ZS-6` (`fewer-levels`) closes the **final untested exponent lever** in PR #2970's 72-cell lattice (`0 / 72` surviving routes below `c = sqrt(12)`, and `0` below `sqrt(6) = 2.4495`) `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing benchmark record `20261221T1708Z-zhang-zs6-halflevel-pairing-r1`. No curve or ECDLP instance is evaluated and zero `PCC` identifiers are minted `[pcc:unverified]`.

![Two-branch carry-coupled SVD rank scaling and g=2 across-level unfolding jump](REPORT.svg)

## Exact SVD rank scaling across arms (`eps = 1e-9`, `4` primary + `4` `A/A` seeds)

| Arm | `R_eps` on `Y = [5, 10, 17, 25, 100, 289]` (seed 101) | `eta_mean` | `eta_fe` | `A/A` gap | Otto median `eta_milli` | Verdict |
|---|---|---:|---:|---:|---:|---|
| Control: `full_rank_baseline` | `5, 10, 17, 25, 100, 289` | `1.0000` | `1.0000` | `0.0000` | `1000` (`A/A` `0 ppm`) | `P1` pass `[pcc:unverified]` |
| Arm A: `carry_free_polarized_box` | `1, 1, 1, 1, 1, 1` | `0.0000` | `0.0000` | `0.0000` | `0` (`+1,000,000 ppm`) | `P1` pass `[pcc:unverified]` |
| Arm A: `carry_free_polarized_sphere` | `3, 4, 6, 5, 11, 21` | `0.4674` | `0.5801` | `0.0000` | — | `P1` (`<= |N_{<=J}|`, err `<= 7.1e-16`) `[pcc:unverified]` |
| Control: `smooth_nonwrapping_control` | `5, 6, 7, 7, 7, 7` | `0.0668` | `0.0549` | `0.0000` | `67` (`+933,000 ppm`) | `P1` pass (`R_eps <= 7`) `[pcc:unverified]` |
| Arm B: `carry_conditioned_digit_box` | `5, 10, 17, 25, 100, 289` | `1.0000` | `1.0000` | `0.0000` | — | `P2b` (`Theta(Y)` without DFT) `[pcc:unverified]` |
| Arm B: `carry_conditioned_digit_sphere` | `4, 10, 16, 22, 100, 286` | `1.0372` | `1.0686` | `0.0000` | — | `P2b` (`Theta(Y)` without DFT) `[pcc:unverified]` |
| Arm C: `carry_coupled_box` (Falsifier) | `5, 10, 17, 25, 100, 215` (`289` on `102..104`) | `0.9851` | `0.9770` | `0.0016` | `1000` (`0 ppm`, killed) | `P3` confirmed (`>> 0.50`) `[pcc:unverified]` |
| Arm D: `carry_coupled_sphere` | `4, 10, 16, 22, 100, 286` | `1.0372` | `1.0686` | `0.0000` | `1037` (`-37,000 ppm`, killed) | `P3` confirmed `[pcc:unverified]` |
| Arm D-wrap: `carry_coupled_wrapped_irr` | `4, 10, 16, 22, 100, 286` | `1.0372` | `1.0686` | `0.0000` | — | `P3` confirmed `[pcc:unverified]` |
| Arm E: `two_branch_net_parallelogram` | `4, 10, 16, 22, 100, 286` | `1.0372` | `1.0686` | `0.0000` | `1037` (`-37,000 ppm`, killed) | `P3` confirmed `[pcc:unverified]` |

## `3^g` carry-conditioning audit (`P2`) and `g = 2` across-level unfolding (`P3`)

| Cell `(A, B, g, Y)` | `P_0(B)` / `N_f^{(2g)}` vs `3^g P_0^g` | `g`-axis DFT rank-1 err (`J_sph`) | Literal `(c, J_u)` rank-1 err (`K_digit` / `K_full`) | `g=2` `3`-slice Kronecker err (`K_digit` box / sph) | `g=2` level-unfold rank (`A` / `B` / `C` / `D` / `E`) |
|---|---|---:|---|---:|---|
| `(2, 5, 1, 5)` | `272` / `7.40e4` vs `816` | `7.89e-16` (`81` terms) | `0.3941 / 0.3941` (`3` slices) | — | — |
| `(3, 10, 1, 10)` | `1072` / `1.15e6` vs `3,216` | `3.27e-15` (`342` terms) | `0.5181 / 0.5181` (`13` slices) | — | — |
| `(4, 17, 1, 17)` | `3088` / `9.54e6` vs `9,264` | `4.91e-15` (`891` terms) | `0.5875 / 0.5875` (`21` slices) | — | — |
| `(2, 5, 2, 25)` | `272` / `5.47e9` vs `6.66e5` | `2.42e-15` (`4,374` terms) | `0.7172 / 0.7161` (`26` slices) | `7.62e-16 / 8.00e-16` | `1 / 3 / 9 / 13 / 21` |
| `(3, 10, 2, 100)` | `1072` / `1.32e12` vs `1.03e7` | `5.01e-15` (`64,980` terms) | `0.7846 / 0.7554` (`148` slices) | `3.08e-16 / 2.98e-16` | `1 / 3 / 19 / 38 / 100` |
| `(4, 17, 2, 289)` | `3088` / `9.09e13` vs `8.58e7` | `8.88e-15` (`411,642` terms) | `0.8428 / 0.8492` (`340` slices) | `3.80e-16 / 3.74e-16` | `1 / 3 / 33 / 100 / 286` |

All entries come from `results-summary.json` (`47.92 s` single-thread runtime, `0` carry violations) `[pcc:unverified]`.

## PR #2970 constant-map read-back and formal verification

| Schedule / hypothesis | `e_out` | `e_node` | `rho` | `c` (`L_q[1/2, c]`) | Asym. rho xover (`D_star=1`) | Standing |
|---|---:|---:|---:|---:|---:|---|
| Paper baseline & **measured `ZS-6` read-back** | `10.0` | `6.0000` | `2.0` | **`3.464102`** (`sqrt(12)`) | `424` bits | Tight (`fewer-levels` obstructed) `[pcc:unverified]` |
| `3^g` carry-conditioned digit-only (`B = 5 / 10 / 17`, RAM) | `8.0` | `4.6826 / 4.4771 / 4.3878` | `2.0` | `3.0603 / 2.9924 / 2.9624` | `316 / 300 / 293` bits | Blocked by `2 B d_0 d_1` & `(u+v, u-v)` `[pcc:unverified]` |
| Hypothetical `fewer-levels` (`single-tape` / `RAM`) | `10.0 / 8.0` | `4.0000` | `2.0` | `2.886751 / 2.828427` | `275 / 262` bits | Refuted (`P3`, `eta ~ 1.0`) `[pcc:unverified]` |
| Hypothetical `fewer-levels + smooth-cutoffs + RAM` | `8.0` | `4.0000` | `4.0` | `2.000000` | `115` bits | Doubly refuted (`ZS-2` + `ZS-6`) `[pcc:unverified]` |

- **Core Lean 4 (`lean/HalfLevelPolarization.lean`):** Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` and `lean HalfLevelPolarization.lean` exit `0`, `0 sorry`, `#print axioms` reports only `[propext, Classical.choice, Quot.sound]`) proves `polarization_int`, `polarization_vec`, `carry_transfer_general` (`radixEval B (vecAdd u v) = radixEval B d + c_top B^g - c0`), `carry_transfer_zero_in`, `balanced_step_carry_confined` (`c_out in {-1, 0, +1}` for all `B >= 2`), `balanced_step_unique`, and `two_level_carry_square_cross_term` isolating `2 B d0 (d1 + B c2)` `[pcc:unverified]`.
- **Otto lab & gates:** `otto_lab/` audited (`otto audit` exit `0`, `31` entries, chain intact, `28/28` runs, all `3` controls passed, `3` candidate arms judged `refuted`); `cargo test --release` (`5/5`) and `cargo clippy --all-targets -- -D warnings` (`0` warnings) pass `[pcc:unverified]`.
