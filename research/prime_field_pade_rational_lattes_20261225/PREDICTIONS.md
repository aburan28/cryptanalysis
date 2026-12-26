# Preregistered Predictions (`PRIME-PADE-RATIONAL-LATTES-20261225`)

All predictions below are frozen in Commit 1 prior to code execution and tagged `[pcc:unverified]`.

- **P1 (PC1 Small-`k` Lattès Exact Recovery — confidence 0.99):** On all `16` generic `16..24b` prime-order curves and all `k in {2, 3, 4, 5, 6}` (`80/80` instances), exact Cauchy/Padé reconstruction at `D = k^2` (`M = 2D + 2`) recovers `deg u = k^2`, `deg v = k^2 - 1`, `k = sqrt(deg u)`, and `8,000/8,000` (`100.0%`) held-out predictions, while under-degree `D = k^2 - 1` yields `0/80` nontrivial kernels [pcc:unverified].

- **P2 (PC2 Small-Norm `j = 0` CM Endomorphism Detection — confidence 0.99):** On all `16` `j = 0` `16..24b` prime-order curves and all `5` small-norm Eisenstein pairs `(a, b) in {(2,1), (0,2), (3,1), (0,3), (4,1)}` (`N(alpha) in {3, 4, 7, 9, 13}`, `80/80` instances), exact Cauchy/Padé reconstruction at `D = N(alpha)` recovers `deg u = N(alpha)`, `deg v = N(alpha) - 1`, and `8,000/8,000` (`100.0%`) held-out predictions despite full-size `k = (a + b*lambda) mod N` [pcc:unverified].

- **P3 (Panel 2A Generic Minimal Rational-Degree Floor — confidence 0.97):** Across all `12` generic `10..12b` prime-order curves (`768` random full-size targets `k`), mean normalized minimal rational degree `D_min(k) / ((N - 1)/4)` lies in `[0.98, 1.02]`, matches `random_involution_function_null` with `|Z| < 3.0`, and exhibits log-log scaling exponent `d(log D_min)/d(log N)` in `[0.95, 1.05]` (`Theta(N)`), with `0/768` instances below `sqrt(N)` [pcc:unverified].

- **P4 (Panel 2A `j = 0` CM Hexagonal Voronoï Law & Linear Scaling — confidence 0.95):** Across all `6` `j = 0` `10..12b` prime-order curves (`384` random full-size targets `k`), `D_min(k) == N_min(alpha_k)` holds on `100%` of targets with `N_min(alpha_k) < (N-1)/4`, mean `D_min(k) / ((N-1)/4)` matches the Eisenstein hexagonal Voronoï expectation `1 - pi*sqrt(3)/12 = 0.5465` within `[0.48, 0.62]`, AND `D_min(k)` STILL scales linearly as `Theta(N)` (log-log slope in `[0.90, 1.10]`), giving zero asymptotic `o(N)` or `o(sqrt(N))` compression [pcc:unverified].

- **P5 (Panel 2B Bounded-Degree Padé Held-Out Chance Rate — confidence 0.98):** Across all `24` `14..18b` curves, `96` targets, and `D in {4, 8, 16, 32, 64}` (`480,000` held-out evaluations), the observed held-out match count is statistically indistinguishable from exact uniform chance `sum_i (1000 / p_i)` (`|Z| < 3.0`, zero systematic excess over `1 / p`), and `0/480` bounded-degree fits recover the true map [pcc:unverified].

- **P6 (Panel 2B Matched `W = 16` Pollard Rho & Panel 3 Lean 4 Formalization — confidence 0.99):** Cycle-free `W = 16` Pollard rho verifies `96/96` solves across `14..18b` with mean `S_rho = G_rho / sqrt(N)` in `[1.0, 2.0]`, dominating generic Padé recovery (`O(N^3)` ops) by `> 10^9 x` already at `18b`. Core Lean 4 (`v4.34.1`) compiles cleanly in `< 5 s` with `>= 35` theorems, `0 sorry`, and standard axioms only [pcc:unverified].
