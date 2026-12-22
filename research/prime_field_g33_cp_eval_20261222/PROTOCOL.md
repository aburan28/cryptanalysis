# Protocol: G33-009-CP-EVALUATOR-20261222

## Question

Does a concrete same-target `S_4` (`2|2`, rank `6`) or `S_5` (`2|2` fixed `x_R`, generic rank `15`, order-`4` rank `6`, order-`8` rank `13`) CP/Waring low-rank tensor evaluator beat either:

1. direct `E(F_p)` secant/MITM pair-sum table join (`direct_secant_mitm_join`) in charged `F_p` ops per independent relation, or
2. matched cycle-free distinguished-point Pollard rho (`cyclefree_pollard_rho`) on blind ECDLP solves `[x_secret]G = Q`?

All empirical figures are tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted by this experiment.

## Fixed Curve Panel

1. **Prime-order curves** (blind ECDLP + `S_4` + generic `S_5` comparison):
   - `p = 1009`, `p = 4099`, `p = 16411`, `p = 65537`
   - Deterministic short-Weierstrass curves `E: y^2 = x^3 + A x + B` with prime group order `n = #E(F_p)`.
2. **Cofactor-8 curves** (`S_5` torsion rank-drop verification + order-`4` rank-`6` and order-`8` rank-`13` evaluator arms):
   - For each `p in {1009, 4099, 16411, 65537}`, a curve `E: y^2 = x^3 + A x + B` with cyclic 8-torsion point `T_8`, giving `T_4 = 2 T_8` (exact order `4`) and `T_2 = 4 T_8` (exact order `2`).

## Factor Bases and Target Definition

- Factor base sizes: `|V| in {8, 12, 16, 24}` distinct `x`-coordinates of rational points in `E(F_p)`.
- Pair count: `m = |V| * (|V| - 1) / 2` in `{28, 66, 120, 276}`.
- Canonical relation key: sorted pair-of-pairs `((i, j), (k, l))` with `i < j`, `k < l`, `(i, j) <= (k, l)`, and canonical sign mask verifying `+-P_i +-P_j +-P_k +-P_l = R` (`R = O` for `S_4`, `R = target` for `S_5`).
- All relation-producing arms must achieve `100%` exact relation parity with `direct_secant_mitm_join` on identical `(p, |V|, R)`.

## Four Arms

1. `cp_rank6_s4_evaluator`: Exact closed-form rank-`6` Bezout resultant CP splitting of `S_4(x_1, x_2, x_3, x_4) = sum_{t=1}^6 u_t(x_1, x_2) v_t(x_3, x_4)`. Charges basis precomputation, all `m(m+1)/2` inner products, root extraction on zero hits, signed point lifting, and canonical relation-key matching.
2. `cp_rank15_s5_evaluator`: Exact CP splitting of `S_5(x_1, x_2, x_3, x_4; x_R)` computed by exact rank-`r` matrix factorization over `F_p` (`r = 15` generic / order-`2`, `r = 6` order-`4`, `r = 13` order-`8`). Charges basis precomputation, CP matrix factorization, all inner products, root extraction/lifting on zero hits, and canonical relation-key matching.
3. `direct_secant_mitm_join`: Direct `E(F_p)` pairwise sum/difference computation (`P_i + P_j`, `P_i - P_j`) with hash-table MITM join keyed by `x`-coordinate (`R = O`) or target difference `R - (+-P_i +-P_j)` (fixed `R`). Charges all `F_p` ops in curve arithmetic and point lifting/verification.
4. `cyclefree_pollard_rho`: Deterministic cycle-free distinguished-point Pollard rho (`16`-branch `r`-adding walk) on blind `[x_secret]G = Q` over the 4 prime-order curves. Charges every `F_p` op during walk initialization and steps until verified key recovery. `[pcc:unverified]`

## Cost Accounting

A single centralized `FpOps` counter records `mul`, `sqr`, `add_sub`, and `inv` for every arm:

- `raw_muls = mul + sqr`
- `total_fp_ops = mul + sqr + add_sub + inv`
- `charged_eq_muls = mul + sqr + 10 * inv` (primary metric; sensitivity also checked at `inv_weight = 1` and `total_fp_ops`).

## Pre-registered Falsifier

Either `cp_rank6_s4_evaluator` or `cp_rank15_s5_evaluator` beats `direct_secant_mitm_join` in charged `F_p` ops per independent relation across `>= 2` primes `p >= 4099`, OR beats `cyclefree_pollard_rho` on blind DLP solves at `p >= 16411`.

## Controls and Determinism

- Exact rank verification at every prime on cofactor-8 curves: `S_4` rank `6`; `S_5` generic rank `15`, order-`2` rank `15`, order-`4` rank `6`, order-`8` rank `13`.
- A/A replicate control: re-running the full measurement with identical seeds produces bit-identical op counts, ranks, relation sets, and recovered discrete logs.
- Fixed seeds in `SEEDS.json`.
