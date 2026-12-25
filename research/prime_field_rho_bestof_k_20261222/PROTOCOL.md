# Protocol: RHO-BESTOF-K-INDEGREE-20261222

**Lead:** `LEAD-RHO-best-of-candidates-indegree`  
**Title:** Best-of-`k` Candidate Image Walk `(P + R, P - R)` Sharing One Montgomery Inversion vs Cycle-Free DP Pollard Rho  
**Date:** 2026-12-22  
**Branch:** `research/prime-rho-bestof-k-20261222`  
**Status:** Frozen before implementation and measurement.

> All empirical quantities reported by this experiment carry `[pcc:unverified]`. Zero `PCC-*` IDs are minted. This is a constant-factor engineering test; the asymptotic ECDLP exponent remains `0.50`.

## 1. Scientific Question

Choosing the best-scoring of `k` candidate next states induces an image-point density proportional to `k u^{k-1}`, yielding a theoretical birthday-collision step speedup of `[pcc:unverified]`:

$$S_{\text{theory}}(k) = \sqrt{\frac{k^2}{2k - 1}}$$

- `k = 1`: `1.0000x`
- `k = 2`: `1.1547x` (`sqrt(4/3)`)
- `k = 3`: `1.3416x` (`sqrt(9/5)`)
- `k = 4`: `1.5119x` (`sqrt(16/7)`)

For `k = 2`, the pair `P + R` and `P - R` shares the exact same affine denominator `(x(P) - x(R))`, so both candidate `x`-coordinates share a single Montgomery inversion:

- `plain_dp_rho` (`k = 1`): `2M + 1S` + `1` denominator per walk step.
- `best_of_2_shared_pm` (`k = 2`): `3M + 2S` + `1` denominator per walk step (only `+1M + 1S` for the second candidate's `x`-coordinate; `y` is computed only for the winner).
- `best_of_3_rho` (`k = 3`): `4M + 3S` + `3` denominators per walk step (3 independent table steps batched in the same inversion array).
- `best_of_4_rho` (`k = 4`): `5M + 4S` + `2` denominators per walk step (2 `+-R` pairs sharing 2 denominators, batched in the same inversion array).

Montgomery batch inversion of `m` denominators costs `3(m - 1)M + 1I`, so as batch size `W` grows, the inversion term `I / (W * d)` vanishes and the marginal `+1M + 1S` cost per extra candidate is weighed against the collision-step speedup `S_theory(k)` `[pcc:unverified]`.

## 2. Curves (Prime-Order Short Weierstrass `y^2 = x^3 + ax + b mod p`)

| Curve ID | `p` | Bits | `p mod 4` | `a` | `b` | Group order `n` (prime) | Generator `G` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `p65537` | `65537` | `17` | `1` | `2` | `25` | `65371` | `(0, 5)` |
| `p262147` | `262147` | `19` | `3` | `1` | `6` | `262111` | `(0, 54149)` |
| `p1048583` | `1048583` | `21` | `3` | `2` | `22` | `1048799` | `(0, 432772)` |

Note: the prompt describes these three primes as `16..20` bits; their exact bit lengths are `17, 19, 21` bits (`floor(log2(p))` is `16, 18, 20`).

## 3. Experimental Design

- **Grid:** `3` curves x `7` batch sizes `W in {1, 4, 8, 16, 32, 64, 256}` x `4` walk strategies x `40` blind `[x_secret]G = Q` solves per `(p, W, k)` cell (`3360` total solves per run).
- **Walk table:** `r = 32` deterministic precomputed steps `R[j] = [alpha_j]G + [beta_j]Q` (`j in 0..31`) generated from the run seed.
- **Partition & scoring:** `j = (mix64(x_P)) & 31`. Candidate score is `mix64(x_cand ^ score_salt)`; the walk selects the candidate with the smallest `score`.
  - `plain_dp_rho`: `P + R[j]`.
  - `best_of_2_shared_pm`: `{P + R[j], P - R[j]}` (1 shared denominator).
  - `best_of_3_rho`: `{P + R[j_0], P + R[j_1], P + R[j_2]}` with `j_m = (j + 11*m) & 31` (3 denominators).
  - `best_of_4_rho`: `{P + R[j_0], P - R[j_0], P + R[j_1], P - R[j_1]}` with `j_1 = (j_0 + 17) & 31` (2 shared denominators).
- **Distinguished points (DP):** `(x & ((1 << dp_bits) - 1)) == 0`, with `dp_bits = 4` (`dp_period = 16`).
- **Cycle-free escape:** Stateless 1-step doubling `P <- 2P` (`a <- 2a, b <- 2b`) whenever a walk takes `escape_steps = 20 * 16 = 320` steps without emitting a DP. Zero fruitless cycles occur.
- **Degenerate cases:** `P == O`, `R[j] == O`, `x_P == x_R` (`P == +-R`) are handled explicitly via point doubling / identity fallback and every executed `M, S, I` is charged to the exact counter.
- **Blindness:** Each solver receives only `(curve, G, Q, dp_bits, seed, walk_kind, W)`. The secret `x_secret` is held strictly outside the solver and verified only after recovery (`x_hat == x_secret` and `[x_hat]G == Q`) `[pcc:unverified]`.
- **A/A replicate control:** A paired replicate run executes `plain_dp_rho` vs `plain_dp_rho` on identical seed sets to bound instrument noise (expected ratio `1.000`).

## 4. Metrics & Cost Model

Every field operation executed during the solve is counted exactly:

- `steps`: total walk steps executed across all `W` walks until collision recovery.
- `M`, `S`, `I`: exact counts of field multiplications, field squarings, and field inversions (including Montgomery batch inversion prefix/suffix products `3(m-1)M + 1I` and any fallback doublings/inversions).
- `cost_w10 = M + S + 10 * I` (primary sensitivity model: `inv_weight = 10`).
- `cost_w30 = M + S + 30 * I` (high-inversion sensitivity model: `inv_weight = 30`).
- `collision_speedup(k) = mean_steps(plain_dp_rho) / mean_steps(k)`.
- `cost_ratio_w10(k, W) = mean_cost_w10(k, W) / mean_cost_w10(plain_dp_rho, W)`.
- `cost_ratio_w30(k, W) = mean_cost_w30(k, W) / mean_cost_w30(plain_dp_rho, W)`.
- `W*`: largest batch size (if any) where `cost_ratio < 1.00` (break-even batch size) `[pcc:unverified]`.

## 5. Pre-Registered Falsifier

- **Primary falsifier:** Net `F_p` ops per solve of `best_of_2_shared_pm` drops below **`0.97x`** of `plain_dp_rho` at `W in {16, 32, 64, 256}` (under `inv_weight = 10`).
  - If `cost_ratio_w10 < 0.97` at any `W in {16, 32, 64, 256}` consistently across curves: **CONFIRMED** (real constant-factor speedup for batched prime-field rho) `[pcc:unverified]`.
  - Otherwise (`>= 0.97x` across `W in {16, 32, 64, 256}`): **FALSIFIED** (shared-denominator `best_of_2` does not beat batched `plain_dp_rho` once Montgomery batching amortizes inversion).
- We also evaluate the same threshold under `inv_weight = 30` as a pre-registered sensitivity check.

## 6. Lean 4 & Otto Verification

- **Lean 4 (`lean/BestOfKIndegree.lean`, `leanprover/lean4:v4.34.1`, zero deps, `0 sorry`, standard axioms only):**
  1. Shared-denominator algebraic identity for `x(P + R)` and `x(P - R)` sharing `(x_P - x_R)^{-1}` over any `CommRing` / `Field`.
  2. Collision-factor inequality `k^2 >= 2k - 1` for all `k : Nat`, and strict inequality `k^2 > 2k - 1` for all `k >= 2`.
- **Otto (`otto_lab/`):** Preregistered A/B test comparing `best_of_2_shared_pm` vs `plain_dp_rho` with A/A control and pinned scripts, verified with `otto audit --reverify` exit `0` `[pcc:unverified]`.
