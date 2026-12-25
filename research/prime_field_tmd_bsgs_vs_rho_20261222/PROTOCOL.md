# Protocol: TMD-BSGS-VS-RHO-20261222

Date: 2026-12-22
Branch: `research/prime-tmd-bsgs-vs-rho-20261222`
Directory: `research/prime_field_tmd_bsgs_vs_rho_20261222/`
Status: **FROZEN** before implementation and measurement.

## 1. Scientific Question

For **single-instance cold ECDLP** with zero precomputed advice table on ordinary (`j != 0, 1728`) prime-order curves `E / F_p` of bit-length `p in {20, 22, 24, 26}` (full group of prime order `n`, no negation map `{X, -X}`), how does **configurable-memory BSGS** across memory budgets `M = c_M * floor(sqrt(n))` with `c_M in {1/16, 1/4, 1, 4}` compare against `O(1)`-memory **`cyclefree_pollard_rho`** (`W = 16`) in:

1. exact charged operation count **`ops30 = mul + sqr + 30 * inv`**,
2. wall-clock **`ns/solve`**,
3. **`memory_bytes`** (exact live table storage bytes, plus `peak_entries`), and
4. **`T * M` invariance** across `c_M` (`T_giant * M / n` and `T_total * M / n`)?

This study complements PR `#3351` (`RHO-ADVICE-AND-GRUMPY-20261222`), which evaluated multi-target advice-table TMD and store-all grumpy giants (`c = 1.165–1.333`, peak memory = steps).

## 2. Test Curves (Verified Ordinary Prime Order, `j != 0, 1728`)

| Label | Bits | `p` | Curve `y^2 = x^3 + ax + b` | Prime order `n` | Generator `G` | `j` | `t = p+1-n` | `sqrt(n)` | `rho_dp_bits` |
| --- | ---: | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: |
| `c20` | 20 | `1048583` | `a = 2, b = 22` | `1048799` | `(1, 1048578)` | `271195` | `-215` | `1024.11` | `5` |
| `c22` | 22 | `4194319` | `a = 2, b = 47` | `4194217` | `(1, 610707)` | `962287` | `103` | `2047.98` | `6` |
| `c24` | 24 | `16777259` | `a = 1, b = 17` | `16781879` | `(1, 8778154)` | `15848891` | `-4619` | `4096.57` | `6` |
| `c26` | 26 | `67108879` | `a = 2, b = 35` | `67098323` | `(2, 64448332)` | `25510173` | `10557` | `8191.36` | `7` |

## 3. Arms

All five arms operate on the **full prime-order group** `⟨G⟩` without the negation map `{X, -X}` and share the exact same **`W = 16` Montgomery batch inversion** over affine Weierstrass points.

1. **`bsgs_m1_16`**: Cold BSGS with baby-step table size `M = floor(sqrt(n) / 16)`. Builds the baby table from scratch per solve (`j * G` for `j = 0..M-1`), then walks giant steps `Q - i * M * G` in batches of `W = 16` until a collision is found.
2. **`bsgs_m1_4`**: Cold BSGS with `M = floor(sqrt(n) / 4)`.
3. **`bsgs_m1`**: Cold BSGS with `M = floor(sqrt(n))` (balanced budget).
4. **`bsgs_m4`**: Cold BSGS with `M = 4 * floor(sqrt(n))` (over-allocated baby table).
5. **`cyclefree_pollard_rho`**: `W = 16` Montgomery-batched cycle-free distinguished-point Pollard rho (`32`-branch `r`-adding walk, affine EC additions, DP probability `p_dp = 2^{-dp_bits}`, fresh offset restart on cycle cap).

## 4. Experimental Design & Reproducibility

- **Blind solves per cell:** `n_solves = 48` independent random secrets `x_secret in [1, n - 1]` with `Q = [x_secret]G` (`>= 40` blind solves per cell). Solvers receive only `(E, G, n, Q)` and must return `x` satisfying `[x]G == Q`.
- **Two independent streams:** Stream `A` and independent Stream `A'` with disjoint seeds from `SEEDS.json`. Total cells = `4 curves x 5 arms x 2 streams = 40` (`1,920` blind solves).
- **Exact recovery requirement:** `100%` (`1,920 / 1,920`) of returned `x` must satisfy `[x]G == Q`.
- **Charged `F_p` cost model:** Track exact counts of field multiplications (`mul`), squarings (`sqr`), and inversions (`inv`). Primary metric:
  `ops30 = mul + sqr + 30 * inv`
  (also report `ops10 = mul + sqr + 10 * inv` and raw `steps`).
  Montgomery batch inversion of `m` elements charges `3 * (m - 1)` multiplications and `1` inversion.
- **Memory accounting:**
  - BSGS arms: exact baby-step table slot count `M` and compact table byte size `peak_entries * 24` bytes (`(x: u64, y: u64, j: u64)`).
  - `cyclefree_pollard_rho`: peak stored DP entries and `peak_entries * 32` bytes (`(x: u64, y: u64, a: u64, b: u64)`).
  - Also report `table_cap_bytes` (actual power-of-2 open-addressed hash table capacity bytes) for transparency.

## 5. Metrics

For every `(curve, arm, stream)` cell:
1. `exact_recovery_rate` (must be `1.000`).
2. `mean_steps`, `mean_baby_steps`, `mean_giant_steps`, normalized constant `c = mean_steps / sqrt(n)` and `se_c`.
3. `mean_ops30`, `mean_ops10`, `ops30_per_step`, `ops30_over_sqrt_n`.
4. `mean_wall_ns` (`ns/solve`, measured with `std::time::Instant` around the cold solve including baby-step construction for BSGS).
5. `mean_peak_entries`, `max_peak_entries`, `mean_memory_bytes`, `max_memory_bytes`.
6. For BSGS arms: `t_giant_m_over_n = mean_giant_steps * M / n` and `t_total_m_over_n = mean_steps * M / n`.
7. Ratios vs `cyclefree_pollard_rho` (matched curve & stream, plus pooled A+A'): `ops30_ratio_vs_rho`, `wall_ratio_vs_rho`, `mem_ratio_vs_rho`.

## 6. Pre-registered Falsifier

The hypothesis that `O(1)`-memory `cyclefree_pollard_rho` dominates sub-`sqrt(n)` BSGS on cold single-instance ECDLP is **falsified** if and only if:

> **Any `bsgs` arm with `M <= sqrt(n)/4` beats `cyclefree_pollard_rho` in pooled cold `ops30` AND wall-clock `ns/solve` at `24–26` bits with `100%` `[x]G == Q`.**

Specifically, on the pooled `(Stream A + Stream A')` cold solves for `c24` OR `c26`, there exists `arm in {bsgs_m1_16, bsgs_m1_4}` such that:
- `pooled_mean_ops30(arm) < pooled_mean_ops30(cyclefree_pollard_rho)` **AND**
- `pooled_mean_wall_ns(arm) < pooled_mean_wall_ns(cyclefree_pollard_rho)` **AND**
- `exact_recovery_rate(arm) == 1.0`.

## 7. Lean 4 Formalization Scope

`lean/BsgsAmGm.lean` (zero-dependency core Lean 4 `v4.34.1`, `0 sorry`, standard axioms only) proves the AM-GM optimality of balanced BSGS:
1. `am_gm_bsgs`: for all `M, n : Nat` with `M > 0`, `4 * n <= (M + n / M + 1)^2` and exact rational form `4 * n <= (M + n/M)^2` (via scaled integer identity `4 * M^2 * n <= (M^2 + n)^2`).
2. `am_gm_eq_iff`: `(M^2 + n)^2 = 4 * M^2 * n <-> M^2 = n`.
3. `tm_product_invariant`: exact algebraic identity for the BSGS tradeoff product `T(M) = M + n/M`.
4. `sub_quarter_lower_bound`: when `4 * M <= sqrt_n` (i.e., `16 * M^2 <= n`), `4 * n <= M * (16 * n / (4 * M))` and `(M^2 + n)^2` is strictly larger than the balanced optimum `4 * M^2 * n`.
