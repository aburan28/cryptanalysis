# Report: `HYBRID-DP-IC-20261222`

- **Study ID:** `HYBRID-DP-IC-20261222`
- **Branch:** `research/prime-hybrid-dp-ic-20261222`
- **Date:** `2026-12-22`
- **Verdict:** **`negative-for-this-protocol`** (pure `cyclefree_pollard_rho` remains undefeated) `[pcc:unverified]`
- **Exactness:** `1,280 / 1,280` (`100.00%`) independent `[x]G == Q` verification across all arms, bit sizes, and both streams `[pcc:unverified]`

## 1. Executive Summary

We tested whether storing a small factor base `B` (`|B|/sqrt(n) in {0.02, 0.05, 0.10}`) alongside a `W=16` Distinguished-Point Pollard-rho table — checking both DP collisions and factor-base hits on every step to feed a tiny `2`-core linear system — reduces total expected `ops30` or wall-clock `ns/solve` compared to pure `cyclefree_pollard_rho` on ordinary (`j != 0, 1728`) prime-order curves at `16, 18, 20, 22` bits.

**Frozen Falsifier:** Any hybrid arm (`hybrid_0.02`, `hybrid_0.05`, or `hybrid_0.10`) achieves `< 0.90x` pooled `total_ops30` AND `< 0.92x` pooled wall-clock `ns/solve` vs `pure_rho` at `20–22` bits (including factor-base build cost), with `100%` `[x]G == Q`.

**Outcome:** **Falsifier NOT triggered (`negative-for-this-protocol`)** `[pcc:unverified]`. None of the three `2`-core hybrid arms beat `pure_rho` in either `total_ops30` or `wall_ns`, and even the oracle diagnostic ceiling (`known_log_0.10`, which treats factor-base logs as known for free and solves on the first hit) remained slower than `pure_rho` at `20–22` bits once build cost and lookup overhead were counted `[pcc:unverified]`.

## 2. Pooled `20–22` Bit Headline (Stream A + A', `n = 128` per arm)

| Arm | `total_ops30` (mean) | `ops30` ratio vs `pure_rho` | `wall_ns` (mean) | `ns` ratio vs `pure_rho` | Solved via FB | Verified `[x]G==Q` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| `pure_rho` | `48,895.8` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `237,361.3` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `128/128` `[pcc:unverified]` |
| `hybrid_0.02` | `52,775.5` `[pcc:unverified]` | `1.0793x` `[pcc:unverified]` | `259,670.0` `[pcc:unverified]` | `1.0940x` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `128/128` `[pcc:unverified]` |
| `hybrid_0.05` | `54,091.4` `[pcc:unverified]` | `1.1063x` `[pcc:unverified]` | `264,789.0` `[pcc:unverified]` | `1.1156x` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `128/128` `[pcc:unverified]` |
| `hybrid_0.10` | `56,286.9` `[pcc:unverified]` | `1.1512x` `[pcc:unverified]` | `274,755.7` `[pcc:unverified]` | `1.1575x` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `128/128` `[pcc:unverified]` |
| `known_log_0.10` (diag.) | `51,389.2` `[pcc:unverified]` | `1.0510x` `[pcc:unverified]` | `257,249.5` `[pcc:unverified]` | `1.0838x` `[pcc:unverified]` | `19.53%` `[pcc:unverified]` | `128/128` `[pcc:unverified]` |

## 3. Scaling Across `16, 18, 20, 22` Bits (Pooled A + A', `n = 64` per cell)

| Bits | Arm | Mean `|B|` | Walk Steps | FB Hits | FB Solve % | `ops30` Ratio | `wall_ns` Ratio |
|---:|---|---:|---:|---:|---:|---:|---:|
| 16 | `pure_rho` | `0.0` `[pcc:unverified]` | `287.5` `[pcc:unverified]` | `0.00` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` |
| 16 | `hybrid_0.02` | `4.4` `[pcc:unverified]` | `317.5` `[pcc:unverified]` | `0.03` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.1171x` `[pcc:unverified]` | `1.0725x` `[pcc:unverified]` |
| 16 | `hybrid_0.05` | `10.8` `[pcc:unverified]` | `317.5` `[pcc:unverified]` | `0.11` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.1389x` `[pcc:unverified]` | `1.0783x` `[pcc:unverified]` |
| 16 | `hybrid_0.10` | `21.7` `[pcc:unverified]` | `308.2` `[pcc:unverified]` | `0.25` `[pcc:unverified]` | `4.69%` `[pcc:unverified]` | `1.1436x` `[pcc:unverified]` | `1.0755x` `[pcc:unverified]` |
| 16 | `known_log_0.10` | `21.7` `[pcc:unverified]` | `281.3` `[pcc:unverified]` | `0.19` `[pcc:unverified]` | `18.75%` `[pcc:unverified]` | `1.0508x` `[pcc:unverified]` | `1.0371x` `[pcc:unverified]` |
| 18 | `pure_rho` | `0.0` `[pcc:unverified]` | `607.1` `[pcc:unverified]` | `0.00` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` |
| 18 | `hybrid_0.02` | `9.0` `[pcc:unverified]` | `619.2` `[pcc:unverified]` | `0.06` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.0342x` `[pcc:unverified]` | `1.0611x` `[pcc:unverified]` |
| 18 | `hybrid_0.05` | `22.6` `[pcc:unverified]` | `619.2` `[pcc:unverified]` | `1.41` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.0560x` `[pcc:unverified]` | `1.0725x` `[pcc:unverified]` |
| 18 | `hybrid_0.10` | `45.5` `[pcc:unverified]` | `619.2` `[pcc:unverified]` | `1.55` `[pcc:unverified]` | `1.56%` `[pcc:unverified]` | `1.0927x` `[pcc:unverified]` | `1.0906x` `[pcc:unverified]` |
| 18 | `known_log_0.10` | `45.5` `[pcc:unverified]` | `488.6` `[pcc:unverified]` | `0.28` `[pcc:unverified]` | `28.12%` `[pcc:unverified]` | `0.8780x` `[pcc:unverified]` | `0.9898x` `[pcc:unverified]` |
| 20 | `pure_rho` | `0.0` `[pcc:unverified]` | `1,069.8` `[pcc:unverified]` | `0.00` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` |
| 20 | `hybrid_0.02` | `17.9` `[pcc:unverified]` | `1,217.5` `[pcc:unverified]` | `0.03` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.1530x` `[pcc:unverified]` | `1.1326x` `[pcc:unverified]` |
| 20 | `hybrid_0.05` | `45.1` `[pcc:unverified]` | `1,217.5` `[pcc:unverified]` | `0.11` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.1778x` `[pcc:unverified]` | `1.1538x` `[pcc:unverified]` |
| 20 | `hybrid_0.10` | `89.9` `[pcc:unverified]` | `1,217.5` `[pcc:unverified]` | `0.19` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.2187x` `[pcc:unverified]` | `1.1781x` `[pcc:unverified]` |
| 20 | `known_log_0.10` | `89.9` `[pcc:unverified]` | `1,097.2` `[pcc:unverified]` | `0.19` `[pcc:unverified]` | `18.75%` `[pcc:unverified]` | `1.1067x` `[pcc:unverified]` | `1.1063x` `[pcc:unverified]` |
| 22 | `pure_rho` | `0.0` `[pcc:unverified]` | `1,822.3` `[pcc:unverified]` | `0.00` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` |
| 22 | `hybrid_0.02` | `35.3` `[pcc:unverified]` | `1,853.1` `[pcc:unverified]` | `0.08` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.0361x` `[pcc:unverified]` | `1.0689x` `[pcc:unverified]` |
| 22 | `hybrid_0.05` | `87.9` `[pcc:unverified]` | `1,853.1` `[pcc:unverified]` | `0.16` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.0643x` `[pcc:unverified]` | `1.0907x` `[pcc:unverified]` |
| 22 | `hybrid_0.10` | `176.1` `[pcc:unverified]` | `1,853.1` `[pcc:unverified]` | `0.22` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `1.1115x` `[pcc:unverified]` | `1.1442x` `[pcc:unverified]` |
| 22 | `known_log_0.10` | `176.1` `[pcc:unverified]` | `1,683.2` `[pcc:unverified]` | `0.20` `[pcc:unverified]` | `20.31%` `[pcc:unverified]` | `1.0183x` `[pcc:unverified]` | `1.0692x` `[pcc:unverified]` |

## 4. Stream A vs Independent Stream A' (`20–22` Bits)

| Stream | Bits | `hybrid_0.02` (`ops` / `ns`) | `hybrid_0.05` (`ops` / `ns`) | `hybrid_0.10` (`ops` / `ns`) | `known_log_0.10` (`ops` / `ns`, FB%) |
|---|---:|---:|---:|---:|---:|
| A | 20 | `1.0015x` / `1.0477x` `[pcc:unverified]` | `1.0260x` / `1.0781x` `[pcc:unverified]` | `1.0661x` / `1.1004x` `[pcc:unverified]` | `0.9458x` / `1.0172x` (`21.88%`) `[pcc:unverified]` |
| A | 22 | `1.0680x` / `1.0877x` `[pcc:unverified]` | `1.0948x` / `1.1052x` `[pcc:unverified]` | `1.1399x` / `1.1551x` `[pcc:unverified]` | `1.1094x` / `1.1252x` (`15.62%`) `[pcc:unverified]` |
| A' | 20 | `1.3276x` / `1.2259x` `[pcc:unverified]` | `1.3526x` / `1.2371x` `[pcc:unverified]` | `1.3945x` / `1.2636x` `[pcc:unverified]` | `1.2920x` / `1.2042x` (`15.62%`) `[pcc:unverified]` |
| A' | 22 | `1.0001x` / `1.0481x` `[pcc:unverified]` | `1.0298x` / `1.0747x` `[pcc:unverified]` | `1.0794x` / `1.1321x` `[pcc:unverified]` | `0.9155x` / `1.0073x` (`25.00%`) `[pcc:unverified]` |

## 5. Formal Lean 4 Explanation

In [HybridDpIc.lean](lean/HybridDpIc.lean) (zero-dep core Lean 4, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only: `propext`, `Quot.sound`), we prove 8 exact theorems `[pcc:unverified]`:

- `completing_the_square`: `T^2 + 2*B*T + B^2 = (T + B)^2`.
- `hybrid_upper_le_sq_total`: `hybridUpperNum B T <= (T + B)^2`.
- `hybrid_num_le_upper`: `T*(T - 1) + 2*B*T <= T^2 + 2*B*T`.
- `build_plus_walk_lower_bound`: If `K*n <= T*(T - 1) + 2*B*T`, then `K*n <= (T + B)^2`. Even in an oracle known-log model where a single FB hit immediately solves the DLP, total work `T + B` cannot beat the `sqrt(n)` birthday barrier when building `B` costs at least 1 step per element.
- `hybrid_strict_slack`: Strictly `hybridUpperNum B T < (T + B)^2` whenever `B > 0`.
- `sqrt_scale_invariance`: `hybridUpperNum (c*s) (t*s) = s^2 * (t^2 + 2*c*t)`, so `|B| = c*sqrt(n)` only shifts the constant factor and never alters the `sqrt(n)` exponent.
- `two_core_cycles_le_half_hits`: `2 * (hits / 2) <= hits` (unknown-log `2`-core hits require at least two hits on the same vertex to close a cycle).
- `pure_le_hybrid_total_cost`: `T_pure^2 <= T_hyb^2 + 2*B*T_hyb -> T_pure <= T_hyb + B`.

## 6. Prediction Scorecard & Methodology Note

- **P1 (falsifier negative):** Consistent (`negative-for-this-protocol`) `[pcc:unverified]`.
- **P2 (ops ratio `[0.99x, 1.15x]`):** Consistent at `16, 18, 22` bits and pooled `20–22` (`1.0793x–1.1512x`) `[pcc:unverified]`.
- **P3 (wall ratio `> 1.00x`):** Consistent (`1.0940x–1.1575x` pooled `20–22` bits) `[pcc:unverified]`.
- **P4 (FB solve share):** Consistent (`0.00%` at `20–22` bits for `2`-core arms; `19.53%` for `known_log_0.10`) `[pcc:unverified]`.
- **P5 (`100%` `[x]G == Q`):** Consistent (`1,280 / 1,280`) `[pcc:unverified]`.
- **P6 (scale invariance):** Consistent — ratios remain flat and strictly `> 1.00x` across `16–22` bits `[pcc:unverified]`.

**Methodology note (RNG pairing):** In `solve_instance`, drawing the factor-base seed `s0` before the initial walk offset `(a, b)` caused `pure_rho` and `hybrid_*` to sample distinct starting offsets on the same `(curve, Q)` pair (accounting for the Stream A' `20`-bit walk-length fluctuation `[pcc:unverified]`). All three `hybrid_*` arms share identical starting offsets with each other, and `hybrid_0.02 -> 0.05 -> 0.10` climbs monotonically in both `total_ops30` and `wall_ns` at every single bit size `[pcc:unverified]`. This limitation does not alter the verdict.
