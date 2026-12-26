# PROTOCOL: LP-2CORE-CYCLEBASIS-20261222

- **Experiment ID:** `LP-2CORE-CYCLEBASIS-20261222`
- **Lead:** `LEAD-ICE-relation-graph-rank-large-prime`
- **Status:** Frozen prior to implementation and measurement (Commit 1).
- **Do not edit after Commit 1.**

## 1. Scientific Question

PR `#3251` demonstrated that streaming `2`-core peeling paired with homogeneous `col_G`-pivot extraction cuts cold relation-collection trials versus full-rank saturation (`6.62x–9.71x` for `m = 2`, `2.23x–3.29x` for `m = 3`) [pcc:unverified].
This experiment tests whether adding exact **single-large-prime (`1LP`)** and **double-large-prime (`2LP`)** partial-relation cycle-basis enrichment (union-find forest with sign tracking and exact cycle cancellation over `F_r`) on top of `2`-core `col_G`-pivot stopping:

1. Reduces cold relation-collection trials relative to `full_only_2core`,
2. Reduces total charged `F_p + F_r` operations (including `1LP`/`2LP` lookup, hash/map merge, union-find path compression, and cycle extraction overhead),
3. Preserves `100%` blind scalar recovery `[x_secret]G = Q` across all cells, and
4. Alters the OLS scaling exponent versus `log_2(r)` relative to matched cycle-free distinguished-point Pollard rho.

## 2. Frozen Prime-Order Curves

Four non-anomalous prime-order short-Weierstrass curves `E/F_p : y^2 = x^3 + A x + B` with prime order `r = #E(F_p)`:

| Curve ID | `p` | `A` | `B` | `r` | `bits(r)` | `G = (x, y)` |
|---|---:|---:|---:|---:|---:|---|
| `p262147` | `262147` | `1` | `6` | `262111` | `18` | `(2, 4)` |
| `p524309` | `524309` | `1` | `73` | `524053` | `19` | `(2, 335714)` |
| `p1048583` | `1048583` | `1` | `104` | `1048601` | `21` | `(4, 49280)` |
| `p4194319` | `4194319` | `1` | `57` | `4194389` | `23` | `(2, 2565856)` |

## 3. Factor Base, Large-Prime Pool, and Arms

For each curve `p`, the factor base size is frozen to `B = round(p^{1/3})`:
- `p262147`: `B = 64`
- `p524309`: `B = 81`
- `p1048583`: `B = 102`
- `p4194319`: `B = 161`

The factor base `F` consists of the first `B` valid canonical curve points `P_j = (x_j, min(y_j, p - y_j))` with `x_j >= 1`.
The primary large-prime pool `L_1` consists of the next `|L_1| = 4 * B` valid canonical curve points immediately following `F` in `x`-order. (A secondary sensitivity sweep at `|L_1| = 8 * B` is recorded separately as an exploratory supplement.)

Splitting parameters: `m in {2, 3}`.
Targets: `20` blind scalars `x_secret in [2, r - 2]` per `(curve, m)` cell (`160` target instances total across `8` primary cells).

### Four Matched Arms

All three IC arms consume identical seeded `(a, b, idx)` trial streams generated from `SEEDS.json`:

1. **`full_only_2core`**: Accepts only full relations where every point lies in `F`, applies streaming `2`-core peeling and homogeneous `F_r` Gaussian elimination with `col_G`-pivot stopping.
2. **`lp1_2core`**: Accepts full relations plus `1LP` partial relations (exactly one point in `L_1`, remaining `m - 1` points in `F`). First occurrence of each `L_1` vertex is stored in a lookup table; subsequent collisions cancel the large prime in `F_r` and emit an exact full relation into the `2`-core solver.
3. **`lp2_2core`**: Accepts full relations, `1LP` partial relations (edges `(ROOT, u)`), and `2LP` partial relations (edges `(u, v)` with distinct `u, v in L_1`, sampled via one additional `L_1` candidate lookup charged at exact `F_p` cost per trial). A streaming signed union-find forest tracks each vertex's exact reduction to its component root; closing a cycle cancels all large primes and emits an exact full relation into the `2`-core solver.
4. **`cyclefree_pollard_rho`**: Matched cycle-free distinguished-point Pollard rho on the identical `(E, G, Q)` target instances using deterministic walk partition (`r_steps = 16` pseudo-random steps, distinguished-point mask scaled with `bits(r)`).

## 4. Charged Cost Model (`F_p + F_r`)

Every arm records:
- `fp_ops`: charged `F_p` field multiplications/inversions/additions for EC point generation, candidate decomposition, and `y`-coordinate recovery.
- `fr_ops`: charged `F_r` scalar multiplications/inversions/additions for `1LP` collision merges, `2LP` union-find cycle extraction and path compression, `2`-core peeling bookkeeping, and Gaussian elimination row operations.
- `table_ops`: charged lookup/insert operations for `1LP` map and `2LP` union-find structures (1 unit per probe/update).
- `total_charged = fp_ops + fr_ops + table_ops`.
- `trials`: relation-collection trials executed before blind recovery succeeds.
- `verified_recoveries`: count of targets where recovered `x_cand` satisfies `[x_cand]G == Q`.

## 5. Controls

- **A/A Replicate Control:** `full_only_2core` executed twice on the smallest cell (`p262147`, `m = 2`, `20` targets) with identical seeds; requires exact bit-for-bit equality of `trials`, `total_charged`, and recovered scalars.
- **Planted Positive Control:** Inject one known synthetic full relation `[x_secret]G - Q = O` into the solver pipeline before collection; requires immediate recovery on trial `0` and `0` false positives.

## 6. Pre-Registered Falsifier

The experiment falsifies the null (that large-prime cycle-basis enrichment cannot overcome Pollard rho's `O(r^{1/2})` barrier on prime-order curves) **if and only if**:
1. Either `lp1_2core` or `lp2_2core` achieves lower mean total charged `F_p + F_r` operations than `cyclefree_pollard_rho` at `p >= 1048583` (`21..23` bits), **OR**
2. Either `lp1_2core` or `lp2_2core` achieves an OLS scaling exponent vs `log_2(r)` strictly below `0.50` across the four curves.

## 7. Integrity & Reporting Rules

- Every empirical number, ratio, slope, count, or finding in `.md` files and PR text carries `[pcc:unverified]`.
- Zero `PCC-*` IDs are minted.
- This file, `PREDICTIONS.md`, and `SEEDS.json` are immutable after Commit 1.
