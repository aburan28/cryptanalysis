# Protocol: FULL-WIDTH-ARITY-GRID-20261222

- **Experiment ID:** `FULL-WIDTH-ARITY-GRID-20261222`
- **Lead:** `LEAD-ICP-full-width-arity-grid`
- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).
- **Do not edit after Commit 1.**

## 1. Scientific Question

Prior prime-field index-calculus studies tested individual constant-factor optimizations at fixed arity (`m = 2`, `|B| ≈ p^{1/3}`):
- `2`-core `col_G`-pivot stopping (PR `#3251`),
- `1LP` cycle-closing (PR `#3273`), and
- combined `2`-core + `1LP` vs shared-inversion DP Pollard rho (PR `#3341`, reaching `12.32x` fewer trials and `10.53x` faster wall at `22` bits while still widening vs `cyclefree_pollard_rho` `[pcc:unverified]`).

This experiment systematically measures the **full `(m, |B|, p)` arity-width grid** for prime-field ECDLP index calculus:
- Arities `m in {2, 3, 4, 5}`,
- Three factor-base width regimes per `(m, p)`:
  - `narrow`: `|B| = max(4, round(p^{1/(m+2)}))`,
  - `balanced`: `|B| = max(4, round(p^{1/(m+1)}))`,
  - `wide`: `|B| = max(4, round(p^{1/m}))`,
- Five ordinary (`j != 0, 1728`, `r != p`) prime-order curves from `12` to `20` bits.

We compare three cold blind solvers on identical curves and targets:
1. **`ic_plain_mitm`**: exact `m`-sum meet-in-the-middle relation finding (`l = ceil(m/2), r_split = floor(m/2)`), no large primes, incremental full-rank `|B| + 1` elimination over `F_r`.
2. **`ic_2core_lp1`**: exact `m`-sum MITM + `1LP` (`|L_1| = 4 * |B|`) collision merging + streaming `2`-core peeling + homogeneous `col_G`-pivot extraction over `F_r` (reusing the core design of PRs `#3251`/`#3273`/`#3341`).
3. **`cyclefree_pollard_rho`**: cold blind target, Montgomery-batched (`W = 16`) cycle-free branching (non-backtracking via `prev_x`, doubling escape on `dx == 0`), distinguished points (`dp_bits`), no negation trap.

We fit OLS log-log scaling exponents `slope(m, width)` against `log_2(r)` for:
- relation-search `ops30/solve` and wall-clock `ns/solve`,
- linear-algebra `ops30/solve` and wall-clock `ns/solve`,
- total cold blind `ops30/solve` and wall-clock `ns/solve`,
- optimal arity `m*(p)` vs `cyclefree_pollard_rho` (expected exponent `0.50`).

## 2. Frozen Ordinary Prime-Order Curves

All curves are short-Weierstrass `E/F_p : y^2 = x^3 + A x + B` with prime `p`, prime group order `r = #E(F_p)`, `r != p` (non-anomalous), `4 A^3 + 27 B^2 != 0 (mod p)`, `j != 0, 1728` (ordinary), and `r G = O`:

| Curve ID | `p` | `bits(r)` | `A` | `B` | `r` | `G = (x, y)` | `dp_bits` |
|---|---:|---:|---:|---:|---:|---|---:|
| `p4093` | `4093` | `12` | `1` | `22` | `4049` | `(4, 1121)` | `3` |
| `p16381` | `16381` | `14` | `1` | `61` | `16361` | `(1, 3303)` | `4` |
| `p65537` | `65537` | `16` | `2` | `25` | `65371` | `(2, 13243)` | `4` |
| `p262147` | `262147` | `18` | `1` | `6` | `262111` | `(2, 4)` | `5` |
| `p1048583` | `1048583` | `20` | `1` | `104` | `1048601` | `(4, 49280)` | `6` |

## 3. Streams & Blindness

- **Stream A (primary blind grid):** `8` blind scalars `x_secret in [2, r - 2]` per curve, shared across every `(m, width)` cell for both `ic_plain_mitm` and `ic_2core_lp1`, and `cyclefree_pollard_rho`.
- **Stream A' (independent blind replication):** `4` fresh blind scalars per curve from a disjoint seed domain, evaluated on all balanced cells `m in {2, 3, 4, 5}` for `ic_plain_mitm`, `ic_2core_lp1`, and `cyclefree_pollard_rho`.
- Every solver receives only `(E, G, Q)` where `Q = [x_secret]G`, never `x_secret`. Every returned `x_cand` must verify `[x_cand]G == Q`.

## 4. Charged Cost Model (`F_p + F_r`)

For each solve, exact counters are recorded separately for the relation stage (`rel_*`: table construction + trial search + `1LP` merge) and the linear-algebra stage (`la_*`: streaming `2`-core peeling + `F_r` Gaussian elimination), plus total cold wall-clock time `wall_ns`:
- `ops10 = (fp_mul + fp_sqr + 10 * fp_inv) + (fr_mul + 10 * fr_inv) + table_ops`
- `ops30 = (fp_mul + fp_sqr + 30 * fp_inv) + (fr_mul + 30 * fr_inv) + table_ops`
- `total_ops30 = rel_ops30 + la_ops30`
- `total_wall_ns = rel_wall_ns + la_wall_ns`
- `verified = 1` iff `[x_cand]G == Q`.

Total benchmark wall-clock budget: `< 90 s` single-thread `--release`.

## 5. Pre-registered Falsifier

The null hypothesis ("no `(m, |B|)` configuration on the tested arity-width grid beats `cyclefree_pollard_rho` asymptotically") is falsified if **both** hold simultaneously:
1. At least one `(m, width)` cell for `ic_plain_mitm` or `ic_2core_lp1` achieves an empirical OLS total cold blind scaling exponent **`< 0.45`** against `log_2(r)` in `ops30/solve` (or `ops10/solve`), **AND**
2. That same `(m, width)` cell achieves strictly lower mean total cold `ops30/solve` (and `wall_ns/solve`) than `cyclefree_pollard_rho` at the largest tested bit-length (`p = 1048583`), with **`100%`** exact `[x_cand]G == Q` verification on both Stream A and Stream A'.

## 6. Evidence & Tagging Policy

- Every empirical count, ratio, exponent, or finding in `.md` files and the PR body carries `[pcc:unverified]`.
- Zero `PCC-*` IDs are minted in this PR.
- Zero external crates in Rust (`#![forbid(unsafe_code)]`) and zero external dependencies in Lean 4 (`leanprover/lean4:v4.34.1`).
