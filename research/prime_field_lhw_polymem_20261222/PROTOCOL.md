# Protocol: LHW-POLYMEM-COLLISION-20261222

**Experiment ID:** `LHW-POLYMEM-COLLISION-20261222`
**Lead:** `LEAD-RHO-lhw-polymem-collision-walks` / `EXP-LHW-b49bc6`
**Date frozen:** `2026-12-22`
**Directory:** `research/prime_field_lhw_polymem_20261222/`

## 1. Scientific Question

For an unknown scalar `k` of bit-length `m` and exact Hamming weight `w` on a prime-order elliptic curve `E(F_p)` (`p >= 2^25`), meet-in-the-middle (MITM) solves the ECDLP `Q = [k]G` in `O(sqrt(C(m, w)))` group operations using `O(sqrt(C(m, w)))` table memory.

This experiment tests whether a **polynomial-memory collision walk** (`lhw_polymem_rho`) over hash-realizable low-weight jump sums (`[a]G` vs `Q - [b]G` with `wt(a) = w_1 = floor(w/2)` and `wt(b) = w_2 = ceil(w/2)`) can achieve near-`sqrt(C(m, w))` step complexity with constant/polylog dynamic memory (`< 10` stored curve-point entries), and quantifies its exact duplicate state-representation inflation, same-side collision tax, and `F_p` operation cost against both exact low-weight MITM and generic full-group Pollard rho.

## 2. Experimental Matrix

- **Curve:** Prime-order short Weierstrass curve `E(F_p): y^2 = x^3 + a x + b (mod p)` with `p >= 2^25` and prime group order `r = #E(F_p) > 2^25` (so all `m <= 24`-bit scalars inject into `Z/rZ`). Fixed deterministically from `SEEDS.json` (`p = 33554467`, `a = 1`, `b` smallest positive integer yielding prime `#E(F_p) > 2^25`, checked offline via Miller-Rabin and point-order test).
- **Grid:** `m in {16, 20, 24}`, `w in {4, 5, 6}` (9 cells).
- **Targets:** `30` independent planted weight-`w`, `m`-bit blind scalars `k` per cell (`270` targets total), drawn uniformly without replacement from the `C(m, w)` weight-`w` integers using deterministic SplitMix64 seeding from `SEEDS.json`.
- **A/A Control:** Full deterministic replicate of `(m=20, w=5)` (`30` targets) under an identical seed schedule (`control_aa_seed`) confirming exact bit-for-bit parity of solver step counts, op counts, and recovered scalars.

## 3. Solver Arms

All three arms receive only `(curve, G, Q, m, w)` (blind to `k`) and must return `k_hat` checked by `[k_hat]G == Q` and `k_hat == k` in the harness audit:

1. **`lhw_polymem_rho`:**
   - Constant-memory Floyd cycle-finding walk over the hash-realizable state union `L_0 = {[a]G : wt(a) = w_1}` and `L_1 = {Q - [b]G : wt(b) = w_2}`, where `w_1 = floor(w/2)` and `w_2 = ceil(w/2)`.
   - Deterministic hash `h(salt, P)` maps a point `P` to `(side in {0,1}, mask)` where `mask` is a weight-`w_side` subset of `{0..m-1}`.
   - Uses at most `4` stored dynamic EC points (tortoise, hare, prev_tortoise, prev_hare — strictly `< 10` dynamic entries). The fixed precomputed base table `[2^i]G` of size `m` is reported separately as `base_table_entries`.
   - On a collision `F(P_1) = F(P_2)`:
     - If `side(P_1) != side(P_2)`: check candidate `k_hat = a + b (mod r)`. If `[k_hat]G == Q`, terminate as solved.
     - Otherwise: increment `same_side_collisions` (or `tail_zero_restarts` / `false_collision_restarts`) and restart with `salt += 1`.
   - Explicitly tracks: total walk steps, restarts, same-side collisions, distinct-collision duplicate/inflation ratio vs `sqrt(C(m, w))`, peak dynamic memory entries, and exact `F_p` ops (`add, sub, mul, sqr, inv`).

2. **`lhw_mitm_reference`:**
   - Exact split-weight meet-in-the-middle solver (`w_1 = floor(w/2), w_2 = ceil(w/2)`).
   - Iterates deterministic random balanced partitions `(S_0, S_1)` of `{0..m-1}` with `|S_0| = floor(m/2), |S_1| = ceil(m/2)`.
   - Builds a hash table of all `C(|S_0|, w_1)` points `[a]G` (`supp(a) ⊂ S_0, wt(a) = w_1`), then queries all `C(|S_1|, w_2)` points `Q - [b]G` (`supp(b) ⊂ S_1, wt(b) = w_2`).
   - Terminates on first checked match `[k_hat]G == Q`.
   - Explicitly tracks: partition trials, total group evaluations, peak hash-table entries (`C(|S_0|, w_1)`), and exact `F_p` ops.

3. **`cyclefree_pollard_rho`:**
   - Generic full-group distinguished-point Pollard rho on `E(F_p)` ignoring the low-weight constraint.
   - Uses a deterministic 16-branch additive walk `P_{t+1} = P_t + R_{h(P_t) & 15}` with `R_j = [alpha_j]G + [beta_j]Q`.
   - Stores distinguished points (masked by `dp_bits = 4` so DP fraction is `1/16`) in a hash table until a collision resolves `k mod r`.
   - Explicitly tracks: total steps, DP count (peak dynamic table entries), restarts, and exact `F_p` ops.

## 4. Exact Accounting & Parity

- Every elliptic curve addition/doubling increments exact `F_p` operation counters (`fp_add`, `fp_sub`, `fp_mul`, `fp_sqr`, `fp_inv`).
- Total `F_p` ops = `fp_add + fp_sub + fp_mul + fp_sqr + fp_inv`.
- All runs execute in release-compiled `#![forbid(unsafe_code)]` Rust with zero external crates.
- A standalone zero-dependency Lean 4 file (`lean/LhwCollision.lean`) proves the split-weight binomial bound `C(m, w) >= C(m/2, w_1) * C(m - m/2, w_2)` when `w_1 + w_2 = w` and the exact representation count `C(w, w_1)` of additive weight-`w` decompositions `[pcc:unverified]`.

## 5. Pre-registered Falsifier

`lhw_polymem_rho` **passes** the falsifier hypothesis if and only if, across **all four** focal cells `(m, w) in {(20, 4), (20, 5), (24, 4), (24, 5)}`:
1. Median total steps `<= 2.5 * sqrt(C(m, w))`, **AND**
2. Peak dynamic stored entries `< 10`, **AND**
3. Blind recovery rate `== 100%` (`30/30` targets per cell).

Otherwise, the hypothesis is **falsified** (expected obstruction: same-side birthday collisions force `O(sqrt(N))`-bounded walks to restart repeatedly, inflating total steps well above `2.5 * sqrt(C(m, w))`).

## 6. Metrics Reported

Per cell `(m, w)` and per solver arm:
- Recovery rate (`k_hat == k` and `[k_hat]G == Q`)
- Median, IQR, mean, and max steps
- Median `steps / sqrt(C(m, w))`
- Median `steps(lhw_polymem_rho) / steps(lhw_mitm_reference)`
- Median `steps(lhw_polymem_rho) / steps(cyclefree_pollard_rho)`
- Median `same_side_collisions` and `restarts` (for `lhw_polymem_rho`)
- Peak dynamic stored entries (and `base_table_entries` separately)
- Median exact `F_p` ops (`add, sub, mul, sqr, inv` and total)
- A/A replicate exact diff (`0` mismatches expected)

All empirical claims in markdown reports and PR text must carry `[pcc:unverified]`, with zero `PCC-*` IDs minted.
