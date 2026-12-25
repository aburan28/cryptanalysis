# Protocol: Trilinear Semaev `S_3` Cube-Root BSGS vs Montgomery-Batched BSGS and Pollard Rho (`TRILINEAR-S3-CUBE-ROOT-BSGS`)

- **Study ID:** `TRILINEAR-S3-CUBE-ROOT-BSGS-20261221`
- **Branch:** `research/prime-trilinear-s3-bsgs-20261221` (PR #3182)
- **Standing:** Public synthetic ordinary prime-order toy curves only (`k_bits in {10, 12, 14, 16, 18, 20}`, `r ~ 2^{10}..2^{20}`, `96` coordinate-only `[d]G = Q` instances) `[pcc:unverified]`. Every empirical number and fitted exponent carries `[pcc:unverified]`. No `PCC-*` identifier is minted.

## 1. Research question

Writing an unknown discrete logarithm `k in [0, r - 1]` in radix `B = ceil(r^{1/3})` as
`k = j + i_1 B + i_2 B^2` (`0 <= j, i_1, i_2 < B`) rewrites `Q = [k]G` as the 3-point relation
`[j]G + [i_1](B G) = Q - [i_2](B^2 G)`.
Generating the three point lists
`A = {[j]G : 1 <= j < B}`, `C = {[i_1](B G) : 1 <= i_1 < B}`, and `D = {Q - [i_2](B^2 G) : 0 <= i_2 < B}`
requires **only `~3 B = 3 ceil(r^{1/3}) = o(sqrt(r))` elliptic-curve group operations** `[pcc:unverified]`.
Once the abscissa lists `(A_x, C_x, D_x)` in `F_p` are extracted (`y`-coordinates withheld from the zero-detector), recovering the matching triple reduces to pure `F_p`-algebraic zero-detection of Semaev's third summation polynomial
`S_3(u, v, w) = (u - v)^2 w^2 - 2((u + v)(u v + a) + 2 b) w + (u v - a)^2 - 4 b (u + v) = 0`
on `A_x x C_x x D_x`.

We test whether pure `F_p` algebraic zero-detection (via univariate subproduct-tree resultant / multipoint evaluation or via rank-3 bilinear matrix contraction `M_3(w)`) escapes the `deg_w R(w) = 2 |A_x| |C_x| = 2(B - 1)^2 ~ 2 r^{2/3}` resultant degree floor, or whether total charged `F_p` field operations scale as `Theta(r^{2/3})` (up to polylogarithmic factors) and lose to Montgomery-batch-inverted `sqrt(r)` BSGS (`~6` `F_p` multiplications per step) `[pcc:unverified]`.

## 2. Instance corpus and unified operation ledger

- **Bit-size ladder:** `k_bits in {10, 12, 14, 16, 18, 20}`.
- **Instances per cell:** `16` coordinate-only `[d]G = Q` instances per `k_bits` (`96` total), structured as `2` independent deterministically seeded ordinary non-special short-Weierstrass curves `E: y^2 = x^3 + a x + b` over prime `F_p` (`2^{k-1} < p < 2^{k+1}`, `a != 0`, `b != 0`, `4 a^3 + 27 b^2 != 0 mod p`, prime group order `r = #E(F_p)` with `2^{k-1} < r < 2^k` and `t = p + 1 - r != 0`) times `8` independent seeded target scalars `d in [1, r - 1]` per curve (`set 0` = curve 0, `set 1` = curve 1 for paired A/A comparison).
- **Coordinate-only solver interface:** Every solver arm receives `(p, a, b, r, G, Q)` in affine coordinates only; the planted scalar `d` is never passed to any solver and is checked externally via `[d_hat]G == Q`.
- **Unified ledger (`Ledger`):**
  - `group_ops`: count of elliptic-curve point additions and doublings executed by the solver.
  - `fp_mul`: count of `F_p` multiplications and squarings.
  - `fp_add`: count of `F_p` additions, subtractions, and negations.
  - `fp_inv`: count of `F_p` multiplicative inversions.
  - `total_fp_ops := fp_mul + fp_add + 12 * fp_inv` (`1` affine field inversion charged at `12` field-op units, matching mixed Jacobian-vs-affine cost equivalence; raw `fp_mul`, `fp_add`, and `fp_inv` are also reported separately).

## 3. Experimental arms

1. **Arm 1 (`plain_rho_brent`):**
   20-partition Teske `r`-adding walk (`X_{n+1} = X_n + R_{h(X_n)}`, `R_s = [alpha_s]G + [beta_s]Q`) with Brent power-of-two cycle detection in unbatched affine coordinates (`1 inv + 3 mul + 6 add` per generic addition), deterministic restart on zero-denominator `beta` collision.
2. **Arm 2 (`batched_bsgs_sqrt`):**
   Negation-enabled `sqrt(r)` BSGS (`M = ceil(sqrt(r / 2))`, baby abscissas `x([j]G)` for `0 <= j <= M` indexed in a hash table, giant stride `[2 M]G`). Both baby and giant tables advance `L` parallel affine lanes at a time using Montgomery's simultaneous batch inversion (`3(L - 1)` `F_p` muls + `1` `F_p` inv for `L` denominators, plus `3` `F_p` muls per affine point update = `~6` `F_p` muls per group step and `O(1)` inversions per block) `[pcc:unverified]`.
3. **Arm 3 (`cuberoot_s3_subproduct`):**
   - *Phase 1 (group generation):* Compute `B = ceil(r^{1/3})`, `G_1 = [B]G`, `G_2 = [B]G_1`, and generate `A`, `C`, `D` in Montgomery-batched affine steps (`~3 B` group operations). Check `Q - [i_2]G_2 = O` directly.
   - *Phase 2 (pure `F_p` subproduct-tree resultant / multipoint zero-detection):* Build the monic subproduct tree `T_D` of `P_D(w) = prod_{w_m in D_x} (w - w_m)` (`deg P_D <= B`) with precomputed Newton power-series reciprocals at internal nodes. Check boundary slices `j = 0` and `i_1 = 0` by multipoint evaluation of `P_D` on `C_x` and `A_x`. Partition the `(B - 1)^2` quadratic factors `S_3(u, v, w)` (`(u, v) in A_x x C_x`, total resultant degree `deg_w R(w) = 2 |A_x| |C_x| = 2(B - 1)^2`) into blocks of `m = max(1, floor(B / 2))` quadratics (`deg <= B`), multiply each block in a binary subproduct tree `T_t`, evaluate `G_t(w)` on all `w_m in D_x` via remainder-tree descent down `T_D`, and descend `T_t` at any root `G_t(w_{i_2}) = 0` to locate `(u_j, v_{i_1})` and verify the sign combination `i_2 B^2 +- i_1 B +- j mod r`.
4. **Arm 4 (`cuberoot_s3_rank3_eval`):**
   - *Phase 1 (group generation):* Identical `~3 B` group-op generation of `(A_x, C_x, D_x)` and boundary check.
   - *Phase 2 (pure `F_p` rank-3 bilinear evaluation):* Using the exact `3 x 3` symmetric matrix `M_3(w)` satisfying `S_3(u, v, w) = (1, u, u^2) M_3(w) (1, v, v^2)^T`, precompute `(1, u, u^2)` for `u in A_x`, contract `h(u, w) = (1, u, u^2) M_3(w) in F_p^3` for each `w in D_x` and `u in A_x`, and solve the Veronese conic inner-product equation `<h(u, w), (1, v, v^2)> = h_0 + h_1 v + h_2 v^2 = 0` over `F_p` (with Montgomery batch inversion of `2 h_2` across `u in A_x` and pure-`F_p` Tonelli-Shanks square roots) against hash-indexed `C_x`.

## 4. Controls and scaling analysis

- **Coordinate-only exactness gate:** `96/96` instances across all `4` arms (`384/384` solves) must satisfy `[d_hat]G == Q` and `d_hat == d` `[pcc:unverified]`.
- **A/A control:** Separate OLS scaling exponents on `set 0` and `set 1` (and an explicit paired A/A control arm in `otto_lab`) check curve-to-curve stability.
- **Algebraic cross-check:** Unit tests verify `S_3(u, v, w) == (1, u, u^2) M_3(w) (1, v, v^2)^T` and match subproduct-tree zero-detection against naive `O(B^3)` triple evaluation on toy sets with `0` discrepancies.
- **Scaling fits:** Log-log OLS slope of per-cell mean `group_ops`, `fp_mul`, and `total_fp_ops` (plus polylog-normalized `total_fp_ops / (log_2 B)^2` for Arm 3) against `r` across `k_bits = 10..20` and across `k_bits = 12..20` (falsifier window).

## 5. Decision rule and Lean 4 obligation

- **Falsifier (open-lead breakthrough trigger):** Any `cuberoot_s3_*` algebraic zero-detector achieving `total_fp_ops` OLS exponent `< 0.48` across `k_bits = 12..20` with `100%` coordinate-only recovery fires the falsifier and is flagged as a genuine sub-rho breakthrough `[pcc:unverified]`.
- **Closure of unamortized single-instance cube-root `S_3` BSGS:** `100%` recovery holds, `cuberoot_s3_*` confirms `O(r^{1/3})` `group_ops` while `total_fp_ops` remains governed by the `Theta(r^{2/3})` resultant degree floor (losing to `batched_bsgs_sqrt`'s `O(sqrt(r))` field ops), Otto `audit` passes, and `lean/S3ResultantDegree.lean` compiles under `leanprover/lean4:v4.34.1` (`0 sorry`, standard axioms only) `[pcc:unverified]` proving:
  1. Radix-`B` 3-digit completeness (`0 <= k < B^3 -> exists j i1 i2 < B, k = j + i1 * B + i2 * B^2`), and
  2. Exact `3 x 3` bilinear decomposition `S_3(u, v, w) = sum_{a, b < 3} M_{a, b}(w) u^a v^b` in `(1, u, u^2)` and `(1, v, v^2)` over any commutative ring.
