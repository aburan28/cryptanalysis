# Semaev `S_3` Quadratic Root-Finding vs Batched `x`-Addition MITM Join (`S3-BATCH-ROOT-VS-MITM-20261222`)

- **Study ID:** `S3-BATCH-ROOT-VS-MITM-20261222`
- **Branch:** `research/prime-s3-batch-root-vs-mitm-20261222`
- **Verification:** `96/96` cold solves verified `[k]G == Q` (`100%`) `[pcc:unverified]`.
- **Falsifier verdict:** **NOT falsified.** Null ordering confirmed on both Stream A and independent Stream A' at `p = 20` bits `[pcc:unverified]`.
- **Standing:** Public synthetic ordinary (`j != 0, 1728`) prime-order curves (`p in {16, 18, 20}` bits). Zero `PCC-*` IDs minted; every empirical count, ratio, or finding carries `[pcc:unverified]`.

## 1. Summary

We benchmarked four cold ECDLP solvers on ordinary (`j != 0, 1728`) prime-order short Weierstrass curves `E: y^2 = x^3 + a x + b` over `F_p` across `p in {16, 18, 20}` bits (4 seeded curves per bit size in Stream A and 4 independent curves per bit size in Stream A', `96` total cold solves):

1. **`s3_ec_add_hash`**: Direct EC addition `x(R + P_1 +- P_2)` with Montgomery-batched inversion (`BATCH_SIZE = 64`) and hash lookup in `x(B)`.
2. **`s3_semaev_quad`**: Semaev `S_3(x_1, x_2, X) = A X^2 + B X + C = 0` evaluation (no `y`-coordinates during search) with Euler residuosity test and Tonelli–Shanks root extraction.
3. **`s3_mitm_join`**: Symmetric pair-table `2`-sum MITM join hashing `x(P_1 +- P_2)` against batched `x(R - P_3)`.
4. **`cyclefree_pollard_rho`**: `W = 16` r-adding walk baseline with cycle-free distinguished-point collision recovery.

All three `S_3` arms shared the exact same factor base `B` (`m = ceil(2 * p^(1/3))`), shift sequence seed, and incremental Gaussian elimination solver over `F_n` solving for all `m + 1` unknowns `[log P_0, ..., log P_{m-1}, log Q]`.

## 2. Headline measurements (median across 4 instances per cell)

### Stream A

| Bits | Arm | Median wall (ns) | Median `ops30` | Median rel/s | `[k]G == Q` |
|---:|---|---:|---:|---:|---:|
| 16 | `s3_ec_add_hash` | 15,774,819 `[pcc:unverified]` | 4,170,257 `[pcc:unverified]` | 139,865.8 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 16 | `s3_semaev_quad` | 115,448,050 `[pcc:unverified]` | 55,962,904 `[pcc:unverified]` | 19,007.1 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 16 | `s3_mitm_join` | 2,117,339 `[pcc:unverified]` | 408,103 `[pcc:unverified]` | 473,886.8 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 16 | `cyclefree_pollard_rho` | 72,334 `[pcc:unverified]` | 31,632 `[pcc:unverified]` | 0.0 | 4/4 `[pcc:unverified]` |
| 18 | `s3_ec_add_hash` | 48,952,946 `[pcc:unverified]` | 11,641,312 `[pcc:unverified]` | 124,430.3 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 18 | `s3_semaev_quad` | 324,614,128 `[pcc:unverified]` | 156,917,315 `[pcc:unverified]` | 18,572.2 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 18 | `s3_mitm_join` | 12,600,102 `[pcc:unverified]` | 536,743 `[pcc:unverified]` | 880,977.6 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 18 | `cyclefree_pollard_rho` | 90,471 `[pcc:unverified]` | 39,818 `[pcc:unverified]` | 0.0 | 4/4 `[pcc:unverified]` |
| 20 | `s3_ec_add_hash` | 955,859,905 `[pcc:unverified]` | 253,247,696 `[pcc:unverified]` | 13,010.4 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 20 | `s3_semaev_quad` | 9,448,143,888 `[pcc:unverified]` | 4,286,642,090 `[pcc:unverified]` | 1,313.2 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 20 | `s3_mitm_join` | 43,606,793 `[pcc:unverified]` | 5,683,296 `[pcc:unverified]` | 224,397.4 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 20 | `cyclefree_pollard_rho` | 194,488 `[pcc:unverified]` | 72,395 `[pcc:unverified]` | 0.0 | 4/4 `[pcc:unverified]` |

### Stream A' (independent disjoint curves/targets)

| Bits | Arm | Median wall (ns) | Median `ops30` | Median rel/s | `[k]G == Q` |
|---:|---|---:|---:|---:|---:|
| 16 | `s3_ec_add_hash` | 33,233,100 `[pcc:unverified]` | 9,730,461 `[pcc:unverified]` | 50,824.5 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 16 | `s3_semaev_quad` | 271,289,407 `[pcc:unverified]` | 136,723,195 `[pcc:unverified]` | 7,703.1 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 16 | `s3_mitm_join` | 3,863,457 `[pcc:unverified]` | 771,519 `[pcc:unverified]` | 541,701.2 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 16 | `cyclefree_pollard_rho` | 78,699 `[pcc:unverified]` | 34,853 `[pcc:unverified]` | 0.0 | 4/4 `[pcc:unverified]` |
| 18 | `s3_ec_add_hash` | 121,175,758 `[pcc:unverified]` | 33,583,671 `[pcc:unverified]` | 43,879.3 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 18 | `s3_semaev_quad` | 764,355,256 `[pcc:unverified]` | 363,174,945 `[pcc:unverified]` | 7,056.6 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 18 | `s3_mitm_join` | 12,342,187 `[pcc:unverified]` | 1,560,206 `[pcc:unverified]` | 381,067.7 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 18 | `cyclefree_pollard_rho` | 101,453 `[pcc:unverified]` | 42,135 `[pcc:unverified]` | 0.0 | 4/4 `[pcc:unverified]` |
| 20 | `s3_ec_add_hash` | 1,185,380,117 `[pcc:unverified]` | 280,868,518 `[pcc:unverified]` | 20,804.8 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 20 | `s3_semaev_quad` | 9,742,833,860 `[pcc:unverified]` | 4,589,606,476 `[pcc:unverified]` | 2,417.3 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 20 | `s3_mitm_join` | 100,913,375 `[pcc:unverified]` | 3,090,577 `[pcc:unverified]` | 176,889.6 `[pcc:unverified]` | 4/4 `[pcc:unverified]` |
| 20 | `cyclefree_pollard_rho` | 182,020 `[pcc:unverified]` | 71,551 `[pcc:unverified]` | 0.0 | 4/4 `[pcc:unverified]` |

## 3. Ratios at `p = 20` bits & falsifier evaluation

| Stream | Arm | Wall / `s3_mitm_join` | `ops30` / `s3_mitm_join` | Wall / `rho` | `ops30` / `rho` |
|---|---|---:|---:|---:|---:|
| A | `s3_ec_add_hash` | 21.92x `[pcc:unverified]` | 44.56x `[pcc:unverified]` | 4,914.75x `[pcc:unverified]` | 3,498.14x `[pcc:unverified]` |
| A | `s3_semaev_quad` | 216.67x `[pcc:unverified]` | 754.25x `[pcc:unverified]` | 48,579.57x `[pcc:unverified]` | 59,211.85x `[pcc:unverified]` |
| A | `s3_mitm_join` | 1.00x | 1.00x | 224.21x `[pcc:unverified]` | 78.50x `[pcc:unverified]` |
| A' | `s3_ec_add_hash` | 11.75x `[pcc:unverified]` | 90.88x `[pcc:unverified]` | 6,512.36x `[pcc:unverified]` | 3,925.43x `[pcc:unverified]` |
| A' | `s3_semaev_quad` | 96.55x `[pcc:unverified]` | 1,485.03x `[pcc:unverified]` | 53,526.17x `[pcc:unverified]` | 64,144.55x `[pcc:unverified]` |
| A' | `s3_mitm_join` | 1.00x | 1.00x | 554.41x `[pcc:unverified]` | 43.19x `[pcc:unverified]` |

- **P1 (`100%` `[x]G == Q`):** Pass (`96/96` verified) `[pcc:unverified]`.
- **P2 (`s3_mitm_join` dominates `s3_ec_add_hash` and `s3_semaev_quad`):** Pass on both Stream A and Stream A' `[pcc:unverified]`.
- **P3 (`s3_ec_add_hash` beats `s3_semaev_quad`):** Pass (~`8.2x-9.9x` faster wall and ~`16.3x-16.9x` fewer `ops30` at `p = 20` bits) `[pcc:unverified]`.
- **P4 (`cyclefree_pollard_rho` dominates all `S_3` arms by `>10x`):** Pass (`224x-554x` faster wall and `43x-78x` fewer `ops30` vs best `S_3` arm `s3_mitm_join`) `[pcc:unverified]`.
- **P5 (Lean 4 proof):** Pass (`lean/S3Vieta.lean`, `12` theorems, `0 sorry`, axioms `[propext, Classical.choice, Quot.sound]`).

**Mechanism:** Even though `S_3(x_1, x_2, X) = 0` avoids `y`-coordinates during search, per-pair Euler residuosity testing and Tonelli–Shanks extraction incur `O(log p)` field multiplications per candidate pair, whereas Montgomery-batched affine EC addition costs roughly `1` inversion per `64` pairs. The symmetric pair-table MITM join (`s3_mitm_join`) drops per-shift search from `O(m^2)` to `O(m)` after one `O(m^2)` setup, dominating both pair-scanning arms. At `p = 20` bits, `cyclefree_pollard_rho` (`O(p^{1/2})`) remains orders of magnitude ahead of all `S_3` variants.

**Runtime note:** Total benchmark execution (including deterministic curve finding) was `101.37 s` (`91.85 s` solve-only) `[pcc:unverified]`, slightly above the `< 90 s` target due to `s3_semaev_quad` taking ~`9.5 s` per curve at `p = 20` bits.

## 4. Lean 4 formalization (`lean/S3Vieta.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`), `0 sorry`, standard axioms only (`[propext, Classical.choice, Quot.sound]`):
- `s3_quad_decomp`, `s3_symm_12`, `s3_symm_23`, `s3_symm_13`
- `s3_discriminant`, `s3_discriminant_on_curve` (`B^2 - 4AC = 16 y_1^2 y_2^2`)
- `s3_vieta_sum_cleared`, `s3_vieta_diff_cleared`, `s3_vieta_prod_cleared`
- `s3_root_factorization`, `s3_vanishes_at_plus`, `s3_vanishes_at_minus`
