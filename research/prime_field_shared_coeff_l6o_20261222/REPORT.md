# Report: SHARED-COEFF-MEMBERSHIP-L6O-20261222

## Executive Summary & Frozen Falsifier Verdict (`LEAD-ICP-shared-coefficient-membership`)

Executed the frozen protocol `SHARED-COEFF-MEMBERSHIP-L6O-20261222` to evaluate and close the `open_unexamined` prime-field index-calculus atlas lead **`LEAD-ICP-shared-coefficient-membership`** (*Shared divisor-coefficient circuits for high-degree implicit factor-base membership*) across `6` primary Proth prime-order elliptic curves (`p in {40961, 65537, 114689, 147457, 163841, 786433}`, `15.32-19.58` bits, all satisfying `2^13 | (p - 1)` and `j != 0, 1728`) plus `1` auxiliary end-to-end Gröbner F4 blind-DLP curve (`c12_3329`, `p = 3329 = 13 * 2^8 + 1`) on blind Stream A and independent Stream A' `[pcc:unverified]`. All `372/372` (`100%`) cold blind ECDLP solves (`360` Panel 3a + `12` Sub-Panel 3b) verified `[x]G == Q`, all `288/288` `msolve` Gröbner F4 solves completed with `0` censored runs, and all `72` chart-census cells (`27,648` trials) + all accepted solver relations exhibited **`0` Abel-sum violations** (`peak_rss_kb = 9756`, `measurements.json` SHA-256 `fe6f865dcf424a88...`) `[pcc:unverified]`.

**Frozen numeric falsifier:** *`graeffe_tower` or `quotient_mod_u` algebraic solve achieves `e < k/2 - 1` AND beats both engineered MITM and `cyclefree_pollard_rho` in cold `ops30` and wall `ns/solve` at the largest tested prime (`c20_786433`, `p = 786433`) with `100%` `[x]G == Q`* `[pcc:unverified]`.

- **Verdict: NOT TRIGGERED (`LEAD-CLOSED-OBSTRUCTION-CONFIRMED`)** `[pcc:unverified]`.
  1. **Algebraic PDP scaling exponent (`e` vs `k/2 - 1`):** Coupling `U_s(X)` (`deg U_s = k`) to the canonical monic Weierstrass Riemann-Roch chart `C_k(R) subset L((k+1)O) \ L(kO)` (`k - 1` free affine section parameters `s = (s_1, ..., s_{k-1})`) eliminates `k!` root-permutation symmetry (`ideal_degree = 1` on `msolve_f4_quotient` for all `2^t >= k`, and `ideal_degree in {1, 2, 6, 11} << k!` on `msolve_f4_graeffe`), **yet** quadratic section coefficients `u_j(s)` force per-equation degree `2 * 2^t = 2|B|` and Bézout degree `(2 * 2^t)^(k - 1) = 2^(k - 1) |B|^(k - 1)` `[pcc:unverified]`. Measured `msolve` F4 sparse-elimination exponents `e` are `4.84` (`graeffe`) and `7.65` (`quotient`) at `k = 3` (gate `e < 0.50`), `9.09` and `11.68` at `k = 4` (gate `e < 1.00`), and **`12.49`** at `k = 5` (`L(6O)`, gate `e < 1.50`), with `k = 5` F4 Macaulay matrix width growing at exponent `3.85` (`414 -> 5,984` cols from `t = 1 -> 2`, matching `k - 1 = 4`) `[pcc:unverified]`.
  2. **Cold blind ECDLP at `c20_786433` (`p = 786,433`, `n = 12` solves):** `cyclefree_pollard_rho` ran in median `97,609 ops30` (`0.280 ms`) and `engineered_mitm_l6o_dlp` (`a_setup = 2 < 2.5`) ran in `7,155,809 ops30` (`40.800 ms`), whereas `graeffe_tower_l6o_dlp` required `237,973,329 ops30` (`480.057 ms`, `33.26x` above MITM and `2,438.0x` above Pollard rho) and `quotient_mod_u_l6o_dlp` required `465,852,155 ops30` (`2,163.762 ms`, `65.10x` above MITM and `4,772.6x` above Pollard rho) `[pcc:unverified]`.
  3. **End-to-end F4 blind ECDLP (`c12_3329`, `k = 3, t = 3`):** `msolve_f4_shared_dlp` recovered `4/4` (`100%`) blind targets end-to-end via Gröbner F4 at median `187,309,187 ops30` (`1,366.171 ms`), losing by `1,159.4x` in `ops30` to matched `engineered_mitm_k3_dlp` (`161,552 ops30`, `0.390 ms`) and by `3,840.7x` to `cyclefree_pollard_rho` (`48,770 ops30`, `0.102 ms`) `[pcc:unverified]`.

## Panel 1: `L((k+1)O)` Chart Correspondence & Circuit Cost Census (`72` cells, `27,648` trials across `6` primes)

- **Exact chart correspondence & stratification (`0` Abel-sum violations across `27,648/27,648` trials)** `[pcc:unverified]`:
  - `sat_squarefree` (`6,912` trials): `100%` (`6,912/6,912`) 4-way agreement across `per_root_pkm`, `quotient_mod_u`, `graeffe_cauchy`, and `graeffe_sym` `[pcc:unverified]`.
  - `sat_repeated` (`6,912` trials, separate tangent/repeated-root arm): `100%` (`6,912/6,912`) accepted by `graeffe_cauchy`, `graeffe_sym`, and `per_root_pkm`, and `100%` (`6,912/6,912`) rejected by `quotient_mod_u` because `M_B(X) = X^(2^t) - c_0` is squarefree `[pcc:unverified]`.
  - `spoof_noncoprime` (`5,184` trials across `k in {3, 4, 5}`, parasitic factor `(X - xi) | gcd(A_s, B_s)` with twist root `xi in B \ x(B_E)`): `100%` (`5,184/5,184`) accepted as false positives by **raw unguarded Graeffe** `U_s^{(t)}(X) = (X - c_0)^k`, and `100%` (`5,184/5,184`) rejected once the `O(k)` coprimality rationality guard `gcd(A_s, B_s) = 1` is enforced `[pcc:unverified]`.
  - `k = 2` empty-chart negative control: `0` squarefree solutions across all `L(2O)` sections (`B(X) = 0 => U(X) = (X - x_1)^2`), and at `k = 2` (`L(3O)`) the sub-rho gate `e < 2/2 - 1 = 0` is algebraically impossible `[pcc:unverified]`.

| Arity `k` (`L((k+1)O)`) | Depth `t` (`|B|`) | `per_root_pkm` `ops30` | `quotient_mod_u` `ops30` | `graeffe_cauchy` `ops30` | `graeffe_sym` `ops30` | `per_root / graeffe_sym` |
|---:|---:|---:|---:|---:|---:|---:|
| `k=2` (`L(3O)` ctrl) | `t=3` (`8`) | 89.3 `[pcc:unverified]` | 14.4 `[pcc:unverified]` | 18.0 `[pcc:unverified]` | 9.0 `[pcc:unverified]` | 9.93x `[pcc:unverified]` |
| `k=2` (`L(3O)` ctrl) | `t=5` (`32`) | 91.2 `[pcc:unverified]` | 24.1 `[pcc:unverified]` | 28.0 `[pcc:unverified]` | 13.0 `[pcc:unverified]` | 7.02x `[pcc:unverified]` |
| `k=3` (`L(4O)`) | `t=3` (`8`) | 352.4 `[pcc:unverified]` | 19.9 `[pcc:unverified]` | 30.0 `[pcc:unverified]` | 24.0 `[pcc:unverified]` | 14.69x `[pcc:unverified]` |
| `k=3` (`L(4O)`) | `t=5` (`32`) | 359.8 `[pcc:unverified]` | 37.3 `[pcc:unverified]` | 46.0 `[pcc:unverified]` | 36.0 `[pcc:unverified]` | 10.01x `[pcc:unverified]` |
| `k=4` (`L(5O)`) | `t=3` (`8`) | 663.6 `[pcc:unverified]` | 35.4 `[pcc:unverified]` | 56.5 `[pcc:unverified]` | 43.5 `[pcc:unverified]` | 15.26x `[pcc:unverified]` |
| `k=4` (`L(5O)`) | `t=5` (`32`) | 686.7 `[pcc:unverified]` | 68.6 `[pcc:unverified]` | 82.5 `[pcc:unverified]` | 61.5 `[pcc:unverified]` | 11.17x `[pcc:unverified]` |
| `k=5` (`L(6O)`) | `t=3` (`8`) | 996.9 `[pcc:unverified]` | 47.0 `[pcc:unverified]` | 79.5 `[pcc:unverified]` | 61.5 `[pcc:unverified]` | 16.21x `[pcc:unverified]` |
| `k=5` (`L(6O)`) | `t=4` (`16`) | 1013.7 `[pcc:unverified]` | 73.0 `[pcc:unverified]` | 97.5 `[pcc:unverified]` | 73.5 `[pcc:unverified]` | 13.79x `[pcc:unverified]` |
| `k=5` (`L(6O)`) | `t=5` (`32`) | 1026.2 `[pcc:unverified]` | 99.1 `[pcc:unverified]` | 115.5 `[pcc:unverified]` | 85.5 `[pcc:unverified]` | 12.00x `[pcc:unverified]` |

## Panel 2: `msolve_f4_shared` Gröbner F4 Scaling Across `6` Primes (`288/288` Solved, `0` Censored, `0` Abel Violations)

| System | `k` (`n_vars`) | `t` (`|B|`) | In Deg | F4 Rds | `d_reg` | Max Matrix (`R x C`) | Sparse F4 Ops | Ideal Deg (`vs k!`) | Med Wall `ms` | Fitted `e` (`gate`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `graeffe_f4` | `2` (`1`, ctrl) | `1` (`2`) | 4 | 4 | 4 | `3 x 5` | 114 `[pcc:unverified]` | `1` (`vs 2`) | 25.48 `[pcc:unverified]` | `1.82` (`< 0.0`) `[pcc:unverified]` |
| `graeffe_f4` | `2` (`1`, ctrl) | `4` (`16`) | 32 | 32 | 32 | `3 x 33` | 5,023 `[pcc:unverified]` | `1` (`vs 2`) | 22.70 `[pcc:unverified]` | `1.82` (`< 0.0`) `[pcc:unverified]` |
| `graeffe_f4` | `3` (`2`) | `1` (`2`) | 4 | 7 | 6 | `17 x 22` | 6,239 `[pcc:unverified]` | `1` (`vs 6`) | 23.38 `[pcc:unverified]` | `4.84` (`< 0.5`) `[pcc:unverified]` |
| `graeffe_f4` | `3` (`2`) | `2` (`4`) | 8 | 15 | 12 | `33 x 66` | 161,056 `[pcc:unverified]` | `2` (`vs 6`) | 27.76 `[pcc:unverified]` | `4.84` (`< 0.5`) `[pcc:unverified]` |
| `graeffe_f4` | `3` (`2`) | `3` (`8`) | 16 | 31 | 24 | `65 x 226` | 4,706,395 `[pcc:unverified]` | `2` (`vs 6`) | 30.68 `[pcc:unverified]` | `4.84` (`< 0.5`) `[pcc:unverified]` |
| `graeffe_f4` | `3` (`2`) | `4` (`16`) | 32 | 63 | 48 | `129 x 834` | 146,046,392 `[pcc:unverified]` | `2` (`vs 6`) | 48.05 `[pcc:unverified]` | `4.84` (`< 0.5`) `[pcc:unverified]` |
| `quotient_f4` | `3` (`2`) | `2` (`4`) | 4 | 7 | 5 | `13 x 17` | 2,919 `[pcc:unverified]` | `1` (`vs 6`) | 29.08 `[pcc:unverified]` | `7.65` (`< 0.5`) `[pcc:unverified]` |
| `quotient_f4` | `3` (`2`) | `3` (`8`) | 12 | 21 | 13 | `57 x 69` | 205,361 `[pcc:unverified]` | `1` (`vs 6`) | 27.45 `[pcc:unverified]` | `7.65` (`< 0.5`) `[pcc:unverified]` |
| `quotient_f4` | `3` (`2`) | `4` (`16`) | 28 | 63 | 29 | `267 x 285` | 11,576,555 `[pcc:unverified]` | `1` (`vs 6`) | 32.85 `[pcc:unverified]` | `7.65` (`< 0.5`) `[pcc:unverified]` |
| `graeffe_f4` | `4` (`3`) | `1` (`2`) | 4 | 10 | 7 | `67 x 85` | 397,818 `[pcc:unverified]` | `1..2` (`vs 24`) | 29.00 `[pcc:unverified]` | `9.09` (`< 1.0`) `[pcc:unverified]` |
| `graeffe_f4` | `4` (`3`) | `2` (`4`) | 8 | 42 | 15 | `334 x 542` | 216,665,147 `[pcc:unverified]` | `6` (`vs 24`) | 44.55 `[pcc:unverified]` | `9.09` (`< 1.0`) `[pcc:unverified]` |
| `quotient_f4` | `4` (`3`) | `2` (`4`) | 2 | 4 | 3 | `17 x 19` | 3,270 `[pcc:unverified]` | `1` (`vs 24`) | 27.48 `[pcc:unverified]` | `11.68` (`< 1.0`) `[pcc:unverified]` |
| `graeffe_f4` | `5` (`4`, `L(6O)`) | `1` (`2`) | 4 | 13 | 9 | `307 x 414` | 27,395,883 `[pcc:unverified]` | `1..2` (`vs 120`) | 30.60 `[pcc:unverified]` | `12.49` (`< 1.5`) `[pcc:unverified]` |
| `graeffe_f4` | `5` (`4`, `L(6O)`) | `2` (`4`) | 8 | 56 | 19 | `4,154 x 5,984` | 157,185,505,767 `[pcc:unverified]` | `11` (`vs 120`) | 2545.81 `[pcc:unverified]` | `12.49` (`< 1.5`) `[pcc:unverified]` |

- **Natural blind UNSAT control (`72/72` blind probes across `k in {2, 3, 4, 5}`):** Every non-decomposable blind probe solved cleanly to `[-1]` (`ideal_degree = 0`) `[pcc:unverified]`. When `2^t < k` (`quotient_f4` at `(3,1), (4,1), (5,1), (5,2)`), `(X^(2^t) - c_0) rem U_s(X) = X^(2^t) - c_0 != 0` contains a constant nonzero `X^(2^t)` coefficient (`1 = 0`), collapsing in `0` F4 rounds because no squarefree degree-`k` divisor can divide a degree-`< k` polynomial `[pcc:unverified]`.

## Panel 3: Complete Cold Blind ECDLP Recovery (`372/372 = 100%` `[x]G == Q`, Stream A + A' Medians)

| Curve (`p`, `log2 p`) | `per_root_pkm` `ops30` (`ms`) | `quotient_mod_u` `ops30` (`ms`) | `graeffe_tower` `ops30` (`ms`) | `engineered_mitm` `ops30` (`ms`) | `pollard_rho` `ops30` (`ms`) |
|---|---:|---:|---:|---:|---:|
| `c15_40961` (`40,961`, `15.32`) | 41,160,292 (108.4) `[pcc:unverified]` | 31,728,166 (141.9) `[pcc:unverified]` | 16,831,932 (31.1) `[pcc:unverified]` | 376,041 (2.26) `[pcc:unverified]` | 67,878 (0.15) `[pcc:unverified]` |
| `c16_65537` (`65,537`, `16.00`) | 57,438,559 (156.7) `[pcc:unverified]` | 42,493,685 (191.1) `[pcc:unverified]` | 22,329,587 (42.1) `[pcc:unverified]` | 507,815 (2.88) `[pcc:unverified]` | 73,568 (0.17) `[pcc:unverified]` |
| `c17_114689` (`114,689`, `16.81`) | 165,885,676 (425.0) `[pcc:unverified]` | 123,318,010 (549.0) `[pcc:unverified]` | 64,011,250 (115.7) `[pcc:unverified]` | 1,371,541 (8.29) `[pcc:unverified]` | 78,421 (0.18) `[pcc:unverified]` |
| `c17b_147457` (`147,457`, `17.17`) | 288,894,449 (760.1) `[pcc:unverified]` | 181,422,580 (823.9) `[pcc:unverified]` | 94,014,580 (176.5) `[pcc:unverified]` | 1,174,742 (6.79) `[pcc:unverified]` | 79,325 (0.19) `[pcc:unverified]` |
| `c17c_163841` (`163,841`, `17.32`) | 181,596,653 (475.1) `[pcc:unverified]` | 138,647,974 (627.6) `[pcc:unverified]` | 71,394,907 (129.3) `[pcc:unverified]` | 1,788,556 (10.12) `[pcc:unverified]` | 82,694 (0.22) `[pcc:unverified]` |
| `c20_786433` (`786,433`, `19.58`) | 697,809,298 (2017.9) `[pcc:unverified]` | 465,852,155 (2163.8) `[pcc:unverified]` | 237,973,329 (480.1) `[pcc:unverified]` | 7,155,809 (40.80) `[pcc:unverified]` | 97,609 (0.28) `[pcc:unverified]` |
| `c12_3329` (`3,329`, Sub-Panel 3b F4 E2E) | — | — | `msolve_f4`: 187,309,187 (1366.2) `[pcc:unverified]` | `mitm_k3`: 161,552 (0.39) `[pcc:unverified]` | 48,770 (0.10) `[pcc:unverified]` |

- **Repeated-root capture inside live blind ECDLP:** Across the `72` Panel 3a targets, `graeffe_tower_l6o_dlp` and `per_root_pkm_l6o_dlp` captured `25` valid repeated-root `L(6O)` tangent relations (`0` Abel violations), whereas `quotient_mod_u_l6o_dlp` captured `0` repeated-root relations, confirming exact chart separation live inside end-to-end ECDLP solving `[pcc:unverified]`.

## Formal Verification (Lean 4) & Otto Audit

- **Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies):** `lean/SharedCoeffL6O.lean` builds cleanly (`lake build` exit `0`, `0 sorry`, standard `[propext, Classical.choice, Quot.sound]` only) with `51` proved theorems covering: (i) canonical monic `L(3O), L(4O), L(5O), L(6O)` (`k = 2, 3, 4, 5`) vanishing at `R` and exact norm factorizations `l{3,4,5,6}o_norm_factorization`, coprime curve rationality `coprime_root_curve_rationality`, parasitic common-root twist-spoof obstruction `parasitic_common_root_spoofs_norm`, and `k = 2` `L(2O)` empty squarefree chart `l2o_squarefree_chart_empty`; (ii) polynomial identity theorem over `Int`, Graeffe step `graeffeStep_defining_identity` (`U^{(1)}(X^2) = (-1)^k U(X) U(-X)`), and `t`-step iterated root-squaring `graeffeTower_prodLinear_coeff_eq` + coset membership `graeffeTower_coset_membership_coeff`; and (iii) symbolic degree `2 * 2^t`, Bézout bound `sectionBezoutBound_eq` (`2^(k-1) * (2^t)^(k-1)`), and sub-rho gate impossibility `k2_sub_rho_gate_impossible`, `bezout_exponent_violates_sub_rho_gate`, and `mitm_tradeoff_violates_joint_sub_rho_gates` `[pcc:unverified]`.
- **Otto Audit (`/home/adamburan/work/otto/bin/otto`):** `otto_lab/ledger.jsonl` (`19` entries, head `sha256:a822b856279fd2ff...`, `audit --reverify` exit `0`, `12/12` replay runs including independent validator replay exact) records `refuted` on `graeffe_tower_l6o_dlp` vs `cyclefree_pollard_rho` at `c20_786433` (`ec625375793d`, `-222639.52%`, control `0.00%`), `refuted` on `msolve_f4_shared_dlp` vs `engineered_mitm_k3_dlp` at `c12_3329` (`d946b6b4f9dc`, `-67688.79%`, control `0.00%`), and `supported` on `graeffe_tower_l6o_dlp` vs `per_root_pkm_l6o_dlp` constant-factor filter reduction at `c20_786433` (`5cd1521deb4e`, `+65.82%` `ops30` reduction, control `0.00%`) `[pcc:unverified]`.
- **Claim hygiene:** Every empirical number and claim carries `[pcc:unverified]`; zero `PCC-*` IDs were minted.

![Shared Coefficient Membership L(6O) and Gröbner F4 Scaling](REPORT.svg)
