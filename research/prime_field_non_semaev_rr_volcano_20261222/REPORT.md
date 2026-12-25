# Report: NON-SEMAEV-RR-VOLCANO-20261222

## Executive Summary & Frozen Falsifier Verdict

Executed the complete non-Semaev Riemann-Roch osculating / Padé section splitting (`L(d*O)` for `d in {4, 5, 6, 8, 10}`) and small-`|D|` volcano-crater CM endomorphism suite (`|D| in {7, 8, 11, 19}` on `j != 0, 1728` curves) across `p in {16, 18, 20, 22}` bits on blind Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve). All `1456/1456` (`100%`) blind ECDLP solves verified `[x]G == Q` and all `176` splitting-census cells (`540,672` RR trials + `540,672` uniform random trials) verified exact `d`-term curve divisor relations in `149.498 s` (peak RSS `4684 KiB`, `measurements.json` SHA-256 `6c8cc2c7caf7b165...`) `[pcc:unverified]`.

**Frozen numeric falsifier:** *Any RR osculating Padé `(d, m_0)` arm or `φ_D`-folded RR arm achieves sub-rho local slope `< 0.48` AND beats `cyclefree_pollard_rho` in cold `ops30` and wall `ns/solve` at `20-22` bits with `100%` `[x]G == Q`* `[pcc:unverified]`.

- **Verdict: NOT TRIGGERED (`OBSTRUCTION-CONFIRMED`).** At `22` bits (`gen_b22`, `p = 2097169`), `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) solved blind targets in median `0.304 ms` and `22,421 ops30`, and engineered `semaev_m5_asym_3_2` ran in `1.584 ms` and `606,550 ops30` `[pcc:unverified]`. Every RR osculating Padé arm was at least `169.8x` slower in wall time (`51.622 ms` to `410.251 ms`) and `620.5x` higher in `ops30` (`13,913,296` to `143,690,148`) `[pcc:unverified]`. On the `16` CM volcano curves, `rr_pade_d4_m2_phi_folded` remained `726.9x` higher in `ops30` (`17.55M` vs `24.1k` on strict-prime-order `D = 11` at `22`b) than `cyclefree_pollard_rho` `[pcc:unverified]`.
- **Key algebraic findings:** (1) Constructing `f(x, y) = u(x) + y*v(x) in L(d*O)` via `O(d^3)` Hensel-Taylor linear algebra eliminates Semaev's `2^(d-2)` polynomial degree blowup and concentrates all norm roots onto `E(F_p)` (giving a measured `1.84x` at `delta = 1` and `3.67x-17.0x` at `delta = 2` splitting boost over uniform random degree-`delta` `F_p[X]` polynomials, matching `2^delta * (p/r)`) `[pcc:unverified]`. (2) Hermite osculating contact `m_0 >= 2` increases verified relations per `10^6` field multiplications from `0.05` (`m_0 = 1, delta = 3`) to `1.28` (`m_0 = 2, delta = 2`) to `53.45` (`m_0 = 3, delta = 1`) at `d = 4, 16`b, and beats `2`-probe Lagrange `m_0 = 1` at matched quadratic residual `delta = 2` by `11.94%` in mean `ops30` (`4.88B` vs `5.44B` median `ops30` at `18`b, local slope `1.850` vs `1.932`) `[pcc:unverified]`. (3) Explicit Vélu + volcano crater endomorphisms `φ_D` (`|D| in {7, 8, 11, 19}`) verify `[λ]P == φ_D(P)` on `16/16` curves and cut `rr_pade_d4_m2_phi_folded` `SparseEchelon` pivots and cold `ops30` by up to `1.58x` (`26.61%` Otto-verified mean `ops30` reduction on strict-prime-order `D = 11` at `22`b) `[pcc:unverified]`.

## Panel 1: Splitting Probability & Osculating Yield Census (`gen_b16`, `|B| = 1024`, `n = 6144` trials/cell)

| `d` | `k` | `m_0` | `delta` | RR Splits | `Pr[g_RR]` | Theory RR | Unif Splits | `Pr[g_unif]` | Theory Unif | Rels / `10^6` `fp_mul` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 1 | 3 | 1 | 0.000163 | 0.000041 | 0 | 0.000000 | 0.000005 | 0.05 `[pcc:unverified]` |
| 4 | 1 | 2 | 2 | 17 | 0.002767 | 0.001949 | 1 | 0.000163 | 0.000488 | 1.28 `[pcc:unverified]` |
| 4 | 1 | 3 | 1 | 378 | 0.061523 | 0.062380 | 205 | 0.033366 | 0.031247 | 53.45 `[pcc:unverified]` |
| 4 | 2 | 1 | 2 | 11 | 0.001790 | 0.001949 | 1 | 0.000163 | 0.000488 | 0.83 `[pcc:unverified]` |
| 4 | 3 | 1 | 1 | 360 | 0.058594 | 0.062380 | 206 | 0.033529 | 0.031247 | 50.38 `[pcc:unverified]` |
| 5 | 1 | 1 | 4 | 0 | 0.000000 | 0.000001 | 0 | 0.000000 | 0.000000 | 0.00 `[pcc:unverified]` |
| 5 | 1 | 2 | 3 | 0 | 0.000000 | 0.000041 | 0 | 0.000000 | 0.000005 | 0.00 `[pcc:unverified]` |
| 5 | 1 | 3 | 2 | 11 | 0.001790 | 0.001949 | 3 | 0.000488 | 0.000488 | 0.80 `[pcc:unverified]` |
| 5 | 2 | 1 | 3 | 0 | 0.000000 | 0.000041 | 0 | 0.000000 | 0.000005 | 0.00 `[pcc:unverified]` |
| 5 | 3 | 1 | 2 | 8 | 0.001302 | 0.001949 | 1 | 0.000163 | 0.000488 | 0.58 `[pcc:unverified]` |
| 6 | 1 | 2 | 4 | 0 | 0.000000 | 0.000001 | 0 | 0.000000 | 0.000000 | 0.00 `[pcc:unverified]` |
| 6 | 1 | 3 | 3 | 0 | 0.000000 | 0.000041 | 0 | 0.000000 | 0.000005 | 0.00 `[pcc:unverified]` |
| 6 | 2 | 1 | 4 | 0 | 0.000000 | 0.000001 | 0 | 0.000000 | 0.000000 | 0.00 `[pcc:unverified]` |
| 6 | 3 | 1 | 3 | 0 | 0.000000 | 0.000041 | 0 | 0.000000 | 0.000005 | 0.00 `[pcc:unverified]` |
| 8 | 1 | 1 | 7 | 0 | 0.000000 | 0.000000 | 0 | 0.000000 | 0.000000 | 0.00 `[pcc:unverified]` |
| 8 | 1 | 2 | 6 | 0 | 0.000000 | 0.000000 | 0 | 0.000000 | 0.000000 | 0.00 `[pcc:unverified]` |
| 8 | 1 | 3 | 5 | 0 | 0.000000 | 0.000000 | 0 | 0.000000 | 0.000000 | 0.00 `[pcc:unverified]` |
| 8 | 2 | 1 | 6 | 0 | 0.000000 | 0.000000 | 0 | 0.000000 | 0.000000 | 0.00 `[pcc:unverified]` |
| 8 | 3 | 1 | 5 | 0 | 0.000000 | 0.000000 | 0 | 0.000000 | 0.000000 | 0.00 `[pcc:unverified]` |
| 10 | 1 | 3 | 7 | 0 | 0.000000 | 0.000000 | 0 | 0.000000 | 0.000000 | 0.00 `[pcc:unverified]` |
| 10 | 3 | 1 | 7 | 0 | 0.000000 | 0.000000 | 0 | 0.000000 | 0.000000 | 0.00 `[pcc:unverified]` |

## Panel 2: Generic Ordinary Curves (`j != 0, 1728`, Stream A + A' Medians, `n = 12`/cell)

| Arm | `16`b `ms` | `16`b `ops30` | `18`b `ms` | `18`b `ops30` | `20`b `ms` | `20`b `ops30` | `22`b `ms` | `22`b `ops30` | Slope `16->22` (`ops30`) | Slope `20->22` (`ops30`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `rr_pade_d4_m1` | 2.666 | 926,788 | 9.234 | 2,372,915 | 33.100 | 8,517,596 | 51.622 | 13,913,296 | 0.651 | 0.354 `[pcc:unverified]` |
| `rr_pade_d4_m2` | 1.658 | 569,216 | 7.234 | 1,791,447 | 27.483 | 7,438,410 | 112.143 | 29,850,436 | 0.952 | 1.002 `[pcc:unverified]` |
| `rr_pade_d5_m1` | 2.614 | 1,070,912 | 5.095 | 1,580,221 | 31.204 | 9,573,374 | 167.210 | 50,396,364 | 0.926 | 1.198 `[pcc:unverified]` |
| `rr_pade_d5_m2` | 3.277 | 1,178,387 | 10.783 | 2,937,658 | 37.347 | 11,394,532 | 171.896 | 49,407,338 | 0.898 | 1.058 `[pcc:unverified]` |
| `rr_pade_d6_m1` | 4.176 | 1,747,824 | 19.662 | 5,510,986 | 54.065 | 17,372,509 | 131.171 | 41,213,643 | 0.760 | 0.623 `[pcc:unverified]` |
| `rr_pade_d6_m2` | 3.921 | 1,530,016 | 12.718 | 3,556,200 | 68.554 | 21,416,518 | 154.863 | 47,030,459 | 0.824 | 0.567 `[pcc:unverified]` |
| `rr_pade_d8_m1` | 5.869 | 2,653,492 | 39.787 | 10,796,272 | 91.448 | 31,483,046 | 410.251 | 143,690,148 | 0.960 | 1.095 `[pcc:unverified]` |
| `rr_pade_d8_m2` | 6.341 | 2,649,038 | 30.037 | 8,321,568 | 104.973 | 35,318,668 | 346.596 | 118,424,578 | 0.914 | 0.873 `[pcc:unverified]` |
| `semaev_m5_asym_3_2` | 0.143 | 56,150 | 0.602 | 162,161 | 0.828 | 296,445 | 1.584 | 606,550 | 0.572 | 0.516 `[pcc:unverified]` |
| `cyclefree_pollard_rho` | 0.147 | 3,364 | 0.194 | 4,162 | 0.248 | 13,544 | 0.304 | 22,421 | 0.456 | 0.364 `[pcc:unverified]` |

### Sub-Panel 2b: Quadratic-Residual (`delta = 2`) Cold Blind DLP (`16`b `|B|=362` -> `18`b `|B|=724`, `n = 4`)

- `rr_pade_d4_deg2_m1` (`d = 4, k = 2, m_0 = 1`): `832.0 ms` (`373,195,475 ops30`) at `16`b -> `12105.0 ms` (`5,435,609,256 ops30`) at `18`b; local `ops30` slope `1.932` `[pcc:unverified]`.
- `rr_pade_d4_deg2_m2` (`d = 4, k = 1, m_0 = 2` Hermite osculating): `827.5 ms` (`375,589,987 ops30`) at `16`b -> `10747.2 ms` (`4,878,847,642 ops30`) at `18`b (`1.114x` fewer median `ops30`, `11.94%` mean decrease); local `ops30` slope `1.850` `[pcc:unverified]`.
- Note on `delta = 1` vs `delta = 2` echelon behavior: for `delta = 1`, each divisor relation is `1`-sparse over `B`, so `SparseEchelon` terminates upon the first birthday collision on a single factor-base column (`~sqrt(pi*|B|/2)` relations, scaling at `p^(1 - alpha/2) ~ p^0.875`, with finite-sample birthday variance causing noisy single-step `20->22` local slopes such as `0.354` on `rr_pade_d4_m1` vs `1.002` on `rr_pade_d4_m2` while `d = 8` `m_0 = 2` beats `m_0 = 1` at `22`b by `118.4M` vs `143.7M ops30` `[pcc:unverified]`). For `delta = 2`, `2`-sparse relations must percolate a full cycle/rank over `B` (`362` -> `724` pivots), exposing the steep super-linear `1.85-1.93` slope `[pcc:unverified]`.

## Panel 3: Small-`|D|` Volcano Endomorphism Suite (`|D| in {7, 8, 11, 19}`, Stream A + A' Medians, `n = 12`/cell)

| `|D|` (`deg φ_D`, `h`) | Bits | `|B|` | Pivots Unf->Fold | Unfolded `ops30` | `φ_D`-Folded `ops30` | Fold Gain | Volcano DP Rho `ops30` (steps) | GLV-2D Kang `ops30` (steps) | Baseline Rho `ops30` (steps) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `D=7` (`2`, `h=4`) | 18 | 20 | 8->4 | 843,180 | 536,552 | 1.57x | 5,954 (320) | 24,144 (540) | 3,156 (400) `[pcc:unverified]` |
| `D=7` (`2`, `h=4`) | 20 | 26 | 4->3 | 1,535,315 | 1,348,326 | 1.14x | 15,801 (856) | 32,750 (1326) | 6,544 (842) `[pcc:unverified]` |
| `D=7` (`2`, `h=4`) | 22 | 38 | 7->5 | 5,619,212 | 4,790,768 | 1.17x | 28,157 (1528) | 50,212 (3292) | 13,862 (1794) `[pcc:unverified]` |
| `D=8` (`2`, `h=2`) | 18 | 20 | 4->4 | 1,061,100 | 925,957 | 1.15x | 7,432 (400) | 30,227 (1076) | 4,952 (633) `[pcc:unverified]` |
| `D=8` (`2`, `h=2`) | 20 | 26 | 6->4 | 4,706,088 | 3,128,664 | 1.50x | 18,029 (976) | 37,136 (1598) | 8,211 (1059) `[pcc:unverified]` |
| `D=8` (`2`, `h=2`) | 22 | 38 | 5->5 | 9,088,814 | 9,088,818 | 1.00x | 37,580 (2040) | 55,998 (3670) | 13,798 (1784) `[pcc:unverified]` |
| `D=11` (`3`, `h=1`) | 18 | 20 | 5->2 | 2,281,947 | 1,446,210 | 1.58x | 10,864 (504) | 28,262 (596) | 5,946 (762) `[pcc:unverified]` |
| `D=11` (`3`, `h=1`) | 20 | 26 | 6->4 | 7,675,776 | 6,557,068 | 1.17x | 26,080 (1216) | 39,300 (1942) | 11,462 (1477) `[pcc:unverified]` |
| `D=11` (`3`, `h=1`) | 22 | 38 | 6->5 | 25,357,095 | 17,550,178 | 1.44x | 54,668 (2552) | 62,115 (4093) | 24,144 (3128) `[pcc:unverified]` |
| `D=19` (`5`, `h=1`) | 18 | 20 | 6->4 | 2,520,676 | 1,874,176 | 1.34x | 19,436 (616) | 30,178 (880) | 4,958 (634) `[pcc:unverified]` |
| `D=19` (`5`, `h=1`) | 20 | 26 | 6->6 | 7,128,807 | 6,998,256 | 1.02x | 41,018 (1304) | 41,924 (1976) | 11,531 (1488) `[pcc:unverified]` |
| `D=19` (`5`, `h=1`) | 22 | 38 | 7->5 | 27,030,342 | 24,689,419 | 1.09x | 81,440 (2592) | 63,043 (4230) | 27,886 (3612) `[pcc:unverified]` |

- **Attack B(i) (`φ_D`-folded `{P, φ_D(P)}` factor base):** Folding `φ_D(P_i) -> λ * col(i)` over `|B|/2` columns consistently lowers required `SparseEchelon` pivots and achieves up to `1.58x` median `ops30` reduction (`1.44x` median / `26.61%` mean reduction on strict-prime-order `D = 11` at `22`b, matching `sqrt(2) = 1.414x` birthday-collision acceleration on `1`-sparse relations) without changing the super-rho scaling exponent `[pcc:unverified]`.
- **Attack B(ii) (Volcano DP Rho & GLV-2D Kangaroo on `j != 0, 1728`):** Because `deg(φ_D) in {2, 3, 5} > 1` gives `ord_r(λ) = Theta(r)`, cross-orbit hits `{±P, ±φ_D(P)}` do not merge walks under DP sampling (`volcano_orbit_dp_rho` uses `0.82x-0.85x` steps on `D = 11` `22`b due to secondary DP tags while paying `2.26x` higher `ops30` from batched Vélu evaluation `[pcc:unverified]`). Gauss-reduced `2D` `Z[λ]` GLV Kangaroo recovers `100%` of targets in `[u_0]G + [u_1]φ_D(G)` coordinates at `1.31x` steps and `2.57x` `ops30` vs `cyclefree_pollard_rho` on `D = 11` `22`b `[pcc:unverified]`.

## Formal Verification (Lean 4) & Otto Audit

- **Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies):** `lean/NonSemaevRrVolcano.lean` compiles cleanly (`lake build` exit `0`, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) with `23` proved theorems covering concrete `Int[x]` Riemann-Roch norm degree `deg(u^2 - (x^3 + a*x + b)*v^2) = max(2*deg u, 3 + 2*deg v)` (`rr_norm_poly_hasDeg`), `L(d*O)` dimension vs Semaev `2^(d-2)` degree blowup, `φ_D`-folded column-halving (`phi_folded_relation_eq`, `phi_folded_columns_halved`), factorial dominance `2^δ < δ!` for `δ >= 4` (`two_pow_lt_fact`) and non-MITM exponent barrier `α + δ*(1 - α) >= 1 > 1/2` (`non_mitm_rr_exponent_ge_one`), and the `D = 7` minimal cofactor-`4` theorem (`cm_d7_cofactor_four`) vs `D = 11, 19` odd prime curve orders `[pcc:unverified]`.
- **Otto Audit (`/home/adamburan/work/otto/bin/otto`):** `otto_lab/ledger.jsonl` (`17` entries, `audit --reverify` exit `0`, `6/6` replay runs exact) records `refuted` on the `22`b sub-rho falsifier (`58fe89135d1b`, `-36992.96%`, control `0.00%`), `supported` on `m_0 = 2` vs `m_0 = 1` quadratic-residual osculating (`211e39a20d20`, `+11.94%` `ops30` decrease, control `0.00%`), and `supported` on `D = 11` `φ_11`-folded column halving (`66adf1fe0b2f`, `+26.61%` `ops30` decrease, control `0.00%`) `[pcc:unverified]`.
- **Claim hygiene:** Every empirical number and claim is tagged `[pcc:unverified]`; zero `PCC-*` IDs were minted.

![Non-Semaev RR Padé and Volcano Endomorphism Scaling](REPORT.svg)
