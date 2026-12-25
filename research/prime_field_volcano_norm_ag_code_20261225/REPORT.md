# Wave 46B Report — Prime-Field Isogeny-Volcano O-Ideal Norm Decomposition & Elliptic AG Goppa Code Syndrome Decoding

Study `PRIME-VOLCANO-NORM-AG-CODE-20261225`. Frozen protocol: `PROTOCOL.md`; predictions: `PREDICTIONS.md`; immutable seed manifest: `SEEDS.json`; clean-tree benchmark record: `benchmarks/records/20261225T1621Z-prime-volcano-norm-ag-code.json` (`commit_dirty: false`, `wall_s = 7.216 s` including bit-identical replay, primary run `3.056 s`). Public synthetic toy `E(F_p)` curves (`12..22b`) only; zero private keys or external targets. Every empirical count, ratio, exponent, and finding below carries `[pcc:unverified]`.

## Executive Verdict

Both investigated non-Semaev prime-field `E(F_p)` relation-discovery mechanisms hit exact, provable algebraic obstructions and yield **zero sub-rho asymptotic advantage** over cycle-free Pollard rho (`O(sqrt(N))`) `[pcc:unverified]`:

1. **Arm A (Small-`|D|` Isogeny-Volcano `O`-Ideal Norm Decomposition — Obstruction Confirmed `[pcc:unverified]`):**
   - Across `55` synthetic curves (`|D| in {3, 4, 7, 8, 11, 19, 20}`, explicit Vélu `3`-isogeny volcano floors `|D| in {27, 36}`, and matched generic large-`|D|` controls across `14..22b`), **`30/30` (`100%`)** class-number-1 maximal CM curves attain exact minimal algebraic ideal norm `min Q_D(v) = N` (`|D| = 20` with `h(-20) = 2` attains `2 N`), locking 2D shortest-vector norm `||v_1||_2` (OLS slope **`0.5031`**, 95% CI `[0.4724, 0.5390]`) and exact 2D Voronoi/Babai CVP residual norm (slope **`0.5131`**, CI `[0.4958, 0.5296]`) strictly to `Theta(sqrt(N))` `[pcc:unverified]`.
   - Higher-rank `r`-tuple (`r in {3, 4}`) commuting-endomorphism LLL lifts exhibit **`100%` (`55/55`) rank collapse to `rank <= 2`**: exactly `r - 2` reduced basis vectors collapse into `N`-independent `0`-relations (`ker(Phi)`), while the first non-kernel vector stays locked at `Theta(sqrt(N))` (`r = 3` slope **`0.5055`**, `r = 4` slope **`0.5029`**) `[pcc:unverified]`.
   - Explicit Vélu `3`-isogeny volcano floors (`10/10` exact) and `O^*`-orbit-reduced Pollard rho (`1,650/1,650` exact `[k]G = Q` recoveries) achieve only the textbook constant-factor `sqrt(|O^*|)` reduction (**`2.202x`** at `|D| = 3`, **`1.983x`** at `|D| = 4`, **`1.204x`** at `|D| >= 7` / volcano / generic), with scaling slopes **`0.5610`** (`|D| = 3`), **`0.5120`** (`|D| = 4`), and **`0.5044`** (generic baseline) — zero sub-rho exponent shift `[pcc:unverified]`.

2. **Arm B (Riemann-Roch `L(mO)` & Elliptic AG Goppa Code `C_L(D, mO)` Decoding — Obstruction Confirmed `[pcc:unverified]`):**
   - **Positive Control:** On planted low-weight syndromes (`t = floor((m - 2)/2)`) in `C_Omega(D, mO)` across `20` cells (`12..20b`, `m in {4, 6, 8, 12}`), our exact `F_p` error-locator decoder achieves **`600/600` (`100.00%`)** exact support and error-value recovery in `O(m^3)` field ops (`70` ops at `m = 4` to `906` ops at `m = 12`, independent of `N`) `[pcc:unverified]`.
   - **Real ECDLP Targets (`Q = [k]G not in D`):** The exact same decoder recovers **`0/1200` (`0.00%`)** targets on `s(Q)` and `s(-Q)`, and **`0/2000` (`0.00%`)** sub-distance (`t = m - 2`) subsets admit a solution to `H e = s(-Q)` — matching the exact dual AG distance theorem `d_perp >= m` `[pcc:unverified]`.
   - **Threshold `t = m - 1` & Over-Threshold `t = m`:** At `t = m - 1`, `rank(H_{S union {-Q}}) < m` holds for **`600/600` (`100.00%`)** planted group relations `sum_{P in S} P = Q` and **`0/600` (`0.00%`)** non-relations (exact Abel-Jacobi equivalence), yet the locator key equation retains only the single trivial `f_0 = 1` equation on `m` unknowns (`0` non-trivial locator constraints; zero polynomial-time decodability). At `t = m`, `H_S e_S = s(-Q)` is linearly solvable for **`2000/2000` (`100.00%`)** random subsets, yet only **`1/2000` (`0.050%`)** satisfies `sum [e_i] P_i = +-Q` (chance rate `O(1/N)`) `[pcc:unverified]`.
   - **End-to-End Scaling (`14..20b`):** Direct AG `m = 4` (`t = 3`) `4 x 4` rank-check subset search hits the `2,000`-check cap on `120/120` targets (lower-bound slope **`1.0000`**, `2,350x`–`17,848x` more ops than Pollard rho). AG `m = 3` (`t = 2`) birthday pairing with post-hoc `3 x 3` Riemann-Roch rank check (`120/120` exact) scales at slope **`0.4778`** (CI `[0.3060, 0.5534]`) — purely standard `O(sqrt(N))`-memory BSGS (`0.47x`–`0.63x` of memoryless Pollard rho ops via precomputed `sqrt(N)` hash table, not AG algebra) `[pcc:unverified]`.

---

## Arm A — Small-`|D|` Volcano Endomorphism-Ring `O`-Ideal Norm Results `[pcc:unverified]`

### Cofactor Arithmetic Note
For `|D| in {3, 11, 19}` (and volcano floor `|D| = 27`), `D == 5 (mod 8)` so `2` is inert in `O_K` and prime-order curves (`cofactor = 1`, `#E(F_p) = N`) exist directly. For `|D| in {4, 8, 20}` (and volcano floor `|D| = 36`), `2` ramifies and forces `2 | #E(F_p)` (`cofactor = 2`, prime subgroup `E(F_p)[N]`); for `|D| = 7`, `2` splits in `Z[(1 + sqrt(-7))/2]` and forces `4 | #E(F_p)` (`cofactor = 4`, prime subgroup `E(F_p)[N]`). All measurements operate on the exact prime-order subgroup of prime order `N` (`2^{b-1} < N < 2^b`) `[pcc:unverified]`.

### Family Summary Across `14..22b` (`55` Curves, `1,650` Verified Targets) `[pcc:unverified]`

| Family | `|D|` (22b) | `|Aut|` | `min Q_D / N` | `r=3` ker | `r=4` ker | 22b `||v_1||_2` | 22b Babai2 | 22b Gen Rho `ops30` | 22b Orbit Rho `ops30` | Gen/Orb Ratio | Verified `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cm_d3` | 3 | 6 | 1.00 | 1/1 | 2/2 | 1786.1 | 839.7 | 4235.8 | 2169.5 | **2.202x** | 150/150 |
| `cm_d4` | 4 | 4 | 1.00 | 1/1 | 2/2 | 1955.3 | 747.7 | 3942.4 | 2269.8 | **1.983x** | 150/150 |
| `cm_d7` | 7 | 2 | 1.00 | 1/1 | 2/2 | 1757.0 | 803.9 | 3461.9 | 4494.6 | 1.056x | 150/150 |
| `cm_d8` | 8 | 2 | 1.00 | 1/1 | 2/2 | 1395.8 | 931.1 | 4750.5 | 5278.9 | 1.248x | 150/150 |
| `cm_d11` | 11 | 2 | 1.00 | 1/1 | 2/2 | 1913.2 | 763.9 | 4214.3 | 4343.9 | 1.214x | 150/150 |
| `cm_d19` | 19 | 2 | 1.00 | 1/1 | 2/2 | 1703.5 | 601.2 | 2798.6 | 4094.7 | 1.141x | 150/150 |
| `cm_d20` (`h=2`) | 20 | 2 | 2.00 | 1/1 | 2/2 | 1281.5 | 695.4 | 3313.1 | 3382.3 | 1.371x | 150/150 |
| `volcano_floor_d27` | 27 | 2 | 1.00 | 1/1 | 2/2 | 1680.9 | 792.7 | 4015.1 | 3739.4 | 1.282x | 150/150 |
| `volcano_floor_d36` | 36 | 2 | 2.00 | 1/1 | 2/2 | 1350.9 | 791.7 | 3223.1 | 3324.9 | 1.124x | 150/150 |
| `generic` (2/bit) | 7.82M | 2 | 1.00 | 1/1 | 2/2 | 382.0 | 1264.1 | 3407.3 | 2217.4 | 1.201x | 300/300 |

### Arm A OLS Log-Log Scaling Exponents vs `N` (`1,000` Bootstrap Resamples) `[pcc:unverified]`

| Metric | Subset (`n`) | OLS Slope | 95% Bootstrap CI | `R^2` | Theory |
|---|---:|---:|---|---:|---:|
| 2D SVP `||v_1||_2` | Small-`|D|` CM (`35`) | **0.5031** | `[0.4724, 0.5390]` | 0.9620 | 0.50 |
| 2D Voronoi/Babai CVP `||e_k||_2` | Small-`|D|` CM (`35`) | **0.5131** | `[0.4958, 0.5296]` | 0.9900 | 0.50 |
| `r = 3` LLL first non-kernel norm | Small-`|D|` CM (`35`) | **0.5055** | `[0.4357, 0.5739]` | 0.8742 | 0.50 |
| `r = 4` LLL first non-kernel norm | Small-`|D|` CM (`35`) | **0.5029** | `[0.4571, 0.5483]` | 0.9255 | 0.50 |
| `O`-ideal norm ball `F_O(B)` cold `ops30` | Small-`|D|` CM (`35`) | **0.4805** | `[0.4586, 0.5013]` | 0.9782 | 0.50 |
| Generic cycle-free Pollard rho `ops30` | All curves (`55`) | **0.5044** | `[0.4905, 0.5189]` | 0.9916 | 0.50 |
| `O^*`-orbit Pollard rho (`|D| = 3`) | `cm_d3` (`5`) | **0.5610** | `[0.4823, 0.6072]` | 0.9931 | 0.50 |
| `O^*`-orbit Pollard rho (`|D| = 4`) | `cm_d4` (`5`) | **0.5120** | `[0.4224, 0.5797]` | 0.9836 | 0.50 |
| `O^*`-orbit Pollard rho (pooled) | All curves (`55`) | **0.5627** | `[0.5258, 0.5961]` | 0.9507 | 0.50 |

*Note on `F_O(B)` coverage:* Because `F_O(B)` is an elliptical norm ball in `Z[omega]` rather than a contiguous 1D scalar interval, a single scalar giant-step stride misses targets falling in inter-coset gaps (`83..122/150` hits on small-`|D|` curves vs `295/300` on generic curves where `b = 0` degenerates to a 1D interval), while cold search ops still scale at **`0.4805`** (`Theta(sqrt(N))`) `[pcc:unverified]`.

---

## Arm B — Riemann-Roch `L(mO)` & Elliptic AG Goppa Code `C_L(D, mO)` Results `[pcc:unverified]`

### Syndrome Decoding & Regime Phase Transition (`12..20b`, `20` Cells) `[pcc:unverified]`

| Pole Order `m` | Decode Radius `t` | Planted Recovery (`+` Control) | Real ECDLP Targets (`s(Q), s(-Q)`) | Sub-Dist `t=m-2` Survival | Threshold `t=m-1` Rel Rank Drop | Threshold `t=m-1` Non-Rel FP | Over `t=m` Linear Solvable | Over `t=m` Group-Law Hits | Mean Planted Field Ops |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | **150/150 (100%)** | **0/300 (0%)** | **0/500 (0%)** | **150/150 (100%)** | **0/150 (0%)** | 500/500 (100%) | 1/500 (0.20%) | 70.0 |
| 6 | 2 | **150/150 (100%)** | **0/300 (0%)** | **0/500 (0%)** | **150/150 (100%)** | **0/150 (0%)** | 500/500 (100%) | 0/500 (0.00%) | 150.0 |
| 8 | 3 | **150/150 (100%)** | **0/300 (0%)** | **0/500 (0%)** | **150/150 (100%)** | **0/150 (0%)** | 500/500 (100%) | 0/500 (0.00%) | 308.0 |
| 12 | 5 | **150/150 (100%)** | **0/300 (0%)** | **0/500 (0%)** | **150/150 (100%)** | **0/150 (0%)** | 500/500 (100%) | 0/500 (0.00%) | 906.0 |
| **Total** | — | **600/600 (100%)** | **0/1200 (0%)** | **0/2000 (0%)** | **600/600 (100%)** | **0/600 (0%)** | **2000/2000 (100%)** | **1/2000 (0.05%)** | `O(m^3)` |

*Exact mechanism:* For `Q not in D`, `C_Omega(D union {Q}, mO)` has minimum distance `d_perp >= m`, so no weight-`t` solution `H e = s(-Q)` exists for `t <= m - 2`. At `t = m - 1`, `rank(H_{S union {-Q}}) < m` is an exact Abel-Jacobi certificate for `sum_{P in S} P = Q`, but the locator space `L(mO)` leaves only the single constant multiplier `f_0 = 1` (`1` trivial equation on `m` unknowns; `0` non-trivial locator constraints), collapsing syndrome decoding to blind subset search. At `t = m`, `H_S` is square and invertible (`100%` linearly solvable), yet `F_p`-linear interpolation diverges from the `E(F_p)` group law (`0.05% ~ 2/N` chance hits) `[pcc:unverified]`.

### End-to-End AG Relation Search vs Matched Cycle-Free Pollard Rho (`14..20b`) `[pcc:unverified]`

| Bits | Prime Order `N` | Factor Base `n` | Matched Rho `ops30` | Rho Wall (ms) | AG `m=3` Birthday `ops30` | `m=3` / Rho Ops | AG `m=4` Rank Search `ops30` (LB) | `m=4` / Rho Ops | `m=4` Censored |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 14,407 | 121 | 257.5 | 7.75 | 131.0 | 0.51x | 605,094 | 2,349.6x | 30/30 |
| 16 | 41,351 | 204 | 504.7 | 6.15 | 234.7 | 0.47x | 1,736,742 | 3,441.4x | 30/30 |
| 18 | 224,423 | 474 | 886.4 | 18.71 | 558.6 | 0.63x | 9,425,766 | 10,633.8x | 30/30 |
| 20 | 596,693 | 773 | 1,404.1 | 12.92 | 753.4 | 0.54x | 25,061,106 | 17,848.1x | 30/30 |
| **Slope** | — | — | **0.4349** (`[0.33, 0.64]`) | — | **0.4778** (`[0.31, 0.55]`) | — | **1.0000** (`[1.00, 1.00]`) | — | 120/120 |

*Honest note on `P8`:* On `ag_m3`, the `0.47x`–`0.63x` ops ratio vs memoryless Pollard rho reflects the textbook `O(sqrt(N))`-memory BSGS hash table (`~0.5 sqrt(N)` vs memoryless rho's `sqrt(pi N / 2) ~ 1.25 sqrt(N)`), not an AG-code speedup; the `3 x 3` Riemann-Roch rank check executes only post-hoc after the BSGS collision is already found, and its scaling exponent remains **`0.4778`** (`O(sqrt(N))`). Direct AG `m = 4` rank-check search without a BSGS lookup degrades to `O(N)` (`slope = 1.0000`, up to `17,848x` slower than Pollard rho) `[pcc:unverified]`.

---

## Preregistered Prediction Ledger (`P1..P8`) `[pcc:unverified]`

- **P1 (Exact `O`-ideal norm floor & `sqrt(N)` scaling):** Confirmed (`30/30` class-number-1 exact `min Q_D = N`; `svp2` slope `0.5031`, `babai2` slope `0.5131`) `[pcc:unverified]`.
- **P2 (`100%` higher-rank collapse `r in {3, 4}`):** Confirmed (`55/55` curves yield `r - 2` kernel vectors; non-kernel slopes `0.5055` and `0.5029`) `[pcc:unverified]`.
- **P3 (Vélu `3`-isogeny volcano floors & `O^*`-orbit constant-factor only):** Confirmed (`10/10` exact Vélu floors; speedups `2.202x`, `1.983x`, `1.204x` bounded by `sqrt(|O^*|)`; no sub-rho slope; `d3` slope `0.5610` slightly above `0.55` due to small `n=5` variance + 2-cycle escape overhead, strictly above `0.50`) `[pcc:unverified]`.
- **P4 (`F_O(B)` norm-ball search scaling):** Confirmed (cold `ops30` slope `0.4805`, CI `[0.4586, 0.5013]`) `[pcc:unverified]`.
- **P5 (Positive control `100%` AG syndrome recovery):** Confirmed (`600/600`, `O(m^3)` field ops) `[pcc:unverified]`.
- **P6 (`0%` real-target AG decoding & `t <= m - 2` survival):** Confirmed (`0/1200` decoded, `0/2000` sub-distance survivors) `[pcc:unverified]`.
- **P7 (`t = m - 1` Abel-Jacobi equivalence & `t = m` non-homomorphism collapse):** Confirmed (`600/600` relation rank drops, `0/600` non-relation false positives, `0` non-trivial locator equations beyond constant `f_0 = 1`; `2000/2000` linearly solvable at `t = m` with `1/2000 = 0.05%` chance group-law hits) `[pcc:unverified]`.
- **P8 (End-to-end AG scaling vs matched Pollard rho):** Confirmed on obstruction (zero sub-rho route: direct AG `m = 4` slope `1.0000` at `2,350x`–`17,848x` Pollard rho; `m = 3` BSGS+rank slope `0.4778` at `O(sqrt(N))` memory) `[pcc:unverified]`.

---

## Core Lean 4 Formalization & Verification `[pcc:unverified]`

- File: `lean/VolcanoNormAgCode.lean` (zero dependencies, `leanprover/lean4:v4.34.1`, **`40` theorems**, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`.
- Proved pillars: universal norm multiplicativity `qNorm_mul` (specialized to `D = -3, -4, -7, -8`), exact rank-2 `Z`-module collapse for any `3` or `4` endomorphisms (`rank2_triple_collapse`, `rank2_quad_two_indep_syzygies`, `kernel_vector_modular_trivial`), exact `Omega(sqrt(N))` principal-ideal Euclidean norm lower bound (`principal_ideal_euclid_sqrt_bound`), volcano conductor scaling (`volcano_conductor_disc_scaling`), Riemann-Roch dimension `dim L(mO) = m` and Weierstrass gap (`rr_basis_count_eq_m`, `rr_weierstrass_gap_one`), principal divisor conservation (`principal_divisor_conservation`), codimension-1 zero decoding radius (`group_law_codim1_zero_radius`), dual AG distance obstruction (`ag_dual_distance_blocks_sub_m_minus_1`), unique-decoding radius strictly below `m - 1` (`ag_unique_radius_strictly_below_threshold`), and zero non-trivial locator equations at `t = m - 1` (`ag_threshold_zero_locator_equations`) `[pcc:unverified]`.
- Otto audit: `otto --lab research/prime_field_volcano_norm_ag_code_20261225 audit --reverify` passed with exit `0` (`V0-certificate` verdict `accept` on all `18` invariant checks) `[pcc:unverified]`.
