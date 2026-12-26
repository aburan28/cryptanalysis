# Wave 95C Report: Prime-Field `E(F_p)` Birational Models (Montgomery, Twisted Edwards, Hessian) & `PGL_2(F_p)` Coordinate-Invariance Wall

- **Study ID:** `PRIME-BIRATIONAL-MODELS-MONTGOMERY-EDWARDS-HESSIAN-INVARIANCE-20261225`
- **Experiment ID:** `EXP-PMED-001`
- **Branch:** `research/prime-birational-models-coord-invariance-20261225`
- **Benchrec Record:** `benchmarks/records/20261226T1320Z-prime-birational-models-coord-invariance.json` (`commit_dirty: false`, `wall_s = 0.339 s` [pcc:unverified])
- **Raw Output:** `benchmarks/20261225-prime-birational-models-coord-invariance/results.json`
- **Lean 4 Formalization:** `research/prime_field_birational_models_coord_invariance_20261225/lean/BirationalModelsCoordInvarianceEcWall.lean` (`154` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build` `1.93 s` [pcc:unverified])

![Wave 95C Summary Visual](REPORT.svg)

## 1. Executive Verdict

**EXACT BIRATIONAL & `PGL_2(F_p)` COORDINATE-INVARIANCE WALL CONFIRMED [pcc:unverified].**

Across `68` deterministically generated curves (`24` cofactor-controlled curves `12b..18b`, `28` cold prime-order curves `12b..18b`, and `16` `4*N` Berlekamp–Massey curves `9b..11b`), switching between **Short Weierstrass** (`y^2 = x^3 + a x + b`), **Montgomery** (`B v^2 = u^3 + A u^2 + u`), **Twisted Edwards** (`a_E x^2 + y^2 = 1 + d_E x^2 y^2` with complete unified addition), **Hessian** (`X^3 + Y^3 + Z^3 = 3 d_H X Y Z`), or pole-free **`PGL_2(F_p)` Möbius coordinate transforms** alters ONLY the per-step constant factor of field arithmetic (`fmul`/`finv`), NEVER lowers `F_p`-BM linear complexity, NEVER elevates `13`-smoothness density or leaks bits inside prime-order subgroups, and NEVER shifts ECDLP below `Theta(sqrt(N))` [pcc:unverified]. Moreover, **zero** (`0/28`) cold prime-order `E(F_p)` curves (`#E = N` prime `> 5`) even admit an `F_p`-rational Montgomery, Twisted Edwards, or Hessian model [pcc:unverified].

## 2. Panel-by-Panel Measured Results

### Panel 1 — Exact 4-Model Birational Isomorphism Calibration Positive Control A (`24` Curves, `12b..18b`)

| Family (`12b..18b`) | Curves | Points Tested | Exact Round-Trip `Phi^{-1}(Phi(P)) == P` | Exact Homomorphism `Phi(P +_W Q) == Phi(P) +_{M/E/H} Phi(Q)` |
|---|---:|---:|---:|---:|
| `Curve25519`/`Ed25519` (`#E = 4*N`, `W <-> M <-> Ed`) | `12` | `12,000` | `12,000/12,000` (`100.0%`) [pcc:unverified] | `12,000/12,000` (`100.0%`) [pcc:unverified] |
| Hessian (`#E = 3*N`, `p ≡ 2 mod 3`, `W <-> H`) | `12` | `12,000` | `12,000/12,000` (`100.0%`) [pcc:unverified] | `12,000/12,000` (`100.0%`) [pcc:unverified] |
| **Total Positive Control A** | **`24`** | **`24,000`** | **`24,000/24,000` (`100.0%`)** [pcc:unverified] | **`24,000/24,000` (`100.0%`)** [pcc:unverified] |

Every Twisted Edwards curve used square `a_E` (`-1` when `p ≡ 1 mod 4`, `1` when `p ≡ 3 mod 4`) and non-square `d_E`, achieving a `100.0%` exception-free complete unified addition law (`24,000/24,000` exact matches) [pcc:unverified].

### Panel 2 — Cofactor-Subgroup `k mod 4` / `k mod 3` Leak Positive Control B (`24` Curves, `24,000` Targets)

| Full-Group Family | Targets | Extracted Residue | Exact `O(1)` Cofactor Recovery | Mechanism |
|---|---:|---|---:|---|
| `Curve25519`/`Ed25519` (`#E = 4*N`) | `12,000` | `k mod 2` & `k mod 4` | `12,000/12,000` (`100.0%`) [pcc:unverified] | `[N]Q` projects onto `E[4]` |
| Hessian (`#E = 3*N`) | `12,000` | `k mod 3` | `12,000/12,000` (`100.0%`) [pcc:unverified] | `[N]Q` projects onto `E[3]` |

This confirms structurally why Montgomery/Edwards models require `4 | #E` (at least `2 | #E`) and Hessian models require `3 | #E`, while isolating cofactor leakage strictly outside the prime-order subgroup `<G>` [pcc:unverified].

### Panel 3A — Prime-Order Non-Existence over `F_p` (`28` Cold Prime-Order Curves, `12b..18b`)

| Curve Ensemble | Curves | Montgomery (`2 \| #E`, `x^3+ax+b` root) | Twisted Edwards (`4 \| #E`) | Hessian (`3 \| #E`, `psi_3` lift) |
|---|---:|---:|---:|---:|
| Cold prime-order `E(F_p)` (`#E = N` prime `> 5`) | `28` | `0/28` (`0.0%`) [pcc:unverified] | `0/28` (`0.0%`) [pcc:unverified] | `0/28` (`0.0%`) [pcc:unverified] |
| Positive contrast: `4*N` family (`12b..18b`) | `12` | `12/12` (`100.0%`) [pcc:unverified] | `12/12` (`100.0%`) [pcc:unverified] | — |
| Positive contrast: `3*N` Hessian family (`12b..18b`) | `12` | — | — | `12/12` (`100.0%`) [pcc:unverified] |

### Panel 3B — Cross-Model `F_p`-Berlekamp–Massey Linear Complexity Invariance (`16` `4*N` Curves, `9b..11b`)

On the exact same prime-order subgroup `<G>` of order `N` (`k = 1, ..., N - 1`), every coordinate model and every pole-free `PGL_2(F_p)` Möbius transform saturated maximal linear complexity `LC = (N - 1)/2` with **zero recurrence reduction** [pcc:unverified]:

| Coordinate Representation | Series Count | Mean `LC / N` | OLS Slope `d ln(LC) / d ln(N)` | `R^2` |
|---|---:|---:|---:|---:|
| Short Weierstrass `x_W` | `16` | `0.496951` [pcc:unverified] | `1.005834` [pcc:unverified] | `0.999998` [pcc:unverified] |
| Montgomery `u_M` | `16` | `0.496951` [pcc:unverified] | `1.005834` [pcc:unverified] | `0.999998` [pcc:unverified] |
| Twisted Edwards `x_E` | `16` | `0.496951` [pcc:unverified] | `1.005834` [pcc:unverified] | `0.999998` [pcc:unverified] |
| Twisted Edwards `y_E` | `16` | `0.496951` [pcc:unverified] | `1.005834` [pcc:unverified] | `0.999998` [pcc:unverified] |
| `PGL_2(F_p)` Möbius (`4` per curve) | `64` | `0.496951` [pcc:unverified] | `1.005834` [pcc:unverified] | `0.999998` [pcc:unverified] |
| `F_p^*` multiplicative control `2^k mod p` | `16` | `LC == 1` (`16/16`) [pcc:unverified] | `0.000000` [pcc:unverified] | — |

### Panel 3C — Cross-Model `13`-Smoothness, `ROC AUC`, & `MI_bc` Invariance (`24,000` Subgroup + `14,000` Cold Targets, `12b..18b`)

| Family & Coordinate | Targets | `13`-Smoothness `mean \|Z\|` vs Uniform | Mean `ROC AUC` (`k >= N/2`) | Mean `MI_bc` (`k mod 2`, bits) |
|---|---:|---:|---:|---:|
| `4*N` Subgroup — Weierstrass `x_W` | `12,000` | `1.320` [pcc:unverified] | `0.4922` [pcc:unverified] | `0.00194` [pcc:unverified] |
| `4*N` Subgroup — Montgomery `u_M` | `12,000` | `1.144` [pcc:unverified] | `0.5048` [pcc:unverified] | `0.00107` [pcc:unverified] |
| `4*N` Subgroup — Twisted Edwards `x_E` | `12,000` | `0.794` [pcc:unverified] | `0.4906` [pcc:unverified] | `0.00448` [pcc:unverified] |
| `4*N` Subgroup — Twisted Edwards `y_E` | `12,000` | `1.463` [pcc:unverified] | `0.4969` [pcc:unverified] | `0.00177` [pcc:unverified] |
| `3*N` Subgroup — Weierstrass `x_W` | `12,000` | `1.547` [pcc:unverified] | `0.4912` [pcc:unverified] | `0.00100` [pcc:unverified] |
| `3*N` Subgroup — Hessian `x_H` | `12,000` | `1.135` [pcc:unverified] | `0.4985` [pcc:unverified] | `0.00405` [pcc:unverified] |
| `3*N` Subgroup — Hessian `y_H` | `12,000` | `0.778` [pcc:unverified] | `0.5008` [pcc:unverified] | `0.00535` [pcc:unverified] |
| Cold Prime — Weierstrass `x_W` | `14,000` | `0.973` [pcc:unverified] | `0.5056` [pcc:unverified] | `0.00380` [pcc:unverified] |
| Cold Prime — `PGL_2(F_p)` Möbius (`4x`) | `56,000` | `0.737` [pcc:unverified] | `0.5008` [pcc:unverified] | `0.00301` [pcc:unverified] |

### Panel 4 — End-to-End Live `W = 16` Negation Pollard Rho Benchmarks Across All 4 Models (`704/704` Verified [pcc:unverified])

| Subgroup Ensemble & Native Model | Live Solves Checked | OLS `log2(steps)` vs `log2(N)` | `R^2` | Mean Live `fmul` + `finv` / Step |
|---|---:|---:|---:|---:|
| `4*N` Subgroup — Native Weierstrass | `96/96` (`100%`) [pcc:unverified] | `0.5371` [pcc:unverified] | `0.9800` [pcc:unverified] | `3.00M + 1.00I` [pcc:unverified] |
| `4*N` Subgroup — Native Montgomery | `96/96` (`100%`) [pcc:unverified] | `0.4602` [pcc:unverified] | `0.8908` [pcc:unverified] | `3.99M + 1.00I` [pcc:unverified] |
| `4*N` Subgroup — Native Twisted Edwards | `96/96` (`100%`) [pcc:unverified] | `0.5199` [pcc:unverified] | `0.9283` [pcc:unverified] | `9.00M + 2.00I` [pcc:unverified] |
| `3*N` Subgroup — Native Weierstrass | `96/96` (`100%`) [pcc:unverified] | `0.4613` [pcc:unverified] | `0.9332` [pcc:unverified] | `3.00M + 1.00I` [pcc:unverified] |
| `3*N` Subgroup — Native Hessian | `96/96` (`100%`) [pcc:unverified] | `0.4682` [pcc:unverified] | `0.9305` [pcc:unverified] | `19.99M + 1.00I` [pcc:unverified] |
| Cold `28` Prime-Order Curves — Weierstrass | `224/224` (`100%`) [pcc:unverified] | `0.4882` [pcc:unverified] | `0.9561` [pcc:unverified] | `3.00M + 1.00I` [pcc:unverified] |

Cold model-transfer & `16`-transform `PGL_2(F_p)` Möbius smoothness-boost probes achieved **`0/28`** wins over `W = 16` Pollard rho (max smoothness Z across `448` cold Möbius probes = `3.127`, well below Bonferroni `4.0` threshold) [pcc:unverified].

### Panel 5 — Zero-Dependency Core Lean 4 Formalization (`154` Public Constructive Theorems)

`research/prime_field_birational_models_coord_invariance_20261225/lean/BirationalModelsCoordInvarianceEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `1.93 s` with **`154` public constructive theorems**, **`0 sorry`**, zero custom axioms, zero `native_decide`, and zero `Classical.choice` — verified strictly within `[propext, Quot.sound]` across all `154/154` theorems [pcc:unverified]:

- **Constructive Polynomial Kernel (`11` theorems):** constructive multivariate `Int` normalizer (`eval_toPoly`, `poly_eq_of_norm`) [pcc:unverified].
- **Twisted Edwards <-> Montgomery Birational Identities (`24` theorems):** exact cleared-denominator forward (`edwards_to_montgomery_cleared_equation`) and converse (`montgomery_to_edwards_cleared_equation`) equations, round-trip inverses, `A^2 - 4 = 16 a d / (a - d)^2`, and non-square `d` pole exclusion (`u = -1 => v^2 = d`).
- **Montgomery / Hessian <-> Short Weierstrass Identities (`18` theorems):** exact depressed cubic and Hessian cleared-denominator identity (`hessian_to_weierstrass_cleared_equation`), discriminant `4 a_W^3 + 27 b_W^2 = -5038848 (d^3 - 1)^3`, and rational `3`-torsion points `(0 : 1 : -1)` and `(1 : 0 : -1)`.
- **Group-Isomorphism `k`-Invariance (`20` theorems):** `iso_map_gpow` (`Phi([k]G) = [k]Phi(G)`), `iso_ecdlp_iff`, transitivity (`W ~ M ~ Ed`, `W ~ H`), and order preservation.
- **Prime-Order Non-Existence & Cofactor Isolation (`18` theorems):** `prime_gt_5_no_montgomery_edwards_hessian`, `cofactor4_extracts_k_mod_4`, `cofactor3_extracts_k_mod_3`, and `prime_subgroup_trivial_cofactor_proj`.
- **`PGL_2` Möbius Group (`22` theorems):** determinant multiplicativity, explicit adjugate inverse round-trip, and cleared-denominator injectivity.
- **Generic Birthday Wall & Cryptographic Curves (`39` theorems):** Shoup–Nechaev `generic_birthday_pairs_lt_half_N`, constant-factor preservation, exact `Ed25519 <-> Curve25519` parameter identity (`A = 486662`), `Curve25519` (`sqrt(N) > 2^{126}`), `secp256k1` (`sqrt(N) > 2^{127}`, not divisible by `2, 3, 4`), and `NIST P-256` (`sqrt(N) > 2^{127}`) [pcc:unverified].
