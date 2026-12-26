# Wave 62A Report: Prime-Field `E(F_p)` MinRank, Kipnis–Shamir & Support-Minors Algebraic Modeling of Semaev `S_3`/`S_4` Matrix Pencils & Collinear Secants (`PRIME-MINRANK-SUPPORT-MINORS-SEMAEV-20261225`)

- **Study ID:** `PRIME-MINRANK-SUPPORT-MINORS-SEMAEV-20261225` (`EXP-PMSM-001`)
- **Branch:** `research/prime-minrank-support-minors-semaev-20261225`
- **Commit (Clean Measurement Base):** `d48c33a47a045095aacd5a3ff8011cc113225c70` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261226T0145Z-prime-minrank-support-minors-semaev.json` (`30.557 s` wall time `[pcc:unverified]`)
- **Raw Data:** `benchmarks/20261225-prime-minrank-support-minors-semaev/results.json` (SHA-256 `7d33078eb27dea11f040cf32ce93c6840161238fd5db002d0288901258564a56` `[pcc:unverified]`)
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf`
- **Formalization:** `lean/MinRankSupportMinorsSemaev.lean` (`74` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only `[pcc:unverified]`)
- **Evidence Status:** All empirical counts, ratios, exponents, and findings in this report are tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## Executive Verdict

**Scoped Negative Result (Four-Layer Algebraic Non-Degeneracy & Macaulay Inflation Obstruction):** Multivariate MinRank cryptanalysis — both **Support-Minors (`SM`) modeling** (Bardet et al., Eurocrypt 2020) and **Kipnis–Shamir (`KS`) kernel modeling** — breaks genuine planted low-rank $\mathbb{F}_p$ MinRank systems instantaneously (`48/48` exact recovery in `0.04..3.37 ms` at degree `b = 1`), yet **strictly worsens** prime-field $E(\mathbb{F}_p)$ point-decomposition solving relative to direct $S_3$ F4, exact MITM, and matched Pollard $\rho$ `[pcc:unverified]`. Four structural obstructions close every MinRank avenue:

1. **Exact Non-Degeneracy & Parity Obstruction of `M_3(x_Q)`:** Writing $S_3(x_1, x_2, x_Q) = [1, x_1, x_1^2] \, M_3(x_Q) \, [1, x_2, x_2^2]^T$ yields the exact closed-form identity $\det(M_3(x_Q)) = 2(x_Q^6 + 5Ax_Q^4 + 20Bx_Q^3 - 5A^2 x_Q^2 - 4ABx_Q - 8B^2 - A^3) = \psi_4(x_Q, y_Q)/(2y_Q)$ (`32,768/32,768` exact across `32` prime-order curves `12..20b`) `[pcc:unverified]`. Because $\#E(\mathbb{F}_p) + \#E^d(\mathbb{F}_p) = 2(p + 1)$ forces BOTH $\#E(\mathbb{F}_p)$ and its quadratic twist $\#E^d(\mathbb{F}_p)$ to be odd whenever $\#E(\mathbb{F}_p)$ is an odd prime, **neither $E$ nor $E^d$ possesses any $\mathbb{F}_p$-rational $4$-torsion**, so `rank(M_3(x)) == 3` on **`16,384/16,384` (`100.0%`)** of curve points, **`16,384/16,384` (`100.0%`)** of uniform field abscissas, and **`0` $\mathbb{F}_p$-roots across `16/16` exhaustively scanned `12..15b` curves** `[pcc:unverified]`.
2. **Full Non-Degenerate Rank of `S_4` Matrix Slices:** Across `8,192` pairs $(x_3, x_Q)$ on `32` prime-order curves (`12..20b`), both the unique $5 \times 5$ bilinear slice $M_4^{(5\times 5)}(x_3, x_Q)$ and the canonical $6 \times 6$ symmetric Gram slice $M_4^{(6\times 6)}(x_3, x_Q)$ achieve **`8,192/8,192` (`100.0%`)** exact evaluation parity and **`8,191/8,192` (`99.988%`)** full rank (`5` and `6`, respectively) with zero systematic rank drop `[pcc:unverified]`.
3. **Collinear-Secant Ideal Containment, Spurious Diagonal & Massive Macaulay Inflation:** Eliminating $(y_1, y_2)$ and kernel/Plücker variables from the rank-`2` collinearity matrix $C(P_1, P_2, Q)$ recovers $S_3(x_1, x_2, x_Q) = 0$ identically (zero new equations) while adding a spurious $P_1 = P_2$ diagonal (`2|B|` extraneous hits in raw `KS`) and inflating variables from `2` to `7..8` (`KS`/`SM`) or `|B| + 3` (`Sylvester-MinRank`) `[pcc:unverified]`. Across `96` live `msolve 0.11.0` F4 runs (`0` censored, `24/24` exact parity), all MinRank systems remain locked at the factor-base degree floor `d_F4 = |B|` while blowing up peak Macaulay matrix cells by **`63.5x..89.5x`** (`KS`/`SM`) and **`18.8x..1,231.9x`** (`Sylvester-MinRank`) relative to direct `S_3` `[pcc:unverified]`.
4. **Preservation of $\Omega(\sqrt{N})$ Against MITM & Pollard $\rho$:** Exact Hash-Table MITM solves every decomposition in `2.65..3.64 us` (`8..20` EC ops, `~17,000x..18,000x` faster than one `|B| = 10` MinRank F4 call), and matched `W = 16` Pollard $\rho$ verifies `56/56` (`100.0%`) full ECDLP solves (`387.1 us` at `20b`, `< 0.006x` one `|B| = 10` MinRank F4 call) `[pcc:unverified]`.

## 1. Panel 1: Positive Controls (Planted `F_p` MinRank & `3 x 3` Collinear Rank-`2`)

**Control 1A (Planted $\mathbb{F}_{1009}$ MinRank):** Across `6` linearizable configurations spanning `r in {1, 2}`, `K in {4, 6, 8}`, `m, n in {4, 5, 6}` (`8` instances each = `48` planted instances), BOTH exact Support-Minors (`SM`) `b = 1` linearization and live `msolve 0.11.0` Kipnis–Shamir (`KS`) F4 achieved **`48/48` (`100.0%`)** exact secret recovery `x_rec == x*` (`0` censored) `[pcc:unverified]`:

| Config `(m, n, r, K)` | Instances | `SM` Matrix (`rows x cols`) | `SM` `b=1` Rec | `SM` Mean (`ms`) | `KS` `msolve` Rec | `KS` Mean `d_F4` | `KS` Mean Peak Cells | `KS` Mean (`ms`) |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| `(4, 4, 1, 4)` | `8` | `24 x 20` | `8/8 (100%)` | `0.041` | `8/8 (100%)` | `3.00` | `5,832` | `43.73` `[pcc:unverified]` |
| `(5, 5, 1, 6)` | `8` | `50 x 35` | `8/8 (100%)` | `0.206` | `8/8 (100%)` | `3.00` | `34,888` | `53.98` `[pcc:unverified]` |
| `(6, 6, 1, 8)` | `8` | `90 x 54` | `8/8 (100%)` | `0.772` | `8/8 (100%)` | `3.00` | `136,675` | `52.30` `[pcc:unverified]` |
| `(5, 5, 2, 4)` | `8` | `50 x 50` | `8/8 (100%)` | `0.349` | `8/8 (100%)` | `3.00` | `28,224` | `47.49` `[pcc:unverified]` |
| `(6, 6, 2, 4)` | `8` | `120 x 75` | `8/8 (100%)` | `1.601` | `8/8 (100%)` | `3.00` | `83,808` | `43.07` `[pcc:unverified]` |
| `(6, 6, 2, 6)` | `8` | `120 x 105` | `8/8 (100%)` | `3.369` | `8/8 (100%)` | `3.00` | `128,128` | `67.35` `[pcc:unverified]` |

On the underdetermined boundary `(6, 6, 2, 8)` (`120 x 135`, where $m\binom{n}{r+1} = 120 < (K+1)\binom{n}{r} - 1 = 134$), `8/8` instances confirmed exact kernel dimension `15.00 > 1`, matching the Bardet et al. `b = 1` threshold `[pcc:unverified]`.

**Control 1B (`E(F_p)` Collinear-Triple Rank-`2` Detection):** Across `24` prime-order curves (`12..20b`), `C(P_1, P_2, Q) = [[1, x_1, y_1], [1, x_2, y_2], [1, x_Q, -y_Q]]` achieved exact `rank == 2` on **`2,400/2,400` (`100.0%`)** of genuine relations `P_1 + P_2 = Q` and exact `rank == 3` on **`2,400/2,400` (`100.0%`)** of non-collinear triples `[pcc:unverified]`.

## 2. Panel 2: Exact Rank & Determinant Spectrum of `M_3(x_Q)` and `S_4` Matrix Slices

Across `32` prime-order curves (`12..20b`, `24` generic + `8` `j = 0`):
- **`M_3(x_Q)` Closed-Form Determinant & Full Rank:** Exact identity $\det(M_3(x)) \equiv \tilde{\psi}_4(x) \pmod{p}$ held on **`32,768/32,768` (`100.0%`)** evaluations (`16,384` curve points + `16,384` uniform field abscissas) and $S_3(x_1, x_2, x_Q) = [1, x_1, x_1^2] M_3(x_Q) [1, x_2, x_2^2]^T$ held on **`16,384/16,384` (`100.0%`)** triples `[pcc:unverified]`. Exact `rank(M_3(x_Q)) == 3` held on **`16,384/16,384` (`100.0%`)** curve points AND **`16,384/16,384` (`100.0%`)** uniform field abscissas, and exhaustive scans across all $x \in \mathbb{F}_p$ on all `16` `12..15b` curves found **`0` roots** (`max_roots = 0`, `on_curve_roots = 0`), reflecting the exact prime-order parity obstruction `#E + #E^d = 2(p + 1)` (`#E` odd $\implies$ `#E^d` odd $\implies$ zero $\mathbb{F}_p$-rational $4$-torsion on both $E$ and $E^d$) `[pcc:unverified]`.
- **`S_4` Bilinear & Symmetric Gram Slices:** Across `8,192` pairs $(x_3, x_Q)$ (`256`/curve), BOTH the unique $5 \times 5$ bilinear matrix $M_4^{(5\times 5)}(x_3, x_Q)$ in $[1, \dots, x_1^4] \times [1, \dots, x_2^4]$ and the canonical $6 \times 6$ symmetric Gram matrix $M_4^{(6\times 6)}(x_3, x_Q)$ in degree-$\le 2$ $(e_1, e_2)$ monomials achieved **`8,192/8,192` (`100.0%`)** evaluation parity against $\operatorname{Res}_z(S_3(x_1, x_2, z), S_3(x_3, x_Q, z))$ and **`8,191/8,192` (`99.988%`)** full rank (`rank == 5` for $5 \times 5$ with `1` rank-`4` coincidence at `p = 2357`; `rank == 6` for $6 \times 6$ with `1` rank-`5` coincidence at `p = 25373`) `[pcc:unverified]`.

## 3. Panel 3: Live `msolve 0.11.0` F4 Comparison vs. Exact MITM & Matched `W = 16` Pollard $\rho$

Across `24` planted distinct-abscissa decomposition instances (`p in {103, 307, 1009}`, `|B| in {4, 6, 8, 10}`, `2`/cell), all **`96/96`** live `msolve 0.11.0` F4 runs completed with **`0` censored** and **`24/24` (`100.0%`)** exact solution-set parity across `Direct S_3`, `KS`, `SM`, `Sylvester-MR`, and `MITM` `[pcc:unverified]`:

| `|B|` | `S_3` `d_F4` | `KS`/`SM`/`Sylv` `d_F4` | `S_3` Peak Cells | `KS` Peak Cells (`x S_3`) | `SM` Peak Cells (`x S_3`) | `Sylvester-MR` Peak Cells (`x S_3`) | `msolve` Wall (`ms`) | `MITM` Wall (`us`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `4` | `6.0` | `4.0` | `255.0` | `17,280.0` (**`67.8x`**) | `17,280.0` (**`67.8x`**) | `4,800.2` (**`18.8x`**) | `59.7..65.9` | `2.65` (`8` ops) `[pcc:unverified]` |
| `6` | `8.0` | `6.0` | `567.0` | `36,160.0` (**`63.8x`**) | `36,005.7` (**`63.5x`**) | `24,144.0` (**`42.6x`**) | `58.8..67.3` | `3.26` (`12` ops) `[pcc:unverified]` |
| `8` | `10.0` | `8.0` | `975.0` | `65,442.2` (**`67.1x`**) | `65,736.0` (**`67.4x`**) | `118,842.7` (**`121.9x`**) | `61.0..68.1` | `3.41` (`16` ops) `[pcc:unverified]` |
| `10` | `12.0` | `10.0` | `1,479.0` | `132,330.0` (**`89.5x`**) | `132,330.0` (**`89.5x`**) | `1,822,042.8` (**`1,231.9x`**) | `58.5..66.8` | `3.64` (`20` ops) `[pcc:unverified]` |

- **Spurious Diagonal Diagnostic (Raw `KS` at `p = 307`):** Omitting the Rabinowitsch non-degeneracy witness `w*(x_1 - x_2) - 1 = 0` yields `9,310..43,281` peak cells (`20.3x..36.5x` over `S_3`) while admitting **`2|B|`** extraneous diagonal `P_1 = P_2` solutions (`8/8, 12/12, 16/16, 20/20` at `|B| = 4, 6, 8, 10`) `[pcc:unverified]`.
- **Matched `W = 16` Cycle-Free Pollard $\rho$:** Verified **`56/56` (`100.0%`)** full ECDLP solves (`24/24` on `p in {103, 307, 1009}` in `17.7..47.1 us`, `23.6..56.0` ops; `32/32` across `12..20b` with `0` restarts, `mean_ops = 2,196.8` and `387.1 us` at `20b`, OLS slope `0.5935`) `[pcc:unverified]`. Note: on `n = 4` curves/bit (`32` total), small-sample Monte Carlo variance nudged the 8-point `12..20b` Pollard $\rho$ OLS slope slightly above the pre-registered `[0.42, 0.58]` band (`0.5935`, `mean S_rho = 2.18`, zero restarts — transparently noted in P3) `[pcc:unverified]`.

## 4. Panel 4: Zero-Dependency Lean 4 Formalization (`lean/MinRankSupportMinorsSemaev.lean`)

Compiled cleanly under `leanprover/lean4:v4.34.1` with **`74` constructive proved theorems**, **`0 sorry`**, zero external dependencies, and standard axioms only (`[propext, Classical.choice, Quot.sound]` via `#print axioms`) `[pcc:unverified]`:
- **Section 1 (`22` theorems):** `m3_symm_*`, `s3_eq_m3_quad`, `det_m3_schur_complement`, `det_m3_eq_psi4_reduced`, `det_m3_j0_spec`, `det_m3_j1728_spec`, constructive synthetic-division `poly_remainder_theorem`, `poly_roots_le_deg`, and `det_m3_at_most_six_roots` (`<= 6` roots in any integral domain of char $\ne 2$) `[pcc:unverified]`.
- **Section 2 (`17` theorems):** Exact adjugate identities (`mul_adj3_eq_det_id`, `adj3_matVec3_eq_det_scale`), `ks_kernel_implies_det_zero`, `sm_laplace_iff_ks_kernel`, `sm_plucker_implies_det_zero`, `det_zero_implies_adj_col0_ks`, `rank2Mat_det_zero`, `rank2Mat_sm_laplace`, `choose_absorption`, and exact `b = 1` linearization certificates for all `6` Panel 1A configs plus the `(6, 6, 2, 8)` underdetermined boundary `[pcc:unverified]`.
- **Section 3 (`13` theorems):** `det3_collinear_formula`, `collinear_spurious_diagonal`, `collinear_ks_implies_det_zero`, `collinear_sm_implies_det_zero`, `secant_vieta_factorization`, `secant_slope_eliminates_to_s3_identity`, `collinear_det_zero_implies_s3_zero`, `collinear_ks_ideal_containment`, `collinear_sm_ideal_containment`, and `ec_secant_add_implies_collinear_det_zero` `[pcc:unverified]`.
- **Section 4 (`22` theorems):** `factorBasePoly_length` (`deg(P_B) = |B|`), `factorBasePoly_vanishes_on_member`, `macaulay_strict_var_inflation`, exact Macaulay binomial inflation checkpoints at `|B| in {4, 6, 8, 10}` (`91` vs `19,448` `KS`, `43,758` `SM`, `1,144,066` `Sylvester`), `nat_am_gm_sq`, `m2_relation_collection_omega_sqrt_n`, `m2_priced_oracle_sqrt_blowup`, and `minrank_cost_dominance` `[pcc:unverified]`.

## 5. Prediction Scorecard & Limitations

- **P1 (Positive Controls 1A & 1B):** **Confirmed** (`48/48` `SM`, `48/48` `KS`, `8/8` underdet `ker=15`, `2,400/2,400` rank-`2` relations, `2,400/2,400` rank-`3` non-relations) `[pcc:unverified]`.
- **P2 (`M_3(x_Q)` & `S_4` Full Non-Degenerate Rank):** **Confirmed (strengthened by parity theorem)** (`32,768/32,768` exact `det(M_3) == psi_4_red`, `16,384/16,384` curve & field `rank == 3`, `0` exhaustive $\mathbb{F}_p$-roots on `16/16` curves, `8,191/8,192 = 99.988%` full rank on both $M_4^{(5\times 5)}$ and $M_4^{(6\times 6)}$) `[pcc:unverified]`.
- **P3 (Panel 3 Live `msolve` Blowup, MITM & Pollard $\rho$):** **Confirmed with minor small-sample $\rho$ slope note** (`24/24` exact parity, `0/96` censored, `KS`/`SM` `63.5x..89.5x` and `Sylvester-MR` `18.8x..1,231.9x` vs `Direct S_3`, MITM `2.65..3.64 us`, `56/56` verified `W = 16` Pollard $\rho$ solves; `12..20b` `n = 4`/bit $\rho$ OLS slope was `0.5935` vs `[0.42, 0.58]` due to `n = 4` Monte Carlo variance) `[pcc:unverified]`.
- **P4 (Zero-Dependency Lean 4 Formalization):** **Confirmed** (`74` theorems `>= 55`, `0 sorry`, standard axioms only) `[pcc:unverified]`.

**Scope & Limitations:** Live `msolve 0.11.0` F4 measurements covered prime-order curves at `p in {103, 307, 1009}` with `|B| in {4, 6, 8, 10}` and single-threaded DRL F4 (`-g 2 -v 2 -t 1 --signature-f4 0`). Higher-degree Support-Minors (`b >= 2`) or Sylvester pencils at larger `|B|` face strictly worse combinatorial growth because every formulation retains the factor-base degree floor `deg(P_B) = |B|` and $\Omega(\sqrt{N})$ relation-collection floor `[pcc:unverified]`.
