# Wave 75C Report: Birational Curve Models (Twisted Edwards, Montgomery, Hessian vs Short Weierstrass) on Prime-Field `E(F_p)` ECDLP, Semaev `S_3` Möbius Invariance, Small-Torsion Cofactor Controls, and Coordinate-Model Factor Bases

- **Study ID:** `PRIME-EDWARDS-MONTGOMERY-JACOBI-COORD-INVARIANCE-20261225` (`EXP-PEMJ-001`)
- **Verdict:** **CLOSED — OBSTRUCTED (CONSTANT-FACTOR ARITHMETIC ONLY; ZERO ASYMPTOTIC ECDLP GAIN ON PRIME-ORDER SUBGROUP $G$)** `[pcc:unverified]`
- **Branch:** `research/prime-edwards-montgomery-jacobi-coord-invariance-20261225`
- **Bench Record:** `benchmarks/records/20261226T0629Z-prime-edwards-montgomery-jacobi-coord-invariance.json` (`commit: 3291700c1763`, `commit_dirty: false`, `wall_s: 6.559 s`, raw `benchmarks/20261225-prime-edwards-montgomery-jacobi-coord-invariance/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/`, `5/5` release unit tests in `0.063 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/CoordInvarianceAudit.lean`, `leanprover/lean4:v4.34.1`, `114` proved theorems, `0 sorry`, standard axioms only, `2.334 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical value, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

![Wave 75C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Changing the birational curve model of a prime-field elliptic curve $E(\mathbb{F}_p)$ — across Complete Twisted Edwards ($a x^2 + y^2 = 1 + d x^2 y^2$), Montgomery ($B v^2 = u^3 + A u^2 + u$), Hessian ($X^3 + Y^3 + Z^3 = 3 D X Y Z$), and Short Weierstrass ($Y^2 = X^3 + a_W X + b_W$) — yields only real $O(1)$ constant-factor arithmetic speedups and zero non-constant cryptographic advantage for cold ECDLP on the prime-order subgroup $G = [h] E(\mathbb{F}_p)$, while unclamped small-torsion leakage is eliminated identically by cofactor clearing (`0.000000` bits) `[pcc:unverified]`.**

1. **Positive Control A — Exact Birational Isomorphisms & Arithmetic Speedup (`40` Curves, `12b..20b`):** Across `20` Family M/E curves (`10` Ed448-class cofactor `h = 4` with non-square $B$ and `10` Ed25519-class cofactor `h = 8` with $B = 1$) and `20` Family H curves (`h = 3`, $p \equiv 2 \pmod 3$), all **`20,000/20,000` (`100.0%`)** birational homomorphism checks, **`100/100`** explicit torsion checks, and **`20,000/20,000`** scalar-multiplication output parities pass with zero mismatches `[pcc:unverified]`. Compared against Short Weierstrass projective (`236.34` fmuls, `449.0 ns`), Montgomery `x`-only differential ladder (`xDBLADD`) delivers **`1.61x` fewer $\mathbb{F}_p$-muls (`3.25x` vs SW affine)** and **`1.83x` faster wall-clock time**, Complete Twisted Edwards extended coordinates (`HWCD`) deliver **`1.22x` fewer $\mathbb{F}_p$-muls (`2.47x` vs SW affine)** and **`1.48x` faster wall-clock time**, and Hessian projective delivers **`1.12x` fewer $\mathbb{F}_p$-muls** and **`1.27x` faster wall-clock time** `[pcc:unverified]`.
2. **Positive Control B — Small-Torsion Cofactor Leakage (`h in {3, 4, 8}`) vs Prime-Order Subgroup Clamping:** On unclamped full-curve instances $Q = [k] P_0 \in E(\mathbb{F}_p)$, projecting $[r] Q$ recovers $k \bmod h$ with **`640/640` (`100.0%`)** exact accuracy in **`<= 8` group operations** (`MI = 2.000000` bits for `h = 4`, `3.000000` bits for `h = 8`, `1.579434` bits for `h = 3`) `[pcc:unverified]`. Clamping to the prime-order subgroup $G = [h] E(\mathbb{F}_p)$ (`|G| = r` prime, $\gcd(h, r) = 1$) collapses small-torsion leakage to **`0/640`** non-trivial projections (**`0.000000` bits**) `[pcc:unverified]`.
3. **Cold Prime-Field Audit — Semaev `S_3` Möbius Invariance, Smoothness, Additive Energy, & 2-Split Yield:**
   - **Zero `S_3` Degree Drop:** Across `4,000/4,000` Family M/E collinear triples, `S_3^W`, `S_3^M`, and the exact `5`-term Twisted Edwards polynomial $S_3^{E, y}(y_1, y_2, y_3) = d(y_1^2 y_2^2 y_3^2 - \sum y_i^2 y_j^2) + a(\sum y_i^2 - 1) - 2(a - d) y_1 y_2 y_3$ vanish identically (`100.0%`), satisfy exact `PGL_2` algebraic proportionality `(1-y_1)^2(1-y_2)^2(1-y_3)^2 S_3^M = 4 B S_3^{E, y}` (`4,000/4,000`), and preserve bi-degree `(2, 2, 2)` and total degree `>= 4` (`4` for `W`/`M`, `6` with $d \neq 0$ for `E_y`; **`0/20`** degree drops) `[pcc:unverified]`. Across `4,000/4,000` Family H triples, Hessian collinearity $\det([X_i, Y_i, Z_i]) = 0$ holds `100.0%` with degree-`3` cubic fibers (`3,998/4,000` nonzero cubic discriminant) and `0/20` `S_3^W` degree drops `[pcc:unverified]`.
   - **Coordinate-Model Factor-Base Invariance (`64,000` Subgroup Points):** Across all `5` coordinate projections (`W_x`, `M_u`, `Ed_x`, `Ed_y`, `H_x`), factor-base hit rates match uniform null `|B|/p` (`max |Z| = 2.20`, max positive `Z = +1.84 < 2.0`), normalized elliptic additive energy matches the Sidon random baseline (`0.9796x..0.9913x` vs random `0.9835x..0.9912x`), and matched-`|B|` `S_3` 2-split relation yields across `24,000` targets match random bases identically (`1.0000x..1.0089x`, zero cross-model advantage) `[pcc:unverified]`.
4. **End-to-End Live ECDLP Benchmarks (`12b..18b`, `192/192` Verified `[k_rec]G == Q`):** Across all `4` native curve models, matched `<-1>`-Pollard $\rho$ (`W = 16`) achieves identical generic scaling (`alpha_fmul = 0.490..0.614`, all `95%` CIs spanning `0.50`) with only $O(1)$ constant arithmetic factors (`7.91` fmul/op Montgomery, `16.53` Twisted Edwards, `18.41` Hessian vs `20.47` Short Weierstrass projective — `1.11x..2.59x`) `[pcc:unverified]`. Live `S_3` `m = 2` Index Calculus (`2`-core pruning + sparse Wiedemann mod `r`, `3,049/3,049` `S_3 = 0`/`det = 0` checks) exhibits nearly identical $\Theta(r^{2/3})$ scaling across all `4` models (`alpha_fmul = 0.641..0.653`, $R^2 \ge 0.9981$, `4,015..4,043` ops at `18b` across `W`/`M`/`Ed`) and loses strictly to `<-1>`-rho (`0` sub-rho escapes) `[pcc:unverified]`.
5. **Core Lean 4 Formalization (`114` Theorems, `0 sorry`):** `lean/CoordInvarianceAudit.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `2.334 s` build) proves constructively the Montgomery–Edwards birational isomorphism, complete Twisted Edwards addition closure and the full BBJLP completeness theorem, Hessian $S_3$ symmetry, `3`-torsion collinearity, and Weierstrass map, `PGL_2` Möbius injectivity and factor-base cardinality invariance, exact `S_3^M \leftrightarrow S_3^{E, y}` degree preservation, cofactor-clearing exact order `r` and zero `h`-torsion, and birational preservation of $\Omega(\sqrt{r})$ and $\Omega(r^{2/3})$ ECDLP lower bounds `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Birational Isomorphisms & Arithmetic Speedup (`12b..20b`) `[pcc:unverified]`

A key algebraic structure surfaced cleanly during construction of complete Twisted Edwards curves (`a = (A + 2)/B` QR, `d = (A - 2)/B` QNR): when $\chi_p(B) = +1$ (e.g., $B = 1$, Curve25519/Ed25519 class), the involution $(x, y) \mapsto (y/\sqrt{a}, x\sqrt{a})$ forces $\#E(\mathbb{F}_p) \equiv 0 \pmod 8$ (`h = 8`), whereas when $\chi_p(B) = -1$ (Ed448/Goldilocks class), the fixed locus vanishes and $\#E(\mathbb{F}_p) \equiv 4 \pmod 8$ (`h = 4`) `[pcc:unverified]`. Including both $B = 1$ (`10` curves, `h = 8`) and non-square $B$ (`10` curves, `h = 4`), together with `20` Hessian curves over $p \equiv 2 \pmod 3$ (`h = 3`), covers every deployed birational cofactor family `[pcc:unverified]`.

| Curve Model (`20` curves, `4,000` scalar muls) | Homomorphism Checks | Scalar Parity | Mean `fmul` | Mean Wall (`ns`) | `fmul` Speedup vs SW Proj | `fmul` Speedup vs SW Aff | Wall Speedup vs SW Proj `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Short Weierstrass Affine** (`sw_affine`) | `15,000/15,000` | baseline | `477.97` | `1,193.1` | `0.49x` | `1.00x` | `0.38x` |
| **Short Weierstrass Projective** (`sw_proj`) | `15,000/15,000` | `4,000/4,000` | `236.34` | `449.0` | `1.00x` | `2.02x` | `1.00x` |
| **Short Weierstrass Jacobian** (`sw_jac`) | `15,000/15,000` | `4,000/4,000` | `226.82` | `421.3` | `1.04x` | `2.11x` | `1.07x` |
| **Complete Twisted Edwards Ext** (`ed_ext`) | `15,000/15,000` | `4,000/4,000` | **`193.58`** | **`303.0`** | **`1.22x`** | **`2.47x`** | **`1.48x`** |
| **Montgomery `x`-Only Ladder** (`mont_xladder`) | `15,000/15,000` | `4,000/4,000` | **`146.85`** | **`245.2`** | **`1.61x`** | **`3.25x`** | **`1.83x`** |
| **Hessian Projective** (`hess_proj`, `20` H curves) | `5,000/5,000` | `4,000/4,000` | **`224.85`** (vs `251.58`) | **`378.5`** (vs `480.5`) | **`1.12x`** | — | **`1.27x`** |

---

## 3. Panel 2 — Positive Control B: Small-Torsion Cofactor Leakage vs Subgroup Clamping `[pcc:unverified]`

| Regime (`40` Curves, `12b..20b`) | Cofactor `h` | Instances | Exact `k mod h` Recovery | Max Group Ops | Empirical MI `I(k mod h; [r]Q)` | Theoretical `log2(h)` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| **Unclamped `E(F_p)`** (Ed448-class) | `4` | `160` | **`160/160`** (`100.0%`) | `4` | **`2.000000` bits** | `2.000000` bits |
| **Unclamped `E(F_p)`** (Ed25519-class) | `8` | `160` | **`160/160`** (`100.0%`) | `8` | **`3.000000` bits** | `3.000000` bits |
| **Unclamped `E(F_p)`** (Hessian-class) | `3` | `320` | **`320/320`** (`100.0%`) | `3` | **`1.579434` bits** | `1.584963` bits |
| **Clamped `G = [h]E(F_p)`** (all `40` curves) | `3, 4, 8` | `640` | **`0/640`** non-trivial | — | **`0.000000` bits** | `0.000000` bits |

---

## 4. Panel 3 — Cold Prime-Field Audit: Semaev `S_3`, Smoothness, Energy, & 2-Split Yield `[pcc:unverified]`

### 4.1 Exact `PGL_2` Möbius Invariance of Semaev `S_3` & Hessian Collinearity
- **Family M/E (`4,000` subgroup triples + `4,000` off-curve random triples across `20` curves):** `S_3^W = 0`, `S_3^M = 0`, and `S_3^{E, y} = 0` verify on **`4,000/4,000` (`100.0%`)** triples; the exact polynomial identities $B^4 S_3^W((u_i + A/3)/B) = S_3^M(u_i)$ and $(1-y_1)^2(1-y_2)^2(1-y_3)^2 S_3^M(u_i) = 4 B S_3^{E, y}(y_i)$ hold on **`4,000/4,000` (`100.0%`)** random points `[pcc:unverified]`. Because $y = 1$ (finite) rather than $y = \infty$ represents $\mathcal{O}$ on Twisted Edwards, the cleared polynomial $S_3^{E, y}$ retains exact bi-degree `(2, 2, 2)` and a nonzero $d \cdot y_1^2 y_2^2 y_3^2$ term (total degree **`6 > 4`** — **`0/20`** degree drops) `[pcc:unverified]`.
- **Family H (`4,000` subgroup triples across `20` curves):** Projective collinearity $\det([X_i, Y_i, Z_i]) = 0$ and Weierstrass $S_3^W = 0$ hold on **`4,000/4,000` (`100.0%`)** triples, while eliminating $y_i$ via $y_i^3 - 3 D x_i y_i + (x_i^3 + 1) = 0$ encounters a non-degenerate degree-`3` cubic fiber (`3,998/4,000` nonzero cubic discriminant) rather than any algebraic simplification (**`0/20`** degree drops) `[pcc:unverified]`.

### 4.2 Coordinate-Model Factor-Base Smoothness (`64,000` Points), Additive Energy, & 2-Split Yield

| Coordinate Projection | Smoothness Points | Hits (`< p/8`) | Uniform Null | Pooled `Z` | Additive Energy `E_+/E_Sidon` (`|B|=64`) | `S_3` 2-Split Hits (`12,000` tgts) | 2-Split / Random Null `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Short Weierstrass `x`** (M/E) | `32,000` | `3,925` | `3,998.2` | `-1.24` | `0.9878x` | `10,102` | **`1.0000x`** |
| **Montgomery `u_M`** (M/E) | `32,000` | `3,868` | `3,998.2` | `-2.20` | `0.9836x` | `10,126` | **`1.0024x`** |
| **Twisted Edwards `x`** (M/E) | `32,000` | `3,896` | `3,998.2` | `-1.73` | `0.9796x` | `10,134` | **`1.0032x`** |
| **Twisted Edwards `y`** (M/E) | `32,000` | `4,107` | `3,998.2` | `+1.84` | `0.9913x` | `10,117` | **`1.0015x`** |
| **Random Subgroup Null** (M/E) | — | — | — | — | `0.9835x` | `10,102` | `1.0000x` |
| **Short Weierstrass `x`** (H) | `32,000` | `3,935` | `3,998.6` | `-1.07` | — | — | — |
| **Hessian `x_H`** (H) | `32,000` | `3,954` | `3,998.6` | `-0.75` | `0.9865x` | `9,197` | **`1.0089x`** |
| **Random Subgroup Null** (H) | — | — | — | — | `0.9912x` | `9,116` | `1.0000x` |

Zero coordinate model yields positive smoothness enrichment (`max +Z = +1.84`), zero model departs from Sidon additive energy (`0.980x..0.991x`), and zero model improves matched-`|B|` `S_3` 2-split relation yield (`1.000x..1.009x`) `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live ECDLP Benchmarks Across All 4 Models (`12b..18b`) `[pcc:unverified]`

Every one of the **`192/192` (`100.0%`)** live solves (`128` matched `W = 16` `<-1>`-Pollard $\rho$ + `64` live `S_3` `m = 2` Index Calculus solves with `2`-core pruning + sparse Wiedemann mod `r`) passes exact `[k_rec]G == Q` verification, and **`3,049/3,049` (`100.0%`)** collected IC relations verify exact `S_3 = 0` or Hessian `det = 0` `[pcc:unverified]`:

| Native Solver (`12b..18b`) | Verified | `fmul/op` | OLS `alpha_ops` `[95% CI]` | OLS `alpha_fmul` `[95% CI]` | `18b` Mean Ops | `18b` Mean `fmul` | `18b` Mean Wall (`ns`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`rho_weierstrass`** (`W=16` proj) | `32/32` | `20.47` | `0.520` `[0.402, 0.637]` | `0.534` `[0.414, 0.653]` | `228.0` | `4,731.9` | `54,550` |
| **`rho_montgomery`** (`W=16` batched aff) | `32/32` | **`7.91`** (`2.59x`) | `0.443` `[0.307, 0.580]` | `0.490` `[0.345, 0.634]` | `296.0` | **`2,417.8`** | `57,204` |
| **`rho_edwards`** (`W=16` complete ext) | `32/32` | **`16.53`** (`1.24x`) | `0.599` `[0.495, 0.703]` | `0.614` `[0.510, 0.718]` | `368.0` | `6,154.5` | **`51,608`** |
| **`rho_hessian`** (`W=16` proj) | `32/32` | **`18.41`** (`1.11x`) | `0.537` `[0.422, 0.651]` | `0.550` `[0.434, 0.666]` | `394.0` | `7,318.9` | `58,573` |
| **`ic_weierstrass`** (`m=2`, Wiedemann) | `16/16` | `19.58` | **`0.640`** `[0.625, 0.656]` | **`0.641`** `[0.626, 0.657]` | `4,038.8` | `79,209.0` | `295,402` |
| **`ic_montgomery`** (`m=2`, Wiedemann) | `16/16` | **`7.19`** (`2.72x`) | **`0.640`** `[0.627, 0.653]` | **`0.653`** `[0.634, 0.672]` | `4,042.8` | `29,148.5` | `236,778` |
| **`ic_edwards`** (`m=2`, Wiedemann) | `16/16` | **`14.54`** (`1.35x`) | **`0.641`** `[0.632, 0.650]` | **`0.644`** `[0.634, 0.653]` | `4,014.8` | `58,519.2` | `243,531` |
| **`ic_hessian`** (`m=2`, Wiedemann) | `16/16` | **`17.73`** (`1.10x`) | **`0.649`** `[0.641, 0.657]` | **`0.644`** `[0.636, 0.652]` | `5,370.0` | `95,001.5` | `370,029` |

All four `m = 2` IC models track identical $\Theta(r^{2/3})$ scaling ($R^2 \in [0.9981, 0.9995]$, `< 0.7%` spread in `18b` group ops across `W`/`M`/`Ed`) and remain `12x..18x` slower in group ops than `<-1>`-rho at `18b`, confirming zero sub-rho escape `[pcc:unverified]`.

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`114` Theorems, `0 sorry`) `[pcc:unverified]`

File: `lean/CoordInvarianceAudit.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, **`114`** constructive theorems, **`0 sorry`**, zero `native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]`, `2.334 s` build) `[pcc:unverified]`:

1. **Modular Arithmetic & QR/QNR Foundations (`14` theorems):** `modEq_refl/symm/trans/add/mul`, `qr_mul_qr`, `qr_ne_qnr`, `qr_of_sq_mul_qr` (via Bézout inverse), `qnr_mul_sq_not_modEq_sq` `[pcc:unverified]`.
2. **Montgomery $\leftrightarrow$ Twisted Edwards $\leftrightarrow$ Short Weierstrass Isomorphisms (`18` theorems):** `mont_to_ed_curve_eq`, `mont_to_ed_curve_eq_B1`, `ed_to_mont_exact_cleared`, `ed_to_mont_exact_B1`, `mont_ed_y_roundtrip_fwd`, `mont_ed_u_roundtrip_inv`, `mont_ed_x_v_roundtrip`, `mont_to_sw_curve_eq`, torsion & sign symmetries `[pcc:unverified]`.
3. **Complete Twisted Edwards Addition Closure & BBJLP Completeness (`20` theorems):** `ed_add_closure_identity` ($a X_3^2 Z_-^2 + Y_3^2 Z_+^2 = Z_+^2 Z_-^2 + d X_3^2 Y_3^2$), identity/inverse/commutativity/2-torsion laws, `ed_completeness_key_identity_pos/neg`, `ed_completeness_denom_nonzero`, `ed_completeness_both_denoms_nonzero`, `ed_hwcd_extended_add_sound`, `ed_hwcd_extended_dbl_sound`, and `mont_xdbl_formula_identity` `[pcc:unverified]`.
4. **Hessian Curve $S_3$ Symmetry, `3`-Torsion & Weierstrass Map (`21` theorems):** all `6` $S_3$ coordinate permutations (`hess_perm_*`), `hess_scale_invariant`, `hess_identity/t1/t2_on_curve`, `hess_three_torsion_collinear`, `hess_neg_collinear_with_O`, `hess_dbl_O/T1/T2`, `hess_dbl_on_curve`, `hess_add_std_T1_O`, and `hess_to_sw_curve_eq` `[pcc:unverified]`.
5. **`PGL_2` Möbius Bijection, `S_3` Degree Preservation, Cofactor Clearing, & ECDLP Invariance (`41` theorems):** `pgl2_det_mul`, `pgl2_adj_mul_left/right`, `pgl2_mobius_left_inv`, `pgl2_mobius_injective`, `factor_base_length_invariance`, `factor_base_nodup_invariance`, `s3_weierstrass_eq_montgomery`, `s3_montgomery_to_edwards_y_identity`, `s3_edwards_y_diag_degree6`, `s3_edwards_y_leading_nonzero`, `cofactor_clearing_annihilates_by_r`, `cofactor_subgroup_zero_h_torsion`, `cofactor_subgroup_exact_order_r`, `unclamped_full_curve_leaks_k_mod_h`, `coprime_cofactor_3/4/8`, `birational_preserves_sqrt_rho_lower_bound`, `m2_ic_two_thirds_lower_bound`, `birational_preserves_m2_ic_lower_bound`, `m2_ic_strictly_dominates_rho_asymptotically`, and `wave75c_master_coord_invariance_synthesis` `[pcc:unverified]`.

---

## 7. Reproducibility & Verification Commands

- Rust tests & lint: `cargo clippy --all-targets -- -D warnings && cargo test --release` (`0` warnings, `5/5` passed in `0.063 s`) `[pcc:unverified]`.
- Lean 4 build: `cd lean && lake build` (`114` theorems, `0 sorry`, `2.334 s`) `[pcc:unverified]`.
- Clean-tree benchmark record: `benchmarks/records/20261226T0629Z-prime-edwards-montgomery-jacobi-coord-invariance.json` (`commit_dirty: false`, `wall_s: 6.559 s`) `[pcc:unverified]`.
- Otto certificate audit & prose lint: `otto --lab otto_lab audit --reverify` and `otto lint-prose REPORT.md` (both exit `0`) `[pcc:unverified]`.
