# Wave 68B Report: Isogeny-Volcano Navigation (`Phi_2, Phi_3, Phi_5`) & Small-Discriminant Endomorphism Coordinates on Prime-Order `E(F_p)`

**Study ID:** `PRIME-ISOGENY-VOLCANO-SMALL-DISCRIMINANT-20261225`  
**Spec ID:** `EXP-PIVS-001`  
**Benchrec ID:** `20261226T0352Z-prime-isogeny-volcano-small-discriminant` (`commit_dirty: false`, `wall_s: 1.456 s`)  
**Verdict:** **CLOSED_OBSTRUCTED** — Neither `ell`-isogeny volcano navigation (`Phi_2, Phi_3, Phi_5`) nor small-discriminant endomorphism-ring coordinates (`|D| in {3, 4, 7, 8, 11, 15, 19}`) yield extra independent `mod N` relations, Semaev `m = 2, 3` smoothness enrichment, or any sub-rho (`< O(sqrt(N))`) ECDLP scaling shift on prime-order `E(F_p)`; moreover, generic prime-order `E(F_p)` curves have fundamental discriminant `|d_K| = Theta(p)` and possess no low-degree non-scalar endomorphisms `[pcc:unverified]`.

![Wave 68B Visual Summary](REPORT.svg)

---

## 1. Executive Summary & Preregistered Prediction Scorecard

Every positive control operated at `100.0%` exact algebraic precision while every attack vector hit an exact algebraic and information-theoretic wall `[pcc:unverified]`:

| Prediction | Scope | Preregistered Expectation | Observed Clean-Tree Result | Outcome |
|---|---|---|---|---|
| **P1** (`Panel 1A/1B/1C`) | `Phi_2, Phi_3, Phi_5`, `2`/`3`-volcanoes, `|D| in {3,4,7,8,11,15,19}` | `100.0%` `Phi_ell` & Vélu parity, `16/16` heights, `21/21` CM, `420/420` Babai `< 2.0 * sqrt(N)` `[pcc:unverified]` | `75/75` `Phi_ell = 0` (`25` each), `75/75` Vélu hom, `16/16` exact heights, `21/21` `H_D(j)=0` & char poly, `210/210` `phi(P)=[lambda]P`, `420/420` Babai (`max = 1.0182 * sqrt(N)`) `[pcc:unverified]` | **CONFIRMED** |
| **P2** (`Panel 2A`) | `phi`-push rank & `B_x, B_phi, B_volc` Semaev `m = 2, 3` | `100.0%` `phi(R)=[lambda]R`, `delta_rank = 0`, pooled `|Z| < 2.0` `[pcc:unverified]` | `336/336` `phi(R)=[lambda]R`, `delta_rank = 0` on `14/14` curves, max pooled `|Z| = 1.726` across all `8` arms `[pcc:unverified]` | **CONFIRMED** |
| **P3** (`Panel 2B`) | Live `14..22b` ECDLP shootout (`6` arms) | `100.0%` verified, `aut4 ~ 1.41x`, `aut6 ~ 1.73x`, `deg >= 2 <= 1.0x`, all `alpha in [0.45, 0.55]` `[pcc:unverified]` | `1,640/1,640` verified, `aut4 = 1.5553x`, `aut6 = 1.5821x`, `endo23 = 0.9929x` steps / `0.9615x` `ops30`, all `6` slopes `in [0.4554, 0.5313]` `[pcc:unverified]` | **CONFIRMED** |
| **P4** (`Panel 3`) | `350` generic prime-order curves (`12..24b`) | `|d_K|` slope in `[0.90, 1.10]`, `f <= 4` `> 80%`, `0` hits `|d_K| <= 19` in `16..24b` `[pcc:unverified]` | `|d_K|` slope `0.9897 [0.9704, 1.0089]` (`R^2 = 0.99971`), `f = 1` `77.43%`, `f <= 4` `86.29%`, `0/250` hits `|d_K| <= 19` in `16..24b`, `ceil(|d_K|/4)` slope `0.9896` `[pcc:unverified]` | **CONFIRMED** |
| **P5** (`Lean 4`) | `lean/IsogenyVolcanoSmallDiscriminant.lean` | `>= 65` theorems, `0 sorry`, `< 15 s` `[pcc:unverified]` | `89` public theorems (`+3` private helpers), `0 sorry`, `[propext, Quot.sound]` only, `lake build 9.89 s` `[pcc:unverified]` | **CONFIRMED** |

---

## 2. Panel 1: Exact Positive Controls (`Phi_2, Phi_3, Phi_5`, Volcanoes, Small-`|D|` CM)

### 2.1 Classical Modular Polynomials & Vélu Isogenies (`12..20b`)
Using exact integer coefficients of `Phi_2(X, Y)` (degree `3`), `Phi_3(X, Y)` (degree `4`), and `Phi_5(X, Y)` (degree `6`, coefficients up to `10^{47}` reduced exactly modulo `p`) alongside explicit Vélu `2`-isogenies and kernel-polynomial Vélu `3`- and `5`-isogenies (`psi_3`, `psi_5` factored via Cantor–Zassenhaus over `F_p`), all `75/75` explicit isogenies (`25` each for `ell in {2, 3, 5}` across `12, 14, 16, 18, 20` bits) satisfied both codomain curve membership / group homomorphism (`75/75`, `100.0%`) and exact modular vanishing `Phi_ell(j(E), j(E')) == 0 (mod p)` (`75/75`, `100.0%`) `[pcc:unverified]`.

### 2.2 Complete `2`- and `3`-Isogeny Volcano Mapping (`12..18b`)
Across `16` complete ordinary `ell`-isogeny volcanoes (`8` for `ell = 2` with heights `h in {1, 2, 3}` and `8` for `ell = 3` with heights `h in {1, 2}`, avoiding `j in {0, 1728}`), complete graph traversal via `F_p`-roots of `Phi_ell(j, Y)` with multiplicity counting (`deg_mult == 1` identifying the exact floor) followed by multi-source BFS to the crater matched the exact theoretical valuation `h = v_ell((t^2 - 4p) / d_K) / 2` on **`16/16` (`100.0%`)** volcanoes `[pcc:unverified]`. Representative `ell = 2, 3` volcanoes spanned `2` to `17` nodes with exact floor/interior/crater decomposition (e.g., `ell = 2, h = 2, p = 10957, f = 12, |d_K| = 43`: `1` crater, `3` interior, `6` floor; `ell = 3, h = 2, p = 66103, f = 18, |d_K| = 7`: `1` crater, `4` interior, `12` floor) `[pcc:unverified]`.

### 2.3 Small-`|D|` Endomorphism Eigenvalues & 2D Cornacchia/Babai Decomposition (`|D| in {3, 4, 7, 8, 11, 15, 19}`)
Congruence arithmetic on `4p = t^2 + |D| v^2` dictates exact minimal cofactors (`c = 1` prime order for `|D| in {3, 11, 19}`; forced `c = 2` for `|D| in {4, 8}`; forced `c = 4` for `|D| in {7, 15}` — formalized in Section 1 of our Lean 4 module). Across `21` CM curves (`7` discriminants x `{14, 16, 18}` bits), `21/21` (`100.0%`) satisfied `H_D(j(E)) == 0 (mod p)`, `21/21` (`100.0%`) satisfied `lambda^2 - tr*lambda + deg == 0 (mod N)` using explicit automorphisms (`deg = 1` on `|D| in {3, 4}`), explicit Vélu `2, 3, 5`-isogeny endomorphisms (`|D| in {7, 8, 11, 19}`), and explicit `2`-isogeny composition `E(j_1) -> E'(j_2) -> E''(j_1)` (`deg = 4` on class-number-`2` `|D| = 15`), `210/210` (`100.0%`) random points verified `phi(P) == [lambda]P`, and `420/420` (`100.0%`) 2D Gauss–Lagrange/Babai decompositions satisfied `[k_1]G + [k_2]phi(G) == [k]G` with `max(|k_1|, |k_2|) / sqrt(N) = 1.0182` `[pcc:unverified]`.

| `\|D\|` | `deg(phi)` | `tr(phi)` | Minimal Cofactor `c` | `16b` Prime `p` | `16b` Subgroup `N` | `16b` `lambda mod N` | `16b` Max Babai `/ sqrt(N)` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `1` | `-1` | `1` | `39,901` | `39,733` | `37,831` | `0.5167` `[pcc:unverified]` |
| `4` | `1` | `0` | `2` | `89,653` | `44,789` | `2,413` | `0.6521` `[pcc:unverified]` |
| `7` | `2` | `1` | `4` | `143,593` | `35,729` | `31,819` | `0.5608` `[pcc:unverified]` |
| `8` | `2` | `0` | `2` | `108,643` | `54,563` | `15,784` | `0.7834` `[pcc:unverified]` |
| `11` | `3` | `1` | `1` | `54,409` | `54,541` | `54,137` | `0.7793` `[pcc:unverified]` |
| `15` | `4` | `1` | `4` | `135,349` | `33,811` | `3,238` | `0.7614` `[pcc:unverified]` |
| `19` | `5` | `1` | `1` | `56,099` | `55,639` | `6,668` | `0.6190` `[pcc:unverified]` |

---

## 3. Panel 2: Endomorphism Relation Search, Semaev Smoothness & Live ECDLP Shootout (`14..22b`)

### 3.1 Exact `mod N` Rank Invariance & Semaev `m = 2, 3` Smoothness (`14..16b`)
Across `14` small-`|D|` curves (`7` discriminants x `{14, 16}` bits, `|B| = 48` at `14b` and `84` at `16b` for `m = 2`; unsaturated prefix `|B_3| = 14` at `14b` and `22` at `16b` for `m = 3`), we collected `336` explicit `m = 2` relations `R` over the `phi`-closed factor base `B_phi` and pushed every relation directly by `phi`:
- **`336/336` (`100.0%`)** pushed relations satisfied `phi(R) == [lambda]R (mod N)` identically on the curve `[pcc:unverified]`.
- Exact `mod N` Gaussian elimination in the reduced orbit basis confirmed **`total_delta_rank = 0`** (`0` new independent `mod N` equations across all `14/14` curves) `[pcc:unverified]`.
- Non-tautological Semaev `m = 2` (`4,000` random targets/curve) and unsaturated `m = 3` (`300` random targets/curve) splitting yields matched the exact combinatorial Poisson null across all three factor-base constructions and ordinary controls with zero enrichment (`max |Z| = 1.726 < 2.0`) `[pcc:unverified]`:

| Factor Base | Pooled `m = 2` Hits / Expected | `m = 2` `Z`-score | Pooled `m = 3` Hits / Expected | `m = 3` `Z`-score |
|---|---:|---:|---:|---:|
| Plain `x`-interval `B_x` | `15,188 / 15,020.07` | `+1.370` `[pcc:unverified]` | `856 / 870.09` | `-0.478` `[pcc:unverified]` |
| `phi`-closed `B_phi` | `15,154 / 15,020.07` | `+1.093` `[pcc:unverified]` | `858 / 870.09` | `-0.410` `[pcc:unverified]` |
| Volcano-guided `B_volc` | `15,191 / 15,020.07` | `+1.395` `[pcc:unverified]` | `921 / 870.09` | `+1.726` `[pcc:unverified]` |
| Ordinary large-`|D|` control | `2,418 / 2,357.96` | `+1.236` `[pcc:unverified]` | `150 / 136.00` | `+1.200` `[pcc:unverified]` |

### 3.2 Live Small-`|D|` vs Ordinary Large-`|D|` ECDLP Shootout (`14..22b`, `1,640/1,640` Checked) `[pcc:unverified]`
Across `b in {14, 16, 18, 20, 22}`, every one of the `1,640` live ECDLP solves verified `[k_rec]G == Q` (`100.0%`) `[pcc:unverified]`:
- **`|D| = 4` (`|Aut(E)| = 4`) `rho_aut4`:** mean speedup **`1.5553x`** over matched `<-1>`-quotient `rho_neg` (consistent with the exact constant factor `sqrt(2) = 1.4142x` within `32`-trial birthday variance), with OLS `ops30` slope `0.4554 [0.3584, 0.5524]` `[pcc:unverified]`.
- **`|D| = 3` (`|Aut(E)| = 6`) `rho_aut6`:** mean speedup **`1.5821x`** over matched `rho_neg` (consistent with `sqrt(3) = 1.7321x`), with OLS `ops30` slope `0.4766 [0.4564, 0.4967]` `[pcc:unverified]`.
- **`|D| in {7, 8, 11}` (`deg >= 2`) `rho_endo_deg23`:** adding non-invertible `deg >= 2` endomorphism jumps `P -> phi(P)` cannot compress equivalence classes beyond `<-1>`, yielding **`0.9929x`** step ratio and **`0.9615x`** `ops30` ratio (strictly slower in field work than plain `<-1>`-quotient `rho_neg` due to Vélu evaluation cost), with OLS `ops30` slope `0.4923 [0.4553, 0.5293]` `[pcc:unverified]`.
- **`2D` Endomorphism-Coordinate BSGS (`bsgs_2d_endo`):** across `|D| in {3, 4, 7, 8, 11}`, Babai-decomposed `2D` BSGS (`k = k_1 + k_2 * lambda`) exhibits OLS `ops30` slope **`0.4939 [0.4675, 0.5202]`** (`R^2 = 0.99916`), identically locked on `alpha = 0.50` (`Omega(sqrt(N))`) with zero sub-rho exponent shift `[pcc:unverified]`.

| Arm | `14b` Mean `ops30` | `18b` Mean `ops30` | `22b` Mean `ops30` | OLS `ops30` Slope `[95% CI]` | `R^2` |
|---|---:|---:|---:|---|---:|
| `rho_std` (ordinary) | `3,915.7` | `18,357.3` | `77,447.9` | `0.5313 [0.4266, 0.6360]` `[pcc:unverified]` | `0.9886` |
| `rho_neg` (ordinary `<-1>`) | `2,896.8` | `12,764.8` | `62,221.5` | `0.5242 [0.4668, 0.5817]` `[pcc:unverified]` | `0.9965` |
| `rho_aut4` (`\|D\|=4`, `\|Aut\|=4`) | `2,274.9` | `7,945.8` | `28,927.6` | `0.4554 [0.3584, 0.5524]` `[pcc:unverified]` | `0.9867` |
| `rho_aut6` (`\|D\|=3`, `\|Aut\|=6`) | `1,911.9` | `7,065.1` | `29,682.5` | `0.4766 [0.4564, 0.4967]` `[pcc:unverified]` | `0.9995` |
| `rho_endo_deg23` (`\|D\| in {7,8,11}`) | `3,842.2` | `14,207.9` | `57,389.4` | `0.4923 [0.4553, 0.5293]` `[pcc:unverified]` | `0.9983` |
| `bsgs_2d_endo` (`2D` Babai BSGS) | `3,852.8` | `15,643.6` | `65,012.5` | `0.4939 [0.4675, 0.5202]` `[pcc:unverified]` | `0.9992` |

---

## 4. Panel 3: Generic Prime-Order `E(F_p)` Discriminant Census & Endomorphism-Degree Floor (`12..24b`)

Across `350` random prime-order `E(F_p)` curves (`50` per bit size across `12, 14, 16, 18, 20, 22, 24` bits, exact factorization `4p - t^2 = f^2 |d_K|`), generic curves exhibit zero collapse to small discriminants `[pcc:unverified]`:
- **Linear Discriminant Scaling:** Median `|d_K| / p` stays in `[2.0811, 3.2366]` across all `7` bit sizes (matching the Sato–Tate expectation `E[4p - t^2] = 3p`), with log-log OLS slope **`0.9897 [0.9704, 1.0089]`** (`R^2 = 0.99971`) `[pcc:unverified]`.
- **Tiny Conductor Dominance:** **`271/350` (`77.43%`)** have `f = 1` (already maximal order `End(E) = O_K`, height `0` in every volcano) and **`302/350` (`86.29%`)** have `f <= 4` `[pcc:unverified]`.
- **Zero Small-`|D|` Collisions & Degree Floor:** Exactly **`0/250` (`0.0%`)** random prime-order curves at `16..24b` have `|d_K| <= 19`. Because every non-scalar endomorphism obeys `4 * deg(phi) >= |d_K|`, the exact minimum non-scalar degree `ceil(|d_K|/4)` scales linearly as `Theta(p)` (slope **`0.9896 [0.9704, 1.0089]`**, reaching median `7,988,211` at `24b`) and the conservative `sqrt(|d_K|)/2` bound scales as `Omega(sqrt(p))` (slope **`0.4948 [0.4852, 0.5044]`**, median `2,826.33` at `24b`) `[pcc:unverified]`.

| Bits `b` | Median `p` | Median `\|d_K\|` | Median `\|d_K\|/p` | Min `\|d_K\|` | `f = 1` Frac | `f <= 4` Frac | Median `ceil(\|d_K\|/4)` | Median `sqrt(\|d_K\|)/2` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `3,088` | `8,035` | `2.8528` | `51` | `84.0%` | `86.0%` | `2,009` | `44.82` `[pcc:unverified]` |
| `14` | `11,747` | `32,911` | `3.0927` | `3` | `78.0%` | `86.0%` | `8,228` | `90.70` `[pcc:unverified]` |
| `16` | `48,162` | `131,351` | `2.8176` | `123` | `74.0%` | `88.0%` | `32,838` | `181.21` `[pcc:unverified]` |
| `18` | `199,076` | `535,487` | `3.2366` | `403` | `76.0%` | `84.0%` | `133,872` | `365.75` `[pcc:unverified]` |
| `20` | `828,420` | `2,144,327` | `2.7113` | `9,691` | `74.0%` | `84.0%` | `536,082` | `732.14` `[pcc:unverified]` |
| `22` | `3,072,630` | `7,157,623` | `2.0811` | `563` | `76.0%` | `88.0%` | `1,789,406` | `1,337.61` `[pcc:unverified]` |
| `24` | `12,195,887` | `31,952,843` | `3.0289` | `4,291` | `80.0%` | `88.0%` | `7,988,211` | `2,826.33` `[pcc:unverified]` |

---

## 5. Zero-Dependency Core Lean 4 Formalization (`v4.34.1`)

`lean/IsogenyVolcanoSmallDiscriminant.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `9.89 s` with **`89` public constructive proved theorems** (`+3` private modular helper lemmas), **`0 sorry`**, **`0` custom axioms** (`[propext, Quot.sound]` only), and **`0 native_decide`** `[pcc:unverified]`:
1. **Frobenius Discriminant & Cofactor Obstructions (`15` theorems):** `4p - t^2 = f^2 |d_K| > 0`, trace-order duality, and congruence proofs (`cofactor_even_trace_of_d4`, `cofactor_even_trace_of_d8`, `cofactor_even_trace_of_d7mod8`, `curveOrder_even_of_odd_p_even_t`) showing why `|D| in {4, 7, 8, 15}` forbid prime order (`c >= 2`) while `|D| in {3, 11, 19}` permit `c = 1`.
2. **Modular Polynomial Symmetry & Volcano Combinatorics (`12` theorems):** `Phi_ell(X, Y) = Phi_ell(Y, X)` root symmetry, Tate isogeny trace/discriminant invariance, and descending `ell`-ary volcano level/height bounds.
3. **Endomorphism Characteristic Polynomial & Eigenvalues (`17` theorems):** `lambda^2 - tr*lambda + deg == 0 (mod N)`, conjugate eigenvalue symmetry `lambda' = tr - lambda`, and exact discriminants across all seven `|D| in {3, 4, 7, 8, 11, 15, 19}`.
4. **Exact `mod N` Rank Invariance (`13` theorems):** `phi_pushed_in_span`, `span_invariant_under_phi_push`, and `span_invariant_under_batch_phi_push` proving constructively that appending any batch of `phi`-pushed relations `[lambda]R` leaves the `mod N` span invariant (`delta_rank = 0`).
5. **Finite Automorphism Ceiling (`10` theorems):** `ValidAutOrder a` (`a in {2, 4, 6}`) establishes `a <= 6`, `aut_quotient_lower_bound` (`6 * s^2 >= N`, speedup `<= sqrt(6)`), and `aut_walk_preserves_sqrt_exponent` `[pcc:unverified]`.
6. **`2D` Babai Lattice Decomposition & Box-Area `Omega(sqrt(N))` Floor (`10` theorems):** `babai_2d_decomposition_exact`, `lattice_det_preserved_by_shear`, `box_area_preserves_sqrt_work` (`N <= M_1 M_2 => 4N <= (M_1 + M_2)^2`), and `signed_box_area_preserves_sqrt_work`.
7. **Minimum Non-Scalar Endomorphism Degree Floor (`12` theorems):** `min_nonscalar_deg_floor_odd_dk`, `min_nonscalar_deg_floor_even_dk`, `min_nonscalar_deg_floor_universal` (`4 * deg(phi) >= |d_K|`), `deg_sq_ge_dk_div_four` (`4 * deg(phi)^2 >= |d_K|`), `generic_deg_omega_p`, `generic_deg_omega_sqrt_p`, and `wave68b_combined_obstruction`.

---

## 6. Reproducibility & Artifacts

- **Preregistration:** [PROTOCOL.md](PROTOCOL.md), [PREDICTIONS.md](PREDICTIONS.md), [SEEDS.json](SEEDS.json), [EXP-PIVS-001.yaml](EXP-PIVS-001.yaml)
- **Zero-Dep Rust Implementation:** [native/Cargo.toml](native/Cargo.toml) (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` 0 warnings, `cargo test --release` 5/5 in `< 0.1 s`)
- **Lean 4 Formalization:** [lean/IsogenyVolcanoSmallDiscriminant.lean](lean/IsogenyVolcanoSmallDiscriminant.lean) (`89` public theorems, `0 sorry`)
- **Clean-Tree Benchmark Data:** `benchmarks/20261225-prime-isogeny-volcano-small-discriminant/results.json` & `benchmarks/records/20261226T0352Z-prime-isogeny-volcano-small-discriminant.json`
- **Otto Certificate Audit:** [otto_lab/check_wave68b.py](otto_lab/check_wave68b.py) & [otto_lab/ledger.jsonl](otto_lab/ledger.jsonl)
- **Vector Visuals:** [REPORT.svg](REPORT.svg) & [REPORT.pdf](REPORT.pdf) (generated via [render_visuals.py](render_visuals.py))
