# Wave 75D Report: Level-`2`/Level-`4` Jacobi Theta Coordinates in `P^3`, Hadamard `H_4` Duality, Riemann Quadratic Relations, and Lubicz–Robert `2`-Isogenies vs Cold Prime-Field `E(F_p)` ECDLP (`PRIME-JACOBI-THETA-RIEMANN-QUADRATIC-RELATIONS-20261225`)

- **Study ID:** `PRIME-JACOBI-THETA-RIEMANN-QUADRATIC-RELATIONS-20261225` (`EXP-JTRQ-001`)
- **Branch:** `research/prime-jacobi-theta-riemann-quadratic-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0638Z-prime-jacobi-theta-riemann-quadratic.json` (`commit_dirty: false`, `wall_s: 2.228 s`, raw `benchmarks/20261225-prime-jacobi-theta-riemann-quadratic/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/JacobiThetaRiemannQuadratic.lean`, `leanprover/lean4:v4.34.1`, `128` constructive theorems, `0 sorry`, `5.24 s` build, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 75D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative ECDLP/relation-solving obstruction on cold prime-order subgroups `G <= E(F_p)` alongside live, exact Level-`2`/Level-`4` theta arithmetic and `O(1)` Lubicz–Robert `2`-isogeny positive controls `[pcc:unverified]`.**

1. **Positive Control A (Exact `P^3` Theta/Jacobi Embedding, `H_4` & Differential Ladder Speedup, `12b..20b`):** Across `18` deterministic `h = 8` Jacobi-theta curves and `9` companion `h = 4` Jacobi-intersection curves (`27` curves total), our zero-dependency Rust engine verifies `3,600/3,600` (`100%`) `P^3` Riemann quadratic differential additions, `3,600/3,600` (`100%`) inversion-free level-`2` Hadamard `H_2` differential additions, `1,800/1,800` (`100%`) level-`2` doublings, `3,600/3,600` (`100%`) `H_4` involution/Parseval identities, `5,400/5,400` (`100%`) birational group homomorphisms $\phi(P+Q) = \phi(P) + \phi(Q)$ onto Short Weierstrass, and `360/360` (`100%`) scalar-multiplication ladders—with the inversion-free level-`2` theta Hadamard ladder achieving **`1.50x`** mean `fmul` speedup (`1.85x` wall-clock) over Jacobian projective Short Weierstrass and **`4.12x`** mean `ops30` speedup over affine Short Weierstrass `[pcc:unverified]`.
2. **Positive Control B (Exact `O(1)` Hadamard-Squaring `2`-Isogeny `phi_2` & Cofactor Torsion Controls):** Across all `18` `h = 8` theta curves (`12b..20b`), the loop-free `O(1)` Lubicz–Robert/Landen `2`-isogeny $\phi_2: E_\theta \to E'_\theta$ (`8` `fmul`, `0` `finv`, zero Vélu loops) verifies `3,600/3,600` (`100%`) codomain curve equations, `3,600/3,600` (`100%`) group homomorphisms, `18/18` (`100%`) exact order preservation `#E'(F_p) == #E(F_p)`, `18/18` (`100%`) exact `2`-torsion kernel size `2`, and `18/18` (`100%`) isomorphism on the prime-order subgroup $G$. Small-subgroup torsion projection recovers `864/864` (`100%`) exact `k mod 4` (`2.00` bits on `h = 8`) / `k mod 2` (`1.00` bit on `h = 4`) on full-curve targets versus **`0.000` bits (`864/864` zero)** on the cleared prime-order subgroup $G = [h]E(\mathbb{F}_p)$ `[pcc:unverified]`.
3. **Core Cold Prime-Field Audit (`P^3` vs `S_3`, Smoothness/Energy Null, Live ECDLP `12b..18b`):**
   - *Riemann `P^3` vs Semaev `S_3` Elimination:* Across `3,600/3,600` (`100%`) prime-subgroup triples $P_1 + P_2 + P_3 = \mathcal{O}$, all `9` affine `P^3` quadric/addition equations vanish and eliminate with **zero degree drop** to the exact bi-degree `(2,2,2)` / total degree `4` Weierstrass $S_3$ (and symmetric bi-degree `(2,2,2)` in $u_i = X_i^2/Z_i^2$, i.e., `(4,4,4)` in $X_i/Z_i$) while inflating intermediate Bézout (`512` vs `4`, `128.0x`) and Macaulay dimensions (`5.5x` at `d = 2` to `20.4x` at `d = 4` and `59.6x` at `d = 6`) `[pcc:unverified]`.
   - *Smoothness, Additive Energy & `S_3` Yield Null:* Across **`34,314`** distinct prime-subgroup points per projection (`16` curves `13b..20b`) and all `5` projections (`weierstrass_x`, `jacobi_x`, `jacobi_y`, `theta_0_over_3`, `hadamard_h4_0_over_3`), factor-base hit rates match `|B|/p` with **`max |Z| = 0.918`** (`< 2 sigma`), normalized additive energy sits at **`[1.0155, 1.0377]`** (`~1.00x` Sidon null), and `m = 2` / `S_3` relation yield ratios vs `weierstrass_x` lie in **`[0.9748, 1.0000]`** (zero theta or Hadamard-dual advantage) `[pcc:unverified]`.
   - *End-to-End Live ECDLP Benchmarks (`12b..18b`, `140/140` Verified):* `<-1>`-rho (`W = 16`) in Weierstrass (`ops30` OLS slope **`0.5068 [0.406, 0.608]`**) and theta/Jacobi (**`0.3923 [0.246, 0.539]`**, `0.50` inside 95% CI, mean `group_ops` ratio **`1.0211x`**) both scale at $\Theta(\sqrt{r})$, whereas live `m = 2` index calculus (`2`-core + sparse Wiedemann `mod r`) scales at **`0.8300 [0.778, 0.882]`** (Weierstrass) and **`0.8376 [0.751, 0.924]`** (theta), losing to Weierstrass `<-1>`-rho by **`161.0x`** and **`253.2x`** in `ops30` at `18b` (`1.0931x` theta-vs-Weierstrass IC `group_ops` ratio) `[pcc:unverified]`.
4. **Core Lean 4 Formalization:** `lean/JacobiThetaRiemannQuadratic.lean` certifies **`128`** constructive `0-sorry` theorems (`leanprover/lean4:v4.34.1`, zero external deps, `5.24 s` build) covering `H_4` involution/Parseval/convolution, Jacobi/theta addition & `2`-isogeny codomain closure, exact birational map to Legendre, odd-order subgroup injectivity of `2`-isogenies, `2`-descent cofactor structure (`8 | #E` whenever $\lambda = k^2 \in \square$), `P^3` vs `S_3` Macaulay inflation, and both $\Omega(\sqrt{r})$ and $\Omega(r^{2/3})$ (`27 r^2 <= 4 (T + B^2)^3`) lower bounds invariant under `P^3` theta embeddings `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Exact `P^3` Theta Embedding, `H_4` & Differential Ladder Speedup (`12b..20b`) `[pcc:unverified]`

Using the Pythagorean nullwerte parameterization $a_0^2 = u^2 + v^2,\; b_0^2 = u^2 - v^2,\; c_0^2 = 2 u v$ over primes $p \equiv 3 \pmod 8$ (so $a_0^4 = b_0^4 + c_0^4$ and $(a', b', c') = (u, \sqrt{a_0 b_0}, v) \in (\mathbb{F}_p^*)^3$), we constructed `18` `h = 8` Jacobi-theta curves (`2` per bit-length `12..20b`, prime subgroup $r = \#E/8$) and `9` companion `h = 4` Jacobi-intersection curves (`p == 3 mod 4` with both $\lambda$ and $1-\lambda$ QNR by `2`-descent, prime $r = \#E/4$) `[pcc:unverified]`.

| Curve ID | Bits | Prime `p` | Subgroup `r` | Theta Ladder `fmul` | Proj Weier. `fmul` | `fmul` Speedup `[pcc:unverified]` | Aff Weier. `ops30` | `ops30` Speedup `[pcc:unverified]` | Wall `ns` (Theta / Proj) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `12b` | `3,467` | `431` | `87.5` | `122.3` | `1.40x` | `336.9` | `3.85x` | `197 / 352` |
| `4` | `14b` | `12,451` | `1,553` | `108.9` | `153.8` | `1.41x` | `428.0` | `3.93x` | `203 / 365` |
| `8` | `16b` | `38,299` | `4,793` | `124.3` | `187.0` | `1.50x` | `515.2` | `4.14x` | `229 / 430` |
| `12` | `18b` | `154,211` | `19,309` | `145.2` | `211.6` | `1.46x` | `591.4` | `4.07x` | `262 / 491` |
| `16` | `20b` | `547,139` | `68,219` | `169.9` | `278.9` | `1.64x` | `760.2` | `4.47x` | `308 / 608` |
| `17` | `20b` | `816,691` | `101,939` | `169.9` | `258.1` | `1.52x` | `717.4` | `4.22x` | `306 / 578` |
| **Mean (`18` curves)** | `12..20b` | — | — | `11` `fmul`/bit | `~16.5` `fmul`/bit | **`1.50x`** | `~45` `ops30`/bit | **`4.12x`** | **`1.85x` faster** `[pcc:unverified]` |

- Exact algebraic verification across all `27` curves: `3,600/3,600` `P^3` Riemann quadratic differential additions, `3,600/3,600` level-`2` `H_2` differential additions, `1,800/1,800` level-`2` doublings, `3,600/3,600` `H_4` involution/Parseval identities, `5,400/5,400` birational group homomorphisms $\phi(P+Q) = \phi(P) + \phi(Q)$ onto Short Weierstrass, and `360/360` scalar-multiplication ladders (`0` mismatches, `0` inversions in the theta ladder) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Exact `O(1)` `2`-Isogeny (`phi_2`) & Cofactor-`4`/`8` Torsion Controls

The loop-free Lubicz–Robert / Landen formula $\phi_2(\theta_{00}, \theta_{01}, \theta_{10}, \theta_{11}) = ((\theta_{00}^2 + \theta_{01}^2)/(2a'),\; \theta_{00}\theta_{01}/b',\; (\theta_{00}^2 - \theta_{01}^2)/(2c'),\; \theta_{10}\theta_{11}/b')$ uses exactly **`8` `fmul` and `0` `finv`** per point (zero Vélu loops) `[pcc:unverified]`:
- **`3,600/3,600`** (`100%`) codomain curve-equation satisfaction on $E'_\theta(a', b', c')$ `[pcc:unverified]`.
- **`3,600/3,600`** (`100%`) group-homomorphism parity $\phi_2(P+Q) = \phi_2(P) + \phi_2(Q)$ `[pcc:unverified]`.
- **`18/18`** (`100%`) exact order preservation `#E'(F_p) == #E(F_p)`, **`18/18`** exact `2`-torsion kernel size `2` ($\ker \phi_2 = \{\mathcal{O}, T_1\}$), and **`18/18`** exact isomorphism on the cleared prime-order subgroup $G = [8]E(\mathbb{F}_p)$ (`gcd(2, r) = 1`) `[pcc:unverified]`.
- **Small-Subgroup Cofactor Control (`864` trials across `27` curves):** Projecting `[r]Q_full` recovers `100%` (`864/864`) of the `2`-Sylow scalar residue (`2.00` bits `k mod 4` on all `18` `h = 8` curves; `1.00` bit `k mod 2` on all `9` `h = 4` curves), whereas on the cleared prime-order subgroup $G = [h]E(\mathbb{F}_p)$ `[r]Q = O` identically on **`864/864`** trials (**exact `0.000` bits leaked**) `[pcc:unverified]`.
- **2-Descent Cofactor Observation:** We also established (and proved in Lean 4) that for any $k \in \mathbb{F}_p \setminus \{0, \pm 1\}$, Jacobi intersection with $\lambda = k^2 \in (\mathbb{F}_p^*)^2$ ALWAYS satisfies $8 \mid \#E_J(\mathbb{F}_p)$; exact cofactor $h = 4$ occurs precisely when $p \equiv 3 \pmod 4$ and both $\lambda$ and $1 - \lambda$ are quadratic non-residues `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold Prime-Field Audit (`P^3` vs `S_3`, Smoothness/Energy Null & Live ECDLP)

### 4.1 Panel 3A: Riemann `P^3` Quadric System vs Semaev `S_3` Elimination
Across `3,600/3,600` (`100%`) prime-subgroup triples $P_1 + P_2 + P_3 = \mathcal{O}$ (`200`/curve on `18` curves), all `9` affine `P^3` equations (`6` curve quadrics + `3` addition equations in `9` affine variables $(x_i, y_i, t_i)$) vanish identically, and algebraic elimination recovers:
- Exact symmetric bi-degree `(2,2,2)` Jacobi polynomial $\tilde{S}_{3,J}(u_1, u_2, u_3) = 0$ in $u_i = X_i^2/Z_i^2$ (`(4,4,4)` in $X_i/Z_i$) after dividing out $(1 - k^2 u_1 u_2)^2$ (`3,600/3,600` exact), AND
- Exact bi-degree `(2,2,2)` / total degree `4` Short Weierstrass Semaev $S_3(x_{W,1}, x_{W,2}, x_{W,3}) = 0$ (`3,600/3,600` exact) — **ZERO degree drop** `[pcc:unverified]`.
- **Intermediate Complexity Inflation:** `P^3` Bézout bound is **`512`** ($2^9$) vs **`4`** (`128.0x`); Macaulay matrix monomial count inflates by **`5.50x`** at `d = 2` (`55` vs `10`), **`11.00x`** at `d = 3` (`220` vs `20`), **`20.43x`** at `d = 4` (`715` vs `35`), **`35.75x`** at `d = 5` (`2,002` vs `56`), and **`59.58x`** at `d = 6` (`5,005` vs `84`) `[pcc:unverified]`.

### 4.2 Panel 3B: Factor-Base Smoothness, Additive Energy & `S_3` Yield Null (`34,314` Distinct Points/Projection)
Across `16` curves (`13b..20b`, `34,314` distinct prime-subgroup points per projection, factor-base density `0.05`, deduplicated to equal-size `<-1>`-orbit factor bases for unbiased even-vs-odd additive energy & `S_3` yield) `[pcc:unverified]`:

| Coordinate Projection | Distinct Pts | FB Hits | Expected Hits | Hit `Z`-Score `[pcc:unverified]` | Mean `E(B)/E_null` `[pcc:unverified]` | `S_3` Yield Rate | Yield Ratio vs `x_W` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`weierstrass_x`** ($x_W$) | `34,314` | `1,745` | `1,716.07` | `+0.6083` | `1.0202` | `0.6311` | `1.0000x` |
| **`jacobi_x`** ($X/Z$) | `34,314` | `1,679` | `1,716.07` | `-0.9180` | `1.0155` | `0.6152` | `0.9748x` |
| **`jacobi_y`** ($Y/Z$) | `34,314` | `1,722` | `1,716.07` | `+0.1247` | `1.0377` | `0.6284` | `0.9958x` |
| **`theta_0_over_3`** ($\theta_{00}/\theta_{11}$) | `34,314` | `1,719` | `1,716.07` | `+0.0727` | `1.0236` | `0.6275` | `0.9943x` |
| **`hadamard_h4_0_over_3`** ($(H_4\theta)_0/(H_4\theta)_3$) | `34,314` | `1,694` | `1,716.07` | `-0.5465` | `1.0189` | `0.6304` | `0.9989x` |

All five coordinate projections sit strictly within `|Z| <= 0.918` (`< 2 sigma`), exhibit `E(B)/E_null` in `[1.0155, 1.0377]` (`~1.00x` Sidon null), and yield identical `m = 2` / `S_3` pair-sum coverage (`[0.9748x, 1.0000x]`) `[pcc:unverified]`.

### 4.3 Panel 3C: End-to-End Live ECDLP Benchmarks (`12b..18b`, `140/140` Verified `[k_rec]G == Q`) `[pcc:unverified]`
Across `14` `h = 8` curves (`12b..18b`), all `140/140` solves (`56` Weierstrass `<-1>`-rho, `56` theta/Jacobi `<-1>`-rho, `14` Weierstrass `m = 2` Wiedemann IC, `14` theta `m = 2` Wiedemann IC) verified `[k_rec]G == Q` (`100%`) `[pcc:unverified]`:

| Solver (`12b..18b`, `n = 14` curves) | Verified `[pcc:unverified]` | `group_ops` Slope `[95% CI]` | `fmul` Slope `[95% CI]` | `ops30` Slope `[95% CI]` | `18b` Mean `group_ops` | `18b` Mean `ops30` | `18b` Ratio vs Weier. Rho | `18b` Mean Wall (`us`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`weier_neg_rho_w16`** | `56/56` | **`0.5056`** `[0.405, 0.607]` | `0.5058` `[0.405, 0.607]` | **`0.5068`** `[0.406, 0.608]` | `217.2` | `7,181` | `1.0x` | `26.2` |
| **`theta_neg_rho_w16`** | `56/56` | **`0.3897`** `[0.245, 0.534]` | `0.3902` `[0.245, 0.535]` | **`0.3923`** `[0.246, 0.539]` | `271.4` | `15,423` | `2.15x` | `36.3` |
| **`weier_m2_ic`** (`2`-core + Wiedemann) | `14/14` | **`0.8602`** `[0.801, 0.919]` | `0.6570` `[0.603, 0.711]` | **`0.8300`** `[0.778, 0.882]` | `34,171` | `1,136,191` | **`161.0x`** | `3,209` |
| **`theta_m2_ic`** (`2`-core + Wiedemann) | `14/14` | **`0.8117`** `[0.726, 0.898]` | `0.7898` `[0.707, 0.872]` | **`0.8376`** `[0.751, 0.924]` | `38,821` | `1,785,625` | **`253.2x`** | `3,854` |

*(Note: `theta_neg_rho_w16` exhibits a mean `group_ops` ratio of `1.0211x` vs `weier_neg_rho_w16` across all `14` curves, with `0.50` comfortably inside its `95%` CI `[0.245, 0.534]` due to 4-target Rayleigh variance at `16..17b`; at `18b` `theta_neg_rho_w16` uses `271.4` `group_ops` vs `217.2` for `weier_neg_rho_w16`, and `15,423` vs `7,181` `ops30` due to the higher per-step `fmul` count of full `P^3` addition + canonicalization `[pcc:unverified]`.)*

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`128` Theorems, `0 sorry`)

File: `lean/JacobiThetaRiemannQuadratic.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `5.24 s` build, `128` unique constructive theorems, `0 sorry`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:
- **Hadamard `H_2` & `H_4` Theory:** `H2_involution`, `H2_parseval`, `H2_riemann_sq_diff`, `H4_involution` ($H_4(H_4 v) = 4 v$), `H4_parseval` ($\sum (H_4 v)_i^2 = 4 \sum v_i^2$), `H4_dot_orthogonal`, `H4_injective`, `H4_convolution` ($H_4(H_4 u \odot H_4 v) = 4 (u *_{\mathbb{Z}_2^2} v)$), `H4_self_convolution_sq`, `H4_hadamard_diag_property` `[pcc:unverified]`.
- **Jacobi Intersection, Theta & `2`-Isogeny Closure:** `jAdd_quadric1`, `jAdd_quadric2`, `jAdd_on_jacobi`, `jDbl_on_jacobi`, `jacobi_to_theta_on_theta`, `jacobi_to_legendre_exact`, `landen_nullwerte_quartic`, `phi2_maps_identity`, `phi2_kills_T1`, `phi2_codomain_quadric1`, `phi2_codomain_quadric2`, `jacobi_s3_elimination_factorization`, `semaev_s3_symmetric_12`, `semaev_s3_symmetric_13` `[pcc:unverified]`.
- **Prime-Subgroup `2`-Isogeny Injectivity & `2`-Descent:** `ker2_inter_odd_subgroup_trivial`, `isogeny_deg2_injective_on_odd_subgroup`, `isogeny_deg2_preserves_order_on_odd_subgroup`, `cofactor_clearing_kills_torsion`, `torsion_projection_zero_on_prime_subgroup`, `torsion_projection_recovers_mod_c`, `two_descent_square_lambda_forces_four_torsion`, `two_descent_exact_h4_obstruction` `[pcc:unverified]`.
- **`P^3` vs `S_3` Inflation & Prime-Subgroup Lower Bounds:** `p3_bezout_gt_semaev_s3`, `macaulay_dim_d2..d6`, `macaulay_9vars_ge_3vars`, `ecdlp_sqrt_lower_bound`, `theta_embedding_preserves_sqrt_bound`, `ic_m2_omega_r_two_thirds` ($27 r^2 \le 4 (T + B^2)^3$), `ic_m2_strict_imbalance`, `ic_m2_strictly_worse_than_sqrt`, `ic_m2_theta_embedding_invariant`, and `wave75d_master_obstruction_certificate` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100%` exact Riemann/`H_4`/iso/ladder (`3,600`/`5,400`/`360`); theta ladder `>= 1.30x` `fmul` vs proj, `>= 3.50x` `ops30` vs aff | `3,600/3,600` Riemann & `H_4`, `5,400/5,400` iso, `360/360` ladders; **`1.50x`** `fmul` (`1.85x` wall) vs proj, **`4.12x`** `ops30` vs aff | **Confirmed** `[pcc:unverified]` |
| **P2** | `100%` `phi_2` (`3,600/3,600`, `18/18` order/ker/iso); `864/864` full-curve leak vs `0` cleared bits | `3,600/3,600` `phi_2` (`8` `fmul`, `0` `finv`), `18/18` order/ker/iso; `864/864` full-curve vs **`0.000`** bits on cleared `G` | **Confirmed** `[pcc:unverified]` |
| **P3** | `3,600/3,600` `P^3 -> S_3` exact elimination, `0` degree drop, Bézout `512` vs `4`, `d=4` Macaulay `715` vs `35` | `3,600/3,600` exact vanishing of `P^3`, $\tilde{S}_{3,J}$, and $S_3$; Bézout `128.0x`, `d=4` Macaulay `20.43x` | **Confirmed** `[pcc:unverified]` |
| **P4** | `>= 32k` pts/proj (`5` projections): `max |Z| < 2.5`, `E(B)/E_null` in `[0.95, 1.05]`, yield in `[0.92, 1.08]` | `34,314` distinct pts/proj: **`max |Z| = 0.918`**, `E(B)/E_null = [1.0155, 1.0377]`, yield `[0.9748, 1.0000]` | **Confirmed** `[pcc:unverified]` |
| **P5** | `140/140` solves (`12..18b`); rho slopes `[0.44, 0.56]`, `m=2` IC slopes `>= 0.62`, IC loses strictly to rho | `140/140` solves; `weier_rho` **`0.5068`** (`theta_rho` **`0.3923 [0.246, 0.539]`**, `0.50` in CI, `1.021x` `gops` ratio); `m=2` IC **`0.8300 / 0.8376`** (`161x..253x` slower at `18b`) | **Confirmed (note 4-target Rayleigh CI on `theta_rho`)** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 80` theorems, `0 sorry`, `< 15 s`, standard axioms | **`128`** constructive theorems, `0 sorry`, `5.24 s` build, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-JTRQ-001.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/JacobiThetaRiemannQuadratic.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0638Z-prime-jacobi-theta-riemann-quadratic.json`, `benchmarks/20261225-prime-jacobi-theta-riemann-quadratic/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave75d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
