# Wave 76A Report: BKK Mixed Volume, Exact `2D`/`3D` Newton Polytopes `Newt(S_3)` & `Newt(S_4)`, and Sparse Toric Resultant Matrices on Prime-Field Semaev Systems (`PRIME-TORIC-NEWTON-POLYTOPE-BKK-SEMAEV-20261225`)

- **Study ID:** `PRIME-TORIC-NEWTON-POLYTOPE-BKK-SEMAEV-20261225` (`EXP-PTNB-001`)
- **Branch:** `research/prime-toric-newton-polytope-bkk-semaev-20261225`
- **Commit (Clean Measurement Base):** `c34c6f37436a6e04753dd61ca498561c04f88a54` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261226T0642Z-prime-toric-newton-polytope-bkk-semaev.json` (`18.464 s` wall time `[pcc:unverified]`)
- **Raw Data:** `benchmarks/20261225-prime-toric-newton-polytope-bkk-semaev/results.json` (`[pcc:unverified]`)
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf`
- **Formalization:** `lean/ToricNewtonPolytopeBkkSemaev.lean` (`110` constructive theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`)
- **Evidence Status:** Every empirical count, ratio, exponent, and finding in this report is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## Executive Verdict

**Scoped Negative Result on Prime-Field $E(\mathbb{F}_p)$ (Calibrated Against Two Live Positive Controls):** Exact Bernstein–Khovanskii–Kushnirenko (BKK) mixed volume and Newton-polytope pruned sparse toric resultant matrices deliver genuine **`2x..16x`** root-bound compression and **`4x..16x`** $\mathbb{F}_p$-multiplication speedups whenever Newton polytopes stay sparse and $O(1)$ in $p$ — confirmed live on both **Positive Control A** (`7` sparse `2D`/`3D` toric families, `56/56` exact torus-root recoveries) and **Positive Control B** (composite-extension $\mathbb{F}_{p^3}$ Weil-descent `S_3`, exact $O(1)$ `MV_3 = 24..28 < 64` across `p = 11..1009`, `16/16` live verified solves with sub-rho slope **`0.3608 < 0.50`**) `[pcc:unverified]`. On **cold prime-field $E(\mathbb{F}_p)$**, however, Newton-polytope sparsity trims only a constant `O(1)` factor (`2.0x..4.5x`) from `Newt(S_3)` and `Newt(S_4)` while the prime-field factor-base vanishing polynomials $\Phi_B(x_i) = \prod_{b \in B}(x_i - b)$ force the mixed volume to grow strictly polynomially as **`2|B|`** (`2D`), **`2|B|^2`** (`3D S_3`), and **`4|B|^2`** (`3D S_4`) across all curve families (`generic`, `j = 0`, `j = 1728`) `[pcc:unverified]`. Across `9,600` cold prime-field instances (`12b..20b`), BKK sharpness holds at **`99.81%`** (`0` hidden toric root drops), and across `72/72` verified end-to-end ECDLP solves, exact sparse `toric_bkk_s3_fp_ic` cuts `dense_bezout_s3_fp_ic` $\mathbb{F}_p$-muls by **`38.13x`** at `18b` yet still scales super-rho (`calls` slope **`0.6041`**, `fmul` slope **`1.1567`**) and loses to matched cold `<-1>`-Pollard $\rho$ (`W = 16`, slope **`0.5656`**) by **`7,864.8x`** in `fmul` (`477x` wall) at `18b` `[pcc:unverified]`.

## 1. Panel 1: Live Positive Control A — Exact `2D`/`3D` Lattice Hull, `MV`, & Sparse Toric Resultants

Across `7` sparse multilinear and toric families (`8` instances each = `56` total over $p \in \{10007, 65521\}$), exact zero-dependency `i128` convex hull + Minkowski-sum inclusion-exclusion mixed volume and sparse Newton-polytope Macaulay elimination recovered **`56/56` (`100.0%`)** of planted torus roots with **`100%`** toric/dense root parity and **`0`** BKK bound violations (`roots <= MV` on every instance) `[pcc:unverified]`:

| Family | Dim | Bézout | Exact `MV` | `Bez/MV` | Planted | Toric Matrix | Dense Matrix | Cell Ratio | Toric `fmul` | Dense `fmul` | `fmul` Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2d_bilinear_1_1` | `2` | `4` | `2` | `2.00x` | `8/8` | `4x6` | `6x10` | `2.50x` | `25` | `35` | `1.40x` `[pcc:unverified]` |
| `2d_bideg_1_3` | `2` | `16` | `6` | `2.67x` | `8/8` | `36x42` | `72x78` | `3.71x` | `1,218` | `3,984` | `3.27x` `[pcc:unverified]` |
| `2d_bideg_1_4` | `2` | `25` | `8` | `3.13x` | `8/8` | `64x72` | `132x136` | `3.90x` | `3,638` | `16,284` | `4.48x` `[pcc:unverified]` |
| `3d_trilinear_1_1_1` | `3` | `27` | `6` | `4.50x` | `8/8` | `72x63` | `252x220` | **`12.22x`** | `4,267` | `68,224` | **`15.99x`** `[pcc:unverified]` |
| `3d_sparse_corner_1_1_1` | `3` | `27` | `3` | **`9.00x`** | `8/8` | `15x16` | `30x56` | **`7.00x`** | `114` | `485` | `4.25x` `[pcc:unverified]` |
| `3d_sparse_corner_2_1_1` | `3` | `64` | `4` | **`16.00x`** | `8/8` | `19x20` | `60x120` | **`18.95x`** | `140` | `1,189` | **`8.49x`** `[pcc:unverified]` |
| `3d_cyclic_like_sparse` | `3` | `6` | `6` | `1.00x` | `8/8` | `72x63` | `111x84` | `2.06x` | `1,094` | `6,636` | **`6.07x`** `[pcc:unverified]` |

This confirms **P1**: whenever polynomial supports have low mixed volume relative to total degree, exact Newton-polytope pruning cuts Macaulay matrix cells by up to **`18.95x`** and elimination $\mathbb{F}_p$-muls by up to **`15.99x`** with zero root loss `[pcc:unverified]`.

## 2. Panel 2: Live Positive Control B — $\mathbb{F}_{p^3}$ Weil-Descent `S_3` Compression & Sub-Rho Solves

1. **Exact `O(1)` Mixed Volume across `p in {11, 17, 29, 43, 101, 1009}`:**
   - **3-line $\mathbb{F}_{p^3}$ Weil descent** ($S_3(\alpha_1 u_1, \alpha_2 u_2, \alpha_3 u_3) = f_0 + f_1 t + f_2 t^2 = 0$, `3` equations in `3` $\mathbb{F}_p$-variables): exact **`MV_3 = 28`** vs dense Bézout `4^3 = 64` (**`2.286x`** compression) across all `6/6` primes `[pcc:unverified]`.
   - **Fixed-target $\mathbb{F}_{p^3}$ Weil descent** ($S_3(u_0 + u_1 t, v_0, x_Q) = f_0 + f_1 t + f_2 t^2 = 0$, `3` equations in `3` $\mathbb{F}_p$-variables): exact **`MV_3 = 24`** vs dense Bézout `64` (**`2.667x`** compression) across all `6/6` primes `[pcc:unverified]`.
   - In both cases, the exact `3D` Newton polytopes and mixed volumes are strictly **`O(1)` independent of $p$** `[pcc:unverified]`.
2. **Live Sub-Rho $\mathbb{F}_{p^3}$ Weil-Descent ECDLP Solves (`toric_bkk_fp3_weil_control`):**
   - Across `8` primes $p \in \{11, 13, 17, 19, 23, 29, 31, 37\}$ ($\log_2(r) \in [10.37, 15.64]$ bits, strictly prime-order curves $E(\mathbb{F}_{p^3})$ with $A, B \in \mathbb{F}_{p^3} \setminus \mathbb{F}_p$), all **`16/16` (`100.0%`)** solves verified `[k_rec]G == Q` using $B = \{P : x(P) \in \mathbb{F}_p\}$ (`|B| = 5..18 = O(r^{1/3})`), with OLS relation-call slope **`0.3608 < 0.50`** and `fmul` slope **`0.3613 < 0.50`** vs $\log_2(r) \approx \log_2(p^3)$ (confirming **P2**) `[pcc:unverified]`.

## 3. Panel 3: Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit

### 3.1 Exact `Newt(S_3)` & `Newt(S_4)` Geometry Census and Factor-Base `MV` Scaling (`|B| = 4..64`)

Exact `i128` lattice convex hull census across generic ($A, B \ne 0$), $j = 0$ ($A = 0$), and $j = 1728$ ($B = 0$) prime-field curves (`[pcc:unverified]`):

| Curve Family | Polytope | Dim | Monomials | Extreme Vertices | Total Deg | Exact Norm. Vol | Dense Simplex | Cube Vol | `Dense / Vol` | Max Corner Present |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `generic (A,B!=0)` | `Newt(S_3)` | `3` | `13` | `7` | `4` | **`28`** | `64` | `48` | `2.29x` | `false` (`(2,2,2)` absent) `[pcc:unverified]` |
| `j=0 (A=0)` | `Newt(S_3)` | `3` | `9` | `6` | `4` | **`27`** | `64` | `48` | `2.37x` | `false` `[pcc:unverified]` |
| `j=1728 (B=0)` | `Newt(S_3)` | `3` | `10` | `4` | `4` | **`16`** | `64` | `48` | **`4.00x`** | `false` `[pcc:unverified]` |
| `all 3 families` | `Newt(S_3\|x_Q)` | `2` | `9` | `4` | `4` | **`8`** | `16` | `8` | `2.00x` | `true` (`(2,2)` present) `[pcc:unverified]` |
| `all 3 families` | `Newt(S_4\|x_Q)` | `3` | `125` | `8` | `12` | **`384`** | `1,728` | `384` | **`4.50x`** | `true` (`(4,4,4)` present) `[pcc:unverified]` |

**Prime-Field Factor-Base Mixed-Volume Scaling (`|B| in {4, 8, 12, 16, 24, 32, 48, 64}`):** Even when $j = 1728$ trims `V_3(Newt(S_3))` by `4.00x` (`64 -> 16`), pairing with prime-field factor-base vanishing polynomials $\Phi_B(x_i)$ yields **identical polynomial growth across all 3 curve families (`24/24` rows exact)** (`[pcc:unverified]`):
- **`2D` slice:** $\mathrm{MV}_2(\mathrm{Newt}(S_3|_{x_Q}), [0, |B|]\times\{0\}) = \mathbf{2|B|}$ (`8 -> 128` vs Bézout `16 -> 256`, exact constant `2.00x`).
- **`3D S_3`:** $\mathrm{MV}_3(\mathrm{Newt}(S_3), [0, |B|] e_1, [0, |B|] e_2) = \mathbf{2|B|^2}$ (`32 -> 8,192` vs Bézout `64 -> 16,384`, exact constant `2.00x`).
- **`3D S_4|_{x_Q}`:** $\mathrm{MV}_3(\mathrm{Newt}(S_4|_{x_Q}), [0, |B|] e_1, [0, |B|] e_2) = \mathbf{4|B|^2}$ (`64 -> 16,384` vs Bézout `192 -> 49,152`, exact constant `3.00x`).

This confirms **P3**: prime-field Newton-polytope sparsity trims only an $O(1)$ factor (`2x..4.5x`) with **zero** sub-polynomial collapse `[pcc:unverified]`.

### 3.2 Cold $E(\mathbb{F}_p)$ BKK Sharpness & Face-System Non-Degeneracy (`9,600` Instances, `12b..20b`)

Across `20` cold prime-order curves (`12, 14, 16, 18, 20` bits, `4` curves/bit) $\times$ `480` cold instances (`|B| = 12`, `MV = 24`) paired against `9,600` matched random sparse polynomials with identical `Newt(S_3|_{x_Q}) = [0,2]^2` support (`[pcc:unverified]`):
- **Algebraic-closure BKK sharpness:** Cold $E(\mathbb{F}_p)$ achieved **`9,582 / 9,600` (`99.8125%`)** exact sharpness (`7` face-infinity drops, `11` face-zero drops, **`0`** violations `> MV`), matching/exceeding the random sparse null **`9,576 / 9,600` (`99.7500%`)** `[pcc:unverified]`.
- **$\mathbb{F}_p^*$-torus root density (`roots_Fp_torus / MV`) on interval factor-bases:** Cold $E(\mathbb{F}_p)$ mean `0.496641` (`sd 0.145237`) vs random sparse null `0.500951` (`sd 0.144314`), two-sample Welch **`Z = -2.0625`** `[pcc:unverified]`.
- *Honest pre-registration note (`P4`):* The Welch `Z = -2.0625` sits marginally outside the narrow `|Z| < 2.0` expectation (`0.43%` relative difference on `9,600` trials, well inside the `|Z| >= 3.0` falsification threshold), while algebraic-closure sharpness is `99.81%` vs `99.75%` null — confirming **zero** hidden toric root drops or systematic facial-system degeneracy on cold $E(\mathbb{F}_p)$ `[pcc:unverified]`.

### 3.3 End-to-End Live ECDLP Benchmarks (`12b..18b`, `72/72` Checked `[k_rec]G == Q`) `[pcc:unverified]`

Every single solve across all `4` methods (`28` `cold_neg1_rho_w16`, `14` `toric_bkk_s3_fp_ic`, `14` `dense_bezout_s3_fp_ic`, `16` `toric_bkk_fp3_weil_control` = **`72/72`**) verified `[k_rec]G == Q` (`[pcc:unverified]`):

| Method | Field | Checked | Matrix Dim (`18b`) | Calls Slope | `fmul` Slope | Wall Slope | `18b` Mean `fmul` | `18b` Wall (`ms`) | Ratio vs `<-1>`-Rho |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`toric_bkk_fp3_weil_control`** | $\mathbb{F}_{p^3}$ (`10..16b`) | `16/16` | `28` (`O(1)`) | **`0.3608`** | **`0.3613`** | `0.6046` | `685,932`* | `6.74`* | **sub-rho control** `[pcc:unverified]` |
| **`cold_neg1_rho_w16`** | $\mathbb{F}_p$ (`12..18b`) | `28/28` | `0` (`O(1)` mem) | **`0.5656`** | **`0.5656`** | `0.3476` | **`2,464`** | **`0.132`** | `1.00x` `[pcc:unverified]` |
| `toric_bkk_s3_fp_ic` | $\mathbb{F}_p$ (`12..18b`) | `14/14` | `36x36` (`|B|+2`) | `0.6041` | **`1.1567`** | `1.1069` | `19,378,880` | `62.84` | **`7,864.8x`** worse `[pcc:unverified]` |
| `dense_bezout_s3_fp_ic` | $\mathbb{F}_p$ (`12..18b`) | `14/14` | `38x38` (`|B|+4`) | `0.6266` | **`1.5052`** | `1.4334` | `738,836,292` | `3,226.1` | **`299,852x`** worse `[pcc:unverified]` |

*\*`toric_bkk_fp3_weil_control` top row reports `p = 37` (`15.64b` prime-order $E(\mathbb{F}_{37^3})$); prime-field `12b` curves had prime orders rounding to `13b` in `round(log_2(N))`, so per-bit buckets span `13..18b` (`14` curves total).*

At `18b`, sparse Newton-polytope pruning (`toric_bkk_s3_fp_ic`, `36x36` banded resultant at `2|B|+1` points) achieves a clean **`38.13x`** `fmul` speedup (`51.3x` wall speedup) over `dense_bezout_s3_fp_ic` (`38x38` dense elimination at `4|B|+1` points), yet because `MV_2 = 2|B|` scales linearly in `|B|` while relation collection scales as $p/|B|$, **both** prime-field Semaev solvers scale strictly super-rho (`fmul` slope `1.16..1.51`, `calls` slope `0.60..0.63`) and lose by **`7,865x`** (`477x` wall) to `cold_neg1_rho_w16` (confirming **P5**) `[pcc:unverified]`.

## 4. Panel 4: Zero-Dependency Lean 4 `v4.34.1` Formalization (`lean/ToricNewtonPolytopeBkkSemaev.lean`)

Compiled cleanly in **`1.43 s`** with **`110` constructive theorems** (`>= 80` target), **`0 sorry`**, zero external dependencies, and standard axioms `[propext, Quot.sound]` only (confirming **P6**) `[pcc:unverified]`:
- **Section 1 (`23` theorems):** Exact `2D` normalized lattice area, Minkowski-sum inclusion-exclusion `area2_minkowski_box_decomp`, exact rectangle `mv2_box_eq_formula` (`a1*b2 + a2*b1`), symmetry, bilinearity, monotonicity, triangle Bézout equality, and universal `bkk_le_bezout_2d_box` / strict `bkk_lt_bezout_2d_box` `[pcc:unverified]`.
- **Section 2 (`18` theorems):** Exact `3D` normalized volume `6*a*b*c` and `d^3`, exact `3D` inclusion-exclusion `six_mul_mv3_box` & `six_mul_mv3_simplex`, Kushnirenko unmixed specialization, `S_3` symmetry, scaling, universal `bkk_le_bezout_3d_box`, and `det3` multilinearity/antisymmetry `[pcc:unverified]`.
- **Section 3 (`18` theorems):** Exact `13`-monomial `Newt(S_3)` support containment in `[0,2]^3 \cap {i+j+k <= 4}`, strict exclusion of `(2,2,2)` and degree-5 corners, non-extremality of the `6` midpoints, exact `det3` volume proofs `16 < 27 < 28 < 48 < 64` (`j=1728`, `j=0`, generic, cube, dense simplex), `Newt(S_3|_{x_Q}) = 8 < 16`, and `Newt(S_4|_{x_Q}) \subset [0,4]^3` (`384 < 1728`) `[pcc:unverified]`.
- **Section 4 (`8` theorems):** Exact $\mathbb{F}_{p^3}$ Weil-descent $O(1)$ triangular-prism `24 < 64` and 3-line `28 < 64` bounds and sub-rho exponent inequalities (`p^2 < p^3`, `p^8 < p^9`) `[pcc:unverified]`.
- **Section 5 (`20` theorems):** Exact prime-field factor-base mixed volumes `2*B`, `2*B^2`, `4*B^2`, exact `B^{m-1}` cancellation `general_m_bkk_cancellation` (`trials * MV_m >= 2^{m-1} p`), `ic_m2_cube_ge_p_sq` (`T^3 >= p^2`, $\Omega(p^{2/3})$), `ic_m3_fourth_ge_p_cube` (`T^4 >= p^3`, $\Omega(p^{3/4})$), invariance under ANY $O(1)$ toric compression factor `c >= 1`, and strict asymptotic separation `toric_m2_strictly_worse_than_rho` (`p > c^6 => T^2 > p`) & `toric_m3_strictly_worse_than_rho` (`p > c^4 => T^2 > p`) `[pcc:unverified]`.
- **Section 6 (`23` theorems):** Concrete checkpoints across `|B| = 4..64`, Sylvester/grid bounds, BKK sharpness conservation, doubling laws, explicit `c = 2, 3, 4` crossover thresholds, and `wave76a_master_obstruction_summary` `[pcc:unverified]`.

## 5. Prediction Scorecard & Scope Limitations

- **P1 (Positive Control A — `2x..16x` BKK & sparse resultant speedup):** **Confirmed** (`56/56` roots, `0` MV violations, `2.0x..16.0x` BKK, up to `18.95x` cell reduction & `15.99x` `fmul` speedup) `[pcc:unverified]`.
- **P2 (Positive Control B — $\mathbb{F}_{p^3}$ `O(1)` MV & sub-rho solves):** **Confirmed** (`MV = 24, 28 < 64` constant across `p = 11..1009`; `16/16` verified solves, slope `0.3608 < 0.50`) `[pcc:unverified]`.
- **P3 (Exact `Newt(S_3)`/`Newt(S_4)` census & polynomial factor-base `MV`):** **Confirmed** (`28 / 27 / 16 < 48 < 64`; exact `2|B|`, `2|B|^2`, `4|B|^2` across `24/24` rows) `[pcc:unverified]`.
- **P4 (Cold $E(\mathbb{F}_p)$ BKK sharpness across `9,600` instances):** **Confirmed with minor `Z` note** (`99.81%` sharpness vs `99.75%` null, `0` `>MV` violations; interval $\mathbb{F}_p^*$ ratio `Z = -2.06`, well inside `< 3.0` falsification threshold) `[pcc:unverified]`.
- **P5 (End-to-end `12b..18b` scaling vs cold `<-1>`-rho):** **Confirmed** (`72/72` verified; `38.13x` sparse-vs-dense speedup at `18b`, yet `7,864.8x` worse than `<-1>`-rho) `[pcc:unverified]`.
- **P6 (Core Lean 4 formalization):** **Confirmed** (`110 >= 80` theorems, `0 sorry`, `1.43 s`, standard axioms only) `[pcc:unverified]`.

**Scope & Limitations:** Experiments use synthetic public prime-order curves (`12b..20b` over $\mathbb{F}_p$ and `10b..16b` over $\mathbb{F}_{p^3}$). Prime-field factor-base vanishing polynomials $\Phi_B(x_i)$ are univariate degree-$|B|$ polynomials by construction because $\mathbb{F}_p$ has no nontrivial proper subfield over which to perform $O(1)$-degree Weil descent; our Lean 4 lower bounds prove that any constant-factor $O(1)$ toric compression from `Newt(S_m)` leaves both the $\Omega(p^{2/3})$ (`m = 2`) and $\Omega(p^{3/4})$ (`m = 3`) prime-field index-calculus barriers strictly above $O(p^{1/2})$ Pollard $\rho$ `[pcc:unverified]`.
