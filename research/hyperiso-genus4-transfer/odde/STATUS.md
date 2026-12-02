# odde/STATUS.md — toy (3,3)-isogeny (ℓ = 3) step in theta coordinates, genus 2

Session 2026-12-02. Directory: `/Volumes/SSD990/llm/tmp/opencode/hyperiso/odde/`.
Nothing outside this directory was modified.

**Bottom line.** The odd-ℓ (ℓ = 3) isogeny step is implemented in the Cosset–Robert
theta model and validated end-to-end over ℂ at level n = 2 *and* n = 4 against an
independent analytic computation of the quotient A/K (agreement 5e-15 / 5e-14).
The finite-field arithmetic of the same step is exercised exactly over F_109 on the
published data of Cosset–Robert (Ex. 4.4); two of the three published λ³ values are
reproduced exactly. The remaining gap for a *native* F_p step is the
Mumford → theta conversion of the kernel points (C-R Appendix A), as predicted in
`ODD_ELL_AND_HPS.md` §1.

---

## 1. What is implemented

| file | contents |
|---|---|
| `thetacore.py` | level-n theta series `θ_b(z) = Θ[0;b/n](z, Ω/n)` (n^g values), quartic Riemann relations (C-R eq. (3)) with exhaustive checking, Koizumi differential addition (C-R eq. (4)) solved as a linear system, exact linear algebra over F_p |
| `cr_step.py` | Cosset–Robert **Algorithm 4.3**: given the level-n theta null point and the theta coordinates of the affine lifts of e₁, e₂, e₁+e₂ (arbitrary projective representatives), compute the codomain's level-n theta null point. Includes the λ^ℓ bookkeeping and kernel-of-F enumeration |
| `validate_complex.py` | full validation over ℂ (n = 2, 4), log in `validate_complex.log` |
| `validate_fp.py` | exact F_p run + Riemann certificates on published F_109 data, log in `validate_fp.log` |
| `get_tau.sage` | period matrix of an explicit curve from Sage's Riemann surface (prec 150) |
| `weil_check.sage` | curve-level check of the published (3,3)-isogeny over F_109 |
| `refs/cosset_robert.pdf`, `refs/cosset_robert.txt` | the paper (eprint 2011/143 / Math. Comp. 84 (2015) 1953–1975) |
| `scratch/` | exploration scripts (t*.py); kept for provenance, not needed |

Run: `python3 validate_complex.py` (≈ 3 min, needs `tau_generic.json`),
`python3 validate_fp.py` (≈ 1 min), `sage weil_check.sage`.

## 2. Conventions (important, they differ between papers)

* `A = ℂ^g/(Ωℤ^g + ℤ^g)`, level-n theta functions
  `θ_b(z) = Θ[0;b/n](z, Ω/n)`, `b ∈ (ℤ/n)^g` — **n^g values**, not n^{2g}.
  For g = 2: n = 2 → 4 values, n = 4 → 16 values.  This is exactly the
  Cosset–Robert basis used in their §2 and in their genus-2 examples.
* Index encoding: base-n code, digit i = coordinate i (LSB = coordinate 0).
* The 2-torsion inside `(ℤ/n)^g` is `{0, n/2}^g`.  Using `{0,1}^g` instead
  **fails** the Riemann relations for n = 4 (exhaustive: 182208/247808 violations);
  `{0,n/2}^g` passes (216064 instances, worst 7.6e-15).  For n = 2 the two agree.
  (This confirms, in genus 2, the note in the project's `impl_fq/core/riemann.py`.)

## 3. Validation over ℂ (curve `y² = x⁶ + 3x + 1`)

`tau` from Sage's Riemann surface (`get_tau.sage`, prec 150):
`τ = [[0.340802+0.575305i, 0.623745+0.087104i],[·, 0.403814+0.466582i]]`.
Everything else is computed from τ by theta series (no curve data used again).

| check | n = 2 | n = 4 |
|---|---|---|
| Riemann relations, domain null point (exhaustive) | 640 tested, 384 degenerate, **3.9e-16** | 216064 tested, 46080 degenerate, **7.6e-15** |
| (3,3)-step with kernel (1/3)ℤ²/ℤ² vs. analytic quotient θ(0, 3τ) | **5.2e-15** | **5.4e-14** |
| Riemann relations, codomain null point | **3.8e-16** | 4.7e-12 |
| output invariant under 3 random rescalings of the kernel vectors (α = λ³ = 0.80/0.15/0.61 etc., i.e. λ ≠ 1) | **3.5e-15 … 6.1e-15** | 8.3e-15 … 1.6e-14 |
| independence of the decomposition matrix F (two distinct F with FᵗF = 3I) | 3.1e-16 | 1.2e-14 |
| two composed steps = 9-isogeny, vs θ(0, 9τ) | **6.3e-15** | 6.3e-13 |

The comparison in row 2 is a genuinely independent computation: `θ_b(0,3τ)` is the
theta null point of `B = ℂ²/(3τℤ² + ℤ²) = A/(⅓ℤ²/ℤ²)`, obtained by summing the theta
series at the period matrix 3τ.  The isogeny formula never sees 3τ.

So over ℂ the step is exact up to the precision of the theta series, at both levels,
for the standard kernel, and the codomain is exhibited as an explicit ppav (a
Jacobian: every genus-2 ppav is one; its θ null point is the one of 3τ).

## 4. Two traps found (worth carrying to genus 4)

1. **The λ-scale recursion is quadratic, not linear.**  Koizumi's differential
   addition (C-R eq. (4)) is *quartic* in the input lifts:
   `[Σχ θ_{i+t}(x+y)θ_{j+t}(x−y)]·[Σχ θ_{k+t}(0)θ_{l+t}(0)]
    = [Σχ θ_{−i'+t}(y)θ_{j'+t}(y)]·[Σχ θ_{k'+t}(x)θ_{l'+t}(x)]`.
   With `θ(z_t) = λ^{E_t} v_t`, the solved lift of x+y therefore satisfies
   `E_{x+y} = 2E_x + 2E_y − E_{x−y}`, hence `E_{2p} = 4E_p` and
   `λ^{3E_p} = θ_{−b}(z_p)/θ_b(2z_p)`.  Using the linear recursion
   `E_{x+y} = E_x + E_y − E_{x−y}` (the natural guess) silently produces
   non-multiples of ℓ in the change-of-level monomials and a wrong answer.
   With the correct recursion *every* monomial in (6) has exponents in ℓℤ
   (`bad_expo = 0` in all runs), as C-R Lemma 4.2 requires.
   The paper's own Example 4.4 shows "2z_P = λ₁⁴(...)", confirming the quartic scaling.
2. **The differential-addition linear system needs all (i,j,χ).**  The row of the
   system depends only on (i,j,χ) (not on k,l,m); truncating the enumeration after
   the first (i,j) leaves a rank-3 system and an arbitrary particular solution.
   Full rank requires all n^{2g}·2^g rows (and numpy `lstsq` for stability over ℂ).

## 5. Finite field F_p

`validate_fp.py` (exact arithmetic, `PrimeField`), on Cosset–Robert Example 4.4
(`y² = x⁵+82x⁴+24x³+95x²+16x` over F_109):

| check | result |
|---|---|
| published domain null point (2:97:44:70), all 1024 level-2 Riemann relations | **1024/1024, 0 violations** |
| published codomain null point (38:46:71:8), same | **1024/1024, 0 violations** |
| step run with the published kernel data | α = λ³ = **(96, 27, 43)**; paper prints **(93, 27, 43)** |
| output null point | (1:81:31:0), satisfies 1024/1024 Riemann relations |
| same with the second F | identical output |

**Finding (published data).**  The kernel data printed in Example 4.4 are internally
inconsistent: with `θ_b(2P) = c·θ_b(P)` (c independent of b — an identity for any
genuine level-2 theta vector, since 2P = −P and θ_b(−z) = θ_{−b}(z) = θ_b(z) at
level 2), Q gives c = 105 and P+Q gives c = 71, but **P gives no constant c**
(four different ratios 67, 75, 83, 27).  So the printed P = (35:63:68:67) cannot be
a level-2 theta vector; no single-coordinate change of P and no single-coordinate
change of the null point repairs it (436 + 436 candidates tested).  Consistently,
two of the three λ³ values we compute match the paper exactly (27 and 43), the
third differs.  The published null points themselves are genuine (full Riemann
certificates above), and the curve-level isogeny claim is true:

**Weil polynomial (independent of theta data, `weil_check.sage`).**
For `C₁: y² = x⁵+82x⁴+24x³+95x²+16x` and `C₂: y² = x⁶+108` over F_109 Sage gives
the *same* zeta function
`Z(T) = (11881T⁴ − 436T³ + 222T² − 4T + 1)/(109T² − 110T + 1)`,
so `#Jac(C₁)(F_109) = #Jac(C₂)(F_109) = 11664 = 108²` and
`#Jac(F_109²) = P(1)P(−1) = 146313216`: the Frobenius/Weil polynomial is preserved
exactly, as required for a (3,3)-isogeny.

## 6. What remains (for genus 4 / for a native F_p walk)

1. **Native F_p kernel data: Mumford → theta (C-R Appendix A, Van Wamelen).**
   The step itself is done; the missing input is the level-n theta coordinates of
   the kernel generators *computed from the curve*.  Over ℂ this is free (theta
   series at the 3-torsion lifts, which is what §3 uses).  Over F_p it needs the
   explicit conversion (Appendix A.2/A.3 plus the `f_A` constants and the
   level-(2,2) ↔ level-2 linear maps).  This is the same gap identified in
   `ODD_ELL_AND_HPS.md` §1 ("option (a) level-4ℓ structure / option (b) division
   polynomials").  A cheaper route worth trying for the toy: determine the 4×4
   matrix M in `θ(D) = M·(1, x₁+x₂, x₁x₂, (y₁−y₂)/(x₁−x₂))` from the 15
   two-torsion points (whose theta coordinates are signed null-point coordinates),
   then evaluate at 3-torsion divisors.  Not attempted here (time).
2. **General (non-standard) kernels over ℂ.**  §3 uses the standard kernel
   (⅓ℤ²/ℤ²) because C-R Alg. 4.3 is stated for it; for a general maximal isotropic
   K = ⟨(a₁+τb₁)/3, (a₂+τb₂)/3⟩ one must first apply a symplectic change of basis
   taking K to the standard one (equivalently, a symplectic basis of the lattice
   L′ = ℤ⁴ + ⅓⟨w₁,w₂⟩ adapted to the sublattice).  With lifts `z_t = (a_t+τb_t)/3`
   the α-recovery also picks up the automorphy phase
   `exp(−πi n b_pᵗτ b_p + 2πi n b_pᵗ z_p − 2πi b_p·b)` (which vanishes for the
   canonical lifts in (1/ℓ)ℤ^g used by the paper).  Both are mechanical; not done.
3. **Genus 4.**  Replace `g = 2` by `g = 4`, n = 4 (the project's level-4 null
   point, 4⁴ = 256 constants, matches the C-R basis exactly), r = 4 (ℓ = 3 is not a
   sum of two squares), kernel K ≅ (ℤ/3)², ℓ^{rg/2} = 3⁴ = 81 terms in (6), and use
   the *extended* differential additions to build θ on the 9 kernel points when
   g ≥ 3 (C-R §4.1: x₁ = ẽ₁+ẽ₂+ẽ₃, y₁ = ẽ₁, u₁ = ẽ₂, v₁ = ẽ₃).  The level-4
   Riemann relations and the exponent bookkeeping validated here carry over
   verbatim; the kernel-point data again is the bottleneck (level-4ℓ = 12
   structure or the genus-4 division polynomials).

## 7. Relation to the project

* Confirms `ODD_ELL_AND_HPS.md` §1: the ℓ-step formula is polynomial, no square
  roots, and works at the level-4 null point the project already uses — so it can
  replace (2,…,2)-steps without leaving the field.
* The λ^ℓ bookkeeping trap (§4.1) is the kind of thing that would cost days in
  genus 4; it is now documented with a working implementation.
* The `{0, n/2}^g` vs `{0,1}^g` 2-torsion issue (§2) is confirmed independently.

---

## 8. UPDATE (same session): NATIVE F_p start, and the genus-2 Thomae formula

New files: `fq_start.py`, `validate_fp_native.py`, `GENUS4.md`,
`refs/a2-19.png`, `refs/a2-20.png` (C-R Appendix A rendered for reading).

### 8.1 The genus-2 Thomae formula (determined and validated here)

For the deg-6 model `y^2 = prod_{i=1..6}(x - e_i)` and an even characteristic
`e = (a,b)`, matched to a partition `{S, S^c}` of the six roots (`|S| = 3`):

```
Theta_e(0)^4  =  A * prod_{i<j, i,j in S}(e_i - e_j) * prod_{i<j, i,j in S^c}(e_i - e_j)
```

with **one** curve-dependent constant A.  Verified over C on all 10 even
characteristics simultaneously (the 10 ratios `Theta_e^4/Theta_00^4` are the
rationals 1, 7/72, 7/40, 1/45, 7/9, 5/18, 7/10, 1/5, 5/8, 1/8 for roots
(0,1,2,3,5,7); the matching characteristic <-> partition is `MATCH` in
`fq_start.py` and is a choice of level structure).

Consequence: over F_p the level-(2,2) theta constants need a **square** root only
(not a fourth root); C-R's "squaring" formula (`4 Theta[a/2;b/2](0)^2 =
sum_beta (-1)^{a'.beta'} theta_{b+beta} theta_beta`) is then a 10x10 **linear**
system for the products `theta_b theta_c`, and two more square roots give the
level-2 null point Q.  All of it exact over F_p / F_{p^2}.

### 8.2 Validation of the native F_p start (`validate_fp_native.py`, p = 109)

curve `y^2 = x(x-1)(x-2)(x-3)(x-5)(x-7)` over F_109, working in F_{109^2}:

| check | result |
|---|---|
| Q = (40+35s, 41+95s, 97+65s, 64+83s), s^2 = 2 | computed from the curve, no complex detour |
| all 1024 level-2 Riemann relations on Q | **1024/1024, 0 violations** (exact) |
| the 10 Thomae ratios `Theta_e^4/Theta_00^4` vs the C-side rationals | **10/10 match** |

So the START of an odd-ell walk is now available natively over F_p.

### 8.3 Kernel data: what is ruled out, and the exact remaining recipe

The one missing piece is `Mumford -> theta` for the kernel generators.  Two naive
shortcuts are now **numerically excluded** (do not retry them):

* Kummer linearity `theta_b(D)^2 = M·(1, x1+x2, x1x2, w)`: the 15 two-torsion images
  are not coplanar (rank 4 of the 15x4 matrix, both for `theta` and for `theta^2`),
  so no such M exists.  The classical Kummer coordinates are *not*
  `(1, x1+x2, x1x2, (y1-y2)/(x1-x2))` in the C-R level-2 basis.
* "Anchor from 2-torsion": the level-2 Heisenberg action is not monomial.  The
  `a/2` translations are permutations (verified exactly), but the `tau b/2`
  translations are dense 4x4 matrices that depend on tau (printed in
  `scratch/hestest.py`), so the 2-torsion theta vectors are **not** signed
  permutations of Q and cannot be used as anchors over F_p.  (At level 4 the
  project's monomial description holds; at level 2 it does not.)

The remaining recipe is C-R **Appendix A.2 + A.3** (formulas now readable in
`refs/a2-19.png`, `refs/a2-20.png`).  The key point, worked out here: from

```
u(a_1) = (a_2-a_1)^2 * Theta_0^2 Theta_2^2 Theta_8^2 Theta_10(z)^2
                     / (Theta_4^2 Theta_6^2 Theta_12^2 Theta_14(z)^2)
u(a_2) = (a_2-a_1)^2 * Theta_1^2 Theta_3^2 Theta_9^2 Theta_11(z)^2
                     / (Theta_4^2 Theta_6^2 Theta_12^2 Theta_14(z)^2)
```

and `Theta_X(z)^2` quadratic in the theta values (hence **linear in the ten
products `p_{bc} = theta_b(z) theta_c(z)`**), each `u(a_k)` becomes ONE linear
equation in the ten products p.  The five roots give five equations; the rank-one
(Pluecker) conditions on p close the system.  This is purely algebraic and works
over F_p; it is the natural next task for the toy (and needs the `f_A` constants of
A.2, whose values are visible in `refs/a2-19.png`).

Everything needed for the codomain side is already in place: once the kernel theta
coordinates exist, the step is the validated `cr_step.py`, and the codomain curve
(hence the zeta function check) comes from the same Thomae formula run backwards.

## 9. UPDATE (second round, same session): the GENUS-4 (3,3,3,3)-step, implemented and validated

New: `odd_step4.py` (module), `validate_g4.py`, `validate_g4.log`; `GENUS4.md` §5-6.

### 9.1 What it does

`cr_isogeny_g4(null, lifts, F)` = Cosset-Robert Alg. 4.3 for g = 4, ell = 3, n = 4,
r = 4: 6561 = 3^8 terms, 256 outputs, 10 lambda's.  Input: the level-4 null point
(256 values, the project's `Q[k4] = Theta[0;k4/4](0|tau/4)` basis) and the theta
coordinates of the 10 generators (e_1..e_4 and the six e_i+e_j) up to scale.
The other 71 kernel points are built by chained differential additions (BFS over
(Z/3)^4) with the quartic exponent recursion E_{x+y} = 2E_x+2E_y-E_{x-y}; then
alpha_p = lam_p^3 from theta(2z_p) = theta(-z_p) = theta_{-b}(z_p); then eq. (6)
with j = (k,0,0,0)F^{-1} and the correction alpha^{E/3}.  A `full_kernel=` path
bypasses the differential additions (formula-only test).
Level-4 theta series for g = 4: the m = r+4n split plus a 4-dimensional DFT over
(Z/4)^4 (N = 2-3 suffices; 256 x 5^4 terms).

### 9.2 Validation over C (project period matrix, `impl_m3/g4_data.json`)

| check | result |
|---|---|
| domain level-4 Riemann relations (sampled) | 57 tested, 0 bad, 1.4e-12 |
| step from the 10 generators only (chained additions) vs theta(0,3 tau) | 7.3e-10 |
| overall constant | **6561.000000 = 3^{rg/2} exactly** |
| monomial exponents divisible by 3 (all 6561 terms) | **0** |
| alpha_i = lam_i^3 (10 generators, exact lifts) | 1.0 |
| formula-only path (all 81 kernel values from the theta series) | **1.1e-14** |
| codomain level-4 Riemann relations (formula-only) | 15 tested, 0 bad, **1.0e-11** |
| two composed steps vs theta(0,9 tau) (formula-only) | **3.2e-14** |
| two composed steps (chained differential additions) | 6.9e-03 (numerical) |
| different decomposition matrix F (F^t) | **4.6e-15** |

The 1.1e-14 (formula) vs 7.3e-10 (chain) gap is numerical: 80 chained 256-dim
least-squares solves, each accurate to 4.5e-13.  The structural checks are exact
(the constant is 6561, every exponent is a multiple of 3, the alpha's are
consistent).  Timing: 40-50 s per step in pure Python/numpy, dominated by the 80
differential additions; the 6561-term sum itself is ~0.2 s (vectorised over the
256 outputs).

### 9.3 The level-4*ell = 12 route (assessed in GENUS4.md §6)

No down-change routine is needed if the walk runs at level 12: the 3-torsion
coordinates at level 12 are determined by the level-12 null point through the
translation action (monomial in the tau direction, a length-12 discrete Fourier
transform in the a direction, factorising into 1-dimensional transforms --
O(g n n^g) ~ 10^6 operations).  Price: 20736/256 = 81x the arithmetic per step
(~5.4e8 multiplications instead of 6.7e6).  A level-4 state plus a level-12
side-channel would need the "trace over the 3-torsion" down-change whose exact
indices/constants were not derived here.

### 9.4 Remaining for an F_p genus-4 step

The step itself is field-generic, but the differential-addition solver currently
uses numpy least squares over C.  Over F_p one needs exact elimination for a
256x256 system per kernel point (80 of them): ~1.3e9 field operations in pure
Python -- too slow, so the F_p port wants a C/Cython kernel or a smarter
(e.g. precomputed-inverse) formulation.  The kernel-data question is unchanged
(level-12 state, or genus-4 Mumford arithmetic).

---

---

## 10. UPDATE (third round): level-12 machinery and exact F_p arithmetic

New files: `level12.py`, `fp_exact.py`; GENUS4.md §6 rewritten (a correction).

### 10.1 Level-12 (genus 4): series and translation action — validated

* `level12.theta12(tau, z)`: 20736 level-12 theta values via the m = r + 12j split
  plus a factorised length-12 DFT (1.3 s over C, N = 2-3).  Checked against the
  direct series (agreement to the truncation level).
* `level12.translate12(Q12, a, b)`: theta coordinates of t = (a + tau b)/3 from the
  level-12 null point via the monomial action
  `theta_c(z+t) = exp(-(pi i/n) b^T tau b - 2 pi i b^T(z+c/n) - 2 pi i b.a/n) theta_{c+a}(z)`.
  Validated over C vs the direct series: **4.5e-16** (a direction) and
  **2.6e-12** (tau direction, truncation-limited).  So at level 12 the 3-torsion
  coordinates are `zeta_3^{-(b.c)} Q12[c+4a]` up to a global scalar.

### 10.2 Exact F_p arithmetic — timings (genus 4, level 4, p = 109)

`fp_exact.py`: vectorised numpy int64 Gauss-Jordan (products < p^2; p up to ~1e5 safe).

| operation | time |
|---|---|
| 256x256 solve over F_p | **0.029 s** |
| one differential addition (512x256 system + solve) | **0.068 s** |
| 80 differential additions (all 81 kernel points) | **5.5 s** |
| change-of-level sum, level 4 (6561 terms x 256 outputs) | **0.04 s** |
| **full (3,3,3,3)-step over F_p** | **~6 s** (vs 45 s over C) |
| change-of-level sum, level 12 (6561 x 20736) | 1.33 s |

### 10.3 Obstructions (why the F_p kernel data is still not closed)

1. **CORRECTION to GENUS4.md §6 (earlier version):** the (3,3,3,3)-formula cannot be
   run at level 12 -- C-R requires gcd(ell, n) = 1 and gcd(3,12) = 3.  So the walk
   cannot "live at level 12"; the level-12 structure can only supply kernel data.
2. The down-change level 12 -> level 4 is not a linear map: level-4 theta functions
   are sections of L^4, level-12 ones of L^12 (a level-4 function times an L^8 section
   is level-12), so the extraction needs a division by an L^8 section at the kernel
   point -- not derived.
3. Field of definition: the level-12 theta ratios of an elliptic curve at CM tau = i
   have minpoly degree > 16 (PSLQ) -- they live in the conductor-12 ray class field
   (~24 over Q).  A small-prime instance therefore needs F_{p^d}, d ~ 12 (~144x the
   arithmetic), while the walk only ever needs the kernel's own (small) field.

Consequence: over F_p the kernel data must come from the curve (genus-4 division
polynomials / Mumford arithmetic), in the kernel's field -- the level-12 route is a
theoretical device whose translation action is now validated but which is not the
practical source of kernel data.
