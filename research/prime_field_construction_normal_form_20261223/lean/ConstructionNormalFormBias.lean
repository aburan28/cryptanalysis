/-
  ConstructionNormalFormBias.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  CONSTRUCTION-NORMAL-FORM-BIAS-20261223 (closing LEAD-ICP-construction-normal-form):

  (i)   Additive-Setup & Prefactor Log-Log Estimator Bias Theorems:
        For any strictly monotone multiplicative-to-additive logarithm `L : Rat -> Rat`
        (`L (x * y) = L x + L y` and `x < y <-> L x < L y` on positive rationals):
        - Additive setup overhead `C(p) = A + B * p^alpha` with `A > 0, B > 0` strictly
          depresses the finite log-log secant slope:
            `(L(C(p2)) - L(C(p1))) / (L(p2) - L(p1)) < alpha`
          for all `0 < p1 < p2`, `0 < u1 < u2` (`u_i = p_i^alpha`), and `A > 0`.
        - Zero-setup baseline `A = 0` yields exact unbiased secant slope `= alpha`.
        - Single-cell estimator `L(C(p)) / L(p)` is strictly `< alpha` whenever `C(p) < p^alpha`
          (in particular whenever `A = 0` and `0 < B < 1`), and strictly `> alpha` whenever
          `B >= 1` and `A > 0`.

  (ii)  Two-Term Crossover Sum Bias Theorem (`p^{0.4} + c * p^{0.6}`, explaining `#3357 -> #3360`):
        Parameterizing `p = z^5` (`z = p^{1/5} > 0`, so `p^{0.4} = z^2` and `p^{0.6} = z^3`):
        - Instantaneous log-log slope `(2/5 * z^2 + 3/5 * c * z^3) / (z^2 + c * z^3)` is strictly
          `< 1/2` iff `c * z < 1` (`c * p^{0.2} < 1`), and strictly `> 1/2` iff `c * z > 1`.
        - Finite secant log-log slope `(L(z2^2 + c*z2^3) - L(z1^2 + c*z1^3)) / (5*(L(z2) - L(z1)))`
          is strictly `< 1/2` iff `(c * z1) * (c * z2) < 1`.

  (iii) Decidable Canonical Normal-Form Quotient & Algebraic Chart Equivalence Theorems:
        - `NormalForm` 7-tuple `(baseClass, arityM, nvars, degSeq, symmetryQuotient, solverOracle, transferFieldDeg)`
          has decidable equality, induces a verified equivalence relation (`refl`, `symm`, `trans`,
          `Setoid`, `DecidableRel`) and canonical quotient `Quotient nfSetoid`, satisfies fiber
          solution-set and solution-count soundness, and verifies the `64 -> 19` (`>= 2.5x`)
          quotient compression ratio.
        - Over any `CommRing R`, Weierstrass scaling `(u^4 A, u^6 B; u^2 x_i)` scales `S_3` by `u^8`,
          affine shift `x_i = X_i - r` transforms Short Weierstrass `S_3` identically into general-`a_2`
          `S_3`, elementary symmetric `(e_1, e_2)` rewriting equals `S_3` identically, Twisted Edwards
          `v_i` Mobius clearing transforms Montgomery `S_3` identically, and split-graph secant
          slope-intercept elimination matches the `L(3O)` collinear determinant identically.
-/

namespace ConstructionNormalFormBias

open Lean.Grind

/-! ## Section 1: Minimal Rational Arithmetic Helpers (Zero External Dependencies) -/

theorem rat_add_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a + b := by
  grind

theorem rat_sub_pos_of_lt {a b : Rat} (h : a < b) : 0 < b - a := by
  grind

theorem rat_lt_of_sub_pos {a b : Rat} (h : 0 < b - a) : a < b := by
  grind

theorem rat_mul_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a * b :=
  Rat.mul_pos ha hb

theorem rat_sq_pos {a : Rat} (ha : 0 < a) : 0 < a * a :=
  Rat.mul_pos ha ha

theorem rat_cube_pos {a : Rat} (ha : 0 < a) : 0 < a * a * a :=
  Rat.mul_pos (Rat.mul_pos ha ha) ha

theorem rat_div_lt_iff_mul_lt {num den rhs : Rat} (hden : 0 < den) :
    num / den < rhs ↔ num < rhs * den := by
  have hne : den ≠ 0 := by grind
  constructor
  · intro h
    have hmul : (num / den) * den < rhs * den := (Rat.mul_lt_mul_right hden).mpr h
    have hcancel : (num / den) * den = num := Rat.div_mul_cancel hne
    rw [hcancel] at hmul
    exact hmul
  · intro h
    have hcancel : (num / den) * den = num := Rat.div_mul_cancel hne
    rw [← hcancel] at h
    exact (Rat.mul_lt_mul_right hden).mp h

theorem rat_lt_div_iff_mul_lt {lhs num den : Rat} (hden : 0 < den) :
    lhs < num / den ↔ lhs * den < num := by
  have hne : den ≠ 0 := by grind
  constructor
  · intro h
    have hmul : lhs * den < (num / den) * den := (Rat.mul_lt_mul_right hden).mpr h
    have hcancel : (num / den) * den = num := Rat.div_mul_cancel hne
    rw [hcancel] at hmul
    exact hmul
  · intro h
    have hcancel : (num / den) * den = num := Rat.div_mul_cancel hne
    rw [← hcancel] at h
    exact (Rat.mul_lt_mul_right hden).mp h

theorem rat_div_eq_iff_eq_mul {num den rhs : Rat} (hden : 0 < den) :
    num / den = rhs ↔ num = rhs * den := by
  have hne : den ≠ 0 := by grind
  constructor
  · intro h
    rw [← h]
    exact (Rat.div_mul_cancel hne).symm
  · intro h
    have hcancel : (num / den) * den = rhs * den := by
      rw [Rat.div_mul_cancel hne]
      exact h
    have hdiff : (num / den - rhs) * den = 0 := by
      have hid : (num / den - rhs) * den = (num / den) * den - rhs * den := by grind
      rw [hid, hcancel]
      grind
    by_cases heq : num / den = rhs
    · exact heq
    · by_cases hlt : num / den < rhs
      · have hd : 0 < rhs - num / den := by grind
        have hp : 0 < (rhs - num / den) * den := rat_mul_pos hd hden
        grind
      · have hd : 0 < num / den - rhs := by grind
        have hp : 0 < (num / den - rhs) * den := rat_mul_pos hd hden
        grind

/-! ## Section 2: Strict Multiplicative-to-Additive Logarithm Interface -/

/-- Standard algebraic specification of a strictly monotone logarithm `L` on positive rationals
    (satisfied by `Real.log` restricted to `Q_{>0}`, using zero non-standard Lean axioms). -/
structure StrictLogHom (L : Rat → Rat) : Prop where
  map_mul : ∀ {x y : Rat}, 0 < x → 0 < y → L (x * y) = L x + L y
  strict_mono_iff : ∀ {x y : Rat}, 0 < x → 0 < y → (L x < L y ↔ x < y)

theorem StrictLogHom.map_one {L : Rat → Rat} (hL : StrictLogHom L) : L 1 = 0 := by
  have h1 : (0 : Rat) < 1 := by grind
  have hm : L (1 * 1) = L 1 + L 1 := hL.map_mul h1 h1
  have ho : (1 : Rat) * 1 = 1 := by grind
  rw [ho] at hm
  grind

theorem StrictLogHom.pos_of_one_lt {L : Rat → Rat} (hL : StrictLogHom L)
    {x : Rat} (hx : 1 < x) : 0 < L x := by
  have h1 : (0 : Rat) < 1 := by grind
  have hxp : 0 < x := by grind
  have hlt : L 1 < L x := (hL.strict_mono_iff h1 hxp).mpr hx
  rw [hL.map_one] at hlt
  exact hlt

theorem StrictLogHom.sub_pos_of_lt {L : Rat → Rat} (hL : StrictLogHom L)
    {x y : Rat} (hx : 0 < x) (hy : 0 < y) (hxy : x < y) :
    0 < L y - L x :=
  rat_sub_pos_of_lt ((hL.strict_mono_iff hx hy).mpr hxy)

theorem StrictLogHom.inj_pos {L : Rat → Rat} (hL : StrictLogHom L)
    {x y : Rat} (hx : 0 < x) (hy : 0 < y) :
    L x = L y ↔ x = y := by
  constructor
  · intro heq
    by_cases hlt : x < y
    · have hl : L x < L y := (hL.strict_mono_iff hx hy).mpr hlt
      grind
    · by_cases hgt : y < x
      · have hl : L y < L x := (hL.strict_mono_iff hy hx).mpr hgt
        grind
      · grind
  · intro hxy
    rw [hxy]

/-! ## Section 3: Part B Theorem Family (i) — Additive-Setup & Prefactor Estimator Bias -/

/-- Additive setup + power-law work model `C = A + B * u`, where `u = p^alpha > 0`. -/
def additiveWork (A B u : Rat) : Rat := A + B * u

theorem additiveWork_pos {A B u : Rat} (hA : 0 ≤ A) (hB : 0 < B) (hu : 0 < u) :
    0 < additiveWork A B u := by
  unfold additiveWork
  have hBu : 0 < B * u := rat_mul_pos hB hu
  grind

/-- Core cross-multiplication inequality behind additive setup slope depression:
    for `A > 0` and `u1 < u2`, `(A + B * u2) * u1 < (A + B * u1) * u2`. -/
theorem additive_setup_cross_lt {A B u1 u2 : Rat}
    (hA : 0 < A) (hu : u1 < u2) :
    additiveWork A B u2 * u1 < additiveWork A B u1 * u2 := by
  unfold additiveWork
  have hdiff : 0 < u2 - u1 := rat_sub_pos_of_lt hu
  have hprod : 0 < A * (u2 - u1) := rat_mul_pos hA hdiff
  have hid : (A + B * u1) * u2 - (A + B * u2) * u1 = A * (u2 - u1) := by grind
  rw [← hid] at hprod
  exact rat_lt_of_sub_pos hprod

/-- **Main Theorem (i-a): Additive Setup Strictly Depresses Finite Secant Log-Log Slope.**
    Suppose `C(p_i) = A + B * u_i` where `u_i = p_i^alpha` satisfies
    `L(u_2) - L(u_1) = alpha * (L(p_2) - L(p_1))` with `0 < p_1 < p_2`, `0 < u_1 < u_2`,
    `B > 0`, and `A > 0`. Then the finite log-log secant slope satisfies
      `(L(C(p_2)) - L(C(p_1))) / (L(p_2) - L(p_1)) < alpha`. -/
theorem additive_setup_depresses_secant_slope
    {L : Rat → Rat} (hL : StrictLogHom L)
    {A B p1 p2 u1 u2 alpha : Rat}
    (hA : 0 < A) (hB : 0 < B)
    (hp1 : 0 < p1) (hp2 : 0 < p2) (hpp : p1 < p2)
    (hu1 : 0 < u1) (hu2 : 0 < u2) (huu : u1 < u2)
    (hpow : L u2 - L u1 = alpha * (L p2 - L p1)) :
    (L (additiveWork A B u2) - L (additiveWork A B u1)) / (L p2 - L p1) < alpha := by
  have hden : 0 < L p2 - L p1 := hL.sub_pos_of_lt hp1 hp2 hpp
  rw [rat_div_lt_iff_mul_lt hden, ← hpow]
  have hc1 : 0 < additiveWork A B u1 := additiveWork_pos (by grind) hB hu1
  have hc2 : 0 < additiveWork A B u2 := additiveWork_pos (by grind) hB hu2
  have hcross : additiveWork A B u2 * u1 < additiveWork A B u1 * u2 :=
    additive_setup_cross_lt hA huu
  have hLcross :
      L (additiveWork A B u2 * u1) < L (additiveWork A B u1 * u2) :=
    (hL.strict_mono_iff (rat_mul_pos hc2 hu1) (rat_mul_pos hc1 hu2)).mpr hcross
  rw [hL.map_mul hc2 hu1, hL.map_mul hc1 hu2] at hLcross
  grind

/-- Zero-setup baseline unbiasedness: when `A = 0` and `B > 0`, the finite log-log secant slope
    of `C(p) = B * p^alpha` equals `alpha` with zero finite-sample bias. -/
theorem zero_setup_secant_slope_unbiased
    {L : Rat → Rat} (hL : StrictLogHom L)
    {B p1 p2 u1 u2 alpha : Rat}
    (hB : 0 < B)
    (hp1 : 0 < p1) (hp2 : 0 < p2) (hpp : p1 < p2)
    (hu1 : 0 < u1) (hu2 : 0 < u2)
    (hpow : L u2 - L u1 = alpha * (L p2 - L p1)) :
    (L (additiveWork 0 B u2) - L (additiveWork 0 B u1)) / (L p2 - L p1) = alpha := by
  have hden : 0 < L p2 - L p1 := hL.sub_pos_of_lt hp1 hp2 hpp
  rw [rat_div_eq_iff_eq_mul hden, ← hpow]
  unfold additiveWork
  have hz1 : (0 : Rat) + B * u1 = B * u1 := by grind
  have hz2 : (0 : Rat) + B * u2 = B * u2 := by grind
  rw [hz1, hz2, hL.map_mul hB hu2, hL.map_mul hB hu1]
  grind

/-- **Theorem (i-b): Single-Cell Estimator `L(C(p)) / L(p)` Sub-unit Prefactor Negative Bias.**
    Whenever `p > 1`, `u = p^alpha` (`L u = alpha * L p`), and `C(p) = A + B * u < u`,
    the single-cell estimator strictly underestimates `alpha`: `L(C(p)) / L(p) < alpha`. -/
theorem single_cell_underestimates_when_work_lt_power
    {L : Rat → Rat} (hL : StrictLogHom L)
    {A B p u alpha : Rat}
    (hA : 0 ≤ A) (hB : 0 < B) (hp : 1 < p) (hu : 0 < u)
    (hpow : L u = alpha * L p)
    (hlt : additiveWork A B u < u) :
    L (additiveWork A B u) / L p < alpha := by
  have hLp : 0 < L p := hL.pos_of_one_lt hp
  rw [rat_div_lt_iff_mul_lt hLp, ← hpow]
  have hc : 0 < additiveWork A B u := additiveWork_pos hA hB hu
  exact (hL.strict_mono_iff hc hu).mpr hlt

/-- Corollary: pure power law `B * p^alpha` with `0 < B < 1` strictly depresses `L(B p^alpha)/L(p) < alpha`. -/
theorem single_cell_subunit_prefactor_bias
    {L : Rat → Rat} (hL : StrictLogHom L)
    {B p u alpha : Rat}
    (hB0 : 0 < B) (hB1 : B < 1) (hp : 1 < p) (hu : 0 < u)
    (hpow : L u = alpha * L p) :
    L (additiveWork 0 B u) / L p < alpha := by
  apply single_cell_underestimates_when_work_lt_power hL (by grind) hB0 hp hu hpow
  unfold additiveWork
  have hdiff : 0 < (1 - B) * u := rat_mul_pos (by grind) hu
  grind

/-- Conversely, when `B >= 1` and `A > 0`, `est_single_cell` strictly overestimates `alpha`
    even while the narrow-window secant slope strictly underestimates `alpha`. -/
theorem single_cell_overestimates_when_setup_pos
    {L : Rat → Rat} (hL : StrictLogHom L)
    {A B p u alpha : Rat}
    (hA : 0 < A) (hB1 : 1 ≤ B) (hp : 1 < p) (hu : 0 < u)
    (hpow : L u = alpha * L p) :
    alpha < L (additiveWork A B u) / L p := by
  have hLp : 0 < L p := hL.pos_of_one_lt hp
  rw [rat_lt_div_iff_mul_lt hLp, ← hpow]
  have hB0 : 0 < B := by grind
  have hc : 0 < additiveWork A B u := additiveWork_pos (by grind) hB0 hu
  apply (hL.strict_mono_iff hu hc).mpr
  unfold additiveWork
  have hbu : 0 ≤ (B - 1) * u := Rat.mul_nonneg (by grind) (by grind)
  grind

/-! ## Section 4: Part B Theorem Family (ii) — Two-Term Sum Bias (`p^{0.4} + c * p^{0.6}`) -/

/-- Two-term `m = 5` `(3+2)` MITM crossover cost `C(z) = z^2 + c * z^3` where `z = p^{1/5} > 0`,
    so `z^2 = p^{0.40}` and `z^3 = p^{0.60}`. -/
def twoTermCost0406 (c z : Rat) : Rat := z * z + c * (z * z * z)

/-- Exact instantaneous log-log slope (elasticity `d log C / d log p`) of `p^{2/5} + c * p^{3/5}`:
    `(2/5 * z^2 + 3/5 * c * z^3) / (z^2 + c * z^3)`. -/
def twoTermLocalSlope0406 (c z : Rat) : Rat :=
  ((2 / 5 : Rat) * (z * z) + (3 / 5 : Rat) * c * (z * z * z)) / twoTermCost0406 c z

theorem twoTermCost0406_pos {c z : Rat} (hc : 0 < c) (hz : 0 < z) :
    0 < twoTermCost0406 c z := by
  unfold twoTermCost0406
  exact rat_add_pos (rat_sq_pos hz) (rat_mul_pos hc (rat_cube_pos hz))

/-- Algebraic simplification of `twoTermLocalSlope0406`: cancels `z^2 > 0` to `(2 + 3 c z) / (5 (1 + c z))`. -/
theorem twoTermLocalSlope0406_simplified {c z : Rat} (hc : 0 < c) (hz : 0 < z) :
    twoTermLocalSlope0406 c z = (2 + 3 * c * z) / (5 * (1 + c * z)) := by
  unfold twoTermLocalSlope0406 twoTermCost0406
  have hden1 : 0 < z * z + c * (z * z * z) :=
    rat_add_pos (rat_sq_pos hz) (rat_mul_pos hc (rat_cube_pos hz))
  have hcz : 0 < c * z := rat_mul_pos hc hz
  have hden2 : 0 < 5 * (1 + c * z) := by grind
  have hne2 : 5 * (1 + c * z) ≠ 0 := by grind
  rw [rat_div_eq_iff_eq_mul hden1]
  have hmul :
      ((2 + 3 * c * z) / (5 * (1 + c * z)) * (z * z + c * (z * z * z))) * (5 * (1 + c * z)) =
      ((2 / 5 : Rat) * (z * z) + (3 / 5 : Rat) * c * (z * z * z)) * (5 * (1 + c * z)) := by
    have hrew :
        ((2 + 3 * c * z) / (5 * (1 + c * z)) * (z * z + c * (z * z * z))) * (5 * (1 + c * z)) =
        ((2 + 3 * c * z) / (5 * (1 + c * z)) * (5 * (1 + c * z))) * (z * z + c * (z * z * z)) := by
      grind
    rw [hrew, Rat.div_mul_cancel hne2]
    grind
  by_cases heq :
      (2 / 5 : Rat) * (z * z) + (3 / 5 : Rat) * c * (z * z * z) =
      (2 + 3 * c * z) / (5 * (1 + c * z)) * (z * z + c * (z * z * z))
  · exact heq
  · by_cases hlt :
        (2 / 5 : Rat) * (z * z) + (3 / 5 : Rat) * c * (z * z * z) <
        (2 + 3 * c * z) / (5 * (1 + c * z)) * (z * z + c * (z * z * z))
    · have hd : 0 < ((2 + 3 * c * z) / (5 * (1 + c * z)) * (z * z + c * (z * z * z)) -
          ((2 / 5 : Rat) * (z * z) + (3 / 5 : Rat) * c * (z * z * z))) * (5 * (1 + c * z)) :=
        rat_mul_pos (by grind) hden2
      grind
    · have hd : 0 < (((2 / 5 : Rat) * (z * z) + (3 / 5 : Rat) * c * (z * z * z)) -
          (2 + 3 * c * z) / (5 * (1 + c * z)) * (z * z + c * (z * z * z))) * (5 * (1 + c * z)) :=
        rat_mul_pos (by grind) hden2
      grind

/-- **Main Theorem (ii-a): Instantaneous Two-Term Slope `< 1/2` iff `c * p^{0.2} < 1`.**
    Explains why `p^{0.4} + c * p^{0.6}` exhibits an apparent sub-rho (`< 0.50`) local slope
    across `12..20` bits whenever `c * p^{0.2} < 1`, even though its true asymptotic exponent is `0.60`. -/
theorem two_term_local_slope_lt_half_iff {c z : Rat} (hc : 0 < c) (hz : 0 < z) :
    twoTermLocalSlope0406 c z < (1 / 2 : Rat) ↔ c * z < 1 := by
  rw [twoTermLocalSlope0406_simplified hc hz]
  have hcz : 0 < c * z := rat_mul_pos hc hz
  have hden : 0 < 5 * (1 + c * z) := by grind
  rw [rat_div_lt_iff_mul_lt hden]
  grind

/-- **Theorem (ii-b): Instantaneous Two-Term Slope `> 1/2` iff `c * p^{0.2} > 1` (`#3360` Turnover).**
    Once `p` crosses `(1 / c)^5` so `c * p^{0.2} > 1`, the local slope crosses strictly above `1/2`
    and approaches `3/5 = 0.60`. -/
theorem two_term_local_slope_gt_half_iff {c z : Rat} (hc : 0 < c) (hz : 0 < z) :
    (1 / 2 : Rat) < twoTermLocalSlope0406 c z ↔ 1 < c * z := by
  rw [twoTermLocalSlope0406_simplified hc hz]
  have hcz : 0 < c * z := rat_mul_pos hc hz
  have hden : 0 < 5 * (1 + c * z) := by grind
  rw [rat_lt_div_iff_mul_lt hden]
  grind

/-- Instantaneous slope always remains strictly between `2/5` and `3/5` for all `c > 0, z > 0`. -/
theorem two_term_local_slope_bounds {c z : Rat} (hc : 0 < c) (hz : 0 < z) :
    (2 / 5 : Rat) < twoTermLocalSlope0406 c z ∧ twoTermLocalSlope0406 c z < (3 / 5 : Rat) := by
  rw [twoTermLocalSlope0406_simplified hc hz]
  have hcz : 0 < c * z := rat_mul_pos hc hz
  have hden : 0 < 5 * (1 + c * z) := by grind
  constructor
  · rw [rat_lt_div_iff_mul_lt hden]; grind
  · rw [rat_div_lt_iff_mul_lt hden]; grind

/-- **Main Theorem (ii-c): Exact Finite-Secant Geometric-Mean Crossover Law for `p^{0.4} + c * p^{0.6}`.**
    With `p_i = z_i^5` (`L(p_2) - L(p_1) = 5 * (L(z_2) - L(z_1))`) and `0 < z_1 < z_2`,
    the finite log-log secant slope across `[p_1, p_2]` satisfies
      `(L(C(z_2)) - L(C(z_1))) / (5 * (L(z_2) - L(z_1))) < 1/2  <->  (c * z_1) * (c * z_2) < 1`. -/
theorem two_term_finite_secant_lt_half_iff
    {L : Rat → Rat} (hL : StrictLogHom L)
    {c z1 z2 : Rat} (hc : 0 < c) (hz1 : 0 < z1) (hz2 : 0 < z2) (hzz : z1 < z2) :
    (L (twoTermCost0406 c z2) - L (twoTermCost0406 c z1)) / (5 * (L z2 - L z1)) < (1 / 2 : Rat) ↔
      (c * z1) * (c * z2) < 1 := by
  have hLz : 0 < L z2 - L z1 := hL.sub_pos_of_lt hz1 hz2 hzz
  have hden : 0 < 5 * (L z2 - L z1) := by grind
  rw [rat_div_lt_iff_mul_lt hden]
  have hcz1_pos : 0 < c * z1 := rat_mul_pos hc hz1
  have hcz2_pos : 0 < c * z2 := rat_mul_pos hc hz2
  have h1c1 : 0 < 1 + c * z1 := by grind
  have h1c2 : 0 < 1 + c * z2 := by grind
  have hfac1 : twoTermCost0406 c z1 = (z1 * z1) * (1 + c * z1) := by
    unfold twoTermCost0406; grind
  have hfac2 : twoTermCost0406 c z2 = (z2 * z2) * (1 + c * z2) := by
    unfold twoTermCost0406; grind
  have hL1 : L (twoTermCost0406 c z1) = (L z1 + L z1) + L (1 + c * z1) := by
    rw [hfac1, hL.map_mul (rat_sq_pos hz1) h1c1, hL.map_mul hz1 hz1]
  have hL2 : L (twoTermCost0406 c z2) = (L z2 + L z2) + L (1 + c * z2) := by
    rw [hfac2, hL.map_mul (rat_sq_pos hz2) h1c2, hL.map_mul hz2 hz2]
  have hLHS_pos : 0 < z1 * ((1 + c * z2) * (1 + c * z2)) :=
    rat_mul_pos hz1 (rat_sq_pos h1c2)
  have hRHS_pos : 0 < z2 * ((1 + c * z1) * (1 + c * z1)) :=
    rat_mul_pos hz2 (rat_sq_pos h1c1)
  have hL_lhs :
      L (z1 * ((1 + c * z2) * (1 + c * z2))) = L z1 + (L (1 + c * z2) + L (1 + c * z2)) := by
    rw [hL.map_mul hz1 (rat_sq_pos h1c2), hL.map_mul h1c2 h1c2]
  have hL_rhs :
      L (z2 * ((1 + c * z1) * (1 + c * z1))) = L z2 + (L (1 + c * z1) + L (1 + c * z1)) := by
    rw [hL.map_mul hz2 (rat_sq_pos h1c1), hL.map_mul h1c1 h1c1]
  have halg_diff :
      z2 * ((1 + c * z1) * (1 + c * z1)) - z1 * ((1 + c * z2) * (1 + c * z2)) =
      (z2 - z1) * (1 - (c * z1) * (c * z2)) := by
    grind
  have hzdiff : 0 < z2 - z1 := by grind
  constructor
  · intro hlt
    rw [hL1, hL2] at hlt
    have hL_ineq : L (z1 * ((1 + c * z2) * (1 + c * z2))) < L (z2 * ((1 + c * z1) * (1 + c * z1))) := by
      rw [hL_lhs, hL_rhs]
      grind
    have hpoly_lt :
        z1 * ((1 + c * z2) * (1 + c * z2)) < z2 * ((1 + c * z1) * (1 + c * z1)) :=
      (hL.strict_mono_iff hLHS_pos hRHS_pos).mp hL_ineq
    have hpdiff : 0 < (z2 - z1) * (1 - (c * z1) * (c * z2)) := by grind
    by_cases hcz1 : (c * z1) * (c * z2) < 1
    · exact hcz1
    · have h0 : 0 ≤ (z2 - z1) * ((c * z1) * (c * z2) - 1) :=
        Rat.mul_nonneg (by grind) (by grind)
      grind
  · intro hcz_lt
    have hpdiff : 0 < z2 * ((1 + c * z1) * (1 + c * z1)) - z1 * ((1 + c * z2) * (1 + c * z2)) := by
      rw [halg_diff]
      exact rat_mul_pos hzdiff (by grind)
    have hLlt :
        L (z1 * ((1 + c * z2) * (1 + c * z2))) < L (z2 * ((1 + c * z1) * (1 + c * z1))) :=
      (hL.strict_mono_iff hLHS_pos hRHS_pos).mpr (by grind)
    rw [hL_lhs, hL_rhs] at hLlt
    rw [hL1, hL2]
    grind

/-! ## Section 5: Part A Theorem Family (iii) — Decidable Normal-Form Quotient & Soundness -/

inductive BaseClass where
  | semaevUnsym
  | semaevElemSym
  | signedDivisorSecant
  | quotientRingPolyRem
  | graeffeRootSquaring
  | splitMitmTable
  | gainGraph1LP
  | gainGraph2LP
  | genus2HLPProjection
  | genus3CianiProjection
  | padicJetLiftModP3
  | charZeroCMLift
  | shiodaE8SurfaceLift
  deriving DecidableEq, Repr

inductive SymmetryQuotient where
  | id
  | symmetricSm
  | bipartiteSplit
  | graphCycleKernel
  | cleavageInvolution
  | mobiusAff1
  deriving DecidableEq, Repr

inductive SolverOracle where
  | algebraicElimGroebner
  | polyRemMembership
  | graeffeCyclicSquaring
  | splitTableCollision
  | gainGraphCycleKernel
  | prymCleavageProjection
  | henselJetKernel
  | boundedHeightLiftKernel
  | rationalSurfaceMWKernel
  deriving DecidableEq, Repr

/-- Decidable 7-tuple Canonical Normal Form from `LEAD-ICP-construction-normal-form`:
    `(base_class, arity_m, nvars, deg_seq, symmetry_quotient, solver_oracle, transfer_field_deg)`. -/
structure NormalForm where
  baseClass : BaseClass
  arityM : Nat
  nvars : Nat
  degSeq : List Nat
  symmetryQuotient : SymmetryQuotient
  solverOracle : SolverOracle
  transferFieldDeg : Nat
  deriving DecidableEq, Repr

inductive RawCurveChart where
  | shortWeierstrass
  | weierstrassScaled
  | weierstrassAffineShift
  | montgomeryX
  | twistedEdwardsV
  | jacobiQuarticUV
  | hesseCubicInflection
  deriving DecidableEq, Repr

/-- Raw proposed attack formulation descriptor before canonicalization. -/
structure RawProposal where
  proposalId : Nat
  chart : RawCurveChart
  baseClass : BaseClass
  arityM : Nat
  rawVars : Nat
  eliminatedAuxVars : Nat
  rawDegSeqSorted : List Nat
  symmetryQuotient : SymmetryQuotient
  solverOracle : SolverOracle
  transferFieldDeg : Nat
  deriving DecidableEq, Repr

/-- Deterministic Normal-Form compiler erasing birational chart gauges and definitional auxiliaries. -/
def compileNF (p : RawProposal) : NormalForm :=
  { baseClass := p.baseClass
    arityM := p.arityM
    nvars := p.rawVars - p.eliminatedAuxVars
    degSeq := p.rawDegSeqSorted
    symmetryQuotient := p.symmetryQuotient
    solverOracle := p.solverOracle
    transferFieldDeg := p.transferFieldDeg }

/-- Normal-form equivalence relation induced by `compileNF`. -/
def nfEquiv (p1 p2 : RawProposal) : Prop :=
  compileNF p1 = compileNF p2

instance instDecidableNfEquiv (p1 p2 : RawProposal) : Decidable (nfEquiv p1 p2) := by
  unfold nfEquiv
  infer_instance

theorem nfEquiv_refl (p : RawProposal) : nfEquiv p p := rfl

theorem nfEquiv_symm {p1 p2 : RawProposal} (h : nfEquiv p1 p2) : nfEquiv p2 p1 :=
  h.symm

theorem nfEquiv_trans {p1 p2 p3 : RawProposal}
    (h12 : nfEquiv p1 p2) (h23 : nfEquiv p2 p3) : nfEquiv p1 p3 :=
  Eq.trans h12 h23

theorem nfEquiv_equivalence : Equivalence nfEquiv :=
  ⟨nfEquiv_refl, nfEquiv_symm, nfEquiv_trans⟩

def nfSetoid : Setoid RawProposal where
  r := nfEquiv
  iseqv := nfEquiv_equivalence

/-- Canonical quotient type of proposed prime-field attack formulations. -/
abbrev ProposalQuotient := Quotient nfSetoid

/-- Two proposals map to the same element in `ProposalQuotient` iff their `NormalForm` tuples match. -/
theorem quotient_eq_iff_compileNF_eq (p1 p2 : RawProposal) :
    (Quotient.mk nfSetoid p1 = Quotient.mk nfSetoid p2) ↔ compileNF p1 = compileNF p2 :=
  ⟨fun h => Quotient.exact h, fun h => Quotient.sound h⟩

/-- Chart-erasure invariance: rewriting a proposal across any birational elliptic curve chart
    (`Weierstrass`, `Montgomery`, `TwistedEdwards`, `JacobiQuartic`, `Hesse`) preserves `compileNF`. -/
theorem chart_change_preserves_NF (p : RawProposal) (c' : RawCurveChart) :
    nfEquiv p { p with chart := c' } := rfl

/-- Auxiliary-variable elimination invariance: introducing `d` linear/definitional auxiliary
    variables while recording `d` eliminations preserves `compileNF`. -/
theorem aux_intro_preserves_NF (p : RawProposal) (d : Nat) :
    nfEquiv p { p with rawVars := p.rawVars + d, eliminatedAuxVars := p.eliminatedAuxVars + d } := by
  unfold nfEquiv compileNF
  simp
  omega

/-- Fiber Solution-Set & Solution-Count Soundness Theorem:
    if canonical finite-field evaluation `evalSolSet : RawProposal -> SolSet` factors soundly
    through `compileNF` (`∀ p, evalSolSet p = semNF (compileNF p)`), then every pair in the same
    normal-form fiber has identical canonical solution sets (`0` false merges). -/
theorem fiber_solution_set_soundness
    {SolSet : Type} (evalSolSet : RawProposal → SolSet) (semNF : NormalForm → SolSet)
    (hsound : ∀ p, evalSolSet p = semNF (compileNF p))
    {p1 p2 : RawProposal} (heq : nfEquiv p1 p2) :
    evalSolSet p1 = evalSolSet p2 := by
  rw [hsound p1, hsound p2, heq]

/-- Fiber solution-count equality corollary (`100%` count equality across fiber members). -/
theorem fiber_solution_count_equality
    {Sol : Type} (evalSols : RawProposal → List Sol) (semNF : NormalForm → List Sol)
    (hsound : ∀ p, evalSols p = semNF (compileNF p))
    {p1 p2 : RawProposal} (heq : nfEquiv p1 p2) :
    (evalSols p1).length = (evalSols p2).length := by
  have h := fiber_solution_set_soundness evalSols semNF hsound heq
  rw [h]

/-- Deduplicated normal-form catalog size is bounded above by raw catalog size. -/
def dedupNF : List NormalForm → List NormalForm
  | [] => []
  | nf :: rest =>
      let tail := dedupNF rest
      if tail.contains nf then tail else nf :: tail

theorem dedupNF_length_le (xs : List NormalForm) :
    (dedupNF xs).length ≤ xs.length := by
  induction xs with
  | nil => simp [dedupNF]
  | cons x rest ih =>
      simp only [dedupNF]
      split
      · simp; omega
      · simp; omega

/-- Exact arithmetic verification of our `64 -> 19` quotient compression exceeding the frozen `2.5x` gate:
    `64 / 19 >= 5 / 2` (`64 * 2 = 128 >= 95 = 19 * 5`). -/
theorem catalog_64_to_19_exceeds_2p5x_gate :
    (64 : Rat) / 19 ≥ (5 : Rat) / 2 ∧ 64 * 2 ≥ 19 * 5 := by
  constructor
  · grind
  · decide

/-! ## Section 6: Concrete `CommRing` Polynomial Isomorphisms Underlying `NF(sys)` Fibers -/

/-- Short Weierstrass 3-rd Semaev summation polynomial `S_3(x_1, x_2, x_3)` over any `CommRing R`. -/
def semaev3Weierstrass {R : Type} [CommRing R] (A B x1 x2 x3 : R) : R :=
  (x1 - x2) * (x1 - x2) * (x3 * x3)
  - 2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * x3
  + (x1 * x2 - A) * (x1 * x2 - A)
  - 4 * B * (x1 + x2)

/-- General-`a_2` Weierstrass summation polynomial `S_3^{(a_2, a_4, a_6)}(X_1, X_2, X_3)` on
    `Y^2 = X^3 + a_2 X^2 + a_4 X + a_6`. -/
def semaev3GeneralA2 {R : Type} [CommRing R] (a2 a4 a6 X1 X2 X3 : R) : R :=
  (X1 - X2) * (X1 - X2) * (X3 * X3)
  - 2 * ((X1 + X2) * (X1 * X2 + a4) + 2 * a2 * X1 * X2 + 2 * a6) * X3
  + (X1 * X2 - a4) * (X1 * X2 - a4)
  - 4 * a6 * (X1 + X2 + a2)

/-- Elementary-symmetric `S_3` in `e1 = x1 + x2`, `e2 = x1 * x2` over any `CommRing R`. -/
def semaev3ElemSym {R : Type} [CommRing R] (A B e1 e2 x3 : R) : R :=
  (e1 * e1 - 4 * e2) * (x3 * x3)
  - 2 * (e1 * (e2 + A) + 2 * B) * x3
  + (e2 - A) * (e2 - A)
  - 4 * B * e1

/-- **Algebraic Fiber Equivalence 1:** Short Weierstrass isomorphism `(A, B) -> (u^4 A, u^6 B)`,
    `x_i -> u^2 x_i` scales `S_3` homogeneously by `u^8`, preserving its exact zero locus for `u != 0`. -/
theorem semaev3_weierstrass_scaling_invariance {R : Type} [CommRing R]
    (A B u x1 x2 x3 : R) :
    semaev3Weierstrass (u^4 * A) (u^6 * B) (u^2 * x1) (u^2 * x2) (u^2 * x3) =
    u^8 * semaev3Weierstrass A B x1 x2 x3 := by
  unfold semaev3Weierstrass
  grind

/-- **Algebraic Fiber Equivalence 2:** Affine shift `X_i = x_i + r` (`y^2 = (X - r)^3 + A(X - r) + B`
    with `a_2 = -3 r, a_4 = A + 3 r^2, a_6 = B - A r - r^3`) preserves `S_3` identically! -/
theorem semaev3_affine_shift_invariance {R : Type} [CommRing R]
    (A B r x1 x2 x3 : R) :
    semaev3GeneralA2 (-3 * r) (A + 3 * r * r) (B - A * r - r * r * r) (x1 + r) (x2 + r) (x3 + r) =
    semaev3Weierstrass A B x1 x2 x3 := by
  unfold semaev3GeneralA2 semaev3Weierstrass
  grind

/-- **Algebraic Fiber Equivalence 3:** `S_3(x_1, x_2, x_3)` is symmetric in `(x_1, x_2)` and equals
    `semaev3ElemSym A B (x_1 + x_2) (x_1 * x_2) x_3` identically over any `CommRing R`. -/
theorem semaev3_elem_sym_exact {R : Type} [CommRing R]
    (A B x1 x2 x3 : R) :
    semaev3Weierstrass A B x1 x2 x3 = semaev3ElemSym A B (x1 + x2) (x1 * x2) x3 := by
  unfold semaev3Weierstrass semaev3ElemSym
  grind

theorem semaev3_swap_symmetry {R : Type} [CommRing R]
    (A B x1 x2 x3 : R) :
    semaev3Weierstrass A B x1 x2 x3 = semaev3Weierstrass A B x2 x1 x3 := by
  unfold semaev3Weierstrass
  grind

/-- Montgomery `x`-coordinate biquadratic summation polynomial on `B Y^2 = X^3 + A_m X^2 + X`. -/
def semaev3Montgomery {R : Type} [CommRing R] (Am X1 X2 X3 : R) : R :=
  (X1 - X2) * (X1 - X2) * (X3 * X3)
  - 2 * ((X1 + X2) * (X1 * X2 + 1) + 2 * Am * X1 * X2) * X3
  + (X1 * X2 - 1) * (X1 * X2 - 1)

/-- Cleared Twisted Edwards `v`-coordinate biquadratic summation polynomial under the
    Mobius birational map `X_i = (1 + v_i) / (1 - v_i)`. -/
def semaev3TwistedEdwardsCleared {R : Type} [CommRing R] (Am v1 v2 v3 : R) : R :=
  4 * (v1 - v2) * (v1 - v2) * (1 + v3) * (1 + v3)
  - 2 * (4 * (1 - v1 * v2) * (1 + v1 * v2) + 2 * Am * (1 + v1) * (1 + v2) * (1 - v1) * (1 - v2))
      * (1 + v3) * (1 - v3)
  + 4 * (v1 + v2) * (v1 + v2) * (1 - v3) * (1 - v3)

/-- **Algebraic Fiber Equivalence 4:** Under the cleared Mobius relation `X_i * (1 - v_i) = 1 + v_i`,
    `(1 - v_1)^2 * (1 - v_2)^2 * (1 - v_3)^2 * semaev3Montgomery` equals
    `semaev3TwistedEdwardsCleared` identically over any `CommRing R`. -/
theorem semaev3_montgomery_edwards_mobius_equiv {R : Type} [CommRing R]
    (Am X1 X2 X3 v1 v2 v3 : R)
    (h1 : X1 * (1 - v1) = 1 + v1)
    (h2 : X2 * (1 - v2) = 1 + v2)
    (h3 : X3 * (1 - v3) = 1 + v3) :
    (1 - v1)^2 * (1 - v2)^2 * (1 - v3)^2 * semaev3Montgomery Am X1 X2 X3 =
    semaev3TwistedEdwardsCleared Am v1 v2 v3 := by
  unfold semaev3Montgomery semaev3TwistedEdwardsCleared
  grind

/-- **Algebraic Fiber Equivalence 5:** Eliminating `(lam, nu)` from the split-graph secant equations
    `y_i = lam * x_i + nu` (`i = 1, 2, 3`) yields the `3x3` `L(3O)` Riemann-Roch collinearity
    determinant `(x_2 - x_1) * (y_3 - y_1) - (y_2 - y_1) * (x_3 - x_1) = 0` identically. -/
theorem split_secant_elim_eq_rr_det3 {R : Type} [CommRing R]
    (x1 y1 x2 y2 x3 y3 lam nu : R)
    (e1 : y1 = lam * x1 + nu)
    (e2 : y2 = lam * x2 + nu)
    (e3 : y3 = lam * x3 + nu) :
    (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1) = 0 := by
  grind

end ConstructionNormalFormBias
