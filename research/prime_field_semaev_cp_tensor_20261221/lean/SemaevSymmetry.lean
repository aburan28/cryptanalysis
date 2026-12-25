/-
  SemaevSymmetry.lean — Core Lean 4 (zero external dependencies)
  Formalizes the third Semaev summation polynomial S_3(x_1, x_2, x_3) on a
  short Weierstrass elliptic curve y^2 = x^3 + A x + B over any commutative
  ring R:
  1. Full S_3 permutation symmetry (S3_symm_12, S3_symm_23, S3_symm_13)
     and exact elementary-symmetric polynomial representation.
  2. Identical vanishing whenever P_1 + P_2 + P_3 = O for collinear points
     y_i = m x_i + c on y^2 = x^3 + A x + B with x_1 + x_2 + x_3 = m^2
     (in Vieta divisor form, distinct-secant cleared & cancelled forms, and
     tangent doubling form).
  3. Exact 3x3 bilinear matrix representation M_3(x_R) of S_3(x_1, x_2, x_R),
     the closed-form determinant det M_3(x_R) = psi_4_prim(x_R), and the
     exact 2x2 minor syzygy 4 * (4 A^3 + 27 B^2) = 0 ruling out rank <= 1
     on every nonsingular curve over a ring where 2 and 4 A^3 + 27 B^2 are regular.
-/

namespace SemaevSymmetry

open Lean.Grind

/-- Third Semaev summation polynomial on `y^2 = x^3 + A x + B`:
    `S_3(x_1, x_2, x_3) = (x_1 - x_2)^2 x_3^2 - 2((x_1 + x_2)(x_1 x_2 + A) + 2 B) x_3
                          + (x_1 x_2 - A)^2 - 4 B (x_1 + x_2)`. -/
def S3 {R : Type u} [CommRing R] (A B x1 x2 x3 : R) : R :=
  (x1 - x2) * (x1 - x2) * (x3 * x3) -
    2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * x3 +
    ((x1 * x2 - A) * (x1 * x2 - A) - 4 * B * (x1 + x2))

/-- Elementary symmetric polynomials in `(x1, x2, x3)`. -/
def e1 {R : Type u} [CommRing R] (x1 x2 x3 : R) : R := x1 + x2 + x3
def e2 {R : Type u} [CommRing R] (x1 x2 x3 : R) : R := x1 * x2 + x1 * x3 + x2 * x3
def e3 {R : Type u} [CommRing R] (x1 x2 x3 : R) : R := x1 * x2 * x3

/-- `S_3` is symmetric in its first two arguments: `S_3(x_1, x_2, x_3) = S_3(x_2, x_1, x_3)`. -/
theorem S3_symm_12 {R : Type u} [CommRing R] (A B x1 x2 x3 : R) :
    S3 A B x1 x2 x3 = S3 A B x2 x1 x3 := by
  simp only [S3]
  grind

/-- `S_3` is symmetric in its last two arguments: `S_3(x_1, x_2, x_3) = S_3(x_1, x_3, x_2)`. -/
theorem S3_symm_23 {R : Type u} [CommRing R] (A B x1 x2 x3 : R) :
    S3 A B x1 x2 x3 = S3 A B x1 x3 x2 := by
  simp only [S3]
  grind

/-- `S_3` is symmetric in its first and third arguments: `S_3(x_1, x_2, x_3) = S_3(x_3, x_2, x_1)`. -/
theorem S3_symm_13 {R : Type u} [CommRing R] (A B x1 x2 x3 : R) :
    S3 A B x1 x2 x3 = S3 A B x3 x2 x1 := by
  rw [S3_symm_12, S3_symm_23, S3_symm_12]

/-- Exact representation of `S_3` in the elementary symmetric basis `(e_1, e_2, e_3)`:
    `S_3 = e_2^2 - 4 e_1 e_3 - 2 A e_2 - 4 B e_1 + A^2`. -/
theorem S3_eq_elem_symm {R : Type u} [CommRing R] (A B x1 x2 x3 : R) :
    S3 A B x1 x2 x3 =
      e2 x1 x2 x3 * e2 x1 x2 x3 -
      4 * e1 x1 x2 x3 * e3 x1 x2 x3 -
      2 * A * e2 x1 x2 x3 -
      4 * B * e1 x1 x2 x3 +
      A * A := by
  simp only [S3, e1, e2, e3]
  grind

/-- A point `(x, y)` lies on `E: y^2 = x^3 + A x + B`. -/
def OnCurve {R : Type u} [CommRing R] (A B x y : R) : Prop :=
  y * y = x * x * x + A * x + B

/-- Vieta / divisor collinearity: whenever the cubic `x^3 + A x + B - (m x + c)^2`
    splits as `(x - x1)(x - x2)(x - x3)`, i.e. `e1 = m^2`, `e2 = A - 2 m c`,
    and `e3 = c^2 - B`, `S_3(x1, x2, x3)` vanishes identically. -/
theorem S3_zero_of_collinear_vieta {R : Type u} [CommRing R]
    (A B x1 x2 x3 m c : R)
    (he1 : x1 + x2 + x3 = m * m)
    (he2 : x1 * x2 + x1 * x3 + x2 * x3 = A - 2 * m * c)
    (he3 : x1 * x2 * x3 = c * c - B) :
    S3 A B x1 x2 x3 = 0 := by
  rw [S3_eq_elem_symm]
  simp only [e1, e2, e3]
  grind

/-- Secant difference lemma for `(x1, m x1 + c)` and `(x2, m x2 + c)` on `y^2 = x^3 + A x + B`
    with `x1 + x2 + x3 = m^2`: recovers `(x1 - x2) * e_2` and `(x1 - x2) * e_3`. -/
theorem secant_vieta_scaled {R : Type u} [CommRing R]
    (A B x1 x2 x3 y1 y2 m c : R)
    (h1 : OnCurve A B x1 y1)
    (h2 : OnCurve A B x2 y2)
    (hl1 : y1 = m * x1 + c)
    (hl2 : y2 = m * x2 + c)
    (hsum : x1 + x2 + x3 = m * m) :
    (x1 - x2) * (e2 x1 x2 x3) = (x1 - x2) * (A - 2 * m * c) ∧
    (x1 - x2) * (e3 x1 x2 x3) = (x1 - x2) * (c * c - B) := by
  simp only [OnCurve] at h1 h2
  rw [hl1] at h1
  rw [hl2] at h2
  simp only [e2, e3]
  refine ⟨?_, ?_⟩
  · have hdiff : (m * x1 + c) * (m * x1 + c) - (m * x2 + c) * (m * x2 + c) =
        (x1 * x1 * x1 + A * x1 + B) - (x2 * x2 * x2 + A * x2 + B) := by
      rw [h1, h2]
    have hid1 :
        ((m * x1 + c) * (m * x1 + c) - (m * x2 + c) * (m * x2 + c)) -
          ((x1 * x1 * x1 + A * x1 + B) - (x2 * x2 * x2 + A * x2 + B)) =
        (m * m - (x1 + x2 + x3)) * (x1 * x1 - x2 * x2) +
          (x1 - x2) * ((x1 * x2 + x1 * x3 + x2 * x3) - (A - 2 * m * c)) := by
      clear h1 h2 hl1 hl2 hsum hdiff
      grind
    clear h1 h2 hl1 hl2
    grind
  · have hcross : x2 * ((m * x1 + c) * (m * x1 + c)) - x1 * ((m * x2 + c) * (m * x2 + c)) =
        x2 * (x1 * x1 * x1 + A * x1 + B) - x1 * (x2 * x2 * x2 + A * x2 + B) := by
      rw [h1, h2]
    have hid2 :
        (x2 * ((m * x1 + c) * (m * x1 + c)) - x1 * ((m * x2 + c) * (m * x2 + c))) -
          (x2 * (x1 * x1 * x1 + A * x1 + B) - x1 * (x2 * x2 * x2 + A * x2 + B)) =
        (m * m - (x1 + x2 + x3)) * (x1 * x2 * (x1 - x2)) +
          (x1 - x2) * (x1 * x2 * x3 - (c * c - B)) := by
      clear h1 h2 hl1 hl2 hsum hcross
      grind
    clear h1 h2 hl1 hl2
    grind

/-- Pointwise secant collinearity over any commutative ring: if `(x1, m x1 + c)`
    and `(x2, m x2 + c)` lie on `y^2 = x^3 + A x + B` and `x1 + x2 + x3 = m^2`,
    then `(x1 - x2)^2 * S_3(x1, x2, x3) = 0` identically. -/
theorem S3_mul_sq_sub_zero_of_collinear {R : Type u} [CommRing R]
    (A B x1 x2 x3 y1 y2 m c : R)
    (h1 : OnCurve A B x1 y1)
    (h2 : OnCurve A B x2 y2)
    (hl1 : y1 = m * x1 + c)
    (hl2 : y2 = m * x2 + c)
    (hsum : x1 + x2 + x3 = m * m) :
    (x1 - x2) * (x1 - x2) * S3 A B x1 x2 x3 = 0 := by
  obtain ⟨he2s, he3s⟩ := secant_vieta_scaled A B x1 x2 x3 y1 y2 m c h1 h2 hl1 hl2 hsum
  rw [S3_eq_elem_symm]
  have he1 : e1 x1 x2 x3 = m * m := hsum
  have hrew :
      (x1 - x2) * (x1 - x2) *
        (e2 x1 x2 x3 * e2 x1 x2 x3 - 4 * e1 x1 x2 x3 * e3 x1 x2 x3 -
          2 * A * e2 x1 x2 x3 - 4 * B * e1 x1 x2 x3 + A * A) =
      ((x1 - x2) * e2 x1 x2 x3) * ((x1 - x2) * e2 x1 x2 x3) -
      4 * e1 x1 x2 x3 * (x1 - x2) * ((x1 - x2) * e3 x1 x2 x3) -
      2 * A * (x1 - x2) * ((x1 - x2) * e2 x1 x2 x3) -
      4 * B * e1 x1 x2 x3 * (x1 - x2) * (x1 - x2) +
      A * A * (x1 - x2) * (x1 - x2) := by
    grind
  rw [hrew, he2s, he3s, he1]
  grind

/-- Distinct-abscissa collinear points (`x1 - x2` invertible, e.g. `x1 != x2` over
    any field): if `P_i = (x_i, m x_i + c)` lie on `y^2 = x^3 + A x + B` with
    `x1 + x2 + x3 = m^2`, then `S_3(x1, x2, x3) = 0` (and `(x3, m x3 + c)` lies on the curve). -/
theorem S3_zero_of_collinear_distinct {R : Type u} [CommRing R]
    (A B x1 x2 x3 y1 y2 m c inv12 : R)
    (h1 : OnCurve A B x1 y1)
    (h2 : OnCurve A B x2 y2)
    (hl1 : y1 = m * x1 + c)
    (hl2 : y2 = m * x2 + c)
    (hsum : x1 + x2 + x3 = m * m)
    (hinv : (x1 - x2) * inv12 = 1) :
    S3 A B x1 x2 x3 = 0 := by
  have hcleared := S3_mul_sq_sub_zero_of_collinear A B x1 x2 x3 y1 y2 m c h1 h2 hl1 hl2 hsum
  have hcancel :
      inv12 * inv12 * ((x1 - x2) * (x1 - x2) * S3 A B x1 x2 x3) = S3 A B x1 x2 x3 := by
    grind
  rw [← hcancel, hcleared]
  grind

/-- Tangent doubling collinearity (`P_1 = P_2`, `2 P_1 + P_3 = O`): if `(x1, y1)`
    lies on `y^2 = x^3 + A x + B` with tangent line `y = m x + c` (`y1 = m x1 + c`
    and `2 m y1 = 3 x1^2 + A`) and `2 x1 + x3 = m^2`, then `S_3(x1, x1, x3) = 0`. -/
theorem S3_zero_of_tangent_collinear {R : Type u} [CommRing R]
    (A B x1 x3 y1 m c : R)
    (h1 : OnCurve A B x1 y1)
    (hl1 : y1 = m * x1 + c)
    (htan : 2 * m * y1 = 3 * x1 * x1 + A)
    (hsum : 2 * x1 + x3 = m * m) :
    S3 A B x1 x1 x3 = 0 := by
  simp only [OnCurve] at h1
  rw [hl1] at h1 htan
  have he1 : x1 + x1 + x3 = m * m := by grind
  have he2 : x1 * x1 + x1 * x3 + x1 * x3 = A - 2 * m * c := by grind
  have he3 : x1 * x1 * x3 = c * c - B := by grind
  exact S3_zero_of_collinear_vieta A B x1 x1 x3 m c he1 he2 he3

/-- Entries of the `3 x 3` symmetric bilinear matrix `M_3(x_R)` representing
    `S_3(x_1, x_2, x_R) = sum_{i,j=0}^2 M_{i,j}(x_R) x_1^i x_2^j`. -/
def M3_00 {R : Type u} [CommRing R] (A B xR : R) : R := A * A - 4 * B * xR
def M3_01 {R : Type u} [CommRing R] (A B xR : R) : R := -(2 * A * xR + 4 * B)
def M3_02 {R : Type u} [CommRing R] (xR : R) : R := xR * xR
def M3_11 {R : Type u} [CommRing R] (A xR : R) : R := -(2 * xR * xR + 2 * A)
def M3_12 {R : Type u} [CommRing R] (xR : R) : R := -(2 * xR)
def M3_22 {R : Type u} [CommRing R] : R := 1

/-- `S_3(x_1, x_2, x_R)` equals the bilinear quadratic form `(1, x_1, x_1^2) M_3(x_R) (1, x_2, x_2^2)^T`. -/
theorem S3_eq_bilinear_M3 {R : Type u} [CommRing R] (A B x1 x2 xR : R) :
    S3 A B x1 x2 xR =
      M3_00 A B xR + M3_01 A B xR * x2 + M3_02 xR * (x2 * x2) +
      x1 * (M3_01 A B xR + M3_11 A xR * x2 + M3_12 xR * (x2 * x2)) +
      (x1 * x1) * (M3_02 xR + M3_12 xR * x2 + M3_22 * (x2 * x2)) := by
  simp only [S3, M3_00, M3_01, M3_02, M3_11, M3_12, M3_22]
  grind

/-- Exact `3 x 3` determinant of the symmetric matrix `M_3(x_R)`. -/
def detM3 {R : Type u} [CommRing R] (A B xR : R) : R :=
  M3_00 A B xR * (M3_11 A xR * M3_22 - M3_12 xR * M3_12 xR) -
  M3_01 A B xR * (M3_01 A B xR * M3_22 - M3_12 xR * M3_02 xR) +
  M3_02 xR * (M3_01 A B xR * M3_12 xR - M3_11 A xR * M3_02 xR)

/-- Closed-form determinant theorem: `det M_3(x_R)` equals the primitive 4-division
    polynomial `2 x_R^6 + 10 A x_R^4 + 40 B x_R^3 - 10 A^2 x_R^2 - 8 A B x_R - 2 A^3 - 16 B^2`. -/
theorem detM3_eq_primitive_psi4 {R : Type u} [CommRing R] (A B xR : R) :
    detM3 A B xR =
      2 * (xR * xR * xR * xR * xR * xR) +
      10 * A * (xR * xR * xR * xR) +
      40 * B * (xR * xR * xR) -
      10 * (A * A) * (xR * xR) -
      8 * A * B * xR -
      2 * (A * A * A) -
      16 * (B * B) := by
  simp only [detM3, M3_00, M3_01, M3_02, M3_11, M3_12, M3_22]
  grind

/-- Two `2 x 2` minors of `M_3(x_R)` containing `M3_22 = 1`:
    `minor11_22 = -(6 x_R^2 + 2 A)` and `minor02_12 = 2 x_R^3 - 2 A x_R - 4 B`. -/
def minor11_22 {R : Type u} [CommRing R] (A xR : R) : R :=
  M3_11 A xR * M3_22 - M3_12 xR * M3_12 xR

def minor02_12 {R : Type u} [CommRing R] (A B xR : R) : R :=
  M3_01 A B xR * M3_22 - M3_02 xR * M3_12 xR

/-- Exact integer syzygy on two `2 x 2` minors of `M_3(x_R)`: if both vanish, then
    `4 * (4 A^3 + 27 B^2) = 0`, ruling out `rank(M_3(x_R)) <= 1` for every `x_R`
    on every nonsingular curve over a field of characteristic `!= 2`. -/
theorem M3_no_rank_one_of_minors_zero {R : Type u} [CommRing R] (A B xR : R)
    (hm1 : minor11_22 A xR = 0)
    (hm2 : minor02_12 A B xR = 0) :
    4 * (4 * A * A * A + 27 * B * B) = 0 := by
  simp only [minor11_22, minor02_12, M3_11, M3_22, M3_12, M3_01, M3_02] at hm1 hm2
  have hl1 : 8 * A * xR + 12 * B = 0 := by grind
  have hl2 : 8 * A * A - 36 * B * xR = 0 := by grind
  grind

#print axioms S3_symm_12
#print axioms S3_symm_23
#print axioms S3_symm_13
#print axioms S3_eq_elem_symm
#print axioms S3_zero_of_collinear_vieta
#print axioms S3_mul_sq_sub_zero_of_collinear
#print axioms S3_zero_of_collinear_distinct
#print axioms S3_zero_of_tangent_collinear
#print axioms S3_eq_bilinear_M3
#print axioms detM3_eq_primitive_psi4
#print axioms M3_no_rank_one_of_minors_zero

end SemaevSymmetry
