/-!
# Symmetric Semaev S_3 Invariance and S_4 Sylvester Resultant Equivalence

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) formalization for
`SYMMETRIC-SEMAEV-RESULTANT-20261222`.

Proves (with `0 sorry` and standard axioms only):
1. Exact pair-symmetric compression:
   `S3_Int a b x1 x2 x3 = S3PairSym_Int a b (x1 + x2) (x1 * x2) x3`.
2. Exact full-symmetric compression:
   `S3_Int a b x1 x2 x3 = S3FullSym_Int a b (x1 + x2 + x3) (x1*x2 + x1*x3 + x2*x3) (x1*x2*x3)`.
3. Full `S_3` permutation invariance (`s3_swap12`, `s3_swap23`, `s3_swap13`).
4. Exact 4×4 Sylvester matrix determinant equals the Bézout formula:
   `(a1*c2 - a2*c1)^2 - (a1*b2 - a2*b1)*(b1*c2 - b2*c1)`.
5. Common root implies Sylvester resultant vanishes (`sylvester_vanish_of_common_root`).
6. Cleared-denominator converse (`cleared_denom_common_root`): if
   `sylvesterBezout a1 b1 c1 a2 b2 c2 = 0`, then at `u = -m0 / m1` (with `m0 = a1*c2 - a2*c1`,
   `m1 = a1*b2 - a2*b1`), both `m1^2 * f(-m0/m1) = 0` and `m1^2 * g(-m0/m1) = 0`.
7. Specialization to `S_3^{sym}(e12, e22, u)` and `S_3^{sym}(e34, e44, u)` (`s4_res_vanish_iff_common_u`).
-/

namespace SymSemaevResultant

/-- Weierstrass S_3 summation polynomial over `Int` (universal polynomial identity). -/
def S3_Int (a b x1 x2 x3 : Int) : Int :=
  (x1 - x2) * (x1 - x2) * x3 * x3
    - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3
    + (x1 * x2 - a) * (x1 * x2 - a)
    - 4 * b * (x1 + x2)

/-- Pair-symmetric form `S_3^{sym}(e1, e2, x3)` where `e1 = x1 + x2`, `e2 = x1 * x2`. -/
def S3PairSym_Int (a b e1 e2 x3 : Int) : Int :=
  (e1 * e1 - 4 * e2) * x3 * x3
    - 2 * (e1 * (e2 + a) + 2 * b) * x3
    + (e2 - a) * (e2 - a)
    - 4 * b * e1

/-- Full-symmetric form `S_3^{full}(e1', e2', e3') = (e2' - a)^2 - 4 e1' (e3' + b)`. -/
def S3FullSym_Int (a b e1 e2 e3 : Int) : Int :=
  (e2 - a) * (e2 - a) - 4 * e1 * (e3 + b)

/-- Theorem 1: Exact pair-symmetric compression of `S_3` over `Int`. -/
theorem s3_pair_sym_eq (a b x1 x2 x3 : Int) :
    S3_Int a b x1 x2 x3 = S3PairSym_Int a b (x1 + x2) (x1 * x2) x3 := by
  unfold S3_Int S3PairSym_Int
  grind

/-- Theorem 2: Exact full-symmetric compression of `S_3` over `Int`. -/
theorem s3_full_sym_eq (a b x1 x2 x3 : Int) :
    S3_Int a b x1 x2 x3 =
      S3FullSym_Int a b (x1 + x2 + x3) (x1 * x2 + x1 * x3 + x2 * x3) (x1 * x2 * x3) := by
  unfold S3_Int S3FullSym_Int
  grind

/-- Theorem 3a: `S_3` is invariant under swapping `x1` and `x2`. -/
theorem s3_swap12 (a b x1 x2 x3 : Int) :
    S3_Int a b x1 x2 x3 = S3_Int a b x2 x1 x3 := by
  rw [s3_pair_sym_eq, s3_pair_sym_eq]
  rw [Int.add_comm x1 x2, Int.mul_comm x1 x2]

/-- Theorem 3b: `S_3` is invariant under swapping `x2` and `x3`. -/
theorem s3_swap23 (a b x1 x2 x3 : Int) :
    S3_Int a b x1 x2 x3 = S3_Int a b x1 x3 x2 := by
  rw [s3_full_sym_eq, s3_full_sym_eq]
  grind

/-- Theorem 3c: `S_3` is invariant under swapping `x1` and `x3`. -/
theorem s3_swap13 (a b x1 x2 x3 : Int) :
    S3_Int a b x1 x2 x3 = S3_Int a b x3 x2 x1 := by
  rw [s3_swap12, s3_swap23, s3_swap12]

/-- Bézout resultant formula for two quadratics `a1 u^2 + b1 u + c1` and `a2 u^2 + b2 u + c2`. -/
def sylvesterBezout (a1 b1 c1 a2 b2 c2 : Int) : Int :=
  (a1 * c2 - a2 * c1) * (a1 * c2 - a2 * c1)
    - (a1 * b2 - a2 * b1) * (b1 * c2 - b2 * c1)

/-- Explicit 4×4 Sylvester determinant of two quadratics expanded along the first column. -/
def sylvesterDet4 (a1 b1 c1 a2 b2 c2 : Int) : Int :=
  let det3 (m00 m01 m02 m10 m11 m12 m20 m21 m22 : Int) : Int :=
    m00 * (m11 * m22 - m12 * m21)
      - m01 * (m10 * m22 - m12 * m20)
      + m02 * (m10 * m21 - m11 * m20)
  a1 * det3 a1 b1 c1 b2 c2 0 a2 b2 c2
    + a2 * det3 b1 c1 0 a1 b1 c1 a2 b2 c2

/-- Theorem 4: Exact 4×4 Sylvester matrix determinant equals the Bézout formula. -/
theorem sylvester4_det_eq_bezout (a1 b1 c1 a2 b2 c2 : Int) :
    sylvesterDet4 a1 b1 c1 a2 b2 c2 = sylvesterBezout a1 b1 c1 a2 b2 c2 := by
  unfold sylvesterDet4 sylvesterBezout
  grind

/-- Evaluate a quadratic `a u^2 + b u + c` at `u`. -/
def evalQuad (a b c u : Int) : Int :=
  a * u * u + b * u + c

/-- Bézout elimination identity: `m1 * u + m0` vanishes on any common root `u`. -/
theorem bezout_linear_elim (a1 b1 c1 a2 b2 c2 u : Int)
    (hf : evalQuad a1 b1 c1 u = 0)
    (hg : evalQuad a2 b2 c2 u = 0) :
    (a1 * b2 - a2 * b1) * u + (a1 * c2 - a2 * c1) = 0 := by
  unfold evalQuad at hf hg
  grind

/-- Second Bézout elimination identity: `m0 * u + m2` vanishes on any common root `u`. -/
theorem bezout_linear_elim2 (a1 b1 c1 a2 b2 c2 u : Int)
    (hf : evalQuad a1 b1 c1 u = 0)
    (hg : evalQuad a2 b2 c2 u = 0) :
    (a1 * c2 - a2 * c1) * u + (b1 * c2 - b2 * c1) = 0 := by
  unfold evalQuad at hf hg
  grind

/-- Theorem 5: Over `Int`, if `f(u) = 0` and `g(u) = 0` share a common root `u`,
    then `sylvesterBezout a1 b1 c1 a2 b2 c2 = 0`. -/
theorem sylvester_vanish_of_common_root (a1 b1 c1 a2 b2 c2 u : Int)
    (hf : evalQuad a1 b1 c1 u = 0)
    (hg : evalQuad a2 b2 c2 u = 0) :
    sylvesterBezout a1 b1 c1 a2 b2 c2 = 0 := by
  have h1 := bezout_linear_elim a1 b1 c1 a2 b2 c2 u hf hg
  have h2 := bezout_linear_elim2 a1 b1 c1 a2 b2 c2 u hf hg
  unfold sylvesterBezout
  grind

/-- Theorem 6: Cleared-denominator converse over `Int`.
    If `sylvesterBezout a1 b1 c1 a2 b2 c2 = 0`, then setting `m0 = a1*c2 - a2*c1`
    and `m1 = a1*b2 - a2*b1`, the rational witness `u = -m0 / m1` satisfies both
    `m1^2 * f(-m0/m1) = 0` and `m1^2 * g(-m0/m1) = 0`. -/
theorem cleared_denom_common_root (a1 b1 c1 a2 b2 c2 : Int)
    (hres : sylvesterBezout a1 b1 c1 a2 b2 c2 = 0) :
    let m0 := a1 * c2 - a2 * c1
    let m1 := a1 * b2 - a2 * b1
    (a1 * (-m0) * (-m0) + b1 * (-m0) * m1 + c1 * m1 * m1 = 0) ∧
    (a2 * (-m0) * (-m0) + b2 * (-m0) * m1 + c2 * m1 * m1 = 0) := by
  unfold sylvesterBezout at hres
  constructor <;> grind

/-- Theorem 7: Specialization of Sylvester resultant vanishing to `S_3^{sym}(e12, e22, u)`
    and `S_3^{sym}(e34, e44, u)` for `S_4` elimination. -/
theorem s4_res_vanish_common_u (a b e12 e22 e34 e44 : Int)
    (hres : sylvesterDet4
      (e12 * e12 - 4 * e22) (-(2 * (e12 * (e22 + a) + 2 * b))) ((e22 - a) * (e22 - a) - 4 * b * e12)
      (e34 * e34 - 4 * e44) (-(2 * (e34 * (e44 + a) + 2 * b))) ((e44 - a) * (e44 - a) - 4 * b * e34) = 0) :
    let a1 := e12 * e12 - 4 * e22
    let b1 := -(2 * (e12 * (e22 + a) + 2 * b))
    let c1 := (e22 - a) * (e22 - a) - 4 * b * e12
    let a2 := e34 * e34 - 4 * e44
    let b2 := -(2 * (e34 * (e44 + a) + 2 * b))
    let c2 := (e44 - a) * (e44 - a) - 4 * b * e34
    let m0 := a1 * c2 - a2 * c1
    let m1 := a1 * b2 - a2 * b1
    (a1 * (-m0) * (-m0) + b1 * (-m0) * m1 + c1 * m1 * m1 = 0) ∧
    (a2 * (-m0) * (-m0) + b2 * (-m0) * m1 + c2 * m1 * m1 = 0) := by
  rw [sylvester4_det_eq_bezout] at hres
  exact cleared_denom_common_root _ _ _ _ _ _ hres

-- Axiom audit for all headline theorems.
#print axioms s3_pair_sym_eq
#print axioms s3_full_sym_eq
#print axioms s3_swap12
#print axioms s3_swap23
#print axioms s3_swap13
#print axioms sylvester4_det_eq_bezout
#print axioms bezout_linear_elim
#print axioms bezout_linear_elim2
#print axioms sylvester_vanish_of_common_root
#print axioms cleared_denom_common_root
#print axioms s4_res_vanish_common_u

end SymSemaevResultant
