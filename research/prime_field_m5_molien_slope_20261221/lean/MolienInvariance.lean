/-
  MolienInvariance.lean — Core Lean 4 (zero external dependencies)
  Formalizes:
  (i)  The S_2 elementary-symmetric Molien representation of Semaev's third
       summation polynomial S_3(x_1, x_2, x_R) in (s_1 = x_1 + x_2, s_2 = x_1 * x_2)
       over any commutative ring R, together with full S_3 permutation invariance.
  (ii) On j = 0 curves (A = 0, y^2 = x^3 + B), diagonal CM scaling
       (x_1, x_2, x_R) -> (beta * x_1, beta * x_2, beta * x_R) with beta^3 = 1
       multiplies S_3 by beta^4 = beta and preserves the zero locus S_3 == 0.
  (iii) On j = 1728 curves (B = 0, y^2 = x^3 + A x), diagonal CM negation
       (x_1, x_2, x_R) -> (-x_1, -x_2, -x_R) leaves S_3 strictly invariant.
  (iv) Quotient-ring membership soundness at m = 2: divisibility of a polynomial
       f(X) by C(X) = (X - x_1)(X - x_2) = X^2 - s_1 X + s_2 implies f(x_1) = 0
       and f(x_2) = 0.
-/

namespace MolienInvariance

open Lean.Grind

/-- Semaev's third summation polynomial `S_3(x_1, x_2, x_R)` on the short
    Weierstrass curve `y^2 = x^3 + A x + B` over a commutative ring `R`. -/
def semaevS3 {R : Type u} [CommRing R] (A B x1 x2 xR : R) : R :=
  (x1 - x2) * (x1 - x2) * (xR * xR)
    - 2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * xR
    + (x1 * x2 - A) * (x1 * x2 - A)
    - 4 * B * (x1 + x2)

/-- `S_2`-invariant Molien presentation of `S_3` in elementary symmetric
    coordinates `s_1 = x_1 + x_2` and `s_2 = x_1 * x_2`:
    `(s_1^2 - 4 s_2) x_R^2 - 2 (s_1 (s_2 + A) + 2 B) x_R + (s_2 - A)^2 - 4 B s_1`. -/
def semaevS3Molien {R : Type u} [CommRing R] (A B s1 s2 xR : R) : R :=
  (s1 * s1 - 4 * s2) * (xR * xR)
    - 2 * (s1 * (s2 + A) + 2 * B) * xR
    + (s2 - A) * (s2 - A)
    - 4 * B * s1

/-- (i) Exact `S_2` elementary-symmetric representation of `S_3(x_1, x_2, x_R)`
    in `(s_1 = x_1 + x_2, s_2 = x_1 * x_2)`. -/
theorem semaevS3_eq_molien {R : Type u} [CommRing R] (A B x1 x2 xR : R) :
    semaevS3 A B x1 x2 xR = semaevS3Molien A B (x1 + x2) (x1 * x2) xR := by
  unfold semaevS3 semaevS3Molien
  grind

/-- Zero-locus equivalence between unquotiented `S_3` and its `S_2` Molien form. -/
theorem semaevS3_zero_iff_molien_zero {R : Type u} [CommRing R] (A B x1 x2 xR : R) :
    semaevS3 A B x1 x2 xR = 0 ↔ semaevS3Molien A B (x1 + x2) (x1 * x2) xR = 0 := by
  rw [semaevS3_eq_molien]

/-- Transposition invariance `S_3(x_2, x_1, x_R) = S_3(x_1, x_2, x_R)`. -/
theorem semaevS3_swap12 {R : Type u} [CommRing R] (A B x1 x2 xR : R) :
    semaevS3 A B x2 x1 xR = semaevS3 A B x1 x2 xR := by
  unfold semaevS3
  grind

/-- Full three-variable symmetry `S_3(x_1, x_R, x_2) = S_3(x_1, x_2, x_R)`. -/
theorem semaevS3_swap23 {R : Type u} [CommRing R] (A B x1 x2 xR : R) :
    semaevS3 A B x1 xR x2 = semaevS3 A B x1 x2 xR := by
  unfold semaevS3
  grind

/-- Fourth-power collapse `beta^4 = beta` whenever `beta^3 = 1`. -/
theorem beta_pow4_eq_beta {R : Type u} [CommRing R] (beta : R)
    (hbeta : beta * beta * beta = 1) :
    beta * beta * beta * beta = beta := by
  calc
    beta * beta * beta * beta = (beta * beta * beta) * beta := by grind
    _ = 1 * beta := by rw [hbeta]
    _ = beta := by grind

/-- (ii-a) On `j = 0` (`A = 0`), diagonal scaling `(x_1, x_2, x_R) -> (beta x_1, beta x_2, beta x_R)`
    multiplies `S_3` homogeneously by `beta^4` or `beta` terms that collapse to `beta * S_3`
    whenever `beta^3 = 1`. -/
theorem j0_cm_scale_semaevS3 {R : Type u} [CommRing R] (B beta x1 x2 xR : R)
    (hbeta : beta * beta * beta = 1) :
    semaevS3 0 B (beta * x1) (beta * x2) (beta * xR) =
      beta * semaevS3 0 B x1 x2 xR := by
  unfold semaevS3
  grind

/-- (ii-b) Same `j = 0` (`A = 0`) covariance in `S_2` Molien coordinates
    `(s_1, s_2, x_R) -> (beta * s_1, beta^2 * s_2, beta * x_R)` when `beta^3 = 1`. -/
theorem j0_cm_scale_molien {R : Type u} [CommRing R] (B beta s1 s2 xR : R)
    (hbeta : beta * beta * beta = 1) :
    semaevS3Molien 0 B (beta * s1) (beta * beta * s2) (beta * xR) =
      beta * semaevS3Molien 0 B s1 s2 xR := by
  unfold semaevS3Molien
  grind

/-- (ii-c) On `j = 0` (`A = 0`), `beta^3 = 1` implies `beta` is invertible with
    inverse `beta^2`, so diagonal `beta`-scaling preserves `S_3 == 0` iff `S_3 == 0`. -/
theorem j0_cm_scale_zero_iff {R : Type u} [CommRing R] (B beta x1 x2 xR : R)
    (hbeta : beta * beta * beta = 1) :
    semaevS3 0 B (beta * x1) (beta * x2) (beta * xR) = 0 ↔
      semaevS3 0 B x1 x2 xR = 0 := by
  rw [j0_cm_scale_semaevS3 B beta x1 x2 xR hbeta]
  constructor
  · intro h
    have hmul : beta * beta * (beta * semaevS3 0 B x1 x2 xR) = 0 := by
      rw [h]
      grind
    have hrew : beta * beta * (beta * semaevS3 0 B x1 x2 xR) =
        (beta * beta * beta) * semaevS3 0 B x1 x2 xR := by grind
    rw [hrew, hbeta] at hmul
    grind
  · intro h
    rw [h]
    grind

/-- (iii-a) On `j = 1728` (`B = 0`), diagonal negation `(x_1, x_2, x_R) -> (-x_1, -x_2, -x_R)`
    leaves `S_3` strictly invariant. -/
theorem j1728_cm_neg_semaevS3 {R : Type u} [CommRing R] (A x1 x2 xR : R) :
    semaevS3 A 0 (-x1) (-x2) (-xR) = semaevS3 A 0 x1 x2 xR := by
  unfold semaevS3
  grind

/-- (iii-b) Same `j = 1728` (`B = 0`) strict invariance in `S_2` Molien coordinates
    `(s_1, s_2, x_R) -> (-s_1, s_2, -x_R)`. -/
theorem j1728_cm_neg_molien {R : Type u} [CommRing R] (A s1 s2 xR : R) :
    semaevS3Molien A 0 (-s1) s2 (-xR) = semaevS3Molien A 0 s1 s2 xR := by
  unfold semaevS3Molien
  grind

/-- (iii-c) Zero-locus invariance on `j = 1728` (`B = 0`) under diagonal negation. -/
theorem j1728_cm_neg_zero_iff {R : Type u} [CommRing R] (A x1 x2 xR : R) :
    semaevS3 A 0 (-x1) (-x2) (-xR) = 0 ↔ semaevS3 A 0 x1 x2 xR = 0 := by
  rw [j1728_cm_neg_semaevS3]

/-- Univariate polynomial coefficient list `[c_0, c_1, ..., c_d]` over `R`. -/
abbrev Poly (R : Type u) := List R

/-- Horner evaluation of `Poly R` at `x : R`. -/
def polyEval {R : Type u} [CommRing R] : Poly R → R → R
  | [], _ => 0
  | c :: cs, x => c + x * polyEval cs x

/-- Pointwise polynomial addition. -/
def polyAdd {R : Type u} [CommRing R] : Poly R → Poly R → Poly R
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => (a + b) :: polyAdd as bs

/-- Scalar multiplication of a polynomial. -/
def polyScale {R : Type u} [CommRing R] (s : R) : Poly R → Poly R
  | [] => []
  | a :: as => (s * a) :: polyScale s as

/-- Polynomial multiplication. -/
def polyMul {R : Type u} [CommRing R] : Poly R → Poly R → Poly R
  | [], _ => []
  | a :: as, q => polyAdd (polyScale a q) (0 :: polyMul as q)

theorem polyEval_add {R : Type u} [CommRing R] (p q : Poly R) (x : R) :
    polyEval (polyAdd p q) x = polyEval p x + polyEval q x := by
  induction p generalizing q with
  | nil => cases q <;> simp [polyAdd, polyEval] <;> grind
  | cons a as ih =>
    cases q with
    | nil => simp [polyAdd, polyEval]; grind
    | cons b bs => simp only [polyAdd, polyEval, ih bs]; grind

theorem polyEval_scale {R : Type u} [CommRing R] (s : R) (p : Poly R) (x : R) :
    polyEval (polyScale s p) x = s * polyEval p x := by
  induction p with
  | nil => simp [polyScale, polyEval]; grind
  | cons a as ih => simp only [polyScale, polyEval, ih]; grind

theorem polyEval_mul {R : Type u} [CommRing R] (p q : Poly R) (x : R) :
    polyEval (polyMul p q) x = polyEval p x * polyEval q x := by
  induction p with
  | nil => simp [polyMul, polyEval]; grind
  | cons a as ih => simp only [polyMul, polyEval_add, polyEval_scale, polyEval, ih]; grind

/-- The monic quadratic `C(X) = X^2 - s_1 X + s_2 = [s_2, -s_1, 1]`. -/
def quadFactor {R : Type u} [CommRing R] (s1 s2 : R) : Poly R :=
  [s2, -s1, 1]

theorem quadFactor_eval {R : Type u} [CommRing R] (x1 x2 x : R) :
    polyEval (quadFactor (x1 + x2) (x1 * x2)) x = (x - x1) * (x - x2) := by
  simp [quadFactor, polyEval]
  grind

/-- (iv) Quotient-ring membership soundness at `m = 2`: if `f(X) = q(X) * C(X)`
    with `C(X) = X^2 - (x_1 + x_2) X + x_1 x_2` (zero remainder modulo `C(X)`),
    then both roots `x_1` and `x_2` satisfy `f(x_1) = 0` and `f(x_2) = 0`. -/
theorem molien_quotient_roots_vanish {R : Type u} [CommRing R]
    (f q : Poly R) (x1 x2 : R)
    (hdiv : ∀ x : R, polyEval f x =
      polyEval (polyMul q (quadFactor (x1 + x2) (x1 * x2))) x) :
    polyEval f x1 = 0 ∧ polyEval f x2 = 0 := by
  constructor
  · have h1 := hdiv x1
    rw [polyEval_mul, quadFactor_eval] at h1
    rw [h1]
    grind
  · have h2 := hdiv x2
    rw [polyEval_mul, quadFactor_eval] at h2
    rw [h2]
    grind

end MolienInvariance

#print axioms MolienInvariance.semaevS3_eq_molien
#print axioms MolienInvariance.j0_cm_scale_semaevS3
#print axioms MolienInvariance.j0_cm_scale_zero_iff
#print axioms MolienInvariance.j1728_cm_neg_semaevS3
#print axioms MolienInvariance.molien_quotient_roots_vanish
