/-
  EpsilonParity.lean — Core Lean 4 (zero external dependencies)
  Exact two-point denominator-cleared integral Weierstrass interpolation over
  any commutative ring R, mod-p scaled curve reduction, and discriminant
  factor preservation for M3-EPSILON-PARITY-20261221.
-/

namespace EpsilonParity

open Lean.Grind

/-- Short-Weierstrass curve membership `Y^2 = X^3 + A4 * X + A6` over `R`. -/
def onWeierstrass {R : Type u} [CommRing R] (A4 A6 X Y : R) : Prop :=
  Y ^ 2 = X ^ 3 + A4 * X + A6

/-- Coordinate difference `d = x1 - x2` used to clear rational denominators. -/
def liftD {R : Type u} [CommRing R] (x1 x2 : R) : R :=
  x1 - x2

/-- Cubic residual `Y^2 - X^3` of a lifted point `(X, Y)`. -/
def cubicResidual {R : Type u} [CommRing R] (x y : R) : R :=
  y ^ 2 - x ^ 3

/-- Denominator-cleared Weierstrass coefficient `A4 = d^3 * ((y1^2 - x1^3) - (y2^2 - x2^3))`. -/
def liftA4 {R : Type u} [CommRing R] (x1 y1 x2 y2 : R) : R :=
  (liftD x1 x2) ^ 3 * (cubicResidual x1 y1 - cubicResidual x2 y2)

/-- Denominator-cleared Weierstrass coefficient `A6 = d^5 * (x1 * (y2^2 - x2^3) - x2 * (y1^2 - x1^3))`. -/
def liftA6 {R : Type u} [CommRing R] (x1 y1 x2 y2 : R) : R :=
  (liftD x1 x2) ^ 5 * (x1 * cubicResidual x2 y2 - x2 * cubicResidual x1 y1)

/-- The scaled first point `(d^2 * x1, d^3 * y1)` lies identically on `Y^2 = X^3 + A4 * X + A6`. -/
theorem first_lifted_point_on_curve {R : Type u} [CommRing R] (x1 y1 x2 y2 : R) :
    onWeierstrass (liftA4 x1 y1 x2 y2) (liftA6 x1 y1 x2 y2)
      ((liftD x1 x2) ^ 2 * x1) ((liftD x1 x2) ^ 3 * y1) := by
  unfold onWeierstrass liftA4 liftA6 liftD cubicResidual
  grind

/-- The scaled second point `(d^2 * x2, d^3 * y2)` lies identically on `Y^2 = X^3 + A4 * X + A6`. -/
theorem second_lifted_point_on_curve {R : Type u} [CommRing R] (x1 y1 x2 y2 : R) :
    onWeierstrass (liftA4 x1 y1 x2 y2) (liftA6 x1 y1 x2 y2)
      ((liftD x1 x2) ^ 2 * x2) ((liftD x1 x2) ^ 3 * y2) := by
  unfold onWeierstrass liftA4 liftA6 liftD cubicResidual
  grind

/-- If `(x1, y1)` and `(x2, y2)` satisfy `y^2 = x^3 + a * x + b`, then `A4 = d^4 * a`. -/
theorem liftA4_eq_scaled {R : Type u} [CommRing R] (a b x1 y1 x2 y2 : R)
    (h1 : onWeierstrass a b x1 y1) (h2 : onWeierstrass a b x2 y2) :
    liftA4 x1 y1 x2 y2 = (liftD x1 x2) ^ 4 * a := by
  unfold onWeierstrass at h1 h2
  unfold liftA4 liftD cubicResidual
  grind

/-- If `(x1, y1)` and `(x2, y2)` satisfy `y^2 = x^3 + a * x + b`, then `A6 = d^6 * b`. -/
theorem liftA6_eq_scaled {R : Type u} [CommRing R] (a b x1 y1 x2 y2 : R)
    (h1 : onWeierstrass a b x1 y1) (h2 : onWeierstrass a b x2 y2) :
    liftA6 x1 y1 x2 y2 = (liftD x1 x2) ^ 6 * b := by
  unfold onWeierstrass at h1 h2
  unfold liftA6 liftD cubicResidual
  grind

/-- Complete two-point integral Weierstrass interpolation and reduction theorem. -/
theorem two_point_weierstrass_interpolation {R : Type u} [CommRing R]
    (a b x1 y1 x2 y2 : R) :
    (onWeierstrass (liftA4 x1 y1 x2 y2) (liftA6 x1 y1 x2 y2)
      ((liftD x1 x2) ^ 2 * x1) ((liftD x1 x2) ^ 3 * y1) ∧
     onWeierstrass (liftA4 x1 y1 x2 y2) (liftA6 x1 y1 x2 y2)
      ((liftD x1 x2) ^ 2 * x2) ((liftD x1 x2) ^ 3 * y2)) ∧
    (onWeierstrass a b x1 y1 → onWeierstrass a b x2 y2 →
      liftA4 x1 y1 x2 y2 = (liftD x1 x2) ^ 4 * a ∧
      liftA6 x1 y1 x2 y2 = (liftD x1 x2) ^ 6 * b) := by
  refine ⟨⟨first_lifted_point_on_curve x1 y1 x2 y2,
           second_lifted_point_on_curve x1 y1 x2 y2⟩, ?_⟩
  intro h1 h2
  exact ⟨liftA4_eq_scaled a b x1 y1 x2 y2 h1 h2,
         liftA6_eq_scaled a b x1 y1 x2 y2 h1 h2⟩

/-- Discriminant scaling identity: `4 * A4^3 + 27 * A6^2 = d^12 * (4 * a^3 + 27 * b^2)`
    whenever `(x1, y1)` and `(x2, y2)` lie on `y^2 = x^3 + a * x + b`. -/
theorem lift_discriminant_factor_eq_scaled {R : Type u} [CommRing R]
    (a b x1 y1 x2 y2 : R)
    (h1 : onWeierstrass a b x1 y1) (h2 : onWeierstrass a b x2 y2) :
    4 * (liftA4 x1 y1 x2 y2) ^ 3 + 27 * (liftA6 x1 y1 x2 y2) ^ 2 =
      (liftD x1 x2) ^ 12 * (4 * a ^ 3 + 27 * b ^ 2) := by
  rw [liftA4_eq_scaled a b x1 y1 x2 y2 h1 h2,
      liftA6_eq_scaled a b x1 y1 x2 y2 h1 h2]
  grind

/-- Any short-Weierstrass curve point `(x, y)` maps under `(u^2 * x, u^3 * y)` to
    the scaled curve `(u^4 * a, u^6 * b)`. -/
theorem scaled_point_on_scaled_curve {R : Type u} [CommRing R]
    (a b x y u : R) (h : onWeierstrass a b x y) :
    onWeierstrass (u ^ 4 * a) (u ^ 6 * b) (u ^ 2 * x) (u ^ 3 * y) := by
  unfold onWeierstrass at h ⊢
  grind

end EpsilonParity

#print axioms EpsilonParity.first_lifted_point_on_curve
#print axioms EpsilonParity.second_lifted_point_on_curve
#print axioms EpsilonParity.liftA4_eq_scaled
#print axioms EpsilonParity.liftA6_eq_scaled
#print axioms EpsilonParity.two_point_weierstrass_interpolation
#print axioms EpsilonParity.lift_discriminant_factor_eq_scaled
#print axioms EpsilonParity.scaled_point_on_scaled_curve
