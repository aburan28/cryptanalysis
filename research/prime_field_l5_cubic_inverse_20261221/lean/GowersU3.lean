/-
  GowersU3.lean — Core Lean 4 (zero external dependencies)
  Formalizes the discrete first, second, and third mixed difference identities
  for quadratic polynomials q(x) = a * x^2 + b * x + c over any commutative
  ring R:
    1. q(x + h1) - q(x) = 2 * a * h1 * x + (a * h1^2 + b * h1)
    2. (q(x + h1 + h2) - q(x + h1)) - (q(x + h2) - q(x)) = 2 * a * h1 * h2
       (linear in h1 and independent of x — the algebraic core of Gowers' U^3
       derivative-frequency linearity phi(h1) = 2 * a * h1)
    3. Third mixed difference == 0 identically (8-point Gowers U^3 cube phase
       cancellation), contrasted with 6 * d * h1 * h2 * h3 for cubic polynomials.
-/

namespace GowersU3

open Lean.Grind

/-- General quadratic polynomial `q(x) = a * x^2 + b * x + c` over a commutative ring `R`. -/
def quadPoly {R : Type u} [CommRing R] (a b c x : R) : R :=
  a * x ^ 2 + b * x + c

/-- General cubic polynomial `p(x) = d * x^3 + a * x^2 + b * x + c` over `R`. -/
def cubicPoly {R : Type u} [CommRing R] (d a b c x : R) : R :=
  d * x ^ 3 + a * x ^ 2 + b * x + c

/-- Discrete first forward difference `Delta_{h1} f(x) = f(x + h1) - f(x)`. -/
def diff1 {R : Type u} [CommRing R] (f : R → R) (h1 x : R) : R :=
  f (x + h1) - f x

/-- Discrete second mixed difference
    `Delta_{h1, h2} f(x) = (f(x + h1 + h2) - f(x + h1)) - (f(x + h2) - f(x))`. -/
def diff2 {R : Type u} [CommRing R] (f : R → R) (h1 h2 x : R) : R :=
  (f (x + h1 + h2) - f (x + h1)) - (f (x + h2) - f x)

/-- Discrete third mixed difference
    `Delta_{h1, h2, h3} f(x) = Delta_{h1, h2} f(x + h3) - Delta_{h1, h2} f(x)`. -/
def diff3 {R : Type u} [CommRing R] (f : R → R) (h1 h2 h3 x : R) : R :=
  diff2 f h1 h2 (x + h3) - diff2 f h1 h2 x

/-- `diff2` equals the iterated first difference `diff1 (diff1 f h2) h1`. -/
theorem diff2_eq_iterated {R : Type u} [CommRing R] (f : R → R) (h1 h2 x : R) :
    diff2 f h1 h2 x = diff1 (diff1 f h2) h1 x := by
  have hshift : x + h1 + h2 = x + h2 + h1 := by grind
  simp only [diff2, diff1, hshift]

/-- `diff2` is symmetric in the two shift parameters `h1` and `h2`. -/
theorem diff2_symm {R : Type u} [CommRing R] (f : R → R) (h1 h2 x : R) :
    diff2 f h1 h2 x = diff2 f h2 h1 x := by
  have hshift : x + h1 + h2 = x + h2 + h1 := by grind
  simp only [diff2, hshift]
  grind

/-- `diff3` expands to the alternating sum over the 8 vertices of the 3D Gowers cube. -/
theorem diff3_cube_sum {R : Type u} [CommRing R] (f : R → R) (h1 h2 h3 x : R) :
    diff3 f h1 h2 h3 x =
      f (x + h3 + h1 + h2) - f (x + h3 + h1) - f (x + h3 + h2) + f (x + h3)
      - f (x + h1 + h2) + f (x + h1) + f (x + h2) - f x := by
  simp only [diff3, diff2]
  grind

/-- First difference identity for `q(x) = a * x^2 + b * x + c`:
    `q(x + h1) - q(x) = 2 * a * h1 * x + (a * h1^2 + b * h1)`. -/
theorem quad_first_diff {R : Type u} [CommRing R] (a b c h1 x : R) :
    quadPoly a b c (x + h1) - quadPoly a b c x =
      2 * a * h1 * x + (a * h1 ^ 2 + b * h1) := by
  simp only [quadPoly]
  grind

/-- `diff1` wrapper for the quadratic first difference identity. -/
theorem diff1_quadPoly {R : Type u} [CommRing R] (a b c h1 x : R) :
    diff1 (quadPoly a b c) h1 x = 2 * a * h1 * x + (a * h1 ^ 2 + b * h1) :=
  quad_first_diff a b c h1 x

/-- Derivative-frequency slope `phi(h) = 2 * a * h` extracted from `Delta_h q(x)`. -/
def derivSlope {R : Type u} [CommRing R] (a h : R) : R :=
  2 * a * h

/-- Linearity of the derivative-frequency map `h ↦ 2 * a * h` used by the Gowers `U^3`
    inverse constructor. -/
theorem derivSlope_add {R : Type u} [CommRing R] (a h1 h2 : R) :
    derivSlope a (h1 + h2) = derivSlope a h1 + derivSlope a h2 := by
  simp only [derivSlope]
  grind

theorem derivSlope_mul {R : Type u} [CommRing R] (a k h : R) :
    derivSlope a (k * h) = k * derivSlope a h := by
  simp only [derivSlope]
  grind

/-- Second mixed difference identity for `q(x) = a * x^2 + b * x + c`:
    `(q(x + h1 + h2) - q(x + h1)) - (q(x + h2) - q(x)) = 2 * a * h1 * h2`,
    which is linear in `h1` and independent of the basepoint `x`. -/
theorem quad_second_mixed_diff {R : Type u} [CommRing R] (a b c h1 h2 x : R) :
    (quadPoly a b c (x + h1 + h2) - quadPoly a b c (x + h1)) -
      (quadPoly a b c (x + h2) - quadPoly a b c x) = 2 * a * h1 * h2 := by
  simp only [quadPoly]
  grind

/-- `diff2` form of the second mixed difference identity. -/
theorem diff2_quadPoly {R : Type u} [CommRing R] (a b c h1 h2 x : R) :
    diff2 (quadPoly a b c) h1 h2 x = 2 * a * h1 * h2 :=
  quad_second_mixed_diff a b c h1 h2 x

/-- The second mixed difference of a quadratic polynomial is independent of `x`. -/
theorem diff2_quadPoly_independent_of_x {R : Type u} [CommRing R]
    (a b c h1 h2 x y : R) :
    diff2 (quadPoly a b c) h1 h2 x = diff2 (quadPoly a b c) h1 h2 y := by
  rw [diff2_quadPoly, diff2_quadPoly]

/-- Third mixed difference identity for `q(x) = a * x^2 + b * x + c`:
    identically `0` across all `(h1, h2, h3, x)`. -/
theorem quad_third_mixed_diff {R : Type u} [CommRing R] (a b c h1 h2 h3 x : R) :
    diff3 (quadPoly a b c) h1 h2 h3 x = 0 := by
  simp only [diff3, diff2_quadPoly]
  grind

/-- Explicit 8-vertex Gowers `U^3` cube phase cancellation for any quadratic polynomial. -/
theorem quad_eight_point_cube_zero {R : Type u} [CommRing R] (a b c h1 h2 h3 x : R) :
    quadPoly a b c (x + h1 + h2 + h3)
      - quadPoly a b c (x + h1 + h2)
      - quadPoly a b c (x + h1 + h3)
      - quadPoly a b c (x + h2 + h3)
      + quadPoly a b c (x + h1)
      + quadPoly a b c (x + h2)
      + quadPoly a b c (x + h3)
      - quadPoly a b c x = 0 := by
  simp only [quadPoly]
  grind

/-- Contrast: for a cubic polynomial `d * x^3 + a * x^2 + b * x + c`, the third mixed
    difference equals `6 * d * h1 * h2 * h3` (vanishing iff `6 * d * h1 * h2 * h3 = 0`). -/
theorem cubic_third_mixed_diff {R : Type u} [CommRing R] (d a b c h1 h2 h3 x : R) :
    diff3 (cubicPoly d a b c) h1 h2 h3 x = 6 * d * h1 * h2 * h3 := by
  simp only [diff3, diff2, cubicPoly]
  grind

#print axioms quad_first_diff
#print axioms derivSlope_add
#print axioms quad_second_mixed_diff
#print axioms diff2_quadPoly_independent_of_x
#print axioms quad_third_mixed_diff
#print axioms quad_eight_point_cube_zero
#print axioms cubic_third_mixed_diff

end GowersU3
