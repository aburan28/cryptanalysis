/-
  NormalForm.lean — Core Lean 4 (zero external dependencies)
  Formalizes the short Weierstrass curve scaling isomorphism
    (x, y) ↦ (u^2 * x, u^3 * y)
  mapping y^2 = x^3 + A*x + B onto Y^2 = X^3 + (u^4*A)*X + (u^6*B),
  sign involution (x, y) ↦ (x, -y), and invariance of the j-invariant
    1728 * 4 * A^3 / (4 * A^3 + 27 * B^2)
  in denominator-cleared cross-multiplied form over any commutative ring R.
-/

namespace NormalForm

open Lean.Grind

/-- Short Weierstrass curve `y^2 = x^3 + A * x + B` over a ring `R`. -/
structure ShortWeierstrass (R : Type u) where
  A : R
  B : R

/-- Affine curve equation `y^2 = x^3 + A * x + B`. -/
def onCurve {R : Type u} [CommRing R] (E : ShortWeierstrass R) (x y : R) : Prop :=
  y ^ 2 = x ^ 3 + E.A * x + E.B

/-- Curve scaling `(A, B) ↦ (u^4 * A, u^6 * B)`. -/
def scaleCurve {R : Type u} [CommRing R] (E : ShortWeierstrass R) (u : R) : ShortWeierstrass R :=
  ⟨u ^ 4 * E.A, u ^ 6 * E.B⟩

/-- Point scaling `(x, y) ↦ (u^2 * x, u^3 * y)`. -/
def scalePoint {R : Type u} [CommRing R] (u x y : R) : R × R :=
  (u ^ 2 * x, u ^ 3 * y)

/-- Discriminant polynomial `4 * A^3 + 27 * B^2` (up to `-16` factor). -/
def discPoly {R : Type u} [CommRing R] (E : ShortWeierstrass R) : R :=
  4 * E.A ^ 3 + 27 * E.B ^ 2

/-- Numerator of the j-invariant `1728 * 4 * A^3`. -/
def jNum {R : Type u} [CommRing R] (E : ShortWeierstrass R) : R :=
  1728 * 4 * E.A ^ 3

/-- Curve scaling maps every point `(x, y)` on `E` onto `scaleCurve E u`. -/
theorem scale_maps_onCurve {R : Type u} [CommRing R]
    (E : ShortWeierstrass R) (u x y : R)
    (h : onCurve E x y) :
    onCurve (scaleCurve E u) (scalePoint u x y).1 (scalePoint u x y).2 := by
  unfold onCurve scaleCurve scalePoint at *
  dsimp only
  grind

/-- For an invertible scaling factor `u` (`u * v = 1`), scaling is an exact equivalence on points. -/
theorem scale_onCurve_iff {R : Type u} [CommRing R]
    (E : ShortWeierstrass R) (u v x y : R) (huv : u * v = 1) :
    onCurve (scaleCurve E u) (u ^ 2 * x) (u ^ 3 * y) ↔ onCurve E x y := by
  constructor
  · intro h
    unfold onCurve scaleCurve at *
    have hv6 : (u * v) ^ 6 = 1 := by rw [huv]; grind
    have hmul : v ^ 6 * (u ^ 3 * y) ^ 2 = v ^ 6 * ((u ^ 2 * x) ^ 3 + u ^ 4 * E.A * (u ^ 2 * x) + u ^ 6 * E.B) :=
      congrArg (v ^ 6 * ·) h
    grind
  · intro h
    exact scale_maps_onCurve E u x y h

/-- Sign involution `(x, y) ↦ (x, -y)` preserves `onCurve`. -/
theorem sign_maps_onCurve {R : Type u} [CommRing R]
    (E : ShortWeierstrass R) (x y : R) (h : onCurve E x y) :
    onCurve E x (-y) := by
  unfold onCurve at *
  grind

/-- Curve scaling composes multiplicatively. -/
theorem scaleCurve_compose {R : Type u} [CommRing R]
    (E : ShortWeierstrass R) (u v : R) :
    scaleCurve (scaleCurve E u) v = scaleCurve E (u * v) := by
  unfold scaleCurve
  congr 1 <;> grind

/-- Point scaling composes multiplicatively. -/
theorem scalePoint_compose {R : Type u} [CommRing R]
    (u v x y : R) :
    scalePoint v (scalePoint u x y).1 (scalePoint u x y).2 = scalePoint (u * v) x y := by
  unfold scalePoint
  dsimp only
  congr 1 <;> grind

/-- The discriminant polynomial scales by `u^12`. -/
theorem scale_discPoly {R : Type u} [CommRing R]
    (E : ShortWeierstrass R) (u : R) :
    discPoly (scaleCurve E u) = u ^ 12 * discPoly E := by
  unfold discPoly scaleCurve
  dsimp only
  grind

/-- The j-invariant numerator scales by `u^12`. -/
theorem scale_jNum {R : Type u} [CommRing R]
    (E : ShortWeierstrass R) (u : R) :
    jNum (scaleCurve E u) = u ^ 12 * jNum E := by
  unfold jNum scaleCurve
  dsimp only
  grind

/-- Invariance of the j-invariant under curve scaling in denominator-cleared cross-multiplied form:
    `(1728 * 4 * (u^4 * A)^3) * (4 * A^3 + 27 * B^2) = (1728 * 4 * A^3) * (4 * (u^4 * A)^3 + 27 * (u^6 * B)^2)`. -/
theorem scale_jInvariant_cross {R : Type u} [CommRing R]
    (E : ShortWeierstrass R) (u : R) :
    jNum (scaleCurve E u) * discPoly E = jNum E * discPoly (scaleCurve E u) := by
  rw [scale_jNum, scale_discPoly]
  grind

#print axioms scale_maps_onCurve
#print axioms scale_onCurve_iff
#print axioms sign_maps_onCurve
#print axioms scaleCurve_compose
#print axioms scale_discPoly
#print axioms scale_jInvariant_cross

end NormalForm
