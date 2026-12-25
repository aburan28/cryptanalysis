/-
  DecoderTransport.lean — Core Lean 4 (zero external dependencies)
  Formalizes the Montgomery-to-Short-Weierstrass birational map
    (x, y) ↦ (x / B + A / (3 B), y / B)
  over any commutative ring R with invertible 3 and B, proving that every point
  on the Montgomery curve B * y^2 = x^3 + A * x^2 + x maps identically onto the
  Short Weierstrass curve Y^2 = X^3 + a * X + b with
    a = (3 - A^2) / (3 B^2),  b = (2 A^3 - 9 A) / (27 B^3),
  and that the inverse map (X, Y) ↦ (B * X - A / 3, B * Y) is an exact two-sided
  bijection preserving the curve equations.
-/

namespace DecoderTransport

open Lean.Grind

/-- Short Weierstrass coefficient `a = (3 - A^2) / (3 B^2)` expressed via inverses `inv3`, `invB`. -/
def swA {R : Type u} [CommRing R] (A inv3 invB : R) : R :=
  (3 - A ^ 2) * inv3 * invB ^ 2

/-- Short Weierstrass coefficient `b = (2 A^3 - 9 A) / (27 B^3)` expressed via inverses `inv3`, `invB`. -/
def swB {R : Type u} [CommRing R] (A inv3 invB : R) : R :=
  (2 * A ^ 3 - 9 * A) * inv3 ^ 3 * invB ^ 3

/-- Montgomery-to-Short-Weierstrass affine map `(x, y) ↦ (x / B + A / (3 B), y / B)`. -/
def montToSw {R : Type u} [CommRing R] (A inv3 invB x y : R) : R × R :=
  (x * invB + A * inv3 * invB, y * invB)

/-- Short-Weierstrass-to-Montgomery inverse affine map `(X, Y) ↦ (B * X - A / 3, B * Y)`. -/
def swToMont {R : Type u} [CommRing R] (A B inv3 X Y : R) : R × R :=
  (B * X - A * inv3, B * Y)

/--
  Main birational identity: if `3 * inv3 = 1` and `B * invB = 1`, then any point
  `(x, y)` satisfying the Montgomery equation `B * y^2 = x^3 + A * x^2 + x` maps
  under `(x, y) ↦ (x / B + A / (3 B), y / B)` onto the Short Weierstrass curve
  `Y^2 = X^3 + a * X + b`.
-/
theorem mont_to_sw_on_curve {R : Type u} [CommRing R]
    (A B inv3 invB x y : R)
    (h3 : (3 : R) * inv3 = 1)
    (hB : B * invB = 1)
    (hmont : B * y ^ 2 = x ^ 3 + A * x ^ 2 + x) :
    let (X, Y) := montToSw A inv3 invB x y
    Y ^ 2 = X ^ 3 + swA A inv3 invB * X + swB A inv3 invB := by
  dsimp only [montToSw, swA, swB]
  grind

/--
  Inverse birational identity: any point `(X, Y)` satisfying the Short Weierstrass
  equation `Y^2 = X^3 + a * X + b` maps under `(X, Y) ↦ (B * X - A / 3, B * Y)`
  back onto the Montgomery curve `B * y^2 = x^3 + A * x^2 + x`.
-/
theorem sw_to_mont_on_curve {R : Type u} [CommRing R]
    (A B inv3 invB X Y : R)
    (h3 : (3 : R) * inv3 = 1)
    (hB : B * invB = 1)
    (hsw : Y ^ 2 = X ^ 3 + swA A inv3 invB * X + swB A inv3 invB) :
    let (x, y) := swToMont A B inv3 X Y
    B * y ^ 2 = x ^ 3 + A * x ^ 2 + x := by
  dsimp only [swToMont, swA, swB] at *
  grind

/-- Left inverse: `swToMont ∘ montToSw = id`. -/
theorem swToMont_montToSw {R : Type u} [CommRing R]
    (A B inv3 invB x y : R)
    (hB : B * invB = 1) :
    let (X, Y) := montToSw A inv3 invB x y
    swToMont A B inv3 X Y = (x, y) := by
  dsimp only [montToSw, swToMont]
  ext <;> grind

/-- Right inverse: `montToSw ∘ swToMont = id`. -/
theorem montToSw_swToMont {R : Type u} [CommRing R]
    (A B inv3 invB X Y : R)
    (hB : B * invB = 1) :
    let (x, y) := swToMont A B inv3 X Y
    montToSw A inv3 invB x y = (X, Y) := by
  dsimp only [montToSw, swToMont]
  ext <;> grind

/-- Negation equivariance: `montToSw(x, -y) = (X, -Y)`. -/
theorem montToSw_neg {R : Type u} [CommRing R]
    (A inv3 invB x y : R) :
    let (X, Y) := montToSw A inv3 invB x y
    montToSw A inv3 invB x (-y) = (X, -Y) := by
  dsimp only [montToSw]
  ext <;> grind

#print axioms mont_to_sw_on_curve
#print axioms sw_to_mont_on_curve
#print axioms swToMont_montToSw
#print axioms montToSw_swToMont
#print axioms montToSw_neg

end DecoderTransport
