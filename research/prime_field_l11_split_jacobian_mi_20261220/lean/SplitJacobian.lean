/-
  SplitJacobian.lean — Core Lean 4 (zero external dependencies)
  Formalization of the (2,2)-split bielliptic genus-2 curve morphisms
    pi_1(x, y) = (x^2, y)   : C -> E_1
    pi_2(x, y) = (x^2, x*y) : C -> E_2
  the Richelot square-product identity, the bielliptic involution action,
  and the Mumford divisor Weierstrass-pair product identity over any
  commutative ring R.
-/

namespace SplitJacobian

class CommRing (R : Type u) extends Add R, Mul R, Neg R, Sub R, Zero R, One R where
  add_assoc : ∀ a b c : R, (a + b) + c = a + (b + c)
  add_comm : ∀ a b : R, a + b = b + a
  zero_add : ∀ a : R, 0 + a = a
  add_left_neg : ∀ a : R, (-a) + a = 0
  mul_assoc : ∀ a b c : R, (a * b) * c = a * (b * c)
  mul_comm : ∀ a b : R, a * b = b * a
  one_mul : ∀ a : R, 1 * a = a
  left_distrib : ∀ a b c : R, a * (b + c) = a * b + a * c
  sub_eq_add_neg : ∀ a b : R, a - b = a + (-b)

section RingLemmas
variable {R : Type u} [CommRing R]

theorem add_zero (a : R) : a + 0 = a := by
  rw [CommRing.add_comm, CommRing.zero_add]

theorem add_right_neg (a : R) : a + (-a) = 0 := by
  rw [CommRing.add_comm, CommRing.add_left_neg]

theorem mul_one (a : R) : a * 1 = a := by
  rw [CommRing.mul_comm, CommRing.one_mul]

theorem right_distrib (a b c : R) : (a + b) * c = a * c + b * c := by
  rw [CommRing.mul_comm, CommRing.left_distrib, CommRing.mul_comm c a, CommRing.mul_comm c b]

theorem add_left_cancel {a b c : R} (h : a + b = a + c) : b = c := by
  have h1 : (-a) + (a + b) = (-a) + (a + c) := congrArg ((-a) + ·) h
  rw [← CommRing.add_assoc, ← CommRing.add_assoc, CommRing.add_left_neg,
      CommRing.zero_add, CommRing.zero_add] at h1
  exact h1

theorem mul_zero (a : R) : a * 0 = 0 := by
  have h : a * 0 + a * 0 = a * 0 + 0 := by
    rw [← CommRing.left_distrib, CommRing.zero_add, add_zero]
  exact add_left_cancel h

theorem zero_mul (a : R) : 0 * a = 0 := by
  rw [CommRing.mul_comm, mul_zero]

theorem neg_eq_of_add_eq_zero {a b : R} (h : a + b = 0) : -a = b := by
  have h1 : a + (-a) = a + b := by rw [add_right_neg, h]
  exact add_left_cancel h1

theorem mul_neg (a b : R) : a * (-b) = -(a * b) := by
  symm
  apply neg_eq_of_add_eq_zero
  rw [← CommRing.left_distrib, add_right_neg, mul_zero]

theorem neg_mul (a b : R) : (-a) * b = -(a * b) := by
  rw [CommRing.mul_comm, mul_neg, CommRing.mul_comm]

theorem neg_neg (a : R) : -(-a) = a := by
  apply neg_eq_of_add_eq_zero
  exact CommRing.add_left_neg a

theorem neg_mul_neg (a b : R) : (-a) * (-b) = a * b := by
  rw [neg_mul, mul_neg, neg_neg]

theorem mul_four_swap (a b c d : R) : (a * b) * (c * d) = (a * c) * (b * d) := by
  rw [CommRing.mul_assoc, ← CommRing.mul_assoc b c d, CommRing.mul_comm b c,
      CommRing.mul_assoc c b d, ← CommRing.mul_assoc]

/-- Difference of squares in `(s - x) * ((-s) - x) = x^2 - s^2`. -/
theorem diff_of_squares (s x : R) : (s - x) * ((-s) - x) = x * x - s * s := by
  rw [CommRing.sub_eq_add_neg s x, CommRing.sub_eq_add_neg (-s) x,
      CommRing.sub_eq_add_neg (x * x) (s * s)]
  rw [right_distrib, CommRing.left_distrib, CommRing.left_distrib]
  rw [mul_neg s s, mul_neg s x, neg_mul_neg x s, neg_mul_neg x x]
  rw [CommRing.mul_comm x s]
  rw [CommRing.add_assoc (-(s * s)) (-(s * x)) (s * x + x * x)]
  rw [← CommRing.add_assoc (-(s * x)) (s * x) (x * x)]
  rw [CommRing.add_left_neg (s * x), CommRing.zero_add (x * x)]
  rw [CommRing.add_comm (-(s * s)) (x * x)]

end RingLemmas

section BiellipticCurves
variable {R : Type u} [CommRing R]

/-- Point `(x, y)` lies on the (2,2)-split bielliptic genus-2 curve
    `C: y^2 = (x^2 - a1)(x^2 - a2)(x^2 - a3)`. -/
def OnBiellipticC (a1 a2 a3 x y : R) : Prop :=
  y * y = (x * x - a1) * (x * x - a2) * (x * x - a3)

/-- Point `(X, Y)` lies on the elliptic quotient
    `E1: Y^2 = (X - a1)(X - a2)(X - a3)`. -/
def OnE1 (a1 a2 a3 X Y : R) : Prop :=
  Y * Y = (X - a1) * (X - a2) * (X - a3)

/-- Point `(X, Y)` lies on the elliptic quotient
    `E2: Y^2 = X (X - a1)(X - a2)(X - a3)`. -/
def OnE2 (a1 a2 a3 X Y : R) : Prop :=
  Y * Y = X * ((X - a1) * (X - a2) * (X - a3))

/-- First bielliptic quotient morphism `pi1(x, y) = (x^2, y) : C -> E1`. -/
def pi1 (x y : R) : R × R := (x * x, y)

/-- Second bielliptic quotient morphism `pi2(x, y) = (x^2, x * y) : C -> E2`. -/
def pi2 (x y : R) : R × R := (x * x, x * y)

/-- Bielliptic involution `iota(x, y) = (-x, y)` on `C`. -/
def biellipticInv (x y : R) : R × R := (-x, y)

/-- Theorem 1: `pi1(x, y) = (x^2, y)` maps every point of `C` onto `E1`. -/
theorem pi1_maps_C_to_E1 {a1 a2 a3 x y : R} (hC : OnBiellipticC a1 a2 a3 x y) :
    OnE1 a1 a2 a3 (pi1 x y).1 (pi1 x y).2 := by
  exact hC

/-- Theorem 2: `pi2(x, y) = (x^2, x * y)` maps every point of `C` onto `E2`. -/
theorem pi2_maps_C_to_E2 {a1 a2 a3 x y : R} (hC : OnBiellipticC a1 a2 a3 x y) :
    OnE2 a1 a2 a3 (pi2 x y).1 (pi2 x y).2 := by
  change (x * y) * (x * y) = (x * x) * ((x * x - a1) * (x * x - a2) * (x * x - a3))
  rw [mul_four_swap x y x y]
  rw [hC]

/-- Theorem 3: The product of the three Richelot factors `(x^2 - a1)(x^2 - a2)(x^2 - a3)`
    is a square `y^2` on `C`. -/
theorem richelot_product_is_square_on_C {a1 a2 a3 x y : R} (hC : OnBiellipticC a1 a2 a3 x y) :
    ∃ z : R, (x * x - a1) * (x * x - a2) * (x * x - a3) = z * z := by
  exact ⟨y, hC.symm⟩

/-- Theorem 4: The product of the three 2-descent factors `(X - a1)(X - a2)(X - a3)`
    is a square `Y^2` on `E1`. -/
theorem descent_product_is_square_on_E1 {a1 a2 a3 X Y : R} (hE1 : OnE1 a1 a2 a3 X Y) :
    ∃ z : R, (X - a1) * (X - a2) * (X - a3) = z * z := by
  exact ⟨Y, hE1.symm⟩

/-- Theorem 5: The bielliptic involution `iota(x, y) = (-x, y)` preserves `C`. -/
theorem biellipticInv_preserves_C {a1 a2 a3 x y : R} (hC : OnBiellipticC a1 a2 a3 x y) :
    OnBiellipticC a1 a2 a3 (biellipticInv x y).1 (biellipticInv x y).2 := by
  change y * y = ((-x) * (-x) - a1) * ((-x) * (-x) - a2) * ((-x) * (-x) - a3)
  rw [neg_mul_neg x x]
  exact hC

/-- Theorem 6: `pi1` is invariant under the bielliptic involution `iota`. -/
theorem biellipticInv_pi1_invariant (x y : R) :
    pi1 (biellipticInv x y).1 (biellipticInv x y).2 = pi1 x y := by
  change ((-x) * (-x), y) = (x * x, y)
  rw [neg_mul_neg x x]

/-- Theorem 7: `pi2` intertwines `iota` with negation on `E2`. -/
theorem biellipticInv_pi2_negates_y (x y : R) :
    pi2 (biellipticInv x y).1 (biellipticInv x y).2 = ((pi2 x y).1, -(pi2 x y).2) := by
  change ((-x) * (-x), (-x) * y) = (x * x, -(x * y))
  rw [neg_mul_neg x x, neg_mul x y]

/-- Mumford `u`-polynomial `u(w) = (w - xP)(w - xQ)` for a degree-2 divisor `[P + Q - 2∞]`. -/
def mumfordU (xP xQ w : R) : R := (w - xP) * (w - xQ)

/-- Theorem 8: Evaluating the Mumford `u`-polynomial at a pair of opposite Weierstrass
    points `(s, -s)` with `a = s^2` multiplies to the product of Richelot factors
    `(xP^2 - a) * (xQ^2 - a)`. -/
theorem mumford_weierstrass_pair_product (xP xQ s a : R) (ha : a = s * s) :
    mumfordU xP xQ s * mumfordU xP xQ (-s) = (xP * xP - a) * (xQ * xQ - a) := by
  unfold mumfordU
  rw [mul_four_swap (s - xP) (s - xQ) ((-s) - xP) ((-s) - xQ)]
  rw [diff_of_squares s xP, diff_of_squares s xQ, ha]

end BiellipticCurves

#print axioms pi1_maps_C_to_E1
#print axioms pi2_maps_C_to_E2
#print axioms richelot_product_is_square_on_C
#print axioms descent_product_is_square_on_E1
#print axioms biellipticInv_preserves_C
#print axioms biellipticInv_pi1_invariant
#print axioms biellipticInv_pi2_negates_y
#print axioms mumford_weierstrass_pair_product

end SplitJacobian
