import Mathlib.Tactic

open scoped BigOperators

namespace CubicTorusStudy

section CubicTorus

variable {K : Type*} [CommRing K]

/-- The Dickson cubic maps a trace of a torus element to the trace of its cube. -/
theorem cubic_of_torus_trace (z w : K) (hzw : z * w = 1) :
    (z + w) ^ 3 - 3 * (z + w) = z ^ 3 + w ^ 3 := by
  calc
    _ = z ^ 3 + w ^ 3 + 3 * (z + w) * (z * w - 1) := by ring
    _ = _ := by rw [hzw]; ring

/-- Multiplication by a cube root of unity preserves the target curve's
right-hand side on each trace in the cubic torus orbit. -/
theorem cubic_torus_orbit_rhs (z w omega b : K) (hzw : z * w = 1)
    (homega : omega ^ 3 = 1) :
    let x0 := z + w
    let x1 := omega * z + omega ^ 2 * w
    let x2 := omega ^ 2 * z + omega * w
    x0 ^ 3 - 3 * x0 + b = x1 ^ 3 - 3 * x1 + b ∧
      x0 ^ 3 - 3 * x0 + b = x2 ^ 3 - 3 * x2 + b := by
  dsimp
  have h1 : (omega * z) * (omega ^ 2 * w) = 1 := by
    rw [show (omega * z) * (omega ^ 2 * w) = omega ^ 3 * (z * w) by ring,
      homega, hzw, mul_one]
  have h2 : (omega ^ 2 * z) * (omega * w) = 1 := by
    rw [show (omega ^ 2 * z) * (omega * w) = omega ^ 3 * (z * w) by ring,
      homega, hzw, mul_one]
  rw [cubic_of_torus_trace _ _ hzw, cubic_of_torus_trace _ _ h1,
    cubic_of_torus_trace _ _ h2]
  constructor
  · calc
      _ = omega ^ 3 * z ^ 3 + (omega ^ 3) ^ 2 * w ^ 3 + b := by rw [homega]; ring
      _ = _ := by ring
  · calc
      _ = (omega ^ 3) ^ 2 * z ^ 3 + omega ^ 3 * w ^ 3 + b := by rw [homega]; ring
      _ = _ := by ring

theorem cubic_torus_orbit_xsum (z w omega : K)
    (homega : omega ^ 2 + omega + 1 = 0) :
    (z + w) + (omega * z + omega ^ 2 * w) + (omega ^ 2 * z + omega * w) = 0 := by
  calc
    _ = (z + w) * (omega ^ 2 + omega + 1) := by ring
    _ = _ := by rw [homega, mul_zero]

/-- A private nonzero pivot in each horizontal orbit row gives a free
independent row over the scalar field, including orbits with multiplicities. -/
theorem private_pivot_seed_rows {I X S : Type*} [Fintype I] [DecidableEq I] [Field S]
    (row : I → X → S) (pivot : I → X)
    (hdiag : ∀ i, row i (pivot i) ≠ 0)
    (hoff : ∀ i j, j ≠ i → row j (pivot i) = 0)
    (coeff : I → S) (hzero : ∀ x, ∑ j, coeff j * row j x = 0) :
    ∀ i, coeff i = 0 := by
  intro i
  have h := hzero (pivot i)
  rw [Finset.sum_eq_single i (fun j _ hne => by rw [hoff i j hne, mul_zero])
    (by simp)] at h
  exact (mul_eq_zero.mp h).resolve_right (hdiag i)

end CubicTorus

end CubicTorusStudy
