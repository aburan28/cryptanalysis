module

public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Field.Basic
public import Mathlib.Tactic.Ring

/-!
Entrywise identities for the ordered displacement algorithm.
The two row eigenvalues may coincide or vanish.
-/
@[expose] public section
namespace GridDisplacement
variable {K : Type} [Field K]

/-- The displacement of the Schur complement at one remaining position.
Here e is the corresponding entry of E, x the entry of the active
row times Z, and t the corresponding entry of the pivot row times Z. -/
theorem schur (e b x t d d₀ l g g₀ : K)
    (he : e - d * x = g) (hb : b - d₀ * t = g₀) :
    (e - l*b) - d*(x - l*t) = (g - l*g₀) + (d-d₀)*l*t := by
  rw [← he, ← hb]
  ring

variable {ι : Type} [Fintype ι]

/-- Subtracting the pivot row makes the new generator annihilate h. -/
theorem annihilate (g g₀ h : ι → K) (l : K)
    (hc : ∑ i, g i * h i = l * ∑ i, g₀ i * h i) :
    ∑ i, (g i - l * g₀ i) * h i = 0 := by
  simp only [sub_mul, Finset.sum_sub_distrib, mul_assoc, ← Finset.mul_sum]
  exact sub_eq_zero.mpr hc

/-- A slot r can carry the new outer product without increasing the width.
This is the dot product of each updated row and each updated column. -/
theorem recycle [DecidableEq ι] (u h v : ι → K) (r : ι) (hr : h r ≠ 0) (x y : K)
    (hu : ∑ i, u i * h i = 0) :
    (∑ i, (if i = r then x else u i) *
          (if i = r then y else v i - h i * (v r / h r))) =
      (∑ i, u i * v i) + x*y := by
  have entry : ∀ i, (if i = r then x else u i) *
      (if i = r then y else v i - h i * (v r / h r)) =
      (u i * v i - u i * h i * (v r / h r)) + (if i = r then x*y else 0) := by
    intro i
    by_cases hir : i = r
    · subst i
      have hcancel : h r * (v r / h r) = v r := by
        rw [mul_comm, div_mul_cancel₀ _ hr]
      simp [mul_assoc, hcancel]
    · simp only [ite_eq_right hir, add_zero, mul_sub, mul_assoc]
  simp only [entry, Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.sum_mul, hu, zero_mul, sub_zero]
  simp

#print axioms schur
#print axioms annihilate
#print axioms recycle
end GridDisplacement
