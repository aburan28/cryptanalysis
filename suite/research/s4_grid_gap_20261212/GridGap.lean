module

public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! Counting portion of the cubic multiset gap argument. All census
variables count objects in ordinary integers, even in small characteristic. -/
@[expose] public section
namespace GridGap

/-- Count a row of fibers with at most t exceptional second coordinates.
A regular fiber has at most t values, an exceptional one at most n. -/
theorem fibers {ι : Type} (D : Finset ι) (hits extra : ι → ℤ) (n t : ℤ)
    (size : (D.card : ℤ) = n) (ht : t ≤ n)
    (few : ∑ i ∈ D, extra i ≤ t)
    (bound : ∀ i ∈ D, hits i ≤ t + extra i * (n-t)) :
    ∑ i ∈ D, hits i ≤ 2*t*n-t^2 := by
  have h := Finset.sum_le_sum bound
  rw [Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul,
      size, ← Finset.sum_mul] at h
  linarith only [h, mul_le_mul_of_nonneg_right few (sub_nonneg.mpr ht)]

/-- Orbit sizes for distinct triples, exactly two equal entries and three
equal entries. The transposition fixes one ordering in either repeated case. -/
theorem orbits (a b c : ℤ) :
    6 * (a+b+c) = (6*a+3*b+c) + 3*(b+c) + 2*c := by ring

/-- The three coefficients forced to vanish by an identically singular
linear fiber matrix give a product over the roots after clearing d². -/
theorem singular {K : Type} [CommRing K] (a b c d x y z : K)
    (h₁ : a*d = b*c) (h₂ : b*d = c^2) :
    d^2*(a+b*(x+y+z)+c*(x*y+x*z+y*z)+d*x*y*z) =
      (d*x+c)*(d*y+c)*(d*z+c) := by
  have ha : a*d^2 = c^3 := by
    calc
      _ = a*d*d := by ring
      _ = b*c*d := by rw [h₁]
      _ = b*d*c := by ring
      _ = _ := by rw [h₂]; ring
  calc
    _ = a*d^2 + b*d*d*(x+y+z) + d^2*c*(x*y+x*z+y*z) + d^3*x*y*z := by ring
    _ = _ := by rw [ha, h₂]; ring

/-- The ordinary and repeated-locus cases after removing 4-t domain roots.
s is the residual multiset count. o, a, b are ordered and fixed counts.
In the repeated-locus case o bounds ordered distinct triples only. -/
theorem gap (n t s o a b : ℤ) (ht : t = 1 ∨ t = 2 ∨ t = 3 ∨ t = 4)
    (large : 13 ≤ n+4-t)
    (counts :
       (6*s = o+3*a+2*b ∧ a ≤ 3*t*n ∧ b ≤ n ∧
        (if t = 1 then o ≤ n^2+2*(n-1) else o ≤ 2*t*n^2-t^2*n)) ∨
       (6*s ≤ 6*n^2+o ∧
        ((t = 3 ∧ o ≤ n^2+2*(n-1)) ∨ (t = 4 ∧ o ≤ 4*n^2-4*n)))) :
    2*(n+4-t)*(n-8-t) ≤
      n*(n+1)*(n+2) - (n-t)*(n-t+1)*(n-t+2) - 6*s := by
  have hn : 10 ≤ n := by rcases ht with h|h|h|h <;> omega
  have square := mul_nonneg (show 0 ≤ n-10 by omega) (show 0 ≤ n-10 by omega)
  rcases counts with ⟨h, ha, hb, ho⟩ | ⟨h, ⟨r,ho⟩ | ⟨r,ho⟩⟩
  · rcases ht with h₁|h₁|h₁|h₁ <;> subst t <;> norm_num at ho <;> linarith
  · subst t; linarith
  · subst t; linarith

#print axioms fibers
#print axioms orbits
#print axioms singular
#print axioms gap
end GridGap
