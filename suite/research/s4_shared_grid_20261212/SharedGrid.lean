import Mathlib.Algebra.Polynomial.Coeff
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Finset.Max
import Mathlib.Algebra.Field.Defs

/-!
Evaluation of the Hasse products on split monic polynomials. This file concerns
only the grid. It has no hypotheses about the characteristic or the quartic.
-/
namespace SharedGrid
open Polynomial Finset
variable {ι K : Type} [Fintype ι] [DecidableEq ι] [Field K]

noncomputable section

/-- Coefficient of Z^n after translating the factored polynomial by x i. -/
def jet (x : ι → K) (l : ι → ℕ) (i : ι) (n : ℕ) : K :=
  (∏ j, (X + C (x i - x j)) ^ l j : K[X]).coeff n

def entry (x : ι → K) (k l : ι → ℕ) : K := ∏ i, jet x l i (k i)

theorem jet_factor (x : ι → K) (l : ι → ℕ) (i : ι) (n : ℕ) :
    jet x l i n =
      if l i ≤ n then
        (∏ j ∈ univ.erase i, (X + C (x i - x j)) ^ l j : K[X]).coeff (n - l i)
      else 0 := by
  unfold jet
  rw [← mul_prod_erase univ _ (mem_univ i)]
  simp only [sub_self, map_zero, add_zero, coeff_X_pow_mul']

theorem support (x : ι → K) (k l : ι → ℕ) (h : entry x k l ≠ 0) :
    ∀ i, l i ≤ k i := by
  intro i
  by_contra hn
  apply h
  exact prod_eq_zero (mem_univ i) (by rw [jet_factor, ite_eq_right hn])

/-- In particular every cubic multiset annihilates every row of index sum ≤ 2. -/
theorem vanishes (x : ι → K) (k l : ι → ℕ) (h : ∑ i, k i < ∑ i, l i) :
    entry x k l = 0 := by
  by_contra hn
  exact h.not_ge (sum_le_sum fun i _ => support x k l hn i)

theorem diagonal (x : ι → K) (hx : Function.Injective x) (l : ι → ℕ) :
    entry x l l ≠ 0 := by
  refine prod_ne_zero_iff.mpr fun i _ => ?_
  rw [jet_factor, ite_eq_left le_rfl, Nat.sub_self, ← constantCoeff_apply, map_prod]
  refine prod_ne_zero_iff.mpr fun j hj => ?_
  have h : x i ≠ x j := fun e => (mem_erase.mp hj).1 (hx e).symm
  rw [map_pow, map_add, constantCoeff_apply, constantCoeff_apply, coeff_X_zero, coeff_C_zero, zero_add]
  exact pow_ne_zero _ (sub_ne_zero.mpr h)

/-- Any linear relation among the rows is trivial. Choose the largest
index sum with nonzero coefficient and evaluate at the same column. -/
theorem independent (x : ι → K) (hx : Function.Injective x)
    (s : Finset (ι → ℕ)) (a : (ι → ℕ) → K)
    (h : ∀ l ∈ s, ∑ k ∈ s, a k * entry x k l = 0) :
    ∀ k ∈ s, a k = 0 := by
  classical
  intro k hk
  by_contra ha
  obtain ⟨l, hl, hmax⟩ := exists_max_image (s.filter fun b => a b ≠ 0)
    (fun b => ∑ i, b i) ⟨k, mem_filter.mpr ⟨hk, ha⟩⟩
  obtain ⟨hls, hal⟩ := mem_filter.mp hl
  have hz := h l hls
  rw [sum_eq_single l] at hz
  · exact mul_ne_zero hal (diagonal x hx l) hz
  · intro b hb hbl
    by_contra hn
    have hab : a b ≠ 0 := left_ne_zero_of_mul hn
    have hle := support x b l (right_ne_zero_of_mul hn)
    have hlt : ∃ i ∈ (univ : Finset ι), l i < b i := by
      by_contra no
      apply hbl
      exact funext fun i => le_antisymm (le_of_not_gt fun hi => no ⟨i, mem_univ i, hi⟩) (hle i)
    exact (hmax b (mem_filter.mpr ⟨hb, hab⟩)).not_gt
      (sum_lt_sum (fun i _ => hle i) hlt)
  · exact fun no => (no hls).elim

end

/-- Arithmetic of the ordered monomial complement, for w ≥ 5. -/
theorem ordered (w : ℕ) (hw : 5 ≤ w) :
    (∀ i j k : ℕ, i < w → j < w → k < w → (i < 4 ∨ j < 4 ∨ k < 4) →
      i + j + k < 2*w + 2) ∧
    (3 < w ∧ w - 1 < w ∧ 3 + (w - 1) + (w - 1) = 2*w + 1) := by
  constructor
  · intro i j k hi hj hk hs
    omega
  · omega

#print axioms vanishes
#print axioms diagonal
#print axioms independent
#print axioms ordered
end SharedGrid
