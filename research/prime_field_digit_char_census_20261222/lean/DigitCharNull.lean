/-
  DigitCharNull.lean
  Zero-dependency core Lean 4 (v4.34.1) formalization for DIGIT-CHAR-CENSUS-20261222.

  Proves:
  1. PGL_2 affine shift non-invariance of base-2 digit sum s_2 and binary parity (s_2 mod 2).
  2. Zero-mean balance and orthogonality (inner-product cancellation) of {-1, +1} characters
     on finite domains.
-/

namespace DigitCharNull

/-- Base-2 digit sum (popcount) defined by recursion on natural numbers. -/
def digitSum2 (n : Nat) : Nat :=
  if h : n = 0 then 0
  else (n % 2) + digitSum2 (n / 2)
termination_by n
decreasing_by
  exact Nat.div_lt_self (Nat.pos_of_ne_zero h) (by decide)

/-- Base-2 parity character taking values in {-1, +1}. -/
def parityChar (n : Nat) : Int :=
  if digitSum2 n % 2 = 0 then 1 else -1

/-- Exact step identity for even numbers: s_2(2k + 1) = s_2(2k) + 1. -/
theorem digitSum2_even_succ (k : Nat) :
    digitSum2 (2 * k + 1) = digitSum2 (2 * k) + 1 := by
  have h1 : 2 * k + 1 ≠ 0 := by omega
  have hdiv1 : (2 * k + 1) / 2 = k := by omega
  have hmod1 : (2 * k + 1) % 2 = 1 := by omega
  rw [digitSum2]
  simp only [h1, ↓reduceDIte, hmod1, hdiv1]
  cases hk : k with
  | zero =>
    have h0 : digitSum2 0 = 0 := by rw [digitSum2]; simp
    simp [h0]
  | succ m =>
    have h2 : 2 * (m + 1) ≠ 0 := by omega
    have hdiv2 : (2 * (m + 1)) / 2 = m + 1 := by omega
    have hmod2 : (2 * (m + 1)) % 2 = 0 := by omega
    have heq : digitSum2 (2 * (m + 1)) = digitSum2 (m + 1) := by
      rw [digitSum2]
      simp only [h2, ↓reduceDIte, hmod2, hdiv2]
      omega
    omega

/-- Affine shift x ↦ x + 1 flips the parity character at every even x. -/
theorem parityChar_even_succ_neg (k : Nat) :
    parityChar (2 * k + 1) = -parityChar (2 * k) := by
  unfold parityChar
  rw [digitSum2_even_succ k]
  by_cases h : digitSum2 (2 * k) % 2 = 0
  · have h1 : (digitSum2 (2 * k) + 1) % 2 ≠ 0 := by omega
    simp [h, h1]
  · have h1 : (digitSum2 (2 * k) + 1) % 2 = 0 := by omega
    simp [h, h1]

/-- Affine shift x ↦ x + 1 does NOT preserve base-2 digit sum s_2. -/
theorem digitSum2_not_shift_invariant :
    ∃ x : Nat, digitSum2 (x + 1) ≠ digitSum2 x := by
  refine ⟨0, ?_⟩
  have h0 : digitSum2 0 = 0 := by rw [digitSum2]; simp
  have h1 : digitSum2 1 = 1 := by rw [digitSum2]; simp [h0]
  rw [h0, h1]
  decide

/-- Affine shift x ↦ x + 1 does NOT preserve binary parity character (-1)^{s_2(x)}. -/
theorem parityChar_not_shift_invariant :
    ∃ x : Nat, parityChar (x + 1) ≠ parityChar x := by
  refine ⟨0, ?_⟩
  have h := parityChar_even_succ_neg 0
  have hp : parityChar 0 = 1 := by
    unfold parityChar
    have h0 : digitSum2 0 = 0 := by rw [digitSum2]; simp
    simp [h0]
  rw [show (0 : Nat) + 1 = 2 * 0 + 1 from rfl, h, hp]
  decide

/-- Exact counterexample proving affine shift x ↦ x + 1 is not even uniformly sign-flipping
    on parityChar: at x = 1, s_2(1) = s_2(2) = 1 so parityChar(2) = parityChar(1),
    whereas at x = 0, parityChar(1) = -parityChar(0). -/
theorem parityChar_not_shift_covariant :
    (∃ x : Nat, parityChar (x + 1) = -parityChar x) ∧
    (∃ y : Nat, parityChar (y + 1) = parityChar y) := by
  constructor
  · exact ⟨0, parityChar_even_succ_neg 0⟩
  · refine ⟨1, ?_⟩
    have h0 : digitSum2 0 = 0 := by rw [digitSum2]; simp
    have h1 : digitSum2 1 = 1 := by rw [digitSum2]; simp [h0]
    have h2 : digitSum2 2 = 1 := by rw [digitSum2]; simp [h1]
    unfold parityChar
    simp [h1, h2]

/-- General non-invariance under any non-trivial PGL_2 translation map on Nat:
    if a character satisfies f(0) ≠ f(1), then the affine translation τ(x) = x + 1
    fails to leave f invariant. -/
theorem non_invariant_under_unit_shift (f : Nat → Int) (h : f 1 ≠ f 0) :
    ¬ (∀ x : Nat, f (x + 1) = f x) := by
  intro hall
  exact h (hall 0)

/-- Sum of an integer-valued character over a finite list of domain points. -/
def charSum (f : α → Int) : List α → Int
  | [] => 0
  | x :: xs => f x + charSum f xs

/-- Finite inner product of two integer-valued characters over a list of domain points. -/
def charInner (f g : α → Int) : List α → Int
  | [] => 0
  | x :: xs => f x * g x + charInner f g xs

/-- Count of points where a character equals a target value. -/
def countVal (f : α → Int) (target : Int) : List α → Nat
  | [] => 0
  | x :: xs => (if f x = target then 1 else 0) + countVal f target xs

/-- Exact sum decomposition for any {-1, +1}-valued character. -/
theorem charSum_pm1 (f : α → Int) (xs : List α)
    (hpm : ∀ x, x ∈ xs → f x = 1 ∨ f x = -1) :
    charSum f xs = (countVal f 1 xs : Int) - (countVal f (-1) xs : Int) := by
  induction xs with
  | nil => simp [charSum, countVal]
  | cons x rest ih =>
    have hx := hpm x (by simp)
    have hrest : ∀ y, y ∈ rest → f y = 1 ∨ f y = -1 := fun y hy => hpm y (by simp [hy])
    have ihr := ih hrest
    cases hx with
    | inl h1 =>
      have hne : (1 : Int) ≠ -1 := by decide
      simp only [charSum, countVal, h1, hne, ↓reduceIte, ihr]
      omega
    | inr hm1 =>
      have hne : (-1 : Int) ≠ 1 := by decide
      simp only [charSum, countVal, hm1, hne, ↓reduceIte, ihr]
      omega

/-- A balanced {-1, +1} character (equal numbers of +1 and -1) has zero mean (sum = 0). -/
theorem balanced_pm1_zero_sum (f : α → Int) (xs : List α)
    (hpm : ∀ x, x ∈ xs → f x = 1 ∨ f x = -1)
    (hbal : countVal f 1 xs = countVal f (-1) xs) :
    charSum f xs = 0 := by
  rw [charSum_pm1 f xs hpm, hbal]
  omega

/-- Product of two {-1, +1}-valued characters is itself {-1, +1}-valued. -/
theorem prod_pm1 (f g : α → Int) (xs : List α)
    (hf : ∀ x, x ∈ xs → f x = 1 ∨ f x = -1)
    (hg : ∀ x, x ∈ xs → g x = 1 ∨ g x = -1) :
    ∀ x, x ∈ xs → f x * g x = 1 ∨ f x * g x = -1 := by
  intro x hx
  cases hf x hx with
  | inl hf1 =>
    cases hg x hx with
    | inl hg1 => left; simp [hf1, hg1]
    | inr hgm => right; simp [hf1, hgm]
  | inr hfm =>
    cases hg x hx with
    | inl hg1 => right; simp [hfm, hg1]
    | inr hgm => left; simp [hfm, hgm]

/-- The inner product of f and g equals the character sum of the pointwise product f * g. -/
theorem charInner_eq_charSum_prod (f g : α → Int) (xs : List α) :
    charInner f g xs = charSum (fun x => f x * g x) xs := by
  induction xs with
  | nil => simp [charInner, charSum]
  | cons x rest ih => simp [charInner, charSum, ih]

/-- Orthogonality: if two {-1, +1} characters have a balanced pointwise product
    (equal agreement and disagreement counts), their inner product is identically zero. -/
theorem orthogonal_pm1_inner_zero (f g : α → Int) (xs : List α)
    (hf : ∀ x, x ∈ xs → f x = 1 ∨ f x = -1)
    (hg : ∀ x, x ∈ xs → g x = 1 ∨ g x = -1)
    (hbal : countVal (fun x => f x * g x) 1 xs = countVal (fun x => f x * g x) (-1) xs) :
    charInner f g xs = 0 := by
  rw [charInner_eq_charSum_prod]
  exact balanced_pm1_zero_sum (fun x => f x * g x) xs (prod_pm1 f g xs hf hg) hbal

/-- Self-inner-product of any {-1, +1} character equals the domain cardinality. -/
theorem charInner_self_pm1 (f : α → Int) (xs : List α)
    (hf : ∀ x, x ∈ xs → f x = 1 ∨ f x = -1) :
    charInner f f xs = (xs.length : Int) := by
  induction xs with
  | nil => simp [charInner]
  | cons x rest ih =>
    have hx := hf x (by simp)
    have hrest : ∀ y, y ∈ rest → f y = 1 ∨ f y = -1 := fun y hy => hf y (by simp [hy])
    simp only [charInner, List.length_cons, ih hrest]
    cases hx with
    | inl h1 => simp [h1]; omega
    | inr hm1 => simp [hm1]; omega

#print axioms digitSum2_even_succ
#print axioms parityChar_even_succ_neg
#print axioms digitSum2_not_shift_invariant
#print axioms parityChar_not_shift_invariant
#print axioms parityChar_not_shift_covariant
#print axioms non_invariant_under_unit_shift
#print axioms balanced_pm1_zero_sum
#print axioms orthogonal_pm1_inner_zero
#print axioms charInner_self_pm1

end DigitCharNull
