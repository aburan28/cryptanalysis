/-
  M7AsymSplit.lean — Zero-dependency core Lean 4 formalization of the exact
  asymmetric MITM split exponent bounds for prime-field ECDLP index calculus:
  for any split (a, b) with m = a + b > 0,
    max(a, b) / (a + b) ≥ 1/2,
  with strict inequality max(a, b) / (a + b) > 1/2 whenever a ≠ b.

  Also formalizes the exact exponent comparison across:
  - m5_asym_3_2 : (3, 2) -> table 3/5, search 3/5
  - m6_bal_3_3  : (3, 3) -> table 1/2, search 2/3
  - m6_asym_4_2 : (4, 2) -> table 2/3, search 1/2
  - m7_asym_4_3 : (4, 3) -> table 4/7, search 4/7

  All fractions a/b are compared via exact Nat cross-multiplication.
  Zero `sorry`, standard axioms only.
-/

namespace M7AsymSplit

/-- Exact rational strict inequality `a / b < c / d` for positive denominators `b, d`. -/
def ratLt (a b c d : Nat) : Prop := a * d < c * b

/-- Exact rational equality `a / b = c / d` for positive denominators `b, d`. -/
def ratEq (a b c d : Nat) : Prop := a * d = c * b

/-- Exact rational bound `a / b ≥ c / d` for positive denominators `b, d`. -/
def ratGe (a b c d : Nat) : Prop := c * b ≤ a * d

/-- Theorem 1: For every asymmetric or symmetric split `(a, b)`,
    `max(a, b) / (a + b) ≥ 1 / 2`. -/
theorem max_split_ge_half (a b : Nat) : ratGe (max a b) (a + b) 1 2 := by
  unfold ratGe
  omega

/-- Theorem 2: Whenever `a ≠ b`, the split is strictly asymmetric and
    `max(a, b) / (a + b) > 1 / 2`. -/
theorem asym_split_gt_half (a b : Nat) (hne : a ≠ b) :
    ratLt 1 2 (max a b) (a + b) := by
  unfold ratLt
  omega

/-- Theorem 3: Equality `max(a, b) / (a + b) = 1 / 2` holds iff `a = b`. -/
theorem max_split_eq_half_iff (a b : Nat) :
    ratEq (max a b) (a + b) 1 2 ↔ a = b := by
  unfold ratEq
  omega

/-- Theorem 4: For any split `(a, b)` with `a ≥ b ≥ 1`, the query/search exponent
    `(1 + b) / (a + b)` satisfies `(1 + b) / (a + b) ≥ 1 / 2` whenever `b + 2 ≥ a`. -/
theorem search_split_ge_half (a b : Nat) (h : a ≤ b + 2) :
    ratGe (1 + b) (a + b) 1 2 := by
  unfold ratGe
  omega

/-- Theorem 5: Combined exponent `max(max(a, b), 1 + b) / (a + b) ≥ 1 / 2` for ALL `(a, b)`. -/
theorem combined_split_ge_half (a b : Nat) :
    ratGe (max (max a b) (1 + b)) (a + b) 1 2 := by
  unfold ratGe
  omega

/-- Theorem 6: Combined exponent is strictly `> 1 / 2` whenever `a ≠ b` OR `b ≥ 1`. -/
theorem combined_split_gt_half (a b : Nat) (_h : a ≠ b ∨ 1 ≤ b) :
    ratLt 1 2 (max (max a b) (1 + b)) (a + b) := by
  unfold ratLt
  omega

/-- Theorem 7: Exact combined exponent ordering:
    `rho (1/2) < m7_asym_4_3 (4/7) < m5_asym_3_2 (3/5) < m6_asym_4_2 (2/3)`. -/
theorem asym_exponent_ladder :
    ratLt 1 2 4 7 ∧ ratLt 4 7 3 5 ∧ ratLt 3 5 2 3 := by
  unfold ratLt
  decide

/-- Theorem 8: Exact table exponents match the four split shapes. -/
theorem exact_table_exponents :
    ratEq (max 3 2) (3 + 2) 3 5 ∧
    ratEq (max 3 3) (3 + 3) 1 2 ∧
    ratEq (max 4 2) (4 + 2) 2 3 ∧
    ratEq (max 4 3) (4 + 3) 4 7 := by
  unfold ratEq
  decide

/-- Theorem 9: Exact search exponents `(1 + b) / (a + b)` match the four split shapes. -/
theorem exact_search_exponents :
    ratEq (1 + 2) (3 + 2) 3 5 ∧
    ratEq (1 + 3) (3 + 3) 2 3 ∧
    ratEq (1 + 2) (4 + 2) 1 2 ∧
    ratEq (1 + 3) (4 + 3) 4 7 := by
  unfold ratEq
  decide

/-- Theorem 10: `m7_asym_4_3` strictly improves the combined exponent over `m5_asym_3_2`,
    and `m6_asym_4_2` matches `m6_bal_3_3`'s combined exponent `2/3` by trading
    search exponent (`2/3 -> 1/2`) for table exponent (`1/2 -> 2/3`). -/
theorem tradeoff_identities :
    ratLt (max (max 4 3) (1 + 3)) (4 + 3) (max (max 3 2) (1 + 2)) (3 + 2) ∧
    ratEq (max (max 4 2) (1 + 2)) (4 + 2) (max (max 3 3) (1 + 3)) (3 + 3) := by
  unfold ratLt ratEq
  decide

end M7AsymSplit
