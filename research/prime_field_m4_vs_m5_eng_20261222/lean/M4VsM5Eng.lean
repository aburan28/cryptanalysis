/-
  M4VsM5Eng.lean — Zero-dependency core Lean 4 formalization of the exact
  balanced k-sum table-size and search-work exponent ladder for prime-field
  ECDLP index calculus across m = 3, 4, 5, 6, 7.

  All fractions a/b are compared via exact Nat cross-multiplication (a * d < c * b).
  Zero `sorry`, zero custom axioms.
-/

namespace M4VsM5Eng

/-- Exact rational comparison `a / b < c / d` for positive denominators `b, d`. -/
def ratLt (a b c d : Nat) : Prop := a * d < c * b

/-- Exact rational equality `a / b = c / d` for positive denominators `b, d`. -/
def ratEq (a b c d : Nat) : Prop := a * d = c * b

/-- Exact rational bound `a / b ≥ c / d` for positive denominators `b, d`. -/
def ratGe (a b c d : Nat) : Prop := c * b ≤ a * d

/-- Left k-sum arity `ceil(m / 2)` in a balanced `(left, right)` MITM split. -/
def leftArity (m : Nat) : Nat := (m + 1) / 2

/-- Right k-sum arity `floor(m / 2)` in a balanced `(left, right)` MITM split. -/
def rightArity (m : Nat) : Nat := m / 2

/-- Search exponent numerator `(1 + floor(m / 2))` over denominator `m`,
    corresponding to `|B| * |R| ~ p^{(1 + floor(m / 2)) / m}`. -/
def searchNum (m : Nat) : Nat := 1 + rightArity m

/-- Theorem 1: Left and right arities sum to `m`. -/
theorem split_sum (m : Nat) : leftArity m + rightArity m = m := by
  unfold leftArity rightArity
  omega

/-- Theorem 2: Exact left-table exponent ladder `1/2 < 4/7 < 3/5 < 2/3`. -/
theorem table_exponent_ladder :
    ratLt 1 2 4 7 ∧ ratLt 4 7 3 5 ∧ ratLt 3 5 2 3 := by
  unfold ratLt
  decide

/-- Theorem 3: Even-`m` balanced table exponents equal `1/2` (`m = 4, 6`). -/
theorem even_table_exp_eq_half :
    ratEq (leftArity 4) 4 1 2 ∧ ratEq (leftArity 6) 6 1 2 := by
  unfold ratEq leftArity
  decide

/-- Theorem 4: Odd-`m` balanced table exponents match `3/5` (`m = 5`), `4/7` (`m = 7`),
    and `2/3` (`m = 3`). -/
theorem odd_table_exp_exact :
    ratEq (leftArity 5) 5 3 5 ∧
    ratEq (leftArity 7) 7 4 7 ∧
    ratEq (leftArity 3) 3 2 3 := by
  unfold ratEq leftArity
  decide

/-- Theorem 5: Every balanced split has table exponent `≥ 1/2` (`2 * ceil(m/2) ≥ m`). -/
theorem table_exp_ge_half (m : Nat) : ratGe (leftArity m) m 1 2 := by
  unfold ratGe leftArity
  omega

/-- Theorem 6: Every odd `m` has strictly larger table exponent than `1/2`. -/
theorem odd_table_exp_gt_half (k : Nat) :
    ratLt 1 2 (leftArity (2 * k + 1)) (2 * k + 1) := by
  unfold ratLt leftArity
  omega

/-- Theorem 7: Search-work exponent ordering among `m = 4, 5, 6`:
    `m=5 (3/5) < m=6 (2/3) < m=4 (3/4)`, and all are strictly above Pollard rho (`1/2`). -/
theorem search_exponent_ladder :
    ratLt 1 2 (searchNum 5) 5 ∧
    ratLt (searchNum 5) 5 (searchNum 6) 6 ∧
    ratLt (searchNum 6) 6 (searchNum 4) 4 := by
  unfold ratLt searchNum rightArity
  decide

/-- Theorem 8: For every `m ≥ 3`, search-work exponent `(1 + floor(m/2)) / m > 1/2`. -/
theorem search_exp_gt_rho (m : Nat) (_hm : 3 ≤ m) :
    ratLt 1 2 (searchNum m) m := by
  unfold ratLt searchNum rightArity
  omega

/-- Theorem 9: Exact combined exponent `max(table_exp, search_exp)` for `m = 4, 5, 6`:
    `m=5` achieves `3/5`, `m=6` achieves `2/3`, `m=4` achieves `3/4`. -/
theorem total_exp_m4_m5_m6 :
    max (leftArity 4) (searchNum 4) = 3 ∧
    max (leftArity 5) (searchNum 5) = 3 ∧
    max (leftArity 6) (searchNum 6) = 4 := by
  unfold leftArity searchNum rightArity
  decide

/-- Theorem 10: General asymptotic barrier — for every `m ≥ 3`,
    `searchNum m = 1 + floor(m/2) > m/2` implies `2 * searchNum m ≥ m + 1`. -/
theorem barrier_gap (m : Nat) (_hm : 3 ≤ m) :
    2 * searchNum m ≥ m + 1 := by
  unfold searchNum rightArity
  omega

end M4VsM5Eng
