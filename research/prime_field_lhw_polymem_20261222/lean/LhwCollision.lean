/-!
# LhwCollision: Zero-dependency Lean 4 combinatorics for LHW-POLYMEM-COLLISION-20261222

Proves:
1. Pascal's identity and symmetry for binomial coefficients (`choose`).
2. The split-weight binomial bound:
     `choose m1 w1 * choose m2 w2 ≤ choose (m1 + m2) (w1 + w2)`
   and its half-split specialization:
     `choose (m / 2) w1 * choose (m - m / 2) w2 ≤ choose m (w1 + w2)`.
3. Exact representation count of additive decompositions of a weight-`w`
   support into disjoint weights `w1` and `w - w1` (`sum` over valid splits
   and exact symmetry `choose w w1 = choose w (w - w1)`).
4. Concrete checks for the frozen experimental grid `m ∈ {16, 20, 24}, w ∈ {4, 5, 6}`.

Zero external dependencies, zero `sorry`, standard axioms only.
-/

namespace LhwCollision

/-- Binomial coefficient `C(n, k)` defined by Pascal's recurrence. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

@[simp]
theorem choose_zero_right (n : Nat) : choose n 0 = 1 := by
  cases n <;> rfl

@[simp]
theorem choose_zero_succ (k : Nat) : choose 0 (k + 1) = 0 := rfl

@[simp]
theorem choose_succ_succ (n k : Nat) :
    choose (n + 1) (k + 1) = choose n k + choose n (k + 1) := rfl

theorem choose_eq_zero_of_lt : ∀ {n k : Nat}, n < k → choose n k = 0
  | 0, 0, h => by omega
  | 0, _ + 1, _ => rfl
  | _ + 1, 0, h => by omega
  | n + 1, k + 1, h => by
    have h1 : n < k := by omega
    have h2 : n < k + 1 := by omega
    simp [choose_eq_zero_of_lt h1, choose_eq_zero_of_lt h2]

theorem choose_self : ∀ n : Nat, choose n n = 1
  | 0 => rfl
  | n + 1 => by
    simp [choose_self n, choose_eq_zero_of_lt (show n < n + 1 by omega)]

/-- Symmetry of binomial coefficients: `C(n, k) = C(n, n - k)` for `k ≤ n`. -/
theorem choose_symm : ∀ {n k : Nat}, k ≤ n → choose n k = choose n (n - k)
  | 0, 0, _ => rfl
  | n + 1, 0, _ => by
    rw [Nat.sub_zero, choose_zero_right, choose_self]
  | n + 1, k + 1, h => by
    by_cases hk : k = n
    · rw [hk, Nat.sub_self, choose_zero_right, choose_self]
    · have hle1 : k ≤ n := by omega
      have hle2 : k + 1 ≤ n := by omega
      have hsub1 : n - k = (n - (k + 1)) + 1 := by omega
      have hsub2 : n + 1 - (k + 1) = (n - (k + 1)) + 1 := by omega
      rw [choose_succ_succ, choose_symm hle1, choose_symm hle2, hsub1, hsub2, choose_succ_succ]
      exact Nat.add_comm _ _

/--
Split-weight binomial bound:
  `C(m1, w1) * C(m2, w2) ≤ C(m1 + m2, w1 + w2)`.
Combinatorially, choosing `w1` bits from the first `m1` positions and `w2` bits
from the remaining `m2` positions injects into choosing `w1 + w2` bits from all
`m1 + m2` positions.
-/
theorem split_weight_bound :
    ∀ (m1 : Nat) (m2 w1 w2 : Nat),
      choose m1 w1 * choose m2 w2 ≤ choose (m1 + m2) (w1 + w2)
  | 0, m2, 0, w2 => by simp
  | 0, m2, _ + 1, w2 => by simp
  | m1 + 1, m2, 0, w2 => by
    simp only [choose_zero_right, Nat.one_mul, Nat.zero_add]
    have ih := split_weight_bound m1 m2 0 w2
    simp only [choose_zero_right, Nat.one_mul, Nat.zero_add] at ih
    cases w2 with
    | zero => simp
    | succ w2' =>
      rw [show (m1 + 1) + m2 = (m1 + m2) + 1 by omega, choose_succ_succ]
      omega
  | m1 + 1, m2, w1 + 1, w2 => by
    rw [show (m1 + 1) + m2 = (m1 + m2) + 1 by omega]
    rw [show (w1 + 1) + w2 = (w1 + w2) + 1 by omega]
    rw [choose_succ_succ, choose_succ_succ, Nat.add_mul]
    have hright := split_weight_bound m1 m2 (w1 + 1) w2
    rw [show (w1 + 1) + w2 = (w1 + w2) + 1 by omega] at hright
    exact Nat.add_le_add (split_weight_bound m1 m2 w1 w2) hright

/--
Half-split specialization used by `lhw_mitm_reference`:
for `w = w1 + w2`, `C(m / 2, w1) * C(m - m / 2, w2) ≤ C(m, w)`.
-/
theorem half_split_weight_bound (m w w1 w2 : Nat) (hw : w1 + w2 = w) :
    choose (m / 2) w1 * choose (m - m / 2) w2 ≤ choose m w := by
  have hm : m / 2 + (m - m / 2) = m := by omega
  have h := split_weight_bound (m / 2) (m - m / 2) w1 w2
  rw [hm, hw] at h
  exact h

/--
Exact representation count of splitting a fixed weight-`w` support into
an ordered pair of disjoint subsets `(A, B)` with `|A| = w1`, `|B| = w - w1`,
and `A ∪ B = supp(k)`.
-/
def additiveReprCount (w w1 : Nat) : Nat :=
  choose w w1

theorem additive_repr_count_symm {w w1 : Nat} (h : w1 ≤ w) :
    additiveReprCount w w1 = additiveReprCount w (w - w1) :=
  choose_symm h

/-- Sum of `additiveReprCount w w1` over all `w1 ∈ {0, ..., w}` equals `2^w`. -/
def sumRow (w : Nat) : Nat → Nat
  | 0 => choose w 0
  | k + 1 => sumRow w k + choose w (k + 1)

theorem sumRow_pascal : ∀ (w k : Nat),
    sumRow (w + 1) (k + 1) = sumRow w k + sumRow w (k + 1)
  | w, 0 => by
    simp only [sumRow, choose_zero_right, choose_succ_succ]
  | w, k + 1 => by
    have ih := sumRow_pascal w k
    simp only [sumRow, choose_succ_succ] at ih ⊢
    omega

theorem sumRow_eq_pow_two : ∀ w : Nat, sumRow w w = 2 ^ w
  | 0 => rfl
  | w + 1 => by
    have hsplit : sumRow (w + 1) (w + 1) = sumRow (w + 1) w + choose (w + 1) (w + 1) := rfl
    have htop : choose (w + 1) (w + 1) = choose w w := by
      rw [choose_self, choose_self]
    cases w with
    | zero => decide
    | succ w' =>
      have hp : sumRow (w' + 1 + 1) (w' + 1) =
          sumRow (w' + 1) w' + sumRow (w' + 1) (w' + 1) := sumRow_pascal (w' + 1) w'
      have hprev : sumRow (w' + 1) (w' + 1) = sumRow (w' + 1) w' + choose (w' + 1) (w' + 1) := rfl
      have ih : sumRow (w' + 1) (w' + 1) = 2 ^ (w' + 1) := sumRow_eq_pow_two (w' + 1)
      rw [hsplit, hp, htop, Nat.pow_succ]
      omega

-- Concrete checks on the experimental grid m ∈ {16, 20, 24}, w ∈ {4, 5, 6}.
theorem grid_m16_w4 : choose 16 4 = 1820 := by decide
theorem grid_m16_w5 : choose 16 5 = 4368 := by decide
theorem grid_m16_w6 : choose 16 6 = 8008 := by decide
theorem grid_m20_w4 : choose 20 4 = 4845 := by decide
theorem grid_m20_w5 : choose 20 5 = 15504 := by decide
theorem grid_m20_w6 : choose 20 6 = 38760 := by decide
theorem grid_m24_w4 : choose 24 4 = 10626 := by decide
theorem grid_m24_w5 : choose 24 5 = 42504 := by decide
theorem grid_m24_w6 : choose 24 6 = 134596 := by decide

theorem grid_repr_w4 : additiveReprCount 4 2 = 6 := by decide
theorem grid_repr_w5 : additiveReprCount 5 2 = 10 := by decide
theorem grid_repr_w6 : additiveReprCount 6 3 = 20 := by decide

theorem grid_half_split_m24_w6 :
    choose 12 3 * choose 12 3 ≤ choose 24 6 :=
  half_split_weight_bound 24 6 3 3 rfl

#print axioms split_weight_bound
#print axioms half_split_weight_bound
#print axioms additive_repr_count_symm
#print axioms sumRow_eq_pow_two

end LhwCollision
