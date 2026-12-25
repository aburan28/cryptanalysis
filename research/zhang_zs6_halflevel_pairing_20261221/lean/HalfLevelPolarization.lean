/-
  HalfLevelPolarization.lean — Core Lean 4 (zero external dependencies)
  Formalizes the algebraic identities underlying experiment ZS6-HALF-LEVEL-PAIRING:
  1. Scalar and multi-digit sum-of-squares polarization:
       2 * (u^2 + v^2) = (u + v)^2 + (u - v)^2
  2. Positional radix-B evaluation linearity and exact carry-transfer identity:
       u_l + v_l + c_in = d_l + B * c_out  (for l = 0, ..., g - 1)
       => sum_{l=0}^{g-1} (u_l + v_l) B^l = sum_{l=0}^{g-1} d_l B^l + c_top * B^g - c_0
  3. Exact carry confinement c_out in {-1, 0, +1} (existence and uniqueness)
     for balanced radix-B addition on D_B = [-floor(B/2), ceil(B/2) - 1] (B >= 2).
  4. Two-level integer square cross-term expansion isolating the level-coupling
     product 2 * B * d_0 * (d_1 + B * c_top) measured in P3.
-/

namespace HalfLevelPolarization

/-- Scalar quadratic polarization identity over `Int`. -/
theorem polarization_int (u v : Int) :
    2 * (u ^ 2 + v ^ 2) = (u + v) ^ 2 + (u - v) ^ 2 := by
  grind

/--Scalar cross-term isolation: `(u + v)^2 = u^2 + v^2 + 2 * u * v`. -/
theorem square_add_cross_term (u v : Int) :
    (u + v) ^ 2 = u ^ 2 + v ^ 2 + 2 * u * v := by
  grind

/-- Squared Euclidean digit norm `sum_l u_l^2` of an integer digit vector. -/
def normSq : List Int → Int
  | [] => 0
  | x :: xs => x ^ 2 + normSq xs

/-- Coordinatewise addition of equal-length digit vectors. -/
def vecAdd : List Int → List Int → List Int
  | [], _ => []
  | _, [] => []
  | x :: xs, y :: ys => (x + y) :: vecAdd xs ys

/-- Coordinatewise subtraction of equal-length digit vectors. -/
def vecSub : List Int → List Int → List Int
  | [], _ => []
  | _, [] => []
  | x :: xs, y :: ys => (x - y) :: vecSub xs ys

/-- Multi-digit carry-free polarization identity:
    `2 * (||u||^2 + ||v||^2) = ||u + v||_raw^2 + ||u - v||_raw^2`. -/
theorem polarization_vec (u v : List Int) (h : u.length = v.length) :
    2 * (normSq u + normSq v) = normSq (vecAdd u v) + normSq (vecSub u v) := by
  induction u generalizing v with
  | nil =>
    cases v with
    | nil => simp [normSq, vecAdd, vecSub]
    | cons _ _ => simp at h
  | cons x xs ih =>
    cases v with
    | nil => simp at h
    | cons y ys =>
      simp only [List.length_cons, Nat.add_right_cancel_iff] at h
      have ih_ys := ih ys h
      simp only [normSq, vecAdd, vecSub]
      grind

/-- Positional radix-`B` evaluation `sum_{l=0}^{g-1} d_l B^l` (least-significant digit first). -/
def radixEval (B : Int) : List Int → Int
  | [] => 0
  | d :: ds => d + B * radixEval B ds

/-- Positional radix-`B` evaluation commutes with coordinatewise vector addition. -/
theorem radixEval_vecAdd (B : Int) (u v : List Int) (h : u.length = v.length) :
    radixEval B (vecAdd u v) = radixEval B u + radixEval B v := by
  induction u generalizing v with
  | nil =>
    cases v with
    | nil => simp [radixEval, vecAdd]
    | cons _ _ => simp at h
  | cons x xs ih =>
    cases v with
    | nil => simp at h
    | cons y ys =>
      simp only [List.length_cons, Nat.add_right_cancel_iff] at h
      have ih_ys := ih ys h
      simp only [vecAdd, radixEval]
      grind

/-- Inductive specification of a `g`-level radix-`B` carry chain
    `u_l + v_l + c_{l} = d_l + B * c_{l+1}` threading input carry `c_in` to top carry `c_top`. -/
inductive CarryChain (B : Int) : List Int → List Int → List Int → Int → Int → Prop where
  | nil (c : Int) : CarryChain B [] [] [] c c
  | cons {u0 v0 d0 c_in c_mid c_top : Int} {us vs ds : List Int} :
      u0 + v0 + c_in = d0 + B * c_mid →
      CarryChain B us vs ds c_mid c_top →
      CarryChain B (u0 :: us) (v0 :: vs) (d0 :: ds) c_in c_top

/-- A valid carry chain preserves equal list lengths across `u`, `v`, and `d`. -/
theorem CarryChain.lengths_eq {B : Int} {u v d : List Int} {c0 c_top : Int}
    (hc : CarryChain B u v d c0 c_top) :
    u.length = d.length ∧ v.length = d.length := by
  induction hc with
  | nil _ => exact ⟨rfl, rfl⟩
  | cons _ _ ih =>
    simp only [List.length_cons, ih.1, ih.2, and_self]

/-- Exact radix-`B` carry-transfer identity for arbitrary initial carry `c0`:
    `sum_{l=0}^{g-1} (u_l + v_l) B^l = sum_{l=0}^{g-1} d_l B^l + c_top * B^g - c0`. -/
theorem carry_transfer_general {B : Int} {u v d : List Int} {c0 c_top : Int}
    (hc : CarryChain B u v d c0 c_top) :
    radixEval B (vecAdd u v) = radixEval B d + c_top * B ^ d.length - c0 := by
  induction hc with
  | nil c =>
    simp [vecAdd, radixEval]
  | @cons u0 v0 d0 c_in c_mid c_top us vs ds hstep _ ih =>
    simp only [vecAdd, radixEval, List.length_cons, Int.pow_succ]
    grind

/-- Exact radix-`B` carry-transfer identity with zero initial carry (`c0 = 0`):
    `radixEval B u + radixEval B v = radixEval B d + c_top * B^g`. -/
theorem carry_transfer_zero_in {B : Int} {u v d : List Int} {c_top : Int}
    (hc : CarryChain B u v d 0 c_top) :
    radixEval B u + radixEval B v = radixEval B d + c_top * B ^ d.length := by
  have hlen := hc.lengths_eq
  have hgen := carry_transfer_general hc
  have hadd := radixEval_vecAdd B u v (hlen.1.trans hlen.2.symm)
  grind

/-- Balanced radix-`B` digit range `D_B = [-(B / 2), (B + 1) / 2 - 1]` of width `B`. -/
def digitLo (B : Int) : Int := -(B / 2)
def digitHi (B : Int) : Int := (B + 1) / 2 - 1

def InBalancedDigit (B x : Int) : Prop :=
  digitLo B ≤ x ∧ x ≤ digitHi B

def InCarrySet (c : Int) : Prop :=
  c = -1 ∨ c = 0 ∨ c = 1

/-- `D_B` has exact width `B` (`digitHi B - digitLo B + 1 = B`) for every `B >= 2`. -/
theorem balanced_digit_span (B : Int) (_hB : 2 ≤ B) :
    digitHi B - digitLo B + 1 = B := by
  unfold digitHi digitLo
  omega

/-- Every single-level balanced radix-`B` step (`B >= 2`) with `u_l, v_l in D_B`
    and incoming carry `c_in in {-1, 0, +1}` produces an outgoing carry
    strictly confined to `{-1, 0, +1}` (`3` states per boundary). -/
theorem balanced_step_carry_confined (B u v c_in : Int)
    (hB : 2 ≤ B)
    (hu : InBalancedDigit B u)
    (hv : InBalancedDigit B v)
    (hc : InCarrySet c_in) :
    ∃ d c_out, InBalancedDigit B d ∧ InCarrySet c_out ∧ u + v + c_in = d + B * c_out := by
  unfold InBalancedDigit digitLo digitHi InCarrySet at *
  by_cases hlow : u + v + c_in < -(B / 2)
  · refine ⟨u + v + c_in + B, -1, ?_, Or.inl rfl, ?_⟩ <;> omega
  · by_cases hhigh : (B + 1) / 2 - 1 < u + v + c_in
    · refine ⟨u + v + c_in - B, 1, ?_, Or.inr (Or.inr rfl), ?_⟩ <;> omega
    · refine ⟨u + v + c_in, 0, ?_, Or.inr (Or.inl rfl), ?_⟩ <;> omega

/-- Uniqueness of `(d, c_out)` in `D_B x Z` for a radix-`B` carry step (`B >= 2`). -/
theorem balanced_step_unique (B d1 c1 d2 c2 : Int)
    (hB : 2 ≤ B)
    (hd1 : InBalancedDigit B d1)
    (hd2 : InBalancedDigit B d2)
    (heq : d1 + B * c1 = d2 + B * c2) :
    d1 = d2 ∧ c1 = c2 := by
  unfold InBalancedDigit digitLo digitHi at *
  have hdiff : d1 - d2 = B * (c2 - c1) := by grind
  have hbound : -B < d1 - d2 ∧ d1 - d2 < B := by omega
  have hc_eq : c1 = c2 := by
    have hcases : c2 - c1 ≤ -1 ∨ c2 - c1 = 0 ∨ 1 ≤ c2 - c1 := by omega
    cases hcases with
    | inl hneg =>
      have hmul : B * (c2 - c1) ≤ B * (-1) := Int.mul_le_mul_of_nonneg_left hneg (by omega)
      have hbm : B * (-1) = -B := by grind
      omega
    | inr hrest =>
      cases hrest with
      | inl hzero => omega
      | inr hpos =>
        have hmul : B * 1 ≤ B * (c2 - c1) := Int.mul_le_mul_of_nonneg_left hpos (by omega)
        have hbp : B * 1 = B := by grind
        omega
  subst hc_eq
  have hd_eq : d1 = d2 := by grind
  exact ⟨hd_eq, rfl⟩

/-- Exact two-level (`g = 2`) integer square expansion under carry transfer, isolating
    the cross-level product `2 * B * d0 * (d1 + B * c2)` responsible for breaking
    `O(3^g)` level separation in P3. -/
theorem two_level_carry_square_cross_term (B u0 u1 v0 v1 d0 d1 c2 : Int)
    (hc : CarryChain B [u0, u1] [v0, v1] [d0, d1] 0 c2) :
    (radixEval B [u0, u1] + radixEval B [v0, v1]) ^ 2 =
      d0 ^ 2 + B ^ 2 * (d1 + B * c2) ^ 2 + 2 * B * d0 * (d1 + B * c2) := by
  have htr := carry_transfer_zero_in hc
  simp only [radixEval, List.length_cons, List.length_nil] at htr ⊢
  grind

#print axioms polarization_int
#print axioms polarization_vec
#print axioms carry_transfer_general
#print axioms carry_transfer_zero_in
#print axioms balanced_step_carry_confined
#print axioms balanced_step_unique
#print axioms two_level_carry_square_cross_term

end HalfLevelPolarization
