/-
  Batched Multi-Target Weighted Syzygy Straight-Line DAG (`BMT-SL-WSLP`) and
  Unified Stripped `m in {3, 4, 5}` (`S_4`, `S_5`, `S_6`) Pure Index Calculus:
  Ring-identity and arithmetic/recurrence lemmas (`import Lean`, zero external dependencies).

  Scope note:
  - Theorems 1–8 machine-check exact commutative-ring identities (`Lean.Grind.CommRing`)
    for `m = 3` target-point cancellation, `v_0` chart-boundary factorization (`v_0 | c_0`
    and `v_0 | P_w(0)`), odd-weight `(2, 1)` monomial vanishing at `[1 : 0]` (`v_0 = 0`),
    straight-line S-polynomial ideal membership preservation, `2 x 2` Vandermonde
    evaluation independence, 2-probe `K x K` componentwise cancellation, and 3-way
    Montgomery simultaneous batch inversion.
  - Theorems 9–13 machine-check closed-form integer recurrence and bound inequalities
    (`omega` / `decide`) for the `(2, 1)`-weight recurrence `(B - 3, B - 1, B - 3)`,
    the infinity-corrected `m = 3` stripped affine quotient-dimension formula
    `((B - 3)^2 - 1) / 2 = (B - 2) * (B - 4) / 2`, the `m = 4` Gorenstein Nullstellensatz
    ceiling `4 * B - 15` vs `3 * (B / 2) - 3`, Montgomery batch-inversion multiplication
    savings `3 * (T - 1) + M_inv < T * M_inv`, and Hasse-interval `k = 1` prime-order
    uniqueness given `cardE = k * n`, `cardE > 0`, and `cardE < 2 * n`.
  - Audited via `tools/lean/AuditHeckeAxioms.lean` (`0` `sorry`, `0` user/trusted axioms;
    only Lean kernel axioms `[propext, Classical.choice, Quot.sound]` appear).
-/
import Lean

namespace BmtWslpUnifiedIc

section AlgebraicIdentities

variable {K : Type} [Lean.Grind.CommRing K]

/-- Theorem 1 (`m = 3` `z^0` Target-Point Cancellation):
    For `U_w(z) = -y_R * v_0 + u_1 * z + z^2` and `V_w(z) = v_0`,
    evaluating `U_w(0)^2 - f(x_R) * V_w(0)^2` on `y_R^2 = f(x_R)` vanishes
    identically, proving `z | (U_w(z)^2 - f(z + x_R) * V_w(z)^2)` at `m = 3`. -/
theorem m3_witness_norm_vanishes_at_neg_target
    (yR f0 v0 : K)
    (h_curve : yR ^ 2 = f0) :
    (-yR * v0) ^ 2 - f0 * v0 ^ 2 = 0 := by
  grind

/-- Theorem 2 (`m = 3` Boundary Factor `v_0 | c_0(u_1, v_0)`):
    In `z * N_tilde_w(z) = U_w(z)^2 - f(z + x_R) V_w(z)^2` with
    `f(z + x_R) = z^3 + a2 * z^2 + a1 * z + yR^2`, the `z^1` coefficient
    equals `-v_0 * (2 * y_R * u_1 + a_1 * v_0)`, divisible by `v_0`. -/
theorem m3_witness_norm_c0_divisible_by_v0
    (yR a1 u1 v0 : K) :
    (-(2 * yR * v0 * u1)) - a1 * v0 ^ 2 = -v0 * (2 * yR * u1 + a1 * v0) := by
  grind

/-- Theorem 3 (`m = 3` Remainder Boundary Divisibility `v_0 | P_w(0)`):
    At `z = 0`, `P_w(0) = a_sh0 * v_0 - b_sh0 * (-y_R * v_0)` factors
    identically as `v_0 * (a_sh0 + y_R * b_sh0)`, yielding `R_0 = v_0 * R_0_tilde`. -/
theorem m3_pade_eval_at_zero_divisible_by_v0
    (a_sh0 b_sh0 yR v0 : K) :
    a_sh0 * v0 - b_sh0 * (-yR * v0) = v0 * (a_sh0 + yR * b_sh0) := by
  grind

/-- Theorem 4 (Odd `(2, 1)`-Weight Monomial Vanishing at Weighted Infinity `v_0 = 0`):
    Under `wt(u_1, v_0) = (2, 1)`, every odd-weight monomial has odd `v_0`-exponent
    `2 * b + 1 >= 1` (`u_1^a * v_0^(2*b) * v_0`), and therefore vanishes identically
    when `v_0 = 0` (explaining the common point `[1 : 0] in P(2, 1)_inf` shared by the
    odd-weight `(B - 3)` top forms of `R_0_tilde` and `R_2` for even `B`). -/
theorem m3_odd_weight_monomial_vanishes_at_v0_zero
    (u1pow v0even v0 : K)
    (hv0 : v0 = 0) :
    u1pow * v0even * v0 = 0 := by
  grind

/-- Theorem 5 (`BMT-SL-WSLP` Linear-Combination Vanishing Step):
    If `gi = 0`, `gj = 0`, `r1 = 0`, and `r2 = 0` at a common zero `w^*`, then any
    shifted S-polynomial reduced by `(l1, r1)` and `(l2, r2)` vanishes at `w^*`. -/
theorem wslp_spoly_step_preserves_vanishing
    (shi gi shj gj l1 r1 l2 r2 : K)
    (hgi : gi = 0) (hgj : gj = 0) (hr1 : r1 = 0) (hr2 : r2 = 0) :
    (shi * gi - shj * gj) - l1 * r1 - l2 * r2 = 0 := by
  grind

/-- Theorem 6 (Linear Evaluation Vector Independence):
    For any two distinct coordinate values `a != b`, the `2 x 2` Vandermonde
    evaluation determinant on `{1, x_j}` equals `b - a != 0`. -/
theorem two_distinct_roots_evaluation_det_nonzero
    (a b : K)
    (h_det_zero : 1 * b - 1 * a = 0) :
    a = b := by
  grind

/-- Theorem 7 (2-Probe `K x K` Componentwise Equality Identity):
    Componentwise subtraction in `K x K` vanishes on both probe coordinates if and
    only if both components agree. -/
theorem two_probe_product_ring_syzygy_soundness
    (a0 b0 a1 b1 : K) :
    (a0 - b0 = 0 ∧ a1 - b1 = 0) ↔ (a0 = b0 ∧ a1 = b1) := by
  constructor
  · intro h
    rcases h with ⟨h0, h1⟩
    constructor <;> grind
  · intro h
    rcases h with ⟨h0, h1⟩
    constructor <;> grind

/-- Theorem 8 (Montgomery Simultaneous Batch-Inversion Identity):
    Given a single inverse `inv123` of `a1 * a2 * a3`, prefix-suffix products recover
    the individual inverses of `a1`, `a2`, and `a3` in 6 multiplications. -/
theorem montgomery_batch_inversion_three_way
    (a1 a2 a3 inv123 : K)
    (h_inv : (a1 * a2 * a3) * inv123 = 1) :
    ((inv123 * (a2 * a3)) * a1 = 1)
    ∧ (((a1 * inv123) * a3) * a2 = 1)
    ∧ (((a1 * a2) * inv123) * a3 = 1) := by
  refine ⟨?_, ?_, ?_⟩ <;> grind

end AlgebraicIdentities

section DegreeAndAmortizationArithmetic

/-- Theorem 9 (`m = 3` Stripped `(2, 1)`-Weight Recurrence Arithmetic):
    For every even `B = 2 * halfB >= 6`, the recurrence ceiling `lead_at_3 = 2*(halfB - 3) + 1`
    gives `(R_0_tilde, R_1, R_2) = (B - 3, B - 1, B - 3)`. -/
theorem m3_weighted_remainder_degree_bounds
    (halfB : Nat) (hB : halfB >= 3) :
    let B := 2 * halfB
    let lead_at_3 := 2 * (halfB - 3) + 1
    let w_r2 := lead_at_3 + 2
    let w_r1 := lead_at_3 + 4
    let w_r0_tilde := (lead_at_3 + 3) - 1
    w_r0_tilde = B - 3 ∧ w_r1 = B - 1 ∧ w_r2 = B - 3 := by
  omega

/-- Theorem 10 (`m = 3` Infinity-Corrected Stripped Quotient-Dimension Formula):
    For every even `B = 2 * halfB >= 6`, subtracting the `[1 : 0]` weighted-infinity
    intersection (`1` unit before dividing by `2 = 2 * 1`) from `(B - 3)^2` gives
    `((B - 3)^2 - 1) / 2 = ((B - 2) * (B - 4)) / 2 = 4, 12, 24, 40, 60, 84, 144, 220`
    across `B in {6, 8, 10, 12, 14, 16, 20, 24}`. -/
theorem m3_stripped_affine_quotient_dim_formula
    (halfB : Nat) (hB : halfB >= 3) :
    let B := 2 * halfB
    ((B - 3) * (B - 3) - 1) = (B - 2) * (B - 4)
    ∧ ((B - 2) * (B - 4)) % 2 = 0
    ∧ ((6 - 2) * (6 - 4)) / 2 = 4
    ∧ ((8 - 2) * (8 - 4)) / 2 = 12
    ∧ ((10 - 2) * (10 - 4)) / 2 = 24
    ∧ ((12 - 2) * (12 - 4)) / 2 = 40
    ∧ ((14 - 2) * (14 - 4)) / 2 = 60
    ∧ ((16 - 2) * (16 - 4)) / 2 = 84 := by
  refine ⟨?_, ?_, by decide, by decide, by decide, by decide, by decide, by decide⟩
  · let k := halfB - 2
    have h3 : 2 * halfB - 3 = 2 * k + 1 := by omega
    have h2 : 2 * halfB - 2 = 2 * k + 2 := by omega
    have h4 : 2 * halfB - 4 = 2 * k := by omega
    show (2 * halfB - 3) * (2 * halfB - 3) - 1 = (2 * halfB - 2) * (2 * halfB - 4)
    rw [h3, h2, h4]
    have hsq : (2 * k + 1) * (2 * k + 1) = (2 * k + 2) * (2 * k) + 1 := by
      calc
        (2 * k + 1) * (2 * k + 1) = (2 * k) * (2 * k) + 1 * (2 * k) + (2 * k) * 1 + 1 := by
          simp [Nat.add_mul, Nat.mul_add, Nat.add_assoc]
        _ = (2 * k) * (2 * k) + 2 * (2 * k) + 1 := by omega
        _ = (2 * k + 2) * (2 * k) + 1 := by
          rw [Nat.add_mul]
    rw [hsq]
    omega
  · have ha : 2 * halfB - 2 = 2 * (halfB - 1) := by omega
    show ((2 * halfB - 2) * (2 * halfB - 4)) % 2 = 0
    rw [ha, Nat.mul_assoc]
    exact Nat.mul_mod_right 2 _

/-- Theorem 11 (Gorenstein Socle Nullstellensatz Ceiling vs `3*(B/2) - 3` Arithmetic):
    At `m = 4`, `(B - 4) + (B - 3) + (B - 2) - 6 = 3 * B - 15` and the resulting
    4-equation Nullstellensatz degree ceiling `4 * B - 15` strictly exceeds `3 * (B / 2) - 3`
    for all even `B >= 6`. -/
theorem gorenstein_socle_and_wslp_degree_gap
    (halfB : Nat) (hB : halfB >= 3) :
    let B := 2 * halfB
    let socle := (B - 4) + (B - 3) + (B - 2) - 6
    let macaulay_ns_ceiling := socle + B
    let wslp_w := 3 * halfB - 3
    socle = 3 * B - 15 ∧ macaulay_ns_ceiling = 4 * B - 15 ∧ wslp_w < macaulay_ns_ceiling := by
  omega

/-- Theorem 12 (Montgomery Batch-Inversion Fermat-Operation Savings Inequality):
    For every batch size `T >= 2` and per-inversion multiplication cost `M_inv >= 4`,
    `3 * (T - 1) + M_inv < T * M_inv`. -/
theorem montgomery_batch_inversion_fermat_savings
    (T M_inv : Nat) (hT : T >= 2) (hM : M_inv >= 4) :
    3 * (T - 1) + M_inv < T * M_inv := by
  induction T with
  | zero => omega
  | succ k ih =>
    by_cases hk : k >= 2
    · have hstep : 3 * (k + 1 - 1) + M_inv = (3 * (k - 1) + M_inv) + 3 := by omega
      have hrhs : (k + 1) * M_inv = k * M_inv + M_inv := by
        rw [Nat.add_mul, Nat.one_mul]
      omega
    · have hk1 : k = 1 := by omega
      subst hk1
      omega

/-- Theorem 13 (Divisor Multiplicity `k = 1` Under `cardE < 2 * n`):
    If `cardE > 0`, `cardE = k * n`, and `cardE < 2 * n`, then `k = 1` and `cardE = n`. -/
theorem hasse_prime_order_uniqueness_no_scan
    (cardE n k : Nat)
    (h_pos : cardE > 0)
    (h_div : cardE = k * n)
    (h_hasse : cardE < 2 * n) :
    k = 1 ∧ cardE = n := by
  rcases k with _ | _ | k'
  · simp at h_div
    omega
  · simp at h_div
    exact ⟨rfl, h_div⟩
  · have hge : (k' + 1 + 1) * n >= 2 * n := Nat.mul_le_mul_right n (by omega)
    omega

end DegreeAndAmortizationArithmetic

end BmtWslpUnifiedIc
