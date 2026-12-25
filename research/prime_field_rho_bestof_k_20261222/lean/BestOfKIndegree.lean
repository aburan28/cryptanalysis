/-
  BestOfKIndegree.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formal verification for
  experiment RHO-BESTOF-K-INDEGREE-20261222 (LEAD-RHO-best-of-candidates-indegree).

  Proves:
  1. Shared-denominator algebraic identity for short Weierstrass affine point
     addition P + R and subtraction P - R using a single inverse t = (xP - xR)⁻¹.
  2. Collision-factor inequality k² ≥ 2k - 1 for all k : Nat, strict speedup
     k² > 2k - 1 for all k ≥ 2, and exact rational witnesses for k = 2, 3, 4.
-/

namespace BestOfKIndegree

/-! ## Part 1: Shared-Denominator Algebraic Identity for P + R and P - R -/

structure CommRingOps (α : Type) where
  add : α → α → α
  sub : α → α → α
  mul : α → α → α
  neg : α → α
  zero : α
  one : α
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_one : ∀ a, mul a one = a
  sub_eq_add_neg : ∀ a b, sub a b = add a (neg b)
  neg_neg : ∀ a, neg (neg a) = a

/-- Slope for P + R using inverse t = (xP - xR)⁻¹. -/
def lamPlus {α : Type} (R : CommRingOps α) (yP yR t : α) : α :=
  R.mul (R.sub yP yR) t

/-- Slope for P - R using the exact same inverse t = (xP - xR)⁻¹. -/
def lamMinus {α : Type} (R : CommRingOps α) (yP yR t : α) : α :=
  R.mul (R.add yP yR) t

/-- Resulting x-coordinate from slope λ and base x-coordinates xP, xR. -/
def xFromLam {α : Type} (R : CommRingOps α) (lam xP xR : α) : α :=
  R.sub (R.sub (R.mul lam lam) xP) xR

/-- Resulting y-coordinate from slope λ and base point (xP, yP). -/
def yFromLam {α : Type} (R : CommRingOps α) (lam xP yP xNew : α) : α :=
  R.sub (R.mul lam (R.sub xP xNew)) yP

/-- Slope of P - R equals slope of P + (-R) using the exact same denominator inverse t. -/
theorem lamMinus_eq_lamPlus_neg {α : Type} (R : CommRingOps α) (yP yR t : α) :
    lamMinus R yP yR t = lamPlus R yP (R.neg yR) t := by
  unfold lamMinus lamPlus
  rw [R.sub_eq_add_neg, R.neg_neg]

/-- x-coordinate of P - R equals x-coordinate of P + (-R) sharing t = (xP - xR)⁻¹. -/
theorem xMinus_eq_xPlus_neg {α : Type} (R : CommRingOps α) (xP yP xR yR t : α) :
    xFromLam R (lamMinus R yP yR t) xP xR =
    xFromLam R (lamPlus R yP (R.neg yR) t) xP xR := by
  rw [lamMinus_eq_lamPlus_neg]

/-- y-coordinate of P - R equals y-coordinate of P + (-R) sharing t = (xP - xR)⁻¹. -/
theorem yMinus_eq_yPlus_neg {α : Type} (R : CommRingOps α) (xP yP xR yR t : α) :
    yFromLam R (lamMinus R yP yR t) xP yP (xFromLam R (lamMinus R yP yR t) xP xR) =
    yFromLam R (lamPlus R yP (R.neg yR) t) xP yP (xFromLam R (lamPlus R yP (R.neg yR) t) xP xR) := by
  rw [lamMinus_eq_lamPlus_neg]

/-- Both slopes cancel the single shared denominator (xP - xR) when t · (xP - xR) = 1. -/
theorem lamPlus_mul_denom {α : Type} (R : CommRingOps α) (xP yP xR yR t : α)
    (hinv : R.mul t (R.sub xP xR) = R.one) :
    R.mul (lamPlus R yP yR t) (R.sub xP xR) = R.sub yP yR := by
  unfold lamPlus
  rw [R.mul_assoc, hinv, R.mul_one]

theorem lamMinus_mul_denom {α : Type} (R : CommRingOps α) (xP yP xR yR t : α)
    (hinv : R.mul t (R.sub xP xR) = R.one) :
    R.mul (lamMinus R yP yR t) (R.sub xP xR) = R.add yP yR := by
  unfold lamMinus
  rw [R.mul_assoc, hinv, R.mul_one]

/-- Integer difference identity: ((yP + yR)t)² - ((yP - yR)t)² = 4 · yP · yR · t². -/
theorem xMinus_sub_xPlus_int (xP yP xR yR t : Int) :
    (((yP + yR) * t) * ((yP + yR) * t) - xP - xR) -
    (((yP - yR) * t) * ((yP - yR) * t) - xP - xR) =
    4 * yP * yR * t * t := by
  have hdiff : ((yP + yR) * t) * ((yP + yR) * t) - ((yP - yR) * t) * ((yP - yR) * t) =
      ((yP + yR) * t - (yP - yR) * t) * ((yP + yR) * t + (yP - yR) * t) := by
    have hcomm : yR * t * (yP * t) = yP * t * (yR * t) := by
      simp only [Int.mul_comm, Int.mul_left_comm]
    simp only [Int.mul_sub, Int.sub_mul, Int.mul_add, Int.add_mul, hcomm]
    omega
  have h1 : (yP + yR) * t - (yP - yR) * t = 2 * yR * t := by
    rw [Int.add_mul, Int.sub_mul, Int.mul_assoc 2, Int.two_mul]
    omega
  have h2 : (yP + yR) * t + (yP - yR) * t = 2 * yP * t := by
    rw [Int.add_mul, Int.sub_mul, Int.mul_assoc 2, Int.two_mul]
    omega
  have hcancel :
      (((yP + yR) * t) * ((yP + yR) * t) - xP - xR) -
      (((yP - yR) * t) * ((yP - yR) * t) - xP - xR) =
      ((yP + yR) * t) * ((yP + yR) * t) - ((yP - yR) * t) * ((yP - yR) * t) := by
    omega
  rw [hcancel, hdiff, h1, h2]
  have hr : (2 * yR * t) * (2 * yP * t) = 4 * yP * yR * t * t := by
    calc (2 * yR * t) * (2 * yP * t)
        = (2 * 2) * (yR * yP) * (t * t) := by
          simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      _ = 4 * yP * yR * t * t := by
          change (4 : Int) * (yR * yP) * (t * t) = 4 * yP * yR * t * t
          simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  exact hr

/-! ## Part 2: Collision-Factor Inequality k² ≥ 2k - 1 and Strict Speedup for k ≥ 2 -/

/-- For every natural number k, k² ≥ 2k - 1. -/
theorem collision_factor_ge (k : Nat) : k * k ≥ 2 * k - 1 := by
  cases k with
  | zero => decide
  | succ m =>
    have h : (m + 1) * (m + 1) = m * m + 2 * m + 1 := by
      simp [Nat.mul_add, Nat.add_mul]
      omega
    omega

/-- For every k ≥ 2, best-of-k strictly pulls collisions forward: k² > 2k - 1. -/
theorem collision_factor_strict_gt (k : Nat) (hk : k ≥ 2) : k * k > 2 * k - 1 := by
  match k with
  | m + 2 =>
    have h : (m + 2) * (m + 2) = m * m + 4 * m + 4 := by
      simp [Nat.mul_add, Nat.add_mul]
      omega
    omega

/-- Exact squared speedup ratios k² / (2k - 1) for k = 1, 2, 3, 4. -/
theorem speedup_sq_witness_k1 : 1 * 1 = 1 ∧ 2 * 1 - 1 = 1 := by decide
theorem speedup_sq_witness_k2 : 2 * 2 = 4 ∧ 2 * 2 - 1 = 3 := by decide
theorem speedup_sq_witness_k3 : 3 * 3 = 9 ∧ 2 * 3 - 1 = 5 := by decide
theorem speedup_sq_witness_k4 : 4 * 4 = 16 ∧ 2 * 4 - 1 = 7 := by decide

/-- Cross-multiplied strict monotonicity: k² / (2k - 1) < (k+1)² / (2(k+1) - 1) for k ≥ 1. -/
theorem collision_factor_strict_mono (k : Nat) (hk : k ≥ 1) :
    k * k * (2 * (k + 1) - 1) < (k + 1) * (k + 1) * (2 * k - 1) := by
  have hsub : 2 * (k + 1) - 1 = 2 * k + 1 := by omega
  rw [hsub]
  match k with
  | m + 1 =>
    have hsub2 : 2 * (m + 1) - 1 = 2 * m + 1 := by omega
    rw [hsub2]
    have hgap :
        (m + 1 + 1) * (m + 1 + 1) * (2 * m + 1) =
        (m + 1) * (m + 1) * (2 * (m + 1) + 1) + (2 * m * m + 4 * m + 1) := by
      have hl : (m + 1) * (m + 1) * (2 * (m + 1) + 1) =
          (m + 1) * (m + 1) * (2 * m + 1) + 2 * ((m + 1) * (m + 1)) := by
        have ht : 2 * (m + 1) + 1 = (2 * m + 1) + 2 := by omega
        rw [ht, Nat.mul_add]
        simp only [Nat.mul_comm]
      have hr : (m + 1 + 1) * (m + 1 + 1) = (m + 1) * (m + 1) + (2 * m + 3) := by
        simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]
        omega
      rw [hr, Nat.add_mul, hl]
      have hterm : (2 * m + 3) * (2 * m + 1) =
          2 * ((m + 1) * (m + 1)) + (2 * m * m + 4 * m + 1) := by
        simp only [Nat.two_mul, Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]
        omega
      rw [hterm]
      omega
    omega

#print axioms lamMinus_eq_lamPlus_neg
#print axioms xMinus_eq_xPlus_neg
#print axioms yMinus_eq_yPlus_neg
#print axioms lamPlus_mul_denom
#print axioms lamMinus_mul_denom
#print axioms xMinus_sub_xPlus_int
#print axioms collision_factor_ge
#print axioms collision_factor_strict_gt
#print axioms collision_factor_strict_mono

end BestOfKIndegree
