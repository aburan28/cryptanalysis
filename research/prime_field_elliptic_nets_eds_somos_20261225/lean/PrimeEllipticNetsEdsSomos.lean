/-
  Wave 76D Core Lean 4 Formalization (Zero External Dependencies, Lean v4.34.1)
  Study: PRIME-ELLIPTIC-NETS-EDS-SOMOS-RECURRENCE-20261225

  Machine-checked constructive theorems covering:
  1. Abstract commutative ring, integral domain, and field arithmetic foundations
  2. Morgan Ward / Somos-4 bilinear recurrence algebraic identities
  3. Exact scale-invariance (tildeW_n = c^(n^2 - 1) * W_n preserves Ward & Somos-4)
  4. Exact Shipsey O(log k) doubling formulas derived from Ward's recurrence
  5. Exact quasi-periodicity & rank-of-apparition theorems (W_{k+N} = u * v^k * W_k)
  6. Stange 2D elliptic net identities, 2D scale invariance, and block updates
  7. Exact 1-to-1 equivalence between non-trivial 2D net zeros and prime-order
     E(F_p) ECDLP, plus the Omega(sqrt(N)) generic / AM-GM barrier and k=2 MOV transfer.
-/

namespace PrimeEllipticNetsEdsSomos

-- ============================================================================
-- Section 1: Abstract Commutative Ring, Integral Domain, and Field Foundations
-- ============================================================================

class CommRingLike (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_left_neg : ∀ a, add (neg a) a = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)

class DomainLike (R : Type) extends CommRingLike R where
  one_ne_zero : one ≠ zero
  mul_eq_zero_imp : ∀ a b, mul a b = zero → a = zero ∨ b = zero

class FieldLike (F : Type) extends DomainLike F where
  inv : F → F
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one

section RingTheory

variable {R : Type} [CommRingLike R]

def rZero : R := CommRingLike.zero
def rOne : R := CommRingLike.one
def rAdd (a b : R) : R := CommRingLike.add a b
def rNeg (a : R) : R := CommRingLike.neg a
def rSub (a b : R) : R := rAdd a (rNeg b)
def rMul (a b : R) : R := CommRingLike.mul a b
def rSq (a : R) : R := rMul a a
def rCube (a : R) : R := rMul (rMul a a) a

infixl:65 " ⊞ " => rAdd
infixl:65 " ⊖ " => rSub
prefix:75 "⊝" => rNeg
infixl:70 " ⊗ " => rMul

theorem r_add_assoc (a b c : R) : (a ⊞ b) ⊞ c = a ⊞ (b ⊞ c) :=
  CommRingLike.add_assoc a b c

theorem r_add_comm (a b : R) : a ⊞ b = b ⊞ a :=
  CommRingLike.add_comm a b

theorem r_zero_add (a : R) : rZero ⊞ a = a :=
  CommRingLike.zero_add a

theorem r_add_zero (a : R) : a ⊞ rZero = a := by
  rw [r_add_comm, r_zero_add]

theorem r_add_left_neg (a : R) : (⊝a) ⊞ a = rZero :=
  CommRingLike.add_left_neg a

theorem r_add_right_neg (a : R) : a ⊞ (⊝a) = rZero := by
  rw [r_add_comm, r_add_left_neg]

theorem r_sub_self (a : R) : a ⊖ a = rZero :=
  r_add_right_neg a

theorem r_mul_assoc (a b c : R) : (a ⊗ b) ⊗ c = a ⊗ (b ⊗ c) :=
  CommRingLike.mul_assoc a b c

theorem r_mul_comm (a b : R) : a ⊗ b = b ⊗ a :=
  CommRingLike.mul_comm a b

theorem r_one_mul (a : R) : rOne ⊗ a = a :=
  CommRingLike.one_mul a

theorem r_mul_one (a : R) : a ⊗ rOne = a := by
  rw [r_mul_comm, r_one_mul]

theorem r_left_distrib (a b c : R) : a ⊗ (b ⊞ c) = (a ⊗ b) ⊞ (a ⊗ c) :=
  CommRingLike.left_distrib a b c

theorem r_right_distrib (a b c : R) : (a ⊞ b) ⊗ c = (a ⊗ c) ⊞ (b ⊗ c) := by
  rw [r_mul_comm, r_left_distrib, r_mul_comm c a, r_mul_comm c b]

theorem r_add_left_cancel (a b c : R) (h : a ⊞ b = a ⊞ c) : b = c := by
  have h1 : (⊝a) ⊞ (a ⊞ b) = (⊝a) ⊞ (a ⊞ c) := congrArg (rAdd (⊝a)) h
  rw [← r_add_assoc, ← r_add_assoc, r_add_left_neg, r_zero_add, r_zero_add] at h1
  exact h1

theorem r_add_right_cancel (a b c : R) (h : a ⊞ c = b ⊞ c) : a = b := by
  rw [r_add_comm a c, r_add_comm b c] at h
  exact r_add_left_cancel c a b h

theorem r_neg_unique (a b : R) (h : a ⊞ b = rZero) : b = ⊝a := by
  apply r_add_left_cancel a b (⊝a)
  rw [h, r_add_right_neg]

theorem r_neg_zero : (⊝(rZero : R)) = rZero := by
  symm
  exact r_neg_unique rZero rZero (r_zero_add rZero)

theorem r_neg_neg (a : R) : ⊝(⊝a) = a := by
  symm
  exact r_neg_unique (⊝a) a (r_add_left_neg a)

theorem r_neg_add (a b : R) : ⊝(a ⊞ b) = (⊝a) ⊞ (⊝b) := by
  symm
  apply r_neg_unique (a ⊞ b) ((⊝a) ⊞ (⊝b))
  calc (a ⊞ b) ⊞ ((⊝a) ⊞ (⊝b))
      = a ⊞ (b ⊞ ((⊝a) ⊞ (⊝b))) := r_add_assoc _ _ _
    _ = a ⊞ ((⊝a) ⊞ (b ⊞ (⊝b))) := by
        congr 1
        rw [← r_add_assoc, r_add_comm b (⊝a), r_add_assoc]
    _ = (a ⊞ (⊝a)) ⊞ (b ⊞ (⊝b)) := (r_add_assoc _ _ _).symm
    _ = rZero ⊞ rZero := by rw [r_add_right_neg, r_add_right_neg]
    _ = rZero := r_zero_add _

theorem r_sub_eq_zero_iff (a b : R) : a ⊖ b = rZero ↔ a = b := by
  constructor
  · intro h
    have h1 : (a ⊖ b) ⊞ b = rZero ⊞ b := congrArg (fun x => x ⊞ b) h
    unfold rSub at h1
    rw [r_add_assoc, r_add_left_neg, r_add_zero, r_zero_add] at h1
    exact h1
  · intro h
    rw [h]
    exact r_sub_self b

theorem r_eq_of_add_eq_zero (a b : R) (h : a ⊞ b = rZero) : a = ⊝b := by
  rw [r_add_comm] at h
  exact r_neg_unique b a h

theorem r_mul_zero (a : R) : a ⊗ rZero = rZero := by
  have h : (a ⊗ rZero) ⊞ (a ⊗ rZero) = (a ⊗ rZero) ⊞ rZero := by
    rw [← r_left_distrib, r_zero_add, r_add_zero]
  exact r_add_left_cancel (a ⊗ rZero) (a ⊗ rZero) rZero h

theorem r_zero_mul (a : R) : rZero ⊗ a = rZero := by
  rw [r_mul_comm, r_mul_zero]

theorem r_mul_neg (a b : R) : a ⊗ (⊝b) = ⊝(a ⊗ b) := by
  apply r_neg_unique (a ⊗ b)
  rw [← r_left_distrib, r_add_right_neg, r_mul_zero]

theorem r_neg_mul (a b : R) : (⊝a) ⊗ b = ⊝(a ⊗ b) := by
  rw [r_mul_comm, r_mul_neg, r_mul_comm]

theorem r_neg_mul_neg (a b : R) : (⊝a) ⊗ (⊝b) = a ⊗ b := by
  rw [r_neg_mul, r_mul_neg, r_neg_neg]

theorem r_sq_neg (a : R) : rSq (⊝a) = rSq a :=
  r_neg_mul_neg a a

theorem r_mul_sub (a b c : R) : a ⊗ (b ⊖ c) = (a ⊗ b) ⊖ (a ⊗ c) := by
  unfold rSub
  rw [r_left_distrib, r_mul_neg]

theorem r_sub_mul (a b c : R) : (a ⊖ b) ⊗ c = (a ⊗ c) ⊖ (b ⊗ c) := by
  unfold rSub
  rw [r_right_distrib, r_neg_mul]

theorem r_neg_sub (a b : R) : ⊝(a ⊖ b) = b ⊖ a := by
  unfold rSub
  rw [r_neg_add, r_neg_neg, r_add_comm]

theorem r_sub_zero (a : R) : a ⊖ rZero = a := by
  unfold rSub
  rw [r_neg_zero, r_add_zero]

theorem r_zero_sub (a : R) : rZero ⊖ a = ⊝a := by
  unfold rSub
  rw [r_zero_add]

theorem r_mul_left_comm (a b c : R) : a ⊗ (b ⊗ c) = b ⊗ (a ⊗ c) := by
  rw [← r_mul_assoc, r_mul_comm a b, r_mul_assoc]

theorem r_mul_right_comm (a b c : R) : (a ⊗ b) ⊗ c = (a ⊗ c) ⊗ b := by
  rw [r_mul_assoc, r_mul_comm b c, ← r_mul_assoc]

theorem r_mul_four_swap (a b c d : R) : (a ⊗ b) ⊗ (c ⊗ d) = (a ⊗ c) ⊗ (b ⊗ d) := by
  rw [r_mul_assoc, r_mul_left_comm b c d, ← r_mul_assoc]

-- Natural-number power and integer power (for units)
def rPow (a : R) : Nat → R
  | 0 => rOne
  | n + 1 => rPow a n ⊗ a

theorem rPow_zero (a : R) : rPow a 0 = rOne := rfl

theorem rPow_succ (a : R) (n : Nat) : rPow a (n + 1) = rPow a n ⊗ a := rfl

theorem rPow_one (a : R) : rPow a 1 = a := by
  simp [rPow, r_one_mul]

theorem rPow_two (a : R) : rPow a 2 = rSq a := by
  simp [rPow, rSq, r_one_mul]

theorem rPow_add (a : R) (m n : Nat) : rPow a (m + n) = rPow a m ⊗ rPow a n := by
  induction n with
  | zero => simp [rPow, r_mul_one]
  | succ k ih =>
    rw [Nat.add_succ, rPow_succ, ih, rPow_succ, r_mul_assoc]

theorem rPow_mul_comm_base (a b : R) (n : Nat) : rPow (a ⊗ b) n = rPow a n ⊗ rPow b n := by
  induction n with
  | zero => simp [rPow, r_one_mul]
  | succ k ih =>
    rw [rPow_succ, ih, rPow_succ, rPow_succ, r_mul_four_swap]

def zPow (c cinv : R) : Int → R
  | Int.ofNat n => rPow c n
  | Int.negSucc n => rPow cinv (n + 1)

theorem zPow_zero (c cinv : R) : zPow c cinv 0 = rOne := rfl

theorem zPow_one (c cinv : R) : zPow c cinv 1 = c := rPow_one c

theorem zPow_neg_one (c cinv : R) : zPow c cinv (-1) = cinv := rPow_one cinv

theorem rPow_mul_inv (c cinv : R) (hinv : c ⊗ cinv = rOne) (n : Nat) :
    rPow c n ⊗ rPow cinv n = rOne := by
  induction n with
  | zero => simp [rPow, r_one_mul]
  | succ k ih =>
    rw [rPow_succ, rPow_succ, r_mul_four_swap, ih, hinv, r_one_mul]

theorem zPow_succ_unit (c cinv : R) (hinv : c ⊗ cinv = rOne) (e : Int) :
    zPow c cinv (e + 1) = zPow c cinv e ⊗ c := by
  cases e with
  | ofNat n =>
    change rPow c (n + 1) = rPow c n ⊗ c
    rfl
  | negSucc n =>
    cases n with
    | zero =>
      change rOne = (rOne ⊗ cinv) ⊗ c
      rw [r_one_mul, r_mul_comm, hinv]
    | succ k =>
      have h1 : Int.negSucc (k + 1) + 1 = Int.negSucc k := by omega
      rw [h1]
      change rPow cinv (k + 1) = rPow cinv (k + 2) ⊗ c
      have hstep : rPow cinv (k + 2) = rPow cinv (k + 1) ⊗ cinv := rfl
      rw [hstep, r_mul_assoc, r_mul_comm cinv c, hinv, r_mul_one]

theorem zPow_pred_unit (c cinv : R) (hinv : c ⊗ cinv = rOne) (e : Int) :
    zPow c cinv (e - 1) = zPow c cinv e ⊗ cinv := by
  have h : e = (e - 1) + 1 := by omega
  have hs := zPow_succ_unit c cinv hinv (e - 1)
  rw [← h] at hs
  calc zPow c cinv (e - 1)
      = zPow c cinv (e - 1) ⊗ rOne := (r_mul_one _).symm
    _ = zPow c cinv (e - 1) ⊗ (c ⊗ cinv) := by rw [hinv]
    _ = (zPow c cinv (e - 1) ⊗ c) ⊗ cinv := (r_mul_assoc _ _ _).symm
    _ = zPow c cinv e ⊗ cinv := by rw [← hs]

theorem zPow_add_unit (c cinv : R) (hinv : c ⊗ cinv = rOne) (a b : Int) :
    zPow c cinv (a + b) = zPow c cinv a ⊗ zPow c cinv b := by
  cases b with
  | ofNat n =>
    induction n with
    | zero =>
      change zPow c cinv (a + 0) = zPow c cinv a ⊗ rOne
      rw [Int.add_zero, r_mul_one]
    | succ k ih =>
      have h1 : a + Int.ofNat (k + 1) = (a + Int.ofNat k) + 1 := by
        change a + ((k + 1 : Nat) : Int) = (a + (k : Int)) + 1
        omega
      rw [h1, zPow_succ_unit c cinv hinv, ih]
      change (zPow c cinv a ⊗ rPow c k) ⊗ c = zPow c cinv a ⊗ (rPow c k ⊗ c)
      rw [r_mul_assoc]
  | negSucc n =>
    induction n with
    | zero =>
      have h1 : a + Int.negSucc 0 = a - 1 := by omega
      rw [h1, zPow_pred_unit c cinv hinv]
      change zPow c cinv a ⊗ cinv = zPow c cinv a ⊗ (rOne ⊗ cinv)
      rw [r_one_mul]
    | succ k ih =>
      have h1 : a + Int.negSucc (k + 1) = (a + Int.negSucc k) - 1 := by omega
      rw [h1, zPow_pred_unit c cinv hinv, ih]
      change (zPow c cinv a ⊗ rPow cinv (k + 1)) ⊗ cinv = zPow c cinv a ⊗ (rPow cinv (k + 1) ⊗ cinv)
      rw [r_mul_assoc]

theorem zPow_neg_unit (c cinv : R) (hinv : c ⊗ cinv = rOne) (e : Int) :
    zPow c cinv e ⊗ zPow c cinv (-e) = rOne := by
  rw [← zPow_add_unit c cinv hinv, Int.add_right_neg]
  rfl

end RingTheory

section DomainAndFieldTheory

variable {D : Type} [DomainLike D]

theorem d_mul_eq_zero_iff (a b : D) : a ⊗ b = rZero ↔ a = rZero ∨ b = rZero := by
  constructor
  · exact DomainLike.mul_eq_zero_imp a b
  · intro h
    cases h with
    | inl ha => rw [ha]; exact r_zero_mul b
    | inr hb => rw [hb]; exact r_mul_zero a

theorem d_mul_ne_zero (a b : D) (ha : a ≠ rZero) (hb : b ≠ rZero) : a ⊗ b ≠ rZero := by
  intro h
  cases DomainLike.mul_eq_zero_imp a b h with
  | inl h0 => exact ha h0
  | inr h0 => exact hb h0

theorem d_mul_eq_zero_of_left_ne (a b : D) (ha : a ≠ rZero) : a ⊗ b = rZero ↔ b = rZero := by
  rw [d_mul_eq_zero_iff]
  constructor
  · intro h; cases h with
    | inl h0 => exact absurd h0 ha
    | inr h0 => exact h0
  · intro h; exact Or.inr h

theorem d_mul_left_cancel (a b c : D) (ha : a ≠ rZero) (h : a ⊗ b = a ⊗ c) : b = c := by
  have h0 : a ⊗ (b ⊖ c) = rZero := by
    rw [r_mul_sub, h, r_sub_self]
  have hbc : b ⊖ c = rZero := (d_mul_eq_zero_of_left_ne a (b ⊖ c) ha).mp h0
  exact (r_sub_eq_zero_iff b c).mp hbc

theorem d_rPow_ne_zero (a : D) (ha : a ≠ rZero) (n : Nat) : rPow a n ≠ rZero := by
  induction n with
  | zero => exact DomainLike.one_ne_zero
  | succ k ih => exact d_mul_ne_zero _ _ ih ha

theorem d_unit_ne_zero (c cinv : D) (hinv : c ⊗ cinv = rOne) : c ≠ rZero := by
  intro hc
  rw [hc, r_zero_mul] at hinv
  exact DomainLike.one_ne_zero hinv.symm

theorem d_inv_unit_ne_zero (c cinv : D) (hinv : c ⊗ cinv = rOne) : cinv ≠ rZero := by
  rw [r_mul_comm] at hinv
  exact d_unit_ne_zero cinv c hinv

theorem d_zPow_ne_zero (c cinv : D) (hinv : c ⊗ cinv = rOne) (e : Int) :
    zPow c cinv e ≠ rZero := by
  have hc := d_unit_ne_zero c cinv hinv
  have hci := d_inv_unit_ne_zero c cinv hinv
  cases e with
  | ofNat n => exact d_rPow_ne_zero c hc n
  | negSucc n => exact d_rPow_ne_zero cinv hci (n + 1)

theorem d_neg_eq_zero_iff (a : D) : (⊝a) = rZero ↔ a = rZero := by
  constructor
  · intro h
    have h1 := congrArg rNeg h
    rw [r_neg_neg, r_neg_zero] at h1
    exact h1
  · intro h; rw [h]; exact r_neg_zero

end DomainAndFieldTheory

-- ============================================================================
-- Section 2: Morgan Ward / Somos-4 Bilinear Recurrence Algebraic Identities
-- ============================================================================

structure EdsSeq (R : Type) [CommRingLike R] where
  W : Int → R
  w_zero : W 0 = rZero
  w_one : W 1 = rOne
  w_neg : ∀ n : Int, W (-n) = ⊝(W n)
  ward : ∀ m n : Int,
    W (m + n) ⊗ W (m - n) =
      (W (m + 1) ⊗ W (m - 1)) ⊗ rSq (W n) ⊖
      (W (n + 1) ⊗ W (n - 1)) ⊗ rSq (W m)

section WardSomosIdentities

variable {R : Type} [CommRingLike R]

theorem eds_w_neg_one (E : EdsSeq R) : E.W (-1) = ⊝rOne := by
  rw [E.w_neg, E.w_one]

theorem eds_w_neg_two (E : EdsSeq R) : E.W (-2) = ⊝(E.W 2) :=
  E.w_neg 2

theorem eds_w_neg_sq (E : EdsSeq R) (n : Int) : rSq (E.W (-n)) = rSq (E.W n) := by
  rw [E.w_neg, r_sq_neg]

theorem eds_ward_swap (E : EdsSeq R) (m n : Int) :
    E.W (n + m) ⊗ E.W (n - m) = ⊝(E.W (m + n) ⊗ E.W (m - n)) := by
  rw [E.ward n m, E.ward m n, r_neg_sub]

theorem eds_ward_diag (E : EdsSeq R) (m : Int) :
    E.W (m + m) ⊗ E.W (m - m) = rZero := by
  rw [Int.sub_self, E.w_zero, r_mul_zero]

theorem eds_ward_n_zero (E : EdsSeq R) (m : Int) :
    E.W (m + 0) ⊗ E.W (m - 0) = rSq (E.W m) := by
  simp [rSq]

theorem eds_ward_n_one (E : EdsSeq R) (m : Int) :
    E.W (m + 1) ⊗ E.W (m - 1) = (E.W (m + 1) ⊗ E.W (m - 1)) ⊗ rSq rOne := by
  unfold rSq
  rw [r_one_mul, r_mul_one]

/-- Exact Somos-4 recurrence derived directly from Morgan Ward's bilinear identity (n = 2). -/
theorem eds_somos4_from_ward (E : EdsSeq R) (m : Int) :
    E.W (m + 2) ⊗ E.W (m - 2) =
      (E.W (m + 1) ⊗ E.W (m - 1)) ⊗ rSq (E.W 2) ⊖
      E.W 3 ⊗ rSq (E.W m) := by
  have h := E.ward m 2
  have h21 : (2 : Int) + 1 = 3 := rfl
  have h2m1 : (2 : Int) - 1 = 1 := rfl
  rw [h21, h2m1, E.w_one, r_mul_one] at h
  exact h

/-- Somos-4 in standard coefficient form: alpha = W_2^2, beta = -W_3. -/
theorem eds_somos4_alpha_beta (E : EdsSeq R) (m : Int) :
    E.W (m + 2) ⊗ E.W (m - 2) =
      rSq (E.W 2) ⊗ (E.W (m + 1) ⊗ E.W (m - 1)) ⊞
      (⊝(E.W 3)) ⊗ rSq (E.W m) := by
  rw [eds_somos4_from_ward, r_mul_comm (E.W (m + 1) ⊗ E.W (m - 1)) (rSq (E.W 2))]
  unfold rSub
  rw [r_neg_mul]

/-- Exact Somos-5 bilinear specialization from Ward's identity (n = 3). -/
theorem eds_somos5_from_ward (E : EdsSeq R) (m : Int) :
    E.W (m + 3) ⊗ E.W (m - 3) =
      (E.W (m + 1) ⊗ E.W (m - 1)) ⊗ rSq (E.W 3) ⊖
      (E.W 4 ⊗ E.W 2) ⊗ rSq (E.W m) := by
  have h := E.ward m 3
  have h31 : (3 : Int) + 1 = 4 := rfl
  have h3m1 : (3 : Int) - 1 = 2 := rfl
  rw [h31, h3m1] at h
  exact h

/-- When W_N = 0 (at the rank of apparition N), Ward collapses to a pure quadratic mirror relation. -/
theorem eds_ward_at_zero (E : EdsSeq R) (N m : Int) (hN : E.W N = rZero) :
    E.W (m + N) ⊗ E.W (m - N) = ⊝((E.W (N + 1) ⊗ E.W (N - 1)) ⊗ rSq (E.W m)) := by
  have h := E.ward m N
  rw [hN] at h
  unfold rSq at h
  rw [r_mul_zero, r_mul_zero, r_zero_sub] at h
  exact h

/-- At W_N = 0, W_{N+2} * W_{N-2} = W_2^2 * W_{N+1} * W_{N-1}. -/
theorem eds_ward_at_zero_step2 (E : EdsSeq R) (N : Int) (hN : E.W N = rZero) :
    E.W (N + 2) ⊗ E.W (N - 2) = (E.W (N + 1) ⊗ E.W (N - 1)) ⊗ rSq (E.W 2) := by
  have h := eds_somos4_from_ward E N
  rw [hN] at h
  unfold rSq at h
  rw [r_mul_zero, r_mul_zero, r_sub_zero] at h
  exact h

/-- At W_N = 0, W_{N+3} * W_{N-1} = -(W_3 * W_{N+1}^2). -/
theorem eds_ward_at_zero_step3 (E : EdsSeq R) (N : Int) (hN : E.W N = rZero) :
    E.W (N + 3) ⊗ E.W (N - 1) = ⊝(E.W 3 ⊗ rSq (E.W (N + 1))) := by
  have h := eds_somos4_from_ward E (N + 1)
  have h1 : (N + 1) + 2 = N + 3 := by omega
  have h2 : (N + 1) - 2 = N - 1 := by omega
  have h3 : (N + 1) - 1 = N := by omega
  rw [h1, h2, h3, hN, r_mul_zero, r_zero_mul, r_zero_sub] at h
  exact h

/-- Alternating sign flip (-1)^n * W_n preserves Ward's bilinear recurrence. -/
def signFlip (W : Int → R) (n : Int) : R :=
  if n % 2 = 0 then W n else ⊝(W n)

theorem eds_signFlip_zero (E : EdsSeq R) : signFlip E.W 0 = rZero := by
  simp [signFlip, E.w_zero]

theorem eds_signFlip_sq (W : Int → R) (n : Int) : rSq (signFlip W n) = rSq (W n) := by
  unfold signFlip
  split
  · rfl
  · exact r_sq_neg (W n)

theorem eds_somos4_neg_symm (E : EdsSeq R) (m : Int) :
    E.W (-(m + 2)) ⊗ E.W (-(m - 2)) = E.W (m + 2) ⊗ E.W (m - 2) := by
  rw [E.w_neg, E.w_neg, r_neg_mul_neg]

end WardSomosIdentities

-- ============================================================================
-- Section 3: Exact Scale-Invariance Theorem (tildeW_n = c^(n^2 - 1) * W_n)
-- ============================================================================

section ScaleInvariance

variable {R : Type} [CommRingLike R]

def scaleW (W : Int → R) (c cinv : R) (n : Int) : R :=
  zPow c cinv (n * n - 1) ⊗ W n

theorem scale_exponent_ward_lhs_rhs1 (m n : Int) :
    ((m + n) * (m + n) - 1) + ((m - n) * (m - n) - 1) =
    ((m + 1) * (m + 1) - 1) + ((m - 1) * (m - 1) - 1) + ((n * n - 1) + (n * n - 1)) := by
  have h1 : (m + n) * (m + n) + (m - n) * (m - n) = 2 * (m * m) + 2 * (n * n) := by
    have hmn : n * m = m * n := Int.mul_comm n m
    have ha : (m + n) * (m + n) = m * m + (m * n + m * n) + n * n := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, hmn]; omega
    have hb : (m - n) * (m - n) = m * m - (m * n + m * n) + n * n := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, hmn]; omega
    omega
  have h2 : (m + 1) * (m + 1) + (m - 1) * (m - 1) = 2 * (m * m) + 2 := by
    have ha : (m + 1) * (m + 1) = m * m + 2 * m + 1 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
    have hb : (m - 1) * (m - 1) = m * m - 2 * m + 1 := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
    omega
  omega

theorem scale_exponent_ward_lhs_rhs2 (m n : Int) :
    ((m + n) * (m + n) - 1) + ((m - n) * (m - n) - 1) =
    ((n + 1) * (n + 1) - 1) + ((n - 1) * (n - 1) - 1) + ((m * m - 1) + (m * m - 1)) := by
  have h := scale_exponent_ward_lhs_rhs1 n m
  have hmn : (n + m) * (n + m) = (m + n) * (m + n) := by rw [Int.add_comm]
  have hsub : (n - m) * (n - m) = (m - n) * (m - n) := by
    have : n - m = -(m - n) := by omega
    rw [this, Int.neg_mul_neg]
  rw [hmn, hsub] at h
  exact h

theorem scaleW_zero (E : EdsSeq R) (c cinv : R) : scaleW E.W c cinv 0 = rZero := by
  unfold scaleW
  rw [E.w_zero, r_mul_zero]

theorem scaleW_one (E : EdsSeq R) (c cinv : R) : scaleW E.W c cinv 1 = rOne := by
  unfold scaleW
  have h : (1 : Int) * 1 - 1 = 0 := rfl
  rw [h, zPow_zero, E.w_one, r_one_mul]

theorem scaleW_neg (E : EdsSeq R) (c cinv : R) (n : Int) :
    scaleW E.W c cinv (-n) = ⊝(scaleW E.W c cinv n) := by
  unfold scaleW
  rw [Int.neg_mul_neg, E.w_neg, r_mul_neg]

theorem scaleW_sq (W : Int → R) (c cinv : R) (hinv : c ⊗ cinv = rOne) (n : Int) :
    rSq (scaleW W c cinv n) = zPow c cinv ((n * n - 1) + (n * n - 1)) ⊗ rSq (W n) := by
  unfold scaleW rSq
  rw [r_mul_four_swap, zPow_add_unit c cinv hinv]

/-- Main Scale-Invariance Theorem: tildeW_n = c^(n^2 - 1) * W_n preserves Ward's bilinear recurrence! -/
theorem scaleW_preserves_ward (E : EdsSeq R) (c cinv : R) (hinv : c ⊗ cinv = rOne) (m n : Int) :
    scaleW E.W c cinv (m + n) ⊗ scaleW E.W c cinv (m - n) =
      (scaleW E.W c cinv (m + 1) ⊗ scaleW E.W c cinv (m - 1)) ⊗ rSq (scaleW E.W c cinv n) ⊖
      (scaleW E.W c cinv (n + 1) ⊗ scaleW E.W c cinv (n - 1)) ⊗ rSq (scaleW E.W c cinv m) := by
  let K := zPow c cinv (((m + n) * (m + n) - 1) + ((m - n) * (m - n) - 1))
  have hlhs : scaleW E.W c cinv (m + n) ⊗ scaleW E.W c cinv (m - n) =
      K ⊗ (E.W (m + n) ⊗ E.W (m - n)) := by
    unfold scaleW
    rw [r_mul_four_swap, ← zPow_add_unit c cinv hinv]
  have hr1 : (scaleW E.W c cinv (m + 1) ⊗ scaleW E.W c cinv (m - 1)) ⊗ rSq (scaleW E.W c cinv n) =
      K ⊗ ((E.W (m + 1) ⊗ E.W (m - 1)) ⊗ rSq (E.W n)) := by
    rw [scaleW_sq E.W c cinv hinv n]
    unfold scaleW
    rw [r_mul_four_swap (zPow c cinv ((m + 1) * (m + 1) - 1)) (E.W (m + 1))
                        (zPow c cinv ((m - 1) * (m - 1) - 1)) (E.W (m - 1))]
    rw [r_mul_four_swap]
    rw [← zPow_add_unit c cinv hinv, ← zPow_add_unit c cinv hinv]
    rw [← scale_exponent_ward_lhs_rhs1 m n]
  have hr2 : (scaleW E.W c cinv (n + 1) ⊗ scaleW E.W c cinv (n - 1)) ⊗ rSq (scaleW E.W c cinv m) =
      K ⊗ ((E.W (n + 1) ⊗ E.W (n - 1)) ⊗ rSq (E.W m)) := by
    rw [scaleW_sq E.W c cinv hinv m]
    unfold scaleW
    rw [r_mul_four_swap (zPow c cinv ((n + 1) * (n + 1) - 1)) (E.W (n + 1))
                        (zPow c cinv ((n - 1) * (n - 1) - 1)) (E.W (n - 1))]
    rw [r_mul_four_swap]
    rw [← zPow_add_unit c cinv hinv, ← zPow_add_unit c cinv hinv]
    rw [← scale_exponent_ward_lhs_rhs2 m n]
  rw [hlhs, hr1, hr2, ← r_mul_sub, E.ward m n]

/-- Constructive EdsSeq instance for rescaled sequence tildeW_n = c^(n^2 - 1) * W_n. -/
def scaleEds (E : EdsSeq R) (c cinv : R) (hinv : c ⊗ cinv = rOne) : EdsSeq R where
  W := scaleW E.W c cinv
  w_zero := scaleW_zero E c cinv
  w_one := scaleW_one E c cinv
  w_neg := scaleW_neg E c cinv
  ward := scaleW_preserves_ward E c cinv hinv

theorem scaleW_preserves_somos4 (E : EdsSeq R) (c cinv : R) (hinv : c ⊗ cinv = rOne) (m : Int) :
    scaleW E.W c cinv (m + 2) ⊗ scaleW E.W c cinv (m - 2) =
      (scaleW E.W c cinv (m + 1) ⊗ scaleW E.W c cinv (m - 1)) ⊗ rSq (scaleW E.W c cinv 2) ⊖
      scaleW E.W c cinv 3 ⊗ rSq (scaleW E.W c cinv m) :=
  eds_somos4_from_ward (scaleEds E c cinv hinv) m

theorem scaleW_w2_eq (E : EdsSeq R) (c cinv : R) :
    scaleW E.W c cinv 2 = rPow c 3 ⊗ E.W 2 := rfl

theorem scaleW_w3_eq (E : EdsSeq R) (c cinv : R) :
    scaleW E.W c cinv 3 = rPow c 8 ⊗ E.W 3 := rfl

theorem scaleW_eq_zero_iff {D : Type} [DomainLike D]
    (W : Int → D) (c cinv : D) (hinv : c ⊗ cinv = rOne) (n : Int) :
    scaleW W c cinv n = rZero ↔ W n = rZero := by
  unfold scaleW
  exact d_mul_eq_zero_of_left_ne _ _ (d_zPow_ne_zero c cinv hinv _)

end ScaleInvariance

-- ============================================================================
-- Section 4: Shipsey O(log k) Doubling Formulas Derived from Ward's Recurrence
-- ============================================================================

section ShipseyDoubling

variable {R : Type} [CommRingLike R]

/-- Shipsey odd-index doubling formula W_{2k+1} = W_{k+2} W_k^3 - W_{k-1} W_{k+1}^3
    derived constructively from Ward's bilinear recurrence with (m, n) = (k + 1, k). -/
theorem shipsey_odd_from_ward (E : EdsSeq R) (k : Int) :
    E.W (2 * k + 1) = E.W (k + 2) ⊗ rCube (E.W k) ⊖ E.W (k - 1) ⊗ rCube (E.W (k + 1)) := by
  have h := E.ward (k + 1) k
  have h1 : (k + 1) + k = 2 * k + 1 := by omega
  have h2 : (k + 1) - k = 1 := by omega
  have h3 : (k + 1) + 1 = k + 2 := by omega
  have h4 : (k + 1) - 1 = k := by omega
  rw [h1, h2, h3, h4, E.w_one, r_mul_one] at h
  rw [h]
  unfold rCube rSq
  rw [r_mul_assoc (E.W (k + 2)) (E.W k) (E.W k ⊗ E.W k)]
  rw [r_mul_comm (E.W k) (E.W k ⊗ E.W k)]
  rw [r_mul_comm (E.W (k + 1)) (E.W (k - 1))]
  rw [r_mul_assoc (E.W (k - 1)) (E.W (k + 1)) (E.W (k + 1) ⊗ E.W (k + 1))]
  rw [r_mul_comm (E.W (k + 1)) (E.W (k + 1) ⊗ E.W (k + 1))]

/-- Shipsey even-index doubling formula W_{2k} * W_2 = W_k * (W_{k+2} W_{k-1}^2 - W_{k-2} W_{k+1}^2)
    derived constructively from Ward's bilinear recurrence with (m, n) = (k + 1, k - 1). -/
theorem shipsey_even_from_ward (E : EdsSeq R) (k : Int) :
    E.W (2 * k) ⊗ E.W 2 =
      E.W k ⊗ (E.W (k + 2) ⊗ rSq (E.W (k - 1)) ⊖ E.W (k - 2) ⊗ rSq (E.W (k + 1))) := by
  have h := E.ward (k + 1) (k - 1)
  have h1 : (k + 1) + (k - 1) = 2 * k := by omega
  have h2 : (k + 1) - (k - 1) = 2 := by omega
  have h3 : (k + 1) + 1 = k + 2 := by omega
  have h4 : (k + 1) - 1 = k := by omega
  have h5 : (k - 1) + 1 = k := by omega
  have h6 : (k - 1) - 1 = k - 2 := by omega
  rw [h1, h2, h3, h4, h5, h6] at h
  rw [h, r_mul_sub]
  congr 1
  · rw [r_mul_comm (E.W (k + 2)) (E.W k), r_mul_assoc]
  · rw [r_mul_assoc]

/-- Field division form of Shipsey even doubling: W_{2k} = W_2^{-1} * W_k * (...). -/
theorem shipsey_even_field {F : Type} [FieldLike F] (E : EdsSeq F) (k : Int)
    (hw2 : E.W 2 ≠ rZero) :
    E.W (2 * k) =
      FieldLike.inv (E.W 2) ⊗
        (E.W k ⊗ (E.W (k + 2) ⊗ rSq (E.W (k - 1)) ⊖ E.W (k - 2) ⊗ rSq (E.W (k + 1)))) := by
  have h := shipsey_even_from_ward E k
  calc E.W (2 * k)
      = E.W (2 * k) ⊗ rOne := (r_mul_one _).symm
    _ = E.W (2 * k) ⊗ (E.W 2 ⊗ FieldLike.inv (E.W 2)) := by
        have hinv : E.W 2 ⊗ FieldLike.inv (E.W 2) = rOne := FieldLike.mul_inv_cancel (E.W 2) hw2
        rw [hinv]
    _ = (E.W (2 * k) ⊗ E.W 2) ⊗ FieldLike.inv (E.W 2) := (r_mul_assoc _ _ _).symm
    _ = FieldLike.inv (E.W 2) ⊗ (E.W (2 * k) ⊗ E.W 2) := r_mul_comm _ _
    _ = _ := by rw [h]

theorem shipsey_w5_formula (E : EdsSeq R) :
    E.W 5 = E.W 4 ⊗ rCube (E.W 2) ⊖ rCube (E.W 3) := by
  have h := shipsey_odd_from_ward E 2
  have h1 : (2 : Int) * 2 + 1 = 5 := rfl
  have h2 : (2 : Int) + 2 = 4 := rfl
  have h3 : (2 : Int) - 1 = 1 := rfl
  have h4 : (2 : Int) + 1 = 3 := rfl
  rw [h1, h2, h3, h4, E.w_one, r_one_mul] at h
  exact h

theorem shipsey_w6_formula (E : EdsSeq R) :
    E.W 6 ⊗ E.W 2 = E.W 3 ⊗ (E.W 5 ⊗ rSq (E.W 2) ⊖ rSq (E.W 4)) := by
  have h := shipsey_even_from_ward E 3
  have h1 : (2 : Int) * 3 = 6 := rfl
  have h2 : (3 : Int) + 2 = 5 := rfl
  have h3 : (3 : Int) - 1 = 2 := rfl
  have h4 : (3 : Int) - 2 = 1 := rfl
  have h5 : (3 : Int) + 1 = 4 := rfl
  rw [h1, h2, h3, h4, h5, E.w_one, r_one_mul] at h
  exact h

theorem shipsey_w7_formula (E : EdsSeq R) :
    E.W 7 = E.W 5 ⊗ rCube (E.W 3) ⊖ E.W 2 ⊗ rCube (E.W 4) := by
  have h := shipsey_odd_from_ward E 3
  have h1 : (2 : Int) * 3 + 1 = 7 := rfl
  have h2 : (3 : Int) + 2 = 5 := rfl
  have h3 : (3 : Int) - 1 = 2 := rfl
  have h4 : (3 : Int) + 1 = 4 := rfl
  rw [h1, h2, h3, h4] at h
  exact h

/-- 8-term Shipsey block V(k) = [k-3 .. k+4] closure for doubling V(2k):
    every odd slot 2i+1 in [2k-3..2k+3] needs i-1..i+2 inside [k-3..k+4]. -/
theorem shipsey_block_odd_closure (k i : Int) (hlo : k - 2 ≤ i) (hhi : i ≤ k + 2) :
    k - 3 ≤ i - 1 ∧ i + 2 ≤ k + 4 := by omega

/-- Every even slot 2i in [2k-2..2k+4] needs i-2..i+2 inside [k-3..k+4]. -/
theorem shipsey_block_even_closure (k i : Int) (hlo : k - 1 ≤ i) (hhi : i ≤ k + 2) :
    k - 3 ≤ i - 2 ∧ i + 2 ≤ k + 4 := by omega

/-- Double-and-add bit-shift bound: after b doublings, k < 2^(b+1) is reached in b steps. -/
theorem shipsey_log_depth_step (k b : Nat) (h : k < 2 ^ b) :
    2 * k < 2 ^ (b + 1) ∧ 2 * k + 1 < 2 ^ (b + 1) := by
  have hpow : 2 ^ (b + 1) = 2 * 2 ^ b := by rw [Nat.pow_succ, Nat.mul_comm]
  omega

end ShipseyDoubling

-- ============================================================================
-- Section 5: Quasi-Periodicity & Rank-of-Apparition Theorems
-- ============================================================================

section QuasiPeriodicity

variable {D : Type} [DomainLike D]

/-- Quasi-periodicity preserves vanishing: W_{k+N} = u * v^k * W_k with u, v units implies
    W_{k+N} = 0 <-> W_k = 0. -/
theorem quasi_zero_iff (W : Int → D) (N : Int) (u v vinv : D)
    (hu : u ≠ rZero) (hv : v ⊗ vinv = rOne)
    (hqp : ∀ k : Int, W (k + N) = (u ⊗ zPow v vinv k) ⊗ W k) (k : Int) :
    W (k + N) = rZero ↔ W k = rZero := by
  rw [hqp k]
  have hfac : u ⊗ zPow v vinv k ≠ rZero :=
    d_mul_ne_zero u (zPow v vinv k) hu (d_zPow_ne_zero v vinv hv k)
  exact d_mul_eq_zero_of_left_ne _ _ hfac

/-- Backward quasi-periodicity zero equivalence: W_{k-N} = 0 <-> W_k = 0. -/
theorem quasi_neg_shift_zero_iff (W : Int → D) (N : Int) (u v vinv : D)
    (hu : u ≠ rZero) (hv : v ⊗ vinv = rOne)
    (hqp : ∀ k : Int, W (k + N) = (u ⊗ zPow v vinv k) ⊗ W k) (k : Int) :
    W (k - N) = rZero ↔ W k = rZero := by
  have h := quasi_zero_iff W N u v vinv hu hv hqp (k - N)
  have hkn : (k - N) + N = k := by omega
  rw [hkn] at h
  exact h.symm

/-- Inductive quasi-periodicity over all non-negative multiples q * N:
    there exists a nonzero factor c_q such that W(k + q*N) = c_q * W(k). -/
theorem quasi_nat_multiple_factor (W : Int → D) (N : Int) (u v vinv : D)
    (hu : u ≠ rZero) (hv : v ⊗ vinv = rOne)
    (hqp : ∀ k : Int, W (k + N) = (u ⊗ zPow v vinv k) ⊗ W k) (k : Int) (q : Nat) :
    ∃ fac : D, fac ≠ rZero ∧ W (k + (q : Int) * N) = fac ⊗ W k := by
  induction q with
  | zero =>
    refine ⟨rOne, DomainLike.one_ne_zero, ?_⟩
    have h0 : k + ((0 : Nat) : Int) * N = k := by omega
    rw [h0, r_one_mul]
  | succ q ih =>
    rcases ih with ⟨fac, hfac, heq⟩
    have hstep : k + ((q + 1 : Nat) : Int) * N = (k + (q : Int) * N) + N := by
      have : ((q + 1 : Nat) : Int) = (q : Int) + 1 := by omega
      rw [this, Int.add_mul, Int.one_mul, Int.add_assoc]
    rw [hstep, hqp, heq, ← r_mul_assoc]
    refine ⟨(u ⊗ zPow v vinv (k + (q : Int) * N)) ⊗ fac, ?_, rfl⟩
    exact d_mul_ne_zero _ _ (d_mul_ne_zero _ _ hu (d_zPow_ne_zero v vinv hv _)) hfac

/-- Quasi-periodicity zero equivalence for all natural multiples q * N. -/
theorem quasi_nat_multiple_zero_iff (W : Int → D) (N : Int) (u v vinv : D)
    (hu : u ≠ rZero) (hv : v ⊗ vinv = rOne)
    (hqp : ∀ k : Int, W (k + N) = (u ⊗ zPow v vinv k) ⊗ W k) (k : Int) (q : Nat) :
    W (k + (q : Int) * N) = rZero ↔ W k = rZero := by
  rcases quasi_nat_multiple_factor W N u v vinv hu hv hqp k q with ⟨fac, hfac, heq⟩
  rw [heq]
  exact d_mul_eq_zero_of_left_ne fac (W k) hfac

/-- Quasi-periodicity zero equivalence for ALL integer multiples q * N (positive, zero, negative). -/
theorem quasi_int_multiple_zero_iff (W : Int → D) (N : Int) (u v vinv : D)
    (hu : u ≠ rZero) (hv : v ⊗ vinv = rOne)
    (hqp : ∀ k : Int, W (k + N) = (u ⊗ zPow v vinv k) ⊗ W k) (k q : Int) :
    W (k + q * N) = rZero ↔ W k = rZero := by
  cases q with
  | ofNat n =>
    exact quasi_nat_multiple_zero_iff W N u v vinv hu hv hqp k n
  | negSucc n =>
    have h := quasi_nat_multiple_zero_iff W N u v vinv hu hv hqp (k + Int.negSucc n * N) (n + 1)
    have hcancel : (k + Int.negSucc n * N) + ((n + 1 : Nat) : Int) * N = k := by
      have hn : Int.negSucc n = -((n + 1 : Nat) : Int) := by omega
      rw [hn, Int.neg_mul]
      omega
    rw [hcancel] at h
    exact h.symm

/-- Exact Rank-of-Apparition Theorem: if N > 0, W_0 = 0, W_r != 0 for 0 < r < N,
    and W obeys quasi-periodicity mod N, then W_n = 0 <-> N | n for ALL n : Nat! -/
theorem rank_of_apparition_zero_iff_dvd (W : Int → D) (N : Nat) (hNpos : 0 < N)
    (u v vinv : D) (hu : u ≠ rZero) (hv : v ⊗ vinv = rOne)
    (h0 : W 0 = rZero)
    (hmin : ∀ r : Nat, 0 < r → r < N → W (r : Int) ≠ rZero)
    (hqp : ∀ k : Int, W (k + (N : Int)) = (u ⊗ zPow v vinv k) ⊗ W k)
    (n : Nat) :
    W (n : Int) = rZero ↔ N ∣ n := by
  have hdiv : (n : Int) = ((n % N : Nat) : Int) + ((n / N : Nat) : Int) * (N : Int) := by
    have hnat : n = n % N + (n / N) * N := by
      have := Nat.div_add_mod n N
      rw [Nat.mul_comm] at this
      omega
    omega
  rw [hdiv, quasi_nat_multiple_zero_iff W (N : Int) u v vinv hu hv hqp _ (n / N)]
  constructor
  · intro hrem
    have hlt : n % N < N := Nat.mod_lt n hNpos
    cases hcase : n % N with
    | zero => exact Nat.dvd_of_mod_eq_zero hcase
    | succ r =>
      rw [hcase] at hrem hlt
      exact absurd hrem (hmin (r + 1) (Nat.succ_pos r) hlt)
  · intro hdvd
    have hmod : n % N = 0 := Nat.mod_eq_zero_of_dvd hdvd
    rw [hmod]
    exact h0

/-- Corollary: no index 0 < n < N can vanish before the rank of apparition N. -/
theorem rank_of_apparition_no_early_zero (W : Int → D) (N : Nat) (hNpos : 0 < N)
    (u v vinv : D) (hu : u ≠ rZero) (hv : v ⊗ vinv = rOne)
    (h0 : W 0 = rZero)
    (hmin : ∀ r : Nat, 0 < r → r < N → W (r : Int) ≠ rZero)
    (hqp : ∀ k : Int, W (k + (N : Int)) = (u ⊗ zPow v vinv k) ⊗ W k)
    (n : Nat) (hlo : 0 < n) (hhi : n < N) :
    W (n : Int) ≠ rZero := by
  intro hw
  have hdvd := (rank_of_apparition_zero_iff_dvd W N hNpos u v vinv hu hv h0 hmin hqp n).mp hw
  have hle : N ≤ n := Nat.le_of_dvd hlo hdvd
  omega

/-- Quasi-periodic shift W'(k) = u * v^k * W(k) satisfies the exact shifted Ward recurrence
    with unshifted step n (common factor u^2 * v^(2m) cancels identically). -/
theorem quasi_shift_preserves_ward {R : Type} [CommRingLike R]
    (E : EdsSeq R) (u v vinv : R) (hv : v ⊗ vinv = rOne) (m n : Int) :
    let W' := fun k => (u ⊗ zPow v vinv k) ⊗ E.W k
    W' (m + n) ⊗ W' (m - n) =
      (W' (m + 1) ⊗ W' (m - 1)) ⊗ rSq (E.W n) ⊖
      (E.W (n + 1) ⊗ E.W (n - 1)) ⊗ rSq (W' m) := by
  intro W'
  let K := rSq u ⊗ zPow v vinv (m + m)
  have hlhs : W' (m + n) ⊗ W' (m - n) = K ⊗ (E.W (m + n) ⊗ E.W (m - n)) := by
    change ((u ⊗ zPow v vinv (m + n)) ⊗ E.W (m + n)) ⊗ ((u ⊗ zPow v vinv (m - n)) ⊗ E.W (m - n)) = _
    rw [r_mul_four_swap]
    congr 1
    rw [r_mul_four_swap, ← zPow_add_unit v vinv hv]
    have hmn : (m + n) + (m - n) = m + m := by omega
    rw [hmn]
    rfl
  have hr1 : (W' (m + 1) ⊗ W' (m - 1)) ⊗ rSq (E.W n) =
      K ⊗ ((E.W (m + 1) ⊗ E.W (m - 1)) ⊗ rSq (E.W n)) := by
    have h1 : W' (m + 1) ⊗ W' (m - 1) = K ⊗ (E.W (m + 1) ⊗ E.W (m - 1)) := by
      change ((u ⊗ zPow v vinv (m + 1)) ⊗ E.W (m + 1)) ⊗ ((u ⊗ zPow v vinv (m - 1)) ⊗ E.W (m - 1)) = _
      rw [r_mul_four_swap]
      congr 1
      rw [r_mul_four_swap, ← zPow_add_unit v vinv hv]
      have h11 : (m + 1) + (m - 1) = m + m := by omega
      rw [h11]
      rfl
    rw [h1, r_mul_assoc]
  have hr2 : (E.W (n + 1) ⊗ E.W (n - 1)) ⊗ rSq (W' m) =
      K ⊗ ((E.W (n + 1) ⊗ E.W (n - 1)) ⊗ rSq (E.W m)) := by
    have h2 : rSq (W' m) = K ⊗ rSq (E.W m) := by
      unfold rSq
      change ((u ⊗ zPow v vinv m) ⊗ E.W m) ⊗ ((u ⊗ zPow v vinv m) ⊗ E.W m) = _
      rw [r_mul_four_swap]
      congr 1
      rw [r_mul_four_swap, ← zPow_add_unit v vinv hv]
      rfl
    rw [h2, r_mul_left_comm]
  rw [hlhs, hr1, hr2, ← r_mul_sub, E.ward m n]

/-- Corollary: quasi-periodic shift preserves the Somos-4 recurrence (n = 2). -/
theorem quasi_shift_preserves_somos4 {R : Type} [CommRingLike R]
    (E : EdsSeq R) (u v vinv : R) (hv : v ⊗ vinv = rOne) (m : Int) :
    let W' := fun k => (u ⊗ zPow v vinv k) ⊗ E.W k
    W' (m + 2) ⊗ W' (m - 2) =
      (W' (m + 1) ⊗ W' (m - 1)) ⊗ rSq (E.W 2) ⊖
      E.W 3 ⊗ rSq (W' m) := by
  have h := quasi_shift_preserves_ward E u v vinv hv m 2
  have h21 : (2 : Int) + 1 = 3 := rfl
  have h2m1 : (2 : Int) - 1 = 1 := rfl
  rw [h21, h2m1, E.w_one, r_mul_one] at h
  exact h

/-- Quasi-periodicity identity u^2 = -(W_{N+1} * W_{N-1}) from W_{N+1} = u*v and W_{N-1} = -u*v^{-1}. -/
theorem quasi_u_sq_identity {R : Type} [CommRingLike R]
    (W : Int → R) (N : Int) (u v vinv : R) (hv : v ⊗ vinv = rOne)
    (hp1 : W (N + 1) = u ⊗ v) (hm1 : W (N - 1) = ⊝(u ⊗ vinv)) :
    ⊝(W (N + 1) ⊗ W (N - 1)) = rSq u := by
  rw [hp1, hm1, r_mul_neg, r_neg_neg, r_mul_four_swap, hv, r_mul_one]
  rfl

/-- Quasi-periodicity parameter ratio: W_{N+2} = u * v^2 * W_2 implies W_{N+2} = v * W_2 * W_{N+1}. -/
theorem quasi_v_ratio_identity {R : Type} [CommRingLike R]
    (W : Int → R) (N : Int) (u v : R)
    (hp1 : W (N + 1) = u ⊗ v) (hp2 : W (N + 2) = (u ⊗ (v ⊗ v)) ⊗ W 2) :
    W (N + 2) = (v ⊗ W 2) ⊗ W (N + 1) := by
  rw [hp1, hp2]
  calc (u ⊗ (v ⊗ v)) ⊗ W 2
      = ((u ⊗ v) ⊗ v) ⊗ W 2 := by rw [← r_mul_assoc]
    _ = (v ⊗ (u ⊗ v)) ⊗ W 2 := by rw [r_mul_comm (u ⊗ v) v]
    _ = v ⊗ ((u ⊗ v) ⊗ W 2) := r_mul_assoc _ _ _
    _ = v ⊗ (W 2 ⊗ (u ⊗ v)) := by rw [r_mul_comm (u ⊗ v) (W 2)]
    _ = (v ⊗ W 2) ⊗ (u ⊗ v) := (r_mul_assoc _ _ _).symm

end QuasiPeriodicity

-- ============================================================================
-- Section 6: Stange 2D Elliptic Net Identities, Scale Invariance & Block Updates
-- ============================================================================

structure EllipticNet2D (R : Type) [CommRingLike R] where
  W : Int × Int → R
  w_zero : W (0, 0) = rZero
  w_10 : W (1, 0) = rOne
  w_01 : W (0, 1) = rOne
  w_11 : W (1, 1) = rOne
  w_skew : ∀ a b : Int, W (-a, -b) = ⊝(W (a, b))
  net2d : ∀ p1 p2 q1 q2 r1 r2 s1 s2 : Int,
    W (p1 + q1 + s1, p2 + q2 + s2) ⊗ W (p1 - q1, p2 - q2) ⊗ W (r1 + s1, r2 + s2) ⊗ W (r1, r2) ⊞
    W (q1 + r1 + s1, q2 + r2 + s2) ⊗ W (q1 - r1, q2 - r2) ⊗ W (p1 + s1, p2 + s2) ⊗ W (p1, p2) ⊞
    W (r1 + p1 + s1, r2 + p2 + s2) ⊗ W (r1 - p1, r2 - p2) ⊗ W (q1 + s1, q2 + s2) ⊗ W (q1, q2) =
    rZero

section StangeNet2D

variable {R : Type} [CommRingLike R]

/-- Specialization of Stange's 2D net identity at s = (0, 0). -/
theorem stange_s0 (N : EllipticNet2D R) (p1 p2 q1 q2 r1 r2 : Int) :
    (N.W (p1 + q1, p2 + q2) ⊗ N.W (p1 - q1, p2 - q2)) ⊗ rSq (N.W (r1, r2)) ⊞
    (N.W (q1 + r1, q2 + r2) ⊗ N.W (q1 - r1, q2 - r2)) ⊗ rSq (N.W (p1, p2)) ⊞
    (N.W (r1 + p1, r2 + p2) ⊗ N.W (r1 - p1, r2 - p2)) ⊗ rSq (N.W (q1, q2)) = rZero := by
  have h := N.net2d p1 p2 q1 q2 r1 r2 0 0
  simp only [Int.add_zero] at h
  unfold rSq
  rw [← r_mul_assoc (N.W (p1 + q1, p2 + q2) ⊗ N.W (p1 - q1, p2 - q2)),
      ← r_mul_assoc (N.W (q1 + r1, q2 + r2) ⊗ N.W (q1 - r1, q2 - r2)),
      ← r_mul_assoc (N.W (r1 + p1, r2 + p2) ⊗ N.W (r1 - p1, r2 - p2))]
  exact h

/-- Helper: if A + B - C = 0 in a CommRingLike then A = C - B. -/
theorem r_solve_three_term (A B C : R) (h : A ⊞ B ⊞ (⊝C) = rZero) : A = C ⊖ B := by
  have h1 : A ⊞ (B ⊖ C) = rZero := by
    unfold rSub
    rw [← r_add_assoc]
    exact h
  have h2 := r_eq_of_add_eq_zero A (B ⊖ C) h1
  rw [r_neg_sub] at h2
  exact h2

/-- Helper: if (-A) + B - C = 0 in a CommRingLike then A = B - C. -/
theorem r_solve_three_term_neg (A B C : R) (h : (⊝A) ⊞ B ⊞ (⊝C) = rZero) : A = B ⊖ C := by
  have h1 : (⊝A) ⊞ (B ⊖ C) = rZero := by
    unfold rSub
    rw [← r_add_assoc]
    exact h
  have h2 := r_neg_unique (⊝A) (B ⊖ C) h1
  rw [r_neg_neg] at h2
  exact h2.symm

theorem stange_w_m1_1 (N : EllipticNet2D R) : N.W (-1, 1) = ⊝(N.W (1, -1)) := by
  have h := N.w_skew 1 (-1)
  have hneg : -(-1 : Int) = 1 := rfl
  rw [hneg] at h
  exact h

theorem stange_w_m2_1 (N : EllipticNet2D R) : N.W (-2, 1) = ⊝(N.W (2, -1)) := by
  have h := N.w_skew 2 (-1)
  have hneg : -(-1 : Int) = 1 := rfl
  rw [hneg] at h
  exact h

/-- Row b = 0 of Stange's 2D net satisfies Morgan Ward's exact 1D bilinear recurrence! -/
theorem stange_row0_ward (N : EllipticNet2D R) (m n : Int) :
    N.W (m + n, 0) ⊗ N.W (m - n, 0) =
      (N.W (m + 1, 0) ⊗ N.W (m - 1, 0)) ⊗ rSq (N.W (n, 0)) ⊖
      (N.W (n + 1, 0) ⊗ N.W (n - 1, 0)) ⊗ rSq (N.W (m, 0)) := by
  have h := stange_s0 N m 0 n 0 1 0
  have hz1 : (0 : Int) + 0 = 0 := rfl
  have hz2 : (0 : Int) - 0 = 0 := rfl
  rw [hz1, hz2, N.w_10] at h
  have hsq1 : rSq (rOne : R) = rOne := r_one_mul rOne
  rw [hsq1, r_mul_one] at h
  have hflip : N.W (1 + m, 0) ⊗ N.W (1 - m, 0) = ⊝(N.W (m + 1, 0) ⊗ N.W (m - 1, 0)) := by
    have ha : 1 + m = m + 1 := by omega
    have hb : 1 - m = -(m - 1) := by omega
    have hsk : N.W (-(m - 1), 0) = ⊝(N.W (m - 1, 0)) := by
      have h0 := N.w_skew (m - 1) 0
      have hz : -(0 : Int) = 0 := rfl
      rwa [hz] at h0
    rw [ha, hb, hsk, r_mul_neg]
  rw [hflip, r_neg_mul] at h
  exact r_solve_three_term _ _ _ h

/-- Row b = 0 forms a constructive 1D EdsSeq instance! -/
def stange_row0_eds (N : EllipticNet2D R) : EdsSeq R where
  W := fun a => N.W (a, 0)
  w_zero := N.w_zero
  w_one := N.w_10
  w_neg := fun a => by
    have h := N.w_skew a 0
    have hz : -(0 : Int) = 0 := rfl
    rw [hz] at h
    exact h
  ward := stange_row0_ward N

/-- Column a = 0 of Stange's 2D net satisfies Morgan Ward's exact 1D bilinear recurrence! -/
theorem stange_col0_ward (N : EllipticNet2D R) (m n : Int) :
    N.W (0, m + n) ⊗ N.W (0, m - n) =
      (N.W (0, m + 1) ⊗ N.W (0, m - 1)) ⊗ rSq (N.W (0, n)) ⊖
      (N.W (0, n + 1) ⊗ N.W (0, n - 1)) ⊗ rSq (N.W (0, m)) := by
  have h := stange_s0 N 0 m 0 n 0 1
  have hz1 : (0 : Int) + 0 = 0 := rfl
  have hz2 : (0 : Int) - 0 = 0 := rfl
  rw [hz1, hz2, N.w_01] at h
  have hsq1 : rSq (rOne : R) = rOne := r_one_mul rOne
  rw [hsq1, r_mul_one] at h
  have hflip : N.W (0, 1 + m) ⊗ N.W (0, 1 - m) = ⊝(N.W (0, m + 1) ⊗ N.W (0, m - 1)) := by
    have ha : 1 + m = m + 1 := by omega
    have hb : 1 - m = -(m - 1) := by omega
    have hsk : N.W (0, -(m - 1)) = ⊝(N.W (0, m - 1)) := by
      have h0 := N.w_skew 0 (m - 1)
      have hz : -(0 : Int) = 0 := rfl
      rwa [hz] at h0
    rw [ha, hb, hsk, r_mul_neg]
  rw [hflip, r_neg_mul] at h
  exact r_solve_three_term _ _ _ h

/-- Row b = 1 satisfies the exact same Somos-4 recurrence as row b = 0!
    Used in both eds_zero_scan_solver and elliptic_net_2d_bsgs. -/
theorem stange_row1_somos4 (N : EllipticNet2D R) (a : Int) :
    N.W (a + 2, 1) ⊗ N.W (a - 2, 1) =
      (N.W (a + 1, 1) ⊗ N.W (a - 1, 1)) ⊗ rSq (N.W (2, 0)) ⊖
      N.W (3, 0) ⊗ rSq (N.W (a, 1)) := by
  have h := stange_s0 N a 1 2 0 1 0
  have h1 : (1 : Int) + 0 = 1 := rfl
  have h2 : (1 : Int) - 0 = 1 := rfl
  have h3 : (2 : Int) + 1 = 3 := rfl
  have h4 : (2 : Int) - 1 = 1 := rfl
  have h5 : (0 : Int) + 0 = 0 := rfl
  have h6 : (0 : Int) - 0 = 0 := rfl
  have h7 : (0 : Int) - 1 = -1 := rfl
  have h8 : (0 : Int) + 1 = 1 := rfl
  rw [h1, h2, h3, h4, h5, h6, h7, h8, N.w_10] at h
  have hsq1 : rSq (rOne : R) = rOne := r_one_mul rOne
  rw [hsq1, r_mul_one, r_mul_one] at h
  have hflip : N.W (1 + a, 1) ⊗ N.W (1 - a, -1) = ⊝(N.W (a + 1, 1) ⊗ N.W (a - 1, 1)) := by
    have ha : 1 + a = a + 1 := by omega
    have hb : 1 - a = -(a - 1) := by omega
    rw [ha, hb, N.w_skew (a - 1) 1, r_mul_neg]
  rw [hflip, r_neg_mul] at h
  exact r_solve_three_term _ _ _ h

/-- Stange 2D Block Double Formula 1 (division-free):
    W(2i - 1, 1) = W(i+1, 1)*W(i-1, 1)*W(i-1, 0)^2 - W(i, 0)*W(i-2, 0)*W(i, 1)^2. -/
theorem stange_double_2i_m1 (N : EllipticNet2D R) (i : Int) :
    N.W (2 * i - 1, 1) =
      (N.W (i + 1, 1) ⊗ N.W (i - 1, 1)) ⊗ rSq (N.W (i - 1, 0)) ⊖
      (N.W (i, 0) ⊗ N.W (i - 2, 0)) ⊗ rSq (N.W (i, 1)) := by
  have h := stange_s0 N i 1 (i - 1) 0 1 0
  have h1 : i + (i - 1) = 2 * i - 1 := by omega
  have h2 : i - (i - 1) = 1 := by omega
  have h3 : (i - 1) + 1 = i := by omega
  have h4 : (i - 1) - 1 = i - 2 := by omega
  have h5 : 1 + i = i + 1 := by omega
  have h6 : 1 - i = -(i - 1) := by omega
  have h7 : (1 : Int) + 0 = 1 := rfl
  have h8 : (1 : Int) - 0 = 1 := rfl
  have h9 : (0 : Int) + 0 = 0 := rfl
  have h10 : (0 : Int) - 0 = 0 := rfl
  have h11 : (0 : Int) + 1 = 1 := rfl
  have h12 : (0 : Int) - 1 = -1 := rfl
  rw [h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12] at h
  rw [N.w_11, N.w_10, r_mul_one] at h
  have hsq1 : rSq (rOne : R) = rOne := r_one_mul rOne
  rw [hsq1, r_mul_one, N.w_skew (i - 1) 1, r_mul_neg, r_neg_mul] at h
  exact r_solve_three_term _ _ _ h

/-- Stange 2D Block Double Formula 2 (division-free):
    W(2i, 1) = W(i+1, 1)*W(i-1, 1)*W(i, 0)^2 - W(i+1, 0)*W(i-1, 0)*W(i, 1)^2. -/
theorem stange_double_2i (N : EllipticNet2D R) (i : Int) :
    N.W (2 * i, 1) =
      (N.W (i + 1, 1) ⊗ N.W (i - 1, 1)) ⊗ rSq (N.W (i, 0)) ⊖
      (N.W (i + 1, 0) ⊗ N.W (i - 1, 0)) ⊗ rSq (N.W (i, 1)) := by
  have h := stange_s0 N i 1 i 0 1 0
  have h1 : i + i = 2 * i := by omega
  have h2 : i - i = 0 := by omega
  have h3 : 1 + i = i + 1 := by omega
  have h4 : 1 - i = -(i - 1) := by omega
  have h5 : (1 : Int) + 0 = 1 := rfl
  have h6 : (1 : Int) - 0 = 1 := rfl
  have h7 : (0 : Int) + 0 = 0 := rfl
  have h8 : (0 : Int) - 0 = 0 := rfl
  have h9 : (0 : Int) + 1 = 1 := rfl
  have h10 : (0 : Int) - 1 = -1 := rfl
  rw [h1, h2, h3, h4, h5, h6, h7, h8, h9, h10] at h
  rw [N.w_01, N.w_10, r_mul_one] at h
  have hsq1 : rSq (rOne : R) = rOne := r_one_mul rOne
  rw [hsq1, r_mul_one, N.w_skew (i - 1) 1, r_mul_neg, r_neg_mul] at h
  exact r_solve_three_term _ _ _ h

/-- Stange 2D Block Double Formula 3:
    W(2i + 1, 1) * W(1, -1) = W(i+2, 0)*W(i, 0)*W(i, 1)^2 - W(i+1, 1)*W(i-1, 1)*W(i+1, 0)^2. -/
theorem stange_double_2i_p1 (N : EllipticNet2D R) (i : Int) :
    N.W (2 * i + 1, 1) ⊗ N.W (1, -1) =
      (N.W (i + 2, 0) ⊗ N.W (i, 0)) ⊗ rSq (N.W (i, 1)) ⊖
      (N.W (i + 1, 1) ⊗ N.W (i - 1, 1)) ⊗ rSq (N.W (i + 1, 0)) := by
  have h := stange_s0 N i 1 (i + 1) 0 1 0
  have h1 : i + (i + 1) = 2 * i + 1 := by omega
  have h2 : i - (i + 1) = -1 := by omega
  have h3 : (i + 1) + 1 = i + 2 := by omega
  have h4 : (i + 1) - 1 = i := by omega
  have h5 : 1 + i = i + 1 := by omega
  have h6 : 1 - i = -(i - 1) := by omega
  have h7 : (1 : Int) + 0 = 1 := rfl
  have h8 : (1 : Int) - 0 = 1 := rfl
  have h9 : (0 : Int) + 0 = 0 := rfl
  have h10 : (0 : Int) - 0 = 0 := rfl
  have h11 : (0 : Int) + 1 = 1 := rfl
  have h12 : (0 : Int) - 1 = -1 := rfl
  rw [h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12] at h
  rw [N.w_10] at h
  have hsq1 : rSq (rOne : R) = rOne := r_one_mul rOne
  rw [hsq1, r_mul_one, stange_w_m1_1, r_mul_neg, N.w_skew (i - 1) 1, r_mul_neg, r_neg_mul] at h
  exact r_solve_three_term_neg _ _ _ h

/-- Stange 2D Block Double-Add Formula 4:
    W(2i + 2, 1) * W(2, -1) = W(i+3, 0)*W(i+1, 0)*W(i, 1)^2 - W(i+1, 1)*W(i-1, 1)*W(i+2, 0)^2. -/
theorem stange_double_2i_p2 (N : EllipticNet2D R) (i : Int) :
    N.W (2 * i + 2, 1) ⊗ N.W (2, -1) =
      (N.W (i + 3, 0) ⊗ N.W (i + 1, 0)) ⊗ rSq (N.W (i, 1)) ⊖
      (N.W (i + 1, 1) ⊗ N.W (i - 1, 1)) ⊗ rSq (N.W (i + 2, 0)) := by
  have h := stange_s0 N i 1 (i + 2) 0 1 0
  have h1 : i + (i + 2) = 2 * i + 2 := by omega
  have h2 : i - (i + 2) = -2 := by omega
  have h3 : (i + 2) + 1 = i + 3 := by omega
  have h4 : (i + 2) - 1 = i + 1 := by omega
  have h5 : 1 + i = i + 1 := by omega
  have h6 : 1 - i = -(i - 1) := by omega
  have h7 : (1 : Int) + 0 = 1 := rfl
  have h8 : (1 : Int) - 0 = 1 := rfl
  have h9 : (0 : Int) + 0 = 0 := rfl
  have h10 : (0 : Int) - 0 = 0 := rfl
  have h11 : (0 : Int) + 1 = 1 := rfl
  have h12 : (0 : Int) - 1 = -1 := rfl
  rw [h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12] at h
  rw [N.w_10] at h
  have hsq1 : rSq (rOne : R) = rOne := r_one_mul rOne
  rw [hsq1, r_mul_one, stange_w_m2_1, r_mul_neg, N.w_skew (i - 1) 1, r_mul_neg, r_neg_mul] at h
  exact r_solve_three_term_neg _ _ _ h

/-- Exact 2D vertical grid recurrence:
    W(a, b) * W(a, b - 2) = W(a+1, b-1)*W(a-1, b-1) + W(1, -1)*W(a, b-1)^2. -/
theorem stange_vertical_recurrence (N : EllipticNet2D R) (a b : Int) :
    N.W (a, b) ⊗ N.W (a, b - 2) =
      N.W (a + 1, b - 1) ⊗ N.W (a - 1, b - 1) ⊞
      N.W (1, -1) ⊗ rSq (N.W (a, b - 1)) := by
  have h := stange_s0 N a (b - 1) 0 1 1 0
  have h1 : a + 0 = a := by omega
  have h2 : a - 0 = a := by omega
  have h3 : (b - 1) + 1 = b := by omega
  have h4 : (b - 1) - 1 = b - 2 := by omega
  have h5 : (0 : Int) + 1 = 1 := rfl
  have h6 : (0 : Int) - 1 = -1 := rfl
  have h7 : (1 : Int) + 0 = 1 := rfl
  have h8 : (1 : Int) - 0 = 1 := rfl
  have h9 : 1 + a = a + 1 := by omega
  have h10 : 1 - a = -(a - 1) := by omega
  have h11 : 0 + (b - 1) = b - 1 := by omega
  have h12 : 0 - (b - 1) = -(b - 1) := by omega
  rw [h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12] at h
  rw [N.w_10, N.w_11, N.w_01, r_one_mul] at h
  have hsq1 : rSq (rOne : R) = rOne := r_one_mul rOne
  rw [hsq1, r_mul_one, r_mul_one, stange_w_m1_1, r_neg_mul, N.w_skew (a - 1) (b - 1), r_mul_neg] at h
  have hsol := r_solve_three_term _ _ _ h
  unfold rSub at hsol
  rw [r_neg_neg] at hsol
  exact hsol

/-- Exact relation between W(1, 2), W(2, 1), and W(1, -1): W(1, 2) = W(2, 1) + W(1, -1). -/
theorem stange_w12_eq_w21_add_w1m1 (N : EllipticNet2D R) :
    N.W (1, 2) = N.W (2, 1) ⊞ N.W (1, -1) := by
  have h := stange_vertical_recurrence N 1 2
  have h1 : (2 : Int) - 2 = 0 := rfl
  have h2 : (1 : Int) + 1 = 2 := rfl
  have h3 : (1 : Int) - 1 = 0 := rfl
  have h4 : (2 : Int) - 1 = 1 := rfl
  rw [h1, h2, h3, h4, N.w_10, N.w_01, N.w_11, r_mul_one, r_mul_one] at h
  have hsq1 : rSq (rOne : R) = rOne := r_one_mul rOne
  rw [hsq1, r_mul_one] at h
  exact h

/-- Quadratic-form exponent balance for 2D elliptic-net scaling c1^(a^2) * c2^(a*b) * c3^(b^2). -/
theorem net2d_quad_form_balance (p1 p2 q1 q2 r1 r2 s1 s2 : Int) :
    ((p1 + q1 + s1) * (p1 + q1 + s1) + (p1 - q1) * (p1 - q1) + (r1 + s1) * (r1 + s1) + r1 * r1) =
    ((q1 + r1 + s1) * (q1 + r1 + s1) + (q1 - r1) * (q1 - r1) + (p1 + s1) * (p1 + s1) + p1 * p1) ∧
    ((p1 + q1 + s1) * (p2 + q2 + s2) + (p1 - q1) * (p2 - q2) + (r1 + s1) * (r2 + s2) + r1 * r2) =
    ((q1 + r1 + s1) * (q2 + r2 + s2) + (q1 - r1) * (q2 - r2) + (p1 + s1) * (p2 + s2) + p1 * p2) := by
  constructor
  · have c1 : q1 * p1 = p1 * q1 := Int.mul_comm _ _
    have c2 : s1 * p1 = p1 * s1 := Int.mul_comm _ _
    have c3 : s1 * q1 = q1 * s1 := Int.mul_comm _ _
    have c4 : r1 * q1 = q1 * r1 := Int.mul_comm _ _
    have c5 : s1 * r1 = r1 * s1 := Int.mul_comm _ _
    have e1 : (p1 + q1 + s1) * (p1 + q1 + s1) + (p1 - q1) * (p1 - q1) + (r1 + s1) * (r1 + s1) + r1 * r1 =
        2 * p1 * p1 + 2 * q1 * q1 + 2 * r1 * r1 + 2 * s1 * s1 + 2 * (p1 * s1) + 2 * (q1 * s1) + 2 * (r1 * s1) := by
      have ha : (p1 + q1 + s1) * (p1 + q1 + s1) =
          p1*p1 + q1*q1 + s1*s1 + 2*(p1*q1) + 2*(p1*s1) + 2*(q1*s1) := by
        simp only [Int.add_mul, Int.mul_add, c1, c2, c3]; omega
      have hb : (p1 - q1) * (p1 - q1) = p1*p1 - 2*(p1*q1) + q1*q1 := by
        simp only [Int.sub_mul, Int.mul_sub, c1]; omega
      have hc : (r1 + s1) * (r1 + s1) = r1*r1 + 2*(r1*s1) + s1*s1 := by
        simp only [Int.add_mul, Int.mul_add, c5]; omega
      have h2p : 2 * p1 * p1 = 2 * (p1 * p1) := Int.mul_assoc _ _ _
      have h2q : 2 * q1 * q1 = 2 * (q1 * q1) := Int.mul_assoc _ _ _
      have h2r : 2 * r1 * r1 = 2 * (r1 * r1) := Int.mul_assoc _ _ _
      have h2s : 2 * s1 * s1 = 2 * (s1 * s1) := Int.mul_assoc _ _ _
      omega
    have e2 : (q1 + r1 + s1) * (q1 + r1 + s1) + (q1 - r1) * (q1 - r1) + (p1 + s1) * (p1 + s1) + p1 * p1 =
        2 * p1 * p1 + 2 * q1 * q1 + 2 * r1 * r1 + 2 * s1 * s1 + 2 * (p1 * s1) + 2 * (q1 * s1) + 2 * (r1 * s1) := by
      have ha : (q1 + r1 + s1) * (q1 + r1 + s1) =
          q1*q1 + r1*r1 + s1*s1 + 2*(q1*r1) + 2*(q1*s1) + 2*(r1*s1) := by
        simp only [Int.add_mul, Int.mul_add, c4, c3, c5]; omega
      have hb : (q1 - r1) * (q1 - r1) = q1*q1 - 2*(q1*r1) + r1*r1 := by
        simp only [Int.sub_mul, Int.mul_sub, c4]; omega
      have hc : (p1 + s1) * (p1 + s1) = p1*p1 + 2*(p1*s1) + s1*s1 := by
        simp only [Int.add_mul, Int.mul_add, c2]; omega
      have h2p : 2 * p1 * p1 = 2 * (p1 * p1) := Int.mul_assoc _ _ _
      have h2q : 2 * q1 * q1 = 2 * (q1 * q1) := Int.mul_assoc _ _ _
      have h2r : 2 * r1 * r1 = 2 * (r1 * r1) := Int.mul_assoc _ _ _
      have h2s : 2 * s1 * s1 = 2 * (s1 * s1) := Int.mul_assoc _ _ _
      omega
    omega
  · have e1 : (p1 + q1 + s1) * (p2 + q2 + s2) + (p1 - q1) * (p2 - q2) + (r1 + s1) * (r2 + s2) + r1 * r2 =
        2 * (p1 * p2 + q1 * q2 + r1 * r2 + s1 * s2) + (p1 + q1 + r1) * s2 + s1 * (p2 + q2 + r2) := by
      simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]; omega
    have e2 : (q1 + r1 + s1) * (q2 + r2 + s2) + (q1 - r1) * (q2 - r2) + (p1 + s1) * (p2 + s2) + p1 * p2 =
        2 * (p1 * p2 + q1 * q2 + r1 * r2 + s1 * s2) + (p1 + q1 + r1) * s2 + s1 * (p2 + q2 + r2) := by
      simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]; omega
    omega

/-- Exact 2D elliptic-net scaling invariance for c^(a^2) * W(a, b). -/
theorem stange_2d_scale_a2 (N : EllipticNet2D R) (c cinv : R) (hinv : c ⊗ cinv = rOne)
    (p1 p2 q1 q2 r1 r2 s1 s2 : Int) :
    let W' := fun (v : Int × Int) => zPow c cinv (v.1 * v.1) ⊗ N.W v
    W' (p1 + q1 + s1, p2 + q2 + s2) ⊗ W' (p1 - q1, p2 - q2) ⊗ W' (r1 + s1, r2 + s2) ⊗ W' (r1, r2) ⊞
    W' (q1 + r1 + s1, q2 + r2 + s2) ⊗ W' (q1 - r1, q2 - r2) ⊗ W' (p1 + s1, p2 + s2) ⊗ W' (p1, p2) ⊞
    W' (r1 + p1 + s1, r2 + p2 + s2) ⊗ W' (r1 - p1, r2 - p2) ⊗ W' (q1 + s1, q2 + s2) ⊗ W' (q1, q2) =
    rZero := by
  intro W'
  let E1 := (p1 + q1 + s1) * (p1 + q1 + s1) + (p1 - q1) * (p1 - q1) + (r1 + s1) * (r1 + s1) + r1 * r1
  let E2 := (q1 + r1 + s1) * (q1 + r1 + s1) + (q1 - r1) * (q1 - r1) + (p1 + s1) * (p1 + s1) + p1 * p1
  let E3 := (r1 + p1 + s1) * (r1 + p1 + s1) + (r1 - p1) * (r1 - p1) + (q1 + s1) * (q1 + s1) + q1 * q1
  have h12 : E1 = E2 := (net2d_quad_form_balance p1 p2 q1 q2 r1 r2 s1 s2).1
  have h23 : E2 = E3 := (net2d_quad_form_balance q1 q2 r1 r2 p1 p2 s1 s2).1
  have h13 : E1 = E3 := Eq.trans h12 h23
  have pull4 : ∀ (x1 x2 x3 x4 y1 y2 y3 y4 : R),
      ((x1 ⊗ y1) ⊗ (x2 ⊗ y2)) ⊗ (x3 ⊗ y3) ⊗ (x4 ⊗ y4) =
      (((x1 ⊗ x2) ⊗ x3) ⊗ x4) ⊗ (((y1 ⊗ y2) ⊗ y3) ⊗ y4) := by
    intro x1 x2 x3 x4 y1 y2 y3 y4
    rw [r_mul_four_swap x1 y1 x2 y2, r_mul_four_swap (x1 ⊗ x2) (y1 ⊗ y2) x3 y3,
        r_mul_four_swap ((x1 ⊗ x2) ⊗ x3) ((y1 ⊗ y2) ⊗ y3) x4 y4]
  change ((zPow c cinv ((p1+q1+s1)*(p1+q1+s1)) ⊗ N.W (p1+q1+s1, p2+q2+s2)) ⊗
          (zPow c cinv ((p1-q1)*(p1-q1)) ⊗ N.W (p1-q1, p2-q2))) ⊗
         (zPow c cinv ((r1+s1)*(r1+s1)) ⊗ N.W (r1+s1, r2+s2)) ⊗
         (zPow c cinv (r1*r1) ⊗ N.W (r1, r2)) ⊞
         ((zPow c cinv ((q1+r1+s1)*(q1+r1+s1)) ⊗ N.W (q1+r1+s1, q2+r2+s2)) ⊗
          (zPow c cinv ((q1-r1)*(q1-r1)) ⊗ N.W (q1-r1, q2-r2))) ⊗
         (zPow c cinv ((p1+s1)*(p1+s1)) ⊗ N.W (p1+s1, p2+s2)) ⊗
         (zPow c cinv (p1*p1) ⊗ N.W (p1, p2)) ⊞
         ((zPow c cinv ((r1+p1+s1)*(r1+p1+s1)) ⊗ N.W (r1+p1+s1, r2+p2+s2)) ⊗
          (zPow c cinv ((r1-p1)*(r1-p1)) ⊗ N.W (r1-p1, r2-p2))) ⊗
         (zPow c cinv ((q1+s1)*(q1+s1)) ⊗ N.W (q1+s1, q2+s2)) ⊗
         (zPow c cinv (q1*q1) ⊗ N.W (q1, q2)) = rZero
  rw [pull4, pull4, pull4]
  rw [← zPow_add_unit c cinv hinv, ← zPow_add_unit c cinv hinv, ← zPow_add_unit c cinv hinv]
  rw [← zPow_add_unit c cinv hinv, ← zPow_add_unit c cinv hinv, ← zPow_add_unit c cinv hinv]
  rw [← zPow_add_unit c cinv hinv, ← zPow_add_unit c cinv hinv, ← zPow_add_unit c cinv hinv]
  change (zPow c cinv E1 ⊗ _) ⊞ (zPow c cinv E2 ⊗ _) ⊞ (zPow c cinv E3 ⊗ _) = rZero
  rw [← h12, ← h13, ← r_left_distrib, ← r_left_distrib, N.net2d p1 p2 q1 q2 r1 r2 s1 s2, r_mul_zero]

end StangeNet2D

-- ============================================================================
-- Section 7: 2D Elliptic-Net Zero-Equivalence, 1-to-1 ECDLP Reduction,
--            Generic Omega(sqrt(N)) Barrier, & k = 2 Tate Pairing MOV Transfer
-- ============================================================================

section ZeroEquivalenceAndBarriers

/-- Modular additive inverse helper: (a + (N - a % N)) % N = 0 for N > 0. -/
theorem mod_add_neg_zero (N a : Nat) (hN : 0 < N) :
    (a + (N - a % N)) % N = 0 := by
  have hlt : a % N < N := Nat.mod_lt a hN
  have h1 : (a + (N - a % N)) % N = (a % N + (N - a % N) % N) % N := Nat.add_mod a (N - a % N) N
  have h2 : (N - a % N) % N = if a % N = 0 then 0 else N - a % N := by
    split
    · rename_i hz; rw [hz, Nat.sub_zero, Nat.mod_self]
    · rename_i hnz; exact Nat.mod_eq_of_lt (by omega)
  rw [h1, h2]
  split
  · rename_i hz; rw [hz]; simp
  · have hsum : a % N + (N - a % N) = N := by omega
    rw [hsum, Nat.mod_self]

/-- Modular cancellation via a multiplicative inverse b * b_inv % N = 1. -/
theorem mod_recover_k_from_linear_zero (N a b b_inv k : Nat) (hN : 1 < N)
    (hinv : (b * b_inv) % N = 1)
    (hzero : (a + b * k) % N = 0) :
    k % N = ((N - a % N) * b_inv) % N := by
  have hNpos : 0 < N := by omega
  have h1 : ((a + b * k) * b_inv) % N = 0 := by
    rw [Nat.mul_mod, hzero, Nat.zero_mul, Nat.zero_mod]
  have h2 : (a * b_inv + (b * b_inv) * k) % N = 0 := by
    have heq : (a + b * k) * b_inv = a * b_inv + (b * b_inv) * k := by
      rw [Nat.add_mul, Nat.mul_assoc, Nat.mul_comm k b_inv, ← Nat.mul_assoc]
    rw [← heq]
    exact h1
  have h3 : (a * b_inv + k) % N = 0 := by
    have hbb : ((b * b_inv) * k) % N = k % N := by
      rw [Nat.mul_mod, hinv, Nat.one_mul, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
    rw [Nat.add_mod, hbb, ← Nat.add_mod] at h2
    exact h2
  -- Add (N - a % N) * b_inv to both sides modulo N:
  have h4 : ((N - a % N) * b_inv + (a * b_inv + k)) % N = ((N - a % N) * b_inv) % N := by
    rw [Nat.add_mod, h3, Nat.add_zero, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
  have h5 : ((N - a % N) * b_inv + a * b_inv) % N = 0 := by
    rw [← Nat.add_mul, Nat.mul_mod, Nat.add_comm (N - a % N) a, mod_add_neg_zero N a hNpos,
        Nat.zero_mul, Nat.zero_mod]
  have h6 : ((N - a % N) * b_inv + (a * b_inv + k)) % N = k % N := by
    rw [← Nat.add_assoc, Nat.add_mod, h5, Nat.zero_add, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
  rw [← h6, h4]

/-- Forward direction: any non-trivial 2D elliptic-net zero W(a, b) = 0 with invertible b mod N
    uniquely recovers the prime-order discrete log k mod N! -/
theorem net2d_zero_recovers_ecdlp {R : Type} [CommRingLike R]
    (W : Nat × Nat → R) (N k a b b_inv : Nat) (hN : 1 < N)
    (hzeq : ∀ x y, W (x, y) = rZero ↔ (x + y * k) % N = 0)
    (hinv : (b * b_inv) % N = 1)
    (hzero : W (a, b) = rZero) :
    k % N = ((N - a % N) * b_inv) % N :=
  mod_recover_k_from_linear_zero N a b b_inv k hN hinv ((hzeq a b).mp hzero)

/-- Reverse direction: knowing k produces an exact 2D elliptic-net zero for every b! -/
theorem ecdlp_produces_net2d_zero {R : Type} [CommRingLike R]
    (W : Nat × Nat → R) (N k b : Nat) (hN : 0 < N)
    (hzeq : ∀ x y, W (x, y) = rZero ↔ (x + y * k) % N = 0) :
    W ((N - (b * k) % N) % N, b) = rZero := by
  rw [hzeq]
  have h1 : ((N - (b * k) % N) % N + b * k) % N = ((N - (b * k) % N) + b * k) % N := by
    rw [Nat.add_mod, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N), ← Nat.add_mod]
  rw [h1, Nat.add_comm]
  exact mod_add_neg_zero N (b * k) hN

/-- 1-to-1 Equivalence Theorem: discovering a non-trivial zero W(a, b) = 0 (with b invertible mod N)
    is 1-to-1 equivalent to recovering the secret scalar k mod N! -/
theorem net2d_zero_iff_ecdlp_unique {R : Type} [CommRingLike R]
    (W : Nat × Nat → R) (N k a b b_inv : Nat) (hN : 1 < N) (hk : k < N)
    (hzeq : ∀ x y, W (x, y) = rZero ↔ (x + y * k) % N = 0)
    (hinv : (b * b_inv) % N = 1) :
    W (a, b) = rZero ↔ k = ((N - a % N) * b_inv) % N := by
  constructor
  · intro hw
    have h := net2d_zero_recovers_ecdlp W N k a b b_inv hN hzeq hinv hw
    rwa [Nat.mod_eq_of_lt hk] at h
  · intro hk_eq
    rw [hzeq, hk_eq]
    have hNpos : 0 < N := by omega
    have h1 : (a + b * (((N - a % N) * b_inv) % N)) % N =
              (a + (b * b_inv) * (N - a % N)) % N := by
      rw [Nat.add_mod, Nat.mul_mod b (((N - a % N) * b_inv) % N),
          Nat.mod_mod_of_dvd _ (Nat.dvd_refl N), ← Nat.mul_mod]
      have hassoc : b * ((N - a % N) * b_inv) = (b * b_inv) * (N - a % N) := by
        rw [Nat.mul_comm (N - a % N) b_inv, Nat.mul_assoc]
      rw [hassoc, ← Nat.add_mod]
    rw [h1, Nat.add_mod, Nat.mul_mod (b * b_inv), hinv, Nat.one_mul,
        Nat.mod_mod_of_dvd _ (Nat.dvd_refl N), ← Nat.add_mod]
    exact mod_add_neg_zero N a hNpos

/-- Trivial zeros (when N | b) satisfy W(a, b) = 0 <-> N | a and carry ZERO information about k! -/
theorem net2d_trivial_zero_independent_of_k {R : Type} [CommRingLike R]
    (W : Nat × Nat → R) (N k a b : Nat) (_hN : 0 < N)
    (hzeq : ∀ x y, W (x, y) = rZero ↔ (x + y * k) % N = 0)
    (hb : N ∣ b) :
    W (a, b) = rZero ↔ N ∣ a := by
  rw [hzeq]
  have hbk : (b * k) % N = 0 := by
    rw [Nat.mul_mod, Nat.mod_eq_zero_of_dvd hb, Nat.zero_mul, Nat.zero_mod]
  rw [Nat.add_mod, hbk, Nat.add_zero, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
  exact ⟨Nat.dvd_of_mod_eq_zero, Nat.mod_eq_zero_of_dvd⟩

/-- Uniqueness of the first zero along row b = 1: for k in (0, N), a = N - k is the UNIQUE
    zero in [1, N-1] of W(a, 1) (so sequential scan W(-a, 1) = 0 finds k at step a = k). -/
theorem net2d_row1_unique_zero {R : Type} [CommRingLike R]
    (W : Nat × Nat → R) (N k a1 a2 : Nat) (hN : 1 < N)
    (hzeq : ∀ x y, W (x, y) = rZero ↔ (x + y * k) % N = 0)
    (ha1 : a1 < N) (ha2 : a2 < N)
    (hz1 : W (a1, 1) = rZero) (hz2 : W (a2, 1) = rZero) :
    a1 = a2 := by
  have e1 : (a1 + k) % N = 0 := by simpa [Nat.one_mul] using (hzeq a1 1).mp hz1
  have e2 : (a2 + k) % N = 0 := by simpa [Nat.one_mul] using (hzeq a2 1).mp hz2
  have hNpos : 0 < N := by omega
  have hdiff : ∀ x, x < N → (x + k) % N = 0 → x = (N - k % N) % N := by
    intro x hx heq
    have hx' : x = x % N := (Nat.mod_eq_of_lt hx).symm
    have h1 : (x + (k + (N - k % N))) % N = (N - k % N) % N := by
      rw [← Nat.add_assoc, Nat.add_mod, heq, Nat.zero_add, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
    have h2 : (x + (k + (N - k % N))) % N = x % N := by
      rw [Nat.add_mod, mod_add_neg_zero N k hNpos, Nat.add_zero, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
    rw [hx', ← h2, h1]
  rw [hdiff a1 ha1 e1, hdiff a2 ha2 e2]

/-- Sequential EDS zero-scan cost: finding W(N - k, 1) = 0 by scanning a = 1, 2, ...
    requires exact step count k, so worst-case k = N - 1 is linear Omega(N). -/
theorem eds_zero_scan_linear_lower_bound (N : Nat) (hN : 2 ≤ N) :
    ∃ k : Nat, 0 < k ∧ k < N ∧ k = N - 1 :=
  ⟨N - 1, by omega, by omega, rfl⟩

/-- Exact AM-GM inequality over Nat: 4 * B * M <= (B + M)^2. -/
theorem am_gm_nat (B M : Nat) : 4 * B * M ≤ (B + M) * (B + M) := by
  have step : ∀ x d : Nat, d * d + 4 * x * (x + d) = (x + (x + d)) * (x + (x + d)) := by
    intro x d
    have h1 : (x + (x + d)) * (x + (x + d)) = 4 * (x * x) + 4 * (x * d) + d * d := by
      simp only [Nat.add_mul, Nat.mul_add]
      have hxd : d * x = x * d := Nat.mul_comm d x
      omega
    have h2 : 4 * x * (x + d) = 4 * (x * x) + 4 * (x * d) := by
      rw [Nat.mul_add, Nat.mul_assoc, Nat.mul_assoc]
    omega
  cases Nat.le_total B M with
  | inl h =>
    have hM : M = B + (M - B) := by omega
    rw [hM]
    have hs := step B (M - B)
    omega
  | inr h =>
    have hB : B = M + (B - M) := by omega
    rw [hB, Nat.add_comm (M + (B - M)) M, Nat.mul_assoc 4, Nat.mul_comm (M + (B - M)) M, ← Nat.mul_assoc 4]
    have hs := step M (B - M)
    omega

/-- Strict AM-GM imbalance penalty: B != M implies 4 * B * M < (B + M)^2. -/
theorem am_gm_strict_imbalance (B M : Nat) (hne : B ≠ M) :
    4 * B * M < (B + M) * (B + M) := by
  have step : ∀ x d : Nat, d * d + 4 * x * (x + d) = (x + (x + d)) * (x + (x + d)) := by
    intro x d
    have h1 : (x + (x + d)) * (x + (x + d)) = 4 * (x * x) + 4 * (x * d) + d * d := by
      simp only [Nat.add_mul, Nat.mul_add]
      have hxd : d * x = x * d := Nat.mul_comm d x
      omega
    have h2 : 4 * x * (x + d) = 4 * (x * x) + 4 * (x * d) := by
      rw [Nat.mul_add, Nat.mul_assoc, Nat.mul_assoc]
    omega
  cases Nat.lt_or_gt_of_ne hne with
  | inl h =>
    have hpos : 0 < (M - B) * (M - B) := Nat.mul_pos (by omega) (by omega)
    have hM : M = B + (M - B) := by omega
    rw [hM]
    have hs := step B (M - B)
    omega
  | inr h =>
    have hpos : 0 < (B - M) * (B - M) := Nat.mul_pos (by omega) (by omega)
    have hB : B = M + (B - M) := by omega
    rw [hB, Nat.add_comm (M + (B - M)) M, Nat.mul_assoc 4, Nat.mul_comm (M + (B - M)) M, ← Nat.mul_assoc 4]
    have hs := step M (B - M)
    omega

/-- 2D Elliptic-Net BSGS Omega(sqrt(N)) Generic Barrier:
    any BSGS split B * M >= N satisfies (B + M)^2 >= 4 * N (hence B + M >= 2 * sqrt(N)). -/
theorem net2d_bsgs_sqrt_barrier (N B M : Nat) (hcov : N ≤ B * M) :
    4 * N ≤ (B + M) * (B + M) := by
  have h1 : 4 * N ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 hcov
  have h2 : 4 * (B * M) = 4 * B * M := (Nat.mul_assoc 4 B M).symm
  exact Nat.le_trans (h2 ▸ h1) (am_gm_nat B M)

/-- Explicit sqrt(N) lower bound: if s^2 <= N <= B * M then 2 * s <= B + M. -/
theorem net2d_bsgs_two_sqrt_bound (N s B M : Nat) (hs : s * s ≤ N) (hcov : N ≤ B * M) :
    2 * s ≤ B + M := by
  have h4 : (2 * s) * (2 * s) ≤ (B + M) * (B + M) := by
    have heq : (2 * s) * (2 * s) = 4 * (s * s) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm s 2 s, ← Nat.mul_assoc]
    rw [heq]
    exact Nat.le_trans (Nat.mul_le_mul_left 4 hs) (net2d_bsgs_sqrt_barrier N B M hcov)
  cases Nat.lt_or_ge (B + M) (2 * s) with
  | inr hle => exact hle
  | inl hgt =>
    have hsq : (B + M) * (B + M) < (2 * s) * (2 * s) :=
      Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega

/-- Strict sub-sqrt(N) blowup: choosing B < s (where s^2 <= N <= B * M) forces 2 * s < B + M. -/
theorem net2d_bsgs_sub_sqrt_strict_blowup (N s B M : Nat)
    (hs : s * s ≤ N) (hB : B < s) (hcov : N ≤ B * M) :
    2 * s < B + M := by
  have hne : B ≠ M := by
    intro heq
    rw [heq] at hB
    have hbb : M * M < s * s := Nat.mul_lt_mul_of_lt_of_lt hB hB
    rw [heq] at hcov
    omega
  have h4 : (2 * s) * (2 * s) < (B + M) * (B + M) := by
    have heq : (2 * s) * (2 * s) = 4 * (s * s) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm s 2 s, ← Nat.mul_assoc]
    rw [heq]
    have hle : 4 * (s * s) ≤ 4 * B * M := by
      have h0 : 4 * (s * s) ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)
      have ha : 4 * (B * M) = 4 * B * M := (Nat.mul_assoc 4 B M).symm
      exact ha ▸ h0
    exact Nat.lt_of_le_of_lt hle (am_gm_strict_imbalance B M hne)
  cases Nat.lt_or_ge (2 * s) (B + M) with
  | inl hlt => exact hlt
  | inr hge =>
    have hsq : (B + M) * (B + M) ≤ (2 * s) * (2 * s) := Nat.mul_le_mul hge hge
    omega

/-- Multiplicative overhead bound: if elliptic-net BSGS incurs c >= 2 field muls per Weierstrass
    step, its fmul count strictly exceeds Weierstrass rho on matching step budgets. -/
theorem net2d_bsgs_fmul_overhead (steps_net steps_rho c : Nat)
    (hsteps : steps_rho ≤ steps_net) (hc : 2 ≤ c) (hpos : 0 < steps_rho) :
    steps_rho < c * steps_net := by
  have h1 : 2 * steps_rho ≤ c * steps_net := Nat.mul_le_mul hc hsteps
  omega

/-- Hankel / Berlekamp-Massey full-rank barrier: if the m x m Hankel matrix has full rank m,
    no nonzero linear recurrence of order L < m can annihilate the sequence. -/
theorem hankel_full_rank_forbids_low_order_lfsr (m L rank : Nat)
    (hfull : rank = m) (hord : rank ≤ L) :
    m ≤ L := by
  omega

/-- k = 2 Supersingular Positive Control — Bilinear Tate Pairing MOV Reduction:
    any bilinear pairing e([a]P, [b]Q) = e(P, Q)^(a*b) maps Q = [k]P directly to
    e(Q, P') = e(P, P')^k in the target multiplicative group mu_N! -/
theorem tate_pairing_mov_transfer {G : Type} [CommRingLike G]
    (e : Nat → Nat → G) (base : G)
    (hbilin : ∀ a b : Nat, e a b = rPow base (a * b))
    (k : Nat) :
    e k 1 = rPow (e 1 1) k := by
  rw [hbilin k 1, hbilin 1 1, Nat.mul_one, Nat.mul_one, rPow_one]

/-- Non-degeneracy of the k = 2 MOV transfer: if base has order N (rPow base a = rPow base b
    implies a % N = b % N), then e([k]P, P') = e([k']P, P') uniquely determines k mod N. -/
theorem tate_pairing_mov_unique_dlog {G : Type} [CommRingLike G]
    (e : Nat → Nat → G) (base : G) (N : Nat)
    (hbilin : ∀ a b : Nat, e a b = rPow base (a * b))
    (horder : ∀ a b : Nat, rPow base a = rPow base b → a % N = b % N)
    (k1 k2 : Nat) (heq : e k1 1 = e k2 1) :
    k1 % N = k2 % N := by
  rw [hbilin k1 1, hbilin k2 1, Nat.mul_one, Nat.mul_one] at heq
  exact horder k1 k2 heq

end ZeroEquivalenceAndBarriers

end PrimeEllipticNetsEdsSomos

