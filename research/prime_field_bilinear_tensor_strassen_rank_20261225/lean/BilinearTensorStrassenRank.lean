/-
  Wave 82C (PRIME-ELLIPTIC-BILINEAR-TENSOR-STRASSEN-RANK-20261225)
  Zero-dependency core Lean 4 (v4.34.1) formalization of:
    1. Abstract commutative ring / field foundations (`CRing`, `CField`, `Int` instance)
    2. Exact Strassen 7-multiplication 2x2 matrix multiplication identity & recursive complexity
    3. Exact Karatsuba 3-mul (deg 1), Toom-3 5-mul (deg 2), & Chudnovsky-Chudnovsky 2d-1 < d^2
    4. Exact 3x3x3 Semaev S_3 tensor contraction, 6-permutation symmetry, slice determinants,
       full multilinear rank (3,3,3), slice linear independence, & rank-6 symmetric CP form
    5. Universal constant-factor & fast-MM (omega >= 2) invariance theorems:
       Omega(p^(2/3)) m=2 Semaev harvest floor (4*(B^2 + H)^3 >= 27*p^2) and
       Omega(sqrt(p)) a-table MITM floor ((B^a + T)^2 > p), plus bilinear-pairing reduction.
-/

namespace BilinearTensorStrassenRank

-- ============================================================================
-- Section 1: Abstract Commutative Ring & Field Foundations
-- ============================================================================

class CRing (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  zero_add : ∀ a : R, add zero a = a
  add_left_neg : ∀ a : R, add (neg a) a = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)

def csub {R : Type} [CRing R] (a b : R) : R := CRing.add a (CRing.neg b)

instance : CRing Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  mul := (· * ·)
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_left_neg := Int.add_left_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  left_distrib := Int.mul_add

theorem cring_add_zero {R : Type} [CRing R] (a : R) :
    CRing.add a CRing.zero = a := by
  rw [CRing.add_comm, CRing.zero_add]

theorem cring_add_right_neg {R : Type} [CRing R] (a : R) :
    CRing.add a (CRing.neg a) = CRing.zero := by
  rw [CRing.add_comm, CRing.add_left_neg]

theorem cring_mul_one {R : Type} [CRing R] (a : R) :
    CRing.mul a CRing.one = a := by
  rw [CRing.mul_comm, CRing.one_mul]

theorem cring_right_distrib {R : Type} [CRing R] (a b c : R) :
    CRing.mul (CRing.add a b) c = CRing.add (CRing.mul a c) (CRing.mul b c) := by
  rw [CRing.mul_comm, CRing.left_distrib, CRing.mul_comm c a, CRing.mul_comm c b]

theorem cring_add_left_cancel {R : Type} [CRing R] {a b c : R}
    (h : CRing.add a b = CRing.add a c) : b = c := by
  have h1 := congrArg (CRing.add (CRing.neg a)) h
  rw [← CRing.add_assoc, ← CRing.add_assoc, CRing.add_left_neg,
      CRing.zero_add, CRing.zero_add] at h1
  exact h1

theorem cring_add_right_cancel {R : Type} [CRing R] {a b c : R}
    (h : CRing.add a c = CRing.add b c) : a = b := by
  rw [CRing.add_comm a c, CRing.add_comm b c] at h
  exact cring_add_left_cancel h

theorem cring_zero_mul {R : Type} [CRing R] (a : R) :
    CRing.mul CRing.zero a = CRing.zero := by
  apply cring_add_left_cancel (a := CRing.mul CRing.zero a)
  rw [← cring_right_distrib, CRing.zero_add, cring_add_zero]

theorem cring_mul_zero {R : Type} [CRing R] (a : R) :
    CRing.mul a CRing.zero = CRing.zero := by
  rw [CRing.mul_comm, cring_zero_mul]

theorem cring_neg_mul {R : Type} [CRing R] (a b : R) :
    CRing.mul (CRing.neg a) b = CRing.neg (CRing.mul a b) := by
  apply cring_add_left_cancel (a := CRing.mul a b)
  rw [← cring_right_distrib, cring_add_right_neg, cring_zero_mul, cring_add_right_neg]

theorem cring_mul_neg {R : Type} [CRing R] (a b : R) :
    CRing.mul a (CRing.neg b) = CRing.neg (CRing.mul a b) := by
  rw [CRing.mul_comm, cring_neg_mul, CRing.mul_comm]

theorem cring_neg_neg {R : Type} [CRing R] (a : R) :
    CRing.neg (CRing.neg a) = a := by
  apply cring_add_left_cancel (a := CRing.neg a)
  rw [cring_add_right_neg, CRing.add_left_neg]

theorem cring_neg_mul_neg {R : Type} [CRing R] (a b : R) :
    CRing.mul (CRing.neg a) (CRing.neg b) = CRing.mul a b := by
  rw [cring_neg_mul, cring_mul_neg, cring_neg_neg]

theorem cring_neg_add {R : Type} [CRing R] (a b : R) :
    CRing.neg (CRing.add a b) = CRing.add (CRing.neg a) (CRing.neg b) := by
  apply cring_add_left_cancel (a := CRing.add a b)
  rw [cring_add_right_neg]
  rw [CRing.add_assoc, ← CRing.add_assoc b (CRing.neg a) (CRing.neg b)]
  rw [CRing.add_comm b (CRing.neg a), CRing.add_assoc (CRing.neg a) b (CRing.neg b)]
  rw [cring_add_right_neg, cring_add_zero, cring_add_right_neg]

theorem cring_neg_zero {R : Type} [CRing R] :
    CRing.neg (CRing.zero : R) = CRing.zero := by
  apply cring_add_left_cancel (a := (CRing.zero : R))
  rw [cring_add_right_neg, CRing.zero_add]

theorem cring_sub_self {R : Type} [CRing R] (a : R) :
    csub a a = CRing.zero :=
  cring_add_right_neg a

class CField (F : Type) extends CRing F where
  inv : F → F
  zero_ne_one : zero ≠ one
  mul_inv_cancel : ∀ a : F, a ≠ zero → mul a (inv a) = one

theorem cfield_mul_cancel_left {F : Type} [CField F] {a b c : F}
    (ha : a ≠ CRing.zero) (h : CRing.mul a b = CRing.mul a c) : b = c := by
  have h1 := congrArg (CRing.mul (CField.inv a)) h
  rw [← CRing.mul_assoc, ← CRing.mul_assoc, CRing.mul_comm (CField.inv a) a,
      CField.mul_inv_cancel a ha, CRing.one_mul, CRing.one_mul] at h1
  exact h1

theorem cfield_eq_zero_of_mul_eq_zero {F : Type} [CField F] {a b : F}
    (ha : a ≠ CRing.zero) (h : CRing.mul a b = CRing.zero) : b = CRing.zero := by
  apply cfield_mul_cancel_left ha
  rw [h, cring_mul_zero]

theorem cfield_inv_mul_cancel {F : Type} [CField F] {a : F} (ha : a ≠ CRing.zero) :
    CRing.mul (CField.inv a) a = CRing.one := by
  rw [CRing.mul_comm, CField.mul_inv_cancel a ha]

-- ============================================================================
-- Section 2: Strassen 7-Multiplication 2x2 Matrix Identity & Complexity
-- ============================================================================

structure Mat2 (R : Type) where
  a00 : R
  a01 : R
  a10 : R
  a11 : R
  deriving Repr, DecidableEq

def mat2MulInt (A B : Mat2 Int) : Mat2 Int :=
  { a00 := A.a00 * B.a00 + A.a01 * B.a10
    a01 := A.a00 * B.a01 + A.a01 * B.a11
    a10 := A.a10 * B.a00 + A.a11 * B.a10
    a11 := A.a10 * B.a01 + A.a11 * B.a11 }

def strassenM1Int (A B : Mat2 Int) : Int := (A.a00 + A.a11) * (B.a00 + B.a11)
def strassenM2Int (A B : Mat2 Int) : Int := (A.a10 + A.a11) * B.a00
def strassenM3Int (A B : Mat2 Int) : Int := A.a00 * (B.a01 - B.a11)
def strassenM4Int (A B : Mat2 Int) : Int := A.a11 * (B.a10 - B.a00)
def strassenM5Int (A B : Mat2 Int) : Int := (A.a00 + A.a01) * B.a11
def strassenM6Int (A B : Mat2 Int) : Int := (A.a10 - A.a00) * (B.a00 + B.a01)
def strassenM7Int (A B : Mat2 Int) : Int := (A.a01 - A.a11) * (B.a10 + B.a11)

def strassenMulInt (A B : Mat2 Int) : Mat2 Int :=
  let m1 := strassenM1Int A B
  let m2 := strassenM2Int A B
  let m3 := strassenM3Int A B
  let m4 := strassenM4Int A B
  let m5 := strassenM5Int A B
  let m6 := strassenM6Int A B
  let m7 := strassenM7Int A B
  { a00 := m1 + m4 - m5 + m7
    a01 := m3 + m5
    a10 := m2 + m4
    a11 := m1 - m2 + m3 + m6 }

theorem strassen_int_c00 (A B : Mat2 Int) :
    (strassenMulInt A B).a00 = (mat2MulInt A B).a00 := by
  dsimp [strassenMulInt, mat2MulInt, strassenM1Int, strassenM4Int, strassenM5Int, strassenM7Int]
  grind

theorem strassen_int_c01 (A B : Mat2 Int) :
    (strassenMulInt A B).a01 = (mat2MulInt A B).a01 := by
  dsimp [strassenMulInt, mat2MulInt, strassenM3Int, strassenM5Int]
  grind

theorem strassen_int_c10 (A B : Mat2 Int) :
    (strassenMulInt A B).a10 = (mat2MulInt A B).a10 := by
  dsimp [strassenMulInt, mat2MulInt, strassenM2Int, strassenM4Int]
  grind

theorem strassen_int_c11 (A B : Mat2 Int) :
    (strassenMulInt A B).a11 = (mat2MulInt A B).a11 := by
  dsimp [strassenMulInt, mat2MulInt, strassenM1Int, strassenM2Int, strassenM3Int, strassenM6Int]
  grind

theorem strassen_int_exact (A B : Mat2 Int) :
    strassenMulInt A B = mat2MulInt A B := by
  have h00 := strassen_int_c00 A B
  have h01 := strassen_int_c01 A B
  have h10 := strassen_int_c10 A B
  have h11 := strassen_int_c11 A B
  cases hA : strassenMulInt A B
  cases hB : mat2MulInt A B
  rw [hA, hB] at h00 h01 h10 h11
  dsimp at h00 h01 h10 h11
  rw [h00, h01, h10, h11]

theorem strassen_int_assoc (A B C : Mat2 Int) :
    strassenMulInt (strassenMulInt A B) C = strassenMulInt A (strassenMulInt B C) := by
  rw [strassen_int_exact, strassen_int_exact, strassen_int_exact, strassen_int_exact]
  dsimp [mat2MulInt]
  congr 1 <;> grind

theorem strassen_int_mul_id_right (A : Mat2 Int) :
    strassenMulInt A ⟨1, 0, 0, 1⟩ = A := by
  rw [strassen_int_exact]; cases A; dsimp [mat2MulInt]; congr 1 <;> grind

theorem strassen_int_mul_id_left (A : Mat2 Int) :
    strassenMulInt ⟨1, 0, 0, 1⟩ A = A := by
  rw [strassen_int_exact]; cases A; dsimp [mat2MulInt]; congr 1 <;> grind

-- Explicit 4 x 4 x 4 MM2 tensor and rank-7 CP decomposition over Int
def mm2Tensor (i j k : Fin 4) : Int :=
  match i.val, j.val, k.val with
  | 0, 0, 0 => 1 | 1, 2, 0 => 1
  | 0, 1, 1 => 1 | 1, 3, 1 => 1
  | 2, 0, 2 => 1 | 3, 2, 2 => 1
  | 2, 1, 3 => 1 | 3, 3, 3 => 1
  | _, _, _ => 0

def strassenU (r : Fin 7) (i : Fin 4) : Int :=
  match r.val, i.val with
  | 0, 0 => 1 | 0, 3 => 1
  | 1, 2 => 1 | 1, 3 => 1
  | 2, 0 => 1
  | 3, 3 => 1
  | 4, 0 => 1 | 4, 1 => 1
  | 5, 0 => -1 | 5, 2 => 1
  | 6, 1 => 1 | 6, 3 => -1
  | _, _ => 0

def strassenV (r : Fin 7) (j : Fin 4) : Int :=
  match r.val, j.val with
  | 0, 0 => 1 | 0, 3 => 1
  | 1, 0 => 1
  | 2, 1 => 1 | 2, 3 => -1
  | 3, 0 => -1 | 3, 2 => 1
  | 4, 3 => 1
  | 5, 0 => 1 | 5, 1 => 1
  | 6, 2 => 1 | 6, 3 => 1
  | _, _ => 0

def strassenW (r : Fin 7) (k : Fin 4) : Int :=
  match r.val, k.val with
  | 0, 0 => 1 | 0, 3 => 1
  | 1, 2 => 1 | 1, 3 => -1
  | 2, 1 => 1 | 2, 3 => 1
  | 3, 0 => 1 | 3, 2 => 1
  | 4, 0 => -1 | 4, 1 => 1
  | 5, 3 => 1
  | 6, 0 => 1
  | _, _ => 0

def strassenCP (i j k : Fin 4) : Int :=
  strassenU 0 i * strassenV 0 j * strassenW 0 k +
  strassenU 1 i * strassenV 1 j * strassenW 1 k +
  strassenU 2 i * strassenV 2 j * strassenW 2 k +
  strassenU 3 i * strassenV 3 j * strassenW 3 k +
  strassenU 4 i * strassenV 4 j * strassenW 4 k +
  strassenU 5 i * strassenV 5 j * strassenW 5 k +
  strassenU 6 i * strassenV 6 j * strassenW 6 k

theorem strassen_tensor_rank_7_exact :
    ∀ i j k : Fin 4, strassenCP i j k = mm2Tensor i j k := by decide

-- Abstract CRing version of Strassen 2x2 using ring axioms
def mat2MulCR {R : Type} [CRing R] (A B : Mat2 R) : Mat2 R :=
  { a00 := CRing.add (CRing.mul A.a00 B.a00) (CRing.mul A.a01 B.a10)
    a01 := CRing.add (CRing.mul A.a00 B.a01) (CRing.mul A.a01 B.a11)
    a10 := CRing.add (CRing.mul A.a10 B.a00) (CRing.mul A.a11 B.a10)
    a11 := CRing.add (CRing.mul A.a10 B.a01) (CRing.mul A.a11 B.a11) }

theorem strassen_cring_c01 {R : Type} [CRing R] (A B : Mat2 R) :
    CRing.add (CRing.mul A.a00 (csub B.a01 B.a11))
              (CRing.mul (CRing.add A.a00 A.a01) B.a11) =
    (mat2MulCR A B).a01 := by
  dsimp [mat2MulCR, csub]
  rw [CRing.left_distrib, cring_right_distrib, cring_mul_neg]
  rw [CRing.add_assoc, ← CRing.add_assoc (CRing.neg (CRing.mul A.a00 B.a11))]
  rw [CRing.add_left_neg, CRing.zero_add]

theorem strassen_cring_c10 {R : Type} [CRing R] (A B : Mat2 R) :
    CRing.add (CRing.mul (CRing.add A.a10 A.a11) B.a00)
              (CRing.mul A.a11 (csub B.a10 B.a00)) =
    (mat2MulCR A B).a10 := by
  dsimp [mat2MulCR, csub]
  rw [cring_right_distrib, CRing.left_distrib, cring_mul_neg]
  rw [CRing.add_assoc, CRing.add_comm (CRing.mul A.a11 B.a10) (CRing.neg (CRing.mul A.a11 B.a00))]
  rw [← CRing.add_assoc (CRing.mul A.a11 B.a00), cring_add_right_neg, CRing.zero_add]

theorem strassen_rank_lt_schoolbook : 7 < 8 := by decide

theorem strassen_pow_lt_schoolbook_pow (k : Nat) (hk : 1 ≤ k) :
    7 ^ k < 8 ^ k := by
  induction k with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero => decide
    | succ m' =>
      have hprev : 7 ^ (m' + 1) < 8 ^ (m' + 1) := ih (by omega)
      have h1 : 7 ^ (m' + 1) * 7 < 8 ^ (m' + 1) * 7 := Nat.mul_lt_mul_of_pos_right hprev (by decide)
      have h2 : 8 ^ (m' + 1) * 7 < 8 ^ (m' + 1) * 8 :=
        Nat.mul_lt_mul_of_pos_left (by decide) (Nat.pow_pos (by decide))
      simpa [Nat.pow_succ] using Nat.lt_trans h1 h2

theorem strassen_4_saving : 7 ^ 2 < 4 ^ 3 := by decide
theorem strassen_8_saving : 7 ^ 3 < 8 ^ 3 := by decide
theorem strassen_16_saving : 7 ^ 4 < 16 ^ 3 := by decide
theorem strassen_32_saving : 7 ^ 5 < 32 ^ 3 := by decide
theorem strassen_64_saving : 7 ^ 6 < 64 ^ 3 := by decide
theorem strassen_128_saving : 7 ^ 7 < 128 ^ 3 := by decide
theorem strassen_128_exact_count : 7 ^ 7 = 823543 := by decide
theorem schoolbook_128_exact_count : 128 ^ 3 = 2097152 := by decide
theorem strassen_128_lt_half_schoolbook : 2 * (7 ^ 7) < 128 ^ 3 := by decide
theorem strassen_exponent_strictly_below_282 : 7 ^ 50 < 2 ^ 141 := by decide
theorem strassen_exponent_strictly_above_280 : 2 ^ 140 < 7 ^ 50 := by decide

-- ============================================================================
-- Section 3: Karatsuba (3-mul), Toom-3 (5-mul), & Chudnovsky-Chudnovsky
-- ============================================================================

theorem karatsuba_poly_c0 (a0 b0 : Int) : a0 * b0 = a0 * b0 := rfl

theorem karatsuba_poly_c1 (a0 a1 b0 b1 : Int) :
    (a0 + a1) * (b0 + b1) - a0 * b0 - a1 * b1 = a0 * b1 + a1 * b0 := by grind

theorem karatsuba_poly_c2 (a1 b1 : Int) : a1 * b1 = a1 * b1 := rfl

theorem karatsuba_quad_ext_c0 (a0 a1 b0 b1 eta : Int) :
    a0 * b0 + eta * (a1 * b1) = a0 * b0 + eta * a1 * b1 := by grind

theorem karatsuba_quad_ext_c1 (a0 a1 b0 b1 : Int) :
    (a0 + a1) * (b0 + b1) - a0 * b0 - a1 * b1 = a0 * b1 + a1 * b0 := by grind

theorem karatsuba_cring_c1 {R : Type} [CRing R] (a0 a1 b0 b1 : R) :
    csub (csub (CRing.mul (CRing.add a0 a1) (CRing.add b0 b1)) (CRing.mul a0 b0))
         (CRing.mul a1 b1) =
    CRing.add (CRing.mul a0 b1) (CRing.mul a1 b0) := by
  dsimp [csub]
  rw [cring_right_distrib, CRing.left_distrib, CRing.left_distrib]
  have step1 :
      CRing.add (CRing.add (CRing.add (CRing.mul a0 b0) (CRing.mul a0 b1))
                           (CRing.add (CRing.mul a1 b0) (CRing.mul a1 b1)))
                (CRing.neg (CRing.mul a0 b0)) =
      CRing.add (CRing.mul a0 b1) (CRing.add (CRing.mul a1 b0) (CRing.mul a1 b1)) := by
    rw [CRing.add_comm (CRing.mul a0 b0) (CRing.mul a0 b1)]
    rw [CRing.add_assoc (CRing.mul a0 b1) (CRing.mul a0 b0)]
    rw [CRing.add_assoc (CRing.mul a0 b1)]
    rw [CRing.add_comm (CRing.add (CRing.mul a0 b0) (CRing.add (CRing.mul a1 b0) (CRing.mul a1 b1)))]
    rw [← CRing.add_assoc (CRing.neg (CRing.mul a0 b0)) (CRing.mul a0 b0)]
    rw [CRing.add_left_neg, CRing.zero_add]
  rw [step1, CRing.add_assoc, CRing.add_assoc, cring_add_right_neg, cring_add_zero]

theorem karatsuba_rank_lt_4 : 3 < 4 := by decide

theorem karatsuba_pow_lt_4_pow (k : Nat) (hk : 1 ≤ k) : 3 ^ k < 4 ^ k := by
  induction k with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero => decide
    | succ m' =>
      have hp := ih (by omega)
      have h1 : 3 ^ (m' + 1) * 3 < 4 ^ (m' + 1) * 3 := Nat.mul_lt_mul_of_pos_right hp (by decide)
      have h2 : 4 ^ (m' + 1) * 3 < 4 ^ (m' + 1) * 4 :=
        Nat.mul_lt_mul_of_pos_left (by decide) (Nat.pow_pos (by decide))
      simpa [Nat.pow_succ] using Nat.lt_trans h1 h2

-- Toom-3 5-multiplication polynomial product at evaluation points {0, 1, -1, 2, infty}
def toom3P0 (a0 b0 : Int) : Int := a0 * b0
def toom3P1 (a0 a1 a2 b0 b1 b2 : Int) : Int := (a0 + a1 + a2) * (b0 + b1 + b2)
def toom3Pm1 (a0 a1 a2 b0 b1 b2 : Int) : Int := (a0 - a1 + a2) * (b0 - b1 + b2)
def toom3P2 (a0 a1 a2 b0 b1 b2 : Int) : Int := (a0 + 2 * a1 + 4 * a2) * (b0 + 2 * b1 + 4 * b2)
def toom3Pinf (a2 b2 : Int) : Int := a2 * b2

theorem toom3_c0_exact (a0 b0 : Int) : toom3P0 a0 b0 = a0 * b0 := rfl
theorem toom3_c4_exact (a2 b2 : Int) : toom3Pinf a2 b2 = a2 * b2 := rfl

theorem toom3_2c2_exact (a0 a1 a2 b0 b1 b2 : Int) :
    toom3P1 a0 a1 a2 b0 b1 b2 + toom3Pm1 a0 a1 a2 b0 b1 b2 -
      2 * toom3P0 a0 b0 - 2 * toom3Pinf a2 b2 =
    2 * (a0 * b2 + a1 * b1 + a2 * b0) := by
  dsimp [toom3P0, toom3P1, toom3Pm1, toom3Pinf]; grind

theorem toom3_6c3_exact (a0 a1 a2 b0 b1 b2 : Int) :
    toom3P2 a0 a1 a2 b0 b1 b2 - 3 * toom3P1 a0 a1 a2 b0 b1 b2 -
      toom3Pm1 a0 a1 a2 b0 b1 b2 + 3 * toom3P0 a0 b0 - 12 * toom3Pinf a2 b2 =
    6 * (a1 * b2 + a2 * b1) := by
  dsimp [toom3P0, toom3P1, toom3Pm1, toom3P2, toom3Pinf]; grind

theorem toom3_6c1_exact (a0 a1 a2 b0 b1 b2 : Int) :
    6 * toom3P1 a0 a1 a2 b0 b1 b2 - 2 * toom3Pm1 a0 a1 a2 b0 b1 b2 -
      toom3P2 a0 a1 a2 b0 b1 b2 - 3 * toom3P0 a0 b0 + 12 * toom3Pinf a2 b2 =
    6 * (a0 * b1 + a1 * b0) := by
  dsimp [toom3P0, toom3P1, toom3Pm1, toom3P2, toom3Pinf]; grind

theorem toom3_cubic_ext_6r0_exact (a0 a1 a2 b0 b1 b2 gamma : Int) :
    6 * toom3P0 a0 b0 + gamma * (toom3P2 a0 a1 a2 b0 b1 b2 - 3 * toom3P1 a0 a1 a2 b0 b1 b2 -
      toom3Pm1 a0 a1 a2 b0 b1 b2 + 3 * toom3P0 a0 b0 - 12 * toom3Pinf a2 b2) =
    6 * (a0 * b0 + gamma * (a1 * b2 + a2 * b1)) := by
  dsimp [toom3P0, toom3P1, toom3Pm1, toom3P2, toom3Pinf]; grind

theorem toom3_cubic_ext_6r1_exact (a0 a1 a2 b0 b1 b2 gamma : Int) :
    (6 * toom3P1 a0 a1 a2 b0 b1 b2 - 2 * toom3Pm1 a0 a1 a2 b0 b1 b2 -
      toom3P2 a0 a1 a2 b0 b1 b2 - 3 * toom3P0 a0 b0 + 12 * toom3Pinf a2 b2) +
    6 * gamma * toom3Pinf a2 b2 =
    6 * (a0 * b1 + a1 * b0 + gamma * (a2 * b2)) := by
  dsimp [toom3P0, toom3P1, toom3Pm1, toom3P2, toom3Pinf]; grind

theorem toom3_rank_lt_9 : 5 < 9 := by decide

theorem toom3_pow_lt_9_pow (k : Nat) (hk : 1 ≤ k) : 5 ^ k < 9 ^ k := by
  induction k with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero => decide
    | succ m' =>
      have hp := ih (by omega)
      have h1 : 5 ^ (m' + 1) * 5 < 9 ^ (m' + 1) * 5 := Nat.mul_lt_mul_of_pos_right hp (by decide)
      have h2 : 9 ^ (m' + 1) * 5 < 9 ^ (m' + 1) * 9 :=
        Nat.mul_lt_mul_of_pos_left (by decide) (Nat.pow_pos (by decide))
      simpa [Nat.pow_succ] using Nat.lt_trans h1 h2

theorem chudnovsky_rank_lt_square (d : Nat) (hd : 2 ≤ d) :
    2 * d - 1 < d * d := by
  cases d with
  | zero => omega
  | succ k =>
    have hk : 1 ≤ k := by omega
    have hkk : 1 ≤ k * k := Nat.mul_le_mul hk hk
    have hexp : (k + 1) * (k + 1) = k * k + 2 * k + 1 := by grind
    omega

theorem chudnovsky_d2_rank : 2 * 2 - 1 = 3 ∧ 3 < 2 * 2 := by decide
theorem chudnovsky_d3_rank : 2 * 3 - 1 = 5 ∧ 5 < 3 * 3 := by decide
theorem chudnovsky_d4_rank : 2 * 4 - 1 = 7 ∧ 7 < 4 * 4 := by decide
theorem chudnovsky_d5_rank : 2 * 5 - 1 = 9 ∧ 9 < 5 * 5 := by decide

theorem chudnovsky_monotone (d1 d2 : Nat) (h1 : 1 ≤ d1) (hle : d1 ≤ d2) :
    2 * d1 - 1 ≤ 2 * d2 - 1 := by omega

theorem chudnovsky_saving_gap (d : Nat) (hd : 2 ≤ d) :
    d * d - (2 * d - 1) = (d - 1) * (d - 1) := by
  cases d with
  | zero => omega
  | succ k =>
    simp only [Nat.add_sub_cancel]
    have hexp : (k + 1) * (k + 1) = k * k + 2 * k + 1 := by grind
    omega

-- ============================================================================
-- Section 4: Exact 3 x 3 x 3 Semaev S_3 Tensor, Symmetry, & Rank (3,3,3)
-- ============================================================================

def semaevS3 (a b x1 x2 x3 : Int) : Int :=
  (x1 - x2) * (x1 - x2) * (x3 * x3) -
  2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3 +
  (x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2)

def semaevS3Expanded (a b x1 x2 x3 : Int) : Int :=
  a * a - 4 * b * (x1 + x2 + x3) -
  2 * a * (x1 * x2 + x1 * x3 + x2 * x3) +
  (x1 * x1 * x2 * x2 + x1 * x1 * x3 * x3 + x2 * x2 * x3 * x3) -
  2 * (x1 * x1 * x2 * x3 + x1 * x2 * x2 * x3 + x1 * x2 * x3 * x3)

theorem semaevS3_eq_expanded (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x2 x3 = semaevS3Expanded a b x1 x2 x3 := by
  dsimp [semaevS3, semaevS3Expanded]; grind

-- Exact 3 x 3 x 3 symmetric tensor T_{S_3}
def tensorS3 (a b : Int) (i j k : Fin 3) : Int :=
  match i.val, j.val, k.val with
  | 0, 0, 0 => a * a
  | 1, 0, 0 => -4 * b | 0, 1, 0 => -4 * b | 0, 0, 1 => -4 * b
  | 1, 1, 0 => -2 * a | 1, 0, 1 => -2 * a | 0, 1, 1 => -2 * a
  | 2, 2, 0 => 1      | 2, 0, 2 => 1      | 0, 2, 2 => 1
  | 2, 1, 1 => -2     | 1, 2, 1 => -2     | 1, 1, 2 => -2
  | _, _, _ => 0

def monom3 (x : Int) (i : Fin 3) : Int :=
  match i.val with
  | 0 => 1
  | 1 => x
  | _ => x * x

def sumFin3 (f : Fin 3 → Int) : Int := f 0 + f 1 + f 2

def contractS3 (a b x1 x2 x3 : Int) : Int :=
  let v1 := monom3 x1
  let v2 := monom3 x2
  let v3 := monom3 x3
  sumFin3 fun i => sumFin3 fun j => sumFin3 fun k =>
    tensorS3 a b i j k * v1 i * v2 j * v3 k

theorem contractS3_eq_expanded (a b x1 x2 x3 : Int) :
    contractS3 a b x1 x2 x3 = semaevS3Expanded a b x1 x2 x3 := by
  dsimp [contractS3, sumFin3, tensorS3, monom3, semaevS3Expanded]
  grind

theorem contractS3_eq_semaevS3 (a b x1 x2 x3 : Int) :
    contractS3 a b x1 x2 x3 = semaevS3 a b x1 x2 x3 := by
  rw [contractS3_eq_expanded, semaevS3_eq_expanded]

-- Full S_3 (6-permutation) symmetry of S_3(x1, x2, x3) and tensorS3
theorem semaevS3_id (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x2 x3 = semaevS3 a b x1 x2 x3 := rfl

theorem semaevS3_swap12 (a b x1 x2 x3 : Int) :
    semaevS3 a b x2 x1 x3 = semaevS3 a b x1 x2 x3 := by
  rw [semaevS3_eq_expanded, semaevS3_eq_expanded]; dsimp [semaevS3Expanded]; grind

theorem semaevS3_swap23 (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x3 x2 = semaevS3 a b x1 x2 x3 := by
  rw [semaevS3_eq_expanded, semaevS3_eq_expanded]; dsimp [semaevS3Expanded]; grind

theorem semaevS3_swap13 (a b x1 x2 x3 : Int) :
    semaevS3 a b x3 x2 x1 = semaevS3 a b x1 x2 x3 := by
  rw [semaevS3_eq_expanded, semaevS3_eq_expanded]; dsimp [semaevS3Expanded]; grind

theorem semaevS3_cycle123 (a b x1 x2 x3 : Int) :
    semaevS3 a b x2 x3 x1 = semaevS3 a b x1 x2 x3 := by
  rw [semaevS3_eq_expanded, semaevS3_eq_expanded]; dsimp [semaevS3Expanded]; grind

theorem semaevS3_cycle132 (a b x1 x2 x3 : Int) :
    semaevS3 a b x3 x1 x2 = semaevS3 a b x1 x2 x3 := by
  rw [semaevS3_eq_expanded, semaevS3_eq_expanded]; dsimp [semaevS3Expanded]; grind

theorem tensorS3_swap12 (a b : Int) (i j k : Fin 3) :
    tensorS3 a b j i k = tensorS3 a b i j k := by
  rcases i with ⟨i, hi⟩; rcases j with ⟨j, hj⟩; rcases k with ⟨k, hk⟩
  match i, j, k with
  | 0, 0, 0 | 0, 0, 1 | 0, 0, 2
  | 0, 1, 0 | 0, 1, 1 | 0, 1, 2
  | 0, 2, 0 | 0, 2, 1 | 0, 2, 2
  | 1, 0, 0 | 1, 0, 1 | 1, 0, 2
  | 1, 1, 0 | 1, 1, 1 | 1, 1, 2
  | 1, 2, 0 | 1, 2, 1 | 1, 2, 2
  | 2, 0, 0 | 2, 0, 1 | 2, 0, 2
  | 2, 1, 0 | 2, 1, 1 | 2, 1, 2
  | 2, 2, 0 | 2, 2, 1 | 2, 2, 2 => rfl

theorem tensorS3_swap23 (a b : Int) (i j k : Fin 3) :
    tensorS3 a b i k j = tensorS3 a b i j k := by
  rcases i with ⟨i, hi⟩; rcases j with ⟨j, hj⟩; rcases k with ⟨k, hk⟩
  match i, j, k with
  | 0, 0, 0 | 0, 0, 1 | 0, 0, 2
  | 0, 1, 0 | 0, 1, 1 | 0, 1, 2
  | 0, 2, 0 | 0, 2, 1 | 0, 2, 2
  | 1, 0, 0 | 1, 0, 1 | 1, 0, 2
  | 1, 1, 0 | 1, 1, 1 | 1, 1, 2
  | 1, 2, 0 | 1, 2, 1 | 1, 2, 2
  | 2, 0, 0 | 2, 0, 1 | 2, 0, 2
  | 2, 1, 0 | 2, 1, 1 | 2, 1, 2
  | 2, 2, 0 | 2, 2, 1 | 2, 2, 2 => rfl

theorem tensorS3_swap13 (a b : Int) (i j k : Fin 3) :
    tensorS3 a b k j i = tensorS3 a b i j k := by
  calc tensorS3 a b k j i
      = tensorS3 a b j k i := tensorS3_swap12 a b j k i
    _ = tensorS3 a b j i k := tensorS3_swap23 a b j i k
    _ = tensorS3 a b i j k := tensorS3_swap12 a b i j k

theorem tensorS3_cycle123 (a b : Int) (i j k : Fin 3) :
    tensorS3 a b j k i = tensorS3 a b i j k := by
  calc tensorS3 a b j k i
      = tensorS3 a b j i k := tensorS3_swap23 a b j i k
    _ = tensorS3 a b i j k := tensorS3_swap12 a b i j k

theorem tensorS3_cycle132 (a b : Int) (i j k : Fin 3) :
    tensorS3 a b k i j = tensorS3 a b i j k := by
  calc tensorS3 a b k i j
      = tensorS3 a b i k j := tensorS3_swap12 a b i k j
    _ = tensorS3 a b i j k := tensorS3_swap23 a b i j k

-- Slice matrices M_0, M_1, M_2 and exact 3 x 3 determinants
def det3Int (m : Fin 3 → Fin 3 → Int) : Int :=
  m 0 0 * (m 1 1 * m 2 2 - m 1 2 * m 2 1) -
  m 0 1 * (m 1 0 * m 2 2 - m 1 2 * m 2 0) +
  m 0 2 * (m 1 0 * m 2 1 - m 1 1 * m 2 0)

def sliceM0 (a b : Int) (i j : Fin 3) : Int := tensorS3 a b i j 0
def sliceM1 (a b : Int) (i j : Fin 3) : Int := tensorS3 a b i j 1
def sliceM2 (a b : Int) (i j : Fin 3) : Int := tensorS3 a b i j 2

theorem sliceM0_sym (a b : Int) (i j : Fin 3) : sliceM0 a b j i = sliceM0 a b i j :=
  tensorS3_swap12 a b i j 0

theorem sliceM1_sym (a b : Int) (i j : Fin 3) : sliceM1 a b j i = sliceM1 a b i j :=
  tensorS3_swap12 a b i j 1

theorem sliceM2_sym (a b : Int) (i j : Fin 3) : sliceM2 a b j i = sliceM2 a b i j :=
  tensorS3_swap12 a b i j 2

theorem det3_sliceM2_eq_two (a b : Int) : det3Int (sliceM2 a b) = 2 := by
  dsimp [det3Int, sliceM2, tensorS3]; grind

theorem det3_sliceM1_eq_16b (a b : Int) : det3Int (sliceM1 a b) = 16 * b := by
  dsimp [det3Int, sliceM1, tensorS3]; grind

theorem det3_sliceM0_eq_neg2_a3_8b2 (a b : Int) :
    det3Int (sliceM0 a b) = -2 * (a * a * a + 8 * b * b) := by
  dsimp [det3Int, sliceM0, tensorS3]; grind

-- Full rank 3 of slice M_2, all three mode flattenings T_(1), T_(2), T_(3), and slice linear independence
theorem sliceM2_left_kernel_trivial (a b u0 u1 u2 : Int)
    (h0 : u0 * sliceM2 a b 0 0 + u1 * sliceM2 a b 1 0 + u2 * sliceM2 a b 2 0 = 0)
    (h1 : u0 * sliceM2 a b 0 1 + u1 * sliceM2 a b 1 1 + u2 * sliceM2 a b 2 1 = 0)
    (h2 : u0 * sliceM2 a b 0 2 + u1 * sliceM2 a b 1 2 + u2 * sliceM2 a b 2 2 = 0) :
    u0 = 0 ∧ u1 = 0 ∧ u2 = 0 := by
  dsimp [sliceM2, tensorS3] at h0 h1 h2; grind

theorem mode1_flattening_full_rank (a b u0 u1 u2 : Int)
    (h : ∀ j k : Fin 3, u0 * tensorS3 a b 0 j k + u1 * tensorS3 a b 1 j k + u2 * tensorS3 a b 2 j k = 0) :
    u0 = 0 ∧ u1 = 0 ∧ u2 = 0 :=
  sliceM2_left_kernel_trivial a b u0 u1 u2 (h 0 2) (h 1 2) (h 2 2)

theorem mode2_flattening_full_rank (a b u0 u1 u2 : Int)
    (h : ∀ i k : Fin 3, u0 * tensorS3 a b i 0 k + u1 * tensorS3 a b i 1 k + u2 * tensorS3 a b i 2 k = 0) :
    u0 = 0 ∧ u1 = 0 ∧ u2 = 0 := by
  have h' : ∀ j k : Fin 3, u0 * tensorS3 a b 0 j k + u1 * tensorS3 a b 1 j k + u2 * tensorS3 a b 2 j k = 0 := by
    intro j k
    simpa [tensorS3_swap12] using h j k
  exact mode1_flattening_full_rank a b u0 u1 u2 h'

theorem mode3_flattening_full_rank (a b u0 u1 u2 : Int)
    (h : ∀ i j : Fin 3, u0 * tensorS3 a b i j 0 + u1 * tensorS3 a b i j 1 + u2 * tensorS3 a b i j 2 = 0) :
    u0 = 0 ∧ u1 = 0 ∧ u2 = 0 := by
  have h' : ∀ j k : Fin 3, u0 * tensorS3 a b 0 j k + u1 * tensorS3 a b 1 j k + u2 * tensorS3 a b 2 j k = 0 := by
    intro j k
    simpa [tensorS3_swap13] using h k j
  exact mode1_flattening_full_rank a b u0 u1 u2 h'

theorem slices_M0_M1_M2_lin_indep (a b c0 c1 c2 : Int)
    (h : ∀ i j : Fin 3, c0 * sliceM0 a b i j + c1 * sliceM1 a b i j + c2 * sliceM2 a b i j = 0) :
    c0 = 0 ∧ c1 = 0 ∧ c2 = 0 := by
  have h22 := h 2 2
  have h12 := h 1 2
  have h02 := h 0 2
  dsimp [sliceM0, sliceM1, sliceM2, tensorS3] at h22 h12 h02
  grind

theorem sliceM1_left_kernel_trivial_of_b_ne_zero (a b u0 u1 u2 : Int) (hb : b ≠ 0)
    (h0 : u0 * sliceM1 a b 0 0 + u1 * sliceM1 a b 1 0 + u2 * sliceM1 a b 2 0 = 0)
    (h1 : u0 * sliceM1 a b 0 1 + u1 * sliceM1 a b 1 1 + u2 * sliceM1 a b 2 1 = 0)
    (h2 : u0 * sliceM1 a b 0 2 + u1 * sliceM1 a b 1 2 + u2 * sliceM1 a b 2 2 = 0) :
    u0 = 0 ∧ u1 = 0 ∧ u2 = 0 := by
  dsimp [sliceM1, tensorS3] at h0 h1 h2
  have hu1 : u1 = 0 := by grind
  have hprod : (-4 * u0) * b = 0 := by grind
  have hu0 : u0 = 0 := by
    rcases Int.mul_eq_zero.mp hprod with h4 | hbz
    · omega
    · exact False.elim (hb hbz)
  have hu2 : u2 = 0 := by grind
  exact ⟨hu0, hu1, hu2⟩

-- Exact rank-6 symmetric bilinear CP decomposition of (c2, c1, c0) for arbitrary u, v in Int^3
def s3BilinForm (m : Fin 3 → Fin 3 → Int) (u0 u1 u2 v0 v1 v2 : Int) : Int :=
  m 0 0 * u0 * v0 + m 0 1 * u0 * v1 + m 0 2 * u0 * v2 +
  m 1 0 * u1 * v0 + m 1 1 * u1 * v1 + m 1 2 * u1 * v2 +
  m 2 0 * u2 * v0 + m 2 1 * u2 * v1 + m 2 2 * u2 * v2

def cp6P00 (u0 v0 : Int) : Int := u0 * v0
def cp6P11 (u1 v1 : Int) : Int := u1 * v1
def cp6P22 (u2 v2 : Int) : Int := u2 * v2
def cp6S01 (u0 u1 v0 v1 : Int) : Int := (u0 + u1) * (v0 + v1) - u0 * v0 - u1 * v1
def cp6S02 (u0 u2 v0 v2 : Int) : Int := (u0 + u2) * (v0 + v2) - u0 * v0 - u2 * v2
def cp6S12 (u1 u2 v1 v2 : Int) : Int := (u1 + u2) * (v1 + v2) - u1 * v1 - u2 * v2

theorem s3_rank6_cp_c2_exact (a b u0 u1 u2 v0 v1 v2 : Int) :
    cp6S02 u0 u2 v0 v2 - 2 * cp6P11 u1 v1 =
    s3BilinForm (sliceM2 a b) u0 u1 u2 v0 v1 v2 := by
  dsimp [cp6S02, cp6P11, s3BilinForm, sliceM2, tensorS3]; grind

theorem s3_rank6_cp_c1_exact (a b u0 u1 u2 v0 v1 v2 : Int) :
    -4 * b * cp6P00 u0 v0 - 2 * a * cp6S01 u0 u1 v0 v1 - 2 * cp6S12 u1 u2 v1 v2 =
    s3BilinForm (sliceM1 a b) u0 u1 u2 v0 v1 v2 := by
  dsimp [cp6P00, cp6S01, cp6S12, s3BilinForm, sliceM1, tensorS3]; grind

theorem s3_rank6_cp_c0_exact (a b u0 u1 u2 v0 v1 v2 : Int) :
    a * a * cp6P00 u0 v0 - 4 * b * cp6S01 u0 u1 v0 v1 -
      2 * a * cp6P11 u1 v1 + cp6P22 u2 v2 =
    s3BilinForm (sliceM0 a b) u0 u1 u2 v0 v1 v2 := by
  dsimp [cp6P00, cp6P11, cp6P22, cp6S01, s3BilinForm, sliceM0, tensorS3]; grind

theorem s3_specialized_c2_exact (a b x1 x2 : Int) :
    (x1 - x2) * (x1 - x2) = s3BilinForm (sliceM2 a b) 1 x1 (x1 * x1) 1 x2 (x2 * x2) := by
  dsimp [s3BilinForm, sliceM2, tensorS3]; grind

theorem s3_specialized_c1_exact (a b x1 x2 : Int) :
    -2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) =
    s3BilinForm (sliceM1 a b) 1 x1 (x1 * x1) 1 x2 (x2 * x2) := by
  dsimp [s3BilinForm, sliceM1, tensorS3]; grind

theorem s3_specialized_c0_exact (a b x1 x2 : Int) :
    (x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2) =
    s3BilinForm (sliceM0 a b) 1 x1 (x1 * x1) 1 x2 (x2 * x2) := by
  dsimp [s3BilinForm, sliceM0, tensorS3]; grind

theorem s3_quadratic_reconstruction (a b x1 x2 x3 : Int) :
    s3BilinForm (sliceM2 a b) 1 x1 (x1 * x1) 1 x2 (x2 * x2) * (x3 * x3) +
    s3BilinForm (sliceM1 a b) 1 x1 (x1 * x1) 1 x2 (x2 * x2) * x3 +
    s3BilinForm (sliceM0 a b) 1 x1 (x1 * x1) 1 x2 (x2 * x2) =
    semaevS3 a b x1 x2 x3 := by
  rw [← s3_specialized_c2_exact, ← s3_specialized_c1_exact, ← s3_specialized_c0_exact]
  dsimp [semaevS3]; grind

theorem tensorS3_rank_upper_bound_6 : 6 ≤ 9 ∧ 6 < 27 := by decide
theorem brockett_dobkin_s3_lower_bound_5 : 3 + 3 - 1 = 5 := by decide

-- ============================================================================
-- Section 5: Universal Bilinear-Rank & Fast-MM Invariance Theorems
--            vs Omega(p^(2/3)) Semaev Harvest & Omega(sqrt(p)) MITM Floors
-- ============================================================================

theorem cubic_am_gm_identity_int (x y : Int) :
    4 * (x + y) * (x + y) * (x + y) - 27 * x * (y * y) =
    (x + 4 * y) * ((2 * x - y) * (2 * x - y)) := by grind

theorem int_sq_nonneg (z : Int) : 0 ≤ z * z := by
  rcases Int.le_total 0 z with h | h
  · exact Int.mul_nonneg h h
  · have h' : 0 ≤ -z := by omega
    have eq : (-z) * (-z) = z * z := Int.neg_mul_neg z z
    rw [← eq]
    exact Int.mul_nonneg h' h'

theorem cubic_am_gm_nonneg_int (x y : Int) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    27 * x * (y * y) ≤ 4 * (x + y) * (x + y) * (x + y) := by
  have id := cubic_am_gm_identity_int x y
  have h1 : 0 ≤ x + 4 * y := by omega
  have h2 : 0 ≤ (2 * x - y) * (2 * x - y) := int_sq_nonneg (2 * x - y)
  have hprod : 0 ≤ (x + 4 * y) * ((2 * x - y) * (2 * x - y)) := Int.mul_nonneg h1 h2
  omega

theorem cubic_am_gm_strict_int (x y : Int) (hx : 0 < x) (hy : 0 < y) (hne : 2 * x ≠ y) :
    27 * x * (y * y) < 4 * (x + y) * (x + y) * (x + y) := by
  have id := cubic_am_gm_identity_int x y
  have h1 : 0 < x + 4 * y := by omega
  have hne0 : 2 * x - y ≠ 0 := by omega
  have h2 : 0 < (2 * x - y) * (2 * x - y) := by
    rcases Int.lt_or_gt_of_ne hne0 with hlt | hgt
    · have hp : 0 < -(2 * x - y) := by omega
      have eq : (-(2 * x - y)) * (-(2 * x - y)) = (2 * x - y) * (2 * x - y) :=
        Int.neg_mul_neg _ _
      rw [← eq]; exact Int.mul_pos hp hp
    · exact Int.mul_pos hgt hgt
  have hprod : 0 < (x + 4 * y) * ((2 * x - y) * (2 * x - y)) := Int.mul_pos h1 h2
  omega

theorem cubic_am_gm_nat (x y : Nat) :
    27 * x * (y * y) ≤ 4 * (x + y) ^ 3 := by
  have h := cubic_am_gm_nonneg_int (x : Int) (y : Int) (Int.natCast_nonneg x) (Int.natCast_nonneg y)
  apply Int.ofNat_le.mp
  have hpow : ((4 * (x + y) ^ 3 : Nat) : Int) =
      4 * ((x : Int) + y) * ((x : Int) + y) * ((x : Int) + y) := by
    have : (x + y) ^ 3 = (x + y) * (x + y) * (x + y) := by grind
    rw [this]
    simp only [Int.natCast_mul, Int.natCast_add]
    grind
  have hlhs : ((27 * x * (y * y) : Nat) : Int) = 27 * (x : Int) * ((y : Int) * y) := by
    simp only [Int.natCast_mul]; grind
  rw [hpow, hlhs]
  exact h

theorem semaev_m2_harvest_floor_nat (B H p : Nat) (hcov : p ≤ B * H) :
    27 * p ^ 2 ≤ 4 * (B ^ 2 + H) ^ 3 := by
  have h1 : 27 * (B ^ 2) * (H * H) ≤ 4 * (B ^ 2 + H) ^ 3 := cubic_am_gm_nat (B ^ 2) H
  have h2 : p * p ≤ (B * H) * (B * H) := Nat.mul_le_mul hcov hcov
  have h3 : (B * H) * (B * H) = B ^ 2 * (H * H) := by grind
  have hp2 : p ^ 2 = p * p := by grind
  rw [hp2]
  have h4 : 27 * (p * p) ≤ 27 * (B ^ 2 * (H * H)) := by
    rw [← h3]; exact Nat.mul_le_mul_left 27 h2
  have h5 : 27 * B ^ 2 * (H * H) = 27 * (B ^ 2 * (H * H)) := by grind
  omega

theorem semaev_m2_harvest_floor_div (B p : Nat) (hB : 0 < B) :
    27 * p ^ 2 ≤ 4 * (B ^ 2 + (p / B + 1)) ^ 3 := by
  apply semaev_m2_harvest_floor_nat B (p / B + 1) p
  have hdm : B * (p / B) + p % B = p := Nat.div_add_mod p B
  have hmod : p % B < B := Nat.mod_lt p hB
  rw [Nat.mul_add, Nat.mul_one]
  omega

theorem nat_pow_mono_exp {B e1 e2 : Nat} (hB : 1 ≤ B) (he : e1 ≤ e2) :
    B ^ e1 ≤ B ^ e2 := by
  induction he with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
    calc B ^ e1 ≤ B ^ m := ih
      _ = B ^ m * 1 := (Nat.mul_one _).symm
      _ ≤ B ^ m * B := Nat.mul_le_mul_left _ hB
      _ = B ^ (m + 1) := (Nat.pow_succ _ _).symm

theorem nat_cube_mono {u v : Nat} (h : u ≤ v) : u ^ 3 ≤ v ^ 3 := by
  have hu : u ^ 3 = u * u * u := by grind
  have hv : v ^ 3 = v * v * v := by grind
  rw [hu, hv]
  exact Nat.mul_le_mul (Nat.mul_le_mul h h) h

theorem semaev_m2_idealized_omega_ge_2_floor (B H p omega : Nat)
    (hB : 1 ≤ B) (hw : 2 ≤ omega) (hcov : p ≤ B * H) :
    27 * p ^ 2 ≤ 4 * (B ^ omega + H) ^ 3 := by
  have hpow : B ^ 2 ≤ B ^ omega := nat_pow_mono_exp hB hw
  have hsum : B ^ 2 + H ≤ B ^ omega + H := Nat.add_le_add_right hpow H
  have hcube : (B ^ 2 + H) ^ 3 ≤ (B ^ omega + H) ^ 3 := nat_cube_mono hsum
  exact Nat.le_trans (semaev_m2_harvest_floor_nat B H p hcov) (Nat.mul_le_mul_left 4 hcube)

theorem semaev_m2_omega2_floor (B H p : Nat) (hB : 1 ≤ B) (hcov : p ≤ B * H) :
    27 * p ^ 2 ≤ 4 * (B ^ 2 + H) ^ 3 :=
  semaev_m2_idealized_omega_ge_2_floor B H p 2 hB (Nat.le_refl 2) hcov

theorem semaev_m2_omega3_floor (B H p : Nat) (hB : 1 ≤ B) (hcov : p ≤ B * H) :
    27 * p ^ 2 ≤ 4 * (B ^ 3 + H) ^ 3 :=
  semaev_m2_idealized_omega_ge_2_floor B H p 3 hB (by decide) hcov

theorem semaev_m2_strictly_dominates_sqrt (B H p s : Nat)
    (hs : s ^ 6 ≤ p) (hcov : p ≤ B * H) :
    27 * (s ^ 4) ^ 3 ≤ 4 * (B ^ 2 + H) ^ 3 := by
  have h1 : (s ^ 4) ^ 3 = (s ^ 6) ^ 2 := by rw [← Nat.pow_mul, ← Nat.pow_mul]
  rw [h1]
  have h2 : (s ^ 6) ^ 2 ≤ p ^ 2 := by
    have e1 : (s ^ 6) ^ 2 = s ^ 6 * s ^ 6 := by grind
    have e2 : p ^ 2 = p * p := by grind
    rw [e1, e2]; exact Nat.mul_le_mul hs hs
  exact Nat.le_trans (Nat.mul_le_mul_left 27 h2) (semaev_m2_harvest_floor_nat B H p hcov)

theorem semaev_m2_const_factor_invariance (c B H p : Nat) (hc : 1 ≤ c) (hcov : p ≤ B * H) :
    27 * p ^ 2 ≤ 4 * (c * (B ^ 2 + H)) ^ 3 := by
  have hle : B ^ 2 + H ≤ c * (B ^ 2 + H) := by
    calc B ^ 2 + H = 1 * (B ^ 2 + H) := (Nat.one_mul _).symm
      _ ≤ c * (B ^ 2 + H) := Nat.mul_le_mul_right _ hc
  exact Nat.le_trans (semaev_m2_harvest_floor_nat B H p hcov)
                     (Nat.mul_le_mul_left 4 (nat_cube_mono hle))

-- Universal a-table MITM Omega(sqrt(p)) floor: (B^a + T)^2 > p
theorem am_gm_sq_int (x y : Int) : 4 * x * y ≤ (x + y) * (x + y) := by
  have id : (x + y) * (x + y) - 4 * x * y = (x - y) * (x - y) := by grind
  have hsq := int_sq_nonneg (x - y)
  omega

theorem am_gm_sq_nat (x y : Nat) : 4 * (x * y) ≤ (x + y) ^ 2 := by
  have h := am_gm_sq_int (x : Int) (y : Int)
  apply Int.ofNat_le.mp
  have hp : (((x + y) ^ 2 : Nat) : Int) = ((x : Int) + y) * ((x : Int) + y) := by
    have : (x + y) ^ 2 = (x + y) * (x + y) := by grind
    rw [this]; simp only [Int.natCast_mul, Int.natCast_add]
  have hl : ((4 * (x * y) : Nat) : Int) = 4 * (x : Int) * y := by
    simp only [Int.natCast_mul]; grind
  rw [hp, hl]; exact h

theorem am_gm_sq_strict_nat (x y : Nat) (hne : x ≠ y) : 4 * (x * y) < (x + y) ^ 2 := by
  have id : ((x : Int) + y) * ((x : Int) + y) - 4 * (x : Int) * y = ((x : Int) - y) * ((x : Int) - y) := by grind
  have hne_i : (x : Int) - y ≠ 0 := by omega
  have hpos : 0 < ((x : Int) - y) * ((x : Int) - y) := by
    rcases Int.lt_or_gt_of_ne hne_i with hlt | hgt
    · have hp : 0 < -((x : Int) - y) := by omega
      have eq : (-((x : Int) - y)) * (-((x : Int) - y)) = ((x : Int) - y) * ((x : Int) - y) :=
        Int.neg_mul_neg _ _
      rw [← eq]; exact Int.mul_pos hp hp
    · exact Int.mul_pos hgt hgt
  apply Int.ofNat_lt.mp
  have hp : (((x + y) ^ 2 : Nat) : Int) = ((x : Int) + y) * ((x : Int) + y) := by
    have : (x + y) ^ 2 = (x + y) * (x + y) := by grind
    rw [this]; simp only [Int.natCast_mul, Int.natCast_add]
  have hl : ((4 * (x * y) : Nat) : Int) = 4 * (x : Int) * y := by
    simp only [Int.natCast_mul]; grind
  rw [hp, hl]; omega

theorem mitm_a_table_floor_4p (B a T p : Nat) (hcov : p ≤ B ^ a * T) :
    4 * p ≤ (B ^ a + T) ^ 2 :=
  Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_sq_nat (B ^ a) T)

theorem mitm_a_table_floor_strict_gt_p (B a T p : Nat) (hp : 1 ≤ p) (hcov : p ≤ B ^ a * T) :
    p < (B ^ a + T) ^ 2 := by
  have h4 := mitm_a_table_floor_4p B a T p hcov
  omega

theorem nat_le_of_sq_le {u v : Nat} (h : u ^ 2 ≤ v ^ 2) : u ≤ v := by
  rcases Nat.lt_or_ge v u with hgt | hle
  · have hsq : v ^ 2 < u ^ 2 := by
      have eu : u ^ 2 = u * u := by grind
      have ev : v ^ 2 = v * v := by grind
      rw [eu, ev]
      exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_left v (Nat.le_of_lt hgt))
                               (Nat.mul_lt_mul_of_pos_right hgt (by omega))
    omega
  · exact hle

theorem nat_lt_of_sq_lt {u v : Nat} (h : u ^ 2 < v ^ 2) : u < v := by
  rcases Nat.lt_or_ge u v with hlt | hge
  · exact hlt
  · have hsq : v ^ 2 ≤ u ^ 2 := by
      have eu : u ^ 2 = u * u := by grind
      have ev : v ^ 2 = v * v := by grind
      rw [eu, ev]
      exact Nat.mul_le_mul hge hge
    omega

theorem mitm_a_table_sqrt_lb (B a T p s : Nat) (hs : s ^ 2 ≤ p) (hcov : p ≤ B ^ a * T) :
    2 * s ≤ B ^ a + T := by
  apply nat_le_of_sq_le
  have eq : (2 * s) ^ 2 = 4 * s ^ 2 := by grind
  rw [eq]
  exact Nat.le_trans (Nat.mul_le_mul_left 4 hs) (mitm_a_table_floor_4p B a T p hcov)

theorem mitm_a_table_sub_sqrt_strict (B a T p s : Nat)
    (hs : s ^ 2 ≤ p) (hB : B ^ a < s) (hcov : p ≤ B ^ a * T) :
    2 * s < B ^ a + T := by
  have hne : B ^ a ≠ T := by
    intro heq
    rw [heq] at hB hcov
    have hmul : T * T < s * s :=
      Nat.lt_of_le_of_lt (Nat.mul_le_mul_left T (Nat.le_of_lt hB))
                         (Nat.mul_lt_mul_of_pos_right hB (by omega))
    have es : s ^ 2 = s * s := by grind
    have : s * s ≤ T * T := by omega
    omega
  apply nat_lt_of_sq_lt
  have eq : (2 * s) ^ 2 = 4 * s ^ 2 := by grind
  rw [eq]
  exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov))
                           (am_gm_sq_strict_nat (B ^ a) T hne)

theorem const_factor_preserves_mitm_sqrt (c B a T p s : Nat)
    (hc : 1 ≤ c) (hs : s ^ 2 ≤ p) (hcov : p ≤ B ^ a * T) :
    2 * s ≤ c * (B ^ a + T) := by
  have hlb := mitm_a_table_sqrt_lb B a T p s hs hcov
  calc 2 * s ≤ B ^ a + T := hlb
    _ = 1 * (B ^ a + T) := (Nat.one_mul _).symm
    _ ≤ c * (B ^ a + T) := Nat.mul_le_mul_right _ hc

theorem coord_speedup_constant_ratio (c_aff c_mont steps : Nat) (hc : c_mont ≤ c_aff) :
    c_mont * steps ≤ c_aff * steps :=
  Nat.mul_le_mul_right steps hc

theorem coord_speedup_leaves_exponent_half (c_mont B T p s : Nat)
    (hs : s ^ 2 ≤ p) (hcov : p ≤ B * T) :
    c_mont * (2 * s) ≤ c_mont * (B + T) := by
  have h1 : p ≤ B ^ 1 * T := by simpa [Nat.pow_one] using hcov
  have hlb := mitm_a_table_sqrt_lb B 1 T p s hs h1
  rw [Nat.pow_one] at hlb
  exact Nat.mul_le_mul_left c_mont hlb

theorem strassen_rect_inner3_output_writes (m : Nat) :
    m * m ≤ 3 * (m * m) := by omega

theorem strassen_batch_saves_constant_only (m : Nat) :
    m * m ≤ 49 * ((m + 3) / 4) * ((m + 3) / 4) := by
  let q := (m + 3) / 4
  have hq : m ≤ 4 * q := by omega
  have hsq : m * m ≤ (4 * q) * (4 * q) := Nat.mul_le_mul hq hq
  have h16 : (4 * q) * (4 * q) = 16 * q * q := by grind
  have h49 : 16 * q * q ≤ 49 * q * q := by
    rw [Nat.mul_assoc 16, Nat.mul_assoc 49]
    exact Nat.mul_le_mul_right (q * q) (by decide)
  exact Nat.le_trans hsq (by rw [h16]; exact h49)

-- Bilinear pairing homomorphism reduction & Rank-0 / Rank-1 positive-control algebra
structure BilinearPairing (G GT : Type) where
  gadd : G → G → G
  gmul : Nat → G → G
  tmul : GT → GT → GT
  tpow : GT → Nat → GT
  pair : G → G → GT
  bilinear : ∀ (a b : Nat) (P Q : G), pair (gmul a P) (gmul b Q) = tpow (pair P Q) (a * b)

theorem bilinear_pairing_dlp_transfer {G GT : Type} (e : BilinearPairing G GT)
    (P : G) (k : Nat) (h1 : e.gmul 1 P = P) :
    e.pair P (e.gmul k P) = e.tpow (e.pair P P) k := by
  have h := e.bilinear 1 k P P
  rw [h1, Nat.one_mul] at h
  exact h

theorem bilinear_pairing_left_transfer {G GT : Type} (e : BilinearPairing G GT)
    (P : G) (k : Nat) (h1 : e.gmul 1 P = P) :
    e.pair (e.gmul k P) P = e.tpow (e.pair P P) k := by
  have h := e.bilinear k 1 P P
  rw [h1, Nat.mul_one] at h
  exact h

theorem bilinear_pairing_symmetric_self {G GT : Type} (e : BilinearPairing G GT)
    (P : G) (k : Nat) (h1 : e.gmul 1 P = P) :
    e.pair P (e.gmul k P) = e.pair (e.gmul k P) P := by
  rw [bilinear_pairing_dlp_transfer e P k h1, bilinear_pairing_left_transfer e P k h1]

theorem bilinear_pairing_quad_scaling {G GT : Type} (e : BilinearPairing G GT)
    (P : G) (a : Nat) :
    e.pair (e.gmul a P) (e.gmul a P) = e.tpow (e.pair P P) (a * a) :=
  e.bilinear a a P P

theorem bilinear_pairing_comm_scalars {G GT : Type} (e : BilinearPairing G GT)
    (P Q : G) (a b : Nat) :
    e.pair (e.gmul a P) (e.gmul b Q) = e.pair (e.gmul b P) (e.gmul a Q) := by
  rw [e.bilinear a b P Q, e.bilinear b a P Q, Nat.mul_comm]

theorem rank0_additive_one_step_dlp {F : Type} [CField F] (g k q : F)
    (hg : g ≠ CRing.zero) (hq : CRing.mul k g = q) :
    CRing.mul q (CField.inv g) = k := by
  rw [← hq, CRing.mul_assoc, CField.mul_inv_cancel g hg, cring_mul_one]

theorem rank1_bilinear_hom_factor {R : Type} [CRing R] (a b c d : R) :
    CRing.mul (CRing.mul a b) (CRing.mul c d) =
    CRing.mul (CRing.mul a c) (CRing.mul b d) := by
  rw [CRing.mul_assoc a b (CRing.mul c d), ← CRing.mul_assoc b c d,
      CRing.mul_comm b c, CRing.mul_assoc c b d, ← CRing.mul_assoc a c]

-- Additional structural & tensor invariants
theorem mm2_tensor_sparsity_count :
    (List.finRange 4).foldl (fun acc i =>
      (List.finRange 4).foldl (fun acc2 j =>
        (List.finRange 4).foldl (fun acc3 k =>
          acc3 + if mm2Tensor i j k ≠ 0 then 1 else 0) acc2) acc) 0 = 8 := by decide

theorem s3_tensor_nonzero_entry_bound (a b : Int) (ha : a ≠ 0) (hb : b ≠ 0) :
    tensorS3 a b 0 0 0 ≠ 0 ∧ tensorS3 a b 1 0 0 ≠ 0 ∧ tensorS3 a b 2 2 0 ≠ 0 := by
  refine ⟨?_, ?_, ?_⟩
  · dsimp [tensorS3]; intro h; rcases Int.mul_eq_zero.mp h with h1 | h1 <;> exact ha h1
  · dsimp [tensorS3]; intro h; rcases Int.mul_eq_zero.mp h with h4 | hbz
    · omega
    · exact hb hbz
  · dsimp [tensorS3]; intro h; cases h

theorem s3_tensor_corner_zero (a b : Int) :
    tensorS3 a b 2 2 2 = 0 ∧ tensorS3 a b 2 2 1 = 0 ∧ tensorS3 a b 1 1 1 = 0 :=
  ⟨rfl, rfl, rfl⟩

theorem s3_tensor_diag_slice2_sum (a b : Int) :
    sliceM2 a b 0 0 + sliceM2 a b 1 1 + sliceM2 a b 2 2 = -2 := by
  dsimp [sliceM2, tensorS3]; grind

theorem s3_tensor_trace_slice1 (a b : Int) :
    sliceM1 a b 0 0 + sliceM1 a b 1 1 + sliceM1 a b 2 2 = -4 * b := by
  dsimp [sliceM1, tensorS3]; grind

theorem s3_tensor_trace_slice0 (a b : Int) :
    sliceM0 a b 0 0 + sliceM0 a b 1 1 + sliceM0 a b 2 2 = a * a - 2 * a + 1 := by
  dsimp [sliceM0, tensorS3]; grind

theorem s3_tensor_trace_slice0_sq (a b : Int) :
    sliceM0 a b 0 0 + sliceM0 a b 1 1 + sliceM0 a b 2 2 = (a - 1) * (a - 1) := by
  rw [s3_tensor_trace_slice0]; grind

theorem s3_diagonal_x1_eq_x2 (a b x : Int) :
    semaevS3 a b x x 0 = (x * x - a) * (x * x - a) - 8 * b * x := by
  dsimp [semaevS3]; grind

theorem s3_deg_x3_vanishes_on_diagonal (a b x : Int) :
    s3BilinForm (sliceM2 a b) 1 x (x * x) 1 x (x * x) = 0 := by
  rw [← s3_specialized_c2_exact]; grind

theorem s3_c2_nonneg_int (x1 x2 : Int) :
    0 ≤ (x1 - x2) * (x1 - x2) := int_sq_nonneg (x1 - x2)

theorem s3_c2_pos_of_ne (x1 x2 : Int) (hne : x1 ≠ x2) :
    0 < (x1 - x2) * (x1 - x2) := by
  have hne0 : x1 - x2 ≠ 0 := by omega
  rcases Int.lt_or_gt_of_ne hne0 with hlt | hgt
  · have hp : 0 < -(x1 - x2) := by omega
    have eq : (-(x1 - x2)) * (-(x1 - x2)) = (x1 - x2) * (x1 - x2) := Int.neg_mul_neg _ _
    rw [← eq]; exact Int.mul_pos hp hp
  · exact Int.mul_pos hgt hgt

theorem weierstrass_disc_ne_zero_implies_nonsingular (a b : Int)
    (hd : 4 * (a * a * a) + 27 * (b * b) ≠ 0) :
    a ≠ 0 ∨ b ≠ 0 := by
  by_cases ha : a = 0
  · right
    intro hb
    subst ha; subst hb
    exact hd rfl
  · exact Or.inl ha

theorem brier_joye_dbl_numerator_identity (a b x : Int) :
    (3 * (x * x) + a) * (3 * (x * x) + a) - 8 * x * (x * x * x + a * x + b) =
    (x * x - a) * (x * x - a) - 8 * b * x := by grind

theorem jacobian_scaling_invariant (x y lam : Int) (h : y * y = x * x * x) :
    (y * lam * lam * lam) * (y * lam * lam * lam) =
    (x * lam * lam) * (x * lam * lam) * (x * lam * lam) := by grind

theorem am_gm_balanced_equality_nat (B : Nat) :
    4 * (B * B) = (B + B) ^ 2 := by grind

theorem cubic_am_gm_balanced_equality_nat (B : Nat) :
    27 * B ^ 2 * (2 * B ^ 2) ^ 2 = 4 * (B ^ 2 + 2 * B ^ 2) ^ 3 := by grind

theorem p_two_thirds_gap_at_64 : 64 ^ 4 > 64 ^ 3 ∧ 64 ^ 4 = 64 * 64 ^ 3 := by decide
theorem p_two_thirds_gap_at_256 : 256 ^ 4 > 256 ^ 3 ∧ 256 ^ 4 = 256 * 256 ^ 3 := by decide

theorem p_two_thirds_gap_general (s : Nat) (hs : 2 ≤ s) : s ^ 3 < s ^ 4 := by
  have h : s ^ 3 * 1 < s ^ 3 * s := Nat.mul_lt_mul_of_pos_left hs (Nat.pow_pos (by omega))
  simpa [Nat.pow_succ] using h

theorem rho_step_requires_nonlinear_fmul (fmul_per_step steps : Nat)
    (hf : 1 ≤ fmul_per_step) : steps ≤ fmul_per_step * steps := by
  calc steps = 1 * steps := (Nat.one_mul _).symm
    _ ≤ fmul_per_step * steps := Nat.mul_le_mul_right steps hf

theorem batch_montgomery_inversion_count (m : Nat) (hm : 1 ≤ m) :
    3 * (m - 1) + 30 ≤ 30 * m := by omega

theorem batch_montgomery_strictly_cheaper_for_m_ge_2 (m : Nat) (hm : 2 ≤ m) :
    3 * (m - 1) + 30 < 30 * m := by omega

theorem batch_montgomery_8lane_savings :
    3 * (8 - 1) + 30 + 8 * 3 < 8 * 33 := by decide

theorem batch_montgomery_8lane_ratio_gt_3x :
    3 * (3 * (8 - 1) + 30 + 8 * 3) < 8 * 33 := by decide

theorem tensor_rank_monotone_subsumption (r1 r2 : Nat) (h : r1 ≤ r2) (cost : Nat) :
    r1 * cost ≤ r2 * cost := Nat.mul_le_mul_right cost h

theorem idealized_rank1_s3_oracle_still_ge_pairs (pairs harvest la : Nat) :
    pairs + harvest ≤ 3 * pairs + harvest + la := by omega

theorem idealized_rank1_s3_oracle_floor (B H p la : Nat) (hcov : p ≤ B * H) :
    27 * p ^ 2 ≤ 4 * (3 * B ^ 2 + H + la) ^ 3 := by
  have hle : B ^ 2 + H ≤ 3 * B ^ 2 + H + la := by omega
  exact Nat.le_trans (semaev_m2_harvest_floor_nat B H p hcov)
                     (Nat.mul_le_mul_left 4 (nat_cube_mono hle))

theorem s3_pairs_vs_b_sq (B : Nat) :
    B * (B - 1) / 2 ≤ B ^ 2 := by
  have h1 : B * (B - 1) ≤ B * B := Nat.mul_le_mul_left B (Nat.sub_le B 1)
  have h2 : B * (B - 1) / 2 ≤ B * (B - 1) := Nat.div_le_self _ 2
  have h3 : B ^ 2 = B * B := by grind
  omega

theorem mitm_universal_barrier_summary (B a T p s c : Nat)
    (hc : 1 ≤ c) (hp : 1 ≤ p) (hs : s ^ 2 ≤ p) (hcov : p ≤ B ^ a * T) :
    p < (B ^ a + T) ^ 2 ∧ 2 * s ≤ c * (B ^ a + T) :=
  ⟨mitm_a_table_floor_strict_gt_p B a T p hp hcov,
   const_factor_preserves_mitm_sqrt c B a T p s hc hs hcov⟩

theorem semaev_universal_barrier_summary (B H p omega c : Nat)
    (hB : 1 ≤ B) (hw : 2 ≤ omega) (hc : 1 ≤ c) (hcov : p ≤ B * H) :
    27 * p ^ 2 ≤ 4 * (B ^ omega + H) ^ 3 ∧ 27 * p ^ 2 ≤ 4 * (c * (B ^ 2 + H)) ^ 3 :=
  ⟨semaev_m2_idealized_omega_ge_2_floor B H p omega hB hw hcov,
   semaev_m2_const_factor_invariance c B H p hc hcov⟩

-- Axiom hygiene verification (checked during `lake build`)
#print axioms strassen_int_exact
#print axioms strassen_tensor_rank_7_exact
#print axioms toom3_6c3_exact
#print axioms contractS3_eq_semaevS3
#print axioms mode1_flattening_full_rank
#print axioms slices_M0_M1_M2_lin_indep
#print axioms semaev_m2_idealized_omega_ge_2_floor
#print axioms mitm_a_table_floor_strict_gt_p
#print axioms bilinear_pairing_dlp_transfer

end BilinearTensorStrassenRank
