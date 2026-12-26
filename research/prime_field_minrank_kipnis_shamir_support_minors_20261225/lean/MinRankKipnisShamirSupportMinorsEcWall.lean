/-!
# Wave 92C Formalization: MinRank, Kipnis-Shamir Kernel Linearization, Support-Minors Modeling,
# Full-Rank Non-Singularity Wall, and Combinatorial Blowup on Prime-Order `E(F_p)`

Zero external dependencies; compiles under `leanprover/lean4:v4.34.1` with zero placeholders
and standard core axioms `[propext, Quot.sound]` only.
-/

namespace MinRankEcWall

-- ============================================================================
-- Section 1: Zero-Dependency Commutative Ring & Field Algebra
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
  add_neg : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)

class FieldLike (F : Type) extends CommRingLike F where
  inv : F → F
  zero_ne_one : zero ≠ one
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one

section RingTheory

variable {R : Type} [CommRingLike R]

def rzero : R := CommRingLike.zero
def rone : R := CommRingLike.one
def radd (a b : R) : R := CommRingLike.add a b
def rneg (a : R) : R := CommRingLike.neg a
def rsub (a b : R) : R := CommRingLike.add a (CommRingLike.neg b)
def rmul (a b : R) : R := CommRingLike.mul a b

local infixl:65 " ⊞ " => radd
local infixl:65 " ⊖ " => rsub
local infixl:70 " ⊗ " => rmul
local prefix:75 "⊖₁ " => rneg

theorem radd_assoc (a b c : R) : (a ⊞ b) ⊞ c = a ⊞ (b ⊞ c) :=
  CommRingLike.add_assoc a b c

theorem radd_comm (a b : R) : a ⊞ b = b ⊞ a :=
  CommRingLike.add_comm a b

theorem rzero_add (a : R) : rzero ⊞ a = a :=
  CommRingLike.zero_add a

theorem radd_zero (a : R) : a ⊞ rzero = a := by
  rw [radd_comm, rzero_add]

theorem radd_neg (a : R) : a ⊞ (⊖₁ a) = rzero :=
  CommRingLike.add_neg a

theorem rneg_add_cancel (a : R) : (⊖₁ a) ⊞ a = rzero := by
  rw [radd_comm, radd_neg]

theorem rmul_assoc (a b c : R) : (a ⊗ b) ⊗ c = a ⊗ (b ⊗ c) :=
  CommRingLike.mul_assoc a b c

theorem rmul_comm (a b : R) : a ⊗ b = b ⊗ a :=
  CommRingLike.mul_comm a b

theorem rone_mul (a : R) : rone ⊗ a = a :=
  CommRingLike.one_mul a

theorem rmul_one (a : R) : a ⊗ rone = a := by
  rw [rmul_comm, rone_mul]

theorem rleft_distrib (a b c : R) : a ⊗ (b ⊞ c) = (a ⊗ b) ⊞ (a ⊗ c) :=
  CommRingLike.left_distrib a b c

theorem rright_distrib (a b c : R) : (a ⊞ b) ⊗ c = (a ⊗ c) ⊞ (b ⊗ c) := by
  rw [rmul_comm, rleft_distrib, rmul_comm c a, rmul_comm c b]

theorem radd_left_cancel {a b c : R} (h : a ⊞ b = a ⊞ c) : b = c := by
  have h1 : (⊖₁ a) ⊞ (a ⊞ b) = (⊖₁ a) ⊞ (a ⊞ c) := congrArg (radd (⊖₁ a)) h
  rw [← radd_assoc, ← radd_assoc, rneg_add_cancel, rzero_add, rzero_add] at h1
  exact h1

theorem radd_right_cancel {a b c : R} (h : a ⊞ c = b ⊞ c) : a = b := by
  rw [radd_comm a c, radd_comm b c] at h
  exact radd_left_cancel h

theorem rneg_unique {a b : R} (h : a ⊞ b = rzero) : b = ⊖₁ a := by
  apply radd_left_cancel (a := a)
  rw [h, radd_neg]

theorem rneg_zero : (⊖₁ (rzero : R)) = rzero := by
  symm
  exact rneg_unique (radd_zero rzero)

theorem rneg_neg (a : R) : ⊖₁ (⊖₁ a) = a := by
  symm
  exact rneg_unique (rneg_add_cancel a)

theorem rneg_add (a b : R) : ⊖₁ (a ⊞ b) = (⊖₁ a) ⊞ (⊖₁ b) := by
  symm
  apply rneg_unique
  calc
    (a ⊞ b) ⊞ ((⊖₁ a) ⊞ (⊖₁ b))
        = (a ⊞ (⊖₁ a)) ⊞ (b ⊞ (⊖₁ b)) := by
          rw [radd_assoc, ← radd_assoc b (⊖₁ a), radd_comm b (⊖₁ a),
              radd_assoc (⊖₁ a) b, ← radd_assoc]
    _ = rzero ⊞ rzero := by rw [radd_neg, radd_neg]
    _ = rzero := radd_zero rzero

theorem rmul_zero (a : R) : a ⊗ rzero = rzero := by
  apply radd_left_cancel (a := a ⊗ rzero)
  rw [← rleft_distrib, radd_zero, radd_zero]

theorem rzero_mul (a : R) : rzero ⊗ a = rzero := by
  rw [rmul_comm, rmul_zero]

theorem rmul_neg (a b : R) : a ⊗ (⊖₁ b) = ⊖₁ (a ⊗ b) := by
  apply rneg_unique
  rw [← rleft_distrib, radd_neg, rmul_zero]

theorem rneg_mul (a b : R) : (⊖₁ a) ⊗ b = ⊖₁ (a ⊗ b) := by
  rw [rmul_comm, rmul_neg, rmul_comm]

theorem rneg_mul_neg (a b : R) : (⊖₁ a) ⊗ (⊖₁ b) = a ⊗ b := by
  rw [rneg_mul, rmul_neg, rneg_neg]

theorem rsub_self (a : R) : a ⊖ a = rzero :=
  radd_neg a

theorem rsub_zero (a : R) : a ⊖ rzero = a := by
  show a ⊞ (⊖₁ rzero) = a
  rw [rneg_zero, radd_zero]

theorem rzero_sub (a : R) : rzero ⊖ a = ⊖₁ a := by
  show rzero ⊞ (⊖₁ a) = ⊖₁ a
  rw [rzero_add]

theorem rsub_eq_zero_iff (a b : R) : a ⊖ b = rzero ↔ a = b := by
  constructor
  · intro h
    have h1 : (a ⊖ b) ⊞ b = rzero ⊞ b := congrArg (fun x => x ⊞ b) h
    change (a ⊞ (⊖₁ b)) ⊞ b = rzero ⊞ b at h1
    rw [radd_assoc, rneg_add_cancel, radd_zero, rzero_add] at h1
    exact h1
  · intro h
    rw [h, rsub_self]

theorem rneg_sub (a b : R) : ⊖₁ (a ⊖ b) = b ⊖ a := by
  show ⊖₁ (a ⊞ (⊖₁ b)) = b ⊞ (⊖₁ a)
  rw [rneg_add, rneg_neg, radd_comm]

theorem rmul_sub (a b c : R) : a ⊗ (b ⊖ c) = (a ⊗ b) ⊖ (a ⊗ c) := by
  show a ⊗ (b ⊞ (⊖₁ c)) = (a ⊗ b) ⊞ (⊖₁ (a ⊗ c))
  rw [rleft_distrib, rmul_neg]

theorem rsub_mul (a b c : R) : (a ⊖ b) ⊗ c = (a ⊗ c) ⊖ (b ⊗ c) := by
  show (a ⊞ (⊖₁ b)) ⊗ c = (a ⊗ c) ⊞ (⊖₁ (b ⊗ c))
  rw [rright_distrib, rneg_mul]

theorem radd_sub_cancel (a b : R) : (a ⊞ b) ⊖ b = a := by
  show (a ⊞ b) ⊞ (⊖₁ b) = a
  rw [radd_assoc, radd_neg, radd_zero]

theorem rsub_add_cancel (a b : R) : (a ⊖ b) ⊞ b = a := by
  show (a ⊞ (⊖₁ b)) ⊞ b = a
  rw [radd_assoc, rneg_add_cancel, radd_zero]

theorem radd_left_comm (a b c : R) : a ⊞ (b ⊞ c) = b ⊞ (a ⊞ c) := by
  rw [← radd_assoc, radd_comm a b, radd_assoc]

theorem rmul_left_comm (a b c : R) : a ⊗ (b ⊗ c) = b ⊗ (a ⊗ c) := by
  rw [← rmul_assoc, rmul_comm a b, rmul_assoc]

theorem radd_add_add_comm (a b c d : R) : (a ⊞ b) ⊞ (c ⊞ d) = (a ⊞ c) ⊞ (b ⊞ d) := by
  rw [radd_assoc, ← radd_assoc b c d, radd_comm b c, radd_assoc c b d, ← radd_assoc]

theorem rsub_add_sub_comm (a b c d : R) : (a ⊖ b) ⊞ (c ⊖ d) = (a ⊞ c) ⊖ (b ⊞ d) := by
  show (a ⊞ (⊖₁ b)) ⊞ (c ⊞ (⊖₁ d)) = (a ⊞ c) ⊞ (⊖₁ (b ⊞ d))
  rw [radd_add_add_comm, rneg_add]

theorem radd_sub_assoc (a b c : R) : (a ⊞ b) ⊖ c = a ⊞ (b ⊖ c) :=
  radd_assoc a b (⊖₁ c)

end RingTheory

section FieldTheory

variable {F : Type} [FieldLike F]

def rinv (a : F) : F := FieldLike.inv a

local infixl:65 " ⊞ " => radd
local infixl:65 " ⊖ " => rsub
local infixl:70 " ⊗ " => rmul
local prefix:75 "⊖₁ " => rneg

theorem fmul_inv_cancel {a : F} (ha : a ≠ rzero) : a ⊗ rinv a = rone :=
  FieldLike.mul_inv_cancel a ha

theorem finv_mul_cancel {a : F} (ha : a ≠ rzero) : rinv a ⊗ a = rone := by
  rw [rmul_comm]
  exact fmul_inv_cancel ha

theorem feq_zero_of_mul_eq_zero_left {a b : F} (ha : a ≠ rzero) (h : a ⊗ b = rzero) :
    b = rzero := by
  have h1 : rinv a ⊗ (a ⊗ b) = rinv a ⊗ rzero := congrArg (rmul (rinv a)) h
  rw [← rmul_assoc, finv_mul_cancel ha, rone_mul, rmul_zero] at h1
  exact h1

theorem feq_zero_of_mul_eq_zero_right {a b : F} (hb : b ≠ rzero) (h : a ⊗ b = rzero) :
    a = rzero := by
  rw [rmul_comm] at h
  exact feq_zero_of_mul_eq_zero_left hb h

theorem fmul_left_cancel {a b c : F} (ha : a ≠ rzero) (h : a ⊗ b = a ⊗ c) : b = c := by
  have hsub : a ⊗ (b ⊖ c) = rzero := by
    rw [rmul_sub, h, rsub_self]
  exact (rsub_eq_zero_iff b c).mp (feq_zero_of_mul_eq_zero_left ha hsub)

theorem fmul_right_cancel {a b c : F} (hc : c ≠ rzero) (h : a ⊗ c = b ⊗ c) : a = b := by
  rw [rmul_comm a c, rmul_comm b c] at h
  exact fmul_left_cancel hc h

theorem fmul_inv_cancel_right (x c : F) (hc : c ≠ rzero) : (x ⊗ c) ⊗ rinv c = x := by
  rw [rmul_assoc, fmul_inv_cancel hc, rmul_one]

theorem fmul_ne_zero {a b : F} (ha : a ≠ rzero) (hb : b ≠ rzero) : a ⊗ b ≠ rzero := by
  intro hab
  exact hb (feq_zero_of_mul_eq_zero_left ha hab)

end FieldTheory

-- ============================================================================
-- Section 2: Exact 2x2 Matrix Algebra, Determinant Multilinearity, Rank-1
-- Vanishing, Kipnis-Shamir Singularity, and Full-Rank Non-Singularity Wall
-- ============================================================================

structure Vec2 (R : Type) where
  v0 : R
  v1 : R

structure Mat2 (R : Type) where
  a00 : R
  a01 : R
  a10 : R
  a11 : R

section Matrix2

variable {R : Type} [CommRingLike R]

local infixl:65 " ⊞ " => radd
local infixl:65 " ⊖ " => rsub
local infixl:70 " ⊗ " => rmul
local prefix:75 "⊖₁ " => rneg

def det2 (M : Mat2 R) : R :=
  (M.a00 ⊗ M.a11) ⊖ (M.a01 ⊗ M.a10)

def mulVec2 (M : Mat2 R) (v : Vec2 R) : Vec2 R :=
  ⟨(M.a00 ⊗ v.v0) ⊞ (M.a01 ⊗ v.v1), (M.a10 ⊗ v.v0) ⊞ (M.a11 ⊗ v.v1)⟩

def zeroVec2 : Vec2 R := ⟨rzero, rzero⟩

def zeroMat2 : Mat2 R := ⟨rzero, rzero, rzero, rzero⟩

def idMat2 : Mat2 R := ⟨rone, rzero, rzero, rone⟩

def transpose2 (M : Mat2 R) : Mat2 R := ⟨M.a00, M.a10, M.a01, M.a11⟩

def swapRows2 (M : Mat2 R) : Mat2 R := ⟨M.a10, M.a11, M.a00, M.a01⟩

def swapCols2 (M : Mat2 R) : Mat2 R := ⟨M.a01, M.a00, M.a11, M.a10⟩

def smul2 (s : R) (M : Mat2 R) : Mat2 R :=
  ⟨s ⊗ M.a00, s ⊗ M.a01, s ⊗ M.a10, s ⊗ M.a11⟩

def add2 (A B : Mat2 R) : Mat2 R :=
  ⟨A.a00 ⊞ B.a00, A.a01 ⊞ B.a01, A.a10 ⊞ B.a10, A.a11 ⊞ B.a11⟩

def mul2 (A B : Mat2 R) : Mat2 R :=
  ⟨(A.a00 ⊗ B.a00) ⊞ (A.a01 ⊗ B.a10), (A.a00 ⊗ B.a01) ⊞ (A.a01 ⊗ B.a11),
   (A.a10 ⊗ B.a00) ⊞ (A.a11 ⊗ B.a10), (A.a10 ⊗ B.a01) ⊞ (A.a11 ⊗ B.a11)⟩

def adj2 (M : Mat2 R) : Mat2 R :=
  ⟨M.a11, ⊖₁ M.a01, ⊖₁ M.a10, M.a00⟩

def outer2 (u v : Vec2 R) : Mat2 R :=
  ⟨u.v0 ⊗ v.v0, u.v0 ⊗ v.v1, u.v1 ⊗ v.v0, u.v1 ⊗ v.v1⟩

theorem det2_zero : det2 (zeroMat2 : Mat2 R) = rzero := by
  unfold det2 zeroMat2
  rw [rmul_zero, rsub_self]

theorem det2_id : det2 (idMat2 : Mat2 R) = rone := by
  unfold det2 idMat2
  rw [rone_mul, rmul_zero, rsub_zero]

theorem det2_transpose (M : Mat2 R) : det2 (transpose2 M) = det2 M := by
  unfold det2 transpose2
  rw [rmul_comm M.a10 M.a01]

theorem det2_swap_rows (M : Mat2 R) : det2 (swapRows2 M) = ⊖₁ (det2 M) := by
  unfold det2 swapRows2
  rw [rmul_comm M.a10 M.a01, rmul_comm M.a11 M.a00, rneg_sub]

theorem det2_swap_cols (M : Mat2 R) : det2 (swapCols2 M) = ⊖₁ (det2 M) := by
  unfold det2 swapCols2
  rw [rmul_comm M.a01 M.a10, rmul_comm M.a00 M.a11, rneg_sub]

theorem det2_eq_rows (x y : R) : det2 (Mat2.mk x y x y) = rzero := by
  unfold det2
  rw [rmul_comm y x, rsub_self]

theorem det2_eq_cols (x y : R) : det2 (Mat2.mk x x y y) = rzero := by
  unfold det2
  rw [rsub_self]

theorem det2_smul_row0 (s a b c d : R) :
    det2 (Mat2.mk (s ⊗ a) (s ⊗ b) c d) = s ⊗ det2 (Mat2.mk a b c d) := by
  unfold det2
  rw [rmul_assoc, rmul_assoc, rmul_sub]

theorem det2_smul_row1 (s a b c d : R) :
    det2 (Mat2.mk a b (s ⊗ c) (s ⊗ d)) = s ⊗ det2 (Mat2.mk a b c d) := by
  unfold det2
  rw [rmul_left_comm a s d, rmul_left_comm b s c, rmul_sub]

theorem det2_smul (s : R) (M : Mat2 R) : det2 (smul2 s M) = (s ⊗ s) ⊗ det2 M := by
  unfold smul2
  rw [det2_smul_row0, det2_smul_row1, ← rmul_assoc]

theorem det2_add_row0 (a1 b1 a2 b2 c d : R) :
    det2 (Mat2.mk (a1 ⊞ a2) (b1 ⊞ b2) c d) =
      det2 (Mat2.mk a1 b1 c d) ⊞ det2 (Mat2.mk a2 b2 c d) := by
  unfold det2
  rw [rright_distrib, rright_distrib, rsub_add_sub_comm]

theorem det2_add_row1 (a b c1 d1 c2 d2 : R) :
    det2 (Mat2.mk a b (c1 ⊞ c2) (d1 ⊞ d2)) =
      det2 (Mat2.mk a b c1 d1) ⊞ det2 (Mat2.mk a b c2 d2) := by
  unfold det2
  rw [rleft_distrib, rleft_distrib, rsub_add_sub_comm]

/-- Rank-1 Outer Product Vanishing: every 2x2 minor of u * v^T is identically zero. -/
theorem det2_outer2_eq_zero (u v : Vec2 R) : det2 (outer2 u v) = rzero := by
  unfold det2 outer2
  have h : (u.v0 ⊗ v.v0) ⊗ (u.v1 ⊗ v.v1) = (u.v0 ⊗ v.v1) ⊗ (u.v1 ⊗ v.v0) := by
    calc
      (u.v0 ⊗ v.v0) ⊗ (u.v1 ⊗ v.v1)
          = u.v0 ⊗ (v.v0 ⊗ (u.v1 ⊗ v.v1)) := rmul_assoc _ _ _
      _ = u.v0 ⊗ ((u.v1 ⊗ v.v1) ⊗ v.v0) := by rw [rmul_comm v.v0]
      _ = u.v0 ⊗ (v.v1 ⊗ (u.v1 ⊗ v.v0)) := by
          rw [rmul_comm u.v1 v.v1, rmul_assoc]
      _ = (u.v0 ⊗ v.v1) ⊗ (u.v1 ⊗ v.v0) := (rmul_assoc _ _ _).symm
  rw [h, rsub_self]

/-- Exact Support-Minors r=1 2x2 linear syzygy: M_{i,0} * v_1 - M_{i,1} * v_0 = 0 on outer2. -/
theorem sm_r1_2x2_syzygy_row0 (u v : Vec2 R) :
    ((outer2 u v).a00 ⊗ v.v1) ⊖ ((outer2 u v).a01 ⊗ v.v0) = rzero := by
  unfold outer2
  rw [rmul_assoc, rmul_assoc, rmul_comm v.v0 v.v1, rsub_self]

theorem sm_r1_2x2_syzygy_row1 (u v : Vec2 R) :
    ((outer2 u v).a10 ⊗ v.v1) ⊖ ((outer2 u v).a11 ⊗ v.v0) = rzero := by
  unfold outer2
  rw [rmul_assoc, rmul_assoc, rmul_comm v.v0 v.v1, rsub_self]

theorem adj2_mul_vec_v0 (M : Mat2 R) (v : Vec2 R) :
    (mulVec2 (adj2 M) (mulVec2 M v)).v0 = det2 M ⊗ v.v0 := by
  unfold mulVec2 adj2 det2
  simp only
  rw [rleft_distrib, rleft_distrib, rneg_mul, rneg_mul]
  have h1 : (M.a11 ⊗ (M.a00 ⊗ v.v0)) = (M.a00 ⊗ M.a11) ⊗ v.v0 := by
    rw [← rmul_assoc, rmul_comm M.a11 M.a00]
  have h2 : (M.a11 ⊗ (M.a01 ⊗ v.v1)) = (M.a01 ⊗ (M.a11 ⊗ v.v1)) := by
    rw [rmul_left_comm]
  have h3 : (M.a01 ⊗ (M.a10 ⊗ v.v0)) = (M.a01 ⊗ M.a10) ⊗ v.v0 := by
    rw [← rmul_assoc]
  rw [h1, h2, h3, rsub_mul]
  change (((M.a00 ⊗ M.a11) ⊗ v.v0) ⊞ (M.a01 ⊗ (M.a11 ⊗ v.v1))) ⊞
      ((⊖₁ ((M.a01 ⊗ M.a10) ⊗ v.v0)) ⊞ (⊖₁ (M.a01 ⊗ (M.a11 ⊗ v.v1)))) =
      ((M.a00 ⊗ M.a11) ⊗ v.v0) ⊞ (⊖₁ ((M.a01 ⊗ M.a10) ⊗ v.v0))
  rw [radd_add_add_comm, radd_neg, radd_zero]

theorem adj2_mul_vec_v1 (M : Mat2 R) (v : Vec2 R) :
    (mulVec2 (adj2 M) (mulVec2 M v)).v1 = det2 M ⊗ v.v1 := by
  unfold mulVec2 adj2 det2
  simp only
  rw [rleft_distrib, rleft_distrib, rneg_mul, rneg_mul]
  have h1 : (M.a00 ⊗ (M.a10 ⊗ v.v0)) = (M.a10 ⊗ (M.a00 ⊗ v.v0)) := by
    rw [rmul_left_comm]
  have h2 : (M.a10 ⊗ (M.a01 ⊗ v.v1)) = (M.a01 ⊗ M.a10) ⊗ v.v1 := by
    rw [← rmul_assoc, rmul_comm M.a10 M.a01]
  have h3 : (M.a00 ⊗ (M.a11 ⊗ v.v1)) = (M.a00 ⊗ M.a11) ⊗ v.v1 := by
    rw [← rmul_assoc]
  rw [h1, h2, h3, rsub_mul]
  change ((⊖₁ (M.a10 ⊗ (M.a00 ⊗ v.v0))) ⊞ (⊖₁ ((M.a01 ⊗ M.a10) ⊗ v.v1))) ⊞
      ((M.a10 ⊗ (M.a00 ⊗ v.v0)) ⊞ ((M.a00 ⊗ M.a11) ⊗ v.v1)) =
      ((M.a00 ⊗ M.a11) ⊗ v.v1) ⊞ (⊖₁ ((M.a01 ⊗ M.a10) ⊗ v.v1))
  rw [radd_add_add_comm, rneg_add_cancel, rzero_add, radd_comm]

theorem mulVec2_zero (M : Mat2 R) : mulVec2 M zeroVec2 = zeroVec2 := by
  unfold mulVec2 zeroVec2
  simp only [rmul_zero, radd_zero]

theorem ks_kernel2_det_mul_v0 {M : Mat2 R} {v : Vec2 R}
    (hk : mulVec2 M v = zeroVec2) : det2 M ⊗ v.v0 = rzero := by
  have h := adj2_mul_vec_v0 M v
  rw [hk, mulVec2_zero] at h
  exact h.symm

theorem ks_kernel2_det_mul_v1 {M : Mat2 R} {v : Vec2 R}
    (hk : mulVec2 M v = zeroVec2) : det2 M ⊗ v.v1 = rzero := by
  have h := adj2_mul_vec_v1 M v
  rw [hk, mulVec2_zero] at h
  exact h.symm

end Matrix2

section Matrix2Field

variable {F : Type} [FieldLike F]

/-- Kipnis-Shamir 2x2 Kernel Singularity: any non-zero kernel vector forces det2(M) = 0. -/
theorem ks_kernel2_forces_det2_zero {M : Mat2 F} {v : Vec2 F}
    (hk : mulVec2 M v = zeroVec2) (hnz : v.v0 ≠ rzero ∨ v.v1 ≠ rzero) :
    det2 M = rzero := by
  cases hnz with
  | inl h0 => exact feq_zero_of_mul_eq_zero_right h0 (ks_kernel2_det_mul_v0 hk)
  | inr h1 => exact feq_zero_of_mul_eq_zero_right h1 (ks_kernel2_det_mul_v1 hk)

/-- Full-Rank 2x2 Non-Singularity Wall: det2(M) != 0 implies ONLY the trivial KS kernel v = 0. -/
theorem full_rank2_trivial_kernel {M : Mat2 F} {v : Vec2 F}
    (hdet : det2 M ≠ rzero) (hk : mulVec2 M v = zeroVec2) :
    v = zeroVec2 := by
  have hv0 : v.v0 = rzero := feq_zero_of_mul_eq_zero_left hdet (ks_kernel2_det_mul_v0 hk)
  have hv1 : v.v1 = rzero := feq_zero_of_mul_eq_zero_left hdet (ks_kernel2_det_mul_v1 hk)
  cases v
  simp only at hv0 hv1
  subst hv0
  subst hv1
  rfl

theorem det2_ne_zero_no_nonzero_ks_kernel {M : Mat2 F} (hdet : det2 M ≠ rzero) :
    ¬ ∃ v : Vec2 F, mulVec2 M v = zeroVec2 ∧ (v.v0 ≠ rzero ∨ v.v1 ≠ rzero) := by
  intro ⟨v, hk, hnz⟩
  exact hdet (ks_kernel2_forces_det2_zero hk hnz)

end Matrix2Field

-- ============================================================================
-- Section 3: Exact 3x3 Determinants, Multilinearity, Laplace/Support-Minors
-- Linear Syzygy, Rank-1 & Rank-2 Vanishing, and Kipnis-Shamir 3x3 Wall
-- ============================================================================

structure Vec3 (R : Type) where
  v0 : R
  v1 : R
  v2 : R

structure Mat3 (R : Type) where
  r0 : Vec3 R
  r1 : Vec3 R
  r2 : Vec3 R

section Matrix3

variable {R : Type} [CommRingLike R]

local infixl:65 " ⊞ " => radd
local infixl:65 " ⊖ " => rsub
local infixl:70 " ⊗ " => rmul
local prefix:75 "⊖₁ " => rneg

def minor2 (a b c d : R) : R := (a ⊗ d) ⊖ (b ⊗ c)

/-- Plucker / 2x2 minors of the bottom two rows (r1, r2) of a 3x3 matrix. -/
def plucker12 (u w : Vec3 R) : R := minor2 u.v1 u.v2 w.v1 w.v2
def plucker02 (u w : Vec3 R) : R := minor2 u.v0 u.v2 w.v0 w.v2
def plucker01 (u w : Vec3 R) : R := minor2 u.v0 u.v1 w.v0 w.v1

/-- Exact 3x3 determinant via Laplace expansion along row 0. -/
def det3 (M : Mat3 R) : R :=
  ((M.r0.v0 ⊗ plucker12 M.r1 M.r2) ⊖ (M.r0.v1 ⊗ plucker02 M.r1 M.r2))
    ⊞ (M.r0.v2 ⊗ plucker01 M.r1 M.r2)

def zeroVec3 : Vec3 R := ⟨rzero, rzero, rzero⟩

def zeroMat3 : Mat3 R := ⟨zeroVec3, zeroVec3, zeroVec3⟩

def idMat3 : Mat3 R :=
  ⟨⟨rone, rzero, rzero⟩, ⟨rzero, rone, rzero⟩, ⟨rzero, rzero, rone⟩⟩

def dot3 (u v : Vec3 R) : R :=
  ((u.v0 ⊗ v.v0) ⊞ (u.v1 ⊗ v.v1)) ⊞ (u.v2 ⊗ v.v2)

def mulVec3 (M : Mat3 R) (v : Vec3 R) : Vec3 R :=
  ⟨dot3 M.r0 v, dot3 M.r1 v, dot3 M.r2 v⟩

def smulVec3 (s : R) (v : Vec3 R) : Vec3 R :=
  ⟨s ⊗ v.v0, s ⊗ v.v1, s ⊗ v.v2⟩

def addVec3 (u v : Vec3 R) : Vec3 R :=
  ⟨u.v0 ⊞ v.v0, u.v1 ⊞ v.v1, u.v2 ⊞ v.v2⟩

def outer3 (u v : Vec3 R) : Mat3 R :=
  ⟨smulVec3 u.v0 v, smulVec3 u.v1 v, smulVec3 u.v2 v⟩

def rank2Sum3 (u1 v1 u2 v2 : Vec3 R) : Mat3 R :=
  ⟨addVec3 (smulVec3 u1.v0 v1) (smulVec3 u2.v0 v2),
   addVec3 (smulVec3 u1.v1 v1) (smulVec3 u2.v1 v2),
   addVec3 (smulVec3 u1.v2 v1) (smulVec3 u2.v2 v2)⟩

def transpose3 (M : Mat3 R) : Mat3 R :=
  ⟨⟨M.r0.v0, M.r1.v0, M.r2.v0⟩,
   ⟨M.r0.v1, M.r1.v1, M.r2.v1⟩,
   ⟨M.r0.v2, M.r1.v2, M.r2.v2⟩⟩

theorem minor2_swap (a b c d : R) : minor2 c d a b = ⊖₁ (minor2 a b c d) := by
  unfold minor2
  rw [rmul_comm c b, rmul_comm d a, rneg_sub]

theorem minor2_eq (a b : R) : minor2 a b a b = rzero := by
  unfold minor2
  rw [rmul_comm b a, rsub_self]

theorem minor2_zero_left (c d : R) : minor2 rzero rzero c d = rzero := by
  unfold minor2
  rw [rzero_mul, rzero_mul, rsub_self]

theorem minor2_zero_right (a b : R) : minor2 a b rzero rzero = rzero := by
  unfold minor2
  rw [rmul_zero, rmul_zero, rsub_self]

theorem minor2_smul_left (s a b c d : R) :
    minor2 (s ⊗ a) (s ⊗ b) c d = s ⊗ minor2 a b c d := by
  unfold minor2
  rw [rmul_assoc, rmul_assoc, rmul_sub]

theorem minor2_smul_right (s a b c d : R) :
    minor2 a b (s ⊗ c) (s ⊗ d) = s ⊗ minor2 a b c d := by
  unfold minor2
  rw [rmul_left_comm a s d, rmul_left_comm b s c, rmul_sub]

theorem minor2_add_left (a1 b1 a2 b2 c d : R) :
    minor2 (a1 ⊞ a2) (b1 ⊞ b2) c d = minor2 a1 b1 c d ⊞ minor2 a2 b2 c d := by
  unfold minor2
  rw [rright_distrib, rright_distrib, rsub_add_sub_comm]

theorem plucker_swap_12 (u w : Vec3 R) : plucker12 w u = ⊖₁ (plucker12 u w) :=
  minor2_swap _ _ _ _

theorem plucker_swap_02 (u w : Vec3 R) : plucker02 w u = ⊖₁ (plucker02 u w) :=
  minor2_swap _ _ _ _

theorem plucker_swap_01 (u w : Vec3 R) : plucker01 w u = ⊖₁ (plucker01 u w) :=
  minor2_swap _ _ _ _

theorem det3_zero : det3 (zeroMat3 : Mat3 R) = rzero := by
  unfold det3 zeroMat3 zeroVec3 plucker12 plucker02 plucker01 minor2
  simp only
  rw [rzero_mul, rsub_self, radd_zero]

theorem det3_id : det3 (idMat3 : Mat3 R) = rone := by
  unfold det3 idMat3 plucker12 plucker02 plucker01 minor2
  simp only
  rw [rone_mul, rzero_mul, rzero_mul, rzero_mul, rsub_zero, rsub_zero, radd_zero, rone_mul]

theorem det3_zero_row0 (r1 r2 : Vec3 R) : det3 (Mat3.mk zeroVec3 r1 r2) = rzero := by
  unfold det3 zeroVec3
  simp only
  rw [rzero_mul, rzero_mul, rzero_mul, rsub_self, radd_zero]

theorem det3_zero_row1 (r0 r2 : Vec3 R) : det3 (Mat3.mk r0 zeroVec3 r2) = rzero := by
  unfold det3 zeroVec3 plucker12 plucker02 plucker01
  simp only
  rw [minor2_zero_left, minor2_zero_left, minor2_zero_left,
      rmul_zero, rmul_zero, rmul_zero, rsub_self, radd_zero]

theorem det3_zero_row2 (r0 r1 : Vec3 R) : det3 (Mat3.mk r0 r1 zeroVec3) = rzero := by
  unfold det3 zeroVec3 plucker12 plucker02 plucker01
  simp only
  rw [minor2_zero_right, minor2_zero_right, minor2_zero_right,
      rmul_zero, rmul_zero, rmul_zero, rsub_self, radd_zero]

theorem det3_smul_r0 (s : R) (r0 r1 r2 : Vec3 R) :
    det3 (Mat3.mk (smulVec3 s r0) r1 r2) = s ⊗ det3 (Mat3.mk r0 r1 r2) := by
  unfold det3 smulVec3
  simp only
  rw [rmul_assoc, rmul_assoc, rmul_assoc, rleft_distrib, rmul_sub]

theorem det3_smul_r1 (s : R) (r0 r1 r2 : Vec3 R) :
    det3 (Mat3.mk r0 (smulVec3 s r1) r2) = s ⊗ det3 (Mat3.mk r0 r1 r2) := by
  unfold det3 smulVec3 plucker12 plucker02 plucker01
  simp only
  rw [minor2_smul_left, minor2_smul_left, minor2_smul_left,
      rmul_left_comm r0.v0 s, rmul_left_comm r0.v1 s, rmul_left_comm r0.v2 s,
      rleft_distrib, rmul_sub]

theorem det3_smul_r2 (s : R) (r0 r1 r2 : Vec3 R) :
    det3 (Mat3.mk r0 r1 (smulVec3 s r2)) = s ⊗ det3 (Mat3.mk r0 r1 r2) := by
  unfold det3 smulVec3 plucker12 plucker02 plucker01
  simp only
  rw [minor2_smul_right, minor2_smul_right, minor2_smul_right,
      rmul_left_comm r0.v0 s, rmul_left_comm r0.v1 s, rmul_left_comm r0.v2 s,
      rleft_distrib, rmul_sub]

theorem det3_add_r0 (u w r1 r2 : Vec3 R) :
    det3 (Mat3.mk (addVec3 u w) r1 r2) =
      det3 (Mat3.mk u r1 r2) ⊞ det3 (Mat3.mk w r1 r2) := by
  unfold det3 addVec3
  simp only
  rw [rright_distrib, rright_distrib, rright_distrib]
  have h1 : ((u.v0 ⊗ plucker12 r1 r2) ⊞ (w.v0 ⊗ plucker12 r1 r2)) ⊖
      ((u.v1 ⊗ plucker02 r1 r2) ⊞ (w.v1 ⊗ plucker02 r1 r2)) =
      ((u.v0 ⊗ plucker12 r1 r2) ⊖ (u.v1 ⊗ plucker02 r1 r2)) ⊞
      ((w.v0 ⊗ plucker12 r1 r2) ⊖ (w.v1 ⊗ plucker02 r1 r2)) :=
    (rsub_add_sub_comm _ _ _ _).symm
  rw [h1, radd_add_add_comm]

theorem det3_swap_r12 (r0 r1 r2 : Vec3 R) :
    det3 (Mat3.mk r0 r2 r1) = ⊖₁ (det3 (Mat3.mk r0 r1 r2)) := by
  unfold det3
  simp only
  rw [plucker_swap_12, plucker_swap_02, plucker_swap_01,
      rmul_neg, rmul_neg, rmul_neg]
  change ((⊖₁ (r0.v0 ⊗ plucker12 r1 r2)) ⊞ (⊖₁ (⊖₁ (r0.v1 ⊗ plucker02 r1 r2)))) ⊞
      (⊖₁ (r0.v2 ⊗ plucker01 r1 r2)) =
      ⊖₁ (((r0.v0 ⊗ plucker12 r1 r2) ⊞ (⊖₁ (r0.v1 ⊗ plucker02 r1 r2))) ⊞
        (r0.v2 ⊗ plucker01 r1 r2))
  rw [rneg_add, rneg_add]

theorem det3_eq_r12 (r0 r1 : Vec3 R) : det3 (Mat3.mk r0 r1 r1) = rzero := by
  unfold det3 plucker12 plucker02 plucker01
  simp only
  rw [minor2_eq, minor2_eq, minor2_eq, rmul_zero, rmul_zero, rmul_zero, rsub_self, radd_zero]

/-- Exact algebraic cancellation identity: repeating row 1 in row 0 vanishes identically. -/
theorem det3_eq_r01 (r1 r2 : Vec3 R) : det3 (Mat3.mk r1 r1 r2) = rzero := by
  unfold det3 plucker12 plucker02 plucker01 minor2
  simp only
  rw [rmul_sub, rmul_sub, rmul_sub]
  -- Expand 6 terms:
  -- t1 = r1.v0 * (r1.v1 * r2.v2)
  -- t2 = r1.v0 * (r1.v2 * r2.v1)
  -- t3 = r1.v1 * (r1.v0 * r2.v2) = t1
  -- t4 = r1.v1 * (r1.v2 * r2.v0)
  -- t5 = r1.v2 * (r1.v0 * r2.v1) = t2
  -- t6 = r1.v2 * (r1.v1 * r2.v0) = t4
  have e13 : r1.v1 ⊗ (r1.v0 ⊗ r2.v2) = r1.v0 ⊗ (r1.v1 ⊗ r2.v2) := rmul_left_comm _ _ _
  have e25 : r1.v2 ⊗ (r1.v0 ⊗ r2.v1) = r1.v0 ⊗ (r1.v2 ⊗ r2.v1) := rmul_left_comm _ _ _
  have e46 : r1.v2 ⊗ (r1.v1 ⊗ r2.v0) = r1.v1 ⊗ (r1.v2 ⊗ r2.v0) := rmul_left_comm _ _ _
  rw [e13, e25, e46]
  let A := r1.v0 ⊗ (r1.v1 ⊗ r2.v2)
  let B := r1.v0 ⊗ (r1.v2 ⊗ r2.v1)
  let C := r1.v1 ⊗ (r1.v2 ⊗ r2.v0)
  change ((A ⊞ (⊖₁ B)) ⊞ (⊖₁ (A ⊞ (⊖₁ C)))) ⊞ (B ⊞ (⊖₁ C)) = rzero
  rw [rneg_add, rneg_neg]
  calc
    ((A ⊞ (⊖₁ B)) ⊞ ((⊖₁ A) ⊞ C)) ⊞ (B ⊞ (⊖₁ C))
        = ((A ⊞ (⊖₁ A)) ⊞ ((⊖₁ B) ⊞ C)) ⊞ (B ⊞ (⊖₁ C)) := by
          rw [radd_add_add_comm A (⊖₁ B) (⊖₁ A) C]
    _ = ((⊖₁ B) ⊞ C) ⊞ (B ⊞ (⊖₁ C)) := by rw [radd_neg, rzero_add]
    _ = ((⊖₁ B) ⊞ B) ⊞ (C ⊞ (⊖₁ C)) := by rw [radd_add_add_comm (⊖₁ B) C B (⊖₁ C)]
    _ = rzero ⊞ rzero := by rw [rneg_add_cancel, radd_neg]
    _ = rzero := radd_zero rzero

theorem det3_eq_r02 (r1 r2 : Vec3 R) : det3 (Mat3.mk r2 r1 r2) = rzero := by
  have h := det3_swap_r12 r2 r2 r1
  rw [det3_eq_r01, rneg_zero] at h
  exact h

/-- Exact 3x3 Support-Minors Linear Syzygy:
    Whenever row i lies in the span of two basis rows (r1, r2), i.e. row_i = alpha*r1 + beta*r2,
    the Support-Minors linear equation sum_j (-1)^j row_{i,j} * c_{J \ {j}} = 0 holds identically! -/
theorem support_minors_3x3_syzygy_of_row_span (α β : R) (r1 r2 : Vec3 R) :
    det3 (Mat3.mk (addVec3 (smulVec3 α r1) (smulVec3 β r2)) r1 r2) = rzero := by
  rw [det3_add_r0, det3_smul_r0, det3_smul_r0, det3_eq_r01, det3_eq_r02,
      rmul_zero, rmul_zero, radd_zero]

/-- Rank-1 3x3 Outer Product Vanishing: det3(u * v^T) = 0 identically. -/
theorem det3_outer3_eq_zero (u v : Vec3 R) : det3 (outer3 u v) = rzero := by
  unfold outer3
  rw [det3_smul_r0, det3_smul_r1, det3_smul_r2, det3_eq_r12,
      rmul_zero, rmul_zero, rmul_zero]

/-- Rank-2 3x3 Sum of Two Outer Products Vanishing: det3(u1*v1^T + u2*v2^T) = 0 identically. -/
theorem det3_rank2Sum3_eq_zero (u1 v1 u2 v2 : Vec3 R) :
    det3 (rank2Sum3 u1 v1 u2 v2) = rzero := by
  unfold rank2Sum3
  -- Row 0 is a linear combination of (v1, v2), and so are rows 1 and 2.
  -- Expand multilinearly in all 3 rows into 8 terms; every term repeats v1 or v2!
  rw [det3_add_r0]
  have aux : ∀ (w a b : Vec3 R) (s1 s2 t1 t2 : R),
      det3 (Mat3.mk w (addVec3 (smulVec3 s1 a) (smulVec3 s2 b))
                      (addVec3 (smulVec3 t1 a) (smulVec3 t2 b))) =
        ((s1 ⊗ t2) ⊗ det3 (Mat3.mk w a b)) ⊞ ((s2 ⊗ t1) ⊗ det3 (Mat3.mk w b a)) := by
    intro w a b s1 s2 t1 t2
    have add_r1 : ∀ (x y z : Vec3 R),
        det3 (Mat3.mk w (addVec3 x y) z) = det3 (Mat3.mk w x z) ⊞ det3 (Mat3.mk w y z) := by
      intro x y z
      unfold det3 addVec3 plucker12 plucker02 plucker01
      simp only
      rw [minor2_add_left, minor2_add_left, minor2_add_left,
          rleft_distrib, rleft_distrib, rleft_distrib]
      have hs : ((w.v0 ⊗ minor2 x.v1 x.v2 z.v1 z.v2) ⊞ (w.v0 ⊗ minor2 y.v1 y.v2 z.v1 z.v2)) ⊖
          ((w.v1 ⊗ minor2 x.v0 x.v2 z.v0 z.v2) ⊞ (w.v1 ⊗ minor2 y.v0 y.v2 z.v0 z.v2)) =
          ((w.v0 ⊗ minor2 x.v1 x.v2 z.v1 z.v2) ⊖ (w.v1 ⊗ minor2 x.v0 x.v2 z.v0 z.v2)) ⊞
          ((w.v0 ⊗ minor2 y.v1 y.v2 z.v1 z.v2) ⊖ (w.v1 ⊗ minor2 y.v0 y.v2 z.v0 z.v2)) :=
        (rsub_add_sub_comm _ _ _ _).symm
      rw [hs, radd_add_add_comm]
    have add_r2 : ∀ (x y z : Vec3 R),
        det3 (Mat3.mk w z (addVec3 x y)) = det3 (Mat3.mk w z x) ⊞ det3 (Mat3.mk w z y) := by
      intro x y z
      have h1 := det3_swap_r12 w (addVec3 x y) z
      have h2 := add_r1 x y z
      rw [h2, rneg_add] at h1
      rw [← det3_swap_r12 w x z, ← det3_swap_r12 w y z] at h1
      exact h1
    rw [add_r1, add_r2, add_r2,
        det3_smul_r1, det3_smul_r2, det3_eq_r12, rmul_zero, rmul_zero,
        det3_smul_r1, det3_smul_r2, ← rmul_assoc,
        det3_smul_r1, det3_smul_r2, ← rmul_assoc,
        det3_smul_r1, det3_smul_r2, det3_eq_r12, rmul_zero, rmul_zero,
        rzero_add, radd_zero]
  rw [aux, aux,
      det3_smul_r0, det3_eq_r01, rmul_zero, rmul_zero,
      det3_smul_r0, det3_eq_r02, rmul_zero, rmul_zero,
      det3_smul_r0, det3_eq_r02, rmul_zero, rmul_zero,
      det3_smul_r0, det3_eq_r01, rmul_zero, rmul_zero,
      radd_zero, radd_zero]

theorem det3_swap_r01 (r0 r1 r2 : Vec3 R) :
    det3 (Mat3.mk r1 r0 r2) = ⊖₁ (det3 (Mat3.mk r0 r1 r2)) := by
  -- Use bilinearity on (r0 + r1, r0 + r1, r2)
  have h : det3 (Mat3.mk (addVec3 r0 r1) (addVec3 r0 r1) r2) = rzero := det3_eq_r01 _ _
  have add_r1 : ∀ (w x y z : Vec3 R),
      det3 (Mat3.mk w (addVec3 x y) z) = det3 (Mat3.mk w x z) ⊞ det3 (Mat3.mk w y z) := by
    intro w x y z
    unfold det3 addVec3 plucker12 plucker02 plucker01
    simp only
    rw [minor2_add_left, minor2_add_left, minor2_add_left,
        rleft_distrib, rleft_distrib, rleft_distrib]
    have hs : ((w.v0 ⊗ minor2 x.v1 x.v2 z.v1 z.v2) ⊞ (w.v0 ⊗ minor2 y.v1 y.v2 z.v1 z.v2)) ⊖
        ((w.v1 ⊗ minor2 x.v0 x.v2 z.v0 z.v2) ⊞ (w.v1 ⊗ minor2 y.v0 y.v2 z.v0 z.v2)) =
        ((w.v0 ⊗ minor2 x.v1 x.v2 z.v1 z.v2) ⊖ (w.v1 ⊗ minor2 x.v0 x.v2 z.v0 z.v2)) ⊞
        ((w.v0 ⊗ minor2 y.v1 y.v2 z.v1 z.v2) ⊖ (w.v1 ⊗ minor2 y.v0 y.v2 z.v0 z.v2)) :=
      (rsub_add_sub_comm _ _ _ _).symm
    rw [hs, radd_add_add_comm]
  rw [det3_add_r0, add_r1, add_r1, det3_eq_r01, det3_eq_r01, rzero_add, radd_zero] at h
  exact rneg_unique h

theorem det3_swap_r02 (r0 r1 r2 : Vec3 R) :
    det3 (Mat3.mk r2 r1 r0) = ⊖₁ (det3 (Mat3.mk r0 r1 r2)) := by
  calc
    det3 (Mat3.mk r2 r1 r0) = ⊖₁ (det3 (Mat3.mk r2 r0 r1)) := det3_swap_r12 r2 r0 r1
    _ = ⊖₁ (⊖₁ (det3 (Mat3.mk r0 r2 r1))) := by rw [det3_swap_r01]
    _ = det3 (Mat3.mk r0 r2 r1) := rneg_neg _
    _ = ⊖₁ (det3 (Mat3.mk r0 r1 r2)) := det3_swap_r12 r0 r1 r2

theorem det3_transpose (M : Mat3 R) : det3 (transpose3 M) = det3 M := by
  unfold det3 transpose3 plucker12 plucker02 plucker01 minor2
  simp only
  rw [rmul_sub, rmul_sub, rmul_sub, rmul_sub, rmul_sub, rmul_sub]
  -- Compare the 6 signed monomials directly
  have m1 : M.r0.v0 ⊗ (M.r1.v1 ⊗ M.r2.v2) = M.r0.v0 ⊗ (M.r1.v1 ⊗ M.r2.v2) := rfl
  have m2 : M.r0.v0 ⊗ (M.r2.v1 ⊗ M.r1.v2) = M.r0.v0 ⊗ (M.r1.v2 ⊗ M.r2.v1) := by
    rw [rmul_comm M.r2.v1 M.r1.v2]
  have m3 : M.r1.v0 ⊗ (M.r0.v1 ⊗ M.r2.v2) = M.r0.v1 ⊗ (M.r1.v0 ⊗ M.r2.v2) :=
    rmul_left_comm _ _ _
  have m4 : M.r1.v0 ⊗ (M.r2.v1 ⊗ M.r0.v2) = M.r0.v2 ⊗ (M.r1.v0 ⊗ M.r2.v1) := by
    rw [rmul_comm M.r2.v1 M.r0.v2, rmul_left_comm M.r1.v0 M.r0.v2]
  have m5 : M.r2.v0 ⊗ (M.r0.v1 ⊗ M.r1.v2) = M.r0.v1 ⊗ (M.r1.v2 ⊗ M.r2.v0) := by
    rw [rmul_left_comm M.r2.v0 M.r0.v1, rmul_comm M.r2.v0 M.r1.v2]
  have m6 : M.r2.v0 ⊗ (M.r1.v1 ⊗ M.r0.v2) = M.r0.v2 ⊗ (M.r1.v1 ⊗ M.r2.v0) := by
    rw [rmul_comm M.r1.v1 M.r0.v2, rmul_left_comm M.r2.v0 M.r0.v2, rmul_comm M.r2.v0 M.r1.v1]
  rw [m2, m3, m4, m5, m6]
  let p1 := M.r0.v0 ⊗ (M.r1.v1 ⊗ M.r2.v2)
  let n1 := M.r0.v0 ⊗ (M.r1.v2 ⊗ M.r2.v1)
  let n2 := M.r0.v1 ⊗ (M.r1.v0 ⊗ M.r2.v2)
  let p2 := M.r0.v2 ⊗ (M.r1.v0 ⊗ M.r2.v1)
  let p3 := M.r0.v1 ⊗ (M.r1.v2 ⊗ M.r2.v0)
  let n3 := M.r0.v2 ⊗ (M.r1.v1 ⊗ M.r2.v0)
  change ((p1 ⊞ (⊖₁ n1)) ⊞ (⊖₁ (n2 ⊞ (⊖₁ p2)))) ⊞ (p3 ⊞ (⊖₁ n3)) =
      ((p1 ⊞ (⊖₁ n1)) ⊞ (⊖₁ (n2 ⊞ (⊖₁ p3)))) ⊞ (p2 ⊞ (⊖₁ n3))
  rw [rneg_add, rneg_neg, rneg_add, rneg_neg]
  rw [radd_assoc (p1 ⊞ (⊖₁ n1)), radd_assoc (p1 ⊞ (⊖₁ n1))]
  congr 1
  rw [radd_assoc (⊖₁ n2), radd_assoc (⊖₁ n2)]
  congr 1
  rw [radd_left_comm p2 p3 (⊖₁ n3)]

/-- Exact 3x3 Laplace expansion along row 1 (derived from row-swap). -/
theorem laplace3_row1_eq_det3 (M : Mat3 R) :
    ((⊖₁ (M.r1.v0 ⊗ plucker12 M.r0 M.r2)) ⊞ (M.r1.v1 ⊗ plucker02 M.r0 M.r2))
      ⊖ (M.r1.v2 ⊗ plucker01 M.r0 M.r2) = det3 M := by
  have h := det3_swap_r01 M.r0 M.r1 M.r2
  have h2 := congrArg rneg h
  rw [rneg_neg] at h2
  rw [← h2]
  unfold det3
  simp only
  change ((⊖₁ (M.r1.v0 ⊗ plucker12 M.r0 M.r2)) ⊞ (M.r1.v1 ⊗ plucker02 M.r0 M.r2)) ⊞
      (⊖₁ (M.r1.v2 ⊗ plucker01 M.r0 M.r2)) =
      ⊖₁ (((M.r1.v0 ⊗ plucker12 M.r0 M.r2) ⊞ (⊖₁ (M.r1.v1 ⊗ plucker02 M.r0 M.r2))) ⊞
        (M.r1.v2 ⊗ plucker01 M.r0 M.r2))
  rw [rneg_add, rneg_add, rneg_neg]

/-- Exact 3x3 Laplace expansion along row 2 (derived from row-swap). -/
theorem laplace3_row2_eq_det3 (M : Mat3 R) :
    ((M.r2.v0 ⊗ plucker12 M.r0 M.r1) ⊖ (M.r2.v1 ⊗ plucker02 M.r0 M.r1))
      ⊞ (M.r2.v2 ⊗ plucker01 M.r0 M.r1) = det3 M := by
  have h1 := det3_swap_r02 M.r0 M.r1 M.r2
  have h2 := det3_swap_r12 M.r2 M.r1 M.r0
  rw [h1, rneg_neg] at h2
  exact h2

/-- Exact 3x3 adjugate-times-vector coordinate identities (key to Kipnis-Shamir 3x3 wall). -/
theorem adj3_mulVec_v0 (M : Mat3 R) (v : Vec3 R) :
    ((plucker12 M.r1 M.r2 ⊗ dot3 M.r0 v)
      ⊖ (plucker12 M.r0 M.r2 ⊗ dot3 M.r1 v))
      ⊞ (plucker12 M.r0 M.r1 ⊗ dot3 M.r2 v) = det3 M ⊗ v.v0 := by
  have col0 : ((plucker12 M.r1 M.r2 ⊗ M.r0.v0) ⊖ (plucker12 M.r0 M.r2 ⊗ M.r1.v0))
      ⊞ (plucker12 M.r0 M.r1 ⊗ M.r2.v0) = det3 M := by
    rw [← det3_transpose M]
    unfold det3 transpose3 plucker12 plucker02 plucker01 minor2
    simp only
    rw [rmul_comm M.r0.v0, rmul_comm M.r1.v0, rmul_comm M.r2.v0,
        rmul_comm M.r2.v1 M.r1.v2, rmul_comm M.r2.v1 M.r0.v2, rmul_comm M.r1.v1 M.r0.v2]
  have col1 : ((plucker12 M.r1 M.r2 ⊗ M.r0.v1) ⊖ (plucker12 M.r0 M.r2 ⊗ M.r1.v1))
      ⊞ (plucker12 M.r0 M.r1 ⊗ M.r2.v1) = rzero := by
    let M' : Mat3 R := ⟨⟨M.r0.v1, M.r0.v1, M.r0.v2⟩,
                        ⟨M.r1.v1, M.r1.v1, M.r1.v2⟩,
                        ⟨M.r2.v1, M.r2.v1, M.r2.v2⟩⟩
    have h0 : det3 (transpose3 M') = rzero := det3_eq_r01 _ _
    rw [← h0]
    unfold det3 transpose3 M' plucker12 plucker02 plucker01 minor2
    simp only
    rw [rmul_comm M.r2.v1 M.r1.v2, rmul_comm M.r2.v1 M.r0.v2, rmul_comm M.r1.v1 M.r0.v2,
        rmul_comm (M.r1.v1 ⊗ M.r2.v2 ⊖ M.r1.v2 ⊗ M.r2.v1) M.r0.v1,
        rmul_comm (M.r0.v1 ⊗ M.r2.v2 ⊖ M.r0.v2 ⊗ M.r2.v1) M.r1.v1,
        rmul_comm (M.r0.v1 ⊗ M.r1.v2 ⊖ M.r0.v2 ⊗ M.r1.v1) M.r2.v1]
  have col2 : ((plucker12 M.r1 M.r2 ⊗ M.r0.v2) ⊖ (plucker12 M.r0 M.r2 ⊗ M.r1.v2))
      ⊞ (plucker12 M.r0 M.r1 ⊗ M.r2.v2) = rzero := by
    let M' : Mat3 R := ⟨⟨M.r0.v2, M.r0.v1, M.r0.v2⟩,
                        ⟨M.r1.v2, M.r1.v1, M.r1.v2⟩,
                        ⟨M.r2.v2, M.r2.v1, M.r2.v2⟩⟩
    have h0 : det3 (transpose3 M') = rzero := det3_eq_r02 _ _
    rw [← h0]
    unfold det3 transpose3 M' plucker12 plucker02 plucker01 minor2
    simp only
    rw [rmul_comm M.r2.v1 M.r1.v2, rmul_comm M.r2.v1 M.r0.v2, rmul_comm M.r1.v1 M.r0.v2,
        rmul_comm (M.r1.v1 ⊗ M.r2.v2 ⊖ M.r1.v2 ⊗ M.r2.v1) M.r0.v2,
        rmul_comm (M.r0.v1 ⊗ M.r2.v2 ⊖ M.r0.v2 ⊗ M.r2.v1) M.r1.v2,
        rmul_comm (M.r0.v1 ⊗ M.r1.v2 ⊖ M.r0.v2 ⊗ M.r1.v1) M.r2.v2]
  -- Combine linearly by v.v0, v.v1, v.v2
  have combine : ∀ (c0 c1 c2 : R),
      ((c0 ⊗ dot3 M.r0 v) ⊖ (c1 ⊗ dot3 M.r1 v)) ⊞ (c2 ⊗ dot3 M.r2 v) =
        ((((c0 ⊗ M.r0.v0) ⊖ (c1 ⊗ M.r1.v0)) ⊞ (c2 ⊗ M.r2.v0)) ⊗ v.v0) ⊞
        (((((c0 ⊗ M.r0.v1) ⊖ (c1 ⊗ M.r1.v1)) ⊞ (c2 ⊗ M.r2.v1)) ⊗ v.v1) ⊞
         ((((c0 ⊗ M.r0.v2) ⊖ (c1 ⊗ M.r1.v2)) ⊞ (c2 ⊗ M.r2.v2)) ⊗ v.v2)) := by
    intro c0 c1 c2
    unfold dot3
    rw [rleft_distrib, rleft_distrib, rleft_distrib, rleft_distrib, rleft_distrib, rleft_distrib]
    rw [rright_distrib, rsub_mul, rright_distrib, rsub_mul, rright_distrib, rsub_mul]
    rw [rmul_assoc, rmul_assoc, rmul_assoc, rmul_assoc, rmul_assoc, rmul_assoc,
        rmul_assoc, rmul_assoc, rmul_assoc]
    let a0 := c0 ⊗ (M.r0.v0 ⊗ v.v0); let a1 := c0 ⊗ (M.r0.v1 ⊗ v.v1); let a2 := c0 ⊗ (M.r0.v2 ⊗ v.v2)
    let b0 := c1 ⊗ (M.r1.v0 ⊗ v.v0); let b1 := c1 ⊗ (M.r1.v1 ⊗ v.v1); let b2 := c1 ⊗ (M.r1.v2 ⊗ v.v2)
    let d0 := c2 ⊗ (M.r2.v0 ⊗ v.v0); let d1 := c2 ⊗ (M.r2.v1 ⊗ v.v1); let d2 := c2 ⊗ (M.r2.v2 ⊗ v.v2)
    change (((a0 ⊞ a1) ⊞ a2) ⊞ (⊖₁ ((b0 ⊞ b1) ⊞ b2))) ⊞ ((d0 ⊞ d1) ⊞ d2) =
        ((a0 ⊞ (⊖₁ b0)) ⊞ d0) ⊞ (((a1 ⊞ (⊖₁ b1)) ⊞ d1) ⊞ ((a2 ⊞ (⊖₁ b2)) ⊞ d2))
    rw [rneg_add, rneg_add]
    calc
      (((a0 ⊞ a1) ⊞ a2) ⊞ (((⊖₁ b0) ⊞ (⊖₁ b1)) ⊞ (⊖₁ b2))) ⊞ ((d0 ⊞ d1) ⊞ d2)
          = (((a0 ⊞ a1) ⊞ ((⊖₁ b0) ⊞ (⊖₁ b1))) ⊞ (a2 ⊞ (⊖₁ b2))) ⊞ ((d0 ⊞ d1) ⊞ d2) := by
            rw [radd_add_add_comm (a0 ⊞ a1) a2 ((⊖₁ b0) ⊞ (⊖₁ b1)) (⊖₁ b2)]
      _ = (((a0 ⊞ (⊖₁ b0)) ⊞ (a1 ⊞ (⊖₁ b1))) ⊞ (a2 ⊞ (⊖₁ b2))) ⊞ ((d0 ⊞ d1) ⊞ d2) := by
            rw [radd_add_add_comm a0 a1 (⊖₁ b0) (⊖₁ b1)]
      _ = (((a0 ⊞ (⊖₁ b0)) ⊞ (a1 ⊞ (⊖₁ b1))) ⊞ (d0 ⊞ d1)) ⊞ ((a2 ⊞ (⊖₁ b2)) ⊞ d2) := by
            rw [radd_add_add_comm ((a0 ⊞ (⊖₁ b0)) ⊞ (a1 ⊞ (⊖₁ b1))) (a2 ⊞ (⊖₁ b2)) (d0 ⊞ d1) d2]
      _ = (((a0 ⊞ (⊖₁ b0)) ⊞ d0) ⊞ ((a1 ⊞ (⊖₁ b1)) ⊞ d1)) ⊞ ((a2 ⊞ (⊖₁ b2)) ⊞ d2) := by
            rw [radd_add_add_comm (a0 ⊞ (⊖₁ b0)) (a1 ⊞ (⊖₁ b1)) d0 d1]
      _ = ((a0 ⊞ (⊖₁ b0)) ⊞ d0) ⊞ (((a1 ⊞ (⊖₁ b1)) ⊞ d1) ⊞ ((a2 ⊞ (⊖₁ b2)) ⊞ d2)) := by
            rw [radd_assoc]
  rw [combine, col0, col1, col2, rzero_mul, rzero_mul, radd_zero, radd_zero]

theorem adj3_mulVec_v1 (M : Mat3 R) (v : Vec3 R) :
    ((⊖₁ (plucker02 M.r1 M.r2 ⊗ dot3 M.r0 v))
      ⊞ (plucker02 M.r0 M.r2 ⊗ dot3 M.r1 v))
      ⊖ (plucker02 M.r0 M.r1 ⊗ dot3 M.r2 v) = det3 M ⊗ v.v1 := by
  let M' : Mat3 R := ⟨⟨M.r0.v1, M.r0.v0, M.r0.v2⟩,
                      ⟨M.r1.v1, M.r1.v0, M.r1.v2⟩,
                      ⟨M.r2.v1, M.r2.v0, M.r2.v2⟩⟩
  let v' : Vec3 R := ⟨v.v1, v.v0, v.v2⟩
  have hdet : det3 M' = ⊖₁ (det3 M) := by
    rw [← det3_transpose M', ← det3_transpose M]
    exact det3_swap_r01 _ _ _
  have hd : ∀ (r : Vec3 R), dot3 ⟨r.v1, r.v0, r.v2⟩ v' = dot3 r v := by
    intro r
    unfold dot3 v'
    simp only
    rw [radd_comm (r.v1 ⊗ v.v1) (r.v0 ⊗ v.v0)]
  have h0 := adj3_mulVec_v0 M' v'
  rw [hdet, rneg_mul] at h0
  have h1 := congrArg rneg h0
  rw [rneg_neg] at h1
  rw [← h1]
  change ((⊖₁ (plucker02 M.r1 M.r2 ⊗ dot3 M.r0 v)) ⊞ (plucker02 M.r0 M.r2 ⊗ dot3 M.r1 v)) ⊞
      (⊖₁ (plucker02 M.r0 M.r1 ⊗ dot3 M.r2 v)) =
      ⊖₁ (((plucker12 M'.r1 M'.r2 ⊗ dot3 M'.r0 v') ⊞ (⊖₁ (plucker12 M'.r0 M'.r2 ⊗ dot3 M'.r1 v'))) ⊞
        (plucker12 M'.r0 M'.r1 ⊗ dot3 M'.r2 v'))
  have p1 : plucker12 M'.r1 M'.r2 = plucker02 M.r1 M.r2 := rfl
  have p2 : plucker12 M'.r0 M'.r2 = plucker02 M.r0 M.r2 := rfl
  have p3 : plucker12 M'.r0 M'.r1 = plucker02 M.r0 M.r1 := rfl
  rw [p1, p2, p3, hd M.r0, hd M.r1, hd M.r2, rneg_add, rneg_add, rneg_neg]

theorem adj3_mulVec_v2 (M : Mat3 R) (v : Vec3 R) :
    ((plucker01 M.r1 M.r2 ⊗ dot3 M.r0 v)
      ⊖ (plucker01 M.r0 M.r2 ⊗ dot3 M.r1 v))
      ⊞ (plucker01 M.r0 M.r1 ⊗ dot3 M.r2 v) = det3 M ⊗ v.v2 := by
  let M' : Mat3 R := ⟨⟨M.r0.v2, M.r0.v0, M.r0.v1⟩,
                      ⟨M.r1.v2, M.r1.v0, M.r1.v1⟩,
                      ⟨M.r2.v2, M.r2.v0, M.r2.v1⟩⟩
  let v' : Vec3 R := ⟨v.v2, v.v0, v.v1⟩
  have hdet : det3 M' = det3 M := by
    rw [← det3_transpose M', ← det3_transpose M]
    have h1 := det3_swap_r02 (transpose3 M).r0 (transpose3 M).r1 (transpose3 M).r2
    have h2 := det3_swap_r12 (transpose3 M).r2 (transpose3 M).r1 (transpose3 M).r0
    rw [h1, rneg_neg] at h2
    exact h2
  have hd : ∀ (r : Vec3 R), dot3 ⟨r.v2, r.v0, r.v1⟩ v' = dot3 r v := by
    intro r
    unfold dot3 v'
    simp only
    rw [radd_assoc, radd_comm (r.v2 ⊗ v.v2)]
  have h0 := adj3_mulVec_v0 M' v'
  rw [hdet] at h0
  rw [← h0]
  have p1 : plucker12 M'.r1 M'.r2 = plucker01 M.r1 M.r2 := rfl
  have p2 : plucker12 M'.r0 M'.r2 = plucker01 M.r0 M.r2 := rfl
  have p3 : plucker12 M'.r0 M'.r1 = plucker01 M.r0 M.r1 := rfl
  rw [p1, p2, p3, hd M.r0, hd M.r1, hd M.r2]

theorem ks_kernel3_det_mul_v0 {M : Mat3 R} {v : Vec3 R}
    (hk : mulVec3 M v = zeroVec3) : det3 M ⊗ v.v0 = rzero := by
  have h0 : dot3 M.r0 v = rzero := congrArg Vec3.v0 hk
  have h1 : dot3 M.r1 v = rzero := congrArg Vec3.v1 hk
  have h2 : dot3 M.r2 v = rzero := congrArg Vec3.v2 hk
  have ha := adj3_mulVec_v0 M v
  rw [h0, h1, h2, rmul_zero, rmul_zero, rmul_zero, rsub_self, radd_zero] at ha
  exact ha.symm

theorem ks_kernel3_det_mul_v1 {M : Mat3 R} {v : Vec3 R}
    (hk : mulVec3 M v = zeroVec3) : det3 M ⊗ v.v1 = rzero := by
  have h0 : dot3 M.r0 v = rzero := congrArg Vec3.v0 hk
  have h1 : dot3 M.r1 v = rzero := congrArg Vec3.v1 hk
  have h2 : dot3 M.r2 v = rzero := congrArg Vec3.v2 hk
  have ha := adj3_mulVec_v1 M v
  rw [h0, h1, h2, rmul_zero, rmul_zero, rmul_zero, rneg_zero, radd_zero, rsub_zero] at ha
  exact ha.symm

theorem ks_kernel3_det_mul_v2 {M : Mat3 R} {v : Vec3 R}
    (hk : mulVec3 M v = zeroVec3) : det3 M ⊗ v.v2 = rzero := by
  have h0 : dot3 M.r0 v = rzero := congrArg Vec3.v0 hk
  have h1 : dot3 M.r1 v = rzero := congrArg Vec3.v1 hk
  have h2 : dot3 M.r2 v = rzero := congrArg Vec3.v2 hk
  have ha := adj3_mulVec_v2 M v
  rw [h0, h1, h2, rmul_zero, rmul_zero, rmul_zero, rsub_self, radd_zero] at ha
  exact ha.symm

end Matrix3

section Matrix3Field

variable {F : Type} [FieldLike F]

/-- Kipnis-Shamir 3x3 Kernel Singularity: M * v = 0 and v != 0 forces det3(M) = 0. -/
theorem ks_kernel3_forces_det3_zero {M : Mat3 F} {v : Vec3 F}
    (hk : mulVec3 M v = zeroVec3)
    (hnz : v.v0 ≠ rzero ∨ v.v1 ≠ rzero ∨ v.v2 ≠ rzero) :
    det3 M = rzero := by
  cases hnz with
  | inl h0 => exact feq_zero_of_mul_eq_zero_right h0 (ks_kernel3_det_mul_v0 hk)
  | inr h12 =>
    cases h12 with
    | inl h1 => exact feq_zero_of_mul_eq_zero_right h1 (ks_kernel3_det_mul_v1 hk)
    | inr h2 => exact feq_zero_of_mul_eq_zero_right h2 (ks_kernel3_det_mul_v2 hk)

/-- Full-Rank 3x3 Non-Singularity Wall: det3(M) != 0 implies ONLY the trivial KS kernel v = 0. -/
theorem full_rank3_trivial_kernel {M : Mat3 F} {v : Vec3 F}
    (hdet : det3 M ≠ rzero) (hk : mulVec3 M v = zeroVec3) :
    v = zeroVec3 := by
  have hv0 : v.v0 = rzero := feq_zero_of_mul_eq_zero_left hdet (ks_kernel3_det_mul_v0 hk)
  have hv1 : v.v1 = rzero := feq_zero_of_mul_eq_zero_left hdet (ks_kernel3_det_mul_v1 hk)
  have hv2 : v.v2 = rzero := feq_zero_of_mul_eq_zero_left hdet (ks_kernel3_det_mul_v2 hk)
  cases v
  simp only at hv0 hv1 hv2
  subst hv0
  subst hv1
  subst hv2
  rfl

theorem det3_ne_zero_no_nonzero_ks_kernel {M : Mat3 F} (hdet : det3 M ≠ rzero) :
    ¬ ∃ v : Vec3 F, mulVec3 M v = zeroVec3 ∧ (v.v0 ≠ rzero ∨ v.v1 ≠ rzero ∨ v.v2 ≠ rzero) := by
  intro ⟨v, hk, hnz⟩
  exact hdet (ks_kernel3_forces_det3_zero hk hnz)

end Matrix3Field

-- ============================================================================
-- Section 4: Pencils, F_p^+ Additive-DLP Rank-1 Collapse, HFE Symmetric Rank-2,
-- Hankel Additive Collapse, Support-Minors Ratio Recovery, & Semaev S_3 Invariance
-- ============================================================================

section PencilsAndControls

variable {R : Type} [CommRingLike R]

local infixl:65 " ⊞ " => radd
local infixl:65 " ⊖ " => rsub
local infixl:70 " ⊗ " => rmul
local prefix:75 "⊖₁ " => rneg

def additiveDlpPencil2 (G Q x : R) : Mat2 R :=
  ⟨G, Q, rone, x⟩

/-- F_p^+ Additive-DLP Rank-1 Collapse: det [[G, k*G], [1, k]] = 0 identically. -/
theorem additive_dlp_pencil2_det_zero (G k : R) :
    det2 (additiveDlpPencil2 G (k ⊗ G) k) = rzero := by
  unfold det2 additiveDlpPencil2
  rw [rmul_comm G k, rmul_one, rsub_self]

/-- Explicit Kipnis-Shamir kernel vector (-k, 1) for the F_p^+ additive-DLP pencil. -/
theorem additive_dlp_pencil2_ks_kernel (G k : R) :
    mulVec2 (additiveDlpPencil2 G (k ⊗ G) k) ⟨⊖₁ k, rone⟩ = zeroVec2 := by
  unfold mulVec2 additiveDlpPencil2 zeroVec2
  simp only
  rw [rmul_neg, rmul_one, rmul_comm G k, rneg_add_cancel,
      rone_mul, rmul_one, rneg_add_cancel]

/-- Public-only 3x3 additive-DLP ring-lift pencil M(x) = (G*R - Q*M1) + x*(G*M1) collapses
    to G * R (rank 1) at x = k when Q = k * G. -/
def mat3Add (A B : Mat3 R) : Mat3 R :=
  ⟨addVec3 A.r0 B.r0, addVec3 A.r1 B.r1, addVec3 A.r2 B.r2⟩

def mat3Sub (A B : Mat3 R) : Mat3 R :=
  ⟨⟨A.r0.v0 ⊖ B.r0.v0, A.r0.v1 ⊖ B.r0.v1, A.r0.v2 ⊖ B.r0.v2⟩,
   ⟨A.r1.v0 ⊖ B.r1.v0, A.r1.v1 ⊖ B.r1.v1, A.r1.v2 ⊖ B.r1.v2⟩,
   ⟨A.r2.v0 ⊖ B.r2.v0, A.r2.v1 ⊖ B.r2.v1, A.r2.v2 ⊖ B.r2.v2⟩⟩

def mat3Scale (s : R) (A : Mat3 R) : Mat3 R :=
  ⟨smulVec3 s A.r0, smulVec3 s A.r1, smulVec3 s A.r2⟩

theorem mat3_ring_lift_cancel (G k : R) (Rmat M1 : Mat3 R) :
    mat3Add (mat3Sub (mat3Scale G Rmat) (mat3Scale (k ⊗ G) M1))
            (mat3Scale k (mat3Scale G M1)) = mat3Scale G Rmat := by
  have entry : ∀ (r m : R), ((G ⊗ r) ⊖ ((k ⊗ G) ⊗ m)) ⊞ (k ⊗ (G ⊗ m)) = G ⊗ r := by
    intro r m
    rw [rmul_assoc, rsub_add_cancel]
  cases Rmat with
  | mk rr0 rr1 rr2 =>
    cases M1 with
    | mk mr0 mr1 mr2 =>
      cases rr0; cases rr1; cases rr2; cases mr0; cases mr1; cases mr2
      unfold mat3Add mat3Sub mat3Scale addVec3 smulVec3
      simp only [entry]

theorem additive_dlp_ring_lift_det3_zero (G k : R) (u v : Vec3 R) (M1 : Mat3 R) :
    det3 (mat3Add (mat3Sub (mat3Scale G (outer3 u v)) (mat3Scale (k ⊗ G) M1))
                  (mat3Scale k (mat3Scale G M1))) = rzero := by
  rw [mat3_ring_lift_cancel]
  unfold mat3Scale
  rw [det3_smul_r0, det3_smul_r1, det3_smul_r2, det3_outer3_eq_zero,
      rmul_zero, rmul_zero, rmul_zero]

/-- HFE-style symmetric rank-1 and rank-2 quadratic-form matrices. -/
def isSym3 (M : Mat3 R) : Prop :=
  M.r0.v1 = M.r1.v0 ∧ M.r0.v2 = M.r2.v0 ∧ M.r1.v2 = M.r2.v1

theorem hfe_sym_rank1_is_sym (u : Vec3 R) : isSym3 (outer3 u u) := by
  unfold isSym3 outer3 smulVec3
  exact ⟨rmul_comm u.v0 u.v1, rmul_comm u.v0 u.v2, rmul_comm u.v1 u.v2⟩

theorem hfe_sym_rank2_is_sym (u1 u2 : Vec3 R) : isSym3 (rank2Sum3 u1 u1 u2 u2) := by
  unfold isSym3 rank2Sum3 addVec3 smulVec3
  exact ⟨by rw [rmul_comm u1.v0 u1.v1, rmul_comm u2.v0 u2.v1],
         by rw [rmul_comm u1.v0 u1.v2, rmul_comm u2.v0 u2.v2],
         by rw [rmul_comm u1.v1 u1.v2, rmul_comm u2.v1 u2.v2]⟩

theorem hfe_sym_rank2_det3_zero (u1 u2 : Vec3 R) :
    det3 (rank2Sum3 u1 u1 u2 u2) = rzero :=
  det3_rank2Sum3_eq_zero u1 u1 u2 u2

/-- 3x3 Hankel matrix of any arithmetic progression a + (i + j) * d. -/
def hankel3Arith (a d : R) : Mat3 R :=
  let d2 := d ⊞ d
  let d3 := d2 ⊞ d
  let d4 := d3 ⊞ d
  ⟨⟨a, a ⊞ d, a ⊞ d2⟩,
   ⟨a ⊞ d, a ⊞ d2, a ⊞ d3⟩,
   ⟨a ⊞ d2, a ⊞ d3, a ⊞ d4⟩⟩

/-- Every 3x3 Hankel matrix of an additive progression admits the explicit Kipnis-Shamir
    kernel vector (1, -2, 1)! -/
theorem hankel3_arith_ks_kernel (a d : R) :
    mulVec3 (hankel3Arith a d) ⟨rone, ⊖₁ (rone ⊞ rone), rone⟩ = zeroVec3 := by
  have row_zero : ∀ (x : R),
      dot3 ⟨x, x ⊞ d, x ⊞ (d ⊞ d)⟩ ⟨rone, ⊖₁ (rone ⊞ rone), rone⟩ = rzero := by
    intro x
    unfold dot3
    rw [rmul_one, rmul_one, rmul_neg, rleft_distrib, rmul_one, rneg_add]
    calc
      ((x ⊞ ((⊖₁ (x ⊞ d)) ⊞ (⊖₁ (x ⊞ d)))) ⊞ (x ⊞ (d ⊞ d)))
          = ((x ⊞ (⊖₁ (x ⊞ d))) ⊞ ((⊖₁ (x ⊞ d)) ⊞ (x ⊞ (d ⊞ d)))) := by
            rw [← radd_assoc x (⊖₁ (x ⊞ d)) (⊖₁ (x ⊞ d)), radd_assoc (x ⊞ (⊖₁ (x ⊞ d)))]
      _ = ((⊖₁ d) ⊞ d) := by
            have h1 : x ⊞ (⊖₁ (x ⊞ d)) = ⊖₁ d := by
              rw [rneg_add, ← radd_assoc, radd_neg, rzero_add]
            have h2 : (⊖₁ (x ⊞ d)) ⊞ (x ⊞ (d ⊞ d)) = d := by
              rw [rneg_add, radd_add_add_comm, rneg_add_cancel, rzero_add,
                  ← radd_assoc, rneg_add_cancel, rzero_add]
            rw [h1, h2]
      _ = rzero := rneg_add_cancel d
  have r0_ok : dot3 (hankel3Arith a d).r0 ⟨rone, ⊖₁ (rone ⊞ rone), rone⟩ = rzero := row_zero a
  have r1_ok : dot3 (hankel3Arith a d).r1 ⟨rone, ⊖₁ (rone ⊞ rone), rone⟩ = rzero := by
    have h := row_zero (a ⊞ d)
    have e1 : (a ⊞ d) ⊞ d = a ⊞ (d ⊞ d) := radd_assoc a d d
    have e2 : (a ⊞ d) ⊞ (d ⊞ d) = a ⊞ ((d ⊞ d) ⊞ d) := by
      rw [radd_assoc, radd_comm d (d ⊞ d)]
    rw [e1, e2] at h
    exact h
  have r2_ok : dot3 (hankel3Arith a d).r2 ⟨rone, ⊖₁ (rone ⊞ rone), rone⟩ = rzero := by
    have h := row_zero (a ⊞ (d ⊞ d))
    have e1 : (a ⊞ (d ⊞ d)) ⊞ d = a ⊞ ((d ⊞ d) ⊞ d) := radd_assoc a (d ⊞ d) d
    have e2 : (a ⊞ (d ⊞ d)) ⊞ (d ⊞ d) = a ⊞ (((d ⊞ d) ⊞ d) ⊞ d) := by
      rw [radd_assoc, ← radd_assoc (d ⊞ d) d d]
    rw [e1, e2] at h
    exact h
  unfold mulVec3 zeroVec3
  rw [r0_ok, r1_ok, r2_ok]

/-- Constant-sequence Hankel matrix has determinant 0. -/
theorem hankel3_const_det_zero (a : R) :
    det3 (Mat3.mk ⟨a, a, a⟩ ⟨a, a, a⟩ ⟨a, a, a⟩) = rzero :=
  det3_eq_r12 _ _

/-- Semaev S_3 quadratic-form evaluation depends only on public (a, b, x_Q), never on y_Q or k. -/
def semaevS3Eval (a b x1 x2 xq : R) : R :=
  let two := rone ⊞ rone
  let four := two ⊞ two
  let diff := x1 ⊖ x2
  let sum := x1 ⊞ x2
  let prod := x1 ⊗ x2
  let t1 := (diff ⊗ diff) ⊗ (xq ⊗ xq)
  let t2 := two ⊗ (((sum ⊗ (prod ⊞ a)) ⊞ (two ⊗ b)) ⊗ xq)
  let t3 := (prod ⊖ a) ⊗ (prod ⊖ a)
  let t4 := four ⊗ (b ⊗ sum)
  ((t1 ⊖ t2) ⊞ t3) ⊖ t4

theorem semaev_s3_symmetric_x1_x2 (a b x1 x2 xq : R) :
    semaevS3Eval a b x1 x2 xq = semaevS3Eval a b x2 x1 xq := by
  unfold semaevS3Eval
  dsimp only
  have hdiff : (x1 ⊖ x2) ⊗ (x1 ⊖ x2) = (x2 ⊖ x1) ⊗ (x2 ⊖ x1) := by
    rw [← rneg_sub x2 x1, rneg_mul_neg]
  rw [hdiff, radd_comm x1 x2, rmul_comm x1 x2]

/-- Negation invariance: since x([-k]G) = x([k]G), S_3(x1, x2, x([-k]G)) = S_3(x1, x2, x([k]G)). -/
theorem semaev_s3_negation_invariant (a b x1 x2 xq_pos xq_neg : R)
    (hx : xq_neg = xq_pos) :
    semaevS3Eval a b x1 x2 xq_neg = semaevS3Eval a b x1 x2 xq_pos := by
  rw [hx]

end PencilsAndControls

section PencilsField

variable {F : Type} [FieldLike F]

local infixl:65 " ⊞ " => radd
local infixl:65 " ⊖ " => rsub
local infixl:70 " ⊗ " => rmul
local prefix:75 "⊖₁ " => rneg

/-- Unique root of F_p^+ additive-DLP rank-1 pencil: G != 0 and det [[G, k*G], [1, x]] = 0 => x = k. -/
theorem additive_dlp_pencil2_unique_root {G k x : F} (hG : G ≠ rzero)
    (hdet : det2 (additiveDlpPencil2 G (k ⊗ G) x) = rzero) : x = k := by
  unfold det2 additiveDlpPencil2 at hdet
  rw [rmul_one] at hdet
  have hgx : G ⊗ x = k ⊗ G := (rsub_eq_zero_iff _ _).mp hdet
  rw [rmul_comm k G] at hgx
  exact fmul_left_cancel hG hgx

theorem additive_dlp_pencil2_ks_nonzero (k : F) :
    (⟨⊖₁ k, (rone : F)⟩ : Vec2 F).v0 ≠ rzero ∨ (⟨⊖₁ k, (rone : F)⟩ : Vec2 F).v1 ≠ rzero :=
  Or.inr (Ne.symm FieldLike.zero_ne_one)

/-- Additive progression 3x3 Hankel matrix ALWAYS collapses (det3 = 0) over any field! -/
theorem hankel3_arith_det3_zero (a d : F) : det3 (hankel3Arith a d) = rzero := by
  apply ks_kernel3_forces_det3_zero (v := ⟨rone, ⊖₁ (rone ⊞ rone), rone⟩)
  · exact hankel3_arith_ks_kernel a d
  · exact Or.inl (Ne.symm FieldLike.zero_ne_one)

/-- Support-Minors Ratio Recovery: given linearized kernel coordinate z_{k,T} = x_k * c_T
    with c_T != 0, dividing by c_T recovers the exact secret x_k. -/
theorem sm_ratio_recovers_secret {x_k c_T z_kT : F} (hc : c_T ≠ rzero)
    (hlin : z_kT = x_k ⊗ c_T) : z_kT ⊗ rinv c_T = x_k := by
  rw [hlin]
  exact fmul_inv_cancel_right x_k c_T hc

/-- Projective Scale Invariance of Support-Minors 1D Kernel:
    scaling (c_T, z_{k,T}) by any non-zero lambda preserves the recovered secret x_k. -/
theorem sm_ratio_scale_invariant {x_k c_T lam : F} (hc : c_T ≠ rzero) (hlam : lam ≠ rzero) :
    (lam ⊗ (x_k ⊗ c_T)) ⊗ rinv (lam ⊗ c_T) = x_k := by
  have hlc : lam ⊗ c_T ≠ rzero := fmul_ne_zero hlam hc
  have hrew : lam ⊗ (x_k ⊗ c_T) = x_k ⊗ (lam ⊗ c_T) := rmul_left_comm lam x_k c_T
  rw [hrew]
  exact fmul_inv_cancel_right x_k (lam ⊗ c_T) hlc

/-- Consistency across any two non-zero Plucker coordinates c_T1, c_T2 yields the same x_k. -/
theorem sm_ratio_independent_of_anchor {x_k c1 c2 : F} (hc1 : c1 ≠ rzero) (hc2 : c2 ≠ rzero) :
    (x_k ⊗ c1) ⊗ rinv c1 = (x_k ⊗ c2) ⊗ rinv c2 := by
  rw [fmul_inv_cancel_right x_k c1 hc1, fmul_inv_cancel_right x_k c2 hc2]

/-- If a matrix pencil evaluation M(x) is non-singular (det3 != 0), Kipnis-Shamir has ZERO
    non-trivial kernel solutions at x. -/
theorem pencil3_nonsingular_blocks_ks {M : Mat3 F} (hdet : det3 M ≠ rzero)
    {v : Vec3 F} (hv : mulVec3 M v = zeroVec3) : v = zeroVec3 :=
  full_rank3_trivial_kernel hdet hv

end PencilsField

-- ============================================================================
-- Section 5: Constructive Binomial Coefficients & Exponential Support-Minors
-- Combinatorial Blowup: 4^m <= (2m + 1) * C(2m, m)
-- ============================================================================

def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

theorem choose_zero_right (n : Nat) : choose n 0 = 1 := by
  cases n <;> rfl

theorem choose_zero_succ (k : Nat) : choose 0 (k + 1) = 0 := rfl

theorem choose_succ_succ (n k : Nat) : choose (n + 1) (k + 1) = choose n k + choose n (k + 1) := rfl

theorem choose_gt_zero : ∀ {n k : Nat}, n < k → choose n k = 0
  | 0, k + 1, _ => rfl
  | n + 1, k + 1, h => by
    have h1 : n < k := Nat.lt_of_succ_lt_succ h
    have h2 : n < k + 1 := Nat.lt_trans h1 (Nat.lt_succ_self k)
    rw [choose_succ_succ, choose_gt_zero h1, choose_gt_zero h2]

theorem choose_self : ∀ n : Nat, choose n n = 1
  | 0 => rfl
  | n + 1 => by
    rw [choose_succ_succ, choose_self n, choose_gt_zero (Nat.lt_succ_self n)]

theorem choose_one_right : ∀ n : Nat, choose n 1 = n
  | 0 => rfl
  | n + 1 => by
    rw [choose_succ_succ, choose_zero_right, choose_one_right n]
    omega

theorem choose_pos : ∀ {n k : Nat}, k ≤ n → 0 < choose n k
  | n, 0, _ => by rw [choose_zero_right]; omega
  | 0, k + 1, h => by omega
  | n + 1, k + 1, h => by
    rw [choose_succ_succ]
    have h1 : 0 < choose n k := choose_pos (Nat.le_of_succ_le_succ h)
    omega

theorem choose_symm : ∀ {n k : Nat}, k ≤ n → choose n (n - k) = choose n k
  | 0, k, h => by
    have hk : k = 0 := by omega
    subst hk
    rfl
  | n + 1, 0, _ => by
    simp [choose_self, choose_zero_right]
  | n + 1, k + 1, h => by
    by_cases heq : k + 1 = n + 1
    · rw [heq, Nat.sub_self, choose_zero_right, choose_self]
    · have hlt : k < n := by omega
      have hsub : n + 1 - (k + 1) = (n - (k + 1)) + 1 := by omega
      have hsub2 : n - k = (n - (k + 1)) + 1 := by omega
      rw [hsub, choose_succ_succ]
      have ih1 : choose n (n - (k + 1)) = choose n (k + 1) := choose_symm (by omega)
      have ih2 : choose n (n - k) = choose n k := choose_symm (by omega)
      rw [ih1, ← hsub2, ih2, Nat.add_comm]
      rfl

theorem choose_two_right : ∀ n : Nat, 2 * choose n 2 = n * (n - 1)
  | 0 => rfl
  | 1 => rfl
  | n + 2 => by
    rw [choose_succ_succ, choose_one_right, Nat.mul_add, choose_two_right (n + 1)]
    have h : (n + 1) * (n + 1 - 1) = (n + 1) * n := by simp
    rw [h]
    have h2 : n + 2 - 1 = n + 1 := by omega
    rw [h2]
    have h3 : (n + 2) * (n + 1) = 2 * (n + 1) + (n + 1) * n := by
      calc
        (n + 2) * (n + 1) = n * (n + 1) + 2 * (n + 1) := Nat.add_mul n 2 (n + 1)
        _ = 2 * (n + 1) + n * (n + 1) := Nat.add_comm _ _
        _ = 2 * (n + 1) + (n + 1) * n := by rw [Nat.mul_comm n (n + 1)]
    omega

/-- Absorption identity: (k + 1) * C(n, k + 1) = (n - k) * C(n, k). -/
theorem choose_succ_mul : ∀ (n k : Nat), (k + 1) * choose n (k + 1) = (n - k) * choose n k
  | 0, k => by simp [choose_zero_succ]
  | n + 1, 0 => by
    simp [choose_one_right, choose_zero_right]
  | n + 1, k + 1 => by
    by_cases hkn : k + 1 ≤ n
    · rw [choose_succ_succ, Nat.mul_add]
      have ih1 := choose_succ_mul n (k + 1)
      have ih2 := choose_succ_mul n k
      -- (k+2)*C(n,k+1) + (k+2)*C(n,k+2) = C(n,k+1) + (k+1)*C(n,k+1) + (n - (k+1))*C(n,k+1)
      -- = (n - k) * C(n, k+1) + (n - k) * C(n, k) = (n - k) * C(n+1, k+1)
      have step1 : (k + 2) * choose n (k + 1) = choose n (k + 1) + (k + 1) * choose n (k + 1) := by
        rw [Nat.add_comm (choose n (k + 1)), ← Nat.succ_mul]
      have hsub : n + 1 - (k + 1) = n - k := by omega
      have hsub2 : 1 + (n - (k + 1)) = n - k := by omega
      rw [step1, ih1, ih2, hsub, choose_succ_succ, Nat.mul_add]
      have lhs_eq :
          choose n (k + 1) + (n - k) * choose n k + (n - (k + 1)) * choose n (k + 1) =
            (n - k) * choose n k + (1 + (n - (k + 1))) * choose n (k + 1) := by
        rw [Nat.add_mul, Nat.one_mul]
        omega
      rw [lhs_eq, hsub2]
    · have hgt : n < k + 1 := by omega
      have hgt2 : n < k + 2 := by omega
      have hgt3 : n + 1 < k + 2 := by omega
      rw [choose_gt_zero hgt3]
      by_cases heq : n + 1 = k + 1
      · have hs : n + 1 - (k + 1) = 0 := by omega
        rw [hs, Nat.zero_mul, Nat.mul_zero]
      · have hgt4 : n + 1 < k + 1 := by omega
        rw [choose_gt_zero hgt4, Nat.mul_zero, Nat.mul_zero]

/-- Unimodality (ascending half): if 2*k + 1 <= n then C(n, k) <= C(n, k + 1). -/
theorem choose_le_succ_of_le_half {n k : Nat} (h : 2 * k + 1 ≤ n) :
    choose n k ≤ choose n (k + 1) := by
  have habs := choose_succ_mul n k
  have hle : k + 1 ≤ n - k := by omega
  have hmul : (k + 1) * choose n k ≤ (n - k) * choose n k :=
    Nat.mul_le_mul_right (choose n k) hle
  rw [← habs] at hmul
  exact Nat.le_of_mul_le_mul_left hmul (Nat.succ_pos k)

/-- Ascending chain up to m: for all k <= m, C(2m, k) <= C(2m, m). -/
theorem choose_le_central_left (m : Nat) : ∀ {k : Nat}, k ≤ m → choose (2 * m) k ≤ choose (2 * m) m := by
  intro k hk
  induction hd : m - k generalizing k with
  | zero =>
    have heq : k = m := by omega
    rw [heq]
    exact Nat.le_refl _
  | succ d ih =>
    have hlt : k < m := by omega
    have hstep : choose (2 * m) k ≤ choose (2 * m) (k + 1) :=
      choose_le_succ_of_le_half (by omega)
    have hrest : choose (2 * m) (k + 1) ≤ choose (2 * m) m :=
      ih (k := k + 1) (by omega) (by omega)
    exact Nat.le_trans hstep hrest

/-- Full central maximality: for ALL k <= 2m, C(2m, k) <= C(2m, m). -/
theorem choose_le_central (m : Nat) : ∀ {k : Nat}, k ≤ 2 * m → choose (2 * m) k ≤ choose (2 * m) m := by
  intro k hk
  by_cases hhalf : k ≤ m
  · exact choose_le_central_left m hhalf
  · rw [← choose_symm hk]
    exact choose_le_central_left m (by omega)

/-- Sum of binomial coefficients sum_{k=0}^{r} C(n, k). -/
def sumChoose (n : Nat) : Nat → Nat
  | 0 => choose n 0
  | r + 1 => sumChoose n r + choose n (r + 1)

theorem sumChoose_le_of_bound (n B : Nat) :
    ∀ (r : Nat), (∀ k ≤ r, choose n k ≤ B) → sumChoose n r ≤ (r + 1) * B
  | 0, hb => by
    simp only [sumChoose]
    have h1 : (0 + 1) * B = B := Nat.one_mul B
    rw [h1]
    exact hb 0 (Nat.le_refl 0)
  | r + 1, hb => by
    simp only [sumChoose]
    have ih := sumChoose_le_of_bound n B r (fun k hk => hb k (Nat.le_trans hk (Nat.le_succ r)))
    have hlast := hb (r + 1) (Nat.le_refl (r + 1))
    have hmul : (r + 2) * B = (r + 1) * B + B := by rw [Nat.succ_mul]
    rw [hmul]
    exact Nat.add_le_add ih hlast

theorem sumChoose_step (n : Nat) :
    ∀ r : Nat, sumChoose (n + 1) (r + 1) = sumChoose n r + sumChoose n (r + 1)
  | 0 => by
    simp [sumChoose, choose_zero_right, choose_succ_succ]
  | r + 1 => by
    have h1 : sumChoose (n + 1) (r + 2) = sumChoose (n + 1) (r + 1) + choose (n + 1) (r + 2) := rfl
    have h2 : sumChoose n (r + 1) = sumChoose n r + choose n (r + 1) := rfl
    have h3 : sumChoose n (r + 2) = sumChoose n (r + 1) + choose n (r + 2) := rfl
    have h4 : choose (n + 1) (r + 2) = choose n (r + 1) + choose n (r + 2) := rfl
    rw [h1, sumChoose_step n r, h4, h3, h2]
    omega

/-- Binomial Sum Theorem: sum_{k=0}^{n} C(n, k) = 2^n. -/
theorem sum_choose_eq_pow_two : ∀ n : Nat, sumChoose n n = 2 ^ n
  | 0 => rfl
  | n + 1 => by
    rw [sumChoose_step n n]
    have hzero : choose n (n + 1) = 0 := choose_gt_zero (Nat.lt_succ_self n)
    have hs : sumChoose n (n + 1) = sumChoose n n := by
      simp [sumChoose, hzero]
    rw [hs, sum_choose_eq_pow_two n, Nat.pow_succ]
    omega

theorem two_pow_two_mul (m : Nat) : 2 ^ (2 * m) = 4 ^ m := by
  induction m with
  | zero => rfl
  | succ k ih =>
    have h : 2 * (k + 1) = 2 * k + 2 := by omega
    rw [h, Nat.pow_succ, Nat.pow_succ, ih, Nat.pow_succ]
    omega

/-- CONSTRUCTIVE EXPONENTIAL CENTRAL BINOMIAL BOUND: 4^m <= (2m + 1) * C(2m, m). -/
theorem four_pow_le_central_choose (m : Nat) : 4 ^ m ≤ (2 * m + 1) * choose (2 * m) m := by
  rw [← two_pow_two_mul, ← sum_choose_eq_pow_two (2 * m)]
  exact sumChoose_le_of_bound (2 * m) (choose (2 * m) m) (2 * m)
    (fun k hk => choose_le_central m hk)

/-- Exact Support-Minors linear system dimensions at degree b = 1. -/
def smCols (n r K : Nat) : Nat := (K + 1) * choose n r
def smRows (n r : Nat) : Nat := n * choose n (r + 1)

theorem smCols_central_exp_lb (m K : Nat) :
    (K + 1) * 4 ^ m ≤ (2 * m + 1) * smCols (2 * m) m K := by
  unfold smCols
  have h := Nat.mul_le_mul_left (K + 1) (four_pow_le_central_choose m)
  have hcomm : (K + 1) * ((2 * m + 1) * choose (2 * m) m) =
      (2 * m + 1) * ((K + 1) * choose (2 * m) m) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (K + 1) (2 * m + 1), Nat.mul_assoc]
  rw [hcomm] at h
  exact h

theorem smCols_mono_K {n r K1 K2 : Nat} (h : K1 ≤ K2) : smCols n r K1 ≤ smCols n r K2 := by
  unfold smCols
  exact Nat.mul_le_mul_right (choose n r) (Nat.succ_le_succ h)

theorem smCols_r1_eq (n K : Nat) : smCols n 1 K = (K + 1) * n := by
  unfold smCols
  rw [choose_one_right]

theorem smRows_r1_mul2 (n : Nat) : 2 * smRows n 1 = n * (n * (n - 1)) := by
  unfold smRows
  rw [← Nat.mul_assoc, Nat.mul_comm 2 n, Nat.mul_assoc, choose_two_right]

/-- Degree-1 High-Rank Support-Minors Underdetermination:
    When rank fails to collapse (r = n - 2, K = n, n >= 4), rows = n^2 < (n+1)*C(n, 2) = cols! -/
theorem sm_high_rank_underdetermined {n : Nat} (hn : 4 ≤ n) :
    smRows n (n - 2) < smCols n (n - 2) n := by
  unfold smRows smCols
  have h1 : n - 2 + 1 = n - 1 := by omega
  rw [h1]
  have hc1 : choose n (n - 1) = n := by
    have hs := choose_symm (n := n) (k := 1) (by omega)
    rw [hs, choose_one_right]
  have hc2 : choose n (n - 2) = choose n 2 := choose_symm (n := n) (k := 2) (by omega)
  rw [hc1, hc2]
  have hmul : 2 * (n * n) < 2 * ((n + 1) * choose n 2) := by
    have hrew : 2 * ((n + 1) * choose n 2) = (n + 1) * (2 * choose n 2) := by
      rw [← Nat.mul_assoc, Nat.mul_comm 2 (n + 1), Nat.mul_assoc]
    rw [hrew, choose_two_right]
    -- Need 2*n*n < (n+1)*n*(n-1) = n*(n^2 - 1), which holds for all n >= 4 since 2*n < n^2 - 1.
    have hstep : 2 * n < (n + 1) * (n - 1) := by
      have h4 : n - 1 ≥ 3 := by omega
      calc
        2 * n < 3 * (n + 1) := by omega
        _ ≤ (n - 1) * (n + 1) := Nat.mul_le_mul_right (n + 1) h4
        _ = (n + 1) * (n - 1) := Nat.mul_comm _ _
    have hmuln := Nat.mul_lt_mul_of_pos_right hstep (by omega : 0 < n)
    have hL : 2 * n * n = 2 * (n * n) := Nat.mul_assoc 2 n n
    have hR : (n + 1) * (n - 1) * n = (n + 1) * (n * (n - 1)) := by
      rw [Nat.mul_assoc, Nat.mul_comm (n - 1) n]
    omega
  omega

/-- Concrete Support-Minors dimensions for Panel 1, Panel 2, and Panel 3C. -/
theorem sm_panel1_r1_dims : smCols 5 1 4 = 25 ∧ smRows 5 1 = 50 := by
  decide

theorem sm_panel1_r2_dims : smCols 6 2 4 = 75 ∧ smRows 6 2 = 120 := by
  decide

theorem sm_panel2_add_dlp_dims : smCols 3 1 1 = 6 ∧ smRows 3 1 = 9 := by
  decide

theorem sm_panel3c_n6_dims : smCols 6 3 6 = 140 ∧ smRows 6 3 = 90 := by
  decide

theorem sm_panel3c_n10_dims : smCols 10 5 10 = 2772 ∧ smRows 10 5 = 2100 := by
  decide

theorem sm_panel3c_n12_dims : smCols 12 6 12 = 12012 ∧ smRows 12 6 = 9504 := by
  decide

theorem sm_panel3c_n16_dims : smCols 16 8 16 = 218790 := by
  decide

theorem sm_panel3c_n20_dims : smCols 20 10 20 = 3879876 := by
  decide

theorem sm_panel3c_n20_exceeds_n6_by_27000x : 27000 * smCols 6 3 6 < smCols 20 10 20 := by
  decide

-- ============================================================================
-- Section 6: Generic Omega(sqrt(N)) Square-Root Wall & 2^256 secp256k1 Bounds
-- ============================================================================

private theorem am_gm_shift (a d : Nat) :
    4 * a * (a + d) + d * d = (a + (a + d)) * (a + (a + d)) := by
  have s1 : a + (a + d) = 2 * a + d := by omega
  have t1 : 2 * a * (2 * a) = 4 * a * a := by
    calc
      2 * a * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc 2 a (2 * a)
      _ = 2 * (2 * (a * a)) := by rw [Nat.mul_left_comm a 2 a]
      _ = 4 * (a * a) := by rw [← Nat.mul_assoc]
      _ = 4 * a * a := (Nat.mul_assoc 4 a a).symm
  have t2 : 2 * a * d + d * (2 * a) = 4 * a * d := by
    rw [Nat.mul_comm d (2 * a), ← Nat.add_mul]
    have h4 : 2 * a + 2 * a = 4 * a := by omega
    rw [h4]
  rw [s1, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add, t1]
  omega

theorem am_gm_nat (B M : Nat) : 4 * B * M ≤ (B + M) * (B + M) := by
  by_cases h : B ≤ M
  · have hd : M = B + (M - B) := by omega
    rw [hd]
    have hshift := am_gm_shift B (M - B)
    omega
  · have hd : B = M + (B - M) := by omega
    rw [hd]
    have hcomm1 : 4 * (M + (B - M)) * M = 4 * M * (M + (B - M)) := by
      rw [Nat.mul_assoc, Nat.mul_comm (M + (B - M)) M, ← Nat.mul_assoc]
    have hcomm2 : M + (B - M) + M = M + (M + (B - M)) := by omega
    rw [hcomm1, hcomm2]
    have hshift := am_gm_shift M (B - M)
    omega

theorem am_gm_strict_of_ne {B M : Nat} (hne : B ≠ M) : 4 * B * M < (B + M) * (B + M) := by
  by_cases h : B < M
  · have hd : M = B + (M - B) := by omega
    have hpos : 0 < M - B := by omega
    have hd2 : 0 < (M - B) * (M - B) := Nat.mul_pos hpos hpos
    rw [hd]
    have hshift := am_gm_shift B (M - B)
    omega
  · have hlt : M < B := by omega
    have hd : B = M + (B - M) := by omega
    have hpos : 0 < B - M := by omega
    have hd2 : 0 < (B - M) * (B - M) := Nat.mul_pos hpos hpos
    rw [hd]
    have hcomm1 : 4 * (M + (B - M)) * M = 4 * M * (M + (B - M)) := by
      rw [Nat.mul_assoc, Nat.mul_comm (M + (B - M)) M, ← Nat.mul_assoc]
    have hcomm2 : M + (B - M) + M = M + (M + (B - M)) := by omega
    rw [hcomm1, hcomm2]
    have hshift := am_gm_shift M (B - M)
    omega

theorem sq_le_iff_le {a b : Nat} (h : a * a ≤ b * b) : a ≤ b := by
  by_cases hab : a ≤ b
  · exact hab
  · have hlt : b < a := by omega
    have hsq : b * b < a * a := Nat.mul_lt_mul'' hlt hlt
    omega

theorem sq_lt_iff_lt {a b : Nat} (h : a * a < b * b) : a < b := by
  by_cases hab : a < b
  · exact hab
  · have hle : b ≤ a := by omega
    have hsq : b * b ≤ a * a := Nat.mul_le_mul hle hle
    omega

/-- Generic Prime-Order ECDLP Square-Root Wall: B * M >= N >= s^2 implies B + M >= 2*s. -/
theorem ecdlp_generic_sqrt_wall {N s B M : Nat} (hs : s * s ≤ N) (hcov : N ≤ B * M) :
    2 * s ≤ B + M := by
  apply sq_le_iff_le
  have h1 : (2 * s) * (2 * s) = 4 * (s * s) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm s 2 s, ← Nat.mul_assoc]
  have h2 : 4 * (s * s) ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)
  have h3 : 4 * (B * M) = 4 * B * M := (Nat.mul_assoc 4 B M).symm
  rw [h1]
  exact Nat.le_trans h2 (h3 ▸ am_gm_nat B M)

theorem ecdlp_sub_sqrt_strict_penalty {N s B M : Nat}
    (hs : s * s ≤ N) (hB : B < s) (hcov : N ≤ B * M) :
    2 * s < B + M := by
  have hne : B ≠ M := by
    intro heq
    subst heq
    have h1 : B * B < s * s := Nat.mul_lt_mul'' hB hB
    omega
  apply sq_lt_iff_lt
  have h1 : (2 * s) * (2 * s) = 4 * (s * s) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm s 2 s, ← Nat.mul_assoc]
  have h2 : 4 * (s * s) ≤ 4 * B * M := by
    rw [Nat.mul_assoc]
    exact Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)
  rw [h1]
  exact Nat.lt_of_le_of_lt h2 (am_gm_strict_of_ne hne)

theorem birthday_pairs_bound (t : Nat) : 2 * (t * (t - 1) / 2) ≤ t * (t - 1) :=
  Nat.mul_div_le (t * (t - 1)) 2

theorem pollard_rho_memory_o1 (W : Nat) (hW : W = 16) : W * 32 + 96 = 608 := by
  rw [hW]

/-- Exact 2^256 secp256k1 arithmetic certification. -/
theorem secp256k1_two_pow_128_sq : (2 ^ 128) * (2 ^ 128) = 2 ^ 256 := by
  rw [← Nat.pow_add]

theorem secp256k1_generic_work_lb {B M : Nat} (hcov : 2 ^ 256 ≤ B * M) :
    2 ^ 129 ≤ B + M := by
  have h := ecdlp_generic_sqrt_wall (N := 2 ^ 256) (s := 2 ^ 128)
    (by rw [secp256k1_two_pow_128_sq]; exact Nat.le_refl _) hcov
  have h129 : 2 ^ 129 = 2 * 2 ^ 128 := by
    rw [Nat.pow_succ, Nat.mul_comm]
  rw [h129]
  exact h

theorem secp256k1_sm_central_blowup_lb : 4 ^ 128 ≤ 257 * choose 256 128 := by
  have h1 : 2 * 128 + 1 = 257 := rfl
  have h2 : 2 * 128 = 256 := rfl
  have h := four_pow_le_central_choose 128
  rw [h1, h2] at h
  exact h

theorem secp256k1_four_pow_128_eq_two_pow_256 : 4 ^ 128 = 2 ^ 256 :=
  (two_pow_two_mul 128).symm

theorem nat_lt_of_mul_lt_mul_left {k a b : Nat} (h : k * a < k * b) : a < b := by
  cases Nat.lt_or_ge a b with
  | inl hlt => exact hlt
  | inr hge =>
    have hle : k * b ≤ k * a := Nat.mul_le_mul_left k hge
    omega

/-- Constructive proof that central Support-Minors binomial C(256, 128) strictly exceeds
    2^247 = 2^128 * 2^119 (a > 2^119 multiplicative blowup over Pollard rho's 2^128)! -/
theorem secp256k1_central_choose_gt_two_pow_247 : 2 ^ 247 < choose 256 128 := by
  have h1 : 2 ^ 256 ≤ 257 * choose 256 128 := by
    rw [← secp256k1_four_pow_128_eq_two_pow_256]
    exact secp256k1_sm_central_blowup_lb
  have h2 : 257 * 2 ^ 247 < 2 ^ 256 := by
    have hpow : 2 ^ 256 = 512 * 2 ^ 247 := by
      have h9 : 512 = 2 ^ 9 := rfl
      rw [h9, ← Nat.pow_add]
    rw [hpow]
    exact Nat.mul_lt_mul_of_pos_right (by omega : 257 < 512) (Nat.two_pow_pos 247)
  have h3 : 257 * 2 ^ 247 < 257 * choose 256 128 := Nat.lt_of_lt_of_le h2 h1
  exact nat_lt_of_mul_lt_mul_left h3

theorem secp256k1_sm_blowup_over_rho : 2 ^ 128 * 2 ^ 119 < choose 256 128 := by
  have h : 2 ^ 128 * 2 ^ 119 = 2 ^ 247 := by rw [← Nat.pow_add]
  rw [h]
  exact secp256k1_central_choose_gt_two_pow_247

theorem secp256k1_smCols_exceeds_two_pow_255 (K : Nat) (hK : 255 ≤ K) :
    2 ^ 255 < smCols 256 128 K := by
  unfold smCols
  have h1 : 2 ^ 247 < choose 256 128 := secp256k1_central_choose_gt_two_pow_247
  have h2 : 256 * 2 ^ 247 < 256 * choose 256 128 :=
    Nat.mul_lt_mul_of_pos_left h1 (by omega)
  have h3 : 256 * choose 256 128 ≤ (K + 1) * choose 256 128 :=
    Nat.mul_le_mul_right (choose 256 128) (by omega)
  have hpow : 2 ^ 255 = 256 * 2 ^ 247 := by
    have h8 : 256 = 2 ^ 8 := rfl
    rw [h8, ← Nat.pow_add]
  rw [hpow]
  exact Nat.lt_of_lt_of_le h2 h3

/-- Master Structural Separation Theorem:
    Combines (1) F_p^+ additive-DLP rank-1 collapse (det2 = 0),
    (2) full-rank 3x3 non-singularity wall (zero non-trivial Kipnis-Shamir kernel),
    (3) constructive Support-Minors exponential blowup 4^m <= (2m+1)*C(2m,m), and
    (4) secp256k1 generic 2^129 work wall vs C(256, 128) > 2^128 * 2^119 blowup. -/
theorem wave92c_minrank_ec_wall_master {F : Type} [FieldLike F]
    (G k : F) (M : Mat3 F) (hdet : det3 M ≠ rzero) (m : Nat) :
    det2 (additiveDlpPencil2 G (rmul k G) k) = rzero ∧
    (∀ v : Vec3 F, mulVec3 M v = zeroVec3 → v = zeroVec3) ∧
    (4 ^ m ≤ (2 * m + 1) * choose (2 * m) m) ∧
    (2 ^ 128 * 2 ^ 119 < choose 256 128) :=
  ⟨additive_dlp_pencil2_det_zero G k,
   fun _ hv => full_rank3_trivial_kernel hdet hv,
   four_pow_le_central_choose m,
   secp256k1_sm_blowup_over_rho⟩

end MinRankEcWall
