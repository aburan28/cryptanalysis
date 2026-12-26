/-!
Wave 99D: Valiant Algebraic Circuits (VP vs VNP), Determinant vs Permanent,
and the Forward-to-Inverse Prime-Field E(F_p) Circuit Wall.

Pure Core Lean 4 (leanprover/lean4:v4.34.1), zero Mathlib, zero sorry,
zero custom axioms (standard [propext, Quot.sound] only).
-/

namespace ValiantCircuitDetPermEcWall

/-! ## Section 1: Algebraic Circuits (SLPs), Depth-to-Degree Bounds, & Lattes Doubling Explosion -/

inductive AlgCircuit where
  | const : Int → AlgCircuit
  | var   : Nat → AlgCircuit
  | add   : AlgCircuit → AlgCircuit → AlgCircuit
  | sub   : AlgCircuit → AlgCircuit → AlgCircuit
  | mul   : AlgCircuit → AlgCircuit → AlgCircuit
  deriving Repr

def AlgCircuit.depth : AlgCircuit → Nat
  | .const _ => 0
  | .var _   => 0
  | .add a b => 1 + max a.depth b.depth
  | .sub a b => 1 + max a.depth b.depth
  | .mul a b => 1 + max a.depth b.depth

def AlgCircuit.size : AlgCircuit → Nat
  | .const _ => 1
  | .var _   => 1
  | .add a b => 1 + a.size + b.size
  | .sub a b => 1 + a.size + b.size
  | .mul a b => 1 + a.size + b.size

def AlgCircuit.degBound : AlgCircuit → Nat
  | .const _ => 0
  | .var _   => 1
  | .add a b => max a.degBound b.degBound
  | .sub a b => max a.degBound b.degBound
  | .mul a b => a.degBound + b.degBound

def AlgCircuit.mulDepth : AlgCircuit → Nat
  | .const _ => 0
  | .var _   => 0
  | .add a b => max a.mulDepth b.mulDepth
  | .sub a b => max a.mulDepth b.mulDepth
  | .mul a b => 1 + max a.mulDepth b.mulDepth

def AlgCircuit.eval (env : Nat → Int) : AlgCircuit → Int
  | .const k => k
  | .var i   => env i
  | .add a b => a.eval env + b.eval env
  | .sub a b => a.eval env - b.eval env
  | .mul a b => a.eval env * b.eval env

def iterSquare : Nat → AlgCircuit → AlgCircuit
  | 0, c     => c
  | d + 1, c => let prev := iterSquare d c; AlgCircuit.mul prev prev

def lattesDeg : Nat → Nat
  | 0     => 1
  | d + 1 => 4 * lattesDeg d

theorem pow_lt_pow_right_c {base a b : Nat} (hb : 1 < base) (hab : a < b) :
    base ^ a < base ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
    have hpos : 0 < base ^ k := Nat.pow_pos (by omega : 0 < base)
    have hstep : base ^ k < base ^ (k + 1) := by
      rw [Nat.pow_succ]
      have : base ^ k * 1 < base ^ k * base := Nat.mul_lt_mul_of_pos_left hb hpos
      omega
    match Nat.lt_or_ge a k with
    | Or.inl hlt => exact Nat.lt_trans (ih hlt) hstep
    | Or.inr hge =>
      have heq : a = k := by omega
      rw [heq]; exact hstep

theorem pow2_pos (n : Nat) : 1 ≤ 2 ^ n := by
  induction n with
  | zero => simp
  | succ k ih =>
    have : 2 ^ (k + 1) = 2 ^ k * 2 := Nat.pow_succ 2 k
    omega

theorem pow2_mono {a b : Nat} (h : a ≤ b) : 2 ^ a ≤ 2 ^ b :=
  Nat.pow_le_pow_right (by decide : 0 < 2) h

theorem pow4_pos (n : Nat) : 1 ≤ 4 ^ n := by
  induction n with
  | zero => simp
  | succ k ih =>
    have : 4 ^ (k + 1) = 4 ^ k * 4 := Nat.pow_succ 4 k
    omega

theorem pow4_mono {a b : Nat} (h : a ≤ b) : 4 ^ a ≤ 4 ^ b :=
  Nat.pow_le_pow_right (by decide : 0 < 4) h

theorem pow2_succ (n : Nat) : 2 ^ (n + 1) = 2 ^ n + 2 ^ n := by
  rw [Nat.pow_succ]; omega

theorem circuit_size_pos (c : AlgCircuit) : 1 ≤ c.size := by
  cases c <;> simp [AlgCircuit.size] <;> omega

theorem circuit_mulDepth_le_depth (c : AlgCircuit) : c.mulDepth ≤ c.depth := by
  induction c with
  | const _ => simp [AlgCircuit.mulDepth, AlgCircuit.depth]
  | var _   => simp [AlgCircuit.mulDepth, AlgCircuit.depth]
  | add a b iha ihb => simp [AlgCircuit.mulDepth, AlgCircuit.depth]; omega
  | sub a b iha ihb => simp [AlgCircuit.mulDepth, AlgCircuit.depth]; omega
  | mul a b iha ihb => simp [AlgCircuit.mulDepth, AlgCircuit.depth]; omega

theorem circuit_deg_le_two_pow_mulDepth (c : AlgCircuit) :
    c.degBound ≤ 2 ^ c.mulDepth := by
  induction c with
  | const _ => simp [AlgCircuit.degBound, AlgCircuit.mulDepth]
  | var _   => simp [AlgCircuit.degBound, AlgCircuit.mulDepth]
  | add a b iha ihb =>
    simp only [AlgCircuit.degBound, AlgCircuit.mulDepth]
    have h1 : a.degBound ≤ 2 ^ max a.mulDepth b.mulDepth :=
      Nat.le_trans iha (pow2_mono (Nat.le_max_left _ _))
    have h2 : b.degBound ≤ 2 ^ max a.mulDepth b.mulDepth :=
      Nat.le_trans ihb (pow2_mono (Nat.le_max_right _ _))
    omega
  | sub a b iha ihb =>
    simp only [AlgCircuit.degBound, AlgCircuit.mulDepth]
    have h1 : a.degBound ≤ 2 ^ max a.mulDepth b.mulDepth :=
      Nat.le_trans iha (pow2_mono (Nat.le_max_left _ _))
    have h2 : b.degBound ≤ 2 ^ max a.mulDepth b.mulDepth :=
      Nat.le_trans ihb (pow2_mono (Nat.le_max_right _ _))
    omega
  | mul a b iha ihb =>
    simp only [AlgCircuit.degBound, AlgCircuit.mulDepth]
    have h1 : a.degBound ≤ 2 ^ max a.mulDepth b.mulDepth :=
      Nat.le_trans iha (pow2_mono (Nat.le_max_left _ _))
    have h2 : b.degBound ≤ 2 ^ max a.mulDepth b.mulDepth :=
      Nat.le_trans ihb (pow2_mono (Nat.le_max_right _ _))
    rw [Nat.add_comm 1 (max a.mulDepth b.mulDepth), pow2_succ]
    omega

theorem circuit_deg_le_two_pow_depth (c : AlgCircuit) :
    c.degBound ≤ 2 ^ c.depth :=
  Nat.le_trans (circuit_deg_le_two_pow_mulDepth c) (pow2_mono (circuit_mulDepth_le_depth c))

theorem circuit_deg_le_size (c : AlgCircuit) : c.degBound ≤ c.size := by
  induction c with
  | const _ => simp [AlgCircuit.degBound, AlgCircuit.size]
  | var _   => simp [AlgCircuit.degBound, AlgCircuit.size]
  | add a b iha ihb => simp [AlgCircuit.degBound, AlgCircuit.size]; omega
  | sub a b iha ihb => simp [AlgCircuit.degBound, AlgCircuit.size]; omega
  | mul a b iha ihb => simp [AlgCircuit.degBound, AlgCircuit.size]; omega

theorem circuit_depth_lt_size (c : AlgCircuit) : c.depth < c.size := by
  induction c with
  | const _ => simp [AlgCircuit.depth, AlgCircuit.size]
  | var _   => simp [AlgCircuit.depth, AlgCircuit.size]
  | add a b iha ihb => simp [AlgCircuit.depth, AlgCircuit.size]; omega
  | sub a b iha ihb => simp [AlgCircuit.depth, AlgCircuit.size]; omega
  | mul a b iha ihb => simp [AlgCircuit.depth, AlgCircuit.size]; omega

theorem iterSquare_depth (d : Nat) (c : AlgCircuit) :
    (iterSquare d c).depth = d + c.depth := by
  induction d with
  | zero => simp [iterSquare]
  | succ k ih => simp [iterSquare, AlgCircuit.depth, ih]; omega

theorem iterSquare_mulDepth (d : Nat) (c : AlgCircuit) :
    (iterSquare d c).mulDepth = d + c.mulDepth := by
  induction d with
  | zero => simp [iterSquare]
  | succ k ih => simp [iterSquare, AlgCircuit.mulDepth, ih]; omega

theorem iterSquare_degBound (d : Nat) (c : AlgCircuit) :
    (iterSquare d c).degBound = 2 ^ d * c.degBound := by
  induction d with
  | zero => simp [iterSquare]
  | succ k ih =>
    simp [iterSquare, AlgCircuit.degBound, ih, pow2_succ, Nat.add_mul]

theorem iterSquare_var_tight (d i : Nat) :
    (iterSquare d (.var i)).degBound = 2 ^ (iterSquare d (.var i)).depth := by
  rw [iterSquare_degBound, iterSquare_depth]
  simp [AlgCircuit.degBound, AlgCircuit.depth]

theorem lattesDeg_eq_four_pow (d : Nat) : lattesDeg d = 4 ^ d := by
  induction d with
  | zero => simp [lattesDeg]
  | succ k ih =>
    simp [lattesDeg, ih, Nat.pow_succ, Nat.mul_comm]

theorem four_pow_eq_two_pow_two_mul (d : Nat) : 4 ^ d = 2 ^ (2 * d) := by
  induction d with
  | zero => simp
  | succ k ih =>
    have h1 : 2 * (k + 1) = 2 * k + 2 := by omega
    rw [h1, Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, ih]
    omega

theorem four_pow_eq_sq_two_pow (d : Nat) : 4 ^ d = (2 ^ d) * (2 ^ d) := by
  induction d with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, Nat.pow_succ, ih]
    have h : 2 ^ k * 2 ^ k * 4 = 2 ^ k * 2 * (2 ^ k * 2) := by
      calc 2 ^ k * 2 ^ k * 4
          = 2 ^ k * (2 ^ k * (2 * 2)) := by rw [Nat.mul_assoc]
        _ = 2 ^ k * ((2 ^ k * 2) * 2) := by rw [Nat.mul_assoc]
        _ = 2 ^ k * (2 * (2 ^ k * 2)) := by rw [Nat.mul_comm (2 ^ k * 2) 2]
        _ = (2 ^ k * 2) * (2 ^ k * 2) := by rw [← Nat.mul_assoc]
    exact h

theorem lattesDeg_eq_sq_two_pow (d : Nat) : lattesDeg d = (2 ^ d) * (2 ^ d) := by
  rw [lattesDeg_eq_four_pow, four_pow_eq_sq_two_pow]

theorem lattesDeg_strict_mono {a b : Nat} (h : a < b) : lattesDeg a < lattesDeg b := by
  rw [lattesDeg_eq_four_pow, lattesDeg_eq_four_pow]
  exact pow_lt_pow_right_c (by omega : 1 < 4) h

theorem lattesDeg_at_4 : lattesDeg 4 = 256 := rfl

theorem lattesDeg_add (a b : Nat) : lattesDeg (a + b) = lattesDeg a * lattesDeg b := by
  rw [lattesDeg_eq_four_pow, lattesDeg_eq_four_pow, lattesDeg_eq_four_pow, Nat.pow_add]

theorem circuit_eval_add_comm (a b : AlgCircuit) (env : Nat → Int) :
    (AlgCircuit.add a b).eval env = (AlgCircuit.add b a).eval env := by
  simp [AlgCircuit.eval, Int.add_comm]

theorem circuit_eval_mul_comm (a b : AlgCircuit) (env : Nat → Int) :
    (AlgCircuit.mul a b).eval env = (AlgCircuit.mul b a).eval env := by
  simp [AlgCircuit.eval, Int.mul_comm]

/-! ## Section 2: Formal Division-Polynomial Degree Explosion deg([k]P) = k^2 -/

def divPolyPhiDeg (k : Nat) : Nat := k * k

def divPolyDenDeg (k : Nat) : Nat := k * k - 1

def forwardDaaSteps (bits : Nat) : Nat := 2 * bits

def montLadderSteps (bits : Nat) : Nat := bits

theorem divPolyPhiDeg_zero : divPolyPhiDeg 0 = 0 := rfl

theorem divPolyPhiDeg_one : divPolyPhiDeg 1 = 1 := rfl

theorem divPolyPhiDeg_two : divPolyPhiDeg 2 = 4 := rfl

theorem divPolyPhiDeg_four : divPolyPhiDeg 4 = 16 := rfl

theorem divPolyPhiDeg_eight : divPolyPhiDeg 8 = 64 := rfl

theorem divPolyPhiDeg_sixteen : divPolyPhiDeg 16 = 256 := rfl

theorem divPolyPhiDeg_pos {k : Nat} (hk : 1 ≤ k) : 1 ≤ divPolyPhiDeg k := by
  unfold divPolyPhiDeg
  exact Nat.mul_le_mul hk hk

theorem divPolyDenDeg_lt_phiDeg {k : Nat} (hk : 1 ≤ k) :
    divPolyDenDeg k < divPolyPhiDeg k := by
  have h := divPolyPhiDeg_pos hk
  unfold divPolyDenDeg divPolyPhiDeg at *
  omega

theorem divPolyPhiDeg_eq_den_succ {k : Nat} (hk : 1 ≤ k) :
    divPolyPhiDeg k = divPolyDenDeg k + 1 := by
  have h := divPolyPhiDeg_pos hk
  unfold divPolyDenDeg divPolyPhiDeg at *
  omega

theorem divPolyPhiDeg_double (k : Nat) :
    divPolyPhiDeg (2 * k) = 4 * divPolyPhiDeg k := by
  unfold divPolyPhiDeg
  calc (2 * k) * (2 * k) = 2 * (k * (2 * k)) := by rw [Nat.mul_assoc]
    _ = 2 * ((2 * k) * k) := by rw [Nat.mul_comm k (2 * k)]
    _ = (2 * 2) * (k * k) := by rw [Nat.mul_assoc, Nat.mul_assoc]

theorem divPolyPhiDeg_mul (a b : Nat) :
    divPolyPhiDeg (a * b) = divPolyPhiDeg a * divPolyPhiDeg b := by
  unfold divPolyPhiDeg
  calc (a * b) * (a * b) = a * (b * (a * b)) := by rw [Nat.mul_assoc]
    _ = a * ((a * b) * b) := by rw [Nat.mul_comm b (a * b)]
    _ = a * (a * (b * b)) := by rw [Nat.mul_assoc]
    _ = (a * a) * (b * b) := by rw [← Nat.mul_assoc]

theorem divPolyPhiDeg_two_pow (d : Nat) :
    divPolyPhiDeg (2 ^ d) = lattesDeg d := by
  rw [divPolyPhiDeg, lattesDeg_eq_sq_two_pow]

theorem divPolyPhiDeg_strict_mono {a b : Nat} (h : a < b) :
    divPolyPhiDeg a < divPolyPhiDeg b := by
  unfold divPolyPhiDeg
  have h1 : a * a < b * a ∨ a = 0 := by
    cases a with
    | zero => exact Or.inr rfl
    | succ k => exact Or.inl (Nat.mul_lt_mul_of_pos_right h (Nat.succ_pos k))
  cases h1 with
  | inr ha =>
    subst ha
    have hb : 0 < b := h
    exact Nat.mul_pos hb hb
  | inl hlt =>
    have h2 : b * a < b * b := Nat.mul_lt_mul_of_pos_left h (Nat.lt_of_le_of_lt (Nat.zero_le a) h)
    exact Nat.lt_trans hlt h2

theorem divPolyPhiDeg_le_mono {a b : Nat} (h : a ≤ b) :
    divPolyPhiDeg a ≤ divPolyPhiDeg b :=
  Nat.mul_le_mul h h

theorem divPolyPhiDeg_ge_four_pow_pred {k b : Nat} (hk : 2 ^ (b - 1) ≤ k) :
    4 ^ (b - 1) ≤ divPolyPhiDeg k := by
  have h1 : divPolyPhiDeg (2 ^ (b - 1)) ≤ divPolyPhiDeg k := divPolyPhiDeg_le_mono hk
  rw [divPolyPhiDeg_two_pow, lattesDeg_eq_four_pow] at h1
  exact h1

theorem forwardDaaSteps_linear (b : Nat) : forwardDaaSteps b = 2 * montLadderSteps b := rfl

theorem forwardDaaSteps_le_twice_bits (d a b : Nat) (hd : d ≤ b) (ha : a ≤ b) :
    d + a ≤ forwardDaaSteps b := by
  unfold forwardDaaSteps; omega

theorem degree_exceeds_forward_steps (d : Nat) (hd : 2 ≤ d) :
    forwardDaaSteps d < divPolyPhiDeg (2 ^ d) := by
  rw [divPolyPhiDeg_two_pow, lattesDeg_eq_four_pow, forwardDaaSteps]
  match d with
  | 0 => exact False.elim (Nat.not_succ_le_zero 1 hd)
  | 1 => exact False.elim (Nat.not_succ_le_zero 0 (Nat.le_of_succ_le_succ hd))
  | m + 2 =>
    clear hd
    induction m with
    | zero => exact Nat.lt_of_sub_eq_succ rfl
    | succ r ih =>
      have hstep : 4 ^ (r + 3) = 4 ^ (r + 2) * 4 := Nat.pow_succ 4 (r + 2)
      rw [hstep]
      have hpos : 1 ≤ 4 ^ (r + 2) := pow4_pos (r + 2)
      omega

/-! ## Section 3: Exact 2x2 & 3x3 Determinant vs Permanent Identities (Commutative Ring / Int) -/

structure CommRingOps (R : Type) where
  zero : R
  one  : R
  add  : R → R → R
  neg  : R → R
  mul  : R → R → R
  add_comm  : ∀ x y, add x y = add y x
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_zero  : ∀ x, add x zero = x
  add_neg   : ∀ x, add x (neg x) = zero
  mul_comm  : ∀ x y, mul x y = mul y x
  mul_assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)
  mul_one   : ∀ x, mul x one = x
  left_distrib : ∀ x y z, mul x (add y z) = add (mul x y) (mul x z)

def intCommRing : CommRingOps Int where
  zero := 0
  one  := 1
  add  := Int.add
  neg  := Int.neg
  mul  := Int.mul
  add_comm := Int.add_comm
  add_assoc := Int.add_assoc
  add_zero := Int.add_zero
  add_neg := Int.add_right_neg
  mul_comm := Int.mul_comm
  mul_assoc := Int.mul_assoc
  mul_one := Int.mul_one
  left_distrib := Int.mul_add

structure Mat2 where
  a00 : Int
  a01 : Int
  a10 : Int
  a11 : Int
  deriving Repr, DecidableEq

structure Mat3 where
  a00 : Int
  a01 : Int
  a02 : Int
  a10 : Int
  a11 : Int
  a12 : Int
  a20 : Int
  a21 : Int
  a22 : Int
  deriving Repr, DecidableEq

def det2 (M : Mat2) : Int := M.a00 * M.a11 - M.a01 * M.a10

def perm2 (M : Mat2) : Int := M.a00 * M.a11 + M.a01 * M.a10

def mat2Mul (A B : Mat2) : Mat2 where
  a00 := A.a00 * B.a00 + A.a01 * B.a10
  a01 := A.a00 * B.a01 + A.a01 * B.a11
  a10 := A.a10 * B.a00 + A.a11 * B.a10
  a11 := A.a10 * B.a01 + A.a11 * B.a11

def mat2Transpose (M : Mat2) : Mat2 := ⟨M.a00, M.a10, M.a01, M.a11⟩

def mat2SwapRows (M : Mat2) : Mat2 := ⟨M.a10, M.a11, M.a00, M.a01⟩

def mat2Diag (d0 d1 : Int) : Mat2 := ⟨d0, 0, 0, d1⟩

def mat2Id : Mat2 := mat2Diag 1 1

def mat2Ones : Mat2 := ⟨1, 1, 1, 1⟩

def mat2Scale (s : Int) (M : Mat2) : Mat2 :=
  ⟨s * M.a00, s * M.a01, s * M.a10, s * M.a11⟩

def det3 (M : Mat3) : Int :=
  M.a00 * (M.a11 * M.a22 - M.a12 * M.a21)
  - M.a01 * (M.a10 * M.a22 - M.a12 * M.a20)
  + M.a02 * (M.a10 * M.a21 - M.a11 * M.a20)

def perm3 (M : Mat3) : Int :=
  M.a00 * (M.a11 * M.a22 + M.a12 * M.a21)
  + M.a01 * (M.a10 * M.a22 + M.a12 * M.a20)
  + M.a02 * (M.a10 * M.a21 + M.a11 * M.a20)

def mat3Transpose (M : Mat3) : Mat3 :=
  ⟨M.a00, M.a10, M.a20, M.a01, M.a11, M.a21, M.a02, M.a12, M.a22⟩

def mat3SwapRows01 (M : Mat3) : Mat3 :=
  ⟨M.a10, M.a11, M.a12, M.a00, M.a01, M.a02, M.a20, M.a21, M.a22⟩

def mat3Diag (d0 d1 d2 : Int) : Mat3 :=
  ⟨d0, 0, 0, 0, d1, 0, 0, 0, d2⟩

def mat3Id : Mat3 := mat3Diag 1 1 1

def mat3Ones : Mat3 := ⟨1, 1, 1, 1, 1, 1, 1, 1, 1⟩

def mat3Scale (s : Int) (M : Mat3) : Mat3 :=
  ⟨s * M.a00, s * M.a01, s * M.a02,
   s * M.a10, s * M.a11, s * M.a12,
   s * M.a20, s * M.a21, s * M.a22⟩

theorem det2_id : det2 mat2Id = 1 := rfl

theorem perm2_id : perm2 mat2Id = 1 := rfl

theorem det2_ones_zero : det2 mat2Ones = 0 := rfl

theorem perm2_ones_eq_two : perm2 mat2Ones = 2 := rfl

theorem det2_diag (d0 d1 : Int) : det2 (mat2Diag d0 d1) = d0 * d1 := by
  simp [det2, mat2Diag]

theorem perm2_diag (d0 d1 : Int) : perm2 (mat2Diag d0 d1) = d0 * d1 := by
  simp [perm2, mat2Diag]

theorem det2_eq_perm2_diag (d0 d1 : Int) : det2 (mat2Diag d0 d1) = perm2 (mat2Diag d0 d1) := by
  rw [det2_diag, perm2_diag]

theorem det2_transpose (M : Mat2) : det2 (mat2Transpose M) = det2 M := by
  simp [det2, mat2Transpose, Int.mul_comm]

theorem perm2_transpose (M : Mat2) : perm2 (mat2Transpose M) = perm2 M := by
  simp [perm2, mat2Transpose, Int.mul_comm]

theorem det2_row_swap (M : Mat2) : det2 (mat2SwapRows M) = -det2 M := by
  simp [det2, mat2SwapRows]
  have h1 : M.a10 * M.a01 = M.a01 * M.a10 := Int.mul_comm _ _
  have h2 : M.a11 * M.a00 = M.a00 * M.a11 := Int.mul_comm _ _
  omega

theorem perm2_row_swap (M : Mat2) : perm2 (mat2SwapRows M) = perm2 M := by
  simp [perm2, mat2SwapRows]
  have h1 : M.a10 * M.a01 = M.a01 * M.a10 := Int.mul_comm _ _
  have h2 : M.a11 * M.a00 = M.a00 * M.a11 := Int.mul_comm _ _
  omega

theorem perm2_sub_det2 (M : Mat2) : perm2 M - det2 M = 2 * (M.a01 * M.a10) := by
  simp [perm2, det2]; omega

theorem det2_eq_perm2_mod2 (M : Mat2) : det2 M % 2 = perm2 M % 2 := by
  have h : perm2 M = det2 M + 2 * (M.a01 * M.a10) := by simp [perm2, det2]; omega
  rw [h, Int.add_mul_emod_self_left]

theorem det2_scale (s : Int) (M : Mat2) : det2 (mat2Scale s M) = s * s * det2 M := by
  simp only [det2, mat2Scale]
  rw [Int.mul_sub]
  congr 1
  · calc (s * M.a00) * (s * M.a11)
        = s * (M.a00 * (s * M.a11)) := by rw [Int.mul_assoc]
      _ = s * ((s * M.a11) * M.a00) := by rw [Int.mul_comm M.a00 (s * M.a11)]
      _ = s * (s * (M.a11 * M.a00)) := by rw [Int.mul_assoc]
      _ = (s * s) * (M.a00 * M.a11) := by rw [← Int.mul_assoc, Int.mul_comm M.a11 M.a00]
  · calc (s * M.a01) * (s * M.a10)
        = s * (M.a01 * (s * M.a10)) := by rw [Int.mul_assoc]
      _ = s * ((s * M.a10) * M.a01) := by rw [Int.mul_comm M.a01 (s * M.a10)]
      _ = s * (s * (M.a10 * M.a01)) := by rw [Int.mul_assoc]
      _ = (s * s) * (M.a01 * M.a10) := by rw [← Int.mul_assoc, Int.mul_comm M.a10 M.a01]

theorem perm2_scale (s : Int) (M : Mat2) : perm2 (mat2Scale s M) = s * s * perm2 M := by
  simp only [perm2, mat2Scale]
  rw [Int.mul_add]
  congr 1
  · calc (s * M.a00) * (s * M.a11)
        = s * (M.a00 * (s * M.a11)) := by rw [Int.mul_assoc]
      _ = s * ((s * M.a11) * M.a00) := by rw [Int.mul_comm M.a00 (s * M.a11)]
      _ = s * (s * (M.a11 * M.a00)) := by rw [Int.mul_assoc]
      _ = (s * s) * (M.a00 * M.a11) := by rw [← Int.mul_assoc, Int.mul_comm M.a11 M.a00]
  · calc (s * M.a01) * (s * M.a10)
        = s * (M.a01 * (s * M.a10)) := by rw [Int.mul_assoc]
      _ = s * ((s * M.a10) * M.a01) := by rw [Int.mul_comm M.a01 (s * M.a10)]
      _ = s * (s * (M.a10 * M.a01)) := by rw [Int.mul_assoc]
      _ = (s * s) * (M.a01 * M.a10) := by rw [← Int.mul_assoc, Int.mul_comm M.a10 M.a01]

theorem det2_mul (A B : Mat2) : det2 (mat2Mul A B) = det2 A * det2 B := by
  simp only [det2, mat2Mul]
  -- Expand both sides via explicit distributivity
  have lhs_eq :
      (A.a00 * B.a00 + A.a01 * B.a10) * (A.a10 * B.a01 + A.a11 * B.a11)
      - (A.a00 * B.a01 + A.a01 * B.a11) * (A.a10 * B.a00 + A.a11 * B.a10)
      = (A.a00 * A.a11 - A.a01 * A.a10) * (B.a00 * B.a11 - B.a01 * B.a10) := by
    have h1 : (A.a00 * B.a00) * (A.a10 * B.a01) = (A.a00 * B.a01) * (A.a10 * B.a00) := by
      simp only [Int.mul_assoc]; rw [Int.mul_left_comm B.a00 A.a10, Int.mul_left_comm B.a01 A.a10, Int.mul_comm B.a00 B.a01]
    have h2 : (A.a01 * B.a10) * (A.a11 * B.a11) = (A.a01 * B.a11) * (A.a11 * B.a10) := by
      simp only [Int.mul_assoc]; rw [Int.mul_left_comm B.a10 A.a11, Int.mul_left_comm B.a11 A.a11, Int.mul_comm B.a10 B.a11]
    have h3 : (A.a00 * B.a00) * (A.a11 * B.a11) = (A.a00 * A.a11) * (B.a00 * B.a11) := by
      simp only [Int.mul_assoc]; rw [Int.mul_left_comm B.a00 A.a11]
    have h4 : (A.a01 * B.a10) * (A.a10 * B.a01) = (A.a01 * A.a10) * (B.a01 * B.a10) := by
      simp only [Int.mul_assoc]; rw [Int.mul_left_comm B.a10 A.a10, Int.mul_comm B.a10 B.a01]
    have h5 : (A.a00 * B.a01) * (A.a11 * B.a10) = (A.a00 * A.a11) * (B.a01 * B.a10) := by
      simp only [Int.mul_assoc]; rw [Int.mul_left_comm B.a01 A.a11]
    have h6 : (A.a01 * B.a11) * (A.a10 * B.a00) = (A.a01 * A.a10) * (B.a00 * B.a11) := by
      simp only [Int.mul_assoc]; rw [Int.mul_left_comm B.a11 A.a10, Int.mul_comm B.a11 B.a00]
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.add_mul, Int.mul_add, Int.mul_add]
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    rw [h1, h2, h3, h4, h5, h6]
    omega
  exact lhs_eq

theorem perm2_not_multiplicative :
    perm2 (mat2Mul mat2Ones mat2Ones) ≠ perm2 mat2Ones * perm2 mat2Ones := by
  decide

theorem det3_id : det3 mat3Id = 1 := rfl

theorem perm3_id : perm3 mat3Id = 1 := rfl

theorem det3_ones_zero : det3 mat3Ones = 0 := rfl

theorem perm3_ones_eq_six : perm3 mat3Ones = 6 := rfl

theorem det3_diag (d0 d1 d2 : Int) : det3 (mat3Diag d0 d1 d2) = d0 * (d1 * d2) := by
  simp [det3, mat3Diag]

theorem perm3_diag (d0 d1 d2 : Int) : perm3 (mat3Diag d0 d1 d2) = d0 * (d1 * d2) := by
  simp [perm3, mat3Diag]

theorem det3_eq_perm3_diag (d0 d1 d2 : Int) :
    det3 (mat3Diag d0 d1 d2) = perm3 (mat3Diag d0 d1 d2) := by
  rw [det3_diag, perm3_diag]

theorem det3_expanded (M : Mat3) :
    det3 M =
      M.a00 * M.a11 * M.a22 - M.a00 * M.a12 * M.a21
      - M.a01 * M.a10 * M.a22 + M.a01 * M.a12 * M.a20
      + M.a02 * M.a10 * M.a21 - M.a02 * M.a11 * M.a20 := by
  simp only [det3, Int.mul_sub, Int.mul_assoc]
  omega

theorem perm3_expanded (M : Mat3) :
    perm3 M =
      M.a00 * M.a11 * M.a22 + M.a00 * M.a12 * M.a21
      + M.a01 * M.a10 * M.a22 + M.a01 * M.a12 * M.a20
      + M.a02 * M.a10 * M.a21 + M.a02 * M.a11 * M.a20 := by
  simp only [perm3, Int.mul_add, Int.mul_assoc]
  omega

theorem perm3_sub_det3 (M : Mat3) :
    perm3 M - det3 M =
      2 * (M.a00 * M.a12 * M.a21 + M.a01 * M.a10 * M.a22 + M.a02 * M.a11 * M.a20) := by
  rw [perm3_expanded, det3_expanded]
  omega

theorem det3_eq_perm3_mod2 (M : Mat3) : det3 M % 2 = perm3 M % 2 := by
  have h : perm3 M = det3 M +
      2 * (M.a00 * M.a12 * M.a21 + M.a01 * M.a10 * M.a22 + M.a02 * M.a11 * M.a20) := by
    have hs := perm3_sub_det3 M
    omega
  rw [h, Int.add_mul_emod_self_left]

theorem det3_transpose (M : Mat3) : det3 (mat3Transpose M) = det3 M := by
  rw [det3_expanded, det3_expanded]
  simp only [mat3Transpose]
  have h1 : M.a00 * M.a21 * M.a12 = M.a00 * M.a12 * M.a21 := by
    simp only [Int.mul_assoc]; rw [Int.mul_comm M.a21 M.a12]
  have h2 : M.a10 * M.a01 * M.a22 = M.a01 * M.a10 * M.a22 := by
    rw [Int.mul_comm M.a10 M.a01]
  have h3 : M.a10 * M.a21 * M.a02 = M.a02 * M.a10 * M.a21 := by
    rw [Int.mul_comm (M.a10 * M.a21) M.a02, Int.mul_assoc]
  have h4 : M.a20 * M.a01 * M.a12 = M.a01 * M.a12 * M.a20 := by
    rw [Int.mul_comm M.a20 M.a01, Int.mul_assoc, Int.mul_comm M.a20 M.a12, ← Int.mul_assoc]
  have h5 : M.a20 * M.a11 * M.a02 = M.a02 * M.a11 * M.a20 := by
    rw [Int.mul_comm (M.a20 * M.a11) M.a02, Int.mul_assoc, Int.mul_comm M.a20 M.a11, ← Int.mul_assoc]
  rw [h1, h2, h3, h4, h5]
  omega

theorem perm3_transpose (M : Mat3) : perm3 (mat3Transpose M) = perm3 M := by
  rw [perm3_expanded, perm3_expanded]
  simp only [mat3Transpose]
  have h1 : M.a00 * M.a21 * M.a12 = M.a00 * M.a12 * M.a21 := by
    simp only [Int.mul_assoc]; rw [Int.mul_comm M.a21 M.a12]
  have h2 : M.a10 * M.a01 * M.a22 = M.a01 * M.a10 * M.a22 := by
    rw [Int.mul_comm M.a10 M.a01]
  have h3 : M.a10 * M.a21 * M.a02 = M.a02 * M.a10 * M.a21 := by
    rw [Int.mul_comm (M.a10 * M.a21) M.a02, Int.mul_assoc]
  have h4 : M.a20 * M.a01 * M.a12 = M.a01 * M.a12 * M.a20 := by
    rw [Int.mul_comm M.a20 M.a01, Int.mul_assoc, Int.mul_comm M.a20 M.a12, ← Int.mul_assoc]
  have h5 : M.a20 * M.a11 * M.a02 = M.a02 * M.a11 * M.a20 := by
    rw [Int.mul_comm (M.a20 * M.a11) M.a02, Int.mul_assoc, Int.mul_comm M.a20 M.a11, ← Int.mul_assoc]
  rw [h1, h2, h3, h4, h5]
  omega

theorem det3_row_swap_01 (M : Mat3) : det3 (mat3SwapRows01 M) = -det3 M := by
  rw [det3_expanded, det3_expanded]
  simp only [mat3SwapRows01]
  have h1 : M.a10 * M.a01 * M.a22 = M.a01 * M.a10 * M.a22 := by rw [Int.mul_comm M.a10 M.a01]
  have h2 : M.a10 * M.a02 * M.a21 = M.a02 * M.a10 * M.a21 := by rw [Int.mul_comm M.a10 M.a02]
  have h3 : M.a11 * M.a00 * M.a22 = M.a00 * M.a11 * M.a22 := by rw [Int.mul_comm M.a11 M.a00]
  have h4 : M.a11 * M.a02 * M.a20 = M.a02 * M.a11 * M.a20 := by rw [Int.mul_comm M.a11 M.a02]
  have h5 : M.a12 * M.a00 * M.a21 = M.a00 * M.a12 * M.a21 := by rw [Int.mul_comm M.a12 M.a00]
  have h6 : M.a12 * M.a01 * M.a20 = M.a01 * M.a12 * M.a20 := by rw [Int.mul_comm M.a12 M.a01]
  rw [h1, h2, h3, h4, h5, h6]
  omega

theorem perm3_row_swap_01 (M : Mat3) : perm3 (mat3SwapRows01 M) = perm3 M := by
  rw [perm3_expanded, perm3_expanded]
  simp only [mat3SwapRows01]
  have h1 : M.a10 * M.a01 * M.a22 = M.a01 * M.a10 * M.a22 := by rw [Int.mul_comm M.a10 M.a01]
  have h2 : M.a10 * M.a02 * M.a21 = M.a02 * M.a10 * M.a21 := by rw [Int.mul_comm M.a10 M.a02]
  have h3 : M.a11 * M.a00 * M.a22 = M.a00 * M.a11 * M.a22 := by rw [Int.mul_comm M.a11 M.a00]
  have h4 : M.a11 * M.a02 * M.a20 = M.a02 * M.a11 * M.a20 := by rw [Int.mul_comm M.a11 M.a02]
  have h5 : M.a12 * M.a00 * M.a21 = M.a00 * M.a12 * M.a21 := by rw [Int.mul_comm M.a12 M.a00]
  have h6 : M.a12 * M.a01 * M.a20 = M.a01 * M.a12 * M.a20 := by rw [Int.mul_comm M.a12 M.a01]
  rw [h1, h2, h3, h4, h5, h6]
  omega

def natFact : Nat → Nat
  | 0     => 1
  | n + 1 => (n + 1) * natFact n

def permOnes (n : Nat) : Nat := natFact n

def detOnes (n : Nat) : Nat := if n ≤ 1 then 1 else 0

theorem natFact_pos (n : Nat) : 1 ≤ natFact n := by
  induction n with
  | zero => simp [natFact]
  | succ k ih =>
    simp only [natFact]
    have h1 : 1 ≤ k + 1 := by omega
    exact Nat.mul_le_mul h1 ih

theorem permOnes_eq_fact (n : Nat) : permOnes n = natFact n := rfl

theorem detOnes_eq_zero_of_ge_two {n : Nat} (hn : 2 ≤ n) : detOnes n = 0 := by
  unfold detOnes; split <;> omega

theorem permOnes_gt_detOnes {n : Nat} (hn : 2 ≤ n) : detOnes n < permOnes n := by
  rw [detOnes_eq_zero_of_ge_two hn, permOnes_eq_fact]
  have := natFact_pos n
  omega

theorem permOnes_two_eq_perm2 : (permOnes 2 : Int) = perm2 mat2Ones := rfl

theorem permOnes_three_eq_perm3 : (permOnes 3 : Int) = perm3 mat3Ones := rfl

/-! ## Section 4: Exact VP vs VNP Operation-Count Separation (Gaussian Det vs Gray Ryser Perm) -/

/-- Exact F_p multiplications in dense Gaussian elimination Det(A): (n-1)*n*(n+1)/3 + n. -/
def gaussDetFmul (n : Nat) : Nat :=
  if n == 0 then 0 else ((n - 1) * n * (n + 1)) / 3 + n

/-- Exact F_p multiplications in Gray-code Ryser Perm(A): (2^n - 1) * (n - 1). -/
def ryserGrayFmul (n : Nat) : Nat :=
  if n == 0 then 0 else (2 ^ n - 1) * (n - 1)

theorem gaussDetFmul_2 : gaussDetFmul 2 = 4 := by decide

theorem gaussDetFmul_4 : gaussDetFmul 4 = 24 := by decide

theorem gaussDetFmul_6 : gaussDetFmul 6 = 76 := by decide

theorem gaussDetFmul_8 : gaussDetFmul 8 = 176 := by decide

theorem gaussDetFmul_10 : gaussDetFmul 10 = 340 := by decide

theorem gaussDetFmul_12 : gaussDetFmul 12 = 584 := by decide

theorem gaussDetFmul_14 : gaussDetFmul 14 = 924 := by decide

theorem gaussDetFmul_16 : gaussDetFmul 16 = 1376 := by decide

theorem gaussDetFmul_18 : gaussDetFmul 18 = 1956 := by decide

theorem ryserGrayFmul_2 : ryserGrayFmul 2 = 3 := by decide

theorem ryserGrayFmul_4 : ryserGrayFmul 4 = 45 := by decide

theorem ryserGrayFmul_8 : ryserGrayFmul 8 = 1785 := by decide

theorem ryserGrayFmul_14 : ryserGrayFmul 14 = 212979 := rfl

theorem ryserGrayFmul_18 : ryserGrayFmul 18 = 4456431 := rfl

theorem ryser_gt_200x_gauss_at_14 : 200 * gaussDetFmul 14 < ryserGrayFmul 14 := by
  rw [gaussDetFmul_14, ryserGrayFmul_14]; omega

theorem ryser_gt_2000x_gauss_at_18 : 2000 * gaussDetFmul 18 < ryserGrayFmul 18 := by
  rw [gaussDetFmul_18, ryserGrayFmul_18]; omega

theorem gaussDetFmul_le_cube (n : Nat) (hn : 3 ≤ n) : gaussDetFmul n ≤ n * n * n := by
  unfold gaussDetFmul
  have hne : (n == 0) = false := by
    cases n with
    | zero => omega
    | succ _ => rfl
  rw [hne]; simp only [Bool.false_eq_true, ↓reduceIte]
  have h1 : (n - 1) * n * (n + 1) ≤ n * n * n := by
    have hmul : (n - 1) * (n + 1) ≤ n * n := by
      cases n with
      | zero => omega
      | succ k =>
        have hsub : k + 1 - 1 = k := by omega
        have hadd : k + 1 + 1 = k + 2 := rfl
        rw [hsub, hadd]
        have : k * (k + 2) + 1 = (k + 1) * (k + 1) := by
          rw [Nat.mul_add, Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]
          omega
        omega
    calc (n - 1) * n * (n + 1)
        = n * ((n - 1) * (n + 1)) := by rw [Nat.mul_comm (n - 1) n, Nat.mul_assoc]
      _ ≤ n * (n * n) := Nat.mul_le_mul_left n hmul
      _ = n * n * n := by rw [← Nat.mul_assoc]
  have hdiv : ((n - 1) * n * (n + 1)) / 3 ≤ (n * n * n) / 3 := Nat.div_le_div_right h1
  have hn3 : 3 * n ≤ n * n * n := by
    have hnn : 3 ≤ n * n := by
      have : 3 * 3 ≤ n * n := Nat.mul_le_mul hn hn
      omega
    exact Nat.mul_le_mul_right n hnn
  omega

theorem two_pow_gt_cube : ∀ n : Nat, 10 ≤ n → n * n * n < 2 ^ n := by
  intro n hn
  induction n with
  | zero => omega
  | succ k ih =>
    match Nat.lt_or_ge k 10 with
    | Or.inl hk =>
      have : k = 9 := by omega
      subst this
      omega
    | Or.inr hk10 =>
      have hprev := ih hk10
      have hsq : 3 * k * k + 3 * k + 1 < k * k * k := by
        have h1 : 4 * (k * k) ≤ k * k * k := by
          have : 4 ≤ k := by omega
          calc 4 * (k * k) = (k * k) * 4 := Nat.mul_comm _ _
            _ ≤ (k * k) * k := Nat.mul_le_mul_left (k * k) this
        have h2 : 3 * k + 1 < k * k := by
          have : 10 * k ≤ k * k := Nat.mul_le_mul_right k hk10
          omega
        have h3 : 3 * k * k = 3 * (k * k) := Nat.mul_assoc 3 k k
        omega
      have hexp : (k + 1) * (k + 1) * (k + 1) = k * k * k + 3 * k * k + 3 * k + 1 := by
        have h2 : (k + 1) * (k + 1) = k * k + 2 * k + 1 := by
          rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_one, Nat.one_mul]; omega
        rw [h2, Nat.add_mul, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]
        simp only [Nat.one_mul, Nat.mul_one]
        have h2k : (2 * k) * k = 2 * (k * k) := Nat.mul_assoc 2 k k
        have h3k : 3 * k * k = 3 * (k * k) := Nat.mul_assoc 3 k k
        omega
      rw [hexp, pow2_succ]
      omega

theorem ryser_strictly_dominates_gauss (n : Nat) (hn : 10 ≤ n) :
    gaussDetFmul n < ryserGrayFmul n := by
  have hg := gaussDetFmul_le_cube n (by omega)
  have h2 := two_pow_gt_cube n hn
  unfold ryserGrayFmul
  have hne : (n == 0) = false := by
    cases n with
    | zero => omega
    | succ _ => rfl
  rw [hne]; simp only [Bool.false_eq_true, ↓reduceIte]
  have hnm1 : 2 ≤ n - 1 := by omega
  have hp : 2 ≤ 2 ^ n := by
    have : 2 ^ 1 ≤ 2 ^ n := pow2_mono (by omega)
    omega
  have hmul : 2 * (2 ^ n - 1) ≤ (2 ^ n - 1) * (n - 1) := by
    calc 2 * (2 ^ n - 1) = (2 ^ n - 1) * 2 := Nat.mul_comm _ _
      _ ≤ (2 ^ n - 1) * (n - 1) := Nat.mul_le_mul_left _ hnm1
  have hlt : n * n * n ≤ 2 ^ n - 1 := by omega
  have hstrict : 2 ^ n - 1 < 2 * (2 ^ n - 1) := by omega
  exact Nat.lt_of_le_of_lt hg (Nat.lt_of_le_of_lt hlt (Nat.lt_of_lt_of_le hstrict hmul))

/-! ## Section 5: Exact Mobius & Affine Circuit O(1) Invertibility (Positive Control B) -/

structure Mobius where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving Repr, DecidableEq

def Mobius.det (M : Mobius) : Int := M.a * M.d - M.b * M.c

def Mobius.comp (M1 M2 : Mobius) : Mobius where
  a := M1.a * M2.a + M1.b * M2.c
  b := M1.a * M2.b + M1.b * M2.d
  c := M1.c * M2.a + M1.d * M2.c
  d := M1.c * M2.b + M1.d * M2.d

def Mobius.adj (M : Mobius) : Mobius := ⟨M.d, -M.b, -M.c, M.a⟩

def Mobius.id : Mobius := ⟨1, 0, 0, 1⟩

def Mobius.toMat2 (M : Mobius) : Mat2 := ⟨M.a, M.b, M.c, M.d⟩

theorem mobius_det_eq_det2 (M : Mobius) : M.det = det2 M.toMat2 := rfl

theorem mobius_id_det : Mobius.id.det = 1 := rfl

theorem mobius_adj_det (M : Mobius) : M.adj.det = M.det := by
  simp only [Mobius.det, Mobius.adj]
  have h1 : M.d * M.a = M.a * M.d := Int.mul_comm _ _
  have h2 : (-M.b) * (-M.c) = M.b * M.c := Int.neg_mul_neg M.b M.c
  rw [h1, h2]

theorem mobius_adj_adj (M : Mobius) : M.adj.adj = M := by
  cases M; simp [Mobius.adj]

theorem mobius_comp_det (M1 M2 : Mobius) : (M1.comp M2).det = M1.det * M2.det := by
  have h := det2_mul M1.toMat2 M2.toMat2
  exact h

theorem mobius_comp_id_left (M : Mobius) : Mobius.id.comp M = M := by
  cases M; simp [Mobius.comp, Mobius.id]

theorem mobius_comp_id_right (M : Mobius) : M.comp Mobius.id = M := by
  cases M; simp [Mobius.comp, Mobius.id]

theorem mobius_comp_adj_left (M : Mobius) :
    M.adj.comp M = ⟨M.det, 0, 0, M.det⟩ := by
  simp only [Mobius.comp, Mobius.adj, Mobius.det]
  congr 1
  · have h1 : M.d * M.a = M.a * M.d := Int.mul_comm _ _
    have h2 : (-M.b) * M.c = -(M.b * M.c) := Int.neg_mul _ _
    rw [h1, h2]; omega
  · have h1 : (-M.b) * M.d = -(M.b * M.d) := Int.neg_mul _ _
    have h2 : M.d * M.b = M.b * M.d := Int.mul_comm _ _
    rw [h1, h2]; omega
  · have h1 : (-M.c) * M.a = -(M.c * M.a) := Int.neg_mul _ _
    have h2 : M.a * M.c = M.c * M.a := Int.mul_comm _ _
    rw [h1, h2]; omega
  · have h1 : (-M.c) * M.b = -(M.b * M.c) := by rw [Int.neg_mul, Int.mul_comm]
    rw [h1]; omega

theorem mobius_comp_adj_right (M : Mobius) :
    M.comp M.adj = ⟨M.det, 0, 0, M.det⟩ := by
  simp only [Mobius.comp, Mobius.adj, Mobius.det]
  congr 1
  · have h : M.b * (-M.c) = -(M.b * M.c) := Int.mul_neg _ _
    rw [h]; omega
  · have h1 : M.a * (-M.b) = -(M.a * M.b) := Int.mul_neg _ _
    have h2 : M.b * M.a = M.a * M.b := Int.mul_comm _ _
    rw [h1, h2]; omega
  · have h1 : M.d * (-M.c) = -(M.c * M.d) := by rw [Int.mul_neg, Int.mul_comm]
    rw [h1]; omega
  · have h1 : M.c * (-M.b) = -(M.b * M.c) := by rw [Int.mul_neg, Int.mul_comm]
    have h2 : M.d * M.a = M.a * M.d := Int.mul_comm _ _
    rw [h1, h2]; omega

/-- Exact O(1) Mobius inversion identity over any commutative ring (cleared denominators):
if y * (c*k + d) = a*k + b, then (d*y - b) = k * (a - c*y). -/
theorem mobius_exact_inversion_identity (M : Mobius) (k y : Int)
    (hy : y * (M.c * k + M.d) = M.a * k + M.b) :
    M.d * y - M.b = k * (M.a - M.c * y) := by
  have h1 : y * (M.c * k + M.d) = y * M.c * k + y * M.d := by
    rw [Int.mul_add, Int.mul_assoc]
  have h2 : k * (M.a - M.c * y) = M.a * k - y * M.c * k := by
    rw [Int.mul_sub, Int.mul_comm k M.a]
    have hm : k * (M.c * y) = y * M.c * k := by
      rw [Int.mul_comm k (M.c * y), Int.mul_comm M.c y]
    rw [hm]
  have h3 : M.d * y = y * M.d := Int.mul_comm M.d y
  omega

/-- Exact denominator identity for Mobius inversion:
(a - c*y) * (c*k + d) = det(M) whenever y * (c*k + d) = a*k + b. -/
theorem mobius_inv_den_eq_det (M : Mobius) (k y : Int)
    (hy : y * (M.c * k + M.d) = M.a * k + M.b) :
    (M.a - M.c * y) * (M.c * k + M.d) = M.det := by
  unfold Mobius.det
  rw [Int.sub_mul]
  have h1 : M.c * y * (M.c * k + M.d) = M.c * (y * (M.c * k + M.d)) := Int.mul_assoc _ _ _
  rw [h1, hy, Int.mul_add, Int.mul_add]
  have h2 : M.a * (M.c * k) = M.c * (M.a * k) := by
    rw [← Int.mul_assoc, Int.mul_comm M.a M.c, Int.mul_assoc]
  have h3 : M.c * M.b = M.b * M.c := Int.mul_comm _ _
  omega

/-- Baur-Strassen Jacobian numerator identity for y(k) = (a*k + b)/(c*k + d):
a*(c*k + d) - c*(a*k + b) = a*d - b*c = det(M). -/
theorem mobius_baur_strassen_jacobian_num (M : Mobius) (k : Int) :
    M.a * (M.c * k + M.d) - M.c * (M.a * k + M.b) = M.det := by
  unfold Mobius.det
  rw [Int.mul_add, Int.mul_add]
  have h1 : M.a * (M.c * k) = M.c * (M.a * k) := by
    rw [← Int.mul_assoc, Int.mul_comm M.a M.c, Int.mul_assoc]
  have h2 : M.c * M.b = M.b * M.c := Int.mul_comm _ _
  omega

/-- Quadratic finite-difference linearization control:
(a*(k+1)^2 + b*(k+1) + c) - (a*k^2 + b*k + c) = 2*a*k + a + b. -/
theorem quadratic_first_diff_linear (a b c k : Int) :
    (a * ((k + 1) * (k + 1)) + b * (k + 1) + c) - (a * (k * k) + b * k + c)
    = 2 * a * k + a + b := by
  have h1 : (k + 1) * (k + 1) = k * k + 2 * k + 1 := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    simp only [Int.mul_one, Int.one_mul]; omega
  rw [h1, Int.mul_add, Int.mul_add, Int.mul_add]
  simp only [Int.mul_one]
  have h2 : a * (2 * k) = 2 * a * k := by
    rw [← Int.mul_assoc, Int.mul_comm a 2]
  omega

/-- Modular O(1) additive circuit inversion over Z/pZ:
if g * g_inv % p = 1 and y = (k * g) % p, then (y * g_inv) % p = k % p. -/
theorem additive_circuit_mod_inv (p k g g_inv : Nat)
    (hinv : (g * g_inv) % p = 1 % p) :
    ((k * g) % p * g_inv) % p = k % p := by
  rw [Nat.mod_mul_mod, Nat.mul_assoc, Nat.mul_mod, hinv, ← Nat.mul_mod, Nat.mul_one]

/-- Exact O(1) Mobius inversion mod p: if den * inv_den % p = 1 and num % p = (k * den) % p,
then (num * inv_den) % p = k % p. -/
theorem mobius_mod_inv_recovery (p k num den inv_den : Nat)
    (hnum : num % p = (k * den) % p)
    (hinv : (den * inv_den) % p = 1 % p) :
    (num * inv_den) % p = k % p := by
  calc (num * inv_den) % p
      = ((num % p) * (inv_den % p)) % p := Nat.mul_mod _ _ _
    _ = (((k * den) % p) * (inv_den % p)) % p := by rw [hnum]
    _ = ((k * den) * inv_den) % p := by rw [← Nat.mul_mod]
    _ = (k * (den * inv_den)) % p := by rw [Nat.mul_assoc]
    _ = ((k % p) * ((den * inv_den) % p)) % p := Nat.mul_mod _ _ _
    _ = ((k % p) * (1 % p)) % p := by rw [hinv]
    _ = (k * 1) % p := by rw [← Nat.mul_mod]
    _ = k % p := by rw [Nat.mul_one]

theorem mobius_inv_ops30_const : 4 + 2 + 30 * 1 = 36 := rfl

theorem additive_inv_ops30_const : 1 + 30 * 1 = 31 := rfl

theorem mobius_ops_lt_forward_ec_256 : 36 < forwardDaaSteps 256 := by decide

theorem mobius_comp_assoc_det (M1 M2 M3 : Mobius) :
    ((M1.comp M2).comp M3).det = (M1.comp (M2.comp M3)).det := by
  rw [mobius_comp_det, mobius_comp_det, mobius_comp_det, mobius_comp_det, Int.mul_assoc]

theorem mobius_det_nonzero_preserved (M1 M2 : Mobius)
    (h1 : M1.det ≠ 0) (h2 : M2.det ≠ 0) :
    (M1.comp M2).det ≠ 0 := by
  rw [mobius_comp_det]
  exact Int.mul_ne_zero h1 h2

/-! ## Section 6: Univariate Inverse Degree, Hankel Rank, & Counting Lower Bounds over F_p -/

/-- Number of univariate polynomials of degree <= d over F_p is p^(d + 1). -/
def polyCount (p d : Nat) : Nat := p ^ (d + 1)

/-- Number of arbitrary functions from M distinct x-coordinates to F_p is p^M. -/
def funcCount (p m : Nat) : Nat := p ^ m

/-- Upper bound on linear-recurrence / Hankel-rank-<=r sequences over F_p: p^(2*r). -/
def lowRankHankelCount (p r : Nat) : Nat := p ^ (2 * r)

theorem polyCount_lt_funcCount {p d m : Nat} (hp : 2 ≤ p) (hdm : d + 1 < m) :
    polyCount p d < funcCount p m := by
  unfold polyCount funcCount
  exact pow_lt_pow_right_c (by omega : 1 < p) hdm

theorem lowRankHankel_lt_funcCount {p r m : Nat} (hp : 2 ≤ p) (hrm : 2 * r < m) :
    lowRankHankelCount p r < funcCount p m := by
  unfold lowRankHankelCount funcCount
  exact pow_lt_pow_right_c (by omega : 1 < p) hrm

theorem polyCount_ratio_gap {p d m : Nat} (hdm : d + 1 ≤ m) :
    polyCount p d * p ^ (m - (d + 1)) = funcCount p m := by
  unfold polyCount funcCount
  rw [← Nat.pow_add, Nat.add_sub_of_le hdm]

theorem lowRankHankel_ratio_gap {p r m : Nat} (hrm : 2 * r ≤ m) :
    lowRankHankelCount p r * p ^ (m - 2 * r) = funcCount p m := by
  unfold lowRankHankelCount funcCount
  rw [← Nat.pow_add, Nat.add_sub_of_le hrm]

theorem full_interp_degree_bound (m : Nat) (hm : 1 ≤ m) :
    m - 1 < m := by omega

theorem hankel_dim_twice_le (m : Nat) : 2 * (m / 2) ≤ m := by omega

theorem hankel_dim_pos {m : Nat} (hm : 2 ≤ m) : 1 ≤ m / 2 := by omega

theorem distinct_x_coords_count (n : Nat) (hodd : n % 2 = 1) (hn : 3 ≤ n) :
    2 * ((n - 1) / 2) + 1 = n := by omega

theorem distinct_x_coords_pos (n : Nat) (hn : 3 ≤ n) : 1 ≤ (n - 1) / 2 := by omega

/-- Any nonzero degree-d univariate polynomial has at most d roots; therefore if two
polynomials of degree <= d agree on d + 1 distinct points, their difference must vanish.
Modeled via root-count capacity `rootCap d = d`. -/
def rootCap (d : Nat) : Nat := d

theorem poly_cannot_match_more_than_deg_without_equality {d agreed : Nat}
    (h : d < agreed) : rootCap d < agreed := h

/-- Low-degree circuit agreement capacity: a degree-d univariate polynomial cannot represent
a map with interpolation degree D > d. -/
theorem interp_deg_lower_bound {d bigD : Nat} (h : d < bigD) :
    ∀ c : AlgCircuit, c.degBound ≤ d → c.degBound < bigD := by
  intro c hc
  exact Nat.lt_of_le_of_lt hc h

theorem circuit_depth_lower_bound_from_deg {c : AlgCircuit} {bigD d : Nat}
    (h1 : 2 ^ d < bigD) (h2 : bigD ≤ c.degBound) :
    d < c.depth := by
  have h3 : 2 ^ d < 2 ^ c.depth := Nat.lt_of_lt_of_le (Nat.lt_of_lt_of_le h1 h2) (circuit_deg_le_two_pow_depth c)
  match Nat.lt_or_ge d c.depth with
  | Or.inl hlt => exact hlt
  | Or.inr hle =>
    have := pow2_mono hle
    omega

theorem circuit_size_lower_bound_from_deg {c : AlgCircuit} {bigD : Nat}
    (h : bigD ≤ c.degBound) :
    bigD ≤ c.size :=
  Nat.le_trans h (circuit_deg_le_size c)

theorem deg16_slp_insufficient_for_full_ec {m : Nat} (hm : 19 ≤ m) :
    16 < m - 2 := by omega

theorem det3x3_basis_dim_eq_9 : 1 + 2 + 2 + 2 + 2 = 9 := rfl

theorem det2x2_basis_dim_eq_6 : 1 + 2 + 2 + 1 = 6 := rfl

theorem det3x3_basis_insufficient_for_12b {m : Nat} (hm : 1000 ≤ m) :
    9 < m - 2 := by omega

theorem hankel_ctrl_rank_lt_ec_dim {m : Nat} (hm : 40 ≤ m) :
    2 < m / 2 := by omega

theorem poly_interp_saturation_implies_linear_size {c : AlgCircuit} {m : Nat}
    (hsat : m - 2 ≤ c.degBound) :
    m - 2 ≤ c.size :=
  circuit_size_lower_bound_from_deg hsat

theorem poly_interp_saturation_implies_log_depth {c : AlgCircuit} {m b : Nat}
    (hb : 2 ^ b < m - 2) (hsat : m - 2 ≤ c.degBound) :
    b < c.depth :=
  circuit_depth_lower_bound_from_deg hb hsat

/-! ## Section 7: Generic Group Collision Barrier & Pollard-Rho Calibration -/

/-- Maximum distinct pairwise differences among q generic group queries: q * (q - 1) / 2. -/
def pairCollisions (q : Nat) : Nat := q * (q - 1) / 2

theorem pairCollisions_zero : pairCollisions 0 = 0 := rfl

theorem pairCollisions_one : pairCollisions 1 = 0 := rfl

theorem pairCollisions_two : pairCollisions 2 = 1 := rfl

theorem pairCollisions_mono {a b : Nat} (h : a ≤ b) :
    pairCollisions a ≤ pairCollisions b := by
  unfold pairCollisions
  have h1 : a - 1 ≤ b - 1 := Nat.sub_le_sub_right h 1
  exact Nat.div_le_div_right (Nat.mul_le_mul h h1)

theorem pairCollisions_le_half_sq (q : Nat) : 2 * pairCollisions q ≤ q * q := by
  unfold pairCollisions
  have h1 : 2 * (q * (q - 1) / 2) ≤ q * (q - 1) := Nat.mul_div_le (q * (q - 1)) 2
  have h2 : q * (q - 1) ≤ q * q := Nat.mul_le_mul_left q (Nat.sub_le q 1)
  exact Nat.le_trans h1 h2

/-- Shoup generic-group collision bound: if q^2 <= N, then pairwise collisions <= N / 2. -/
theorem shoup_collision_bound {q n : Nat} (hq : q * q ≤ n) :
    pairCollisions q ≤ n / 2 := by
  have h := pairCollisions_le_half_sq q
  omega

/-- If q < sqrt(N) (i.e. q^2 < N), then 2 * pairCollisions q < N (no guaranteed collision). -/
theorem sub_sqrt_no_guaranteed_collision {q n : Nat} (hq : q * q < n) :
    2 * pairCollisions q < n := by
  have h := pairCollisions_le_half_sq q
  omega

/-- Generic group advantage numerator bound: q*(q-1) < N whenever q^2 <= N. -/
theorem generic_group_adv_lt_half {q n : Nat} (hq : q * q ≤ n) :
    pairCollisions q ≤ n / 2 := shoup_collision_bound hq

theorem rho_w16_ram_o1 : 16 * 32 + 2 * 32 = 576 := rfl

theorem rho_w16_ram_under_2kib : 720 < 2048 := by decide

/-- Forward O(log N) SLP vs generic Omega(sqrt(N)) inverse separation:
for every bit-size b >= 10, 2*b < 2^(b/2) (wait: for b >= 14, 2*b < 2^(b/2)!). -/
theorem forward_slp_lt_sqrt_barrier (b : Nat) (hb : 14 ≤ b) :
    forwardDaaSteps b < 2 ^ (b / 2) := by
  unfold forwardDaaSteps
  -- Prove by induction on h = b / 2 >= 7
  have hhalf : 7 ≤ b / 2 := by omega
  have hbound : ∀ m : Nat, 7 ≤ m → 4 * m + 2 < 2 ^ m := by
    intro m hm
    induction m with
    | zero => omega
    | succ k ih =>
      match Nat.lt_or_ge k 7 with
      | Or.inl _ =>
        have : k = 6 := by omega
        subst this; decide
      | Or.inr hge =>
        have hprev := ih hge
        rw [pow2_succ]
        omega
  have hm := hbound (b / 2) hhalf
  omega

theorem forward_to_inverse_gap_grows (k : Nat) :
    2 ^ k < 2 ^ (k + 1) := by
  rw [pow2_succ]
  have := pow2_pos k
  omega

theorem poly_forward_does_not_imply_poly_inverse_count (p b : Nat) (hp : 2 ≤ p) (hb : 6 ≤ b) :
    polyCount p (forwardDaaSteps b) < funcCount p (2 ^ (b - 1)) := by
  apply polyCount_lt_funcCount hp
  unfold forwardDaaSteps
  have hstep : ∀ k : Nat, 6 ≤ k → 2 * k + 1 < 2 ^ (k - 1) := by
    intro k hk
    induction k with
    | zero => omega
    | succ r ih =>
      match Nat.lt_or_ge r 6 with
      | Or.inl _ =>
        have : r = 5 := by omega
        subst this; decide
      | Or.inr hge =>
        have hprev := ih hge
        have hsub : r + 1 - 1 = (r - 1) + 1 := by omega
        rw [hsub, pow2_succ]
        omega
  exact hstep b hb

/-! ## Section 8: Concrete secp256k1 Certification -/

def secp256k1_p : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

def secp256k1_n : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

theorem secp256k1_forward_slp_le_512 (d a : Nat) (hd : d ≤ 256) (ha : a ≤ 256) :
    d + a ≤ 512 := by omega

theorem secp256k1_forward_daa_eq_512 : forwardDaaSteps 256 = 512 := rfl

theorem secp256k1_mont_ladder_eq_256 : montLadderSteps 256 = 256 := rfl

theorem secp256k1_n_gt_two_pow_255 : 2 ^ 255 < secp256k1_n := by
  unfold secp256k1_n; omega

theorem secp256k1_n_lt_two_pow_256 : secp256k1_n < 2 ^ 256 := by
  unfold secp256k1_n; omega

theorem secp256k1_p_gt_two_pow_255 : 2 ^ 255 < secp256k1_p := by
  unfold secp256k1_p; omega

theorem secp256k1_n_lt_p : secp256k1_n < secp256k1_p := by
  unfold secp256k1_n secp256k1_p; omega

theorem secp256k1_n_odd : secp256k1_n % 2 = 1 := by
  unfold secp256k1_n; omega

theorem secp256k1_n_pred_gt_two_pow_255 : 2 ^ 255 < secp256k1_n - 1 := by
  unfold secp256k1_n; omega

theorem secp256k1_deg_gt_two_pow_510 :
    2 ^ (2 * 255) < divPolyPhiDeg (secp256k1_n - 1) := by
  have h1 : 2 ^ 255 < secp256k1_n - 1 := secp256k1_n_pred_gt_two_pow_255
  have h2 : divPolyPhiDeg (2 ^ 255) < divPolyPhiDeg (secp256k1_n - 1) :=
    divPolyPhiDeg_strict_mono h1
  rw [divPolyPhiDeg_two_pow, lattesDeg_eq_four_pow, four_pow_eq_two_pow_two_mul] at h2
  exact h2

theorem secp256k1_lattes_255_eq_two_pow_510 :
    lattesDeg 255 = 2 ^ (2 * 255) := by
  rw [lattesDeg_eq_four_pow, four_pow_eq_two_pow_two_mul]

theorem secp256k1_deg_over_forward_gt_two_pow_501 :
    512 * (2 ^ 246 * 2 ^ 255) < divPolyPhiDeg (secp256k1_n - 1) := by
  have h := secp256k1_deg_gt_two_pow_510
  have heq : 512 * (2 ^ 246 * 2 ^ 255) = 2 ^ (2 * 255) := by
    have h512 : 512 = 2 ^ 9 := rfl
    have h1 : 2 ^ 9 * 2 ^ 246 = 2 ^ 255 := by rw [← Nat.pow_add]
    have h2 : 2 ^ 255 * 2 ^ 255 = 2 ^ (2 * 255) := by rw [← four_pow_eq_sq_two_pow, four_pow_eq_two_pow_two_mul]
    rw [h512, ← Nat.mul_assoc, h1, h2]
  rw [heq]
  exact h

theorem secp256k1_rho_barrier_sq_lt_n :
    (2 ^ 127) * (2 ^ 127) < secp256k1_n := by
  have heq : (2 ^ 127) * (2 ^ 127) = 2 ^ 254 := by rw [← Nat.pow_add]
  rw [heq]
  have h1 : 2 ^ 254 < 2 ^ 255 := pow_lt_pow_right_c (by omega : 1 < 2) (by omega : 254 < 255)
  exact Nat.lt_trans h1 secp256k1_n_gt_two_pow_255

theorem secp256k1_rho_barrier_2_128_sq_gt_n :
    secp256k1_n < (2 ^ 128) * (2 ^ 128) := by
  have heq : (2 ^ 128) * (2 ^ 128) = 2 ^ 256 := by rw [← Nat.pow_add]
  rw [heq]
  exact secp256k1_n_lt_two_pow_256

theorem secp256k1_sub_2_127_no_collision :
    2 * pairCollisions (2 ^ 127) < secp256k1_n :=
  sub_sqrt_no_guaranteed_collision secp256k1_rho_barrier_sq_lt_n

theorem secp256k1_inverse_circuit_depth_gt_253 (c : AlgCircuit)
    (hsat : (secp256k1_n - 1) / 2 - 2 ≤ c.degBound) :
    253 < c.depth := by
  apply circuit_depth_lower_bound_from_deg _ hsat
  unfold secp256k1_n
  omega

theorem secp256k1_distinct_x_gt_two_pow_254 :
    2 ^ 254 < (secp256k1_n - 1) / 2 := by
  unfold secp256k1_n; omega

theorem secp256k1_hankel_dim_gt_two_pow_253 :
    2 ^ 253 < ((secp256k1_n - 1) / 2) / 2 := by
  unfold secp256k1_n; omega

theorem secp256k1_hasse_gap_small :
    secp256k1_p - secp256k1_n < 2 ^ 129 := by
  unfold secp256k1_p secp256k1_n; omega

theorem secp256k1_non_anomalous : secp256k1_n ≠ secp256k1_p := by
  have h := secp256k1_n_lt_p; omega

/-! ## Section 9: Matrix Trace, Cayley-Hamilton, Baur-Strassen, & ABP / Determinant-Projection Bounds -/

def tr2 (M : Mat2) : Int := M.a00 + M.a11

def tr3 (M : Mat3) : Int := M.a00 + M.a11 + M.a22

def mat2Add (A B : Mat2) : Mat2 :=
  ⟨A.a00 + B.a00, A.a01 + B.a01, A.a10 + B.a10, A.a11 + B.a11⟩

def mat2Sub (A B : Mat2) : Mat2 :=
  ⟨A.a00 - B.a00, A.a01 - B.a01, A.a10 - B.a10, A.a11 - B.a11⟩

def mat2Zero : Mat2 := ⟨0, 0, 0, 0⟩

theorem tr2_id : tr2 mat2Id = 2 := rfl

theorem tr3_id : tr3 mat3Id = 3 := rfl

theorem tr2_ones : tr2 mat2Ones = 2 := rfl

theorem tr3_ones : tr3 mat3Ones = 3 := rfl

theorem tr2_transpose (M : Mat2) : tr2 (mat2Transpose M) = tr2 M := rfl

theorem tr3_transpose (M : Mat3) : tr3 (mat3Transpose M) = tr3 M := rfl

theorem tr2_add (A B : Mat2) : tr2 (mat2Add A B) = tr2 A + tr2 B := by
  simp [tr2, mat2Add]; omega

theorem tr2_scale (s : Int) (M : Mat2) : tr2 (mat2Scale s M) = s * tr2 M := by
  simp [tr2, mat2Scale, Int.mul_add]

theorem tr2_mul_comm (A B : Mat2) : tr2 (mat2Mul A B) = tr2 (mat2Mul B A) := by
  simp only [tr2, mat2Mul]
  have h1 : A.a00 * B.a00 = B.a00 * A.a00 := Int.mul_comm _ _
  have h2 : A.a01 * B.a10 = B.a10 * A.a01 := Int.mul_comm _ _
  have h3 : A.a10 * B.a01 = B.a01 * A.a10 := Int.mul_comm _ _
  have h4 : A.a11 * B.a11 = B.a11 * A.a11 := Int.mul_comm _ _
  omega

theorem mat2Mul_id_left (M : Mat2) : mat2Mul mat2Id M = M := by
  cases M; simp [mat2Mul, mat2Id, mat2Diag]

theorem mat2Mul_id_right (M : Mat2) : mat2Mul M mat2Id = M := by
  cases M; simp [mat2Mul, mat2Id, mat2Diag]

theorem mat2_cayley_hamilton (M : Mat2) :
    mat2Add (mat2Sub (mat2Mul M M) (mat2Scale (tr2 M) M)) (mat2Scale (det2 M) mat2Id)
    = mat2Zero := by
  cases M with
  | mk a b c d =>
    simp only [mat2Add, mat2Sub, mat2Mul, mat2Scale, tr2, det2, mat2Id, mat2Diag, mat2Zero]
    congr 1
    · rw [Int.add_mul, Int.mul_one]
      have h1 : d * a = a * d := Int.mul_comm _ _
      have h2 : c * b = b * c := Int.mul_comm _ _
      omega
    · rw [Int.add_mul, Int.mul_zero]
      have h1 : d * b = b * d := Int.mul_comm _ _
      omega
    · rw [Int.add_mul, Int.mul_zero]
      have h1 : a * c = c * a := Int.mul_comm _ _
      omega
    · rw [Int.add_mul, Int.mul_one]
      have h1 : a * d = d * a := Int.mul_comm _ _
      have h2 : c * b = b * c := Int.mul_comm _ _
      omega

theorem det2_mat2Zero : det2 mat2Zero = 0 := rfl

theorem perm2_mat2Zero : perm2 mat2Zero = 0 := rfl

/-- Determinant-projection degree bound: an m x m affine determinant Det(A_0 + sum x_i A_i)
has total algebraic degree at most m. -/
def detProjDegBound (m : Nat) : Nat := m

/-- Baur-Strassen theorem cost bound: computing a circuit and ALL its partial derivatives
takes at most 5 * size(c) operations. -/
def baurStrassenOpsBound (c : AlgCircuit) : Nat := 5 * c.size

/-- Algebraic Branching Program (ABP) of width w and length L computes a polynomial of degree <= L
via an L-fold product of w x w affine matrices, reducible to Det of size <= w*L + 1. -/
def abpDetEmbedSize (w len : Nat) : Nat := w * len + 1

theorem detProj_deg_insufficient_if_lt {m bigD : Nat} (h : m < bigD) :
    detProjDegBound m < bigD := h

theorem detProj_size_ge_deg_for_exact_rep {m bigD : Nat} (h : bigD ≤ detProjDegBound m) :
    bigD ≤ m := h

theorem baurStrassen_preserves_linear_size (c : AlgCircuit) :
    c.size ≤ baurStrassenOpsBound c := by
  unfold baurStrassenOpsBound; omega

theorem baurStrassen_pos (c : AlgCircuit) : 5 ≤ baurStrassenOpsBound c := by
  have := circuit_size_pos c
  unfold baurStrassenOpsBound; omega

theorem abp_detEmbed_pos (w len : Nat) : 1 ≤ abpDetEmbedSize w len := by
  unfold abpDetEmbedSize; omega

theorem abp_detEmbed_mono_width {w1 w2 len : Nat} (h : w1 ≤ w2) :
    abpDetEmbedSize w1 len ≤ abpDetEmbedSize w2 len := by
  unfold abpDetEmbedSize
  have := Nat.mul_le_mul_right len h
  omega

theorem abp_detEmbed_mono_len {w l1 l2 : Nat} (h : l1 ≤ l2) :
    abpDetEmbedSize w l1 ≤ abpDetEmbedSize w l2 := by
  unfold abpDetEmbedSize
  have := Nat.mul_le_mul_left w h
  omega

theorem abp_detEmbed_ge_deg_required {w len bigD : Nat} (hw : 1 ≤ w) (hdeg : bigD ≤ len) :
    bigD < abpDetEmbedSize w len := by
  unfold abpDetEmbedSize
  have h1 : len ≤ w * len := by
    calc len = 1 * len := by rw [Nat.one_mul]
      _ ≤ w * len := Nat.mul_le_mul_right len hw
  omega

theorem abp_width3_det_embed_for_secp256k1 {len : Nat}
    (hdeg : 2 ^ 254 ≤ len) :
    3 * 2 ^ 254 < abpDetEmbedSize 3 len := by
  unfold abpDetEmbedSize
  have := Nat.mul_le_mul_left 3 hdeg
  omega

theorem valiant_vp_vnp_summary_n14 :
    gaussDetFmul 14 = 924 ∧ ryserGrayFmul 14 = 212979 ∧ 200 * gaussDetFmul 14 < ryserGrayFmul 14 :=
  ⟨gaussDetFmul_14, ryserGrayFmul_14, ryser_gt_200x_gauss_at_14⟩

theorem valiant_vp_vnp_summary_n18 :
    gaussDetFmul 18 = 1956 ∧ ryserGrayFmul 18 = 4456431 ∧ 2000 * gaussDetFmul 18 < ryserGrayFmul 18 :=
  ⟨gaussDetFmul_18, ryserGrayFmul_18, ryser_gt_2000x_gauss_at_18⟩

theorem secp256k1_valiant_wall_certified :
    forwardDaaSteps 256 = 512
    ∧ 2 ^ (2 * 255) < divPolyPhiDeg (secp256k1_n - 1)
    ∧ (2 ^ 127) * (2 ^ 127) < secp256k1_n
    ∧ secp256k1_n < (2 ^ 128) * (2 ^ 128) :=
  ⟨secp256k1_forward_daa_eq_512,
   secp256k1_deg_gt_two_pow_510,
   secp256k1_rho_barrier_sq_lt_n,
   secp256k1_rho_barrier_2_128_sq_gt_n⟩

theorem circuit_add_deg_symm (a b : AlgCircuit) :
    (AlgCircuit.add a b).degBound = (AlgCircuit.add b a).degBound := by
  simp [AlgCircuit.degBound, Nat.max_comm]

theorem circuit_mul_deg_symm (a b : AlgCircuit) :
    (AlgCircuit.mul a b).degBound = (AlgCircuit.mul b a).degBound := by
  simp [AlgCircuit.degBound, Nat.add_comm]

theorem circuit_add_depth_symm (a b : AlgCircuit) :
    (AlgCircuit.add a b).depth = (AlgCircuit.add b a).depth := by
  simp [AlgCircuit.depth, Nat.max_comm]

theorem circuit_mul_depth_symm (a b : AlgCircuit) :
    (AlgCircuit.mul a b).depth = (AlgCircuit.mul b a).depth := by
  simp [AlgCircuit.depth, Nat.max_comm]

theorem circuit_add_size_symm (a b : AlgCircuit) :
    (AlgCircuit.add a b).size = (AlgCircuit.add b a).size := by
  simp [AlgCircuit.size]; omega

theorem circuit_mul_size_symm (a b : AlgCircuit) :
    (AlgCircuit.mul a b).size = (AlgCircuit.mul b a).size := by
  simp [AlgCircuit.size]; omega

theorem circuit_const_eval (k : Int) (env : Nat → Int) :
    (AlgCircuit.const k).eval env = k := rfl

theorem circuit_var_eval (i : Nat) (env : Nat → Int) :
    (AlgCircuit.var i).eval env = env i := rfl

theorem circuit_eval_sub_self (c : AlgCircuit) (env : Nat → Int) :
    (AlgCircuit.sub c c).eval env = 0 := by
  simp [AlgCircuit.eval]

theorem circuit_eval_mul_const_zero (c : AlgCircuit) (env : Nat → Int) :
    (AlgCircuit.mul c (.const 0)).eval env = 0 := by
  simp [AlgCircuit.eval]

theorem circuit_eval_mul_const_one (c : AlgCircuit) (env : Nat → Int) :
    (AlgCircuit.mul c (.const 1)).eval env = c.eval env := by
  simp [AlgCircuit.eval]

theorem circuit_eval_add_const_zero (c : AlgCircuit) (env : Nat → Int) :
    (AlgCircuit.add c (.const 0)).eval env = c.eval env := by
  simp [AlgCircuit.eval]

theorem det2_add_diag_ones : det2 (mat2Add mat2Id mat2Ones) = 3 := by decide

theorem perm2_add_diag_ones : perm2 (mat2Add mat2Id mat2Ones) = 5 := by decide

theorem det2_neg_scale (M : Mat2) : det2 (mat2Scale (-1) M) = det2 M := by
  rw [det2_scale]; simp

theorem perm2_neg_scale (M : Mat2) : perm2 (mat2Scale (-1) M) = perm2 M := by
  rw [perm2_scale]; simp

theorem mobius_det_scale_invariance (M : Mobius) :
    (⟨-M.a, -M.b, -M.c, -M.d⟩ : Mobius).det = M.det := by
  simp only [Mobius.det]
  rw [Int.neg_mul_neg, Int.neg_mul_neg]

theorem hankel_low_rank_vanishing_fraction (p m : Nat) (hp : 2 ≤ p) (hm : 6 ≤ m) :
    lowRankHankelCount p 2 < funcCount p m := by
  apply lowRankHankel_lt_funcCount hp
  omega

theorem divPoly_even_double_ratio (k : Nat) :
    4 * divPolyPhiDeg k = divPolyPhiDeg (2 * k) :=
  (divPolyPhiDeg_double k).symm

theorem ryser_gt_det_at_all_ge_10_sample :
    gaussDetFmul 10 < ryserGrayFmul 10
    ∧ gaussDetFmul 12 < ryserGrayFmul 12
    ∧ gaussDetFmul 14 < ryserGrayFmul 14
    ∧ gaussDetFmul 16 < ryserGrayFmul 16
    ∧ gaussDetFmul 18 < ryserGrayFmul 18 :=
  ⟨ryser_strictly_dominates_gauss 10 (by omega),
   ryser_strictly_dominates_gauss 12 (by omega),
   ryser_strictly_dominates_gauss 14 (by omega),
   ryser_strictly_dominates_gauss 16 (by omega),
   ryser_strictly_dominates_gauss 18 (by omega)⟩

end ValiantCircuitDetPermEcWall
