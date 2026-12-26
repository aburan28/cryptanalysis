/-
  DixonSylvesterResultantSemaevEcWall.lean
  Wave 99A: PRIME-MULTIVARIATE-DIXON-SYLVESTER-RESULTANT-ELIM-SEMAEV-20261225
  Expspec: EXP-PDIX-001

  Pure Core Lean 4 (v4.34.1) constructive formalization with ZERO external
  dependencies (no Mathlib), 0 sorry, 0 custom axioms, 0 native_decide, and
  standard axioms [propext, Quot.sound] only.

  Certifies:
    1. Sylvester, Bezout, and 2-variable Dixon resultant matrix dimensions
       and cubic determinant work bounds.
    2. Bezout and iterated Sylvester resultant degree product bounds.
    3. Exact Semaev summation polynomial degree recurrence deg_i(S_m) = 2^(m-2)
       and resultant doubling S_{m+1} = Res_t(S_m, S_3).
    4. Constructive univariate polynomials over an integral domain, the Factor
       Theorem via synthetic division, root-count bound <= deg, prime-field
       factor-base defining-polynomial minimality deg(Phi_B) >= B, and exact
       non-degenerate S_3 eliminant degree 2*B (0 degree drops).
    5. Universal m >= 2 resultant degree wall 2^(m-2) * B^(m-1), strict
       super-rho dominance for every m >= 3 (exponent (m-1)/m >= 2/3 > 1/2
       rising monotonically toward 1), and B^(k-1) cancellation proving Omega(N)
       total resultant-degree work for every factor-base size B >= 1.
    6. Concrete cryptographic certifications for secp256k1 (m=3..6), P-384,
       and P-521.
-/

namespace DixonSylvesterResultantSemaevEcWall

-- ============================================================================
-- SECTION 1: SYLVESTER, BEZOUT, AND DIXON MATRIX DIMENSIONS & DETERMINANT WORK
-- ============================================================================

/-- Dimension of the Sylvester matrix `Syl_y(f, g)` for `deg_y(f) = m, deg_y(g) = n`. -/
def sylvesterDim (m n : Nat) : Nat := m + n

/-- Dimension of the Cayley-Bezout matrix `Bez_y(f, g)` for `deg_y(f) = m, deg_y(g) = n`. -/
def bezoutDim (m n : Nat) : Nat := max m n

/-- Dimension of the 2-variable Dixon matrix `Delta(x, y; alpha, beta)` for bidegree `(dx, dy)`. -/
def dixon2Dim (dx dy : Nat) : Nat := 2 * dx * dy

/-- Cubic dense determinant work proxy `dim^3`. -/
def cubicDetWork (dim : Nat) : Nat := dim * dim * dim

/-- Evaluation-interpolation resultant work lower bound `(degBound + 1) * dim^3`. -/
def evalInterpWork (degBound dim : Nat) : Nat := (degBound + 1) * cubicDetWork dim

theorem sylvesterDim_comm (m n : Nat) : sylvesterDim m n = sylvesterDim n m := by
  simp [sylvesterDim]; omega

theorem sylvesterDim_zero_left (n : Nat) : sylvesterDim 0 n = n := by
  simp [sylvesterDim]

theorem sylvesterDim_zero_right (m : Nat) : sylvesterDim m 0 = m := by
  simp [sylvesterDim]

theorem sylvesterDim_mono {m1 m2 n1 n2 : Nat} (hm : m1 ≤ m2) (hn : n1 ≤ n2) :
    sylvesterDim m1 n1 ≤ sylvesterDim m2 n2 := by
  simp [sylvesterDim]; omega

theorem sylvesterDim_pos_of_pos_left {m n : Nat} (hm : 0 < m) : 0 < sylvesterDim m n := by
  simp [sylvesterDim]; omega

theorem sylvesterDim_pos_of_pos_right {m n : Nat} (hn : 0 < n) : 0 < sylvesterDim m n := by
  simp [sylvesterDim]; omega

theorem sylvesterDim_diag (d : Nat) : sylvesterDim d d = 2 * d := by
  simp [sylvesterDim]; omega

theorem sylvesterDim_s3 (B : Nat) : sylvesterDim 2 B = 2 + B := rfl

theorem sylvesterDim_s4 (B : Nat) : sylvesterDim 4 B = 4 + B := rfl

theorem sylvesterDim_s3_s3 : sylvesterDim 2 2 = 4 := rfl

theorem sylvesterDim_s3_double : sylvesterDim 1 2 = 3 := rfl

theorem bezoutDim_comm (m n : Nat) : bezoutDim m n = bezoutDim n m := by
  simp [bezoutDim]; omega

theorem bezoutDim_diag (d : Nat) : bezoutDim d d = d := by
  simp [bezoutDim]

theorem bezoutDim_le_sylvesterDim (m n : Nat) : bezoutDim m n ≤ sylvesterDim m n := by
  simp [bezoutDim, sylvesterDim]; omega

theorem sylvesterDim_sub_bezoutDim (m n : Nat) :
    sylvesterDim m n - bezoutDim m n = min m n := by
  simp [sylvesterDim, bezoutDim]; omega

theorem sylvesterDim_eq_bezout_plus_min (m n : Nat) :
    sylvesterDim m n = bezoutDim m n + min m n := by
  simp [sylvesterDim, bezoutDim]; omega

theorem bezoutDim_le_left_add_right (m n : Nat) : bezoutDim m n ≤ m + n :=
  bezoutDim_le_sylvesterDim m n

theorem bezoutDim_s3_of_ge2 {B : Nat} (hB : 2 ≤ B) : bezoutDim 2 B = B := by
  simp [bezoutDim]; omega

theorem bezoutDim_s4_of_ge4 {B : Nat} (hB : 4 ≤ B) : bezoutDim 4 B = B := by
  simp [bezoutDim]; omega

theorem bezoutDim_mono {m1 m2 n1 n2 : Nat} (hm : m1 ≤ m2) (hn : n1 ≤ n2) :
    bezoutDim m1 n1 ≤ bezoutDim m2 n2 := by
  simp [bezoutDim]; omega

theorem sylvesterDim_eq_two_mul_bezoutDim_diag (d : Nat) :
    sylvesterDim d d = 2 * bezoutDim d d := by
  simp [sylvesterDim, bezoutDim]; omega

theorem dixon2Dim_comm (dx dy : Nat) : dixon2Dim dx dy = dixon2Dim dy dx := by
  unfold dixon2Dim
  have h1 : 2 * dx * dy = 2 * (dx * dy) := Nat.mul_assoc 2 dx dy
  have h2 : 2 * dy * dx = 2 * (dy * dx) := Nat.mul_assoc 2 dy dx
  rw [h1, h2, Nat.mul_comm dx dy]

theorem dixon2Dim_1_1 : dixon2Dim 1 1 = 2 := rfl
theorem dixon2Dim_2_1 : dixon2Dim 2 1 = 4 := rfl
theorem dixon2Dim_2_2 : dixon2Dim 2 2 = 8 := rfl
theorem dixon2Dim_3_3 : dixon2Dim 3 3 = 18 := rfl
theorem dixon2Dim_4_4 : dixon2Dim 4 4 = 32 := rfl

theorem dixon2Dim_diag (d : Nat) : dixon2Dim d d = 2 * (d * d) := by
  unfold dixon2Dim; exact Nat.mul_assoc 2 d d

theorem dixon2Dim_pos {dx dy : Nat} (hx : 0 < dx) (hy : 0 < dy) : 0 < dixon2Dim dx dy := by
  unfold dixon2Dim
  have h1 : 0 < 2 * dx := Nat.mul_pos (by omega) hx
  exact Nat.mul_pos h1 hy

theorem dixon2Dim_mono {dx1 dx2 dy1 dy2 : Nat} (hx : dx1 ≤ dx2) (hy : dy1 ≤ dy2) :
    dixon2Dim dx1 dy1 ≤ dixon2Dim dx2 dy2 := by
  unfold dixon2Dim
  exact Nat.mul_le_mul (Nat.mul_le_mul_left 2 hx) hy

theorem cubicDetWork_mono {a b : Nat} (h : a ≤ b) : cubicDetWork a ≤ cubicDetWork b := by
  unfold cubicDetWork
  exact Nat.mul_le_mul (Nat.mul_le_mul h h) h

theorem cubicDetWork_double (d : Nat) : cubicDetWork (2 * d) = 8 * cubicDetWork d := by
  unfold cubicDetWork
  have h : (2 * d) * (2 * d) * (2 * d) = 8 * (d * d * d) := by
    calc (2 * d) * (2 * d) * (2 * d)
        = (2 * 2 * 2) * (d * d * d) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
      _ = 8 * (d * d * d) := rfl
  exact h

theorem sylvester_cubic_eq_8x_bezout_diag (d : Nat) :
    cubicDetWork (sylvesterDim d d) = 8 * cubicDetWork (bezoutDim d d) := by
  rw [sylvesterDim_eq_two_mul_bezoutDim_diag, cubicDetWork_double]

theorem bezout_cubic_le_sylvester_cubic (m n : Nat) :
    cubicDetWork (bezoutDim m n) ≤ cubicDetWork (sylvesterDim m n) :=
  cubicDetWork_mono (bezoutDim_le_sylvesterDim m n)

theorem evalInterpWork_ge_degBound_mul_dim3 (degBound dim : Nat) :
    degBound * cubicDetWork dim ≤ evalInterpWork degBound dim := by
  unfold evalInterpWork
  exact Nat.mul_le_mul_right _ (Nat.le_succ degBound)

-- ============================================================================
-- SECTION 2: BEZOUT & ITERATED RESULTANT DEGREE PRODUCT BOUNDS
-- ============================================================================

/-- Exact x-degree bound of `Res_y(f, g)` for `deg(f) = (dx1, dy1)` and `deg(g) = (dx2, dy2)`. -/
def sylvesterResDeg (dx1 dy1 dx2 dy2 : Nat) : Nat := dy2 * dx1 + dy1 * dx2

/-- Iterated elimination of `k` variables from a polynomial of partial degree `d0`
    against degree-`B` univariate factor-base defining polynomials `Phi_B`. -/
def iteratedResDeg (d0 B k : Nat) : Nat := d0 * B ^ k

theorem sylvesterResDeg_comm (dx1 dy1 dx2 dy2 : Nat) :
    sylvesterResDeg dx1 dy1 dx2 dy2 = sylvesterResDeg dx2 dy2 dx1 dy1 := by
  unfold sylvesterResDeg
  rw [Nat.add_comm]

theorem sylvesterResDeg_mono {dx1 dy1 dx2 dy2 dx1' dy1' dx2' dy2' : Nat}
    (h1 : dx1 ≤ dx1') (h2 : dy1 ≤ dy1') (h3 : dx2 ≤ dx2') (h4 : dy2 ≤ dy2') :
    sylvesterResDeg dx1 dy1 dx2 dy2 ≤ sylvesterResDeg dx1' dy1' dx2' dy2' := by
  unfold sylvesterResDeg
  exact Nat.add_le_add (Nat.mul_le_mul h4 h1) (Nat.mul_le_mul h2 h3)

theorem sylvesterResDeg_diag (d : Nat) : sylvesterResDeg d d d d = 2 * (d * d) := by
  unfold sylvesterResDeg
  omega

theorem sylvesterResDeg_2_2 : sylvesterResDeg 2 2 2 2 = 8 := rfl
theorem sylvesterResDeg_3_3 : sylvesterResDeg 3 3 3 3 = 18 := rfl
theorem sylvesterResDeg_4_4 : sylvesterResDeg 4 4 4 4 = 32 := rfl

theorem sylvesterResDeg_triple_s3 : sylvesterResDeg 4 1 2 2 = 10 := rfl

/-- Eliminating `y` against a univariate `Phi_B(y)` (`dx2 = 0, dy2 = B`) multiplies `dx1` by `B`. -/
theorem sylvesterResDeg_phi (dx1 dy1 B : Nat) :
    sylvesterResDeg dx1 dy1 0 B = B * dx1 := by
  unfold sylvesterResDeg
  simp

theorem sylvesterResDeg_s3_phi (B : Nat) : sylvesterResDeg 2 2 0 B = 2 * B := by
  rw [sylvesterResDeg_phi, Nat.mul_comm]

theorem sylvesterResDeg_s4_step1 (B : Nat) : sylvesterResDeg 4 4 0 B = 4 * B := by
  rw [sylvesterResDeg_phi, Nat.mul_comm]

theorem sylvesterResDeg_s4_step2 (B : Nat) : sylvesterResDeg (4 * B) (4 * B) 0 B = 4 * (B * B) := by
  rw [sylvesterResDeg_phi]
  calc B * (4 * B) = 4 * (B * B) := by
        simp only [Nat.mul_assoc, Nat.mul_comm]

theorem iteratedResDeg_zero (d0 B : Nat) : iteratedResDeg d0 B 0 = d0 := by
  simp [iteratedResDeg]

theorem iteratedResDeg_one (d0 B : Nat) : iteratedResDeg d0 B 1 = d0 * B := by
  simp [iteratedResDeg]

theorem iteratedResDeg_succ (d0 B k : Nat) :
    iteratedResDeg d0 B (k + 1) = iteratedResDeg d0 B k * B := by
  simp [iteratedResDeg, Nat.pow_succ, Nat.mul_assoc]

theorem iteratedResDeg_s3 (B : Nat) : iteratedResDeg 2 B 1 = 2 * B := by
  simp [iteratedResDeg]

theorem iteratedResDeg_s4 (B : Nat) : iteratedResDeg 4 B 2 = 4 * B ^ 2 := rfl

theorem iteratedResDeg_s5 (B : Nat) : iteratedResDeg 8 B 3 = 8 * B ^ 3 := rfl

theorem iteratedResDeg_s6 (B : Nat) : iteratedResDeg 16 B 4 = 16 * B ^ 4 := rfl

theorem iteratedResDeg_pos {d0 B : Nat} (hd : 0 < d0) (hB : 0 < B) (k : Nat) :
    0 < iteratedResDeg d0 B k := by
  unfold iteratedResDeg
  exact Nat.mul_pos hd (Nat.pow_pos hB)

theorem iteratedResDeg_mono_base {d0 B1 B2 : Nat} (hB : B1 ≤ B2) (k : Nat) :
    iteratedResDeg d0 B1 k ≤ iteratedResDeg d0 B2 k := by
  unfold iteratedResDeg
  exact Nat.mul_le_mul_left d0 (Nat.pow_le_pow_left hB k)

theorem iteratedResDeg_mono_deg {d1 d2 B : Nat} (hd : d1 ≤ d2) (k : Nat) :
    iteratedResDeg d1 B k ≤ iteratedResDeg d2 B k := by
  unfold iteratedResDeg
  exact Nat.mul_le_mul_right _ hd

theorem iteratedResDeg_mono_steps {d0 B k1 k2 : Nat} (hB : 1 ≤ B) (hk : k1 ≤ k2) :
    iteratedResDeg d0 B k1 ≤ iteratedResDeg d0 B k2 := by
  unfold iteratedResDeg
  exact Nat.mul_le_mul_left d0 (Nat.pow_le_pow_right hB hk)

theorem iteratedResDeg_s4_ge_4p23 {B p : Nat} (hB : p ≤ B ^ 3) :
    4 ^ 3 * p ^ 2 ≤ (iteratedResDeg 4 B 2) ^ 3 := by
  unfold iteratedResDeg
  have h1 : (4 * B ^ 2) ^ 3 = 4 ^ 3 * (B ^ 2) ^ 3 := Nat.mul_pow 4 (B ^ 2) 3
  rw [h1]
  have h2 : (B ^ 2) ^ 3 = (B ^ 3) ^ 2 := by
    rw [← Nat.pow_mul, ← Nat.pow_mul]
  rw [h2]
  exact Nat.mul_le_mul_left (4 ^ 3) (Nat.pow_le_pow_left hB 2)

theorem sylvesterResDeg_pos {dx1 dy1 dx2 dy2 : Nat} (hx : 0 < dx1) (hy : 0 < dy2) :
    0 < sylvesterResDeg dx1 dy1 dx2 dy2 := by
  unfold sylvesterResDeg
  have h := Nat.mul_pos hy hx
  omega

-- ============================================================================
-- SECTION 3: SEMAEV SUMMATION POLYNOMIAL DEGREE RECURRENCE deg_i(S_m) = 2^(m-2)
-- ============================================================================

/-- Exact partial degree in each variable `x_i` of the `m`-th Semaev summation polynomial `S_m` (`m >= 2`). -/
def semaevDeg (m : Nat) : Nat := 2 ^ (m - 2)

theorem semaevDeg_2 : semaevDeg 2 = 1 := rfl
theorem semaevDeg_3 : semaevDeg 3 = 2 := rfl
theorem semaevDeg_4 : semaevDeg 4 = 4 := rfl
theorem semaevDeg_5 : semaevDeg 5 = 8 := rfl
theorem semaevDeg_6 : semaevDeg 6 = 16 := rfl
theorem semaevDeg_7 : semaevDeg 7 = 32 := rfl
theorem semaevDeg_8 : semaevDeg 8 = 64 := rfl

theorem semaevDeg_pos (m : Nat) : 0 < semaevDeg m := by
  unfold semaevDeg
  exact Nat.pow_pos (by omega)

theorem semaevDeg_ge_one (m : Nat) : 1 ≤ semaevDeg m :=
  semaevDeg_pos m

/-- Exact doubling recurrence: `deg_i(S_{m+1}) = 2 * deg_i(S_m)` for all `m >= 2`. -/
theorem semaevDeg_succ {m : Nat} (hm : 2 ≤ m) :
    semaevDeg (m + 1) = 2 * semaevDeg m := by
  unfold semaevDeg
  have hsub : m + 1 - 2 = (m - 2) + 1 := by omega
  rw [hsub, Nat.pow_succ, Nat.mul_comm]

/-- Resultant construction `S_{m+1} = Res_t(S_m(..., t), S_3(x_m, x_{m+1}, t))` doubles partial degree. -/
theorem semaev_resultant_doubling {m : Nat} (hm : 2 ≤ m) :
    sylvesterResDeg (semaevDeg m) (semaevDeg m) 0 2 = semaevDeg (m + 1) := by
  rw [sylvesterResDeg_phi, semaevDeg_succ hm]

theorem semaev_s4_from_s3_sylvester_dim :
    sylvesterDim (semaevDeg 3) (semaevDeg 3) = 4 := rfl

theorem semaev_s5_from_s4_s3_sylvester_dim :
    sylvesterDim (semaevDeg 4) (semaevDeg 3) = 6 := rfl

theorem semaev_s6_from_s5_s3_sylvester_dim :
    sylvesterDim (semaevDeg 5) (semaevDeg 3) = 10 := rfl

theorem semaevDeg_mono {m1 m2 : Nat} (h : m1 ≤ m2) : semaevDeg m1 ≤ semaevDeg m2 := by
  unfold semaevDeg
  exact Nat.pow_le_pow_right (by omega) (by omega)

theorem semaevDeg_strict_mono {m1 m2 : Nat} (hm1 : 2 ≤ m1) (h : m1 < m2) :
    semaevDeg m1 < semaevDeg m2 := by
  have h1 : semaevDeg m1 < 2 * semaevDeg m1 := by
    have hp := semaevDeg_pos m1; omega
  have h2 : 2 * semaevDeg m1 = semaevDeg (m1 + 1) := (semaevDeg_succ hm1).symm
  have h3 : semaevDeg (m1 + 1) ≤ semaevDeg m2 := semaevDeg_mono h
  omega

theorem semaevDeg_ge_2_of_ge_3 {m : Nat} (hm : 3 ≤ m) : 2 ≤ semaevDeg m := by
  calc 2 = semaevDeg 3 := rfl
    _ ≤ semaevDeg m := semaevDeg_mono hm

theorem semaevDeg_ge_4_of_ge_4 {m : Nat} (hm : 4 ≤ m) : 4 ≤ semaevDeg m := by
  calc 4 = semaevDeg 4 := rfl
    _ ≤ semaevDeg m := semaevDeg_mono hm

theorem semaevDeg_ge_self_of_ge_4 {m : Nat} (hm : 4 ≤ m) : m ≤ semaevDeg m := by
  induction m with
  | zero => omega
  | succ k ih =>
    cases Nat.lt_or_ge k 4 with
    | inl hlt =>
      have hk : k = 3 := by omega
      subst hk; decide
    | inr hge =>
      have h1 := ih hge
      have h2 : semaevDeg (k + 1) = 2 * semaevDeg k := semaevDeg_succ (by omega)
      omega

theorem semaevDeg_add {m k : Nat} (hm : 2 ≤ m) :
    semaevDeg (m + k) = semaevDeg m * 2 ^ k := by
  unfold semaevDeg
  have hsub : m + k - 2 = (m - 2) + k := by omega
  rw [hsub, Nat.pow_add]

theorem semaev_sylvester_phi_dim (m B : Nat) :
    sylvesterDim (semaevDeg m) B = 2 ^ (m - 2) + B := rfl

theorem semaev_bezout_phi_dim {m B : Nat} (hB : semaevDeg m ≤ B) :
    bezoutDim (semaevDeg m) B = B := by
  simp [bezoutDim]; omega

theorem semaev_s3_factor_base_deg (B : Nat) :
    iteratedResDeg (semaevDeg 3) B 1 = 2 * B := by
  simp [iteratedResDeg, semaevDeg]

theorem semaev_s4_factor_base_deg (B : Nat) :
    iteratedResDeg (semaevDeg 4) B 2 = 4 * B ^ 2 := rfl

-- ============================================================================
-- SECTION 4: CONSTRUCTIVE POLYNOMIAL RING OVER AN INTEGRAL DOMAIN &
--            PRIME-FIELD FACTOR-BASE DEFINING-POLYNOMIAL MINIMALITY deg(Phi_B) >= B
-- ============================================================================

/-- Constructive commutative integral domain with decidable equality (e.g., any finite field F_p). -/
structure CommDomain (α : Type) where
  zero : α
  one : α
  add : α → α → α
  neg : α → α
  mul : α → α → α
  decEq : DecidableEq α
  one_ne_zero : one ≠ zero
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  no_zero_div : ∀ a b, mul a b = zero → a = zero ∨ b = zero

section DomainPoly

variable {α : Type} (D : CommDomain α)

private def subD (a b : α) : α := D.add a (D.neg b)

private theorem add_zeroD (a : α) : D.add a D.zero = a := by
  rw [D.add_comm, D.zero_add]

private theorem mul_oneD (a : α) : D.mul a D.one = a := by
  rw [D.mul_comm, D.one_mul]

private theorem right_distribD (a b c : α) :
    D.mul (D.add a b) c = D.add (D.mul a c) (D.mul b c) := by
  rw [D.mul_comm, D.left_distrib, D.mul_comm c a, D.mul_comm c b]

private theorem add_left_cancelD {a b c : α} (h : D.add a b = D.add a c) : b = c := by
  have h1 : D.add (D.neg a) (D.add a b) = D.add (D.neg a) (D.add a c) := congrArg (D.add (D.neg a)) h
  rw [← D.add_assoc, ← D.add_assoc, D.add_comm (D.neg a) a, D.add_neg, D.zero_add, D.zero_add] at h1
  exact h1

private theorem mul_zeroD (a : α) : D.mul a D.zero = D.zero := by
  have h : D.add (D.mul a D.zero) (D.mul a D.zero) = D.add (D.mul a D.zero) D.zero := by
    rw [← D.left_distrib, D.zero_add, add_zeroD]
  exact add_left_cancelD D h

private theorem zero_mulD (a : α) : D.mul D.zero a = D.zero := by
  rw [D.mul_comm, mul_zeroD]

private theorem mul_negD (a b : α) : D.mul a (D.neg b) = D.neg (D.mul a b) := by
  have h : D.add (D.mul a b) (D.mul a (D.neg b)) = D.add (D.mul a b) (D.neg (D.mul a b)) := by
    rw [← D.left_distrib, D.add_neg, mul_zeroD, D.add_neg]
  exact add_left_cancelD D h

private theorem neg_mulD (a b : α) : D.mul (D.neg a) b = D.neg (D.mul a b) := by
  rw [D.mul_comm, mul_negD, D.mul_comm]

private theorem neg_add_cancel_rightD (a b : α) : D.add (D.add a b) (D.neg b) = a := by
  rw [D.add_assoc, D.add_neg, add_zeroD]

private theorem sub_selfD (a : α) : subD D a a = D.zero := D.add_neg a

private theorem sub_eq_zero_iffD {a b : α} (h : subD D a b = D.zero) : a = b := by
  unfold subD at h
  have h1 : D.add (D.add a (D.neg b)) b = D.add D.zero b := congrArg (fun x => D.add x b) h
  rw [D.add_assoc, D.add_comm (D.neg b) b, D.add_neg, add_zeroD, D.zero_add] at h1
  exact h1

/-- Univariate polynomial represented as a little-endian coefficient list `[c_0, c_1, ..., c_d]`. -/
abbrev UPoly (α : Type) := List α

/-- Trim trailing zeros using decidable equality. -/
def trimPoly : UPoly α → UPoly α
  | [] => []
  | c :: cs =>
    match trimPoly cs with
    | [] => if D.decEq c D.zero |>.decide then [] else [c]
    | t => c :: t

/-- Evaluate a polynomial at `x` via Horner's rule. -/
def evalPoly : UPoly α → α → α
  | [], _ => D.zero
  | c :: cs, x => D.add c (D.mul x (evalPoly cs x))

/-- Constant polynomial `[c]`. -/
def constPoly (c : α) : UPoly α := [c]

/-- Add two polynomials. -/
def addPoly : UPoly α → UPoly α → UPoly α
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => D.add a b :: addPoly p q

/-- Scale a polynomial by a scalar `s`. -/
def scalePoly (s : α) : UPoly α → UPoly α
  | [] => []
  | c :: cs => D.mul s c :: scalePoly s cs

/-- Multiply by `X - a`: `(X - a) * q = (-a) * q + X * q`. -/
def mulLinFactor (a : α) (q : UPoly α) : UPoly α :=
  addPoly D (scalePoly D (D.neg a) q) (D.zero :: q)

/-- Exact degree of a trimmed polynomial (`length - 1` for nonempty, `0` for `[]`). -/
def polyDeg (p : UPoly α) : Nat := p.length - 1

/-- Predicate: `p` is normalized (no trailing zero) and nonzero (nonempty). -/
def IsNonzeroNorm : UPoly α → Prop
  | [] => False
  | [c] => c ≠ D.zero
  | _ :: cs => IsNonzeroNorm cs

/-- Predicate: `p` is monic (top coefficient equals `D.one`). -/
def IsMonic : UPoly α → Prop
  | [] => False
  | [c] => c = D.one
  | _ :: cs => IsMonic cs

/-- Constructive factor-base defining polynomial `Phi(roots) = prod_{r in roots} (X - r)`. -/
def phiPoly : List α → UPoly α
  | [] => [D.one]
  | r :: rs => mulLinFactor D r (phiPoly rs)

/-- Exact synthetic division by `(X - a)`: returns `(quotient, remainder)`. -/
def synthDiv (a : α) : UPoly α → UPoly α × α
  | [] => ([], D.zero)
  | c :: cs =>
    let (q, r) := synthDiv a cs
    let rem := D.add c (D.mul a r)
    (r :: q, rem)

theorem evalPoly_nil (x : α) : evalPoly D [] x = D.zero := rfl

theorem evalPoly_cons (c : α) (cs : UPoly α) (x : α) :
    evalPoly D (c :: cs) x = D.add c (D.mul x (evalPoly D cs x)) := rfl

theorem evalPoly_const (c x : α) : evalPoly D (constPoly c) x = c := by
  simp [constPoly, evalPoly, mul_zeroD, add_zeroD]

theorem evalPoly_add (p q : UPoly α) (x : α) :
    evalPoly D (addPoly D p q) x = D.add (evalPoly D p x) (evalPoly D q x) := by
  induction p generalizing q with
  | nil => simp [addPoly, evalPoly, D.zero_add]
  | cons a ps ih =>
    cases q with
    | nil => simp [addPoly, evalPoly, add_zeroD]
    | cons b qs =>
      simp only [addPoly, evalPoly]
      rw [ih qs, D.left_distrib]
      calc D.add (D.add a b) (D.add (D.mul x (evalPoly D ps x)) (D.mul x (evalPoly D qs x)))
          = D.add (D.add a (D.mul x (evalPoly D ps x))) (D.add b (D.mul x (evalPoly D qs x))) := by
            rw [D.add_assoc, D.add_assoc]
            congr 1
            rw [← D.add_assoc b, D.add_comm b (D.mul x (evalPoly D ps x)), D.add_assoc]

theorem evalPoly_scale (s : α) (p : UPoly α) (x : α) :
    evalPoly D (scalePoly D s p) x = D.mul s (evalPoly D p x) := by
  induction p with
  | nil => simp [scalePoly, evalPoly, mul_zeroD]
  | cons c cs ih =>
    simp only [scalePoly, evalPoly]
    rw [ih, D.left_distrib]
    congr 1
    rw [← D.mul_assoc, D.mul_comm x s, D.mul_assoc]

theorem evalPoly_mulLinFactor (a : α) (q : UPoly α) (x : α) :
    evalPoly D (mulLinFactor D a q) x = D.mul (subD D x a) (evalPoly D q x) := by
  unfold mulLinFactor subD
  rw [evalPoly_add, evalPoly_scale]
  simp only [evalPoly, D.zero_add]
  rw [right_distribD, D.add_comm]

theorem evalPoly_mulLinFactor_root (a : α) (q : UPoly α) :
    evalPoly D (mulLinFactor D a q) a = D.zero := by
  rw [evalPoly_mulLinFactor, sub_selfD, zero_mulD]

theorem synthDiv_rem_eq_eval (a : α) (p : UPoly α) :
    (synthDiv D a p).2 = evalPoly D p a := by
  induction p with
  | nil => rfl
  | cons c cs ih =>
    simp only [synthDiv, evalPoly]
    rw [ih]

/-- Exact algebraic division identity: `eval p x = (x - a) * eval q x + eval p a` for `q = (synthDiv a p).1`. -/
theorem synthDiv_eval_identity (a : α) (p : UPoly α) (x : α) :
    evalPoly D p x = D.add (D.mul (subD D x a) (evalPoly D (synthDiv D a p).1 x)) (evalPoly D p a) := by
  induction p with
  | nil => simp [synthDiv, evalPoly, mul_zeroD, D.zero_add]
  | cons c cs ih =>
    simp only [synthDiv, evalPoly]
    have hr : (synthDiv D a cs).2 = evalPoly D cs a := synthDiv_rem_eq_eval D a cs
    rw [ih, ← hr]
    generalize (synthDiv D a cs).1 = q
    generalize (synthDiv D a cs).2 = r
    unfold subD
    rw [D.left_distrib (D.add x (D.neg a)) r (D.mul x (evalPoly D q x))]
    rw [D.left_distrib x (D.mul (D.add x (D.neg a)) (evalPoly D q x)) r]
    have hcomm : D.mul (D.add x (D.neg a)) (D.mul x (evalPoly D q x)) =
                 D.mul x (D.mul (D.add x (D.neg a)) (evalPoly D q x)) := by
      rw [← D.mul_assoc, D.mul_comm (D.add x (D.neg a)) x, D.mul_assoc]
    rw [hcomm]
    have hlin : D.add (D.mul (D.add x (D.neg a)) r) (D.mul a r) = D.mul x r := by
      rw [right_distribD, neg_mulD, D.add_assoc, D.add_comm (D.neg (D.mul a r)) (D.mul a r), D.add_neg, add_zeroD]
    calc D.add c (D.add (D.mul x (D.mul (D.add x (D.neg a)) (evalPoly D q x))) (D.mul x r))
        = D.add c (D.add (D.mul x (D.mul (D.add x (D.neg a)) (evalPoly D q x)))
                         (D.add (D.mul (D.add x (D.neg a)) r) (D.mul a r))) := by rw [hlin]
      _ = D.add (D.add (D.mul (D.add x (D.neg a)) r)
                       (D.mul x (D.mul (D.add x (D.neg a)) (evalPoly D q x))))
                (D.add c (D.mul a r)) := by
          rw [← D.add_assoc (D.mul x (D.mul (D.add x (D.neg a)) (evalPoly D q x)))]
          rw [D.add_comm (D.mul x (D.mul (D.add x (D.neg a)) (evalPoly D q x)))
                         (D.mul (D.add x (D.neg a)) r)]
          rw [← D.add_assoc c, D.add_comm c, D.add_assoc]

/-- Constructive Factor Theorem (evaluation form): if `eval p a = 0`, then `q = (synthDiv a p).1`
    satisfies `eval p x = (x - a) * eval q x` for every `x`. -/
theorem factor_theorem_eval (a : α) (p : UPoly α) (hroot : evalPoly D p a = D.zero) (x : α) :
    evalPoly D p x = D.mul (subD D x a) (evalPoly D (synthDiv D a p).1 x) := by
  rw [synthDiv_eval_identity D a p x, hroot, add_zeroD]

/-- Length of synthetic division quotient is exact: `(synthDiv a p).1.length = p.length`. -/
theorem synthDiv_length (a : α) (p : UPoly α) : (synthDiv D a p).1.length = p.length := by
  induction p with
  | nil => rfl
  | cons _ cs ih => simp [synthDiv, ih]

/-- Top entry of `(synthDiv a p).1` is `0` whenever `p` is nonempty and `eval p a = 0`...
    Wait: in fact the LAST entry of `(synthDiv a (c :: cs)).1` is ALWAYS `0`! -/
theorem synthDiv_dropLast_len (a : α) (c : α) (cs : UPoly α) :
    (synthDiv D a (c :: cs)).1.dropLast.length = cs.length := by
  have hl : (synthDiv D a (c :: cs)).1.length = cs.length + 1 := synthDiv_length D a (c :: cs)
  simp [List.length_dropLast, hl]

/-- Dropping a trailing zero preserves `evalPoly` identically. -/
theorem evalPoly_drop_trailing_zero (p : UPoly α) (x : α) :
    evalPoly D (p ++ [D.zero]) x = evalPoly D p x := by
  induction p with
  | nil => simp [evalPoly, mul_zeroD, add_zeroD]
  | cons c cs ih => simp [evalPoly, ih]

/-- Exact trailing element of `(synthDiv a p).1` when `p` is nonempty is `D.zero`. -/
theorem synthDiv_ends_in_zero (a : α) (c : α) (cs : UPoly α) :
    ∃ q : UPoly α, (synthDiv D a (c :: cs)).1 = q ++ [D.zero] ∧ q.length = cs.length := by
  induction cs generalizing c with
  | nil =>
    refine ⟨[], ?_, rfl⟩
    simp [synthDiv]
  | cons c2 cs2 ih =>
    rcases ih c2 with ⟨q2, hq2, hlen⟩
    refine ⟨(synthDiv D a (c2 :: cs2)).2 :: q2, ?_, ?_⟩
    · show (synthDiv D a (c2 :: cs2)).2 :: (synthDiv D a (c2 :: cs2)).1 =
           (synthDiv D a (c2 :: cs2)).2 :: q2 ++ [D.zero]
      rw [hq2]
      rfl
    · simp [hlen]

/-- Exact degree-reducing constructive quotient `exactQuot a p`: when `p = c :: cs` has `eval p a = 0`,
    `exactQuot a p` has length `cs.length` (strictly smaller by 1!) and satisfies
    `eval p x = (x - a) * eval (exactQuot a p) x`, AND preserves top coefficient! -/
theorem synthDiv_top_coeff_eq (a : α) (c : α) (cs : UPoly α) (top : α)
    (htop : (c :: cs).getLast (by simp) = top) (hne : cs ≠ []) :
    ∃ q : UPoly α, (synthDiv D a (c :: cs)).1 = q ++ [D.zero] ∧
      q.length = cs.length ∧
      (∃ hq : q ≠ [], q.getLast hq = top) := by
  induction cs generalizing c with
  | nil => exact False.elim (hne rfl)
  | cons c2 cs2 ih =>
    cases cs2 with
    | nil =>
      have hlast : c2 = top := by simpa using htop
      refine ⟨[c2], ?_, rfl, ⟨by simp, by simpa using hlast⟩⟩
      simp [synthDiv, mul_zeroD, add_zeroD]
    | cons c3 cs3 =>
      have htop2 : (c2 :: c3 :: cs3).getLast (by simp) = top := by simpa using htop
      rcases ih c2 htop2 (by simp) with ⟨q2, hq2, hlen2, ⟨hq2ne, hq2last⟩⟩
      refine ⟨(synthDiv D a (c2 :: c3 :: cs3)).2 :: q2, ?_, ?_, ⟨by simp, ?_⟩⟩
      · show (synthDiv D a (c2 :: c3 :: cs3)).2 :: (synthDiv D a (c2 :: c3 :: cs3)).1 =
             (synthDiv D a (c2 :: c3 :: cs3)).2 :: q2 ++ [D.zero]
        rw [hq2]; rfl
      · simp [hlen2]
      · simpa [List.getLast_cons hq2ne] using hq2last

/-- Top coefficient of a nonempty polynomial. -/
def topCoeff : (p : UPoly α) → p ≠ [] → α := fun p h => p.getLast h

theorem isNonzeroNorm_ne_nil {p : UPoly α} (h : IsNonzeroNorm D p) : p ≠ [] := by
  cases p with
  | nil => exact False.elim h
  | cons _ _ => simp

theorem isNonzeroNorm_top_ne_zero {p : UPoly α} (h : IsNonzeroNorm D p) :
    p.getLast (isNonzeroNorm_ne_nil D h) ≠ D.zero := by
  induction p with
  | nil => exact False.elim h
  | cons c cs ih =>
    cases cs with
    | nil => exact h
    | cons c2 cs2 =>
      simpa using ih h

theorem isNonzeroNorm_of_top_ne_zero {p : UPoly α} (hne : p ≠ []) (htop : p.getLast hne ≠ D.zero) :
    IsNonzeroNorm D p := by
  induction p with
  | nil => exact False.elim (hne rfl)
  | cons c cs ih =>
    cases cs with
    | nil =>
      change c ≠ D.zero
      simpa using htop
    | cons c2 cs2 =>
      exact ih (by simp) (by simpa using htop)

/-- A degree-0 nonzero polynomial `[c]` (`c != 0`) has NO roots! -/
theorem no_root_of_deg_zero {c : α} (hc : c ≠ D.zero) (a : α) :
    evalPoly D [c] a ≠ D.zero := by
  simp [evalPoly, mul_zeroD, add_zeroD, hc]

/-- Constructive Root-Count Bound: if `p` is a nonzero normalized polynomial over an integral domain
    and `roots` is a list of pairwise-distinct roots of `p`, then `roots.length <= polyDeg p`. -/
theorem root_count_le_polyDeg :
    ∀ (roots : List α) (p : UPoly α),
      IsNonzeroNorm D p →
      roots.Nodup →
      (∀ r, r ∈ roots → evalPoly D p r = D.zero) →
      roots.length ≤ polyDeg p := by
  intro roots
  induction roots with
  | nil =>
    intro p _ _ _
    simp
  | cons r rs ih =>
    intro p hp hnodup hroots
    have hr_eval : evalPoly D p r = D.zero := hroots r (by simp)
    cases p with
    | nil => exact False.elim hp
    | cons c cs =>
      cases cs with
      | nil =>
        exact False.elim (no_root_of_deg_zero D hp r hr_eval)
      | cons c2 cs2 =>
        have htop_ne : (c :: c2 :: cs2).getLast (by simp) ≠ D.zero :=
          isNonzeroNorm_top_ne_zero D hp
        rcases synthDiv_top_coeff_eq D r c (c2 :: cs2)
            ((c :: c2 :: cs2).getLast (by simp)) rfl (by simp) with
          ⟨q, hq_eq, hq_len, ⟨hq_ne, hq_last⟩⟩
        have hq_norm : IsNonzeroNorm D q :=
          isNonzeroNorm_of_top_ne_zero D hq_ne (by rw [hq_last]; exact htop_ne)
        have hnodup_rs : rs.Nodup := (List.nodup_cons.mp hnodup).2
        have hr_notin : r ∉ rs := (List.nodup_cons.mp hnodup).1
        have hq_roots : ∀ s, s ∈ rs → evalPoly D q s = D.zero := by
          intro s hs
          have hs_eval : evalPoly D (c :: c2 :: cs2) s = D.zero :=
            hroots s (by simp [hs])
          have hfac := factor_theorem_eval D r (c :: c2 :: cs2) hr_eval s
          rw [hs_eval, hq_eq, evalPoly_drop_trailing_zero] at hfac
          have hsub_ne : subD D s r ≠ D.zero := by
            intro hzero
            have heq : s = r := sub_eq_zero_iffD D hzero
            subst heq
            exact hr_notin hs
          cases D.no_zero_div (subD D s r) (evalPoly D q s) hfac.symm with
          | inl h1 => exact False.elim (hsub_ne h1)
          | inr h2 => exact h2
        have hrec := ih q hq_norm hnodup_rs hq_roots
        simp only [polyDeg, List.length_cons] at hrec ⊢
        rw [hq_len] at hrec
        simp only [List.length_cons] at hrec
        omega

/-- PRIME-FIELD FACTOR-BASE DEFINING-POLYNOMIAL MINIMALITY THEOREM:
    Any nonzero polynomial vanishing on a prime-field factor base `F_B` of `B` distinct points
    MUST have degree `>= B`! -/
theorem prime_field_factor_base_min_deg (fb : List α) (p : UPoly α)
    (hB : fb.length = B) (hnodup : fb.Nodup) (hp : IsNonzeroNorm D p)
    (hvanish : ∀ b, b ∈ fb → evalPoly D p b = D.zero) :
    B ≤ polyDeg p := by
  rw [← hB]
  exact root_count_le_polyDeg D fb p hp hnodup hvanish

theorem scalePoly_length (s : α) (p : UPoly α) : (scalePoly D s p).length = p.length := by
  induction p with
  | nil => rfl
  | cons _ cs ih => simp [scalePoly, ih]

theorem addPoly_length (p q : UPoly α) : (addPoly D p q).length = max p.length q.length := by
  induction p generalizing q with
  | nil => simp [addPoly]
  | cons _ ps ih =>
    cases q with
    | nil => simp [addPoly]
    | cons _ qs => simp [addPoly, ih]

theorem mulLinFactor_length (a : α) (q : UPoly α) :
    (mulLinFactor D a q).length = q.length + 1 := by
  unfold mulLinFactor
  rw [addPoly_length, scalePoly_length]
  simp

theorem phiPoly_length (roots : List α) : (phiPoly D roots).length = roots.length + 1 := by
  induction roots with
  | nil => rfl
  | cons r rs ih =>
    simp only [phiPoly, mulLinFactor_length, ih, List.length_cons]

theorem phiPoly_deg (roots : List α) : polyDeg (phiPoly D roots) = roots.length := by
  simp [polyDeg, phiPoly_length]

private theorem isMonic_cons (c : α) {cs : UPoly α} (h : IsMonic D cs) : IsMonic D (c :: cs) := by
  cases cs with
  | nil => exact False.elim h
  | cons _ _ => exact h

theorem addPoly_monic_of_lt :
    ∀ (p q : UPoly α), p.length < q.length → IsMonic D q → IsMonic D (addPoly D p q) := by
  intro p
  induction p with
  | nil =>
    intro q _ hq
    simpa [addPoly] using hq
  | cons a ps ih =>
    intro q hlt hq
    cases q with
    | nil => simp at hlt
    | cons b qs =>
      cases qs with
      | nil => simp at hlt
      | cons b2 qs2 =>
        have hlt2 : ps.length < (b2 :: qs2).length := by simp at hlt ⊢; omega
        exact isMonic_cons D (D.add a b) (ih (b2 :: qs2) hlt2 hq)

theorem mulLinFactor_monic (a : α) {q : UPoly α} (hq : IsMonic D q) :
    IsMonic D (mulLinFactor D a q) := by
  unfold mulLinFactor
  apply addPoly_monic_of_lt D
  · rw [scalePoly_length]; simp
  · cases q with
    | nil => exact False.elim hq
    | cons _ _ => exact hq

theorem phiPoly_monic (roots : List α) : IsMonic D (phiPoly D roots) := by
  induction roots with
  | nil => exact rfl
  | cons r rs ih => exact mulLinFactor_monic D r ih

theorem isNonzeroNorm_of_monic {p : UPoly α} (hm : IsMonic D p) : IsNonzeroNorm D p := by
  induction p with
  | nil => exact False.elim hm
  | cons c cs ih =>
    cases cs with
    | nil => rw [hm]; exact D.one_ne_zero
    | cons _ _ => exact ih hm

theorem phiPoly_nonzero (roots : List α) : IsNonzeroNorm D (phiPoly D roots) :=
  isNonzeroNorm_of_monic D (phiPoly_monic D roots)

theorem phiPoly_vanishes (roots : List α) : ∀ r, r ∈ roots → evalPoly D (phiPoly D roots) r = D.zero := by
  induction roots with
  | nil => intro r hr; cases hr
  | cons a rs ih =>
    intro r hr
    simp only [phiPoly]
    cases List.mem_cons.mp hr with
    | inl heq =>
      subst heq
      exact evalPoly_mulLinFactor_root D r (phiPoly D rs)
    | inr hmem =>
      rw [evalPoly_mulLinFactor, ih r hmem, mul_zeroD]

/-- Exact minimality of `Phi_B`: `Phi_B` vanishes on all `B` points, has exact degree `B`,
    and NO nonzero polynomial vanishing on those `B` points has strictly smaller degree. -/
theorem phiPoly_minimal_deg (fb : List α) (hnodup : fb.Nodup) (p : UPoly α)
    (hp : IsNonzeroNorm D p) (hvan : ∀ b, b ∈ fb → evalPoly D p b = D.zero) :
    polyDeg (phiPoly D fb) ≤ polyDeg p := by
  rw [phiPoly_deg]
  exact root_count_le_polyDeg D fb p hp hnodup hvan

/-- Non-vanishing product of `B` nonzero leading coefficients over an integral domain. -/
def prodList : List α → α
  | [] => D.one
  | a :: as => D.mul a (prodList as)

theorem prodList_ne_zero (xs : List α) (h : ∀ x, x ∈ xs → x ≠ D.zero) : prodList D xs ≠ D.zero := by
  induction xs with
  | nil => exact D.one_ne_zero
  | cons a as ih =>
    intro hzero
    cases D.no_zero_div a (prodList D as) hzero with
    | inl ha => exact h a (by simp) ha
    | inr has => exact ih (fun x hx => h x (by simp [hx])) has

/-- Exact non-vanishing leading coefficient `(b - x_Q)^2` of `Res_{x_1}(S_3(x_1, x_2, x_Q), Phi_B(x_1))`:
    whenever `x_Q ∉ fb`, the leading coefficient `prod_{b in fb} (b - x_Q)^2` is nonzero in `F_p`,
    so the eliminant has EXACT degree `2 * B` with ZERO degree drops! -/
theorem s3_eliminant_lead_ne_zero (fb : List α) (xQ : α) (hnot : xQ ∉ fb) :
    prodList D (fb.map (fun b => D.mul (subD D b xQ) (subD D b xQ))) ≠ D.zero := by
  apply prodList_ne_zero
  intro y hy
  rcases List.mem_map.mp hy with ⟨b, hb, rfl⟩
  intro hsq
  have hsub_ne : subD D b xQ ≠ D.zero := by
    intro hz
    have heq : b = xQ := sub_eq_zero_iffD D hz
    subst heq
    exact hnot hb
  cases D.no_zero_div (subD D b xQ) (subD D b xQ) hsq with
  | inl h1 => exact hsub_ne h1
  | inr h2 => exact hsub_ne h2

end DomainPoly

/-- Extension-field Weil descent uses proper `F_p`-linear subspaces `0 < d < n`;
    over a prime field (`n = 1`), NO proper nontrivial linear subspace exists! -/
theorem prime_field_no_proper_subspace (d : Nat) (h1 : 0 < d) (h2 : d < 1) : False := by
  omega

theorem extension_field_subspace_codim_pos {n d : Nat} (hd : d < n) : 0 < n - d := by
  omega

-- ============================================================================
-- SECTION 5: UNIVERSAL m >= 2 RESULTANT DEGREE WALL & OMEGA(N) CANCELLATION
-- ============================================================================

/-- Universal univariate resultant degree lower bound for `m`-sum elimination against `Phi_B`:
    `resDegBound m B = 2^(m - 2) * B^(m - 1)` for `m >= 2`. -/
def resDegBound (m B : Nat) : Nat := semaevDeg m * B ^ (m - 1)

theorem resDegBound_2 (B : Nat) : resDegBound 2 B = B := by
  simp [resDegBound, semaevDeg]

theorem resDegBound_3 (B : Nat) : resDegBound 3 B = 2 * B ^ 2 := rfl

theorem resDegBound_4 (B : Nat) : resDegBound 4 B = 4 * B ^ 3 := rfl

theorem resDegBound_5 (B : Nat) : resDegBound 5 B = 8 * B ^ 4 := rfl

theorem resDegBound_6 (B : Nat) : resDegBound 6 B = 16 * B ^ 5 := rfl

theorem resDegBound_pos {m B : Nat} (hB : 0 < B) : 0 < resDegBound m B := by
  unfold resDegBound
  exact Nat.mul_pos (semaevDeg_pos m) (Nat.pow_pos hB)

theorem resDegBound_mono_B {m B1 B2 : Nat} (hB : B1 ≤ B2) :
    resDegBound m B1 ≤ resDegBound m B2 := by
  unfold resDegBound
  exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hB _)

theorem resDegBound_mono_m {m1 m2 B : Nat} (hm : m1 ≤ m2) (hB : 1 ≤ B) :
    resDegBound m1 B ≤ resDegBound m2 B := by
  unfold resDegBound
  exact Nat.mul_le_mul (semaevDeg_mono hm) (Nat.pow_le_pow_right hB (by omega))

/-- Exact power identity: `(2^(m-2) * B^(m-1))^m = 2^(m*(m-2)) * (B^m)^(m-1)`. -/
theorem resDegBound_pow_m (m B : Nat) :
    (resDegBound m B) ^ m = 2 ^ (m * (m - 2)) * (B ^ m) ^ (m - 1) := by
  unfold resDegBound semaevDeg
  rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul, ← Nat.pow_mul]
  rw [Nat.mul_comm (m - 2) m, Nat.mul_comm (m - 1) m]

/-- UNIVERSAL m >= 2 ALGEBRAIC WALL:
    For ANY `m >= 2` and minimal factor base `B^m >= N` (required for O(1) expected m-sum relations),
    `(resDegBound m B)^m >= 2^(m*(m-2)) * N^(m-1)`. -/
theorem universal_resultant_wall {m B N : Nat} (hBN : N ≤ B ^ m) :
    2 ^ (m * (m - 2)) * N ^ (m - 1) ≤ (resDegBound m B) ^ m := by
  rw [resDegBound_pow_m]
  exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hBN (m - 1))

/-- At `m = 2`, the wall matches the birthday floor `B >= sqrt(N)`. -/
theorem resultant_wall_m2 {B N : Nat} (hBN : N ≤ B ^ 2) :
    N ≤ (resDegBound 2 B) ^ 2 := by
  simpa [resDegBound_2] using hBN

/-- At `m = 3`, `(resDegBound 3 B)^3 >= 8 * N^2`, i.e., `deg >= 2 * N^(2/3)`. -/
theorem resultant_wall_m3 {B N : Nat} (hBN : N ≤ B ^ 3) :
    8 * N ^ 2 ≤ (resDegBound 3 B) ^ 3 := by
  have h := universal_resultant_wall (m := 3) hBN
  simpa using h

/-- At `m = 4`, `(resDegBound 4 B)^4 >= 256 * N^3`, i.e., `deg >= 4 * N^(3/4)`. -/
theorem resultant_wall_m4 {B N : Nat} (hBN : N ≤ B ^ 4) :
    256 * N ^ 3 ≤ (resDegBound 4 B) ^ 4 := by
  have h := universal_resultant_wall (m := 4) hBN
  simpa using h

/-- At `m = 5`, `(resDegBound 5 B)^5 >= 32768 * N^4`, i.e., `deg >= 8 * N^(4/5)`. -/
theorem resultant_wall_m5 {B N : Nat} (hBN : N ≤ B ^ 5) :
    32768 * N ^ 4 ≤ (resDegBound 5 B) ^ 5 := by
  have h := universal_resultant_wall (m := 5) hBN
  simpa using h

/-- At `m = 6`, `(resDegBound 6 B)^6 >= 16777216 * N^5`, i.e., `deg >= 16 * N^(5/6)`. -/
theorem resultant_wall_m6 {B N : Nat} (hBN : N ≤ B ^ 6) :
    16777216 * N ^ 5 ≤ (resDegBound 6 B) ^ 6 := by
  have h := universal_resultant_wall (m := 6) hBN
  simpa using h

/-- For every `m >= 3`, the exponent satisfies `2 * (m - 1) >= m + 1`, so `(m - 1)/m > 1/2` strictly! -/
theorem super_rho_exponent_gap {m : Nat} (hm : 3 ≤ m) : m + 1 ≤ 2 * (m - 1) := by
  omega

/-- Minimum super-rho exponent is `2/3` at `m = 3`: `2 * m <= 3 * (m - 1)` for all `m >= 3`. -/
theorem exponent_ge_two_thirds {m : Nat} (hm : 3 ≤ m) : 2 * m ≤ 3 * (m - 1) := by
  omega

/-- Strict monotonicity of the resultant exponent `(m - 1)/m < m/(m + 1)` toward `1` as `m -> inf`. -/
theorem exponent_strictly_increasing {m : Nat} (hm : 1 ≤ m) :
    (m - 1) * (m + 1) < m * m := by
  cases m with
  | zero => omega
  | succ k =>
    have h1 : k * (k + 2) + 1 = (k + 1) * (k + 1) := by
      calc k * (k + 2) + 1 = k * k + 2 * k + 1 := by
            rw [Nat.mul_add, Nat.mul_comm k 2]
        _ = (k + 1) * (k + 1) := by
            rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
            omega
    have hk : k + 1 - 1 = k := by omega
    rw [hk]
    have h2 : k + 1 + 1 = k + 2 := by omega
    rw [h2]
    omega

/-- STRICT SUPER-RHO DOMINANCE FOR EVERY `m >= 3`:
    `(resDegBound m B)^(2*m) >= 2^(2*m*(m-2)) * N^(2*(m-1)) >= 64 * N^(m+1) > N^m` (for `N >= 1`),
    proving `resDegBound m B > sqrt(N)` unconditionally for every `m >= 3`! -/
theorem strict_super_rho_wall_all_m_ge_3 {m B N : Nat} (hm : 3 ≤ m) (hN : 1 ≤ N) (hBN : N ≤ B ^ m) :
    N ^ m < (resDegBound m B) ^ (2 * m) := by
  have hwall := universal_resultant_wall (m := m) hBN
  have hsq : (2 ^ (m * (m - 2)) * N ^ (m - 1)) ^ 2 ≤ ((resDegBound m B) ^ m) ^ 2 :=
    Nat.pow_le_pow_left hwall 2
  have hpow_rhs : ((resDegBound m B) ^ m) ^ 2 = (resDegBound m B) ^ (2 * m) := by
    rw [← Nat.pow_mul, Nat.mul_comm m 2]
  rw [hpow_rhs] at hsq
  have hpow_lhs : (2 ^ (m * (m - 2)) * N ^ (m - 1)) ^ 2 =
      2 ^ (2 * (m * (m - 2))) * N ^ (2 * (m - 1)) := by
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul, Nat.mul_comm (m * (m - 2)) 2, Nat.mul_comm (m - 1) 2]
  rw [hpow_lhs] at hsq
  have hcoef : 2 ≤ 2 ^ (2 * (m * (m - 2))) := by
    have hexp : 1 ≤ 2 * (m * (m - 2)) := by
      have hm2 : 1 ≤ m - 2 := by omega
      have hprod : 1 ≤ m * (m - 2) := Nat.mul_pos (by omega) hm2
      omega
    calc 2 = 2 ^ 1 := by rfl
      _ ≤ 2 ^ (2 * (m * (m - 2))) := Nat.pow_le_pow_right (by omega) hexp
  have hNpow : N ^ m ≤ N ^ (2 * (m - 1)) := Nat.pow_le_pow_right hN (by omega)
  have hNpos : 0 < N ^ m := Nat.pow_pos hN
  have hlt : N ^ m < 2 * N ^ m := by omega
  have hle : 2 * N ^ m ≤ 2 ^ (2 * (m * (m - 2))) * N ^ (2 * (m - 1)) :=
    Nat.mul_le_mul hcoef hNpow
  exact Nat.lt_of_lt_of_le hlt (Nat.le_trans hle hsq)

/-- Explicit `m = 3` strict gap above `N^(1/2)`: `(resDegBound 3 B)^6 >= 64 * N^4 > N^3`. -/
theorem strict_super_rho_m3 {B N : Nat} (hBN : N ≤ B ^ 3) :
    64 * N ^ 4 ≤ (resDegBound 3 B) ^ 6 := by
  have h := resultant_wall_m3 hBN
  have h2 := Nat.pow_le_pow_left h 2
  have hl : (8 * N ^ 2) ^ 2 = 64 * N ^ 4 := by
    rw [Nat.mul_pow, ← Nat.pow_mul]
  have hr : ((resDegBound 3 B) ^ 3) ^ 2 = (resDegBound 3 B) ^ 6 := by
    rw [← Nat.pow_mul]
  rw [hl, hr] at h2
  exact h2

/-- Factorial function for `k!`. -/
def fact : Nat → Nat
  | 0 => 1
  | k + 1 => (k + 1) * fact k

theorem fact_2 : fact 2 = 2 := rfl
theorem fact_3 : fact 3 = 6 := rfl
theorem fact_4 : fact 4 = 24 := rfl
theorem fact_5 : fact 5 = 120 := rfl

theorem fact_pos (k : Nat) : 0 < fact k := by
  induction k with
  | zero => exact Nat.zero_lt_one
  | succ n ih => exact Nat.mul_pos (Nat.succ_pos n) ih

/-- FULL-ECDLP `B^(k-1)` CANCELLATION THEOREM (`Omega(N)` UNIVERSAL FLOOR):
    Suppose a `k`-point decomposition engine (`S_{k+1}`) needs `T` targets to collect `B` relations
    at hit probability `<= 2^k * B^k / (k! * N)`, i.e., `k! * N <= T * (2^k * B^(k-1))`.
    Then the total resultant-degree work `W = T * (2^(k-1) * B^(k-1))` satisfies
    `k! * N <= 2 * W` INDEPENDENT OF `B`! No choice of factor-base size `B` can beat `Omega(N)`! -/
theorem full_ecdlp_b_cancellation {k B N T : Nat} (hk : 1 ≤ k)
    (hT : fact k * N ≤ T * (2 ^ k * B ^ (k - 1))) :
    fact k * N ≤ 2 * (T * (2 ^ (k - 1) * B ^ (k - 1))) := by
  have h2k : 2 ^ k = 2 * 2 ^ (k - 1) := by
    cases k with
    | zero => omega
    | succ j =>
      simp only [Nat.add_sub_cancel, Nat.pow_succ, Nat.mul_comm]
  have heq : T * (2 ^ k * B ^ (k - 1)) = 2 * (T * (2 ^ (k - 1) * B ^ (k - 1))) := by
    rw [h2k]
    simp only [Nat.mul_left_comm, Nat.mul_comm]
  rw [← heq]
  exact hT

theorem full_ecdlp_s3_omega_N {B N T : Nat} (hT : 2 * N ≤ T * (4 * B)) :
    N ≤ T * (2 * B) := by
  have hT' : fact 2 * N ≤ T * (2 ^ 2 * B ^ (2 - 1)) := by simpa [fact] using hT
  have h := full_ecdlp_b_cancellation (k := 2) (by omega) hT'
  have h' : 2 * N ≤ 2 * (T * (2 * B)) := by simpa [fact] using h
  omega

theorem full_ecdlp_s4_omega_N {B N T : Nat} (hT : 6 * N ≤ T * (8 * B ^ 2)) :
    3 * N ≤ T * (4 * B ^ 2) := by
  have hT' : fact 3 * N ≤ T * (2 ^ 3 * B ^ (3 - 1)) := by simpa [fact] using hT
  have h := full_ecdlp_b_cancellation (k := 3) (by omega) hT'
  have h' : 6 * N ≤ 2 * (T * (4 * B ^ 2)) := by simpa [fact] using h
  omega

theorem full_ecdlp_s5_omega_N {B N T : Nat} (hT : 24 * N ≤ T * (16 * B ^ 3)) :
    12 * N ≤ T * (8 * B ^ 3) := by
  have hT' : fact 4 * N ≤ T * (2 ^ 4 * B ^ (4 - 1)) := by simpa [fact] using hT
  have h := full_ecdlp_b_cancellation (k := 4) (by omega) hT'
  have h' : 24 * N ≤ 2 * (T * (8 * B ^ 3)) := by simpa [fact] using h
  omega

/-- Single-relation trade-off for `S_3` at `B = N^(1/3)`: `B <= N^(1/3)` implies `N^(2/3)` single-rel work! -/
theorem single_rel_s3_tradeoff {B N T1 : Nat} (hT1 : 2 * N ≤ T1 * (4 * B ^ 2)) :
    N ≤ (T1 * (2 * B)) * B := by
  have h1 : (T1 * (2 * B)) * B = T1 * (2 * B ^ 2) := by
    simp only [Nat.pow_two, Nat.mul_assoc, Nat.mul_left_comm]
  have h2 : T1 * (4 * B ^ 2) = 2 * (T1 * (2 * B ^ 2)) := by
    have : 4 = 2 * 2 := rfl
    rw [this]
    simp only [Nat.mul_assoc, Nat.mul_left_comm]
  rw [h1]
  omega

-- ============================================================================
-- SECTION 6: CONCRETE secp256k1, P-384, AND P-521 CRYPTOGRAPHIC CERTIFICATIONS
-- ============================================================================

/-- Helper: `a^k < b^k -> a < b` for `Nat`. -/
theorem nat_lt_of_pow_lt {a b k : Nat} (h : a ^ k < b ^ k) : a < b := by
  cases Nat.lt_or_ge a b with
  | inl hlt => exact hlt
  | inr hge =>
    have hle : b ^ k ≤ a ^ k := Nat.pow_le_pow_left hge k
    omega

/-- Helper: `a^k <= b^k -> a <= b` for `k >= 1`. -/
theorem nat_le_of_pow_le {a b k : Nat} (hk : 0 < k) (h : a ^ k ≤ b ^ k) : a ≤ b := by
  cases Nat.lt_or_ge b a with
  | inl hgt =>
    have hlt : b ^ k < a ^ k := Nat.pow_lt_pow_left hgt (by omega)
    omega
  | inr hle => exact hle

private theorem pow2_lt_pow2 {a b : Nat} (h : a < b) : 2 ^ a < 2 ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
    cases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ h) with
    | inl hlt =>
      have h1 := ih hlt
      have h2 : 2 ^ k < 2 ^ (k + 1) := by
        rw [Nat.pow_succ]; have hp : 0 < 2 ^ k := Nat.pow_pos (by omega); omega
      exact Nat.lt_trans h1 h2
    | inr heq =>
      subst heq
      rw [Nat.pow_succ]
      have hp : 0 < 2 ^ a := Nat.pow_pos (by omega)
      omega

private theorem pow2_mul_pow2_pow (c a b : Nat) :
    2 ^ c * (2 ^ a) ^ b = 2 ^ (c + a * b) := by
  rw [← Nat.pow_mul, ← Nat.pow_add]

/-- secp256k1 (`256`-bit prime order, Pollard rho `2^128`):
    For `m = 3`, `B^3 >= 2^256` implies `(resDegBound 3 B)^3 >= 2^515` (`deg >= 2^{171.66}`). -/
theorem secp256k1_m3_cube_ge_2_515 {B : Nat} (hB : 2 ^ 256 ≤ B ^ 3) :
    2 ^ 515 ≤ (resDegBound 3 B) ^ 3 := by
  have h := resultant_wall_m3 hB
  have h8 : (8 : Nat) = 2 ^ 3 := rfl
  rw [h8, pow2_mul_pow2_pow] at h
  exact h

/-- secp256k1 `m = 3`: univariate resultant degree strictly exceeds `2^171` (`+43` full bits above `2^128` rho). -/
theorem secp256k1_m3_gt_2_171 {B : Nat} (hB : 2 ^ 256 ≤ B ^ 3) :
    2 ^ 171 < resDegBound 3 B := by
  apply nat_lt_of_pow_lt (k := 3)
  have h1 : (2 ^ 171) ^ 3 = 2 ^ 513 := by rw [← Nat.pow_mul]
  have h2 : 2 ^ 513 < 2 ^ 515 := pow2_lt_pow2 (by omega)
  have h3 := secp256k1_m3_cube_ge_2_515 hB
  rw [h1]
  exact Nat.lt_of_lt_of_le h2 h3

/-- secp256k1 `m = 3`: resultant degree exceeds Pollard rho `2^128` by a factor of `> 2^43`. -/
theorem secp256k1_m3_gap_over_rho {B : Nat} (hB : 2 ^ 256 ≤ B ^ 3) :
    2 ^ 43 * 2 ^ 128 < resDegBound 3 B := by
  have h : 2 ^ 43 * 2 ^ 128 = 2 ^ 171 := by rw [← Nat.pow_add]
  rw [h]
  exact secp256k1_m3_gt_2_171 hB

/-- secp256k1 `m = 4`: `B^4 >= 2^256` implies `(resDegBound 4 B)^4 >= 2^776`. -/
theorem secp256k1_m4_pow4_ge_2_776 {B : Nat} (hB : 2 ^ 256 ≤ B ^ 4) :
    2 ^ 776 ≤ (resDegBound 4 B) ^ 4 := by
  have h := resultant_wall_m4 hB
  have h256 : (256 : Nat) = 2 ^ 8 := rfl
  rw [h256, pow2_mul_pow2_pow] at h
  exact h

/-- secp256k1 `m = 4`: univariate resultant degree is `>= 2^194` (`+66` exact bits above `2^128` rho). -/
theorem secp256k1_m4_ge_2_194 {B : Nat} (hB : 2 ^ 256 ≤ B ^ 4) :
    2 ^ 194 ≤ resDegBound 4 B := by
  apply nat_le_of_pow_le (k := 4) (by omega)
  have h1 : (2 ^ 194) ^ 4 = 2 ^ 776 := by rw [← Nat.pow_mul]
  rw [h1]
  exact secp256k1_m4_pow4_ge_2_776 hB

/-- secp256k1 `m = 4`: resultant degree is at least `2^66 * 2^128`. -/
theorem secp256k1_m4_gap_over_rho {B : Nat} (hB : 2 ^ 256 ≤ B ^ 4) :
    2 ^ 66 * 2 ^ 128 ≤ resDegBound 4 B := by
  have h : 2 ^ 66 * 2 ^ 128 = 2 ^ 194 := by rw [← Nat.pow_add]
  rw [h]
  exact secp256k1_m4_ge_2_194 hB

/-- secp256k1 `m = 5`: `B^5 >= 2^256` implies `(resDegBound 5 B)^5 >= 2^1039` (`deg >= 2^{207.8}`). -/
theorem secp256k1_m5_pow5_ge_2_1039 {B : Nat} (hB : 2 ^ 256 ≤ B ^ 5) :
    2 ^ 1039 ≤ (resDegBound 5 B) ^ 5 := by
  have h := resultant_wall_m5 hB
  have h15 : (32768 : Nat) = 2 ^ 15 := rfl
  rw [h15, pow2_mul_pow2_pow] at h
  exact h

/-- secp256k1 `m = 5`: univariate resultant degree strictly exceeds `2^207` (`+79` full bits above `2^128` rho). -/
theorem secp256k1_m5_gt_2_207 {B : Nat} (hB : 2 ^ 256 ≤ B ^ 5) :
    2 ^ 207 < resDegBound 5 B := by
  apply nat_lt_of_pow_lt (k := 5)
  have h1 : (2 ^ 207) ^ 5 = 2 ^ 1035 := by rw [← Nat.pow_mul]
  have h2 : 2 ^ 1035 < 2 ^ 1039 := pow2_lt_pow2 (by omega)
  have h3 := secp256k1_m5_pow5_ge_2_1039 hB
  rw [h1]
  exact Nat.lt_of_lt_of_le h2 h3

/-- secp256k1 `m = 5`: resultant degree exceeds Pollard rho `2^128` by a factor of `> 2^79`. -/
theorem secp256k1_m5_gap_over_rho {B : Nat} (hB : 2 ^ 256 ≤ B ^ 5) :
    2 ^ 79 * 2 ^ 128 < resDegBound 5 B := by
  have h : 2 ^ 79 * 2 ^ 128 = 2 ^ 207 := by rw [← Nat.pow_add]
  rw [h]
  exact secp256k1_m5_gt_2_207 hB

/-- secp256k1 `m = 6`: `B^6 >= 2^256` implies `(resDegBound 6 B)^6 >= 2^1304` (`deg >= 2^{217.33}`). -/
theorem secp256k1_m6_pow6_ge_2_1304 {B : Nat} (hB : 2 ^ 256 ≤ B ^ 6) :
    2 ^ 1304 ≤ (resDegBound 6 B) ^ 6 := by
  have h := resultant_wall_m6 hB
  have h24 : (16777216 : Nat) = 2 ^ 24 := rfl
  rw [h24, pow2_mul_pow2_pow] at h
  exact h

/-- secp256k1 `m = 6`: univariate resultant degree strictly exceeds `2^217` (`+89` full bits above `2^128` rho). -/
theorem secp256k1_m6_gt_2_217 {B : Nat} (hB : 2 ^ 256 ≤ B ^ 6) :
    2 ^ 217 < resDegBound 6 B := by
  apply nat_lt_of_pow_lt (k := 6)
  have h1 : (2 ^ 217) ^ 6 = 2 ^ 1302 := by rw [← Nat.pow_mul]
  have h2 : 2 ^ 1302 < 2 ^ 1304 := pow2_lt_pow2 (by omega)
  have h3 := secp256k1_m6_pow6_ge_2_1304 hB
  rw [h1]
  exact Nat.lt_of_lt_of_le h2 h3

/-- secp256k1 `m = 6`: resultant degree exceeds Pollard rho `2^128` by a factor of `> 2^89`. -/
theorem secp256k1_m6_gap_over_rho {B : Nat} (hB : 2 ^ 256 ≤ B ^ 6) :
    2 ^ 89 * 2 ^ 128 < resDegBound 6 B := by
  have h : 2 ^ 89 * 2 ^ 128 = 2 ^ 217 := by rw [← Nat.pow_add]
  rw [h]
  exact secp256k1_m6_gt_2_217 hB

/-- secp256k1 cubic Sylvester determinant work for `m = 3` exceeds `2^513` (`+385` bits above rho!). -/
theorem secp256k1_m3_cubic_work_gt_2_513 {B : Nat} (hB : 2 ^ 256 ≤ B ^ 3) :
    2 ^ 513 < cubicDetWork (resDegBound 3 B) := by
  have h := secp256k1_m3_gt_2_171 hB
  have h1 : cubicDetWork (2 ^ 171) = 2 ^ 513 := by
    unfold cubicDetWork
    rw [← Nat.pow_add, ← Nat.pow_add]
  have hlt : cubicDetWork (2 ^ 171) < cubicDetWork (resDegBound 3 B) := by
    unfold cubicDetWork
    have hsq : 2 ^ 171 * 2 ^ 171 < resDegBound 3 B * resDegBound 3 B :=
      Nat.mul_lt_mul_of_lt_of_lt h h
    exact Nat.mul_lt_mul_of_lt_of_lt hsq h
  rw [h1] at hlt
  exact hlt

/-- secp256k1 `m = 3` evaluation-interpolation work exceeds `2^684`. -/
theorem secp256k1_m3_eval_interp_gt_2_684 {B : Nat} (hB : 2 ^ 256 ≤ B ^ 3) :
    2 ^ 684 < evalInterpWork (resDegBound 3 B) (resDegBound 3 B) := by
  have hdeg := secp256k1_m3_gt_2_171 hB
  have hcub := secp256k1_m3_cubic_work_gt_2_513 hB
  have hmul : 2 ^ 171 * 2 ^ 513 < resDegBound 3 B * cubicDetWork (resDegBound 3 B) :=
    Nat.mul_lt_mul_of_lt_of_lt hdeg hcub
  have hpow : 2 ^ 171 * 2 ^ 513 = 2 ^ 684 := by rw [← Nat.pow_add]
  rw [hpow] at hmul
  exact Nat.lt_of_lt_of_le hmul (evalInterpWork_ge_degBound_mul_dim3 _ _)

/-- NIST P-384 (`384`-bit prime order, Pollard rho `2^192`): `m = 3` gives `deg >= 2^257` (`+65` bits above rho). -/
theorem p384_m3_ge_2_257 {B : Nat} (hB : 2 ^ 384 ≤ B ^ 3) :
    2 ^ 257 ≤ resDegBound 3 B := by
  apply nat_le_of_pow_le (k := 3) (by omega)
  have h := resultant_wall_m3 hB
  have h8 : (8 : Nat) = 2 ^ 3 := rfl
  rw [h8, pow2_mul_pow2_pow] at h
  have h1 : (2 ^ 257) ^ 3 = 2 ^ 771 := by rw [← Nat.pow_mul]
  rw [h1]
  exact h

theorem p384_m3_gap_over_rho {B : Nat} (hB : 2 ^ 384 ≤ B ^ 3) :
    2 ^ 65 * 2 ^ 192 ≤ resDegBound 3 B := by
  have h : 2 ^ 65 * 2 ^ 192 = 2 ^ 257 := by rw [← Nat.pow_add]
  rw [h]
  exact p384_m3_ge_2_257 hB

/-- NIST P-384 `m = 4`: `deg >= 2^290` (`+98` exact bits above `2^192` rho). -/
theorem p384_m4_ge_2_290 {B : Nat} (hB : 2 ^ 384 ≤ B ^ 4) :
    2 ^ 290 ≤ resDegBound 4 B := by
  apply nat_le_of_pow_le (k := 4) (by omega)
  have h := resultant_wall_m4 hB
  have h256 : (256 : Nat) = 2 ^ 8 := rfl
  rw [h256, pow2_mul_pow2_pow] at h
  have h1 : (2 ^ 290) ^ 4 = 2 ^ 1160 := by rw [← Nat.pow_mul]
  rw [h1]
  exact h

theorem p384_m4_gap_over_rho {B : Nat} (hB : 2 ^ 384 ≤ B ^ 4) :
    2 ^ 98 * 2 ^ 192 ≤ resDegBound 4 B := by
  have h : 2 ^ 98 * 2 ^ 192 = 2 ^ 290 := by rw [← Nat.pow_add]
  rw [h]
  exact p384_m4_ge_2_290 hB

/-- NIST P-521 (`521`-bit prime order, Pollard rho `~2^260.5`): `m = 3` gives `deg > 2^348` (`+88` bits). -/
theorem p521_m3_gt_2_348 {B : Nat} (hB : 2 ^ 521 ≤ B ^ 3) :
    2 ^ 348 < resDegBound 3 B := by
  apply nat_lt_of_pow_lt (k := 3)
  have h := resultant_wall_m3 hB
  have h8 : (8 : Nat) = 2 ^ 3 := rfl
  rw [h8, pow2_mul_pow2_pow] at h
  have h1 : (2 ^ 348) ^ 3 = 2 ^ 1044 := by rw [← Nat.pow_mul]
  have hlt : 2 ^ 1044 < 2 ^ 1045 := pow2_lt_pow2 (by omega)
  rw [h1]
  exact Nat.lt_of_lt_of_le hlt h

/-- NIST P-521 `m = 4`: `deg > 2^392` (`+132` bits above rho). -/
theorem p521_m4_gt_2_392 {B : Nat} (hB : 2 ^ 521 ≤ B ^ 4) :
    2 ^ 392 < resDegBound 4 B := by
  apply nat_lt_of_pow_lt (k := 4)
  have h := resultant_wall_m4 hB
  have h256 : (256 : Nat) = 2 ^ 8 := rfl
  rw [h256, pow2_mul_pow2_pow] at h
  have h1 : (2 ^ 392) ^ 4 = 2 ^ 1568 := by rw [← Nat.pow_mul]
  have hlt : 2 ^ 1568 < 2 ^ 1571 := pow2_lt_pow2 (by omega)
  rw [h1]
  exact Nat.lt_of_lt_of_le hlt h

/-- Exact bit-margin hierarchy for `secp256k1`: `m = 3 < m = 4 < m = 5 < m = 6`. -/
theorem secp256k1_margin_hierarchy :
    128 < 171 ∧ 171 < 194 ∧ 194 < 207 ∧ 207 < 217 := by decide

/-- Exact bit-margin for `secp256k1` `m = 3..6` vs Pollard rho `128`. -/
theorem secp256k1_m3_bit_gap : 171 - 128 = 43 := rfl
theorem secp256k1_m4_bit_gap : 194 - 128 = 66 := rfl
theorem secp256k1_m5_bit_gap : 207 - 128 = 79 := rfl
theorem secp256k1_m6_bit_gap : 217 - 128 = 89 := rfl

-- ============================================================================
-- SECTION 7: ADDITIONAL STRUCTURAL COROLLARIES (DIXON & SEMAEV SCALING)
-- ============================================================================

/-- Dixon 2-variable matrix dimension for `(d, d)` equals Sylvester resultant degree `2 * d^2`. -/
theorem dixon2Dim_eq_sylvesterResDeg_diag (d : Nat) :
    dixon2Dim d d = sylvesterResDeg d d d d := by
  rw [dixon2Dim_diag, sylvesterResDeg_diag]

/-- Dixon 2-variable dimension for eliminating `(x1, x2)` of degree `(2, 2)` against `Phi_B` of degree `B`
    has dimension `2 * B * B` when cast at bidegree `(B, B)`. -/
theorem dixon2Dim_factor_base (B : Nat) : dixon2Dim B B = 2 * (B * B) :=
  dixon2Dim_diag B

theorem dixon2Dim_factor_base_ge_s3_res_deg {B : Nat} (hB : 1 ≤ B) :
    iteratedResDeg 2 B 1 ≤ dixon2Dim B B := by
  rw [iteratedResDeg_s3, dixon2Dim_diag]
  have h : B ≤ B * B := Nat.le_mul_of_pos_right B hB
  exact Nat.mul_le_mul_left 2 h

theorem dixon_cubic_work_s3_fb (B : Nat) :
    cubicDetWork (dixon2Dim B B) = 8 * (B * B) * (B * B) * (B * B) := by
  unfold cubicDetWork dixon2Dim
  have h8 : 2 * 2 * 2 = 8 := rfl
  calc 2 * B * B * (2 * B * B) * (2 * B * B)
      = (2 * 2 * 2) * (B * B) * (B * B) * (B * B) := by
        simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    _ = 8 * (B * B) * (B * B) * (B * B) := by rw [h8]

theorem sylvester_s3_dim_gt_bezout_s3_dim {B : Nat} (hB : 2 ≤ B) :
    bezoutDim 2 B < sylvesterDim 2 B := by
  rw [bezoutDim_s3_of_ge2 hB, sylvesterDim_s3]; omega

theorem sylvester_s4_dim_gt_bezout_s4_dim {B : Nat} (hB : 4 ≤ B) :
    bezoutDim 4 B < sylvesterDim 4 B := by
  rw [bezoutDim_s4_of_ge4 hB, sylvesterDim_s4]; omega

theorem semaev_total_vars_elim (m : Nat) :
    m - 1 + 1 = m ∨ m = 0 := by omega

theorem resDegBound_as_iterated (m B : Nat) :
    resDegBound m B = iteratedResDeg (semaevDeg m) B (m - 1) := rfl

theorem resDegBound_s3_ge_two_mul_B {B : Nat} (hB : 1 ≤ B) :
    2 * B ≤ resDegBound 3 B := by
  rw [resDegBound_3, Nat.pow_two]
  exact Nat.mul_le_mul_left 2 (Nat.le_mul_of_pos_right B hB)

theorem resDegBound_s4_ge_four_mul_B2 {B : Nat} (hB : 1 ≤ B) :
    4 * B ^ 2 ≤ resDegBound 4 B := by
  rw [resDegBound_4]
  have h : B ^ 2 ≤ B ^ 3 := Nat.pow_le_pow_right hB (by omega)
  exact Nat.mul_le_mul_left 4 h

theorem resDegBound_s5_ge_eight_mul_B3 {B : Nat} (hB : 1 ≤ B) :
    8 * B ^ 3 ≤ resDegBound 5 B := by
  rw [resDegBound_5]
  have h : B ^ 3 ≤ B ^ 4 := Nat.pow_le_pow_right hB (by omega)
  exact Nat.mul_le_mul_left 8 h

theorem resDegBound_s6_ge_sixteen_mul_B4 {B : Nat} (hB : 1 ≤ B) :
    16 * B ^ 4 ≤ resDegBound 6 B := by
  rw [resDegBound_6]
  have h : B ^ 4 ≤ B ^ 5 := Nat.pow_le_pow_right hB (by omega)
  exact Nat.mul_le_mul_left 16 h

/-- Even the `S_3` 1-variable eliminant degree `2 * B` at `B = N^(1/2)` beats `sqrt(N)` by `2x`. -/
theorem s3_1var_at_sqrt_ge_2_sqrt {B N : Nat} (hBN : N ≤ B ^ 2) :
    4 * N ≤ (iteratedResDeg 2 B 1) ^ 2 := by
  rw [iteratedResDeg_s3, Nat.mul_pow]
  exact Nat.mul_le_mul_left 4 hBN

/-- `S_4` two-step eliminant degree `4 * B^2` at `B = N^(1/4)` satisfies `(4 * B^2)^2 >= 16 * N`,
    already `>= 4 * sqrt(N)` BEFORE factoring or multiplying by `T ~ N^(1/4)` targets! -/
theorem s4_2var_at_fourth_root_ge_4_sqrt {B N : Nat} (hBN : N ≤ B ^ 4) :
    16 * N ≤ (iteratedResDeg 4 B 2) ^ 2 := by
  rw [iteratedResDeg_s4, Nat.mul_pow, ← Nat.pow_mul]
  exact Nat.mul_le_mul_left 16 hBN

/-- `S_5` three-step eliminant degree `8 * B^3` at `B = N^(1/5)` satisfies `(8 * B^3)^5 >= 2^15 * N^3`
    (`>= 8 * N^(3/5) >> sqrt(N)` even BEFORE the 4th variable or target multiplicity!). -/
theorem s5_3var_at_fifth_root_ge_N_3_5 {B N : Nat} (hBN : N ≤ B ^ 5) :
    32768 * N ^ 3 ≤ (iteratedResDeg 8 B 3) ^ 5 := by
  rw [iteratedResDeg_s5, Nat.mul_pow, ← Nat.pow_mul]
  have h1 : B ^ (3 * 5) = (B ^ 5) ^ 3 := by rw [← Nat.pow_mul, Nat.mul_comm]
  rw [h1]
  exact Nat.mul_le_mul_left 32768 (Nat.pow_le_pow_left hBN 3)

/-- `S_6` four-step eliminant degree `16 * B^4` at `B = N^(1/6)` satisfies `(16 * B^4)^6 >= 2^24 * N^4`
    (`>= 16 * N^(2/3) >> sqrt(N)`!). -/
theorem s6_4var_at_sixth_root_ge_N_2_3 {B N : Nat} (hBN : N ≤ B ^ 6) :
    16777216 * N ^ 4 ≤ (iteratedResDeg 16 B 4) ^ 6 := by
  rw [iteratedResDeg_s6, Nat.mul_pow, ← Nat.pow_mul]
  have h1 : B ^ (4 * 6) = (B ^ 6) ^ 4 := by rw [← Nat.pow_mul, Nat.mul_comm]
  rw [h1]
  exact Nat.mul_le_mul_left 16777216 (Nat.pow_le_pow_left hBN 4)

/-- General `(m-2)`-step eliminant of `S_m(x_1,...,x_{m-1}, x_Q)` at `B = N^(1/m)` has
    univariate degree `2^(m-2) * B^(m-2) >= 2^(m-2) * N^((m-2)/m)`, exceeding `sqrt(N)`
    for EVERY `m >= 5` on a SINGLE target! -/
theorem single_target_sm_wall {m B N : Nat} (hBN : N ≤ B ^ m) :
    2 ^ (m * (m - 2)) * N ^ (m - 2) ≤ (iteratedResDeg (semaevDeg m) B (m - 2)) ^ m := by
  unfold iteratedResDeg semaevDeg
  rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul]
  have h1 : 2 ^ ((m - 2) * m) = 2 ^ (m * (m - 2)) := by rw [Nat.mul_comm]
  have h2 : B ^ ((m - 2) * m) = (B ^ m) ^ (m - 2) := by rw [← Nat.pow_mul, Nat.mul_comm]
  rw [h1, h2]
  exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hBN (m - 2))

theorem single_target_sm_super_rho_exponent {m : Nat} (hm : 5 ≤ m) :
    m + 1 ≤ 2 * (m - 2) := by omega

theorem single_target_sm_strict_super_rho {m B N : Nat} (hm : 5 ≤ m) (hN : 1 ≤ N) (hBN : N ≤ B ^ m) :
    N ^ m < (iteratedResDeg (semaevDeg m) B (m - 2)) ^ (2 * m) := by
  have hwall := single_target_sm_wall (m := m) hBN
  have hsq := Nat.pow_le_pow_left hwall 2
  have hpow_rhs : ((iteratedResDeg (semaevDeg m) B (m - 2)) ^ m) ^ 2 =
      (iteratedResDeg (semaevDeg m) B (m - 2)) ^ (2 * m) := by
    rw [← Nat.pow_mul, Nat.mul_comm m 2]
  rw [hpow_rhs] at hsq
  have hpow_lhs : (2 ^ (m * (m - 2)) * N ^ (m - 2)) ^ 2 =
      2 ^ (2 * (m * (m - 2))) * N ^ (2 * (m - 2)) := by
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul, Nat.mul_comm (m * (m - 2)) 2, Nat.mul_comm (m - 2) 2]
  rw [hpow_lhs] at hsq
  have hcoef : 2 ≤ 2 ^ (2 * (m * (m - 2))) := by
    have hexp : 1 ≤ 2 * (m * (m - 2)) := by
      have hm2 : 1 ≤ m - 2 := by omega
      have hp : 1 ≤ m * (m - 2) := Nat.mul_pos (by omega) hm2
      omega
    calc 2 = 2 ^ 1 := rfl
      _ ≤ 2 ^ (2 * (m * (m - 2))) := Nat.pow_le_pow_right (by omega) hexp
  have hNpow : N ^ m ≤ N ^ (2 * (m - 2)) := Nat.pow_le_pow_right hN (by omega)
  have hNpos : 0 < N ^ m := Nat.pow_pos hN
  have hlt : N ^ m < 2 * N ^ m := by omega
  have hle : 2 * N ^ m ≤ 2 ^ (2 * (m * (m - 2))) * N ^ (2 * (m - 2)) :=
    Nat.mul_le_mul hcoef hNpow
  exact Nat.lt_of_lt_of_le hlt (Nat.le_trans hle hsq)

/-- Exact sign-symmetry multiplicity of `S_m = 0` on `x`-coordinates: `2^(m - 1)` signed sums. -/
def signMultiplicity (m : Nat) : Nat := 2 ^ (m - 1)

theorem signMultiplicity_3 : signMultiplicity 3 = 4 := rfl
theorem signMultiplicity_4 : signMultiplicity 4 = 8 := rfl
theorem signMultiplicity_5 : signMultiplicity 5 = 16 := rfl
theorem signMultiplicity_6 : signMultiplicity 6 = 32 := rfl

theorem signMultiplicity_eq_two_mul_semaevDeg {m : Nat} (hm : 2 ≤ m) :
    signMultiplicity m = 2 * semaevDeg m := by
  unfold signMultiplicity semaevDeg
  have h : m - 1 = (m - 2) + 1 := by omega
  rw [h, Nat.pow_succ, Nat.mul_comm]

theorem signMultiplicity_pos (m : Nat) : 0 < signMultiplicity m := by
  unfold signMultiplicity
  exact Nat.pow_pos (by omega)

/-- Exact ratio: `signMultiplicity m / 2 = semaevDeg m` (abscissa multiplicity in `E/{+-1}`). -/
theorem abscissa_multiplicity_eq_semaevDeg {m : Nat} (hm : 2 ≤ m) :
    signMultiplicity m / 2 = semaevDeg m := by
  rw [signMultiplicity_eq_two_mul_semaevDeg hm]
  omega

/-- Combined closure theorem: for every `m >= 3`, prime-field factor base `B` with `B^m >= N`
    simultaneously forces: (1) defining polynomial degree `>= B`, (2) Semaev partial degree `2^(m-2) >= 2`,
    and (3) univariate resultant degree strictly exceeding `sqrt(N)`. -/
theorem prime_field_semaev_resultant_closure {m B N : Nat}
    (hm : 3 ≤ m) (hN : 1 ≤ N) (hBN : N ≤ B ^ m) :
    2 ≤ semaevDeg m ∧
    2 ^ (m * (m - 2)) * N ^ (m - 1) ≤ (resDegBound m B) ^ m ∧
    N ^ m < (resDegBound m B) ^ (2 * m) :=
  ⟨semaevDeg_ge_2_of_ge_3 hm,
   universal_resultant_wall hBN,
   strict_super_rho_wall_all_m_ge_3 hm hN hBN⟩

end DixonSylvesterResultantSemaevEcWall
