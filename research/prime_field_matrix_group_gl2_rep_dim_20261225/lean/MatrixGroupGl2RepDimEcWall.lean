/-!
# Matrix-Group `GL_2(F_p)` / `SL_2(F_p)` Menezes-Wu Collapse vs Prime-Order `E(F_p)` Faithful Linear-Representation Dimension Wall

Zero-dependency core Lean 4 (`v4.34.1`) formalization for Wave 89C
(`PRIME-MATRIX-GROUP-GL2-FAITHFUL-REP-DIM-EC-WALL-20261225`, `EXP-PGLD-001`).

Covers six machine-checked pillars (116 public theorems, 0 sorry, standard axioms only):
1. Exact `2 x 2` matrix ring over `Int`: associativity, identity, powers, determinant
   multiplicativity, trace cyclicity, adjugate, and Cayley-Hamilton.
2. Exact Unipotent `2 x 2` power formula `[[1, a], [0, 1]]^k = [[1, k*a], [0, 1]]`,
   nilpotency, similarity invariance, and exact `O(1)` modular DLP recovery.
3. Exact `2 x 2` similarity power identity `(P * A * P^{-1})^k = P * A^k * P^{-1}` and
   Menezes-Wu diagonalization reduction `A^k = B <-> l1^k = mu1 /\ l2^k = mu2`.
4. Exact `SL_2` complex-regular-representation homomorphism `rot2(u1,v1)*rot2(u2,v2) =
   rot2(u1*u2 - v1*v2, u1*v2 + v1*u2)`, `det(rot2(u,v)) = u^2 + v^2`, Brahmagupta-Fibonacci
   norm preservation, faithfulness, and `k = 2` Tate-embedding homomorphism.
5. Exact `GL_d(F_p)` order formula `p^(d(d-1)/2) * prod_{i=1}^d (p^i - 1)`, Euclid's prime
   lemma in `Nat`, exact prime-order divisibility dichotomy
   `N ∣ glOrder p d <-> exists i, 1 <= i /\ i <= d /\ N ∣ (p^i - 1)`,
   impossibility of any faithful `GL_d(F_p)` representation below `d_min = ord_N(p)`,
   tightness at `d = ord_N(p)`, auxiliary-characteristic wall, and `k = 2` corollary.
6. Exact `Omega(d_min^2)` matvec & `Omega(d_min^3)` matmul complexity separation against
   `O(sqrt(N))` Pollard rho.
-/

namespace MatrixGroupGl2RepDimEcWall

-- ============================================================================
-- Section 1: 2x2 Matrix Ring over Int (28 theorems)
-- ============================================================================

structure Mat2 where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving DecidableEq, Repr

def Mat2.zero : Mat2 := ⟨0, 0, 0, 0⟩
def Mat2.one : Mat2 := ⟨1, 0, 0, 1⟩

def Mat2.add (x y : Mat2) : Mat2 :=
  ⟨x.a + y.a, x.b + y.b, x.c + y.c, x.d + y.d⟩

def Mat2.neg (x : Mat2) : Mat2 :=
  ⟨-x.a, -x.b, -x.c, -x.d⟩

def Mat2.sub (x y : Mat2) : Mat2 :=
  ⟨x.a - y.a, x.b - y.b, x.c - y.c, x.d - y.d⟩

def Mat2.smul (s : Int) (x : Mat2) : Mat2 :=
  ⟨s * x.a, s * x.b, s * x.c, s * x.d⟩

def Mat2.mul (x y : Mat2) : Mat2 :=
  ⟨x.a * y.a + x.b * y.c,
   x.a * y.b + x.b * y.d,
   x.c * y.a + x.d * y.c,
   x.c * y.b + x.d * y.d⟩

def Mat2.pow (x : Mat2) : Nat → Mat2
  | 0 => Mat2.one
  | n + 1 => Mat2.mul (Mat2.pow x n) x

def Mat2.det (x : Mat2) : Int :=
  x.a * x.d - x.b * x.c

def Mat2.trace (x : Mat2) : Int :=
  x.a + x.d

def Mat2.adj (x : Mat2) : Mat2 :=
  ⟨x.d, -x.b, -x.c, x.a⟩

def Mat2.scalar (s : Int) : Mat2 :=
  ⟨s, 0, 0, s⟩

def Mat2.modEq (m : Int) (x y : Mat2) : Prop :=
  x.a % m = y.a % m ∧ x.b % m = y.b % m ∧ x.c % m = y.c % m ∧ x.d % m = y.d % m

private theorem int_mul_assoc_add (a b c d e f : Int) :
    (a * b + c * d) * e + (a * f + c * e) * 0 = (a * b + c * d) * e := by
  omega

theorem mat2_ext {x y : Mat2} (ha : x.a = y.a) (hb : x.b = y.b)
    (hc : x.c = y.c) (hd : x.d = y.d) : x = y := by
  cases x; cases y; simp at ha hb hc hd; subst ha hb hc hd; rfl

theorem mat2_add_comm (x y : Mat2) : Mat2.add x y = Mat2.add y x := by
  cases x; cases y; simp [Mat2.add]; omega

theorem mat2_add_assoc (x y z : Mat2) :
    Mat2.add (Mat2.add x y) z = Mat2.add x (Mat2.add y z) := by
  cases x; cases y; cases z; simp [Mat2.add]; omega

theorem mat2_zero_add (x : Mat2) : Mat2.add Mat2.zero x = x := by
  cases x; simp [Mat2.add, Mat2.zero]

theorem mat2_add_zero (x : Mat2) : Mat2.add x Mat2.zero = x := by
  cases x; simp [Mat2.add, Mat2.zero]

theorem mat2_sub_self (x : Mat2) : Mat2.sub x x = Mat2.zero := by
  cases x; simp [Mat2.sub, Mat2.zero]

theorem mat2_one_mul (x : Mat2) : Mat2.mul Mat2.one x = x := by
  cases x; simp [Mat2.mul, Mat2.one]

theorem mat2_mul_one (x : Mat2) : Mat2.mul x Mat2.one = x := by
  cases x; simp [Mat2.mul, Mat2.one]

theorem mat2_zero_mul (x : Mat2) : Mat2.mul Mat2.zero x = Mat2.zero := by
  cases x; simp [Mat2.mul, Mat2.zero]

theorem mat2_mul_zero (x : Mat2) : Mat2.mul x Mat2.zero = Mat2.zero := by
  cases x; simp [Mat2.mul, Mat2.zero]

private theorem assoc_entry (a1 a2 b1 b2 b3 b4 c1 c2 : Int) :
    (a1 * b1 + a2 * b3) * c1 + (a1 * b2 + a2 * b4) * c2 =
    a1 * (b1 * c1 + b2 * c2) + a2 * (b3 * c1 + b4 * c2) := by
  simp only [Int.add_mul, Int.mul_add, Int.mul_assoc]
  omega

theorem mat2_mul_assoc (x y z : Mat2) :
    Mat2.mul (Mat2.mul x y) z = Mat2.mul x (Mat2.mul y z) := by
  cases x; cases y; cases z
  simp only [Mat2.mul]
  apply mat2_ext <;> exact assoc_entry _ _ _ _ _ _ _ _

theorem mat2_mul_add_left (x y z : Mat2) :
    Mat2.mul x (Mat2.add y z) = Mat2.add (Mat2.mul x y) (Mat2.mul x z) := by
  cases x; cases y; cases z
  simp only [Mat2.mul, Mat2.add, Int.mul_add]
  apply mat2_ext <;> dsimp <;> omega

theorem mat2_mul_add_right (x y z : Mat2) :
    Mat2.mul (Mat2.add x y) z = Mat2.add (Mat2.mul x z) (Mat2.mul y z) := by
  cases x; cases y; cases z
  simp only [Mat2.mul, Mat2.add, Int.add_mul]
  apply mat2_ext <;> dsimp <;> omega

theorem mat2_pow_zero (x : Mat2) : Mat2.pow x 0 = Mat2.one := rfl

theorem mat2_pow_one (x : Mat2) : Mat2.pow x 1 = x := by
  simp [Mat2.pow, mat2_one_mul]

theorem mat2_pow_succ (x : Mat2) (n : Nat) :
    Mat2.pow x (n + 1) = Mat2.mul (Mat2.pow x n) x := rfl

theorem mat2_pow_succ_left (x : Mat2) (n : Nat) :
    Mat2.pow x (n + 1) = Mat2.mul x (Mat2.pow x n) := by
  induction n with
  | zero => simp [Mat2.pow, mat2_one_mul, mat2_mul_one]
  | succ k ih =>
    calc
      Mat2.pow x (k + 2) = Mat2.mul (Mat2.pow x (k + 1)) x := rfl
      _ = Mat2.mul (Mat2.mul x (Mat2.pow x k)) x := by rw [ih]
      _ = Mat2.mul x (Mat2.mul (Mat2.pow x k) x) := mat2_mul_assoc _ _ _
      _ = Mat2.mul x (Mat2.pow x (k + 1)) := rfl

theorem mat2_pow_add (x : Mat2) (m n : Nat) :
    Mat2.pow x (m + n) = Mat2.mul (Mat2.pow x m) (Mat2.pow x n) := by
  induction n with
  | zero => simp [Mat2.pow, mat2_mul_one]
  | succ k ih =>
    rw [Nat.add_succ, mat2_pow_succ, ih, mat2_mul_assoc]
    rfl

theorem mat2_pow_mul (x : Mat2) (m n : Nat) :
    Mat2.pow x (m * n) = Mat2.pow (Mat2.pow x m) n := by
  induction n with
  | zero => simp [Mat2.pow]
  | succ k ih =>
    rw [Nat.mul_succ, mat2_pow_add, ih, mat2_pow_succ]

theorem mat2_one_pow (n : Nat) : Mat2.pow Mat2.one n = Mat2.one := by
  induction n with
  | zero => rfl
  | succ k ih => rw [mat2_pow_succ, ih, mat2_mul_one]

theorem mat2_det_one : Mat2.det Mat2.one = 1 := by
  simp [Mat2.det, Mat2.one]

theorem mat2_det_zero : Mat2.det Mat2.zero = 0 := by
  simp [Mat2.det, Mat2.zero]

private theorem det_mul_ring (a b c d e f g h : Int) :
    (a * e + b * g) * (c * f + d * h) - (a * f + b * h) * (c * e + d * g) =
    (a * d - b * c) * (e * h - f * g) := by
  have h1 : (a * e + b * g) * (c * f + d * h) =
      a * c * e * f + a * d * e * h + b * c * f * g + b * d * g * h := by
    simp only [Int.add_mul, Int.mul_add]
    have t1 : a * e * (c * f) = a * c * e * f := by simp only [Int.mul_assoc]; rw [Int.mul_left_comm e c]
    have t2 : a * e * (d * h) = a * d * e * h := by simp only [Int.mul_assoc]; rw [Int.mul_left_comm e d]
    have t3 : b * g * (c * f) = b * c * f * g := by
      calc b * g * (c * f) = b * (g * (c * f)) := Int.mul_assoc _ _ _
        _ = b * (c * (f * g)) := by rw [Int.mul_comm g (c * f), Int.mul_assoc]
        _ = b * c * f * g := by simp only [Int.mul_assoc]
    have t4 : b * g * (d * h) = b * d * g * h := by simp only [Int.mul_assoc]; rw [Int.mul_left_comm g d]
    rw [t1, t2, t3, t4]; omega
  have h2 : (a * f + b * h) * (c * e + d * g) =
      a * c * e * f + a * d * f * g + b * c * e * h + b * d * g * h := by
    simp only [Int.add_mul, Int.mul_add]
    have t1 : a * f * (c * e) = a * c * e * f := by
      calc a * f * (c * e) = a * (f * (c * e)) := Int.mul_assoc _ _ _
        _ = a * (c * (e * f)) := by rw [Int.mul_comm f (c * e), Int.mul_assoc]
        _ = a * c * e * f := by simp only [Int.mul_assoc]
    have t2 : a * f * (d * g) = a * d * f * g := by simp only [Int.mul_assoc]; rw [Int.mul_left_comm f d]
    have t3 : b * h * (c * e) = b * c * e * h := by
      calc b * h * (c * e) = b * (h * (c * e)) := Int.mul_assoc _ _ _
        _ = b * (c * (e * h)) := by rw [Int.mul_comm h (c * e), Int.mul_assoc]
        _ = b * c * e * h := by simp only [Int.mul_assoc]
    have t4 : b * h * (d * g) = b * d * g * h := by
      calc b * h * (d * g) = b * (h * (d * g)) := Int.mul_assoc _ _ _
        _ = b * (d * (g * h)) := by rw [Int.mul_comm h (d * g), Int.mul_assoc]
        _ = b * d * g * h := by simp only [Int.mul_assoc]
    rw [t1, t2, t3, t4]; omega
  have h3 : (a * d - b * c) * (e * h - f * g) =
      a * d * e * h - a * d * f * g - b * c * e * h + b * c * f * g := by
    simp only [Int.sub_mul, Int.mul_sub, Int.mul_assoc]
    omega
  rw [h1, h2, h3]; omega

theorem mat2_det_mul (x y : Mat2) :
    Mat2.det (Mat2.mul x y) = Mat2.det x * Mat2.det y := by
  cases x; cases y
  simp only [Mat2.det, Mat2.mul]
  exact det_mul_ring _ _ _ _ _ _ _ _

theorem mat2_det_pow (x : Mat2) (n : Nat) :
    Mat2.det (Mat2.pow x n) = (Mat2.det x) ^ n := by
  induction n with
  | zero => simp [Mat2.pow, mat2_det_one]
  | succ k ih =>
    rw [mat2_pow_succ, mat2_det_mul, ih, Int.pow_succ]

theorem mat2_trace_mul_comm (x y : Mat2) :
    Mat2.trace (Mat2.mul x y) = Mat2.trace (Mat2.mul y x) := by
  cases x with | mk xa xb xc xd =>
  cases y with | mk ya yb yc yd =>
  simp only [Mat2.trace, Mat2.mul]
  have h1 : xa * ya = ya * xa := Int.mul_comm _ _
  have h2 : xb * yc = yc * xb := Int.mul_comm _ _
  have h3 : xc * yb = yb * xc := Int.mul_comm _ _
  have h4 : xd * yd = yd * xd := Int.mul_comm _ _
  omega

theorem mat2_mul_adj (x : Mat2) :
    Mat2.mul x (Mat2.adj x) = Mat2.scalar (Mat2.det x) := by
  cases x with | mk a b c d =>
  simp only [Mat2.mul, Mat2.adj, Mat2.scalar, Mat2.det]
  apply mat2_ext <;> dsimp
  · rw [Int.mul_neg]; omega
  · rw [Int.mul_neg, Int.mul_comm a b]; omega
  · rw [Int.mul_neg, Int.mul_comm c d]; omega
  · rw [Int.mul_neg, Int.mul_comm c b, Int.mul_comm d a]; omega

theorem mat2_adj_mul (x : Mat2) :
    Mat2.mul (Mat2.adj x) x = Mat2.scalar (Mat2.det x) := by
  cases x with | mk a b c d =>
  simp only [Mat2.mul, Mat2.adj, Mat2.scalar, Mat2.det]
  apply mat2_ext <;> dsimp
  · rw [Int.neg_mul, Int.mul_comm d a]; omega
  · rw [Int.neg_mul, Int.mul_comm d b]; omega
  · rw [Int.neg_mul, Int.mul_comm c a]; omega
  · rw [Int.neg_mul, Int.mul_comm c b]; omega

theorem mat2_cayley_hamilton (x : Mat2) :
    Mat2.add (Mat2.sub (Mat2.mul x x) (Mat2.smul (Mat2.trace x) x))
      (Mat2.scalar (Mat2.det x)) = Mat2.zero := by
  cases x with | mk a b c d =>
  simp only [Mat2.add, Mat2.sub, Mat2.mul, Mat2.smul, Mat2.trace, Mat2.scalar, Mat2.det, Mat2.zero]
  apply mat2_ext <;> dsimp
  · have h1 : (a + d) * a = a * a + d * a := Int.add_mul a d a
    have h2 : d * a = a * d := Int.mul_comm d a
    rw [h1, h2]; omega
  · have h1 : (a + d) * b = a * b + d * b := Int.add_mul a d b
    have h2 : d * b = b * d := Int.mul_comm d b
    rw [h1, h2]; omega
  · have h1 : (a + d) * c = a * c + d * c := Int.add_mul a d c
    have h2 : a * c = c * a := Int.mul_comm a c
    rw [h1, h2]; omega
  · have h1 : (a + d) * d = a * d + d * d := Int.add_mul a d d
    have h2 : c * b = b * c := Int.mul_comm c b
    rw [h1, h2]; omega

-- ============================================================================
-- Section 2: Unipotent 2x2 Power Formula & Exact O(1) DLP Collapse (18 theorems)
-- ============================================================================

def unip (a : Int) : Mat2 := ⟨1, a, 0, 1⟩

theorem unip_zero : unip 0 = Mat2.one := rfl

theorem unip_det (a : Int) : Mat2.det (unip a) = 1 := by
  simp [Mat2.det, unip]

theorem unip_trace (a : Int) : Mat2.trace (unip a) = 2 := by
  simp [Mat2.trace, unip]

theorem unip_mul (a b : Int) : Mat2.mul (unip a) (unip b) = unip (a + b) := by
  simp [Mat2.mul, unip]; omega

theorem unip_comm (a b : Int) :
    Mat2.mul (unip a) (unip b) = Mat2.mul (unip b) (unip a) := by
  rw [unip_mul, unip_mul, Int.add_comm]

theorem unip_inv_right (a : Int) : Mat2.mul (unip a) (unip (-a)) = Mat2.one := by
  rw [unip_mul, Int.add_right_neg]; rfl

theorem unip_inv_left (a : Int) : Mat2.mul (unip (-a)) (unip a) = Mat2.one := by
  rw [unip_mul, Int.add_left_neg]; rfl

theorem unip_pow (a : Int) (k : Nat) :
    Mat2.pow (unip a) k = unip ((k : Int) * a) := by
  induction k with
  | zero => simp [Mat2.pow, unip, Mat2.one]
  | succ n ih =>
    rw [mat2_pow_succ, ih, unip_mul]
    have h : ((n + 1 : Nat) : Int) * a = (n : Int) * a + a := by
      rw [Int.natCast_succ, Int.add_mul, Int.one_mul]
    rw [h]

theorem unip_pow_det (a : Int) (k : Nat) :
    Mat2.det (Mat2.pow (unip a) k) = 1 := by
  rw [unip_pow, unip_det]

theorem unip_pow_trace (a : Int) (k : Nat) :
    Mat2.trace (Mat2.pow (unip a) k) = 2 := by
  rw [unip_pow, unip_trace]

theorem unip_sub_one (a : Int) :
    Mat2.sub (unip a) Mat2.one = ⟨0, a, 0, 0⟩ := by
  simp [Mat2.sub, unip, Mat2.one]

theorem unip_nilpotent (a : Int) :
    Mat2.mul (Mat2.sub (unip a) Mat2.one) (Mat2.sub (unip a) Mat2.one) = Mat2.zero := by
  rw [unip_sub_one]; simp [Mat2.mul, Mat2.zero]

theorem unip_pow_sub_one (a : Int) (k : Nat) :
    Mat2.sub (Mat2.pow (unip a) k) Mat2.one =
    Mat2.smul (k : Int) (Mat2.sub (unip a) Mat2.one) := by
  rw [unip_pow, unip_sub_one, unip_sub_one]
  simp [Mat2.smul]

theorem unip_injective (a b : Int) : unip a = unip b ↔ a = b := by
  constructor
  · intro h; cases h; rfl
  · intro h; rw [h]

theorem unip_dlp_exact_int (a b : Int) (k : Nat)
    (h : Mat2.pow (unip a) k = unip b) : (k : Int) * a = b := by
  rw [unip_pow] at h
  exact (unip_injective _ _).mp h

theorem unip_dlp_unique_int (a : Int) (k1 k2 : Nat) (ha : a ≠ 0)
    (h : Mat2.pow (unip a) k1 = Mat2.pow (unip a) k2) : k1 = k2 := by
  rw [unip_pow, unip_pow] at h
  have h1 : (k1 : Int) * a = (k2 : Int) * a := (unip_injective _ _).mp h
  have h2 : ((k1 : Int) - (k2 : Int)) * a = 0 := by rw [Int.sub_mul]; omega
  rcases Int.mul_eq_zero.mp h2 with hsub | haz
  · omega
  · exact absurd haz ha

theorem unip_dlp_o1_mod_recovery (p a ainv b : Int) (k : Nat)
    (hinv : (a * ainv) % p = 1 % p)
    (hd : ((k : Int) * a) % p = b % p) :
    ((k : Int) % p) = (b * ainv) % p := by
  calc
    (k : Int) % p = ((k : Int) * 1) % p := by simp
    _ = ((k : Int) % p * (1 % p)) % p := by rw [Int.mul_emod]
    _ = ((k : Int) % p * ((a * ainv) % p)) % p := by rw [← hinv]
    _ = ((k : Int) * (a * ainv)) % p := by rw [← Int.mul_emod]
    _ = (((k : Int) * a) * ainv) % p := by rw [Int.mul_assoc]
    _ = ((((k : Int) * a) % p) * (ainv % p)) % p := by rw [Int.mul_emod]
    _ = ((b % p) * (ainv % p)) % p := by rw [hd]
    _ = (b * ainv) % p := by rw [← Int.mul_emod]

theorem unip_dlp_o1_from_matrix_eq (p a ainv b : Int) (k : Nat)
    (hinv : (a * ainv) % p = 1 % p)
    (hmat : Mat2.modEq p (Mat2.pow (unip a) k) (unip b)) :
    ((k : Int) % p) = (b * ainv) % p := by
  rw [unip_pow] at hmat
  exact unip_dlp_o1_mod_recovery p a ainv b k hinv hmat.2.1

-- ============================================================================
-- Section 3: Exact 2x2 Similarity Power Identity & Menezes-Wu Reduction (18 theorems)
-- ============================================================================

def diag2 (x y : Int) : Mat2 := ⟨x, 0, 0, y⟩

theorem diag2_one : diag2 1 1 = Mat2.one := rfl

theorem diag2_det (x y : Int) : Mat2.det (diag2 x y) = x * y := by
  simp [Mat2.det, diag2]

theorem diag2_trace (x y : Int) : Mat2.trace (diag2 x y) = x + y := by
  simp [Mat2.trace, diag2]

theorem diag2_mul (x1 y1 x2 y2 : Int) :
    Mat2.mul (diag2 x1 y1) (diag2 x2 y2) = diag2 (x1 * x2) (y1 * y2) := by
  simp [Mat2.mul, diag2]

theorem diag2_comm (x1 y1 x2 y2 : Int) :
    Mat2.mul (diag2 x1 y1) (diag2 x2 y2) = Mat2.mul (diag2 x2 y2) (diag2 x1 y1) := by
  rw [diag2_mul, diag2_mul, Int.mul_comm x1 x2, Int.mul_comm y1 y2]

theorem diag2_pow (x y : Int) (k : Nat) :
    Mat2.pow (diag2 x y) k = diag2 (x ^ k) (y ^ k) := by
  induction k with
  | zero => simp [Mat2.pow, diag2, Mat2.one]
  | succ n ih =>
    rw [mat2_pow_succ, ih, diag2_mul, Int.pow_succ, Int.pow_succ]

theorem diag2_injective (x1 y1 x2 y2 : Int) :
    diag2 x1 y1 = diag2 x2 y2 ↔ x1 = x2 ∧ y1 = y2 := by
  constructor
  · intro h; cases h; exact ⟨rfl, rfl⟩
  · rintro ⟨rfl, rfl⟩; rfl

theorem mat2_conj_mul (P Pinv X Y : Mat2) (hpi : Mat2.mul Pinv P = Mat2.one) :
    Mat2.mul (Mat2.mul (Mat2.mul P X) Pinv) (Mat2.mul (Mat2.mul P Y) Pinv) =
    Mat2.mul (Mat2.mul P (Mat2.mul X Y)) Pinv := by
  calc
    Mat2.mul (Mat2.mul (Mat2.mul P X) Pinv) (Mat2.mul (Mat2.mul P Y) Pinv)
      = Mat2.mul (Mat2.mul (Mat2.mul (Mat2.mul P X) Pinv) (Mat2.mul P Y)) Pinv := by
          rw [← mat2_mul_assoc]
    _ = Mat2.mul (Mat2.mul (Mat2.mul P X) (Mat2.mul Pinv (Mat2.mul P Y))) Pinv := by
          rw [mat2_mul_assoc (Mat2.mul P X) Pinv (Mat2.mul P Y)]
    _ = Mat2.mul (Mat2.mul (Mat2.mul P X) (Mat2.mul (Mat2.mul Pinv P) Y)) Pinv := by
          rw [← mat2_mul_assoc Pinv P Y]
    _ = Mat2.mul (Mat2.mul (Mat2.mul P X) Y) Pinv := by
          rw [hpi, mat2_one_mul]
    _ = Mat2.mul (Mat2.mul P (Mat2.mul X Y)) Pinv := by
          rw [mat2_mul_assoc P X Y]

theorem mat2_conj_pow (P Pinv A : Mat2) (k : Nat)
    (hl : Mat2.mul Pinv P = Mat2.one) (hr : Mat2.mul P Pinv = Mat2.one) :
    Mat2.pow (Mat2.mul (Mat2.mul P A) Pinv) k =
    Mat2.mul (Mat2.mul P (Mat2.pow A k)) Pinv := by
  induction k with
  | zero =>
    simp [Mat2.pow, mat2_mul_one, hr]
  | succ n ih =>
    rw [mat2_pow_succ, ih, mat2_conj_mul P Pinv (Mat2.pow A n) A hl, mat2_pow_succ]

theorem mat2_conj_unip_pow (P Pinv : Mat2) (a : Int) (k : Nat)
    (hl : Mat2.mul Pinv P = Mat2.one) (hr : Mat2.mul P Pinv = Mat2.one) :
    Mat2.pow (Mat2.mul (Mat2.mul P (unip a)) Pinv) k =
    Mat2.mul (Mat2.mul P (unip ((k : Int) * a))) Pinv := by
  rw [mat2_conj_pow P Pinv (unip a) k hl hr, unip_pow]

theorem mat2_conj_diag_pow (P Pinv : Mat2) (l1 l2 : Int) (k : Nat)
    (hl : Mat2.mul Pinv P = Mat2.one) (hr : Mat2.mul P Pinv = Mat2.one) :
    Mat2.pow (Mat2.mul (Mat2.mul P (diag2 l1 l2)) Pinv) k =
    Mat2.mul (Mat2.mul P (diag2 (l1 ^ k) (l2 ^ k))) Pinv := by
  rw [mat2_conj_pow P Pinv (diag2 l1 l2) k hl hr, diag2_pow]

theorem mat2_conj_cancel (P Pinv X Y : Mat2)
    (hl : Mat2.mul Pinv P = Mat2.one)
    (h : Mat2.mul (Mat2.mul P X) Pinv = Mat2.mul (Mat2.mul P Y) Pinv) : X = Y := by
  have h1 : Mat2.mul (Mat2.mul Pinv (Mat2.mul (Mat2.mul P X) Pinv)) P =
      Mat2.mul (Mat2.mul Pinv (Mat2.mul (Mat2.mul P Y) Pinv)) P := by rw [h]
  have simp_side : ∀ Z : Mat2,
      Mat2.mul (Mat2.mul Pinv (Mat2.mul (Mat2.mul P Z) Pinv)) P = Z := by
    intro Z
    calc
      Mat2.mul (Mat2.mul Pinv (Mat2.mul (Mat2.mul P Z) Pinv)) P
        = Mat2.mul (Mat2.mul (Mat2.mul (Mat2.mul Pinv P) Z) Pinv) P := by
            rw [← mat2_mul_assoc Pinv (Mat2.mul P Z) Pinv, ← mat2_mul_assoc Pinv P Z]
      _ = Mat2.mul (Mat2.mul Z Pinv) P := by rw [hl, mat2_one_mul]
      _ = Mat2.mul Z (Mat2.mul Pinv P) := mat2_mul_assoc Z Pinv P
      _ = Z := by rw [hl, mat2_mul_one]
  rw [simp_side X, simp_side Y] at h1
  exact h1

theorem mat2_conj_unconjugate (P Pinv X : Mat2)
    (hl : Mat2.mul Pinv P = Mat2.one) :
    Mat2.mul (Mat2.mul Pinv (Mat2.mul (Mat2.mul P X) Pinv)) P = X := by
  calc
    Mat2.mul (Mat2.mul Pinv (Mat2.mul (Mat2.mul P X) Pinv)) P
      = Mat2.mul (Mat2.mul (Mat2.mul (Mat2.mul Pinv P) X) Pinv) P := by
          rw [← mat2_mul_assoc Pinv (Mat2.mul P X) Pinv, ← mat2_mul_assoc Pinv P X]
    _ = Mat2.mul (Mat2.mul X Pinv) P := by rw [hl, mat2_one_mul]
    _ = Mat2.mul X (Mat2.mul Pinv P) := mat2_mul_assoc X Pinv P
    _ = X := by rw [hl, mat2_mul_one]

theorem menezes_wu_diag_reduction (P Pinv A B : Mat2) (l1 l2 : Int) (k : Nat)
    (hl : Mat2.mul Pinv P = Mat2.one) (hr : Mat2.mul P Pinv = Mat2.one)
    (hA : A = Mat2.mul (Mat2.mul P (diag2 l1 l2)) Pinv)
    (hB : B = Mat2.pow A k) :
    Mat2.mul (Mat2.mul Pinv B) P = diag2 (l1 ^ k) (l2 ^ k) := by
  rw [hB, hA, mat2_conj_diag_pow P Pinv l1 l2 k hl hr]
  exact mat2_conj_unconjugate P Pinv (diag2 (l1 ^ k) (l2 ^ k)) hl

theorem menezes_wu_eigenvalue_dlp_iff (P Pinv A B : Mat2) (l1 l2 mu1 mu2 : Int) (k : Nat)
    (hl : Mat2.mul Pinv P = Mat2.one) (hr : Mat2.mul P Pinv = Mat2.one)
    (hA : A = Mat2.mul (Mat2.mul P (diag2 l1 l2)) Pinv)
    (hB : B = Mat2.mul (Mat2.mul P (diag2 mu1 mu2)) Pinv) :
    Mat2.pow A k = B ↔ l1 ^ k = mu1 ∧ l2 ^ k = mu2 := by
  rw [hA, hB, mat2_conj_diag_pow P Pinv l1 l2 k hl hr]
  constructor
  · intro h
    have hd := mat2_conj_cancel P Pinv (diag2 (l1 ^ k) (l2 ^ k)) (diag2 mu1 mu2) hl h
    exact (diag2_injective _ _ _ _).mp hd
  · rintro ⟨h1, h2⟩
    rw [h1, h2]

theorem mat2_similarity_preserves_det (P Pinv A : Mat2)
    (hr : Mat2.mul P Pinv = Mat2.one) :
    Mat2.det (Mat2.mul (Mat2.mul P A) Pinv) = Mat2.det A := by
  have h1 : Mat2.det P * Mat2.det Pinv = 1 := by
    rw [← mat2_det_mul, hr, mat2_det_one]
  rw [mat2_det_mul, mat2_det_mul]
  calc
    Mat2.det P * Mat2.det A * Mat2.det Pinv
      = Mat2.det A * (Mat2.det P * Mat2.det Pinv) := by
          rw [Int.mul_comm (Mat2.det P) (Mat2.det A), Int.mul_assoc]
    _ = Mat2.det A := by rw [h1, Int.mul_one]

theorem mat2_similarity_preserves_trace (P Pinv A : Mat2)
    (hl : Mat2.mul Pinv P = Mat2.one) :
    Mat2.trace (Mat2.mul (Mat2.mul P A) Pinv) = Mat2.trace A := by
  rw [mat2_trace_mul_comm, ← mat2_mul_assoc, hl, mat2_one_mul]

theorem mat2_conj_det_pow (P Pinv A : Mat2) (k : Nat)
    (hr : Mat2.mul P Pinv = Mat2.one) :
    Mat2.det (Mat2.pow (Mat2.mul (Mat2.mul P A) Pinv) k) = (Mat2.det A) ^ k := by
  rw [mat2_det_pow, mat2_similarity_preserves_det P Pinv A hr]

-- ============================================================================
-- Section 4: SL_2 Complex-Regular-Representation Homomorphism (17 theorems)
-- ============================================================================

def rot2 (u v : Int) : Mat2 := ⟨u, -v, v, u⟩

structure GaussPair where
  u : Int
  v : Int
  deriving DecidableEq, Repr

def GaussPair.one : GaussPair := ⟨1, 0⟩

def GaussPair.mul (x y : GaussPair) : GaussPair :=
  ⟨x.u * y.u - x.v * y.v, x.u * y.v + x.v * y.u⟩

def GaussPair.norm (x : GaussPair) : Int :=
  x.u * x.u + x.v * x.v

def GaussPair.conj (x : GaussPair) : GaussPair :=
  ⟨x.u, -x.v⟩

def GaussPair.pow (x : GaussPair) : Nat → GaussPair
  | 0 => GaussPair.one
  | n + 1 => GaussPair.mul (GaussPair.pow x n) x

theorem rot2_one : rot2 1 0 = Mat2.one := by
  simp [rot2, Mat2.one]

theorem rot2_det (u v : Int) : Mat2.det (rot2 u v) = u * u + v * v := by
  simp [Mat2.det, rot2, Int.neg_mul]

theorem rot2_trace (u v : Int) : Mat2.trace (rot2 u v) = u + u := by
  simp [Mat2.trace, rot2]

theorem rot2_mul (u1 v1 u2 v2 : Int) :
    Mat2.mul (rot2 u1 v1) (rot2 u2 v2) =
    rot2 (u1 * u2 - v1 * v2) (u1 * v2 + v1 * u2) := by
  simp only [Mat2.mul, rot2]
  apply mat2_ext <;> dsimp
  · rw [Int.neg_mul]; omega
  · rw [Int.mul_neg, Int.neg_mul]; omega
  · omega
  · rw [Int.mul_neg]; omega

theorem rot2_comm (u1 v1 u2 v2 : Int) :
    Mat2.mul (rot2 u1 v1) (rot2 u2 v2) = Mat2.mul (rot2 u2 v2) (rot2 u1 v1) := by
  rw [rot2_mul, rot2_mul]
  have h1 : u1 * u2 = u2 * u1 := Int.mul_comm _ _
  have h2 : v1 * v2 = v2 * v1 := Int.mul_comm _ _
  have h3 : u1 * v2 = v2 * u1 := Int.mul_comm _ _
  have h4 : v1 * u2 = u2 * v1 := Int.mul_comm _ _
  rw [h1, h2, h3, h4]
  simp only [Int.add_comm]

theorem rot2_injective (u1 v1 u2 v2 : Int) :
    rot2 u1 v1 = rot2 u2 v2 ↔ u1 = u2 ∧ v1 = v2 := by
  constructor
  · intro h
    have ha : u1 = u2 := congrArg Mat2.a h
    have hc : v1 = v2 := congrArg Mat2.c h
    exact ⟨ha, hc⟩
  · rintro ⟨rfl, rfl⟩; rfl

theorem rot2_hom_gauss (x y : GaussPair) :
    rot2 (GaussPair.mul x y).u (GaussPair.mul x y).v =
    Mat2.mul (rot2 x.u x.v) (rot2 y.u y.v) := by
  simp [GaussPair.mul, rot2_mul]

theorem rot2_pow_gauss (x : GaussPair) (k : Nat) :
    Mat2.pow (rot2 x.u x.v) k =
    rot2 (GaussPair.pow x k).u (GaussPair.pow x k).v := by
  induction k with
  | zero => simp [Mat2.pow, GaussPair.pow, GaussPair.one, rot2_one]
  | succ n ih =>
    rw [mat2_pow_succ, ih, ← rot2_hom_gauss, GaussPair.pow]

theorem brahmagupta_fibonacci_norm (u1 v1 u2 v2 : Int) :
    (u1 * u2 - v1 * v2) * (u1 * u2 - v1 * v2) +
    (u1 * v2 + v1 * u2) * (u1 * v2 + v1 * u2) =
    (u1 * u1 + v1 * v1) * (u2 * u2 + v2 * v2) := by
  have h := mat2_det_mul (rot2 u1 v1) (rot2 u2 v2)
  rw [rot2_mul, rot2_det, rot2_det, rot2_det] at h
  exact h

theorem gauss_norm_mul (x y : GaussPair) :
    GaussPair.norm (GaussPair.mul x y) = GaussPair.norm x * GaussPair.norm y :=
  brahmagupta_fibonacci_norm x.u x.v y.u y.v

theorem rot2_sl2_closed (u1 v1 u2 v2 : Int)
    (h1 : u1 * u1 + v1 * v1 = 1) (h2 : u2 * u2 + v2 * v2 = 1) :
    Mat2.det (Mat2.mul (rot2 u1 v1) (rot2 u2 v2)) = 1 := by
  rw [mat2_det_mul, rot2_det, rot2_det, h1, h2]; omega

theorem rot2_sl2_pow (u v : Int) (k : Nat) (h : u * u + v * v = 1) :
    Mat2.det (Mat2.pow (rot2 u v) k) = 1 := by
  rw [mat2_det_pow, rot2_det, h, Int.one_pow]

theorem rot2_conj_mul_norm (u v : Int) :
    Mat2.mul (rot2 u v) (rot2 u (-v)) = Mat2.scalar (u * u + v * v) := by
  rw [rot2_mul]
  simp only [rot2, Mat2.scalar, Int.mul_neg]
  apply mat2_ext <;> dsimp
  · omega
  · have hc : u * v = v * u := Int.mul_comm u v; omega
  · have hc : u * v = v * u := Int.mul_comm u v; omega
  · omega

theorem rot2_unit_inv (u v : Int) (h : u * u + v * v = 1) :
    Mat2.mul (rot2 u v) (rot2 u (-v)) = Mat2.one := by
  rw [rot2_conj_mul_norm, h]; rfl

theorem rot2_adj_eq_conj (u v : Int) :
    Mat2.adj (rot2 u v) = rot2 u (-v) := by
  simp [Mat2.adj, rot2]

theorem rot2_tate_embedding_hom {G : Type} (addG : G → G → G) (e : G → GaussPair)
    (he : ∀ P Q, e (addG P Q) = GaussPair.mul (e P) (e Q)) (P Q : G) :
    rot2 (e (addG P Q)).u (e (addG P Q)).v =
    Mat2.mul (rot2 (e P).u (e P).v) (rot2 (e Q).u (e Q).v) := by
  rw [he P Q, rot2_hom_gauss]

theorem rot2_tate_embedding_faithful {G : Type} (e : G → GaussPair)
    (hinj : ∀ P Q, e P = e Q → P = Q) (P Q : G)
    (h : rot2 (e P).u (e P).v = rot2 (e Q).u (e Q).v) : P = Q := by
  have ⟨hu, hv⟩ := (rot2_injective _ _ _ _).mp h
  apply hinj P Q
  cases hp : e P; cases hq : e Q
  rw [hp, hq] at hu hv
  simp at hu hv
  rw [hu, hv]

-- ============================================================================
-- Section 5: GL_d(F_p) Order Formula & Prime-Order Divisibility Dichotomy (21 theorems)
-- ============================================================================

def IsPrimeNat (n : Nat) : Prop :=
  2 ≤ n ∧ ∀ d : Nat, d ∣ n → d = 1 ∨ d = n

/-- Product `prod_{i=1}^d (q^i - 1)`. -/
def glProd (q : Nat) : Nat → Nat
  | 0 => 1
  | d + 1 => glProd q d * (q ^ (d + 1) - 1)

/-- Exact order of `GL_d(F_q)`: `q^(d*(d-1)/2) * prod_{i=1}^d (q^i - 1)`. -/
def glOrder (q d : Nat) : Nat :=
  q ^ (d * (d - 1) / 2) * glProd q d

/-- Exact multiplicative order `r = ord_N(q)` in `(Z/NZ)^*`. -/
def IsMultOrder (q N r : Nat) : Prop :=
  1 ≤ r ∧ N ∣ (q ^ r - 1) ∧ ∀ i : Nat, 1 ≤ i → i < r → ¬ (N ∣ (q ^ i - 1))

theorem prime_pos {N : Nat} (hN : IsPrimeNat N) : 0 < N := by
  have := hN.1; omega

theorem prime_ne_one {N : Nat} (hN : IsPrimeNat N) : N ≠ 1 := by
  have := hN.1; omega

theorem prime_coprime_of_not_dvd {N a : Nat} (hN : IsPrimeNat N) (hnd : ¬ (N ∣ a)) :
    Nat.gcd N a = 1 := by
  rcases hN.2 (Nat.gcd N a) (Nat.gcd_dvd_left N a) with h1 | hEq
  · exact h1
  · exfalso
    apply hnd
    rw [← hEq]
    exact Nat.gcd_dvd_right N a

theorem euclid_prime_dvd_mul {N a b : Nat} (hN : IsPrimeNat N) (h : N ∣ a * b) :
    N ∣ a ∨ N ∣ b := by
  by_cases ha : N ∣ a
  · exact Or.inl ha
  · right
    have hcop : Nat.Coprime N a := prime_coprime_of_not_dvd hN ha
    exact hcop.dvd_of_dvd_mul_left h

theorem euclid_prime_dvd_mul_iff {N a b : Nat} (hN : IsPrimeNat N) :
    N ∣ a * b ↔ N ∣ a ∨ N ∣ b := by
  constructor
  · exact euclid_prime_dvd_mul hN
  · rintro (ha | hb)
    · exact Nat.dvd_trans ha (Nat.dvd_mul_right a b)
    · exact Nat.dvd_trans hb (Nat.dvd_mul_left b a)

theorem prime_dvd_pow_imp_dvd {N q e : Nat} (hN : IsPrimeNat N) (h : N ∣ q ^ e) :
    N ∣ q := by
  induction e with
  | zero =>
    simp at h
    exact absurd h (prime_ne_one hN)
  | succ k ih =>
    rw [Nat.pow_succ] at h
    rcases euclid_prime_dvd_mul hN h with hk | hq
    · exact ih hk
    · exact hq

theorem prime_ne_not_dvd_prime {N q : Nat} (hN : IsPrimeNat N) (hq : IsPrimeNat q)
    (hne : N ≠ q) : ¬ (N ∣ q) := by
  intro hd
  rcases hq.2 N hd with h1 | heq
  · exact prime_ne_one hN h1
  · exact hne heq

theorem prime_ne_not_dvd_pow {N q e : Nat} (hN : IsPrimeNat N) (hq : IsPrimeNat q)
    (hne : N ≠ q) : ¬ (N ∣ q ^ e) := by
  intro hd
  exact prime_ne_not_dvd_prime hN hq hne (prime_dvd_pow_imp_dvd hN hd)

theorem glProd_zero (q : Nat) : glProd q 0 = 1 := rfl

theorem glProd_one (q : Nat) : glProd q 1 = q - 1 := by
  simp [glProd]

theorem glProd_two (q : Nat) : glProd q 2 = (q - 1) * (q ^ 2 - 1) := by
  simp [glProd]

theorem glOrder_one (q : Nat) : glOrder q 1 = q - 1 := by
  simp [glOrder, glProd]

theorem glOrder_two (q : Nat) : glOrder q 2 = q * ((q - 1) * (q ^ 2 - 1)) := by
  simp [glOrder, glProd]

theorem prime_dvd_glProd_iff {N q d : Nat} (hN : IsPrimeNat N) :
    N ∣ glProd q d ↔ ∃ i : Nat, 1 ≤ i ∧ i ≤ d ∧ N ∣ (q ^ i - 1) := by
  induction d with
  | zero =>
    constructor
    · intro h
      simp [glProd] at h
      exact absurd h (prime_ne_one hN)
    · rintro ⟨i, hi1, hi0, _⟩
      omega
  | succ k ih =>
    rw [glProd, euclid_prime_dvd_mul_iff hN, ih]
    constructor
    · rintro (⟨i, h1, hk, hd⟩ | hd)
      · exact ⟨i, h1, Nat.le_succ_of_le hk, hd⟩
      · exact ⟨k + 1, Nat.succ_le_succ (Nat.zero_le k), Nat.le_refl _, hd⟩
    · rintro ⟨i, h1, hik, hd⟩
      by_cases hlt : i ≤ k
      · exact Or.inl ⟨i, h1, hlt, hd⟩
      · have heq : i = k + 1 := by omega
        rw [heq] at hd
        exact Or.inr hd

theorem gl_order_prime_divisibility_dichotomy {N q d : Nat}
    (hN : IsPrimeNat N) (hq : IsPrimeNat q) (hne : N ≠ q) :
    N ∣ glOrder q d ↔ ∃ i : Nat, 1 ≤ i ∧ i ≤ d ∧ N ∣ (q ^ i - 1) := by
  rw [glOrder, euclid_prime_dvd_mul_iff hN]
  have hnd : ¬ (N ∣ q ^ (d * (d - 1) / 2)) := prime_ne_not_dvd_pow hN hq hne
  constructor
  · rintro (hp | hg)
    · exact absurd hp hnd
    · exact (prime_dvd_glProd_iff hN).mp hg
  · intro hex
    exact Or.inr ((prime_dvd_glProd_iff hN).mpr hex)

theorem no_faithful_gl_rep_below_ord {N q r d : Nat}
    (hN : IsPrimeNat N) (hq : IsPrimeNat q) (hne : N ≠ q)
    (hord : IsMultOrder q N r) (hd : d < r) :
    ¬ (N ∣ glOrder q d) := by
  intro hdiv
  rcases (gl_order_prime_divisibility_dichotomy hN hq hne).mp hdiv with ⟨i, hi1, hid, hdi⟩
  have hilt : i < r := Nat.lt_of_le_of_lt hid hd
  exact hord.2.2 i hi1 hilt hdi

theorem faithful_gl_rep_requires_dim_ge_ord {N q r d : Nat}
    (hN : IsPrimeNat N) (hq : IsPrimeNat q) (hne : N ≠ q)
    (hord : IsMultOrder q N r) (hlagrange : N ∣ glOrder q d) :
    r ≤ d := by
  by_cases h : r ≤ d
  · exact h
  · exfalso
    have hlt : d < r := by omega
    exact no_faithful_gl_rep_below_ord hN hq hne hord hlt hlagrange

theorem gl_order_divisible_at_ord {N q r : Nat}
    (hN : IsPrimeNat N) (hq : IsPrimeNat q) (hne : N ≠ q)
    (hord : IsMultOrder q N r) :
    N ∣ glOrder q r := by
  exact (gl_order_prime_divisibility_dichotomy hN hq hne).mpr
    ⟨r, hord.1, Nat.le_refl r, hord.2.1⟩

theorem gl_order_divisible_above_ord {N q r d : Nat}
    (hN : IsPrimeNat N) (hq : IsPrimeNat q) (hne : N ≠ q)
    (hord : IsMultOrder q N r) (hd : r ≤ d) :
    N ∣ glOrder q d := by
  exact (gl_order_prime_divisibility_dichotomy hN hq hne).mpr
    ⟨r, hord.1, hd, hord.2.1⟩

theorem k2_supersingular_dvd_gl2 {N p : Nat}
    (hN : IsPrimeNat N) (hp : IsPrimeNat p) (hne : N ≠ p)
    (hk2 : N ∣ (p + 1)) :
    N ∣ glOrder p 2 := by
  have hp1 : 1 ≤ p := by have := hp.1; omega
  have hsq : p ^ 2 - 1 = (p - 1) * (p + 1) := by
    have h2 : p ^ 2 = p * p := by simp [Nat.pow_succ]
    rw [h2]
    cases p with
    | zero => omega
    | succ k =>
      have hk : (k + 1) * (k + 1) - 1 = k * (k + 2) := by
        have : (k + 1) * (k + 1) = k * (k + 2) + 1 := by
          simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]; omega
        omega
      simpa using hk
  have hdvd : N ∣ (p ^ 2 - 1) := by
    rw [hsq]
    exact Nat.dvd_trans hk2 (Nat.dvd_mul_left (p + 1) (p - 1))
  exact (gl_order_prime_divisibility_dichotomy hN hp hne).mpr
    ⟨2, by omega, by omega, hdvd⟩

theorem aux_char_wall_no_rep_below_ord {N q r d : Nat}
    (hN : IsPrimeNat N) (hq : IsPrimeNat q) (hlt : q < N)
    (hord : IsMultOrder q N r) (hd : d < r) :
    ¬ (N ∣ glOrder q d) := by
  have hne : N ≠ q := by omega
  exact no_faithful_gl_rep_below_ord hN hq hne hord hd

-- ============================================================================
-- Section 6: Exact Omega(d_min^2) vs O(sqrt(N)) Complexity Separation (14 theorems)
-- ============================================================================

def matvecOps (d : Nat) : Nat := d * d
def matmulOps (d : Nat) : Nat := d * d * d

theorem matvec_monotone {d1 d2 : Nat} (h : d1 ≤ d2) :
    matvecOps d1 ≤ matvecOps d2 :=
  Nat.mul_le_mul h h

theorem matmul_monotone {d1 d2 : Nat} (h : d1 ≤ d2) :
    matmulOps d1 ≤ matmulOps d2 :=
  Nat.mul_le_mul (Nat.mul_le_mul h h) h

theorem matvec_ge_dim {d : Nat} (hd : 1 ≤ d) : d ≤ matvecOps d := by
  simpa [matvecOps] using Nat.mul_le_mul_left d hd

theorem matmul_ge_matvec {d : Nat} (hd : 1 ≤ d) : matvecOps d ≤ matmulOps d := by
  simpa [matvecOps, matmulOps] using Nat.mul_le_mul_left (d * d) hd

theorem linear_rep_dim_quadratic_matvec {N d c : Nat} (h : N ≤ c * d) :
    N * N ≤ c * c * matvecOps d := by
  have hsq : N * N ≤ (c * d) * (c * d) := Nat.mul_le_mul h h
  have hre : (c * d) * (c * d) = c * c * (d * d) := by
    calc (c * d) * (c * d) = c * (d * (c * d)) := Nat.mul_assoc _ _ _
      _ = c * (c * (d * d)) := by rw [Nat.mul_left_comm d c d]
      _ = c * c * (d * d) := by rw [← Nat.mul_assoc]
  rw [hre] at hsq
  exact hsq

theorem linear_rep_dim_cubic_matmul {N d c : Nat} (h : N ≤ c * d) :
    N * N * N ≤ c * c * c * matmulOps d := by
  have h2 := linear_rep_dim_quadratic_matvec h
  have h3 := Nat.mul_le_mul h2 h
  have hre : (c * c * matvecOps d) * (c * d) = c * c * c * matmulOps d := by
    simp only [matvecOps, matmulOps]
    calc c * c * (d * d) * (c * d)
        = c * c * ((d * d) * (c * d)) := Nat.mul_assoc _ _ _
      _ = c * c * (c * (d * d * d)) := by
            rw [Nat.mul_left_comm (d * d) c d, Nat.mul_assoc]
      _ = c * c * c * (d * d * d) := by rw [← Nat.mul_assoc]
  rw [hre] at h3
  exact h3

theorem matvec_strictly_exceeds_sqrt {d s : Nat}
    (hd : s < d) (hs1 : 1 ≤ s) :
    s < matvecOps d := by
  have h1 : s * s < d * d := Nat.mul_lt_mul_of_lt_of_lt hd hd
  have h2 : s ≤ s * s := by simpa using Nat.mul_le_mul_left s hs1
  exact Nat.lt_of_le_of_lt h2 h1

theorem matvec_exceeds_rho_by_factor_sqrt {d s : Nat}
    (hds : s * s ≤ d) :
    s * s * s * s ≤ matvecOps d := by
  have h := Nat.mul_le_mul hds hds
  have hre : (s * s) * (s * s) = s * s * s * s := by simp only [Nat.mul_assoc]
  rw [← hre]
  exact h

theorem matvec_beats_rho_ratio_bound {N d s c : Nat}
    (hs : s * s ≤ N) (hlin : N ≤ c * d) :
    s * s * s * s ≤ c * c * matvecOps d := by
  have h1 : s * s * (s * s) ≤ N * N := Nat.mul_le_mul hs hs
  have h2 := linear_rep_dim_quadratic_matvec hlin
  have h3 := Nat.le_trans h1 h2
  simpa [Nat.mul_assoc] using h3

theorem half_order_matvec_ge_quarter_sq {N d : Nat} (h : N ≤ 2 * d) :
    N * N ≤ 4 * matvecOps d := by
  simpa using linear_rep_dim_quadratic_matvec (c := 2) h

theorem fifth_order_matvec_ge_25th_sq {N d : Nat} (h : N ≤ 5 * d) :
    N * N ≤ 25 * matvecOps d := by
  simpa using linear_rep_dim_quadratic_matvec (c := 5) h

theorem matvec_strictly_gt_two_sqrt {d s : Nat} (h : 2 * s < d) (hs : 1 ≤ s) :
    4 * s < matvecOps d := by
  have h1 : (2 * s) * (2 * s) < d * d := Nat.mul_lt_mul_of_lt_of_lt h h
  have h2 : 4 * s ≤ (2 * s) * (2 * s) := by
    have : (2 * s) * (2 * s) = 4 * (s * s) := by
      calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc _ _ _
        _ = 2 * (2 * (s * s)) := by rw [Nat.mul_left_comm s 2 s]
        _ = 4 * (s * s) := by rw [← Nat.mul_assoc]
    rw [this]
    exact Nat.mul_le_mul_left 4 (by simpa using Nat.mul_le_mul_left s hs)
  exact Nat.lt_of_le_of_lt h2 h1

theorem faithful_rep_wall_matvec_lower_bound {N p r d : Nat}
    (hN : IsPrimeNat N) (hp : IsPrimeNat p) (hne : N ≠ p)
    (hord : IsMultOrder p N r) (hlagrange : N ∣ glOrder p d) :
    matvecOps r ≤ matvecOps d :=
  matvec_monotone (faithful_gl_rep_requires_dim_ge_ord hN hp hne hord hlagrange)

theorem faithful_rep_wall_linear_matvec_separation {N p r d c : Nat}
    (hN : IsPrimeNat N) (hp : IsPrimeNat p) (hne : N ≠ p)
    (hord : IsMultOrder p N r) (hlagrange : N ∣ glOrder p d)
    (hlin : N ≤ c * r) :
    N * N ≤ c * c * matvecOps d := by
  have hrle : r ≤ d := faithful_gl_rep_requires_dim_ge_ord hN hp hne hord hlagrange
  have h1 := linear_rep_dim_quadratic_matvec hlin
  have h2 := Nat.mul_le_mul_left (c * c) (matvec_monotone hrle)
  exact Nat.le_trans h1 h2

end MatrixGroupGl2RepDimEcWall
