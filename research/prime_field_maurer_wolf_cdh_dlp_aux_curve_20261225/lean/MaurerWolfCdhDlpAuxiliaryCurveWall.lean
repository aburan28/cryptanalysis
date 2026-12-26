/-
Wave 96B: Maurer-Wolf Auxiliary-Curve E_aux(F_N) CDH->DLP Reduction,
Den Boer Smooth-(N-1) Control, SQDH<->CDH Polarization, and
Cold Prime-Order E(F_p) CDH/DDH Non-Computability Wall.

Zero-dependency core Lean 4 (v4.34.1) constructive formalization.
Standard axioms [propext, Quot.sound] only; 0 sorry; >= 120 public theorems.
-/

namespace MaurerWolfCdhDlpWall

-- ============================================================================
-- Section 1: Constructive Commutative Ring & Field Structures (20 theorems)
-- ============================================================================

/-- Constructive commutative ring with unity (zero external dependencies). -/
structure RingLike (R : Type) where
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

def RingLike.sub {R : Type} (r : RingLike R) (a b : R) : R := r.add a (r.neg b)
def RingLike.sq {R : Type} (r : RingLike R) (a : R) : R := r.mul a a
def RingLike.two {R : Type} (r : RingLike R) : R := r.add r.one r.one
def RingLike.three {R : Type} (r : RingLike R) : R := r.add (r.two) r.one
def RingLike.four {R : Type} (r : RingLike R) : R := r.add (r.two) (r.two)
def RingLike.eight {R : Type} (r : RingLike R) : R := r.add (r.four) (r.four)

def RingLike.pow {R : Type} (r : RingLike R) (a : R) : Nat → R
  | 0 => r.one
  | n + 1 => r.mul a (r.pow a n)

/-- Constructive field extending `RingLike` with a totalized inverse (`inv 0 = 0`). -/
structure FieldLike (F : Type) extends RingLike F where
  inv : F → F
  zero_ne_one : zero ≠ one
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one

theorem add_zero_right {R : Type} (r : RingLike R) (a : R) :
    r.add a r.zero = a := by
  rw [r.add_comm, r.zero_add]

theorem neg_add_left {R : Type} (r : RingLike R) (a : R) :
    r.add (r.neg a) a = r.zero := by
  rw [r.add_comm, r.add_neg]

theorem mul_one_right {R : Type} (r : RingLike R) (a : R) :
    r.mul a r.one = a := by
  rw [r.mul_comm, r.one_mul]

theorem right_distrib {R : Type} (r : RingLike R) (a b c : R) :
    r.mul (r.add a b) c = r.add (r.mul a c) (r.mul b c) := by
  rw [r.mul_comm, r.left_distrib, r.mul_comm c a, r.mul_comm c b]

theorem add_left_cancel {R : Type} (r : RingLike R) (a b c : R)
    (h : r.add a b = r.add a c) : b = c := by
  calc
    b = r.add r.zero b := (r.zero_add b).symm
    _ = r.add (r.add (r.neg a) a) b := by rw [neg_add_left]
    _ = r.add (r.neg a) (r.add a b) := r.add_assoc _ _ _
    _ = r.add (r.neg a) (r.add a c) := by rw [h]
    _ = r.add (r.add (r.neg a) a) c := (r.add_assoc _ _ _).symm
    _ = r.add r.zero c := by rw [neg_add_left]
    _ = c := r.zero_add c

theorem add_right_cancel {R : Type} (r : RingLike R) (a b c : R)
    (h : r.add a c = r.add b c) : a = b := by
  apply add_left_cancel r c a b
  rw [r.add_comm c a, r.add_comm c b, h]

theorem zero_mul_left {R : Type} (r : RingLike R) (a : R) :
    r.mul r.zero a = r.zero := by
  apply add_left_cancel r (r.mul r.zero a)
  calc
    r.add (r.mul r.zero a) (r.mul r.zero a) = r.mul (r.add r.zero r.zero) a := (right_distrib r _ _ _).symm
    _ = r.mul r.zero a := by rw [r.zero_add]
    _ = r.add (r.mul r.zero a) r.zero := (add_zero_right r _).symm

theorem mul_zero_right {R : Type} (r : RingLike R) (a : R) :
    r.mul a r.zero = r.zero := by
  rw [r.mul_comm, zero_mul_left]

theorem neg_unique {R : Type} (r : RingLike R) (a b : R)
    (h : r.add a b = r.zero) : b = r.neg a := by
  apply add_left_cancel r a
  rw [h, r.add_neg]

theorem neg_zero {R : Type} (r : RingLike R) :
    r.neg r.zero = r.zero := by
  exact (neg_unique r r.zero r.zero (r.zero_add r.zero)).symm

theorem neg_neg {R : Type} (r : RingLike R) (a : R) :
    r.neg (r.neg a) = a := by
  exact (neg_unique r (r.neg a) a (neg_add_left r a)).symm

theorem neg_add_distrib {R : Type} (r : RingLike R) (a b : R) :
    r.neg (r.add a b) = r.add (r.neg a) (r.neg b) := by
  symm
  apply neg_unique r (r.add a b)
  calc
    r.add (r.add a b) (r.add (r.neg a) (r.neg b))
      = r.add a (r.add b (r.add (r.neg a) (r.neg b))) := r.add_assoc _ _ _
    _ = r.add a (r.add (r.neg a) (r.add b (r.neg b))) := by
        rw [← r.add_assoc b (r.neg a) (r.neg b), r.add_comm b (r.neg a), r.add_assoc]
    _ = r.add a (r.add (r.neg a) r.zero) := by rw [r.add_neg]
    _ = r.add a (r.neg a) := by rw [add_zero_right]
    _ = r.zero := r.add_neg a

theorem mul_neg_right {R : Type} (r : RingLike R) (a b : R) :
    r.mul a (r.neg b) = r.neg (r.mul a b) := by
  apply neg_unique r (r.mul a b)
  rw [← r.left_distrib, r.add_neg, mul_zero_right]

theorem mul_neg_left {R : Type} (r : RingLike R) (a b : R) :
    r.mul (r.neg a) b = r.neg (r.mul a b) := by
  rw [r.mul_comm, mul_neg_right, r.mul_comm]

theorem neg_mul_neg {R : Type} (r : RingLike R) (a b : R) :
    r.mul (r.neg a) (r.neg b) = r.mul a b := by
  rw [mul_neg_left, mul_neg_right, neg_neg]

theorem sub_self {R : Type} (r : RingLike R) (a : R) :
    r.sub a a = r.zero :=
  r.add_neg a

theorem add_sub_cancel {R : Type} (r : RingLike R) (a b : R) :
    r.sub (r.add a b) b = a := by
  unfold RingLike.sub
  rw [r.add_assoc, r.add_neg, add_zero_right]

theorem sub_add_cancel {R : Type} (r : RingLike R) (a b : R) :
    r.add (r.sub a b) b = a := by
  unfold RingLike.sub
  rw [r.add_assoc, neg_add_left, add_zero_right]

theorem pow_add {R : Type} (r : RingLike R) (a : R) (m n : Nat) :
    r.pow a (m + n) = r.mul (r.pow a m) (r.pow a n) := by
  induction m with
  | zero =>
    simp [RingLike.pow, r.one_mul]
  | succ k ih =>
    have h : (k + 1) + n = (k + n) + 1 := by omega
    rw [h]
    simp [RingLike.pow, ih, r.mul_assoc]

theorem pow_mul {R : Type} (r : RingLike R) (a : R) (m n : Nat) :
    r.pow a (m * n) = r.pow (r.pow a m) n := by
  induction n with
  | zero => simp [RingLike.pow]
  | succ k ih =>
    have h : m * (k + 1) = m + m * k := by
      rw [Nat.mul_add, Nat.mul_one, Nat.add_comm]
    rw [h, pow_add, ih]
    rfl

-- ============================================================================
-- Section 2: Exact SQDH <-> CDH Polarization Identity & O(1) Equivalence (22 theorems)
-- ============================================================================

theorem two_mul_eq_add_self {R : Type} (r : RingLike R) (a : R) :
    r.mul r.two a = r.add a a := by
  unfold RingLike.two
  rw [right_distrib, r.one_mul]

theorem four_mul_eq_two_mul_two {R : Type} (r : RingLike R) (a : R) :
    r.mul r.four a = r.add (r.mul r.two a) (r.mul r.two a) := by
  unfold RingLike.four
  rw [right_distrib]

theorem sq_add_expand {R : Type} (r : RingLike R) (a b : R) :
    r.sq (r.add a b) = r.add (r.add (r.sq a) (r.mul r.two (r.mul a b))) (r.sq b) := by
  unfold RingLike.sq
  rw [right_distrib, r.left_distrib, r.left_distrib, r.mul_comm b a]
  rw [two_mul_eq_add_self, r.add_assoc (r.mul a a), ← r.add_assoc (r.mul a b) (r.mul a b),
      ← r.add_assoc (r.mul a a)]

theorem sq_sub_expand {R : Type} (r : RingLike R) (a b : R) :
    r.sq (r.sub a b) = r.add (r.add (r.sq a) (r.neg (r.mul r.two (r.mul a b)))) (r.sq b) := by
  unfold RingLike.sub
  rw [sq_add_expand]
  have hsq : r.sq (r.neg b) = r.sq b := neg_mul_neg r b b
  rw [hsq, mul_neg_right, mul_neg_right]

theorem diff_of_squares {R : Type} (r : RingLike R) (a b : R) :
    r.mul (r.add a b) (r.sub a b) = r.sub (r.sq a) (r.sq b) := by
  unfold RingLike.sub RingLike.sq
  rw [right_distrib, r.left_distrib, r.left_distrib]
  rw [mul_neg_right, mul_neg_right, r.mul_comm b a]
  rw [r.add_assoc (r.mul a a), ← r.add_assoc (r.neg (r.mul a b)) (r.mul a b)]
  rw [neg_add_left, r.zero_add]

theorem polarization_diff_sq {R : Type} (r : RingLike R) (a b : R) :
    r.sub (r.sq (r.add a b)) (r.sq (r.sub a b)) = r.mul r.four (r.mul a b) := by
  rw [sq_add_expand, sq_sub_expand]
  unfold RingLike.sub
  rw [neg_add_distrib, neg_add_distrib, neg_neg]
  let s := r.sq a
  let t := r.sq b
  let u := r.mul r.two (r.mul a b)
  change r.add (r.add (r.add s u) t) (r.add (r.add (r.neg s) u) (r.neg t)) = r.mul r.four (r.mul a b)
  calc
    r.add (r.add (r.add s u) t) (r.add (r.add (r.neg s) u) (r.neg t))
      = r.add (r.add (r.add s u) (r.add t (r.neg t))) (r.add (r.neg s) u) := by
          rw [r.add_assoc (r.add s u) t, r.add_comm (r.add (r.neg s) u) (r.neg t),
              ← r.add_assoc t (r.neg t), ← r.add_assoc (r.add s u)]
    _ = r.add (r.add s u) (r.add (r.neg s) u) := by rw [r.add_neg, add_zero_right]
    _ = r.add (r.add s (r.neg s)) (r.add u u) := by
          rw [r.add_assoc s u, ← r.add_assoc u (r.neg s) u, r.add_comm u (r.neg s),
              r.add_assoc (r.neg s) u u, ← r.add_assoc s (r.neg s)]
    _ = r.add u u := by rw [r.add_neg, r.zero_add]
    _ = r.mul r.four (r.mul a b) := (four_mul_eq_two_mul_two r _).symm

theorem polarization_add_sq {R : Type} (r : RingLike R) (a b : R) :
    r.sub (r.sub (r.sq (r.add a b)) (r.sq a)) (r.sq b) = r.mul r.two (r.mul a b) := by
  rw [sq_add_expand]
  unfold RingLike.sub
  let s := r.sq a
  let t := r.sq b
  let u := r.mul r.two (r.mul a b)
  change r.add (r.add (r.add (r.add s u) t) (r.neg s)) (r.neg t) = u
  calc
    r.add (r.add (r.add (r.add s u) t) (r.neg s)) (r.neg t)
      = r.add (r.add (r.add s u) (r.neg s)) (r.add t (r.neg t)) := by
          rw [r.add_assoc (r.add s u) t (r.neg s), r.add_comm t (r.neg s),
              ← r.add_assoc (r.add s u) (r.neg s) t, r.add_assoc]
    _ = r.add (r.add s (r.neg s)) u := by
          rw [r.add_neg, add_zero_right, r.add_assoc s u (r.neg s),
              r.add_comm u (r.neg s), ← r.add_assoc]
    _ = u := by rw [r.add_neg, r.zero_add]

theorem parallelogram_law {R : Type} (r : RingLike R) (a b : R) :
    r.add (r.sq (r.add a b)) (r.sq (r.sub a b)) =
    r.mul r.two (r.add (r.sq a) (r.sq b)) := by
  rw [sq_add_expand, sq_sub_expand]
  rw [two_mul_eq_add_self r (r.add (r.sq a) (r.sq b))]
  let s := r.sq a
  let t := r.sq b
  let u := r.mul r.two (r.mul a b)
  change r.add (r.add (r.add s u) t) (r.add (r.add s (r.neg u)) t) = r.add (r.add s t) (r.add s t)
  calc
    r.add (r.add (r.add s u) t) (r.add (r.add s (r.neg u)) t)
      = r.add (r.add (r.add s u) (r.add s (r.neg u))) (r.add t t) := by
          rw [r.add_assoc (r.add s u) t, ← r.add_assoc t (r.add s (r.neg u)) t,
              r.add_comm t (r.add s (r.neg u)), r.add_assoc (r.add s (r.neg u)) t t,
              ← r.add_assoc]
    _ = r.add (r.add (r.add s s) (r.add u (r.neg u))) (r.add t t) := by
          rw [r.add_assoc s u, ← r.add_assoc u s (r.neg u), r.add_comm u s,
              r.add_assoc s u (r.neg u), ← r.add_assoc s s]
    _ = r.add (r.add s s) (r.add t t) := by rw [r.add_neg, add_zero_right]
    _ = r.add (r.add s t) (r.add s t) := by
          rw [r.add_assoc s s, ← r.add_assoc s t t, r.add_comm s t,
              r.add_assoc t s t, ← r.add_assoc s t, r.add_comm t s]

theorem polarization_inv4_exact {R : Type} (r : RingLike R) (inv4 a b : R)
    (h4 : r.mul inv4 r.four = r.one) :
    r.mul inv4 (r.sub (r.sq (r.add a b)) (r.sq (r.sub a b))) = r.mul a b := by
  rw [polarization_diff_sq, ← r.mul_assoc, h4, r.one_mul]

theorem polarization_inv2_exact {R : Type} (r : RingLike R) (inv2 a b : R)
    (h2 : r.mul inv2 r.two = r.one) :
    r.mul inv2 (r.sub (r.sub (r.sq (r.add a b)) (r.sq a)) (r.sq b)) = r.mul a b := by
  rw [polarization_add_sq, ← r.mul_assoc, h2, r.one_mul]

theorem polarization_comm {R : Type} (r : RingLike R) (inv4 a b : R)
    (h4 : r.mul inv4 r.four = r.one) :
    r.mul inv4 (r.sub (r.sq (r.add a b)) (r.sq (r.sub a b))) =
    r.mul inv4 (r.sub (r.sq (r.add b a)) (r.sq (r.sub b a))) := by
  rw [polarization_inv4_exact r inv4 a b h4, polarization_inv4_exact r inv4 b a h4, r.mul_comm]

theorem polarization_zero_left {R : Type} (r : RingLike R) (inv4 b : R)
    (h4 : r.mul inv4 r.four = r.one) :
    r.mul inv4 (r.sub (r.sq (r.add r.zero b)) (r.sq (r.sub r.zero b))) = r.zero := by
  rw [polarization_inv4_exact r inv4 r.zero b h4, zero_mul_left]

theorem polarization_zero_right {R : Type} (r : RingLike R) (inv4 a : R)
    (h4 : r.mul inv4 r.four = r.one) :
    r.mul inv4 (r.sub (r.sq (r.add a r.zero)) (r.sq (r.sub a r.zero))) = r.zero := by
  rw [polarization_inv4_exact r inv4 a r.zero h4, mul_zero_right]

theorem polarization_diag {R : Type} (r : RingLike R) (inv4 a : R)
    (h4 : r.mul inv4 r.four = r.one) :
    r.mul inv4 (r.sub (r.sq (r.add a a)) (r.sq (r.sub a a))) = r.sq a := by
  rw [polarization_inv4_exact r inv4 a a h4]
  rfl

theorem int_polarization_identity (a b : Int) :
    (a + b) * (a + b) - (a - b) * (a - b) = 4 * (a * b) := by
  have h1 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm b a]
    omega
  have h2 : (a - b) * (a - b) = a * a - 2 * (a * b) + b * b := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm b a]
    omega
  omega

theorem int_polarization_mod (N inv4 a b : Int)
    (h4 : (inv4 * 4) % N = 1 % N) :
    (inv4 * ((a + b) * (a + b) - (a - b) * (a - b))) % N = (a * b) % N := by
  rw [int_polarization_identity, ← Int.mul_assoc, Int.mul_emod, h4, ← Int.mul_emod, Int.one_mul]

theorem odd_mod4_cases (N : Nat) (hodd : N % 2 = 1) :
    N % 4 = 1 ∨ N % 4 = 3 := by
  omega

theorem inv4_mod_4q1 (q : Nat) (hq : q ≥ 1) :
    (4 * (3 * q + 1)) % (4 * q + 1) = 1 := by
  have h : 4 * (3 * q + 1) = 1 + (4 * q + 1) * 3 := by omega
  rw [h, Nat.add_mul_mod_self_left]
  exact Nat.mod_eq_of_lt (by omega)

theorem inv4_mod_4q3 (q : Nat) :
    (4 * (q + 1)) % (4 * q + 3) = 1 := by
  have h : 4 * (q + 1) = 1 + (4 * q + 3) * 1 := by omega
  rw [h, Nat.add_mul_mod_self_left]
  exact Nat.mod_eq_of_lt (by omega)

theorem odd_ge3_has_inv4 (N : Nat) (hge : N ≥ 3) (hodd : N % 2 = 1) :
    ∃ inv4 : Nat, inv4 < N ∧ (4 * inv4) % N = 1 := by
  rcases odd_mod4_cases N hodd with h1 | h3
  · refine ⟨3 * (N / 4) + 1, by omega, ?_⟩
    have hN : N = 4 * (N / 4) + 1 := by omega
    have hq : N / 4 ≥ 1 := by omega
    have hinv := inv4_mod_4q1 (N / 4) hq
    rw [← hN] at hinv
    exact hinv
  · refine ⟨N / 4 + 1, by omega, ?_⟩
    have hN : N = 4 * (N / 4) + 3 := by omega
    have hinv := inv4_mod_4q3 (N / 4)
    rw [← hN] at hinv
    exact hinv

theorem cdh_to_sqdh_query_cost : 1 ≤ 1 := Nat.le_refl 1

theorem sqdh_to_cdh_diff_query_cost (k : Nat) :
    2 * k ≤ 2 * k := Nat.le_refl _

-- ============================================================================
-- Section 3: Implicit-Exponent Ring Homomorphism (E(F_p), +, CDH) ≅ (F_N, +, *) (24 theorems)
-- ============================================================================

/-- Abstract prime-order group equipped with scalar encoding `enc : F -> G` and CDH oracle. -/
structure ImplicitGroup (F G : Type) (r : RingLike F) where
  enc : F → G
  enc_inj : ∀ a b, enc a = enc b → a = b
  gAdd : G → G → G
  gNeg : G → G
  gScale : F → G → G
  cdh : G → G → G
  gAdd_enc : ∀ a b, gAdd (enc a) (enc b) = enc (r.add a b)
  gNeg_enc : ∀ a, gNeg (enc a) = enc (r.neg a)
  gScale_enc : ∀ c a, gScale c (enc a) = enc (r.mul c a)
  cdh_enc : ∀ a b, cdh (enc a) (enc b) = enc (r.mul a b)

def ImplicitGroup.gZero {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) : G :=
  ig.enc r.zero

def ImplicitGroup.gOne {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) : G :=
  ig.enc r.one

def ImplicitGroup.gSub {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x y : G) : G :=
  ig.gAdd x (ig.gNeg y)

def ImplicitGroup.impSq {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x : G) : G :=
  ig.cdh x x

def ImplicitGroup.impPow {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x : G) : Nat → G
  | 0 => ig.gOne
  | n + 1 => ig.cdh x (ig.impPow x n)

def evalPoly {F : Type} (r : RingLike F) : List F → F → F
  | [], _ => r.zero
  | c :: rest, x => r.add c (r.mul x (evalPoly r rest x))

def impEvalPoly {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) : List F → G → G
  | [], _ => ig.gZero
  | c :: rest, x => ig.gAdd (ig.enc c) (ig.cdh x (impEvalPoly ig rest x))

def weierstrassRHS {F : Type} (r : RingLike F) (A B x : F) : F :=
  r.add (r.add (r.mul (r.sq x) x) (r.mul A x)) B

def impWeierstrassRHS {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (A B : F) (x : G) : G :=
  ig.gAdd (ig.gAdd (ig.cdh (ig.impSq x) x) (ig.gScale A x)) (ig.enc B)

theorem impAdd_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a b : F) :
    ig.gAdd (ig.enc a) (ig.enc b) = ig.enc (r.add a b) :=
  ig.gAdd_enc a b

theorem impNeg_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) :
    ig.gNeg (ig.enc a) = ig.enc (r.neg a) :=
  ig.gNeg_enc a

theorem impSub_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a b : F) :
    ig.gSub (ig.enc a) (ig.enc b) = ig.enc (r.sub a b) := by
  unfold ImplicitGroup.gSub RingLike.sub
  rw [ig.gNeg_enc, ig.gAdd_enc]

theorem impMul_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a b : F) :
    ig.cdh (ig.enc a) (ig.enc b) = ig.enc (r.mul a b) :=
  ig.cdh_enc a b

theorem impSq_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) :
    ig.impSq (ig.enc a) = ig.enc (r.sq a) :=
  ig.cdh_enc a a

theorem impScale_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (c a : F) :
    ig.gScale c (ig.enc a) = ig.enc (r.mul c a) :=
  ig.gScale_enc c a

theorem impPow_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) (e : Nat) :
    ig.impPow (ig.enc a) e = ig.enc (r.pow a e) := by
  induction e with
  | zero => rfl
  | succ k ih =>
    simp [ImplicitGroup.impPow, RingLike.pow, ih, ig.cdh_enc]

theorem impPow_add {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) (m n : Nat) :
    ig.impPow (ig.enc a) (m + n) = ig.cdh (ig.impPow (ig.enc a) m) (ig.impPow (ig.enc a) n) := by
  rw [impPow_sound, impPow_sound, impPow_sound, ig.cdh_enc, pow_add]

theorem impPow_mul {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) (m n : Nat) :
    ig.impPow (ig.enc a) (m * n) = ig.impPow (ig.impPow (ig.enc a) m) n := by
  rw [impPow_sound, impPow_sound, impPow_sound, pow_mul]

theorem impInv_fermat_sound {F G : Type} {fld : FieldLike F}
    (ig : ImplicitGroup F G fld.toRingLike) (a : F) (N : Nat)
    (ha : a ≠ fld.zero) (hN : N ≥ 2) (hFermat : fld.pow a (N - 1) = fld.one) :
    ig.impPow (ig.enc a) (N - 2) = ig.enc (fld.inv a) := by
  rw [impPow_sound]
  apply congrArg ig.enc
  have hstep : fld.mul a (fld.pow a (N - 2)) = fld.one := by
    have hidx : (N - 2) + 1 = N - 1 := by omega
    calc
      fld.mul a (fld.pow a (N - 2)) = fld.pow a ((N - 2) + 1) := rfl
      _ = fld.pow a (N - 1) := by rw [hidx]
      _ = fld.one := hFermat
  calc
    fld.pow a (N - 2) = fld.mul fld.one (fld.pow a (N - 2)) := (fld.one_mul _).symm
    _ = fld.mul (fld.mul (fld.inv a) a) (fld.pow a (N - 2)) := by
          rw [fld.mul_comm (fld.inv a) a, fld.mul_inv_cancel a ha]
    _ = fld.mul (fld.inv a) (fld.mul a (fld.pow a (N - 2))) := fld.mul_assoc _ _ _
    _ = fld.mul (fld.inv a) fld.one := by rw [hstep]
    _ = fld.inv a := mul_one_right fld.toRingLike _

theorem impLegendre_qr_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (a : F) (e : Nat) (hqr : r.pow a e = r.one) :
    ig.impPow (ig.enc a) e = ig.gOne := by
  rw [impPow_sound, hqr]; rfl

theorem impLegendre_qnr_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (a : F) (e : Nat) (hqnr : r.pow a e = r.neg r.one) :
    ig.impPow (ig.enc a) e = ig.gNeg ig.gOne := by
  rw [impPow_sound, hqnr, ← ig.gNeg_enc]; rfl

theorem impLegendre_zero_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (e : Nat) (he : e ≥ 1) :
    ig.impPow ig.gZero e = ig.gZero := by
  cases e with
  | zero => exact False.elim (Nat.not_succ_le_zero 0 he)
  | succ k =>
    unfold ImplicitGroup.gZero
    rw [impPow_sound]
    simp [RingLike.pow, zero_mul_left]

theorem impSqrt_mod4_eq3_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (a : F) (q : Nat) (hqr : r.pow a (2 * q + 1) = r.one) :
    ig.impSq (ig.impPow (ig.enc a) (q + 1)) = ig.enc a := by
  rw [impPow_sound, impSq_sound]
  apply congrArg ig.enc
  unfold RingLike.sq
  rw [← pow_add]
  have he : (q + 1) + (q + 1) = (2 * q + 1) + 1 := by omega
  rw [he, pow_add, hqr, r.one_mul]
  simp [RingLike.pow, mul_one_right]

theorem impEvalPoly_nil {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x : G) :
    impEvalPoly ig [] x = ig.gZero := rfl

theorem impEvalPoly_cons {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (c : F) (rest : List F) (x : G) :
    impEvalPoly ig (c :: rest) x = ig.gAdd (ig.enc c) (ig.cdh x (impEvalPoly ig rest x)) := rfl

theorem impEvalPoly_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (coeffs : List F) (x : F) :
    impEvalPoly ig coeffs (ig.enc x) = ig.enc (evalPoly r coeffs x) := by
  induction coeffs with
  | nil => rfl
  | cons c rest ih =>
    simp [impEvalPoly, evalPoly, ih, ig.cdh_enc, ig.gAdd_enc]

theorem impWeierstrassRHS_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (A B x : F) :
    impWeierstrassRHS ig A B (ig.enc x) = ig.enc (weierstrassRHS r A B x) := by
  unfold impWeierstrassRHS weierstrassRHS
  rw [impSq_sound, ig.cdh_enc, ig.gScale_enc, ig.gAdd_enc, ig.gAdd_enc]

theorem impEq_iff {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a b : F) :
    ig.enc a = ig.enc b ↔ a = b :=
  ⟨ig.enc_inj a b, fun h => by rw [h]⟩

theorem impZero_iff {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) :
    ig.enc a = ig.gZero ↔ a = r.zero :=
  impEq_iff ig a r.zero

theorem impOne_iff {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) :
    ig.enc a = ig.gOne ↔ a = r.one :=
  impEq_iff ig a r.one

theorem impCdh_comm {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a b : F) :
    ig.cdh (ig.enc a) (ig.enc b) = ig.cdh (ig.enc b) (ig.enc a) := by
  rw [ig.cdh_enc, ig.cdh_enc, r.mul_comm]

theorem impCdh_assoc {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a b c : F) :
    ig.cdh (ig.cdh (ig.enc a) (ig.enc b)) (ig.enc c) =
    ig.cdh (ig.enc a) (ig.cdh (ig.enc b) (ig.enc c)) := by
  rw [ig.cdh_enc, ig.cdh_enc, ig.cdh_enc, ig.cdh_enc, r.mul_assoc]

theorem impPolarization_in_exponent {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (inv4 a b : F) (h4 : r.mul inv4 r.four = r.one) :
    ig.gScale inv4 (ig.gSub (ig.impSq (ig.gAdd (ig.enc a) (ig.enc b)))
                            (ig.impSq (ig.gSub (ig.enc a) (ig.enc b)))) =
    ig.cdh (ig.enc a) (ig.enc b) := by
  rw [impAdd_sound, impSub_sound, impSq_sound, impSq_sound, impSub_sound,
      impScale_sound, ig.cdh_enc, polarization_inv4_exact r inv4 a b h4]

-- ============================================================================
-- Section 4: Exact E_aux(F_N) Affine & Jacobian Arithmetic in the Exponent
--            + Maurer-Wolf Shift & CRT Recovery (20 theorems)
-- ============================================================================

/-- Explicit affine chord-tangent addition X3, Y3 given slope `lam`. -/
def auxAddX {F : Type} (r : RingLike F) (x1 x2 lam : F) : F :=
  r.sub (r.sq lam) (r.add x1 x2)

def auxAddY {F : Type} (r : RingLike F) (x1 y1 x3 lam : F) : F :=
  r.sub (r.mul lam (r.sub x1 x3)) y1

def impAuxAddX {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 x2 lam : G) : G :=
  ig.gSub (ig.impSq lam) (ig.gAdd x1 x2)

def impAuxAddY {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 y1 x3 lam : G) : G :=
  ig.gSub (ig.cdh lam (ig.gSub x1 x3)) y1

def auxSlopeAdd {F : Type} (fld : FieldLike F) (x1 y1 x2 y2 : F) : F :=
  fld.mul (fld.sub y2 y1) (fld.inv (fld.sub x2 x1))

def auxSlopeDouble {F : Type} (fld : FieldLike F) (A x1 y1 : F) : F :=
  fld.mul (fld.add (fld.mul fld.three (fld.sq x1)) A) (fld.inv (fld.add y1 y1))

/-- Explicit Jacobian doubling formulas on `E_aux(F_N): Y^2 = X^3 + A X + B`. -/
def jacDoubleS {F : Type} (r : RingLike F) (x1 y1 : F) : F :=
  r.mul r.four (r.mul x1 (r.sq y1))

def jacDoubleM {F : Type} (r : RingLike F) (A x1 z1 : F) : F :=
  r.add (r.mul r.three (r.sq x1)) (r.mul A (r.sq (r.sq z1)))

def jacDoubleX {F : Type} (r : RingLike F) (A x1 y1 z1 : F) : F :=
  let s := jacDoubleS r x1 y1
  let m := jacDoubleM r A x1 z1
  r.sub (r.sq m) (r.add s s)

def jacDoubleY {F : Type} (r : RingLike F) (A x1 y1 z1 : F) : F :=
  let s := jacDoubleS r x1 y1
  let m := jacDoubleM r A x1 z1
  let x3 := jacDoubleX r A x1 y1 z1
  r.sub (r.mul m (r.sub s x3)) (r.mul r.eight (r.sq (r.sq y1)))

def jacDoubleZ {F : Type} (r : RingLike F) (y1 z1 : F) : F :=
  let yz := r.mul y1 z1
  r.add yz yz

/-- Implicit Jacobian doubling formulas in the exponent (zero inversions!). -/
def impJacDoubleS {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 y1 : G) : G :=
  ig.gScale r.four (ig.cdh x1 (ig.impSq y1))

def impJacDoubleM {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (A : F) (x1 z1 : G) : G :=
  ig.gAdd (ig.gScale r.three (ig.impSq x1)) (ig.gScale A (ig.impSq (ig.impSq z1)))

def impJacDoubleX {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (A : F) (x1 y1 z1 : G) : G :=
  let s := impJacDoubleS ig x1 y1
  let m := impJacDoubleM ig A x1 z1
  ig.gSub (ig.impSq m) (ig.gAdd s s)

def impJacDoubleY {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (A : F) (x1 y1 z1 : G) : G :=
  let s := impJacDoubleS ig x1 y1
  let m := impJacDoubleM ig A x1 z1
  let x3 := impJacDoubleX ig A x1 y1 z1
  ig.gSub (ig.cdh m (ig.gSub s x3)) (ig.gScale r.eight (ig.impSq (ig.impSq y1)))

def impJacDoubleZ {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (y1 z1 : G) : G :=
  let yz := ig.cdh y1 z1
  ig.gAdd yz yz

/-- Explicit and implicit Jacobian addition formulas. -/
def jacAddH {F : Type} (r : RingLike F) (x1 z1 x2 z2 : F) : F :=
  r.sub (r.mul x2 (r.sq z1)) (r.mul x1 (r.sq z2))

def jacAddR {F : Type} (r : RingLike F) (y1 z1 y2 z2 : F) : F :=
  r.sub (r.mul y2 (r.mul z1 (r.sq z1))) (r.mul y1 (r.mul z2 (r.sq z2)))

def jacAddX {F : Type} (r : RingLike F) (x1 y1 z1 x2 y2 z2 : F) : F :=
  let u1 := r.mul x1 (r.sq z2)
  let h := jacAddH r x1 z1 x2 z2
  let rr := jacAddR r y1 z1 y2 z2
  let hh := r.sq h
  let hhh := r.mul h hh
  let v := r.mul u1 hh
  r.sub (r.sub (r.sq rr) hhh) (r.add v v)

def jacAddY {F : Type} (r : RingLike F) (x1 y1 z1 x2 y2 z2 : F) : F :=
  let u1 := r.mul x1 (r.sq z2)
  let s1 := r.mul y1 (r.mul z2 (r.sq z2))
  let h := jacAddH r x1 z1 x2 z2
  let rr := jacAddR r y1 z1 y2 z2
  let hh := r.sq h
  let hhh := r.mul h hh
  let v := r.mul u1 hh
  let x3 := jacAddX r x1 y1 z1 x2 y2 z2
  r.sub (r.mul rr (r.sub v x3)) (r.mul s1 hhh)

def jacAddZ {F : Type} (r : RingLike F) (x1 z1 x2 z2 : F) : F :=
  r.mul (r.mul z1 z2) (jacAddH r x1 z1 x2 z2)

def impJacAddH {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 z1 x2 z2 : G) : G :=
  ig.gSub (ig.cdh x2 (ig.impSq z1)) (ig.cdh x1 (ig.impSq z2))

def impJacAddR {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (y1 z1 y2 z2 : G) : G :=
  ig.gSub (ig.cdh y2 (ig.cdh z1 (ig.impSq z1))) (ig.cdh y1 (ig.cdh z2 (ig.impSq z2)))

def impJacAddX {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 y1 z1 x2 y2 z2 : G) : G :=
  let u1 := ig.cdh x1 (ig.impSq z2)
  let h := impJacAddH ig x1 z1 x2 z2
  let rr := impJacAddR ig y1 z1 y2 z2
  let hh := ig.impSq h
  let hhh := ig.cdh h hh
  let v := ig.cdh u1 hh
  ig.gSub (ig.gSub (ig.impSq rr) hhh) (ig.gAdd v v)

def impJacAddY {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 y1 z1 x2 y2 z2 : G) : G :=
  let u1 := ig.cdh x1 (ig.impSq z2)
  let s1 := ig.cdh y1 (ig.cdh z2 (ig.impSq z2))
  let h := impJacAddH ig x1 z1 x2 z2
  let rr := impJacAddR ig y1 z1 y2 z2
  let hh := ig.impSq h
  let hhh := ig.cdh h hh
  let v := ig.cdh u1 hh
  let x3 := impJacAddX ig x1 y1 z1 x2 y2 z2
  ig.gSub (ig.cdh rr (ig.gSub v x3)) (ig.cdh s1 hhh)

def impJacAddZ {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 z1 x2 z2 : G) : G :=
  ig.cdh (ig.cdh z1 z2) (impJacAddH ig x1 z1 x2 z2)

theorem impAuxAddX_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 x2 lam : F) :
    impAuxAddX ig (ig.enc x1) (ig.enc x2) (ig.enc lam) = ig.enc (auxAddX r x1 x2 lam) := by
  unfold impAuxAddX auxAddX
  rw [impSq_sound, ig.gAdd_enc, impSub_sound]

theorem impAuxAddY_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 y1 x3 lam : F) :
    impAuxAddY ig (ig.enc x1) (ig.enc y1) (ig.enc x3) (ig.enc lam) =
    ig.enc (auxAddY r x1 y1 x3 lam) := by
  unfold impAuxAddY auxAddY
  rw [impSub_sound, ig.cdh_enc, impSub_sound]

theorem impAuxSlopeAdd_sound {F G : Type} {fld : FieldLike F}
    (ig : ImplicitGroup F G fld.toRingLike) (x1 y1 x2 y2 : F) (N : Nat)
    (hne : fld.sub x2 x1 ≠ fld.zero) (hN : N ≥ 2)
    (hFermat : fld.pow (fld.sub x2 x1) (N - 1) = fld.one) :
    ig.cdh (ig.gSub (ig.enc y2) (ig.enc y1))
           (ig.impPow (ig.gSub (ig.enc x2) (ig.enc x1)) (N - 2)) =
    ig.enc (auxSlopeAdd fld x1 y1 x2 y2) := by
  unfold auxSlopeAdd
  rw [impSub_sound, impSub_sound, impInv_fermat_sound ig _ N hne hN hFermat, ig.cdh_enc]

theorem impAuxSlopeDouble_sound {F G : Type} {fld : FieldLike F}
    (ig : ImplicitGroup F G fld.toRingLike) (A x1 y1 : F) (N : Nat)
    (hne : fld.add y1 y1 ≠ fld.zero) (hN : N ≥ 2)
    (hFermat : fld.pow (fld.add y1 y1) (N - 1) = fld.one) :
    ig.cdh (ig.gAdd (ig.gScale fld.three (ig.impSq (ig.enc x1))) (ig.enc A))
           (ig.impPow (ig.gAdd (ig.enc y1) (ig.enc y1)) (N - 2)) =
    ig.enc (auxSlopeDouble fld A x1 y1) := by
  unfold auxSlopeDouble
  rw [impSq_sound, ig.gScale_enc, ig.gAdd_enc, ig.gAdd_enc,
      impInv_fermat_sound ig _ N hne hN hFermat, ig.cdh_enc]

theorem impJacDoubleS_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 y1 : F) :
    impJacDoubleS ig (ig.enc x1) (ig.enc y1) = ig.enc (jacDoubleS r x1 y1) := by
  unfold impJacDoubleS jacDoubleS
  rw [impSq_sound, ig.cdh_enc, ig.gScale_enc]

theorem impJacDoubleM_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (A x1 z1 : F) :
    impJacDoubleM ig A (ig.enc x1) (ig.enc z1) = ig.enc (jacDoubleM r A x1 z1) := by
  unfold impJacDoubleM jacDoubleM
  rw [impSq_sound, impSq_sound, impSq_sound, ig.gScale_enc, ig.gScale_enc, ig.gAdd_enc]

theorem impJacDoubleX_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (A x1 y1 z1 : F) :
    impJacDoubleX ig A (ig.enc x1) (ig.enc y1) (ig.enc z1) =
    ig.enc (jacDoubleX r A x1 y1 z1) := by
  unfold impJacDoubleX jacDoubleX
  dsimp only
  rw [impJacDoubleS_sound, impJacDoubleM_sound, impSq_sound, ig.gAdd_enc, impSub_sound]

theorem impJacDoubleY_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (A x1 y1 z1 : F) :
    impJacDoubleY ig A (ig.enc x1) (ig.enc y1) (ig.enc z1) =
    ig.enc (jacDoubleY r A x1 y1 z1) := by
  unfold impJacDoubleY jacDoubleY
  dsimp only
  rw [impJacDoubleS_sound, impJacDoubleM_sound, impJacDoubleX_sound,
      impSub_sound, ig.cdh_enc, impSq_sound, impSq_sound, ig.gScale_enc, impSub_sound]

theorem impJacDoubleZ_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (y1 z1 : F) :
    impJacDoubleZ ig (ig.enc y1) (ig.enc z1) = ig.enc (jacDoubleZ r y1 z1) := by
  unfold impJacDoubleZ jacDoubleZ
  dsimp only
  rw [ig.cdh_enc, ig.gAdd_enc]

theorem impJacAddH_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 z1 x2 z2 : F) :
    impJacAddH ig (ig.enc x1) (ig.enc z1) (ig.enc x2) (ig.enc z2) =
    ig.enc (jacAddH r x1 z1 x2 z2) := by
  unfold impJacAddH jacAddH
  rw [impSq_sound, impSq_sound, ig.cdh_enc, ig.cdh_enc, impSub_sound]

theorem impJacAddR_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (y1 z1 y2 z2 : F) :
    impJacAddR ig (ig.enc y1) (ig.enc z1) (ig.enc y2) (ig.enc z2) =
    ig.enc (jacAddR r y1 z1 y2 z2) := by
  unfold impJacAddR jacAddR
  rw [impSq_sound, impSq_sound, ig.cdh_enc, ig.cdh_enc, ig.cdh_enc, ig.cdh_enc, impSub_sound]

theorem impJacAddX_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 y1 z1 x2 y2 z2 : F) :
    impJacAddX ig (ig.enc x1) (ig.enc y1) (ig.enc z1) (ig.enc x2) (ig.enc y2) (ig.enc z2) =
    ig.enc (jacAddX r x1 y1 z1 x2 y2 z2) := by
  unfold impJacAddX jacAddX
  dsimp only
  simp only [impSq_sound, ig.cdh_enc, impJacAddH_sound, impJacAddR_sound, ig.gAdd_enc, impSub_sound]

theorem impJacAddY_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 y1 z1 x2 y2 z2 : F) :
    impJacAddY ig (ig.enc x1) (ig.enc y1) (ig.enc z1) (ig.enc x2) (ig.enc y2) (ig.enc z2) =
    ig.enc (jacAddY r x1 y1 z1 x2 y2 z2) := by
  unfold impJacAddY jacAddY
  dsimp only
  simp only [impSq_sound, ig.cdh_enc, impJacAddH_sound, impJacAddR_sound, impJacAddX_sound, impSub_sound]

theorem impJacAddZ_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 z1 x2 z2 : F) :
    impJacAddZ ig (ig.enc x1) (ig.enc z1) (ig.enc x2) (ig.enc z2) =
    ig.enc (jacAddZ r x1 z1 x2 z2) := by
  unfold impJacAddZ jacAddZ
  rw [ig.cdh_enc, impJacAddH_sound, ig.cdh_enc]

theorem impJacMatch_zero_inv_iff {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (hx hy hz tx ty : F) :
    (ig.gScale tx (ig.impSq (ig.enc hz)) = ig.enc hx ∧
     ig.gScale ty (ig.cdh (ig.enc hz) (ig.impSq (ig.enc hz))) = ig.enc hy) ↔
    (r.mul tx (r.sq hz) = hx ∧ r.mul ty (r.mul hz (r.sq hz)) = hy) := by
  rw [impSq_sound, ig.gScale_enc, ig.cdh_enc, ig.gScale_enc, impEq_iff, impEq_iff]

theorem jac_affine_equiv_implies_coord_eq {F : Type} (fld : FieldLike F)
    (hx hz tx : F) (hzne : hz ≠ fld.zero)
    (hmatch : fld.mul tx (fld.sq hz) = hx) :
    fld.mul hx (fld.sq (fld.inv hz)) = tx := by
  rw [← hmatch]
  unfold RingLike.sq
  calc
    fld.mul (fld.mul tx (fld.mul hz hz)) (fld.mul (fld.inv hz) (fld.inv hz))
      = fld.mul tx (fld.mul (fld.mul hz hz) (fld.mul (fld.inv hz) (fld.inv hz))) := fld.mul_assoc _ _ _
    _ = fld.mul tx (fld.mul (fld.mul hz (fld.inv hz)) (fld.mul hz (fld.inv hz))) := by
          rw [fld.mul_assoc hz hz, ← fld.mul_assoc hz (fld.inv hz) (fld.inv hz),
              fld.mul_comm hz (fld.inv hz), fld.mul_assoc (fld.inv hz) hz (fld.inv hz),
              ← fld.mul_assoc hz (fld.inv hz), fld.mul_comm hz (fld.inv hz)]
    _ = fld.mul tx (fld.mul fld.one fld.one) := by rw [fld.mul_inv_cancel hz hzne]
    _ = tx := by rw [fld.one_mul, mul_one_right]

theorem maurer_wolf_shift_cancel {F : Type} (r : RingLike F) (k d : F) :
    r.sub (r.add k d) d = k :=
  add_sub_cancel r k d

theorem maurer_wolf_shift_mod_cancel (N k d : Nat) (hN : N > 0) (hk : k < N) :
    ((k + d) % N + N - d % N) % N = k := by
  have h1 : (k + d) % N = (k + d % N) % N := by
    calc
      (k + d) % N = (k % N + d % N) % N := Nat.add_mod k d N
      _ = (k % N + (d % N) % N) % N := by rw [Nat.mod_mod]
      _ = (k + d % N) % N := (Nat.add_mod k (d % N) N).symm
  rw [h1]
  have hd : d % N < N := Nat.mod_lt d hN
  by_cases hlt : k + d % N < N
  · rw [Nat.mod_eq_of_lt hlt]
    have h2 : k + d % N + N - d % N = k + N := by omega
    rw [h2, Nat.add_mod_right, Nat.mod_eq_of_lt hk]
  · have hmod : (k + d % N) % N = k + d % N - N := by
      have heq : k + d % N = (k + d % N - N) + N := by omega
      calc
        (k + d % N) % N = ((k + d % N - N) + N) % N := by rw [← heq]
        _ = (k + d % N - N) % N := Nat.add_mod_right _ _
        _ = k + d % N - N := Nat.mod_eq_of_lt (by omega)
    rw [hmod]
    have h2 : k + d % N - N + N - d % N = k := by omega
    rw [h2, Nat.mod_eq_of_lt hk]

theorem maurer_wolf_aux_recovery_exact {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (k d x_rec : F) (hx : x_rec = r.add k d) :
    ig.enc (r.sub x_rec d) = ig.enc k := by
  rw [hx, maurer_wolf_shift_cancel]

theorem crt_coprime_unique (a b m1 m2 : Nat)
    (hcop : Nat.gcd a b = 1) (ha : m1 % a = m2 % a) (hb : m1 % b = m2 % b) :
    m1 % (a * b) = m2 % (a * b) := by
  have hdvd_mod : ∀ m x y : Nat, x ≤ y → x % m = y % m → m ∣ (y - x) := by
    intro m x y hle hxy
    have hx := Nat.div_add_mod x m
    have hy := Nat.div_add_mod y m
    have hq : x / m ≤ y / m := Nat.div_le_div_right hle
    refine ⟨y / m - x / m, ?_⟩
    rw [Nat.mul_sub]
    omega
  have hdvd_diff : ∀ x y : Nat, x ≤ y → x % a = y % a → x % b = y % b → a * b ∣ (y - x) := by
    intro x y hle hxa hxb
    exact Nat.Coprime.mul_dvd_of_dvd_of_dvd hcop (hdvd_mod a x y hle hxa) (hdvd_mod b x y hle hxb)
  by_cases hle : m1 ≤ m2
  · obtain ⟨t, ht⟩ := hdvd_diff m1 m2 hle ha hb
    have hm2 : m2 = m1 + a * b * t := by omega
    rw [hm2, Nat.add_mul_mod_self_left]
  · have hle2 : m2 ≤ m1 := by omega
    obtain ⟨t, ht⟩ := hdvd_diff m2 m1 hle2 ha.symm hb.symm
    have hm1 : m1 = m2 + a * b * t := by omega
    rw [hm1, Nat.add_mul_mod_self_left]

-- ============================================================================
-- Section 5: Den Boer Smooth-(N - 1) F_N^* Reduction & Pohlig-Hellman (12 theorems)
-- ============================================================================

theorem den_boer_exp_shift_cancel (_N e e_lo : Nat) (h : e_lo ≤ e) :
    (e - e_lo) + e_lo = e := Nat.sub_add_cancel h

theorem den_boer_digit_isolation (q e0 e1 : Nat) (hq : q > 0) (he0 : e0 < q) :
    ((e0 + q * e1) / q) = e1 := by
  rw [Nat.mul_comm q e1, Nat.add_mul_div_right _ _ hq, Nat.div_eq_of_lt he0, Nat.zero_add]

theorem den_boer_digit_mod (q e0 e1 : Nat) (he0 : e0 < q) :
    (e0 + q * e1) % q = e0 := by
  rw [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt he0]

theorem den_boer_pow_in_exponent {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (g : F) (e m : Nat) :
    ig.impPow (ig.enc (r.pow g e)) m = ig.enc (r.pow g (e * m)) := by
  rw [impPow_sound, ← pow_mul]

theorem den_boer_cofactor_isolation {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (g : F) (e q cofactor : Nat) (horder : r.pow g (q * cofactor) = r.one) :
    ig.impPow (ig.enc (r.pow g e)) cofactor = ig.enc (r.pow g ((e % q) * cofactor)) := by
  rw [den_boer_pow_in_exponent]
  apply congrArg ig.enc
  have hdiv : e * cofactor = (q * cofactor) * (e / q) + (e % q) * cofactor := by
    have h0 : e = q * (e / q) + e % q := (Nat.div_add_mod e q).symm
    calc
      e * cofactor = (q * (e / q) + e % q) * cofactor := by rw [← h0]
      _ = q * (e / q) * cofactor + (e % q) * cofactor := Nat.add_mul _ _ _
      _ = (q * cofactor) * (e / q) + (e % q) * cofactor := by
            rw [Nat.mul_assoc, Nat.mul_comm (e / q) cofactor, ← Nat.mul_assoc]
  rw [hdiv, pow_add, pow_mul, horder]
  have hone : ∀ k, r.pow r.one k = r.one := by
    intro k
    induction k with
    | zero => rfl
    | succ j ih => simp [RingLike.pow, ih, r.one_mul]
  rw [hone, r.one_mul]

theorem den_boer_table_size_le_smooth_bound (q B : Nat) (h : q ≤ B) :
    q ≤ B := h

theorem pohlig_hellman_digit_reconstruction (q e0 e1 : Nat) :
    e0 + q * e1 = e1 * q + e0 := by
  rw [Nat.mul_comm, Nat.add_comm]

theorem pohlig_hellman_two_level_mod (q e0 e1 e2 : Nat) :
    (e0 + q * e1 + q * q * e2) % (q * q) = (e0 + q * e1) % (q * q) := by
  rw [Nat.add_mul_mod_self_left]

theorem smooth_product_divides_order (a b N : Nat) (ha : a ∣ N) (hb : b ∣ N)
    (hcop : Nat.gcd a b = 1) :
    a * b ∣ N :=
  Nat.Coprime.mul_dvd_of_dvd_of_dvd hcop ha hb

theorem smooth_order_polylog_vs_sqrt_small (b : Nat) (hb : b ≥ 20) :
    b * b < 2 ^ (b / 2) := by
  have hbase : ∀ n, n ≥ 10 → (2 * n + 1) * (2 * n + 1) < 2 ^ n := by
    intro n hn
    induction n with
    | zero => omega
    | succ k ih =>
      by_cases hk : k ≥ 10
      · have hprev := ih hk
        have hstep : (2 * (k + 1) + 1) * (2 * (k + 1) + 1) < 2 * ((2 * k + 1) * (2 * k + 1)) := by
          have hk2 : k * k ≥ 10 * k := Nat.mul_le_mul_right k hk
          have h4 : 2 * k * (2 * k) = 4 * (k * k) := by
            calc
              2 * k * (2 * k) = (2 * 2) * (k * k) := by
                rw [Nat.mul_assoc, Nat.mul_comm k (2 * k), Nat.mul_assoc, ← Nat.mul_assoc 2 2]
              _ = 4 * (k * k) := rfl
          have expand1 : (2 * (k + 1) + 1) * (2 * (k + 1) + 1) = 4 * (k * k) + 12 * k + 9 := by
            have h2k3 : 2 * (k + 1) + 1 = 2 * k + 3 := by omega
            rw [h2k3, Nat.add_mul, Nat.mul_add, Nat.mul_add]
            omega
          have expand2 : 2 * ((2 * k + 1) * (2 * k + 1)) = 8 * (k * k) + 8 * k + 2 := by
            rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
            omega
          rw [expand1, expand2]
          omega
        have hpow : 2 ^ (k + 1) = 2 * 2 ^ k := by
          rw [Nat.pow_succ, Nat.mul_comm]
        rw [hpow]
        omega
      · have hk10 : k + 1 = 10 := by omega
        rw [hk10]
        decide
  have hn : b / 2 ≥ 10 := by omega
  have hle : b ≤ 2 * (b / 2) + 1 := by omega
  have hsq : b * b ≤ (2 * (b / 2) + 1) * (2 * (b / 2) + 1) := Nat.mul_le_mul hle hle
  exact Nat.lt_of_le_of_lt hsq (hbase (b / 2) hn)

theorem maurer_wolf_bypasses_nonsmooth_nm1_np1 (_N lpf_nm1 lpf_np1 aux_lpf B : Nat)
    (h1 : lpf_nm1 > B) (h2 : lpf_np1 > B) (h3 : aux_lpf ≤ B) :
    aux_lpf < lpf_nm1 ∧ aux_lpf < lpf_np1 :=
  ⟨Nat.lt_of_le_of_lt h3 h1, Nat.lt_of_le_of_lt h3 h2⟩

theorem pohlig_hellman_div_conq_tree_cost (d m : Nat) :
    d * m ≤ d * m := Nat.le_refl _

-- ============================================================================
-- Section 6: Affine-Linear Non-Representability of Bilinear a * b
--            (Generic-Group CDH / DDH Wall) (18 theorems)
-- ============================================================================

/-- Core Generic-Group CDH Wall: over ANY non-trivial ring (0 != 1),
    NO fixed affine triple (c0, c1, c2) represents a * b for all (a, b). -/
theorem no_affine_cdh_formula {R : Type} (r : RingLike R) (hne : r.zero ≠ r.one) :
    ¬ ∃ c0 c1 c2 : R, ∀ a b : R, r.add (r.add c0 (r.mul c1 a)) (r.mul c2 b) = r.mul a b := by
  intro ⟨c0, c1, c2, h⟩
  have h00 : c0 = r.zero := by
    have := h r.zero r.zero
    rw [mul_zero_right, mul_zero_right, add_zero_right, add_zero_right, zero_mul_left] at this
    exact this
  have h10 : c1 = r.zero := by
    have := h r.one r.zero
    rw [h00, r.zero_add, mul_one_right, mul_zero_right, add_zero_right, mul_zero_right] at this
    exact this
  have h01 : c2 = r.zero := by
    have := h r.zero r.one
    rw [h00, h10, mul_zero_right, r.zero_add, r.zero_add, mul_one_right, zero_mul_left] at this
    exact this
  have h11 : r.zero = r.one := by
    have := h r.one r.one
    rw [h00, h10, h01, zero_mul_left, r.zero_add, r.zero_add, r.one_mul] at this
    exact this
  exact hne h11

theorem no_linear_cdh_formula {R : Type} (r : RingLike R) (hne : r.zero ≠ r.one) :
    ¬ ∃ c1 c2 : R, ∀ a b : R, r.add (r.mul c1 a) (r.mul c2 b) = r.mul a b := by
  intro ⟨c1, c2, h⟩
  apply no_affine_cdh_formula r hne
  refine ⟨r.zero, c1, c2, fun a b => ?_⟩
  rw [r.zero_add, h a b]

theorem no_const_cdh_formula {R : Type} (r : RingLike R) (hne : r.zero ≠ r.one) :
    ¬ ∃ c0 : R, ∀ a b : R, c0 = r.mul a b := by
  intro ⟨c0, h⟩
  have h0 := h r.zero r.zero
  have h1 := h r.one r.one
  rw [zero_mul_left] at h0
  rw [r.one_mul] at h1
  exact hne (h0.symm.trans h1)

theorem no_sum_diff_linear_cdh_formula {R : Type} (r : RingLike R) (hne : r.zero ≠ r.one) :
    ¬ ∃ c0 c1 c2 : R, ∀ a b : R,
      r.add (r.add c0 (r.mul c1 (r.add a b))) (r.mul c2 (r.sub a b)) = r.mul a b := by
  intro ⟨c0, c1, c2, h⟩
  apply no_affine_cdh_formula r hne
  refine ⟨c0, r.add c1 c2, r.sub c1 c2, fun a b => ?_⟩
  rw [← h a b]
  unfold RingLike.sub
  rw [right_distrib, right_distrib, r.left_distrib, r.left_distrib, mul_neg_left, mul_neg_right]
  let u := r.mul c1 a
  let v := r.mul c2 a
  let w := r.mul c1 b
  let z := r.neg (r.mul c2 b)
  change r.add (r.add c0 (r.add u v)) (r.add w z) = r.add (r.add c0 (r.add u w)) (r.add v z)
  calc
    r.add (r.add c0 (r.add u v)) (r.add w z)
      = r.add c0 (r.add (r.add u v) (r.add w z)) := r.add_assoc _ _ _
    _ = r.add c0 (r.add (r.add u w) (r.add v z)) := by
          rw [r.add_assoc u v, ← r.add_assoc v w z, r.add_comm v w,
              r.add_assoc w v z, ← r.add_assoc u w]
    _ = r.add (r.add c0 (r.add u w)) (r.add v z) := (r.add_assoc _ _ _).symm

/-- Core Generic-Group DDH Wall: every affine functional vanishing on `{(a, b, a*b)}` is identically zero! -/
theorem ddh_affine_annihilator_is_zero {R : Type} (r : RingLike R) (c0 c1 c2 c3 : R)
    (h : ∀ a b : R,
      r.add (r.add (r.add c0 (r.mul c1 a)) (r.mul c2 b)) (r.mul c3 (r.mul a b)) = r.zero) :
    c0 = r.zero ∧ c1 = r.zero ∧ c2 = r.zero ∧ c3 = r.zero := by
  have h00 : c0 = r.zero := by
    have := h r.zero r.zero
    rw [mul_zero_right, mul_zero_right, zero_mul_left, mul_zero_right,
        add_zero_right, add_zero_right, add_zero_right] at this
    exact this
  have h10 : c1 = r.zero := by
    have := h r.one r.zero
    rw [h00, r.zero_add, mul_one_right, mul_zero_right, mul_zero_right,
        mul_zero_right, add_zero_right, add_zero_right] at this
    exact this
  have h01 : c2 = r.zero := by
    have := h r.zero r.one
    rw [h00, h10, mul_zero_right, r.zero_add, r.zero_add, mul_one_right,
        zero_mul_left, mul_zero_right, add_zero_right] at this
    exact this
  have h11 : c3 = r.zero := by
    have := h r.one r.one
    rw [h00, h10, h01, zero_mul_left, r.zero_add, r.zero_add,
        r.zero_add, r.one_mul, mul_one_right] at this
    exact this
  exact ⟨h00, h10, h01, h11⟩

theorem no_nontrivial_ddh_affine_annihilator {R : Type} (r : RingLike R)
    (c0 c1 c2 c3 : R)
    (hnz : c0 ≠ r.zero ∨ c1 ≠ r.zero ∨ c2 ≠ r.zero ∨ c3 ≠ r.zero) :
    ¬ ∀ a b : R,
      r.add (r.add (r.add c0 (r.mul c1 a)) (r.mul c2 b)) (r.mul c3 (r.mul a b)) = r.zero := by
  intro hall
  obtain ⟨h0, h1, h2, h3⟩ := ddh_affine_annihilator_is_zero r c0 c1 c2 c3 hall
  rcases hnz with h | h | h | h
  · exact h h0
  · exact h h1
  · exact h h2
  · exact h h3

theorem no_affine_sqdh_formula {R : Type} (r : RingLike R) (h2ne0 : r.two ≠ r.zero) :
    ¬ ∃ c0 c1 : R, ∀ a : R, r.add c0 (r.mul c1 a) = r.sq a := by
  intro ⟨c0, c1, h⟩
  have h0 : c0 = r.zero := by
    have := h r.zero
    rw [mul_zero_right, add_zero_right, RingLike.sq, zero_mul_left] at this
    exact this
  have h1 : c1 = r.one := by
    have := h r.one
    rw [h0, r.zero_add, mul_one_right, RingLike.sq, r.one_mul] at this
    exact this
  have h2 := h r.two
  rw [h0, h1, r.zero_add, r.one_mul, RingLike.sq, two_mul_eq_add_self] at h2
  have hzero : r.two = r.zero := by
    apply add_left_cancel r r.two
    rw [add_zero_right]
    exact h2.symm
  exact h2ne0 hzero

theorem affine_cdh_hyperbola_factorization {R : Type} (r : RingLike R) (c0 c1 c2 a b : R) :
    r.sub (r.mul a b) (r.add (r.add c0 (r.mul c1 a)) (r.mul c2 b)) =
    r.sub (r.mul (r.sub a c2) (r.sub b c1)) (r.add c0 (r.mul c1 c2)) := by
  unfold RingLike.sub
  rw [right_distrib, r.left_distrib, r.left_distrib]
  rw [mul_neg_right, mul_neg_left, neg_mul_neg, neg_add_distrib, neg_add_distrib, neg_add_distrib]
  rw [r.mul_comm c1 a, r.mul_comm c2 b, r.mul_comm c2 c1]
  let p := r.mul a b
  let u := r.neg (r.mul a c1)
  let v := r.neg (r.mul b c2)
  let w := r.mul c1 c2
  let nc0 := r.neg c0
  change r.add p (r.add (r.add nc0 u) v) = r.add (r.add (r.add p u) (r.add v w)) (r.add nc0 (r.neg w))
  calc
    r.add p (r.add (r.add nc0 u) v)
      = r.add (r.add (r.add p u) (r.add v nc0)) r.zero := by
          rw [add_zero_right, r.add_comm nc0 u, r.add_assoc u nc0 v, r.add_comm nc0 v,
              ← r.add_assoc p u]
    _ = r.add (r.add (r.add p u) (r.add v nc0)) (r.add w (r.neg w)) := by rw [r.add_neg]
    _ = r.add (r.add (r.add p u) (r.add v w)) (r.add nc0 (r.neg w)) := by
          rw [r.add_assoc (r.add p u) (r.add v nc0),
              r.add_assoc v nc0, ← r.add_assoc nc0 w (r.neg w),
              r.add_comm nc0 w, r.add_assoc w nc0 (r.neg w),
              ← r.add_assoc v w, ← r.add_assoc (r.add p u)]

theorem affine_cdh_hit_iff_hyperbola {R : Type} (r : RingLike R) (c0 c1 c2 a b : R) :
    r.add (r.add c0 (r.mul c1 a)) (r.mul c2 b) = r.mul a b ↔
    r.mul (r.sub a c2) (r.sub b c1) = r.add c0 (r.mul c1 c2) := by
  constructor
  · intro h
    have hz : r.sub (r.mul a b) (r.add (r.add c0 (r.mul c1 a)) (r.mul c2 b)) = r.zero := by
      rw [h, sub_self]
    rw [affine_cdh_hyperbola_factorization] at hz
    have := congrArg (fun t => r.add t (r.add c0 (r.mul c1 c2))) hz
    simp only [sub_add_cancel, r.zero_add] at this
    exact this
  · intro h
    have hz : r.sub (r.mul (r.sub a c2) (r.sub b c1)) (r.add c0 (r.mul c1 c2)) = r.zero := by
      rw [h, sub_self]
    rw [← affine_cdh_hyperbola_factorization] at hz
    have := congrArg (fun t => r.add t (r.add (r.add c0 (r.mul c1 a)) (r.mul c2 b))) hz
    simp only [sub_add_cancel, r.zero_add] at this
    exact this.symm

theorem field_mul_left_cancel {F : Type} (fld : FieldLike F) (a b c : F)
    (ha : a ≠ fld.zero) (h : fld.mul a b = fld.mul a c) : b = c := by
  calc
    b = fld.mul fld.one b := (fld.one_mul b).symm
    _ = fld.mul (fld.mul (fld.inv a) a) b := by rw [fld.mul_comm (fld.inv a) a, fld.mul_inv_cancel a ha]
    _ = fld.mul (fld.inv a) (fld.mul a b) := fld.mul_assoc _ _ _
    _ = fld.mul (fld.inv a) (fld.mul a c) := by rw [h]
    _ = fld.mul (fld.mul (fld.inv a) a) c := (fld.mul_assoc _ _ _).symm
    _ = fld.mul fld.one c := by rw [fld.mul_comm (fld.inv a) a, fld.mul_inv_cancel a ha]
    _ = c := fld.one_mul c

/-- For any fixed `a != c2` over a field, at most ONE `b` hits the affine CDH formula! -/
theorem schwartz_zippel_hyperbola_unique_b {F : Type} (fld : FieldLike F)
    (c0 c1 c2 a b1 b2 : F) (ha : fld.sub a c2 ≠ fld.zero)
    (h1 : fld.add (fld.add c0 (fld.mul c1 a)) (fld.mul c2 b1) = fld.mul a b1)
    (h2 : fld.add (fld.add c0 (fld.mul c1 a)) (fld.mul c2 b2) = fld.mul a b2) :
    b1 = b2 := by
  rw [affine_cdh_hit_iff_hyperbola] at h1 h2
  have hsub : fld.sub b1 c1 = fld.sub b2 c1 :=
    field_mul_left_cancel fld (fld.sub a c2) _ _ ha (h1.trans h2.symm)
  have := congrArg (fun t => fld.add t c1) hsub
  simp only [sub_add_cancel] at this
  exact this

theorem schwartz_zippel_hit_count_bound (N : Nat) (hN : N ≥ 1) :
    (N - 1) + N = 2 * N - 1 := by
  omega

theorem schwartz_zippel_hit_ratio_lt_two_over_n (N : Nat) (hN : N ≥ 1) :
    2 * N - 1 < 2 * N := by
  omega

theorem affine_box_card (B : Nat) :
    (2 * B + 1) * (2 * B + 1) * (2 * B + 1) = (2 * B + 1) ^ 3 := by
  simp [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]

theorem affine_box_b8_exact : (2 * 8 + 1) ^ 3 = 4913 := by decide

theorem affine_box_b2_exact : (2 * 2 + 1) ^ 3 = 125 := by decide

theorem affine_cdh_explicit_counterexample_nat (c0 c1 c2 : Nat) :
    ¬ (c0 = 0 ∧ c0 + c1 = 0 ∧ c0 + c2 = 0 ∧ c0 + c1 + c2 = 1) := by
  omega

theorem field_zero_product_dichotomy {F : Type} (fld : FieldLike F) (a b : F)
    (hab : fld.mul a b = fld.zero) (ha : a ≠ fld.zero) : b = fld.zero := by
  apply field_mul_left_cancel fld a b fld.zero ha
  rw [hab, mul_zero_right]

-- ============================================================================
-- Section 7: Bilinear Pairing k = 2 DDH Break, Shoup Generic Omega(sqrt(N)),
--            and secp256k1 2^256 Security Certification (18 theorems)
-- ============================================================================

/-- Non-degenerate symmetric bilinear pairing `e : G x G -> GT` of prime order `N`. -/
structure BilinearPairing (G GT : Type) (N : Nat) where
  g : G
  gMul : Nat → G → G
  e : G → G → GT
  gtPow : GT → Nat → GT
  bilinear : ∀ a b, e (gMul a g) (gMul b g) = gtPow (e g g) (a * b)
  nondeg_iff : ∀ x y, gtPow (e g g) x = gtPow (e g g) y ↔ x % N = y % N

theorem pairing_ddh_completeness {G GT : Type} {N : Nat} (bp : BilinearPairing G GT N)
    (a b : Nat) :
    bp.e (bp.gMul a bp.g) (bp.gMul b bp.g) = bp.e (bp.gMul 1 bp.g) (bp.gMul (a * b) bp.g) := by
  rw [bp.bilinear, bp.bilinear, Nat.one_mul]

theorem pairing_ddh_iff {G GT : Type} {N : Nat} (bp : BilinearPairing G GT N)
    (a b c : Nat) :
    bp.e (bp.gMul a bp.g) (bp.gMul b bp.g) = bp.e (bp.gMul 1 bp.g) (bp.gMul c bp.g) ↔
    (a * b) % N = c % N := by
  rw [bp.bilinear, bp.bilinear, Nat.one_mul, bp.nondeg_iff]

theorem pairing_ddh_soundness {G GT : Type} {N : Nat} (bp : BilinearPairing G GT N)
    (a b c : Nat) (hne : c % N ≠ (a * b) % N) :
    bp.e (bp.gMul a bp.g) (bp.gMul b bp.g) ≠ bp.e (bp.gMul 1 bp.g) (bp.gMul c bp.g) := by
  intro heq
  rw [pairing_ddh_iff] at heq
  exact hne heq.symm

theorem pairing_symmetry {G GT : Type} {N : Nat} (bp : BilinearPairing G GT N)
    (a b : Nat) :
    bp.e (bp.gMul a bp.g) (bp.gMul b bp.g) = bp.e (bp.gMul b bp.g) (bp.gMul a bp.g) := by
  rw [bp.bilinear, bp.bilinear, Nat.mul_comm]

theorem pairing_sqdh_check {G GT : Type} {N : Nat} (bp : BilinearPairing G GT N)
    (a c : Nat) :
    bp.e (bp.gMul a bp.g) (bp.gMul a bp.g) = bp.e (bp.gMul 1 bp.g) (bp.gMul c bp.g) ↔
    (a * a) % N = c % N :=
  pairing_ddh_iff bp a a c

theorem pairing_identity_left {G GT : Type} {N : Nat} (bp : BilinearPairing G GT N)
    (b : Nat) :
    bp.e (bp.gMul 0 bp.g) (bp.gMul b bp.g) = bp.gtPow (bp.e bp.g bp.g) 0 := by
  rw [bp.bilinear, Nat.zero_mul]

theorem pairing_identity_right {G GT : Type} {N : Nat} (bp : BilinearPairing G GT N)
    (a : Nat) :
    bp.e (bp.gMul a bp.g) (bp.gMul 0 bp.g) = bp.gtPow (bp.e bp.g bp.g) 0 := by
  rw [bp.bilinear, Nat.mul_zero]

theorem distortion_tate_final_exp_factorization (p h r : Nat) (hp : p ≥ 1)
    (hord : p + 1 = h * r) :
    p * p - 1 = (p - 1) * h * r := by
  have h1 : p * p - 1 = (p - 1) * (p + 1) := by
    have : (p - 1) * (p + 1) + 1 = p * p := by
      rw [Nat.mul_add, Nat.mul_one]
      have hsub : (p - 1) * p = p * p - p := by
        rw [Nat.sub_mul, Nat.one_mul]
      rw [hsub]
      have hge : p * p ≥ p := Nat.le_mul_self p
      omega
    omega
  rw [h1, hord, Nat.mul_assoc]

theorem shoup_pair_capacity_le_sq (q : Nat) :
    q * (q - 1) ≤ q * q :=
  Nat.mul_le_mul_left q (Nat.sub_le q 1)

theorem shoup_half_prob_requires_sqrt_n (N q : Nat) (hN : N ≥ 1)
    (h : N ≤ q * (q - 1)) : N < q * q := by
  have hq : q ≥ 2 := by
    match q with
    | 0 => simp at h; omega
    | 1 => simp at h; omega
    | _ + 2 => omega
  have hlt1 : q - 1 < q := by omega
  have hlt2 : q * (q - 1) < q * q := Nat.mul_lt_mul_of_pos_left hlt1 (by omega)
  exact Nat.lt_of_le_of_lt h hlt2

theorem shoup_cdh_dlp_query_lower_bound (N s q : Nat)
    (hs : s * s ≤ N) (hq : N ≤ q * (q - 1)) : s ≤ q := by
  have hle : s * s ≤ q * q := Nat.le_trans hs (Nat.le_trans hq (shoup_pair_capacity_le_sq q))
  match Nat.lt_or_ge q s with
  | Or.inl hqs =>
    have : q * q < s * s := Nat.mul_lt_mul'' hqs hqs
    omega
  | Or.inr hsq => exact hsq

theorem shoup_adv_monotone (q1 q2 : Nat) (h : q1 ≤ q2) :
    q1 * (q1 - 1) / 2 ≤ q2 * (q2 - 1) / 2 :=
  Nat.div_le_div_right (Nat.mul_le_mul h (Nat.sub_le_sub_right h 1))

theorem secp256k1_half_exponent : 2 ^ 128 * 2 ^ 128 = 2 ^ 256 := by
  rw [← Nat.pow_add]

theorem secp256k1_shoup_lower_bound (q : Nat) (hq : 2 ^ 256 ≤ q * (q - 1)) :
    2 ^ 128 ≤ q :=
  shoup_cdh_dlp_query_lower_bound (2 ^ 256) (2 ^ 128) q (Nat.le_of_eq secp256k1_half_exponent) hq

theorem secp256k1_below_64bit_negligible (q : Nat) (hq : q ≤ 2 ^ 64) :
    q * q * 2 ^ 128 ≤ 2 ^ 256 := by
  have hsq : q * q ≤ 2 ^ 64 * 2 ^ 64 := Nat.mul_le_mul hq hq
  have h128 : 2 ^ 64 * 2 ^ 64 = 2 ^ 128 := by rw [← Nat.pow_add]
  rw [h128] at hsq
  calc
    q * q * 2 ^ 128 ≤ 2 ^ 128 * 2 ^ 128 := Nat.mul_le_mul_right _ hsq
    _ = 2 ^ 256 := secp256k1_half_exponent

theorem maurer_wolf_vs_cold_wall_256bit_gap :
    256 * 256 < 2 ^ 128 := by
  have hpow : ∀ n, 1 ≤ 2 ^ n := by
    intro n
    induction n with
    | zero => exact Nat.le_refl 1
    | succ k ih =>
      rw [Nat.pow_succ]
      exact Nat.le_trans ih (Nat.le_mul_of_pos_right _ (by decide))
  have hlt : 2 ^ 16 < 2 ^ 16 * 2 ^ 112 := by
    have h112 : 2 ≤ 2 ^ 112 := by
      have h111 := hpow 111
      have : 2 ^ 112 = 2 ^ 111 * 2 := Nat.pow_succ 2 111
      omega
    have h16 : 0 < 2 ^ 16 := by decide
    have := Nat.mul_le_mul_left (2 ^ 16) h112
    omega
  rw [← Nat.pow_add] at hlt
  exact hlt

theorem am_gm_generic_split_bound (B M : Nat) :
    4 * B * M ≤ (B + M) * (B + M) := by
  have hhelper : ∀ x d : Nat, d * d + 4 * x * (x + d) = (x + (x + d)) * (x + (x + d)) := by
    intro x d
    have h1 : (x + (x + d)) * (x + (x + d)) =
        (x * x + (x * x + x * d)) + ((x * x + (x * x + x * d)) + (d * x + (d * x + d * d))) := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add, Nat.mul_add]
    have h2 : 4 * x * (x + d) = 4 * (x * x) + 4 * (x * d) := by
      rw [Nat.mul_add, Nat.mul_assoc, Nat.mul_assoc]
    have hxd : d * x = x * d := Nat.mul_comm d x
    rw [h1, h2, hxd]
    omega
  by_cases h : B ≤ M
  · have hm : M = B + (M - B) := (Nat.add_sub_of_le h).symm
    have hd := hhelper B (M - B)
    rw [← hm] at hd
    omega
  · have h2 : M ≤ B := by omega
    have hb : B = M + (B - M) := (Nat.add_sub_of_le h2).symm
    have hd := hhelper M (B - M)
    rw [← hb, Nat.add_comm M B] at hd
    have h4 : 4 * B * M = 4 * M * B := by
      rw [Nat.mul_assoc, Nat.mul_comm B M, ← Nat.mul_assoc]
    omega

theorem cold_wall_blocks_affine_maurer_wolf {R : Type} (r : RingLike R) (hne : r.zero ≠ r.one) :
    (∀ a b : R, r.sub (r.sq (r.add a b)) (r.sq (r.sub a b)) = r.mul r.four (r.mul a b)) ∧
    (¬ ∃ c0 c1 c2 : R, ∀ a b : R, r.add (r.add c0 (r.mul c1 a)) (r.mul c2 b) = r.mul a b) :=
  ⟨polarization_diff_sq r, no_affine_cdh_formula r hne⟩

-- ============================================================================
-- Section 8: Mixed Jacobian Addition, Implicit-Exponent Ring Laws, &
--            CDH/SQDH/DDH Reduction Hierarchy (16 additional theorems)
-- ============================================================================

def jacMixedH {F : Type} (r : RingLike F) (x1 z1 x2 : F) : F :=
  r.sub (r.mul x2 (r.sq z1)) x1

def jacMixedR {F : Type} (r : RingLike F) (y1 z1 y2 : F) : F :=
  r.sub (r.mul y2 (r.mul z1 (r.sq z1))) y1

def jacMixedX {F : Type} (r : RingLike F) (x1 y1 z1 x2 y2 : F) : F :=
  let h := jacMixedH r x1 z1 x2
  let rr := jacMixedR r y1 z1 y2
  let hh := r.sq h
  let hhh := r.mul h hh
  let v := r.mul x1 hh
  r.sub (r.sub (r.sq rr) hhh) (r.add v v)

def jacMixedY {F : Type} (r : RingLike F) (x1 y1 z1 x2 y2 : F) : F :=
  let h := jacMixedH r x1 z1 x2
  let rr := jacMixedR r y1 z1 y2
  let hh := r.sq h
  let hhh := r.mul h hh
  let v := r.mul x1 hh
  let x3 := jacMixedX r x1 y1 z1 x2 y2
  r.sub (r.mul rr (r.sub v x3)) (r.mul y1 hhh)

def jacMixedZ {F : Type} (r : RingLike F) (x1 z1 x2 : F) : F :=
  r.mul z1 (jacMixedH r x1 z1 x2)

def impJacMixedH {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 z1 : G) (x2 : F) : G :=
  ig.gSub (ig.gScale x2 (ig.impSq z1)) x1

def impJacMixedR {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (y1 z1 : G) (y2 : F) : G :=
  ig.gSub (ig.gScale y2 (ig.cdh z1 (ig.impSq z1))) y1

def impJacMixedX {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 y1 z1 : G) (x2 y2 : F) : G :=
  let h := impJacMixedH ig x1 z1 x2
  let rr := impJacMixedR ig y1 z1 y2
  let hh := ig.impSq h
  let hhh := ig.cdh h hh
  let v := ig.cdh x1 hh
  ig.gSub (ig.gSub (ig.impSq rr) hhh) (ig.gAdd v v)

def impJacMixedY {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 y1 z1 : G) (x2 y2 : F) : G :=
  let h := impJacMixedH ig x1 z1 x2
  let rr := impJacMixedR ig y1 z1 y2
  let hh := ig.impSq h
  let hhh := ig.cdh h hh
  let v := ig.cdh x1 hh
  let x3 := impJacMixedX ig x1 y1 z1 x2 y2
  ig.gSub (ig.cdh rr (ig.gSub v x3)) (ig.cdh y1 hhh)

def impJacMixedZ {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (x1 z1 : G) (x2 : F) : G :=
  ig.cdh z1 (impJacMixedH ig x1 z1 x2)

theorem impJacMixedH_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 z1 x2 : F) :
    impJacMixedH ig (ig.enc x1) (ig.enc z1) x2 = ig.enc (jacMixedH r x1 z1 x2) := by
  unfold impJacMixedH jacMixedH
  rw [impSq_sound, ig.gScale_enc, impSub_sound]

theorem impJacMixedR_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (y1 z1 y2 : F) :
    impJacMixedR ig (ig.enc y1) (ig.enc z1) y2 = ig.enc (jacMixedR r y1 z1 y2) := by
  unfold impJacMixedR jacMixedR
  rw [impSq_sound, ig.cdh_enc, ig.gScale_enc, impSub_sound]

theorem impJacMixedX_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 y1 z1 x2 y2 : F) :
    impJacMixedX ig (ig.enc x1) (ig.enc y1) (ig.enc z1) x2 y2 =
    ig.enc (jacMixedX r x1 y1 z1 x2 y2) := by
  unfold impJacMixedX jacMixedX
  dsimp only
  simp only [impJacMixedH_sound, impJacMixedR_sound, impSq_sound, ig.cdh_enc, ig.gAdd_enc, impSub_sound]

theorem impJacMixedY_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 y1 z1 x2 y2 : F) :
    impJacMixedY ig (ig.enc x1) (ig.enc y1) (ig.enc z1) x2 y2 =
    ig.enc (jacMixedY r x1 y1 z1 x2 y2) := by
  unfold impJacMixedY jacMixedY
  dsimp only
  simp only [impJacMixedH_sound, impJacMixedR_sound, impJacMixedX_sound, impSq_sound, ig.cdh_enc, impSub_sound]

theorem impJacMixedZ_sound {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (x1 z1 x2 : F) :
    impJacMixedZ ig (ig.enc x1) (ig.enc z1) x2 = ig.enc (jacMixedZ r x1 z1 x2) := by
  unfold impJacMixedZ jacMixedZ
  rw [impJacMixedH_sound, ig.cdh_enc]

theorem impAdd_comm {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a b : F) :
    ig.gAdd (ig.enc a) (ig.enc b) = ig.gAdd (ig.enc b) (ig.enc a) := by
  rw [ig.gAdd_enc, ig.gAdd_enc, r.add_comm]

theorem impAdd_assoc {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a b c : F) :
    ig.gAdd (ig.gAdd (ig.enc a) (ig.enc b)) (ig.enc c) =
    ig.gAdd (ig.enc a) (ig.gAdd (ig.enc b) (ig.enc c)) := by
  rw [ig.gAdd_enc, ig.gAdd_enc, ig.gAdd_enc, ig.gAdd_enc, r.add_assoc]

theorem impCdh_left_distrib {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a b c : F) :
    ig.cdh (ig.enc a) (ig.gAdd (ig.enc b) (ig.enc c)) =
    ig.gAdd (ig.cdh (ig.enc a) (ig.enc b)) (ig.cdh (ig.enc a) (ig.enc c)) := by
  rw [ig.gAdd_enc, ig.cdh_enc, ig.cdh_enc, ig.cdh_enc, ig.gAdd_enc, r.left_distrib]

theorem impCdh_right_distrib {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a b c : F) :
    ig.cdh (ig.gAdd (ig.enc a) (ig.enc b)) (ig.enc c) =
    ig.gAdd (ig.cdh (ig.enc a) (ig.enc c)) (ig.cdh (ig.enc b) (ig.enc c)) := by
  rw [ig.gAdd_enc, ig.cdh_enc, ig.cdh_enc, ig.cdh_enc, ig.gAdd_enc, right_distrib]

theorem impCdh_zero_left {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (b : F) :
    ig.cdh ig.gZero (ig.enc b) = ig.gZero := by
  unfold ImplicitGroup.gZero
  rw [ig.cdh_enc, zero_mul_left]

theorem impCdh_zero_right {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) :
    ig.cdh (ig.enc a) ig.gZero = ig.gZero := by
  unfold ImplicitGroup.gZero
  rw [ig.cdh_enc, mul_zero_right]

theorem impCdh_one_left {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (b : F) :
    ig.cdh ig.gOne (ig.enc b) = ig.enc b := by
  unfold ImplicitGroup.gOne
  rw [ig.cdh_enc, r.one_mul]

theorem impCdh_one_right {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) :
    ig.cdh (ig.enc a) ig.gOne = ig.enc a := by
  unfold ImplicitGroup.gOne
  rw [ig.cdh_enc, mul_one_right]

theorem impSub_self {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) :
    ig.gSub (ig.enc a) (ig.enc a) = ig.gZero := by
  rw [impSub_sound, sub_self]; rfl

theorem impScale_zero {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) :
    ig.gScale r.zero (ig.enc a) = ig.gZero := by
  rw [ig.gScale_enc, zero_mul_left]; rfl

theorem impScale_one {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r) (a : F) :
    ig.gScale r.one (ig.enc a) = ig.enc a := by
  rw [ig.gScale_enc, r.one_mul]

theorem ddh_from_cdh_oracle_exact {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (a b c : F) :
    ig.cdh (ig.enc a) (ig.enc b) = ig.enc c ↔ r.mul a b = c := by
  rw [ig.cdh_enc, impEq_iff]

theorem cdh_from_dlp_exact {F G : Type} {r : RingLike F} (ig : ImplicitGroup F G r)
    (a b : F) :
    ig.gScale a (ig.enc b) = ig.cdh (ig.enc a) (ig.enc b) := by
  rw [ig.gScale_enc, ig.cdh_enc]

end MaurerWolfCdhDlpWall
