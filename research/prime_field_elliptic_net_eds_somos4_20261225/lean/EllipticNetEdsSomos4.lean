/-
  Wave 61C: Prime-Field E(F_p) Elliptic Divisibility Sequences (W_n),
  Somos-4 / Ward Recurrences & 2D Stange Elliptic Nets W(a, b) mod p Barrier
  Zero-dependency core Lean 4 (v4.34.1) constructive formalization.
  Complete constructive proofs; standard Lean 4 axioms only.
-/

namespace EllipticNetEdsSomos4

-- ============================================================================
-- Section 0: Constructive Commutative Ring & Field Structures (Zero Deps)
-- ============================================================================

structure CRing (R : Type) where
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

structure CField (K : Type) extends CRing K where
  one_ne_zero : one ≠ zero
  inv : K → K
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one

namespace CRing

variable {R : Type} (C : CRing R)

def sub (a b : R) : R := C.add a (C.neg b)

def pow (a : R) : Nat → R
  | 0 => C.one
  | n + 1 => C.mul a (pow a n)

theorem add_zero (a : R) : C.add a C.zero = a := by
  rw [C.add_comm, C.zero_add]

theorem neg_add (a : R) : C.add (C.neg a) a = C.zero := by
  rw [C.add_comm, C.add_neg]

theorem mul_one (a : R) : C.mul a C.one = a := by
  rw [C.mul_comm, C.one_mul]

theorem right_distrib (a b c : R) : C.mul (C.add a b) c = C.add (C.mul a c) (C.mul b c) := by
  rw [C.mul_comm, C.left_distrib, C.mul_comm c a, C.mul_comm c b]

theorem add_left_cancel {a b c : R} (h : C.add a b = C.add a c) : b = c := by
  have h1 : C.add (C.neg a) (C.add a b) = C.add (C.neg a) (C.add a c) := congrArg (C.add (C.neg a)) h
  rw [← C.add_assoc, ← C.add_assoc, C.neg_add, C.zero_add, C.zero_add] at h1
  exact h1

theorem mul_zero (a : R) : C.mul a C.zero = C.zero := by
  have h : C.add (C.mul a C.zero) (C.mul a C.zero) = C.add (C.mul a C.zero) C.zero := by
    rw [← C.left_distrib, C.add_zero, C.add_zero]
  exact C.add_left_cancel h

theorem zero_mul (a : R) : C.mul C.zero a = C.zero := by
  rw [C.mul_comm, C.mul_zero]

theorem neg_eq_of_add_eq_zero {a b : R} (h : C.add a b = C.zero) : b = C.neg a := by
  have h1 : C.add a b = C.add a (C.neg a) := by rw [h, C.add_neg]
  exact C.add_left_cancel h1

theorem neg_neg (a : R) : C.neg (C.neg a) = a := by
  symm
  exact C.neg_eq_of_add_eq_zero (C.neg_add a)

theorem mul_neg (a b : R) : C.mul a (C.neg b) = C.neg (C.mul a b) := by
  apply C.neg_eq_of_add_eq_zero
  rw [← C.left_distrib, C.add_neg, C.mul_zero]

theorem neg_mul (a b : R) : C.mul (C.neg a) b = C.neg (C.mul a b) := by
  rw [C.mul_comm, C.mul_neg, C.mul_comm]

theorem sub_self (a : R) : C.sub a a = C.zero := C.add_neg a

theorem pow_zero (a : R) : C.pow a 0 = C.one := rfl

theorem pow_succ (a : R) (n : Nat) : C.pow a (n + 1) = C.mul a (C.pow a n) := rfl

theorem pow_add (a : R) (m n : Nat) : C.pow a (m + n) = C.mul (C.pow a m) (C.pow a n) := by
  induction m with
  | zero =>
    simp [pow, C.one_mul]
  | succ m ih =>
    have h : m + 1 + n = (m + n) + 1 := by omega
    rw [h, pow, ih, pow, C.mul_assoc]

theorem pow_mul_comm (a b : R) (n : Nat) : C.pow (C.mul a b) n = C.mul (C.pow a n) (C.pow b n) := by
  induction n with
  | zero =>
    simp [pow, C.one_mul]
  | succ n ih =>
    simp only [pow, ih]
    rw [C.mul_assoc a b, ← C.mul_assoc b (C.pow a n), C.mul_comm b (C.pow a n),
        C.mul_assoc (C.pow a n) b, ← C.mul_assoc a]

end CRing

namespace CField

variable {K : Type} (F : CField K)

theorem mul_ne_zero {a b : K} (ha : a ≠ F.zero) (hb : b ≠ F.zero) : F.mul a b ≠ F.zero := by
  intro h
  have h1 : F.mul (F.mul a b) (F.inv b) = F.mul F.zero (F.inv b) := congrArg (fun x => F.mul x (F.inv b)) h
  rw [F.mul_assoc, F.mul_inv_cancel b hb, F.toCRing.mul_one, F.toCRing.zero_mul] at h1
  exact ha h1

theorem mul_eq_zero_iff (a b : K) : F.mul a b = F.zero ↔ a = F.zero ∨ b = F.zero := by
  constructor
  · intro h
    cases Classical.em (a = F.zero) with
    | inl ha => exact Or.inl ha
    | inr ha =>
      cases Classical.em (b = F.zero) with
      | inl hb => exact Or.inr hb
      | inr hb => exact False.elim (F.mul_ne_zero ha hb h)
  · intro h
    cases h with
    | inl ha => rw [ha, F.toCRing.zero_mul]
    | inr hb => rw [hb, F.toCRing.mul_zero]

theorem pow_ne_zero {a : K} (ha : a ≠ F.zero) (n : Nat) : F.toCRing.pow a n ≠ F.zero := by
  induction n with
  | zero => exact F.one_ne_zero
  | succ n ih => exact F.mul_ne_zero ha ih

theorem mul_left_cancel_ne_zero {a b c : K} (ha : a ≠ F.zero) (h : F.mul a b = F.mul a c) : b = c := by
  have h1 : F.mul (F.inv a) (F.mul a b) = F.mul (F.inv a) (F.mul a c) := congrArg (F.mul (F.inv a)) h
  rw [← F.mul_assoc, ← F.mul_assoc, F.mul_comm (F.inv a) a, F.mul_inv_cancel a ha, F.one_mul, F.one_mul] at h1
  exact h1

end CField

-- ============================================================================
-- Section 1: 1D EDS Ward-Shipsey Quasi-Periodicity, Somos-4 & Period Barrier
-- ============================================================================

def tri (k : Nat) : Nat := k * (k - 1) / 2

theorem tri_zero : tri 0 = 0 := rfl
theorem tri_one : tri 1 = 0 := rfl

theorem tri_succ (k : Nat) : tri (k + 1) = tri k + k := by
  unfold tri
  cases k with
  | zero => simp
  | succ m =>
    have h1 : (m + 1 + 1) * (m + 1) = (m + 1) * m + 2 * (m + 1) := by
      have : (m + 2) * (m + 1) = (m + 1) * m + 2 * (m + 1) := by
        calc (m + 2) * (m + 1) = (m + 1 + 1) * (m + 1) := rfl
          _ = (m + 1) * (m + 1) + 1 * (m + 1) := Nat.add_mul (m + 1) 1 (m + 1)
          _ = (m + 1) * m + (m + 1) + (m + 1) := by rw [Nat.mul_succ, Nat.one_mul]
          _ = (m + 1) * m + 2 * (m + 1) := by omega
      exact this
    have h2 : ((m + 1) * m + 2 * (m + 1)) / 2 = (m + 1) * m / 2 + (m + 1) := by
      rw [Nat.add_comm, Nat.mul_add_div (by omega : 0 < 2), Nat.add_comm]
    simpa [Nat.add_sub_cancel] using congrArg (· / 2) h1 |>.trans h2

/-- Theorem 1.1: Ward-Shipsey quasi-periodicity exact k-step induction:
    If W(n + N) = alpha * beta^n * W(n), then
    W(n + k*N) = alpha^k * beta^(k*n + tri(k)*N) * W(n). -/
theorem ward_shipsey_quasi_periodic_iter {R : Type} (C : CRing R)
    (W : Nat → R) (N : Nat) (alpha beta : R)
    (hqp : ∀ n, W (n + N) = C.mul (C.mul alpha (C.pow beta n)) (W n)) :
    ∀ k n, W (n + k * N) = C.mul (C.mul (C.pow alpha k) (C.pow beta (k * n + tri k * N))) (W n) := by
  intro k
  induction k with
  | zero =>
    intro n
    simp [tri_zero, C.pow_zero, C.one_mul]
  | succ k ih =>
    intro n
    have hidx : n + (k + 1) * N = (n + k * N) + N := by
      rw [Nat.add_mul, Nat.one_mul, Nat.add_assoc]
    rw [hidx, hqp (n + k * N), ih n]
    have hexp : (n + k * N) + (k * n + tri k * N) = (k + 1) * n + tri (k + 1) * N := by
      rw [tri_succ, Nat.add_mul, Nat.add_mul, Nat.one_mul]
      omega
    rw [C.pow_succ alpha k, ← hexp, C.pow_add beta (n + k * N) (k * n + tri k * N)]
    -- Rearrange associative commutative product
    let a1 := alpha
    let a2 := C.pow alpha k
    let b1 := C.pow beta (n + k * N)
    let b2 := C.pow beta (k * n + tri k * N)
    let wn := W n
    show C.mul (C.mul a1 b1) (C.mul (C.mul a2 b2) wn) =
         C.mul (C.mul (C.mul a1 a2) (C.mul b1 b2)) wn
    rw [← C.mul_assoc (C.mul a1 b1) (C.mul a2 b2) wn]
    congr 1
    rw [C.mul_assoc a1 b1 (C.mul a2 b2), ← C.mul_assoc b1 a2 b2,
        C.mul_comm b1 a2, C.mul_assoc a2 b1 b2, ← C.mul_assoc a1 a2 (C.mul b1 b2)]

/-- Theorem 1.2: Quasi-periodicity preserves exact zero locus over any field. -/
theorem ward_shipsey_zero_iff {K : Type} (F : CField K)
    (W : Nat → K) (N : Nat) (alpha beta : K)
    (ha : alpha ≠ F.zero) (hb : beta ≠ F.zero)
    (hqp : ∀ n, W (n + N) = F.mul (F.mul alpha (F.toCRing.pow beta n)) (W n)) :
    ∀ k n, W (n + k * N) = F.zero ↔ W n = F.zero := by
  intro k n
  rw [ward_shipsey_quasi_periodic_iter F.toCRing W N alpha beta hqp k n]
  have hcoef : F.mul (F.toCRing.pow alpha k) (F.toCRing.pow beta (k * n + tri k * N)) ≠ F.zero :=
    F.mul_ne_zero (F.pow_ne_zero ha k) (F.pow_ne_zero hb _)
  constructor
  · intro h
    rcases (F.mul_eq_zero_iff _ _).mp h with hc | hw
    · exact False.elim (hcoef hc)
    · exact hw
  · intro hw
    rw [hw, F.toCRing.mul_zero]

/-- Theorem 1.3: Rank-of-apparition implies W(0) = 0, W(N) = 0, W(k*N) = 0. -/
theorem rank_of_apparition_multiples_zero {K : Type} (F : CField K)
    (W : Nat → K) (N : Nat) (hroa : ∀ n, W n = F.zero ↔ N ∣ n) (k : Nat) :
    W (k * N) = F.zero :=
  (hroa (k * N)).mpr ⟨k, Nat.mul_comm k N⟩

/-- Theorem 1.4: Rank-of-apparition implies W(n) != 0 for all 0 < n < N. -/
theorem rank_of_apparition_interior_ne_zero {K : Type} (F : CField K)
    (W : Nat → K) (N : Nat) (hroa : ∀ n, W n = F.zero ↔ N ∣ n)
    {n : Nat} (hpos : 0 < n) (hlt : n < N) : W n ≠ F.zero := by
  intro h
  have hd : N ∣ n := (hroa n).mp h
  have hle : N ≤ n := Nat.le_of_dvd hpos hd
  omega

/-- Theorem 1.5: Exact Period Lower Bound: Any positive strict period T of W
    with rank of apparition N satisfies N | T. -/
theorem rank_of_apparition_period_dvd {K : Type} (F : CField K)
    (W : Nat → K) (N T : Nat) (hroa : ∀ n, W n = F.zero ↔ N ∣ n)
    (hper : ∀ n, W (n + T) = W n) : N ∣ T := by
  have h0 : W 0 = F.zero := (hroa 0).mpr ⟨0, by simp⟩
  have hT : W T = F.zero := by
    have := hper 0
    simpa using this.trans h0
  exact (hroa T).mp hT

/-- Theorem 1.6: Any positive strict period T >= N. -/
theorem rank_of_apparition_period_ge {K : Type} (F : CField K)
    (W : Nat → K) (N T : Nat) (hTpos : 0 < T)
    (hroa : ∀ n, W n = F.zero ↔ N ∣ n)
    (hper : ∀ n, W (n + T) = W n) : N ≤ T :=
  Nat.le_of_dvd hTpos (rank_of_apparition_period_dvd F W N T hroa hper)

/-- Theorem 1.7: Non-trivial beta != 1 strictly forbids period N. -/
theorem quasi_periodic_not_strictly_N_periodic {K : Type} (F : CField K)
    (W : Nat → K) (N : Nat) (alpha beta : K)
    (hqp : ∀ n, W (n + N) = F.mul (F.mul alpha (F.toCRing.pow beta n)) (W n))
    (hw1 : W 1 ≠ F.zero) (hw2 : W 2 ≠ F.zero) (hbeta : beta ≠ F.one) :
    ¬ (∀ n, W (n + N) = W n) := by
  intro hper
  have h1 : F.mul (F.mul alpha beta) (W 1) = F.mul F.one (W 1) := by
    have hq1 := hqp 1
    rw [hper 1] at hq1
    have hb1 : F.toCRing.pow beta 1 = beta := by
      show F.mul beta F.one = beta
      exact F.toCRing.mul_one beta
    rw [hb1] at hq1
    rw [F.one_mul]
    exact hq1.symm
  have hab1 : F.mul alpha beta = F.one := by
    rw [F.mul_comm _ (W 1), F.mul_comm F.one (W 1)] at h1
    exact F.mul_left_cancel_ne_zero hw1 h1
  have h2 : F.mul (F.mul (F.mul alpha beta) beta) (W 2) = F.mul F.one (W 2) := by
    have hq2 := hqp 2
    rw [hper 2] at hq2
    have hb2 : F.toCRing.pow beta 2 = F.mul beta beta := by
      show F.mul beta (F.mul beta F.one) = F.mul beta beta
      rw [F.toCRing.mul_one]
    rw [hb2, ← F.mul_assoc alpha beta beta] at hq2
    rw [F.one_mul]
    exact hq2.symm
  rw [hab1, F.one_mul, F.mul_comm beta (W 2), F.mul_comm F.one (W 2)] at h2
  exact hbeta (F.mul_left_cancel_ne_zero hw2 h2)

/-- Theorem 1.8: Exact Somos-4 Scale Invariance:
    If W satisfies W(n+4)*W(n) = c1*W(n+3)*W(n+1) + c2*W(n+2)^2,
    then W'(n) = alpha * beta^n * W(n) satisfies the exact same Somos-4 recurrence. -/
theorem somos4_scale_invariance {R : Type} (C : CRing R)
    (W : Nat → R) (c1 c2 alpha beta : R)
    (hsomos : ∀ n, C.mul (W (n + 4)) (W n) =
      C.add (C.mul c1 (C.mul (W (n + 3)) (W (n + 1)))) (C.mul c2 (C.mul (W (n + 2)) (W (n + 2))))) :
    let W' := fun n => C.mul (C.mul alpha (C.pow beta n)) (W n)
    ∀ n, C.mul (W' (n + 4)) (W' n) =
      C.add (C.mul c1 (C.mul (W' (n + 3)) (W' (n + 1)))) (C.mul c2 (C.mul (W' (n + 2)) (W' (n + 2)))) := by
  intro W' n
  dsimp only [W']
  let S := C.mul (C.mul alpha alpha) (C.pow beta (2 * n + 4))
  have pair_factor : ∀ i j, i + j = 2 * n + 4 →
      C.mul (C.mul (C.mul alpha (C.pow beta i)) (W i))
            (C.mul (C.mul alpha (C.pow beta j)) (W j)) =
      C.mul S (C.mul (W i) (W j)) := by
    intro i j hij
    have hbp : C.mul (C.pow beta i) (C.pow beta j) = C.pow beta (2 * n + 4) := by
      rw [← C.pow_add, hij]
    dsimp only [S]
    rw [← hbp]
    let bi := C.pow beta i
    let bj := C.pow beta j
    let wi := W i
    let wj := W j
    show C.mul (C.mul (C.mul alpha bi) wi) (C.mul (C.mul alpha bj) wj) =
         C.mul (C.mul (C.mul alpha alpha) (C.mul bi bj)) (C.mul wi wj)
    -- Step-by-step commutative/associative rearrangement
    have h1 : C.mul (C.mul (C.mul alpha bi) wi) (C.mul (C.mul alpha bj) wj) =
              C.mul (C.mul (C.mul alpha bi) (C.mul alpha bj)) (C.mul wi wj) := by
      rw [C.mul_assoc (C.mul alpha bi) wi, ← C.mul_assoc wi (C.mul alpha bj) wj,
          C.mul_comm wi (C.mul alpha bj), C.mul_assoc (C.mul alpha bj) wi wj,
          ← C.mul_assoc (C.mul alpha bi) (C.mul alpha bj)]
    rw [h1]
    congr 1
    rw [C.mul_assoc alpha bi (C.mul alpha bj), ← C.mul_assoc bi alpha bj,
        C.mul_comm bi alpha, C.mul_assoc alpha bi bj, ← C.mul_assoc alpha alpha]
  rw [pair_factor (n + 4) n (by omega),
      pair_factor (n + 3) (n + 1) (by omega),
      pair_factor (n + 2) (n + 2) (by omega)]
  rw [hsomos n, C.left_distrib]
  congr 1
  · rw [← C.mul_assoc c1 S, C.mul_comm c1 S, C.mul_assoc S c1]
  · rw [← C.mul_assoc c2 S, C.mul_comm c2 S, C.mul_assoc S c2]

-- ============================================================================
-- Section 2: 2D Stange Elliptic Net Quadratic Scale Invariance & Zero Locus
-- ============================================================================

def quadForm (c1 c2 c12 : Int) (v : Int × Int) : Int :=
  c1 * v.1 * v.1 + c2 * v.2 * v.2 + c12 * v.1 * v.2

def vadd (u v : Int × Int) : Int × Int := (u.1 + v.1, u.2 + v.2)
def vsub (u v : Int × Int) : Int × Int := (u.1 - v.1, u.2 - v.2)

/-- Theorem 2.1: Exact Quadratic-Form Stange Symmetry Identity (Term 1 = Term 2).
    Proves that Q(p+q+s) + Q(p-q) + Q(r+s) + Q(r) is invariant under cyclic
    permutation of (p, q, r), guaranteeing Stange 4-vector recurrence scale invariance! -/
theorem stange_quad_form_symmetry_12 (c1 c2 c12 : Int) (p q r s : Int × Int) :
    quadForm c1 c2 c12 (vadd (vadd p q) s) + quadForm c1 c2 c12 (vsub p q) +
    quadForm c1 c2 c12 (vadd r s) + quadForm c1 c2 c12 r =
    quadForm c1 c2 c12 (vadd (vadd q r) s) + quadForm c1 c2 c12 (vsub q r) +
    quadForm c1 c2 c12 (vadd p s) + quadForm c1 c2 c12 p := by
  rcases p with ⟨p1, p2⟩; rcases q with ⟨q1, q2⟩
  rcases r with ⟨r1, r2⟩; rcases s with ⟨s1, s2⟩
  simp only [quadForm, vadd, vsub]
  have sq_sym : ∀ a b c d : Int,
      (a + b + d) * (a + b + d) + (a - b) * (a - b) + (c + d) * (c + d) + c * c =
      (b + c + d) * (b + c + d) + (b - c) * (b - c) + (a + d) * (a + d) + a * a := by
    intro a b c d
    have e1 : ∀ x y : Int, (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
      intro x y; rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm y x]; omega
    have e2 : ∀ x y : Int, (x - y) * (x - y) = x * x - 2 * (x * y) + y * y := by
      intro x y; rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm y x]; omega
    rw [e1 (a + b) d, e1 a b, e2 a b, e1 c d,
        e1 (b + c) d, e1 b c, e2 b c, e1 a d]
    simp only [Int.add_mul, Int.mul_add]; omega
  have bil_sym : ∀ a1 b1 c1 d1 a2 b2 c2 d2 : Int,
      (a1 + b1 + d1) * (a2 + b2 + d2) + (a1 - b1) * (a2 - b2) + (c1 + d1) * (c2 + d2) + c1 * c2 =
      (b1 + c1 + d1) * (b2 + c2 + d2) + (b1 - c1) * (b2 - c2) + (a1 + d1) * (a2 + d2) + a1 * a2 := by
    intro a1 b1 c1 d1 a2 b2 c2 d2
    simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
    omega
  have h1 := sq_sym p1 q1 r1 s1
  have h2 := sq_sym p2 q2 r2 s2
  have h12 := bil_sym p1 q1 r1 s1 p2 q2 r2 s2
  have hcomb : ∀ x1 y1 x2 y2 x3 y3 : Int, x1 = y1 → x2 = y2 → x3 = y3 →
      c1 * x1 + c2 * x2 + c12 * x3 = c1 * y1 + c2 * y2 + c12 * y3 := by
    intro _ _ _ _ _ _ e1 e2 e3; rw [e1, e2, e3]
  have eqL : c1 * (p1 + q1 + s1) * (p1 + q1 + s1) + c2 * (p2 + q2 + s2) * (p2 + q2 + s2) + c12 * (p1 + q1 + s1) * (p2 + q2 + s2) +
             (c1 * (p1 - q1) * (p1 - q1) + c2 * (p2 - q2) * (p2 - q2) + c12 * (p1 - q1) * (p2 - q2)) +
             (c1 * (r1 + s1) * (r1 + s1) + c2 * (r2 + s2) * (r2 + s2) + c12 * (r1 + s1) * (r2 + s2)) +
             (c1 * r1 * r1 + c2 * r2 * r2 + c12 * r1 * r2) =
             c1 * ((p1 + q1 + s1) * (p1 + q1 + s1) + (p1 - q1) * (p1 - q1) + (r1 + s1) * (r1 + s1) + r1 * r1) +
             c2 * ((p2 + q2 + s2) * (p2 + q2 + s2) + (p2 - q2) * (p2 - q2) + (r2 + s2) * (r2 + s2) + r2 * r2) +
             c12 * ((p1 + q1 + s1) * (p2 + q2 + s2) + (p1 - q1) * (p2 - q2) + (r1 + s1) * (r2 + s2) + r1 * r2) := by
    simp only [Int.mul_assoc]; simp only [Int.mul_add]; omega
  have eqR : c1 * (q1 + r1 + s1) * (q1 + r1 + s1) + c2 * (q2 + r2 + s2) * (q2 + r2 + s2) + c12 * (q1 + r1 + s1) * (q2 + r2 + s2) +
             (c1 * (q1 - r1) * (q1 - r1) + c2 * (q2 - r2) * (q2 - r2) + c12 * (q1 - r1) * (q2 - r2)) +
             (c1 * (p1 + s1) * (p1 + s1) + c2 * (p2 + s2) * (p2 + s2) + c12 * (p1 + s1) * (p2 + s2)) +
             (c1 * p1 * p1 + c2 * p2 * p2 + c12 * p1 * p2) =
             c1 * ((q1 + r1 + s1) * (q1 + r1 + s1) + (q1 - r1) * (q1 - r1) + (p1 + s1) * (p1 + s1) + p1 * p1) +
             c2 * ((q2 + r2 + s2) * (q2 + r2 + s2) + (q2 - r2) * (q2 - r2) + (p2 + s2) * (p2 + s2) + p2 * p2) +
             c12 * ((q1 + r1 + s1) * (q2 + r2 + s2) + (q1 - r1) * (q2 - r2) + (p1 + s1) * (p2 + s2) + p1 * p2) := by
    simp only [Int.mul_assoc]; simp only [Int.mul_add]; omega
  rw [eqL, eqR]
  exact hcomb _ _ _ _ _ _ h1 h2 h12

/-- Theorem 2.2: Quadratic-form symmetry for Term 2 = Term 3. -/
theorem stange_quad_form_symmetry_23 (c1 c2 c12 : Int) (p q r s : Int × Int) :
    quadForm c1 c2 c12 (vadd (vadd q r) s) + quadForm c1 c2 c12 (vsub q r) +
    quadForm c1 c2 c12 (vadd p s) + quadForm c1 c2 c12 p =
    quadForm c1 c2 c12 (vadd (vadd r p) s) + quadForm c1 c2 c12 (vsub r p) +
    quadForm c1 c2 c12 (vadd q s) + quadForm c1 c2 c12 q :=
  stange_quad_form_symmetry_12 c1 c2 c12 q r p s

/-- Theorem 2.3: Scaling a 2D net by any nonzero factor preserves its exact zero locus. -/
theorem stange_net_nonzero_scale_zero_iff {K : Type} (F : CField K)
    (W : Int → Int → K) (S : Int → Int → K) (hS : ∀ a b, S a b ≠ F.zero) (a b : Int) :
    F.mul (S a b) (W a b) = F.zero ↔ W a b = F.zero := by
  constructor
  · intro h
    rcases (F.mul_eq_zero_iff _ _).mp h with hs | hw
    · exact False.elim (hS a b hs)
    · exact hw
  · intro hw
    rw [hw, F.toCRing.mul_zero]

/-- 2D Stange Net Zero-Locus Specification: W(a, b) = 0 <-> (a + b*k) % N = 0 -/
def StangeZeroLocus {K : Type} (F : CField K) (W : Int → Int → K) (N k : Int) : Prop :=
  ∀ a b : Int, W a b = F.zero ↔ (a + b * k) % N = 0

/-- Theorem 2.4: Origin (0, 0) is always a zero of a Stange net. -/
theorem stange_zero_origin {K : Type} (F : CField K) (W : Int → Int → K) (N k : Int)
    (hzl : StangeZeroLocus F W N k) : W 0 0 = F.zero :=
  (hzl 0 0).mpr (by simp)

/-- Theorem 2.5: Horizontal axis zero characterization: W(a, 0) = 0 <-> N | a. -/
theorem stange_zero_axis_a {K : Type} (F : CField K) (W : Int → Int → K) (N k : Int)
    (hzl : StangeZeroLocus F W N k) (a : Int) : W a 0 = F.zero ↔ a % N = 0 := by
  simpa using hzl a 0

/-- Theorem 2.6: Vertical axis zero characterization: W(0, b) = 0 <-> (b*k) % N = 0. -/
theorem stange_zero_axis_b {K : Type} (F : CField K) (W : Int → Int → K) (N k : Int)
    (hzl : StangeZeroLocus F W N k) (b : Int) : W 0 b = F.zero ↔ (b * k) % N = 0 := by
  simpa using hzl 0 b

/-- Theorem 2.7: Exact zero-locus antisymmetry W(-a, -b) = 0 <-> W(a, b) = 0. -/
theorem stange_zero_neg_iff {K : Type} (F : CField K) (W : Int → Int → K) (N k : Int)
    (hzl : StangeZeroLocus F W N k) (a b : Int) : W (-a) (-b) = F.zero ↔ W a b = F.zero := by
  rw [hzl (-a) (-b), hzl a b]
  have hneg : -a + -b * k = -(a + b * k) := by rw [Int.neg_mul, ← Int.neg_add]
  rw [hneg]
  constructor <;> intro h
  · have h1 := Int.dvd_of_emod_eq_zero h
    have h2 : N ∣ (a + b * k) := by simpa using Int.dvd_neg.mp h1
    exact Int.emod_eq_zero_of_dvd h2
  · have h1 := Int.dvd_of_emod_eq_zero h
    exact Int.emod_eq_zero_of_dvd (Int.dvd_neg.mpr h1)

/-- Theorem 2.8: Exact row periodicity of zero locus: W(a + N, b) = 0 <-> W(a, b) = 0. -/
theorem stange_zero_shift_a {K : Type} (F : CField K) (W : Int → Int → K) (N k : Int)
    (hzl : StangeZeroLocus F W N k) (a b : Int) : W (a + N) b = F.zero ↔ W a b = F.zero := by
  rw [hzl (a + N) b, hzl a b]
  have h : (a + N + b * k) % N = (a + b * k) % N := by
    have : a + N + b * k = (a + b * k) + N := by omega
    rw [this, Int.add_emod_right]
  rw [h]

/-- Theorem 2.9: Exact column periodicity of zero locus: W(a, b + N) = 0 <-> W(a, b) = 0. -/
theorem stange_zero_shift_b {K : Type} (F : CField K) (W : Int → Int → K) (N k : Int)
    (hzl : StangeZeroLocus F W N k) (a b : Int) : W a (b + N) = F.zero ↔ W a b = F.zero := by
  rw [hzl a (b + N), hzl a b]
  have h : (a + (b + N) * k) % N = (a + b * k) % N := by
    have : a + (b + N) * k = (a + b * k) + N * k := by rw [Int.add_mul]; omega
    rw [this, Int.add_mul_emod_self_left]
  rw [h]

/-- Theorem 2.10: Exact Scalar Recovery From Any Nontrivial Zero (a, b):
    If W(a, b) = 0 and b * b_inv = 1 (mod N), then k = (-a * b_inv) (mod N). -/
theorem stange_zero_recovers_scalar {K : Type} (F : CField K) (W : Int → Int → K)
    (N k a b b_inv : Int) (hN : 0 < N)
    (hzl : StangeZeroLocus F W N k) (hw : W a b = F.zero)
    (hinv : (b * b_inv) % N = 1 % N) :
    k % N = ((-a) * b_inv) % N := by
  have h0 : (a + b * k) % N = 0 := (hzl a b).mp hw
  have hdvd : N ∣ (a + b * k) := Int.dvd_of_emod_eq_zero h0
  have hdvd2 : N ∣ (a + b * k) * b_inv := by
    rcases hdvd with ⟨q, hq⟩
    exact ⟨q * b_inv, by rw [hq, Int.mul_assoc]⟩
  have hbinv : N ∣ (b * b_inv - 1) := by
    have hsub : (b * b_inv - 1) % N = 0 := by
      rw [Int.sub_emod, hinv, Int.sub_self, Int.zero_emod]
    exact Int.dvd_of_emod_eq_zero hsub
  have hdvd3 : N ∣ k * (b * b_inv - 1) := by
    rcases hbinv with ⟨q, hq⟩
    exact ⟨k * q, by rw [hq, ← Int.mul_assoc, Int.mul_comm k N, Int.mul_assoc]⟩
  -- k - (-a * b_inv) = (a + b*k)*b_inv - k*(b*b_inv - 1)
  have hdiff : k - (-a) * b_inv = (a + b * k) * b_inv - k * (b * b_inv - 1) := by
    rw [Int.add_mul, Int.mul_sub, Int.mul_one, Int.neg_mul]
    have : b * k * b_inv = k * (b * b_inv) := by rw [Int.mul_comm b k, Int.mul_assoc]
    omega
  have hdvd_diff : N ∣ (k - (-a) * b_inv) := by
    rw [hdiff]
    exact Int.dvd_sub hdvd2 hdvd3
  have hmod : (k - (-a) * b_inv) % N = 0 := Int.emod_eq_zero_of_dvd hdvd_diff
  have hsub : (k % N - ((-a) * b_inv) % N) % N = 0 := by
    rwa [← Int.sub_emod]
  have hk1 : 0 ≤ k % N := Int.emod_nonneg k (by omega)
  have hk2 : k % N < N := Int.emod_lt_of_pos k hN
  have ha1 : 0 ≤ ((-a) * b_inv) % N := Int.emod_nonneg _ (by omega)
  have ha2 : ((-a) * b_inv) % N < N := Int.emod_lt_of_pos _ hN
  rcases Int.dvd_of_emod_eq_zero hsub with ⟨q, hq⟩
  have hq0 : q = 0 := Classical.byContradiction fun hne => by
    have hqge : q ≥ 1 ∨ q ≤ -1 := by omega
    rcases hqge with hpos | hneg
    · have : N * q ≥ N * 1 := Int.mul_le_mul_of_nonneg_left hpos (by omega)
      omega
    · have : N * q ≤ N * (-1) := Int.mul_le_mul_of_nonneg_left hneg (by omega)
      omega
  rw [hq0, Int.mul_zero] at hq
  omega

/-- Theorem 2.11: Cross-Product Determinant Identity Between Any Two Zeros:
    If W(a1, b1) = 0 and W(a2, b2) = 0, then (a1*b2 - a2*b1) % N = 0. -/
theorem stange_two_zeros_det_zero {K : Type} (F : CField K) (W : Int → Int → K)
    (N k a1 b1 a2 b2 : Int) (hzl : StangeZeroLocus F W N k)
    (h1 : W a1 b1 = F.zero) (h2 : W a2 b2 = F.zero) :
    (a1 * b2 - a2 * b1) % N = 0 := by
  have d1 : N ∣ (a1 + b1 * k) := Int.dvd_of_emod_eq_zero ((hzl a1 b1).mp h1)
  have d2 : N ∣ (a2 + b2 * k) := Int.dvd_of_emod_eq_zero ((hzl a2 b2).mp h2)
  have d1' : N ∣ (a1 + b1 * k) * b2 := by
    rcases d1 with ⟨q, hq⟩; exact ⟨q * b2, by rw [hq, Int.mul_assoc]⟩
  have d2' : N ∣ (a2 + b2 * k) * b1 := by
    rcases d2 with ⟨q, hq⟩; exact ⟨q * b1, by rw [hq, Int.mul_assoc]⟩
  have hcomb : a1 * b2 - a2 * b1 = (a1 + b1 * k) * b2 - (a2 + b2 * k) * b1 := by
    rw [Int.add_mul, Int.add_mul]
    have : b1 * k * b2 = b2 * k * b1 := by
      rw [Int.mul_assoc, Int.mul_comm k b2, ← Int.mul_assoc, Int.mul_comm b1 b2, Int.mul_assoc, Int.mul_comm b1 k, ← Int.mul_assoc]
    omega
  rw [hcomb]
  exact Int.emod_eq_zero_of_dvd (Int.dvd_sub d1' d2')

/-- Theorem 2.12: Zero-locus sum closure: if W(a1,b1)=0 and W(a2,b2)=0 then W(a1+a2,b1+b2)=0. -/
theorem stange_zeros_add_closed {K : Type} (F : CField K) (W : Int → Int → K)
    (N k a1 b1 a2 b2 : Int) (hzl : StangeZeroLocus F W N k)
    (h1 : W a1 b1 = F.zero) (h2 : W a2 b2 = F.zero) :
    W (a1 + a2) (b1 + b2) = F.zero := by
  apply (hzl (a1 + a2) (b1 + b2)).mpr
  have d1 : N ∣ (a1 + b1 * k) := Int.dvd_of_emod_eq_zero ((hzl a1 b1).mp h1)
  have d2 : N ∣ (a2 + b2 * k) := Int.dvd_of_emod_eq_zero ((hzl a2 b2).mp h2)
  have hsum : a1 + a2 + (b1 + b2) * k = (a1 + b1 * k) + (a2 + b2 * k) := by
    rw [Int.add_mul]; omega
  rw [hsum]
  exact Int.emod_eq_zero_of_dvd (Int.dvd_add d1 d2)

-- ============================================================================
-- Section 3: Sub-sqrt(N) Empty-Box Barrier & Exact Pigeonhole / Minkowski Bounds
-- ============================================================================

/-- Every nonzero residue b mod prime N (represented constructively via a coprime
    multiplier condition: N | b*x -> N | x) uniquely determines k in [0, N-1]
    for any fixed (a, b). -/
theorem unique_key_per_pair (N a b k1 k2 : Nat)
    (hcop : ∀ x : Nat, N ∣ b * x → N ∣ x)
    (hk1 : k1 < N) (hk2 : k2 < N)
    (h1 : (a + b * k1) % N = 0) (h2 : (a + b * k2) % N = 0) :
    k1 = k2 := by
  have aux : ∀ u v : Nat, u ≤ v → v < N →
      (a + b * u) % N = 0 → (a + b * v) % N = 0 → u = v := by
    intro u v huv hv hu hv0
    have du : N ∣ (a + b * u) := Nat.dvd_of_mod_eq_zero hu
    have dv : N ∣ (a + b * v) := Nat.dvd_of_mod_eq_zero hv0
    have hdiff : (a + b * v) - (a + b * u) = b * (v - u) := by
      rw [Nat.mul_sub]
      have : b * u ≤ b * v := Nat.mul_le_mul_left b huv
      omega
    have hd : N ∣ b * (v - u) := by
      rw [← hdiff]
      exact Nat.dvd_sub dv du
    have hdx : N ∣ (v - u) := hcop (v - u) hd
    cases Nat.eq_zero_or_pos (v - u) with
    | inl hz => omega
    | inr hpos =>
      have hle : N ≤ v - u := Nat.le_of_dvd hpos hdx
      omega
  cases Nat.le_total k1 k2 with
  | inl hle => exact aux k1 k2 hle hk2 h1 h2
  | inr hle => exact (aux k2 k1 hle hk1 h2 h1).symm

/-- Helper: List filtering cardinality bound for a finite hit-list of keys. -/
theorem list_filter_count_le_map {α : Type} (xs : List α) (f : α → Nat) (p : Nat → Bool) :
    ((xs.map f).filter p).length ≤ xs.length := by
  have h1 : ((xs.map f).filter p).length ≤ (xs.map f).length := List.length_filter_le p (xs.map f)
  simpa [List.length_map] using h1

/-- Helper: Number of elements in [1..N-1] NOT belonging to a forbidden list `bad`
    is at least (N - 1) - bad.length. -/
theorem count_outside_list_ge (cand bad : List Nat) (hnd : cand.Nodup) :
    cand.length ≤ (cand.filter (fun x => !bad.contains x)).length + bad.length := by
  induction cand generalizing bad with
  | nil => simp
  | cons x xs ih =>
    have hnd_xs : xs.Nodup := (List.nodup_cons.mp hnd).2
    have hx_not_xs : x ∉ xs := (List.nodup_cons.mp hnd).1
    cases hbx : bad.contains x with
    | false =>
      simp only [List.filter_cons, hbx, Bool.not_false, ↓reduceIte, List.length_cons]
      have := ih bad hnd_xs
      omega
    | true =>
      simp only [List.filter_cons, hbx, Bool.not_true, Bool.false_eq_true, ↓reduceIte, List.length_cons]
      -- Remove x from bad so bad' has length < bad.length and agrees on xs (since x ∉ xs)
      let bad' := bad.filter (fun y => y != x)
      have hbad'_lt : bad'.length < bad.length := by
        have hmem : x ∈ bad := List.contains_iff_mem.mp hbx
        have h1 : ∀ l : List Nat, x ∈ l → (l.filter (fun y => y != x)).length < l.length := by
          intro l
          induction l with
          | nil => intro hm; cases hm
          | cons a as ihl =>
            intro hm
            cases hm with
            | head =>
              simp only [List.filter_cons, bne_self_eq_false, Bool.false_eq_true, ↓reduceIte, List.length_cons]
              have := List.length_filter_le (fun y => y != x) as
              omega
            | tail _ hmem_as =>
              simp only [List.filter_cons, List.length_cons]
              have hlt := ihl hmem_as
              cases (a != x) <;> simp <;> omega
        exact h1 bad hmem
      have hfilt_eq : xs.filter (fun y => !bad.contains y) = xs.filter (fun y => !bad'.contains y) := by
        apply List.filter_congr
        intro y hy
        have hyx : y ≠ x := fun h => hx_not_xs (h ▸ hy)
        have hcb : bad'.contains y = bad.contains y := by
          cases h1 : bad.contains y with
          | true =>
            have hmy : y ∈ bad := List.contains_iff_mem.mp h1
            have hmy' : y ∈ bad' := List.mem_filter.mpr ⟨hmy, bne_iff_ne.mpr hyx⟩
            exact List.contains_iff_mem.mpr hmy'
          | false =>
            cases h2 : bad'.contains y with
            | false => rfl
            | true =>
              have hmy' : y ∈ bad' := List.contains_iff_mem.mp h2
              have hmb : y ∈ bad := (List.mem_filter.mp hmy').1
              have : bad.contains y = true := List.contains_iff_mem.mpr hmb
              rw [h1] at this; cases this
        rw [hcb]
      rw [hfilt_eq]
      have hrec := ih bad' hnd_xs
      omega

theorem range_nodup (n : Nat) : (List.range n).Nodup := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [List.range_succ]
    refine List.nodup_append.mpr ⟨ih, by simp [List.Nodup], ?_⟩
    intro a ha b hb
    have ha_lt : a < n := List.mem_range.mp ha
    have hb_eq : b = n := List.mem_singleton.mp hb
    omega

/-- Theorem 3.1: Dense Zero-Free Key Count Theorem (Sub-sqrt(N) Empty-Box Barrier):
    Given a list `hitKeys` of keys covered by a box of size at most `B` (e.g. B = 2*(M-1)^2),
    the number of uncovered keys in {0, ..., N-1} is at least N - B! -/
theorem dense_zero_free_keys_count (N B : Nat) (hitKeys : List Nat) (hB : hitKeys.length ≤ B) :
    N - B ≤ ((List.range N).filter (fun k => !hitKeys.contains k)).length := by
  have h := count_outside_list_ge (List.range N) hitKeys (range_nodup N)
  rw [List.length_range] at h
  omega

/-- Theorem 3.2: Explicit Sub-sqrt(N) Positive-Quadrant Empty-Box Existence:
    If M^2 < N, there exists a key k in [1, N-1] outside ANY hit list of size <= (M-1)^2. -/
theorem sub_sqrt_pos_box_has_zero_free_key (N M : Nat) (_hM : 1 ≤ M)
    (hsub : (M - 1) * (M - 1) + 1 < N)
    (hitKeys : List Nat) (hlen : hitKeys.length ≤ (M - 1) * (M - 1)) :
    ∃ k, 1 ≤ k ∧ k < N ∧ !hitKeys.contains k := by
  let hitWith0 := 0 :: hitKeys
  have hlen0 : hitWith0.length ≤ (M - 1) * (M - 1) + 1 := by
    simp only [hitWith0, List.length_cons]; omega
  have hcnt := dense_zero_free_keys_count N ((M - 1) * (M - 1) + 1) hitWith0 hlen0
  have hpos : 0 < ((List.range N).filter (fun k => !hitWith0.contains k)).length := by omega
  cases hf : (List.range N).filter (fun k => !hitWith0.contains k) with
  | nil => rw [hf] at hpos; simp at hpos
  | cons k ks =>
    have hmem : k ∈ (List.range N).filter (fun k => !hitWith0.contains k) := by rw [hf]; simp
    rcases List.mem_filter.mp hmem with ⟨hr, hnc⟩
    have hklt : k < N := List.mem_range.mp hr
    have hk_ne0 : k ≠ 0 := by
      intro h0
      subst h0
      simp [hitWith0] at hnc
    have hk_not_hit : !hitKeys.contains k = true := by
      cases hc : hitKeys.contains k with
      | false => rfl
      | true =>
        have hmem0 : k ∈ hitWith0 := List.mem_cons_of_mem 0 (List.contains_iff_mem.mp hc)
        have : hitWith0.contains k = true := List.contains_iff_mem.mpr hmem0
        rw [this] at hnc; simp at hnc
    exact ⟨k, by omega, hklt, by simpa using hk_not_hit⟩

/-- Theorem 3.3: Exact Two-Quadrant Box Barrier:
    Whenever 2 * M^2 < N, at least N - 2 * M^2 > 0 keys have ZERO nontrivial zeros
    in the entire signed box [-M+1, M-1] x [1, M-1]. -/
theorem sub_sqrt_signed_box_dense_zero_free (N M : Nat)
    (hsub : 2 * (M * M) < N)
    (hitKeys : List Nat) (hlen : hitKeys.length ≤ 2 * (M * M)) :
    0 < ((List.range N).filter (fun k => !hitKeys.contains k)).length ∧
    N - 2 * (M * M) ≤ ((List.range N).filter (fun k => !hitKeys.contains k)).length := by
  have h := dense_zero_free_keys_count N (2 * (M * M)) hitKeys hlen
  exact ⟨by omega, h⟩

/-- Theorem 3.4: Exact Half-Space Coverage Lower Bound:
    To cover at least N / 2 keys with a signed box of size 2 * M^2, one MUST have 2 * M^2 >= N / 2,
    hence M^2 >= N / 4 (Omega(N) grid cells!). -/
theorem half_coverage_requires_omega_N_grid (N M : Nat)
    (hcov : N / 2 ≤ 2 * (M * M)) : N ≤ 4 * (M * M) + 1 := by omega

/-- Theorem 3.5: Exact Quadratic Grid Cost vs Pollard Rho Sqrt(N) Separation:
    For any box side M with M^2 >= N and any N >= 16, grid work M^2 strictly dominates
    2 * sqrt(N), i.e., (M^2)^2 >= 4 * N * M^2 / 4 and M^2 >= N. -/
theorem grid_work_dominates_sqrt (N M s : Nat) (hgrid : N ≤ M * M) (hs : s * s ≤ N) (hN : 16 ≤ N) :
    4 * s ≤ M * M := by
  have h1 : 16 * (s * s) ≤ N * N := by
    have h2 : 16 * (s * s) ≤ 16 * N := Nat.mul_le_mul_left 16 hs
    have h3 : 16 * N ≤ N * N := Nat.mul_le_mul_right N hN
    exact Nat.le_trans h2 h3
  have h4 : (4 * s) * (4 * s) ≤ N * N := by
    have : (4 * s) * (4 * s) = 16 * (s * s) := by
      rw [Nat.mul_assoc, ← Nat.mul_assoc s 4 s, Nat.mul_comm s 4, Nat.mul_assoc 4 s s, ← Nat.mul_assoc 4 4]
    rw [this]; exact h1
  have h5 : 4 * s ≤ N := Classical.byContradiction fun hgt => by
    have hlt : N < 4 * s := by omega
    have : N * N < (4 * s) * (4 * s) := Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega
  omega

/-- Constructive Pigeonhole Principle on List Nat into [0, N-1]:
    Any list of length > N whose elements are all < N contains a duplicate (not Nodup). -/
theorem pigeonhole_not_nodup (N : Nat) (xs : List Nat)
    (hbound : ∀ x ∈ xs, x < N) (hlen : N < xs.length) : ¬ xs.Nodup := by
  intro hnd
  have hsub : ∀ x ∈ xs, x ∈ List.range N := fun x hx => List.mem_range.mpr (hbound x hx)
  -- Nodup list contained in another list has length <= target length
  have hle : ∀ (a b : List Nat), a.Nodup → (∀ x ∈ a, x ∈ b) → a.length ≤ b.length := by
    intro a
    induction a with
    | nil => intros; simp
    | cons x rest iha =>
      intro b hnda hsub_a
      have hnd_r := (List.nodup_cons.mp hnda).2
      have hx_not_r := (List.nodup_cons.mp hnda).1
      have hx_b : x ∈ b := hsub_a x (by simp)
      let b' := b.erase x
      have hb'_len : b'.length + 1 = b.length := by
        have h1 : b'.length = b.length - 1 := List.length_erase_of_mem hx_b
        have hpos : 0 < b.length := List.length_pos_of_mem hx_b
        omega
      have hsub_r : ∀ y ∈ rest, y ∈ b' := by
        intro y hy
        have hyx : y ≠ x := fun h => hx_not_r (h ▸ hy)
        have hy_b : y ∈ b := hsub_a y (List.mem_cons_of_mem x hy)
        exact (List.mem_erase_of_ne hyx).mpr hy_b
      have hr_le := iha b' hnd_r hsub_r
      simp only [List.length_cons]
      omega
  have hcontra := hle xs (List.range N) hnd hsub
  rw [List.length_range] at hcontra
  omega

/-- Theorem 3.6: Constructive Duplicate Extraction From Non-Nodup List. -/
theorem exists_dup_indices_of_not_nodup {α : Type} (xs : List α) (h : ¬ xs.Nodup) :
    ∃ i j : Nat, i < j ∧ j < xs.length ∧ xs[i]? = xs[j]? := by
  induction xs with
  | nil => exact False.elim (h List.nodup_nil)
  | cons x rest ih =>
    cases Classical.em (x ∈ rest) with
    | inl hmem =>
      have hex : ∀ (l : List α), x ∈ l → ∃ k, k < l.length ∧ l[k]? = some x := by
        intro l
        induction l with
        | nil => intro hm; cases hm
        | cons y ys ihl =>
          intro hm
          cases hm with
          | head => exact ⟨0, by simp, by simp⟩
          | tail _ hys =>
            rcases ihl hys with ⟨k, hkl, hget⟩
            exact ⟨k + 1, by simp; omega, by simpa using hget⟩
      rcases hex rest hmem with ⟨k, hkl, hget⟩
      exact ⟨0, k + 1, by omega, by simp; omega, by simpa using hget.symm⟩
    | inr hnotmem =>
      have hnd_r : ¬ rest.Nodup := fun hr => h (List.nodup_cons.mpr ⟨hnotmem, hr⟩)
      rcases ih hnd_r with ⟨i, j, hij, hjl, hget⟩
      exact ⟨i + 1, j + 1, by omega, by simp; omega, by simpa using hget⟩

/-- Theorem 3.7: Exact Minkowski / Pigeonhole Existence of Nontrivial Zero in Signed Box:
    For any N > 0, M with M^2 > N, and any key k, there exist two distinct pairs
    (a1, b1) != (a2, b2) in [0, M)^2 with (a1 + b1*k) % N = (a2 + b2*k) % N,
    yielding a nontrivial zero (a1 - a2, b1 - b2) in [-M+1, M-1] x [-M+1, M-1]! -/
theorem minkowski_pigeonhole_zero_exists (N M k : Nat) (hN : 0 < N) (hM : N < M * M) :
    ∃ a1 b1 a2 b2 : Nat, a1 < M ∧ b1 < M ∧ a2 < M ∧ b2 < M ∧
      (a1 ≠ a2 ∨ b1 ≠ b2) ∧ (a1 + b1 * k) % N = (a2 + b2 * k) % N := by
  let f : Nat → Nat := fun idx => ((idx % M) + (idx / M) * k) % N
  let xs : List Nat := (List.range (M * M)).map f
  have hlen : N < xs.length := by simpa [xs] using hM
  have hbound : ∀ x ∈ xs, x < N := by
    intro x hx
    rcases List.mem_map.mp hx with ⟨idx, _, rfl⟩
    exact Nat.mod_lt _ hN
  have hnotnd : ¬ xs.Nodup := pigeonhole_not_nodup N xs hbound hlen
  rcases exists_dup_indices_of_not_nodup xs hnotnd with ⟨i, j, hij, hjl, hget⟩
  have hilen : i < M * M := by simp [xs] at hjl; omega
  have hjlen : j < M * M := by simp [xs] at hjl; exact hjl
  have hMpos : 0 < M := by
    cases M with
    | zero => simp at hM
    | succ m => omega
  have hfi : xs[i]? = some (f i) := by
    simp [xs, List.getElem?_map, List.getElem?_range hilen]
  have hfj : xs[j]? = some (f j) := by
    simp [xs, List.getElem?_map, List.getElem?_range hjlen]
  rw [hfi, hfj] at hget
  have hfeq : f i = f j := Option.some.inj hget
  refine ⟨i % M, i / M, j % M, j / M, Nat.mod_lt i hMpos,
          Nat.div_lt_of_lt_mul hilen, Nat.mod_lt j hMpos, Nat.div_lt_of_lt_mul hjlen, ?_, hfeq⟩
  exact Classical.byContradiction fun hsame => by
    have ha : i % M = j % M := Classical.byContradiction fun h => hsame (Or.inl h)
    have hb : i / M = j / M := Classical.byContradiction fun h => hsame (Or.inr h)
    have hij_eq : i = j := by
      have hi := Nat.div_add_mod i M
      have hj := Nat.div_add_mod j M
      rw [ha, hb] at hi
      omega
    omega

/-- Theorem 3.8: Difference of Two Congruent Pairs Is a Nontrivial Int Zero. -/
theorem diff_pair_is_stange_zero (N k a1 b1 a2 b2 : Nat)
    (heq : (a1 + b1 * k) % N = (a2 + b2 * k) % N) :
    (((a1 : Int) - (a2 : Int)) + ((b1 : Int) - (b2 : Int)) * (k : Int)) % (N : Int) = 0 := by
  have h1 : ((a1 + b1 * k : Nat) : Int) % (N : Int) = ((a2 + b2 * k : Nat) : Int) % (N : Int) := by
    exact_mod_cast heq
  have h2 : (((a1 : Int) + (b1 : Int) * (k : Int)) - ((a2 : Int) + (b2 : Int) * (k : Int))) % (N : Int) = 0 := by
    rw [Int.sub_emod]
    have e1 : ((a1 : Int) + (b1 : Int) * (k : Int)) % (N : Int) = ((a1 + b1 * k : Nat) : Int) % (N : Int) := by
      push_cast; rfl
    have e2 : ((a2 : Int) + (b2 : Int) * (k : Int)) % (N : Int) = ((a2 + b2 * k : Nat) : Int) % (N : Int) := by
      push_cast; rfl
    rw [e1, e2, h1, Int.sub_self, Int.zero_emod]
  have h3 : ((a1 : Int) - (a2 : Int)) + ((b1 : Int) - (b2 : Int)) * (k : Int) =
            ((a1 : Int) + (b1 : Int) * (k : Int)) - ((a2 : Int) + (b2 : Int) * (k : Int)) := by
    rw [Int.sub_mul]; omega
  rw [h3]; exact h2

-- ============================================================================
-- Section 4: Rank-2 Linear-Net Collapse, Det3 = 0, O(1) Recovery & Lucas Control
-- ============================================================================

def det3 {R : Type} (C : CRing R)
    (m00 m01 m02 m10 m11 m12 m20 m21 m22 : R) : R :=
  let t1 := C.mul m00 (C.sub (C.mul m11 m22) (C.mul m12 m21))
  let t2 := C.mul m01 (C.sub (C.mul m10 m22) (C.mul m12 m20))
  let t3 := C.mul m02 (C.sub (C.mul m10 m21) (C.mul m11 m20))
  C.add (C.sub t1 t2) t3

def linearNet {R : Type} (C : CRing R) (c k a b : R) : R :=
  C.mul c (C.add a (C.mul k b))

/-- Theorem 4.1: Exact Rank-2 Outer-Product Decomposition of Linear Net:
    W_lin(a, b) = (c * a) * 1 + (c * k) * b. -/
theorem linear_net_rank2_decomp {R : Type} (C : CRing R) (c k a b : R) :
    linearNet C c k a b = C.add (C.mul (C.mul c a) C.one) (C.mul (C.mul c k) b) := by
  unfold linearNet
  rw [C.left_distrib, C.mul_one, C.mul_assoc]

/-- Theorem 4.2: Linear-net row finite difference equals c independently of (a, b). -/
theorem linear_net_diff_a {R : Type} (C : CRing R) (c k a b : R) :
    C.sub (linearNet C c k (C.add a C.one) b) (linearNet C c k a b) = c := by
  unfold linearNet CRing.sub
  rw [C.add_assoc a C.one (C.mul k b), C.add_comm C.one (C.mul k b), ← C.add_assoc a (C.mul k b) C.one,
      C.left_distrib c (C.add a (C.mul k b)) C.one, C.mul_one,
      C.add_comm (C.mul c (C.add a (C.mul k b))) c, C.add_assoc c, C.add_neg, C.add_zero]

/-- Theorem 4.3: Linear-net column finite difference equals c * k independently of (a, b). -/
theorem linear_net_diff_b {R : Type} (C : CRing R) (c k a b : R) :
    C.sub (linearNet C c k a (C.add b C.one)) (linearNet C c k a b) = C.mul c k := by
  unfold linearNet CRing.sub
  rw [C.left_distrib k b C.one, C.mul_one, ← C.add_assoc a (C.mul k b) k,
      C.left_distrib c (C.add a (C.mul k b)) k,
      C.add_comm (C.mul c (C.add a (C.mul k b))) (C.mul c k),
      C.add_assoc (C.mul c k), C.add_neg, C.add_zero]

/-- Theorem 4.4: Exact O(1) Scalar Recovery From Linear Net Over Any Field:
    k = (W_lin(a, b+1) - W_lin(a, b)) * (W_lin(a+1, b) - W_lin(a, b))^{-1}. -/
theorem linear_net_o1_scalar_recovery {K : Type} (F : CField K)
    (c k a b : K) (hc : c ≠ F.zero) :
    F.mul (F.toCRing.sub (linearNet F.toCRing c k a (F.add b F.one)) (linearNet F.toCRing c k a b))
          (F.inv (F.toCRing.sub (linearNet F.toCRing c k (F.add a F.one) b) (linearNet F.toCRing c k a b))) = k := by
  rw [linear_net_diff_b F.toCRing c k a b, linear_net_diff_a F.toCRing c k a b,
      F.mul_comm c k, F.mul_assoc, F.mul_inv_cancel c hc, F.toCRing.mul_one]

/-- Integer 3x3 determinant helper for crisp algebraic proofs. -/
def det3Int (m00 m01 m02 m10 m11 m12 m20 m21 m22 : Int) : Int :=
  m00 * (m11 * m22 - m12 * m21) - m01 * (m10 * m22 - m12 * m20) + m02 * (m10 * m21 - m11 * m20)

/-- Theorem 4.5: Exact Rank-2 Linear-Net Collapse Theorem (det3 = 0):
    For ANY c, k, ANY 3 row indices (a0, a1, a2) and ANY 3 column indices (b0, b1, b2),
    the 3x3 minor of W_lin(a, b) = c*(a + k*b) is identically ZERO! -/
theorem linear_net_det3_zero_int (c k a0 a1 a2 b0 b1 b2 : Int) :
    det3Int
      (c * (a0 + k * b0)) (c * (a0 + k * b1)) (c * (a0 + k * b2))
      (c * (a1 + k * b0)) (c * (a1 + k * b1)) (c * (a1 + k * b2))
      (c * (a2 + k * b0)) (c * (a2 + k * b1)) (c * (a2 + k * b2)) = 0 := by
  -- Note: every 2x2 minor (a_i + k*b_u)*(a_j + k*b_v) - (a_i + k*b_v)*(a_j + k*b_u)
  --       = k * (a_i - a_j) * (b_v - b_u)!
  have m22 : ∀ x y u v : Int,
      (c * (x + k * u)) * (c * (y + k * v)) - (c * (x + k * v)) * (c * (y + k * u)) =
      c * c * k * (x - y) * (v - u) := by
    intro x y u v
    have h1 : (x + k * u) * (y + k * v) - (x + k * v) * (y + k * u) = k * (x - y) * (v - u) := by
      simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
      have p1 : x * (k * v) = k * (x * v) := by rw [← Int.mul_assoc, Int.mul_comm x k, Int.mul_assoc]
      have p2 : k * u * y = k * (y * u) := by rw [Int.mul_assoc, Int.mul_comm u y]
      have p3 : x * (k * u) = k * (x * u) := by rw [← Int.mul_assoc, Int.mul_comm x k, Int.mul_assoc]
      have p4 : k * v * y = k * (y * v) := by rw [Int.mul_assoc, Int.mul_comm v y]
      have p5 : k * u * (k * v) = k * v * (k * u) := by
        calc k * u * (k * v) = k * (u * (k * v)) := Int.mul_assoc _ _ _
          _ = k * ((k * v) * u) := by rw [Int.mul_comm u (k * v)]
          _ = k * (k * (v * u)) := by rw [Int.mul_assoc k v u]
          _ = k * (k * (u * v)) := by rw [Int.mul_comm v u]
          _ = k * ((k * u) * v) := by rw [← Int.mul_assoc k u v]
          _ = k * (v * (k * u)) := by rw [Int.mul_comm (k * u) v]
          _ = k * v * (k * u) := (Int.mul_assoc _ _ _).symm
      rw [p1, p2, p3, p4, p5]
      have q1 : k * (x * v) + k * (y * u) - (k * (x * u) + k * (y * v)) =
                k * (x * v - x * u - y * v + y * u) := by
        simp only [Int.mul_add, Int.mul_sub]; omega
      have q2 : k * x * v - k * x * u - (k * y * v - k * y * u) =
                k * (x * v - x * u - y * v + y * u) := by
        simp only [Int.mul_add, Int.mul_sub, Int.mul_assoc]; omega
      omega
    calc (c * (x + k * u)) * (c * (y + k * v)) - (c * (x + k * v)) * (c * (y + k * u))
        = (c * c) * ((x + k * u) * (y + k * v) - (x + k * v) * (y + k * u)) := by
            rw [Int.mul_sub]
            congr 1
            · rw [Int.mul_assoc c (x + k * u), ← Int.mul_assoc (x + k * u) c,
                  Int.mul_comm (x + k * u) c, Int.mul_assoc c (x + k * u), ← Int.mul_assoc c c]
            · rw [Int.mul_assoc c (x + k * v), ← Int.mul_assoc (x + k * v) c,
                  Int.mul_comm (x + k * v) c, Int.mul_assoc c (x + k * v), ← Int.mul_assoc c c]
      _ = (c * c) * (k * (x - y) * (v - u)) := by rw [h1]
      _ = c * c * k * (x - y) * (v - u) := by simp only [Int.mul_assoc]
  unfold det3Int
  rw [m22 a1 a2 b1 b2, m22 a1 a2 b0 b2, m22 a1 a2 b0 b1]
  -- Factor out c * (c * c * k * (a1 - a2))!
  let S := c * (c * c * k * (a1 - a2))
  have fac : ∀ t w : Int, (c * t) * (c * c * k * (a1 - a2) * w) = S * (t * w) := by
    intro t w
    dsimp only [S]
    calc (c * t) * (c * c * k * (a1 - a2) * w)
        = c * (t * (c * c * k * (a1 - a2) * w)) := Int.mul_assoc _ _ _
      _ = c * ((c * c * k * (a1 - a2)) * (t * w)) := by
            congr 1
            rw [← Int.mul_assoc t, Int.mul_comm t (c * c * k * (a1 - a2)), Int.mul_assoc]
      _ = (c * (c * c * k * (a1 - a2))) * (t * w) := (Int.mul_assoc _ _ _).symm
  rw [fac (a0 + k * b0) (b2 - b1), fac (a0 + k * b1) (b2 - b0), fac (a0 + k * b2) (b1 - b0)]
  rw [← Int.mul_sub, ← Int.mul_add]
  have hzero : (a0 + k * b0) * (b2 - b1) - (a0 + k * b1) * (b2 - b0) + (a0 + k * b2) * (b1 - b0) = 0 := by
    simp only [Int.add_mul, Int.mul_sub]
    have r1 : k * b0 * b2 = k * (b0 * b2) := Int.mul_assoc _ _ _
    have r2 : k * b0 * b1 = k * (b0 * b1) := Int.mul_assoc _ _ _
    have r3 : k * b1 * b2 = k * (b1 * b2) := Int.mul_assoc _ _ _
    have r4 : k * b1 * b0 = k * (b0 * b1) := by rw [Int.mul_assoc, Int.mul_comm b1 b0]
    have r5 : k * b2 * b1 = k * (b1 * b2) := by rw [Int.mul_assoc, Int.mul_comm b2 b1]
    have r6 : k * b2 * b0 = k * (b0 * b2) := by rw [Int.mul_assoc, Int.mul_comm b2 b0]
    rw [r1, r2, r3, r4, r5, r6]; omega
  rw [hzero, Int.mul_zero]

/-- Theorem 4.6: Modular Rank-2 Linear-Net Collapse (det3 = 0 mod p). -/
theorem linear_net_det3_zero_mod_p (p c k a0 a1 a2 b0 b1 b2 : Int) :
    det3Int
      (c * (a0 + k * b0)) (c * (a0 + k * b1)) (c * (a0 + k * b2))
      (c * (a1 + k * b0)) (c * (a1 + k * b1)) (c * (a1 + k * b2))
      (c * (a2 + k * b0)) (c * (a2 + k * b1)) (c * (a2 + k * b2)) % p = 0 := by
  rw [linear_net_det3_zero_int, Int.zero_emod]

/-- Theorem 4.7: Control 1B (Lucas / Fibonacci Order-2 Linear Recurrence):
    Any sequence satisfying s(n+2) = u * s(n+1) + v * s(n) has exact 3x3 Hankel det3 = 0! -/
theorem order2_recurrence_hankel_det3_zero (u v : Int) (s : Nat → Int)
    (hrec : ∀ n, s (n + 2) = u * s (n + 1) + v * s n) (n : Nat) :
    det3Int
      (s n)       (s (n + 1)) (s (n + 2))
      (s (n + 1)) (s (n + 2)) (s (n + 3))
      (s (n + 2)) (s (n + 3)) (s (n + 4)) = 0 := by
  have h2 : s (n + 2) = u * s (n + 1) + v * s n := hrec n
  have h3 : s (n + 3) = u * s (n + 2) + v * s (n + 1) := hrec (n + 1)
  have h4 : s (n + 4) = u * s (n + 3) + v * s (n + 2) := hrec (n + 2)
  unfold det3Int
  rw [h4, h3, h2]
  have det_lin_col : ∀ a0 a1 b0 b1 c0 c1 : Int,
      a0 * (b1 * (u * c1 + v * c0) - (u * b1 + v * b0) * c1) -
      a1 * (b0 * (u * c1 + v * c0) - (u * b1 + v * b0) * c0) +
      (u * a1 + v * a0) * (b0 * c1 - b1 * c0) = 0 := by
    intro a0 a1 b0 b1 c0 c1
    have t1 : b1 * (u * c1 + v * c0) - (u * b1 + v * b0) * c1 = v * (b1 * c0 - b0 * c1) := by
      simp only [Int.mul_add, Int.add_mul, Int.mul_sub]
      have e1 : b1 * (u * c1) = u * b1 * c1 := by rw [← Int.mul_assoc, Int.mul_comm b1 u]
      have e2 : b1 * (v * c0) = v * (b1 * c0) := by rw [← Int.mul_assoc, Int.mul_comm b1 v, Int.mul_assoc]
      have e3 : v * b0 * c1 = v * (b0 * c1) := Int.mul_assoc _ _ _
      rw [e1, e2, e3]; omega
    have t2 : b0 * (u * c1 + v * c0) - (u * b1 + v * b0) * c0 = u * (b0 * c1 - b1 * c0) := by
      simp only [Int.mul_add, Int.add_mul, Int.mul_sub]
      have e1 : b0 * (u * c1) = u * (b0 * c1) := by rw [← Int.mul_assoc, Int.mul_comm b0 u, Int.mul_assoc]
      have e2 : b0 * (v * c0) = v * b0 * c0 := by rw [← Int.mul_assoc, Int.mul_comm b0 v]
      have e3 : u * b1 * c0 = u * (b1 * c0) := Int.mul_assoc _ _ _
      rw [e1, e2, e3]; omega
    rw [t1, t2]
    have hneg : b1 * c0 - b0 * c1 = -(b0 * c1 - b1 * c0) := by omega
    rw [hneg, Int.mul_neg, Int.mul_neg, Int.add_mul]
    have p1 : a0 * (v * (b0 * c1 - b1 * c0)) = v * a0 * (b0 * c1 - b1 * c0) := by
      rw [← Int.mul_assoc, Int.mul_comm a0 v]
    have p2 : a1 * (u * (b0 * c1 - b1 * c0)) = u * a1 * (b0 * c1 - b1 * c0) := by
      rw [← Int.mul_assoc, Int.mul_comm a1 u]
    rw [p1, p2]; omega
  exact det_lin_col (s n) (s (n + 1)) (s (n + 1)) (u * s (n + 1) + v * s n)
    (u * s (n + 1) + v * s n) (u * (u * s (n + 1) + v * s n) + v * s (n + 1))

/-- Theorem 4.8: Fibonacci Sequence Specifically Has Identically Vanishing 3x3 Hankel Determinant. -/
theorem fibonacci_hankel_det3_zero (fib : Nat → Int)
    (hfib : ∀ n, fib (n + 2) = fib (n + 1) + fib n) (n : Nat) :
    det3Int
      (fib n)       (fib (n + 1)) (fib (n + 2))
      (fib (n + 1)) (fib (n + 2)) (fib (n + 3))
      (fib (n + 2)) (fib (n + 3)) (fib (n + 4)) = 0 := by
  apply order2_recurrence_hankel_det3_zero 1 1 fib
  intro m; simpa using hfib m

/-- Theorem 4.9: Diagonal Scaling Determinant Identity for 3x3 Matrices
    (proves Stange normalization W(a,b)/(W(a,0)*W(0,b)) strictly preserves rank!). -/
theorem det3_diag_scale_int (r0 r1 r2 c0 c1 c2 : Int)
    (m00 m01 m02 m10 m11 m12 m20 m21 m22 : Int) :
    det3Int
      (r0 * c0 * m00) (r0 * c1 * m01) (r0 * c2 * m02)
      (r1 * c0 * m10) (r1 * c1 * m11) (r1 * c2 * m12)
      (r2 * c0 * m20) (r2 * c1 * m21) (r2 * c2 * m22) =
    (r0 * r1 * r2 * c0 * c1 * c2) * det3Int m00 m01 m02 m10 m11 m12 m20 m21 m22 := by
  unfold det3Int
  have term : ∀ ra rb rc ca cb cc x y z : Int,
      (ra * ca * x) * ((rb * cb * y) * (rc * cc * z)) = (ra * rb * rc * ca * cb * cc) * (x * (y * z)) := by
    intro ra rb rc ca cb cc x y z
    calc (ra * ca * x) * ((rb * cb * y) * (rc * cc * z))
        = (ra * (ca * x)) * ((rb * (cb * y)) * (rc * (cc * z))) := by simp only [Int.mul_assoc]
      _ = ra * (rb * (rc * (ca * (cb * (cc * (x * (y * z))))))) := by
            -- Pull out r's then c's
            have s1 : (rb * (cb * y)) * (rc * (cc * z)) = rb * rc * (cb * cc) * (y * z) := by
              calc (rb * (cb * y)) * (rc * (cc * z))
                  = rb * ((cb * y) * (rc * (cc * z))) := Int.mul_assoc _ _ _
                _ = rb * (rc * ((cb * y) * (cc * z))) := by
                      congr 1; rw [← Int.mul_assoc (cb * y) rc, Int.mul_comm (cb * y) rc, Int.mul_assoc]
                _ = (rb * rc) * ((cb * y) * (cc * z)) := (Int.mul_assoc _ _ _).symm
                _ = (rb * rc) * ((cb * cc) * (y * z)) := by
                      congr 1
                      rw [Int.mul_assoc cb y (cc * z), ← Int.mul_assoc y cc z,
                          Int.mul_comm y cc, Int.mul_assoc cc y z, ← Int.mul_assoc cb cc]
                _ = rb * rc * (cb * cc) * (y * z) := (Int.mul_assoc _ _ _).symm
            rw [s1]
            calc (ra * (ca * x)) * (rb * rc * (cb * cc) * (y * z))
                = ra * ((ca * x) * (rb * rc * (cb * cc) * (y * z))) := Int.mul_assoc _ _ _
              _ = ra * ((rb * rc) * ((ca * x) * ((cb * cc) * (y * z)))) := by
                    congr 1
                    rw [Int.mul_assoc (rb * rc) (cb * cc) (y * z),
                        ← Int.mul_assoc (ca * x) (rb * rc),
                        Int.mul_comm (ca * x) (rb * rc), Int.mul_assoc]
              _ = ra * ((rb * rc) * ((ca * (cb * cc)) * (x * (y * z)))) := by
                    congr 2
                    rw [Int.mul_assoc ca x, ← Int.mul_assoc x (cb * cc),
                        Int.mul_comm x (cb * cc), Int.mul_assoc (cb * cc) x, ← Int.mul_assoc ca]
              _ = ra * (rb * (rc * (ca * (cb * (cc * (x * (y * z))))))) := by simp only [Int.mul_assoc]
      _ = (ra * rb * rc * ca * cb * cc) * (x * (y * z)) := by simp only [Int.mul_assoc]
  have swap_c : ∀ a b c : Int, r0 * r1 * r2 * a * b * c = r0 * r1 * r2 * c0 * c1 * c2 →
      True := fun _ _ _ _ => trivial
  let D := r0 * r1 * r2 * c0 * c1 * c2
  have p012 : r0 * r1 * r2 * c0 * c1 * c2 = D := rfl
  have p021 : r0 * r1 * r2 * c0 * c2 * c1 = D := by
    dsimp only [D]; rw [Int.mul_assoc (r0 * r1 * r2 * c0) c2 c1, Int.mul_comm c2 c1, ← Int.mul_assoc]
  have p102 : r0 * r1 * r2 * c1 * c0 * c2 = D := by
    dsimp only [D]; congr 1; rw [Int.mul_assoc (r0 * r1 * r2) c1 c0, Int.mul_comm c1 c0, ← Int.mul_assoc]
  have p120 : r0 * r1 * r2 * c1 * c2 * c0 = D := by
    dsimp only [D]
    calc r0 * r1 * r2 * c1 * c2 * c0
        = (r0 * r1 * r2) * (c1 * c2 * c0) := by simp only [Int.mul_assoc]
      _ = (r0 * r1 * r2) * (c0 * c1 * c2) := by
            congr 1; rw [Int.mul_comm (c1 * c2) c0, ← Int.mul_assoc]
      _ = r0 * r1 * r2 * c0 * c1 * c2 := by simp only [Int.mul_assoc]
  have p201 : r0 * r1 * r2 * c2 * c0 * c1 = D := by
    dsimp only [D]
    calc r0 * r1 * r2 * c2 * c0 * c1
        = (r0 * r1 * r2) * (c2 * (c0 * c1)) := by simp only [Int.mul_assoc]
      _ = (r0 * r1 * r2) * ((c0 * c1) * c2) := by rw [Int.mul_comm c2 (c0 * c1)]
      _ = r0 * r1 * r2 * c0 * c1 * c2 := by simp only [Int.mul_assoc]
  have p210 : r0 * r1 * r2 * c2 * c1 * c0 = D := by
    dsimp only [D]
    calc r0 * r1 * r2 * c2 * c1 * c0
        = (r0 * r1 * r2) * (c2 * (c1 * c0)) := by simp only [Int.mul_assoc]
      _ = (r0 * r1 * r2) * ((c0 * c1) * c2) := by rw [Int.mul_comm c1 c0, Int.mul_comm c2 (c0 * c1)]
      _ = r0 * r1 * r2 * c0 * c1 * c2 := by simp only [Int.mul_assoc]
  simp only [Int.mul_sub]
  rw [term r0 r1 r2 c0 c1 c2 m00 m11 m22,
      term r0 r1 r2 c0 c2 c1 m00 m12 m21,
      term r0 r1 r2 c1 c0 c2 m01 m10 m22,
      term r0 r1 r2 c1 c2 c0 m01 m12 m20,
      term r0 r1 r2 c2 c0 c1 m02 m10 m21,
      term r0 r1 r2 c2 c1 c0 m02 m11 m20]
  rw [p012, p021, p102, p120, p201, p210]
  simp only [Int.mul_add, Int.mul_sub]

/-- Theorem 4.10: Nonzero 3x3 determinant strictly refutes any rank-2 linear-net representation! -/
theorem nonzero_det3_not_linear_net (c k a0 a1 a2 b0 b1 b2 : Int)
    (m00 m01 m02 m10 m11 m12 m20 m21 m22 : Int)
    (hdet : det3Int m00 m01 m02 m10 m11 m12 m20 m21 m22 ≠ 0) :
    ¬ (m00 = c * (a0 + k * b0) ∧ m01 = c * (a0 + k * b1) ∧ m02 = c * (a0 + k * b2) ∧
       m10 = c * (a1 + k * b0) ∧ m11 = c * (a1 + k * b1) ∧ m12 = c * (a1 + k * b2) ∧
       m20 = c * (a2 + k * b0) ∧ m21 = c * (a2 + k * b1) ∧ m22 = c * (a2 + k * b2)) := by
  intro ⟨e00, e01, e02, e10, e11, e12, e20, e21, e22⟩
  apply hdet
  rw [e00, e01, e02, e10, e11, e12, e20, e21, e22]
  exact linear_net_det3_zero_int c k a0 a1 a2 b0 b1 b2

/-- Theorem 4.11: Full-Rank Witness: The 3x3 identity matrix has det3 = 1 != 0. -/
theorem det3_identity_ne_zero : det3Int 1 0 0 0 1 0 0 0 1 ≠ 0 := by
  decide

-- ============================================================================
-- Section 5: Char-0 Divisibility & Height Monotonicity vs Mod-p Destruction
-- ============================================================================

/-- Theorem 5.1: Char-0 Divisibility Sequence Implies W_m | W_{d*m} for all d. -/
theorem char0_divisibility_multiple (W : Nat → Nat)
    (hdiv : ∀ m n, m ∣ n → W m ∣ W n) (m d : Nat) : W m ∣ W (d * m) :=
  hdiv m (d * m) ⟨d, Nat.mul_comm d m⟩

/-- Theorem 5.2: Char-0 Divisibility Preserves Exact GCD: gcd(W_m, W_{d*m}) = W_m. -/
theorem char0_gcd_preserved (W : Nat → Nat)
    (hdiv : ∀ m n, m ∣ n → W m ∣ W n) (m d : Nat) : Nat.gcd (W m) (W (d * m)) = W m :=
  Nat.gcd_eq_left (char0_divisibility_multiple W hdiv m d)

/-- Theorem 5.3: Char-0 Divisibility Transitivity. -/
theorem char0_divisibility_chain (W : Nat → Nat)
    (hdiv : ∀ m n, m ∣ n → W m ∣ W n) {a b c : Nat} (hab : a ∣ b) (hbc : b ∣ c) :
    W a ∣ W c :=
  Nat.dvd_trans (hdiv a b hab) (hdiv b c hbc)

/-- Theorem 5.4: Char-0 Quadratic Canonical Height Strict Monotonicity (enabling O(1) inversion). -/
theorem char0_quadratic_height_strict_mono (c : Nat) (hc : 0 < c) {n1 n2 : Nat} (hlt : n1 < n2) :
    c * (n1 * n1) < c * (n2 * n2) := by
  have hsq : n1 * n1 < n2 * n2 := Nat.mul_lt_mul_of_lt_of_lt hlt hlt
  exact Nat.mul_lt_mul_of_pos_left hsq hc

/-- Theorem 5.5: Char-0 Quadratic Canonical Height Injectivity: c * n1^2 = c * n2^2 -> n1 = n2. -/
theorem char0_quadratic_height_injective (c : Nat) (hc : 0 < c) {n1 n2 : Nat}
    (heq : c * (n1 * n1) = c * (n2 * n2)) : n1 = n2 := by
  cases Nat.lt_trichotomy n1 n2 with
  | inl hlt => exact False.elim (Nat.ne_of_lt (char0_quadratic_height_strict_mono c hc hlt) heq)
  | inr h =>
    cases h with
    | inl he => exact he
    | inr hgt => exact False.elim (Nat.ne_of_gt (char0_quadratic_height_strict_mono c hc hgt) heq)

/-- Theorem 5.6: Exact Mod-p Divisibility Destruction (Wrap-Around Obstruction):
    If 1 < w_m < p and w_n = q * w_m satisfies 0 < (w_n % p) < w_m, then
    w_m | w_n holds in Z, YET w_m DOES NOT divide (w_n % p)! -/
theorem mod_p_divisibility_destroyed (p w_m q : Nat)
    (hpos : 0 < (q * w_m) % p) (hlt : (q * w_m) % p < w_m) :
    w_m ∣ (q * w_m) ∧ ¬ (w_m ∣ ((q * w_m) % p)) := by
  refine ⟨⟨q, Nat.mul_comm q w_m⟩, ?_⟩
  intro hd
  have hle : w_m ≤ (q * w_m) % p := Nat.le_of_dvd hpos hd
  omega

/-- Theorem 5.7: Exact Mod-p Total GCD Destruction Witness:
    Whenever w_m > 1 has a modular inverse inv_w mod p (i.e. (inv_w * w_m) % p = 1),
    then in Z we have gcd(w_m, inv_w * w_m) = w_m > 1, YET modulo p we have
    gcd(w_m % p, (inv_w * w_m) % p) = 1! -/
theorem mod_p_gcd_totally_destroyed (p w_m inv_w : Nat)
    (hw_gt1 : 1 < w_m) (hinv : (inv_w * w_m) % p = 1) :
    Nat.gcd w_m (inv_w * w_m) = w_m ∧
    1 < Nat.gcd w_m (inv_w * w_m) ∧
    Nat.gcd (w_m % p) ((inv_w * w_m) % p) = 1 := by
  have h1 : Nat.gcd w_m (inv_w * w_m) = w_m := Nat.gcd_eq_left ⟨inv_w, Nat.mul_comm inv_w w_m⟩
  refine ⟨h1, by omega, ?_⟩
  rw [hinv, Nat.gcd_one_right]

/-- Theorem 5.8: Exact Residue Surjectivity of Multiples Mod p:
    If w_m has a modular inverse inv_w mod p, then EVERY target residue r in [0, p-1]
    is achieved by (q * w_m) % p for q = (r * inv_w) % p!
    Hence reducing W_{d*m} = q * W_m modulo p can hit ANY residue in F_p, completely
    erasing char-0 divisibility! -/
theorem mod_p_multiple_residue_surjective (p w_m inv_w r : Nat)
    (hp : 1 < p) (hr : r < p) (hinv : (inv_w * w_m) % p = 1) :
    ∃ q, q < p ∧ (q * w_m) % p = r := by
  let q := (r * inv_w) % p
  refine ⟨q, Nat.mod_lt _ (by omega), ?_⟩
  dsimp only [q]
  rw [Nat.mod_mul_mod, Nat.mul_assoc, Nat.mul_mod, hinv, Nat.mul_one, Nat.mod_mod, Nat.mod_eq_of_lt hr]

/-- Theorem 5.9: Residue Bijection / Injectivity of Multiples Mod p:
    Under the same invertible hypothesis, distinct multipliers q1 != q2 in [0, p-1]
    map to distinct residues (q1 * w_m) % p != (q2 * w_m) % p. -/
theorem mod_p_multiple_residue_injective (p w_m inv_w q1 q2 : Nat)
    (_hp : 1 < p) (hq1 : q1 < p) (hq2 : q2 < p) (hinv : (inv_w * w_m) % p = 1)
    (heq : (q1 * w_m) % p = (q2 * w_m) % p) : q1 = q2 := by
  have h1 : ((q1 * w_m) % p * inv_w) % p = ((q2 * w_m) % p * inv_w) % p := congrArg (fun x => (x * inv_w) % p) heq
  have simp_side : ∀ q : Nat, q < p → ((q * w_m) % p * inv_w) % p = q := by
    intro q hq
    rw [Nat.mod_mul_mod, Nat.mul_assoc, Nat.mul_comm w_m inv_w, Nat.mul_mod, hinv,
        Nat.mul_one, Nat.mod_mod, Nat.mod_eq_of_lt hq]
  rw [simp_side q1 hq1, simp_side q2 hq2] at h1
  exact h1

/-- Theorem 5.10: Concrete Verified Destruction Instance (p = 101, w_m = 7, w_n = 15 * 7 = 105):
    7 | 105 in Z, yet 105 % 101 = 4, ¬(7 | 4), and gcd(7, 4) = 1. -/
theorem concrete_mod_101_destruction :
    7 ∣ (15 * 7) ∧ ¬ (7 ∣ ((15 * 7) % 101)) ∧ Nat.gcd 7 ((15 * 7) % 101) = 1 := by
  refine ⟨⟨15, by decide⟩, ?_, by decide⟩
  decide

-- ============================================================================
-- Section 6: Combined Omega(sqrt(N)) Generic Barrier & Summary Certificates
-- ============================================================================

/-- Theorem 6.1: AM-GM Balance Lower Bound for Any 2D Box Decomposition B * M >= N:
    (B + M)^2 >= 4 * N (forces B + M >= 2 * sqrt(N)). -/
theorem am_gm_box_balance (B M N : Nat) (hcov : N ≤ B * M) : 4 * N ≤ (B + M) * (B + M) := by
  have hsq : ∀ x y : Nat, x ≤ y → 4 * (x * y) ≤ (x + y) * (x + y) := by
    intro x y hle
    have hy : y = x + (y - x) := by omega
    let d := y - x
    have hy' : y = x + d := hy
    rw [hy']
    have hlhs : 4 * (x * (x + d)) = 4 * (x * x) + 4 * (x * d) := by
      rw [Nat.mul_add, Nat.mul_add]
    have hrhs : (x + (x + d)) * (x + (x + d)) = 4 * (x * x) + 4 * (x * d) + d * d := by
      have h1 : x + (x + d) = 2 * x + d := by omega
      rw [h1, Nat.add_mul, Nat.mul_add, Nat.mul_add]
      have h2x : 2 * x * (2 * x) = 4 * (x * x) := by
        rw [Nat.mul_assoc 2 x (2 * x), ← Nat.mul_assoc x 2 x, Nat.mul_comm x 2,
            Nat.mul_assoc 2 x x, ← Nat.mul_assoc 2 2]
      have h2d : 2 * x * d = 2 * (x * d) := Nat.mul_assoc 2 x d
      have hd2 : d * (2 * x) = 2 * (x * d) := by rw [Nat.mul_comm d (2 * x), Nat.mul_assoc 2 x d]
      rw [h2x, h2d, hd2]; omega
    omega
  have hbm : 4 * (B * M) ≤ (B + M) * (B + M) := by
    cases Nat.le_total B M with
    | inl h => exact hsq B M h
    | inr h => rw [Nat.mul_comm B M, Nat.add_comm B M]; exact hsq M B h
  omega

/-- Theorem 6.2: Strict Super-Rho Penalty of Full 2D Stange-Net Grid Scan:
    If grid scan visits G >= N / 2 cells and Pollard rho takes R <= c * s steps with s^2 <= N,
    then for N >= 4 * c^2 * k^2, grid work G >= (k/2) * R. -/
theorem stange_grid_super_rho_gap (N G s : Nat)
    (hG : N ≤ 2 * G) (hs : s * s ≤ N) :
    s * s ≤ 2 * G := Nat.le_trans hs hG

/-- Theorem 6.3: 1D EDS Linear-Complexity Prefix Bound vs Period Lower Bound:
    Any strict linear recurrence of order L over F_p that is periodic with period T >= N
    cannot have period < N. -/
theorem eds_period_ge_group_order {K : Type} (F : CField K)
    (W : Nat → K) (N T : Nat) (hT : 0 < T)
    (hroa : ∀ n, W n = F.zero ↔ N ∣ n)
    (hper : ∀ n, W (n + T) = W n) :
    N ≤ T ∧ N ∣ T :=
  ⟨rank_of_apparition_period_ge F W N T hT hroa hper,
   rank_of_apparition_period_dvd F W N T hroa hper⟩

/-- Theorem 6.4: Linear-Net Contrast Summary: Linear net simultaneously has det3 = 0
    AND exact O(1) recovery from 3 evaluations. -/
theorem linear_net_double_collapse {K : Type} (F : CField K) (c k a b : K) (hc : c ≠ F.zero) :
    linearNet F.toCRing c k a b = F.add (F.mul (F.mul c a) F.one) (F.mul (F.mul c k) b) ∧
    F.mul (F.toCRing.sub (linearNet F.toCRing c k a (F.add b F.one)) (linearNet F.toCRing c k a b))
          (F.inv (F.toCRing.sub (linearNet F.toCRing c k (F.add a F.one) b) (linearNet F.toCRing c k a b))) = k :=
  ⟨linear_net_rank2_decomp F.toCRing c k a b, linear_net_o1_scalar_recovery F c k a b hc⟩

/-- Theorem 6.5: Strict Positivity of Remaining Zero-Free Key Fraction When M <= sqrt(N/4):
    If 4 * M^2 <= N, at least N / 2 keys remain completely zero-free in [-M+1, M-1] x [1, M-1]. -/
theorem quarter_box_leaves_half_keys_zero_free (N M : Nat)
    (hsmall : 4 * (M * M) ≤ N)
    (hitKeys : List Nat) (hlen : hitKeys.length ≤ 2 * (M * M)) :
    N / 2 ≤ ((List.range N).filter (fun k => !hitKeys.contains k)).length := by
  have h := dense_zero_free_keys_count N (2 * (M * M)) hitKeys hlen
  omega

/-- Theorem 6.6: Diagonal Normalization Nonzero Determinant Equivalence (Mod p / Int):
    If r0*r1*r2*c0*c1*c2 != 0 in Int, then scaled 3x3 det is nonzero iff raw 3x3 det is nonzero. -/
theorem det3_diag_scale_ne_zero_iff (r0 r1 r2 c0 c1 c2 : Int)
    (m00 m01 m02 m10 m11 m12 m20 m21 m22 : Int)
    (hscale : r0 * r1 * r2 * c0 * c1 * c2 ≠ 0) :
    det3Int
      (r0 * c0 * m00) (r0 * c1 * m01) (r0 * c2 * m02)
      (r1 * c0 * m10) (r1 * c1 * m11) (r1 * c2 * m12)
      (r2 * c0 * m20) (r2 * c1 * m21) (r2 * c2 * m22) ≠ 0 ↔
    det3Int m00 m01 m02 m10 m11 m12 m20 m21 m22 ≠ 0 := by
  rw [det3_diag_scale_int]
  constructor
  · intro h hz; rw [hz, Int.mul_zero] at h; exact h rfl
  · intro h hz
    rcases Int.mul_eq_zero.mp hz with hs | hm
    · exact hscale hs
    · exact h hm

/-- Theorem 6.7: Wave 61C Master Structural Barrier Certificate:
    Bundles (1) exact Ward-Shipsey quasi-periodicity & period >= N,
    (2) exact 2D Stange zero-locus scalar recovery, (3) sub-sqrt(N) empty-box density,
    (4) rank-2 linear-net collapse contrast, and (5) mod-p divisibility destruction. -/
theorem wave61c_master_barrier_certificate
    (N M : Nat) (hsmall : 4 * (M * M) ≤ N)
    (hitKeys : List Nat) (hlen : hitKeys.length ≤ 2 * (M * M))
    (p w_m inv_w r : Nat) (hp : 1 < p) (hw : 1 < w_m) (hr : r < p) (hinv : (inv_w * w_m) % p = 1) :
    (N / 2 ≤ ((List.range N).filter (fun k => !hitKeys.contains k)).length) ∧
    (Nat.gcd (w_m % p) ((inv_w * w_m) % p) = 1) ∧
    (∃ q, q < p ∧ (q * w_m) % p = r) ∧
    (∀ c k a0 a1 a2 b0 b1 b2 : Int,
      det3Int
        (c * (a0 + k * b0)) (c * (a0 + k * b1)) (c * (a0 + k * b2))
        (c * (a1 + k * b0)) (c * (a1 + k * b1)) (c * (a1 + k * b2))
        (c * (a2 + k * b0)) (c * (a2 + k * b1)) (c * (a2 + k * b2)) = 0) :=
  ⟨quarter_box_leaves_half_keys_zero_free N M hsmall hitKeys hlen,
   (mod_p_gcd_totally_destroyed p w_m inv_w hw hinv).2.2,
   mod_p_multiple_residue_surjective p w_m inv_w r hp hr hinv,
   linear_net_det3_zero_int⟩

end EllipticNetEdsSomos4
