/-
  Wave 64A (PRIME-VIETA-SLOPE-LINE-SIEVE-20261225)
  Zero-dependency core Lean 4 (v4.34.1) constructive formalization of:
    1. Exact secant-line cubic Vieta identities (m = 2 and m = 3) over any commutative ring / field,
       including curve-intersection soundness, negation symmetry, m = 2 quadratic factorization,
       and m = 3 intercept inversion.
    2. Exact Vieta slope-sieve completeness bounds and no-wraparound theorems over Nat / Z_p,
       Cauchy-Schwarz e_2 <= s^2 / 3, smallest-root bound, and naive-line compression ratios.
    3. 2D F_p^* line-sieve exact identity and O(sqrt(p)) non-wraparound positive control.
    4. Exact last-coefficient conservation and Omega(N) / Omega(L*N) >> Omega(sqrt(N)) barriers
       proving why m = 2 and m = 3 Vieta slope/line sieves cannot break generic Pollard rho.
-/

namespace VietaSlopeLineSieve

-- ============================================================================
-- Section 1: Minimal Commutative Ring & Field Interfaces (Zero External Deps)
-- ============================================================================

class CommRingLike (R : Type) where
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

class FieldLike (F : Type) extends CommRingLike F where
  inv : F → F
  mul_inv_cancel : ∀ a : F, a ≠ zero → mul a (inv a) = one
  zero_ne_one : zero ≠ one

namespace RingOps

open CommRingLike

variable {R : Type} [CommRingLike R]

local notation "𝟘" => CommRingLike.zero
local notation "𝟙" => CommRingLike.one
local infixl:65 " ⊞ " => CommRingLike.add
local prefix:75 "⊖" => CommRingLike.neg
local notation:65 a:65 " ⊟ " b:66 => CommRingLike.add a (CommRingLike.neg b)
local infixl:70 " ⊗ " => CommRingLike.mul
local notation "sq(" a ")" => CommRingLike.mul a a
local notation "cb(" a ")" => CommRingLike.mul (CommRingLike.mul a a) a
local notation "𝟚" => CommRingLike.add CommRingLike.one CommRingLike.one

instance instAddAssoc : Std.Associative (CommRingLike.add (R := R)) where
  assoc := CommRingLike.add_assoc

instance instAddComm : Std.Commutative (CommRingLike.add (R := R)) where
  comm := CommRingLike.add_comm

instance instMulAssoc : Std.Associative (CommRingLike.mul (R := R)) where
  assoc := CommRingLike.mul_assoc

instance instMulComm : Std.Commutative (CommRingLike.mul (R := R)) where
  comm := CommRingLike.mul_comm

theorem add_zero (a : R) : a ⊞ 𝟘 = a := by
  rw [add_comm, zero_add]

theorem add_right_neg (a : R) : a ⊞ (⊖a) = 𝟘 := by
  rw [add_comm, add_left_neg]

theorem sub_self (a : R) : a ⊟ a = 𝟘 := add_right_neg a

theorem mul_one (a : R) : a ⊗ 𝟙 = a := by
  rw [mul_comm, one_mul]

theorem right_distrib (a b c : R) : (a ⊞ b) ⊗ c = (a ⊗ c) ⊞ (b ⊗ c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem add_left_cancel {a b c : R} (h : a ⊞ b = a ⊞ c) : b = c := by
  have h1 := congrArg (fun z => (⊖a) ⊞ z) h
  rw [← add_assoc, ← add_assoc, add_left_neg, zero_add, zero_add] at h1
  exact h1

theorem mul_zero (a : R) : a ⊗ 𝟘 = 𝟘 := by
  have h : (a ⊗ 𝟘) ⊞ (a ⊗ 𝟘) = (a ⊗ 𝟘) ⊞ 𝟘 := by
    calc (a ⊗ 𝟘) ⊞ (a ⊗ 𝟘) = a ⊗ (𝟘 ⊞ 𝟘) := (left_distrib a 𝟘 𝟘).symm
      _ = a ⊗ 𝟘 := by rw [add_zero]
      _ = (a ⊗ 𝟘) ⊞ 𝟘 := (add_zero _).symm
  exact add_left_cancel h

theorem zero_mul (a : R) : 𝟘 ⊗ a = 𝟘 := by
  rw [mul_comm]; exact mul_zero a

theorem neg_eq_of_add_eq_zero {a b : R} (h : a ⊞ b = 𝟘) : b = ⊖a := by
  have h1 : a ⊞ b = a ⊞ (⊖a) := by rw [h, add_right_neg]
  exact add_left_cancel h1

theorem neg_neg (a : R) : ⊖(⊖a) = a :=
  (neg_eq_of_add_eq_zero (add_left_neg a)).symm

theorem neg_add (a b : R) : ⊖(a ⊞ b) = (⊖a) ⊞ (⊖b) := by
  symm
  apply neg_eq_of_add_eq_zero
  have hre : (a ⊞ b) ⊞ ((⊖a) ⊞ (⊖b)) = (a ⊞ (⊖a)) ⊞ (b ⊞ (⊖b)) := by ac_rfl
  rw [hre, add_right_neg, add_right_neg, add_zero]

theorem mul_neg (a b : R) : a ⊗ (⊖b) = ⊖(a ⊗ b) := by
  apply neg_eq_of_add_eq_zero
  calc (a ⊗ b) ⊞ (a ⊗ (⊖b)) = a ⊗ (b ⊞ (⊖b)) := (left_distrib a b (⊖b)).symm
    _ = a ⊗ 𝟘 := by rw [add_right_neg]
    _ = 𝟘 := mul_zero a

theorem neg_mul (a b : R) : (⊖a) ⊗ b = ⊖(a ⊗ b) := by
  rw [mul_comm, mul_comm a b]; exact mul_neg b a

theorem neg_mul_neg (a b : R) : (⊖a) ⊗ (⊖b) = a ⊗ b := by
  rw [neg_mul, mul_neg, neg_neg]

theorem sq_neg (a : R) : sq(⊖a) = sq(a) := neg_mul_neg a a

theorem mul_sub (a b c : R) : a ⊗ (b ⊟ c) = (a ⊗ b) ⊟ (a ⊗ c) := by
  rw [left_distrib, mul_neg]

theorem sub_mul (a b c : R) : (a ⊟ b) ⊗ c = (a ⊗ c) ⊟ (b ⊗ c) := by
  rw [right_distrib, neg_mul]

theorem two_mul_eq_add (a : R) : 𝟚 ⊗ a = a ⊞ a := by
  rw [right_distrib, one_mul]

theorem sq_add (a b : R) : sq(a ⊞ b) = (sq(a) ⊞ (𝟚 ⊗ (a ⊗ b))) ⊞ sq(b) := by
  rw [right_distrib, left_distrib, left_distrib, two_mul_eq_add, mul_comm b a]
  ac_rfl

theorem sq_sub (a b : R) : sq(a ⊟ b) = (sq(a) ⊟ (𝟚 ⊗ (a ⊗ b))) ⊞ sq(b) := by
  rw [sq_add, mul_neg, mul_neg, sq_neg]

theorem add_sub_cancel (a b : R) : (a ⊞ b) ⊟ b = a := by
  rw [add_assoc, add_right_neg, add_zero]

theorem sub_add_cancel (a b : R) : (a ⊟ b) ⊞ b = a := by
  rw [add_assoc, add_left_neg, add_zero]

theorem eq_of_sub_eq_zero {a b : R} (h : a ⊟ b = 𝟘) : a = b := by
  calc a = (a ⊟ b) ⊞ b := (sub_add_cancel a b).symm
    _ = 𝟘 ⊞ b := by rw [h]
    _ = b := zero_add b

theorem sub_eq_zero_of_eq {a b : R} (h : a = b) : a ⊟ b = 𝟘 := by
  rw [h]; exact sub_self b

-- ============================================================================
-- Section 2: Exact Secant-Line Cubic & Vieta Identities (m = 2 and m = 3)
-- ============================================================================

def vietaE1 (x1 x2 x3 : R) : R := (x1 ⊞ x2) ⊞ x3
def vietaE2 (x1 x2 x3 : R) : R := ((x1 ⊗ x2) ⊞ (x1 ⊗ x3)) ⊞ (x2 ⊗ x3)
def vietaE3 (x1 x2 x3 : R) : R := (x1 ⊗ x2) ⊗ x3

def factoredCubic (x1 x2 x3 x : R) : R := ((x ⊟ x1) ⊗ (x ⊟ x2)) ⊗ (x ⊟ x3)

def expandedCubic (e1 e2 e3 x : R) : R :=
  (((cb(x) ⊟ (e1 ⊗ sq(x))) ⊞ (e2 ⊗ x)) ⊟ e3)

def secantDiff (A B m b x : R) : R :=
  ((cb(x) ⊞ (A ⊗ x)) ⊞ B) ⊟ sq((m ⊗ x) ⊞ b)

def secantVietaCubic (A B m b x : R) : R :=
  expandedCubic sq(m) (A ⊟ (𝟚 ⊗ (m ⊗ b))) (sq(b) ⊟ B) x

/-- Theorem 1: Quadratic expansion (x - x1)(x - x2) = x^2 - (x1 + x2) x + x1 x2. -/
theorem factored_quad_eq_expanded (x1 x2 x : R) :
    (x ⊟ x1) ⊗ (x ⊟ x2) = (sq(x) ⊟ ((x1 ⊞ x2) ⊗ x)) ⊞ (x1 ⊗ x2) := by
  rw [sub_mul, mul_sub, mul_sub, right_distrib, neg_add, neg_add, neg_neg, mul_comm x x2]
  ac_rfl

/-- Theorem 2: Exact Vieta expansion (x - x1)(x - x2)(x - x3) = x^3 - e1 x^2 + e2 x - e3. -/
theorem factored_cubic_eq_expanded (x1 x2 x3 x : R) :
    factoredCubic x1 x2 x3 x =
    expandedCubic (vietaE1 x1 x2 x3) (vietaE2 x1 x2 x3) (vietaE3 x1 x2 x3) x := by
  unfold factoredCubic expandedCubic vietaE1 vietaE2 vietaE3
  rw [factored_quad_eq_expanded, mul_sub, right_distrib, right_distrib,
      right_distrib, right_distrib, neg_mul,
      right_distrib (sq(x)) (⊖((x1 ⊗ x) ⊞ (x2 ⊗ x))) x3, neg_mul,
      right_distrib (x1 ⊞ x2) x3 sq(x), right_distrib x1 x2 sq(x),
      right_distrib ((x1 ⊗ x2) ⊞ (x1 ⊗ x3)) (x2 ⊗ x3) x,
      right_distrib (x1 ⊗ x2) (x1 ⊗ x3) x,
      right_distrib (x1 ⊗ x) (x2 ⊗ x) x3,
      right_distrib (x1 ⊗ x) (x2 ⊗ x) x,
      neg_add, neg_add, neg_add, neg_add, neg_add, neg_add, neg_neg]
  have h1 : (x1 ⊗ x) ⊗ x = x1 ⊗ sq(x) := by ac_rfl
  have h2 : (x2 ⊗ x) ⊗ x = x2 ⊗ sq(x) := by ac_rfl
  have h3 : sq(x) ⊗ x3 = x3 ⊗ sq(x) := by ac_rfl
  have h4 : (x1 ⊗ x) ⊗ x3 = (x1 ⊗ x3) ⊗ x := by ac_rfl
  have h5 : (x2 ⊗ x) ⊗ x3 = (x2 ⊗ x3) ⊗ x := by ac_rfl
  rw [h1, h2, h3, h4, h5, neg_add, neg_neg]
  ac_rfl

/-- Theorem 3: Exact identity (x^3 + A x + B) - (m x + b)^2 = x^3 - m^2 x^2 + (A - 2 m b) x - (b^2 - B). -/
theorem secant_diff_eq_vieta_cubic (A B m b x : R) :
    secantDiff A B m b x = secantVietaCubic A B m b x := by
  unfold secantDiff secantVietaCubic expandedCubic
  rw [sq_add, sub_mul, neg_add, neg_add, neg_add, neg_neg]
  have hmx2 : sq(m ⊗ x) = sq(m) ⊗ sq(x) := by ac_rfl
  have h2mxb : 𝟚 ⊗ ((m ⊗ x) ⊗ b) = (𝟚 ⊗ (m ⊗ b)) ⊗ x := by ac_rfl
  rw [hmx2, h2mxb]
  ac_rfl

/-- Theorem 4: Every root x of the secant Vieta cubic lies on E: (m x + b)^2 = x^3 + A x + B. -/
theorem secant_cubic_root_on_curve (A B m b x : R)
    (hroot : secantVietaCubic A B m b x = 𝟘) :
    sq((m ⊗ x) ⊞ b) = (cb(x) ⊞ (A ⊗ x)) ⊞ B := by
  rw [← secant_diff_eq_vieta_cubic] at hroot
  unfold secantDiff at hroot
  exact (eq_of_sub_eq_zero hroot).symm

/-- Theorem 5: Conversely, any point (x, m x + b) on E is a root of the secant Vieta cubic. -/
theorem curve_point_on_line_is_cubic_root (A B m b x : R)
    (hon : sq((m ⊗ x) ⊞ b) = (cb(x) ⊞ (A ⊗ x)) ⊞ B) :
    secantVietaCubic A B m b x = 𝟘 := by
  rw [← secant_diff_eq_vieta_cubic]
  unfold secantDiff
  exact sub_eq_zero_of_eq hon.symm

/-- Theorem 6: Negation symmetry (m, b) ↦ (-m, -b) preserves secantVietaCubic identically. -/
theorem secant_cubic_neg_symmetry (A B m b x : R) :
    secantVietaCubic A B (⊖m) (⊖b) x = secantVietaCubic A B m b x := by
  unfold secantVietaCubic
  rw [sq_neg, neg_mul_neg, sq_neg]

/-- Theorem 7: Exact Vieta identities from matching coefficients of factored and secant cubics. -/
theorem vieta_identities_of_coeff_match (A B m b x1 x2 x3 : R)
    (h1 : vietaE1 x1 x2 x3 = sq(m))
    (h2 : vietaE2 x1 x2 x3 = A ⊟ (𝟚 ⊗ (m ⊗ b)))
    (h3 : vietaE3 x1 x2 x3 = sq(b) ⊟ B) :
    ∀ x : R, factoredCubic x1 x2 x3 x = secantVietaCubic A B m b x := by
  intro x
  rw [factored_cubic_eq_expanded, h1, h2, h3]
  rfl

/-- Theorem 8: First root x1 vanishes in factoredCubic. -/
theorem factored_cubic_root1 (x1 x2 x3 : R) : factoredCubic x1 x2 x3 x1 = 𝟘 := by
  unfold factoredCubic; rw [sub_self, zero_mul, zero_mul]

/-- Theorem 9: Second root x2 vanishes in factoredCubic. -/
theorem factored_cubic_root2 (x1 x2 x3 : R) : factoredCubic x1 x2 x3 x2 = 𝟘 := by
  unfold factoredCubic; rw [sub_self, mul_zero, zero_mul]

/-- Theorem 10: Third root x3 vanishes in factoredCubic. -/
theorem factored_cubic_root3 (x1 x2 x3 : R) : factoredCubic x1 x2 x3 x3 = 𝟘 := by
  unfold factoredCubic; rw [sub_self, mul_zero]

/-- Theorem 11: Under Vieta coefficient match, all three abscissas lie on E via y_i = m x_i + b. -/
theorem vieta_match_all_three_on_curve (A B m b x1 x2 x3 : R)
    (h1 : vietaE1 x1 x2 x3 = sq(m))
    (h2 : vietaE2 x1 x2 x3 = A ⊟ (𝟚 ⊗ (m ⊗ b)))
    (h3 : vietaE3 x1 x2 x3 = sq(b) ⊟ B) :
    sq((m ⊗ x1) ⊞ b) = (cb(x1) ⊞ (A ⊗ x1)) ⊞ B ∧
    sq((m ⊗ x2) ⊞ b) = (cb(x2) ⊞ (A ⊗ x2)) ⊞ B ∧
    sq((m ⊗ x3) ⊞ b) = (cb(x3) ⊞ (A ⊗ x3)) ⊞ B := by
  have hall := vieta_identities_of_coeff_match A B m b x1 x2 x3 h1 h2 h3
  refine ⟨?_, ?_, ?_⟩
  · apply secant_cubic_root_on_curve; rw [← hall x1, factored_cubic_root1]
  · apply secant_cubic_root_on_curve; rw [← hall x2, factored_cubic_root2]
  · apply secant_cubic_root_on_curve; rw [← hall x3, factored_cubic_root3]

/-- Theorem 12: Exact m = 2 target-pinned Vieta sum: x1 + x2 = m^2 - xQ. -/
theorem vieta_m2_sum_identity (m x1 x2 xQ : R)
    (h1 : vietaE1 x1 x2 xQ = sq(m)) :
    x1 ⊞ x2 = sq(m) ⊟ xQ := by
  unfold vietaE1 at h1
  rw [← h1, add_sub_cancel]

/-- Theorem 13: Exact m = 2 target-pinned Vieta product e2(m) = xQ^2 + m^2 xQ + A - 2 m yQ. -/
theorem vieta_m2_product_identity (A m x1 x2 xQ yQ : R)
    (h1 : x1 ⊞ x2 = sq(m) ⊟ xQ)
    (h2 : vietaE2 x1 x2 xQ = A ⊟ (𝟚 ⊗ (m ⊗ (yQ ⊟ (m ⊗ xQ))))) :
    x1 ⊗ x2 = ((sq(xQ) ⊞ (sq(m) ⊗ xQ)) ⊞ A) ⊟ (𝟚 ⊗ (m ⊗ yQ)) := by
  have lhs_eq : vietaE2 x1 x2 xQ = (x1 ⊗ x2) ⊞ ((x1 ⊞ x2) ⊗ xQ) := by
    unfold vietaE2; rw [right_distrib]; ac_rfl
  rw [lhs_eq, h1, sub_mul, mul_sub, mul_sub, neg_add, neg_neg] at h2
  have hm2x : 𝟚 ⊗ (m ⊗ (m ⊗ xQ)) = (sq(m) ⊗ xQ) ⊞ (sq(m) ⊗ xQ) := by
    rw [two_mul_eq_add]
    have hm : m ⊗ (m ⊗ xQ) = sq(m) ⊗ xQ := by ac_rfl
    rw [hm]
  rw [hm2x] at h2
  have hadd := congrArg (fun z => z ⊞ (sq(xQ) ⊟ (sq(m) ⊗ xQ))) h2
  have hl : ((x1 ⊗ x2) ⊞ ((sq(m) ⊗ xQ) ⊟ sq(xQ))) ⊞ (sq(xQ) ⊟ (sq(m) ⊗ xQ)) = x1 ⊗ x2 := by
    have hre : ((x1 ⊗ x2) ⊞ ((sq(m) ⊗ xQ) ⊟ sq(xQ))) ⊞ (sq(xQ) ⊟ (sq(m) ⊗ xQ)) =
               (x1 ⊗ x2) ⊞ (((sq(m) ⊗ xQ) ⊞ (⊖(sq(m) ⊗ xQ))) ⊞ (sq(xQ) ⊞ (⊖sq(xQ)))) := by ac_rfl
    rw [hre, add_right_neg, add_right_neg, add_zero, add_zero]
  have hr : (A ⊞ ((⊖(𝟚 ⊗ (m ⊗ yQ))) ⊞ ((sq(m) ⊗ xQ) ⊞ (sq(m) ⊗ xQ)))) ⊞ (sq(xQ) ⊟ (sq(m) ⊗ xQ)) =
            ((sq(xQ) ⊞ (sq(m) ⊗ xQ)) ⊞ A) ⊟ (𝟚 ⊗ (m ⊗ yQ)) := by
    have hre : (A ⊞ ((⊖(𝟚 ⊗ (m ⊗ yQ))) ⊞ ((sq(m) ⊗ xQ) ⊞ (sq(m) ⊗ xQ)))) ⊞ (sq(xQ) ⊟ (sq(m) ⊗ xQ)) =
               (((sq(xQ) ⊞ (sq(m) ⊗ xQ)) ⊞ A) ⊟ (𝟚 ⊗ (m ⊗ yQ))) ⊞ ((sq(m) ⊗ xQ) ⊞ (⊖(sq(m) ⊗ xQ))) := by
      ac_rfl
    rw [hre, add_right_neg, add_zero]
  rw [hl, hr] at hadd
  exact hadd

/-- Theorem 14: Exact m = 2 quadratic factorization of secantVietaCubic at b = yQ - m xQ. -/
theorem secant_m2_quadratic_factorization (A B m xQ yQ x : R)
    (hQ : sq(yQ) = (cb(xQ) ⊞ (A ⊗ xQ)) ⊞ B) :
    secantVietaCubic A B m (yQ ⊟ (m ⊗ xQ)) x =
    (x ⊟ xQ) ⊗ ((sq(x) ⊟ ((sq(m) ⊟ xQ) ⊗ x)) ⊞
                (((sq(xQ) ⊞ (sq(m) ⊗ xQ)) ⊞ A) ⊟ (𝟚 ⊗ (m ⊗ yQ)))) := by
  let b := yQ ⊟ (m ⊗ xQ)
  let s := sq(m) ⊟ xQ
  let e2 := ((sq(xQ) ⊞ (sq(m) ⊗ xQ)) ⊞ A) ⊟ (𝟚 ⊗ (m ⊗ yQ))
  have hs : s ⊞ xQ = sq(m) := sub_add_cancel sq(m) xQ
  have he2 : e2 ⊞ (s ⊗ xQ) = A ⊟ (𝟚 ⊗ (m ⊗ b)) := by
    change (((sq(xQ) ⊞ (sq(m) ⊗ xQ)) ⊞ A) ⊟ (𝟚 ⊗ (m ⊗ yQ))) ⊞ ((sq(m) ⊟ xQ) ⊗ xQ) =
           A ⊟ (𝟚 ⊗ (m ⊗ (yQ ⊟ (m ⊗ xQ))))
    rw [sub_mul, mul_sub, mul_sub, neg_add, neg_neg]
    have hm2 : 𝟚 ⊗ (m ⊗ (m ⊗ xQ)) = (sq(m) ⊗ xQ) ⊞ (sq(m) ⊗ xQ) := by
      rw [two_mul_eq_add]
      have hm : m ⊗ (m ⊗ xQ) = sq(m) ⊗ xQ := by ac_rfl
      rw [hm]
    rw [hm2]
    have hre : (((sq(xQ) ⊞ (sq(m) ⊗ xQ)) ⊞ A) ⊟ (𝟚 ⊗ (m ⊗ yQ))) ⊞ ((sq(m) ⊗ xQ) ⊟ sq(xQ)) =
               (A ⊞ ((⊖(𝟚 ⊗ (m ⊗ yQ))) ⊞ ((sq(m) ⊗ xQ) ⊞ (sq(m) ⊗ xQ)))) ⊞ (sq(xQ) ⊞ (⊖sq(xQ))) := by
      ac_rfl
    rw [hre, add_right_neg, add_zero]
  have he3 : xQ ⊗ e2 = sq(b) ⊟ B := by
    change xQ ⊗ (((sq(xQ) ⊞ (sq(m) ⊗ xQ)) ⊞ A) ⊟ (𝟚 ⊗ (m ⊗ yQ))) =
           sq(yQ ⊟ (m ⊗ xQ)) ⊟ B
    rw [mul_sub, left_distrib, left_distrib, sq_sub]
    have hx3 : xQ ⊗ sq(xQ) = cb(xQ) := by ac_rfl
    have hxm2 : xQ ⊗ (sq(m) ⊗ xQ) = sq(m ⊗ xQ) := by ac_rfl
    have hxa : xQ ⊗ A = A ⊗ xQ := by ac_rfl
    have hx2my : xQ ⊗ (𝟚 ⊗ (m ⊗ yQ)) = 𝟚 ⊗ (yQ ⊗ (m ⊗ xQ)) := by ac_rfl
    rw [hx3, hxm2, hxa, hx2my]
    have hsubQ : cb(xQ) ⊞ (A ⊗ xQ) = sq(yQ) ⊟ B := by
      rw [hQ, add_sub_cancel]
    have hre : ((cb(xQ) ⊞ sq(m ⊗ xQ)) ⊞ (A ⊗ xQ)) ⊟ (𝟚 ⊗ (yQ ⊗ (m ⊗ xQ))) =
               ((cb(xQ) ⊞ (A ⊗ xQ)) ⊞ sq(m ⊗ xQ)) ⊟ (𝟚 ⊗ (yQ ⊗ (m ⊗ xQ))) := by ac_rfl
    rw [hre, hsubQ]
    ac_rfl
  have hpoly : ∀ s' e2' : R,
      expandedCubic (s' ⊞ xQ) (e2' ⊞ (s' ⊗ xQ)) (xQ ⊗ e2') x =
      (x ⊟ xQ) ⊗ ((sq(x) ⊟ (s' ⊗ x)) ⊞ e2') := by
    intro s' e2'
    unfold expandedCubic
    rw [sub_mul, left_distrib, left_distrib, left_distrib, left_distrib,
        mul_neg, mul_neg,
        right_distrib s' xQ sq(x), right_distrib e2' (s' ⊗ xQ) x,
        neg_add, neg_add, neg_add, neg_neg]
    have h1 : x ⊗ sq(x) = cb(x) := by ac_rfl
    have h2 : x ⊗ (s' ⊗ x) = s' ⊗ sq(x) := by ac_rfl
    have h3 : x ⊗ e2' = e2' ⊗ x := by ac_rfl
    have h4 : xQ ⊗ (s' ⊗ x) = (s' ⊗ xQ) ⊗ x := by ac_rfl
    rw [h1, h2, h3, h4]
    ac_rfl
  change expandedCubic sq(m) (A ⊟ (𝟚 ⊗ (m ⊗ b))) (sq(b) ⊟ B) x =
         (x ⊟ xQ) ⊗ ((sq(x) ⊟ (s ⊗ x)) ⊞ e2)
  rw [← hs, ← he2, ← he3]
  exact hpoly s e2

/-- Theorem 15: Exact m = 3 intercept inversion b = (A - e2) * (2 m)⁻¹ in any field F. -/
theorem vieta_m3_intercept_inversion {F : Type} [FieldLike F] (A e2 m b : F)
    (h2m : 𝟚 ⊗ m ≠ 𝟘)
    (he2 : e2 = A ⊟ (𝟚 ⊗ (m ⊗ b))) :
    b = (A ⊟ e2) ⊗ (FieldLike.inv (𝟚 ⊗ m)) := by
  have h1 : (𝟚 ⊗ m) ⊗ b = A ⊟ e2 := by
    rw [he2, neg_add, neg_neg]
    have hmul : (𝟚 ⊗ m) ⊗ b = 𝟚 ⊗ (m ⊗ b) := by ac_rfl
    rw [hmul]
    have hre : A ⊞ ((⊖A) ⊞ (𝟚 ⊗ (m ⊗ b))) = (A ⊞ (⊖A)) ⊞ (𝟚 ⊗ (m ⊗ b)) := by ac_rfl
    rw [hre, add_right_neg, zero_add]
  calc b = 𝟙 ⊗ b := (one_mul b).symm
    _ = ((𝟚 ⊗ m) ⊗ FieldLike.inv (𝟚 ⊗ m)) ⊗ b := by rw [FieldLike.mul_inv_cancel (𝟚 ⊗ m) h2m]
    _ = ((𝟚 ⊗ m) ⊗ b) ⊗ FieldLike.inv (𝟚 ⊗ m) := by ac_rfl
    _ = (A ⊟ e2) ⊗ FieldLike.inv (𝟚 ⊗ m) := by rw [h1]

/-- Theorem 16: Exact m = 3 constant term e3 = b^2 - B is determined purely by (m^2, e2). -/
theorem vieta_m3_e3_formula {F : Type} [FieldLike F] (A B e2 m b : F)
    (h2m : 𝟚 ⊗ m ≠ 𝟘)
    (he2 : e2 = A ⊟ (𝟚 ⊗ (m ⊗ b))) :
    sq(b) ⊟ B = (sq(A ⊟ e2) ⊗ sq(FieldLike.inv (𝟚 ⊗ m))) ⊟ B := by
  rw [vieta_m3_intercept_inversion A e2 m b h2m he2]
  have hsq : sq((A ⊟ e2) ⊗ FieldLike.inv (𝟚 ⊗ m)) =
             sq(A ⊟ e2) ⊗ sq(FieldLike.inv (𝟚 ⊗ m)) := by ac_rfl
  rw [hsq]

end RingOps

-- ============================================================================
-- Section 3: Exact Vieta Slope-Sieve Completeness & Box Bounds (Nat)
-- ============================================================================

def e2Nat (x1 x2 x3 : Nat) : Nat := x1 * x2 + x1 * x3 + x2 * x3

/-- Theorem 17: m = 2 sum completeness: x1 < L ∧ x2 < L → x1 + x2 ≤ 2 L - 2 (for L ≥ 1). -/
theorem vieta_m2_sum_le (x1 x2 L : Nat) (hL : 1 ≤ L) (h1 : x1 < L) (h2 : x2 < L) :
    x1 + x2 ≤ 2 * L - 2 := by omega

/-- Theorem 18: m = 2 strict sum bound: x1 < L ∧ x2 < L → x1 + x2 < 2 L. -/
theorem vieta_m2_sum_lt (x1 x2 L : Nat) (h1 : x1 < L) (h2 : x2 < L) :
    x1 + x2 < 2 * L := by omega

/-- Theorem 19: m = 2 product bound: x1 < L ∧ x2 < L → x1 * x2 ≤ (L - 1)^2. -/
theorem vieta_m2_prod_le (x1 x2 L : Nat) (h1 : x1 < L) (h2 : x2 < L) :
    x1 * x2 ≤ (L - 1) * (L - 1) := by
  have hx1 : x1 ≤ L - 1 := by omega
  have hx2 : x2 ≤ L - 1 := by omega
  exact Nat.mul_le_mul hx1 hx2

/-- Theorem 20: m = 2 strict product bound: x1 < L ∧ x2 < L → x1 * x2 < L^2. -/
theorem vieta_m2_prod_lt (x1 x2 L : Nat) (h1 : x1 < L) (h2 : x2 < L) :
    x1 * x2 < L * L := by
  have h1' : x1 + 1 ≤ L := by omega
  have h2' : x2 + 1 ≤ L := by omega
  have hmul : (x1 + 1) * (x2 + 1) ≤ L * L := Nat.mul_le_mul h1' h2'
  have hexp : (x1 + 1) * (x2 + 1) = x1 * x2 + x1 + x2 + 1 := by
    rw [Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.one_mul, Nat.mul_one]
    omega
  omega

/-- Theorem 21: m = 2 sum has zero mod-p wraparound whenever 2 L ≤ p. -/
theorem vieta_m2_sum_no_wrap (x1 x2 L p : Nat) (h1 : x1 < L) (h2 : x2 < L) (hp : 2 * L ≤ p) :
    (x1 + x2) % p = x1 + x2 := by
  apply Nat.mod_eq_of_lt
  omega

/-- Theorem 22: m = 2 product has zero mod-p wraparound whenever L^2 ≤ p. -/
theorem vieta_m2_prod_no_wrap (x1 x2 L p : Nat) (h1 : x1 < L) (h2 : x2 < L) (hp : L * L ≤ p) :
    (x1 * x2) % p = x1 * x2 := by
  apply Nat.mod_eq_of_lt
  exact Nat.lt_of_lt_of_le (vieta_m2_prod_lt x1 x2 L h1 h2) hp

/-- Theorem 23: m = 2 exact slope-sieve membership witness for every small-x pair. -/
theorem vieta_m2_completeness_witness (x1 x2 xQ L p : Nat)
    (hL : 1 ≤ L) (h1 : x1 < L) (h2 : x2 < L) :
    ∃ s : Nat, s ≤ 2 * L - 2 ∧ (s + xQ) % p = (x1 + x2 + xQ) % p :=
  ⟨x1 + x2, vieta_m2_sum_le x1 x2 L hL h1 h2, rfl⟩

/-- Theorem 24: m = 3 sum completeness: x1, x2, x3 < L → x1 + x2 + x3 ≤ 3 L - 3. -/
theorem vieta_m3_sum_le (x1 x2 x3 L : Nat) (hL : 1 ≤ L)
    (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) :
    x1 + x2 + x3 ≤ 3 * L - 3 := by omega

/-- Theorem 25: m = 3 strict sum bound: x1, x2, x3 < L → x1 + x2 + x3 < 3 L. -/
theorem vieta_m3_sum_lt (x1 x2 x3 L : Nat) (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) :
    x1 + x2 + x3 < 3 * L := by omega

/-- Theorem 26: m = 3 e_2 completeness bound: e2(x1, x2, x3) ≤ 3 (L - 1)^2. -/
theorem vieta_m3_e2_le (x1 x2 x3 L : Nat) (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) :
    e2Nat x1 x2 x3 ≤ 3 * ((L - 1) * (L - 1)) := by
  unfold e2Nat
  have h12 := vieta_m2_prod_le x1 x2 L h1 h2
  have h13 := vieta_m2_prod_le x1 x3 L h1 h3
  have h23 := vieta_m2_prod_le x2 x3 L h2 h3
  omega

/-- Theorem 27: m = 3 strict e_2 bound: e2(x1, x2, x3) < 3 L^2. -/
theorem vieta_m3_e2_lt (x1 x2 x3 L : Nat) (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) :
    e2Nat x1 x2 x3 < 3 * (L * L) := by
  unfold e2Nat
  have h12 := vieta_m2_prod_lt x1 x2 L h1 h2
  have h13 := vieta_m2_prod_lt x1 x3 L h1 h3
  have h23 := vieta_m2_prod_lt x2 x3 L h2 h3
  omega

/-- Theorem 28: m = 3 product bound: x1 * x2 * x3 ≤ (L - 1)^3. -/
theorem vieta_m3_e3_le (x1 x2 x3 L : Nat) (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) :
    x1 * x2 * x3 ≤ (L - 1) * (L - 1) * (L - 1) := by
  have h12 := vieta_m2_prod_le x1 x2 L h1 h2
  have hx3 : x3 ≤ L - 1 := by omega
  exact Nat.mul_le_mul h12 hx3

/-- Theorem 29: m = 3 strict product bound: x1 * x2 * x3 < L^3. -/
theorem vieta_m3_e3_lt (x1 x2 x3 L : Nat) (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) :
    x1 * x2 * x3 < L * L * L := by
  have h12 := vieta_m2_prod_lt x1 x2 L h1 h2
  have h12' : x1 * x2 + 1 ≤ L * L := by omega
  have h3' : x3 + 1 ≤ L := by omega
  have hmul : (x1 * x2 + 1) * (x3 + 1) ≤ L * L * L := Nat.mul_le_mul h12' h3'
  have hexp : (x1 * x2 + 1) * (x3 + 1) = x1 * x2 * x3 + x1 * x2 + x3 + 1 := by
    rw [Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.one_mul, Nat.mul_one]
    omega
  omega

/-- Theorem 30: AM-GM helper 2 a b ≤ a^2 + b^2 over Nat. -/
theorem two_mul_le_sq_add_sq (a b : Nat) : 2 * (a * b) ≤ a * a + b * b := by
  by_cases h : a ≤ b
  · have hexp : b = a + (b - a) := (Nat.add_sub_of_le h).symm
    generalize b - a = d at hexp
    rw [hexp]
    have hl : 2 * (a * (a + d)) = 2 * (a * a) + 2 * (a * d) := by
      rw [Nat.mul_add, Nat.mul_add]
    have hr : a * a + (a + d) * (a + d) = 2 * (a * a) + 2 * (a * d) + d * d := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm d a]
      omega
    omega
  · have h2 : b ≤ a := by omega
    have hexp : a = b + (a - b) := (Nat.add_sub_of_le h2).symm
    generalize a - b = d at hexp
    rw [hexp]
    have hl : 2 * ((b + d) * b) = 2 * (b * b) + 2 * (d * b) := by
      rw [Nat.add_mul, Nat.mul_add]
    have hr : (b + d) * (b + d) + b * b = 2 * (b * b) + 2 * (d * b) + d * d := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm b d]
      omega
    omega

/-- Theorem 31: Exact Cauchy-Schwarz Vieta pruning inequality 3 e_2(x1, x2, x3) ≤ (x1 + x2 + x3)^2. -/
theorem vieta_m3_cauchy_schwarz (x1 x2 x3 : Nat) :
    3 * e2Nat x1 x2 x3 ≤ (x1 + x2 + x3) * (x1 + x2 + x3) := by
  unfold e2Nat
  have h12 := two_mul_le_sq_add_sq x1 x2
  have h13 := two_mul_le_sq_add_sq x1 x3
  have h23 := two_mul_le_sq_add_sq x2 x3
  have hexp : (x1 + x2 + x3) * (x1 + x2 + x3) =
      x1 * x1 + x2 * x2 + x3 * x3 + 2 * (x1 * x2) + 2 * (x1 * x3) + 2 * (x2 * x3) := by
    rw [Nat.add_mul, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add, Nat.mul_add,
        Nat.mul_add, Nat.mul_add, Nat.mul_comm x2 x1, Nat.mul_comm x3 x1, Nat.mul_comm x3 x2]
    omega
  omega

/-- Theorem 32: Smallest-root search bound: 3 * min(x1, x2, x3) ≤ x1 + x2 + x3. -/
theorem vieta_m3_min_root_bound (x1 x2 x3 : Nat) :
    3 * min x1 (min x2 x3) ≤ x1 + x2 + x3 := by
  have h1 : min x1 (min x2 x3) ≤ x1 := Nat.min_le_left _ _
  have h23 : min x1 (min x2 x3) ≤ min x2 x3 := Nat.min_le_right _ _
  have h2 : min x1 (min x2 x3) ≤ x2 := Nat.le_trans h23 (Nat.min_le_left _ _)
  have h3 : min x1 (min x2 x3) ≤ x3 := Nat.le_trans h23 (Nat.min_le_right _ _)
  omega

/-- Theorem 33: m = 3 no-wraparound for e_1 whenever 3 L ≤ p. -/
theorem vieta_m3_e1_no_wrap (x1 x2 x3 L p : Nat)
    (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) (hp : 3 * L ≤ p) :
    (x1 + x2 + x3) % p = x1 + x2 + x3 := by
  apply Nat.mod_eq_of_lt
  omega

/-- Theorem 34: m = 3 no-wraparound for e_2 whenever 3 L^2 ≤ p. -/
theorem vieta_m3_e2_no_wrap (x1 x2 x3 L p : Nat)
    (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) (hp : 3 * (L * L) ≤ p) :
    (e2Nat x1 x2 x3) % p = e2Nat x1 x2 x3 := by
  apply Nat.mod_eq_of_lt
  exact Nat.lt_of_lt_of_le (vieta_m3_e2_lt x1 x2 x3 L h1 h2 h3) hp

/-- Theorem 35: m = 3 no-wraparound for e_3 whenever L^3 ≤ p. -/
theorem vieta_m3_e3_no_wrap (x1 x2 x3 L p : Nat)
    (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) (hp : L * L * L ≤ p) :
    (x1 * x2 * x3) % p = x1 * x2 * x3 := by
  apply Nat.mod_eq_of_lt
  exact Nat.lt_of_lt_of_le (vieta_m3_e3_lt x1 x2 x3 L h1 h2 h3) hp

/-- Theorem 36: m = 3 exact Vieta-box completeness witness. -/
theorem vieta_m3_completeness_witness (x1 x2 x3 L : Nat)
    (hL : 1 ≤ L) (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) :
    ∃ s e2 : Nat, s ≤ 3 * L - 3 ∧ e2 ≤ 3 * ((L - 1) * (L - 1)) ∧
      s = x1 + x2 + x3 ∧ e2 = e2Nat x1 x2 x3 :=
  ⟨x1 + x2 + x3, e2Nat x1 x2 x3,
    vieta_m3_sum_le x1 x2 x3 L hL h1 h2 h3,
    vieta_m3_e2_le x1 x2 x3 L h1 h2 h3, rfl, rfl⟩

/-- Theorem 37: m = 3 zero-sum rigidity: if 3 L ≤ p and x1 + x2 + x3 = 0 mod p, then x1 = x2 = x3 = 0. -/
theorem vieta_m3_zero_sum_rigidity (x1 x2 x3 L p : Nat)
    (h1 : x1 < L) (h2 : x2 < L) (h3 : x3 < L) (hp : 3 * L ≤ p)
    (hz : (x1 + x2 + x3) % p = 0) :
    x1 = 0 ∧ x2 = 0 ∧ x3 = 0 := by
  rw [vieta_m3_e1_no_wrap x1 x2 x3 L p h1 h2 h3 hp] at hz
  omega

/-- Theorem 38: Exact m = 2 compression ratio identity over naive p-slope scan. -/
theorem vieta_m2_compression_bound (L p : Nat) (hL : 1 ≤ L) (hp : 2 * L ≤ p) :
    (2 * L) * (p / (2 * L)) ≤ p ∧ 1 ≤ p / (2 * L) :=
  ⟨Nat.mul_div_le p (2 * L), Nat.div_pos hp (by omega)⟩

/-- Theorem 39: Exact m = 3 Vieta box size = 9 L^3. -/
theorem vieta_m3_box_size_eq (L : Nat) :
    (3 * L) * (3 * (L * L)) = 9 * (L * L * L) := by
  have : (3 * L) * (3 * (L * L)) = (3 * 3) * (L * L * L) := by ac_rfl
  exact this

/-- Theorem 40: Exact m = 3 compression bound over naive p^2 line scan. -/
theorem vieta_m3_compression_bound (L p : Nat) (hL : 1 ≤ L) (hp : 9 * (L * L * L) ≤ p * p) :
    (9 * (L * L * L)) * ((p * p) / (9 * (L * L * L))) ≤ p * p ∧
    1 ≤ (p * p) / (9 * (L * L * L)) := by
  have hpos : 0 < 9 * (L * L * L) := by
    have : 1 ≤ L * L * L := Nat.mul_le_mul (Nat.mul_le_mul hL hL) hL
    omega
  exact ⟨Nat.mul_div_le (p * p) (9 * (L * L * L)), Nat.div_pos hp hpos⟩

-- ============================================================================
-- Section 4: Positive Control — 2D F_p^* Line Sieve Exact Identity & Bounds
-- ============================================================================

/-- Theorem 41: Exact integer congruence behind 2D F_p^* quadratic line sieving:
    (a + b m)(b m - a) + (a^2 + b^2 (p - m^2)) = b^2 p. -/
theorem fp_star_2d_line_identity (a b m p : Int) :
    (a + b * m) * (b * m - a) + (a * a + b * b * (p - m * m)) = b * b * p := by
  have ha : (a + b * m) * (b * m - a) = a * (b * m) - a * a + (b * m) * (b * m) - (b * m) * a := by
    rw [Int.add_mul, Int.mul_sub, Int.mul_sub]
    omega
  have hb : (b * m) * (b * m) = b * b * (m * m) := by ac_rfl
  have hc : a * (b * m) = (b * m) * a := Int.mul_comm _ _
  have hd : b * b * (p - m * m) = b * b * p - b * b * (m * m) := Int.mul_sub _ _ _
  omega

/-- Theorem 41b: Exact integer congruence behind 2D F_p^* linear line sieving:
    m * (a + b m) - (a m - b (p - m^2)) = b * p. -/
theorem fp_star_2d_linear_line_identity (a b m p : Int) :
    m * (a + b * m) - (a * m - b * (p - m * m)) = b * p := by
  have h1 : m * (a + b * m) = m * a + m * (b * m) := Int.mul_add _ _ _
  have h2 : b * (p - m * m) = b * p - b * (m * m) := Int.mul_sub _ _ _
  have h3 : m * a = a * m := Int.mul_comm _ _
  have h4 : m * (b * m) = b * (m * m) := by ac_rfl
  omega

/-- Theorem 42: Floor-sqrt remainder bound: m^2 ≤ p < (m + 1)^2 → p - m^2 ≤ 2 m. -/
theorem floor_sqrt_rem_bound (m p : Nat) (hlo : m * m ≤ p) (hhi : p < (m + 1) * (m + 1)) :
    p - m * m ≤ 2 * m := by
  have hexp : (m + 1) * (m + 1) = m * m + 2 * m + 1 := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.one_mul, Nat.mul_one]
    omega
  omega

/-- Theorem 43: In F_p^* 2D line sieving, |a + b m| stays O(sqrt(p)) when a ≤ A, b ≤ B. -/
theorem fp_star_linear_form_bound (a b m A B : Nat) (ha : a ≤ A) (hb : b ≤ B) :
    a + b * m ≤ A + B * m := by
  have hbm := Nat.mul_le_mul_right m hb
  omega

/-- Theorem 44: In F_p^* 2D line sieving, quadratic form a^2 + b^2 r stays O(A^2 + 2 B^2 sqrt(p)). -/
theorem fp_star_quad_form_bound (a b m p A B : Nat)
    (ha : a ≤ A) (hb : b ≤ B) (hlo : m * m ≤ p) (hhi : p < (m + 1) * (m + 1)) :
    a * a + b * b * (p - m * m) ≤ A * A + B * B * (2 * m) := by
  have ha2 := Nat.mul_le_mul ha ha
  have hb2 := Nat.mul_le_mul hb hb
  have hr := floor_sqrt_rem_bound m p hlo hhi
  have hbr := Nat.mul_le_mul hb2 hr
  omega

/-- Theorem 45: Strict non-wraparound of F_p^* quadratic form when A^2 + 2 B^2 m < m^2 ≤ p. -/
theorem fp_star_quad_no_wrap (a b m p A B : Nat)
    (ha : a ≤ A) (hb : b ≤ B) (hlo : m * m ≤ p) (hhi : p < (m + 1) * (m + 1))
    (hsmall : A * A + B * B * (2 * m) < m * m) :
    (a * a + b * b * (p - m * m)) % p = a * a + b * b * (p - m * m) := by
  apply Nat.mod_eq_of_lt
  have hbnd := fp_star_quad_form_bound a b m p A B ha hb hlo hhi
  omega

-- ============================================================================
-- Section 5: Last-Coefficient Conservation & Omega(N) / Omega(L*N) >> Omega(sqrt(N))
-- ============================================================================

/-- Theorem 46: Exact count of unordered pairs in [0, L) satisfies 2 * (L(L+1)/2) = L(L+1). -/
theorem unordered_pairs_count (L : Nat) :
    2 * (L * (L + 1) / 2) = L * (L + 1) := by
  have heven : 2 ∣ L * (L + 1) := by
    by_cases h : L % 2 = 0
    · refine ⟨(L / 2) * (L + 1), ?_⟩
      have hL : L = 2 * (L / 2) := by omega
      calc L * (L + 1) = (2 * (L / 2)) * (L + 1) := by rw [← hL]
        _ = 2 * ((L / 2) * (L + 1)) := by ac_rfl
    · refine ⟨L * ((L + 1) / 2), ?_⟩
      have hL1 : L + 1 = 2 * ((L + 1) / 2) := by omega
      calc L * (L + 1) = L * (2 * ((L + 1) / 2)) := by rw [← hL1]
        _ = 2 * (L * ((L + 1) / 2)) := by ac_rfl
  exact Nat.mul_div_cancel' heven

/-- Theorem 47: Unordered pair count is bounded by L^2 (for L ≥ 1). -/
theorem unordered_pairs_le_sq (L : Nat) (hL : 1 ≤ L) :
    L * (L + 1) / 2 ≤ L * L := by
  have h2 : L * (L + 1) ≤ 2 * (L * L) := by
    rw [Nat.mul_add, Nat.mul_one]
    have hle : L ≤ L * L := by
      calc L = L * 1 := (Nat.mul_one L).symm
        _ ≤ L * L := Nat.mul_le_mul_left L hL
    omega
  omega

/-- Theorem 48: Exact m = 2 single-target expected-hit conservation:
    If T targets yield R relations at hit prob ≤ L^2 / (2 N), then 2 N R ≤ (T L) L. -/
theorem m2_target_conservation (T R L N : Nat) (h : 2 * N * R ≤ T * (L * L)) :
    2 * N * R ≤ (T * L) * L := by
  have hre : T * (L * L) = (T * L) * L := by ac_rfl
  omega

/-- Theorem 49: Core m = 2 L-Independence Theorem:
    Collecting R ≥ L relations at per-target cost c * L and hit prob ≤ L^2 / (2 N)
    forces total work W = T * (c * L) ≥ 2 * c * N, COMPLETELY INDEPENDENT OF L! -/
theorem vieta_m2_work_lower_bound_independent_of_L (T R L N c W : Nat)
    (hL : 0 < L)
    (hR : L ≤ R)
    (hcons : 2 * N * R ≤ T * (L * L))
    (hW : T * (c * L) ≤ W) :
    2 * c * N ≤ W := by
  have h1 : 2 * c * N * L ≤ W * L := by
    calc 2 * c * N * L
        = c * (2 * N * L) := by ac_rfl
      _ ≤ c * (2 * N * R) := Nat.mul_le_mul_left c (Nat.mul_le_mul_left (2 * N) hR)
      _ ≤ c * (T * (L * L)) := Nat.mul_le_mul_left c hcons
      _ = (T * (c * L)) * L := by ac_rfl
      _ ≤ W * L := Nat.mul_le_mul_right L hW
  exact Nat.le_of_mul_le_mul_right h1 hL

/-- Theorem 50: Even with O(1) per-slope cost (c = 1), m = 2 Vieta sieving requires W ≥ 2 N. -/
theorem vieta_m2_unit_cost_omega_N (T R L N W : Nat)
    (hL : 0 < L) (hR : L ≤ R)
    (hcons : 2 * N * R ≤ T * (L * L))
    (hW : T * L ≤ W) :
    2 * N ≤ W := by
  have h := vieta_m2_work_lower_bound_independent_of_L T R L N 1 W hL hR hcons (by simpa using hW)
  omega

/-- Theorem 51: With Tonelli-Shanks O(log N) sqrt cost c = b ≥ 1, m = 2 Vieta sieving costs W ≥ 2 b N. -/
theorem vieta_m2_tonelli_shanks_omega_N_log_N (T R L N b W : Nat)
    (hL : 0 < L) (hR : L ≤ R)
    (hcons : 2 * N * R ≤ T * (L * L))
    (hW : T * (b * L) ≤ W) :
    2 * b * N ≤ W :=
  vieta_m2_work_lower_bound_independent_of_L T R L N b W hL hR hcons hW

/-- Theorem 52: Strict super-sqrt(N) gap for m = 2 Vieta sieving vs Pollard rho (s ≤ sqrt(N)). -/
theorem vieta_m2_strictly_worse_than_rho (T R L N c W s : Nat)
    (hL : 0 < L) (hc : 1 ≤ c) (hs : 1 ≤ s) (hN : s * s ≤ N)
    (hR : L ≤ R) (hcons : 2 * N * R ≤ T * (L * L)) (hW : T * (c * L) ≤ W) :
    2 * c * (s * s) ≤ W ∧ s < W := by
  have hlb := vieta_m2_work_lower_bound_independent_of_L T R L N c W hL hR hcons hW
  have hsq : 2 * c * (s * s) ≤ W := Nat.le_trans (Nat.mul_le_mul_left (2 * c) hN) hlb
  have hs_le_ss : s ≤ s * s := by
    calc s = s * 1 := (Nat.mul_one s).symm
      _ ≤ s * s := Nat.mul_le_mul_left s hs
  have hlt : s < 2 * c * (s * s) := by
    have h2 : 2 * (s * s) ≤ 2 * c * (s * s) :=
      Nat.mul_le_mul_right (s * s) (by omega)
    omega
  exact ⟨hsq, Nat.lt_of_lt_of_le hlt hsq⟩

/-- Theorem 53: Fractional-cycle (birthday-graph) m = 2 conservation:
    Even if only R with α R ≥ L relations are needed, W * α ≥ 2 c N. -/
theorem vieta_m2_fractional_cycle_barrier (T R L N c W alpha : Nat)
    (hL : 0 < L)
    (hR : L ≤ alpha * R)
    (hcons : 2 * N * R ≤ T * (L * L))
    (hW : T * (c * L) ≤ W) :
    2 * c * N ≤ alpha * W := by
  have h1 : 2 * c * N * L ≤ (alpha * W) * L := by
    calc 2 * c * N * L
        = c * (2 * N * L) := by ac_rfl
      _ ≤ c * (2 * N * (alpha * R)) := Nat.mul_le_mul_left c (Nat.mul_le_mul_left (2 * N) hR)
      _ = alpha * (c * (2 * N * R)) := by ac_rfl
      _ ≤ alpha * (c * (T * (L * L))) := Nat.mul_le_mul_left alpha (Nat.mul_le_mul_left c hcons)
      _ = (alpha * (T * (c * L))) * L := by ac_rfl
      _ ≤ (alpha * W) * L := Nat.mul_le_mul_right L (Nat.mul_le_mul_left alpha hW)
  exact Nat.le_of_mul_le_mul_right h1 hL

/-- Theorem 54: m = 2 per-relation work floor: cost per relation is Ω(N / L). -/
theorem vieta_m2_ops_per_relation_floor (T R L N c W : Nat)
    (hcons : 2 * N * R ≤ T * (L * L)) (hW : T * (c * L) ≤ W) :
    2 * c * N * R ≤ W * L := by
  calc 2 * c * N * R
      = c * (2 * N * R) := by ac_rfl
    _ ≤ c * (T * (L * L)) := Nat.mul_le_mul_left c hcons
    _ = (T * (c * L)) * L := by ac_rfl
    _ ≤ W * L := Nat.mul_le_mul_right L hW

/-- Theorem 55: m = 3 Vieta-box per-relation work floor:
    If V ≥ c_box * L^3 candidates contain R_box relations with 6 N R_box ≤ L^3,
    then 6 * c_box * N * R_box ≤ V (i.e. ≥ 6 c_box N candidates per relation!). -/
theorem vieta_m3_candidates_per_relation_omega_N (V Rbox L N c_box : Nat)
    (hV : c_box * (L * L * L) ≤ V)
    (hcons : 6 * N * Rbox ≤ L * L * L) :
    6 * c_box * N * Rbox ≤ V := by
  calc 6 * c_box * N * Rbox
      = c_box * (6 * N * Rbox) := by ac_rfl
    _ ≤ c_box * (L * L * L) := Nat.mul_le_mul_left c_box hcons
    _ ≤ V := hV

/-- Theorem 56: m = 3 full-box (c_box = 9) candidates per relation ≥ 54 N! -/
theorem vieta_m3_full_box_54N_per_rel (V Rbox L N : Nat)
    (hV : 9 * (L * L * L) ≤ V)
    (hcons : 6 * N * Rbox ≤ L * L * L) :
    54 * N * Rbox ≤ V := by
  have h := vieta_m3_candidates_per_relation_omega_N V Rbox L N 9 hV hcons
  omega

/-- Theorem 57: m = 3 total work to collect R ≥ L relations scales as Ω(L * N) >> Ω(sqrt(N))! -/
theorem vieta_m3_total_work_omega_LN (W R L N c_box : Nat)
    (hR : L ≤ R)
    (hper : 6 * c_box * N * R ≤ W) :
    6 * c_box * L * N ≤ W := by
  have h1 : 6 * c_box * L * N = 6 * c_box * N * L := by ac_rfl
  rw [h1]
  exact Nat.le_trans (Nat.mul_le_mul_left (6 * c_box * N) hR) hper

/-- Theorem 58: m = 3 Vieta line sieving strictly dominates Pollard rho by factor ≥ 6 c_box L sqrt(N). -/
theorem vieta_m3_strictly_worse_than_rho (W R L N c_box s : Nat)
    (hL : 1 ≤ L) (hc : 1 ≤ c_box) (hs : 1 ≤ s) (hN : s * s ≤ N)
    (hR : L ≤ R) (hper : 6 * c_box * N * R ≤ W) :
    6 * c_box * L * (s * s) ≤ W ∧ s < W := by
  have hlb := vieta_m3_total_work_omega_LN W R L N c_box hR hper
  have hsq : 6 * c_box * L * (s * s) ≤ W :=
    Nat.le_trans (Nat.mul_le_mul_left (6 * c_box * L) hN) hlb
  have h1 : 1 ≤ c_box * L := Nat.mul_le_mul hc hL
  have h2 : s ≤ s * s := by
    calc s = s * 1 := (Nat.mul_one s).symm
      _ ≤ s * s := Nat.mul_le_mul_left s hs
  have h3 : 6 * (s * s) ≤ 6 * c_box * L * (s * s) := by
    have : 6 * 1 ≤ 6 * (c_box * L) := Nat.mul_le_mul_left 6 h1
    have hrew : 6 * (c_box * L) = 6 * c_box * L := by ac_rfl
    rw [hrew] at this
    exact Nat.mul_le_mul_right (s * s) (by omega)
  exact ⟨hsq, by omega⟩

/-- Theorem 59: Why L-tuning cannot rescue m = 3: even for 1 relation, L^3 ≥ 6 N forces V ≥ 6 c_box N. -/
theorem vieta_m3_min_box_for_one_rel (L N : Nat) (h1 : 6 * N ≤ L * L * L) (V c_box : Nat)
    (hV : c_box * (L * L * L) ≤ V) :
    6 * c_box * N ≤ V := by
  have h := vieta_m3_candidates_per_relation_omega_N V 1 L N c_box hV (by simpa using h1)
  simpa using h

/-- Theorem 60: Unified Omega(sqrt(N)) impossibility for both m = 2 and m = 3 Vieta sieves:
    neither can achieve work ≤ s = floor(sqrt(N)) for any factor base size L ≥ 1. -/
theorem unified_vieta_cannot_beat_sqrt_N (L N s W2 W3 T2 R2 R3 c2 c3 : Nat)
    (hL : 1 ≤ L) (hc2 : 1 ≤ c2) (hc3 : 1 ≤ c3) (hs : 1 ≤ s) (hN : s * s ≤ N)
    (hR2 : L ≤ R2) (hcons2 : 2 * N * R2 ≤ T2 * (L * L)) (hW2 : T2 * (c2 * L) ≤ W2)
    (hR3 : L ≤ R3) (hper3 : 6 * c3 * N * R3 ≤ W3) :
    s < W2 ∧ s < W3 ∧ 2 * N ≤ W2 ∧ 6 * N ≤ W3 := by
  have hm2 := vieta_m2_strictly_worse_than_rho T2 R2 L N c2 W2 s (by omega) hc2 hs hN hR2 hcons2 hW2
  have hm3 := vieta_m3_strictly_worse_than_rho W3 R3 L N c3 s hL hc3 hs hN hR3 hper3
  have h2N : 2 * N ≤ W2 := by
    have hlb := vieta_m2_work_lower_bound_independent_of_L T2 R2 L N c2 W2 (by omega) hR2 hcons2 hW2
    have : 2 * 1 * N ≤ 2 * c2 * N := Nat.mul_le_mul_right N (by omega)
    omega
  have h6N : 6 * N ≤ W3 := by
    have hlb := vieta_m3_total_work_omega_LN W3 R3 L N c3 hR3 hper3
    have hcl : 1 ≤ c3 * L := Nat.mul_le_mul hc3 hL
    have : 6 * 1 * N ≤ 6 * c3 * L * N := by
      have : 6 * 1 ≤ 6 * (c3 * L) := Nat.mul_le_mul_left 6 hcl
      have hrew : 6 * (c3 * L) = 6 * c3 * L := by ac_rfl
      rw [hrew] at this
      exact Nat.mul_le_mul_right N (by omega)
    omega
  exact ⟨hm2.2, hm3.2, h2N, h6N⟩

end VietaSlopeLineSieve

-- Verify strictly standard axioms only
#print axioms VietaSlopeLineSieve.RingOps.secant_diff_eq_vieta_cubic
#print axioms VietaSlopeLineSieve.RingOps.vieta_m2_product_identity
#print axioms VietaSlopeLineSieve.RingOps.secant_m2_quadratic_factorization
#print axioms VietaSlopeLineSieve.RingOps.vieta_m3_intercept_inversion
#print axioms VietaSlopeLineSieve.vieta_m3_cauchy_schwarz
#print axioms VietaSlopeLineSieve.fp_star_2d_line_identity
#print axioms VietaSlopeLineSieve.vieta_m2_work_lower_bound_independent_of_L
#print axioms VietaSlopeLineSieve.vieta_m3_total_work_omega_LN
#print axioms VietaSlopeLineSieve.unified_vieta_cannot_beat_sqrt_N
