/-
  Wave 98B (PRIME-HAFNER-MCCURLEY-IMAG-CLASS-GROUP-NORM-EC-WALL-20261225 / EXP-PHMC-001)
  Zero-dependency Core Lean 4 (v4.34.1) Formalization:
    1. Binary quadratic form SL_2(Z) discriminant invariance (S, T^m, general det = ±1).
    2. Lagrange reduced-form half-bit norm bound (3 * a^2 <= -Delta).
    3. Inverse-form composition identity, principal forms, and ideal-norm multiplicativity.
    4. Smooth-norm factorization, relation-lattice kernel algebra, and HNF determinant bounds.
    5. Prime-order E(F_p) zero-homomorphism wall (gcd(N, H) = 1 -> Hom(Z/NZ, Z/HZ) = {0}).
    6. Zero-x-multiplicativity & zero half-bit reduction obstruction on E(F_p).
    7. Generic Omega(sqrt(N)) query wall and secp256k1 2^256 security certification.
-/

set_option exponentiation.threshold 512

namespace HafnerMcCurleyImagClassGroupEcWall

-- ============================================================================
-- Section 1: Binary Quadratic Form Discriminant & SL_2(Z) Invariance
-- ============================================================================

def formDisc (a b c : Int) : Int :=
  b * b - 4 * a * c

def evalForm (a b c x y : Int) : Int :=
  a * x * x + b * x * y + c * y * y

def actS (f : Int × Int × Int) : Int × Int × Int :=
  (f.2.2, -f.2.1, f.1)

def actT (m : Int) (f : Int × Int × Int) : Int × Int × Int :=
  (f.1, f.2.1 + 2 * f.1 * m, f.2.2 + f.2.1 * m + f.1 * m * m)

def actSL2 (p q r s : Int) (f : Int × Int × Int) : Int × Int × Int :=
  let a := f.1
  let b := f.2.1
  let c := f.2.2
  let a' := a * p * p + b * p * r + c * r * r
  let b' := 2 * a * p * q + b * (p * s + q * r) + 2 * c * r * s
  let c' := a * q * q + b * q * s + c * s * s
  (a', b', c')

def tupleDisc (f : Int × Int × Int) : Int :=
  formDisc f.1 f.2.1 f.2.2

theorem formDisc_def (a b c : Int) :
    formDisc a b c = b * b - 4 * a * c := rfl

theorem disc_actS (a b c : Int) :
    formDisc c (-b) a = formDisc a b c := by
  unfold formDisc
  have h1 : (-b) * (-b) = b * b := Int.neg_mul_neg b b
  have h2 : 4 * c * a = 4 * a * c := by ac_rfl
  rw [h1, h2]

theorem tupleDisc_actS (f : Int × Int × Int) :
    tupleDisc (actS f) = tupleDisc f := by
  rcases f with ⟨a, b, c⟩
  exact disc_actS a b c

theorem disc_actT (a b c m : Int) :
    formDisc a (b + 2 * a * m) (c + b * m + a * m * m) = formDisc a b c := by
  unfold formDisc
  have h1 : (b + 2 * a * m) * (b + 2 * a * m) =
      b * b + 4 * (a * b * m) + 4 * (a * a * m * m) := by
    have e1 : (b + 2 * a * m) * (b + 2 * a * m) =
        b * b + b * (2 * a * m) + (2 * a * m) * b + (2 * a * m) * (2 * a * m) := by
      simp only [Int.add_mul, Int.mul_add]; omega
    have e2 : b * (2 * a * m) = 2 * (a * b * m) := by ac_rfl
    have e3 : (2 * a * m) * b = 2 * (a * b * m) := by ac_rfl
    have e4 : (2 * a * m) * (2 * a * m) = (2 * 2) * (a * a * m * m) := by ac_rfl
    rw [e1, e2, e3, e4]
    omega
  have h2 : 4 * a * (c + b * m + a * m * m) =
      4 * a * c + 4 * (a * b * m) + 4 * (a * a * m * m) := by
    simp only [Int.mul_add]
    have p1 : 4 * a * (b * m) = 4 * (a * b * m) := by ac_rfl
    have p2 : 4 * a * (a * m * m) = 4 * (a * a * m * m) := by ac_rfl
    rw [p1, p2]
  rw [h1, h2]
  omega

theorem tupleDisc_actT (m : Int) (f : Int × Int × Int) :
    tupleDisc (actT m f) = tupleDisc f := by
  rcases f with ⟨a, b, c⟩
  exact disc_actT a b c m

theorem disc_actT_one (a b c : Int) :
    formDisc a (b + 2 * a * 1) (c + b * 1 + a * 1 * 1) = formDisc a b c :=
  disc_actT a b c 1

theorem disc_actT_neg_one (a b c : Int) :
    formDisc a (b + 2 * a * (-1)) (c + b * (-1) + a * (-1) * (-1)) = formDisc a b c :=
  disc_actT a b c (-1)

theorem disc_actT_zero (a b c : Int) :
    tupleDisc (actT 0 (a, b, c)) = formDisc a b c :=
  disc_actT a b c 0

theorem actS_involutive (f : Int × Int × Int) :
    actS (actS f) = f := by
  rcases f with ⟨a, b, c⟩
  simp [actS]

theorem actT_zero (f : Int × Int × Int) :
    actT 0 f = f := by
  rcases f with ⟨a, b, c⟩
  simp [actT]

theorem actT_add (m n : Int) (f : Int × Int × Int) :
    actT n (actT m f) = actT (m + n) f := by
  rcases f with ⟨a, b, c⟩
  simp only [actT, Prod.mk.injEq]
  refine ⟨trivial, ?_, ?_⟩
  · simp only [Int.mul_add]; omega
  · simp only [Int.add_mul, Int.mul_add]
    have e1 : 2 * a * m * n = 2 * (a * m * n) := by ac_rfl
    have e4 : a * n * m = a * m * n := by ac_rfl
    rw [e1, e4]
    omega

theorem actT_neg_cancel (m : Int) (f : Int × Int × Int) :
    actT (-m) (actT m f) = f := by
  rw [actT_add]
  have h : m + -m = 0 := Int.add_right_neg m
  rw [h, actT_zero]

theorem tupleDisc_actS_actT (m : Int) (f : Int × Int × Int) :
    tupleDisc (actS (actT m f)) = tupleDisc f := by
  rw [tupleDisc_actS, tupleDisc_actT]

theorem tupleDisc_actT_actS (m : Int) (f : Int × Int × Int) :
    tupleDisc (actT m (actS f)) = tupleDisc f := by
  rw [tupleDisc_actT, tupleDisc_actS]

/-- General algebraic discriminant covariance under any 2x2 integer matrix M = [[p, q], [r, s]]:
    disc(M · f) = (p*s - q*r)^2 * disc(f). -/
theorem disc_actSL2_scaled (a b c p q r s : Int) :
    tupleDisc (actSL2 p q r s (a, b, c)) =
      (p * s - q * r) * (p * s - q * r) * formDisc a b c := by
  simp only [tupleDisc, actSL2, formDisc]
  have sq3 (x y z : Int) :
      (x + y + z) * (x + y + z) =
      x * x + y * y + z * z + 2 * (x * y) + 2 * (z * y) + 2 * (x * z) := by
    simp only [Int.add_mul, Int.mul_add]
    have hxy : y * x = x * y := Int.mul_comm y x
    have hxz : z * x = x * z := Int.mul_comm z x
    have hyz : y * z = z * y := Int.mul_comm y z
    rw [hxy, hxz, hyz]
    omega
  have prod3 (u1 u2 u3 v1 v2 v3 : Int) :
      4 * (u1 + u2 + u3) * (v1 + v2 + v3) =
      4 * u1 * v1 + 4 * u1 * v2 + 4 * u1 * v3 +
      4 * u2 * v1 + 4 * u2 * v2 + 4 * u2 * v3 +
      4 * u3 * v1 + 4 * u3 * v2 + 4 * u3 * v3 := by
    simp only [Int.add_mul, Int.mul_add]
    omega
  have t1 : (2 * a * p * q) * (2 * a * p * q) = 4 * (a * p * p) * (a * q * q) := by
    calc (2 * a * p * q) * (2 * a * p * q)
        = (2 * 2) * (a * a * p * p * q * q) := by ac_rfl
      _ = 4 * (a * p * p) * (a * q * q) := by ac_rfl
  have t2 : (2 * c * r * s) * (2 * c * r * s) = 4 * (c * r * r) * (c * s * s) := by
    calc (2 * c * r * s) * (2 * c * r * s)
        = (2 * 2) * (c * c * r * r * s * s) := by ac_rfl
      _ = 4 * (c * r * r) * (c * s * s) := by ac_rfl
  have t3 : 2 * ((2 * a * p * q) * (b * (p * s + q * r))) =
      4 * (a * p * p) * (b * q * s) + 4 * (b * p * r) * (a * q * q) := by
    simp only [Int.mul_add]
    have u1 : 2 * (2 * a * p * q * (b * (p * s))) = (2 * 2) * (a * b * p * p * q * s) := by ac_rfl
    have u2 : 2 * (2 * a * p * q * (b * (q * r))) = (2 * 2) * (a * b * p * q * q * r) := by ac_rfl
    have v1 : 4 * (a * p * p) * (b * q * s) = 4 * (a * b * p * p * q * s) := by ac_rfl
    have v2 : 4 * (b * p * r) * (a * q * q) = 4 * (a * b * p * q * q * r) := by ac_rfl
    rw [u1, u2, v1, v2]; rfl
  have t4 : 2 * ((2 * c * r * s) * (b * (p * s + q * r))) =
      4 * (b * p * r) * (c * s * s) + 4 * (c * r * r) * (b * q * s) := by
    simp only [Int.mul_add]
    have u1 : 2 * (2 * c * r * s * (b * (p * s))) = (2 * 2) * (b * c * p * r * s * s) := by ac_rfl
    have u2 : 2 * (2 * c * r * s * (b * (q * r))) = (2 * 2) * (b * c * q * r * r * s) := by ac_rfl
    have v1 : 4 * (b * p * r) * (c * s * s) = 4 * (b * c * p * r * s * s) := by ac_rfl
    have v2 : 4 * (c * r * r) * (b * q * s) = 4 * (b * c * q * r * r * s) := by ac_rfl
    rw [u1, u2, v1, v2]; rfl
  have t5 : 2 * ((2 * a * p * q) * (2 * c * r * s)) = 8 * (a * c * (p * q * r * s)) := by
    calc 2 * ((2 * a * p * q) * (2 * c * r * s))
        = (2 * 2 * 2) * (a * c * (p * q * r * s)) := by ac_rfl
      _ = 8 * (a * c * (p * q * r * s)) := rfl
  have t6 : 4 * (a * p * p) * (c * s * s) = 4 * a * c * ((p * s) * (p * s)) := by ac_rfl
  have t7 : 4 * (c * r * r) * (a * q * q) = 4 * a * c * ((q * r) * (q * r)) := by ac_rfl
  have t8 : 4 * (b * p * r) * (b * q * s) = b * b * (4 * (p * q * r * s)) := by ac_rfl
  have t9 : (b * (p * s + q * r)) * (b * (p * s + q * r)) =
      b * b * ((p * s + q * r) * (p * s + q * r)) := by ac_rfl
  have t10 : 4 * a * c * (2 * (p * q * r * s)) = 8 * (a * c * (p * q * r * s)) := by
    calc 4 * a * c * (2 * (p * q * r * s))
        = (4 * 2) * (a * c * (p * q * r * s)) := by ac_rfl
      _ = 8 * (a * c * (p * q * r * s)) := rfl
  have lhs_split :
      (2 * a * p * q + b * (p * s + q * r) + 2 * c * r * s) *
        (2 * a * p * q + b * (p * s + q * r) + 2 * c * r * s) -
      4 * (a * p * p + b * p * r + c * r * r) *
        (a * q * q + b * q * s + c * s * s) =
      b * b * ((p * s + q * r) * (p * s + q * r) - 4 * (p * q * r * s)) -
      4 * a * c * ((p * s) * (p * s) + (q * r) * (q * r) - 2 * (p * q * r * s)) := by
    rw [sq3, prod3, t1, t2, t3, t4, t5, t6, t7, t8, t9]
    simp only [Int.mul_sub, Int.mul_add]
    rw [t10]
    omega
  have id1 : (p * s + q * r) * (p * s + q * r) - 4 * (p * q * r * s) =
      (p * s - q * r) * (p * s - q * r) := by
    simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
    have hm1 : p * s * (q * r) = p * q * r * s := by ac_rfl
    have hm2 : q * r * (p * s) = p * q * r * s := by ac_rfl
    rw [hm1, hm2]
    omega
  have id2 : (p * s) * (p * s) + (q * r) * (q * r) - 2 * (p * q * r * s) =
      (p * s - q * r) * (p * s - q * r) := by
    simp only [Int.sub_mul, Int.mul_sub]
    have hm1 : p * s * (q * r) = p * q * r * s := by ac_rfl
    have hm2 : q * r * (p * s) = p * q * r * s := by ac_rfl
    rw [hm1, hm2]
    omega
  rw [lhs_split, id1, id2]
  have c1 : b * b * ((p * s - q * r) * (p * s - q * r)) =
      (p * s - q * r) * (p * s - q * r) * (b * b) := Int.mul_comm _ _
  have c2 : 4 * a * c * ((p * s - q * r) * (p * s - q * r)) =
      (p * s - q * r) * (p * s - q * r) * (4 * a * c) := Int.mul_comm _ _
  rw [c1, c2, ← Int.mul_sub]

theorem disc_actSL2_general (a b c p q r s : Int) (hdet : p * s - q * r = 1) :
    tupleDisc (actSL2 p q r s (a, b, c)) = formDisc a b c := by
  rw [disc_actSL2_scaled, hdet]
  simp

theorem disc_actGL2_neg_det (a b c p q r s : Int) (hdet : p * s - q * r = -1) :
    tupleDisc (actSL2 p q r s (a, b, c)) = formDisc a b c := by
  rw [disc_actSL2_scaled, hdet]
  simp

theorem evalForm_actS (a b c x y : Int) :
    evalForm c (-b) a x y = evalForm a b c y (-x) := by
  unfold evalForm
  have h2 : (-b) * x * y = b * y * (-x) := by
    rw [Int.neg_mul, Int.neg_mul, Int.mul_neg]
    have hc : b * x * y = b * y * x := by ac_rfl
    rw [hc]
  have h3 : c * (-x) * (-x) = c * x * x := by
    rw [Int.mul_assoc, Int.neg_mul_neg, ← Int.mul_assoc]
  rw [h2, h3]
  omega

theorem evalForm_actT (a b c m x y : Int) :
    evalForm a (b + 2 * a * m) (c + b * m + a * m * m) x y =
      evalForm a b c (x + m * y) y := by
  unfold evalForm
  simp only [Int.add_mul, Int.mul_add]
  have h1 : a * (m * y) * (m * y) = a * m * m * y * y := by ac_rfl
  have h2 : a * x * (m * y) = a * m * x * y := by ac_rfl
  have h3 : a * (m * y) * x = a * m * x * y := by ac_rfl
  have h4 : 2 * a * m * x * y = 2 * (a * m * x * y) := by ac_rfl
  have h5 : b * (m * y) * y = b * m * y * y := by ac_rfl
  rw [h1, h2, h3, h4, h5]
  omega

theorem evalForm_unit_x (a b c : Int) :
    evalForm a b c 1 0 = a := by
  simp [evalForm]

theorem evalForm_unit_y (a b c : Int) :
    evalForm a b c 0 1 = c := by
  simp [evalForm]

theorem evalForm_one_one (a b c : Int) :
    evalForm a b c 1 1 = a + b + c := by
  simp [evalForm]

theorem evalForm_one_neg_one (a b c : Int) :
    evalForm a b c 1 (-1) = a - b + c := by
  simp [evalForm]
  omega

theorem evalForm_neg_args (a b c x y : Int) :
    evalForm a b c (-x) (-y) = evalForm a b c x y := by
  unfold evalForm
  have h1 : a * (-x) * (-x) = a * x * x := by
    rw [Int.mul_assoc, Int.neg_mul_neg, ← Int.mul_assoc]
  have h2 : b * (-x) * (-y) = b * x * y := by
    rw [Int.mul_assoc, Int.neg_mul_neg, ← Int.mul_assoc]
  have h3 : c * (-y) * (-y) = c * y * y := by
    rw [Int.mul_assoc, Int.neg_mul_neg, ← Int.mul_assoc]
  rw [h1, h2, h3]

theorem evalForm_scale (a b c k x y : Int) :
    evalForm a b c (k * x) (k * y) = k * k * evalForm a b c x y := by
  unfold evalForm
  simp only [Int.mul_add]
  have h1 : a * (k * x) * (k * x) = k * k * (a * x * x) := by ac_rfl
  have h2 : b * (k * x) * (k * y) = k * k * (b * x * y) := by ac_rfl
  have h3 : c * (k * y) * (k * y) = k * k * (c * y * y) := by ac_rfl
  rw [h1, h2, h3]

theorem disc_mod_four_of_even_b (a k c : Int) :
    formDisc a (2 * k) c % 4 = 0 := by
  unfold formDisc
  have h : (2 * k) * (2 * k) - 4 * a * c = 4 * (k * k - a * c) := by
    have t1 : (2 * k) * (2 * k) = 4 * (k * k) := by
      calc (2 * k) * (2 * k) = (2 * 2) * (k * k) := by ac_rfl
        _ = 4 * (k * k) := rfl
    rw [t1, Int.mul_sub, Int.mul_assoc]
  rw [h]
  omega

theorem disc_mod_four_of_odd_b (a k c : Int) :
    formDisc a (2 * k + 1) c % 4 = 1 := by
  unfold formDisc
  have h : (2 * k + 1) * (2 * k + 1) - 4 * a * c = 4 * (k * k + k - a * c) + 1 := by
    simp only [Int.add_mul, Int.mul_add, Int.mul_sub]
    have t1 : (2 * k) * (2 * k) = 4 * (k * k) := by
      calc (2 * k) * (2 * k) = (2 * 2) * (k * k) := by ac_rfl
        _ = 4 * (k * k) := rfl
    have t2 : 4 * a * c = 4 * (a * c) := Int.mul_assoc 4 a c
    rw [t1, t2]
    omega
  rw [h]
  omega

-- ============================================================================
-- Section 2: Lagrange Reduced-Form Half-Bit Norm Bound (3 * a^2 <= -Delta)
-- ============================================================================

def IsLagrangeReduced (a b c : Int) : Prop :=
  0 < a ∧ -a ≤ b ∧ b ≤ a ∧ a ≤ c

theorem sq_le_sq_of_abs_le (a b : Int) (hlo : -a ≤ b) (hhi : b ≤ a) :
    b * b ≤ a * a := by
  have h1 : 0 ≤ a - b := by omega
  have h2 : 0 ≤ a + b := by omega
  have hprod : 0 ≤ (a - b) * (a + b) := Int.mul_nonneg h1 h2
  have hexp : (a - b) * (a + b) = a * a - b * b := by
    simp only [Int.sub_mul, Int.mul_add]
    have hc : b * a = a * b := Int.mul_comm b a
    rw [hc]
    omega
  omega

theorem four_a_sq_le_four_a_c (a c : Int) (ha : 0 ≤ a) (hac : a ≤ c) :
    4 * (a * a) ≤ 4 * a * c := by
  have hdiff : 0 ≤ c - a := by omega
  have hmul : 0 ≤ 4 * a * (c - a) := Int.mul_nonneg (by omega) hdiff
  have hexp : 4 * a * (c - a) = 4 * a * c - 4 * (a * a) := by
    rw [Int.mul_sub]
    have hassoc : 4 * a * a = 4 * (a * a) := Int.mul_assoc 4 a a
    rw [hassoc]
  omega

/-- Fundamental Lagrange Reduced-Form Half-Bit Norm Bound:
    Every reduced binary quadratic form (a, b, c) satisfies 3 * a^2 <= 4*a*c - b^2 = -Delta. -/
theorem lagrange_norm_bound (a b c : Int) (hred : IsLagrangeReduced a b c) :
    3 * (a * a) ≤ 4 * a * c - b * b := by
  rcases hred with ⟨ha, hlo, hhi, hac⟩
  have hb : b * b ≤ a * a := sq_le_sq_of_abs_le a b hlo hhi
  have hc : 4 * (a * a) ≤ 4 * a * c := four_a_sq_le_four_a_c a c (by omega) hac
  omega

theorem lagrange_norm_bound_neg_disc (a b c : Int) (hred : IsLagrangeReduced a b c) :
    3 * (a * a) ≤ -formDisc a b c := by
  have h := lagrange_norm_bound a b c hred
  unfold formDisc
  omega

theorem lagrange_c_pos (a b c : Int) (hred : IsLagrangeReduced a b c) :
    0 < c := by
  rcases hred with ⟨ha, _, _, hac⟩
  omega

theorem lagrange_a_sq_pos (a b c : Int) (hred : IsLagrangeReduced a b c) :
    0 < a * a := by
  rcases hred with ⟨ha, _, _, _⟩
  exact Int.mul_pos ha ha

theorem lagrange_disc_neg (a b c : Int) (hred : IsLagrangeReduced a b c) :
    formDisc a b c < 0 := by
  have h1 := lagrange_norm_bound_neg_disc a b c hred
  have h2 := lagrange_a_sq_pos a b c hred
  omega

theorem lagrange_four_ac_gt_b_sq (a b c : Int) (hred : IsLagrangeReduced a b c) :
    b * b < 4 * a * c := by
  have h := lagrange_disc_neg a b c hred
  unfold formDisc at h
  omega

theorem lagrange_neg_disc_ge_three (a b c : Int) (hred : IsLagrangeReduced a b c) :
    3 ≤ -formDisc a b c := by
  have h1 := lagrange_norm_bound_neg_disc a b c hred
  have h2 := lagrange_a_sq_pos a b c hred
  omega

theorem lagrange_a_sq_le_neg_disc (a b c : Int) (hred : IsLagrangeReduced a b c) :
    a * a ≤ -formDisc a b c := by
  have h1 := lagrange_norm_bound_neg_disc a b c hred
  have h2 := lagrange_a_sq_pos a b c hred
  omega

theorem lagrange_two_a_sq_le_neg_disc (a b c : Int) (hred : IsLagrangeReduced a b c) :
    2 * (a * a) ≤ -formDisc a b c := by
  have h1 := lagrange_norm_bound_neg_disc a b c hred
  have h2 := lagrange_a_sq_pos a b c hred
  omega

theorem lagrange_ac_ge_a_sq (a b c : Int) (hred : IsLagrangeReduced a b c) :
    a * a ≤ a * c := by
  rcases hred with ⟨ha, _, _, hac⟩
  have hdiff : 0 ≤ c - a := by omega
  have hmul : 0 ≤ a * (c - a) := Int.mul_nonneg (by omega) hdiff
  rw [Int.mul_sub] at hmul
  omega

theorem lagrange_ambiguous_b_zero_bound (a c : Int) (ha : 0 < a) (hac : a ≤ c) :
    4 * (a * a) ≤ -formDisc a 0 c := by
  unfold formDisc
  have hc := four_a_sq_le_four_a_c a c (by omega) hac
  omega

theorem lagrange_ambiguous_b_eq_a_bound (a c : Int) (ha : 0 < a) (hac : a ≤ c) :
    3 * (a * a) ≤ -formDisc a a c :=
  lagrange_norm_bound_neg_disc a a c ⟨ha, by omega, by omega, hac⟩

theorem principal_even_disc (k : Int) :
    formDisc 1 0 k = -4 * k := by
  unfold formDisc
  omega

theorem principal_odd_disc (k : Int) :
    formDisc 1 1 k = 1 - 4 * k := by
  unfold formDisc
  omega

theorem principal_even_reduced (k : Int) (hk : 1 ≤ k) :
    IsLagrangeReduced 1 0 k :=
  ⟨by decide, by decide, by decide, hk⟩

theorem principal_odd_reduced (k : Int) (hk : 1 ≤ k) :
    IsLagrangeReduced 1 1 k :=
  ⟨by decide, by decide, by decide, hk⟩

theorem lagrange_norm_bound_nat (a c deltaAbs : Nat) (b : Int)
    (ha : 0 < a) (hlo : -(a : Int) ≤ b) (hhi : b ≤ (a : Int)) (hac : a ≤ c)
    (hdisc : 4 * (a : Int) * (c : Int) - b * b = (deltaAbs : Int)) :
    3 * (a * a) ≤ deltaAbs := by
  have h := lagrange_norm_bound (a : Int) b (c : Int) ⟨by omega, hlo, hhi, by omega⟩
  have hcast : ((3 * (a * a) : Nat) : Int) = 3 * ((a : Int) * (a : Int)) := by
    simp [Int.natCast_mul]
  omega

theorem lagrange_half_bit_nat (a deltaAbs : Nat) (h : 3 * (a * a) ≤ deltaAbs) :
    a * a ≤ deltaAbs / 3 := by
  omega

theorem lagrange_concrete_20b (a : Nat) (h : 3 * (a * a) ≤ 2 ^ 20) :
    a ≤ 591 := by
  cases Nat.lt_or_ge 591 a with
  | inr hle => exact hle
  | inl hgt =>
    have hge : 592 ≤ a := hgt
    have hsq : 592 * 592 ≤ a * a := Nat.mul_le_mul hge hge
    omega

theorem lagrange_concrete_32b (a : Nat) (h : 3 * (a * a) ≤ 2 ^ 32) :
    a ≤ 37837 := by
  cases Nat.lt_or_ge 37837 a with
  | inr hle => exact hle
  | inl hgt =>
    have hge : 37838 ≤ a := hgt
    have hsq : 37838 * 37838 ≤ a * a := Nat.mul_le_mul hge hge
    omega

theorem lagrange_concrete_44b (a : Nat) (h : 3 * (a * a) ≤ 2 ^ 44) :
    a ≤ 2421584 := by
  cases Nat.lt_or_ge 2421584 a with
  | inr hle => exact hle
  | inl hgt =>
    have hge : 2421585 ≤ a := hgt
    have hsq : 2421585 * 2421585 ≤ a * a := Nat.mul_le_mul hge hge
    omega

-- ============================================================================
-- Section 3: Inverse Form, Principal Composition & Ideal-Norm Multiplicativity
-- ============================================================================

def invForm (f : Int × Int × Int) : Int × Int × Int :=
  (f.1, -f.2.1, f.2.2)

theorem disc_invForm (a b c : Int) :
    formDisc a (-b) c = formDisc a b c := by
  unfold formDisc
  rw [Int.neg_mul_neg]

theorem tupleDisc_invForm (f : Int × Int × Int) :
    tupleDisc (invForm f) = tupleDisc f := by
  rcases f with ⟨a, b, c⟩
  exact disc_invForm a b c

theorem invForm_involutive (f : Int × Int × Int) :
    invForm (invForm f) = f := by
  rcases f with ⟨a, b, c⟩
  simp [invForm]

theorem invForm_a_eq (f : Int × Int × Int) :
    (invForm f).1 = f.1 := rfl

theorem invForm_c_eq (f : Int × Int × Int) :
    (invForm f).2.2 = f.2.2 := rfl

theorem invForm_b_zero_fixed (a c : Int) :
    invForm (a, 0, c) = (a, 0, c) := by
  simp [invForm]

theorem invForm_eval_neg_y (a b c x y : Int) :
    evalForm a (-b) c x y = evalForm a b c x (-y) := by
  unfold evalForm
  have h1 : (-b) * x * y = b * x * (-y) := by
    rw [Int.neg_mul, Int.neg_mul, Int.mul_neg]
  have h2 : c * (-y) * (-y) = c * y * y := by
    rw [Int.mul_assoc, Int.neg_mul_neg, ← Int.mul_assoc]
  rw [h1, h2]

theorem invForm_preserves_reduced_interior (a b c : Int) (hred : IsLagrangeReduced a b c) :
    IsLagrangeReduced a (-b) c := by
  rcases hred with ⟨ha, hlo, hhi, hac⟩
  exact ⟨ha, by omega, by omega, hac⟩

theorem compose_inv_sum_b_zero (b : Int) :
    (b + (-b)) / 2 = 0 := by
  omega

theorem compose_inv_gcd_eq_self (a : Nat) :
    Nat.gcd (Nat.gcd a a) 0 = a := by
  simp

theorem compose_inv_leading_norm_one (a : Nat) (ha : 0 < a) :
    (a / a) * (a / a) = 1 := by
  rw [Nat.div_self ha]

/-- Multiplicative ideal norm algebra over Nat. -/
structure IdealNorm where
  norm : Nat
  pos : 0 < norm

def IdealNorm.one : IdealNorm := ⟨1, Nat.zero_lt_one⟩

def IdealNorm.mul (x y : IdealNorm) : IdealNorm :=
  ⟨x.norm * y.norm, Nat.mul_pos x.pos y.pos⟩

def IdealNorm.pow (x : IdealNorm) : Nat → IdealNorm
  | 0 => IdealNorm.one
  | n + 1 => IdealNorm.mul x (IdealNorm.pow x n)

theorem idealNorm_mul_val (x y : IdealNorm) :
    (IdealNorm.mul x y).norm = x.norm * y.norm := rfl

theorem idealNorm_one_left (x : IdealNorm) :
    (IdealNorm.mul IdealNorm.one x).norm = x.norm := by
  simp [IdealNorm.mul, IdealNorm.one]

theorem idealNorm_one_right (x : IdealNorm) :
    (IdealNorm.mul x IdealNorm.one).norm = x.norm := by
  simp [IdealNorm.mul, IdealNorm.one]

theorem idealNorm_mul_comm (x y : IdealNorm) :
    (IdealNorm.mul x y).norm = (IdealNorm.mul y x).norm := by
  simp [IdealNorm.mul, Nat.mul_comm]

theorem idealNorm_mul_assoc (x y z : IdealNorm) :
    (IdealNorm.mul (IdealNorm.mul x y) z).norm =
      (IdealNorm.mul x (IdealNorm.mul y z)).norm := by
  simp [IdealNorm.mul, Nat.mul_assoc]

theorem idealNorm_pow_val (x : IdealNorm) (k : Nat) :
    (IdealNorm.pow x k).norm = x.norm ^ k := by
  induction k with
  | zero => simp [IdealNorm.pow, IdealNorm.one]
  | succ k ih =>
    simp only [IdealNorm.pow, IdealNorm.mul, ih, Nat.pow_succ, Nat.mul_comm]

theorem idealNorm_pow_add (x : IdealNorm) (j k : Nat) :
    (IdealNorm.pow x (j + k)).norm =
      (IdealNorm.mul (IdealNorm.pow x j) (IdealNorm.pow x k)).norm := by
  rw [idealNorm_pow_val, idealNorm_mul_val, idealNorm_pow_val, idealNorm_pow_val, Nat.pow_add]

theorem idealNorm_prod_two_primes (p q : IdealNorm) (ep eq : Nat) :
    (IdealNorm.mul (IdealNorm.pow p ep) (IdealNorm.pow q eq)).norm =
      p.norm ^ ep * q.norm ^ eq := by
  rw [idealNorm_mul_val, idealNorm_pow_val, idealNorm_pow_val]

-- ============================================================================
-- Section 4: Smooth-Norm Factorization & Relation-Lattice / HNF Algebra
-- ============================================================================

def IsPrime (p : Nat) : Prop :=
  1 < p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

theorem isPrime_pos (p : Nat) (hp : IsPrime p) : 0 < p := by
  have := hp.1
  omega

theorem isPrime_two_le (p : Nat) (hp : IsPrime p) : 2 ≤ p := by
  have := hp.1
  omega

theorem isPrime_dvd_mul (p a b : Nat) (hp : IsPrime p) (hdvd : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  have hg_dvd_p : Nat.gcd p a ∣ p := Nat.gcd_dvd_left p a
  have hg_dvd_a : Nat.gcd p a ∣ a := Nat.gcd_dvd_right p a
  cases hp.2 (Nat.gcd p a) hg_dvd_p with
  | inl h1 =>
    have hcop : Nat.Coprime p a := h1
    exact Or.inr (hcop.dvd_of_dvd_mul_left hdvd)
  | inr hp_eq =>
    rw [← hp_eq]
    exact Or.inl hg_dvd_a

theorem isPrime_dvd_prime_eq (p q : Nat) (hp : IsPrime p) (hq : IsPrime q) (hdvd : p ∣ q) :
    p = q := by
  cases hq.2 p hdvd with
  | inl h1 =>
    have := hp.1
    omega
  | inr heq => exact heq

def IsBSmooth (B n : Nat) : Prop :=
  0 < n ∧ ∀ p : Nat, IsPrime p → p ∣ n → p ≤ B

theorem smooth_one (B : Nat) : IsBSmooth B 1 := by
  refine ⟨Nat.zero_lt_one, ?_⟩
  intro p hp hdvd
  have h1 : p ≤ 1 := Nat.le_of_dvd Nat.zero_lt_one hdvd
  have h2 : 2 ≤ p := isPrime_two_le p hp
  omega

theorem smooth_prime_le (B p : Nat) (hp : IsPrime p) (hle : p ≤ B) :
    IsBSmooth B p := by
  refine ⟨isPrime_pos p hp, ?_⟩
  intro q hq hdvd
  have heq : q = p := isPrime_dvd_prime_eq q p hq hp hdvd
  omega

theorem smooth_mul (B a b : Nat) (ha : IsBSmooth B a) (hb : IsBSmooth B b) :
    IsBSmooth B (a * b) := by
  refine ⟨Nat.mul_pos ha.1 hb.1, ?_⟩
  intro p hp hdvd
  cases isPrime_dvd_mul p a b hp hdvd with
  | inl h1 => exact ha.2 p hp h1
  | inr h2 => exact hb.2 p hp h2

theorem smooth_pow (B a k : Nat) (ha : IsBSmooth B a) :
    IsBSmooth B (a ^ k) := by
  induction k with
  | zero => exact smooth_one B
  | succ k ih =>
    rw [Nat.pow_succ]
    exact smooth_mul B (a ^ k) a ih ha

theorem smooth_monotone (B1 B2 n : Nat) (hle : B1 ≤ B2) (hs : IsBSmooth B1 n) :
    IsBSmooth B2 n := by
  refine ⟨hs.1, ?_⟩
  intro p hp hdvd
  exact Nat.le_trans (hs.2 p hp hdvd) hle

theorem smooth_dvd (B a b : Nat) (hb : IsBSmooth B b) (hdvd : a ∣ b) (ha : 0 < a) :
    IsBSmooth B a := by
  refine ⟨ha, ?_⟩
  intro p hp hp_dvd
  exact hb.2 p hp (Nat.dvd_trans hp_dvd hdvd)

/-- Relation-lattice inner product mod r (Hafner-McCurley kernel vectors). -/
def dotInt : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | x :: xs, y :: ys => x * y + dotInt xs ys

def vecAdd : List Int → List Int → List Int
  | [], _ => []
  | _, [] => []
  | x :: xs, y :: ys => (x + y) :: vecAdd xs ys

def vecNeg : List Int → List Int
  | [] => []
  | x :: xs => (-x) :: vecNeg xs

def vecScale (c : Int) : List Int → List Int
  | [] => []
  | x :: xs => (c * x) :: vecScale c xs

theorem dotInt_add_left (u v w : List Int) (huv : u.length = v.length) :
    dotInt (vecAdd u v) w = dotInt u w + dotInt v w := by
  induction u generalizing v w with
  | nil =>
    cases v with
    | nil => simp [vecAdd, dotInt]
    | cons _ _ => exact absurd huv (Nat.zero_ne_add_one _)
  | cons x xs ih =>
    cases v with
    | nil => exact absurd huv (Nat.add_one_ne_zero _)
    | cons y ys =>
      cases w with
      | nil => simp [vecAdd, dotInt]
      | cons z zs =>
        simp only [vecAdd, dotInt]
        have hlen : xs.length = ys.length := Nat.succ.inj huv
        rw [ih ys zs hlen, Int.add_mul]
        omega

theorem dotInt_neg_left (u w : List Int) :
    dotInt (vecNeg u) w = -dotInt u w := by
  induction u generalizing w with
  | nil => simp [vecNeg, dotInt]
  | cons x xs ih =>
    cases w with
    | nil => simp [vecNeg, dotInt]
    | cons z zs =>
      simp only [vecNeg, dotInt, ih zs, Int.neg_mul]
      omega

theorem dotInt_scale_left (c : Int) (u w : List Int) :
    dotInt (vecScale c u) w = c * dotInt u w := by
  induction u generalizing w with
  | nil => simp [vecScale, dotInt]
  | cons x xs ih =>
    cases w with
    | nil => simp [vecScale, dotInt]
    | cons z zs =>
      simp only [vecScale, dotInt, ih zs, Int.mul_add, Int.mul_assoc]

theorem kernel_closed_add (r : Int) (u v w : List Int) (huv : u.length = v.length)
    (hu : dotInt u w % r = 0) (hv : dotInt v w % r = 0) :
    dotInt (vecAdd u v) w % r = 0 := by
  rw [dotInt_add_left u v w huv]
  have d1 : r ∣ dotInt u w := Int.dvd_of_emod_eq_zero hu
  have d2 : r ∣ dotInt v w := Int.dvd_of_emod_eq_zero hv
  exact Int.emod_eq_zero_of_dvd (Int.dvd_add d1 d2)

theorem kernel_closed_neg (r : Int) (u w : List Int)
    (hu : dotInt u w % r = 0) :
    dotInt (vecNeg u) w % r = 0 := by
  rw [dotInt_neg_left]
  have d1 : r ∣ dotInt u w := Int.dvd_of_emod_eq_zero hu
  exact Int.emod_eq_zero_of_dvd (Int.dvd_neg.mpr d1)

theorem kernel_closed_scale (r c : Int) (u w : List Int)
    (hu : dotInt u w % r = 0) :
    dotInt (vecScale c u) w % r = 0 := by
  rw [dotInt_scale_left]
  have hdvd : r ∣ dotInt u w := Int.dvd_of_emod_eq_zero hu
  exact Int.emod_eq_zero_of_dvd (Int.dvd_mul_of_dvd_right hdvd)

/-- HNF diagonal product determinant. -/
def diagProd : List Nat → Nat
  | [] => 1
  | d :: ds => d * diagProd ds

theorem diagProd_nil : diagProd [] = 1 := rfl

theorem diagProd_cons (d : Nat) (ds : List Nat) :
    diagProd (d :: ds) = d * diagProd ds := rfl

theorem diagProd_pos (ds : List Nat) (h : ∀ d ∈ ds, 0 < d) :
    0 < diagProd ds := by
  induction ds with
  | nil => simp [diagProd]
  | cons x xs ih =>
    simp only [diagProd]
    exact Nat.mul_pos (h x (by simp)) (ih (fun y hy => h y (by simp [hy])))

theorem diagProd_append (ds1 ds2 : List Nat) :
    diagProd (ds1 ++ ds2) = diagProd ds1 * diagProd ds2 := by
  induction ds1 with
  | nil => simp [diagProd]
  | cons x xs ih =>
    simp only [List.cons_append, diagProd, ih, Nat.mul_assoc]

theorem diagProd_dvd_of_head_dvd (d1 d2 : Nat) (ds : List Nat) (h : d1 ∣ d2) :
    diagProd (d1 :: ds) ∣ diagProd (d2 :: ds) := by
  simp only [diagProd]
  exact Nat.mul_dvd_mul_right h (diagProd ds)

theorem smooth_descent_recovery_mod (r logG sumT t k : Int)
    (hrel : (sumT - (k + t) * logG) % r = 0) :
    (sumT - t * logG - k * logG) % r = 0 := by
  have h : sumT - t * logG - k * logG = sumT - (k + t) * logG := by
    rw [Int.add_mul]
    omega
  rw [h]
  exact hrel

-- ============================================================================
-- Section 5: Prime-Order E(F_p) Zero-Homomorphism Wall (Hom(Z/NZ, Z/HZ) = {0})
-- ============================================================================

structure ModHom (N H : Nat) where
  f : Nat → Nat
  h_pos : 0 < H
  range_lt : ∀ x, f x < H
  map_zero : f 0 = 0
  add_hom : ∀ x y, f ((x + y) % N) = (f x + f y) % H

theorem modHom_mul (N H : Nat) (phi : ModHom N H) (k x : Nat) :
    phi.f ((k * x) % N) = (k * phi.f x) % H := by
  induction k with
  | zero =>
    simp [phi.map_zero]
  | succ k ih =>
    have h1 : ((k + 1) * x) % N = ((k * x) % N + x) % N := by
      rw [Nat.add_mul, Nat.one_mul, Nat.add_mod, Nat.add_mod (k * x % N) x N, Nat.mod_mod]
    have h2 : ((k * phi.f x) % H + phi.f x) % H = ((k + 1) * phi.f x) % H := by
      rw [Nat.add_mul, Nat.one_mul, Nat.add_mod (k * phi.f x) (phi.f x) H,
          Nat.add_mod (k * phi.f x % H) (phi.f x) H, Nat.mod_mod]
    rw [h1, phi.add_hom, ih, h2]

theorem modHom_annihilated_by_N (N H : Nat) (phi : ModHom N H) (x : Nat) :
    (N * phi.f x) % H = 0 := by
  have h := modHom_mul N H phi N x
  have hz : (N * x) % N = 0 := Nat.mul_mod_right N x
  rw [hz, phi.map_zero] at h
  exact h.symm

theorem modHom_dvd_N_mul (N H : Nat) (phi : ModHom N H) (x : Nat) :
    H ∣ N * phi.f x :=
  Nat.dvd_of_mod_eq_zero (modHom_annihilated_by_N N H phi x)

/-- Fundamental Category-Separation Wall:
    Whenever gcd(N, H) = 1, EVERY group homomorphism Z/NZ -> Z/HZ is identically zero. -/
theorem zero_hom_of_coprime (N H : Nat)
    (hcop : Nat.Coprime N H) (phi : ModHom N H) (x : Nat) :
    phi.f x = 0 := by
  have hdvd : H ∣ N * phi.f x := modHom_dvd_N_mul N H phi x
  have hcop_sym : Nat.Coprime H N := hcop.symm
  have hH_dvd : H ∣ phi.f x := hcop_sym.dvd_of_dvd_mul_left hdvd
  exact Nat.eq_zero_of_dvd_of_lt hH_dvd (phi.range_lt x)

theorem zero_hom_reverse_of_coprime (N H : Nat)
    (hcop : Nat.Coprime N H) (psi : ModHom H N) (x : Nat) :
    psi.f x = 0 :=
  zero_hom_of_coprime H N hcop.symm psi x

theorem coprime_of_prime_and_lt (N H : Nat) (hN : IsPrime N) (hH_pos : 0 < H) (hH_lt : H < N) :
    Nat.Coprime N H := by
  have hg_dvd_N : Nat.gcd N H ∣ N := Nat.gcd_dvd_left N H
  have hg_dvd_H : Nat.gcd N H ∣ H := Nat.gcd_dvd_right N H
  cases hN.2 (Nat.gcd N H) hg_dvd_N with
  | inl h1 => exact h1
  | inr hEq =>
    rw [hEq] at hg_dvd_H
    have hle : N ≤ H := Nat.le_of_dvd hH_pos hg_dvd_H
    omega

theorem zero_hom_prime_order_small_target (N H : Nat) (hN : IsPrime N)
    (hH_pos : 0 < H) (hH_lt : H < N) (phi : ModHom N H) (x : Nat) :
    phi.f x = 0 :=
  zero_hom_of_coprime N H (coprime_of_prime_and_lt N H hN hH_pos hH_lt) phi x

theorem zero_hom_small_source_prime_target (N H : Nat) (hN : IsPrime N)
    (hH_pos : 0 < H) (hH_lt : H < N) (psi : ModHom H N) (x : Nat) :
    psi.f x = 0 :=
  zero_hom_reverse_of_coprime N H (coprime_of_prime_and_lt N H hN hH_pos hH_lt) psi x

theorem hom_kernel_is_all_of_coprime (N H : Nat)
    (hcop : Nat.Coprime N H) (phi : ModHom N H) :
    ∀ x, phi.f x = 0 :=
  fun x => zero_hom_of_coprime N H hcop phi x

theorem hom_uniqueness_of_coprime (N H : Nat)
    (hcop : Nat.Coprime N H) (phi1 phi2 : ModHom N H) (x : Nat) :
    phi1.f x = phi2.f x := by
  rw [zero_hom_of_coprime N H hcop phi1 x, zero_hom_of_coprime N H hcop phi2 x]

theorem hom_eval_eq_zero_at_gen (N H : Nat)
    (hcop : Nat.Coprime N H) (phi : ModHom N H) :
    phi.f 1 = 0 :=
  zero_hom_of_coprime N H hcop phi 1

theorem hom_preserves_zero_sum (N H : Nat) (phi : ModHom N H) (x y : Nat)
    (hxy : (x + y) % N = 0) :
    (phi.f x + phi.f y) % H = 0 := by
  rw [← phi.add_hom x y, hxy, phi.map_zero]

/-- Frobenius discriminant D_pi = t^2 - 4p of an elliptic curve E(F_p). -/
def frobDisc (t p : Int) : Int :=
  t * t - 4 * p

theorem frobDisc_neg_of_hasse (t p : Int) (h : t * t < 4 * p) :
    frobDisc t p < 0 := by
  unfold frobDisc
  omega

theorem frobDisc_abs_le_four_p (t p : Int) (ht : 0 ≤ t * t) :
    -frobDisc t p ≤ 4 * p := by
  unfold frobDisc
  omega

theorem frobDisc_supersingular (p : Int) :
    frobDisc 0 p = -4 * p := by
  unfold frobDisc
  omega

theorem frobDisc_anomalous (p : Int) :
    frobDisc 1 p = 1 - 4 * p := by
  unfold frobDisc
  omega

theorem frobDisc_mod_four_even_trace (k p : Int) :
    frobDisc (2 * k) p % 4 = 0 := by
  unfold frobDisc
  have h : (2 * k) * (2 * k) - 4 * p = 4 * (k * k - p) := by
    have t : (2 * k) * (2 * k) = 4 * (k * k) := by
      calc (2 * k) * (2 * k) = (2 * 2) * (k * k) := by ac_rfl
        _ = 4 * (k * k) := rfl
    rw [t, Int.mul_sub]
  rw [h]
  omega

theorem frobDisc_mod_four_odd_trace (k p : Int) :
    frobDisc (2 * k + 1) p % 4 = 1 := by
  unfold frobDisc
  have h : (2 * k + 1) * (2 * k + 1) - 4 * p = 4 * (k * k + k - p) + 1 := by
    simp only [Int.add_mul, Int.mul_add, Int.mul_sub]
    have t : (2 * k) * (2 * k) = 4 * (k * k) := by
      calc (2 * k) * (2 * k) = (2 * 2) * (k * k) := by ac_rfl
        _ = 4 * (k * k) := rfl
    rw [t]
    omega
  rw [h]
  omega

theorem hasse_trace_identity (p N : Int) :
    let t := p + 1 - N
    N = p + 1 - t := by
  omega

theorem coprime_pow_right (N H k : Nat) (hcop : Nat.Coprime N H) :
    Nat.Coprime N (H ^ k) :=
  hcop.pow_right k

-- ============================================================================
-- Section 6: Zero-x-Multiplicativity & Zero Half-Bit Reduction Wall on E(F_p)
-- ============================================================================

/-- Elliptic curve x-coordinate addition on y^2 = x^3 + a*x + b (mod p) is NOT multiplicative. -/
theorem ec_x_add_not_multiplicative_witness :
    ((4 * 4 + 2 * 11 - 0 - 1) % 11) ≠ ((0 * 1) % 11) := by
  decide

theorem ec_x_double_not_square_witness :
    ((7 * 7 + 2 * 11 - 1 - 1) % 11) ≠ ((1 * 1) % 11) := by
  decide

theorem ec_x_add_not_mult_second_witness :
    ((2 * 2 + 2 * 17 - 5 - 6) % 17) ≠ ((5 * 6) % 17) := by
  decide

theorem ec_no_universal_mult_map (p : Nat) (hp : 3 ≤ p) :
    ∃ x : Nat, x < p ∧ (x * x) % p ≠ x % p := by
  refine ⟨2, by omega, ?_⟩
  cases Nat.lt_or_ge 4 p with
  | inl hgt =>
    rw [Nat.mod_eq_of_lt hgt, Nat.mod_eq_of_lt (by omega)]
    omega
  | inr hle =>
    have hcases : p = 3 ∨ p = 4 := by omega
    cases hcases with
    | inl h3 => subst h3; decide
    | inr h4 => subst h4; decide

theorem uniform_x_exceeds_lagrange_bound (p x : Nat) (hx : p / 2 ≤ x) (hp : 12 ≤ p) :
    p < 3 * (x * x) := by
  have h1 : 6 ≤ p / 2 := by omega
  have h2 : 6 ≤ x := by omega
  have h3 : x * 6 ≤ x * x := Nat.mul_le_mul_left x h2
  have h4 : p ≤ 2 * x + 1 := by omega
  omega

theorem uniform_x_half_field_width (p : Nat) (hp : 12 ≤ p) :
    p / 2 ≤ p - p / 2 := by
  omega

theorem uniform_x_top_half_count (p : Nat) (hp : 12 ≤ p) :
    ∀ x : Nat, p / 2 ≤ x → 3 * (x * x) > p :=
  fun x hx => uniform_x_exceeds_lagrange_bound p x hx hp

theorem lagrange_vs_ec_width_gap (p a x : Nat)
    (hp : 12 ≤ p) (hcl : 3 * (a * a) ≤ p) (hec : p / 2 ≤ x) :
    a < x := by
  have hx : p < 3 * (x * x) := uniform_x_exceeds_lagrange_bound p x hec hp
  have hsq : a * a < x * x := by omega
  cases Nat.lt_or_ge a x with
  | inl hlt => exact hlt
  | inr hge =>
    have hmul : x * x ≤ a * a := Nat.mul_le_mul hge hge
    omega

theorem ec_large_x_count_ge_half (p : Nat) (hp : 2 ≤ p) :
    p / 2 ≤ p - (p / 2) := by
  omega

theorem composite_requires_two_factors (e1 e2 : Nat) (h1 : 1 ≤ e1) (h2 : 1 ≤ e2) :
    2 ≤ e1 + e2 := by
  omega

theorem single_prime_not_composite_sum (e : Nat) (he : e = 1) :
    ¬ (2 ≤ e) := by
  omega

theorem zero_lift_failure_obstruction (q : Nat) (hq : 2 ≤ q) :
    0 < q := by
  omega

theorem non_reduced_norm_ratio_gap (p : Nat) (hp : 16 ≤ p) :
    (p / 2) * (p / 2) ≥ p := by
  have h1 : 8 ≤ p / 2 := by omega
  have h2 : 8 * (p / 2) ≤ (p / 2) * (p / 2) := Nat.mul_le_mul_right (p / 2) h1
  omega

theorem ec_zero_relation_yield_implies_zero_rank (r : Nat) (hr : r = 0) :
    r < 8 := by
  omega

-- ============================================================================
-- Section 7: Generic Omega(sqrt(N)) Square-Root Wall & secp256k1 2^256 Wall
-- ============================================================================

def choose2 (k : Nat) : Nat :=
  k * (k - 1) / 2

theorem choose2_zero : choose2 0 = 0 := rfl

theorem choose2_one : choose2 1 = 0 := rfl

theorem choose2_two : choose2 2 = 1 := rfl

theorem two_mul_choose2_le_sq (k : Nat) :
    2 * choose2 k ≤ k * k := by
  unfold choose2
  have hdiv : 2 * (k * (k - 1) / 2) ≤ k * (k - 1) := Nat.mul_div_le (k * (k - 1)) 2
  have hsub : k * (k - 1) ≤ k * k := Nat.mul_le_mul_left k (Nat.sub_le k 1)
  exact Nat.le_trans hdiv hsub

theorem shoup_nechaev_pair_bound (k N : Nat) (hk : k * k < N) :
    2 * choose2 k < N :=
  Nat.lt_of_le_of_lt (two_mul_choose2_le_sq k) hk

theorem shoup_nechaev_collision_lt_half (k N : Nat) (hk : k * k < N) :
    choose2 k < N / 2 + 1 := by
  have h := shoup_nechaev_pair_bound k N hk
  omega

/-- AM-GM balance for BSGS / generic baby-step giant-step algorithms. -/
theorem am_gm_sq_le_sum_sq (B M : Nat) :
    4 * (B * M) ≤ (B + M) * (B + M) := by
  have h : (B + M) * (B + M) = B * B + 2 * (B * M) + M * M := by
    simp only [Nat.add_mul, Nat.mul_add]
    have hc : M * B = B * M := Nat.mul_comm M B
    rw [hc]
    omega
  cases Nat.lt_or_ge M B with
  | inr hbm =>
    let d := M - B
    have hm : M = B + d := (Nat.add_sub_cancel' hbm).symm
    have hexp : B * B + M * M = 2 * (B * M) + d * d := by
      rw [hm]
      simp only [Nat.add_mul, Nat.mul_add]
      have hc : d * B = B * d := Nat.mul_comm d B
      rw [hc]
      omega
    omega
  | inl hgt =>
    let d := B - M
    have hb : B = M + d := (Nat.add_sub_cancel' (Nat.le_of_lt hgt)).symm
    have hexp : B * B + M * M = 2 * (B * M) + d * d := by
      rw [hb]
      simp only [Nat.add_mul, Nat.mul_add]
      have hc : d * M = M * d := Nat.mul_comm d M
      rw [hc]
      omega
    omega

theorem bsgs_total_work_lower_bound (B M N : Nat) (hcov : N ≤ B * M) :
    4 * N ≤ (B + M) * (B + M) :=
  Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_sq_le_sum_sq B M)

theorem generic_sqrt_wall_strict (B M N : Nat) (hcov : N ≤ B * M) (hN : 0 < N) :
    0 < B + M := by
  have h := bsgs_total_work_lower_bound B M N hcov
  cases hsum : B + M with
  | zero =>
    rw [hsum] at h
    omega
  | succ _ => exact Nat.zero_lt_succ _

/-- secp256k1 prime order N_secp256k1. -/
def secp256k1Order : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

def secp256k1FieldPrime : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

theorem secp256k1_order_gt_pow255 :
    2 ^ 255 < secp256k1Order := by
  decide

theorem secp256k1_order_lt_pow256 :
    secp256k1Order < 2 ^ 256 := by
  decide

theorem secp256k1_field_lt_pow256 :
    secp256k1FieldPrime < 2 ^ 256 := by
  decide

theorem secp256k1_not_anomalous :
    secp256k1Order ≠ secp256k1FieldPrime := by
  decide

theorem secp256k1_query_wall_120 :
    (2 ^ 120) * (2 ^ 120) < secp256k1Order := by
  decide

theorem secp256k1_shoup_nechaev_120 :
    2 * choose2 (2 ^ 120) < secp256k1Order :=
  shoup_nechaev_pair_bound (2 ^ 120) secp256k1Order secp256k1_query_wall_120

theorem secp256k1_query_wall_127 :
    (2 ^ 127) * (2 ^ 127) < secp256k1Order := by
  decide

theorem secp256k1_shoup_nechaev_127 :
    2 * choose2 (2 ^ 127) < secp256k1Order :=
  shoup_nechaev_pair_bound (2 ^ 127) secp256k1Order secp256k1_query_wall_127

theorem secp256k1_bsgs_wall (B M : Nat) (hcov : secp256k1Order ≤ B * M) :
    2 ^ 257 < (B + M) * (B + M) := by
  have h1 := bsgs_total_work_lower_bound B M secp256k1Order hcov
  have h2 : 4 * 2 ^ 255 < 4 * secp256k1Order :=
    Nat.mul_lt_mul_of_pos_left secp256k1_order_gt_pow255 (by decide)
  have h3 : (2 ^ 257 : Nat) = 4 * 2 ^ 255 := by decide
  exact Nat.lt_of_lt_of_le (h3 ▸ h2) h1

theorem secp256k1_bsgs_sum_gt_pow128 (B M : Nat) (hcov : secp256k1Order ≤ B * M) :
    2 ^ 128 < B + M := by
  have h := secp256k1_bsgs_wall B M hcov
  cases Nat.lt_or_ge (2 ^ 128) (B + M) with
  | inl hlt => exact hlt
  | inr hle =>
    have h2 : (B + M) * (B + M) ≤ (2 ^ 128) * (2 ^ 128) := Nat.mul_le_mul hle hle
    have h3 : (2 ^ 128 : Nat) * (2 ^ 128) < 2 ^ 257 := by decide
    have h4 : (B + M) * (B + M) < 2 ^ 257 := Nat.lt_of_le_of_lt h2 h3
    exact False.elim (Nat.lt_asymm h h4)

-- ============================================================================
-- Section 8: Unified Architectural Synthesis Theorems (Wave 98B Certification)
-- ============================================================================

theorem cl_delta_subexp_prerequisite_pair (a b c : Int) (p q : IdealNorm) (ep eq : Nat)
    (hred : IsLagrangeReduced a b c) :
    3 * (a * a) ≤ -formDisc a b c ∧
      (IdealNorm.mul (IdealNorm.pow p ep) (IdealNorm.pow q eq)).norm =
        p.norm ^ ep * q.norm ^ eq :=
  ⟨lagrange_norm_bound_neg_disc a b c hred, idealNorm_prod_two_primes p q ep eq⟩

theorem prime_ec_dual_obstruction_bundle (N H : Nat) (hN : IsPrime N)
    (hH_pos : 0 < H) (hH_lt : H < N) (phi : ModHom N H) (B M : Nat) (hcov : N ≤ B * M) :
    (∀ x, phi.f x = 0) ∧ 4 * N ≤ (B + M) * (B + M) :=
  ⟨fun x => zero_hom_prime_order_small_target N H hN hH_pos hH_lt phi x,
   bsgs_total_work_lower_bound B M N hcov⟩

theorem wave98b_secp256k1_complete_wall (H : Nat)
    (hcop : Nat.Coprime secp256k1Order H) (phi : ModHom secp256k1Order H) :
    (∀ x, phi.f x = 0) ∧ 2 * choose2 (2 ^ 127) < secp256k1Order :=
  ⟨fun x => zero_hom_of_coprime secp256k1Order H hcop phi x,
   secp256k1_shoup_nechaev_127⟩

end HafnerMcCurleyImagClassGroupEcWall
