/-
  Wave 74C (PRIME-MONSKY-WASHNITZER-FROBENIUS-COLEMAN-LIFT-20261225)
  Zero-dependency core Lean 4 (v4.34.1) formalization of:
    1. 2x2 Matrix Algebra, Cayley-Hamilton Theorem (M^2 - Tr(M)*M + det(M)*I = 0),
       and Monsky-Washnitzer Frobenius Characteristic Equation (alpha^2 - t*alpha + p = 0).
    2. Constructive Extended Euclidean Algorithm & Bezout Identity.
    3. Exact Coleman-Integral Torsion-Annihilation Theorem:
       For any additive homomorphism L : G -> Z/p^k Z and any N-torsion element tau(P)
       with gcd(N, p) = 1, L(tau(P)) == 0 mod p^k.
    4. Exact Lift-Perturbation-Only Decomposition Theorem:
       L(tau(P) + e_P) == L(e_P) mod p^k, invariant under replacing P with any Q in E(F_p).
    5. Unique Teichmuller Splitting Theorem:
       E(Z/p^k Z) ~= E(F_p) x E_1(Z/p^k Z) via Bezout u*N + v*p^k = 1 when gcd(N, p) = 1.
    6. Ordinary-vs-Anomalous Cohomological Dichotomy:
       Anomalous (N = p, non-split exact sequence -> Smart/Coleman O(1) break)
       vs Ordinary (gcd(N, p) = 1, split exact sequence -> zero Coleman signal).

  Constraints: zero external imports, 0 sorry, 0 custom axioms, 0 native_decide.
-/

namespace MonskyWashnitzerColemanLift

-- ============================================================================
-- Section 1: Modular Congruence & 2x2 Matrix / Cayley-Hamilton Algebra
-- ============================================================================

structure Mat2 where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving DecidableEq, Repr

structure Vec2 where
  x : Int
  y : Int
  deriving DecidableEq, Repr

def Mat2.zero : Mat2 := ⟨0, 0, 0, 0⟩
def Mat2.id : Mat2 := ⟨1, 0, 0, 1⟩

def Mat2.add (M N : Mat2) : Mat2 :=
  ⟨M.a + N.a, M.b + N.b, M.c + N.c, M.d + N.d⟩

def Mat2.sub (M N : Mat2) : Mat2 :=
  ⟨M.a - N.a, M.b - N.b, M.c - N.c, M.d - N.d⟩

def Mat2.smul (s : Int) (M : Mat2) : Mat2 :=
  ⟨s * M.a, s * M.b, s * M.c, s * M.d⟩

def Mat2.mul (M N : Mat2) : Mat2 :=
  ⟨M.a * N.a + M.b * N.c, M.a * N.b + M.b * N.d,
   M.c * N.a + M.d * N.c, M.c * N.b + M.d * N.d⟩

def Mat2.tr (M : Mat2) : Int := M.a + M.d

def Mat2.det (M : Mat2) : Int := M.a * M.d - M.b * M.c

def Mat2.mulVec (M : Mat2) (v : Vec2) : Vec2 :=
  ⟨M.a * v.x + M.b * v.y, M.c * v.x + M.d * v.y⟩

def Vec2.smul (s : Int) (v : Vec2) : Vec2 :=
  ⟨s * v.x, s * v.y⟩

def IntCong (m a b : Int) : Prop := m ∣ (a - b)

def Mat2.Cong (m : Int) (M N : Mat2) : Prop :=
  IntCong m M.a N.a ∧ IntCong m M.b N.b ∧ IntCong m M.c N.c ∧ IntCong m M.d N.d

def Vec2.Cong (m : Int) (u v : Vec2) : Prop :=
  IntCong m u.x v.x ∧ IntCong m u.y v.y

theorem intCong_refl (m a : Int) : IntCong m a a := by
  unfold IntCong
  rw [Int.sub_self]
  exact Int.dvd_zero m

theorem intCong_symm {m a b : Int} (h : IntCong m a b) : IntCong m b a := by
  rcases h with ⟨k, hk⟩
  refine ⟨-k, ?_⟩
  rw [Int.mul_neg]
  omega

theorem intCong_trans {m a b c : Int} (h1 : IntCong m a b) (h2 : IntCong m b c) :
    IntCong m a c := by
  rcases h1 with ⟨k1, hk1⟩
  rcases h2 with ⟨k2, hk2⟩
  refine ⟨k1 + k2, ?_⟩
  rw [Int.mul_add]
  omega

theorem intCong_add {m a b c d : Int} (h1 : IntCong m a b) (h2 : IntCong m c d) :
    IntCong m (a + c) (b + d) := by
  rcases h1 with ⟨k1, hk1⟩
  rcases h2 with ⟨k2, hk2⟩
  refine ⟨k1 + k2, ?_⟩
  rw [Int.mul_add]
  omega

theorem intCong_sub {m a b c d : Int} (h1 : IntCong m a b) (h2 : IntCong m c d) :
    IntCong m (a - c) (b - d) := by
  rcases h1 with ⟨k1, hk1⟩
  rcases h2 with ⟨k2, hk2⟩
  refine ⟨k1 - k2, ?_⟩
  rw [Int.mul_sub]
  omega

theorem intCong_mul_left (m c : Int) {a b : Int} (h : IntCong m a b) :
    IntCong m (c * a) (c * b) := by
  rcases h with ⟨k, hk⟩
  refine ⟨c * k, ?_⟩
  calc
    c * a - c * b = c * (a - b) := (Int.mul_sub c a b).symm
    _ = c * (m * k) := by rw [hk]
    _ = m * (c * k) := by rw [← Int.mul_assoc, Int.mul_comm c m, Int.mul_assoc]

theorem intCong_mul_right (m c : Int) {a b : Int} (h : IntCong m a b) :
    IntCong m (a * c) (b * c) := by
  rw [Int.mul_comm a c, Int.mul_comm b c]
  exact intCong_mul_left m c h

theorem intCong_mul {m a b c d : Int} (h1 : IntCong m a b) (h2 : IntCong m c d) :
    IntCong m (a * c) (b * d) :=
  intCong_trans (intCong_mul_right m c h1) (intCong_mul_left m b h2)

theorem mat2_mul_id_left (M : Mat2) : Mat2.mul Mat2.id M = M := by
  cases M
  simp [Mat2.mul, Mat2.id]

theorem mat2_mul_id_right (M : Mat2) : Mat2.mul M Mat2.id = M := by
  cases M
  simp [Mat2.mul, Mat2.id]

theorem mat2_mul_assoc (A B C : Mat2) :
    Mat2.mul (Mat2.mul A B) C = Mat2.mul A (Mat2.mul B C) := by
  cases A; cases B; cases C
  simp only [Mat2.mul, Mat2.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    simp only [Int.add_mul, Int.mul_add, Int.mul_assoc] <;> omega

theorem mat2_tr_id : Mat2.tr Mat2.id = 2 := rfl
theorem mat2_det_id : Mat2.det Mat2.id = 1 := rfl

theorem mat2_tr_add (A B : Mat2) :
    Mat2.tr (Mat2.add A B) = Mat2.tr A + Mat2.tr B := by
  cases A; cases B
  simp only [Mat2.tr, Mat2.add]
  omega

theorem mat2_tr_mul_comm (A B : Mat2) :
    Mat2.tr (Mat2.mul A B) = Mat2.tr (Mat2.mul B A) := by
  cases A with | mk a1 b1 c1 d1 =>
  cases B with | mk a2 b2 c2 d2 =>
  simp only [Mat2.tr, Mat2.mul]
  have h1 : a1 * a2 = a2 * a1 := Int.mul_comm a1 a2
  have h2 : b1 * c2 = c2 * b1 := Int.mul_comm b1 c2
  have h3 : c1 * b2 = b2 * c1 := Int.mul_comm c1 b2
  have h4 : d1 * d2 = d2 * d1 := Int.mul_comm d1 d2
  omega

private theorem mul4_perm_1324 (w x y z : Int) :
    w * x * y * z = w * y * x * z := by
  calc w * x * y * z = (w * (x * y)) * z := by rw [Int.mul_assoc w x y]
    _ = (w * (y * x)) * z := by rw [Int.mul_comm x y]
    _ = w * y * x * z := by rw [← Int.mul_assoc w y x]

private theorem mul4_perm_1432 (w x y z : Int) :
    w * x * y * z = w * z * y * x := by
  calc w * x * y * z = w * x * (y * z) := Int.mul_assoc (w * x) y z
    _ = w * x * (z * y) := by rw [Int.mul_comm y z]
    _ = w * x * z * y := (Int.mul_assoc (w * x) z y).symm
    _ = w * z * x * y := mul4_perm_1324 w x z y
    _ = w * z * (x * y) := Int.mul_assoc (w * z) x y
    _ = w * z * (y * x) := by rw [Int.mul_comm x y]
    _ = w * z * y * x := (Int.mul_assoc (w * z) y x).symm

theorem mat2_det_mul (A B : Mat2) :
    Mat2.det (Mat2.mul A B) = Mat2.det A * Mat2.det B := by
  cases A with | mk a1 b1 c1 d1 =>
  cases B with | mk a2 b2 c2 d2 =>
  simp only [Mat2.det, Mat2.mul]
  have h1 : (a1 * a2 + b1 * c2) * (c1 * b2 + d1 * d2) =
      a1 * a2 * c1 * b2 + a1 * a2 * d1 * d2 + b1 * c2 * c1 * b2 + b1 * c2 * d1 * d2 := by
    simp only [Int.add_mul, Int.mul_add, ← Int.mul_assoc]; omega
  have h2 : (a1 * b2 + b1 * d2) * (c1 * a2 + d1 * c2) =
      a1 * b2 * c1 * a2 + a1 * b2 * d1 * c2 + b1 * d2 * c1 * a2 + b1 * d2 * d1 * c2 := by
    simp only [Int.add_mul, Int.mul_add, ← Int.mul_assoc]; omega
  have h3 : (a1 * d1 - b1 * c1) * (a2 * d2 - b2 * c2) =
      a1 * d1 * a2 * d2 - a1 * d1 * b2 * c2 - b1 * c1 * a2 * d2 + b1 * c1 * b2 * c2 := by
    simp only [Int.sub_mul, Int.mul_sub, ← Int.mul_assoc]; omega
  have e1 : a1 * a2 * c1 * b2 = a1 * b2 * c1 * a2 := mul4_perm_1432 a1 a2 c1 b2
  have e2 : b1 * c2 * d1 * d2 = b1 * d2 * d1 * c2 := mul4_perm_1432 b1 c2 d1 d2
  have e3 : a1 * a2 * d1 * d2 = a1 * d1 * a2 * d2 := mul4_perm_1324 a1 a2 d1 d2
  have e4 : b1 * c2 * c1 * b2 = b1 * c1 * b2 * c2 := by
    calc b1 * c2 * c1 * b2 = b1 * c1 * c2 * b2 := mul4_perm_1324 b1 c2 c1 b2
      _ = b1 * c1 * (c2 * b2) := Int.mul_assoc (b1 * c1) c2 b2
      _ = b1 * c1 * (b2 * c2) := by rw [Int.mul_comm c2 b2]
      _ = b1 * c1 * b2 * c2 := (Int.mul_assoc (b1 * c1) b2 c2).symm
  have e5 : a1 * b2 * d1 * c2 = a1 * d1 * b2 * c2 := mul4_perm_1324 a1 b2 d1 c2
  have e6 : b1 * d2 * c1 * a2 = b1 * c1 * a2 * d2 := by
    calc b1 * d2 * c1 * a2 = b1 * c1 * d2 * a2 := mul4_perm_1324 b1 d2 c1 a2
      _ = b1 * c1 * (d2 * a2) := Int.mul_assoc (b1 * c1) d2 a2
      _ = b1 * c1 * (a2 * d2) := by rw [Int.mul_comm d2 a2]
      _ = b1 * c1 * a2 * d2 := (Int.mul_assoc (b1 * c1) a2 d2).symm
  omega

/-- Exact 2x2 Cayley-Hamilton Theorem over Int: M^2 - Tr(M)*M + det(M)*I = 0. -/
theorem mat2_cayley_hamilton (M : Mat2) :
    Mat2.add (Mat2.sub (Mat2.mul M M) (Mat2.smul (Mat2.tr M) M))
             (Mat2.smul (Mat2.det M) Mat2.id) = Mat2.zero := by
  cases M with | mk a b c d =>
  simp only [Mat2.add, Mat2.sub, Mat2.mul, Mat2.smul, Mat2.tr, Mat2.det, Mat2.id, Mat2.zero,
    Mat2.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩
  · have h1 : (a + d) * a = a * a + d * a := Int.add_mul a d a
    have h2 : d * a = a * d := Int.mul_comm d a
    have h3 : (a * d - b * c) * 1 = a * d - b * c := Int.mul_one _
    omega
  · have h1 : (a + d) * b = a * b + d * b := Int.add_mul a d b
    have h2 : b * d = d * b := Int.mul_comm b d
    have h3 : (a * d - b * c) * 0 = 0 := Int.mul_zero _
    omega
  · have h1 : (a + d) * c = a * c + d * c := Int.add_mul a d c
    have h2 : c * a = a * c := Int.mul_comm c a
    have h3 : (a * d - b * c) * 0 = 0 := Int.mul_zero _
    omega
  · have h1 : (a + d) * d = a * d + d * d := Int.add_mul a d d
    have h2 : c * b = b * c := Int.mul_comm c b
    have h3 : (a * d - b * c) * 1 = a * d - b * c := Int.mul_one _
    omega

/-- Modular Cayley-Hamilton Theorem for Kedlaya's Monsky-Washnitzer Frobenius matrix:
    if Tr(M) == t (mod m) and det(M) == p (mod m), then M^2 - t*M + p*I == 0 (mod m). -/
theorem frobenius_matrix_char_poly_mod (M : Mat2) (t p m : Int)
    (ht : IntCong m (Mat2.tr M) t) (hd : IntCong m (Mat2.det M) p) :
    Mat2.Cong m
      (Mat2.add (Mat2.sub (Mat2.mul M M) (Mat2.smul t M)) (Mat2.smul p Mat2.id))
      Mat2.zero := by
  have hch := mat2_cayley_hamilton M
  cases M with | mk a b c d =>
  simp only [Mat2.add, Mat2.sub, Mat2.mul, Mat2.smul, Mat2.tr, Mat2.det, Mat2.id, Mat2.zero,
    Mat2.mk.injEq] at hch
  rcases hch with ⟨ha, hb, hc, hd0⟩
  simp only [Mat2.Cong, Mat2.add, Mat2.sub, Mat2.mul, Mat2.smul, Mat2.id, Mat2.zero]
  refine ⟨?_, ?_, ?_, ?_⟩
  · have hta : IntCong m (t * a) ((a + d) * a) :=
      intCong_symm (intCong_mul_right m a ht)
    have hdp : IntCong m p (a * d - b * c) := intCong_symm hd
    rcases intCong_sub hdp hta with ⟨k, hk⟩
    refine ⟨k, ?_⟩
    have : p * 1 = p := Int.mul_one p
    have : (a * d - b * c) * 1 = a * d - b * c := Int.mul_one _
    omega
  · have htb : IntCong m (t * b) ((a + d) * b) :=
      intCong_symm (intCong_mul_right m b ht)
    rcases htb with ⟨k, hk⟩
    refine ⟨-k, ?_⟩
    rw [Int.mul_neg]
    have : p * 0 = 0 := Int.mul_zero p
    have : (a * d - b * c) * 0 = 0 := Int.mul_zero _
    omega
  · have htc : IntCong m (t * c) ((a + d) * c) :=
      intCong_symm (intCong_mul_right m c ht)
    rcases htc with ⟨k, hk⟩
    refine ⟨-k, ?_⟩
    rw [Int.mul_neg]
    have : p * 0 = 0 := Int.mul_zero p
    have : (a * d - b * c) * 0 = 0 := Int.mul_zero _
    omega
  · have htd : IntCong m (t * d) ((a + d) * d) :=
      intCong_symm (intCong_mul_right m d ht)
    have hdp : IntCong m p (a * d - b * c) := intCong_symm hd
    rcases intCong_sub hdp htd with ⟨k, hk⟩
    refine ⟨k, ?_⟩
    have : p * 1 = p := Int.mul_one p
    have : (a * d - b * c) * 1 = a * d - b * c := Int.mul_one _
    omega

theorem mat2_mulVec_assoc (M N : Mat2) (v : Vec2) :
    Mat2.mulVec (Mat2.mul M N) v = Mat2.mulVec M (Mat2.mulVec N v) := by
  cases M; cases N; cases v
  simp only [Mat2.mulVec, Mat2.mul, Vec2.mk.injEq]
  refine ⟨?_, ?_⟩ <;> simp only [Int.add_mul, Int.mul_add, Int.mul_assoc] <;> omega

theorem mat2_mulVec_smul (M : Mat2) (s : Int) (v : Vec2) :
    Mat2.mulVec M (Vec2.smul s v) = Vec2.smul s (Mat2.mulVec M v) := by
  cases M with | mk a b c d =>
  cases v with | mk x y =>
  simp only [Mat2.mulVec, Vec2.smul, Vec2.mk.injEq]
  refine ⟨?_, ?_⟩
  · rw [Int.mul_add]
    have h1 : a * (s * x) = s * (a * x) := by
      rw [← Int.mul_assoc, Int.mul_comm a s, Int.mul_assoc]
    have h2 : b * (s * y) = s * (b * y) := by
      rw [← Int.mul_assoc, Int.mul_comm b s, Int.mul_assoc]
    rw [h1, h2]
  · rw [Int.mul_add]
    have h1 : c * (s * x) = s * (c * x) := by
      rw [← Int.mul_assoc, Int.mul_comm c s, Int.mul_assoc]
    have h2 : d * (s * y) = s * (d * y) := by
      rw [← Int.mul_assoc, Int.mul_comm d s, Int.mul_assoc]
    rw [h1, h2]

/-- Exact Frobenius eigenvector characteristic equation:
    if M * v = alpha * v, then (alpha^2 - Tr(M)*alpha + det(M)) * v = 0. -/
theorem frobenius_eigenvector_char_eq (M : Mat2) (alpha : Int) (v : Vec2)
    (heig : Mat2.mulVec M v = Vec2.smul alpha v) :
    Vec2.smul (alpha * alpha - Mat2.tr M * alpha + Mat2.det M) v = ⟨0, 0⟩ := by
  have hch := mat2_cayley_hamilton M
  have h2 : Mat2.mulVec (Mat2.mul M M) v = Vec2.smul (alpha * alpha) v := by
    rw [mat2_mulVec_assoc, heig, mat2_mulVec_smul, heig]
    cases v
    simp [Vec2.smul, Int.mul_assoc]
  cases M with | mk a b c d =>
  cases v with | mk x y =>
  simp only [Mat2.add, Mat2.sub, Mat2.mul, Mat2.smul, Mat2.tr, Mat2.det, Mat2.id, Mat2.zero,
    Mat2.mk.injEq] at hch
  simp only [Mat2.mulVec, Vec2.smul, Vec2.mk.injEq] at heig
  simp only [Mat2.mulVec, Mat2.mul, Vec2.smul, Vec2.mk.injEq] at h2
  simp only [Mat2.tr, Mat2.det, Vec2.smul, Vec2.mk.injEq]
  rcases hch with ⟨ha, hb, hc, hd0⟩
  rcases heig with ⟨hx, hy⟩
  rcases h2 with ⟨hx2, hy2⟩
  refine ⟨?_, ?_⟩
  · have hstep : (a * a + b * c) * x + (a * b + b * d) * y - (a + d) * (a * x + b * y) +
        (a * d - b * c) * x = 0 := by
      have hz : (a * a + b * c - (a + d) * a + (a * d - b * c) * 1) * x +
             (a * b + b * d - (a + d) * b + (a * d - b * c) * 0) * y = 0 := by
        rw [ha, hb]; simp
      simp only [Int.mul_one, Int.mul_zero, Int.add_zero, Int.sub_mul, Int.add_mul,
        Int.mul_add, Int.mul_assoc] at hz ⊢
      omega
    rw [hx2, hx] at hstep
    have hexp : (alpha * alpha - (a + d) * alpha + (a * d - b * c)) * x =
        alpha * alpha * x - (a + d) * (alpha * x) + (a * d - b * c) * x := by
      rw [Int.add_mul, Int.sub_mul, Int.mul_assoc (a + d) alpha x]
    rw [hexp]
    exact hstep
  · have hstep : (c * a + d * c) * x + (c * b + d * d) * y - (a + d) * (c * x + d * y) +
        (a * d - b * c) * y = 0 := by
      have hz : (c * a + d * c - (a + d) * c + (a * d - b * c) * 0) * x +
             (c * b + d * d - (a + d) * d + (a * d - b * c) * 1) * y = 0 := by
        rw [hc, hd0]; simp
      simp only [Int.mul_one, Int.mul_zero, Int.add_zero, Int.sub_mul, Int.add_mul,
        Int.mul_add, Int.mul_assoc] at hz ⊢
      omega
    rw [hy2, hy] at hstep
    have hexp : (alpha * alpha - (a + d) * alpha + (a * d - b * c)) * y =
        alpha * alpha * y - (a + d) * (alpha * y) + (a * d - b * c) * y := by
      rw [Int.add_mul, Int.sub_mul, Int.mul_assoc (a + d) alpha y]
    rw [hexp]
    exact hstep

theorem frobenius_vieta_sum (t alpha : Int) : alpha + (t - alpha) = t := by omega

theorem frobenius_vieta_prod_mod (t p alpha m : Int)
    (hroot : IntCong m (alpha * alpha - t * alpha + p) 0) :
    IntCong m (alpha * (t - alpha)) p := by
  rcases hroot with ⟨k, hk⟩
  refine ⟨-k, ?_⟩
  rw [Int.mul_neg]
  have h1 : alpha * (t - alpha) = alpha * t - alpha * alpha := Int.mul_sub alpha t alpha
  have h2 : alpha * t = t * alpha := Int.mul_comm alpha t
  omega

theorem unit_root_factor_mod_p (t p alpha : Int)
    (hroot : IntCong p (alpha * alpha - t * alpha + p) 0) :
    IntCong p (alpha * (alpha - t)) 0 := by
  rcases hroot with ⟨k, hk⟩
  refine ⟨k - 1, ?_⟩
  have h1 : alpha * (alpha - t) = alpha * alpha - alpha * t := Int.mul_sub alpha alpha t
  have h2 : alpha * t = t * alpha := Int.mul_comm alpha t
  have h3 : p * (k - 1) = p * k - p := by rw [Int.mul_sub, Int.mul_one]
  omega

theorem dual_root_zero_mod_p (t p alpha : Int) (h : IntCong p alpha t) :
    IntCong p (t - alpha) 0 := by
  rcases h with ⟨k, hk⟩
  refine ⟨-k, ?_⟩
  rw [Int.mul_neg]
  omega

theorem unit_root_deriv_mod_p (t p alpha : Int) (h : IntCong p alpha t) :
    IntCong p (2 * alpha - t) t := by
  rcases h with ⟨k, hk⟩
  refine ⟨2 * k, ?_⟩
  have : p * (2 * k) = 2 * (p * k) := by
    rw [← Int.mul_assoc, Int.mul_comm p 2, Int.mul_assoc]
  omega

/-- Exact Hensel Newton quadratic precision doubling identity for F(x) = x^2 - t*x + p:
    if F(alpha) == 0 (mod m) and (2*alpha - t) * inv == 1 (mod m),
    then alpha' = alpha - F(alpha) * inv satisfies F(alpha') == 0 (mod m^2). -/
theorem unit_root_hensel_doubling (t p alpha m inv : Int)
    (hroot : IntCong m (alpha * alpha - t * alpha + p) 0)
    (hinv : IntCong m ((2 * alpha - t) * inv) 1) :
    let f_a := alpha * alpha - t * alpha + p
    let alpha' := alpha - f_a * inv
    IntCong (m * m) (alpha' * alpha' - t * alpha' + p) 0 := by
  rcases hroot with ⟨r, hr⟩
  rcases hinv with ⟨s, hs⟩
  dsimp only
  have hfa : alpha * alpha - t * alpha + p = m * r := by omega
  have h1 : (2 * alpha - t) * inv - 1 = m * s := hs
  have hexp :
      (alpha - (alpha * alpha - t * alpha + p) * inv) *
      (alpha - (alpha * alpha - t * alpha + p) * inv) -
      t * (alpha - (alpha * alpha - t * alpha + p) * inv) + p =
      (alpha * alpha - t * alpha + p) * (1 - (2 * alpha - t) * inv) +
      ((alpha * alpha - t * alpha + p) * inv) * ((alpha * alpha - t * alpha + p) * inv) := by
    have hsq : ∀ u v : Int, (u - v) * (u - v) = u * u - 2 * u * v + v * v := by
      intro u v
      simp only [Int.sub_mul, Int.mul_sub]
      have hcomm : v * u = u * v := Int.mul_comm v u
      have h2 : 2 * u * v = u * v + u * v := by
        rw [Int.mul_assoc 2 u v]
        omega
      omega
    have e1 := hsq alpha ((alpha * alpha - t * alpha + p) * inv)
    have e2 : t * (alpha - (alpha * alpha - t * alpha + p) * inv) =
        t * alpha - t * ((alpha * alpha - t * alpha + p) * inv) := Int.mul_sub _ _ _
    have e3 : (alpha * alpha - t * alpha + p) * (1 - (2 * alpha - t) * inv) =
        (alpha * alpha - t * alpha + p) - (2 * alpha - t) * ((alpha * alpha - t * alpha + p) * inv) := by
      rw [Int.mul_sub, Int.mul_one]
      congr 1
      calc (alpha * alpha - t * alpha + p) * ((2 * alpha - t) * inv)
          = ((alpha * alpha - t * alpha + p) * (2 * alpha - t)) * inv := (Int.mul_assoc _ _ _).symm
        _ = ((2 * alpha - t) * (alpha * alpha - t * alpha + p)) * inv := by
            rw [Int.mul_comm (alpha * alpha - t * alpha + p) (2 * alpha - t)]
        _ = (2 * alpha - t) * ((alpha * alpha - t * alpha + p) * inv) := Int.mul_assoc _ _ _
    have e4 : (2 * alpha - t) * ((alpha * alpha - t * alpha + p) * inv) =
        2 * alpha * ((alpha * alpha - t * alpha + p) * inv) -
        t * ((alpha * alpha - t * alpha + p) * inv) := Int.sub_mul _ _ _
    omega
  rw [hexp, hfa]
  refine ⟨-r * s + r * r * (inv * inv), ?_⟩
  have hsub : 1 - (2 * alpha - t) * inv = -(m * s) := by omega
  rw [hsub]
  have t1 : m * r * -(m * s) = m * m * (-r * s) := by
    calc m * r * -(m * s) = -(m * r * (m * s)) := Int.mul_neg _ _
      _ = -(m * r * m * s) := by rw [Int.mul_assoc (m * r) m s]
      _ = -(m * m * r * s) := by rw [mul4_perm_1324 m r m s]
      _ = -(m * m * (r * s)) := by rw [Int.mul_assoc (m * m) r s]
      _ = m * m * -(r * s) := (Int.mul_neg (m * m) (r * s)).symm
      _ = m * m * (-r * s) := by rw [Int.neg_mul]
  have t2 : m * r * inv * (m * r * inv) = m * m * (r * r * (inv * inv)) := by
    calc m * r * inv * (m * r * inv)
        = (m * (r * inv)) * (m * (r * inv)) := by rw [Int.mul_assoc m r inv]
      _ = m * (r * inv) * m * (r * inv) := (Int.mul_assoc _ m (r * inv)).symm
      _ = m * m * (r * inv) * (r * inv) := mul4_perm_1324 m (r * inv) m (r * inv)
      _ = m * m * ((r * inv) * (r * inv)) := Int.mul_assoc (m * m) (r * inv) (r * inv)
      _ = m * m * (r * inv * r * inv) := by rw [← Int.mul_assoc (r * inv) r inv]
      _ = m * m * (r * r * inv * inv) := by rw [mul4_perm_1324 r inv r inv]
      _ = m * m * (r * r * (inv * inv)) := by rw [Int.mul_assoc (r * r) inv inv]
  rw [t1, t2, Int.sub_zero, ← Int.mul_add]

theorem order_trace_rel (p t : Int) : (p + 1 - t) - (1 - t) = p := by omega

theorem order_coprime_iff_not_anomalous_mod_p (p t : Int) :
    IntCong p (p + 1 - t) (1 - t) := by
  refine ⟨1, ?_⟩
  omega

-- ============================================================================
-- Section 2: Constructive Extended Euclidean Algorithm & Bezout Identity
-- ============================================================================

def extGcd : Nat → Nat → Int × Int
  | _, 0 => (1, 0)
  | a, b + 1 =>
    let q : Int := ((a / (b + 1) : Nat) : Int)
    let (u, v) := extGcd (b + 1) (a % (b + 1))
    (v, u - q * v)
termination_by _ b => b
decreasing_by
  exact Nat.mod_lt a (Nat.succ_pos b)

theorem extGcd_spec (a b : Nat) :
    (extGcd a b).1 * (a : Int) + (extGcd a b).2 * (b : Int) = (Nat.gcd a b : Int) := by
  match b with
  | 0 =>
    simp [extGcd]
  | b' + 1 =>
    have ih := extGcd_spec (b' + 1) (a % (b' + 1))
    rw [extGcd]
    cases hp : extGcd (b' + 1) (a % (b' + 1)) with
    | mk u v =>
    rw [hp] at ih
    dsimp only at ih ⊢
    have hdiv : (a : Int) = ((a / (b' + 1) : Nat) : Int) * ((b' + 1 : Nat) : Int) +
        ((a % (b' + 1) : Nat) : Int) := by
      have hnat := (Nat.div_add_mod a (b' + 1)).symm
      have hcast : (a : Int) = (((b' + 1) * (a / (b' + 1)) + a % (b' + 1) : Nat) : Int) :=
        congrArg Int.ofNat hnat
      rw [Int.natCast_add, Int.natCast_mul, Int.mul_comm ((b' + 1 : Nat) : Int)] at hcast
      exact hcast
    have hgcd : Nat.gcd a (b' + 1) = Nat.gcd (b' + 1) (a % (b' + 1)) := by
      rw [Nat.gcd_comm a (b' + 1), Nat.gcd_rec, Nat.gcd_comm]
    rw [hgcd, ← ih]
    have h1 : (u - ((a / (b' + 1) : Nat) : Int) * v) * ((b' + 1 : Nat) : Int) =
        u * ((b' + 1 : Nat) : Int) -
        v * (((a / (b' + 1) : Nat) : Int) * ((b' + 1 : Nat) : Int)) := by
      rw [Int.sub_mul]
      congr 1
      calc ((a / (b' + 1) : Nat) : Int) * v * ((b' + 1 : Nat) : Int)
          = (v * ((a / (b' + 1) : Nat) : Int)) * ((b' + 1 : Nat) : Int) := by
              rw [Int.mul_comm ((a / (b' + 1) : Nat) : Int) v]
        _ = v * (((a / (b' + 1) : Nat) : Int) * ((b' + 1 : Nat) : Int)) := Int.mul_assoc _ _ _
    have h2 : v * (a : Int) =
        v * (((a / (b' + 1) : Nat) : Int) * ((b' + 1 : Nat) : Int)) +
        v * ((a % (b' + 1) : Nat) : Int) := by
      rw [← Int.mul_add, ← hdiv]
    omega
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.succ_pos b')

theorem coprime_pow_right {N p : Nat} (h : Nat.Coprime N p) (k : Nat) :
    Nat.Coprime N (p ^ k) :=
  Nat.Coprime.pow_right k h

theorem coprime_nat_bezout {a b : Nat} (h : Nat.Coprime a b) :
    ∃ u v : Int, u * (a : Int) + v * (b : Int) = 1 := by
  refine ⟨(extGcd a b).1, (extGcd a b).2, ?_⟩
  have hspec := extGcd_spec a b
  rw [h.gcd_eq_one] at hspec
  exact hspec

theorem coprime_int_dvd_cancel {N m : Nat} {x : Int}
    (hcop : Nat.Coprime N m) (hdvd : (m : Int) ∣ ((N : Int) * x)) :
    (m : Int) ∣ x := by
  rcases coprime_nat_bezout hcop with ⟨u, v, huv⟩
  rcases hdvd with ⟨q, hq⟩
  refine ⟨u * q + v * x, ?_⟩
  calc
    x = 1 * x := (Int.one_mul x).symm
    _ = (u * (N : Int) + v * (m : Int)) * x := by rw [huv]
    _ = u * ((N : Int) * x) + v * ((m : Int) * x) := by
          rw [Int.add_mul, Int.mul_assoc, Int.mul_assoc]
    _ = u * ((m : Int) * q) + v * ((m : Int) * x) := by rw [hq]
    _ = (m : Int) * (u * q) + (m : Int) * (v * x) := by
          congr 1
          · rw [← Int.mul_assoc, Int.mul_comm u (m : Int), Int.mul_assoc]
          · rw [← Int.mul_assoc, Int.mul_comm v (m : Int), Int.mul_assoc]
    _ = (m : Int) * (u * q + v * x) := (Int.mul_add _ _ _).symm

-- ============================================================================
-- Section 3: Abstract Abelian Group & Scalar Multiplication Laws
-- ============================================================================

structure AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  zero_add : ∀ x, add zero x = x
  add_neg : ∀ x, add x (neg x) = zero

namespace AbGroup

variable {G : Type} (A : AbGroup G)

theorem add_zero (x : G) : A.add x A.zero = x := by
  rw [A.add_comm, A.zero_add]

theorem neg_add (x : G) : A.add (A.neg x) x = A.zero := by
  rw [A.add_comm, A.add_neg]

def sub (x y : G) : G := A.add x (A.neg y)

def nsmul : Nat → G → G
  | 0, _ => A.zero
  | n + 1, x => A.add (nsmul n x) x

def zsmul : Int → G → G
  | Int.ofNat n, x => A.nsmul n x
  | Int.negSucc n, x => A.neg (A.nsmul (n + 1) x)

theorem nsmul_zero_left (x : G) : A.nsmul 0 x = A.zero := rfl

theorem nsmul_one_left (x : G) : A.nsmul 1 x = x := by
  simp [nsmul, A.zero_add]

theorem nsmul_zero_right (n : Nat) : A.nsmul n A.zero = A.zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp [nsmul, ih, A.zero_add]

theorem nsmul_add_left (m n : Nat) (x : G) :
    A.nsmul (m + n) x = A.add (A.nsmul m x) (A.nsmul n x) := by
  induction n with
  | zero => simp [nsmul, A.add_zero]
  | succ k ih =>
    rw [Nat.add_succ, nsmul, ih, nsmul, A.add_assoc]

theorem nsmul_add_right (n : Nat) (x y : G) :
    A.nsmul n (A.add x y) = A.add (A.nsmul n x) (A.nsmul n y) := by
  induction n with
  | zero => simp [nsmul, A.zero_add]
  | succ k ih =>
    simp only [nsmul, ih]
    calc
      A.add (A.add (A.nsmul k x) (A.nsmul k y)) (A.add x y)
          = A.add (A.nsmul k x) (A.add (A.nsmul k y) (A.add x y)) := A.add_assoc _ _ _
      _ = A.add (A.nsmul k x) (A.add (A.add (A.nsmul k y) x) y) := by rw [A.add_assoc]
      _ = A.add (A.nsmul k x) (A.add (A.add x (A.nsmul k y)) y) := by rw [A.add_comm (A.nsmul k y) x]
      _ = A.add (A.nsmul k x) (A.add x (A.add (A.nsmul k y) y)) := by rw [A.add_assoc]
      _ = A.add (A.add (A.nsmul k x) x) (A.add (A.nsmul k y) y) := by rw [← A.add_assoc]

theorem nsmul_mul (m n : Nat) (x : G) :
    A.nsmul (m * n) x = A.nsmul m (A.nsmul n x) := by
  induction m with
  | zero => simp [nsmul]
  | succ k ih =>
    rw [Nat.succ_mul, A.nsmul_add_left, ih, nsmul]

theorem neg_eq_of_add_eq_zero {x y : G} (h : A.add x y = A.zero) : y = A.neg x := by
  calc
    y = A.add A.zero y := (A.zero_add y).symm
    _ = A.add (A.add (A.neg x) x) y := by rw [A.neg_add]
    _ = A.add (A.neg x) (A.add x y) := A.add_assoc _ _ _
    _ = A.add (A.neg x) A.zero := by rw [h]
    _ = A.neg x := A.add_zero _

theorem neg_zero : A.neg A.zero = A.zero := by
  symm
  exact A.neg_eq_of_add_eq_zero (A.zero_add A.zero)

theorem neg_neg (x : G) : A.neg (A.neg x) = x := by
  symm
  exact A.neg_eq_of_add_eq_zero (A.neg_add x)

theorem neg_add_distrib (x y : G) : A.neg (A.add x y) = A.add (A.neg x) (A.neg y) := by
  symm
  apply A.neg_eq_of_add_eq_zero
  calc
    A.add (A.add x y) (A.add (A.neg x) (A.neg y))
        = A.add x (A.add y (A.add (A.neg x) (A.neg y))) := A.add_assoc _ _ _
    _ = A.add x (A.add (A.add y (A.neg x)) (A.neg y)) := by rw [A.add_assoc]
    _ = A.add x (A.add (A.add (A.neg x) y) (A.neg y)) := by rw [A.add_comm y (A.neg x)]
    _ = A.add x (A.add (A.neg x) (A.add y (A.neg y))) := by rw [A.add_assoc]
    _ = A.add x (A.add (A.neg x) A.zero) := by rw [A.add_neg]
    _ = A.add x (A.neg x) := by rw [A.add_zero]
    _ = A.zero := A.add_neg x

theorem nsmul_neg (n : Nat) (x : G) : A.nsmul n (A.neg x) = A.neg (A.nsmul n x) := by
  apply A.neg_eq_of_add_eq_zero
  rw [← A.nsmul_add_right, A.add_neg, A.nsmul_zero_right]

theorem zsmul_zero_left (x : G) : A.zsmul 0 x = A.zero := rfl

theorem zsmul_one_left (x : G) : A.zsmul 1 x = x := A.nsmul_one_left x

theorem zsmul_zero_right (k : Int) : A.zsmul k A.zero = A.zero := by
  cases k with
  | ofNat n => exact A.nsmul_zero_right n
  | negSucc n => simp [zsmul, A.nsmul_zero_right, A.neg_zero]

theorem zsmul_neg_left (k : Int) (x : G) : A.zsmul (-k) x = A.neg (A.zsmul k x) := by
  cases k with
  | ofNat n =>
    cases n with
    | zero =>
      change A.zsmul 0 x = A.neg (A.zsmul 0 x)
      rw [A.zsmul_zero_left, A.neg_zero]
    | succ m => rfl
  | negSucc n =>
    change A.nsmul (n + 1) x = A.neg (A.neg (A.nsmul (n + 1) x))
    exact (A.neg_neg _).symm

theorem zsmul_add_right (k : Int) (x y : G) :
    A.zsmul k (A.add x y) = A.add (A.zsmul k x) (A.zsmul k y) := by
  cases k with
  | ofNat n => exact A.nsmul_add_right n x y
  | negSucc n => simp [zsmul, A.nsmul_add_right, A.neg_add_distrib]

theorem nsmul_sub_eq (m n : Nat) (x : G) (h : n ≤ m) :
    A.add (A.nsmul m x) (A.neg (A.nsmul n x)) = A.nsmul (m - n) x := by
  have hm : m = (m - n) + n := (Nat.sub_add_cancel h).symm
  have hrew : A.nsmul m x = A.add (A.nsmul (m - n) x) (A.nsmul n x) := by
    rw [← A.nsmul_add_left, ← hm]
  rw [hrew, A.add_assoc, A.add_neg, A.add_zero]

theorem zsmul_add_left (a b : Int) (x : G) :
    A.zsmul (a + b) x = A.add (A.zsmul a x) (A.zsmul b x) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n =>
      exact A.nsmul_add_left m n x
    | negSucc n =>
      change A.zsmul (Int.subNatNat m (n + 1)) x = A.add (A.nsmul m x) (A.neg (A.nsmul (n + 1) x))
      by_cases h : n + 1 ≤ m
      · have hsub : Int.subNatNat m (n + 1) = Int.ofNat (m - (n + 1)) := by
          unfold Int.subNatNat
          have h0 : n + 1 - m = 0 := Nat.sub_eq_zero_of_le h
          rw [h0]
        rw [hsub]
        exact (A.nsmul_sub_eq m (n + 1) x h).symm
      · have hlt : m < n + 1 := Nat.lt_of_not_ge h
        have hpos : n + 1 - m = (n - m) + 1 := by omega
        have hsub : Int.subNatNat m (n + 1) = Int.negSucc (n - m) := by
          unfold Int.subNatNat
          rw [hpos]
        rw [hsub]
        change A.neg (A.nsmul (n - m + 1) x) = A.add (A.nsmul m x) (A.neg (A.nsmul (n + 1) x))
        have hle : m ≤ n + 1 := Nat.le_of_lt hlt
        have heq := A.nsmul_sub_eq (n + 1) m x hle
        rw [hpos] at heq
        have hneg := congrArg A.neg heq
        rw [A.neg_add_distrib, A.neg_neg, A.add_comm] at hneg
        exact hneg.symm
  | negSucc m =>
    cases b with
    | ofNat n =>
      rw [Int.add_comm, A.add_comm]
      change A.zsmul (Int.subNatNat n (m + 1)) x = A.add (A.nsmul n x) (A.neg (A.nsmul (m + 1) x))
      by_cases h : m + 1 ≤ n
      · have hsub : Int.subNatNat n (m + 1) = Int.ofNat (n - (m + 1)) := by
          unfold Int.subNatNat
          have h0 : m + 1 - n = 0 := Nat.sub_eq_zero_of_le h
          rw [h0]
        rw [hsub]
        exact (A.nsmul_sub_eq n (m + 1) x h).symm
      · have hlt : n < m + 1 := Nat.lt_of_not_ge h
        have hpos : m + 1 - n = (m - n) + 1 := by omega
        have hsub : Int.subNatNat n (m + 1) = Int.negSucc (m - n) := by
          unfold Int.subNatNat
          rw [hpos]
        rw [hsub]
        change A.neg (A.nsmul (m - n + 1) x) = A.add (A.nsmul n x) (A.neg (A.nsmul (m + 1) x))
        have hle : n ≤ m + 1 := Nat.le_of_lt hlt
        have heq := A.nsmul_sub_eq (m + 1) n x hle
        rw [hpos] at heq
        have hneg := congrArg A.neg heq
        rw [A.neg_add_distrib, A.neg_neg, A.add_comm] at hneg
        exact hneg.symm
    | negSucc n =>
      have hsum : Int.negSucc m + Int.negSucc n = Int.negSucc (m + n + 1) := by omega
      rw [hsum]
      change A.neg (A.nsmul (m + n + 1 + 1) x) =
        A.add (A.neg (A.nsmul (m + 1) x)) (A.neg (A.nsmul (n + 1) x))
      have heq : m + n + 1 + 1 = (m + 1) + (n + 1) := by omega
      rw [heq, A.nsmul_add_left, A.neg_add_distrib]

theorem zsmul_mul (a b : Int) (x : G) :
    A.zsmul (a * b) x = A.zsmul a (A.zsmul b x) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n => exact A.nsmul_mul m n x
    | negSucc n =>
      have hm : (Int.ofNat m) * (Int.negSucc n) = -Int.ofNat (m * (n + 1)) := by
        change (m : Int) * -((n + 1 : Nat) : Int) = -((m * (n + 1) : Nat) : Int)
        rw [Int.mul_neg, Int.natCast_mul]
      rw [hm, A.zsmul_neg_left]
      change A.neg (A.nsmul (m * (n + 1)) x) = A.nsmul m (A.neg (A.nsmul (n + 1) x))
      rw [A.nsmul_neg, A.nsmul_mul]
  | negSucc m =>
    cases b with
    | ofNat n =>
      have hm : (Int.negSucc m) * (Int.ofNat n) = -Int.ofNat ((m + 1) * n) := by
        change -((m + 1 : Nat) : Int) * (n : Int) = -(((m + 1) * n : Nat) : Int)
        rw [Int.neg_mul, Int.natCast_mul]
      rw [hm, A.zsmul_neg_left]
      change A.neg (A.nsmul ((m + 1) * n) x) = A.neg (A.nsmul (m + 1) (A.nsmul n x))
      rw [A.nsmul_mul]
    | negSucc n =>
      have hm : (Int.negSucc m) * (Int.negSucc n) = Int.ofNat ((m + 1) * (n + 1)) := by
        change -((m + 1 : Nat) : Int) * -((n + 1 : Nat) : Int) = (((m + 1) * (n + 1) : Nat) : Int)
        rw [Int.neg_mul_neg, Int.natCast_mul]
      rw [hm]
      change A.nsmul ((m + 1) * (n + 1)) x = A.neg (A.nsmul (m + 1) (A.neg (A.nsmul (n + 1) x)))
      rw [A.nsmul_neg, A.neg_neg, A.nsmul_mul]

theorem zsmul_sub_right (k : Int) (x y : G) :
    A.zsmul k (A.sub x y) = A.sub (A.zsmul k x) (A.zsmul k y) := by
  unfold sub
  rw [A.zsmul_add_right]
  congr 1
  cases k with
  | ofNat n => exact A.nsmul_neg n y
  | negSucc n => simp [zsmul, A.nsmul_neg, A.neg_neg]

end AbGroup

-- ============================================================================
-- Section 4: Exact Coleman-Integral Torsion-Annihilation Theorem
-- ============================================================================

structure AdditiveModHom {G : Type} (A : AbGroup G) (m : Int) where
  eval : G → Int
  map_zero : IntCong m (eval A.zero) 0
  map_add : ∀ x y, IntCong m (eval (A.add x y)) (eval x + eval y)

theorem additiveModHom_nsmul {G : Type} {A : AbGroup G} {m : Int}
    (L : AdditiveModHom A m) (n : Nat) (x : G) :
    IntCong m (L.eval (A.nsmul n x)) ((n : Int) * L.eval x) := by
  induction n with
  | zero =>
    simp only [AbGroup.nsmul, Int.ofNat_zero, Int.zero_mul]
    exact L.map_zero
  | succ k ih =>
    simp only [AbGroup.nsmul]
    have hstep := L.map_add (A.nsmul k x) x
    have hsum := intCong_add ih (intCong_refl m (L.eval x))
    have htr := intCong_trans hstep hsum
    have hcast : ((k + 1 : Nat) : Int) * L.eval x = (k : Int) * L.eval x + L.eval x := by
      have : ((k + 1 : Nat) : Int) = (k : Int) + 1 := by omega
      rw [this, Int.add_mul, Int.one_mul]
    rw [hcast]
    exact htr

theorem additiveModHom_neg {G : Type} {A : AbGroup G} {m : Int}
    (L : AdditiveModHom A m) (x : G) :
    IntCong m (L.eval (A.neg x)) (-L.eval x) := by
  have h1 := L.map_add x (A.neg x)
  rw [A.add_neg] at h1
  have h0 := intCong_trans (intCong_symm h1) L.map_zero
  rcases h0 with ⟨k, hk⟩
  refine ⟨k, ?_⟩
  omega

theorem additiveModHom_sub {G : Type} {A : AbGroup G} {m : Int}
    (L : AdditiveModHom A m) (x y : G) :
    IntCong m (L.eval (A.sub x y)) (L.eval x - L.eval y) := by
  unfold AbGroup.sub
  have h1 := L.map_add x (A.neg y)
  have h2 := intCong_add (intCong_refl m (L.eval x)) (additiveModHom_neg L y)
  have h3 := intCong_trans h1 h2
  have : L.eval x + -L.eval y = L.eval x - L.eval y := by omega
  rw [this] at h3
  exact h3

/-- MAIN THEOREM 1 (Exact Coleman-Integral Torsion-Annihilation Theorem):
    For any additive group homomorphism L : G -> Z/p^k Z and any N-torsion element
    tau ([N] tau = 0) with gcd(N, p) = 1, L(tau) == 0 (mod p^k). -/
theorem coleman_torsion_annihilation {G : Type} {A : AbGroup G} {N p k : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int))
    (tau : G)
    (hcop : Nat.Coprime N p)
    (htor : A.nsmul N tau = A.zero) :
    IntCong ((p ^ k : Nat) : Int) (L.eval tau) 0 := by
  have hmul := additiveModHom_nsmul L N tau
  rw [htor] at hmul
  have hzero : IntCong ((p ^ k : Nat) : Int) ((N : Int) * L.eval tau) 0 :=
    intCong_trans (intCong_symm hmul) L.map_zero
  unfold IntCong at hzero ⊢
  rw [Int.sub_zero] at hzero ⊢
  exact coprime_int_dvd_cancel (coprime_pow_right hcop k) hzero

theorem coleman_torsion_annihilation_mod_p {G : Type} {A : AbGroup G} {N p : Nat}
    (L : AdditiveModHom A (p : Int)) (tau : G)
    (hcop : Nat.Coprime N p) (htor : A.nsmul N tau = A.zero) :
    IntCong (p : Int) (L.eval tau) 0 := by
  let L1 : AdditiveModHom A ((p ^ 1 : Nat) : Int) :=
    { eval := L.eval
      map_zero := by simpa [Nat.pow_one] using L.map_zero
      map_add := fun x y => by simpa [Nat.pow_one] using L.map_add x y }
  have h := coleman_torsion_annihilation L1 tau hcop htor
  simpa [Nat.pow_one] using h

theorem coleman_torsion_annihilation_mod_p2 {G : Type} {A : AbGroup G} {N p : Nat}
    (L : AdditiveModHom A ((p ^ 2 : Nat) : Int)) (tau : G)
    (hcop : Nat.Coprime N p) (htor : A.nsmul N tau = A.zero) :
    IntCong ((p ^ 2 : Nat) : Int) (L.eval tau) 0 :=
  coleman_torsion_annihilation L tau hcop htor

theorem coleman_torsion_annihilation_mod_p3 {G : Type} {A : AbGroup G} {N p : Nat}
    (L : AdditiveModHom A ((p ^ 3 : Nat) : Int)) (tau : G)
    (hcop : Nat.Coprime N p) (htor : A.nsmul N tau = A.zero) :
    IntCong ((p ^ 3 : Nat) : Int) (L.eval tau) 0 :=
  coleman_torsion_annihilation L tau hcop htor

theorem coleman_torsion_annihilation_scalar_mult {G : Type} {A : AbGroup G} {N p k s : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int)) (tauG : G)
    (hcop : Nat.Coprime N p) (htor : A.nsmul N tauG = A.zero) :
    IntCong ((p ^ k : Nat) : Int) (L.eval (A.nsmul s tauG)) 0 := by
  apply coleman_torsion_annihilation L (A.nsmul s tauG) hcop
  rw [← A.nsmul_mul, Nat.mul_comm, A.nsmul_mul, htor, A.nsmul_zero_right]

theorem coleman_torsion_annihilation_sum {G : Type} {A : AbGroup G} {N p k : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int)) (tau1 tau2 : G)
    (hcop : Nat.Coprime N p)
    (htor1 : A.nsmul N tau1 = A.zero) (htor2 : A.nsmul N tau2 = A.zero) :
    IntCong ((p ^ k : Nat) : Int) (L.eval (A.add tau1 tau2)) 0 := by
  apply coleman_torsion_annihilation L (A.add tau1 tau2) hcop
  rw [A.nsmul_add_right, htor1, htor2, A.zero_add]

theorem coleman_torsion_annihilation_diff {G : Type} {A : AbGroup G} {N p k : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int)) (tau1 tau2 : G)
    (hcop : Nat.Coprime N p)
    (htor1 : A.nsmul N tau1 = A.zero) (htor2 : A.nsmul N tau2 = A.zero) :
    IntCong ((p ^ k : Nat) : Int) (L.eval (A.sub tau1 tau2)) 0 := by
  apply coleman_torsion_annihilation L (A.sub tau1 tau2) hcop
  unfold AbGroup.sub
  rw [A.nsmul_add_right, htor1, A.nsmul_neg, htor2, A.neg_zero, A.zero_add]

-- ============================================================================
-- Section 5: Lift-Perturbation-Only Decomposition & Scalar-Blindness Theorems
-- ============================================================================

/-- MAIN THEOREM 2 (Exact Lift-Perturbation-Only Decomposition Theorem):
    For any N-torsion lift tau(P) with gcd(N, p) = 1 and any kernel perturbation e_P,
    L(tau(P) + e_P) == L(e_P) (mod p^k). -/
theorem coleman_perturbation_only {G : Type} {A : AbGroup G} {N p k : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int))
    (tauP eP : G)
    (hcop : Nat.Coprime N p)
    (htor : A.nsmul N tauP = A.zero) :
    IntCong ((p ^ k : Nat) : Int) (L.eval (A.add tauP eP)) (L.eval eP) := by
  have hadd := L.map_add tauP eP
  have hann := coleman_torsion_annihilation L tauP hcop htor
  have hsum := intCong_add hann (intCong_refl ((p ^ k : Nat) : Int) (L.eval eP))
  rw [Int.zero_add] at hsum
  exact intCong_trans hadd hsum

/-- Point-Replacement Invariance:
    Replacing P by ANY other point Q in E(F_p) under the same lift noise e
    leaves L(tau(P) + e) == L(tau(Q) + e) (mod p^k) completely unchanged! -/
theorem coleman_point_replacement_invariance {G : Type} {A : AbGroup G} {N p k : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int))
    (tauP tauQ e : G)
    (hcop : Nat.Coprime N p)
    (htorP : A.nsmul N tauP = A.zero) (htorQ : A.nsmul N tauQ = A.zero) :
    IntCong ((p ^ k : Nat) : Int) (L.eval (A.add tauP e)) (L.eval (A.add tauQ e)) := by
  have hP := coleman_perturbation_only L tauP e hcop htorP
  have hQ := coleman_perturbation_only L tauQ e hcop htorQ
  exact intCong_trans hP (intCong_symm hQ)

/-- Scalar-Blindness Theorem:
    Changing the secret scalar s to s' leaves L(tau([s]G) + e) == L(tau([s']G) + e) (mod p^k). -/
theorem coleman_scalar_blindness {G : Type} {A : AbGroup G} {N p k s s' : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int))
    (tauG e : G)
    (hcop : Nat.Coprime N p)
    (htorG : A.nsmul N tauG = A.zero) :
    IntCong ((p ^ k : Nat) : Int)
      (L.eval (A.add (A.nsmul s tauG) e))
      (L.eval (A.add (A.nsmul s' tauG) e)) := by
  apply coleman_point_replacement_invariance L (A.nsmul s tauG) (A.nsmul s' tauG) e hcop
  · rw [← A.nsmul_mul, Nat.mul_comm, A.nsmul_mul, htorG, A.nsmul_zero_right]
  · rw [← A.nsmul_mul, Nat.mul_comm, A.nsmul_mul, htorG, A.nsmul_zero_right]

theorem coleman_lift_diff_only {G : Type} {A : AbGroup G} {N p k : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int))
    (tauP tauQ e1 e2 : G)
    (hcop : Nat.Coprime N p)
    (htorP : A.nsmul N tauP = A.zero) (htorQ : A.nsmul N tauQ = A.zero) :
    IntCong ((p ^ k : Nat) : Int)
      (L.eval (A.sub (A.add tauP e1) (A.add tauQ e2)))
      (L.eval (A.sub e1 e2)) := by
  have hsub := additiveModHom_sub L (A.add tauP e1) (A.add tauQ e2)
  have hP := coleman_perturbation_only L tauP e1 hcop htorP
  have hQ := coleman_perturbation_only L tauQ e2 hcop htorQ
  have hdiff := intCong_sub hP hQ
  have hsube := additiveModHom_sub L e1 e2
  exact intCong_trans (intCong_trans hsub hdiff) (intCong_symm hsube)

theorem nmul_annihilates_teichmuller {G : Type} (A : AbGroup G) {N : Nat}
    (tauP eP : G) (htor : A.nsmul N tauP = A.zero) :
    A.nsmul N (A.add tauP eP) = A.nsmul N eP := by
  rw [A.nsmul_add_right, htor, A.zero_add]

theorem coleman_via_nmul_recovers_perturbation {G : Type} {A : AbGroup G} {N p k : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int))
    (tauP eP : G) (nInv : Int)
    (htor : A.nsmul N tauP = A.zero)
    (hinv : IntCong ((p ^ k : Nat) : Int) (nInv * (N : Int)) 1) :
    IntCong ((p ^ k : Nat) : Int)
      (nInv * L.eval (A.nsmul N (A.add tauP eP)))
      (L.eval eP) := by
  rw [nmul_annihilates_teichmuller A tauP eP htor]
  have h1 := intCong_mul_left ((p ^ k : Nat) : Int) nInv (additiveModHom_nsmul L N eP)
  rw [← Int.mul_assoc] at h1
  have h2 := intCong_mul_right ((p ^ k : Nat) : Int) (L.eval eP) hinv
  rw [Int.one_mul] at h2
  exact intCong_trans h1 h2

theorem coleman_constant_zero_on_canonical_fiber {G : Type} {A : AbGroup G} {N p k s1 s2 : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int)) (tauG : G)
    (hcop : Nat.Coprime N p) (htorG : A.nsmul N tauG = A.zero) :
    IntCong ((p ^ k : Nat) : Int) (L.eval (A.nsmul s1 tauG)) (L.eval (A.nsmul s2 tauG)) := by
  have h1 := coleman_torsion_annihilation_scalar_mult (s := s1) L tauG hcop htorG
  have h2 := coleman_torsion_annihilation_scalar_mult (s := s2) L tauG hcop htorG
  exact intCong_trans h1 (intCong_symm h2)

-- ============================================================================
-- Section 6: Unique Teichmuller Splitting Theorem (E(Z/p^k Z) ~= E(F_p) x E_1)
-- ============================================================================

structure TeichmullerSplit {G : Type} (A : AbGroup G) (N M : Nat) where
  u : Int
  v : Int
  bezout : u * (N : Int) + v * (M : Int) = 1
  exponent : ∀ x : G, A.nsmul (N * M) x = A.zero

namespace TeichmullerSplit

def piTor {G : Type} {A : AbGroup G} {N M : Nat} (S : TeichmullerSplit A N M) (x : G) : G :=
  A.zsmul (S.v * (M : Int)) x

def piKer {G : Type} {A : AbGroup G} {N M : Nat} (S : TeichmullerSplit A N M) (x : G) : G :=
  A.zsmul (S.u * (N : Int)) x

theorem zsmul_nm_zero {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x : G) :
    A.zsmul ((N : Int) * (M : Int)) x = A.zero := by
  have h : (N : Int) * (M : Int) = Int.ofNat (N * M) := (Int.natCast_mul N M).symm
  rw [h]
  exact S.exponent x

/-- Exact Splitting Sum: pi_tor(x) + pi_ker(x) = x. -/
theorem splitting_sum {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x : G) :
    A.add (S.piTor x) (S.piKer x) = x := by
  unfold piTor piKer
  rw [← A.zsmul_add_left, Int.add_comm, S.bezout, A.zsmul_one_left]

/-- Exact N-Torsion Property: [N] (pi_tor x) = 0. -/
theorem tor_annihilated {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x : G) :
    A.nsmul N (S.piTor x) = A.zero := by
  unfold piTor
  change A.zsmul (N : Int) (A.zsmul (S.v * (M : Int)) x) = A.zero
  rw [← A.zsmul_mul]
  have hcomm : (N : Int) * (S.v * (M : Int)) = S.v * ((N : Int) * (M : Int)) := by
    rw [← Int.mul_assoc, Int.mul_comm (N : Int) S.v, Int.mul_assoc]
  rw [hcomm, A.zsmul_mul, S.zsmul_nm_zero x, A.zsmul_zero_right]

/-- Exact M-Kernel Property: [M] (pi_ker x) = 0. -/
theorem ker_annihilated {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x : G) :
    A.nsmul M (S.piKer x) = A.zero := by
  unfold piKer
  change A.zsmul (M : Int) (A.zsmul (S.u * (N : Int)) x) = A.zero
  rw [← A.zsmul_mul]
  have hcomm : (M : Int) * (S.u * (N : Int)) = S.u * ((N : Int) * (M : Int)) := by
    calc (M : Int) * (S.u * (N : Int))
        = S.u * ((M : Int) * (N : Int)) := by
            rw [← Int.mul_assoc, Int.mul_comm (M : Int) S.u, Int.mul_assoc]
      _ = S.u * ((N : Int) * (M : Int)) := by rw [Int.mul_comm (M : Int) (N : Int)]
  rw [hcomm, A.zsmul_mul, S.zsmul_nm_zero x, A.zsmul_zero_right]

theorem tor_hom {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x y : G) :
    S.piTor (A.add x y) = A.add (S.piTor x) (S.piTor y) :=
  A.zsmul_add_right _ x y

theorem ker_hom {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x y : G) :
    S.piKer (A.add x y) = A.add (S.piKer x) (S.piKer y) :=
  A.zsmul_add_right _ x y

theorem tor_zero {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) : S.piTor A.zero = A.zero := A.zsmul_zero_right _

theorem ker_zero {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) : S.piKer A.zero = A.zero := A.zsmul_zero_right _

theorem tor_on_tor {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) {a : G} (ha : A.nsmul N a = A.zero) : S.piTor a = a := by
  unfold piTor
  have h1 : S.v * (M : Int) = 1 - S.u * (N : Int) := by have := S.bezout; omega
  rw [h1, Int.sub_eq_add_neg, A.zsmul_add_left, A.zsmul_one_left, A.zsmul_neg_left,
    A.zsmul_mul]
  change A.add a (A.neg (A.zsmul S.u (A.nsmul N a))) = a
  rw [ha, A.zsmul_zero_right, A.neg_zero, A.add_zero]

theorem ker_on_ker {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) {b : G} (hb : A.nsmul M b = A.zero) : S.piKer b = b := by
  unfold piKer
  have h1 : S.u * (N : Int) = 1 - S.v * (M : Int) := by have := S.bezout; omega
  rw [h1, Int.sub_eq_add_neg, A.zsmul_add_left, A.zsmul_one_left, A.zsmul_neg_left,
    A.zsmul_mul]
  change A.add b (A.neg (A.zsmul S.v (A.nsmul M b))) = b
  rw [hb, A.zsmul_zero_right, A.neg_zero, A.add_zero]

theorem tor_on_ker {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) {b : G} (hb : A.nsmul M b = A.zero) : S.piTor b = A.zero := by
  unfold piTor
  rw [A.zsmul_mul]
  change A.zsmul S.v (A.nsmul M b) = A.zero
  rw [hb, A.zsmul_zero_right]

theorem ker_on_tor {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) {a : G} (ha : A.nsmul N a = A.zero) : S.piKer a = A.zero := by
  unfold piKer
  rw [A.zsmul_mul]
  change A.zsmul S.u (A.nsmul N a) = A.zero
  rw [ha, A.zsmul_zero_right]

theorem tor_idempotent {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x : G) : S.piTor (S.piTor x) = S.piTor x :=
  S.tor_on_tor (S.tor_annihilated x)

theorem ker_idempotent {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x : G) : S.piKer (S.piKer x) = S.piKer x :=
  S.ker_on_ker (S.ker_annihilated x)

theorem tor_comp_ker_zero {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x : G) : S.piTor (S.piKer x) = A.zero :=
  S.tor_on_ker (S.ker_annihilated x)

theorem ker_comp_tor_zero {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x : G) : S.piKer (S.piTor x) = A.zero :=
  S.ker_on_tor (S.tor_annihilated x)

theorem lift_independence {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x e : G) (he : A.nsmul M e = A.zero) :
    S.piTor (A.add x e) = S.piTor x := by
  rw [S.tor_hom, S.tor_on_ker he, A.add_zero]

/-- Unique Direct-Product Decomposition:
    if x = a + b with [N] a = 0 and [M] b = 0, then a = pi_tor(x) and b = pi_ker(x). -/
theorem unique_decomposition {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) {x a b : G}
    (hsum : x = A.add a b) (ha : A.nsmul N a = A.zero) (hb : A.nsmul M b = A.zero) :
    a = S.piTor x ∧ b = S.piKer x := by
  refine ⟨?_, ?_⟩
  · rw [hsum, S.tor_hom, S.tor_on_tor ha, S.tor_on_ker hb, A.add_zero]
  · rw [hsum, S.ker_hom, S.ker_on_tor ha, S.ker_on_ker hb, A.zero_add]

theorem torsion_kernel_disjoint {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) {x : G}
    (ha : A.nsmul N x = A.zero) (hb : A.nsmul M x = A.zero) : x = A.zero := by
  calc
    x = A.add (S.piTor x) (S.piKer x) := (S.splitting_sum x).symm
    _ = A.add A.zero A.zero := by rw [S.tor_on_ker hb, S.ker_on_tor ha]
    _ = A.zero := A.zero_add A.zero

/-- Constructive existence of TeichmullerSplit whenever gcd(N, p) = 1 and [N * p^k] x = 0. -/
def ofCoprime {G : Type} {N p k : Nat} (A : AbGroup G) (hcop : Nat.Coprime N p)
    (hexp : ∀ x : G, A.nsmul (N * p ^ k) x = A.zero) :
    TeichmullerSplit A N (p ^ k) :=
  let hcopPow := coprime_pow_right hcop k
  { u := (extGcd N (p ^ k)).1
    v := (extGcd N (p ^ k)).2
    bezout := by
      have hspec := extGcd_spec N (p ^ k)
      rw [hcopPow.gcd_eq_one] at hspec
      exact hspec
    exponent := hexp }

/-- End-to-End Splitting + Coleman Annihilation Corollary:
    for ANY lift x in tilde{E}(Z/p^k Z), L(x) == L(pi_ker(x)) (mod p^k)! -/
theorem coleman_equals_ker_projection {G : Type} {A : AbGroup G} {N p k : Nat}
    (S : TeichmullerSplit A N (p ^ k))
    (L : AdditiveModHom A ((p ^ k : Nat) : Int))
    (hcop : Nat.Coprime N p) (x : G) :
    IntCong ((p ^ k : Nat) : Int) (L.eval x) (L.eval (S.piKer x)) := by
  have h := coleman_perturbation_only L (S.piTor x) (S.piKer x) hcop (S.tor_annihilated x)
  rw [S.splitting_sum x] at h
  exact h

end TeichmullerSplit

-- ============================================================================
-- Section 7: Ordinary-vs-Anomalous Cohomological Dichotomy & Formal-Group Log
-- ============================================================================

theorem formal_group_t5_mod_p3 (p t : Int) (hd : p ∣ t) :
    (p * p * p) ∣ (t * t * t * t * t) := by
  rcases hd with ⟨r, hr⟩
  refine ⟨p * p * (r * r * r * r * r), ?_⟩
  rw [hr]
  have h2 : (p * r) * (p * r) = (p * p) * (r * r) := by
    calc (p * r) * (p * r) = p * r * p * r := (Int.mul_assoc (p * r) p r).symm
      _ = p * p * r * r := mul4_perm_1324 p r p r
      _ = (p * p) * (r * r) := Int.mul_assoc (p * p) r r
  have h4 : ((p * p) * (r * r)) * ((p * p) * (r * r)) = (p * p * p * p) * (r * r * r * r) := by
    calc ((p * p) * (r * r)) * ((p * p) * (r * r))
        = (p * p) * (r * r) * (p * p) * (r * r) := (Int.mul_assoc _ (p * p) (r * r)).symm
      _ = (p * p) * (p * p) * (r * r) * (r * r) := mul4_perm_1324 (p * p) (r * r) (p * p) (r * r)
      _ = (p * p * p * p) * (r * r * r * r) := by
            rw [Int.mul_assoc (p * p * (p * p)) (r * r) (r * r)]
            have hp4 : (p * p) * (p * p) = p * p * p * p := (Int.mul_assoc (p * p) p p).symm
            have hr4 : (r * r) * (r * r) = r * r * r * r := (Int.mul_assoc (r * r) r r).symm
            rw [hp4, hr4]
  have h5 : (p * r) * (p * r) * (p * r) * (p * r) * (p * r) =
      (p * p * p * p * p) * (r * r * r * r * r) := by
    calc (p * r) * (p * r) * (p * r) * (p * r) * (p * r)
        = (((p * r) * (p * r)) * ((p * r) * (p * r))) * (p * r) := by
            rw [← Int.mul_assoc ((p * r) * (p * r)) (p * r) (p * r)]
      _ = ((p * p * p * p) * (r * r * r * r)) * (p * r) := by rw [h2, h4]
      _ = (p * p * p * p) * (r * r * r * r) * p * r := (Int.mul_assoc _ p r).symm
      _ = (p * p * p * p) * p * (r * r * r * r) * r := mul4_perm_1324 _ _ p r
      _ = (p * p * p * p * p) * (r * r * r * r * r) := Int.mul_assoc _ (r * r * r * r) r
  rw [h5]
  have hp5 : (p * p * p) * (p * p) = p * p * p * p * p := (Int.mul_assoc (p * p * p) p p).symm
  rw [← Int.mul_assoc (p * p * p) (p * p), hp5]

theorem formal_group_t5_mod_p4 (p t : Int) (hd : p ∣ t) :
    (p * p * p * p) ∣ (t * t * t * t * t) := by
  rcases hd with ⟨r, hr⟩
  refine ⟨p * (r * r * r * r * r), ?_⟩
  rw [hr]
  have h2 : (p * r) * (p * r) = (p * p) * (r * r) := by
    calc (p * r) * (p * r) = p * r * p * r := (Int.mul_assoc (p * r) p r).symm
      _ = p * p * r * r := mul4_perm_1324 p r p r
      _ = (p * p) * (r * r) := Int.mul_assoc (p * p) r r
  have h4 : ((p * p) * (r * r)) * ((p * p) * (r * r)) = (p * p * p * p) * (r * r * r * r) := by
    calc ((p * p) * (r * r)) * ((p * p) * (r * r))
        = (p * p) * (r * r) * (p * p) * (r * r) := (Int.mul_assoc _ (p * p) (r * r)).symm
      _ = (p * p) * (p * p) * (r * r) * (r * r) := mul4_perm_1324 (p * p) (r * r) (p * p) (r * r)
      _ = (p * p * p * p) * (r * r * r * r) := by
            rw [Int.mul_assoc (p * p * (p * p)) (r * r) (r * r)]
            have hp4 : (p * p) * (p * p) = p * p * p * p := (Int.mul_assoc (p * p) p p).symm
            have hr4 : (r * r) * (r * r) = r * r * r * r := (Int.mul_assoc (r * r) r r).symm
            rw [hp4, hr4]
  have h5 : (p * r) * (p * r) * (p * r) * (p * r) * (p * r) =
      (p * p * p * p * p) * (r * r * r * r * r) := by
    calc (p * r) * (p * r) * (p * r) * (p * r) * (p * r)
        = (((p * r) * (p * r)) * ((p * r) * (p * r))) * (p * r) := by
            rw [← Int.mul_assoc ((p * r) * (p * r)) (p * r) (p * r)]
      _ = ((p * p * p * p) * (r * r * r * r)) * (p * r) := by rw [h2, h4]
      _ = (p * p * p * p) * (r * r * r * r) * p * r := (Int.mul_assoc _ p r).symm
      _ = (p * p * p * p) * p * (r * r * r * r) * r := mul4_perm_1324 _ _ p r
      _ = (p * p * p * p * p) * (r * r * r * r * r) := Int.mul_assoc _ (r * r * r * r) r
  rw [h5, ← Int.mul_assoc (p * p * p * p) p]

/-- Non-Split Exact Sequence Theorem (Anomalous Case N = p):
    0 -> pZ/p^2Z -> Z/p^2Z -> Z/pZ -> 0 DOES NOT SPLIT for any p >= 2. -/
theorem anomalous_exact_sequence_non_split (p : Int) (hp : p ≥ 2) :
    ¬ ∃ s : Int, IntCong p s 1 ∧ IntCong (p * p) (p * s) 0 := by
  rintro ⟨s, h1, h2⟩
  rcases h1 with ⟨a, ha⟩
  rcases h2 with ⟨b, hb⟩
  have hs : s = 1 + p * a := by omega
  rw [hs, Int.sub_zero, Int.mul_add] at hb
  have hdvd : p * (1 + p * a - p * b) = 0 := by
    have : p * (p * a) = p * p * a := (Int.mul_assoc p p a).symm
    have : p * (p * b) = p * p * b := (Int.mul_assoc p p b).symm
    have : p * (1 + p * a - p * b) = p * 1 + p * (p * a) - p * (p * b) := by
      rw [Int.mul_sub, Int.mul_add]
    omega
  have hp_ne : p ≠ 0 := by omega
  have hzero : 1 + p * a - p * b = 0 := by
    cases Int.mul_eq_zero.mp hdvd with
    | inl h => exact absurd h hp_ne
    | inr h => exact h
  have hdiv : p * (b - a) = 1 := by
    rw [Int.mul_sub]
    omega
  have hge : p * (b - a) ≥ 2 ∨ p * (b - a) ≤ 0 := by
    by_cases hpos : b - a ≥ 1
    · left
      have : p * (b - a) ≥ p * 1 := Int.mul_le_mul_of_nonneg_left hpos (by omega)
      omega
    · right
      have hle : b - a ≤ 0 := by omega
      have : p * (b - a) ≤ p * 0 := Int.mul_le_mul_of_nonneg_left hle (by omega)
      omega
  omega

/-- Anomalous Lift-Noise Annihilation (Opposite of Ordinary Case!):
    p*(a + p*e) == p*a (mod p^2). -/
theorem anomalous_lift_noise_annihilated (p a e : Int) :
    IntCong (p * p) (p * (a + p * e)) (p * a) := by
  refine ⟨e, ?_⟩
  rw [Int.mul_add]
  have : p * (p * e) = p * p * e := (Int.mul_assoc p p e).symm
  omega

theorem anomalous_coleman_additivity (p x y : Int) :
    IntCong (p * p) (p * (x + y)) (p * x + p * y) := by
  rw [Int.mul_add]
  exact intCong_refl (p * p) _

/-- Anomalous Smart/Coleman Exact O(1) Scalar Recovery Theorem:
    if L(G) = p * c with c * c_inv == 1 (mod p), and L(Q) = p * d == k * L(G) (mod p^2),
    then d * c_inv == k (mod p) recovers k in O(1)! -/
theorem anomalous_smart_coleman_o1_recovery (p k c d cInv : Int) (hp : p > 0)
    (hlin : IntCong (p * p) (p * d) (k * (p * c)))
    (hinv : IntCong p (c * cInv) 1) :
    IntCong p (d * cInv) k := by
  rcases hlin with ⟨q, hq⟩
  have hstep : p * (d - k * c) = p * (p * q) := by
    have h1 : k * (p * c) = p * (k * c) := by
      rw [← Int.mul_assoc, Int.mul_comm k p, Int.mul_assoc]
    have h2 : p * d - p * (k * c) = p * (d - k * c) := (Int.mul_sub p d (k * c)).symm
    have h3 : p * p * q = p * (p * q) := Int.mul_assoc p p q
    omega
  have hp_ne : p ≠ 0 := by omega
  have hsub0 : p * ((d - k * c) - p * q) = 0 := by
    rw [Int.mul_sub]
    omega
  have hdc : IntCong p d (k * c) := by
    refine ⟨q, ?_⟩
    cases Int.mul_eq_zero.mp hsub0 with
    | inl h => exact absurd h hp_ne
    | inr h => omega
  have hm1 := intCong_mul_right p cInv hdc
  rw [Int.mul_assoc] at hm1
  have hm2 := intCong_mul_left p k hinv
  rw [Int.mul_one] at hm2
  exact intCong_trans hm1 hm2

theorem trace_one_is_anomalous (p : Int) : p + 1 - 1 = p := by omega

theorem prime_ne_coprime {N p : Nat} (hN : N ≠ p) (hp_dvd : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (hq_dvd : ∀ d, d ∣ p → d = 1 ∨ d = p) : Nat.Coprime N p := by
  unfold Nat.Coprime
  have hgN : Nat.gcd N p ∣ N := Nat.gcd_dvd_left N p
  have hgp : Nat.gcd N p ∣ p := Nat.gcd_dvd_right N p
  cases hp_dvd _ hgN with
  | inl h1 => exact h1
  | inr h2 =>
    cases hq_dvd _ hgp with
    | inl h3 => exact h3
    | inr h4 =>
      rw [h2] at h4
      exact absurd h4 hN

/-- GRAND UNIFIED THEOREM (Ordinary-vs-Anomalous Cohomological Dichotomy). -/
theorem ordinary_vs_anomalous_dichotomy
    {G : Type} (A : AbGroup G) {N p k : Nat}
    (S : TeichmullerSplit A N (p ^ k))
    (L : AdditiveModHom A ((p ^ k : Nat) : Int))
    (hcop : Nat.Coprime N p)
    (hp2 : (p : Int) ≥ 2) :
    (∀ x : G, IntCong ((p ^ k : Nat) : Int) (L.eval (S.piTor x)) 0) ∧
    (∀ x e : G, A.nsmul (p ^ k) e = A.zero →
      IntCong ((p ^ k : Nat) : Int) (L.eval (A.add (S.piTor x) e)) (L.eval e)) ∧
    (∀ x y e : G,
      IntCong ((p ^ k : Nat) : Int)
        (L.eval (A.add (S.piTor x) e))
        (L.eval (A.add (S.piTor y) e))) ∧
    (¬ ∃ s : Int, IntCong (p : Int) s 1 ∧ IntCong ((p : Int) * (p : Int)) ((p : Int) * s) 0) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro x
    exact coleman_torsion_annihilation L (S.piTor x) hcop (S.tor_annihilated x)
  · intro x e _
    exact coleman_perturbation_only L (S.piTor x) e hcop (S.tor_annihilated x)
  · intro x y e
    exact coleman_point_replacement_invariance L (S.piTor x) (S.piTor y) e hcop
      (S.tor_annihilated x) (S.tor_annihilated y)
  · exact anomalous_exact_sequence_non_split (p : Int) hp2

-- ============================================================================
-- Section 8: Additional Structural Corollaries
-- ============================================================================

theorem mat2_add_comm (A B : Mat2) : Mat2.add A B = Mat2.add B A := by
  cases A; cases B
  simp only [Mat2.add, Mat2.mk.injEq]
  refine ⟨Int.add_comm _ _, Int.add_comm _ _, Int.add_comm _ _, Int.add_comm _ _⟩

theorem mat2_add_zero (A : Mat2) : Mat2.add A Mat2.zero = A := by
  cases A; simp [Mat2.add, Mat2.zero]

theorem mat2_smul_one (A : Mat2) : Mat2.smul 1 A = A := by
  cases A; simp [Mat2.smul]

theorem mat2_smul_zero (A : Mat2) : Mat2.smul 0 A = Mat2.zero := by
  cases A; simp [Mat2.smul, Mat2.zero]

theorem mat2_tr_smul (s : Int) (A : Mat2) : Mat2.tr (Mat2.smul s A) = s * Mat2.tr A := by
  cases A; simp [Mat2.tr, Mat2.smul, Int.mul_add]

theorem mat2_det_smul (s : Int) (A : Mat2) : Mat2.det (Mat2.smul s A) = s * s * Mat2.det A := by
  cases A with | mk a b c d =>
  simp only [Mat2.det, Mat2.smul]
  have h1 : s * a * (s * d) = s * s * (a * d) := by
    calc s * a * (s * d) = s * a * s * d := (Int.mul_assoc (s * a) s d).symm
      _ = s * s * a * d := mul4_perm_1324 s a s d
      _ = s * s * (a * d) := Int.mul_assoc (s * s) a d
  have h2 : s * b * (s * c) = s * s * (b * c) := by
    calc s * b * (s * c) = s * b * s * c := (Int.mul_assoc (s * b) s c).symm
      _ = s * s * b * c := mul4_perm_1324 s b s c
      _ = s * s * (b * c) := Int.mul_assoc (s * s) b c
  rw [h1, h2, ← Int.mul_sub]

theorem intCong_zero_iff_dvd (m a : Int) : IntCong m a 0 ↔ m ∣ a := by
  unfold IntCong
  rw [Int.sub_zero]

theorem intCong_p3_implies_p {p a b : Int}
    (h : IntCong (p * p * p) a b) : IntCong p a b := by
  rcases h with ⟨q, hq⟩
  refine ⟨p * p * q, ?_⟩
  have : p * (p * p * q) = p * p * p * q := by
    calc p * (p * p * q) = p * (p * p) * q := (Int.mul_assoc p (p * p) q).symm
      _ = p * p * p * q := by rw [← Int.mul_assoc p p p]
  omega

theorem intCong_p3_implies_p2 {p a b : Int}
    (h : IntCong (p * p * p) a b) : IntCong (p * p) a b := by
  rcases h with ⟨q, hq⟩
  refine ⟨p * q, ?_⟩
  have : p * p * (p * q) = p * p * p * q := (Int.mul_assoc (p * p) p q).symm
  omega

theorem additiveModHom_zsmul {G : Type} {A : AbGroup G} {m : Int}
    (L : AdditiveModHom A m) (z : Int) (x : G) :
    IntCong m (L.eval (A.zsmul z x)) (z * L.eval x) := by
  cases z with
  | ofNat n => exact additiveModHom_nsmul L n x
  | negSucc n =>
    change IntCong m (L.eval (A.neg (A.nsmul (n + 1) x))) (Int.negSucc n * L.eval x)
    have h1 := additiveModHom_neg L (A.nsmul (n + 1) x)
    have h2 := additiveModHom_nsmul L (n + 1) x
    rcases h1 with ⟨q1, hq1⟩
    rcases h2 with ⟨q2, hq2⟩
    refine ⟨q1 - q2, ?_⟩
    have hneg : Int.negSucc n * L.eval x = -(((n + 1 : Nat) : Int) * L.eval x) := by
      change -((n + 1 : Nat) : Int) * L.eval x = -(((n + 1 : Nat) : Int) * L.eval x)
      exact Int.neg_mul _ _
    rw [hneg, Int.mul_sub]
    omega

theorem coleman_zero_on_any_torsion_multiple {G : Type} {A : AbGroup G} {N p k : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int)) (tau : G) (z : Int)
    (hcop : Nat.Coprime N p) (htor : A.nsmul N tau = A.zero) :
    IntCong ((p ^ k : Nat) : Int) (L.eval (A.zsmul z tau)) 0 := by
  have hz := additiveModHom_zsmul L z tau
  have h0 := coleman_torsion_annihilation L tau hcop htor
  have hm := intCong_mul_left ((p ^ k : Nat) : Int) z h0
  rw [Int.mul_zero] at hm
  exact intCong_trans hz hm

theorem teichmuller_preserves_scalar_mul {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (s : Nat) (x : G) :
    S.piTor (A.nsmul s x) = A.nsmul s (S.piTor x) := by
  induction s with
  | zero => exact S.tor_zero
  | succ k ih => simp only [AbGroup.nsmul, S.tor_hom, ih]

theorem teichmuller_ker_preserves_scalar_mul {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (s : Nat) (x : G) :
    S.piKer (A.nsmul s x) = A.nsmul s (S.piKer x) := by
  induction s with
  | zero => exact S.ker_zero
  | succ k ih => simp only [AbGroup.nsmul, S.ker_hom, ih]

theorem teichmuller_tor_neg {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x : G) :
    S.piTor (A.neg x) = A.neg (S.piTor x) := by
  apply A.neg_eq_of_add_eq_zero
  rw [← S.tor_hom, A.add_neg, S.tor_zero]

theorem teichmuller_ker_neg {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x : G) :
    S.piKer (A.neg x) = A.neg (S.piKer x) := by
  apply A.neg_eq_of_add_eq_zero
  rw [← S.ker_hom, A.add_neg, S.ker_zero]

theorem teichmuller_tor_sub {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x y : G) :
    S.piTor (A.sub x y) = A.sub (S.piTor x) (S.piTor y) := by
  unfold AbGroup.sub
  rw [S.tor_hom, teichmuller_tor_neg]

theorem teichmuller_ker_sub {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) (x y : G) :
    S.piKer (A.sub x y) = A.sub (S.piKer x) (S.piKer y) := by
  unfold AbGroup.sub
  rw [S.ker_hom, teichmuller_ker_neg]

theorem teichmuller_pair_injective {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) {x y : G}
    (h1 : S.piTor x = S.piTor y) (h2 : S.piKer x = S.piKer y) : x = y := by
  calc
    x = A.add (S.piTor x) (S.piKer x) := (S.splitting_sum x).symm
    _ = A.add (S.piTor y) (S.piKer y) := by rw [h1, h2]
    _ = y := S.splitting_sum y

theorem teichmuller_pair_surjective {G : Type} {A : AbGroup G} {N M : Nat}
    (S : TeichmullerSplit A N M) {a b : G}
    (ha : A.nsmul N a = A.zero) (hb : A.nsmul M b = A.zero) :
    ∃ x : G, S.piTor x = a ∧ S.piKer x = b := by
  refine ⟨A.add a b, ?_, ?_⟩
  · rw [S.tor_hom, S.tor_on_tor ha, S.tor_on_ker hb, A.add_zero]
  · rw [S.ker_hom, S.ker_on_tor ha, S.ker_on_ker hb, A.zero_add]

theorem coleman_kernel_invariant_under_torsion_shift {G : Type} {A : AbGroup G} {N p k : Nat}
    (L : AdditiveModHom A ((p ^ k : Nat) : Int))
    (hcop : Nat.Coprime N p) (x t : G) (ht : A.nsmul N t = A.zero) :
    IntCong ((p ^ k : Nat) : Int) (L.eval (A.add x t)) (L.eval x) := by
  have h1 := L.map_add x t
  have h2 := coleman_torsion_annihilation L t hcop ht
  have h3 := intCong_add (intCong_refl ((p ^ k : Nat) : Int) (L.eval x)) h2
  rw [Int.add_zero] at h3
  exact intCong_trans h1 h3

end MonskyWashnitzerColemanLift

#print axioms MonskyWashnitzerColemanLift.mat2_cayley_hamilton
#print axioms MonskyWashnitzerColemanLift.frobenius_matrix_char_poly_mod
#print axioms MonskyWashnitzerColemanLift.unit_root_hensel_doubling
#print axioms MonskyWashnitzerColemanLift.coleman_torsion_annihilation
#print axioms MonskyWashnitzerColemanLift.coleman_perturbation_only
#print axioms MonskyWashnitzerColemanLift.coleman_point_replacement_invariance
#print axioms MonskyWashnitzerColemanLift.TeichmullerSplit.unique_decomposition
#print axioms MonskyWashnitzerColemanLift.anomalous_exact_sequence_non_split
#print axioms MonskyWashnitzerColemanLift.anomalous_smart_coleman_o1_recovery
#print axioms MonskyWashnitzerColemanLift.ordinary_vs_anomalous_dichotomy
