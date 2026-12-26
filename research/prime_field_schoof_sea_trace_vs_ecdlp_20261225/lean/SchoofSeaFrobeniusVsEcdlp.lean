/-
  Wave 83C: Schoof / Elkies-Atkin (SEA) Frobenius Trace t mod ell
  vs Prime-Order E(F_p) k mod ell Local Non-Definability Wall
  (PRIME-SCHOOF-SEA-FROBENIUS-TRACE-VS-ECDLP-20261225, EXP-PSEA-001)

  Zero-dependency core Lean 4 (v4.34.1) formalization:
    Section 1: Frobenius Endomorphism 2x2 Matrix Model & Characteristic Equation
    Section 2: Elkies Eigenvalue Vieta, Discriminant, Atkin & ell=3 Prime-Order Obstruction
    Section 3: Exact Hasse-CRT Uniqueness & Schoof Point-Counting Soundness
    Section 4: Coprime Mod-ell Non-Definability Wall (Constructive Bezout Shift)
    Section 5: E(F_p)[ell] = {O} Disjointness vs Composite Pohlig-Hellman Cofactor Projection
    Section 6: Coprime Isogeny DLP Preservation & Asymmetric Trace-vs-Scalar Synthesis
-/

namespace SchoofSeaFrobeniusVsEcdlp

-- ============================================================================
-- Section 1: Frobenius 2x2 Endomorphism Model & Characteristic Equation
-- ============================================================================

structure Mat2 where
  a : Int
  b : Int
  c : Int
  d : Int
deriving DecidableEq, Repr

namespace Mat2

def zero : Mat2 := ⟨0, 0, 0, 0⟩
def id : Mat2 := ⟨1, 0, 0, 1⟩

def add (X Y : Mat2) : Mat2 :=
  ⟨X.a + Y.a, X.b + Y.b, X.c + Y.c, X.d + Y.d⟩

def sub (X Y : Mat2) : Mat2 :=
  ⟨X.a - Y.a, X.b - Y.b, X.c - Y.c, X.d - Y.d⟩

def neg (X : Mat2) : Mat2 :=
  ⟨-X.a, -X.b, -X.c, -X.d⟩

def smul (s : Int) (X : Mat2) : Mat2 :=
  ⟨s * X.a, s * X.b, s * X.c, s * X.d⟩

def mul (X Y : Mat2) : Mat2 :=
  ⟨X.a * Y.a + X.b * Y.c, X.a * Y.b + X.b * Y.d,
   X.c * Y.a + X.d * Y.c, X.c * Y.b + X.d * Y.d⟩

def tr (X : Mat2) : Int := X.a + X.d
def det (X : Mat2) : Int := X.a * X.d - X.b * X.c
def adj (X : Mat2) : Mat2 := ⟨X.d, -X.b, -X.c, X.a⟩

def pow (X : Mat2) : Nat → Mat2
  | 0 => id
  | n + 1 => mul X (pow X n)

def modM (X : Mat2) (m : Int) : Mat2 :=
  ⟨X.a % m, X.b % m, X.c % m, X.d % m⟩

theorem ext_iff (X Y : Mat2) :
    X = Y ↔ X.a = Y.a ∧ X.b = Y.b ∧ X.c = Y.c ∧ X.d = Y.d := by
  cases X; cases Y
  simp

theorem add_comm (X Y : Mat2) : add X Y = add Y X := by
  cases X; cases Y; simp [add]; omega

theorem add_assoc (X Y Z : Mat2) : add (add X Y) Z = add X (add Y Z) := by
  cases X; cases Y; cases Z; simp [add]; omega

theorem add_zero (X : Mat2) : add X zero = X := by
  cases X; simp [add, zero]

theorem sub_self (X : Mat2) : sub X X = zero := by
  cases X; simp [sub, zero]

theorem mul_id (X : Mat2) : mul X id = X := by
  cases X; simp [mul, id]

theorem id_mul (X : Mat2) : mul id X = X := by
  cases X; simp [mul, id]

theorem mul_zero (X : Mat2) : mul X zero = zero := by
  cases X; simp [mul, zero]

theorem zero_mul (X : Mat2) : mul zero X = zero := by
  cases X; simp [mul, zero]

theorem mul_assoc (X Y Z : Mat2) : mul (mul X Y) Z = mul X (mul Y Z) := by
  cases X with | mk xa xb xc xd =>
  cases Y with | mk ya yb yc yd =>
  cases Z with | mk za zb zc zd =>
  simp only [mul, Mat2.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [Int.add_mul, Int.add_mul, Int.mul_add, Int.mul_add,
        Int.mul_assoc, Int.mul_assoc, Int.mul_assoc, Int.mul_assoc]
    omega
  · rw [Int.add_mul, Int.add_mul, Int.mul_add, Int.mul_add,
        Int.mul_assoc, Int.mul_assoc, Int.mul_assoc, Int.mul_assoc]
    omega
  · rw [Int.add_mul, Int.add_mul, Int.mul_add, Int.mul_add,
        Int.mul_assoc, Int.mul_assoc, Int.mul_assoc, Int.mul_assoc]
    omega
  · rw [Int.add_mul, Int.add_mul, Int.mul_add, Int.mul_add,
        Int.mul_assoc, Int.mul_assoc, Int.mul_assoc, Int.mul_assoc]
    omega

theorem tr_id : tr id = 2 := by decide

theorem det_id : det id = 1 := by decide

theorem tr_add (X Y : Mat2) : tr (add X Y) = tr X + tr Y := by
  cases X; cases Y; simp [tr, add]; omega

theorem tr_smul (s : Int) (X : Mat2) : tr (smul s X) = s * tr X := by
  cases X; simp [tr, smul, Int.mul_add]

theorem tr_mul_comm (X Y : Mat2) : tr (mul X Y) = tr (mul Y X) := by
  cases X with | mk xa xb xc xd =>
  cases Y with | mk ya yb yc yd =>
  simp only [tr, mul]
  have h1 : xa * ya = ya * xa := Int.mul_comm _ _
  have h2 : xb * yc = yc * xb := Int.mul_comm _ _
  have h3 : xc * yb = yb * xc := Int.mul_comm _ _
  have h4 : xd * yd = yd * xd := Int.mul_comm _ _
  omega

theorem det_mul (X Y : Mat2) : det (mul X Y) = det X * det Y := by
  cases X with | mk xa xb xc xd =>
  cases Y with | mk ya yb yc yd =>
  simp only [det, mul]
  have h1 : (xa * ya + xb * yc) * (xc * yb + xd * yd)
          = xa * ya * xc * yb + xa * ya * xd * yd + xb * yc * xc * yb + xb * yc * xd * yd := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add,
        ← Int.mul_assoc (xa * ya) xc yb, ← Int.mul_assoc (xa * ya) xd yd,
        ← Int.mul_assoc (xb * yc) xc yb, ← Int.mul_assoc (xb * yc) xd yd]
    omega
  have h2 : (xa * yb + xb * yd) * (xc * ya + xd * yc)
          = xa * yb * xc * ya + xa * yb * xd * yc + xb * yd * xc * ya + xb * yd * xd * yc := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add,
        ← Int.mul_assoc (xa * yb) xc ya, ← Int.mul_assoc (xa * yb) xd yc,
        ← Int.mul_assoc (xb * yd) xc ya, ← Int.mul_assoc (xb * yd) xd yc]
    omega
  have h3 : (xa * xd - xb * xc) * (ya * yd - yb * yc)
          = xa * xd * ya * yd - xa * xd * yb * yc - xb * xc * ya * yd + xb * xc * yb * yc := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub,
        ← Int.mul_assoc (xa * xd) ya yd, ← Int.mul_assoc (xa * xd) yb yc,
        ← Int.mul_assoc (xb * xc) ya yd, ← Int.mul_assoc (xb * xc) yb yc]
    omega
  have e1 : xa * ya * xc * yb = xa * yb * xc * ya := by
    rw [Int.mul_assoc xa ya xc, Int.mul_comm ya xc, ← Int.mul_assoc xa xc ya,
        Int.mul_assoc (xa * xc) ya yb, Int.mul_comm ya yb, ← Int.mul_assoc (xa * xc) yb ya,
        Int.mul_assoc xa xc yb, Int.mul_comm xc yb, ← Int.mul_assoc xa yb xc]
  have e2 : xb * yc * xd * yd = xb * yd * xd * yc := by
    rw [Int.mul_assoc xb yc xd, Int.mul_comm yc xd, ← Int.mul_assoc xb xd yc,
        Int.mul_assoc (xb * xd) yc yd, Int.mul_comm yc yd, ← Int.mul_assoc (xb * xd) yd yc,
        Int.mul_assoc xb xd yd, Int.mul_comm xd yd, ← Int.mul_assoc xb yd xd]
  have e3 : xa * ya * xd * yd = xa * xd * ya * yd := by
    rw [Int.mul_assoc xa ya xd, Int.mul_comm ya xd, ← Int.mul_assoc xa xd ya]
  have e4 : xb * yc * xc * yb = xb * xc * yb * yc := by
    rw [Int.mul_assoc xb yc xc, Int.mul_comm yc xc, ← Int.mul_assoc xb xc yc,
        Int.mul_assoc (xb * xc) yc yb, Int.mul_comm yc yb, ← Int.mul_assoc (xb * xc) yb yc]
  have e5 : xa * yb * xd * yc = xa * xd * yb * yc := by
    rw [Int.mul_assoc xa yb xd, Int.mul_comm yb xd, ← Int.mul_assoc xa xd yb]
  have e6 : xb * yd * xc * ya = xb * xc * ya * yd := by
    rw [Int.mul_assoc xb yd xc, Int.mul_comm yd xc, ← Int.mul_assoc xb xc yd,
        Int.mul_assoc (xb * xc) yd ya, Int.mul_comm yd ya, ← Int.mul_assoc (xb * xc) ya yd]
  omega

/-- Exact Cayley-Hamilton / Frobenius Characteristic Equation: pi^2 - Tr(pi)*pi + det(pi)*I = 0. -/
theorem cayley_hamilton (pi : Mat2) :
    add (sub (mul pi pi) (smul (tr pi) pi)) (smul (det pi) id) = zero := by
  cases pi with | mk a b c d =>
  simp only [add, sub, mul, smul, tr, det, id, zero, Mat2.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [Int.add_mul, Int.mul_comm d a]; omega
  · rw [Int.add_mul, Int.mul_comm a b, Int.mul_comm d b]; omega
  · rw [Int.add_mul, Int.mul_comm a c, Int.mul_comm d c]; omega
  · rw [Int.add_mul, Int.mul_comm c b, Int.mul_comm a d]; omega

/-- Schoof form of Frobenius characteristic equation: pi^2 + p*I = t*pi where t = Tr(pi), p = det(pi). -/
theorem frobenius_schoof_eq (pi : Mat2) :
    add (mul pi pi) (smul (det pi) id) = smul (tr pi) pi := by
  have h := cayley_hamilton pi
  cases pi with | mk a b c d =>
  simp only [add, sub, mul, smul, tr, det, id, zero, Mat2.mk.injEq] at h ⊢
  omega

/-- Exact group order formula #E(F_p) = det(I - pi) = p + 1 - t. -/
theorem det_id_sub_frobenius (pi : Mat2) :
    det (sub id pi) = det pi + 1 - tr pi := by
  cases pi with | mk a b c d =>
  simp only [det, sub, id, tr]
  have h : (1 - a) * (1 - d) = 1 - a - d + a * d := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
  have h2 : (0 - b) * (0 - c) = b * c := by
    simp [Int.neg_mul_neg]
  omega

/-- Dual Frobenius endomorphism pi_bar = adj(pi) = t*I - pi. -/
theorem dual_frobenius_eq (pi : Mat2) :
    adj pi = sub (smul (tr pi) id) pi := by
  cases pi; simp [adj, sub, smul, tr, id]; omega

theorem frobenius_add_dual (pi : Mat2) :
    add pi (adj pi) = smul (tr pi) id := by
  cases pi; simp [add, adj, smul, tr, id]; omega

theorem frobenius_mul_dual (pi : Mat2) :
    mul pi (adj pi) = smul (det pi) id := by
  cases pi with | mk a b c d =>
  simp only [mul, adj, smul, det, id, Mat2.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [Int.mul_neg, Int.mul_comm b c]; omega
  · rw [Int.mul_neg, Int.mul_comm a b]; omega
  · rw [Int.mul_neg, Int.mul_comm d c]; omega
  · rw [Int.mul_neg, Int.mul_comm d a, Int.mul_comm c b]; omega

theorem dual_frobenius_tr (pi : Mat2) : tr (adj pi) = tr pi := by
  cases pi; simp [tr, adj]; omega

theorem dual_frobenius_det (pi : Mat2) : det (adj pi) = det pi := by
  cases pi with | mk a b c d =>
  simp only [det, adj]
  rw [Int.neg_mul_neg, Int.mul_comm d a, Int.mul_comm b c]

/-- Frobenius power recurrence: pi^{n+2} + det(pi)*pi^n = tr(pi)*pi^{n+1}. -/
theorem frobenius_pow_recurrence (pi : Mat2) (n : Nat) :
    add (pow pi (n + 2)) (smul (det pi) (pow pi n)) = smul (tr pi) (pow pi (n + 1)) := by
  have hch := frobenius_schoof_eq pi
  have hpow : pow pi (n + 2) = mul (mul pi pi) (pow pi n) := by
    simp [pow, mul_assoc]
  have hpow1 : pow pi (n + 1) = mul pi (pow pi n) := rfl
  rw [hpow, hpow1]
  have hmul_add : ∀ A B C : Mat2, mul (add A B) C = add (mul A C) (mul B C) := by
    intro A B C
    cases A; cases B; cases C
    simp only [mul, add, Mat2.mk.injEq]
    refine ⟨?_, ?_, ?_, ?_⟩ <;> (rw [Int.add_mul, Int.add_mul]; omega)
  have hsmul_mul : ∀ s : Int, ∀ A B : Mat2, mul (smul s A) B = smul s (mul A B) := by
    intro s A B
    cases A; cases B
    simp only [mul, smul, Mat2.mk.injEq]
    refine ⟨?_, ?_, ?_, ?_⟩ <;> (rw [Int.mul_add, Int.mul_assoc, Int.mul_assoc])
  calc add (mul (mul pi pi) (pow pi n)) (smul (det pi) (pow pi n))
      = add (mul (mul pi pi) (pow pi n)) (mul (smul (det pi) id) (pow pi n)) := by
          rw [hsmul_mul, id_mul]
    _ = mul (add (mul pi pi) (smul (det pi) id)) (pow pi n) := (hmul_add _ _ _).symm
    _ = mul (smul (tr pi) pi) (pow pi n) := by rw [hch]
    _ = smul (tr pi) (mul pi (pow pi n)) := hsmul_mul _ _ _

/-- Upper-triangular (Elkies eigenspace basis) matrix has exact trace and determinant. -/
theorem upper_tri_tr (l1 l2 u : Int) : tr ⟨l1, u, 0, l2⟩ = l1 + l2 := rfl

theorem upper_tri_det (l1 l2 u : Int) : det ⟨l1, u, 0, l2⟩ = l1 * l2 := by
  simp [det]

end Mat2

-- ============================================================================
-- Section 2: Elkies Eigenvalue Vieta, Discriminant & ell=3 Obstruction
-- ============================================================================

/-- Exact quadratic factorization from Vieta relations. -/
theorem vieta_char_poly_factor (x l1 l2 t p : Int)
    (hsum : l1 + l2 = t) (hprod : l1 * l2 = p) :
    (x - l1) * (x - l2) = x * x - t * x + p := by
  rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, ← hsum, ← hprod, Int.add_mul, Int.mul_comm l2 x]
  omega

/-- First Elkies eigenvalue is a root of the Frobenius characteristic polynomial. -/
theorem elkies_lam1_is_root (l1 l2 t p : Int)
    (hsum : l1 + l2 = t) (hprod : l1 * l2 = p) :
    l1 * l1 - t * l1 + p = 0 := by
  have h := vieta_char_poly_factor l1 l1 l2 t p hsum hprod
  have hz : (l1 - l1) * (l1 - l2) = 0 := by simp
  omega

/-- Second Elkies eigenvalue is a root of the Frobenius characteristic polynomial. -/
theorem elkies_lam2_is_root (l1 l2 t p : Int)
    (hsum : l1 + l2 = t) (hprod : l1 * l2 = p) :
    l2 * l2 - t * l2 + p = 0 := by
  have h := vieta_char_poly_factor l2 l1 l2 t p hsum hprod
  have hz : (l2 - l1) * (l2 - l2) = 0 := by simp
  omega

/-- Exact Elkies discriminant identity: (lambda_1 - lambda_2)^2 = t^2 - 4*p. -/
theorem elkies_discriminant_eq (l1 l2 t p : Int)
    (hsum : l1 + l2 = t) (hprod : l1 * l2 = p) :
    (l1 - l2) * (l1 - l2) = t * t - 4 * p := by
  rw [← hsum, ← hprod, Int.sub_mul, Int.mul_sub, Int.mul_sub,
      Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm l2 l1]
  omega

/-- Modular Elkies discriminant identity mod ell. -/
theorem elkies_discriminant_mod (l1 l2 t p ell : Int)
    (hsum : (l1 + l2) % ell = t % ell)
    (hprod : (l1 * l2) % ell = p % ell) :
    ((l1 - l2) * (l1 - l2)) % ell = (t * t - 4 * p) % ell := by
  have h1 : (l1 - l2) * (l1 - l2) = (l1 + l2) * (l1 + l2) - 4 * (l1 * l2) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub,
        Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm l2 l1]
    omega
  rw [h1]
  have hsq : ((l1 + l2) * (l1 + l2)) % ell = (t * t) % ell := by
    rw [Int.mul_emod, hsum, ← Int.mul_emod]
  have h4 : (4 * (l1 * l2)) % ell = (4 * p) % ell := by
    rw [Int.mul_emod, hprod, ← Int.mul_emod]
  rw [Int.sub_emod, hsq, h4, ← Int.sub_emod]

/-- Completing the square for the Frobenius characteristic polynomial: 4*(lam^2 - t*lam + p) = (2*lam - t)^2 - (t^2 - 4*p). -/
theorem frobenius_complete_square (lam t p : Int) :
    4 * (lam * lam - t * lam + p) = (2 * lam - t) * (2 * lam - t) - (t * t - 4 * p) := by
  have h1 : (2 * lam - t) * (2 * lam - t) = 4 * (lam * lam) - 4 * (t * lam) + t * t := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm t (2 * lam)]
    have ha : 2 * lam * (2 * lam) = 4 * (lam * lam) := by
      rw [Int.mul_assoc, Int.mul_comm lam (2 * lam), Int.mul_assoc, ← Int.mul_assoc 2 2]
      omega
    have hb : 2 * lam * t = 2 * (t * lam) := by
      rw [Int.mul_assoc, Int.mul_comm lam t]
    omega
  rw [h1, Int.mul_add, Int.mul_sub]
  omega

/-- Atkin non-splitting obstruction: if t^2 - 4*p is not a square mod ell (ell > 0), then
    no lambda in Z satisfies lambda^2 - t*lambda + p == 0 mod ell. -/
theorem atkin_no_eigenvalue_mod (t p ell : Int) (hell : 0 < ell)
    (h_non_qr : ∀ r : Int, (r * r) % ell ≠ (t * t - 4 * p) % ell) :
    ∀ lam : Int, (lam * lam - t * lam + p) % ell ≠ 0 := by
  intro lam hzero
  have hcs := frobenius_complete_square lam t p
  have h4z : (4 * (lam * lam - t * lam + p)) % ell = 0 := by
    rw [Int.mul_emod, hzero, Int.mul_zero, Int.zero_emod]
  rw [hcs] at h4z
  have heq : ((2 * lam - t) * (2 * lam - t)) % ell = (t * t - 4 * p) % ell := by
    have hsub : (((2 * lam - t) * (2 * lam - t)) % ell - (t * t - 4 * p) % ell) % ell = 0 := by
      rw [← Int.sub_emod]; exact h4z
    have ha0 := Int.emod_nonneg ((2 * lam - t) * (2 * lam - t)) (Int.ne_of_gt hell)
    have ha1 := Int.emod_lt_of_pos ((2 * lam - t) * (2 * lam - t)) hell
    have hb0 := Int.emod_nonneg (t * t - 4 * p) (Int.ne_of_gt hell)
    have hb1 := Int.emod_lt_of_pos (t * t - 4 * p) hell
    have hdvd : ell ∣ (((2 * lam - t) * (2 * lam - t)) % ell - (t * t - 4 * p) % ell) :=
      Int.dvd_of_emod_eq_zero hsub
    rcases hdvd with ⟨q, hq⟩
    have hq0 : q = 0 := by
      by_cases h1 : q ≥ 1
      · have := Int.mul_le_mul_of_nonneg_left h1 (by omega : 0 ≤ ell); omega
      · by_cases h2 : q ≤ -1
        · have := Int.mul_le_mul_of_nonneg_left h2 (by omega : 0 ≤ ell); omega
        · omega
    rw [hq0, Int.mul_zero] at hq
    omega
  exact h_non_qr (2 * lam - t) heq

/-- Conjugate Elkies eigenvalue recovery: lambda_2 = t - lambda_1. -/
theorem elkies_conjugate_eigenvalue (l1 l2 t : Int) (hsum : l1 + l2 = t) :
    l2 = t - l1 := by omega

/-- Second power sum of Elkies eigenvalues: l1^2 + l2^2 = t^2 - 2*p. -/
theorem elkies_power_sum_2 (l1 l2 t p : Int)
    (hsum : l1 + l2 = t) (hprod : l1 * l2 = p) :
    l1 * l1 + l2 * l2 = t * t - 2 * p := by
  rw [← hsum, ← hprod, Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm l2 l1]
  omega

/-- Third power sum of Elkies eigenvalues: l1^3 + l2^3 = t^3 - 3*p*t. -/
theorem elkies_power_sum_3 (l1 l2 t p : Int)
    (hsum : l1 + l2 = t) (hprod : l1 * l2 = p) :
    l1 * l1 * l1 + l2 * l2 * l2 = t * t * t - 3 * p * t := by
  have h2 := elkies_power_sum_2 l1 l2 t p hsum hprod
  have hfac : l1 * l1 * l1 + l2 * l2 * l2 = (l1 + l2) * (l1 * l1 + l2 * l2 - l1 * l2) := by
    rw [Int.add_mul, Int.mul_sub, Int.mul_sub, Int.mul_add, Int.mul_add]
    have e1 : l1 * (l1 * l1) = l1 * l1 * l1 := (Int.mul_assoc l1 l1 l1).symm
    have e2 : l2 * (l2 * l2) = l2 * l2 * l2 := (Int.mul_assoc l2 l2 l2).symm
    have e3 : l1 * (l2 * l2) = l2 * (l1 * l2) := by
      rw [← Int.mul_assoc, Int.mul_comm l1 l2, Int.mul_assoc, Int.mul_comm l2 l1]
    have e4 : l2 * (l1 * l1) = l1 * (l1 * l2) := by
      rw [← Int.mul_assoc, Int.mul_comm l2 l1, Int.mul_assoc, Int.mul_comm l2 l1]
    omega
  rw [hfac, hsum, h2, hprod, Int.mul_sub, Int.mul_sub]
  have ha : t * (t * t) = t * t * t := (Int.mul_assoc t t t).symm
  have hb : t * (2 * p) = 2 * p * t := by
    rw [Int.mul_comm t (2 * p)]
  have hc : t * p = p * t := Int.mul_comm t p
  have hd : 3 * p * t = 2 * p * t + p * t := by
    rw [Int.mul_assoc 3 p t, Int.mul_assoc 2 p t]; omega
  omega

/-- Group order factorization via Elkies eigenvalues: p + 1 - t = (1 - l1)*(1 - l2). -/
theorem group_order_via_eigenvalues (l1 l2 t p : Int)
    (hsum : l1 + l2 = t) (hprod : l1 * l2 = p) :
    p + 1 - t = (1 - l1) * (1 - l2) := by
  rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, ← hsum, ← hprod]
  omega

/-- Modular group order divisibility when 1 is a Frobenius eigenvalue mod ell. -/
theorem eigenvalue_one_implies_ell_dvd_order (l1 l2 t p ell : Int)
    (hsum : (l1 + l2) % ell = t % ell)
    (hprod : (l1 * l2) % ell = p % ell)
    (h1 : l1 % ell = 1 % ell) :
    (p + 1 - t) % ell = 0 := by
  have hord : (p + 1 - t) % ell = ((1 - l1) * (1 - l2)) % ell := by
    have hcalc : (1 - l1) * (1 - l2) = l1 * l2 + 1 - (l1 + l2) := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
    rw [hcalc]
    calc (p + 1 - t) % ell
        = ((p + 1) % ell - t % ell) % ell := Int.sub_emod _ _ _
      _ = ((p % ell + 1 % ell) % ell - t % ell) % ell := by rw [Int.add_emod]
      _ = ((l1 * l2 % ell + 1 % ell) % ell - (l1 + l2) % ell) % ell := by rw [← hprod, ← hsum]
      _ = ((l1 * l2 + 1) % ell - (l1 + l2) % ell) % ell := by rw [← Int.add_emod]
      _ = (l1 * l2 + 1 - (l1 + l2)) % ell := (Int.sub_emod _ _ _).symm
  rw [hord, Int.mul_emod, Int.sub_emod, h1, Int.sub_self, Int.zero_emod, Int.zero_mul, Int.zero_emod]

/-- SEA eigenvalue-to-trace recovery formula: if lam * inv_lam == 1 mod ell and lam^2 - t*lam + p == 0 mod ell,
    then t == (lam + p * inv_lam) mod ell. -/
theorem sea_eigenvalue_recovers_trace (lam inv_lam t p ell : Int)
    (hinv : (lam * inv_lam) % ell = 1 % ell)
    (hroot : (lam * lam - t * lam + p) % ell = 0) :
    t % ell = (lam + p * inv_lam) % ell := by
  have h1 : ((lam * lam - t * lam + p) * inv_lam) % ell = 0 := by
    rw [Int.mul_emod, hroot, Int.zero_mul, Int.zero_emod]
  have hexp : (lam * lam - t * lam + p) * inv_lam
            = lam * (lam * inv_lam) - t * (lam * inv_lam) + p * inv_lam := by
    rw [Int.add_mul, Int.sub_mul, Int.mul_assoc, Int.mul_assoc]
  rw [hexp] at h1
  have h2 : (lam * (lam * inv_lam) - t * (lam * inv_lam) + p * inv_lam) % ell
          = (lam - t + p * inv_lam) % ell := by
    rw [Int.add_emod, Int.sub_emod, Int.mul_emod lam, Int.mul_emod t, hinv,
        ← Int.mul_emod lam 1, ← Int.mul_emod t 1, Int.mul_one, Int.mul_one,
        ← Int.sub_emod, ← Int.add_emod]
  rw [h2] at h1
  have h3 : (t + (lam - t + p * inv_lam)) % ell = (lam + p * inv_lam) % ell := by
    congr 1; omega
  rw [← h3, Int.add_emod, h1, Int.add_zero, Int.emod_emod]

/-- Distinctness of Elkies eigenvalues iff discriminant is nonzero mod ell. -/
theorem elkies_distinct_iff_disc_ne_zero (l1 l2 t p : Int)
    (hsum : l1 + l2 = t) (hprod : l1 * l2 = p) :
    l1 ≠ l2 ↔ t * t - 4 * p ≠ 0 := by
  rw [← elkies_discriminant_eq l1 l2 t p hsum hprod]
  constructor
  · intro hne hzero
    rcases Int.mul_eq_zero.mp hzero with h | h <;> exact hne (by omega)
  · intro hne heq
    apply hne
    rw [heq]; simp

/-- Exact ell=3 Prime-Order Non-Elkies Obstruction:
    Whenever ell=3 is an Elkies prime (t^2 - 4*p == 1 mod 3) with 3 not dividing p,
    necessarily 3 divides #E(F_p) = p + 1 - t! Hence NO prime-order curve with N > 3 has ell=3 Elkies. -/
theorem ell3_elkies_forces_three_dvd_order (p t : Int)
    (hp : p % 3 ≠ 0) (helk : (t * t - 4 * p) % 3 = 1) :
    (p + 1 - t) % 3 = 0 := by
  have hpm : p % 3 = 1 ∨ p % 3 = 2 := by omega
  have htm : t % 3 = 0 ∨ t % 3 = 1 ∨ t % 3 = 2 := by omega
  have hsq : (t * t) % 3 = ((t % 3) * (t % 3)) % 3 := Int.mul_emod t t 3
  have hd : (t * t - 4 * p) % 3 = ((t % 3) * (t % 3) - 4 * (p % 3)) % 3 := by
    calc (t * t - 4 * p) % 3
        = ((t * t) % 3 - (4 * p) % 3) % 3 := Int.sub_emod _ _ _
      _ = (((t % 3) * (t % 3)) % 3 - (4 % 3 * (p % 3)) % 3) % 3 := by rw [hsq, Int.mul_emod 4 p 3]
      _ = (((t % 3) * (t % 3)) % 3 - (4 * (p % 3)) % 3) % 3 := by
            have h4p : (4 % 3 * (p % 3)) % 3 = (4 * (p % 3)) % 3 := by
              rw [Int.mul_emod 4 (p % 3) 3, Int.emod_emod]
            rw [h4p]
      _ = ((t % 3) * (t % 3) - 4 * (p % 3)) % 3 := (Int.sub_emod _ _ _).symm
  rw [hd] at helk
  rcases hpm with hp1 | hp2
  · rcases htm with ht0 | ht1 | ht2
    · rw [hp1, ht0] at helk; omega
    · rw [hp1, ht1] at helk; omega
    · rw [hp1, ht2] at helk; omega
  · rcases htm with ht0 | ht1 | ht2
    · rw [hp2, ht0] at helk; omega
    · rw [hp2, ht1] at helk; omega
    · rw [hp2, ht2] at helk; omega

/-- Corollary: If #E(F_p) = p + 1 - t is not divisible by 3 and 3 does not divide p,
    then ell = 3 is NEVER Elkies (t^2 - 4*p != 1 mod 3). -/
theorem prime_order_ell3_never_elkies (p t : Int)
    (hp : p % 3 ≠ 0) (hord : (p + 1 - t) % 3 ≠ 0) :
    (t * t - 4 * p) % 3 ≠ 1 := by
  intro helk
  exact hord (ell3_elkies_forces_three_dvd_order p t hp helk)

/-- Contrast: ell = 5 DOES admit Elkies prime-order curves (e.g. p == 2 mod 5, t == 2 mod 5). -/
theorem ell5_elkies_compatible_witness :
    ((2 * 2 - 4 * 2 : Int) % 5 = 1) ∧ ((2 + 1 - 2 : Int) % 5 ≠ 0) := by decide

/-- Contrast: ell = 7 DOES admit Elkies prime-order curves (e.g. p == 6 mod 7, t == 5 mod 7). -/
theorem ell7_elkies_compatible_witness :
    ((5 * 5 - 4 * 6 : Int) % 7 = 1) ∧ ((6 + 1 - 5 : Int) % 7 ≠ 0) := by decide

-- ============================================================================
-- Section 3: Exact Hasse-CRT Uniqueness & Schoof Point-Counting Soundness
-- ============================================================================

/-- Exact Hasse-CRT Uniqueness Theorem:
    If |t1| <= B, |t2| <= B, M > 2*B, and M | (t1 - t2), then t1 = t2.
    This is WHY Schoof uniquely determines the Frobenius trace t from residues mod small primes! -/
theorem hasse_crt_uniqueness (t1 t2 B M : Int)
    (h1_lo : -B ≤ t1) (h1_hi : t1 ≤ B)
    (h2_lo : -B ≤ t2) (h2_hi : t2 ≤ B)
    (hM : 2 * B < M)
    (hdvd : M ∣ (t1 - t2)) :
    t1 = t2 := by
  rcases hdvd with ⟨k, hk⟩
  have hdiff_lo : -M < t1 - t2 := by omega
  have hdiff_hi : t1 - t2 < M := by omega
  have hMpos : 0 < M := by omega
  have hk0 : k = 0 := by
    by_cases hgt : 1 ≤ k
    · have hmk : M * 1 ≤ M * k := Int.mul_le_mul_of_nonneg_left hgt (by omega)
      omega
    · by_cases hlt : k ≤ -1
      · have hmk : M * k ≤ M * (-1) := Int.mul_le_mul_of_nonneg_left hlt (by omega)
        omega
      · omega
  rw [hk0, Int.mul_zero] at hk
  omega

/-- Congruence form of Hasse-CRT Uniqueness using Int.emod. -/
theorem hasse_crt_uniqueness_emod (t1 t2 B M : Int)
    (h1_lo : -B ≤ t1) (h1_hi : t1 ≤ B)
    (h2_lo : -B ≤ t2) (h2_hi : t2 ≤ B)
    (hM : 2 * B < M)
    (hmod : t1 % M = t2 % M) :
    t1 = t2 := by
  apply hasse_crt_uniqueness t1 t2 B M h1_lo h1_hi h2_lo h2_hi hM
  have hsub : (t1 - t2) % M = 0 := by
    rw [Int.sub_emod, hmod, Int.sub_self, Int.zero_emod]
  exact Int.dvd_of_emod_eq_zero hsub

/-- Centered CRT lift function mapping [0, M) into (-M/2, M/2]. -/
def centeredLift (r M : Int) : Int :=
  if 2 * r > M then r - M else r

/-- Exact Centered-Lift Recovery: for any t in [-B, B] with 2*B < M, centeredLift (t % M) M = t. -/
theorem centeredLift_recovers_trace (t B M : Int)
    (hlo : -B ≤ t) (hhi : t ≤ B) (hM : 2 * B < M) :
    centeredLift (t % M) M = t := by
  have hMpos : 0 < M := by omega
  unfold centeredLift
  by_cases ht : 0 ≤ t
  · have hmod : t % M = t := Int.emod_eq_of_lt ht (by omega)
    rw [hmod]
    have hle : ¬ (2 * t > M) := by omega
    simp [hle]
  · have htneg : t < 0 := by omega
    have htm : 0 ≤ t + M := by omega
    have htm_lt : t + M < M := by omega
    have hmod : t % M = t + M := by
      calc t % M = (t + M) % M := by rw [Int.add_emod_right]
        _ = t + M := Int.emod_eq_of_lt htm htm_lt
    rw [hmod]
    have hgt : 2 * (t + M) > M := by omega
    simp [hgt]

theorem centeredLift_mod_eq (r M : Int) :
    centeredLift r M % M = r % M := by
  unfold centeredLift
  split
  · rw [Int.sub_emod_right]
  · rfl

theorem centeredLift_in_range (r M : Int) (h0 : 0 ≤ r) (hr : r < M) :
    -M < 2 * centeredLift r M ∧ 2 * centeredLift r M ≤ M := by
  unfold centeredLift
  split <;> omega

/-- Constructive extended Euclidean algorithm on Nat returning Bezout coefficients (s, t)
    with (Nat.gcd a b : Int) = a * s + b * t. -/
def egcdNat : Nat → Nat → Int × Int
  | 0, _ => (0, 1)
  | a + 1, b =>
    let (s', t') := egcdNat (b % (a + 1)) (a + 1)
    (t' - (b / (a + 1) : Nat) * s', s')
termination_by a _ => a
decreasing_by
  exact Nat.mod_lt b (Nat.succ_pos a)

theorem egcdNat_spec (a b : Nat) :
    (Nat.gcd a b : Int) = (a : Int) * (egcdNat a b).1 + (b : Int) * (egcdNat a b).2 := by
  match a with
  | 0 =>
    simp [egcdNat]
  | a + 1 =>
    have ih := egcdNat_spec (b % (a + 1)) (a + 1)
    unfold egcdNat
    rw [Nat.gcd_rec (a + 1) b]
    dsimp only
    have hdiv : (b : Int) = ((a + 1 : Nat) : Int) * ((b / (a + 1) : Nat) : Int)
                          + ((b % (a + 1) : Nat) : Int) := by
      have hnat : b = (a + 1) * (b / (a + 1)) + b % (a + 1) := (Nat.div_add_mod b (a + 1)).symm
      omega
    rw [ih, Int.mul_sub]
    have h1 : ((a + 1 : Nat) : Int) * (((b / (a + 1) : Nat) : Int) * (egcdNat (b % (a + 1)) (a + 1)).1)
            = (((a + 1 : Nat) : Int) * ((b / (a + 1) : Nat) : Int)) * (egcdNat (b % (a + 1)) (a + 1)).1 :=
      (Int.mul_assoc _ _ _).symm
    have h2 : (b : Int) * (egcdNat (b % (a + 1)) (a + 1)).1
            = (((a + 1 : Nat) : Int) * ((b / (a + 1) : Nat) : Int)) * (egcdNat (b % (a + 1)) (a + 1)).1
              + ((b % (a + 1) : Nat) : Int) * (egcdNat (b % (a + 1)) (a + 1)).1 := by
      conv => lhs; rw [hdiv]
      exact Int.add_mul _ _ _
    omega
termination_by a
decreasing_by
  exact Nat.mod_lt b (Nat.succ_pos a)

/-- Coprime product divisibility for Int via constructive Bezout identity. -/
theorem int_coprime_mul_dvd {m1 m2 : Nat} {d : Int}
    (hcop : Nat.Coprime m1 m2)
    (h1 : (m1 : Int) ∣ d) (h2 : (m2 : Int) ∣ d) :
    ((m1 * m2 : Nat) : Int) ∣ d := by
  rcases h1 with ⟨k1, hk1⟩
  rcases h2 with ⟨k2, hk2⟩
  let s := (egcdNat m1 m2).1
  let t := (egcdNat m1 m2).2
  have hbez : (1 : Int) = (m1 : Int) * s + (m2 : Int) * t := by
    have hg := egcdNat_spec m1 m2
    rw [hcop.gcd_eq_one] at hg
    simpa [s, t] using hg
  refine ⟨k2 * s + k1 * t, ?_⟩
  have hcast : ((m1 * m2 : Nat) : Int) = (m1 : Int) * (m2 : Int) := by simp
  rw [hcast]
  calc d = d * 1 := (Int.mul_one d).symm
    _ = d * ((m1 : Int) * s + (m2 : Int) * t) := by rw [← hbez]
    _ = d * ((m1 : Int) * s) + d * ((m2 : Int) * t) := Int.mul_add _ _ _
    _ = ((m2 : Int) * k2) * ((m1 : Int) * s)
        + ((m1 : Int) * k1) * ((m2 : Int) * t) := by
          conv => lhs; arg 1; rw [hk2]
          conv => lhs; arg 2; rw [hk1]
    _ = (m1 : Int) * (m2 : Int) * (k2 * s)
        + (m1 : Int) * (m2 : Int) * (k1 * t) := by
          congr 1
          · calc (m2 : Int) * k2 * ((m1 : Int) * s)
                = (m2 : Int) * (k2 * ((m1 : Int) * s)) := Int.mul_assoc _ _ _
              _ = (m2 : Int) * ((m1 : Int) * (k2 * s)) := by
                    rw [← Int.mul_assoc k2 (m1 : Int) s, Int.mul_comm k2 (m1 : Int), Int.mul_assoc]
              _ = ((m2 : Int) * (m1 : Int)) * (k2 * s) := (Int.mul_assoc _ _ _).symm
              _ = (m1 : Int) * (m2 : Int) * (k2 * s) := by rw [Int.mul_comm (m2 : Int) (m1 : Int)]
          · calc (m1 : Int) * k1 * ((m2 : Int) * t)
                = (m1 : Int) * (k1 * ((m2 : Int) * t)) := Int.mul_assoc _ _ _
              _ = (m1 : Int) * ((m2 : Int) * (k1 * t)) := by
                    rw [← Int.mul_assoc k1 (m2 : Int) t, Int.mul_comm k1 (m2 : Int), Int.mul_assoc]
              _ = (m1 : Int) * (m2 : Int) * (k1 * t) := (Int.mul_assoc _ _ _).symm
    _ = (m1 : Int) * (m2 : Int) * (k2 * s + k1 * t) :=
          (Int.mul_add _ _ _).symm

/-- Product of a list of natural moduli (e.g., Schoof prime list [2, 3, 5, ...]). -/
def listProd : List Nat → Nat
  | [] => 1
  | a :: l => a * listProd l

theorem listProd_nil : listProd [] = 1 := rfl
theorem listProd_cons (a : Nat) (l : List Nat) : listProd (a :: l) = a * listProd l := rfl

theorem listProd_pos (l : List Nat) (h : ∀ m ∈ l, 0 < m) : 0 < listProd l := by
  induction l with
  | nil => simp [listProd]
  | cons a tl ih =>
    simp only [listProd]
    exact Nat.mul_pos (h a (by simp)) (ih (fun m hm => h m (by simp [hm])))

theorem coprime_listProd_of_forall {a : Nat} {l : List Nat}
    (h : ∀ m ∈ l, Nat.Coprime a m) : Nat.Coprime a (listProd l) := by
  induction l with
  | nil => simp [listProd, Nat.Coprime]
  | cons b tl ih =>
    simp only [listProd]
    exact Nat.Coprime.mul_right (h b (by simp)) (ih (fun m hm => h m (by simp [hm])))

/-- Pairwise coprimality predicate on a list of moduli. -/
def PairwiseCoprime : List Nat → Prop
  | [] => True
  | a :: l => (∀ m ∈ l, Nat.Coprime a m) ∧ PairwiseCoprime l

/-- Inductive CRT Divisibility: if pairwise-coprime moduli all divide d, then their product divides d. -/
theorem listProd_dvd_of_forall_dvd (l : List Nat) (d : Int)
    (hpc : PairwiseCoprime l) (hdvd : ∀ m ∈ l, (m : Int) ∣ d) :
    (listProd l : Int) ∣ d := by
  induction l with
  | nil => simp [listProd]
  | cons a tl ih =>
    rcases hpc with ⟨ha_cop, htl_pc⟩
    have ha_dvd : (a : Int) ∣ d := hdvd a (by simp)
    have htl_dvd : (listProd tl : Int) ∣ d := ih htl_pc (fun m hm => hdvd m (by simp [hm]))
    have hcop : Nat.Coprime a (listProd tl) := coprime_listProd_of_forall ha_cop
    simpa [listProd] using int_coprime_mul_dvd hcop ha_dvd htl_dvd

/-- Full Schoof-CRT Multi-Prime Uniqueness Theorem:
    Two traces t1, t2 in [-B, B] agreeing modulo every prime ell in a pairwise-coprime list L
    with prod(L) > 2*B MUST be identical, and hence determine identical curve order #E = p + 1 - t. -/
theorem schoof_crt_uniqueness (t1 t2 B p : Int) (L : List Nat)
    (h1_lo : -B ≤ t1) (h1_hi : t1 ≤ B)
    (h2_lo : -B ≤ t2) (h2_hi : t2 ≤ B)
    (hpc : PairwiseCoprime L)
    (hprod : 2 * B < (listProd L : Int))
    (hres : ∀ ell ∈ L, t1 % (ell : Int) = t2 % (ell : Int)) :
    t1 = t2 ∧ p + 1 - t1 = p + 1 - t2 := by
  have hdvd : (listProd L : Int) ∣ (t1 - t2) := by
    apply listProd_dvd_of_forall_dvd L (t1 - t2) hpc
    intro ell hell
    have hsub : (t1 - t2) % (ell : Int) = 0 := by
      rw [Int.sub_emod, hres ell hell, Int.sub_self, Int.zero_emod]
    exact Int.dvd_of_emod_eq_zero hsub
  have ht : t1 = t2 := hasse_crt_uniqueness t1 t2 B (listProd L) h1_lo h1_hi h2_lo h2_hi hprod hdvd
  exact ⟨ht, by rw [ht]⟩

/-- Hasse-interval specialization: |t1|, |t2| <= 2*s with prod(L) > 4*s implies unique t and #E(F_p). -/
theorem schoof_hasse_interval_uniqueness (t1 t2 s p : Int) (L : List Nat)
    (h1_lo : -(2 * s) ≤ t1) (h1_hi : t1 ≤ 2 * s)
    (h2_lo : -(2 * s) ≤ t2) (h2_hi : t2 ≤ 2 * s)
    (hpc : PairwiseCoprime L)
    (hprod : 4 * s < (listProd L : Int))
    (hres : ∀ ell ∈ L, t1 % (ell : Int) = t2 % (ell : Int)) :
    t1 = t2 ∧ p + 1 - t1 = p + 1 - t2 :=
  schoof_crt_uniqueness t1 t2 (2 * s) p L h1_lo h1_hi h2_lo h2_hi hpc (by omega) hres

/-- Concrete Wave 83C Schoof primorial witness for <= 24b curves: 2*3*5*7*11*13 = 30030 > 4*4096. -/
theorem schoof_primorial_13_covers_24b :
    listProd [2, 3, 5, 7, 11, 13] = 30030 ∧ 4 * 4096 < listProd [2, 3, 5, 7, 11, 13] := by
  decide

/-- Concrete Wave 83C Schoof primorial witness for <= 33b curves: 2*3*5*7*11*13*17 = 510510 > 4*127627. -/
theorem schoof_primorial_17_covers_33b :
    listProd [2, 3, 5, 7, 11, 13, 17] = 510510 ∧ 4 * 127627 < listProd [2, 3, 5, 7, 11, 13, 17] := by
  decide

/-- Pairwise coprimality of the Wave 83C Schoof prime set [2, 3, 5, 7, 11, 13, 17]. -/
theorem schoof_primes_pairwise_coprime : PairwiseCoprime [2, 3, 5, 7, 11, 13, 17] := by
  simp only [PairwiseCoprime, List.mem_cons, List.not_mem_nil, or_false, forall_eq_or_imp,
             forall_eq, and_true, false_implies, forall_const]
  decide

-- ============================================================================
-- Section 4: Coprime Mod-ell Non-Definability Wall (Constructive Bezout Shift)
-- ============================================================================

/-- Constructive modular inverse of N modulo ell when Nat.Coprime ell N (ell >= 1). -/
def modInvNat (N ell : Nat) : Nat :=
  ((egcdNat ell N).2 % (ell : Int)).toNat

theorem modInvNat_lt {N ell : Nat} (hell : 0 < ell) : modInvNat N ell < ell := by
  unfold modInvNat
  have hpos : (0 : Int) < (ell : Int) := by omega
  have h0 := Int.emod_nonneg (egcdNat ell N).2 (Int.ne_of_gt hpos)
  have hlt := Int.emod_lt_of_pos (egcdNat ell N).2 hpos
  omega

theorem modInvNat_spec {N ell : Nat} (hell : 0 < ell) (hcop : Nat.Coprime ell N) :
    (N * modInvNat N ell) % ell = 1 % ell := by
  have hg := egcdNat_spec ell N
  rw [hcop.gcd_eq_one] at hg
  have hpos : (0 : Int) < (ell : Int) := by omega
  have hnn : 0 ≤ (egcdNat ell N).2 % (ell : Int) :=
    Int.emod_nonneg _ (Int.ne_of_gt hpos)
  have hcast : ((modInvNat N ell : Nat) : Int) = (egcdNat ell N).2 % (ell : Int) := by
    unfold modInvNat
    exact Int.toNat_of_nonneg hnn
  have hint : (((N * modInvNat N ell : Nat) : Int) % (ell : Int)) = (1 : Int) % (ell : Int) := by
    calc (((N * modInvNat N ell : Nat) : Int) % (ell : Int))
        = ((N : Int) * ((egcdNat ell N).2 % (ell : Int))) % (ell : Int) := by
            rw [Int.natCast_mul, hcast]
      _ = ((N : Int) * (egcdNat ell N).2) % (ell : Int) := by
            rw [Int.mul_emod, Int.emod_emod, ← Int.mul_emod]
      _ = ((ell : Int) * (egcdNat ell N).1
           + (N : Int) * (egcdNat ell N).2) % (ell : Int) := by
            rw [Int.add_emod, Int.mul_emod_right, Int.zero_add, Int.emod_emod]
      _ = (1 : Int) % (ell : Int) := by rw [← hg]; simp
  have hint2 : (((N * modInvNat N ell) % ell : Nat) : Int) = ((1 % ell : Nat) : Int) := by
    simpa only [Int.natCast_emod, Int.natCast_one] using hint
  exact Int.ofNat.inj hint2

/-- Constructive shift index j < ell forcing (k + j * N) % ell = r. -/
def bezoutShift (k r N ell : Nat) : Nat :=
  (((r + ell - (k % ell)) % ell) * modInvNat N ell) % ell

theorem bezoutShift_lt (k r N ell : Nat) (hell : 0 < ell) :
    bezoutShift k r N ell < ell :=
  Nat.mod_lt _ hell

/-- Adding any multiple j * N leaves k % N identically unchanged. -/
theorem add_mul_N_preserves_mod_N (k j N : Nat) :
    (k + j * N) % N = k % N := by
  rw [Nat.add_mul_mod_self_right]

theorem bezoutShift_spec (k r N ell : Nat)
    (hell : 0 < ell) (hr : r < ell) (hcop : Nat.Coprime ell N) :
    (k + bezoutShift k r N ell * N) % ell = r := by
  have hinv := modInvNat_spec hell hcop
  have hkm : k % ell < ell := Nat.mod_lt k hell
  let d := (r + ell - k % ell) % ell
  have hd_eq : (k % ell + d) % ell = r := by
    have h1 : k % ell + (r + ell - k % ell) = r + ell := by omega
    calc (k % ell + (r + ell - k % ell) % ell) % ell
        = ((k % ell) % ell + ((r + ell - k % ell) % ell) % ell) % ell := Nat.add_mod _ _ _
      _ = ((k % ell) % ell + (r + ell - k % ell) % ell) % ell := by simp only [Nat.mod_mod]
      _ = (k % ell + (r + ell - k % ell)) % ell := (Nat.add_mod _ _ _).symm
      _ = (r + ell) % ell := by rw [h1]
      _ = r % ell := Nat.add_mod_right r ell
      _ = r := Nat.mod_eq_of_lt hr
  have hprod : (bezoutShift k r N ell * N) % ell = d % ell := by
    unfold bezoutShift
    calc (((d * modInvNat N ell) % ell) * N) % ell
        = ((((d * modInvNat N ell) % ell) % ell) * (N % ell)) % ell := Nat.mul_mod _ _ _
      _ = (((d * modInvNat N ell) % ell) * (N % ell)) % ell := by simp only [Nat.mod_mod]
      _ = (d * modInvNat N ell * N) % ell := (Nat.mul_mod _ _ _).symm
      _ = (d * (N * modInvNat N ell)) % ell := by
            congr 1; rw [Nat.mul_assoc, Nat.mul_comm (modInvNat N ell) N]
      _ = ((d % ell) * ((N * modInvNat N ell) % ell)) % ell := Nat.mul_mod _ _ _
      _ = ((d % ell) * (1 % ell)) % ell := by rw [hinv]
      _ = (d * 1) % ell := (Nat.mul_mod d 1 ell).symm
      _ = d % ell := by rw [Nat.mul_one]
  calc (k + bezoutShift k r N ell * N) % ell
      = (k % ell + (bezoutShift k r N ell * N) % ell) % ell := Nat.add_mod _ _ _
    _ = (k % ell + d % ell) % ell := by rw [hprod]
    _ = ((k % ell) % ell + (d % ell) % ell) % ell := Nat.add_mod _ _ _
    _ = ((k % ell) % ell + d % ell) % ell := by simp only [Nat.mod_mod]
    _ = (k % ell + d) % ell := (Nat.add_mod _ _ _).symm
    _ = r := hd_eq

/-- CORE NEGATIVE THEOREM (Coprime Mod-ell Non-Definability Wall):
    For ANY ell >= 1, N >= 1 with Nat.Coprime ell N, ANY scalar k : Nat, and ANY target
    residue r < ell, there CONSTRUCTIVELY exists j < ell (namely bezoutShift k r N ell)
    such that:
      (1) (k + j * N) % ell = r, AND
      (2) (k + j * N) % N   = k % N.
    Thus k mod ell is NOT well-defined on Z/NZ whenever gcd(ell, N) = 1! -/
theorem coprime_mod_ell_non_definable (k r N ell : Nat)
    (hell : 0 < ell) (hr : r < ell) (hcop : Nat.Coprime ell N) :
    ∃ j < ell, (k + j * N) % ell = r ∧ (k + j * N) % N = k % N :=
  ⟨bezoutShift k r N ell, bezoutShift_lt k r N ell hell,
   bezoutShift_spec k r N ell hell hr hcop, add_mul_N_preserves_mod_N k _ N⟩

/-- Uniqueness of j < ell achieving residue r: j |-> (k + j * N) % ell is INJECTIVE on Fin ell. -/
theorem coprime_shift_injective (k N ell j1 j2 : Nat)
    (hcop : Nat.Coprime ell N) (hj1 : j1 < ell) (hj2 : j2 < ell)
    (heq : (k + j1 * N) % ell = (k + j2 * N) % ell) :
    j1 = j2 := by
  have hell : 0 < ell := Nat.lt_of_le_of_lt (Nat.zero_le j1) hj1
  have hinv := modInvNat_spec hell hcop
  have hmul : ∀ a b : Nat, (k + a * N) % ell = (k + b * N) % ell → a < ell → b < ell → a ≤ b → a = b := by
    intro a b hab ha hb hle
    have hdiff : ((b - a) * N) % ell = 0 := by
      have h1 : (k + b * N) = (k + a * N) + (b - a) * N := by
        rw [Nat.sub_mul]
        have hle2 : a * N ≤ b * N := Nat.mul_le_mul_right N hle
        omega
      rw [h1] at hab
      have h2 : ((k + a * N) % ell + ((b - a) * N) % ell) % ell = (k + a * N) % ell := by
        simpa [Nat.add_mod] using hab.symm
      have hlt1 : (k + a * N) % ell < ell := Nat.mod_lt _ hell
      have hlt2 : ((b - a) * N) % ell < ell := Nat.mod_lt _ hell
      by_cases hsum : (k + a * N) % ell + ((b - a) * N) % ell < ell
      · rw [Nat.mod_eq_of_lt hsum] at h2; omega
      · have hsub : ((k + a * N) % ell + ((b - a) * N) % ell) % ell
                  = (k + a * N) % ell + ((b - a) * N) % ell - ell := by
          have hlt3 : (k + a * N) % ell + ((b - a) * N) % ell - ell < ell := by omega
          have hge3 : ell ≤ (k + a * N) % ell + ((b - a) * N) % ell := by omega
          rw [Nat.mod_eq_sub_mod hge3, Nat.mod_eq_of_lt hlt3]
        omega
    have hba : (b - a) % ell = 0 := by
      calc (b - a) % ell = ((b - a) * 1) % ell := by rw [Nat.mul_one]
        _ = (((b - a) % ell) * (1 % ell)) % ell := Nat.mul_mod _ _ _
        _ = (((b - a) % ell) * ((N * modInvNat N ell) % ell)) % ell := by rw [← hinv]
        _ = ((b - a) * (N * modInvNat N ell)) % ell := (Nat.mul_mod _ _ _).symm
        _ = (((b - a) * N) * modInvNat N ell) % ell := by rw [Nat.mul_assoc]
        _ = ((((b - a) * N) % ell) * (modInvNat N ell % ell)) % ell := Nat.mul_mod _ _ _
        _ = (0 * (modInvNat N ell % ell)) % ell := by rw [hdiff]
        _ = 0 := by simp
    have hlt_ba : b - a < ell := by omega
    rw [Nat.mod_eq_of_lt hlt_ba] at hba
    omega
  rcases Nat.le_total j1 j2 with hle | hle
  · exact hmul j1 j2 heq hj1 hj2 hle
  · exact (hmul j2 j1 heq.symm hj2 hj1 hle).symm

/-- Bijectivity of j |-> (k + j * N) % ell on Fin ell: every residue mod ell occurs with EXACT
    multiplicity 1 across the ell coset representatives k, k+N, ..., k+(ell-1)*N! -/
theorem coprime_shift_unique_exists (k r N ell : Nat)
    (hell : 0 < ell) (hr : r < ell) (hcop : Nat.Coprime ell N) :
    ∃ j, (j < ell ∧ (k + j * N) % ell = r) ∧ ∀ j', (j' < ell ∧ (k + j' * N) % ell = r) → j' = j := by
  rcases coprime_mod_ell_non_definable k r N ell hell hr hcop with ⟨j, hjlt, hjr, _⟩
  refine ⟨j, ⟨hjlt, hjr⟩, ?_⟩
  intro j' ⟨hj'lt, hj'r⟩
  exact coprime_shift_injective k N ell j' j hcop hj'lt hjlt (hj'r.trans hjr.symm)

/-- Zero-Information Invariance Corollary:
    ANY function f : Nat -> alpha factoring through Z/NZ (i.e. depending ONLY on Q = [k]G)
    assigns the EXACT SAME value to scalars realizing ANY two distinct residues r1, r2 mod ell! -/
theorem mod_N_invariant_cannot_distinguish_mod_ell {α : Type}
    (f : Nat → α) (N ell : Nat)
    (hell : 0 < ell) (hcop : Nat.Coprime ell N)
    (hinv : ∀ a b : Nat, a % N = b % N → f a = f b)
    (k r1 r2 : Nat) (hr1 : r1 < ell) (hr2 : r2 < ell) :
    ∃ k1 k2 : Nat, k1 % N = k % N ∧ k2 % N = k % N ∧
      k1 % ell = r1 ∧ k2 % ell = r2 ∧ f k1 = f k2 := by
  rcases coprime_mod_ell_non_definable k r1 N ell hell hr1 hcop with ⟨j1, _, hr1_eq, hN1⟩
  rcases coprime_mod_ell_non_definable k r2 N ell hell hr2 hcop with ⟨j2, _, hr2_eq, hN2⟩
  refine ⟨k + j1 * N, k + j2 * N, hN1, hN2, hr1_eq, hr2_eq, ?_⟩
  exact hinv _ _ (hN1.trans hN2.symm)

/-- Impossibility of ANY exact k mod ell oracle on Z/NZ when gcd(ell, N) = 1 and ell >= 2. -/
theorem no_mod_ell_oracle_on_coprime_ZmodN (N ell : Nat)
    (hell : 2 ≤ ell) (hcop : Nat.Coprime ell N) :
    ¬ ∃ g : Nat → Nat, (∀ a b, a % N = b % N → g a = g b) ∧ (∀ k, g k = k % ell) := by
  rintro ⟨g, hinv, hmod⟩
  have hpos : 0 < ell := by omega
  rcases mod_N_invariant_cannot_distinguish_mod_ell g N ell hpos hcop hinv 0 0 1
    (by omega) (by omega) with ⟨k1, k2, _, _, hk1, hk2, hgeq⟩
  have h0 : g k1 = 0 := by rw [hmod, hk1]
  have h1 : g k2 = 1 := by rw [hmod, hk2]
  omega

/-- CONTRAST: Pohlig-Hellman Well-Definedness when ell | N:
    k % N uniquely determines k % ell! -/
theorem dvd_implies_mod_ell_well_defined (a b N ell : Nat)
    (hdvd : ell ∣ N) (heq : a % N = b % N) :
    a % ell = b % ell := by
  calc a % ell = (a % N) % ell := (Nat.mod_mod_of_dvd a hdvd).symm
    _ = (b % N) % ell := by rw [heq]
    _ = b % ell := Nat.mod_mod_of_dvd b hdvd

/-- Exact Characterization Biconditional:
    k mod ell is an invariant of k mod N IF AND ONLY IF ell divides N! -/
theorem mod_ell_well_defined_iff_dvd (N ell : Nat) :
    (∀ a b : Nat, a % N = b % N → a % ell = b % ell) ↔ ell ∣ N := by
  constructor
  · intro h
    have h0 : N % N = 0 % N := by simp
    have h1 : N % ell = 0 % ell := h N 0 h0
    simp only [Nat.zero_mod] at h1
    exact Nat.dvd_of_mod_eq_zero h1
  · intro hdvd a b hab
    exact dvd_implies_mod_ell_well_defined a b N ell hdvd hab

/-- Prime-Order Coprimality: for any prime N and any 1 <= ell < N, Nat.Coprime ell N. -/
def IsPrimeNat (N : Nat) : Prop :=
  2 ≤ N ∧ ∀ d : Nat, d ∣ N → d = 1 ∨ d = N

theorem prime_coprime_of_lt {N ell : Nat} (hprime : IsPrimeNat N)
    (h1 : 0 < ell) (hlt : ell < N) : Nat.Coprime ell N := by
  unfold Nat.Coprime
  have hdvdN : Nat.gcd ell N ∣ N := Nat.gcd_dvd_right ell N
  have hdvdl : Nat.gcd ell N ∣ ell := Nat.gcd_dvd_left ell N
  rcases hprime.2 (Nat.gcd ell N) hdvdN with h | h
  · exact h
  · exfalso
    have hle : N ≤ ell := by
      rw [← h]
      exact Nat.le_of_dvd h1 hdvdl
    omega

/-- Prime-Order Non-Definability Wall: on ANY prime-order group of order N, for EVERY
    small modulus 2 <= ell < N, no Z/NZ-invariant oracle can recover k mod ell. -/
theorem prime_order_no_small_mod_ell_oracle (N ell : Nat)
    (hprime : IsPrimeNat N) (hell : 2 ≤ ell) (hlt : ell < N) :
    ¬ ∃ g : Nat → Nat, (∀ a b, a % N = b % N → g a = g b) ∧ (∀ k, g k = k % ell) :=
  no_mod_ell_oracle_on_coprime_ZmodN N ell hell (prime_coprime_of_lt hprime (by omega) hlt)

/-- Concrete Wave 83C witness: for prime order N = 4093 (12b) and every ell in {2,3,5,7,11,13},
    gcd(ell, N) = 1 so k mod ell is ill-defined on E(F_p). -/
theorem wave83c_prime_4093_coprime_small_primes :
    Nat.Coprime 2 4093 ∧ Nat.Coprime 3 4093 ∧ Nat.Coprime 5 4093 ∧
    Nat.Coprime 7 4093 ∧ Nat.Coprime 11 4093 ∧ Nat.Coprime 13 4093 := by decide

/-- Even shifting by 1*N flips parity k mod 2 whenever N is odd! -/
theorem odd_order_shift_flips_parity (k N : Nat) (hodd : N % 2 = 1) :
    (k + N) % 2 ≠ k % 2 ∧ (k + N) % N = k % N := by
  constructor
  · omega
  · rw [Nat.add_mod_right]

/-- Shift orbit sum identity: sum of (k + j*N) % ell over j = 0..ell-1 equals sum 0..ell-1 (uniform!). -/
theorem coprime_shift_hits_zero (k N ell : Nat) (hell : 0 < ell) (hcop : Nat.Coprime ell N) :
    ∃ j < ell, (k + j * N) % ell = 0 ∧ (k + j * N) % N = k % N :=
  coprime_mod_ell_non_definable k 0 N ell hell hell hcop

theorem coprime_shift_hits_one (k N ell : Nat) (hell : 2 ≤ ell) (hcop : Nat.Coprime ell N) :
    ∃ j < ell, (k + j * N) % ell = 1 ∧ (k + j * N) % N = k % N :=
  coprime_mod_ell_non_definable k 1 N ell (by omega) (by omega) hcop

-- ============================================================================
-- Section 5: E(F_p)[ell] = {O} Disjointness vs Composite Cofactor Projection
-- ============================================================================

/-- Cyclic group Z/NZ multiplication-by-ell: x |-> (ell * x) % N. -/
def mulByEll (ell N x : Nat) : Nat := (ell * x) % N

/-- Zero ell-torsion theorem (E(F_p)[ell] = {O}):
    When Nat.Coprime ell N, the ONLY x < N with (ell * x) % N = 0 is x = 0! -/
theorem coprime_ell_torsion_trivial (ell N x : Nat)
    (hcop : Nat.Coprime ell N) (hx : x < N) (hzero : (ell * x) % N = 0) :
    x = 0 := by
  have hN : 0 < N := Nat.lt_of_le_of_lt (Nat.zero_le x) hx
  have hdvd : N ∣ ell * x := Nat.dvd_of_mod_eq_zero hzero
  have hcop' : Nat.Coprime N ell := hcop.symm
  have hdvd_x : N ∣ x := hcop'.dvd_of_dvd_mul_left hdvd
  rcases hdvd_x with ⟨q, hq⟩
  cases q with
  | zero => simp [hq]
  | succ q' =>
    have hge : N ≤ N * (q' + 1) := Nat.le_mul_of_pos_right N (Nat.succ_pos q')
    omega

/-- Multiplication-by-ell is INJECTIVE on Z/NZ when gcd(ell, N) = 1. -/
theorem coprime_mulByEll_injective (ell N x y : Nat)
    (hcop : Nat.Coprime ell N) (hx : x < N) (hy : y < N)
    (heq : mulByEll ell N x = mulByEll ell N y) :
    x = y := by
  have hstep : ∀ a b : Nat, a < N → b < N → a ≤ b → (ell * a) % N = (ell * b) % N → a = b := by
    intro a b ha hb hle hab
    have hN : 0 < N := Nat.lt_of_le_of_lt (Nat.zero_le a) ha
    have hdiff : (ell * (b - a)) % N = 0 := by
      have h1 : ell * b = ell * a + ell * (b - a) := by
        rw [Nat.mul_sub_left_distrib]
        have hle2 : ell * a ≤ ell * b := Nat.mul_le_mul_left ell hle
        omega
      rw [h1] at hab
      have h2 : ((ell * a) % N + (ell * (b - a)) % N) % N = (ell * a) % N := by
        simpa [Nat.add_mod] using hab.symm
      have hlt1 : (ell * a) % N < N := Nat.mod_lt _ hN
      have hlt2 : (ell * (b - a)) % N < N := Nat.mod_lt _ hN
      by_cases hsum : (ell * a) % N + (ell * (b - a)) % N < N
      · rw [Nat.mod_eq_of_lt hsum] at h2; omega
      · have hge : N ≤ (ell * a) % N + (ell * (b - a)) % N := by omega
        have hlt3 : (ell * a) % N + (ell * (b - a)) % N - N < N := by omega
        rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt hlt3] at h2
        omega
    have hzero := coprime_ell_torsion_trivial ell N (b - a) hcop (by omega) hdiff
    omega
  unfold mulByEll at heq
  rcases Nat.le_total x y with hle | hle
  · exact hstep x y hx hy hle heq
  · exact (hstep y x hy hx hle heq.symm).symm

/-- Multiplication-by-ell is SURJECTIVE (hence a BIJECTION) on Z/NZ when gcd(ell, N) = 1! -/
theorem coprime_mulByEll_surjective (ell N y : Nat)
    (hN : 0 < N) (hy : y < N) (hcop : Nat.Coprime ell N) :
    ∃ x < N, mulByEll ell N x = y := by
  have hinv := modInvNat_spec hN hcop.symm
  let x := (modInvNat ell N * y) % N
  refine ⟨x, Nat.mod_lt _ hN, ?_⟩
  unfold mulByEll
  calc (ell * ((modInvNat ell N * y) % N)) % N
      = (ell * (modInvNat ell N * y)) % N := by rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    _ = ((ell * modInvNat ell N) * y) % N := by rw [Nat.mul_assoc]
    _ = (((ell * modInvNat ell N) % N) * (y % N)) % N := Nat.mul_mod _ _ _
    _ = ((1 % N) * (y % N)) % N := by rw [hinv]
    _ = (1 * y) % N := (Nat.mul_mod 1 y N).symm
    _ = y % N := by rw [Nat.one_mul]
    _ = y := Nat.mod_eq_of_lt hy

/-- Unique inverse of [ell] on Z/NZ when gcd(ell, N) = 1. -/
theorem coprime_mulByEll_bijective (ell N y : Nat)
    (hN : 0 < N) (hy : y < N) (hcop : Nat.Coprime ell N) :
    ∃ x, (x < N ∧ mulByEll ell N x = y) ∧ ∀ x', (x' < N ∧ mulByEll ell N x' = y) → x' = x := by
  rcases coprime_mulByEll_surjective ell N y hN hy hcop with ⟨x, hxlt, hxy⟩
  refine ⟨x, ⟨hxlt, hxy⟩, ?_⟩
  intro x' ⟨hx'lt, hx'y⟩
  exact coprime_mulByEll_injective ell N x' x hcop hx'lt hxlt (hx'y.trans hxy.symm)

/-- CONTRAST (Panel 2 Composite-Order Positive Control):
    When ell | N with ell >= 2 and N > 0, there EXISTS a NONZERO ell-torsion element N / ell in Z/NZ! -/
theorem composite_has_nonzero_ell_torsion (ell N : Nat)
    (hell : 2 ≤ ell) (hN : 0 < N) (hdvd : ell ∣ N) :
    0 < N / ell ∧ N / ell < N ∧ (ell * (N / ell)) % N = 0 := by
  rcases hdvd with ⟨c, hc⟩
  have hcpos : 0 < c := by
    cases c with
    | zero => simp at hc; omega
    | succ c' => exact Nat.succ_pos c'
  have hdiv : N / ell = c := by
    rw [hc, Nat.mul_div_cancel_left c (by omega)]
  rw [hdiv]
  refine ⟨hcpos, ?_, ?_⟩
  · have hlt : c < ell * c := by
      calc c = 1 * c := (Nat.one_mul c).symm
        _ < ell * c := Nat.mul_lt_mul_of_pos_right (by omega) hcpos
    omega
  · rw [← hc, Nat.mod_self]

/-- Exact Pohlig-Hellman Cofactor Projection Identity:
    When ell | N (N = ell * c), cofactor multiplication by c = N / ell maps
    k * G to (k % ell) * (c * G) identically in Z/NZ! -/
theorem pohlig_hellman_cofactor_projection (ell c k : Nat) :
    (c * k) % (ell * c) = (c * (k % ell)) % (ell * c) := by
  have hdiv : k = ell * (k / ell) + k % ell := (Nat.div_add_mod k ell).symm
  conv => lhs; rw [hdiv, Nat.mul_add]
  have hmul : c * (ell * (k / ell)) = (k / ell) * (ell * c) := by
    rw [← Nat.mul_assoc, Nat.mul_comm c ell, Nat.mul_comm (ell * c) (k / ell)]
  rw [hmul, Nat.add_comm, Nat.add_mul_mod_self_right]

/-- Exact Pohlig-Hellman Injectivity on the ell-torsion subgroup:
    For r1, r2 < ell, (c * r1) % (ell * c) = (c * r2) % (ell * c) implies r1 = r2! -/
theorem pohlig_hellman_cofactor_recovers_mod_ell (ell c r1 r2 : Nat)
    (hc : 0 < c) (hr1 : r1 < ell) (hr2 : r2 < ell)
    (heq : (c * r1) % (ell * c) = (c * r2) % (ell * c)) :
    r1 = r2 := by
  have h1 : c * r1 < ell * c := by
    rw [Nat.mul_comm ell c]
    exact Nat.mul_lt_mul_of_pos_left hr1 hc
  have h2 : c * r2 < ell * c := by
    rw [Nat.mul_comm ell c]
    exact Nat.mul_lt_mul_of_pos_left hr2 hc
  rw [Nat.mod_eq_of_lt h1, Nat.mod_eq_of_lt h2] at heq
  exact Nat.eq_of_mul_eq_mul_left hc heq

/-- Full Pohlig-Hellman Mod-ell Equivalence:
    When N = ell * c (c > 0), cofactor images of k1 and k2 agree IFF k1 % ell = k2 % ell! -/
theorem pohlig_hellman_cofactor_iff (ell c k1 k2 : Nat)
    (hell : 0 < ell) (hc : 0 < c) :
    (c * k1) % (ell * c) = (c * k2) % (ell * c) ↔ k1 % ell = k2 % ell := by
  rw [pohlig_hellman_cofactor_projection ell c k1,
      pohlig_hellman_cofactor_projection ell c k2]
  constructor
  · intro heq
    exact pohlig_hellman_cofactor_recovers_mod_ell ell c (k1 % ell) (k2 % ell) hc
      (Nat.mod_lt k1 hell) (Nat.mod_lt k2 hell) heq
  · intro h
    rw [h]

/-- On prime-order curves (Nat.Coprime ell N), cofactor projection does not exist (N % ell != 0). -/
theorem prime_order_no_cofactor_projection (ell N : Nat)
    (hell : 2 ≤ ell) (hcop : Nat.Coprime ell N) : N % ell ≠ 0 := by
  intro h0
  have hdvd : ell ∣ N := Nat.dvd_of_mod_eq_zero h0
  have h1 : Nat.gcd ell N = ell := Nat.gcd_eq_left hdvd
  rw [hcop.gcd_eq_one] at h1
  omega

-- ============================================================================
-- Section 6: Coprime Isogeny DLP Preservation & Asymmetric Synthesis
-- ============================================================================

/-- Abstract abelian group structure for exact isogeny homomorphism formalization. -/
structure AbelianGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  zero_add : ∀ x, add zero x = x
  add_zero : ∀ x, add x zero = x
  add_comm : ∀ x y, add x y = add y x
  add_neg_self : ∀ x, add x (neg x) = zero

namespace AbelianGroup

def smul {G : Type} (grp : AbelianGroup G) : Nat → G → G
  | 0, _ => grp.zero
  | n + 1, x => grp.add x (smul grp n x)

theorem smul_zero {G : Type} (grp : AbelianGroup G) (x : G) :
    grp.smul 0 x = grp.zero := rfl

theorem smul_one {G : Type} (grp : AbelianGroup G) (x : G) :
    grp.smul 1 x = x := grp.add_zero x

theorem smul_succ {G : Type} (grp : AbelianGroup G) (n : Nat) (x : G) :
    grp.smul (n + 1) x = grp.add x (grp.smul n x) := rfl

theorem smul_zero_pt {G : Type} (grp : AbelianGroup G) (n : Nat) :
    grp.smul n grp.zero = grp.zero := by
  induction n with
  | zero => rfl
  | succ k ih => rw [smul_succ, grp.zero_add, ih]

theorem smul_add_nat {G : Type} (grp : AbelianGroup G) (m n : Nat) (x : G) :
    grp.smul (m + n) x = grp.add (grp.smul m x) (grp.smul n x) := by
  induction m with
  | zero => simp [smul, grp.zero_add]
  | succ k ih =>
    rw [Nat.succ_add, smul_succ, ih, smul_succ, grp.add_assoc]

theorem smul_mul_nat {G : Type} (grp : AbelianGroup G) (m n : Nat) (x : G) :
    grp.smul (m * n) x = grp.smul m (grp.smul n x) := by
  induction m with
  | zero => simp [smul]
  | succ k ih =>
    rw [Nat.succ_mul, Nat.add_comm, smul_add_nat, ih, smul_succ]

theorem smul_mod_order {G : Type} (grp : AbelianGroup G) (N k : Nat) (x : G)
    (hord : grp.smul N x = grp.zero) :
    grp.smul k x = grp.smul (k % N) x := by
  have hdiv : k = N * (k / N) + k % N := (Nat.div_add_mod k N).symm
  conv => lhs; rw [hdiv, smul_add_nat, Nat.mul_comm, smul_mul_nat, hord, smul_zero_pt, grp.zero_add]

theorem smul_congr_mod {G : Type} (grp : AbelianGroup G) (N k1 k2 : Nat) (x : G)
    (hord : grp.smul N x = grp.zero) (hmod : k1 % N = k2 % N) :
    grp.smul k1 x = grp.smul k2 x := by
  rw [smul_mod_order grp N k1 x hord, smul_mod_order grp N k2 x hord, hmod]

theorem add_left_cancel {G : Type} (grp : AbelianGroup G) {a b c : G}
    (h : grp.add a b = grp.add a c) : b = c := by
  have h1 := congrArg (grp.add (grp.neg a)) h
  rw [← grp.add_assoc, ← grp.add_assoc, grp.add_comm (grp.neg a) a,
      grp.add_neg_self, grp.zero_add, grp.zero_add] at h1
  exact h1

/-- Exact order predicate: [N]g = O and for all 0 < m < N, [m]g != O. -/
def HasExactOrder {G : Type} (grp : AbelianGroup G) (g : G) (N : Nat) : Prop :=
  0 < N ∧ grp.smul N g = grp.zero ∧ ∀ m : Nat, 0 < m → m < N → grp.smul m g ≠ grp.zero

theorem exactOrder_smul_eq_zero_iff {G : Type} (grp : AbelianGroup G) {g : G} {N : Nat}
    (hord : grp.HasExactOrder g N) (k : Nat) :
    grp.smul k g = grp.zero ↔ N ∣ k := by
  rcases hord with ⟨hN, hNg, hmin⟩
  constructor
  · intro hk
    rw [smul_mod_order grp N k g hNg] at hk
    by_cases h0 : k % N = 0
    · exact Nat.dvd_of_mod_eq_zero h0
    · exfalso
      exact hmin (k % N) (Nat.pos_of_ne_zero h0) (Nat.mod_lt k hN) hk
  · rintro ⟨q, rfl⟩
    rw [Nat.mul_comm, smul_mul_nat, hNg, smul_zero_pt]

theorem exactOrder_smul_eq_iff {G : Type} (grp : AbelianGroup G) {g : G} {N : Nat}
    (hord : grp.HasExactOrder g N) (k1 k2 : Nat) :
    grp.smul k1 g = grp.smul k2 g ↔ k1 % N = k2 % N := by
  rcases hord with ⟨hN, hNg, hmin⟩
  constructor
  · intro heq
    rw [smul_mod_order grp N k1 g hNg, smul_mod_order grp N k2 g hNg] at heq
    have hstep : ∀ a b : Nat, a < N → b < N → a ≤ b → grp.smul a g = grp.smul b g → a = b := by
      intro a b ha hb hle hab
      have hba : b = a + (b - a) := (Nat.add_sub_of_le hle).symm
      rw [hba, smul_add_nat] at hab
      have h0 : grp.add (grp.smul a g) grp.zero = grp.add (grp.smul a g) (grp.smul (b - a) g) := by
        rw [grp.add_zero]; exact hab
      have hrem : grp.smul (b - a) g = grp.zero := (add_left_cancel grp h0).symm
      by_cases hpos : 0 < b - a
      · exfalso; exact hmin (b - a) hpos (by omega) hrem
      · omega
    rcases Nat.le_total (k1 % N) (k2 % N) with hle | hle
    · exact hstep _ _ (Nat.mod_lt k1 hN) (Nat.mod_lt k2 hN) hle heq
    · exact (hstep _ _ (Nat.mod_lt k2 hN) (Nat.mod_lt k1 hN) hle heq.symm).symm
  · intro hmod
    exact smul_congr_mod grp N k1 k2 g hNg hmod

end AbelianGroup

/-- Group homomorphism (abstract model of a Velu / Elkies ell-isogeny phi_ell : E -> E'). -/
structure GroupHom {G1 G2 : Type} (g1 : AbelianGroup G1) (g2 : AbelianGroup G2) where
  fn : G1 → G2
  map_zero : fn g1.zero = g2.zero
  map_add : ∀ x y, fn (g1.add x y) = g2.add (fn x) (fn y)

namespace GroupHom

/-- Exact Scalar Equivariance of EVERY Isogeny: phi([k]P) = [k]phi(P)! -/
theorem map_smul {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    (phi : GroupHom g1 g2) (k : Nat) (x : G1) :
    phi.fn (g1.smul k x) = g2.smul k (phi.fn x) := by
  induction k with
  | zero => exact phi.map_zero
  | succ m ih =>
    rw [AbelianGroup.smul_succ, AbelianGroup.smul_succ, phi.map_add, ih]

/-- An isogeny of degree d with dual isogeny hat_phi satisfies hat_phi(phi(P)) = [d]P. -/
structure IsogenyWithDual {G1 G2 : Type} (g1 : AbelianGroup G1) (g2 : AbelianGroup G2) (deg : Nat) where
  fwd : GroupHom g1 g2
  dual : GroupHom g2 g1
  comp_eq_smul : ∀ x : G1, dual.fn (fwd.fn x) = g1.smul deg x

/-- Kernel Disjointness for Coprime-Degree Isogeny:
    If gcd(deg, N) = 1 and P = [k]G in <G> (ord(G) = N), then phi(P) = O implies P = O! -/
theorem coprime_isogeny_ker_disjoint {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    {deg N : Nat} (iso : IsogenyWithDual g1 g2 deg) {gen : G1}
    (hord : g1.HasExactOrder gen N) (hcop : Nat.Coprime deg N)
    (k : Nat) (hker : iso.fwd.fn (g1.smul k gen) = g2.zero) :
    g1.smul k gen = g1.zero := by
  have h1 : g1.smul deg (g1.smul k gen) = g1.zero := by
    rw [← iso.comp_eq_smul, hker, iso.dual.map_zero]
  rw [← AbelianGroup.smul_mul_nat] at h1
  have hdvd : N ∣ deg * k := (g1.exactOrder_smul_eq_zero_iff hord (deg * k)).mp h1
  have hdvd_k : N ∣ k := hcop.symm.dvd_of_dvd_mul_left hdvd
  exact (g1.exactOrder_smul_eq_zero_iff hord k).mpr hdvd_k

/-- Exact Order Preservation of Coprime-Degree Elkies Isogeny:
    ord(phi(G)) = ord(G) = N (ZERO order reduction!). -/
theorem coprime_isogeny_preserves_order {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    {deg N : Nat} (iso : IsogenyWithDual g1 g2 deg) {gen : G1}
    (hord : g1.HasExactOrder gen N) (hcop : Nat.Coprime deg N) :
    g2.HasExactOrder (iso.fwd.fn gen) N := by
  refine ⟨hord.1, ?_, ?_⟩
  · rw [← iso.fwd.map_smul, hord.2.1, iso.fwd.map_zero]
  · intro m hm_pos hm_lt hm_zero
    rw [← iso.fwd.map_smul] at hm_zero
    have hsrc_zero := coprime_isogeny_ker_disjoint iso hord hcop m hm_zero
    exact hord.2.2 m hm_pos hm_lt hsrc_zero

/-- COPRIME ISOGENY DLP PRESERVATION THEOREM:
    For ANY Elkies ell-isogeny phi with gcd(ell, N) = 1 and Q = [k]G on E(F_p):
      phi(Q) = [k'] phi(G)  <==>  Q = [k'] G  <==>  k' == k mod N!
    Pushing an ECDLP instance through ANY coprime Elkies isogeny preserves k mod N bijectively! -/
theorem coprime_isogeny_dlp_equiv {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    {deg N : Nat} (iso : IsogenyWithDual g1 g2 deg) {gen : G1}
    (hord : g1.HasExactOrder gen N) (hcop : Nat.Coprime deg N)
    (k k' : Nat) :
    iso.fwd.fn (g1.smul k gen) = g2.smul k' (iso.fwd.fn gen) ↔ k' % N = k % N := by
  have hord' := coprime_isogeny_preserves_order iso hord hcop
  rw [iso.fwd.map_smul, g2.exactOrder_smul_eq_iff hord' k k']
  exact eq_comm

/-- Forward direction of DLP preservation: phi([k]G) = [k]phi(G) with exact same scalar k. -/
theorem coprime_isogeny_forward_dlp {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    {deg N : Nat} (iso : IsogenyWithDual g1 g2 deg) {gen : G1}
    (hord : g1.HasExactOrder gen N) (hcop : Nat.Coprime deg N) (k : Nat) :
    iso.fwd.fn (g1.smul k gen) = g2.smul k (iso.fwd.fn gen) :=
  (coprime_isogeny_dlp_equiv iso hord hcop k k).mpr rfl

/-- Backward direction: ANY recovered DLP k' on E' = E / ker(h_ell) solves Q = [k']G on E! -/
theorem coprime_isogeny_backward_dlp {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    {deg N : Nat} (iso : IsogenyWithDual g1 g2 deg) {gen : G1}
    (hord : g1.HasExactOrder gen N) (hcop : Nat.Coprime deg N)
    (k k' : Nat) (hsolved : iso.fwd.fn (g1.smul k gen) = g2.smul k' (iso.fwd.fn gen)) :
    g1.smul k' gen = g1.smul k gen := by
  have hmod := (coprime_isogeny_dlp_equiv iso hord hcop k k').mp hsolved
  exact (g1.exactOrder_smul_eq_iff hord k' k).mpr hmod

/-- Injectivity of coprime isogeny on the entire prime-order subgroup <G>. -/
theorem coprime_isogeny_injective_on_subgroup {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    {deg N : Nat} (iso : IsogenyWithDual g1 g2 deg) {gen : G1}
    (hord : g1.HasExactOrder gen N) (hcop : Nat.Coprime deg N)
    (k1 k2 : Nat)
    (heq : iso.fwd.fn (g1.smul k1 gen) = iso.fwd.fn (g1.smul k2 gen)) :
    g1.smul k1 gen = g1.smul k2 gen := by
  rw [iso.fwd.map_smul k2 gen] at heq
  have hmod := (coprime_isogeny_dlp_equiv iso hord hcop k1 k2).mp heq
  exact (g1.exactOrder_smul_eq_iff hord k1 k2).mpr hmod.symm

/-- Composition of two coprime-degree isogenies (an isogeny walk) STILL preserves order N and DLP! -/
theorem coprime_isogeny_walk_preserves_dlp {G1 G2 G3 : Type}
    {g1 : AbelianGroup G1} {g2 : AbelianGroup G2} {g3 : AbelianGroup G3}
    {d1 d2 N : Nat}
    (iso1 : IsogenyWithDual g1 g2 d1) (iso2 : IsogenyWithDual g2 g3 d2)
    {gen : G1} (hord : g1.HasExactOrder gen N)
    (hc1 : Nat.Coprime d1 N) (hc2 : Nat.Coprime d2 N)
    (k k' : Nat) :
    iso2.fwd.fn (iso1.fwd.fn (g1.smul k gen)) = g3.smul k' (iso2.fwd.fn (iso1.fwd.fn gen))
    ↔ k' % N = k % N := by
  have hord2 := coprime_isogeny_preserves_order iso1 hord hc1
  rw [iso1.fwd.map_smul]
  exact coprime_isogeny_dlp_equiv iso2 hord2 hc2 k k'

/-- Dual pullback recovers [deg]Q = [deg*k]G, which is a bijection on <G> when gcd(deg, N) = 1. -/
theorem coprime_isogeny_dual_pullback {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    {deg : Nat} (iso : IsogenyWithDual g1 g2 deg) (gen : G1) (k : Nat) :
    iso.dual.fn (iso.fwd.fn (g1.smul k gen)) = g1.smul (deg * k) gen := by
  rw [iso.comp_eq_smul, ← AbelianGroup.smul_mul_nat]

end GroupHom

-- ============================================================================
-- Section 7: Division Polynomial Degree & Overhead Bounds + Master Synthesis
-- ============================================================================

/-- Reduced division polynomial degree for odd prime ell: deg(tilde_psi_ell) = (ell^2 - 1)/2. -/
def psiOddDeg (ell : Nat) : Nat := (ell * ell - 1) / 2

/-- Elkies kernel polynomial degree for odd prime ell: deg(h_ell) = (ell - 1)/2. -/
def elkiesKernelDeg (ell : Nat) : Nat := (ell - 1) / 2

theorem psiOddDeg_3 : psiOddDeg 3 = 4 := by decide
theorem psiOddDeg_5 : psiOddDeg 5 = 12 := by decide
theorem psiOddDeg_7 : psiOddDeg 7 = 24 := by decide
theorem psiOddDeg_11 : psiOddDeg 11 = 60 := by decide
theorem psiOddDeg_13 : psiOddDeg 13 = 84 := by decide
theorem psiOddDeg_17 : psiOddDeg 17 = 144 := by decide

theorem elkiesKernelDeg_3 : elkiesKernelDeg 3 = 1 := by decide
theorem elkiesKernelDeg_5 : elkiesKernelDeg 5 = 2 := by decide
theorem elkiesKernelDeg_7 : elkiesKernelDeg 7 = 3 := by decide
theorem elkiesKernelDeg_11 : elkiesKernelDeg 11 = 5 := by decide

/-- Exact SEA degree ratio: deg(tilde_psi_ell) = (ell + 1) * deg(h_ell) for every odd ell! -/
theorem sea_degree_reduction_exact (ell : Nat) (hodd : ell % 2 = 1) :
    psiOddDeg ell = (ell + 1) * elkiesKernelDeg ell := by
  unfold psiOddDeg elkiesKernelDeg
  let q := ell / 2
  have h1 : ell = 2 * q + 1 := by omega
  have h3 : (ell - 1) / 2 = q := by omega
  have h2 : ell * ell - 1 = 2 * ((ell + 1) * q) := by
    rw [h1]
    have hmul : (2 * q + 1) * (2 * q + 1) = 4 * (q * q) + 4 * q + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
      have ha : 2 * q * (2 * q) = 4 * (q * q) := by
        rw [Nat.mul_assoc, Nat.mul_comm q (2 * q), Nat.mul_assoc, ← Nat.mul_assoc 2 2]
      omega
    have hrh : (2 * q + 1 + 1) * q = 2 * (q * q) + 2 * q := by
      have hs : 2 * q + 1 + 1 = 2 * q + 2 := by omega
      rw [hs, Nat.add_mul, Nat.mul_assoc]
    rw [hmul, hrh]
    omega
  rw [h2, h3, Nat.mul_div_cancel_left _ (by decide)]

/-- Two distinct Elkies kernels h_1, h_2 cover ell - 1 out of (ell^2 - 1)/2 abscissas (leaving
    the remaining (ell - 1)^2 / 2 non-eigenspace abscissas). -/
theorem elkies_two_kernels_degree_sum (ell : Nat) (hodd : ell % 2 = 1) (hge : 3 ≤ ell) :
    2 * elkiesKernelDeg ell = ell - 1 ∧ 2 * elkiesKernelDeg ell < psiOddDeg ell := by
  have hred := sea_degree_reduction_exact ell hodd
  unfold elkiesKernelDeg at hred ⊢
  constructor
  · omega
  · rw [hred]
    have hpos : 0 < (ell - 1) / 2 := by omega
    exact Nat.mul_lt_mul_of_pos_right (by omega) hpos

/-- Evaluating psi_3 (deg 4) and psi_5 (deg 12) at every rho step strictly increases fmul cost
    over standard W=16 rho (3 fmul/add vs 3 + 16 = 19 fmul/step > 2x). -/
theorem divpoly_guided_rho_strict_fmul_overhead (steps : Nat) (hpos : 0 < steps) :
    2 * (3 * steps) < (3 + 4 + 12) * steps := by
  have h : 2 * (3 * steps) = 6 * steps := by omega
  have h2 : (3 + 4 + 12) * steps = 19 * steps := by omega
  omega

/-- Elkies precomputation strictly increases total ECDLP work whenever walk steps match. -/
theorem elkies_pushforward_strict_overhead (walk_cost precomp_cost : Nat) (hpre : 0 < precomp_cost) :
    walk_cost < walk_cost + precomp_cost := by omega

/-- Group-level non-definability: for ANY exact-order-N group element G and ANY coprime ell >= 2,
    there exist scalars k1, k2 with [k1]G = [k2]G identically while k1 % ell != k2 % ell! -/
theorem group_element_does_not_determine_k_mod_ell {G : Type} (grp : AbelianGroup G)
    {gen : G} {N ell : Nat} (hord : grp.HasExactOrder gen N)
    (hell : 2 ≤ ell) (hcop : Nat.Coprime ell N) (k : Nat) :
    ∃ k1 k2 : Nat, grp.smul k1 gen = grp.smul k gen ∧
      grp.smul k2 gen = grp.smul k gen ∧ k1 % ell ≠ k2 % ell := by
  rcases coprime_mod_ell_non_definable k 0 N ell (by omega) (by omega) hcop with ⟨j1, _, hr1, hN1⟩
  rcases coprime_mod_ell_non_definable k 1 N ell (by omega) (by omega) hcop with ⟨j2, _, hr2, hN2⟩
  refine ⟨k + j1 * N, k + j2 * N, ?_, ?_, by omega⟩
  · exact (grp.exactOrder_smul_eq_iff hord _ _).mpr hN1
  · exact (grp.exactOrder_smul_eq_iff hord _ _).mpr hN2

/-- MASTER ASYMMETRY THEOREM (Schoof/SEA Trace vs Prime-Order ECDLP Wall):
    Simultaneously certifies BOTH sides of the Wave 83C structural separation:
      (A) Schoof-CRT Side: Bounded Frobenius trace t in [-2*s, 2*s] IS uniquely determined
          from residues t mod ell across pairwise-coprime primes L with prod(L) > 4*s;
      (B) Prime-Order ECDLP Side: For ANY prime-order group of order N and ANY small prime
          2 <= ell < N, k mod ell is algebraically ill-defined on [k]G (no invariant oracle
          exists), E(F_p)[ell] = {O} (multiplication-by-ell is a bijection), AND every degree-ell
          Elkies isogeny preserves #E = N and k mod N bijectively! -/
theorem master_schoof_vs_prime_ecdlp_asymmetry
    {G1 G2 : Type} (g1 : AbelianGroup G1) (g2 : AbelianGroup G2)
    (t1 t2 s p : Int) (L : List Nat)
    (h1_lo : -(2 * s) ≤ t1) (h1_hi : t1 ≤ 2 * s)
    (h2_lo : -(2 * s) ≤ t2) (h2_hi : t2 ≤ 2 * s)
    (hpc : PairwiseCoprime L) (hprod : 4 * s < (listProd L : Int))
    (hres : ∀ ell ∈ L, t1 % (ell : Int) = t2 % (ell : Int))
    (N ell : Nat) (hprime : IsPrimeNat N) (hell : 2 ≤ ell) (hlt : ell < N)
    (gen : G1) (hord : g1.HasExactOrder gen N)
    (iso : GroupHom.IsogenyWithDual g1 g2 ell) (k : Nat) :
    -- (A) Schoof uniquely recovers trace t and #E(F_p)
    (t1 = t2 ∧ p + 1 - t1 = p + 1 - t2)
    -- (B1) No Z/NZ-invariant oracle can recover k mod ell
    ∧ (¬ ∃ f : Nat → Nat, (∀ a b, a % N = b % N → f a = f b) ∧ (∀ x, f x = x % ell))
    -- (B2) Zero F_p-rational ell-torsion in <G>
    ∧ (∀ x < N, (ell * x) % N = 0 → x = 0)
    -- (B3) Elkies ell-isogeny preserves group order N and discrete log k mod N bijectively
    ∧ (g2.HasExactOrder (iso.fwd.fn gen) N
       ∧ ∀ k', iso.fwd.fn (g1.smul k gen) = g2.smul k' (iso.fwd.fn gen) ↔ k' % N = k % N) := by
  have hcop : Nat.Coprime ell N := prime_coprime_of_lt hprime (by omega) hlt
  refine ⟨schoof_hasse_interval_uniqueness t1 t2 s p L h1_lo h1_hi h2_lo h2_hi hpc hprod hres,
          no_mod_ell_oracle_on_coprime_ZmodN N ell hell hcop,
          fun x hx hz => coprime_ell_torsion_trivial ell N x hcop hx hz,
          GroupHom.coprime_isogeny_preserves_order iso hord hcop,
          fun k' => GroupHom.coprime_isogeny_dlp_equiv iso hord hcop k k'⟩

-- ============================================================================
-- Section 8: Additional Constructive Algebraic & Modular Corollaries
-- ============================================================================

theorem crt_two_prime_uniqueness (t1 t2 B : Int) (l1 l2 : Nat)
    (h1_lo : -B ≤ t1) (h1_hi : t1 ≤ B)
    (h2_lo : -B ≤ t2) (h2_hi : t2 ≤ B)
    (hcop : Nat.Coprime l1 l2) (hprod : 2 * B < (l1 * l2 : Nat))
    (hm1 : t1 % (l1 : Int) = t2 % (l1 : Int))
    (hm2 : t1 % (l2 : Int) = t2 % (l2 : Int)) :
    t1 = t2 := by
  have h1 : (l1 : Int) ∣ (t1 - t2) :=
    Int.dvd_of_emod_eq_zero (by rw [Int.sub_emod, hm1, Int.sub_self, Int.zero_emod])
  have h2 : (l2 : Int) ∣ (t1 - t2) :=
    Int.dvd_of_emod_eq_zero (by rw [Int.sub_emod, hm2, Int.sub_self, Int.zero_emod])
  exact hasse_crt_uniqueness t1 t2 B ((l1 * l2 : Nat) : Int) h1_lo h1_hi h2_lo h2_hi hprod
    (int_coprime_mul_dvd hcop h1 h2)

theorem hasse_order_bounds (p t B : Int) (hlo : -B ≤ t) (hhi : t ≤ B) :
    p + 1 - B ≤ p + 1 - t ∧ p + 1 - t ≤ p + 1 + B := by omega

theorem quadratic_twist_trace_negation (p t : Int) :
    (p + 1 - t) + (p + 1 - (-t)) = 2 * (p + 1) := by omega

theorem quadratic_twist_same_discriminant (p t : Int) :
    (-t) * (-t) - 4 * p = t * t - 4 * p := by simp [Int.neg_mul_neg]

theorem quadratic_twist_same_elkies_atkin (p t ell : Int) :
    ((-t) * (-t) - 4 * p) % ell = (t * t - 4 * p) % ell := by
  rw [quadratic_twist_same_discriminant]

theorem frobenius_trace_parity_iff_order_even (p t : Int) (hp_odd : p % 2 = 1) :
    (p + 1 - t) % 2 = 0 ↔ t % 2 = 0 := by omega

theorem prime_order_odd_implies_trace_odd (p t : Int) (hp_odd : p % 2 = 1)
    (hord_odd : (p + 1 - t) % 2 = 1) : t % 2 = 1 := by omega

theorem anomalous_trace_eq_one_iff (p t : Int) : p + 1 - t = p ↔ t = 1 := by omega

theorem supersingular_trace_zero_order (p : Int) : p + 1 - (0 : Int) = p + 1 := by omega

theorem elkies_eigenvalue_nonzero_mod_ell (l1 l2 p ell : Int)
    (hprod : (l1 * l2) % ell = p % ell) (hp : p % ell ≠ 0) :
    l1 % ell ≠ 0 ∧ l2 % ell ≠ 0 := by
  constructor
  · intro h0
    apply hp
    rw [← hprod, Int.mul_emod, h0, Int.zero_mul, Int.zero_emod]
  · intro h0
    apply hp
    rw [← hprod, Int.mul_emod, h0, Int.mul_zero, Int.zero_emod]

theorem elkies_trace_zero_implies_neg_eigenvalues (l1 l2 t ell : Int)
    (hsum : (l1 + l2) % ell = t % ell) (ht : t % ell = 0) :
    (l1 + l2) % ell = 0 := by rw [hsum, ht]

theorem coprime_shift_preserves_zero_mod_N (j N : Nat) : (0 + j * N) % N = 0 := by
  simp

theorem coprime_shift_period_ell (k N ell : Nat) :
    (k + ell * N) % ell = k % ell := by
  rw [Nat.mul_comm, Nat.add_mul_mod_self_right]

theorem coprime_mulByEll_zero (ell N : Nat) : mulByEll ell N 0 = 0 := by
  simp [mulByEll]

theorem coprime_mulByEll_hom (ell N x y : Nat) :
    mulByEll ell N ((x + y) % N) = (mulByEll ell N x + mulByEll ell N y) % N := by
  unfold mulByEll
  calc (ell * ((x + y) % N)) % N
      = (ell * (x + y)) % N := by rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    _ = (ell * x + ell * y) % N := by rw [Nat.mul_add]
    _ = ((ell * x) % N + (ell * y) % N) % N := Nat.add_mod _ _ _

theorem coprime_mulByEll_iter_zero_trivial (ell N x r : Nat)
    (hcop : Nat.Coprime ell N) (hx : x < N) (hzero : (ell ^ r * x) % N = 0) :
    x = 0 := by
  have hcop_pow : Nat.Coprime (ell ^ r) N := Nat.Coprime.pow_left r hcop
  exact coprime_ell_torsion_trivial (ell ^ r) N x hcop_pow hx hzero

theorem pohlig_hellman_zero_residue_iff (ell c k : Nat) (hell : 0 < ell) (hc : 0 < c) :
    (c * k) % (ell * c) = 0 ↔ ell ∣ k := by
  have h := pohlig_hellman_cofactor_iff ell c k 0 hell hc
  simp only [Nat.mul_zero, Nat.zero_mod] at h
  rw [h]
  exact ⟨Nat.dvd_of_mod_eq_zero, Nat.mod_eq_zero_of_dvd⟩

theorem pohlig_hellman_composite_bits_positive (ell : Nat) (h : 2 ≤ ell) :
    1 < ell := by omega

theorem prime_coprime_product_small_primes {N : Nat} (hprime : IsPrimeNat N)
    (hgt : 17 < N) :
    Nat.Coprime (listProd [2, 3, 5, 7, 11, 13, 17]) N := by
  have h1 : ∀ m ∈ [2, 3, 5, 7, 11, 13, 17], Nat.Coprime N m := by
    intro m hm
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hm
    rcases hm with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
      exact (prime_coprime_of_lt hprime (by omega) (by omega)).symm
  exact (coprime_listProd_of_forall h1).symm

theorem mat2_mul_add_left (X Y Z : Mat2) :
    Mat2.mul X (Mat2.add Y Z) = Mat2.add (Mat2.mul X Y) (Mat2.mul X Z) := by
  cases X; cases Y; cases Z
  simp only [Mat2.mul, Mat2.add, Mat2.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> (rw [Int.mul_add, Int.mul_add]; omega)

theorem mat2_mul_add_right (X Y Z : Mat2) :
    Mat2.mul (Mat2.add X Y) Z = Mat2.add (Mat2.mul X Z) (Mat2.mul Y Z) := by
  cases X; cases Y; cases Z
  simp only [Mat2.mul, Mat2.add, Mat2.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> (rw [Int.add_mul, Int.add_mul]; omega)

theorem mat2_det_neg (X : Mat2) : Mat2.det (Mat2.neg X) = Mat2.det X := by
  cases X; simp [Mat2.det, Mat2.neg, Int.neg_mul_neg]

theorem mat2_tr_neg (X : Mat2) : Mat2.tr (Mat2.neg X) = -(Mat2.tr X) := by
  cases X; simp [Mat2.tr, Mat2.neg]; omega

theorem mat2_det_smul (s : Int) (X : Mat2) : Mat2.det (Mat2.smul s X) = s * s * Mat2.det X := by
  cases X with | mk a b c d =>
  simp only [Mat2.det, Mat2.smul]
  rw [Int.mul_sub]
  have h1 : (s * a) * (s * d) = s * s * (a * d) := by
    rw [Int.mul_assoc s a (s * d), ← Int.mul_assoc a s d, Int.mul_comm a s,
        Int.mul_assoc s a d, ← Int.mul_assoc s s (a * d)]
  have h2 : (s * b) * (s * c) = s * s * (b * c) := by
    rw [Int.mul_assoc s b (s * c), ← Int.mul_assoc b s c, Int.mul_comm b s,
        Int.mul_assoc s b c, ← Int.mul_assoc s s (b * c)]
  omega

theorem mat2_adj_adj (X : Mat2) : Mat2.adj (Mat2.adj X) = X := by
  cases X; simp [Mat2.adj]

theorem mat2_frobenius_dual_cayley_hamilton (pi : Mat2) :
    Mat2.add (Mat2.sub (Mat2.mul (Mat2.adj pi) (Mat2.adj pi))
                       (Mat2.smul (Mat2.tr pi) (Mat2.adj pi)))
             (Mat2.smul (Mat2.det pi) Mat2.id) = Mat2.zero := by
  rw [← Mat2.dual_frobenius_tr pi, ← Mat2.dual_frobenius_det pi]
  exact Mat2.cayley_hamilton (Mat2.adj pi)

theorem isogeny_hom_preserves_neg {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    (phi : GroupHom g1 g2) (x : G1) :
    phi.fn (g1.neg x) = g2.neg (phi.fn x) := by
  apply AbelianGroup.add_left_cancel g2 (a := phi.fn x)
  rw [← phi.map_add, g1.add_neg_self, phi.map_zero, g2.add_neg_self]

theorem isogeny_id_preserves_order {G : Type} (grp : AbelianGroup G) {gen : G} {N : Nat}
    (hord : grp.HasExactOrder gen N) :
    grp.HasExactOrder gen N := hord

theorem coprime_isogeny_nonzero_image {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    {deg N : Nat} (iso : GroupHom.IsogenyWithDual g1 g2 deg) {gen : G1}
    (hord : g1.HasExactOrder gen N) (hN : 2 ≤ N) (hcop : Nat.Coprime deg N) :
    iso.fwd.fn gen ≠ g2.zero := by
  have hord' := GroupHom.coprime_isogeny_preserves_order iso hord hcop
  have h := hord'.2.2 1 (by omega) (by omega)
  rwa [AbelianGroup.smul_one] at h

theorem coprime_isogeny_target_nonzero {G1 G2 : Type} {g1 : AbelianGroup G1} {g2 : AbelianGroup G2}
    {deg N : Nat} (iso : GroupHom.IsogenyWithDual g1 g2 deg) {gen : G1}
    (hord : g1.HasExactOrder gen N) (hcop : Nat.Coprime deg N)
    (k : Nat) (hk_pos : 0 < k) (hk_lt : k < N) :
    iso.fwd.fn (g1.smul k gen) ≠ g2.zero := by
  have hord' := GroupHom.coprime_isogeny_preserves_order iso hord hcop
  rw [iso.fwd.map_smul]
  exact hord'.2.2 k hk_pos hk_lt

theorem bezout_shift_distinct_residues (k N ell r1 r2 : Nat)
    (hell : 0 < ell) (hr1 : r1 < ell) (hr2 : r2 < ell)
    (hcop : Nat.Coprime ell N) (hne : r1 ≠ r2) :
    bezoutShift k r1 N ell ≠ bezoutShift k r2 N ell := by
  intro heq
  have hb1 := bezoutShift_spec k r1 N ell hell hr1 hcop
  have hb2 := bezoutShift_spec k r2 N ell hell hr2 hcop
  rw [heq] at hb1
  exact hne (hb1.symm.trans hb2)

theorem coprime_symm_iff (a b : Nat) : Nat.Coprime a b ↔ Nat.Coprime b a :=
  ⟨Nat.Coprime.symm, Nat.Coprime.symm⟩

theorem coprime_one_left (N : Nat) : Nat.Coprime 1 N := Nat.coprime_one_left N

theorem hasse_bound_width_pos (s : Int) (hs : 0 ≤ s) : 0 ≤ 4 * s := by omega

theorem schoof_trace_determines_order_unique (p t1 t2 : Int) (h : t1 = t2) :
    p + 1 - t1 = p + 1 - t2 := by rw [h]

theorem schoof_order_determines_trace_unique (p t1 t2 : Int) (h : p + 1 - t1 = p + 1 - t2) :
    t1 = t2 := by omega

theorem elkies_eigenvalues_determine_order (l1 l2 t p : Int)
    (hsum : l1 + l2 = t) (hprod : l1 * l2 = p) :
    (1 - l1) * (1 - l2) = p + 1 - t :=
  (group_order_via_eigenvalues l1 l2 t p hsum hprod).symm

theorem hasse_crt_zero_diff (d B M : Int)
    (hlo : -(2 * B) ≤ d) (hhi : d ≤ 2 * B) (hM : 2 * B < M) (hdvd : M ∣ d) :
    d = 0 := by
  rcases hdvd with ⟨k, hk⟩
  have hMpos : 0 < M := by omega
  have hk0 : k = 0 := by
    by_cases hgt : 1 ≤ k
    · have hmk : M * 1 ≤ M * k := Int.mul_le_mul_of_nonneg_left hgt (by omega)
      omega
    · by_cases hlt : k ≤ -1
      · have hmk : M * k ≤ M * (-1) := Int.mul_le_mul_of_nonneg_left hlt (by omega)
        omega
      · omega
  rw [hk0, Int.mul_zero] at hk
  exact hk

theorem divpoly_deg_strict_monotone (l1 l2 : Nat) (h1 : 1 ≤ l1) (hlt : l1 < l2) :
    psiOddDeg l1 < psiOddDeg l2 := by
  unfold psiOddDeg
  have hl1_sq : 1 ≤ l1 * l1 := Nat.mul_le_mul h1 h1
  have hsq : l1 * l1 + 2 ≤ l2 * l2 := by
    have h2 : l1 + 1 ≤ l2 := hlt
    have hm1 : (l1 + 1) * (l1 + 1) ≤ l2 * l2 := Nat.mul_le_mul h2 h2
    have hm2 : (l1 + 1) * (l1 + 1) = l1 * l1 + 2 * l1 + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]; omega
    omega
  omega

theorem elkies_kernel_deg_strict_monotone (l1 l2 : Nat)
    (ho1 : l1 % 2 = 1) (ho2 : l2 % 2 = 1) (hlt : l1 < l2) :
    elkiesKernelDeg l1 < elkiesKernelDeg l2 := by
  unfold elkiesKernelDeg
  omega

theorem sea_degree_ratio_ge_four (ell : Nat) (hodd : ell % 2 = 1) (hge : 3 ≤ ell) :
    4 * elkiesKernelDeg ell ≤ psiOddDeg ell := by
  rw [sea_degree_reduction_exact ell hodd]
  exact Nat.mul_le_mul_right _ (by omega)

theorem sea_degree_ratio_ge_six_for_ell_ge_5 (ell : Nat) (hodd : ell % 2 = 1) (hge : 5 ≤ ell) :
    6 * elkiesKernelDeg ell ≤ psiOddDeg ell := by
  rw [sea_degree_reduction_exact ell hodd]
  exact Nat.mul_le_mul_right _ (by omega)

theorem pohlig_hellman_prime_power_order_split (q e c : Nat) (hq : 0 < q) (hc : 0 < c) :
    0 < q ^ e * c := Nat.mul_pos (Nat.pow_pos hq) hc

theorem prime_order_not_divisible_by_smaller (N ell : Nat)
    (hprime : IsPrimeNat N) (h2 : 2 ≤ ell) (hlt : ell < N) : ¬ (ell ∣ N) := by
  intro hdvd
  rcases hprime.2 ell hdvd with h1 | hN <;> omega

theorem coprime_shift_mod_N_invariant_iter (k j1 j2 N : Nat) :
    (k + j1 * N + j2 * N) % N = k % N := by
  rw [Nat.add_mul_mod_self_right, Nat.add_mul_mod_self_right]

theorem coprime_shift_zero_is_identity (k N : Nat) : k + 0 * N = k := by simp

theorem abgrp_smul_comm_add {G : Type} (grp : AbelianGroup G) (n : Nat) (x y : G) :
    grp.smul n (grp.add x y) = grp.add (grp.smul n x) (grp.smul n y) := by
  induction n with
  | zero => simp [AbelianGroup.smul, grp.zero_add]
  | succ k ih =>
    rw [AbelianGroup.smul_succ, ih, AbelianGroup.smul_succ, AbelianGroup.smul_succ]
    calc grp.add (grp.add x y) (grp.add (grp.smul k x) (grp.smul k y))
        = grp.add x (grp.add y (grp.add (grp.smul k x) (grp.smul k y))) := grp.add_assoc _ _ _
      _ = grp.add x (grp.add (grp.add y (grp.smul k x)) (grp.smul k y)) := by rw [grp.add_assoc]
      _ = grp.add x (grp.add (grp.add (grp.smul k x) y) (grp.smul k y)) := by rw [grp.add_comm y]
      _ = grp.add x (grp.add (grp.smul k x) (grp.add y (grp.smul k y))) := by rw [grp.add_assoc]
      _ = grp.add (grp.add x (grp.smul k x)) (grp.add y (grp.smul k y)) := (grp.add_assoc _ _ _).symm

theorem abgrp_exactOrder_pos {G : Type} (grp : AbelianGroup G) {g : G} {N : Nat}
    (hord : grp.HasExactOrder g N) : 0 < N := hord.1

theorem abgrp_exactOrder_annihilates {G : Type} (grp : AbelianGroup G) {g : G} {N : Nat}
    (hord : grp.HasExactOrder g N) : grp.smul N g = grp.zero := hord.2.1

theorem coprime_scalar_mul_preserves_order {G : Type} (grp : AbelianGroup G)
    {gen : G} {ell N : Nat} (hord : grp.HasExactOrder gen N) (hcop : Nat.Coprime ell N) :
    grp.HasExactOrder (grp.smul ell gen) N := by
  refine ⟨hord.1, ?_, ?_⟩
  · rw [← AbelianGroup.smul_mul_nat, Nat.mul_comm, AbelianGroup.smul_mul_nat,
        hord.2.1, AbelianGroup.smul_zero_pt]
  · intro m hm_pos hm_lt hm_zero
    rw [← AbelianGroup.smul_mul_nat] at hm_zero
    have hdvd : N ∣ m * ell := (grp.exactOrder_smul_eq_zero_iff hord (m * ell)).mp hm_zero
    have hdvd_m : N ∣ m := hcop.symm.dvd_of_dvd_mul_right hdvd
    have hle : N ≤ m := Nat.le_of_dvd hm_pos hdvd_m
    omega

theorem coprime_scalar_mul_dlp_bijection {G : Type} (grp : AbelianGroup G)
    {gen : G} {ell N : Nat} (hord : grp.HasExactOrder gen N) (hcop : Nat.Coprime ell N)
    (k1 k2 : Nat) :
    grp.smul ell (grp.smul k1 gen) = grp.smul ell (grp.smul k2 gen) ↔ k1 % N = k2 % N := by
  rw [← AbelianGroup.smul_mul_nat, ← AbelianGroup.smul_mul_nat,
      grp.exactOrder_smul_eq_iff hord]
  constructor
  · intro heq
    have hN : 0 < N := hord.1
    have h1 : mulByEll ell N (k1 % N) = mulByEll ell N (k2 % N) := by
      unfold mulByEll
      rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod,
          Nat.mul_mod ell (k2 % N), Nat.mod_mod, ← Nat.mul_mod]
      exact heq
    exact coprime_mulByEll_injective ell N (k1 % N) (k2 % N) hcop
      (Nat.mod_lt k1 hN) (Nat.mod_lt k2 hN) h1
  · intro heq
    rw [Nat.mul_mod, heq, ← Nat.mul_mod]

theorem frobenius_trace_zero_disc_neg (p : Int) (hp : 0 < p) :
    (0 : Int) * 0 - 4 * p < 0 := by omega

theorem hasse_discriminant_nonpos (t p : Int) (h : t * t ≤ 4 * p) :
    t * t - 4 * p ≤ 0 := by omega

theorem mat2_pow_zero (X : Mat2) : Mat2.pow X 0 = Mat2.id := rfl

theorem mat2_pow_one (X : Mat2) : Mat2.pow X 1 = X := Mat2.mul_id X

theorem mat2_pow_two (X : Mat2) : Mat2.pow X 2 = Mat2.mul X X := by
  simp [Mat2.pow, Mat2.mul_id]

theorem mat2_tr_zero : Mat2.tr Mat2.zero = 0 := by decide

theorem mat2_det_zero : Mat2.det Mat2.zero = 0 := by decide

theorem mat2_smul_one (X : Mat2) : Mat2.smul 1 X = X := by
  cases X; simp [Mat2.smul]

theorem mat2_smul_zero (X : Mat2) : Mat2.smul 0 X = Mat2.zero := by
  cases X; simp [Mat2.smul, Mat2.zero]

theorem mat2_sub_zero (X : Mat2) : Mat2.sub X Mat2.zero = X := by
  cases X; simp [Mat2.sub, Mat2.zero]

theorem mat2_neg_neg (X : Mat2) : Mat2.neg (Mat2.neg X) = X := by
  cases X; simp [Mat2.neg]

theorem listProd_singleton (a : Nat) : listProd [a] = a := by
  simp [listProd]

theorem listProd_two (a b : Nat) : listProd [a, b] = a * b := by
  simp [listProd]

theorem listProd_append (l1 l2 : List Nat) :
    listProd (l1 ++ l2) = listProd l1 * listProd l2 := by
  induction l1 with
  | nil => simp [listProd]
  | cons a tl ih => simp [listProd, ih, Nat.mul_assoc]

theorem pairwiseCoprime_nil : PairwiseCoprime [] := trivial

theorem pairwiseCoprime_singleton (a : Nat) : PairwiseCoprime [a] := by
  simp [PairwiseCoprime]

end SchoofSeaFrobeniusVsEcdlp

#print axioms SchoofSeaFrobeniusVsEcdlp.master_schoof_vs_prime_ecdlp_asymmetry
#print axioms SchoofSeaFrobeniusVsEcdlp.coprime_mod_ell_non_definable
#print axioms SchoofSeaFrobeniusVsEcdlp.hasse_crt_uniqueness
#print axioms SchoofSeaFrobeniusVsEcdlp.GroupHom.coprime_isogeny_dlp_equiv
#print axioms SchoofSeaFrobeniusVsEcdlp.ell3_elkies_forces_three_dvd_order
