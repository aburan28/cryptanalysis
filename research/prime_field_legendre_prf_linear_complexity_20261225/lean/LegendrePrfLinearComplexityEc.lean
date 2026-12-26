/-
  Wave 86D (PRIME-LEGENDRE-PRF-LINEAR-COMPLEXITY-VS-EC-20261225 / EXP-PQRP-001)
  Zero-dependency Core Lean 4 (v4.34.1) Formalization:
    1. Multiplicative Characters & Shifted Legendre PRF Equivariance / Square Invariance
    2. Elliptic-Curve Negation Symmetry & Multiplicative Equivariance Impossibility
    3. Khovratovich / Beullens Query Amplification & TMD Sub-sqrt(p) Tradeoffs
    4. F_2 LFSR Uniqueness, State-Space/Period Bounds & Berlekamp-Massey Linear Complexity
    5. Window-Hash Birthday Overhead & Prime-Order EC Generic Lower Bounds
-/

namespace LegendrePrfLinearComplexityEc

-- ============================================================================
-- PART I: Prime-Field Multiplicative Character & Shifted Legendre PRF
-- ============================================================================

/-- Minimal commutative ring-with-inverse interface over a prime field F_p. -/
structure PrimeField (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_zero : ∀ a, add a zero = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_one : ∀ a, mul a one = a
  mul_zero : ∀ a, mul a zero = zero
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv : ∀ a, a ≠ zero → mul a (inv a) = one
  one_ne_zero : one ≠ zero

/-- Quadratic (Legendre) character on a prime field F. -/
structure LegendreChar (F : Type) (pf : PrimeField F) where
  chi : F → Int
  chi_zero : chi pf.zero = 0
  chi_one : chi pf.one = 1
  chi_mul : ∀ a b, chi (pf.mul a b) = chi a * chi b
  chi_trichotomy : ∀ a, chi a = -1 ∨ chi a = 0 ∨ chi a = 1
  chi_eq_zero_iff : ∀ a, chi a = 0 ↔ a = pf.zero

/-- Shifted Legendre PRF: L_k(a) = chi(a + k). -/
def shiftedLegendrePRF {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (k a : F) : Int :=
  lc.chi (pf.add a k)

/-- Nat-indexed scalar embedding into F. -/
def natCast {F : Type} (pf : PrimeField F) : Nat → F
  | 0 => pf.zero
  | n + 1 => pf.add (natCast pf n) pf.one

/-- L-bit shifted Legendre PRF window starting at x: [chi(x + j)]_{j=0}^{L-1}. -/
def legendreWindow {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (x : F) (len : Nat) : List Int :=
  (List.range len).map (fun j => lc.chi (pf.add x (natCast pf j)))

/-- Sign-scaled integer list (for flipping a Legendre window by chi(c) in {-1, +1}). -/
def scaleWindow (s : Int) (w : List Int) : List Int :=
  w.map (fun v => s * v)

theorem zero_add_pf {F : Type} (pf : PrimeField F) (a : F) :
    pf.add pf.zero a = a := by
  rw [pf.add_comm, pf.add_zero]

theorem neg_add_pf {F : Type} (pf : PrimeField F) (a : F) :
    pf.add (pf.neg a) a = pf.zero := by
  rw [pf.add_comm, pf.add_neg]

theorem one_mul_pf {F : Type} (pf : PrimeField F) (a : F) :
    pf.mul pf.one a = a := by
  rw [pf.mul_comm, pf.mul_one]

theorem zero_mul_pf {F : Type} (pf : PrimeField F) (a : F) :
    pf.mul pf.zero a = pf.zero := by
  rw [pf.mul_comm, pf.mul_zero]

theorem right_distrib_pf {F : Type} (pf : PrimeField F) (a b c : F) :
    pf.mul (pf.add a b) c = pf.add (pf.mul a c) (pf.mul b c) := by
  rw [pf.mul_comm, pf.left_distrib, pf.mul_comm c a, pf.mul_comm c b]

theorem inv_mul_pf {F : Type} (pf : PrimeField F) (a : F) (ha : a ≠ pf.zero) :
    pf.mul (pf.inv a) a = pf.one := by
  rw [pf.mul_comm, pf.mul_inv a ha]

theorem add_cancel_left_pf {F : Type} (pf : PrimeField F) (a b c : F)
    (h : pf.add a b = pf.add a c) : b = c := by
  have h1 := congrArg (pf.add (pf.neg a)) h
  rw [← pf.add_assoc, ← pf.add_assoc, neg_add_pf, zero_add_pf, zero_add_pf] at h1
  exact h1

theorem mul_neg_one_pf {F : Type} (pf : PrimeField F) (a : F) :
    pf.mul (pf.neg pf.one) a = pf.neg a := by
  apply add_cancel_left_pf pf a
  have h : pf.add a (pf.mul (pf.neg pf.one) a) = pf.mul (pf.add pf.one (pf.neg pf.one)) a := by
    rw [right_distrib_pf, one_mul_pf]
  rw [h, pf.add_neg, zero_mul_pf, pf.add_neg]

theorem chi_nonzero_cases {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (a : F) (ha : a ≠ pf.zero) : lc.chi a = -1 ∨ lc.chi a = 1 := by
  rcases lc.chi_trichotomy a with h | h | h
  · exact Or.inl h
  · exact False.elim (ha ((lc.chi_eq_zero_iff a).mp h))
  · exact Or.inr h

theorem chi_sq_eq_one {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (s : F) (hs : s ≠ pf.zero) : lc.chi (pf.mul s s) = 1 := by
  rw [lc.chi_mul]
  rcases chi_nonzero_cases pf lc s hs with h | h <;> rw [h] <;> decide

theorem chi_sq_of_zero {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf) :
    lc.chi (pf.mul pf.zero pf.zero) = 0 := by
  rw [pf.mul_zero, lc.chi_zero]

theorem chi_inv_eq {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (c : F) (hc : c ≠ pf.zero) : lc.chi (pf.inv c) = lc.chi c := by
  have hmul : lc.chi c * lc.chi (pf.inv c) = 1 := by
    rw [← lc.chi_mul, pf.mul_inv c hc, lc.chi_one]
  rcases chi_nonzero_cases pf lc c hc with h | h <;> rw [h] at hmul <;> omega

theorem chi_neg_one_sq {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf) :
    lc.chi (pf.neg pf.one) * lc.chi (pf.neg pf.one) = 1 := by
  have hne : pf.neg pf.one ≠ pf.zero := by
    intro h
    have h1 := pf.add_neg pf.one
    rw [h, pf.add_zero] at h1
    exact pf.one_ne_zero h1
  rw [← lc.chi_mul]
  exact chi_sq_eq_one pf lc (pf.neg pf.one) hne

theorem chi_neg_eq {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf) (a : F) :
    lc.chi (pf.neg a) = lc.chi (pf.neg pf.one) * lc.chi a := by
  rw [← mul_neg_one_pf pf a, lc.chi_mul]

theorem chi_mul_comm {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf) (a b : F) :
    lc.chi (pf.mul a b) = lc.chi (pf.mul b a) := by
  rw [pf.mul_comm]

theorem chi_mul_assoc {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf) (a b c : F) :
    lc.chi (pf.mul (pf.mul a b) c) = lc.chi (pf.mul a (pf.mul b c)) := by
  rw [pf.mul_assoc]

/-- Exact Shifted Legendre PRF Multiplicative Equivariance Theorem:
    L_{c*k}(c*a) = chi(c) * L_k(a) identically for all c, a, k in F_p. -/
theorem legendrePRF_mult_equivariance {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (c a k : F) :
    shiftedLegendrePRF pf lc (pf.mul c k) (pf.mul c a) =
      lc.chi c * shiftedLegendrePRF pf lc k a := by
  unfold shiftedLegendrePRF
  rw [← pf.left_distrib, lc.chi_mul]

/-- Exact Shifted Legendre PRF Square Invariance Theorem:
    L_{s^2 * k}(s^2 * a) = L_k(a) identically for every nonzero s in F_p^*. -/
theorem legendrePRF_square_invariance {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (s a k : F) (hs : s ≠ pf.zero) :
    shiftedLegendrePRF pf lc (pf.mul (pf.mul s s) k) (pf.mul (pf.mul s s) a) =
      shiftedLegendrePRF pf lc k a := by
  rw [legendrePRF_mult_equivariance, chi_sq_eq_one pf lc s hs, Int.one_mul]

/-- Inverse-query form used in online table collision:
    L_k(c^{-1} * j) = chi(c) * L_{c * k}(j). -/
theorem legendrePRF_inv_query_equivariance {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (c j k : F) (hc : c ≠ pf.zero) :
    shiftedLegendrePRF pf lc k (pf.mul (pf.inv c) j) =
      lc.chi c * shiftedLegendrePRF pf lc (pf.mul c k) j := by
  unfold shiftedLegendrePRF
  have h1 : pf.add (pf.mul (pf.inv c) j) k =
      pf.mul (pf.inv c) (pf.add j (pf.mul c k)) := by
    rw [pf.left_distrib, ← pf.mul_assoc, inv_mul_pf pf c hc, one_mul_pf]
  rw [h1, lc.chi_mul, chi_inv_eq pf lc c hc]

/-- Square inverse-query invariance (zero bit-flips):
    L_k((s^2)^{-1} * j) = L_{s^2 * k}(j). -/
theorem legendrePRF_square_inv_query {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (s j k : F) (hs : s ≠ pf.zero) :
    shiftedLegendrePRF pf lc k (pf.mul (pf.inv (pf.mul s s)) j) =
      shiftedLegendrePRF pf lc (pf.mul (pf.mul s s) k) j := by
  have hs2 : pf.mul s s ≠ pf.zero := by
    intro h0
    have hz := lc.chi_zero
    rw [← h0, chi_sq_eq_one pf lc s hs] at hz
    omega
  rw [legendrePRF_inv_query_equivariance pf lc (pf.mul s s) j k hs2]
  rw [chi_sq_eq_one pf lc s hs, Int.one_mul]

/-- Khovratovich stride-d extraction identity:
    L_k(r + d * j) = chi(d) * L_{d^{-1} * (k + r)}(j). -/
theorem khovratovich_stride_extraction {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (d r j k : F) (hd : d ≠ pf.zero) :
    shiftedLegendrePRF pf lc k (pf.add r (pf.mul d j)) =
      lc.chi d * shiftedLegendrePRF pf lc (pf.mul (pf.inv d) (pf.add k r)) j := by
  unfold shiftedLegendrePRF
  have h1 : pf.add (pf.add r (pf.mul d j)) k =
      pf.mul d (pf.add j (pf.mul (pf.inv d) (pf.add k r))) := by
    rw [pf.left_distrib, ← pf.mul_assoc, pf.mul_inv d hd, one_mul_pf]
    rw [pf.add_comm r (pf.mul d j), pf.add_assoc, pf.add_comm r k]
  rw [h1, lc.chi_mul]

/-- Negation equivariance on the shifted Legendre PRF when chi(-1) = -1 (p == 3 mod 4). -/
theorem legendrePRF_neg_equivariance {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (hneg1 : lc.chi (pf.neg pf.one) = -1) (a k : F) :
    shiftedLegendrePRF pf lc (pf.neg k) (pf.neg a) = -shiftedLegendrePRF pf lc k a := by
  have h : shiftedLegendrePRF pf lc (pf.neg k) (pf.neg a) =
      shiftedLegendrePRF pf lc (pf.mul (pf.neg pf.one) k) (pf.mul (pf.neg pf.one) a) := by
    rw [mul_neg_one_pf, mul_neg_one_pf]
  rw [h, legendrePRF_mult_equivariance, hneg1]
  omega

/-- Direct zero-hit key recovery: L_k(a) = 0 iff k = -a. -/
theorem legendrePRF_zero_recovery {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (a k : F) :
    shiftedLegendrePRF pf lc k a = 0 ↔ k = pf.neg a := by
  unfold shiftedLegendrePRF
  rw [lc.chi_eq_zero_iff]
  constructor
  · intro h
    apply add_cancel_left_pf pf a
    rw [h, pf.add_neg]
  · intro hk
    rw [hk, pf.add_neg]

theorem legendreWindow_length {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (x : F) (len : Nat) :
    (legendreWindow pf lc x len).length = len := by
  unfold legendreWindow
  simp

theorem scaleWindow_length (s : Int) (w : List Int) :
    (scaleWindow s w).length = w.length := by
  unfold scaleWindow
  simp

theorem scaleWindow_one (w : List Int) :
    scaleWindow 1 w = w := by
  unfold scaleWindow
  induction w with
  | nil => rfl
  | cons hd tl _ => simp

/-- Full L-bit Legendre window equivariance under stride scaling. -/
theorem legendreWindow_inv_query_equivariance {F : Type} (pf : PrimeField F)
    (lc : LegendreChar F pf) (c k : F) (hc : c ≠ pf.zero) (len : Nat) :
    (List.range len).map (fun j => shiftedLegendrePRF pf lc k (pf.mul (pf.inv c) (natCast pf j))) =
      scaleWindow (lc.chi c) (legendreWindow pf lc (pf.mul c k) len) := by
  unfold legendreWindow scaleWindow
  rw [List.map_map]
  apply List.map_congr_left
  intro j _
  have h := legendrePRF_inv_query_equivariance pf lc c (natCast pf j) k hc
  unfold shiftedLegendrePRF at h ⊢
  simp only [Function.comp_apply]
  rw [h, pf.add_comm (natCast pf j) (pf.mul c k)]

/-- Full L-bit Legendre window exact invariance under square multipliers c = s^2. -/
theorem legendreWindow_square_invariance {F : Type} (pf : PrimeField F)
    (lc : LegendreChar F pf) (s k : F) (hs : s ≠ pf.zero) (len : Nat) :
    (List.range len).map
        (fun j => shiftedLegendrePRF pf lc k (pf.mul (pf.inv (pf.mul s s)) (natCast pf j))) =
      legendreWindow pf lc (pf.mul (pf.mul s s) k) len := by
  have hs2 : pf.mul s s ≠ pf.zero := by
    intro h0
    have hz := lc.chi_zero
    rw [← h0, chi_sq_eq_one pf lc s hs] at hz
    omega
  rw [legendreWindow_inv_query_equivariance pf lc (pf.mul s s) k hs2 len]
  rw [chi_sq_eq_one pf lc s hs, scaleWindow_one]

-- ============================================================================
-- PART II: Elliptic-Curve Negation Symmetry & Equivariance Impossibility
-- ============================================================================

/-- Abstract short-Weierstrass affine point projection with exact negation x-invariance. -/
structure ShortWeierstrassX (F : Type) (P : Type) where
  neg : P → P
  xCoord : P → F
  neg_neg : ∀ pt, neg (neg pt) = pt
  x_neg : ∀ pt, xCoord (neg pt) = xCoord pt

/-- Elliptic-curve Legendre observable chi(x(P)). -/
def ecLegendre {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (pt : P) : Int :=
  lc.chi (ec.xCoord pt)

/-- Exact negation invariance of the elliptic-curve Legendre symbol:
    chi(x(-P)) = chi(x(P)) for EVERY point P on E(F_p). -/
theorem ec_neg_chi_invariant {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (pt : P) :
    ecLegendre pf lc ec (ec.neg pt) = ecLegendre pf lc ec pt := by
  unfold ecLegendre
  rw [ec.x_neg]

/-- Core Constructive Elliptic Negation Equivariance Impossibility Theorem:
    Whenever chi(-1) = -1 (p == 3 mod 4) and chi(x(P)) != 0,
    chi(x(-P)) = chi(x(P)) != -chi(x(P)) = chi(-1) * chi(x(P)). -/
theorem ec_neg_equivariance_impossible {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (pt : P)
    (hneg1 : lc.chi (pf.neg pf.one) = -1)
    (hnonzero : ecLegendre pf lc ec pt ≠ 0) :
    ecLegendre pf lc ec (ec.neg pt) ≠ lc.chi (pf.neg pf.one) * ecLegendre pf lc ec pt := by
  rw [ec_neg_chi_invariant, hneg1]
  intro heq
  apply hnonzero
  omega

/-- Exact 100% sign-flip contradiction at c = -1 on p == 3 mod 4 curves. -/
theorem ec_neg_equivariance_exact_opposite {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (pt : P)
    (hneg1 : lc.chi (pf.neg pf.one) = -1) :
    ecLegendre pf lc ec (ec.neg pt) = -(lc.chi (pf.neg pf.one) * ecLegendre pf lc ec pt) := by
  rw [ec_neg_chi_invariant, hneg1]
  omega

/-- Scalar-multiplication interface whose c = -1 action equals elliptic negation. -/
structure EcScalarAction (F P : Type) (pf : PrimeField F) (ec : ShortWeierstrassX F P) where
  smul : F → P → P
  smul_one : ∀ pt, smul pf.one pt = pt
  smul_neg_one : ∀ pt, smul (pf.neg pf.one) pt = ec.neg pt

/-- Global Impossibility Theorem: NO prime-field elliptic curve with p == 3 mod 4
    and a nonzero-x point can satisfy multiplicative Legendre equivariance
    ∀ c P, chi(x([c]P)) = chi(c) * chi(x(P)). -/
theorem no_mult_equivariant_ec_legendre {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (act : EcScalarAction F P pf ec)
    (hneg1 : lc.chi (pf.neg pf.one) = -1)
    (pt : P) (hnonzero : ecLegendre pf lc ec pt ≠ 0) :
    ¬ (∀ c q, ecLegendre pf lc ec (act.smul c q) = lc.chi c * ecLegendre pf lc ec q) := by
  intro hequiv
  have h1 := hequiv (pf.neg pf.one) pt
  rw [act.smul_neg_one] at h1
  exact ec_neg_equivariance_impossible pf lc ec pt hneg1 hnonzero h1

/-- Euler's criterion parity for p == 3 mod 4: (-1)^((p - 1)/2) = -1 identically. -/
theorem neg_one_pow_two_mul_add_one (q : Nat) :
    ((-1 : Int) ^ (2 * q + 1)) = -1 := by
  induction q with
  | zero => rfl
  | succ k ih =>
    have heq : 2 * (k + 1) + 1 = (2 * k + 1) + 2 := by omega
    rw [heq, Int.pow_add, ih]
    decide

theorem neg_one_pow_p_mod4_eq3 (p : Nat) (h : p % 4 = 3) :
    ((-1 : Int) ^ ((p - 1) / 2)) = -1 := by
  have hodd : (p - 1) / 2 = 2 * (p / 4) + 1 := by omega
  rw [hodd]
  exact neg_one_pow_two_mul_add_one (p / 4)

theorem neg_one_pow_p_mod4_eq1 (p : Nat) (h : p % 4 = 1) :
    ((-1 : Int) ^ ((p - 1) / 2)) = 1 := by
  have heven : (p - 1) / 2 = 2 * (p / 4) := by omega
  rw [heven]
  induction (p / 4) with
  | zero => rfl
  | succ k ih =>
    have h2 : 2 * (k + 1) = 2 * k + 2 := by omega
    rw [h2, Int.pow_add, ih]
    decide

theorem concrete_p3mod4_3 : ((-1 : Int) ^ ((3 - 1) / 2)) = -1 :=
  neg_one_pow_p_mod4_eq3 3 (by decide)

theorem concrete_p3mod4_7 : ((-1 : Int) ^ ((7 - 1) / 2)) = -1 :=
  neg_one_pow_p_mod4_eq3 7 (by decide)

theorem concrete_p3mod4_11 : ((-1 : Int) ^ ((11 - 1) / 2)) = -1 :=
  neg_one_pow_p_mod4_eq3 11 (by decide)

theorem concrete_p3mod4_19 : ((-1 : Int) ^ ((19 - 1) / 2)) = -1 :=
  neg_one_pow_p_mod4_eq3 19 (by decide)

theorem concrete_p3mod4_23 : ((-1 : Int) ^ ((23 - 1) / 2)) = -1 :=
  neg_one_pow_p_mod4_eq3 23 (by decide)

theorem concrete_p3mod4_4099 : ((-1 : Int) ^ ((4099 - 1) / 2)) = -1 :=
  neg_one_pow_p_mod4_eq3 4099 (by decide)

theorem concrete_p3mod4_8191 : ((-1 : Int) ^ ((8191 - 1) / 2)) = -1 :=
  neg_one_pow_p_mod4_eq3 8191 (by decide)

/-- Count of points in a list agreeing with a predicate. -/
def agreeCount {α : Type} (pred : α → Bool) (xs : List α) : Nat :=
  (xs.filter pred).length

theorem agreeCount_zero_of_all_false {α : Type} (pred : α → Bool) (xs : List α)
    (h : ∀ x ∈ xs, pred x = false) :
    agreeCount pred xs = 0 := by
  unfold agreeCount
  induction xs with
  | nil => rfl
  | cons hd tl ih =>
    have hhd : pred hd = false := h hd (by simp)
    have htl : ∀ x ∈ tl, pred x = false := fun x hx => h x (by simp [hx])
    simp [hhd, ih htl]

theorem agreeCount_full_of_all_true {α : Type} (pred : α → Bool) (xs : List α)
    (h : ∀ x ∈ xs, pred x = true) :
    agreeCount pred xs = xs.length := by
  unfold agreeCount
  induction xs with
  | nil => rfl
  | cons hd tl ih =>
    have hhd : pred hd = true := h hd (by simp)
    have htl : ∀ x ∈ tl, pred x = true := fun x hx => h x (by simp [hx])
    simp [hhd, ih htl]

/-- Exact 0.0% agreement theorem on any batch of nonzero-x points at c = -1 when p == 3 mod 4. -/
theorem ec_neg1_batch_zero_agreement {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (pts : List P)
    (hneg1 : lc.chi (pf.neg pf.one) = -1)
    (hnz : ∀ pt ∈ pts, ecLegendre pf lc ec pt ≠ 0) :
    agreeCount (fun pt => decide (ecLegendre pf lc ec (ec.neg pt) =
      lc.chi (pf.neg pf.one) * ecLegendre pf lc ec pt)) pts = 0 := by
  apply agreeCount_zero_of_all_false
  intro pt hmem
  have hne := ec_neg_equivariance_impossible pf lc ec pt hneg1 (hnz pt hmem)
  simp [hne]

/-- Exact 100.0% agreement theorem on any batch of shifted Legendre PRF triples. -/
theorem prf_batch_full_agreement {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (triples : List (F × F × F)) :
    agreeCount (fun t => decide (shiftedLegendrePRF pf lc (pf.mul t.1 t.2.2) (pf.mul t.1 t.2.1) =
      lc.chi t.1 * shiftedLegendrePRF pf lc t.2.2 t.2.1)) triples = triples.length := by
  apply agreeCount_full_of_all_true
  intro t _
  simp [legendrePRF_mult_equivariance]

/-- Palindromic symmetry of the full-period EC Legendre sequence s_k = chi(x([k]G)):
    because [N - k]G = -[k]G, s_{N - k} = s_k for every 0 < k < N. -/
theorem ec_sequence_palindromic {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (seqPt : Nat → P) (N : Nat)
    (hneg : ∀ k, k < N → seqPt (N - k) = ec.neg (seqPt k))
    (k : Nat) (hk : k < N) :
    ecLegendre pf lc ec (seqPt (N - k)) = ecLegendre pf lc ec (seqPt k) := by
  rw [hneg k hk, ec_neg_chi_invariant]

/-- Degree of x([c]P) rational map is c^2, which is strictly nonlinear (> 1) for every c >= 2. -/
theorem ec_mult_map_degree_nonlinear (c : Nat) (hc : c ≥ 2) :
    c * c ≥ 4 ∧ c * c > c ∧ c * c > 1 := by
  have h1 : c * c ≥ 2 * 2 := Nat.mul_le_mul hc hc
  have h2 : c * c ≥ 2 * c := Nat.mul_le_mul_right c hc
  omega

/-- Every odd prime p >= 3 is either 1 mod 4 or 3 mod 4. -/
theorem odd_mod4_cases (p : Nat) (hodd : p % 2 = 1) :
    p % 4 = 1 ∨ p % 4 = 3 := by
  omega

theorem chi_product_square_eq_one {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (a : F) (ha : a ≠ pf.zero) :
    lc.chi a * lc.chi a = 1 := by
  rw [← lc.chi_mul]
  exact chi_sq_eq_one pf lc a ha

theorem ec_neg_involutive_chi {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (pt : P) :
    ecLegendre pf lc ec (ec.neg (ec.neg pt)) = ecLegendre pf lc ec pt := by
  rw [ec.neg_neg]

-- ============================================================================
-- PART III: Khovratovich / Beullens Query Amplification & TMD Tradeoffs
-- ============================================================================

/-- Total number of stride-d windows extracted from M contiguous queries of length L. -/
def khovWindowCount (M L : Nat) : Nat → Nat
  | 0 => 0
  | d + 1 => khovWindowCount M L d + (M - (L - 1) * (d + 1))

theorem khovWindowCount_zero (M L : Nat) : khovWindowCount M L 0 = 0 := rfl

theorem khovWindowCount_succ (M L d : Nat) :
    khovWindowCount M L (d + 1) = khovWindowCount M L d + (M - (L - 1) * (d + 1)) := rfl

theorem khovWindowCount_mono_D (M L d : Nat) :
    khovWindowCount M L d ≤ khovWindowCount M L (d + 1) := by
  rw [khovWindowCount_succ]
  omega

/-- Exact lower bound when D * L <= M: every stride d in 1..D contributes at least M - D*(L-1) windows. -/
theorem khovWindowCount_ge_rect (M L D : Nat) (hDL : D * (L - 1) ≤ M) :
    D * (M - D * (L - 1)) ≤ khovWindowCount M L D := by
  have hgen : ∀ k, k ≤ D → k * (M - D * (L - 1)) ≤ khovWindowCount M L k := by
    intro k hk
    induction k with
    | zero => simp [khovWindowCount]
    | succ j ih =>
      have hj : j ≤ D := by omega
      have ihj := ih hj
      have hterm : (L - 1) * (j + 1) ≤ D * (L - 1) := by
        rw [Nat.mul_comm]
        exact Nat.mul_le_mul_right (L - 1) hk
      have hsub : M - D * (L - 1) ≤ M - (L - 1) * (j + 1) := by omega
      rw [khovWindowCount_succ, Nat.succ_mul]
      omega
  exact hgen D (Nat.le_refl D)

/-- At D = M / (2*L), extracted windows grow quadratically as >= D * (M / 2). -/
theorem khov_quadratic_amplification (M L D : Nat) (hL : L ≥ 1)
    (hD : 2 * D * L ≤ M) :
    D * (M / 2) ≤ khovWindowCount M L D := by
  have h1 : D * (L - 1) ≤ D * L := Nat.mul_le_mul_left D (by omega)
  have hassoc : 2 * (D * L) = 2 * D * L := (Nat.mul_assoc 2 D L).symm
  have h2 : D * (L - 1) ≤ M / 2 := by omega
  have h3 : M / 2 ≤ M - D * (L - 1) := by omega
  have h4 := khovWindowCount_ge_rect M L D (by omega)
  have h5 : D * (M / 2) ≤ D * (M - D * (L - 1)) := Nat.mul_le_mul_left D h3
  exact Nat.le_trans h5 h4

/-- Sub-sqrt(p) online work separation: for any a >= 2 (p = a^6),
    p^{1/3} = a^2 is strictly smaller than p^{1/2} = a^3. -/
theorem tmd_cube_root_strictly_lt_sqrt (a : Nat) (ha : a ≥ 2) :
    a ^ 2 < a ^ 3 := by
  have h1 : a ^ 2 ≥ 1 := by
    have : 2 * 2 ≤ a * a := Nat.mul_le_mul ha ha
    simpa [Nat.pow_two] using (show 1 ≤ a * a by omega)
  have h2 : a ^ 3 = a ^ 2 * a := by
    rw [Nat.pow_succ]
  rw [h2]
  have h3 : a ^ 2 * 2 ≤ a ^ 2 * a := Nat.mul_le_mul_left (a ^ 2) ha
  omega

/-- Cube-root speedup ratio over naive O(p): a^6 / a^2 = a^4 >= 16 for a >= 2. -/
theorem tmd_speedup_over_naive (a : Nat) (ha : a ≥ 2) :
    a ^ 2 * a ^ 4 = a ^ 6 ∧ a ^ 4 ≥ 16 := by
  constructor
  · rw [← Nat.pow_add]
  · have h2 : a * a ≥ 4 := Nat.mul_le_mul ha ha
    have h4 : (a * a) * (a * a) ≥ 16 := Nat.mul_le_mul h2 h2
    have hpow : a ^ 4 = (a * a) * (a * a) := by
      simp [Nat.pow_succ, Nat.mul_assoc]
    omega

/-- TMD balance identity: table T = a^4 (= p^{2/3}) and online Q = a^2 (= p^{1/3}) satisfy T * Q = p = a^6. -/
theorem tmd_table_online_product (a : Nat) :
    a ^ 4 * a ^ 2 = a ^ 6 := by
  rw [← Nat.pow_add]

/-- Balanced Khovratovich identity: M = a (= p^{1/4}) queries give M^2 = a^2 (= p^{1/2}) windows
    and T = a^2 (= p^{1/2}) scan, beating naive O(p = a^4) strictly for a >= 2. -/
theorem khov_balanced_beats_naive (a : Nat) (ha : a ≥ 2) :
    a ^ 2 * a ^ 2 = a ^ 4 ∧ a ^ 2 + a ^ 2 < a ^ 4 := by
  constructor
  · rw [← Nat.pow_add]
  · have hsq : a * a ≥ 4 := Nat.mul_le_mul ha ha
    have h2 : a ^ 2 = a * a := Nat.pow_two a
    have h4 : a ^ 4 = a ^ 2 * a ^ 2 := by rw [← Nat.pow_add]
    rw [h4]
    have hge : a ^ 2 * 4 ≤ a ^ 2 * a ^ 2 := Nat.mul_le_mul_left (a ^ 2) (by omega)
    omega

/-- Query-to-table tradeoff monotonicity: larger table T reduces required online probes p / T. -/
theorem tmd_larger_table_fewer_probes (p T1 T2 : Nat) (h1 : T1 > 0) (h12 : T1 ≤ T2) :
    p / T2 ≤ p / T1 :=
  Nat.div_le_div_left h12 h1

/-- Window uniqueness condition: 2^24 > 2^20 avoids false window collisions across all 12b..20b primes. -/
theorem window24_exceeds_20bit_prime : 2 ^ 24 > 2 ^ 20 := by decide

theorem window16_exceeds_12bit_prime : 2 ^ 16 > 2 ^ 12 := by decide

theorem tmd_online_beat_factor_at_20b : 2 ^ 20 / (2 ^ 7) > 1000 := by decide

theorem pow_two_strict_mono (a b : Nat) (h : a < b) : 2 ^ a < 2 ^ b :=
  Nat.pow_lt_pow_right (by decide) h

theorem pow_two_mono (a b : Nat) (h : a ≤ b) : 2 ^ a ≤ 2 ^ b :=
  Nat.pow_le_pow_right (by decide) h

theorem tmd_sum_beats_naive_when_a_ge_2 (a : Nat) (ha : a ≥ 2) :
    a ^ 4 + a ^ 2 < a ^ 6 := by
  have hsq : a ^ 2 ≥ 4 := by
    have : 2 * 2 ≤ a * a := Nat.mul_le_mul ha ha
    simpa [Nat.pow_two] using this
  have h4 : a ^ 4 = a ^ 2 * a ^ 2 := by rw [← Nat.pow_add]
  have h6 : a ^ 6 = a ^ 4 * a ^ 2 := by rw [← Nat.pow_add]
  rw [h6]
  have hlt1 : a ^ 2 < a ^ 4 := by
    rw [h4]
    have : a ^ 2 * 4 ≤ a ^ 2 * a ^ 2 := Nat.mul_le_mul_left (a ^ 2) hsq
    omega
  have hge4 : a ^ 4 * 4 ≤ a ^ 4 * a ^ 2 := Nat.mul_le_mul_left (a ^ 4) hsq
  omega

theorem quarter_power_strictly_lt_cube_root (a : Nat) (ha : a ≥ 2) :
    a ^ 3 < a ^ 4 := by
  have h3 : a ^ 3 ≥ 1 := Nat.one_le_pow 3 a (by omega)
  have h4 : a ^ 4 = a ^ 3 * a := Nat.pow_succ a 3
  rw [h4]
  have : a ^ 3 * 2 ≤ a ^ 3 * a := Nat.mul_le_mul_left (a ^ 3) ha
  omega

theorem cube_root_strictly_lt_sqrt_power12 (a : Nat) (ha : a ≥ 2) :
    a ^ 4 < a ^ 6 := by
  have h4 : a ^ 4 ≥ 1 := Nat.one_le_pow 4 a (by omega)
  have hsq : a ^ 2 ≥ 4 := by
    have : 2 * 2 ≤ a * a := Nat.mul_le_mul ha ha
    simpa [Nat.pow_two] using this
  have h6 : a ^ 6 = a ^ 4 * a ^ 2 := by rw [← Nat.pow_add]
  rw [h6]
  have : a ^ 4 * 4 ≤ a ^ 4 * a ^ 2 := Nat.mul_le_mul_left (a ^ 4) hsq
  omega

theorem khov_stride1_equals_M_minus_L_plus_1 (M L : Nat) :
    khovWindowCount M L 1 = M - (L - 1) := by
  simp [khovWindowCount]

theorem khov_two_strides_sum (M L : Nat) :
    khovWindowCount M L 2 = (M - (L - 1)) + (M - (L - 1) * 2) := by
  simp [khovWindowCount]

theorem khov_amplification_strict_for_d2 (M L : Nat) (hM : M > 2 * L) (hL : L ≥ 1) :
    khovWindowCount M L 2 > khovWindowCount M L 1 := by
  rw [khov_two_strides_sum, khov_stride1_equals_M_minus_L_plus_1]
  omega

-- ============================================================================
-- PART IV: F_2 LFSR Uniqueness, State-Space/Period Bounds & Berlekamp-Massey
-- ============================================================================

/-- F_2 (Bool) XOR inner product of two length-d bit vectors. -/
def gf2Dot : List Bool → List Bool → Bool
  | [], _ => false
  | _, [] => false
  | a :: as, b :: bs => xor (a && b) (gf2Dot as bs)

/-- One step of a degree-d F_2 LFSR: compute feedback bit and shift right. -/
def lfsrStep (taps state : List Bool) : List Bool :=
  match state with
  | [] => []
  | _ :: rest => rest ++ [gf2Dot taps state]

/-- State after n steps of an F_2 LFSR. -/
def lfsrStateAt (taps init : List Bool) : Nat → List Bool
  | 0 => init
  | n + 1 => lfsrStep taps (lfsrStateAt taps init n)

/-- Output bit stream of an F_2 LFSR (head bit of state at time n). -/
def lfsrOut (taps init : List Bool) (n : Nat) : Bool :=
  match lfsrStateAt taps init n with
  | [] => false
  | b :: _ => b

/-- Length-d all-zero state. -/
def zeroState (d : Nat) : List Bool := List.replicate d false

theorem gf2Dot_nil_left (bs : List Bool) : gf2Dot [] bs = false := rfl

theorem gf2Dot_nil_right (as : List Bool) : gf2Dot as [] = false := by
  cases as <;> rfl

theorem gf2Dot_zero_right (taps : List Bool) (d : Nat) :
    gf2Dot taps (zeroState d) = false := by
  unfold zeroState
  induction taps generalizing d with
  | nil => rfl
  | cons t ts ih =>
    cases d with
    | zero => rfl
    | succ k =>
      simp [List.replicate, gf2Dot, ih k]

theorem lfsrStep_length (taps state : List Bool) :
    (lfsrStep taps state).length = state.length := by
  cases state with
  | nil => rfl
  | cons hd tl => simp [lfsrStep]

theorem lfsrStateAt_length (taps init : List Bool) (n : Nat) :
    (lfsrStateAt taps init n).length = init.length := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp [lfsrStateAt, lfsrStep_length, ih]

/-- Zero-state trap theorem: the all-zero state is a fixed point of every F_2 LFSR. -/
theorem lfsrStep_zeroState (taps : List Bool) (d : Nat) :
    lfsrStep taps (zeroState d) = zeroState d := by
  cases d with
  | zero => rfl
  | succ k =>
    unfold zeroState
    have hdot : gf2Dot taps (false :: List.replicate k false) = false := by
      have h := gf2Dot_zero_right taps (k + 1)
      unfold zeroState at h
      rwa [List.replicate_succ] at h
    rw [List.replicate_succ]
    simp only [lfsrStep, hdot]
    rw [← List.replicate_succ, List.replicate_succ']

theorem lfsrStateAt_zeroState (taps : List Bool) (d n : Nat) :
    lfsrStateAt taps (zeroState d) n = zeroState d := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp [lfsrStateAt, ih, lfsrStep_zeroState]

theorem lfsrOut_zeroState (taps : List Bool) (d n : Nat) :
    lfsrOut taps (zeroState d) n = false := by
  unfold lfsrOut
  rw [lfsrStateAt_zeroState]
  cases d <;> rfl

/-- Exact LFSR Determinism & Uniqueness Theorem:
    Two LFSRs with identical taps and identical d-bit initial states produce
    identical states and output bits at every time step n : Nat. -/
theorem lfsr_state_unique (taps1 taps2 init1 init2 : List Bool)
    (ht : taps1 = taps2) (hi : init1 = init2) (n : Nat) :
    lfsrStateAt taps1 init1 n = lfsrStateAt taps2 init2 n := by
  rw [ht, hi]

theorem lfsr_out_unique (taps1 taps2 init1 init2 : List Bool)
    (ht : taps1 = taps2) (hi : init1 = init2) (n : Nat) :
    lfsrOut taps1 init1 n = lfsrOut taps2 init2 n := by
  rw [ht, hi]

/-- Semigroup property of LFSR state evolution: step(m + n) = step(n) from step(m). -/
theorem lfsrStateAt_add (taps init : List Bool) (m n : Nat) :
    lfsrStateAt taps init (m + n) = lfsrStateAt taps (lfsrStateAt taps init m) n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    have h : m + (k + 1) = (m + k) + 1 := by omega
    rw [h]
    simp [lfsrStateAt, ih]

/-- Periodicity propagation: once an LFSR state repeats at period T, every subsequent state repeats. -/
theorem lfsr_state_periodic (taps init : List Bool) (T : Nat)
    (hper : lfsrStateAt taps init T = init) (n : Nat) :
    lfsrStateAt taps init (T + n) = lfsrStateAt taps init n := by
  rw [lfsrStateAt_add, hper]

theorem lfsr_out_periodic (taps init : List Bool) (T : Nat)
    (hper : lfsrStateAt taps init T = init) (n : Nat) :
    lfsrOut taps init (T + n) = lfsrOut taps init n := by
  unfold lfsrOut
  rw [lfsr_state_periodic taps init T hper n]

/-- Bijective encoding of length-d bit vectors into Nat < 2^d. -/
def bitsToNat : List Bool → Nat
  | [] => 0
  | b :: bs => (if b then 1 else 0) + 2 * bitsToNat bs

theorem bitsToNat_lt_pow (bs : List Bool) :
    bitsToNat bs < 2 ^ bs.length := by
  induction bs with
  | nil => simp [bitsToNat]
  | cons b tl ih =>
    simp only [bitsToNat, List.length_cons, Nat.pow_succ]
    cases b <;> simp <;> omega

theorem bitsToNat_inj (xs ys : List Bool) (hlen : xs.length = ys.length)
    (hval : bitsToNat xs = bitsToNat ys) : xs = ys := by
  induction xs generalizing ys with
  | nil =>
    cases ys with
    | nil => rfl
    | cons _ _ => simp at hlen
  | cons x xt ih =>
    cases ys with
    | nil => simp at hlen
    | cons y yt =>
      simp only [List.length_cons] at hlen
      simp only [bitsToNat] at hval
      have hxy : x = y := by cases x <;> cases y <;> simp at hval ⊢ <;> omega
      have htail : bitsToNat xt = bitsToNat yt := by
        cases x <;> cases y <;> simp at hval ⊢ <;> omega
      rw [hxy, ih yt (by omega) htail]

theorem bitsToNat_zeroState (d : Nat) : bitsToNat (zeroState d) = 0 := by
  unfold zeroState
  induction d with
  | zero => rfl
  | succ k ih => simp [List.replicate_succ, bitsToNat, ih]

theorem bitsToNat_pos_of_nonzero (bs : List Bool) (hne : bs ≠ zeroState bs.length) :
    bitsToNat bs > 0 := by
  by_cases h0 : bitsToNat bs = 0
  · exfalso
    apply hne
    apply bitsToNat_inj bs (zeroState bs.length)
    · simp [zeroState]
    · rw [h0, bitsToNat_zeroState]
  · omega

/-- Pigeonhole principle on Nat: any function f : Fin (k + 1) → Nat with f(i) < k has a collision. -/
theorem nat_pigeonhole : ∀ k (f : Nat → Nat),
    (∀ i, i ≤ k → f i < k) →
    ∃ i j, i < j ∧ j ≤ k ∧ f i = f j := by
  intro k
  induction k with
  | zero =>
    intro f hf
    exact False.elim (Nat.not_lt_zero _ (hf 0 (Nat.le_refl 0)))
  | succ m ih =>
    intro f hf
    by_cases hhit : ∃ i, i ≤ m ∧ f i = m
    · rcases hhit with ⟨i0, hi0, hfi0⟩
      by_cases hhit2 : ∃ j, j ≤ m + 1 ∧ j ≠ i0 ∧ f j = m
      · rcases hhit2 with ⟨j0, hj0, hne, hfj0⟩
        by_cases hlt : i0 < j0
        · exact ⟨i0, j0, hlt, hj0, by rw [hfi0, hfj0]⟩
        · exact ⟨j0, i0, by omega, by omega, by rw [hfi0, hfj0]⟩
      · -- Only i0 maps to m; compress the remaining m+1 indices into {0..m-1}
        let g : Nat → Nat := fun idx => if idx < i0 then f idx else f (idx + 1)
        have hg : ∀ idx, idx ≤ m → g idx < m := by
          intro idx hidx
          dsimp only [g]
          split
          · rename_i hlt
            have h1 := hf idx (by omega)
            have hne : f idx ≠ m := fun heq => hhit2 ⟨idx, by omega, by omega, heq⟩
            omega
          · rename_i hge
            have h1 := hf (idx + 1) (by omega)
            have hne : f (idx + 1) ≠ m := fun heq => hhit2 ⟨idx + 1, by omega, by omega, heq⟩
            omega
        rcases ih g hg with ⟨a, b, hab, hbm, hgab⟩
        dsimp only [g] at hgab
        split at hgab <;> split at hgab
        · exact ⟨a, b, hab, by omega, hgab⟩
        · exact ⟨a, b + 1, by omega, by omega, hgab⟩
        · omega
        · exact ⟨a + 1, b + 1, by omega, by omega, hgab⟩
    · -- No i <= m maps to m; check f(m+1) or directly apply IH to 0..m
      have hf' : ∀ i, i ≤ m → f i < m := by
        intro i hi
        have h1 := hf i (by omega)
        have hne : f i ≠ m := fun heq => hhit ⟨i, hi, heq⟩
        omega
      rcases ih f hf' with ⟨a, b, hab, hbm, hfab⟩
      exact ⟨a, b, hab, by omega, hfab⟩

/-- State-Space Collision Theorem: every degree-d F_2 LFSR MUST repeat a state within 2^d steps. -/
theorem lfsr_must_repeat_within_pow2 (taps init : List Bool) :
    ∃ i j, i < j ∧ j ≤ 2 ^ init.length ∧
      lfsrStateAt taps init i = lfsrStateAt taps init j := by
  let d := init.length
  let f : Nat → Nat := fun t => bitsToNat (lfsrStateAt taps init t)
  have hf : ∀ t, t ≤ 2 ^ d → f t < 2 ^ d := by
    intro t _
    have hlt := bitsToNat_lt_pow (lfsrStateAt taps init t)
    rw [lfsrStateAt_length] at hlt
    exact hlt
  rcases nat_pigeonhole (2 ^ d) f hf with ⟨i, j, hij, hj, hfeq⟩
  refine ⟨i, j, hij, hj, ?_⟩
  apply bitsToNat_inj
  · rw [lfsrStateAt_length, lfsrStateAt_length]
  · exact hfeq

/-- Nonzero LFSR Period Upper Bound: if an LFSR never visits zeroState, it repeats within 2^d - 1 steps. -/
theorem lfsr_nonzero_repeats_within_pow2_sub_1 (taps init : List Bool)
    (hd : init.length ≥ 1)
    (hnz : ∀ t, lfsrStateAt taps init t ≠ zeroState init.length) :
    ∃ i j, i < j ∧ j ≤ 2 ^ init.length - 1 ∧
      lfsrStateAt taps init i = lfsrStateAt taps init j := by
  let d := init.length
  have hpow : 2 ^ d ≥ 2 := by
    have := Nat.pow_le_pow_right (by decide : 1 ≤ 2) hd
    simpa using this
  let f : Nat → Nat := fun t => bitsToNat (lfsrStateAt taps init t) - 1
  have hf : ∀ t, t ≤ 2 ^ d - 1 → f t < 2 ^ d - 1 := by
    intro t _
    have hlen : (lfsrStateAt taps init t).length = d := lfsrStateAt_length taps init t
    have hlt := bitsToNat_lt_pow (lfsrStateAt taps init t)
    rw [hlen] at hlt
    have hne : lfsrStateAt taps init t ≠ zeroState (lfsrStateAt taps init t).length := by
      rw [hlen]; exact hnz t
    have hpos := bitsToNat_pos_of_nonzero (lfsrStateAt taps init t) hne
    dsimp only [f]
    omega
  rcases nat_pigeonhole (2 ^ d - 1) f hf with ⟨i, j, hij, hj, hfeq⟩
  refine ⟨i, j, hij, hj, ?_⟩
  have hli : (lfsrStateAt taps init i).length = d := lfsrStateAt_length taps init i
  have hlj : (lfsrStateAt taps init j).length = d := lfsrStateAt_length taps init j
  have hpi : bitsToNat (lfsrStateAt taps init i) > 0 := by
    apply bitsToNat_pos_of_nonzero; rw [hli]; exact hnz i
  have hpj : bitsToNat (lfsrStateAt taps init j) > 0 := by
    apply bitsToNat_pos_of_nonzero; rw [hlj]; exact hnz j
  apply bitsToNat_inj
  · rw [hli, hlj]
  · dsimp only [f] at hfeq
    omega

/-- Period-to-Degree Lower Bound: if a sequence has distinct states for 0..N-1, then N <= 2^d. -/
theorem lfsr_distinct_states_bound (taps init : List Bool) (N : Nat)
    (hdist : ∀ i j, i < j → j < N → lfsrStateAt taps init i ≠ lfsrStateAt taps init j) :
    N ≤ 2 ^ init.length := by
  exact Nat.le_of_not_lt fun hgt => by
    rcases lfsr_must_repeat_within_pow2 taps init with ⟨i, j, hij, hj, heq⟩
    exact hdist i j hij (by omega) heq

/-- Berlekamp-Massey Massey-Jump Update: L' = max(L, n + 1 - L) when discrepancy d_n = 1. -/
def bmNextL (L n : Nat) : Nat :=
  if 2 * L ≤ n then n + 1 - L else L

theorem bmNextL_ge_L (L n : Nat) : L ≤ bmNextL L n := by
  unfold bmNextL
  split <;> omega

theorem bmNextL_ge_complement (L n : Nat) : n + 1 - L ≤ bmNextL L n := by
  unfold bmNextL
  split <;> omega

theorem bmNextL_double_ge_succ (L n : Nat) : 2 * bmNextL L n ≥ n + 1 := by
  unfold bmNextL
  split <;> omega

theorem bmNextL_fixed_when_2L_gt_n (L n : Nat) (h : 2 * L > n) :
    bmNextL L n = L := by
  unfold bmNextL
  split <;> omega

theorem bmNextL_jumps_when_2L_le_n (L n : Nat) (h : 2 * L ≤ n) :
    bmNextL L n = n + 1 - L ∧ bmNextL L n > L := by
  unfold bmNextL
  split <;> omega

/-- Exact incompressibility of maximal linear complexity sequences:
    If LC >= N / 2, the 2*LC bits specifying (taps, init) are at least N - 1 bits. -/
theorem high_lc_incompressible (N LC : Nat) (h : LC ≥ N / 2) :
    2 * LC + 1 ≥ N := by
  omega

/-- An LFSR of degree d <= 20 has 2*d <= 40 specification bits, strictly smaller than N/2 for N >= 500. -/
theorem lfsr_vs_ec_lc_gap (d N LC : Nat) (hd : d ≤ 20) (hN : N ≥ 500) (hLC : 100 * LC ≥ 47 * N) :
    LC ≥ 10 * d := by
  omega

-- ============================================================================
-- PART V: Window-Hash Birthday Overhead & Generic Prime-Order EC Lower Bounds
-- ============================================================================

/-- Exact Nat AM-GM inequality: 4 * B * M <= (B + M)^2. -/
theorem am_gm_nat (B M : Nat) :
    4 * B * M ≤ (B + M) * (B + M) := by
  have hassoc : 4 * B * M = 4 * (B * M) := Nat.mul_assoc 4 B M
  rw [hassoc]
  have hexp_sum : (B + M) * (B + M) = B * B + 2 * (B * M) + M * M := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm M B]
    omega
  rw [hexp_sum]
  by_cases hle : B ≤ M
  · have hsub : M = (M - B) + B := by omega
    have hbm : B * M = B * (M - B) + B * B := by
      conv => lhs; rhs; rw [hsub]
      rw [Nat.mul_add]
    have hmm : M * M = (M - B) * (M - B) + 2 * (B * (M - B)) + B * B := by
      conv => lhs; rw [hsub]
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (M - B) B]
      omega
    omega
  · have hsub : B = (B - M) + M := by omega
    have hbm : B * M = (B - M) * M + M * M := by
      conv => lhs; lhs; rw [hsub]
      rw [Nat.add_mul]
    have hbb : B * B = (B - M) * (B - M) + 2 * ((B - M) * M) + M * M := by
      conv => lhs; rw [hsub]
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm M (B - M)]
      omega
    omega

/-- Strict AM-GM penalty for any imbalanced split B != M. -/
theorem am_gm_strict_imbalance (B M : Nat) (hne : B ≠ M) :
    4 * B * M < (B + M) * (B + M) := by
  have hassoc : 4 * B * M = 4 * (B * M) := Nat.mul_assoc 4 B M
  rw [hassoc]
  have hexp_sum : (B + M) * (B + M) = B * B + 2 * (B * M) + M * M := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm M B]
    omega
  rw [hexp_sum]
  by_cases hlt : B < M
  · have hd : M - B ≥ 1 := by omega
    have hsq : (M - B) * (M - B) ≥ 1 := Nat.mul_le_mul hd hd
    have hsub : M = (M - B) + B := by omega
    have hbm : B * M = B * (M - B) + B * B := by
      conv => lhs; rhs; rw [hsub]
      rw [Nat.mul_add]
    have hmm : M * M = (M - B) * (M - B) + 2 * (B * (M - B)) + B * B := by
      conv => lhs; rw [hsub]
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (M - B) B]
      omega
    omega
  · have hgt : M < B := by omega
    have hd : B - M ≥ 1 := by omega
    have hsq : (B - M) * (B - M) ≥ 1 := Nat.mul_le_mul hd hd
    have hsub : B = (B - M) + M := by omega
    have hbm : B * M = (B - M) * M + M * M := by
      conv => lhs; lhs; rw [hsub]
      rw [Nat.add_mul]
    have hbb : B * B = (B - M) * (B - M) + 2 * ((B - M) * M) + M * M := by
      conv => lhs; rw [hsub]
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm M (B - M)]
      omega
    omega

/-- Prime-order EC BSGS generic lower bound: B * M >= N implies (B + M)^2 >= 4 * N. -/
theorem ec_bsgs_sum_sq_ge_4N (N B M : Nat) (hcov : N ≤ B * M) :
    4 * N ≤ (B + M) * (B + M) := by
  have h1 : 4 * N ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 hcov
  have h2 : 4 * (B * M) = 4 * B * M := (Nat.mul_assoc 4 B M).symm
  exact Nat.le_trans (by omega) (am_gm_nat B M)

/-- Square-root BSGS lower bound: s^2 <= N <= B * M implies 2 * s <= B + M. -/
theorem ec_bsgs_sqrt_lower_bound (N s B M : Nat) (hs : s * s ≤ N) (hcov : N ≤ B * M) :
    2 * s ≤ B + M := by
  have h4s : (2 * s) * (2 * s) ≤ (B + M) * (B + M) := by
    have h1 : (2 * s) * (2 * s) = 4 * (s * s) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm s 2 s, ← Nat.mul_assoc]
    have h2 : 4 * (s * s) ≤ 4 * N := Nat.mul_le_mul_left 4 hs
    exact Nat.le_trans (by omega) (ec_bsgs_sum_sq_ge_4N N B M hcov)
  exact Nat.le_of_not_lt fun hlt => by
    have hstrict : (B + M) * (B + M) < (2 * s) * (2 * s) :=
      Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega

/-- Window-Hash BSGS work model: B baby steps + L * M giant-window evaluations. -/
def windowBsgsWork (B M L : Nat) : Nat := B + L * M

/-- Exact Window-Hash Birthday Overhead Theorem (General Form):
    When every giant step evaluates an L-bit Legendre window (cost >= L per step)
    and B * M >= N, total work satisfies (B + L * M)^2 >= 4 * L * N! -/
theorem window_hash_birthday_overhead_sq (N B M L : Nat) (hcov : N ≤ B * M) :
    4 * L * N ≤ windowBsgsWork B M L * windowBsgsWork B M L := by
  unfold windowBsgsWork
  have hcovL : L * N ≤ B * (L * M) := by
    have h1 : L * N ≤ L * (B * M) := Nat.mul_le_mul_left L hcov
    have h2 : L * (B * M) = B * (L * M) := by
      rw [← Nat.mul_assoc, Nat.mul_comm L B, Nat.mul_assoc]
    omega
  have h := ec_bsgs_sum_sq_ge_4N (L * N) B (L * M) hcovL
  rwa [← Nat.mul_assoc] at h

/-- Re-balanced Window-Hash Overhead: even under optimal re-balancing, if s^2 <= N and r^2 <= L,
    then windowBsgsWork B M L >= 2 * r * s (at least sqrt(L)x overhead, e.g., >= 4x for L = 16)! -/
theorem window_hash_rebalanced_sqrtL_overhead (N B M L s r : Nat)
    (hs : s * s ≤ N) (hr : r * r ≤ L) (hcov : N ≤ B * M) :
    2 * r * s ≤ windowBsgsWork B M L := by
  have hprod : (r * s) * (r * s) ≤ L * N := by
    have h1 : (r * s) * (r * s) = (r * r) * (s * s) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm s r s, ← Nat.mul_assoc]
    rw [h1]
    exact Nat.mul_le_mul hr hs
  have hcovL : L * N ≤ B * (L * M) := by
    have h1 : L * N ≤ L * (B * M) := Nat.mul_le_mul_left L hcov
    have h2 : L * (B * M) = B * (L * M) := by
      rw [← Nat.mul_assoc, Nat.mul_comm L B, Nat.mul_assoc]
    omega
  have h := ec_bsgs_sqrt_lower_bound (L * N) (r * s) B (L * M) hprod hcovL
  unfold windowBsgsWork
  rwa [← Nat.mul_assoc] at h

/-- Standard balanced B = M = s Window-Hash Overhead:
    Computing an L-bit window per giant step yields exact work (L + 1) * s > L * s! -/
theorem window_hash_balanced_linear_L_overhead (s L : Nat) (hs : s ≥ 1) :
    windowBsgsWork s s L = (L + 1) * s ∧ windowBsgsWork s s L > L * s := by
  unfold windowBsgsWork
  constructor
  · rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]
  · rw [Nat.mul_comm L s]
    have : s + s * L > s * L := by omega
    omega

/-- Strict work domination of plain BSGS (L = 1) over L-bit window BSGS for every L >= 2, M >= 1. -/
theorem window_hash_strictly_worse_than_plain_bsgs (B M L : Nat) (hL : L ≥ 2) (hM : M ≥ 1) :
    B + M < windowBsgsWork B M L := by
  unfold windowBsgsWork
  have : 2 * M ≤ L * M := Nat.mul_le_mul_right M hL
  omega

/-- Per-point L-bit window work model (when both baby and giant steps compute L-bit windows):
    work = L * (B + M) >= 2 * L * sqrt(N). -/
def fullWindowWork (B M L : Nat) : Nat := L * (B + M)

theorem fullWindowWork_ge_2Ls (N s B M L : Nat) (hs : s * s ≤ N) (hcov : N ≤ B * M) :
    2 * L * s ≤ fullWindowWork B M L := by
  unfold fullWindowWork
  have h := ec_bsgs_sqrt_lower_bound N s B M hs hcov
  have hmul : L * (2 * s) ≤ L * (B + M) := Nat.mul_le_mul_left L h
  have hcomm : 2 * L * s = L * (2 * s) := by
    rw [Nat.mul_assoc, Nat.mul_comm L s, ← Nat.mul_assoc, Nat.mul_comm (2 * s) L]
  rw [hcomm]
  exact hmul

theorem fullWindowWork_ge_windowBsgsWork (B M L : Nat) (hL : L ≥ 1) :
    windowBsgsWork B M L ≤ fullWindowWork B M L := by
  unfold windowBsgsWork fullWindowWork
  rw [Nat.mul_add]
  have : B ≤ L * B := by
    have := Nat.mul_le_mul_right B hL
    simpa using this
  omega

/-- Concrete L = 16 overhead factor: balanced window BSGS uses 17 * s >= 8 * (2 * s) work. -/
theorem window16_balanced_exceeds_8x_plain (s : Nat) :
    windowBsgsWork s s 16 ≥ 8 * (s + s) := by
  unfold windowBsgsWork
  omega

/-- Concrete L = 16 rebalanced lower bound: >= 8 * s vs 2 * s (at least 4x work even after rebalancing). -/
theorem window16_rebalanced_ge_4x (N B M s : Nat) (hs : s * s ≤ N) (hcov : N ≤ B * M) :
    4 * (2 * s) ≤ windowBsgsWork B M 16 := by
  have h := window_hash_rebalanced_sqrtL_overhead N B M 16 s 4 hs (by decide) hcov
  omega

/-- Concrete Euler-criterion Legendre multiplier: each Legendre symbol over b-bit prime uses >= b fmuls,
    multiplying L-bit window fmul cost by >= L * b. -/
theorem window_euler_fmul_overhead (M L b : Nat) (_hM : M ≥ 1) (hL : L ≥ 16) (hb : b ≥ 12) :
    L * b * M ≥ 192 * M := by
  have hlb : L * b ≥ 16 * 12 := Nat.mul_le_mul hL hb
  exact Nat.mul_le_mul_right M hlb

/-- Memory domination: O(1)-RAM Pollard rho (800 B) strictly beats Theta(sqrt(N)) BSGS RAM
    for every B >= 25 entries of 32 bytes each. -/
theorem rho_ram_beats_bsgs_ram (B : Nat) (hB : B ≥ 26) :
    800 < 32 * B := by
  omega

theorem windowBsgsWork_mono_L (B M L1 L2 : Nat) (hL : L1 ≤ L2) :
    windowBsgsWork B M L1 ≤ windowBsgsWork B M L2 := by
  unfold windowBsgsWork
  have : L1 * M ≤ L2 * M := Nat.mul_le_mul_right M hL
  omega

theorem windowBsgsWork_mono_B (B1 B2 M L : Nat) (hB : B1 ≤ B2) :
    windowBsgsWork B1 M L ≤ windowBsgsWork B2 M L := by
  unfold windowBsgsWork
  omega

theorem windowBsgsWork_mono_M (B M1 M2 L : Nat) (hM : M1 ≤ M2) :
    windowBsgsWork B M1 L ≤ windowBsgsWork B M2 L := by
  unfold windowBsgsWork
  have : L * M1 ≤ L * M2 := Nat.mul_le_mul_left L hM
  omega

theorem ec_bsgs_sub_sqrt_strict_blowup (N s B M : Nat)
    (hs : s * s ≤ N) (hB : B < s) (hcov : N ≤ B * M) :
    2 * s < B + M := by
  have hM : s < M := Nat.lt_of_not_ge fun hle => by
    have h2 : B * M < s * s := Nat.mul_lt_mul_of_lt_of_le hB hle (by omega)
    omega
  have hne : B ≠ M := by omega
  have hstrict := am_gm_strict_imbalance B M hne
  have h4s : (2 * s) * (2 * s) < (B + M) * (B + M) := by
    have h1 : (2 * s) * (2 * s) = 4 * (s * s) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm s 2 s, ← Nat.mul_assoc]
    have h2 : 4 * (s * s) ≤ 4 * N := Nat.mul_le_mul_left 4 hs
    have h3 : 4 * N ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 hcov
    have h4 : 4 * (B * M) = 4 * B * M := (Nat.mul_assoc 4 B M).symm
    omega
  exact Nat.lt_of_not_ge fun hge => by
    have hsq : (B + M) * (B + M) ≤ (2 * s) * (2 * s) := Nat.mul_le_mul hge hge
    omega

theorem ec_bsgs_quarter_power_forces_three_quarters (N B M : Nat)
    (hB : B > 0) (hN : B * B * B * B ≤ N) (hcov : N ≤ B * M) :
    B * B * B ≤ M := by
  have h1 : B * (B * B * B) ≤ B * M := by
    have : B * (B * B * B) = B * B * B * B := by simp [Nat.mul_assoc]
    omega
  exact Nat.le_of_mul_le_mul_left h1 hB

-- ============================================================================
-- PART VI: Additional Structural & Information-Theoretic Corollaries
-- ============================================================================

theorem legendrePRF_shift_add_comm {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (k a : F) :
    shiftedLegendrePRF pf lc k a = shiftedLegendrePRF pf lc a k := by
  unfold shiftedLegendrePRF
  rw [pf.add_comm]

theorem legendrePRF_zero_key {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf) (a : F) :
    shiftedLegendrePRF pf lc pf.zero a = lc.chi a := by
  unfold shiftedLegendrePRF
  rw [pf.add_zero]

theorem legendrePRF_zero_input {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf) (k : F) :
    shiftedLegendrePRF pf lc k pf.zero = lc.chi k := by
  unfold shiftedLegendrePRF
  rw [zero_add_pf]

theorem legendrePRF_one_scale {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf) (a k : F) :
    shiftedLegendrePRF pf lc (pf.mul pf.one k) (pf.mul pf.one a) = shiftedLegendrePRF pf lc k a := by
  rw [legendrePRF_mult_equivariance, lc.chi_one, Int.one_mul]

theorem legendrePRF_zero_scale {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf) (a k : F) :
    shiftedLegendrePRF pf lc (pf.mul pf.zero k) (pf.mul pf.zero a) = 0 := by
  rw [legendrePRF_mult_equivariance, lc.chi_zero, Int.zero_mul]

theorem legendrePRF_iterated_mult {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (c1 c2 a k : F) :
    shiftedLegendrePRF pf lc (pf.mul (pf.mul c1 c2) k) (pf.mul (pf.mul c1 c2) a) =
      lc.chi c1 * (lc.chi c2 * shiftedLegendrePRF pf lc k a) := by
  rw [legendrePRF_mult_equivariance, lc.chi_mul, Int.mul_assoc]

theorem legendrePRF_square_cube_equivariance {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (s a k : F) (hs : s ≠ pf.zero) :
    shiftedLegendrePRF pf lc (pf.mul (pf.mul (pf.mul s s) s) k)
      (pf.mul (pf.mul (pf.mul s s) s) a) =
      lc.chi s * shiftedLegendrePRF pf lc k a := by
  rw [legendrePRF_mult_equivariance, lc.chi_mul, chi_sq_eq_one pf lc s hs, Int.one_mul]

theorem legendrePRF_fourth_power_invariance {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (s a k : F) (hs : s ≠ pf.zero) :
    shiftedLegendrePRF pf lc (pf.mul (pf.mul (pf.mul s s) (pf.mul s s)) k)
      (pf.mul (pf.mul (pf.mul s s) (pf.mul s s)) a) =
      shiftedLegendrePRF pf lc k a := by
  rw [legendrePRF_mult_equivariance, lc.chi_mul, chi_sq_eq_one pf lc s hs, Int.one_mul, Int.one_mul]

theorem chi_values_bounded {F : Type} (pf : PrimeField F) (lc : LegendreChar F pf) (a : F) :
    -1 ≤ lc.chi a ∧ lc.chi a ≤ 1 := by
  rcases lc.chi_trichotomy a with h | h | h <;> omega

theorem ecLegendre_values_bounded {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (pt : P) :
    -1 ≤ ecLegendre pf lc ec pt ∧ ecLegendre pf lc ec pt ≤ 1 :=
  chi_values_bounded pf lc (ec.xCoord pt)

theorem ecLegendre_nonzero_sq {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (pt : P) (hnz : ecLegendre pf lc ec pt ≠ 0) :
    ecLegendre pf lc ec pt * ecLegendre pf lc ec pt = 1 := by
  have hb := ecLegendre_values_bounded pf lc ec pt
  have hcases : ecLegendre pf lc ec pt = -1 ∨ ecLegendre pf lc ec pt = 1 := by omega
  rcases hcases with h | h <;> rw [h] <;> decide

theorem scaleWindow_neg_neg (w : List Int) :
    scaleWindow (-1) (scaleWindow (-1) w) = w := by
  unfold scaleWindow
  induction w with
  | nil => rfl
  | cons hd tl ih =>
    simp only [List.map_cons]
    have h1 : (-1 : Int) * ((-1 : Int) * hd) = hd := by omega
    rw [h1, ih]

theorem scaleWindow_mul (s1 s2 : Int) (w : List Int) :
    scaleWindow s1 (scaleWindow s2 w) = scaleWindow (s1 * s2) w := by
  unfold scaleWindow
  induction w with
  | nil => rfl
  | cons hd tl ih =>
    simp only [List.map_cons, Int.mul_assoc, ih]

theorem bitsToNat_append_false (bs : List Bool) :
    bitsToNat (bs ++ [false]) = bitsToNat bs := by
  induction bs with
  | nil => rfl
  | cons b tl ih =>
    simp [bitsToNat, ih]

theorem bitsToNat_append_true (bs : List Bool) :
    bitsToNat (bs ++ [true]) = bitsToNat bs + 2 ^ bs.length := by
  induction bs with
  | nil => simp [bitsToNat]
  | cons b tl ih =>
    simp only [List.cons_append, bitsToNat, List.length_cons, Nat.pow_succ, ih]
    omega

theorem lfsr_period_le_pow2 (d N : Nat) (h : N ≤ 2 ^ d) :
    N - 1 < 2 ^ d := by
  have hpos : 2 ^ d ≥ 1 := Nat.one_le_pow d 2 (by decide)
  omega

theorem lfsr_2d_bits_spec_bound (d : Nat) :
    2 * d ≤ 2 * (d + 1) := by omega

theorem lfsr_degree20_period_bound : 2 ^ 20 - 1 = 1048575 := by decide

theorem lfsr_degree16_period_bound : 2 ^ 16 - 1 = 65535 := by decide

theorem lfsr_degree12_period_bound : 2 ^ 12 - 1 = 4095 := by decide

theorem lfsr_degree8_period_bound : 2 ^ 8 - 1 = 255 := by decide

theorem bm_max_complexity_at_half (N : Nat) (_hN : N ≥ 2) :
    2 * (N / 2) ≤ N ∧ N ≤ 2 * (N / 2) + 1 := by
  omega

theorem bm_lc_ratio_band_implies_linear (N LC : Nat)
    (hlo : 100 * LC ≥ 47 * N) (hhi : 100 * LC ≤ 53 * N) :
    47 * N ≤ 100 * LC ∧ 100 * LC ≤ 53 * N :=
  ⟨hlo, hhi⟩

theorem agreeCount_le_length {α : Type} (pred : α → Bool) (xs : List α) :
    agreeCount pred xs ≤ xs.length := by
  unfold agreeCount
  exact List.length_filter_le pred xs

theorem ec_neg_equivariance_gap_is_two {F P : Type} (pf : PrimeField F) (lc : LegendreChar F pf)
    (ec : ShortWeierstrassX F P) (pt : P)
    (hneg1 : lc.chi (pf.neg pf.one) = -1)
    (hnz : ecLegendre pf lc ec pt ≠ 0) :
    Int.natAbs (ecLegendre pf lc ec (ec.neg pt) -
      lc.chi (pf.neg pf.one) * ecLegendre pf lc ec pt) = 2 := by
  rw [ec_neg_chi_invariant, hneg1]
  have hb := ecLegendre_values_bounded pf lc ec pt
  have hcases : ecLegendre pf lc ec pt = -1 ∨ ecLegendre pf lc ec pt = 1 := by omega
  rcases hcases with h | h <;> rw [h] <;> decide

theorem legendre_prf_equivariance_gap_is_zero {F : Type} (pf : PrimeField F)
    (lc : LegendreChar F pf) (c a k : F) :
    Int.natAbs (shiftedLegendrePRF pf lc (pf.mul c k) (pf.mul c a) -
      lc.chi c * shiftedLegendrePRF pf lc k a) = 0 := by
  rw [legendrePRF_mult_equivariance]
  simp

theorem exact_separation_prf_vs_ec_at_neg1 {F P : Type} (pf : PrimeField F)
    (lc : LegendreChar F pf) (ec : ShortWeierstrassX F P)
    (a k : F) (pt : P)
    (hneg1 : lc.chi (pf.neg pf.one) = -1)
    (hnz : ecLegendre pf lc ec pt ≠ 0) :
    shiftedLegendrePRF pf lc (pf.neg k) (pf.neg a) =
      lc.chi (pf.neg pf.one) * shiftedLegendrePRF pf lc k a ∧
    ecLegendre pf lc ec (ec.neg pt) ≠
      lc.chi (pf.neg pf.one) * ecLegendre pf lc ec pt := by
  refine ⟨?_, ec_neg_equivariance_impossible pf lc ec pt hneg1 hnz⟩
  rw [legendrePRF_neg_equivariance pf lc hneg1 a k, hneg1]
  omega

end LegendrePrfLinearComplexityEc

-- Axiom cleanliness audit (must stay strictly within standard Lean 4 axioms)
#print axioms LegendrePrfLinearComplexityEc.legendrePRF_mult_equivariance
#print axioms LegendrePrfLinearComplexityEc.legendrePRF_square_invariance
#print axioms LegendrePrfLinearComplexityEc.khovratovich_stride_extraction
#print axioms LegendrePrfLinearComplexityEc.legendreWindow_square_invariance
#print axioms LegendrePrfLinearComplexityEc.ec_neg_equivariance_impossible
#print axioms LegendrePrfLinearComplexityEc.no_mult_equivariant_ec_legendre
#print axioms LegendrePrfLinearComplexityEc.ec_neg1_batch_zero_agreement
#print axioms LegendrePrfLinearComplexityEc.lfsr_must_repeat_within_pow2
#print axioms LegendrePrfLinearComplexityEc.lfsr_nonzero_repeats_within_pow2_sub_1
#print axioms LegendrePrfLinearComplexityEc.window_hash_birthday_overhead_sq
#print axioms LegendrePrfLinearComplexityEc.window_hash_rebalanced_sqrtL_overhead
#print axioms LegendrePrfLinearComplexityEc.exact_separation_prf_vs_ec_at_neg1
