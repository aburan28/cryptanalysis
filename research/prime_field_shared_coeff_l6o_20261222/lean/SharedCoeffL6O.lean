/-
  SharedCoeffL6O.lean
  Zero-dependency core Lean 4 (v4.34.1) formal proofs for SHARED-COEFF-MEMBERSHIP-L6O-20261222
  (closing atlas lead LEAD-ICP-shared-coefficient-membership):
    (I)   Canonical monic Weierstrass Riemann-Roch L((k+1)O) charts (k = 2, 3, 4, 5; k=5 -> L(6O)),
          section vanishing at probe R, exact norm factorization (+ or -) (A^2 - W * B^2) = (X - xR) * U,
          coprime curve-rationality & sign recovery, parasitic common-root spoof obstruction at k >= 4,
          and k = 2 L(2O) empty squarefree-chart negative control.
    (II)  Concrete polynomial ring over Int, identity theorem (vanishing at all nonzero integers
          forces all coefficients zero), even/odd parity decomposition, Graeffe root-squaring step
          U^{(1)}(X^2) = (-1)^k U(X) U(-X), exact root-squaring step on factored polynomials, and
          t-step Graeffe tower iteration mapping roots r_i |-> r_i^(2^t) & coset membership.
    (III) Symbolic degree recurrence (2 * 2^t vs unconstrained 2^t), Bézout bound
          (2 * 2^t)^(k - 1) = 2^(k - 1) * (2^t)^(k - 1), and strict sub-rho index-calculus gate
          obstructions (a < k/2 and e < k/2 - 1).
-/

namespace SharedCoeffL6O

/-! ## Section I: Canonical Monic Weierstrass L((k+1)O) Charts (k = 2, 3, 4, 5) -/

/-- Short Weierstrass cubic W(X) = X^3 + a*X + b. -/
def W (a b X : Int) : Int := X ^ 3 + a * X + b

/-- Affine curve membership y^2 = X^3 + a*X + b. -/
def OnCurve (a b X Y : Int) : Prop := Y ^ 2 = W a b X

theorem int_sq_eq_zero (u : Int) (h : u ^ 2 = 0) : u = 0 := by
  have hMul : u * u = 0 := by
    have h2 : u ^ 2 = u * u := by grind
    rw [← h2]
    exact h
  cases Int.mul_eq_zero.mp hMul with
  | inl hL => exact hL
  | inr hR => exact hR

/-! ### k = 2: L(3O) Chart (1 parameter s1, negative control) -/

def A2 (xR yR s1 X : Int) : Int := -yR + s1 * (X - xR)
def B2 (_X : Int) : Int := 1

def U2 (a xR yR s1 X : Int) : Int :=
  X ^ 2 + (-s1 ^ 2 + xR) * X + (a + s1 ^ 2 * xR + 2 * s1 * yR + xR ^ 2)

theorem l3o_vanishes_at_R (xR yR s1 : Int) :
    A2 xR yR s1 xR + yR * B2 xR = 0 := by
  simp [A2, B2]
  grind

theorem l3o_norm_factorization (a b xR yR s1 X : Int) (hR : OnCurve a b xR yR) :
    W a b X * (B2 X) ^ 2 - (A2 xR yR s1 X) ^ 2 = (X - xR) * U2 a xR yR s1 X := by
  unfold OnCurve W at hR
  unfold W B2 A2 U2
  grind

/-! ### k = 3: L(4O) Chart (2 parameters s1, s2) -/

def A3 (xR yR s1 s2 X : Int) : Int :=
  (X ^ 2 - xR ^ 2) + s1 * (X - xR) - s2 * yR

def B3 (s2 _X : Int) : Int := s2

def U3 (a xR yR s1 s2 X : Int) : Int :=
  let u2 := 2 * s1 - s2 ^ 2 + xR
  let u1 := s1 ^ 2 - s2 ^ 2 * xR - 2 * s2 * yR - xR ^ 2
  let u0 := -a * s2 ^ 2 - s1 ^ 2 * xR - 2 * s1 * s2 * yR - 2 * s1 * xR ^ 2
            - s2 ^ 2 * xR ^ 2 - 2 * s2 * xR * yR - xR ^ 3
  X ^ 3 + u2 * X ^ 2 + u1 * X + u0

theorem l4o_vanishes_at_R (xR yR s1 s2 : Int) :
    A3 xR yR s1 s2 xR + yR * B3 s2 xR = 0 := by
  simp [A3, B3]
  grind

theorem l4o_norm_factorization (a b xR yR s1 s2 X : Int) (hR : OnCurve a b xR yR) :
    (A3 xR yR s1 s2 X) ^ 2 - W a b X * (B3 s2 X) ^ 2 = (X - xR) * U3 a xR yR s1 s2 X := by
  unfold OnCurve W at hR
  unfold A3 B3 W U3
  grind

/-! ### k = 4: L(5O) Chart (3 parameters s1, s2, s3) -/

def A4 (xR yR s1 s2 s3 X : Int) : Int :=
  s2 * (X ^ 2 - xR ^ 2) + s1 * (X - xR) - (xR + s3) * yR

def B4 (s3 X : Int) : Int := X + s3

def U4 (a b xR yR s1 s2 s3 X : Int) : Int :=
  let u3 := -s2 ^ 2 + 2 * s3 + xR
  let u2 := a - 2 * s1 * s2 - s2 ^ 2 * xR + s3 ^ 2 + 2 * s3 * xR + xR ^ 2
  let u1 := 2 * a * s3 + a * xR + b - s1 ^ 2 + s2 ^ 2 * xR ^ 2 + 2 * s2 * s3 * yR
            + 2 * s2 * xR * yR + s3 ^ 2 * xR + 2 * s3 * xR ^ 2 + xR ^ 3
  let u0 := a * s3 ^ 2 + 2 * a * s3 * xR + a * xR ^ 2 + 2 * b * s3 + b * xR
            + s1 ^ 2 * xR + 2 * s1 * s2 * xR ^ 2 + 2 * s1 * s3 * yR + 2 * s1 * xR * yR
            + s2 ^ 2 * xR ^ 3 + 2 * s2 * s3 * xR * yR + 2 * s2 * xR ^ 2 * yR
            + s3 ^ 2 * xR ^ 2 + 2 * s3 * xR ^ 3 + xR ^ 4
  X ^ 4 + u3 * X ^ 3 + u2 * X ^ 2 + u1 * X + u0

theorem l5o_vanishes_at_R (xR yR s1 s2 s3 : Int) :
    A4 xR yR s1 s2 s3 xR + yR * B4 s3 xR = 0 := by
  simp [A4, B4]
  grind

theorem l5o_norm_factorization (a b xR yR s1 s2 s3 X : Int) (hR : OnCurve a b xR yR) :
    W a b X * (B4 s3 X) ^ 2 - (A4 xR yR s1 s2 s3 X) ^ 2 = (X - xR) * U4 a b xR yR s1 s2 s3 X := by
  unfold OnCurve W at hR
  unfold W B4 A4 U4
  grind

/-! ### k = 5: L(6O) Headline Chart (deg A = 3, deg B <= 1, 4 parameters s1, s2, s3, s4) -/

def A5 (xR yR s1 s2 s3 s4 X : Int) : Int :=
  (X ^ 3 - xR ^ 3) + s2 * (X ^ 2 - xR ^ 2) + s1 * (X - xR) - (s4 * xR + s3) * yR

def B5 (s3 s4 X : Int) : Int := s4 * X + s3

def U5 (a b xR yR s1 s2 s3 s4 X : Int) : Int :=
  let u4 := 2 * s2 - s4 ^ 2 + xR
  let u3 := 2 * s1 + s2 ^ 2 + 2 * s2 * xR - 2 * s3 * s4 - s4 ^ 2 * xR + xR ^ 2
  let u2 := -a * s4 ^ 2 + 2 * s1 * s2 + s2 ^ 2 * xR - s3 ^ 2 - 2 * s3 * s4 * xR
            - 2 * s3 * yR - s4 ^ 2 * xR ^ 2 - 2 * s4 * xR * yR - xR ^ 3
  let u1 := -2 * a * s3 * s4 - a * s4 ^ 2 * xR - b * s4 ^ 2 + s1 ^ 2 - s2 ^ 2 * xR ^ 2
            - 2 * s2 * s3 * yR - 2 * s2 * s4 * xR * yR - 2 * s2 * xR ^ 3 - s3 ^ 2 * xR
            - 2 * s3 * s4 * xR ^ 2 - 2 * s3 * xR * yR - s4 ^ 2 * xR ^ 3 - 2 * s4 * xR ^ 2 * yR
            - xR ^ 4
  let u0 := -a * s3 ^ 2 - 2 * a * s3 * s4 * xR - a * s4 ^ 2 * xR ^ 2 - 2 * b * s3 * s4
            - b * s4 ^ 2 * xR - s1 ^ 2 * xR - 2 * s1 * s2 * xR ^ 2 - 2 * s1 * s3 * yR
            - 2 * s1 * s4 * xR * yR - 2 * s1 * xR ^ 3 - s2 ^ 2 * xR ^ 3 - 2 * s2 * s3 * xR * yR
            - 2 * s2 * s4 * xR ^ 2 * yR - 2 * s2 * xR ^ 4 - s3 ^ 2 * xR ^ 2 - 2 * s3 * s4 * xR ^ 3
            - 2 * s3 * xR ^ 2 * yR - s4 ^ 2 * xR ^ 4 - 2 * s4 * xR ^ 3 * yR - xR ^ 5
  X ^ 5 + u4 * X ^ 4 + u3 * X ^ 3 + u2 * X ^ 2 + u1 * X + u0

theorem l6o_vanishes_at_R (xR yR s1 s2 s3 s4 : Int) :
    A5 xR yR s1 s2 s3 s4 xR + yR * B5 s3 s4 xR = 0 := by
  simp [A5, B5]
  grind

theorem l6o_norm_factorization (a b xR yR s1 s2 s3 s4 X : Int) (hR : OnCurve a b xR yR) :
    (A5 xR yR s1 s2 s3 s4 X) ^ 2 - W a b X * (B5 s3 s4 X) ^ 2 =
      (X - xR) * U5 a b xR yR s1 s2 s3 s4 X := by
  unfold OnCurve W at hR
  unfold A5 B5 W U5
  grind

/-! ### Coprime Chart Curve-Rationality, Parasitic Spoof Obstruction, & k = 2 Empty Chart -/

theorem coprime_root_curve_rationality (a b xi y_xi aVal bVal : Int)
    (hNorm : aVal ^ 2 - W a b xi * bVal ^ 2 = 0)
    (hSign : aVal + y_xi * bVal = 0)
    (hB : bVal ≠ 0) :
    OnCurve a b xi y_xi := by
  unfold OnCurve
  have h1 : bVal ^ 2 * (y_xi ^ 2 - W a b xi) = 0 := by grind
  have hb2 : bVal ^ 2 ≠ 0 := by
    intro h0
    exact hB (int_sq_eq_zero bVal h0)
  cases Int.mul_eq_zero.mp h1 with
  | inl hleft => exact False.elim (hb2 hleft)
  | inr hright => omega

theorem parasitic_common_root_spoofs_norm (a b xi qA qB X : Int) :
    ((X - xi) * qA) ^ 2 - W a b X * ((X - xi) * qB) ^ 2 =
      (X - xi) ^ 2 * (qA ^ 2 - W a b X * qB ^ 2) := by
  grind

theorem l2o_squarefree_chart_empty (a b x1 r1 r2 : Int)
    (hFactor : ∀ X : Int, (X - x1) ^ 2 - W a b X * (0 : Int) ^ 2 = (X - r1) * (X - r2)) :
    r1 = r2 := by
  have hAt1 : (r1 - x1) ^ 2 = 0 := by
    have h1 := hFactor r1
    grind
  have hAt2 : (r2 - x1) ^ 2 = 0 := by
    have h2 := hFactor r2
    grind
  have hr1 : r1 - x1 = 0 := int_sq_eq_zero (r1 - x1) hAt1
  have hr2 : r2 - x1 = 0 := int_sq_eq_zero (r2 - x1) hAt2
  omega

/-! ## Section II: Concrete Polynomial Ring & Graeffe Root-Squaring Tower -/

abbrev Poly := List Int

def evalPoly : Poly → Int → Int
  | [], _ => 0
  | c :: cs, x => c + x * evalPoly cs x

def coeff : Poly → Nat → Int
  | [], _ => 0
  | c :: _, 0 => c
  | _ :: cs, n + 1 => coeff cs n

def polyAdd : Poly → Poly → Poly
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => (a + b) :: polyAdd as bs

def polyNeg : Poly → Poly
  | [] => []
  | a :: as => (-a) :: polyNeg as

def polySub (p q : Poly) : Poly := polyAdd p (polyNeg q)

def polyScale (k : Int) : Poly → Poly
  | [] => []
  | a :: as => (k * a) :: polyScale k as

def polyMul : Poly → Poly → Poly
  | [], _ => []
  | a :: as, q => polyAdd (polyScale a q) (0 :: polyMul as q)

theorem evalPoly_add (p q : Poly) (x : Int) :
    evalPoly (polyAdd p q) x = evalPoly p x + evalPoly q x := by
  induction p generalizing q with
  | nil => simp [polyAdd, evalPoly]
  | cons a as ih =>
    cases q with
    | nil => simp [polyAdd, evalPoly]
    | cons b bs =>
      simp [polyAdd, evalPoly, ih]
      grind

theorem evalPoly_neg (p : Poly) (x : Int) :
    evalPoly (polyNeg p) x = -evalPoly p x := by
  induction p with
  | nil => simp [polyNeg, evalPoly]
  | cons a as ih =>
    simp [polyNeg, evalPoly, ih]
    grind

theorem evalPoly_sub (p q : Poly) (x : Int) :
    evalPoly (polySub p q) x = evalPoly p x - evalPoly q x := by
  simp [polySub, evalPoly_add, evalPoly_neg]
  grind

theorem evalPoly_scale (k : Int) (p : Poly) (x : Int) :
    evalPoly (polyScale k p) x = k * evalPoly p x := by
  induction p with
  | nil => simp [polyScale, evalPoly]
  | cons a as ih =>
    simp [polyScale, evalPoly, ih]
    grind

theorem evalPoly_mul (p q : Poly) (x : Int) :
    evalPoly (polyMul p q) x = evalPoly p x * evalPoly q x := by
  induction p with
  | nil => simp [polyMul, evalPoly]
  | cons a as ih =>
    simp [polyMul, evalPoly_add, evalPoly_scale, evalPoly, ih]
    grind

theorem coeff_add (p q : Poly) (n : Nat) :
    coeff (polyAdd p q) n = coeff p n + coeff q n := by
  induction p generalizing q n with
  | nil => simp [polyAdd, coeff]
  | cons a as ih =>
    cases q with
    | nil =>
      cases n <;> simp [polyAdd, coeff]
    | cons b bs =>
      cases n with
      | zero => simp [polyAdd, coeff]
      | succ m => simpa [polyAdd, coeff] using ih bs m

theorem coeff_scale (k : Int) (p : Poly) (n : Nat) :
    coeff (polyScale k p) n = k * coeff p n := by
  induction p generalizing n with
  | nil => simp [polyScale, coeff]
  | cons a as ih =>
    cases n with
    | zero => simp [polyScale, coeff]
    | succ m => simpa [polyScale, coeff] using ih m

/-! ### Identity Theorem over `Int`: Vanishing on All Nonzero Integers Forces All Coefficients Zero -/

theorem const_zero_of_divisible_by_large (b q : Int)
    (hEq : b + Int.ofNat (b.natAbs + 1) * q = 0) :
    b = 0 := by
  have hNeg : b = -(Int.ofNat (b.natAbs + 1) * q) := by omega
  have hAbs : b.natAbs = (b.natAbs + 1) * q.natAbs := by
    have h1 := congrArg Int.natAbs hNeg
    rw [Int.natAbs_neg, Int.natAbs_mul] at h1
    have hNat : (Int.ofNat (b.natAbs + 1)).natAbs = b.natAbs + 1 := rfl
    rw [hNat] at h1
    exact h1
  cases hq : q.natAbs with
  | zero =>
    rw [hq, Nat.mul_zero] at hAbs
    exact Int.natAbs_eq_zero.mp hAbs
  | succ m =>
    have hGe : (b.natAbs + 1) * (m + 1) ≥ b.natAbs + 1 :=
      Nat.le_mul_of_pos_right (b.natAbs + 1) (Nat.succ_pos m)
    rw [hq] at hAbs
    omega

theorem coeffs_zero_of_eval_nonzero (p : Poly)
    (hNz : ∀ z : Int, z ≠ 0 → evalPoly p z = 0) :
    ∀ n : Nat, coeff p n = 0 := by
  induction p with
  | nil =>
    intro n
    simp [coeff]
  | cons b bs ih =>
    have hb0 : b = 0 := by
      have hz0 : Int.ofNat (b.natAbs + 1) ≠ 0 := by
        intro hZero
        cases hZero
      have hAt := hNz (Int.ofNat (b.natAbs + 1)) hz0
      simp [evalPoly] at hAt
      exact const_zero_of_divisible_by_large b (evalPoly bs (Int.ofNat (b.natAbs + 1))) hAt
    have hbsNz : ∀ z : Int, z ≠ 0 → evalPoly bs z = 0 := by
      intro z hz
      have hAt := hNz z hz
      rw [evalPoly, hb0, Int.zero_add] at hAt
      cases Int.mul_eq_zero.mp hAt with
      | inl hL => exact False.elim (hz hL)
      | inr hR => exact hR
    intro n
    cases n with
    | zero => simp [coeff, hb0]
    | succ m =>
      simp [coeff]
      exact ih hbsNz m

theorem poly_coeff_ext_of_eval_eq (p q : Poly)
    (hEq : ∀ x : Int, evalPoly p x = evalPoly q x) :
    ∀ n : Nat, coeff p n = coeff q n := by
  have hSub : ∀ z : Int, z ≠ 0 → evalPoly (polySub p q) z = 0 := by
    intro z _
    rw [evalPoly_sub, hEq z]
    omega
  have hSubZero := coeffs_zero_of_eval_nonzero (polySub p q) hSub
  have hNegCoeff : ∀ (v : Poly) (n : Nat), coeff (polyNeg v) n = -coeff v n := by
    intro v
    induction v with
    | nil => intro n; simp [polyNeg, coeff]
    | cons d ds ihv =>
      intro n
      cases n with
      | zero => simp [polyNeg, coeff]
      | succ m => simpa [polyNeg, coeff] using ihv m
  intro n
  have hDiff := hSubZero n
  unfold polySub at hDiff
  rw [coeff_add, hNegCoeff] at hDiff
  omega

/-! ### Even/Odd Split & Graeffe Root-Squaring Step -/

def evenPart : Poly → Poly
  | [] => []
  | [a] => [a]
  | a :: _ :: rest => a :: evenPart rest

def oddPart : Poly → Poly
  | [] => []
  | [_] => []
  | _ :: b :: rest => b :: oddPart rest

theorem evalPoly_even_odd_pair (p : Poly) (x : Int) :
    evalPoly p x = evalPoly (evenPart p) (x ^ 2) + x * evalPoly (oddPart p) (x ^ 2) ∧
    evalPoly p (-x) = evalPoly (evenPart p) (x ^ 2) - x * evalPoly (oddPart p) (x ^ 2) := by
  match p with
  | [] => simp [evenPart, oddPart, evalPoly]
  | [a] => simp [evenPart, oddPart, evalPoly]
  | a :: b :: rest =>
    have ⟨ihPos, ihNeg⟩ := evalPoly_even_odd_pair rest x
    constructor
    · simp [evenPart, oddPart, evalPoly]
      rw [ihPos]
      grind
    · simp [evenPart, oddPart, evalPoly]
      rw [ihNeg]
      grind

def paritySign : Nat → Int
  | 0 => 1
  | k + 1 => -paritySign k

theorem paritySign_eq_pow (k : Nat) : paritySign k = (-1 : Int) ^ k := by
  induction k with
  | zero => simp [paritySign]
  | succ n ih =>
    simp [paritySign, ih, Int.pow_succ]

def graeffeStep (k : Nat) (p : Poly) : Poly :=
  let e := evenPart p
  let o := oddPart p
  polyScale (paritySign k) (polySub (polyMul e e) (0 :: polyMul o o))

theorem graeffeStep_defining_identity (k : Nat) (p : Poly) (x : Int) :
    evalPoly (graeffeStep k p) (x ^ 2) = (-1 : Int) ^ k * evalPoly p x * evalPoly p (-x) := by
  unfold graeffeStep
  rw [evalPoly_scale, evalPoly_sub, evalPoly_mul, paritySign_eq_pow]
  simp [evalPoly, evalPoly_mul]
  have ⟨hPos, hNeg⟩ := evalPoly_even_odd_pair p x
  rw [hPos, hNeg]
  grind

theorem coeff_evenPart (p : Poly) (n : Nat) :
    coeff (evenPart p) n = coeff p (2 * n) := by
  match p, n with
  | [], _ => simp [evenPart, coeff]
  | [a], 0 => simp [evenPart, coeff]
  | [a], m + 1 =>
    have hIdx : 2 * (m + 1) = (2 * m + 1) + 1 := by omega
    rw [hIdx]
    simp [evenPart, coeff]
  | a :: b :: rest, 0 => simp [evenPart, coeff]
  | a :: b :: rest, m + 1 =>
    have ih := coeff_evenPart rest m
    have hIdx : 2 * (m + 1) = (2 * m) + 2 := by omega
    rw [hIdx]
    simpa [evenPart, coeff] using ih

theorem coeff_oddPart (p : Poly) (n : Nat) :
    coeff (oddPart p) n = coeff p (2 * n + 1) := by
  match p, n with
  | [], _ => simp [oddPart, coeff]
  | [a], _ => simp [oddPart, coeff]
  | a :: b :: rest, 0 => simp [oddPart, coeff]
  | a :: b :: rest, m + 1 =>
    have ih := coeff_oddPart rest m
    have hIdx : 2 * (m + 1) + 1 = (2 * m + 1) + 2 := by omega
    rw [hIdx]
    simpa [oddPart, coeff] using ih

theorem evalPoly_eq_of_coeff_eq (p q : Poly)
    (hCoeff : ∀ n : Nat, coeff p n = coeff q n) (x : Int) :
    evalPoly p x = evalPoly q x := by
  induction p generalizing q with
  | nil =>
    induction q with
    | nil => rfl
    | cons d ds ihq =>
      have hd0 : d = 0 := by
        have := hCoeff 0
        simpa [coeff] using this.symm
      have hTail : ∀ n, coeff ([] : Poly) n = coeff ds n := by
        intro n
        have := hCoeff (n + 1)
        simpa [coeff] using this
      simp [evalPoly, hd0, ← ihq hTail]
  | cons c cs ihp =>
    cases q with
    | nil =>
      have hc0 : c = 0 := by
        have := hCoeff 0
        simpa [coeff] using this
      have hTail : ∀ n, coeff cs n = coeff ([] : Poly) n := by
        intro n
        have := hCoeff (n + 1)
        simpa [coeff] using this
      simp [evalPoly, hc0, ihp [] hTail]
    | cons d ds =>
      have hcd : c = d := by
        have := hCoeff 0
        simpa [coeff] using this
      have hTail : ∀ n, coeff cs n = coeff ds n := by
        intro n
        have := hCoeff (n + 1)
        simpa [coeff] using this
      simp [evalPoly, hcd, ihp ds hTail]

theorem graeffeStep_congr_eval (k : Nat) (p q : Poly)
    (hEq : ∀ x : Int, evalPoly p x = evalPoly q x) (y : Int) :
    evalPoly (graeffeStep k p) y = evalPoly (graeffeStep k q) y := by
  have hC := poly_coeff_ext_of_eval_eq p q hEq
  have hEven : ∀ y : Int, evalPoly (evenPart p) y = evalPoly (evenPart q) y := by
    apply evalPoly_eq_of_coeff_eq
    intro n
    rw [coeff_evenPart, coeff_evenPart, hC (2 * n)]
  have hOdd : ∀ y : Int, evalPoly (oddPart p) y = evalPoly (oddPart q) y := by
    apply evalPoly_eq_of_coeff_eq
    intro n
    rw [coeff_oddPart, coeff_oddPart, hC (2 * n + 1)]
  unfold graeffeStep
  simp [evalPoly_scale, evalPoly_sub, evalPoly_mul, evalPoly, hEven y, hOdd y]

def graeffeTower : Nat → Nat → Poly → Poly
  | 0, _, p => p
  | t + 1, k, p => graeffeTower t k (graeffeStep k p)

theorem graeffeTower_congr_eval (t k : Nat) (p q : Poly)
    (hEq : ∀ x : Int, evalPoly p x = evalPoly q x) :
    ∀ y : Int, evalPoly (graeffeTower t k p) y = evalPoly (graeffeTower t k q) y := by
  induction t generalizing p q with
  | zero => exact hEq
  | succ m ih =>
    simp [graeffeTower]
    exact ih (graeffeStep k p) (graeffeStep k q) (graeffeStep_congr_eval k p q hEq)

def prodLinear : List Int → Poly
  | [] => [1]
  | r :: rs => polyMul [-r, 1] (prodLinear rs)

def evalRoots : List Int → Int → Int
  | [], _ => 1
  | r :: rs, x => (x - r) * evalRoots rs x

theorem evalPoly_prodLinear (roots : List Int) (x : Int) :
    evalPoly (prodLinear roots) x = evalRoots roots x := by
  induction roots with
  | nil => simp [prodLinear, evalRoots, evalPoly]
  | cons r rs ih =>
    simp [prodLinear, evalRoots, evalPoly_mul, evalPoly, ih]
    grind

theorem coeff_mul_linear_zero (r : Int) (p : Poly) :
    coeff (polyMul [-r, 1] p) 0 = -r * coeff p 0 := by
  simp [polyMul, coeff_add, coeff_scale, coeff]

theorem coeff_mul_linear_succ (r : Int) (p : Poly) (n : Nat) :
    coeff (polyMul [-r, 1] p) (n + 1) = coeff p n - r * coeff p (n + 1) := by
  have hc0 : coeff ([0] : Poly) n = 0 := by
    cases n <;> simp [coeff]
  simp [polyMul, coeff_add, coeff_scale, coeff, hc0]
  grind

theorem even_mul_linear_eval (r : Int) (p : Poly) (y : Int) :
    evalPoly (evenPart (polyMul [-r, 1] p)) y =
      y * evalPoly (oddPart p) y - r * evalPoly (evenPart p) y := by
  have hRhsPoly :
      y * evalPoly (oddPart p) y - r * evalPoly (evenPart p) y =
      evalPoly (polyAdd (0 :: oddPart p) (polyScale (-r) (evenPart p))) y := by
    simp [evalPoly_add, evalPoly_scale, evalPoly]
    grind
  rw [hRhsPoly]
  apply evalPoly_eq_of_coeff_eq
  intro n
  cases n with
  | zero =>
    rw [coeff_evenPart, Nat.mul_zero, coeff_mul_linear_zero]
    simp [coeff_add, coeff_scale, coeff, coeff_evenPart]
  | succ m =>
    rw [coeff_evenPart]
    have hIdx : 2 * (m + 1) = (2 * m + 1) + 1 := by omega
    rw [hIdx, coeff_mul_linear_succ]
    rw [coeff_add, coeff_scale]
    simp [coeff, coeff_oddPart, coeff_evenPart]
    have hIdx2 : 2 * m + 1 + 1 = 2 * (m + 1) := by omega
    rw [hIdx2]
    grind

theorem odd_mul_linear_eval (r : Int) (p : Poly) (y : Int) :
    evalPoly (oddPart (polyMul [-r, 1] p)) y =
      evalPoly (evenPart p) y - r * evalPoly (oddPart p) y := by
  have hRhsPoly :
      evalPoly (evenPart p) y - r * evalPoly (oddPart p) y =
      evalPoly (polyAdd (evenPart p) (polyScale (-r) (oddPart p))) y := by
    simp [evalPoly_add, evalPoly_scale]
    grind
  rw [hRhsPoly]
  apply evalPoly_eq_of_coeff_eq
  intro n
  rw [coeff_oddPart, coeff_mul_linear_succ, coeff_add, coeff_scale, coeff_evenPart, coeff_oddPart]
  grind

theorem graeffeStep_mul_linear_eval (k : Nat) (r : Int) (p : Poly) (y : Int) :
    evalPoly (graeffeStep (k + 1) (polyMul [-r, 1] p)) y =
      (y - r ^ 2) * evalPoly (graeffeStep k p) y := by
  unfold graeffeStep
  simp [paritySign, evalPoly_scale, evalPoly_sub, evalPoly_mul, evalPoly]
  rw [even_mul_linear_eval r p y, odd_mul_linear_eval r p y]
  grind

theorem graeffeStep_prodLinear_eval (roots : List Int) (y : Int) :
    evalPoly (graeffeStep roots.length (prodLinear roots)) y =
      evalPoly (prodLinear (roots.map (fun r => r ^ 2))) y := by
  induction roots with
  | nil =>
    simp [prodLinear, graeffeStep, evenPart, oddPart, paritySign, polyMul, polySub, polyAdd,
      polyNeg, polyScale, evalPoly]
  | cons r rs ih =>
    simp [prodLinear, List.length_cons]
    rw [graeffeStep_mul_linear_eval rs.length r (prodLinear rs) y, ih]
    simp [evalPoly_mul, evalPoly]
    grind

theorem map_sq_pow_two (roots : List Int) (m : Nat) :
    (roots.map (fun r => r ^ 2)).map (fun r => r ^ (2 ^ m)) =
      roots.map (fun r => r ^ (2 ^ (m + 1))) := by
  induction roots with
  | nil => rfl
  | cons r rs ihr =>
    have hHead : (r ^ 2) ^ (2 ^ m) = r ^ (2 ^ (m + 1)) := by
      rw [← Int.pow_mul]
      have hExp : 2 * 2 ^ m = 2 ^ (m + 1) := by
        rw [Nat.pow_succ]
        omega
      rw [hExp]
    simp [List.map, hHead, ihr]

theorem map_pow_one_id (roots : List Int) :
    roots.map (fun r => r ^ (2 ^ 0)) = roots := by
  induction roots with
  | nil => rfl
  | cons r rs ihr =>
    have hr1 : r ^ (2 ^ 0) = r := by
      change r ^ 1 = r
      simp [Int.pow_succ, Int.pow_zero]
    simp [List.map, hr1, ihr]

theorem graeffeTower_prodLinear_eval (t : Nat) (roots : List Int) (y : Int) :
    evalPoly (graeffeTower t roots.length (prodLinear roots)) y =
      evalPoly (prodLinear (roots.map (fun r => r ^ (2 ^ t)))) y := by
  induction t generalizing roots y with
  | zero =>
    rw [map_pow_one_id]
    rfl
  | succ m ih =>
    simp [graeffeTower]
    have hStep := graeffeTower_congr_eval m roots.length
      (graeffeStep roots.length (prodLinear roots))
      (prodLinear (roots.map (fun r => r ^ 2)))
      (graeffeStep_prodLinear_eval roots) y
    rw [hStep]
    have hLen : roots.length = (roots.map (fun r => r ^ 2)).length := by simp
    rw [hLen, ih (roots.map (fun r => r ^ 2)) y, map_sq_pow_two roots m]

theorem graeffeTower_prodLinear_coeff_eq (t : Nat) (roots : List Int) (n : Nat) :
    coeff (graeffeTower t roots.length (prodLinear roots)) n =
      coeff (prodLinear (roots.map (fun r => r ^ (2 ^ t)))) n :=
  poly_coeff_ext_of_eval_eq _ _ (graeffeTower_prodLinear_eval t roots) n

theorem graeffeTower_coset_membership_coeff (t : Nat) (roots : List Int) (c0 : Int)
    (hMem : ∀ r ∈ roots, r ^ (2 ^ t) = c0) (n : Nat) :
    coeff (graeffeTower t roots.length (prodLinear roots)) n =
      coeff (prodLinear (List.replicate roots.length c0)) n := by
  rw [graeffeTower_prodLinear_coeff_eq]
  have hMapRep : roots.map (fun r => r ^ (2 ^ t)) = List.replicate roots.length c0 := by
    induction roots with
    | nil => rfl
    | cons r rs ih =>
      have hr : r ^ (2 ^ t) = c0 := hMem r (List.Mem.head rs)
      have hrs : ∀ x ∈ rs, x ^ (2 ^ t) = c0 := fun x hx => hMem x (List.Mem.tail r hx)
      simp [List.replicate_succ, hr, ih hrs]
  rw [hMapRep]

/-! ## Section III: Symbolic Degree Growth, Bézout Bound, & Sub-Rho Gates -/

def unconstrainedGraeffeDeg : Nat → Nat
  | 0 => 1
  | t + 1 => 2 * unconstrainedGraeffeDeg t

def sectionGraeffeDeg : Nat → Nat
  | 0 => 2
  | t + 1 => 2 * sectionGraeffeDeg t

theorem unconstrainedGraeffeDeg_eq (t : Nat) :
    unconstrainedGraeffeDeg t = 2 ^ t := by
  induction t with
  | zero => rfl
  | succ m ih =>
    simp [unconstrainedGraeffeDeg, ih, Nat.pow_succ]
    omega

theorem sectionGraeffeDeg_eq (t : Nat) :
    sectionGraeffeDeg t = 2 * 2 ^ t := by
  induction t with
  | zero => rfl
  | succ m ih =>
    simp [sectionGraeffeDeg, ih, Nat.pow_succ]
    omega

def sectionBezoutBound (k t : Nat) : Nat :=
  (sectionGraeffeDeg t) ^ (k - 1)

theorem pow_mul_nat (a b m : Nat) : (a * b) ^ m = a ^ m * b ^ m := by
  induction m with
  | zero => simp
  | succ n ih =>
    simp [Nat.pow_succ, ih]
    grind

theorem sectionBezoutBound_eq (k t : Nat) :
    sectionBezoutBound k t = 2 ^ (k - 1) * (2 ^ t) ^ (k - 1) := by
  unfold sectionBezoutBound
  rw [sectionGraeffeDeg_eq, pow_mul_nat]

theorem sectionBezoutBound_gt_factor_base_pow (k t : Nat) (hk : 2 ≤ k) :
    (2 ^ t) ^ (k - 1) < sectionBezoutBound k t := by
  rw [sectionBezoutBound_eq]
  have hBasePos : 1 ≤ (2 ^ t) ^ (k - 1) :=
    Nat.one_le_pow (k - 1) (2 ^ t) (Nat.one_le_pow t 2 (by omega))
  have hTwoGe2 : 2 ≤ 2 ^ (k - 1) := by
    cases hkm : k - 1 with
    | zero => omega
    | succ m =>
      rw [Nat.pow_succ]
      have : 1 ≤ 2 ^ m := Nat.one_le_pow m 2 (by omega)
      omega
  have hMul : 2 * (2 ^ t) ^ (k - 1) ≤ 2 ^ (k - 1) * (2 ^ t) ^ (k - 1) :=
    Nat.mul_le_mul_right _ hTwoGe2
  omega

theorem k2_sub_rho_gate_impossible (e : Nat) : ¬ (2 * e + 2 < 2) := by
  omega

theorem bezout_exponent_violates_sub_rho_gate (k e : Nat) (hk : 2 ≤ k) (he : k - 1 ≤ e) :
    ¬ (2 * e + 2 < k) := by
  omega

theorem mitm_tradeoff_violates_joint_sub_rho_gates (k a e : Nat) (hSum : a + e = k) :
    ¬ (2 * a < k ∧ 2 * e + 2 < k) := by
  omega

theorem l6o_f4_bezout_violates_gate (e : Nat) (he : 4 ≤ e) : ¬ (2 * e + 2 < 5) :=
  bezout_exponent_violates_sub_rho_gate 5 e (by omega) he

end SharedCoeffL6O

#print axioms SharedCoeffL6O.l3o_norm_factorization
#print axioms SharedCoeffL6O.l4o_norm_factorization
#print axioms SharedCoeffL6O.l5o_norm_factorization
#print axioms SharedCoeffL6O.l6o_norm_factorization
#print axioms SharedCoeffL6O.coprime_root_curve_rationality
#print axioms SharedCoeffL6O.parasitic_common_root_spoofs_norm
#print axioms SharedCoeffL6O.l2o_squarefree_chart_empty
#print axioms SharedCoeffL6O.graeffeStep_defining_identity
#print axioms SharedCoeffL6O.graeffeTower_prodLinear_coeff_eq
#print axioms SharedCoeffL6O.graeffeTower_coset_membership_coeff
#print axioms SharedCoeffL6O.sectionBezoutBound_eq
#print axioms SharedCoeffL6O.sectionBezoutBound_gt_factor_base_pow
#print axioms SharedCoeffL6O.k2_sub_rho_gate_impossible
#print axioms SharedCoeffL6O.bezout_exponent_violates_sub_rho_gate
#print axioms SharedCoeffL6O.mitm_tradeoff_violates_joint_sub_rho_gates
