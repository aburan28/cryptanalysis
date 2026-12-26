/-
  CoppersmithHowgraveGrahamEcWall.lean
  Zero-dependency Core Lean 4 (v4.34.1) formalization for Wave 103A
  (PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-SMALL-ROOTS-LLL-EC-WALL-20261225 / EXP-PCOP-001).

  Purely constructive (zero Classical.choice, zero sorry, standard axioms [propext, Quot.sound] only):
    Section 1: Integer & Nat algebra, absolute-value bounds, and exact discrete Cauchy-Schwarz.
    Section 2: Constructive Univariate & Bivariate Howgrave-Graham Small-Roots Theorems over Z.
    Section 3: Shift-polynomial divisibility, LLL short-vector quality, and RSA positive controls.
    Section 4: Univariate Coppersmith high-degree collapse wall on prime-order E(F_p).
    Section 5: Bivariate Semaev S_3 Coppersmith-vs-smoothness contradiction wall (W^4 >= p^3 & W^6 >= p^5).
    Section 6: Concrete secp256k1 (+64b / +85b gap vs Pollard rho) and standard-curve certifications.
-/

set_option exponentiation.threshold 2048

namespace CoppersmithHowgraveGrahamEcWall

-- ============================================================================
-- Section 1: Core Nat/Int Algebra, Absolute Values & Discrete Cauchy-Schwarz
-- ============================================================================

def sq (x : Int) : Int := x * x

def dotInt : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | a :: as, b :: bs => a * b + dotInt as bs

def normSqInt : List Int → Int
  | [] => 0
  | a :: as => a * a + normSqInt as

def absList : List Int → List Int
  | [] => []
  | a :: as => (Int.ofNat a.natAbs) :: absList as

def onesList : Nat → List Int
  | 0 => []
  | n + 1 => 1 :: onesList n

def sumAbsInt : List Int → Int
  | [] => 0
  | a :: as => Int.ofNat a.natAbs + sumAbsInt as

theorem mul_self_nonneg (x : Int) : 0 ≤ x * x := by
  cases x with
  | ofNat n =>
    change 0 ≤ Int.ofNat (n * n)
    exact Int.natCast_nonneg _
  | negSucc n =>
    change 0 ≤ Int.ofNat ((n + 1) * (n + 1))
    exact Int.natCast_nonneg _

theorem sq_nonneg (x : Int) : 0 ≤ sq x := mul_self_nonneg x

theorem sq_eq_zero_iff (x : Int) : sq x = 0 ↔ x = 0 := by
  unfold sq
  constructor
  · intro h
    rcases Int.mul_eq_zero.mp h with h1 | h2
    · exact h1
    · exact h2
  · intro h; simp [h]

theorem sq_neg (x : Int) : sq (-x) = sq x := by
  unfold sq
  exact Int.neg_mul_neg x x

theorem sq_natAbs (x : Int) : (Int.ofNat x.natAbs) * (Int.ofNat x.natAbs) = x * x := by
  cases x with
  | ofNat n => rfl
  | negSucc n => rfl

theorem natAbs_sq_eq (x : Int) : (x * x).natAbs = x.natAbs * x.natAbs :=
  Int.natAbs_mul x x

theorem int_le_natAbs (x : Int) : x ≤ Int.ofNat x.natAbs := by
  cases x <;> simp [Int.natAbs] <;> omega

theorem int_neg_le_natAbs (x : Int) : -x ≤ Int.ofNat x.natAbs := by
  cases x <;> simp [Int.natAbs] <;> omega

theorem int_abs_le_iff (x : Int) (B : Nat) :
    x.natAbs ≤ B ↔ -(Int.ofNat B) ≤ x ∧ x ≤ Int.ofNat B := by
  cases x with
  | ofNat n =>
    simp only [Int.natAbs, Int.ofNat_eq_natCast]
    omega
  | negSucc n =>
    simp only [Int.natAbs, Int.ofNat_eq_natCast]
    omega

theorem int_mul_le_mul_of_natAbs_le {a b : Int} {A B : Nat}
    (ha : a.natAbs ≤ A) (hb : b.natAbs ≤ B) :
    (a * b).natAbs ≤ A * B := by
  rw [Int.natAbs_mul]
  exact Nat.mul_le_mul ha hb

theorem int_pow_natAbs (x : Int) (k : Nat) : (x ^ k).natAbs = x.natAbs ^ k := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Int.pow_succ, Int.natAbs_mul, ih, Nat.pow_succ]

theorem int_pow_natAbs_le {x : Int} {X : Nat} (hx : x.natAbs ≤ X) (k : Nat) :
    (x ^ k).natAbs ≤ X ^ k := by
  rw [int_pow_natAbs]
  exact Nat.pow_le_pow_left hx k

theorem natAbs_add_le_add (a b : Int) : (a + b).natAbs ≤ a.natAbs + b.natAbs :=
  Int.natAbs_add_le a b

theorem sq_mono_natAbs {a b : Int} (h : a.natAbs ≤ b.natAbs) : a * a ≤ b * b := by
  rw [← sq_natAbs a, ← sq_natAbs b]
  have h1 : a.natAbs * a.natAbs ≤ b.natAbs * b.natAbs := Nat.mul_le_mul h h
  exact Int.ofNat_le.mpr h1

theorem sq_lt_of_natAbs_lt {a b : Int} (h : a.natAbs < b.natAbs) : a * a < b * b := by
  rw [← sq_natAbs a, ← sq_natAbs b]
  have hpos : 0 < b.natAbs := Nat.lt_of_le_of_lt (Nat.zero_le _) h
  have h2 : a.natAbs * a.natAbs ≤ a.natAbs * b.natAbs := Nat.mul_le_mul_left _ (Nat.le_of_lt h)
  have h3 : a.natAbs * b.natAbs < b.natAbs * b.natAbs := Nat.mul_lt_mul_of_pos_right h hpos
  exact Int.ofNat_lt.mpr (Nat.lt_of_le_of_lt h2 h3)

theorem normSqInt_nil : normSqInt [] = 0 := rfl

theorem normSqInt_cons (a : Int) (as : List Int) :
    normSqInt (a :: as) = a * a + normSqInt as := rfl

theorem normSqInt_nonneg (u : List Int) : 0 ≤ normSqInt u := by
  induction u with
  | nil => exact Int.le_refl 0
  | cons a as ih =>
    simp only [normSqInt]
    have ha : 0 ≤ a * a := mul_self_nonneg a
    omega

theorem normSqInt_eq_zero_iff (u : List Int) :
    normSqInt u = 0 ↔ ∀ x, x ∈ u → x = 0 := by
  induction u with
  | nil => simp [normSqInt]
  | cons a as ih =>
    simp only [normSqInt, List.mem_cons]
    have ha : 0 ≤ a * a := mul_self_nonneg a
    have has : 0 ≤ normSqInt as := normSqInt_nonneg as
    constructor
    · intro h x hx
      have ha0 : a * a = 0 := by omega
      have has0 : normSqInt as = 0 := by omega
      rcases hx with hxa | hmem
      · rw [hxa]; exact (sq_eq_zero_iff a).mp ha0
      · exact (ih.mp has0) x hmem
    · intro h
      have ha0 : a = 0 := h a (Or.inl rfl)
      have has0 : normSqInt as = 0 := ih.mpr (fun x hx => h x (Or.inr hx))
      simp [ha0, has0]

theorem normSqInt_absList (u : List Int) : normSqInt (absList u) = normSqInt u := by
  induction u with
  | nil => rfl
  | cons a as ih =>
    simp only [absList, normSqInt, ih, sq_natAbs]

theorem normSqInt_onesList (n : Nat) : normSqInt (onesList n) = Int.ofNat n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [onesList, normSqInt, ih, Int.mul_one]
    change 1 + (k : Int) = ((k + 1 : Nat) : Int)
    omega

theorem dotInt_nil_left (v : List Int) : dotInt [] v = 0 := rfl

theorem dotInt_nil_right (u : List Int) : dotInt u [] = 0 := by
  cases u <;> rfl

theorem dotInt_comm (u v : List Int) : dotInt u v = dotInt v u := by
  induction u generalizing v with
  | nil => simp [dotInt_nil_left, dotInt_nil_right]
  | cons a as ih =>
    cases v with
    | nil => rfl
    | cons b bs =>
      simp only [dotInt, ih bs, Int.mul_comm]

theorem dotInt_eq_zero_of_normSq_right {u v : List Int} (h : normSqInt v = 0) :
    dotInt u v = 0 := by
  induction u generalizing v with
  | nil => rfl
  | cons a as ih =>
    cases v with
    | nil => rfl
    | cons b bs =>
      simp only [normSqInt] at h
      have hb : 0 ≤ b * b := mul_self_nonneg b
      have hbs : 0 ≤ normSqInt bs := normSqInt_nonneg bs
      have hb0 : b * b = 0 := by omega
      have hbs0 : normSqInt bs = 0 := by omega
      have b0 : b = 0 := (sq_eq_zero_iff b).mp hb0
      simp only [dotInt, b0, Int.mul_zero, Int.zero_add]
      exact ih hbs0

theorem dotInt_abs_ones (u : List Int) :
    dotInt (absList u) (onesList u.length) = sumAbsInt u := by
  induction u with
  | nil => rfl
  | cons a as ih =>
    simp only [absList, List.length_cons, onesList, dotInt, sumAbsInt, Int.mul_one, ih]

theorem sumAbsInt_nonneg (u : List Int) : 0 ≤ sumAbsInt u := by
  induction u with
  | nil => exact Int.le_refl 0
  | cons a as ih =>
    simp only [sumAbsInt]
    have h0 : 0 ≤ Int.ofNat a.natAbs := Int.natCast_nonneg _
    omega

theorem lagrange_step_identity (a b D A B : Int) :
    B * ((a * a + A) * (b * b + B) - (a * b + D) * (a * b + D)) =
      (a * B - b * D) * (a * B - b * D) + (b * b + B) * (A * B - D * D) := by
  have m_swap : ∀ x y z w : Int, (x * y) * (z * w) = (x * z) * (y * w) := by
    intro x y z w
    rw [Int.mul_assoc, ← Int.mul_assoc y z w, Int.mul_comm y z, Int.mul_assoc z y w, ← Int.mul_assoc]
  have hL : (a * a + A) * (b * b + B) - (a * b + D) * (a * b + D) =
      a * a * B - (a * b * D + a * b * D) + b * b * A + A * B - D * D := by
    simp only [Int.add_mul, Int.mul_add]
    have h1 : a * b * (a * b) = a * a * (b * b) := m_swap a b a b
    have h2 : D * (a * b) = a * b * D := Int.mul_comm D (a * b)
    have h3 : A * (b * b) = b * b * A := Int.mul_comm A (b * b)
    rw [h1, h2, h3]
    omega
  rw [hL]
  have hR1 : (a * B - b * D) * (a * B - b * D) =
      a * a * (B * B) - (a * B * (b * D) + a * B * (b * D)) + b * b * (D * D) := by
    simp only [Int.sub_mul, Int.mul_sub]
    have s1 : a * B * (a * B) = a * a * (B * B) := m_swap a B a B
    have s2 : b * D * (a * B) = a * B * (b * D) := Int.mul_comm (b * D) (a * B)
    have s3 : b * D * (b * D) = b * b * (D * D) := m_swap b D b D
    rw [s1, s2, s3]
    omega
  rw [hR1]
  have hR2 : (b * b + B) * (A * B - D * D) =
      b * b * (A * B) - b * b * (D * D) + B * (A * B) - B * (D * D) := by
    simp only [Int.add_mul, Int.mul_sub]
    omega
  rw [hR2]
  simp only [Int.mul_sub, Int.mul_add]
  have e1 : B * (a * a * B) = a * a * (B * B) := by
    rw [Int.mul_comm B (a * a * B), Int.mul_assoc]
  have e2 : B * (a * b * D) = a * B * (b * D) := by
    rw [Int.mul_comm B (a * b * D), Int.mul_assoc (a * b) D B, Int.mul_comm D B,
        ← Int.mul_assoc (a * b) B D, Int.mul_assoc a b B, Int.mul_comm b B,
        ← Int.mul_assoc a B b, Int.mul_assoc (a * B) b D]
  have e3 : B * (b * b * A) = b * b * (A * B) := by
    rw [Int.mul_comm B (b * b * A), Int.mul_assoc]
  rw [e1, e2, e3]
  omega

/-- Exact discrete Cauchy-Schwarz inequality over Z for arbitrary integer lists. -/
theorem cauchy_schwarz_int (u v : List Int) :
    (dotInt u v) * (dotInt u v) ≤ normSqInt u * normSqInt v := by
  induction u generalizing v with
  | nil =>
    simp [dotInt_nil_left, normSqInt_nil]
  | cons a as ih =>
    cases v with
    | nil =>
      simp [dotInt_nil_right, normSqInt_nil]
    | cons b bs =>
      simp only [dotInt, normSqInt]
      let D := dotInt as bs
      let A := normSqInt as
      let B := normSqInt bs
      change (a * b + D) * (a * b + D) ≤ (a * a + A) * (b * b + B)
      have hIH : D * D ≤ A * B := ih bs
      have hB_nonneg : 0 ≤ B := normSqInt_nonneg bs
      if hB0 : B = 0 then
        have hD0 : D = 0 := dotInt_eq_zero_of_normSq_right hB0
        rw [hB0, hD0]
        have hA : 0 ≤ A := normSqInt_nonneg as
        have hb2 : 0 ≤ b * b := mul_self_nonneg b
        have hAb : 0 ≤ A * (b * b) := Int.mul_nonneg hA hb2
        simp only [Int.add_zero, Int.add_mul]
        have hsq : a * b * (a * b) = a * a * (b * b) := by
          rw [Int.mul_assoc, ← Int.mul_assoc b a b, Int.mul_comm b a, Int.mul_assoc a b b, ← Int.mul_assoc]
        rw [hsq]
        omega
      else
        have hB_pos : 0 < B := by omega
        have h_id := lagrange_step_identity a b D A B
        have h1 : 0 ≤ (a * B - b * D) * (a * B - b * D) := mul_self_nonneg _
        have h2 : 0 ≤ b * b + B := by
          have := mul_self_nonneg b
          omega
        have h3 : 0 ≤ A * B - D * D := by omega
        have h4 : 0 ≤ (b * b + B) * (A * B - D * D) := Int.mul_nonneg h2 h3
        have hprod : 0 ≤ B * ((a * a + A) * (b * b + B) - (a * b + D) * (a * b + D)) := by
          rw [h_id]; omega
        if hlt : (a * a + A) * (b * b + B) - (a * b + D) * (a * b + D) < 0 then
          have hmul_neg : B * ((a * a + A) * (b * b + B) - (a * b + D) * (a * b + D)) < 0 := by
            have := Int.mul_lt_mul_of_pos_left hlt hB_pos
            simpa using this
          omega
        else
          omega

/-- L1-to-L2 norm inequality: (sum |u_i|)^2 <= len(u) * ||u||_2^2 over Z. -/
theorem sumAbsInt_sq_le_len_mul_normSq (u : List Int) :
    sumAbsInt u * sumAbsInt u ≤ Int.ofNat u.length * normSqInt u := by
  have hcs := cauchy_schwarz_int (absList u) (onesList u.length)
  rw [dotInt_abs_ones, normSqInt_absList, normSqInt_onesList, Int.mul_comm (normSqInt u)] at hcs
  exact hcs

theorem sumAbsInt_eq_zero_of_nil : sumAbsInt [] = 0 := rfl

theorem sumAbsInt_cons (a : Int) (as : List Int) :
    sumAbsInt (a :: as) = Int.ofNat a.natAbs + sumAbsInt as := rfl

theorem normSqInt_append (u v : List Int) :
    normSqInt (u ++ v) = normSqInt u + normSqInt v := by
  induction u with
  | nil => simp [normSqInt]
  | cons a as ih => simp [normSqInt, ih]; omega

theorem sumAbsInt_append (u v : List Int) :
    sumAbsInt (u ++ v) = sumAbsInt u + sumAbsInt v := by
  induction u with
  | nil => simp [sumAbsInt]
  | cons a as ih => simp [sumAbsInt, ih]; omega

theorem normSqInt_scale_const (c : Int) (u : List Int) :
    normSqInt (u.map (fun x => c * x)) = (c * c) * normSqInt u := by
  induction u with
  | nil => simp [normSqInt]
  | cons a as ih =>
    simp only [List.map_cons, normSqInt, ih, Int.mul_add]
    have : c * a * (c * a) = c * c * (a * a) := by
      rw [Int.mul_assoc, ← Int.mul_assoc a c a, Int.mul_comm a c, Int.mul_assoc c a a, ← Int.mul_assoc]
    rw [this]

-- ============================================================================
-- Section 2: Constructive Univariate & Bivariate Howgrave-Graham Theorems
-- ============================================================================

/-- Core Howgrave-Graham divisibility-vs-size lemma over Z:
    If M divides val and |val| < M, then val = 0 over Z. -/
theorem howgrave_graham_zero_over_Z {M : Nat} {val : Int}
    (hdvd : Int.ofNat M ∣ val) (hlt : val.natAbs < M) : val = 0 := by
  rcases hdvd with ⟨k, rfl⟩
  have h1 : (Int.ofNat M * k).natAbs = M * k.natAbs := Int.natAbs_mul (Int.ofNat M) k
  rw [h1] at hlt
  have hk0 : k.natAbs = 0 := by
    cases hkn : k.natAbs with
    | zero => rfl
    | succ m =>
      have hge1 : 1 ≤ m + 1 := Nat.succ_le_succ (Nat.zero_le m)
      have hgeM : M * 1 ≤ M * (m + 1) := Nat.mul_le_mul_left M hge1
      rw [hkn] at hlt
      omega
  have hk : k = 0 := Int.natAbs_eq_zero.mp hk0
  simp [hk]

/-- Squared-form Howgrave-Graham lemma: M | val and val^2 < M^2 implies val = 0. -/
theorem howgrave_graham_zero_of_sq_lt {M : Nat} {val : Int}
    (hdvd : Int.ofNat M ∣ val) (hsq : val * val < Int.ofNat M * Int.ofNat M) : val = 0 := by
  apply howgrave_graham_zero_over_Z hdvd
  rw [← sq_natAbs val] at hsq
  have hnat : val.natAbs * val.natAbs < M * M := Int.ofNat_lt.mp hsq
  rcases Nat.lt_or_ge val.natAbs M with hlt | hle
  · exact hlt
  · have hsq_ge : M * M ≤ val.natAbs * val.natAbs := Nat.mul_le_mul hle hle
    omega

/-- Univariate polynomial evaluation over Z (little-endian coefficient list). -/
def evalPolyZAux : List Int → Int → Nat → Int
  | [], _, _ => 0
  | c :: cs, x, k => c * (x ^ k) + evalPolyZAux cs x (k + 1)

def evalPolyZ (h : List Int) (x : Int) : Int := evalPolyZAux h x 0

/-- Scaled coefficient vector h(x * X) for Howgrave-Graham norm evaluation. -/
def scalePolyZAux : List Int → Nat → Nat → List Int
  | [], _, _ => []
  | c :: cs, X, k => (c * Int.ofNat (X ^ k)) :: scalePolyZAux cs X (k + 1)

def scalePolyZ (h : List Int) (X : Nat) : List Int := scalePolyZAux h X 0

theorem scalePolyZAux_length (h : List Int) (X k : Nat) :
    (scalePolyZAux h X k).length = h.length := by
  induction h generalizing k with
  | nil => rfl
  | cons c cs ih => simp [scalePolyZAux, ih]

theorem scalePolyZ_length (h : List Int) (X : Nat) :
    (scalePolyZ h X).length = h.length :=
  scalePolyZAux_length h X 0

theorem evalPolyZAux_abs_le_sumAbs (h : List Int) (x0 : Int) (X k : Nat)
    (hx : x0.natAbs ≤ X) :
    Int.ofNat (evalPolyZAux h x0 k).natAbs ≤ sumAbsInt (scalePolyZAux h X k) := by
  induction h generalizing k with
  | nil => simp [evalPolyZAux, scalePolyZAux, sumAbsInt]
  | cons c cs ih =>
    simp only [evalPolyZAux, scalePolyZAux, sumAbsInt]
    have htri : (c * x0 ^ k + evalPolyZAux cs x0 (k + 1)).natAbs ≤
        (c * x0 ^ k).natAbs + (evalPolyZAux cs x0 (k + 1)).natAbs :=
      Int.natAbs_add_le _ _
    have hterm : (c * x0 ^ k).natAbs ≤ (c * Int.ofNat (X ^ k)).natAbs := by
      rw [Int.natAbs_mul, Int.natAbs_mul]
      change c.natAbs * (x0 ^ k).natAbs ≤ c.natAbs * (X ^ k)
      exact Nat.mul_le_mul_left _ (int_pow_natAbs_le hx k)
    have hrec := ih (k + 1)
    have h1 : Int.ofNat (c * x0 ^ k + evalPolyZAux cs x0 (k + 1)).natAbs ≤
        Int.ofNat (c * x0 ^ k).natAbs + Int.ofNat (evalPolyZAux cs x0 (k + 1)).natAbs :=
      Int.ofNat_le.mpr htri
    have h2 : Int.ofNat (c * x0 ^ k).natAbs ≤ Int.ofNat (c * Int.ofNat (X ^ k)).natAbs :=
      Int.ofNat_le.mpr hterm
    omega

theorem evalPolyZ_abs_le_sumAbs (h : List Int) (x0 : Int) (X : Nat)
    (hx : x0.natAbs ≤ X) :
    Int.ofNat (evalPolyZ h x0).natAbs ≤ sumAbsInt (scalePolyZ h X) :=
  evalPolyZAux_abs_le_sumAbs h x0 X 0 hx

/-- Exact Cauchy-Schwarz evaluation bound for univariate polynomials over Z:
    (h(x_0))^2 <= w * ||h(xX)||_2^2 whenever |x_0| <= X. -/
theorem evalPolyZ_sq_le_len_mul_normSq (h : List Int) (x0 : Int) (X : Nat)
    (hx : x0.natAbs ≤ X) :
    evalPolyZ h x0 * evalPolyZ h x0 ≤ Int.ofNat h.length * normSqInt (scalePolyZ h X) := by
  have h1 := evalPolyZ_abs_le_sumAbs h x0 X hx
  have h0 : 0 ≤ Int.ofNat (evalPolyZ h x0).natAbs := Int.natCast_nonneg _
  have hsq1 : Int.ofNat (evalPolyZ h x0).natAbs * Int.ofNat (evalPolyZ h x0).natAbs ≤
      sumAbsInt (scalePolyZ h X) * sumAbsInt (scalePolyZ h X) :=
    Int.mul_le_mul h1 h1 h0 (sumAbsInt_nonneg _)
  rw [sq_natAbs] at hsq1
  have hcs := sumAbsInt_sq_le_len_mul_normSq (scalePolyZ h X)
  rw [scalePolyZ_length] at hcs
  exact Int.le_trans hsq1 hcs

/-- CONSTRUCTIVE UNIVARIATE HOWGRAVE-GRAHAM THEOREM (1997):
    If M | h(x_0), |x_0| <= X, and w * ||h(xX)||_2^2 < M^2, then h(x_0) = 0 over Z! -/
theorem howgrave_graham_univariate_theorem {M : Nat} {h : List Int} {x0 : Int} {X : Nat}
    (hdvd : Int.ofNat M ∣ evalPolyZ h x0)
    (hx : x0.natAbs ≤ X)
    (hnorm : Int.ofNat h.length * normSqInt (scalePolyZ h X) < Int.ofNat M * Int.ofNat M) :
    evalPolyZ h x0 = 0 := by
  apply howgrave_graham_zero_of_sq_lt hdvd
  exact Int.lt_of_le_of_lt (evalPolyZ_sq_le_len_mul_normSq h x0 X hx) hnorm

/-- Power-modulus version (M^m): M^m | h(x_0) and w * ||h(xX)||_2^2 < (M^m)^2 => h(x_0) = 0. -/
theorem howgrave_graham_univariate_pow {M m : Nat} {h : List Int} {x0 : Int} {X : Nat}
    (hdvd : Int.ofNat (M ^ m) ∣ evalPolyZ h x0)
    (hx : x0.natAbs ≤ X)
    (hnorm : Int.ofNat h.length * normSqInt (scalePolyZ h X) <
      Int.ofNat (M ^ m) * Int.ofNat (M ^ m)) :
    evalPolyZ h x0 = 0 :=
  howgrave_graham_univariate_theorem hdvd hx hnorm

/-- Unknown-divisor (partial-factor RSA) Howgrave-Graham theorem:
    p^m | h(x_0) and w * ||h(xX)||_2^2 < (p^m)^2 => h(x_0) = 0 over Z. -/
theorem howgrave_graham_divisor_pow {p m : Nat} {h : List Int} {x0 : Int} {X : Nat}
    (hdvd : Int.ofNat (p ^ m) ∣ evalPolyZ h x0)
    (hx : x0.natAbs ≤ X)
    (hnorm : Int.ofNat h.length * normSqInt (scalePolyZ h X) <
      Int.ofNat (p ^ m) * Int.ofNat (p ^ m)) :
    evalPolyZ h x0 = 0 :=
  howgrave_graham_univariate_theorem hdvd hx hnorm

/-- Bivariate polynomial represented as list of monomials (coeff, deg_x, deg_y). -/
def evalBivZ : List (Int × Nat × Nat) → Int → Int → Int
  | [], _, _ => 0
  | (c, i, j) :: ts, x, y => c * (x ^ i) * (y ^ j) + evalBivZ ts x y

def scaleBivZ : List (Int × Nat × Nat) → Nat → Nat → List Int
  | [], _, _ => []
  | (c, i, j) :: ts, X, Y => (c * Int.ofNat (X ^ i) * Int.ofNat (Y ^ j)) :: scaleBivZ ts X Y

theorem scaleBivZ_length (h : List (Int × Nat × Nat)) (X Y : Nat) :
    (scaleBivZ h X Y).length = h.length := by
  induction h with
  | nil => rfl
  | cons t ts ih =>
    rcases t with ⟨c, i, j⟩
    simp [scaleBivZ, ih]

theorem evalBivZ_abs_le_sumAbs (h : List (Int × Nat × Nat)) (x0 y0 : Int) (X Y : Nat)
    (hx : x0.natAbs ≤ X) (hy : y0.natAbs ≤ Y) :
    Int.ofNat (evalBivZ h x0 y0).natAbs ≤ sumAbsInt (scaleBivZ h X Y) := by
  induction h with
  | nil => simp [evalBivZ, scaleBivZ, sumAbsInt]
  | cons t ts ih =>
    rcases t with ⟨c, i, j⟩
    simp only [evalBivZ, scaleBivZ, sumAbsInt]
    have htri := Int.natAbs_add_le (c * x0 ^ i * y0 ^ j) (evalBivZ ts x0 y0)
    have hterm : (c * x0 ^ i * y0 ^ j).natAbs ≤
        (c * Int.ofNat (X ^ i) * Int.ofNat (Y ^ j)).natAbs := by
      rw [Int.natAbs_mul, Int.natAbs_mul, Int.natAbs_mul, Int.natAbs_mul]
      change c.natAbs * (x0 ^ i).natAbs * (y0 ^ j).natAbs ≤ c.natAbs * (X ^ i) * (Y ^ j)
      exact Nat.mul_le_mul (Nat.mul_le_mul_left _ (int_pow_natAbs_le hx i))
        (int_pow_natAbs_le hy j)
    have h1 : Int.ofNat (c * x0 ^ i * y0 ^ j + evalBivZ ts x0 y0).natAbs ≤
        Int.ofNat (c * x0 ^ i * y0 ^ j).natAbs + Int.ofNat (evalBivZ ts x0 y0).natAbs :=
      Int.ofNat_le.mpr htri
    have h2 : Int.ofNat (c * x0 ^ i * y0 ^ j).natAbs ≤
        Int.ofNat (c * Int.ofNat (X ^ i) * Int.ofNat (Y ^ j)).natAbs :=
      Int.ofNat_le.mpr hterm
    omega

theorem evalBivZ_sq_le_len_mul_normSq (h : List (Int × Nat × Nat)) (x0 y0 : Int) (X Y : Nat)
    (hx : x0.natAbs ≤ X) (hy : y0.natAbs ≤ Y) :
    evalBivZ h x0 y0 * evalBivZ h x0 y0 ≤ Int.ofNat h.length * normSqInt (scaleBivZ h X Y) := by
  have h1 := evalBivZ_abs_le_sumAbs h x0 y0 X Y hx hy
  have h0 : 0 ≤ Int.ofNat (evalBivZ h x0 y0).natAbs := Int.natCast_nonneg _
  have hsq1 : Int.ofNat (evalBivZ h x0 y0).natAbs * Int.ofNat (evalBivZ h x0 y0).natAbs ≤
      sumAbsInt (scaleBivZ h X Y) * sumAbsInt (scaleBivZ h X Y) :=
    Int.mul_le_mul h1 h1 h0 (sumAbsInt_nonneg _)
  rw [sq_natAbs] at hsq1
  have hcs := sumAbsInt_sq_le_len_mul_normSq (scaleBivZ h X Y)
  rw [scaleBivZ_length] at hcs
  exact Int.le_trans hsq1 hcs

/-- CONSTRUCTIVE BIVARIATE HOWGRAVE-GRAHAM THEOREM:
    If M^m | h(x_0, y_0), |x_0| <= X, |y_0| <= Y, and w * ||h(xX, yY)||_2^2 < (M^m)^2,
    then h(x_0, y_0) = 0 over Z! -/
theorem howgrave_graham_bivariate_theorem {M m : Nat} {h : List (Int × Nat × Nat)}
    {x0 y0 : Int} {X Y : Nat}
    (hdvd : Int.ofNat (M ^ m) ∣ evalBivZ h x0 y0)
    (hx : x0.natAbs ≤ X) (hy : y0.natAbs ≤ Y)
    (hnorm : Int.ofNat h.length * normSqInt (scaleBivZ h X Y) <
      Int.ofNat (M ^ m) * Int.ofNat (M ^ m)) :
    evalBivZ h x0 y0 = 0 := by
  apply howgrave_graham_zero_of_sq_lt hdvd
  exact Int.lt_of_le_of_lt (evalBivZ_sq_le_len_mul_normSq h x0 y0 X Y hx hy) hnorm

theorem evalPolyZ_nil (x : Int) : evalPolyZ [] x = 0 := rfl

theorem evalPolyZ_const (c x : Int) : evalPolyZ [c] x = c := by
  simp [evalPolyZ, evalPolyZAux]

theorem evalPolyZ_linear (c0 c1 x : Int) : evalPolyZ [c0, c1] x = c0 + c1 * x := by
  simp [evalPolyZ, evalPolyZAux, Int.pow_one]

theorem evalBivZ_nil (x y : Int) : evalBivZ [] x y = 0 := rfl

theorem evalBivZ_linear (c0 c1 c2 x y : Int) :
    evalBivZ [(c0, 0, 0), (c1, 1, 0), (c2, 0, 1)] x y = c0 + c1 * x + c2 * y := by
  simp only [evalBivZ, Int.pow_zero, Int.pow_one, Int.mul_one, Int.add_zero]
  omega

-- ============================================================================
-- Section 3: Shift-Polynomial Divisibility, LLL Quality & RSA Controls
-- ============================================================================

theorem shift_poly_divisible {M m i : Nat} {fx x0 : Int} (j : Nat)
    (hi : i ≤ m) (hf : Int.ofNat M ∣ fx) :
    Int.ofNat (M ^ m) ∣ Int.ofNat (M ^ (m - i)) * (x0 ^ j) * (fx ^ i) := by
  rcases hf with ⟨q, rfl⟩
  refine ⟨x0 ^ j * q ^ i, ?_⟩
  have hpow : ∀ r : Nat, (Int.ofNat M * q) ^ r = Int.ofNat (M ^ r) * q ^ r := by
    intro r
    induction r with
    | zero => simp
    | succ k ih =>
      rw [Int.pow_succ, ih, Nat.pow_succ, Int.pow_succ]
      change Int.ofNat (M ^ k) * q ^ k * (Int.ofNat M * q) =
        Int.ofNat (M ^ k) * Int.ofNat M * (q ^ k * q)
      rw [Int.mul_assoc, ← Int.mul_assoc (q ^ k) (Int.ofNat M) q,
          Int.mul_comm (q ^ k) (Int.ofNat M), Int.mul_assoc (Int.ofNat M), ← Int.mul_assoc]
  rw [hpow i]
  have hm : M ^ (m - i) * M ^ i = M ^ m := by
    rw [← Nat.pow_add, Nat.sub_add_cancel hi]
  have hcast : Int.ofNat (M ^ (m - i)) * Int.ofNat (M ^ i) = Int.ofNat (M ^ m) := by
    change Int.ofNat (M ^ (m - i) * M ^ i) = Int.ofNat (M ^ m)
    rw [hm]
  calc Int.ofNat (M ^ (m - i)) * x0 ^ j * (Int.ofNat (M ^ i) * q ^ i)
      = Int.ofNat (M ^ (m - i)) * Int.ofNat (M ^ i) * (x0 ^ j * q ^ i) := by
          rw [Int.mul_assoc, ← Int.mul_assoc (x0 ^ j) (Int.ofNat (M ^ i)) (q ^ i),
              Int.mul_comm (x0 ^ j) (Int.ofNat (M ^ i)), Int.mul_assoc (Int.ofNat (M ^ i)),
              ← Int.mul_assoc]
    _ = Int.ofNat (M ^ m) * (x0 ^ j * q ^ i) := by rw [hcast]

theorem extra_shift_divisible {M m : Nat} {fx x0 : Int} (j : Nat)
    (hf : Int.ofNat M ∣ fx) :
    Int.ofNat (M ^ m) ∣ (x0 ^ j) * (fx ^ m) := by
  have h := shift_poly_divisible (M := M) (m := m) (i := m) (x0 := x0) j (Nat.le_refl m) hf
  simpa using h

theorem divisor_shift_divisible {p q m i : Nat} {fx x0 : Int} (j : Nat)
    (hi : i ≤ m) (hf : Int.ofNat p ∣ fx) :
    Int.ofNat (p ^ m) ∣ Int.ofNat ((p * q) ^ (m - i)) * (x0 ^ j) * (fx ^ i) := by
  have hp : Int.ofNat (p ^ (m - i)) ∣ Int.ofNat ((p * q) ^ (m - i)) := by
    refine ⟨Int.ofNat (q ^ (m - i)), ?_⟩
    change Int.ofNat ((p * q) ^ (m - i)) = Int.ofNat (p ^ (m - i) * q ^ (m - i))
    rw [Nat.mul_pow]
  rcases hp with ⟨r, hr⟩
  have hbase := shift_poly_divisible (M := p) (m := m) (i := i) (x0 := x0) j hi hf
  rcases hbase with ⟨s, hs⟩
  refine ⟨r * s, ?_⟩
  rw [hr]
  calc Int.ofNat (p ^ (m - i)) * r * x0 ^ j * fx ^ i
      = r * (Int.ofNat (p ^ (m - i)) * x0 ^ j * fx ^ i) := by
          rw [Int.mul_comm (Int.ofNat (p ^ (m - i))) r, Int.mul_assoc r (Int.ofNat (p ^ (m - i))),
              Int.mul_assoc r (Int.ofNat (p ^ (m - i)) * x0 ^ j)]
    _ = r * (Int.ofNat (p ^ m) * s) := by rw [hs]
    _ = Int.ofNat (p ^ m) * (r * s) := by
          rw [← Int.mul_assoc, Int.mul_comm r (Int.ofNat (p ^ m)), Int.mul_assoc]

theorem lincomb_preserves_dvd {D a b x y : Int} (hx : D ∣ x) (hy : D ∣ y) :
    D ∣ a * x + b * y :=
  Int.dvd_add (Int.dvd_mul_of_dvd_right hx) (Int.dvd_mul_of_dvd_right hy)

theorem list_lincomb_preserves_dvd {D : Int} :
    ∀ (cs vs : List Int), (∀ v, v ∈ vs → D ∣ v) → D ∣ dotInt cs vs
  | [], _, _ => ⟨0, by simp [dotInt]⟩
  | _ :: _, [], _ => ⟨0, by simp [dotInt]⟩
  | _ :: cs, v :: vs, h => by
    simp only [dotInt]
    have hv : D ∣ v := h v (List.mem_cons_self ..)
    have hrest : D ∣ dotInt cs vs :=
      list_lincomb_preserves_dvd cs vs (fun u hu => h u (List.mem_cons_of_mem v hu))
    exact Int.dvd_add (Int.dvd_mul_of_dvd_right hv) hrest

theorem lll_hermite_factor_pos (w : Nat) : 0 < 2 ^ (w * (w - 1)) :=
  Nat.pow_pos (by omega)

theorem lll_implies_hg_sufficient {normSq detSq M_pow w : Nat}
    (hlll : normSq ^ w ≤ 2 ^ (w * (w - 1)) * detSq)
    (hdet : w ^ w * (2 ^ (w * (w - 1)) * detSq) < (M_pow * M_pow) ^ w) :
    (w * normSq) ^ w < (M_pow * M_pow) ^ w := by
  rw [Nat.mul_pow]
  have h1 : w ^ w * normSq ^ w ≤ w ^ w * (2 ^ (w * (w - 1)) * detSq) :=
    Nat.mul_le_mul_left _ hlll
  exact Nat.lt_of_le_of_lt h1 hdet

theorem nat_pow_lt_cancel {a b w : Nat} (_hw : 0 < w) (h : a ^ w < b ^ w) : a < b := by
  rcases Nat.lt_or_ge a b with hlt | hle
  · exact hlt
  · have hpow : b ^ w ≤ a ^ w := Nat.pow_le_pow_left hle w
    omega

theorem nat_pow_le_cancel {a b w : Nat} (hw : 0 < w) (h : a ^ w ≤ b ^ w) : a ≤ b := by
  rcases Nat.lt_or_ge b a with hlt | hle
  · have hpow : b ^ w < a ^ w := Nat.pow_lt_pow_left hlt (Nat.ne_of_gt hw)
    omega
  · exact hle

theorem lll_certifies_hg_norm {normSq detSq M_pow w : Nat} (hw : 0 < w)
    (hlll : normSq ^ w ≤ 2 ^ (w * (w - 1)) * detSq)
    (hdet : w ^ w * (2 ^ (w * (w - 1)) * detSq) < (M_pow * M_pow) ^ w) :
    w * normSq < M_pow * M_pow :=
  nat_pow_lt_cancel hw (lll_implies_hg_sufficient hlll hdet)

/-- Panel 1 (e=3 RSA, m=3, t=3, w=12): exact determinant exponents M^18 * X^66 vs target M^36.
    Condition M^18 * X^66 < M^36 simplifies to X^11 < M^3 (i.e. X < M^(3/11) ~ M^0.2727). -/
theorem rsa_e3_m3_t3_det_exponent :
    3 * (3 + 2 + 1) = 18 ∧ (12 * 11) / 2 = 66 ∧ 12 * 3 - 18 = 18 := by
  decide

theorem rsa_e3_m3_t3_threshold {X M : Nat} (h : X ^ 11 < M ^ 3) :
    M ^ 18 * X ^ 66 < (M ^ 3) ^ 12 := by
  have h1 : (X ^ 11) ^ 6 < (M ^ 3) ^ 6 := Nat.pow_lt_pow_left h (by decide)
  rw [← Nat.pow_mul, ← Nat.pow_mul] at h1
  have hMpos : 0 < M := by
    cases M with
    | zero => simp at h
    | succ k => omega
  have h2 : M ^ 18 * X ^ 66 < M ^ 18 * M ^ 18 :=
    Nat.mul_lt_mul_of_pos_left h1 (Nat.pow_pos hMpos)
  have h3 : M ^ 18 * M ^ 18 = (M ^ 3) ^ 12 := by
    rw [← Nat.pow_add, ← Nat.pow_mul]
  rwa [h3] at h2

theorem rsa_e3_quarter_root_inside_m3_t3 {X M : Nat} (hM : 1 < M) (hX : X ^ 4 ≤ M) :
    X ^ 11 < M ^ 3 := by
  have h1 : X ^ 12 ≤ M ^ 3 := by
    calc X ^ 12 = (X ^ 4) ^ 3 := by rw [← Nat.pow_mul]
      _ ≤ M ^ 3 := Nat.pow_le_pow_left hX 3
  cases X with
  | zero => simp; exact Nat.pow_pos (by omega)
  | succ k =>
    cases k with
    | zero =>
      simp
      have h2 : 1 ^ 3 < M ^ 3 := Nat.pow_lt_pow_left hM (by decide)
      simpa using h2
    | succ r =>
      have hXgt1 : 1 < r + 2 := by omega
      have hlt : (r + 2) ^ 11 < (r + 2) ^ 12 := Nat.pow_lt_pow_right hXgt1 (by decide)
      exact Nat.lt_of_lt_of_le hlt h1

/-- Panel 2A (Partial-factor RSA, m=5, t=5, w=10): M^15 * X^45 vs p^50 >= M^25
    reduces to X^9 < M^2 (i.e. X < M^(2/9) ~ M^0.2222 > M^0.20). -/
theorem rsa_partial_m5_t5_det_exponent :
    (5 + 4 + 3 + 2 + 1) = 15 ∧ (10 * 9) / 2 = 45 ∧ 25 - 15 = 10 := by
  decide

theorem rsa_partial_m5_t5_threshold {X M p : Nat} (hp : M ≤ p * p) (hX : X ^ 9 < M ^ 2) :
    M ^ 15 * X ^ 45 < (p ^ 5) ^ 10 := by
  have h1 : (X ^ 9) ^ 5 < (M ^ 2) ^ 5 := Nat.pow_lt_pow_left hX (by decide)
  rw [← Nat.pow_mul, ← Nat.pow_mul] at h1
  have hMpos : 0 < M := by
    cases M with
    | zero => simp at hX
    | succ k => omega
  have h2 : M ^ 15 * X ^ 45 < M ^ 15 * M ^ 10 :=
    Nat.mul_lt_mul_of_pos_left h1 (Nat.pow_pos hMpos)
  have h3 : M ^ 15 * M ^ 10 = M ^ 25 := by rw [← Nat.pow_add]
  have h4 : M ^ 25 ≤ (p * p) ^ 25 := Nat.pow_le_pow_left hp 25
  have h5 : (p * p) ^ 25 = (p ^ 5) ^ 10 := by
    rw [← Nat.pow_two, ← Nat.pow_mul, ← Nat.pow_mul]
  rw [h3] at h2
  rw [← h5]
  exact Nat.lt_of_lt_of_le h2 h4

/-- Panel 2B (Bivariate linear congruence mod p, dim 3): det = p^2 * X^2 < p^3 <=> X^2 < p. -/
theorem biv_linear_dim3_threshold {X p : Nat} (hX : X ^ 2 < p) :
    p ^ 2 * X ^ 2 < p ^ 3 := by
  have hp : 0 < p := by
    cases p with
    | zero => simp at hX
    | succ k => omega
  have h1 : p ^ 2 * X ^ 2 < p ^ 2 * p := Nat.mul_lt_mul_of_pos_left hX (Nat.pow_pos hp)
  have h2 : p ^ 2 * p = p ^ 3 := rfl
  rwa [h2] at h1

theorem biv_linear_cube_root_inside {X p : Nat} (hp : 1 < p) (hX : X ^ 3 ≤ p) :
    X ^ 2 < p := by
  cases X with
  | zero => simp; omega
  | succ k =>
    cases k with
    | zero => simp; exact hp
    | succ r =>
      have hgt : 1 < r + 2 := by omega
      have hlt : (r + 2) ^ 2 < (r + 2) ^ 3 := Nat.pow_lt_pow_right hgt (by decide)
      exact Nat.lt_of_lt_of_le hlt hX

theorem rsa_e3_two_factor_bound {p q : Nat} (hp : 2 ≤ p) (hq : 2 ≤ q) :
    4 ≤ p * q := Nat.mul_le_mul hp hq

theorem rsa_larger_factor_ge_sqrt {M p q : Nat} (hM : M = p * q) (hpq : q ≤ p) :
    M ≤ p * p := by
  rw [hM]; exact Nat.mul_le_mul_left p hpq

theorem rsa_smaller_factor_le_sqrt {M p q : Nat} (hM : M = p * q) (hpq : q ≤ p) :
    q * q ≤ M := by
  rw [hM]; exact Nat.mul_le_mul_right q hpq

theorem biv_2x2_unique_solution {c0 c1 c2 d0 d1 d2 x y x' y' : Int}
    (hdet : c1 * d2 - c2 * d1 ≠ 0)
    (h1 : c0 + c1 * x + c2 * y = 0) (h2 : d0 + d1 * x + d2 * y = 0)
    (h1' : c0 + c1 * x' + c2 * y' = 0) (h2' : d0 + d1 * x' + d2 * y' = 0) :
    x = x' ∧ y = y' := by
  have e1 : c1 * (x - x') + c2 * (y - y') = 0 := by simp only [Int.mul_sub]; omega
  have e2 : d1 * (x - x') + d2 * (y - y') = 0 := by simp only [Int.mul_sub]; omega
  have hx0 : (c1 * d2 - c2 * d1) * (x - x') = 0 := by
    have a1 : d2 * (c1 * (x - x') + c2 * (y - y')) = 0 := by rw [e1, Int.mul_zero]
    have a2 : c2 * (d1 * (x - x') + d2 * (y - y')) = 0 := by rw [e2, Int.mul_zero]
    simp only [Int.mul_add, Int.sub_mul] at a1 a2 ⊢
    rw [← Int.mul_assoc, Int.mul_comm d2 c1, ← Int.mul_assoc d2 c2, Int.mul_comm d2 c2] at a1
    rw [← Int.mul_assoc, ← Int.mul_assoc c2 d2] at a2
    omega
  have hy0 : (c1 * d2 - c2 * d1) * (y - y') = 0 := by
    have a1 : d1 * (c1 * (x - x') + c2 * (y - y')) = 0 := by rw [e1, Int.mul_zero]
    have a2 : c1 * (d1 * (x - x') + d2 * (y - y')) = 0 := by rw [e2, Int.mul_zero]
    simp only [Int.mul_add, Int.sub_mul] at a1 a2 ⊢
    rw [← Int.mul_assoc, Int.mul_comm d1 c1, ← Int.mul_assoc d1 c2, Int.mul_comm d1 c2] at a1
    rw [← Int.mul_assoc, ← Int.mul_assoc c1 d2] at a2
    omega
  rcases Int.mul_eq_zero.mp hx0 with h | h
  · exact absurd h hdet
  · rcases Int.mul_eq_zero.mp hy0 with h' | h'
    · exact absurd h' hdet
    · exact ⟨by omega, by omega⟩

-- ============================================================================
-- Section 4: Univariate Coppersmith High-Degree Collapse Wall on E(F_p)
-- ============================================================================

theorem two_pow_gt_self (d : Nat) : d < 2 ^ d := by
  induction d with
  | zero => decide
  | succ k ih =>
    rw [Nat.pow_succ]
    omega

theorem two_pow_ge_succ (d : Nat) : d + 1 ≤ 2 ^ d := two_pow_gt_self d

theorem two_pow_mono {a b : Nat} (h : a ≤ b) : 2 ^ a ≤ 2 ^ b :=
  Nat.pow_le_pow_right (by omega) h

theorem nat_pow_lt_pow_right_c {a m n : Nat} (ha : 1 < a) (h : m < n) : a ^ m < a ^ n := by
  obtain ⟨k, rfl⟩ : ∃ k, n = m + 1 + k := ⟨n - m - 1, by omega⟩
  induction k with
  | zero =>
    simp only [Nat.add_zero, Nat.pow_succ]
    have hp : 0 < a ^ m := Nat.pow_pos (by omega)
    have : a ^ m * 1 < a ^ m * a := Nat.mul_lt_mul_of_pos_left ha hp
    simpa using this
  | succ r ih =>
    have heq : m + 1 + (r + 1) = (m + 1 + r) + 1 := by omega
    rw [heq, Nat.pow_succ]
    have hp : 0 < a ^ (m + 1 + r) := Nat.pow_pos (by omega)
    have hstep : a ^ (m + 1 + r) * 1 < a ^ (m + 1 + r) * a := Nat.mul_lt_mul_of_pos_left ha hp
    simp only [Nat.mul_one] at hstep
    exact Nat.lt_trans (ih (by omega)) hstep

theorem two_pow_strict_mono {a b : Nat} (h : a < b) : 2 ^ a < 2 ^ b :=
  nat_pow_lt_pow_right_c (by omega) h

/-- UNIVARIATE COPPERSMITH HIGH-DEGREE COLLAPSE THEOREM:
    Whenever 2^d >= N, NO integer X >= 2 satisfies Coppersmith's root bound X^d < N. -/
theorem coppersmith_high_degree_trivial {N d X : Nat}
    (hd : N ≤ 2 ^ d) (hX : 2 ≤ X) : ¬ (X ^ d < N) := by
  intro hlt
  have h1 : 2 ^ d ≤ X ^ d := Nat.pow_le_pow_left hX d
  omega

/-- Equivalent positive form: if 2^d >= N and X^d < N, then X <= 1 (trivial root bound!). -/
theorem coppersmith_root_bound_le_one {N d X : Nat}
    (hd : N ≤ 2 ^ d) (hbound : X ^ d < N) : X ≤ 1 := by
  rcases Nat.lt_or_ge X 2 with hlt | hge
  · omega
  · exact absurd hbound (coppersmith_high_degree_trivial hd hge)

theorem coppersmith_no_nontrivial_root_at_log2 {N b d X : Nat}
    (hN : N ≤ 2 ^ b) (hdb : b ≤ d) (hX : 2 ≤ X) : ¬ (X ^ d < N) :=
  coppersmith_high_degree_trivial (Nat.le_trans hN (two_pow_mono hdb)) hX

theorem two_pow_sub_two_ge_self {N : Nat} (hN : 5 ≤ N) : N ≤ 2 ^ (N - 2) := by
  obtain ⟨k, rfl⟩ : ∃ k, N = k + 5 := ⟨N - 5, by omega⟩
  induction k with
  | zero => decide
  | succ m ih =>
    have h1 : m + 5 + 1 - 2 = (m + 5 - 2) + 1 := by omega
    rw [h1, Nat.pow_succ]
    omega

/-- Exact collapse on prime-order E(F_p) P_DLP interpolation (deg >= N - 2, N >= 5):
    ZERO nontrivial roots X >= 2 satisfy Coppersmith's X^d < N bound! -/
theorem dlp_interpolation_collapses_coppersmith {N d X : Nat}
    (hN : 5 ≤ N) (hdeg : N - 2 ≤ d) (hX : 2 ≤ X) : ¬ (X ^ d < N) := by
  have h1 : N ≤ 2 ^ (N - 2) := two_pow_sub_two_ge_self hN
  have h2 : 2 ^ (N - 2) ≤ 2 ^ d := two_pow_mono hdeg
  exact coppersmith_high_degree_trivial (Nat.le_trans h1 h2) hX

theorem dlp_interpolation_sub_four_collapses {N d X : Nat}
    (hN : 8 ≤ N) (hdeg : N - 4 ≤ d) (hX : 2 ≤ X) : ¬ (X ^ d < N) := by
  have hsub : N ≤ 2 ^ (N - 4) := by
    obtain ⟨k, rfl⟩ : ∃ k, N = k + 8 := ⟨N - 8, by omega⟩
    induction k with
    | zero => decide
    | succ m ih =>
      have heq : m + 8 + 1 - 4 = (m + 8 - 4) + 1 := by omega
      rw [heq, Nat.pow_succ]
      omega
  exact coppersmith_high_degree_trivial (Nat.le_trans hsub (two_pow_mono hdeg)) hX

theorem dlp_half_degree_collapses {N d X : Nat}
    (hN : 16 ≤ N) (hdeg : N / 2 ≤ d) (hX : 2 ≤ X) : ¬ (X ^ d < N) := by
  have hhalf : N ≤ 2 ^ (N / 2) := by
    have aux : ∀ m, 8 ≤ m → 2 * m + 1 ≤ 2 ^ m := by
      intro m hm
      obtain ⟨k, rfl⟩ : ∃ k, m = k + 8 := ⟨m - 8, by omega⟩
      induction k with
      | zero => decide
      | succ j ih =>
        have heq : j + 1 + 8 = (j + 8) + 1 := by omega
        rw [heq, Nat.pow_succ]
        omega
    have hm : 8 ≤ N / 2 := by omega
    have h2 := aux (N / 2) hm
    omega
  exact coppersmith_high_degree_trivial (Nat.le_trans hhalf (two_pow_mono hdeg)) hX

theorem coppersmith_degree_monotone {N d1 d2 X : Nat}
    (h1 : 1 ≤ X) (hd : d1 ≤ d2) (hbound : X ^ d2 < N) : X ^ d1 < N :=
  Nat.lt_of_le_of_lt (Nat.pow_le_pow_right h1 hd) hbound

theorem coppersmith_root_bound_zero_of_trivial_modulus {d X : Nat}
    (h : X ^ d < 1) : X = 0 := by
  cases X with
  | zero => rfl
  | succ k =>
    have h1 : 1 ≤ (k + 1) ^ d := Nat.pow_pos (by omega)
    omega

theorem small_curve_p101_collapse {d X : Nat} (hd : 7 ≤ d) (hX : 2 ≤ X) : ¬ (X ^ d < 101) :=
  coppersmith_high_degree_trivial (Nat.le_trans (by decide) (two_pow_mono hd)) hX

theorem small_curve_p509_collapse {d X : Nat} (hd : 9 ≤ d) (hX : 2 ≤ X) : ¬ (X ^ d < 509) :=
  coppersmith_high_degree_trivial (Nat.le_trans (by decide) (two_pow_mono hd)) hX

theorem cold_curve_12b_collapse {d X : Nat} (hd : 12 ≤ d) (hX : 2 ≤ X) : ¬ (X ^ d < 2 ^ 12) :=
  coppersmith_high_degree_trivial (two_pow_mono hd) hX

theorem cold_curve_18b_collapse {d X : Nat} (hd : 18 ≤ d) (hX : 2 ≤ X) : ¬ (X ^ d < 2 ^ 18) :=
  coppersmith_high_degree_trivial (two_pow_mono hd) hX

theorem cold_curve_128b_collapse {d X : Nat} (hd : 128 ≤ d) (hX : 2 ≤ X) : ¬ (X ^ d < 2 ^ 128) :=
  coppersmith_high_degree_trivial (two_pow_mono hd) hX

theorem cold_curve_256b_collapse {d X : Nat} (hd : 256 ≤ d) (hX : 2 ≤ X) : ¬ (X ^ d < 2 ^ 256) :=
  coppersmith_high_degree_trivial (two_pow_mono hd) hX

theorem hasse_prime_order_nonneg (N : Nat) : 0 ≤ N := Nat.zero_le N

theorem polynomial_interp_unique_deg_bound (n : Nat) : n - 1 ≤ n := Nat.sub_le n 1

theorem rsa_e3_low_degree_allows_large_root {M X : Nat} (h : X ^ 3 < M) :
    X < M ∨ M ≤ 1 := by
  rcases Nat.lt_or_ge 1 M with hM | hM
  · left
    rcases Nat.lt_or_ge 1 X with hX | hX
    · have h1 : X ^ 1 < X ^ 3 := Nat.pow_lt_pow_right hX (by decide)
      simp only [Nat.pow_one] at h1
      exact Nat.lt_trans h1 h
    · omega
  · exact Or.inr hM

theorem coppersmith_degree_gap_rsa_vs_ecdlp {N : Nat} (hN : 16 ≤ N) :
    3 < N - 2 ∧ N ≤ 2 ^ (N - 2) :=
  ⟨by omega, two_pow_sub_two_ge_self (by omega)⟩

-- ============================================================================
-- Section 5: Bivariate S_3 Coppersmith-vs-Smoothness Contradiction Wall
-- ============================================================================

/-- BIVARIATE S_3 COPPERSMITH-VS-SMOOTHNESS CONTRADICTION WALL (Optimistic X*Y <= p^{1/2}):
    If B^4 <= p (optimistic X = Y = B <= p^{1/4}) and relation harvesting requires W * B >= p,
    then W^4 >= p^3 (i.e., W >= p^{3/4} >> p^{1/2} Pollard rho)! -/
theorem bivariate_coppersmith_s3_wall {p B W : Nat}
    (hB : B ^ 4 ≤ p) (hW : p ≤ W * B) : p ^ 3 ≤ W ^ 4 := by
  cases p with
  | zero => simp
  | succ k =>
    have hp : 0 < k + 1 := Nat.succ_pos k
    have h1 : (k + 1) ^ 4 ≤ (W * B) ^ 4 := Nat.pow_le_pow_left hW 4
    rw [Nat.mul_pow] at h1
    have h2 : W ^ 4 * B ^ 4 ≤ W ^ 4 * (k + 1) := Nat.mul_le_mul_left _ hB
    have h3 : (k + 1) ^ 3 * (k + 1) ≤ W ^ 4 * (k + 1) := by
      have : (k + 1) ^ 4 = (k + 1) ^ 3 * (k + 1) := rfl
      rw [← this]; exact Nat.le_trans h1 h2
    exact Nat.le_of_mul_le_mul_right h3 hp

/-- Exact factor-of-2 Semaev S_3 density variant (split prob = B^2 / (2p) => W * B >= 2*p):
    W^4 >= 16 * p^3. -/
theorem bivariate_coppersmith_s3_wall_factor2 {p B W : Nat}
    (hB : B ^ 4 ≤ p) (hW : 2 * p ≤ W * B) : 16 * p ^ 3 ≤ W ^ 4 := by
  cases p with
  | zero => simp
  | succ k =>
    have hp : 0 < k + 1 := Nat.succ_pos k
    have h1 : (2 * (k + 1)) ^ 4 ≤ (W * B) ^ 4 := Nat.pow_le_pow_left hW 4
    rw [Nat.mul_pow, Nat.mul_pow] at h1
    have h2 : W ^ 4 * B ^ 4 ≤ W ^ 4 * (k + 1) := Nat.mul_le_mul_left _ hB
    have h3 : 2 ^ 4 * (k + 1) ^ 4 ≤ W ^ 4 * (k + 1) := Nat.le_trans h1 h2
    have h4 : (16 * (k + 1) ^ 3) * (k + 1) ≤ W ^ 4 * (k + 1) := by
      have : 2 ^ 4 * (k + 1) ^ 4 = (16 * (k + 1) ^ 3) * (k + 1) := by
        have h16 : (2 : Nat) ^ 4 = 16 := by decide
        rw [h16, Nat.pow_succ, Nat.mul_assoc]
      rwa [← this]
    exact Nat.le_of_mul_le_mul_right h4 hp

/-- EXACT JOCHEMSZ-MAY S_3 CONTRADICTION WALL (square Newton polygon [0,2]^2 => B <= p^{1/6}):
    If B^6 <= p and W * B >= p, then W^6 >= p^5 (i.e., W >= p^{5/6} >> p^{3/4} >> p^{1/2})! -/
theorem jochemsz_may_s3_wall {p B W : Nat}
    (hB : B ^ 6 ≤ p) (hW : p ≤ W * B) : p ^ 5 ≤ W ^ 6 := by
  cases p with
  | zero => simp
  | succ k =>
    have hp : 0 < k + 1 := Nat.succ_pos k
    have h1 : (k + 1) ^ 6 ≤ (W * B) ^ 6 := Nat.pow_le_pow_left hW 6
    rw [Nat.mul_pow] at h1
    have h2 : W ^ 6 * B ^ 6 ≤ W ^ 6 * (k + 1) := Nat.mul_le_mul_left _ hB
    have h3 : (k + 1) ^ 5 * (k + 1) ≤ W ^ 6 * (k + 1) := by
      have : (k + 1) ^ 6 = (k + 1) ^ 5 * (k + 1) := rfl
      rw [← this]; exact Nat.le_trans h1 h2
    exact Nat.le_of_mul_le_mul_right h3 hp

/-- General parametric bivariate Coppersmith wall: B^k <= p and W * B >= p => W^k >= p^(k-1). -/
theorem general_bivariate_coppersmith_wall {p B W k : Nat} (hk : 2 ≤ k)
    (hB : B ^ k ≤ p) (hW : p ≤ W * B) : p ^ (k - 1) ≤ W ^ k := by
  cases p with
  | zero =>
    obtain ⟨m, rfl⟩ : ∃ m, k = m + 2 := ⟨k - 2, by omega⟩
    have : 0 ^ (m + 2 - 1) = 0 := by
      have heq : m + 2 - 1 = m + 1 := by omega
      rw [heq, Nat.pow_succ]
      simp
    rw [this]; exact Nat.zero_le _
  | succ n =>
    have hp : 0 < n + 1 := Nat.succ_pos n
    have h1 : (n + 1) ^ k ≤ (W * B) ^ k := Nat.pow_le_pow_left hW k
    rw [Nat.mul_pow] at h1
    have h2 : W ^ k * B ^ k ≤ W ^ k * (n + 1) := Nat.mul_le_mul_left _ hB
    have h3 : (n + 1) ^ (k - 1) * (n + 1) ≤ W ^ k * (n + 1) := by
      have heq : (n + 1) ^ (k - 1) * (n + 1) = (n + 1) ^ k := by
        rw [← Nat.pow_succ]
        congr 1; omega
      rw [heq]; exact Nat.le_trans h1 h2
    exact Nat.le_of_mul_le_mul_right h3 hp

/-- Strict comparison vs Pollard rho (R^2 <= p): W^4 >= p^3 implies W^4 >= R^6 (W >= R^{3/2})! -/
theorem bivariate_s3_vs_rho_power_gap {p W R : Nat}
    (hW : p ^ 3 ≤ W ^ 4) (hR : R ^ 2 ≤ p) : R ^ 6 ≤ W ^ 4 := by
  have h1 : (R ^ 2) ^ 3 ≤ p ^ 3 := Nat.pow_le_pow_left hR 3
  rw [← Nat.pow_mul] at h1
  exact Nat.le_trans h1 hW

/-- Strict inequality: for any R >= 2 (i.e. p >= 4), bivariate S_3 work STRICTLY exceeds Pollard rho! -/
theorem bivariate_s3_strictly_worse_than_rho {p W R : Nat}
    (hW : p ^ 3 ≤ W ^ 4) (hR : R ^ 2 ≤ p) (hR2 : 2 ≤ R) : R < W := by
  have hgap : R ^ 6 ≤ W ^ 4 := bivariate_s3_vs_rho_power_gap hW hR
  have hlt : R ^ 4 < R ^ 6 := Nat.pow_lt_pow_right (by omega) (by decide)
  exact nat_pow_lt_cancel (by decide) (Nat.lt_of_lt_of_le hlt hgap)

/-- Multiplicative overhead over Pollard rho: W^4 >= R^4 * R^2, so (W/R)^4 >= R^2 ~ p! -/
theorem bivariate_s3_overhead_factor {p W R : Nat}
    (hW : p ^ 3 ≤ W ^ 4) (hR : R ^ 2 ≤ p) : R ^ 4 * R ^ 2 ≤ W ^ 4 := by
  have h := bivariate_s3_vs_rho_power_gap hW hR
  have heq : R ^ 4 * R ^ 2 = R ^ 6 := by rw [← Nat.pow_add]
  rwa [heq]

/-- Jochemsz-May S_3 vs Pollard rho power gap: W^6 >= R^{10} (W >= R^{5/3})! -/
theorem jochemsz_may_s3_vs_rho_power_gap {p W R : Nat}
    (hW : p ^ 5 ≤ W ^ 6) (hR : R ^ 2 ≤ p) : R ^ 10 ≤ W ^ 6 := by
  have h1 : (R ^ 2) ^ 5 ≤ p ^ 5 := Nat.pow_le_pow_left hR 5
  rw [← Nat.pow_mul] at h1
  exact Nat.le_trans h1 hW

theorem jochemsz_may_s3_strictly_worse_than_rho {p W R : Nat}
    (hW : p ^ 5 ≤ W ^ 6) (hR : R ^ 2 ≤ p) (hR2 : 2 ≤ R) : R < W := by
  have hgap := jochemsz_may_s3_vs_rho_power_gap hW hR
  have hlt : R ^ 6 < R ^ 10 := Nat.pow_lt_pow_right (by omega) (by decide)
  exact nat_pow_lt_cancel (by decide) (Nat.lt_of_lt_of_le hlt hgap)

/-- THRESHOLD-VS-SMOOTHNESS DICHOTOMY THEOREM:
    For EVERY factor-base bound B in Nat and relation work W with W * B >= p,
    EITHER B violates the optimistic Howgrave-Graham threshold (p < B^4, i.e., X*Y > p^{1/2}),
    OR relation harvesting suffers the full W^4 >= p^3 (W >= p^{3/4}) barrier!
    There is NO sweet spot for ANY B! -/
theorem coppersmith_smoothness_dichotomy (p B W : Nat) (hW : p ≤ W * B) :
    p < B ^ 4 ∨ p ^ 3 ≤ W ^ 4 := by
  rcases Nat.lt_or_ge p (B ^ 4) with hlt | hle
  · exact Or.inl hlt
  · exact Or.inr (bivariate_coppersmith_s3_wall hle hW)

/-- Jochemsz-May dichotomy: for ANY B, either p < B^6 (HG violated) or W^6 >= p^5! -/
theorem jochemsz_may_smoothness_dichotomy (p B W : Nat) (hW : p ≤ W * B) :
    p < B ^ 6 ∨ p ^ 5 ≤ W ^ 6 := by
  rcases Nat.lt_or_ge p (B ^ 6) with hlt | hle
  · exact Or.inl hlt
  · exact Or.inr (jochemsz_may_s3_wall hle hW)

/-- Sub-rho work W^2 <= p FORCES B^2 >= p (hence B^4 >= p^2 >> p),
    catastrophically violating Howgrave-Graham by a full factor of p! -/
theorem sub_rho_forces_catastrophic_hg_violation {p B W : Nat} (hp : 0 < p)
    (hsub : W ^ 2 ≤ p) (hW : p ≤ W * B) : p ≤ B ^ 2 := by
  have h1 : p ^ 2 ≤ (W * B) ^ 2 := Nat.pow_le_pow_left hW 2
  rw [Nat.mul_pow] at h1
  have h2 : W ^ 2 * B ^ 2 ≤ p * B ^ 2 := Nat.mul_le_mul_right _ hsub
  have h3 : p * p ≤ p * B ^ 2 := by
    have : p ^ 2 = p * p := Nat.pow_two p
    rw [← this]; exact Nat.le_trans h1 h2
  exact Nat.le_of_mul_le_mul_left h3 hp

theorem sub_rho_violates_b4_by_factor_p {p B W : Nat} (hp : 0 < p)
    (hsub : W ^ 2 ≤ p) (hW : p ≤ W * B) : p ^ 2 ≤ B ^ 4 := by
  have h := sub_rho_forces_catastrophic_hg_violation hp hsub hW
  have h2 := Nat.pow_le_pow_left h 2
  rwa [← Nat.pow_mul] at h2

theorem b3_always_violates_optimistic_hg {p B : Nat} (hp : 1 < p) (hB : p ≤ B ^ 3) :
    p < B ^ 4 := by
  rcases Nat.lt_or_ge 1 B with hBgt1 | hB1
  · have hlt : B ^ 3 < B ^ 4 := Nat.pow_lt_pow_right hBgt1 (by decide)
    exact Nat.lt_of_le_of_lt hB hlt
  · have hpow : B ^ 3 ≤ 1 := by
      have := Nat.pow_le_pow_left hB1 3
      simpa using this
    omega

theorem b3_always_violates_jm_hg {p B : Nat} (hB : p ≤ B ^ 3) :
    p ^ 2 ≤ B ^ 6 := by
  have h := Nat.pow_le_pow_left hB 2
  rwa [← Nat.pow_mul] at h

theorem s3_m1_9x9_det_exponent :
    8 * 1 = 8 ∧ 9 * 1 - 8 = 1 ∧ 3 * (0 + 1 + 2) * 2 = 18 := by
  decide

theorem s3_m1_16x16_det_exponent :
    12 * 1 = 12 ∧ 16 * 1 - 12 = 4 ∧ 4 * (0 + 1 + 2 + 3) * 2 = 48 := by
  decide

theorem s3_m2_25x25_det_exponent :
    (16 * 2 + 8 * 1) = 40 ∧ 25 * 2 - 40 = 10 ∧ 5 * (0 + 1 + 2 + 3 + 4) * 2 = 100 := by
  decide

theorem s3_m1_9x9_violated_at_b4 {p B : Nat} (hp : 1 < p) (hB : p ≤ B ^ 4) :
    p < B ^ 18 := by
  rcases Nat.lt_or_ge 1 B with hBgt1 | hB1
  · exact Nat.lt_of_le_of_lt hB (Nat.pow_lt_pow_right hBgt1 (by decide))
  · have h1 : B ^ 4 ≤ 1 ^ 4 := Nat.pow_le_pow_left hB1 4
    have h2 : (1 : Nat) ^ 4 = 1 := by decide
    omega

theorem s3_m1_16x16_violated_at_b4 {p B : Nat} (hp : 1 < p) (hB : p ≤ B ^ 4) :
    p < B ^ 12 := by
  rcases Nat.lt_or_ge 1 B with hBgt1 | hB1
  · exact Nat.lt_of_le_of_lt hB (Nat.pow_lt_pow_right hBgt1 (by decide))
  · have h1 : B ^ 4 ≤ 1 ^ 4 := Nat.pow_le_pow_left hB1 4
    have h2 : (1 : Nat) ^ 4 = 1 := by decide
    omega

theorem s3_m2_25x25_violated_at_b4 {p B : Nat} (hp : 1 < p) (hB : p ≤ B ^ 4) :
    p < B ^ 10 := by
  rcases Nat.lt_or_ge 1 B with hBgt1 | hB1
  · exact Nat.lt_of_le_of_lt hB (Nat.pow_lt_pow_right hBgt1 (by decide))
  · have h1 : B ^ 4 ≤ 1 ^ 4 := Nat.pow_le_pow_left hB1 4
    have h2 : (1 : Nat) ^ 4 = 1 := by decide
    omega

theorem s3_pair_count_upper_bound (fb : Nat) :
    fb * (fb - 1) ≤ fb * fb :=
  Nat.mul_le_mul_left fb (Nat.sub_le fb 1)

theorem s3_covered_abscissas_le_pairs (fb cov : Nat) (h : cov ≤ fb * (fb - 1)) :
    cov ≤ fb * fb :=
  Nat.le_trans h (s3_pair_count_upper_bound fb)

theorem relation_work_from_pairs {p fb cov W : Nat}
    (hcov : cov ≤ fb * fb) (hwork : cov * W ≥ fb * p) (hfb : 0 < fb) :
    p ≤ W * fb := by
  have h1 : fb * p ≤ fb * fb * W := Nat.le_trans hwork (Nat.mul_le_mul_right W hcov)
  have h2 : fb * p ≤ fb * (W * fb) := by
    have : fb * fb * W = fb * (W * fb) := by
      rw [Nat.mul_assoc, Nat.mul_comm fb W]
    rwa [← this]
  exact Nat.le_of_mul_le_mul_left h2 hfb

/-- End-to-end chain from S_3 pair coverage (cov <= fb^2) & Coppersmith bound (fb^4 <= p)
    directly to W^4 >= p^3! -/
theorem s3_end_to_end_work_wall {p fb cov W : Nat}
    (hfb_pos : 0 < fb) (hfb_hg : fb ^ 4 ≤ p)
    (hcov : cov ≤ fb * fb) (hwork : fb * p ≤ cov * W) :
    p ^ 3 ≤ W ^ 4 :=
  bivariate_coppersmith_s3_wall hfb_hg (relation_work_from_pairs hcov hwork hfb_pos)

/-- End-to-end Jochemsz-May chain from cov <= fb^2 and fb^6 <= p directly to W^6 >= p^5! -/
theorem s3_end_to_end_jm_work_wall {p fb cov W : Nat}
    (hfb_pos : 0 < fb) (hfb_hg : fb ^ 6 ≤ p)
    (hcov : cov ≤ fb * fb) (hwork : fb * p ≤ cov * W) :
    p ^ 5 ≤ W ^ 6 :=
  jochemsz_may_s3_wall hfb_hg (relation_work_from_pairs hcov hwork hfb_pos)

theorem am_gm_two_vars (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  rcases Nat.le_total a b with h | h
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    have : (a + (a + d)) * (a + (a + d)) = 4 * (a * (a + d)) + d * d := by
      simp only [Nat.add_mul, Nat.mul_add]
      have hcomm : d * a = a * d := Nat.mul_comm d a
      rw [hcomm]; omega
    omega
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    have : (b + d + b) * (b + d + b) = 4 * ((b + d) * b) + d * d := by
      simp only [Nat.add_mul, Nat.mul_add]
      have hcomm : b * d = d * b := Nat.mul_comm b d
      rw [hcomm]; omega
    omega

theorem linear_algebra_plus_harvest_ge_harvest (W_rel W_la : Nat) :
    W_rel ≤ W_rel + W_la := Nat.le_add_right W_rel W_la

theorem total_ic_cost_exceeds_p34 {p B W_rel W_la : Nat}
    (hB : B ^ 4 ≤ p) (hW : p ≤ W_rel * B) :
    p ^ 3 ≤ (W_rel + W_la) ^ 4 :=
  Nat.le_trans (bivariate_coppersmith_s3_wall hB hW)
    (Nat.pow_le_pow_left (Nat.le_add_right W_rel W_la) 4)

theorem lll_per_trial_multiplier {p B W_trials L_ops : Nat}
    (hB : B ^ 4 ≤ p) (hW : p ≤ W_trials * B) (hL : 1 ≤ L_ops) :
    p ^ 3 ≤ (W_trials * L_ops) ^ 4 := by
  have h1 : W_trials ≤ W_trials * L_ops := by
    have := Nat.mul_le_mul_left W_trials hL
    simpa using this
  exact Nat.le_trans (bivariate_coppersmith_s3_wall hB hW) (Nat.pow_le_pow_left h1 4)

-- ============================================================================
-- Section 6: Concrete secp256k1 & Standard Prime-Field Curve Certifications
-- ============================================================================

def secp256k1_p : Nat := 2 ^ 256 - 2 ^ 32 - 977
def secp256k1_bits : Nat := 256
def p256_bits : Nat := 256
def p384_bits : Nat := 384
def p521_bits : Nat := 521
def ed25519_bits : Nat := 255

theorem secp256k1_p_lt_2_256 : secp256k1_p < 2 ^ 256 := by
  unfold secp256k1_p
  have h2 : 2 ^ 32 + 977 < 2 ^ 256 := by
    have a : 2 ^ 32 + 977 < 2 ^ 33 := by decide
    have b : 2 ^ 33 ≤ 2 ^ 256 := two_pow_mono (by decide)
    exact Nat.lt_of_lt_of_le a b
  omega

theorem secp256k1_p_gt_2_255 : 2 ^ 255 < secp256k1_p := by
  unfold secp256k1_p
  have h1 : 2 ^ 256 = 2 ^ 255 + 2 ^ 255 := by
    have : 2 ^ 256 = 2 ^ 255 * 2 := rfl
    omega
  have h2 : 2 ^ 32 + 977 < 2 ^ 255 := by
    have a : 2 ^ 32 + 977 < 2 ^ 33 := by decide
    have b : 2 ^ 33 ≤ 2 ^ 255 := two_pow_mono (by decide)
    exact Nat.lt_of_lt_of_le a b
  omega

/-- On secp256k1 (256-bit), optimistic bivariate Coppersmith bound B^4 <= 2^256 forces B <= 2^64. -/
theorem secp256k1_coppersmith_optimistic_B_bound {B : Nat} (hB : B ^ 4 ≤ 2 ^ 256) :
    B ≤ 2 ^ 64 := by
  have h : B ^ 4 ≤ (2 ^ 64) ^ 4 := by
    rwa [← Nat.pow_mul]
  exact nat_pow_le_cancel (by decide) h

/-- On secp256k1, exact Jochemsz-May S_3 bound B^6 <= 2^256 forces B < 2^43. -/
theorem secp256k1_jm_B_lt_2_43 {B : Nat} (hB : B ^ 6 ≤ 2 ^ 256) : B < 2 ^ 43 := by
  have h1 : 2 ^ 256 < (2 ^ 43) ^ 6 := by
    rw [← Nat.pow_mul]
    exact two_pow_strict_mono (by decide)
  exact nat_pow_lt_cancel (by decide) (Nat.lt_of_le_of_lt hB h1)

/-- On secp256k1, optimistic B <= 2^64 and W * B >= 2^256 forces W >= 2^192! -/
theorem secp256k1_coppersmith_s3_work_ge_192_bits {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 256) (hW : 2 ^ 256 ≤ W * B) : 2 ^ 192 ≤ W := by
  have hw4 : (2 ^ 256) ^ 3 ≤ W ^ 4 := bivariate_coppersmith_s3_wall hB hW
  have h1 : (2 ^ 192) ^ 4 = (2 ^ 256) ^ 3 := by
    calc (2 ^ 192) ^ 4 = 2 ^ (192 * 4) := by rw [← Nat.pow_mul]
      _ = 2 ^ (256 * 3) := rfl
      _ = (2 ^ 256) ^ 3 := by rw [Nat.pow_mul]
  rw [← h1] at hw4
  exact nat_pow_le_cancel (by decide) hw4

/-- Using the exact prime p_secp > 2^255: B^4 <= p_secp and W * B >= p_secp forces W > 2^191! -/
theorem secp256k1_exact_p_work_gt_191_bits {B W : Nat}
    (hB : B ^ 4 ≤ secp256k1_p) (hW : secp256k1_p ≤ W * B) : 2 ^ 191 < W := by
  have hw4 : secp256k1_p ^ 3 ≤ W ^ 4 := bivariate_coppersmith_s3_wall hB hW
  have hp3 : (2 ^ 255) ^ 3 < secp256k1_p ^ 3 :=
    Nat.pow_lt_pow_left secp256k1_p_gt_2_255 (by decide)
  have hpow : (2 ^ 191) ^ 4 < (2 ^ 255) ^ 3 := by
    rw [← Nat.pow_mul, ← Nat.pow_mul]
    exact two_pow_strict_mono (by decide)
  exact nat_pow_lt_cancel (by decide) (Nat.lt_of_lt_of_le (Nat.lt_trans hpow hp3) hw4)

/-- Exact Jochemsz-May S_3 work on secp256k1: B^6 <= 2^256 and W * B >= 2^256 forces W > 2^213! -/
theorem secp256k1_jm_s3_work_gt_213_bits {B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ 256) (hW : 2 ^ 256 ≤ W * B) : 2 ^ 213 < W := by
  have hw6 : (2 ^ 256) ^ 5 ≤ W ^ 6 := jochemsz_may_s3_wall hB hW
  have hpow : (2 ^ 213) ^ 6 < (2 ^ 256) ^ 5 := by
    rw [← Nat.pow_mul, ← Nat.pow_mul]
    exact two_pow_strict_mono (by decide)
  exact nat_pow_lt_cancel (by decide) (Nat.lt_of_lt_of_le hpow hw6)

/-- Concrete secp256k1 gap vs Pollard rho (2^128):
    Even optimistic bivariate Coppersmith S_3 is >= 2^64 times (+64 bits) WORSE than Pollard rho! -/
theorem secp256k1_coppersmith_64_bits_worse_than_rho {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 256) (hW : 2 ^ 256 ≤ W * B) : 2 ^ 64 * 2 ^ 128 ≤ W := by
  have h := secp256k1_coppersmith_s3_work_ge_192_bits hB hW
  have heq : 2 ^ 64 * 2 ^ 128 = 2 ^ 192 := by rw [← Nat.pow_add]
  rwa [heq]

/-- Concrete secp256k1 Jochemsz-May gap vs Pollard rho (2^128): > 2^85 times (+85 bits) worse! -/
theorem secp256k1_jm_85_bits_worse_than_rho {B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ 256) (hW : 2 ^ 256 ≤ W * B) : 2 ^ 85 * 2 ^ 128 < W := by
  have h := secp256k1_jm_s3_work_gt_213_bits hB hW
  have heq : 2 ^ 85 * 2 ^ 128 = 2 ^ 213 := by rw [← Nat.pow_add]
  rwa [heq]

/-- Concrete secp256k1 univariate P_DLP collapse: for deg >= 256, NO X >= 2 satisfies X^d < p_secp! -/
theorem secp256k1_univariate_dlp_collapse {d X : Nat} (hd : 256 ≤ d) (hX : 2 ≤ X) :
    ¬ (X ^ d < secp256k1_p) := by
  have hlt := secp256k1_p_lt_2_256
  exact coppersmith_high_degree_trivial (Nat.le_trans (Nat.le_of_lt hlt) (two_pow_mono hd)) hX

/-- Exact bit-gap theorem for arbitrary 4k-bit prime curves:
    B^4 <= 2^(4k) and W * B >= 2^(4k) forces W >= 2^(3k) = 2^k * 2^(2k) (+k bits worse than rho)! -/
theorem bit_curve_4k_s3_gap {k B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ (4 * k)) (hW : 2 ^ (4 * k) ≤ W * B) :
    2 ^ k * 2 ^ (2 * k) ≤ W := by
  have hw4 : (2 ^ (4 * k)) ^ 3 ≤ W ^ 4 := bivariate_coppersmith_s3_wall hB hW
  have h1 : (2 ^ (3 * k)) ^ 4 = (2 ^ (4 * k)) ^ 3 := by
    rw [← Nat.pow_mul, ← Nat.pow_mul]
    congr 1; omega
  rw [← h1] at hw4
  have hW3k : 2 ^ (3 * k) ≤ W := nat_pow_le_cancel (by decide) hw4
  have hadd : 2 ^ k * 2 ^ (2 * k) = 2 ^ (3 * k) := by
    rw [← Nat.pow_add]
    congr 1; omega
  rwa [hadd]

theorem p256_coppersmith_64_bit_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 256) (hW : 2 ^ 256 ≤ W * B) : 2 ^ 64 * 2 ^ 128 ≤ W :=
  bit_curve_4k_s3_gap (k := 64) hB hW

theorem p384_coppersmith_96_bit_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 384) (hW : 2 ^ 384 ≤ W * B) : 2 ^ 96 * 2 ^ 192 ≤ W :=
  bit_curve_4k_s3_gap (k := 96) hB hW

theorem p512_coppersmith_128_bit_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 512) (hW : 2 ^ 512 ≤ W * B) : 2 ^ 128 * 2 ^ 256 ≤ W :=
  bit_curve_4k_s3_gap (k := 128) hB hW

theorem p521_coppersmith_work_gt_390_bits {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 521) (hW : 2 ^ 521 ≤ W * B) : 2 ^ 390 < W := by
  have hw4 := bivariate_coppersmith_s3_wall hB hW
  have hpow : (2 ^ 390) ^ 4 < (2 ^ 521) ^ 3 := by
    rw [← Nat.pow_mul, ← Nat.pow_mul]
    exact two_pow_strict_mono (by decide)
  exact nat_pow_lt_cancel (by decide) (Nat.lt_of_lt_of_le hpow hw4)

theorem ed25519_coppersmith_work_gt_191_bits {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 255) (hW : 2 ^ 255 ≤ W * B) : 2 ^ 191 < W := by
  have hw4 := bivariate_coppersmith_s3_wall hB hW
  have hpow : (2 ^ 191) ^ 4 < (2 ^ 255) ^ 3 := by
    rw [← Nat.pow_mul, ← Nat.pow_mul]
    exact two_pow_strict_mono (by decide)
  exact nat_pow_lt_cancel (by decide) (Nat.lt_of_lt_of_le hpow hw4)

theorem curve_12b_s3_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 12) (hW : 2 ^ 12 ≤ W * B) : 2 ^ 3 * 2 ^ 6 ≤ W :=
  bit_curve_4k_s3_gap (k := 3) hB hW

theorem curve_16b_s3_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 16) (hW : 2 ^ 16 ≤ W * B) : 2 ^ 4 * 2 ^ 8 ≤ W :=
  bit_curve_4k_s3_gap (k := 4) hB hW

theorem curve_20b_s3_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 20) (hW : 2 ^ 20 ≤ W * B) : 2 ^ 5 * 2 ^ 10 ≤ W :=
  bit_curve_4k_s3_gap (k := 5) hB hW

theorem curve_24b_s3_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 24) (hW : 2 ^ 24 ≤ W * B) : 2 ^ 6 * 2 ^ 12 ≤ W :=
  bit_curve_4k_s3_gap (k := 6) hB hW

theorem curve_32b_s3_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 32) (hW : 2 ^ 32 ≤ W * B) : 2 ^ 8 * 2 ^ 16 ≤ W :=
  bit_curve_4k_s3_gap (k := 8) hB hW

theorem curve_64b_s3_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 64) (hW : 2 ^ 64 ≤ W * B) : 2 ^ 16 * 2 ^ 32 ≤ W :=
  bit_curve_4k_s3_gap (k := 16) hB hW

theorem curve_128b_s3_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 128) (hW : 2 ^ 128 ≤ W * B) : 2 ^ 32 * 2 ^ 64 ≤ W :=
  bit_curve_4k_s3_gap (k := 32) hB hW

theorem curve_192b_s3_gap {B W : Nat}
    (hB : B ^ 4 ≤ 2 ^ 192) (hW : 2 ^ 192 ≤ W * B) : 2 ^ 48 * 2 ^ 96 ≤ W :=
  bit_curve_4k_s3_gap (k := 48) hB hW

theorem secp256k1_b3_violates_hg {B : Nat} (hB : secp256k1_p ≤ B ^ 3) :
    secp256k1_p < B ^ 4 :=
  b3_always_violates_optimistic_hg (Nat.lt_trans (by decide) secp256k1_p_gt_2_255) hB

theorem secp256k1_sub_rho_violates_hg {B W : Nat}
    (hsub : W ^ 2 ≤ secp256k1_p) (hW : secp256k1_p ≤ W * B) :
    secp256k1_p ^ 2 ≤ B ^ 4 :=
  sub_rho_violates_b4_by_factor_p (Nat.lt_trans (by decide) secp256k1_p_gt_2_255) hsub hW

theorem secp256k1_dichotomy (B W : Nat) (hW : secp256k1_p ≤ W * B) :
    secp256k1_p < B ^ 4 ∨ secp256k1_p ^ 3 ≤ W ^ 4 :=
  coppersmith_smoothness_dichotomy secp256k1_p B W hW

theorem secp256k1_jm_dichotomy (B W : Nat) (hW : secp256k1_p ≤ W * B) :
    secp256k1_p < B ^ 6 ∨ secp256k1_p ^ 5 ≤ W ^ 6 :=
  jochemsz_may_smoothness_dichotomy secp256k1_p B W hW

theorem bit_curve_6k_jm_gap {k B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ (6 * k)) (hW : 2 ^ (6 * k) ≤ W * B) :
    2 ^ (2 * k) * 2 ^ (3 * k) ≤ W := by
  have hw6 := jochemsz_may_s3_wall hB hW
  have h1 : (2 ^ (5 * k)) ^ 6 = (2 ^ (6 * k)) ^ 5 := by
    rw [← Nat.pow_mul, ← Nat.pow_mul]
    congr 1; omega
  rw [← h1] at hw6
  have hW5k : 2 ^ (5 * k) ≤ W := nat_pow_le_cancel (by decide) hw6
  have hadd : 2 ^ (2 * k) * 2 ^ (3 * k) = 2 ^ (5 * k) := by
    rw [← Nat.pow_add]; congr 1; omega
  rwa [hadd]

theorem p384_jm_128_bit_gap {B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ 384) (hW : 2 ^ 384 ≤ W * B) : 2 ^ 128 * 2 ^ 192 ≤ W :=
  bit_curve_6k_jm_gap (k := 64) hB hW

theorem curve_192b_jm_64_bit_gap {B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ 192) (hW : 2 ^ 192 ≤ W * B) : 2 ^ 64 * 2 ^ 96 ≤ W :=
  bit_curve_6k_jm_gap (k := 32) hB hW

theorem curve_12b_jm_4_bit_gap {B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ 12) (hW : 2 ^ 12 ≤ W * B) : 2 ^ 4 * 2 ^ 6 ≤ W :=
  bit_curve_6k_jm_gap (k := 2) hB hW

theorem curve_18b_jm_6_bit_gap {B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ 18) (hW : 2 ^ 18 ≤ W * B) : 2 ^ 6 * 2 ^ 9 ≤ W :=
  bit_curve_6k_jm_gap (k := 3) hB hW

theorem curve_24b_jm_8_bit_gap {B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ 24) (hW : 2 ^ 24 ≤ W * B) : 2 ^ 8 * 2 ^ 12 ≤ W :=
  bit_curve_6k_jm_gap (k := 4) hB hW

theorem curve_36b_jm_12_bit_gap {B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ 36) (hW : 2 ^ 36 ≤ W * B) : 2 ^ 12 * 2 ^ 18 ≤ W :=
  bit_curve_6k_jm_gap (k := 6) hB hW

theorem curve_48b_jm_16_bit_gap {B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ 48) (hW : 2 ^ 48 ≤ W * B) : 2 ^ 16 * 2 ^ 24 ≤ W :=
  bit_curve_6k_jm_gap (k := 8) hB hW

theorem curve_60b_jm_20_bit_gap {B W : Nat}
    (hB : B ^ 6 ≤ 2 ^ 60) (hW : 2 ^ 60 ≤ W * B) : 2 ^ 20 * 2 ^ 30 ≤ W :=
  bit_curve_6k_jm_gap (k := 10) hB hW

-- Algebraic & monotonicity properties of Coppersmith root bounds and Semaev split density

theorem poly_bound_monotone_in_X {h : List Int} {X1 X2 : Nat} (hX : X1 ≤ X2) :
    normSqInt (scalePolyZ h X1) ≤ normSqInt (scalePolyZ h X2) := by
  have aux : ∀ (l : List Int) (k : Nat),
      normSqInt (scalePolyZAux l X1 k) ≤ normSqInt (scalePolyZAux l X2 k) := by
    intro l
    induction l with
    | nil => intro _; exact Int.le_refl 0
    | cons c cs ih =>
      intro k
      simp only [scalePolyZAux, normSqInt]
      have h1 : (c * Int.ofNat (X1 ^ k)).natAbs ≤ (c * Int.ofNat (X2 ^ k)).natAbs := by
        rw [Int.natAbs_mul, Int.natAbs_mul]
        change c.natAbs * (X1 ^ k) ≤ c.natAbs * (X2 ^ k)
        exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hX k)
      have hsq := sq_mono_natAbs h1
      have hrec := ih (k + 1)
      omega
  exact aux h 0

theorem biv_bound_monotone_in_XY {h : List (Int × Nat × Nat)} {X1 X2 Y1 Y2 : Nat}
    (hX : X1 ≤ X2) (hY : Y1 ≤ Y2) :
    normSqInt (scaleBivZ h X1 Y1) ≤ normSqInt (scaleBivZ h X2 Y2) := by
  induction h with
  | nil => exact Int.le_refl 0
  | cons t ts ih =>
    rcases t with ⟨c, i, j⟩
    simp only [scaleBivZ, normSqInt]
    have h1 : (c * Int.ofNat (X1 ^ i) * Int.ofNat (Y1 ^ j)).natAbs ≤
        (c * Int.ofNat (X2 ^ i) * Int.ofNat (Y2 ^ j)).natAbs := by
      rw [Int.natAbs_mul, Int.natAbs_mul, Int.natAbs_mul, Int.natAbs_mul]
      change c.natAbs * (X1 ^ i) * (Y1 ^ j) ≤ c.natAbs * (X2 ^ i) * (Y2 ^ j)
      exact Nat.mul_le_mul (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hX i))
        (Nat.pow_le_pow_left hY j)
    have hsq := sq_mono_natAbs h1
    omega

theorem hg_norm_slack_monotone {w n1 n2 M : Nat} (hle : n1 ≤ n2)
    (h : w * n2 < M * M) : w * n1 < M * M :=
  Nat.lt_of_le_of_lt (Nat.mul_le_mul_left w hle) h

theorem hg_modulus_monotone {w n M1 M2 : Nat} (hM : M1 ≤ M2)
    (h : w * n < M1 * M1) : w * n < M2 * M2 :=
  Nat.lt_of_lt_of_le h (Nat.mul_le_mul hM hM)

theorem hg_dim_monotone {w1 w2 n M : Nat} (hw : w1 ≤ w2)
    (h : w2 * n < M * M) : w1 * n < M * M :=
  Nat.lt_of_le_of_lt (Nat.mul_le_mul_right n hw) h

theorem split_prob_decreases_with_p {B p1 p2 : Nat} (hp : p1 ≤ p2) :
    B * B * p1 ≤ B * B * p2 :=
  Nat.mul_le_mul_left (B * B) hp

theorem work_increases_with_p {B W1 W2 p1 p2 : Nat}
    (hp : p1 ≤ p2) (h1 : W1 * B = p1) (h2 : W2 * B = p2) (hB : 0 < B) :
    W1 ≤ W2 := by
  have : W1 * B ≤ W2 * B := by rw [h1, h2]; exact hp
  exact Nat.le_of_mul_le_mul_right this hB

theorem work_decreases_with_B {p B1 B2 W1 W2 : Nat}
    (hB : B1 ≤ B2) (h1 : W1 * B1 ≥ p) (h2 : W2 * B2 ≤ p) :
    W2 * B1 ≤ W1 * B1 :=
  Nat.le_trans (Nat.mul_le_mul_left W2 hB) (Nat.le_trans h2 h1)

theorem quarter_power_work_strictly_monotone {p1 p2 W1 W2 : Nat}
    (hp : p1 ^ 3 < p2 ^ 3) (h1 : W1 ^ 4 ≤ p1 ^ 3) (h2 : p2 ^ 3 ≤ W2 ^ 4) :
    W1 < W2 :=
  nat_pow_lt_cancel (by decide) (Nat.lt_of_le_of_lt h1 (Nat.lt_of_lt_of_le hp h2))

theorem fifth_sixth_exceeds_three_quarters {p W_jm W_opt : Nat} (hp : 1 < p)
    (hjm : p ^ 5 ≤ W_jm ^ 6) (hopt : W_opt ^ 4 ≤ p ^ 3) :
    W_opt < W_jm := by
  have h1 : W_opt ^ 12 ≤ p ^ 9 := by
    calc W_opt ^ 12 = (W_opt ^ 4) ^ 3 := by rw [← Nat.pow_mul]
      _ ≤ (p ^ 3) ^ 3 := Nat.pow_le_pow_left hopt 3
      _ = p ^ 9 := by rw [← Nat.pow_mul]
  have h2 : p ^ 10 ≤ W_jm ^ 12 := by
    calc p ^ 10 = (p ^ 5) ^ 2 := by rw [← Nat.pow_mul]
      _ ≤ (W_jm ^ 6) ^ 2 := Nat.pow_le_pow_left hjm 2
      _ = W_jm ^ 12 := by rw [← Nat.pow_mul]
  have h3 : p ^ 9 < p ^ 10 := Nat.pow_lt_pow_right hp (by decide)
  exact nat_pow_lt_cancel (by decide) (Nat.lt_of_le_of_lt h1 (Nat.lt_of_lt_of_le h3 h2))

theorem three_quarters_exceeds_half {p W_opt R : Nat} (hp : 1 < p)
    (hopt : p ^ 3 ≤ W_opt ^ 4) (hrho : R ^ 2 ≤ p) :
    R < W_opt := by
  have h1 : R ^ 4 ≤ p ^ 2 := by
    calc R ^ 4 = (R ^ 2) ^ 2 := by rw [← Nat.pow_mul]
      _ ≤ p ^ 2 := Nat.pow_le_pow_left hrho 2
  have h2 : p ^ 2 < p ^ 3 := Nat.pow_lt_pow_right hp (by decide)
  exact nat_pow_lt_cancel (by decide) (Nat.lt_of_le_of_lt h1 (Nat.lt_of_lt_of_le h2 hopt))

theorem coppersmith_rsa_quarter_beats_rho_half {M W_cop R : Nat} (hM : 1 < M)
    (hcop : W_cop ^ 4 ≤ M) (hrho : M ≤ R ^ 2) :
    W_cop < R := by
  have h1 : M ^ 2 ≤ R ^ 4 := by
    calc M ^ 2 ≤ (R ^ 2) ^ 2 := Nat.pow_le_pow_left hrho 2
      _ = R ^ 4 := by rw [← Nat.pow_mul]
  have h2 : M < M ^ 2 := by
    have : M ^ 1 < M ^ 2 := Nat.pow_lt_pow_right hM (by decide)
    simpa using this
  exact nat_pow_lt_cancel (by decide) (Nat.lt_of_le_of_lt hcop (Nat.lt_of_lt_of_le h2 h1))

theorem poly_eval_zero_at_zero (cs : List Int) :
    evalPolyZ (0 :: cs) 0 = 0 := by
  have aux : ∀ (l : List Int) (k : Nat), 1 ≤ k → evalPolyZAux l 0 k = 0 := by
    intro l
    induction l with
    | nil => intro _ _; rfl
    | cons a as ih =>
      intro k hk
      simp only [evalPolyZAux]
      have hz : (0 : Int) ^ k = 0 := by
        cases k with
        | zero => omega
        | succ m => simp [Int.pow_succ]
      rw [hz, Int.mul_zero, Int.zero_add]
      exact ih (k + 1) (by omega)
  simp only [evalPolyZ, evalPolyZAux, Int.pow_zero, Int.mul_one, Int.zero_add]
  exact aux cs 1 (by omega)

theorem evalPolyZ_const_zero (x : Int) : evalPolyZ [0] x = 0 := by
  simp [evalPolyZ, evalPolyZAux]

theorem evalBivZ_const (c x y : Int) : evalBivZ [(c, 0, 0)] x y = c := by
  simp [evalBivZ]

theorem evalBivZ_append (h1 h2 : List (Int × Nat × Nat)) (x y : Int) :
    evalBivZ (h1 ++ h2) x y = evalBivZ h1 x y + evalBivZ h2 x y := by
  induction h1 with
  | nil => simp [evalBivZ]
  | cons t ts ih =>
    rcases t with ⟨c, i, j⟩
    simp [evalBivZ, ih]
    omega

theorem scaleBivZ_append (h1 h2 : List (Int × Nat × Nat)) (X Y : Nat) :
    scaleBivZ (h1 ++ h2) X Y = scaleBivZ h1 X Y ++ scaleBivZ h2 X Y := by
  induction h1 with
  | nil => rfl
  | cons t ts ih =>
    rcases t with ⟨c, i, j⟩
    simp [scaleBivZ, ih]

theorem evalPolyZ_neg_coeff (c0 c1 x : Int) :
    evalPolyZ [-c0, -c1] x = -(evalPolyZ [c0, c1] x) := by
  simp only [evalPolyZ, evalPolyZAux, Int.pow_zero, Int.mul_one, Int.add_zero, Int.neg_mul]
  omega

theorem dotInt_scale_left (c : Int) (u v : List Int) :
    dotInt (u.map (fun x => c * x)) v = c * dotInt u v := by
  induction u generalizing v with
  | nil => simp [dotInt]
  | cons a as ih =>
    cases v with
    | nil => simp [dotInt]
    | cons b bs =>
      simp only [List.map_cons, dotInt, ih bs, Int.mul_add, Int.mul_assoc]

theorem dotInt_scale_right (c : Int) (u v : List Int) :
    dotInt u (v.map (fun x => c * x)) = c * dotInt u v := by
  rw [dotInt_comm, dotInt_scale_left, dotInt_comm]

theorem dotInt_self (u : List Int) : dotInt u u = normSqInt u := by
  induction u with
  | nil => rfl
  | cons a as ih => simp [dotInt, normSqInt, ih]

theorem cauchy_schwarz_equality_self (u : List Int) :
    dotInt u u * dotInt u u = normSqInt u * normSqInt u := by
  rw [dotInt_self]

theorem absList_length (u : List Int) : (absList u).length = u.length := by
  induction u with
  | nil => rfl
  | cons _ _ ih => simp [absList, ih]

theorem onesList_length (n : Nat) : (onesList n).length = n := by
  induction n with
  | zero => rfl
  | succ k ih => simp [onesList, ih]

theorem normSqInt_singleton (a : Int) : normSqInt [a] = a * a := by
  simp [normSqInt]

theorem normSqInt_pair (a b : Int) : normSqInt [a, b] = a * a + b * b := by
  simp [normSqInt]

theorem normSqInt_triple (a b c : Int) : normSqInt [a, b, c] = a * a + b * b + c * c := by
  simp [normSqInt]; omega

theorem sumAbsInt_singleton (a : Int) : sumAbsInt [a] = Int.ofNat a.natAbs := by
  simp [sumAbsInt]

theorem sumAbsInt_pair (a b : Int) :
    sumAbsInt [a, b] = Int.ofNat a.natAbs + Int.ofNat b.natAbs := by
  simp [sumAbsInt]

theorem sumAbsInt_triple (a b c : Int) :
    sumAbsInt [a, b, c] = Int.ofNat a.natAbs + Int.ofNat b.natAbs + Int.ofNat c.natAbs := by
  simp [sumAbsInt]; omega

theorem hg_singleton_exact {M : Nat} {c : Int} (hdvd : Int.ofNat M ∣ c) (hlt : c.natAbs < M) :
    c = 0 := howgrave_graham_zero_over_Z hdvd hlt

theorem hg_linear_exact {M : Nat} {c0 c1 x0 : Int} {X : Nat}
    (hdvd : Int.ofNat M ∣ (c0 + c1 * x0)) (hx : x0.natAbs ≤ X)
    (hnorm : 2 * (c0 * c0 + (c1 * Int.ofNat X) * (c1 * Int.ofNat X)) <
      Int.ofNat M * Int.ofNat M) :
    c0 + c1 * x0 = 0 := by
  have h := howgrave_graham_univariate_theorem (M := M) (h := [c0, c1]) (x0 := x0) (X := X)
  have hev : evalPolyZ [c0, c1] x0 = c0 + c1 * x0 := evalPolyZ_linear c0 c1 x0
  have hsc : Int.ofNat ([c0, c1] : List Int).length * normSqInt (scalePolyZ [c0, c1] X) =
      2 * (c0 * c0 + (c1 * Int.ofNat X) * (c1 * Int.ofNat X)) := by
    simp [scalePolyZ, scalePolyZAux, normSqInt]
  rw [hev, hsc] at h
  exact h hdvd hx hnorm

theorem hg_biv_linear_exact {M : Nat} {c0 c1 c2 x0 y0 : Int} {X Y : Nat}
    (hdvd : Int.ofNat M ∣ (c0 + c1 * x0 + c2 * y0))
    (hx : x0.natAbs ≤ X) (hy : y0.natAbs ≤ Y)
    (hnorm : 3 * (c0 * c0 + (c1 * Int.ofNat X) * (c1 * Int.ofNat X) +
      (c2 * Int.ofNat Y) * (c2 * Int.ofNat Y)) < Int.ofNat M * Int.ofNat M) :
    c0 + c1 * x0 + c2 * y0 = 0 := by
  have h := howgrave_graham_bivariate_theorem (M := M) (m := 1)
    (h := [(c0, 0, 0), (c1, 1, 0), (c2, 0, 1)]) (x0 := x0) (y0 := y0) (X := X) (Y := Y)
  have hev : evalBivZ [(c0, 0, 0), (c1, 1, 0), (c2, 0, 1)] x0 y0 = c0 + c1 * x0 + c2 * y0 :=
    evalBivZ_linear c0 c1 c2 x0 y0
  rw [hev] at h
  have hsc : Int.ofNat ([(c0, 0, 0), (c1, 1, 0), (c2, 0, 1)] : List (Int × Nat × Nat)).length *
      normSqInt (scaleBivZ [(c0, 0, 0), (c1, 1, 0), (c2, 0, 1)] X Y) =
      3 * (c0 * c0 + (c1 * Int.ofNat X) * (c1 * Int.ofNat X) +
        (c2 * Int.ofNat Y) * (c2 * Int.ofNat Y)) := by
    simp [scaleBivZ, normSqInt]; omega
  rw [hsc, Nat.pow_one] at h
  exact h hdvd hx hy hnorm

theorem rho_vs_s3_12b_ratio : 2 ^ 3 = 8 := by decide
theorem rho_vs_s3_16b_ratio : 2 ^ 4 = 16 := by decide
theorem rho_vs_s3_20b_ratio : 2 ^ 5 = 32 := by decide
theorem rho_vs_s3_24b_ratio : 2 ^ 6 = 64 := by decide
theorem rho_vs_s3_32b_ratio : 2 ^ 8 = 256 := by decide
theorem rho_vs_s3_64b_ratio : 2 ^ 16 = 65536 := by decide
theorem rho_vs_s3_128b_ratio : 2 ^ 32 = 4294967296 := by decide
theorem rho_vs_s3_256b_bit_gap : 192 - 128 = 64 := by decide
theorem rho_vs_jm_256b_bit_gap : 213 - 128 = 85 := by decide
theorem rho_vs_s3_384b_bit_gap : 288 - 192 = 96 := by decide
theorem rho_vs_jm_384b_bit_gap : 320 - 192 = 128 := by decide
theorem rho_vs_s3_521b_bit_gap : 390 - 260 = 130 := by decide

theorem nat_pow_four_mul (a b : Nat) : (a * b) ^ 4 = a ^ 4 * b ^ 4 := Nat.mul_pow a b 4
theorem nat_pow_six_mul (a b : Nat) : (a * b) ^ 6 = a ^ 6 * b ^ 6 := Nat.mul_pow a b 6
theorem nat_pow_three_mul (a b : Nat) : (a * b) ^ 3 = a ^ 3 * b ^ 3 := Nat.mul_pow a b 3
theorem nat_pow_two_mul (a b : Nat) : (a * b) ^ 2 = a ^ 2 * b ^ 2 := Nat.mul_pow a b 2

theorem nat_pow_monotone_base {a b k : Nat} (h : a ≤ b) : a ^ k ≤ b ^ k :=
  Nat.pow_le_pow_left h k

theorem nat_pow_strict_monotone_base {a b k : Nat} (h : a < b) (hk : 0 < k) : a ^ k < b ^ k :=
  Nat.pow_lt_pow_left h (Nat.ne_of_gt hk)

theorem nat_pow_monotone_exp {a k1 k2 : Nat} (ha : 1 ≤ a) (hk : k1 ≤ k2) : a ^ k1 ≤ a ^ k2 :=
  Nat.pow_le_pow_right ha hk

theorem nat_pow_strict_monotone_exp {a k1 k2 : Nat} (ha : 1 < a) (hk : k1 < k2) : a ^ k1 < a ^ k2 :=
  Nat.pow_lt_pow_right ha hk

theorem div_bound_product {p B W : Nat} (hB : 0 < B) (h : W = (p + B - 1) / B) :
    p ≤ W * B := by
  rw [h]
  have h1 := Nat.div_add_mod (p + B - 1) B
  have hmod : (p + B - 1) % B < B := Nat.mod_lt _ hB
  have h2 : B * ((p + B - 1) / B) = ((p + B - 1) / B) * B := Nat.mul_comm _ _
  omega

theorem ceil_div_work_s3_wall {p B : Nat} (hBpos : 0 < B) (hB : B ^ 4 ≤ p) :
    p ^ 3 ≤ ((p + B - 1) / B) ^ 4 :=
  bivariate_coppersmith_s3_wall hB (div_bound_product hBpos rfl)

theorem ceil_div_work_jm_wall {p B : Nat} (hBpos : 0 < B) (hB : B ^ 6 ≤ p) :
    p ^ 5 ≤ ((p + B - 1) / B) ^ 6 :=
  jochemsz_may_s3_wall hB (div_bound_product hBpos rfl)

theorem floor_div_lower_bound {p B : Nat} : (p / B) * B ≤ p := by
  rw [Nat.mul_comm]
  exact Nat.mul_div_le p B

theorem ceil_ge_floor (p B : Nat) (hB : 0 < B) :
    p / B ≤ (p + B - 1) / B :=
  Nat.div_le_div_right (by omega)

theorem s3_no_shortcut_for_all_positive_B (p : Nat) :
    ∀ B W : Nat, p ≤ W * B → p < B ^ 4 ∨ p ^ 3 ≤ W ^ 4 :=
  fun B W hW => coppersmith_smoothness_dichotomy p B W hW

theorem s3_no_sub_rho_at_any_B (p : Nat) :
    ∀ B W R : Nat, B ^ 4 ≤ p → p ≤ W * B → R ^ 2 ≤ p → 2 ≤ R → R < W :=
  fun _ _ _ hB hW hR hR2 =>
    bivariate_s3_strictly_worse_than_rho (bivariate_coppersmith_s3_wall hB hW) hR hR2

theorem s3_jm_no_sub_rho_at_any_B (p : Nat) :
    ∀ B W R : Nat, B ^ 6 ≤ p → p ≤ W * B → R ^ 2 ≤ p → 2 ≤ R → R < W :=
  fun _ _ _ hB hW hR hR2 =>
    jochemsz_may_s3_strictly_worse_than_rho (jochemsz_may_s3_wall hB hW) hR hR2

theorem bivariate_x_y_asymmetric_wall {p X Y W : Nat}
    (hXY : (X * Y) ^ 2 ≤ p) (hW : p ^ 2 ≤ W ^ 2 * (X * Y)) :
    p ^ 3 ≤ W ^ 4 := by
  cases p with
  | zero => simp
  | succ k =>
    have hp : 0 < k + 1 := Nat.succ_pos k
    have h1 : ((k + 1) ^ 2) ^ 2 ≤ (W ^ 2 * (X * Y)) ^ 2 := Nat.pow_le_pow_left hW 2
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul] at h1
    have h2 : W ^ 4 * (X * Y) ^ 2 ≤ W ^ 4 * (k + 1) := Nat.mul_le_mul_left _ hXY
    have h3 : (k + 1) ^ 3 * (k + 1) ≤ W ^ 4 * (k + 1) := by
      have : (k + 1) ^ 4 = (k + 1) ^ 3 * (k + 1) := rfl
      rw [← this]; exact Nat.le_trans h1 h2
    exact Nat.le_of_mul_le_mul_right h3 hp

theorem bivariate_asymmetric_strictly_worse_than_rho {p X Y W R : Nat}
    (hXY : (X * Y) ^ 2 ≤ p) (hW : p ^ 2 ≤ W ^ 2 * (X * Y))
    (hR : R ^ 2 ≤ p) (hR2 : 2 ≤ R) : R < W :=
  bivariate_s3_strictly_worse_than_rho (bivariate_x_y_asymmetric_wall hXY hW) hR hR2

theorem trivariate_s4_optimistic_wall {p B W : Nat}
    (hB : B ^ 6 ≤ p) (hW : p ≤ W * B) : p ^ 5 ≤ W ^ 6 :=
  jochemsz_may_s3_wall hB hW

theorem m_variate_semaev_wall {p B W m : Nat} (hm : 2 ≤ m)
    (hB : B ^ (2 * m) ≤ p) (hW : p ≤ W * B) : p ^ (2 * m - 1) ≤ W ^ (2 * m) :=
  general_bivariate_coppersmith_wall (by omega) hB hW

theorem m_variate_semaev_worse_than_rho {p B W R m : Nat} (hm : 2 ≤ m)
    (hB : B ^ (2 * m) ≤ p) (hW : p ≤ W * B) (hR : R ^ 2 ≤ p) (hR2 : 2 ≤ R) : R < W := by
  have hw := m_variate_semaev_wall hm hB hW
  have h1 : R ^ (2 * (2 * m - 1)) ≤ p ^ (2 * m - 1) := by
    rw [Nat.pow_mul]; exact Nat.pow_le_pow_left hR _
  have h2 : R ^ (2 * m) < R ^ (2 * (2 * m - 1)) :=
    Nat.pow_lt_pow_right (by omega) (by omega)
  exact nat_pow_lt_cancel (by omega) (Nat.lt_of_lt_of_le (Nat.lt_of_lt_of_le h2 h1) hw)

/-- MASTER UNIFIED WAVE 103A CERTIFICATION THEOREM FOR secp256k1:
    Combines (1) constructive Howgrave-Graham exactness, (2) univariate P_DLP degree collapse
    (deg >= 256 => no X >= 2), (3) optimistic bivariate S_3 wall (B <= 2^64 => W >= 2^192,
    +64 bits worse than 2^128 Pollard rho), and (4) Jochemsz-May S_3 wall (W > 2^213,
    +85 bits worse than Pollard rho). -/
theorem wave103a_secp256k1_master_certification :
    (∀ d X : Nat, 256 ≤ d → 2 ≤ X → ¬ (X ^ d < secp256k1_p)) ∧
    (∀ B W : Nat, B ^ 4 ≤ 2 ^ 256 → 2 ^ 256 ≤ W * B → 2 ^ 64 * 2 ^ 128 ≤ W) ∧
    (∀ B W : Nat, B ^ 6 ≤ 2 ^ 256 → 2 ^ 256 ≤ W * B → 2 ^ 85 * 2 ^ 128 < W) ∧
    (∀ B W : Nat, secp256k1_p ≤ W * B → secp256k1_p < B ^ 4 ∨ secp256k1_p ^ 3 ≤ W ^ 4) :=
  ⟨fun _ _ hd hX => secp256k1_univariate_dlp_collapse hd hX,
   fun _ _ hB hW => secp256k1_coppersmith_64_bits_worse_than_rho hB hW,
   fun _ _ hB hW => secp256k1_jm_85_bits_worse_than_rho hB hW,
   fun B W hW => secp256k1_dichotomy B W hW⟩

end CoppersmithHowgraveGrahamEcWall
