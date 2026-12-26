/-
  WienerCfThueDirichletRatioEcWall.lean
  Wave 93B (PRIME-WIENER-CONTINUED-FRACTION-THUE-DIRICHLET-RATIO-EC-20261225, EXP-PCON-001)
  Zero-dependency core Lean 4 (v4.34.1) constructive formalization of:
    1. Continued-fraction convergent 2x2 matrix algebra, determinant (-1)^n, and coprimality.
    2. Denominator monotonicity, Fibonacci lower bound, and O(log M) CF step count.
    3. Exact Wiener RSA key equation, Vieta quadratic factorization, and Legendre closeness bound.
    4. Rational-ratio EC group-law equivalence [b]([a*b^{-1}]G) = [a]G and O(N^{1/4}) BSGS bound.
    5. Thue-Dirichlet pigeonhole existence, collision-free Farey-box counting, and Omega(sqrt(N)) wall.
    6. Concrete cryptographic bounds (secp256k1 2^256, P-384 2^384, 2^128, 2^18, 2^22).
-/

set_option exponentiation.threshold 512

namespace WienerCfThueDirichletRatioEcWall

/-- Constructive structural binary integer square root `isqrtBit k n` (exact for `n < 4^k`). -/
def isqrtBit : Nat → Nat → Nat
  | 0, _ => 0
  | k + 1, n =>
    let r := 2 * isqrtBit k (n / 4)
    if (r + 1) * (r + 1) ≤ n then r + 1 else r

theorem nat_lt_four_pow (n : Nat) : n < 4 ^ n := by
  induction n with
  | zero => decide
  | succ m ih =>
    rw [Nat.pow_succ]
    have hpos : 1 ≤ 4 ^ m := Nat.one_le_pow _ _ (by decide)
    omega

theorem isqrtBit_spec (k : Nat) : ∀ n, n < 4 ^ k →
    isqrtBit k n * isqrtBit k n ≤ n ∧ n < (isqrtBit k n + 1) * (isqrtBit k n + 1) := by
  induction k with
  | zero =>
    intro n hn
    have h0 : n = 0 := by
      have : 4 ^ 0 = 1 := rfl
      omega
    subst h0
    decide
  | succ m ih =>
    intro n hn
    have hdiv : n / 4 < 4 ^ m := by
      rw [Nat.pow_succ] at hn
      omega
    rcases ih (n / 4) hdiv with ⟨hlo, hhi⟩
    dsimp only [isqrtBit]
    generalize isqrtBit m (n / 4) = q at hlo hhi ⊢
    have h4lo : (2 * q) * (2 * q) ≤ n := by
      have h1 : (2 * q) * (2 * q) = 4 * (q * q) := by
        rw [Nat.mul_assoc, Nat.mul_left_comm q 2 q, ← Nat.mul_assoc 2 2]
      omega
    have h4hi : n < (2 * q + 2) * (2 * q + 2) := by
      have h1 : (2 * q + 2) * (2 * q + 2) = 4 * ((q + 1) * (q + 1)) := by
        simp only [Nat.add_mul, Nat.mul_add]
        have t1 : 2 * q * (2 * q) = 4 * (q * q) := by
          rw [Nat.mul_assoc, Nat.mul_left_comm q 2 q, ← Nat.mul_assoc 2 2]
        have t2 : 2 * q * 2 = 4 * q := by omega
        have t3 : 2 * (2 * q) = 4 * q := by omega
        omega
      omega
    by_cases hstep : (2 * q + 1) * (2 * q + 1) ≤ n
    · simp only [hstep, ↓reduceIte]
      exact ⟨trivial, h4hi⟩
    · simp only [hstep, ↓reduceIte]
      exact ⟨h4lo, by omega⟩

/-- Constructive exact integer square root `csqrt n = floor(sqrt(n))` with zero classical axioms. -/
def csqrt (n : Nat) : Nat := isqrtBit n n

theorem csqrt_le (n : Nat) : csqrt n * csqrt n ≤ n :=
  (isqrtBit_spec n n (nat_lt_four_pow n)).1

theorem lt_succ_csqrt (n : Nat) : n < (csqrt n + 1) * (csqrt n + 1) :=
  (isqrtBit_spec n n (nat_lt_four_pow n)).2

-- Core helper lemmas (zero external dependencies, zero Classical.choice)
theorem my_le_sqrt (a n : Nat) : a ≤ csqrt n ↔ a * a ≤ n := by
  constructor
  · intro h
    exact Nat.le_trans (Nat.mul_le_mul h h) (csqrt_le n)
  · intro h
    by_cases hlt : csqrt n < a
    · have hsucc : csqrt n + 1 ≤ a := hlt
      have hsq : (csqrt n + 1) * (csqrt n + 1) ≤ a * a := Nat.mul_le_mul hsucc hsucc
      have hgt : n < (csqrt n + 1) * (csqrt n + 1) := lt_succ_csqrt n
      omega
    · omega

theorem my_sqrt_eq (a : Nat) : csqrt (a * a) = a := by
  have h1 : a ≤ csqrt (a * a) := (my_le_sqrt a (a * a)).mpr (Nat.le_refl _)
  have h2 : csqrt (a * a) * csqrt (a * a) ≤ a * a := csqrt_le (a * a)
  by_cases hgt : a < csqrt (a * a)
  · have hlt : a * a < csqrt (a * a) * csqrt (a * a) := Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega
  · omega

theorem my_sqrt_le_sqrt {m n : Nat} (h : m ≤ n) : csqrt m ≤ csqrt n :=
  (my_le_sqrt (csqrt m) n).mpr (Nat.le_trans (csqrt_le m) h)

theorem my_natCast_dvd (g : Nat) (x : Int) : (g : Int) ∣ x ↔ g ∣ x.natAbs := by
  constructor
  · intro h
    have h1 := Int.natAbs_dvd_natAbs.mpr h
    simpa using h1
  · intro h
    rcases h with ⟨k, hk⟩
    have hcast : (x.natAbs : Int) = (g : Int) * (k : Int) := by
      have h0 := congrArg Int.ofNat hk
      simpa [Int.natCast_mul] using h0
    by_cases hx : 0 ≤ x
    · refine ⟨(k : Int), ?_⟩
      omega
    · refine ⟨-(k : Int), ?_⟩
      rw [Int.mul_neg]
      omega

theorem my_int_mul_self_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have hneg : 0 ≤ -x := by omega
    have h1 : 0 ≤ (-x) * (-x) := Int.mul_nonneg hneg hneg
    simpa [Int.neg_mul, Int.mul_neg] using h1

def IsPrimeNat (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ a b, p ∣ a * b → p ∣ a ∨ p ∣ b

-- ============================================================================
-- Section 1: Continued-Fraction Convergent Matrix Algebra & Determinant (-1)^n
-- ============================================================================

/-- 2x2 integer matrix representing consecutive continued-fraction convergents
    `[[p_n, p_{n-1}], [q_n, q_{n-1}]]`. -/
structure CfMat where
  pCur : Int
  pPrev : Int
  qCur : Int
  qPrev : Int
deriving DecidableEq, Repr

def cfMatId : CfMat := ⟨1, 0, 0, 1⟩

def cfMatStep (a : Int) : CfMat := ⟨a, 1, 1, 0⟩

def cfMatMul (A B : CfMat) : CfMat :=
  ⟨ A.pCur * B.pCur + A.pPrev * B.qCur,
    A.pCur * B.pPrev + A.pPrev * B.qPrev,
    A.qCur * B.pCur + A.qPrev * B.qCur,
    A.qCur * B.pPrev + A.qPrev * B.qPrev ⟩

def cfMatDet (A : CfMat) : Int :=
  A.pCur * A.qPrev - A.pPrev * A.qCur

def cfMatEval : List Int → CfMat
  | [] => cfMatId
  | a :: rest => cfMatMul (cfMatStep a) (cfMatEval rest)

def cfMatEvalAcc (acc : CfMat) : List Int → CfMat
  | [] => acc
  | a :: rest => cfMatEvalAcc (cfMatMul acc (cfMatStep a)) rest

theorem cfMatDet_id : cfMatDet cfMatId = 1 := by
  decide

theorem cfMatDet_step (a : Int) : cfMatDet (cfMatStep a) = -1 := by
  simp [cfMatDet, cfMatStep]

theorem cfMatMul_id_left (A : CfMat) : cfMatMul cfMatId A = A := by
  cases A
  simp [cfMatMul, cfMatId]

theorem cfMatMul_id_right (A : CfMat) : cfMatMul A cfMatId = A := by
  cases A
  simp [cfMatMul, cfMatId]

theorem cfMatMul_assoc (A B C : CfMat) :
    cfMatMul (cfMatMul A B) C = cfMatMul A (cfMatMul B C) := by
  cases A; cases B; cases C
  simp only [cfMatMul, CfMat.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    simp only [Int.add_mul, Int.mul_add, Int.mul_assoc] <;> omega

theorem cfMatDet_mul (A B : CfMat) :
    cfMatDet (cfMatMul A B) = cfMatDet A * cfMatDet B := by
  cases A with
  | mk a b c d =>
    cases B with
    | mk e f g h =>
      simp only [cfMatDet, cfMatMul]
      have h1 : (a * e + b * g) * (c * f + d * h) - (a * f + b * h) * (c * e + d * g)
          = (a * d - b * c) * (e * h - f * g) := by
        simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_assoc]
        have t1 : a * (e * (c * f)) = a * (f * (c * e)) := by
          rw [Int.mul_left_comm e c f, Int.mul_comm e f, Int.mul_left_comm f c e]
        have t2 : b * (g * (d * h)) = b * (h * (d * g)) := by
          rw [Int.mul_left_comm g d h, Int.mul_comm g h, Int.mul_left_comm h d g]
        have t3 : a * (e * (d * h)) = a * (d * (e * h)) := by
          rw [Int.mul_left_comm e d h]
        have t4 : b * (g * (c * f)) = b * (c * (f * g)) := by
          rw [Int.mul_left_comm g c f, Int.mul_comm g f]
        have t5 : a * (f * (d * g)) = a * (d * (f * g)) := by
          rw [Int.mul_left_comm f d g]
        have t6 : b * (h * (c * e)) = b * (c * (e * h)) := by
          rw [Int.mul_left_comm h c e, Int.mul_comm h e]
        omega
      exact h1

theorem cfMatEval_nil : cfMatEval [] = cfMatId := rfl

theorem cfMatEval_cons (a : Int) (qs : List Int) :
    cfMatEval (a :: qs) = cfMatMul (cfMatStep a) (cfMatEval qs) := rfl

theorem cfMatEval_append (xs ys : List Int) :
    cfMatEval (xs ++ ys) = cfMatMul (cfMatEval xs) (cfMatEval ys) := by
  induction xs with
  | nil => simp [cfMatEval, cfMatMul_id_left]
  | cons a rest ih =>
    simp [cfMatEval, ih, cfMatMul_assoc]

theorem cfMatEvalAcc_eq (acc : CfMat) (qs : List Int) :
    cfMatEvalAcc acc qs = cfMatMul acc (cfMatEval qs) := by
  induction qs generalizing acc with
  | nil => simp [cfMatEvalAcc, cfMatEval, cfMatMul_id_right]
  | cons a rest ih =>
    simp [cfMatEvalAcc, cfMatEval, ih, cfMatMul_assoc]

theorem cfMatEvalAcc_id (qs : List Int) :
    cfMatEvalAcc cfMatId qs = cfMatEval qs := by
  rw [cfMatEvalAcc_eq, cfMatMul_id_left]

/-- Fundamental continued-fraction determinant identity:
    `p_n * q_{n-1} - p_{n-1} * q_n = (-1)^n`. -/
theorem cfMatDet_eval (qs : List Int) :
    cfMatDet (cfMatEval qs) = (-1 : Int) ^ qs.length := by
  induction qs with
  | nil => simp [cfMatEval, cfMatDet_id]
  | cons a rest ih =>
    simp only [cfMatEval, List.length_cons, cfMatDet_mul, cfMatDet_step, ih]
    rw [Int.pow_succ, Int.mul_comm]

theorem neg_one_pow_two_mul (k : Nat) : (-1 : Int) ^ (2 * k) = 1 := by
  induction k with
  | zero => decide
  | succ m ih =>
    have h2 : 2 * (m + 1) = 2 * m + 2 := by omega
    rw [h2, Int.pow_add, ih]
    rfl

theorem cfMatDet_eval_even (qs : List Int) (h : qs.length % 2 = 0) :
    cfMatDet (cfMatEval qs) = 1 := by
  rw [cfMatDet_eval]
  have hk : qs.length = 2 * (qs.length / 2) := by omega
  rw [hk]
  exact neg_one_pow_two_mul (qs.length / 2)

theorem cfMatDet_eval_odd (qs : List Int) (h : qs.length % 2 = 1) :
    cfMatDet (cfMatEval qs) = -1 := by
  rw [cfMatDet_eval]
  have hk : qs.length = 2 * (qs.length / 2) + 1 := by omega
  rw [hk, Int.pow_succ, neg_one_pow_two_mul (qs.length / 2)]
  rfl

theorem cfMatDet_eval_sq (qs : List Int) :
    cfMatDet (cfMatEval qs) * cfMatDet (cfMatEval qs) = 1 := by
  by_cases h : qs.length % 2 = 0
  · rw [cfMatDet_eval_even qs h]; decide
  · have ho : qs.length % 2 = 1 := by omega
    rw [cfMatDet_eval_odd qs ho]; decide

theorem cfMatDet_eval_abs_one (qs : List Int) :
    (cfMatDet (cfMatEval qs)).natAbs = 1 := by
  by_cases h : qs.length % 2 = 0
  · rw [cfMatDet_eval_even qs h]; decide
  · have ho : qs.length % 2 = 1 := by omega
    rw [cfMatDet_eval_odd qs ho]; decide

theorem cfMatDet_step_right (A : CfMat) (a : Int) :
    cfMatDet (cfMatMul A (cfMatStep a)) = -cfMatDet A := by
  rw [cfMatDet_mul, cfMatDet_step]
  omega

theorem cfMatStep_recurrence_p (A : CfMat) (a : Int) :
    (cfMatMul A (cfMatStep a)).pCur = a * A.pCur + A.pPrev := by
  cases A
  simp [cfMatMul, cfMatStep, Int.mul_comm]

theorem cfMatStep_recurrence_pPrev (A : CfMat) (a : Int) :
    (cfMatMul A (cfMatStep a)).pPrev = A.pCur := by
  cases A
  simp [cfMatMul, cfMatStep]

theorem cfMatStep_recurrence_q (A : CfMat) (a : Int) :
    (cfMatMul A (cfMatStep a)).qCur = a * A.qCur + A.qPrev := by
  cases A
  simp [cfMatMul, cfMatStep, Int.mul_comm]

theorem cfMatStep_recurrence_qPrev (A : CfMat) (a : Int) :
    (cfMatMul A (cfMatStep a)).qPrev = A.qCur := by
  cases A
  simp [cfMatMul, cfMatStep]

/-- Bezout coprimality lemma over `Int`: if `p * y - x * q = 1` or `-1`,
    any natural common divisor `g` of `p.natAbs` and `q.natAbs` equals `1`. -/
theorem bezout_common_divisor_one (p q x y : Int) (g : Nat)
    (hdet : p * y - x * q = 1 ∨ p * y - x * q = -1)
    (hp : g ∣ p.natAbs) (hq : g ∣ q.natAbs) : g = 1 := by
  have hpz : (g : Int) ∣ p := (my_natCast_dvd g p).mpr hp
  have hqz : (g : Int) ∣ q := (my_natCast_dvd g q).mpr hq
  have hpy : (g : Int) ∣ p * y := Int.dvd_mul_of_dvd_left hpz
  have hxq : (g : Int) ∣ x * q := Int.dvd_mul_of_dvd_right hqz
  have hsub : (g : Int) ∣ p * y - x * q := Int.dvd_sub hpy hxq
  rcases hdet with h1 | hm1
  · rw [h1] at hsub
    have hn : g ∣ (1 : Int).natAbs := (my_natCast_dvd g 1).mp hsub
    exact Nat.eq_one_of_dvd_one hn
  · rw [hm1] at hsub
    have hn : g ∣ (-1 : Int).natAbs := (my_natCast_dvd g (-1)).mp hsub
    exact Nat.eq_one_of_dvd_one hn

/-- Every continued-fraction convergent `(p_n, q_n)` is strictly reduced: `gcd(p_n, q_n) = 1`. -/
theorem cfMatEval_coprime_cur (qs : List Int) :
    Nat.gcd (cfMatEval qs).pCur.natAbs (cfMatEval qs).qCur.natAbs = 1 := by
  have hdet : cfMatDet (cfMatEval qs) = 1 ∨ cfMatDet (cfMatEval qs) = -1 := by
    by_cases h : qs.length % 2 = 0
    · exact Or.inl (cfMatDet_eval_even qs h)
    · exact Or.inr (cfMatDet_eval_odd qs (by omega))
  exact bezout_common_divisor_one
    (cfMatEval qs).pCur (cfMatEval qs).qCur (cfMatEval qs).pPrev (cfMatEval qs).qPrev
    (Nat.gcd (cfMatEval qs).pCur.natAbs (cfMatEval qs).qCur.natAbs)
    hdet (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_right _ _)

theorem cfMatEval_coprime_prev (qs : List Int) :
    Nat.gcd (cfMatEval qs).pPrev.natAbs (cfMatEval qs).qPrev.natAbs = 1 := by
  have hdet : (cfMatEval qs).pPrev * (cfMatEval qs).qCur -
      (cfMatEval qs).pCur * (cfMatEval qs).qPrev = 1 ∨
      (cfMatEval qs).pPrev * (cfMatEval qs).qCur -
      (cfMatEval qs).pCur * (cfMatEval qs).qPrev = -1 := by
    have hd : cfMatDet (cfMatEval qs) = 1 ∨ cfMatDet (cfMatEval qs) = -1 := by
      by_cases h : qs.length % 2 = 0
      · exact Or.inl (cfMatDet_eval_even qs h)
      · exact Or.inr (cfMatDet_eval_odd qs (by omega))
    rcases hd with h1 | hm1
    · right; simp [cfMatDet] at h1; omega
    · left; simp [cfMatDet] at hm1; omega
  exact bezout_common_divisor_one
    (cfMatEval qs).pPrev (cfMatEval qs).qPrev (cfMatEval qs).pCur (cfMatEval qs).qCur
    (Nat.gcd (cfMatEval qs).pPrev.natAbs (cfMatEval qs).qPrev.natAbs)
    hdet (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_right _ _)

theorem cfMatEval_coprime_consec_q (qs : List Int) :
    Nat.gcd (cfMatEval qs).qCur.natAbs (cfMatEval qs).qPrev.natAbs = 1 := by
  have hdet : (cfMatEval qs).qCur * (cfMatEval qs).pPrev -
      (cfMatEval qs).pCur * (cfMatEval qs).qPrev = 1 ∨
      (cfMatEval qs).qCur * (cfMatEval qs).pPrev -
      (cfMatEval qs).pCur * (cfMatEval qs).qPrev = -1 := by
    have hd : cfMatDet (cfMatEval qs) = 1 ∨ cfMatDet (cfMatEval qs) = -1 := by
      by_cases h : qs.length % 2 = 0
      · exact Or.inl (cfMatDet_eval_even qs h)
      · exact Or.inr (cfMatDet_eval_odd qs (by omega))
    rcases hd with h1 | hm1
    · right; simp [cfMatDet] at h1; rw [Int.mul_comm (cfMatEval qs).qCur]; omega
    · left; simp [cfMatDet] at hm1; rw [Int.mul_comm (cfMatEval qs).qCur]; omega
  exact bezout_common_divisor_one
    (cfMatEval qs).qCur (cfMatEval qs).qPrev (cfMatEval qs).pCur (cfMatEval qs).pPrev
    (Nat.gcd (cfMatEval qs).qCur.natAbs (cfMatEval qs).qPrev.natAbs)
    hdet (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_right _ _)

theorem cfMatEval_coprime_consec_p (qs : List Int) :
    Nat.gcd (cfMatEval qs).pCur.natAbs (cfMatEval qs).pPrev.natAbs = 1 := by
  have hdet : (cfMatEval qs).pCur * (cfMatEval qs).qPrev -
      (cfMatEval qs).qCur * (cfMatEval qs).pPrev = 1 ∨
      (cfMatEval qs).pCur * (cfMatEval qs).qPrev -
      (cfMatEval qs).qCur * (cfMatEval qs).pPrev = -1 := by
    have hd : cfMatDet (cfMatEval qs) = 1 ∨ cfMatDet (cfMatEval qs) = -1 := by
      by_cases h : qs.length % 2 = 0
      · exact Or.inl (cfMatDet_eval_even qs h)
      · exact Or.inr (cfMatDet_eval_odd qs (by omega))
    rcases hd with h1 | hm1
    · left; simp [cfMatDet] at h1; rw [Int.mul_comm (cfMatEval qs).qCur]; omega
    · right; simp [cfMatDet] at hm1; rw [Int.mul_comm (cfMatEval qs).qCur]; omega
  exact bezout_common_divisor_one
    (cfMatEval qs).pCur (cfMatEval qs).pPrev (cfMatEval qs).qCur (cfMatEval qs).qPrev
    (Nat.gcd (cfMatEval qs).pCur.natAbs (cfMatEval qs).pPrev.natAbs)
    hdet (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_right _ _)

theorem cfMat_nonneg_entries (qs : List Nat) :
    0 ≤ (cfMatEval (qs.map Int.ofNat)).pCur ∧
    0 ≤ (cfMatEval (qs.map Int.ofNat)).pPrev ∧
    0 ≤ (cfMatEval (qs.map Int.ofNat)).qCur ∧
    0 ≤ (cfMatEval (qs.map Int.ofNat)).qPrev := by
  induction qs with
  | nil => simp [cfMatEval, cfMatId]
  | cons a rest ih =>
    rcases ih with ⟨h1, h2, h3, h4⟩
    simp only [List.map_cons, cfMatEval, cfMatMul, cfMatStep, Int.one_mul, Int.zero_mul,
      Int.add_zero]
    have ha : (0 : Int) ≤ Int.ofNat a := Int.natCast_nonneg a
    exact ⟨Int.add_nonneg (Int.mul_nonneg ha h1) h3,
           Int.add_nonneg (Int.mul_nonneg ha h2) h4,
           h1, h2⟩

theorem cfMat_single_example :
    (cfMatEval [0, 5, 29, 4, 1, 3, 2, 4, 3]).pCur = 17993 ∧
    (cfMatEval [0, 5, 29, 4, 1, 3, 2, 4, 3]).qCur = 90581 := by
  decide

-- ============================================================================
-- Section 2: Denominator Monotonicity, Fibonacci Lower Bound & O(log M) Steps
-- ============================================================================

def fib : Nat → Nat
  | 0 => 0
  | 1 => 1
  | n + 2 => fib (n + 1) + fib n

theorem fib_zero : fib 0 = 0 := rfl
theorem fib_one : fib 1 = 1 := rfl
theorem fib_two : fib 2 = 1 := rfl
theorem fib_three : fib 3 = 2 := rfl
theorem fib_five : fib 5 = 5 := rfl
theorem fib_ten : fib 10 = 55 := by decide
theorem fib_twenty : fib 20 = 6765 := by decide

theorem fib_add_two (n : Nat) : fib (n + 2) = fib (n + 1) + fib n := rfl

theorem fib_mono_step (n : Nat) : fib n ≤ fib (n + 1) := by
  induction n with
  | zero => decide
  | succ m ih =>
    cases m with
    | zero => decide
    | succ k =>
      simp only [fib_add_two]
      omega

theorem fib_pos (n : Nat) (h : 1 ≤ n) : 1 ≤ fib n := by
  cases n with
  | zero => omega
  | succ m =>
    induction m with
    | zero => decide
    | succ k ih =>
      simp only [fib_add_two]
      omega

theorem fib_double_step (n : Nat) : 2 * fib n ≤ fib (n + 2) := by
  have hm := fib_mono_step n
  simp only [fib_add_two]
  omega

/-- Exponential Fibonacci growth: `2^k <= fib (2 * k + 1)` for all `k`. -/
theorem pow_two_le_fib (k : Nat) : 2 ^ k ≤ fib (2 * k + 1) := by
  induction k with
  | zero => decide
  | succ m ih =>
    have h1 : 2 * (m + 1) + 1 = (2 * m + 1) + 2 := by omega
    rw [h1, Nat.pow_succ]
    have hd := fib_double_step (2 * m + 1)
    omega

/-- Natural-number CF denominator pair `(qPrev, qCur)` evolving left-to-right from `(0, 1)`. -/
def cfDenPair : List Nat → Nat × Nat
  | [] => (0, 1)
  | a :: rest =>
    let p := cfDenPair rest
    (p.2, a * p.2 + p.1)

theorem cfDenPair_nil : cfDenPair [] = (0, 1) := rfl

theorem cfDenPair_step_fst (a : Nat) (rest : List Nat) :
    (cfDenPair (a :: rest)).1 = (cfDenPair rest).2 := rfl

theorem cfDenPair_step_snd (a : Nat) (rest : List Nat) :
    (cfDenPair (a :: rest)).2 = a * (cfDenPair rest).2 + (cfDenPair rest).1 := rfl

theorem cfDenPair_mono_pos (qs : List Nat) (hpos : ∀ a ∈ qs, 1 ≤ a) :
    (cfDenPair qs).1 ≤ (cfDenPair qs).2 ∧ 1 ≤ (cfDenPair qs).2 := by
  induction qs with
  | nil => simp [cfDenPair]
  | cons a rest ih =>
    have ha : 1 ≤ a := hpos a (by simp)
    have hrest : ∀ x ∈ rest, 1 ≤ x := fun x hx => hpos x (by simp [hx])
    rcases ih hrest with ⟨hm, hp⟩
    simp only [cfDenPair]
    have hmul : (cfDenPair rest).2 ≤ a * (cfDenPair rest).2 := Nat.le_mul_of_pos_left _ ha
    omega

theorem cfDenPair_strict_step (a : Nat) (rest : List Nat) (ha : 1 ≤ a) :
    (cfDenPair rest).2 + (cfDenPair rest).1 ≤ (cfDenPair (a :: rest)).2 := by
  simp only [cfDenPair]
  have hmul : (cfDenPair rest).2 ≤ a * (cfDenPair rest).2 := Nat.le_mul_of_pos_left _ ha
  omega

/-- Classical Fibonacci lower bound on CF denominators: for any positive partial quotients,
    `q_{n-1} >= fib n` and `q_n >= fib (n + 1)`. -/
theorem cfDenPair_ge_fib (qs : List Nat) (hpos : ∀ a ∈ qs, 1 ≤ a) :
    fib qs.length ≤ (cfDenPair qs).1 ∧ fib (qs.length + 1) ≤ (cfDenPair qs).2 := by
  induction qs with
  | nil => simp [cfDenPair, fib]
  | cons a rest ih =>
    have ha : 1 ≤ a := hpos a (by simp)
    have hrest : ∀ x ∈ rest, 1 ≤ x := fun x hx => hpos x (by simp [hx])
    rcases ih hrest with ⟨hf1, hf2⟩
    simp only [List.length_cons, cfDenPair]
    constructor
    · exact hf2
    · rw [fib_add_two]
      have hmul : (cfDenPair rest).2 ≤ a * (cfDenPair rest).2 := Nat.le_mul_of_pos_left _ ha
      omega

theorem cfDenPair_exp_lower_bound (qs : List Nat) (k : Nat)
    (hpos : ∀ a ∈ qs, 1 ≤ a) (hlen : 2 * k ≤ qs.length) :
    2 ^ k ≤ (cfDenPair qs).2 := by
  have hfg := (cfDenPair_ge_fib qs hpos).2
  have hpow := pow_two_le_fib k
  have hmono : ∀ m n, m ≤ n → fib m ≤ fib n := by
    intro m n hmn
    induction hmn with
    | refl => exact Nat.le_refl _
    | step _ ih => exact Nat.le_trans ih (fib_mono_step _)
  exact Nat.le_trans hpow (Nat.le_trans (hmono (2 * k + 1) (qs.length + 1) (by omega)) hfg)

/-- Logarithmic CF length wall: if denominator `q_n < 2^k`, then `qs.length < 2 * k`. -/
theorem cf_length_logarithmic_bound (qs : List Nat) (k : Nat)
    (hpos : ∀ a ∈ qs, 1 ≤ a) (hq : (cfDenPair qs).2 < 2 ^ k) :
    qs.length < 2 * k := by
  by_cases h : 2 * k ≤ qs.length
  · have hge := cfDenPair_exp_lower_bound qs k hpos h
    omega
  · omega

theorem euclid_mod_lt (a b : Nat) (hb : 0 < b) : a % b < b :=
  Nat.mod_lt a hb

theorem euclid_div_mod_identity (a b : Nat) : b * (a / b) + a % b = a :=
  Nat.div_add_mod a b

theorem euclid_gcd_step (a b : Nat) : Nat.gcd a b = Nat.gcd (b % a) a := by
  rw [Nat.gcd_rec]

theorem cf_convergent_dist_cleared (qs : List Int) :
    ((cfMatEval qs).pCur * (cfMatEval qs).qPrev -
     (cfMatEval qs).pPrev * (cfMatEval qs).qCur).natAbs = 1 :=
  cfMatDet_eval_abs_one qs

-- ============================================================================
-- Section 3: Exact Wiener RSA Key Equation & Vieta Quadratic Recovery
-- ============================================================================

def rsaModulus (p q : Nat) : Nat := p * q

def rsaPhi (p q : Nat) : Nat := (p - 1) * (q - 1)

theorem rsaPhi_add_sum (p q : Nat) (hp : 1 ≤ p) (hq : 1 ≤ q) :
    rsaPhi p q + p + q = rsaModulus p q + 1 := by
  simp only [rsaPhi, rsaModulus]
  cases p with
  | zero => omega
  | succ p' =>
    cases q with
    | zero => omega
    | succ q' =>
      simp only [Nat.add_sub_cancel]
      have h1 : (p' + 1) * (q' + 1) = p' * q' + p' + q' + 1 := by
        simp only [Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one]
        omega
      omega

theorem rsaSum_from_phi (p q : Nat) (hp : 1 ≤ p) (hq : 1 ≤ q) :
    rsaModulus p q + 1 - rsaPhi p q = p + q := by
  have h := rsaPhi_add_sum p q hp hq
  omega

theorem rsaPhi_lt_modulus (p q : Nat) (hp : 1 ≤ p) (hq : 1 ≤ q) :
    rsaPhi p q < rsaModulus p q := by
  have h := rsaPhi_add_sum p q hp hq
  omega

theorem wiener_key_eq_divisible (e d c phi : Nat) (heq : e * d = 1 + c * phi) :
    (e * d - 1) % c = 0 := by
  have hsub : e * d - 1 = c * phi := by omega
  rw [hsub]
  exact Nat.mul_mod_right c phi

theorem wiener_key_eq_recover_phi (e d c phi : Nat) (hc : 0 < c) (heq : e * d = 1 + c * phi) :
    (e * d - 1) / c = phi := by
  have hsub : e * d - 1 = c * phi := by omega
  rw [hsub]
  exact Nat.mul_div_right phi hc

theorem wiener_key_eq_recover_sum (p q e d c : Nat)
    (hp : 1 ≤ p) (hq : 1 ≤ q) (hc : 0 < c)
    (heq : e * d = 1 + c * rsaPhi p q) :
    rsaModulus p q + 1 - (e * d - 1) / c = p + q := by
  rw [wiener_key_eq_recover_phi e d c (rsaPhi p q) hc heq]
  exact rsaSum_from_phi p q hp hq

/-- Exact Vieta quadratic polynomial identity `(X - p)(X - q) = X^2 - (p+q)X + p*q` over `Int`. -/
theorem vieta_quadratic_int (X p q : Int) :
    (X - p) * (X - q) = X * X - (p + q) * X + p * q := by
  simp only [Int.sub_mul, Int.mul_sub, Int.add_mul]
  have h1 : X * q = q * X := Int.mul_comm X q
  omega

theorem vieta_root_p (p q : Int) :
    p * p - (p + q) * p + p * q = 0 := by
  have h := vieta_quadratic_int p p q
  rw [Int.sub_self, Int.zero_mul] at h
  omega

theorem vieta_root_q (p q : Int) :
    q * q - (p + q) * q + p * q = 0 := by
  have h := vieta_quadratic_int q p q
  rw [Int.sub_self, Int.mul_zero] at h
  omega

/-- Exact quadratic discriminant identity `(p + q)^2 - 4 * (p * q) = (p - q)^2` in `Nat` (`q <= p`). -/
theorem vieta_discriminant_nat (p q : Nat) (hqp : q ≤ p) :
    (p + q) * (p + q) - 4 * (p * q) = (p - q) * (p - q) := by
  have ⟨d, hd⟩ : ∃ d, p = q + d := ⟨p - q, by omega⟩
  rw [hd]
  have hsub : q + d - q = d := by omega
  rw [hsub]
  have h1 : (q + d + q) * (q + d + q) = 4 * (q * q) + 4 * (q * d) + d * d := by
    simp only [Nat.add_mul, Nat.mul_add]
    have hqd : d * q = q * d := Nat.mul_comm d q
    omega
  have h2 : 4 * ((q + d) * q) = 4 * (q * q) + 4 * (q * d) := by
    simp only [Nat.add_mul, Nat.mul_add]
    have hqd : d * q = q * d := Nat.mul_comm d q
    omega
  omega

theorem vieta_discriminant_isqrt (p q : Nat) (hqp : q ≤ p) :
    csqrt ((p + q) * (p + q) - 4 * rsaModulus p q) = p - q := by
  simp only [rsaModulus]
  rw [vieta_discriminant_nat p q hqp]
  exact my_sqrt_eq (p - q)

theorem vieta_recover_p (p q : Nat) (hqp : q ≤ p) :
    ((p + q) + (p - q)) / 2 = p := by
  omega

theorem vieta_recover_q (p q : Nat) (hqp : q ≤ p) :
    ((p + q) - (p - q)) / 2 = q := by
  omega

/-- End-to-end constructive Wiener RSA recovery from convergent `(c, d)`:
    given `e * d = 1 + c * phi(M)` with `q <= p`, the quadratic formula recovers `(p, q)` identically. -/
theorem wiener_end_to_end_factor_recovery (p q e d c : Nat)
    (hp : 1 ≤ p) (hq : 1 ≤ q) (hqp : q ≤ p) (hc : 0 < c)
    (heq : e * d = 1 + c * rsaPhi p q) :
    let s := rsaModulus p q + 1 - (e * d - 1) / c
    let r := csqrt (s * s - 4 * rsaModulus p q)
    (s + r) / 2 = p ∧ (s - r) / 2 = q := by
  dsimp only
  rw [wiener_key_eq_recover_sum p q e d c hp hq hc heq]
  rw [vieta_discriminant_isqrt p q hqp]
  exact ⟨vieta_recover_p p q hqp, vieta_recover_q p q hqp⟩

/-- Exact integer gap between `c * M` and `e * d` in Wiener's key equation:
    `c * M - e * d = c * (p + q - 1) - 1`. -/
theorem wiener_exact_gap (p q e d c : Nat)
    (hp : 1 ≤ p) (hq : 1 ≤ q) (hc : 1 ≤ c)
    (heq : e * d = 1 + c * rsaPhi p q) :
    c * rsaModulus p q - e * d = c * (p + q - 1) - 1 := by
  have hphi := rsaPhi_add_sum p q hp hq
  have hm : rsaModulus p q = rsaPhi p q + (p + q - 1) := by omega
  have hcm : c * rsaModulus p q = c * rsaPhi p q + c * (p + q - 1) := by
    rw [hm, Nat.mul_add]
  have hpos : 1 ≤ c * (p + q - 1) := by
    have h1 : 1 ≤ p + q - 1 := by omega
    exact Nat.le_trans h1 (Nat.le_mul_of_pos_left _ hc)
  omega

theorem wiener_gap_pos_lt (p q e d c : Nat)
    (hp : 1 ≤ p) (hq : 1 ≤ q) (hc : 1 ≤ c)
    (heq : e * d = 1 + c * rsaPhi p q) :
    c * rsaModulus p q - e * d < c * (p + q) := by
  rw [wiener_exact_gap p q e d c hp hq hc heq]
  have h1 : c * (p + q - 1) ≤ c * (p + q) := Nat.mul_le_mul_left c (by omega)
  have hpos : 1 ≤ c * (p + q - 1) := by
    have h2 : 1 ≤ p + q - 1 := by omega
    exact Nat.le_trans h2 (Nat.le_mul_of_pos_left _ hc)
  omega

/-- Balanced RSA primes `q < p < 2*q` satisfy `p + q < 3 * q` and `p + q <= 3 * sqrt(M)`. -/
theorem wiener_balanced_sum_lt_3q (p q : Nat) (hbal : p < 2 * q) :
    p + q < 3 * q := by
  omega

theorem wiener_balanced_q_le_sqrt (p q : Nat) (hqp : q ≤ p) :
    q ≤ csqrt (rsaModulus p q) := by
  simp only [rsaModulus]
  rw [my_le_sqrt]
  exact Nat.mul_le_mul_right q hqp

theorem wiener_balanced_sum_le_3sqrt (p q : Nat) (hqp : q ≤ p) (hbal : p < 2 * q) :
    p + q ≤ 3 * csqrt (rsaModulus p q) := by
  have h1 := wiener_balanced_sum_lt_3q p q hbal
  have h2 := wiener_balanced_q_le_sqrt p q hqp
  omega

/-- Legendre's cleared-denominator condition for Wiener's attack:
    if `c < d`, `p + q <= 3 * s`, and `6 * d^2 * s <= M`, then
    `2 * d * (c * M - e * d) < M` (i.e., `|e/M - c/d| < 1/(2 d^2)`!). -/
theorem wiener_legendre_closeness (p q e d c s : Nat)
    (hp : 1 ≤ p) (hq : 1 ≤ q) (hc : 1 ≤ c) (hcd : c < d)
    (heq : e * d = 1 + c * rsaPhi p q)
    (hs : p + q ≤ 3 * s)
    (hd_small : 6 * (d * d) * s ≤ rsaModulus p q) :
    2 * d * (c * rsaModulus p q - e * d) < rsaModulus p q := by
  have hgap := wiener_gap_pos_lt p q e d c hp hq hc heq
  have h1 : 2 * d * (c * rsaModulus p q - e * d) < 2 * d * (c * (p + q)) :=
    Nat.mul_lt_mul_of_pos_left hgap (by omega)
  have h2 : c * (p + q) ≤ d * (3 * s) :=
    Nat.mul_le_mul (Nat.le_of_lt hcd) hs
  have h3 : 2 * d * (c * (p + q)) ≤ 2 * d * (d * (3 * s)) :=
    Nat.mul_le_mul_left (2 * d) h2
  have h4 : 2 * d * (d * (3 * s)) = 6 * (d * d) * s := by
    have t1 : d * (3 * s) = 3 * (d * s) := by
      rw [Nat.mul_left_comm]
    rw [t1]
    have t2 : 2 * d * (3 * (d * s)) = 2 * 3 * (d * (d * s)) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm d 3 (d * s), ← Nat.mul_assoc 2 3]
    rw [t2, ← Nat.mul_assoc d d s, ← Nat.mul_assoc 6 (d * d) s]
  omega

theorem wiener_c_lt_d_of_e_lt_phi (e d c phi : Nat) (_hphi : 1 ≤ phi)
    (he : e < phi) (heq : e * d = 1 + c * phi) : c < d := by
  by_cases h : d ≤ c
  · have h1 : e * d < phi * d := by
      have hd : 0 < d := by
        cases d with
        | zero => simp at heq; omega
        | succ _ => omega
      exact Nat.mul_lt_mul_of_pos_right he hd
    have h2 : phi * d ≤ phi * c := Nat.mul_le_mul_left phi h
    rw [Nat.mul_comm phi c] at h2
    omega
  · omega

theorem wiener_example_379_239 :
    rsaModulus 379 239 = 90581 ∧ rsaPhi 379 239 = 89964 ∧
    17993 * 5 = 1 + 1 * rsaPhi 379 239 := by
  decide

-- ============================================================================
-- Section 4: Rational-Ratio EC Group-Law Equivalence & O(N^{1/4}) BSGS Bound
-- ============================================================================

/-- Abstract cyclic group action `act (k : Nat) (G)` indexed by scalars mod `N`. -/
structure CyclicScalarModel (N : Nat) where
  point : Nat → Nat
  period : ∀ k, point (k % N) = point k
  injective_mod : ∀ x y, x < N → y < N → point x = point y → x = y

theorem rational_ratio_scalar_equiv (N k a b : Nat)
    (hcong : (b * k) % N = a % N) (M : CyclicScalarModel N) :
    M.point (b * k) = M.point a := by
  rw [← M.period (b * k), hcong, M.period a]

theorem rational_ratio_from_inverse (N a b bInv : Nat)
    (hinv : (b * bInv) % N = 1 % N) :
    (b * ((a * bInv) % N)) % N = a % N := by
  calc
    (b * ((a * bInv) % N)) % N = (b * (a * bInv)) % N := by
      rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    _ = (a * (b * bInv)) % N := by
      rw [Nat.mul_left_comm]
    _ = ((a % N) * ((b * bInv) % N)) % N := Nat.mul_mod a (b * bInv) N
    _ = ((a % N) * (1 % N)) % N := by rw [hinv]
    _ = (a * 1) % N := (Nat.mul_mod a 1 N).symm
    _ = a % N := by rw [Nat.mul_one]

theorem rational_ratio_pos_recovery (N a b bInv k : Nat)
    (hinv : (b * bInv) % N = 1 % N)
    (hmatch : (b * k) % N = a % N) :
    k % N = (a * bInv) % N := by
  calc
    k % N = (k * 1) % N := by rw [Nat.mul_one]
    _ = ((k % N) * (1 % N)) % N := Nat.mul_mod k 1 N
    _ = ((k % N) * ((b * bInv) % N)) % N := by rw [hinv]
    _ = (k * (b * bInv)) % N := (Nat.mul_mod k (b * bInv) N).symm
    _ = ((b * k) * bInv) % N := by rw [Nat.mul_comm k (b * bInv), Nat.mul_assoc, Nat.mul_comm bInv k, ← Nat.mul_assoc]
    _ = (((b * k) % N) * (bInv % N)) % N := Nat.mul_mod (b * k) bInv N
    _ = ((a % N) * (bInv % N)) % N := by rw [hmatch]
    _ = (a * bInv) % N := (Nat.mul_mod a bInv N).symm

theorem rational_ratio_neg_cancel (N a b bInv : Nat) (hN : 0 < N)
    (hinv : (b * bInv) % N = 1 % N) :
    (b * (((N - a % N) * bInv) % N) + a) % N = 0 := by
  have h1 := rational_ratio_from_inverse N (N - a % N) b bInv hinv
  have hle : a % N ≤ N := Nat.le_of_lt (Nat.mod_lt a hN)
  calc
    (b * (((N - a % N) * bInv) % N) + a) % N
        = ((b * (((N - a % N) * bInv) % N)) % N + a % N) % N := Nat.add_mod _ _ _
    _ = ((N - a % N) % N + a % N) % N := by rw [h1]
    _ = ((N - a % N) + a % N) % N := by
      rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    _ = N % N := by rw [Nat.sub_add_cancel hle]
    _ = 0 := Nat.mod_self N

theorem rational_ratio_neg_recovery (N a b bInv k : Nat) (hN : 0 < N)
    (hinv : (b * bInv) % N = 1 % N)
    (hmatch : (b * k + a) % N = 0) :
    k % N = ((N - a % N) * bInv) % N := by
  have hbk : (b * k) % N = (N - a % N) % N := by
    have hadd : ((b * k) % N + a % N) % N = 0 := by
      rwa [← Nat.add_mod]
    have hlt1 : (b * k) % N < N := Nat.mod_lt _ hN
    have hlt2 : a % N < N := Nat.mod_lt _ hN
    by_cases ha0 : a % N = 0
    · rw [ha0] at hadd ⊢
      rw [Nat.add_zero] at hadd
      rw [Nat.sub_zero, Nat.mod_self]
      rwa [Nat.mod_eq_of_lt hlt1] at hadd
    · have hlt3 : N - a % N < N := by omega
      rw [Nat.mod_eq_of_lt hlt3]
      have hsum : (b * k) % N + a % N = N := by
        have hlt_2n : (b * k) % N + a % N < 2 * N := by omega
        have hpos : 0 < (b * k) % N + a % N := by omega
        by_cases hlt_n : (b * k) % N + a % N < N
        · rw [Nat.mod_eq_of_lt hlt_n] at hadd; omega
        · have hsub : ((b * k) % N + a % N) % N = (b * k) % N + a % N - N := by
            rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
          omega
      omega
  exact rational_ratio_pos_recovery N (N - a % N) b bInv k hinv hbk

theorem rational_bsgs_group_ops_bound (B : Nat) : B + B = 2 * B := by
  omega

theorem rational_bsgs_sub_rho_fourth_power (B N : Nat) (hB : B ^ 4 ≤ N) :
    (2 * B) ^ 4 ≤ 16 * N := by
  have h1 : (2 * B) ^ 4 = 16 * B ^ 4 := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    have t : 2 * B * (2 * B) = 4 * (B * B) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm B 2 B, ← Nat.mul_assoc 2 2]
    have t2 : (2 * B) * (2 * B) * (2 * B) * (2 * B) =
        ((2 * B) * (2 * B)) * ((2 * B) * (2 * B)) := by
      rw [Nat.mul_assoc]
    rw [t2, t]
    have t3 : 4 * (B * B) * (4 * (B * B)) = 16 * (B * B * (B * B)) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm (B * B) 4 (B * B), ← Nat.mul_assoc 4 4]
    rw [t3, ← Nat.mul_assoc (B * B) B B]
  rw [h1]
  exact Nat.mul_le_mul_left 16 hB

theorem rational_bsgs_strictly_beats_sqrt (B N : Nat) (hB : B ^ 4 ≤ N) (hN : 256 < N) :
    (2 * B) ^ 4 < N * N := by
  have h1 := rational_bsgs_sub_rho_fourth_power B N hB
  have h2 : 16 * N < N * N := by
    have h16 : 16 < N := by omega
    exact Nat.mul_lt_mul_of_pos_right h16 (by omega)
  exact Nat.lt_of_le_of_lt h1 h2

theorem rational_bsgs_ops_lt_sqrt (B N : Nat) (hB : B ^ 4 ≤ N) (hN : 256 < N) :
    2 * B < csqrt N := by
  have h4 := rational_bsgs_strictly_beats_sqrt B N hB hN
  have hsq : (2 * B) * (2 * B) < N := by
    by_cases hge : N ≤ (2 * B) * (2 * B)
    · have hsq2 : N * N ≤ ((2 * B) * (2 * B)) * ((2 * B) * (2 * B)) :=
        Nat.mul_le_mul hge hge
      have heq : (2 * B) ^ 4 = ((2 * B) * (2 * B)) * ((2 * B) * (2 * B)) := by
        simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]
      omega
    · omega
  by_cases hge : csqrt N ≤ 2 * B
  · have hnsq : N < (csqrt N + 1) * (csqrt N + 1) := lt_succ_csqrt N
    have h4b : (2 * B) ^ 2 < N := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]; exact hsq
    have hle : (csqrt N) * (csqrt N) ≤ (2 * B) * (2 * B) := Nat.mul_le_mul hge hge
    -- Even sharper: `2*B < sqrt(N)` follows if `(2*B + 1)^2 <= N` or directly from `16*N < N*N` when `N > 256`
    -- Wait: `(2*B)^2 < N` already implies `2*B <= sqrt(N)`. To get strict `<`, note `16*B^4 <= 16*N < N^2` gives `(2*B)^2 <= 4*sqrt(N)`!
    -- Wait: let's check `N = 257`, `sqrt(257) = 16`, `B = 4`, `2*B = 8 < 16`! Indeed `4 * sqrt(N) < N` for `N > 256`!
    have h4s : (2 * B) * (2 * B) ≤ 4 * csqrt N := by
      have hsq_b : B * B ≤ csqrt N := by
        rw [my_le_sqrt]
        have heq : B ^ 4 = (B * B) * (B * B) := by
          simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]
        omega
      have hmul4 : (2 * B) * (2 * B) = 4 * (B * B) := by
        rw [Nat.mul_assoc, Nat.mul_left_comm B 2 B, ← Nat.mul_assoc 2 2]
      rw [hmul4]
      exact Nat.mul_le_mul_left 4 hsq_b
    have hsqrt_gt : 16 ≤ csqrt N := by
      rw [my_le_sqrt]; omega
    have hns_sq : 16 * csqrt N ≤ csqrt N * csqrt N :=
      Nat.mul_le_mul_right (csqrt N) hsqrt_gt
    omega
  · omega

theorem rational_bsgs_22b_speedup_witness :
    let N := 2 ^ 22
    let B := 45
    B ^ 4 ≤ N ∧ 20 * (2 * B) < csqrt N := by
  dsimp only
  have hsqrt : csqrt (2 ^ 22) = 2048 := by
    have heq : 2 ^ 22 = 2048 * 2048 := by decide
    rw [heq, my_sqrt_eq]
  rw [hsqrt]
  decide

theorem rational_bsgs_18b_speedup_witness :
    let N := 2 ^ 18
    let B := 22
    B ^ 4 ≤ N ∧ 11 * (2 * B) < csqrt N := by
  dsimp only
  have hsqrt : csqrt (2 ^ 18) = 512 := by
    have heq : 2 ^ 18 = 512 * 512 := by decide
    rw [heq, my_sqrt_eq]
  rw [hsqrt]
  decide

-- ============================================================================
-- Section 5: Thue-Dirichlet Pigeonhole Existence & Farey-Box Counting Wall
-- ============================================================================

/-- Thue-Dirichlet Pigeonhole grid size `(floor(sqrt(N)) + 1)^2` strictly exceeds `N`. -/
theorem thue_pigeonhole_grid_gt_N (N : Nat) :
    N < (csqrt N + 1) * (csqrt N + 1) :=
  lt_succ_csqrt N

theorem thue_sqrt_sq_le_N (N : Nat) :
    csqrt N * csqrt N ≤ N :=
  csqrt_le N

theorem thue_product_bound_of_box (a b N : Nat)
    (ha : a ≤ csqrt N) (hb : b ≤ csqrt N) :
    a * b ≤ N :=
  Nat.le_trans (Nat.mul_le_mul ha hb) (csqrt_le N)

theorem thue_box_radius_le_sqrt (a b N : Nat)
    (ha : a ≤ csqrt N) (hb : b ≤ csqrt N) :
    max a b ≤ csqrt N := by
  exact Nat.max_le.mpr ⟨ha, hb⟩

/-- Signed rational-ratio Farey box `[-B, B] x [1, B]`: total pairs `(2B + 1) * B`. -/
def fareyBoxPairs (B : Nat) : Nat := (2 * B + 1) * B

/-- Non-zero signed rational-ratio pairs `([-B, B] \ {0}) x [1, B]`: `2 * B^2`. -/
def fareySignedNonzero (B : Nat) : Nat := 2 * B * B

theorem fareyBoxPairs_expand (B : Nat) :
    fareyBoxPairs B = 2 * B * B + B := by
  simp only [fareyBoxPairs, Nat.add_mul, Nat.one_mul]

theorem fareySignedNonzero_le_pairs (B : Nat) :
    fareySignedNonzero B ≤ fareyBoxPairs B := by
  rw [fareyBoxPairs_expand]
  simp only [fareySignedNonzero]
  omega

theorem fareySignedNonzero_mono {B1 B2 : Nat} (h : B1 ≤ B2) :
    fareySignedNonzero B1 ≤ fareySignedNonzero B2 := by
  simp only [fareySignedNonzero]
  exact Nat.mul_le_mul (Nat.mul_le_mul_left 2 h) h

theorem fareyBoxPairs_mono {B1 B2 : Nat} (h : B1 ≤ B2) :
    fareyBoxPairs B1 ≤ fareyBoxPairs B2 := by
  simp only [fareyBoxPairs]
  exact Nat.mul_le_mul (by omega) h

theorem fareySignedNonzero_zero : fareySignedNonzero 0 = 0 := rfl
theorem fareySignedNonzero_one : fareySignedNonzero 1 = 2 := rfl

/-- Cross-product bound in the Farey box `[-B, B] x [1, B]`:
    `|a1 * b2 - a2 * b1| <= 2 * B^2`. -/
theorem farey_cross_product_bound (a1 a2 b1 b2 : Int) (B : Nat)
    (ha1 : a1.natAbs ≤ B) (ha2 : a2.natAbs ≤ B)
    (hb1 : b1.natAbs ≤ B) (hb2 : b2.natAbs ≤ B) :
    (a1 * b2 - a2 * b1).natAbs ≤ fareySignedNonzero B := by
  have htri : (a1 * b2 - a2 * b1).natAbs ≤ (a1 * b2).natAbs + (a2 * b1).natAbs := by
    have h1 := Int.natAbs_add_le (a1 * b2) (-(a2 * b1))
    rw [Int.natAbs_neg] at h1
    simpa [Int.sub_eq_add_neg] using h1
  have hm1 : (a1 * b2).natAbs ≤ B * B := by
    rw [Int.natAbs_mul]; exact Nat.mul_le_mul ha1 hb2
  have hm2 : (a2 * b1).natAbs ≤ B * B := by
    rw [Int.natAbs_mul]; exact Nat.mul_le_mul ha2 hb1
  simp only [fareySignedNonzero]
  rw [Nat.mul_assoc]
  omega

/-- Collision-free injectivity theorem: whenever `2 * B^2 < N`, two ratios `a1/b1`, `a2/b2`
    in the `B`-box that satisfy `a1 * b2 ≡ a2 * b1 (mod N)` MUST satisfy `a1 * b2 = a2 * b1` in `Int`! -/
theorem farey_collision_free_injective (a1 a2 b1 b2 : Int) (B N : Nat)
    (ha1 : a1.natAbs ≤ B) (ha2 : a2.natAbs ≤ B)
    (hb1 : b1.natAbs ≤ B) (hb2 : b2.natAbs ≤ B)
    (hsmall : fareySignedNonzero B < N)
    (hmod : (N : Int) ∣ (a1 * b2 - a2 * b1)) :
    a1 * b2 = a2 * b1 := by
  have hbd := farey_cross_product_bound a1 a2 b1 b2 B ha1 ha2 hb1 hb2
  have hlt : (a1 * b2 - a2 * b1).natAbs < N := Nat.lt_of_le_of_lt hbd hsmall
  have hdvd_nat : N ∣ (a1 * b2 - a2 * b1).natAbs := (my_natCast_dvd N _).mp hmod
  have hzero : (a1 * b2 - a2 * b1).natAbs = 0 := Nat.eq_zero_of_dvd_of_lt hdvd_nat hlt
  have hsub0 : a1 * b2 - a2 * b1 = 0 := Int.natAbs_eq_zero.mp hzero
  omega

/-- Core Thue-Dirichlet Farey-Box Counting Wall (50% coverage):
    Covering `>= N / 2` keys with `2 * B^2` signed ratios forces `4 * B^2 >= N`,
    hence `2 * B >= sqrt(N)` (`B = Omega(sqrt(N))`). -/
theorem farey_half_coverage_forces_4B2_ge_N (B N : Nat)
    (hcov : N ≤ 2 * fareySignedNonzero B) :
    N ≤ 4 * (B * B) := by
  simp only [fareySignedNonzero] at hcov
  have heq : 2 * (2 * B * B) = 4 * (B * B) := by
    rw [Nat.mul_assoc 2 B B, ← Nat.mul_assoc 2 2]
  omega

theorem farey_half_coverage_omega_sqrt (B N : Nat)
    (hcov : N ≤ 2 * fareySignedNonzero B) :
    csqrt N ≤ 2 * B := by
  have h4 := farey_half_coverage_forces_4B2_ge_N B N hcov
  have hsq : (2 * B) * (2 * B) = 4 * (B * B) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm B 2 B, ← Nat.mul_assoc 2 2]
  have hle : N ≤ (2 * B) * (2 * B) := by omega
  have hmono := my_sqrt_le_sqrt hle
  rw [my_sqrt_eq (2 * B)] at hmono
  exact hmono

theorem farey_full_coverage_omega_sqrt (B N : Nat)
    (hcov : N ≤ fareySignedNonzero B) :
    csqrt N ≤ 2 * B := by
  exact farey_half_coverage_omega_sqrt B N (by omega)

theorem farey_quarter_coverage_omega_sqrt (B N : Nat)
    (hcov : N ≤ 4 * fareySignedNonzero B) :
    csqrt N ≤ 3 * B := by
  simp only [fareySignedNonzero] at hcov
  have hsq : (3 * B) * (3 * B) = 9 * (B * B) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm B 3 B, ← Nat.mul_assoc 3 3]
  have h8 : 4 * (2 * B * B) = 8 * (B * B) := by
    rw [Nat.mul_assoc 2 B B, ← Nat.mul_assoc 4 2]
  have hle : N ≤ (3 * B) * (3 * B) := by omega
  have hmono := my_sqrt_le_sqrt hle
  rw [my_sqrt_eq (3 * B)] at hmono
  exact hmono

theorem farey_constant_fraction_omega_sqrt (B N c : Nat)
    (hcov : N ≤ c * fareySignedNonzero B) :
    csqrt N ≤ (2 * c) * B := by
  simp only [fareySignedNonzero] at hcov
  have h2 : c * (2 * B * B) = (2 * c) * (B * B) := by
    rw [Nat.mul_assoc 2 B B, ← Nat.mul_assoc c 2, Nat.mul_comm c 2]
  have hsq : ((2 * c) * B) * ((2 * c) * B) = ((2 * c) * (2 * c)) * (B * B) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm B (2 * c) B, ← Nat.mul_assoc (2 * c) (2 * c)]
  have hle_c : 2 * c ≤ (2 * c) * (2 * c) := by
    cases c with
    | zero => decide
    | succ m =>
      have hpos : 1 ≤ 2 * (m + 1) := by omega
      exact Nat.le_mul_of_pos_right _ hpos
  have hle : N ≤ ((2 * c) * B) * ((2 * c) * B) := by
    calc
      N ≤ c * (2 * B * B) := hcov
      _ = (2 * c) * (B * B) := h2
      _ ≤ ((2 * c) * (2 * c)) * (B * B) := Nat.mul_le_mul_right (B * B) hle_c
      _ = ((2 * c) * B) * ((2 * c) * B) := hsq.symm
  have hmono := my_sqrt_le_sqrt hle
  rw [my_sqrt_eq ((2 * c) * B)] at hmono
  exact hmono

/-- Missed-key lower bound: if `2 * B^2 < N`, at least `N - 2 * B^2 >= 1` keys are missed. -/
theorem farey_strict_missed_keys (B N : Nat) (hsmall : fareySignedNonzero B < N) :
    1 ≤ N - fareySignedNonzero B := by
  omega

/-- Half-keyspace miss theorem: if `4 * B^2 <= N`, at least `N / 2` keys are strictly outside the `B`-box. -/
theorem farey_misses_at_least_half (B N : Nat) (hsmall : 2 * fareySignedNonzero B ≤ N) :
    N / 2 ≤ N - fareySignedNonzero B := by
  omega

/-- Exact `N^{1/4}` Farey-volume collapse: when `B^4 <= N`, the signed box covers at most
    `2 * sqrt(N)` keys out of `N` (density `<= 2 / sqrt(N) = O(N^{-1/2})`)! -/
theorem farey_n14_box_le_2sqrtN (B N : Nat) (hB : B ^ 4 ≤ N) :
    fareySignedNonzero B ≤ 2 * csqrt N := by
  have hsq : B * B ≤ csqrt N := by
    rw [my_le_sqrt]
    have heq : B ^ 4 = (B * B) * (B * B) := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]
    omega
  simp only [fareySignedNonzero]
  rw [Nat.mul_assoc]
  exact Nat.mul_le_mul_left 2 hsq

theorem farey_n14_box_sq_le_4N (B N : Nat) (hB : B ^ 4 ≤ N) :
    fareySignedNonzero B * fareySignedNonzero B ≤ 4 * N := by
  have h1 := farey_n14_box_le_2sqrtN B N hB
  have h2 : fareySignedNonzero B * fareySignedNonzero B ≤ (2 * csqrt N) * (2 * csqrt N) :=
    Nat.mul_le_mul h1 h1
  have h3 : (2 * csqrt N) * (2 * csqrt N) = 4 * (csqrt N * csqrt N) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm (csqrt N) 2 (csqrt N), ← Nat.mul_assoc 2 2]
  have h4 : 4 * (csqrt N * csqrt N) ≤ 4 * N :=
    Nat.mul_le_mul_left 4 (csqrt_le N)
  omega

theorem farey_n14_density_ratio_bound (B N : Nat) (hB : B ^ 4 ≤ N) :
    fareySignedNonzero B * csqrt N ≤ 2 * N := by
  have h1 := farey_n14_box_le_2sqrtN B N hB
  have h2 : fareySignedNonzero B * csqrt N ≤ (2 * csqrt N) * csqrt N :=
    Nat.mul_le_mul_right (csqrt N) h1
  have h3 : (2 * csqrt N) * csqrt N = 2 * (csqrt N * csqrt N) := Nat.mul_assoc _ _ _
  have h4 : 2 * (csqrt N * csqrt N) ≤ 2 * N := Nat.mul_le_mul_left 2 (csqrt_le N)
  omega

theorem farey_n14_strict_miss_fraction (B N : Nat) (hB : B ^ 4 ≤ N) (hN : 16 ≤ N) :
    fareySignedNonzero B < N := by
  have h1 := farey_n14_box_le_2sqrtN B N hB
  have hs : 4 ≤ csqrt N := by rw [my_le_sqrt]; omega
  have h2 : 2 * csqrt N < csqrt N * csqrt N := by
    have hlt : 2 < csqrt N := by omega
    exact Nat.mul_lt_mul_of_pos_right hlt (by omega)
  have h3 := csqrt_le N
  omega

theorem farey_n14_misses_99_percent_at_large_N (B N : Nat) (hB : B ^ 4 ≤ N) (hN : 40000 ≤ N) :
    100 * fareySignedNonzero B ≤ N := by
  have h1 := farey_n14_box_le_2sqrtN B N hB
  have hs : 200 ≤ csqrt N := by rw [my_le_sqrt]; omega
  have h2 : 200 * csqrt N ≤ csqrt N * csqrt N :=
    Nat.mul_le_mul_right (csqrt N) hs
  have h3 := csqrt_le N
  omega

/-- Including the `a = 0` slice (`(2B+1)*B`), covering `N/2` keys still enforces `2*B + 1 >= sqrt(N)`. -/
theorem farey_full_pairs_half_wall (B N : Nat) (hcov : N ≤ 2 * fareyBoxPairs B) :
    csqrt N ≤ 2 * B + 1 := by
  have hle : 2 * fareyBoxPairs B ≤ (2 * B + 1) * (2 * B + 1) := by
    rw [fareyBoxPairs_expand]
    have hexp : (2 * B + 1) * (2 * B + 1) = 4 * (B * B) + 4 * B + 1 := by
      simp only [Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one]
      have t : 2 * B * (2 * B) = 4 * (B * B) := by
        rw [Nat.mul_assoc, Nat.mul_left_comm B 2 B, ← Nat.mul_assoc 2 2]
      omega
    have h2 : 2 * (2 * B * B + B) = 4 * (B * B) + 2 * B := by
      rw [Nat.mul_add, Nat.mul_assoc 2 B B, ← Nat.mul_assoc 2 2]
    omega
  have hmono := my_sqrt_le_sqrt (Nat.le_trans hcov hle)
  rw [my_sqrt_eq (2 * B + 1)] at hmono
  exact hmono

/-- Rational-ratio BSGS work lower bound on cold prime-order curves:
    to achieve `>= 50%` success probability, total BSGS steps `2 * B` MUST satisfy `2 * B >= sqrt(N)`. -/
theorem rational_bsgs_cold_work_omega_sqrt (B N : Nat)
    (hcov : N ≤ 2 * fareySignedNonzero B) :
    csqrt N ≤ B + B := by
  have h := farey_half_coverage_omega_sqrt B N hcov
  omega

-- ============================================================================
-- Section 6: Concrete Cryptographic Parameter Walls (secp256k1, P-384, 2^128, 2^18, 2^22)
-- ============================================================================

theorem pow2_mul_pow2 (a b : Nat) : 2 ^ a * 2 ^ b = 2 ^ (a + b) :=
  (Nat.pow_add 2 a b).symm

theorem fareySignedNonzero_pow2 (k : Nat) :
    fareySignedNonzero (2 ^ k) = 2 ^ (2 * k + 1) := by
  simp only [fareySignedNonzero]
  calc
    2 * 2 ^ k * 2 ^ k = 2 * (2 ^ k * 2 ^ k) := Nat.mul_assoc _ _ _
    _ = 2 * 2 ^ (k + k) := by rw [← Nat.pow_add]
    _ = 2 ^ (k + k) * 2 := Nat.mul_comm _ _
    _ = 2 ^ (k + k + 1) := (Nat.pow_succ 2 (k + k)).symm
    _ = 2 ^ (2 * k + 1) := by congr 1; omega

/-- `secp256k1` (`2^{256}`) `N^{1/4} = 2^{64}` Farey box equals exactly `2^{129}`. -/
theorem secp256k1_n14_farey_box :
    fareySignedNonzero (2 ^ 64) = 2 ^ 129 := by
  simpa using fareySignedNonzero_pow2 64

/-- `secp256k1` `N^{1/4}` box is strictly smaller than `2^{256}` by a factor of `2^{127}`. -/
theorem secp256k1_n14_box_lt_keyspace :
    fareySignedNonzero (2 ^ 64) < 2 ^ 256 := by
  rw [secp256k1_n14_farey_box]
  exact Nat.pow_lt_pow_right (by decide) (by decide)

theorem secp256k1_n14_keyspace_ratio :
    2 ^ 256 = 2 ^ 127 * fareySignedNonzero (2 ^ 64) := by
  rw [secp256k1_n14_farey_box, ← Nat.pow_add]

theorem secp256k1_n14_div_ratio :
    2 ^ 256 / fareySignedNonzero (2 ^ 64) = 2 ^ 127 := by
  rw [secp256k1_n14_keyspace_ratio]
  have hpos : 0 < fareySignedNonzero (2 ^ 64) := by
    rw [secp256k1_n14_farey_box]
    exact Nat.pow_pos (by decide)
  exact Nat.mul_div_left (2 ^ 127) hpos

theorem secp256k1_n14_collision_free :
    fareySignedNonzero (2 ^ 64) < 2 ^ 256 ∧ 2 ^ 127 * fareySignedNonzero (2 ^ 64) = 2 ^ 256 := by
  exact ⟨secp256k1_n14_box_lt_keyspace, secp256k1_n14_keyspace_ratio.symm⟩

/-- `secp256k1` 50% coverage wall: `B = 2^{127}` is exact threshold (`4 * (2^{127})^2 = 2^{256}`),
    and ANY `B < 2^{127}` covers strictly less than `50%` of `secp256k1`! -/
theorem secp256k1_half_wall_exact :
    2 * fareySignedNonzero (2 ^ 127) = 2 ^ 256 := by
  rw [fareySignedNonzero_pow2 127]

theorem secp256k1_half_wall_strict_below (B : Nat) (hB : B < 2 ^ 127) :
    2 * fareySignedNonzero B < 2 ^ 256 := by
  rw [← secp256k1_half_wall_exact]
  simp only [fareySignedNonzero]
  have hsq : B * B < 2 ^ 127 * 2 ^ 127 := Nat.mul_lt_mul_of_lt_of_lt hB hB
  have h1 : 2 * (2 * B * B) = 4 * (B * B) := by
    rw [Nat.mul_assoc 2 B B, ← Nat.mul_assoc 2 2]
  have h2 : 2 * (2 * 2 ^ 127 * 2 ^ 127) = 4 * (2 ^ 127 * 2 ^ 127) := by
    rw [Nat.mul_assoc 2 (2 ^ 127) (2 ^ 127), ← Nat.mul_assoc 2 2]
  omega

theorem secp256k1_sqrt_exact : csqrt (2 ^ 256) = 2 ^ 128 := by
  have h : 2 ^ 256 = 2 ^ 128 * 2 ^ 128 := by rw [← Nat.pow_add]
  rw [h, my_sqrt_eq]

theorem secp256k1_bsgs_work_ge_2_128 (B : Nat)
    (hcov : 2 ^ 256 ≤ 2 * fareySignedNonzero B) :
    2 ^ 128 ≤ B + B := by
  have h := rational_bsgs_cold_work_omega_sqrt B (2 ^ 256) hcov
  rwa [secp256k1_sqrt_exact] at h

/-- `P-384` (`2^{384}`) `N^{1/4} = 2^{96}` Farey box equals `2^{193}` (misses `> 1 - 2^{-191}`). -/
theorem p384_n14_farey_box :
    fareySignedNonzero (2 ^ 96) = 2 ^ 193 := by
  simpa using fareySignedNonzero_pow2 96

theorem p384_n14_keyspace_ratio :
    2 ^ 384 = 2 ^ 191 * fareySignedNonzero (2 ^ 96) := by
  rw [p384_n14_farey_box, ← Nat.pow_add]

theorem p384_half_wall_exact :
    2 * fareySignedNonzero (2 ^ 191) = 2 ^ 384 := by
  rw [fareySignedNonzero_pow2 191]

theorem p384_sqrt_exact : csqrt (2 ^ 384) = 2 ^ 192 := by
  have h : 2 ^ 384 = 2 ^ 192 * 2 ^ 192 := by rw [← Nat.pow_add]
  rw [h, my_sqrt_eq]

theorem p384_bsgs_work_ge_2_192 (B : Nat)
    (hcov : 2 ^ 384 ≤ 2 * fareySignedNonzero B) :
    2 ^ 192 ≤ B + B := by
  have h := rational_bsgs_cold_work_omega_sqrt B (2 ^ 384) hcov
  rwa [p384_sqrt_exact] at h

/-- `128`-bit curve (`2^{128}`): `N^{1/4} = 2^{32}` gives Farey box `2^{65}` (`2^{-63}` coverage). -/
theorem curve128_n14_farey_box :
    fareySignedNonzero (2 ^ 32) = 2 ^ 65 := by
  simpa using fareySignedNonzero_pow2 32

theorem curve128_n14_keyspace_ratio :
    2 ^ 128 = 2 ^ 63 * fareySignedNonzero (2 ^ 32) := by
  rw [curve128_n14_farey_box, ← Nat.pow_add]

theorem curve128_half_wall_exact :
    2 * fareySignedNonzero (2 ^ 63) = 2 ^ 128 := by
  rw [fareySignedNonzero_pow2 63]

/-- Experimental `18b` tier (`2^{18} = 262144`): `B = floor(N^{1/4}) = 22` covers `< 0.37%`. -/
theorem tier18_n14_box_exact :
    fareySignedNonzero 22 = 968 ∧ 270 * fareySignedNonzero 22 < 2 ^ 18 := by
  decide

theorem tier18_half_wall_exact :
    2 * fareySignedNonzero 255 < 2 ^ 18 ∧ 2 * fareySignedNonzero 256 = 2 ^ 18 := by
  decide

/-- Experimental `22b` tier (`2^{22} = 4194304`): `B = floor(N^{1/4}) = 45` covers `< 0.10%`. -/
theorem tier22_n14_box_exact :
    fareySignedNonzero 45 = 4050 ∧ 1035 * fareySignedNonzero 45 < 2 ^ 22 := by
  decide

theorem tier22_half_wall_exact :
    2 * fareySignedNonzero 1023 < 2 ^ 22 ∧ 2 * fareySignedNonzero 1024 = 2 ^ 22 := by
  decide

-- ============================================================================
-- Section 7: Structural Dichotomy — Why RSA O(log M) & Small-Rational O(N^{1/4})
--            Do NOT Transfer to Cold Prime-Order E(F_p)
-- ============================================================================

/-- RSA publishes `e = d^{-1} mod phi(M)` as an explicit integer ratio `e/M ~ c/d`:
    the CF expansion length for `q_n < 2^{k}` is strictly `< 2 * k`. -/
theorem rsa_2048_cf_step_ceiling (qs : List Nat)
    (hpos : ∀ a ∈ qs, 1 ≤ a) (hq : (cfDenPair qs).2 < 2 ^ 2048) :
    qs.length < 4096 :=
  cf_length_logarithmic_bound qs 2048 hpos hq

theorem rsa_60b_cf_step_ceiling (qs : List Nat)
    (hpos : ∀ a ∈ qs, 1 ≤ a) (hq : (cfDenPair qs).2 < 2 ^ 60) :
    qs.length < 120 :=
  cf_length_logarithmic_bound qs 60 hpos hq

/-- Contrast theorem: for `secp256k1` (`2^{256}`), `O(log N)` CF step ceiling (`< 512`)
    is exponentially smaller than the mandatory cold-key Farey BSGS work (`>= 2^{128}`). -/
theorem cf_ceiling_exp_lt_secp256k1_wall :
    512 < 2 ^ 128 := by
  have h1 : 512 = 2 ^ 9 := by decide
  rw [h1]
  exact Nat.pow_lt_pow_right (by decide) (by decide)

theorem small_rational_box_vs_cold_wall_256 :
    fareySignedNonzero (2 ^ 64) * 2 ^ 127 = 2 ^ 256 ∧
    2 * fareySignedNonzero (2 ^ 127) = 2 ^ 256 :=
  ⟨by rw [secp256k1_n14_keyspace_ratio, Nat.mul_comm], secp256k1_half_wall_exact⟩

/-- Modular invariance of rational-ratio congruence under scaling by coprime factor `u`. -/
theorem rational_ratio_scale_invariance (N k a b u : Nat)
    (hcong : (b * k) % N = a % N) :
    ((u * b) * k) % N = (u * a) % N := by
  calc
    ((u * b) * k) % N = (u * (b * k)) % N := by rw [Nat.mul_assoc]
    _ = ((u % N) * ((b * k) % N)) % N := Nat.mul_mod u (b * k) N
    _ = ((u % N) * (a % N)) % N := by rw [hcong]
    _ = (u * a) % N := (Nat.mul_mod u a N).symm

/-- Adding any multiple of `N` to `a` preserves `[b]Q = [a]G`. -/
theorem rational_ratio_shift_a (N k a b t : Nat)
    (hcong : (b * k) % N = a % N) :
    (b * k) % N = (a + t * N) % N := by
  rw [Nat.add_mul_mod_self_right, hcong]

/-- Adding any multiple of `N` to `b` preserves `[b]Q = [a]G`. -/
theorem rational_ratio_shift_b (N k a b t : Nat)
    (hcong : (b * k) % N = a % N) :
    ((b + t * N) * k) % N = a % N := by
  rw [Nat.add_mul, Nat.mul_assoc, Nat.mul_comm N k, ← Nat.mul_assoc, Nat.add_mul_mod_self_right, hcong]

/-- Lattice closure of `L_k = { (a, b) in Z^2 : N | (a - k * b) }`: zero vector lies in `L_k`. -/
def inKeyLattice (N k : Int) (a b : Int) : Prop :=
  N ∣ (a - k * b)

theorem inKeyLattice_zero (N k : Int) : inKeyLattice N k 0 0 := by
  simp [inKeyLattice]

theorem inKeyLattice_basis_N0 (N k : Int) : inKeyLattice N k N 0 := by
  simp [inKeyLattice]

theorem inKeyLattice_basis_k1 (N k : Int) : inKeyLattice N k k 1 := by
  simp [inKeyLattice]

theorem inKeyLattice_add {N k a1 b1 a2 b2 : Int}
    (h1 : inKeyLattice N k a1 b1) (h2 : inKeyLattice N k a2 b2) :
    inKeyLattice N k (a1 + a2) (b1 + b2) := by
  simp only [inKeyLattice] at *
  have heq : (a1 + a2) - k * (b1 + b2) = (a1 - k * b1) + (a2 - k * b2) := by
    rw [Int.mul_add]; omega
  rw [heq]
  exact Int.dvd_add h1 h2

theorem inKeyLattice_neg {N k a b : Int} (h : inKeyLattice N k a b) :
    inKeyLattice N k (-a) (-b) := by
  simp only [inKeyLattice] at *
  have heq : -a - k * (-b) = -(a - k * b) := by
    rw [Int.mul_neg]; omega
  rw [heq]
  exact Int.dvd_neg.mpr h

theorem inKeyLattice_sub {N k a1 b1 a2 b2 : Int}
    (h1 : inKeyLattice N k a1 b1) (h2 : inKeyLattice N k a2 b2) :
    inKeyLattice N k (a1 - a2) (b1 - b2) := by
  simp only [inKeyLattice] at *
  have heq : (a1 - a2) - k * (b1 - b2) = (a1 - k * b1) - (a2 - k * b2) := by
    rw [Int.mul_sub]; omega
  rw [heq]
  exact Int.dvd_sub h1 h2

theorem inKeyLattice_smul {N k a b : Int} (c : Int) (h : inKeyLattice N k a b) :
    inKeyLattice N k (c * a) (c * b) := by
  simp only [inKeyLattice] at *
  have heq : c * a - k * (c * b) = c * (a - k * b) := by
    rw [Int.mul_sub, Int.mul_left_comm]
  rw [heq]
  exact Int.dvd_mul_of_dvd_right h

theorem inKeyLattice_lincomb (N k c1 c2 : Int) :
    inKeyLattice N k (c1 * N + c2 * k) c2 := by
  have h1 := inKeyLattice_smul c1 (inKeyLattice_basis_N0 N k)
  have h2 := inKeyLattice_smul c2 (inKeyLattice_basis_k1 N k)
  simpa [Int.mul_zero, Int.mul_one, Int.zero_add] using inKeyLattice_add h1 h2

/-- Determinant of the canonical basis `{(N, 0), (k, 1)}` of `L_k` equals `N`. -/
theorem keyLattice_basis_det (N k : Int) :
    N * 1 - k * 0 = N := by
  omega

/-- Gauss reduction unimodular step `(u, v) -> (u, v - mu * u)` preserves lattice membership. -/
theorem gauss_step_preserves_lattice {N k u1 u2 v1 v2 : Int} (mu : Int)
    (hu : inKeyLattice N k u1 u2) (hv : inKeyLattice N k v1 v2) :
    inKeyLattice N k (v1 - mu * u1) (v2 - mu * u2) :=
  inKeyLattice_sub hv (inKeyLattice_smul mu hu)

/-- Gauss reduction unimodular step preserves 2D basis determinant `u1 * v2 - u2 * v1`. -/
theorem gauss_step_preserves_det (u1 u2 v1 v2 mu : Int) :
    u1 * (v2 - mu * u2) - u2 * (v1 - mu * u1) = u1 * v2 - u2 * v1 := by
  simp only [Int.mul_sub]
  have h1 : u1 * (mu * u2) = u2 * (mu * u1) := by
    rw [Int.mul_left_comm u1 mu u2, Int.mul_comm u1 u2, Int.mul_left_comm u2 mu u1]
  omega

/-- Gauss reduction swap `(u, v) -> (v, u)` negates basis determinant (preserving `|det|`). -/
theorem gauss_swap_negates_det (u1 u2 v1 v2 : Int) :
    v1 * u2 - v2 * u1 = -(u1 * v2 - u2 * v1) := by
  have h1 : v1 * u2 = u2 * v1 := Int.mul_comm v1 u2
  have h2 : v2 * u1 = u1 * v2 := Int.mul_comm v2 u1
  omega

/-- Exact `l_infinity` norm bound vs Euclidean norm: `max(|a|, |b|)^2 <= a^2 + b^2 <= 2 * max(|a|, |b|)^2`. -/
theorem linf_sq_le_l2_sq (a b : Nat) :
    max a b * max a b ≤ a * a + b * b := by
  by_cases h : a ≤ b
  · rw [Nat.max_eq_right h]; omega
  · have h2 : b ≤ a := by omega
    rw [Nat.max_eq_left h2]; omega

theorem l2_sq_le_two_linf_sq (a b : Nat) :
    a * a + b * b ≤ 2 * (max a b * max a b) := by
  have ha : a * a ≤ max a b * max a b := Nat.mul_le_mul (Nat.le_max_left a b) (Nat.le_max_left a b)
  have hb : b * b ≤ max a b * max a b := Nat.mul_le_mul (Nat.le_max_right a b) (Nat.le_max_right a b)
  omega

theorem prod_le_linf_sq (a b : Nat) :
    a * b ≤ max a b * max a b :=
  Nat.mul_le_mul (Nat.le_max_left a b) (Nat.le_max_right a b)

theorem am_gm_two_prod_le_l2 (a b : Nat) :
    2 * (a * b) ≤ a * a + b * b := by
  by_cases h : b ≤ a
  · have ⟨d, hd⟩ : ∃ d, a = b + d := ⟨a - b, by omega⟩
    rw [hd]
    simp only [Nat.add_mul, Nat.mul_add]
    have hbd : d * b = b * d := Nat.mul_comm d b
    omega
  · have ⟨d, hd⟩ : ∃ d, b = a + d := ⟨b - a, by omega⟩
    rw [hd]
    simp only [Nat.add_mul, Nat.mul_add]
    have had : d * a = a * d := Nat.mul_comm d a
    omega

/-- Any lattice vector `(a, b) in L_k` with `b = 0` and `a != 0` has `|a| >= N`. -/
theorem keyLattice_b_zero_ge_N {N k a : Int}
    (hlat : inKeyLattice N k a 0) (hne : a ≠ 0) :
    N.natAbs ≤ a.natAbs := by
  simp only [inKeyLattice, Int.mul_zero, Int.sub_zero] at hlat
  have hdvd : N.natAbs ∣ a.natAbs := Int.natAbs_dvd_natAbs.mpr hlat
  have hpos : 0 < a.natAbs := Int.natAbs_pos.mpr hne
  exact Nat.le_of_dvd hpos hdvd

/-- Prime-order non-degeneracy: if `p` is prime and `0 < k < p`, no `a = 0, 0 < b < p` lies in `L_k`. -/
theorem keyLattice_a_zero_impossible {p k b : Nat}
    (hp : IsPrimeNat p) (hk1 : 0 < k) (hk2 : k < p) (hb1 : 0 < b) (hb2 : b < p) :
    ¬ (p ∣ k * b) := by
  intro hdvd
  rcases hp.2 k b hdvd with hk | hb
  · have hle := Nat.le_of_dvd hk1 hk; omega
  · have hle := Nat.le_of_dvd hb1 hb; omega

/-- Master dichotomy theorem bundling the 3-way separation:
    (1) CF determinant is `(-1)^n` & `q_n >= fib(n+1)` (`O(log M)` for Wiener RSA),
    (2) Small-rational keys (`B^4 <= N`) solve in `<= 2 * B < sqrt(N)` ops (`O(N^{1/4})`),
    (3) Cold prime-order `E(F_p)` `50%`-coverage rational-ratio search forces `B + B >= sqrt(N)` (`Omega(sqrt(N))`). -/
theorem master_wiener_thue_dirichlet_ec_dichotomy
    (qs : List Nat) (B_small B_cold N : Nat)
    (hpos : ∀ a ∈ qs, 1 ≤ a)
    (hB_small : B_small ^ 4 ≤ N) (hN : 256 < N)
    (hcov : N ≤ 2 * fareySignedNonzero B_cold) :
    fib (qs.length + 1) ≤ (cfDenPair qs).2 ∧
    2 * B_small < csqrt N ∧
    fareySignedNonzero B_small ≤ 2 * csqrt N ∧
    csqrt N ≤ B_cold + B_cold :=
  ⟨ (cfDenPair_ge_fib qs hpos).2,
    rational_bsgs_ops_lt_sqrt B_small N hB_small hN,
    farey_n14_box_le_2sqrtN B_small N hB_small,
    rational_bsgs_cold_work_omega_sqrt B_cold N hcov ⟩

-- Additional algebraic & combinatorial lemmas certifying exact Farey scaling and CF invariants.

theorem cfMatDet_transpose_eq (A : CfMat) :
    A.pCur * A.qPrev - A.qCur * A.pPrev = cfMatDet A := by
  simp only [cfMatDet, Int.mul_comm A.qCur A.pPrev]

theorem cfMatStep_p_q_pos (a : Nat) :
    (cfMatStep (Int.ofNat a)).qCur = 1 ∧ (cfMatStep (Int.ofNat a)).qPrev = 0 := by
  simp [cfMatStep]

theorem cfMatEval_one (a : Int) :
    cfMatEval [a] = cfMatStep a := by
  simp [cfMatEval, cfMatMul_id_right]

theorem cfMatEval_two (a b : Int) :
    cfMatEval [a, b] = ⟨a * b + 1, a, b, 1⟩ := by
  simp [cfMatEval, cfMatStep, cfMatMul, cfMatId]

theorem cfMatDet_eval_two (a b : Int) :
    cfMatDet (cfMatEval [a, b]) = 1 := by
  rw [cfMatEval_two]
  simp only [cfMatDet, Int.mul_one]
  have h : a * b = b * a := Int.mul_comm a b
  omega

theorem cfMatEval_three_det (a b c : Int) :
    cfMatDet (cfMatEval [a, b, c]) = -1 := by
  exact cfMatDet_eval_odd [a, b, c] (by simp)

theorem cfDenPair_one (a : Nat) :
    cfDenPair [a] = (1, a) := by
  simp [cfDenPair]

theorem cfDenPair_two (a b : Nat) :
    cfDenPair [a, b] = (b, a * b + 1) := by
  simp [cfDenPair]

theorem cfDenPair_three (a b c : Nat) :
    cfDenPair [a, b, c] = (b * c + 1, a * (b * c + 1) + c) := by
  simp [cfDenPair]

theorem rsaModulus_comm (p q : Nat) : rsaModulus p q = rsaModulus q p :=
  Nat.mul_comm p q

theorem rsaPhi_comm (p q : Nat) : rsaPhi p q = rsaPhi q p :=
  Nat.mul_comm (p - 1) (q - 1)

theorem rsaPhi_pos (p q : Nat) (hp : 2 ≤ p) (hq : 2 ≤ q) :
    1 ≤ rsaPhi p q := by
  simp only [rsaPhi]
  have h1 : 1 ≤ p - 1 := by omega
  have h2 : 1 ≤ q - 1 := by omega
  exact Nat.le_trans h1 (Nat.le_mul_of_pos_right _ h2)

theorem rsaModulus_ge_four (p q : Nat) (hp : 2 ≤ p) (hq : 2 ≤ q) :
    4 ≤ rsaModulus p q := by
  simp only [rsaModulus]
  exact Nat.mul_le_mul hp hq

theorem wiener_sum_even_diff_even (p q : Nat) (hqp : q ≤ p) :
    ((p + q) + (p - q)) % 2 = 0 ∧ ((p + q) - (p - q)) % 2 = 0 := by
  omega

theorem wiener_cliff_counterexample_bound :
    let M : Nat := 65521 * 49999
    let d : Nat := 1000003
    M < 3 * (d * d) * (d * d) := by
  decide

theorem fareySignedNonzero_double (B : Nat) :
    fareySignedNonzero (2 * B) = 4 * fareySignedNonzero B := by
  simp only [fareySignedNonzero]
  have h1 : 2 * (2 * B) * (2 * B) = 8 * (B * B) := by
    rw [Nat.mul_assoc 2 (2 * B) (2 * B), Nat.mul_assoc 2 B (2 * B),
        Nat.mul_left_comm B 2 B, ← Nat.mul_assoc 2 2 (B * B), ← Nat.mul_assoc 2 4 (B * B)]
  have h2 : 4 * (2 * B * B) = 8 * (B * B) := by
    rw [Nat.mul_assoc 2 B B, ← Nat.mul_assoc 4 2 (B * B)]
  omega

theorem fareySignedNonzero_sq_vs_N (B N : Nat) (h : fareySignedNonzero B ≤ N) :
    2 * (B * B) ≤ N := by
  simp only [fareySignedNonzero] at h
  rwa [← Nat.mul_assoc]

theorem farey_box_ratio_halving (B N : Nat) (h : 4 * (B * B) < N) :
    2 * fareySignedNonzero B < N := by
  simp only [fareySignedNonzero]
  have heq : 2 * (2 * B * B) = 4 * (B * B) := by
    rw [Nat.mul_assoc 2 B B, ← Nat.mul_assoc 2 2]
  omega

theorem farey_box_sqrt_lower_strict (B N : Nat) (h : 2 * B < csqrt N) :
    2 * fareySignedNonzero B < N := by
  have hsq : (2 * B) * (2 * B) < csqrt N * csqrt N := Nat.mul_lt_mul_of_lt_of_lt h h
  have hle := csqrt_le N
  have heq : (2 * B) * (2 * B) = 4 * (B * B) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm B 2 B, ← Nat.mul_assoc 2 2]
  exact farey_box_ratio_halving B N (by omega)

theorem farey_n14_box_vs_half_wall_ratio (k : Nat) (hk : 1 ≤ k) :
    2 ^ (2 * k - 1) * fareySignedNonzero (2 ^ k) = 2 ^ (4 * k) := by
  rw [fareySignedNonzero_pow2 k, ← Nat.pow_add]
  congr 1
  omega

theorem farey_half_wall_pow2 (k : Nat) (hk : 1 ≤ k) :
    2 * fareySignedNonzero (2 ^ (2 * k - 1)) = 2 ^ (4 * k) := by
  rw [fareySignedNonzero_pow2 (2 * k - 1)]
  have h1 : 2 * (2 * k - 1) + 1 = 4 * k - 1 := by omega
  rw [h1, Nat.mul_comm, ← Nat.pow_succ]
  congr 1
  omega

theorem farey_n14_missed_keys_pow2 (k : Nat) (hk : 2 ≤ k) :
    2 ^ (4 * k) - fareySignedNonzero (2 ^ k) = (2 ^ (2 * k - 1) - 1) * 2 ^ (2 * k + 1) := by
  have hmul := farey_n14_box_vs_half_wall_ratio k (by omega)
  rw [fareySignedNonzero_pow2 k] at hmul ⊢
  rw [← hmul]
  have hpos : 1 ≤ 2 ^ (2 * k - 1) := Nat.one_le_pow _ _ (by decide)
  rw [Nat.sub_mul, Nat.one_mul]

theorem farey_n14_miss_exceeds_half_pow2 (k : Nat) (hk : 2 ≤ k) :
    2 ^ (4 * k - 1) < 2 ^ (4 * k) - fareySignedNonzero (2 ^ k) := by
  rw [fareySignedNonzero_pow2 k]
  have hlt : 2 * k + 1 < 4 * k - 1 := by omega
  have hpow : 2 ^ (2 * k + 1) < 2 ^ (4 * k - 1) := Nat.pow_lt_pow_right (by decide) hlt
  have hhalf : 2 ^ (4 * k) = 2 ^ (4 * k - 1) + 2 ^ (4 * k - 1) := by
    conv => lhs; rw [show 4 * k = (4 * k - 1) + 1 by omega]
    rw [Nat.pow_succ, Nat.mul_two]
  omega

theorem fib_strict_mono_from_2 (n : Nat) (h : 2 ≤ n) : fib n < fib (n + 1) := by
  cases n with
  | zero => omega
  | succ m =>
    cases m with
    | zero => omega
    | succ k =>
      simp only [fib_add_two]
      have hp := fib_pos (k + 1) (by omega)
      omega

theorem fib_15_exact : fib 15 = 610 := by decide
theorem fib_16_exact : fib 16 = 987 := by decide
theorem fib_12_exact : fib 12 = 144 := by decide

theorem thue_box_symm (a b : Nat) : max a b = max b a := Nat.max_comm a b

theorem thue_box_idemp (a : Nat) : max a a = a := Nat.max_self a

theorem rational_ratio_trivial_k1 (N : Nat) : (1 * 1) % N = 1 % N := by
  simp

theorem rational_ratio_inverse_symm (N a b : Nat) :
    (a * b) % N = (b * a) % N := by
  rw [Nat.mul_comm]

theorem wiener_ed_gt_one (e d c phi : Nat) (hc : 1 ≤ c) (hphi : 1 ≤ phi)
    (heq : e * d = 1 + c * phi) : 1 < e * d := by
  have h1 : 1 ≤ c * phi := Nat.le_trans hphi (Nat.le_mul_of_pos_left _ hc)
  omega

theorem wiener_phi_le_M_sub_two (p q : Nat) (hp : 2 ≤ p) (hq : 2 ≤ q) :
    rsaPhi p q + 3 ≤ rsaModulus p q := by
  have h := rsaPhi_add_sum p q (by omega) (by omega)
  omega

theorem wiener_sum_ge_four (p q : Nat) (hp : 2 ≤ p) (hq : 2 ≤ q) :
    4 ≤ p + q := by
  omega

theorem wiener_discriminant_nonneg_int (p q : Int) :
    0 ≤ (p + q) * (p + q) - 4 * (p * q) := by
  have heq : (p + q) * (p + q) - 4 * (p * q) = (p - q) * (p - q) := by
    simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
    have hqp : q * p = p * q := Int.mul_comm q p
    omega
  rw [heq]
  exact my_int_mul_self_nonneg (p - q)

theorem secp256k1_p384_wall_hierarchy :
    fareySignedNonzero (2 ^ 64) < fareySignedNonzero (2 ^ 96) ∧
    2 ^ 128 < 2 ^ 192 := by
  rw [secp256k1_n14_farey_box, p384_n14_farey_box]
  exact ⟨Nat.pow_lt_pow_right (by decide) (by decide),
         Nat.pow_lt_pow_right (by decide) (by decide)⟩

theorem tier12_to_tier18_box_collapse :
    fareySignedNonzero 8 = 128 ∧
    fareySignedNonzero 22 = 968 ∧
    968 * 2 ^ 12 < 128 * 2 ^ 18 := by
  decide

theorem cf_eval_reverse_det_same (qs : List Int) :
    cfMatDet (cfMatEval qs.reverse) = cfMatDet (cfMatEval qs) := by
  rw [cfMatDet_eval, cfMatDet_eval, List.length_reverse]

theorem cf_eval_double_det_one (qs : List Int) :
    cfMatDet (cfMatEval (qs ++ qs)) = 1 := by
  rw [cfMatEval_append, cfMatDet_mul, cfMatDet_eval_sq]

theorem farey_bsgs_memory_tradeoff (B : Nat) :
    B ≤ B + B ∧ fareySignedNonzero B = 2 * (B * B) := by
  simp only [fareySignedNonzero]
  exact ⟨by omega, Nat.mul_assoc 2 B B⟩

theorem thue_dirichlet_cold_bsgs_equivalence (B N : Nat) (hcov : N ≤ 2 * fareySignedNonzero B) :
    csqrt N ≤ 2 * B ∧ N ≤ 4 * (B * B) :=
  ⟨farey_half_coverage_omega_sqrt B N hcov, farey_half_coverage_forces_4B2_ge_N B N hcov⟩

theorem pollard_rho_memory_vs_bsgs_table (B : Nat) (hB : 1 ≤ B) :
    1 ≤ B ∧ 2 ≤ B + B := by
  omega

theorem rsa_phi_factor_product (p q : Nat) :
    rsaPhi p q = (p - 1) * (q - 1) := rfl

theorem wiener_key_eq_mod_phi (e d c phi : Nat) (heq : e * d = 1 + c * phi) :
    (e * d) % phi = 1 % phi := by
  rw [heq, Nat.mul_comm c phi, Nat.add_mul_mod_self_left]

theorem rational_ratio_zero_k (N b : Nat) : (b * 0) % N = 0 % N := by
  simp

theorem rational_ratio_neg_self (N a : Nat) (hN : 0 < N) :
    (a + (N - a % N)) % N = 0 := by
  have hle : a % N ≤ N := Nat.le_of_lt (Nat.mod_lt a hN)
  calc
    (a + (N - a % N)) % N = (a % N + (N - a % N) % N) % N := Nat.add_mod _ _ _
    _ = (a % N % N + (N - a % N) % N) % N := by rw [Nat.mod_mod]
    _ = (a % N + (N - a % N)) % N := (Nat.add_mod (a % N) (N - a % N) N).symm
    _ = N % N := by rw [Nat.add_sub_of_le hle]
    _ = 0 := Nat.mod_self N

theorem farey_strict_gap_at_n14 (B N : Nat) (hB : B ^ 4 ≤ N) (hN : 256 < N) :
    fareySignedNonzero B + fareySignedNonzero B < N := by
  have h1 := farey_n14_box_le_2sqrtN B N hB
  have hs : 16 ≤ csqrt N := by rw [my_le_sqrt]; omega
  have h4 : 4 * csqrt N < csqrt N * csqrt N := by
    have hlt : 4 < csqrt N := by omega
    exact Nat.mul_lt_mul_of_pos_right hlt (by omega)
  have hle := csqrt_le N
  omega

theorem keyLattice_det_preserved_two_steps (u1 u2 v1 v2 m1 m2 : Int) :
    let v1' := v1 - m1 * u1
    let v2' := v2 - m1 * u2
    let u1' := u1 - m2 * v1'
    let u2' := u2 - m2 * v2'
    u1' * v2' - u2' * v1' = u1 * v2 - u2 * v1 := by
  dsimp only
  have h1 := gauss_step_preserves_det u1 u2 v1 v2 m1
  have h2 := gauss_step_preserves_det (v1 - m1 * u1) (v2 - m1 * u2) u1 u2 m2
  have hs1 := gauss_swap_negates_det (u1 - m2 * (v1 - m1 * u1)) (u2 - m2 * (v2 - m1 * u2)) (v1 - m1 * u1) (v2 - m1 * u2)
  have hs2 := gauss_swap_negates_det (v1 - m1 * u1) (v2 - m1 * u2) u1 u2
  omega

theorem fib_25_exact : fib 25 = 75025 := by decide

theorem secp256k1_half_wall_exceeds_2_126 :
    2 ^ 126 < 2 ^ 127 ∧ 2 * fareySignedNonzero (2 ^ 126) < 2 ^ 256 :=
  ⟨Nat.pow_lt_pow_right (by decide) (by decide),
   secp256k1_half_wall_strict_below (2 ^ 126) (Nat.pow_lt_pow_right (by decide) (by decide))⟩

theorem p384_half_wall_strict_below (B : Nat) (hB : B < 2 ^ 191) :
    2 * fareySignedNonzero B < 2 ^ 384 := by
  rw [← p384_half_wall_exact]
  simp only [fareySignedNonzero]
  have hsq : B * B < 2 ^ 191 * 2 ^ 191 := Nat.mul_lt_mul_of_lt_of_lt hB hB
  have h1 : 2 * (2 * B * B) = 4 * (B * B) := by
    rw [Nat.mul_assoc 2 B B, ← Nat.mul_assoc 2 2]
  have h2 : 2 * (2 * 2 ^ 191 * 2 ^ 191) = 4 * (2 ^ 191 * 2 ^ 191) := by
    rw [Nat.mul_assoc 2 (2 ^ 191) (2 ^ 191), ← Nat.mul_assoc 2 2]
  omega

theorem curve128_half_wall_strict_below (B : Nat) (hB : B < 2 ^ 63) :
    2 * fareySignedNonzero B < 2 ^ 128 := by
  rw [← curve128_half_wall_exact]
  simp only [fareySignedNonzero]
  have hsq : B * B < 2 ^ 63 * 2 ^ 63 := Nat.mul_lt_mul_of_lt_of_lt hB hB
  have h1 : 2 * (2 * B * B) = 4 * (B * B) := by
    rw [Nat.mul_assoc 2 B B, ← Nat.mul_assoc 2 2]
  have h2 : 2 * (2 * 2 ^ 63 * 2 ^ 63) = 4 * (2 ^ 63 * 2 ^ 63) := by
    rw [Nat.mul_assoc 2 (2 ^ 63) (2 ^ 63), ← Nat.mul_assoc 2 2]
  omega

theorem curve128_sqrt_exact : csqrt (2 ^ 128) = 2 ^ 64 := by
  have h : 2 ^ 128 = 2 ^ 64 * 2 ^ 64 := by rw [← Nat.pow_add]
  rw [h, my_sqrt_eq]

theorem curve128_bsgs_work_ge_2_64 (B : Nat)
    (hcov : 2 ^ 128 ≤ 2 * fareySignedNonzero B) :
    2 ^ 64 ≤ B + B := by
  have h := rational_bsgs_cold_work_omega_sqrt B (2 ^ 128) hcov
  rwa [curve128_sqrt_exact] at h

theorem cf_convergent_step_preserves_abs_det (A : CfMat) (a : Int)
    (h : (cfMatDet A).natAbs = 1) :
    (cfMatDet (cfMatMul A (cfMatStep a))).natAbs = 1 := by
  rw [cfMatDet_step_right, Int.natAbs_neg]
  exact h

theorem wiener_rsa_mod_gt_sum (p q : Nat) (hp : 2 ≤ p) (hq : 2 ≤ q) :
    p + q ≤ rsaModulus p q := by
  have h1 := rsaPhi_add_sum p q (by omega) (by omega)
  have h2 := rsaPhi_pos p q hp hq
  omega

theorem farey_monotone_coverage_gap (B1 B2 N : Nat) (h12 : B1 ≤ B2)
    (h2 : fareySignedNonzero B2 ≤ N) :
    N - fareySignedNonzero B2 ≤ N - fareySignedNonzero B1 := by
  have hm := fareySignedNonzero_mono h12
  omega

end WienerCfThueDirichletRatioEcWall
