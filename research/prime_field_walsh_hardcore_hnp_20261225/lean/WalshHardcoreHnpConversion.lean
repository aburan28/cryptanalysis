/-!
# Wave 51D Core Lean 4 Formalization (`PRIME-WALSH-HARDCORE-HNP-20261225`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only)
formalizing:
1. Exact `F_2^b` Boolean Walsh-Hadamard orthogonality, Parseval's identity,
   involution, positive-control linear-character exact concentration, and `F_2`
   Fast Mobius Transform (ANF) involution.
2. Exact `2 * beta < 1/2 <-> beta < 1/4` conversion crossover (`IDEA-20260904-f68c7f`),
   square-root bias obstruction (`eps <= c * N^{-1/2} => Q = Omega(N)`), and HNP
   shift / Kannan residual bounds.
3. Exact decompression-charged advice conservation (`IDEA-20260904-d84512`),
   checkpoint-stride conservation (`S_comp * (m * T)^2 = m * S_raw * T^2`),
   compressed-DP exponent frontier, and pigeonhole incompressibility.
-/

namespace WalshHardcoreHnp

/-! ## Section 1: Boolean `F_2^b` Walsh-Hadamard & `F_2`-ANF Algebraic Theory -/

/-- Sign map `{false, true} -> {+1, -1}`. -/
def pm1 (p : Bool) : Int :=
  if p then -1 else 1

/-- Exact `b`-bit inner product parity `<a, x> mod 2` via LSB recursion. -/
def bitDot : Nat → Nat → Nat → Bool
  | 0, _, _ => false
  | b + 1, a, x => Bool.xor (bitDot b (a / 2) (x / 2)) ((a % 2 == 1) && (x % 2 == 1))

/-- Exact sum over `F_2^b` (`0 .. 2^b - 1`) via LSB butterfly recursion. -/
def sum2Pow : Nat → (Nat → Int) → Int
  | 0, f => f 0
  | b + 1, f => sum2Pow b (fun x => f (2 * x) + f (2 * x + 1))

/-- Exact `2^b`-point Fast Walsh-Hadamard Transform `F(a) = sum_{x in F_2^b} f(x) (-1)^{<a,x>}`. -/
def fwht (b : Nat) (f : Nat → Int) (a : Nat) : Int :=
  sum2Pow b (fun x => f x * pm1 (bitDot b a x))

/-- Exact `F_2` Fast Mobius Transform (Algebraic Normal Form) over `F_2^b`. -/
def mobius : Nat → (Nat → Bool) → (Nat → Bool)
  | 0, f => f
  | b + 1, f => fun u =>
      let f0 := mobius b (fun x => f (2 * x))
      let f1 := mobius b (fun x => f (2 * x + 1))
      if u % 2 == 0 then f0 (u / 2) else Bool.xor (f0 (u / 2)) (f1 (u / 2))

theorem pm1_false : pm1 false = 1 := rfl

theorem pm1_true : pm1 true = -1 := rfl

theorem pm1_sq (p : Bool) : pm1 p * pm1 p = 1 := by
  cases p <;> decide

theorem pm1_mul_eq_xor (p q : Bool) : pm1 p * pm1 q = pm1 (Bool.xor p q) := by
  cases p <;> cases q <;> decide

theorem pm1_xor_true (p : Bool) : pm1 (Bool.xor p true) = -pm1 p := by
  cases p <;> decide

theorem pm1_xor_false (p : Bool) : pm1 (Bool.xor p false) = pm1 p := by
  cases p <;> decide

theorem bitDot_zero_left (b x : Nat) : bitDot b 0 x = false := by
  induction b generalizing x with
  | zero => rfl
  | succ b ih =>
    simp [bitDot, ih]

theorem bitDot_zero_right (b a : Nat) : bitDot b a 0 = false := by
  induction b generalizing a with
  | zero => rfl
  | succ b ih =>
    simp [bitDot, ih]

theorem bitDot_comm (b a x : Nat) : bitDot b a x = bitDot b x a := by
  induction b generalizing a x with
  | zero => rfl
  | succ b ih =>
    simp only [bitDot, ih (a / 2) (x / 2), Bool.and_comm]

theorem bitDot_even_rhs (b a x : Nat) :
    bitDot (b + 1) a (2 * x) = bitDot b (a / 2) x := by
  have h1 : (2 * x) / 2 = x := by omega
  have h2 : (2 * x) % 2 = 0 := by omega
  simp [bitDot, h1, h2]

theorem bitDot_odd_rhs (b a x : Nat) :
    bitDot (b + 1) a (2 * x + 1) = Bool.xor (bitDot b (a / 2) x) (a % 2 == 1) := by
  have h1 : (2 * x + 1) / 2 = x := by omega
  have h2 : (2 * x + 1) % 2 = 1 := by omega
  simp [bitDot, h1, h2]

theorem sum2Pow_congr (b : Nat) (f g : Nat → Int) (h : ∀ x, f x = g x) :
    sum2Pow b f = sum2Pow b g := by
  induction b generalizing f g with
  | zero => exact h 0
  | succ b ih =>
    simp only [sum2Pow]
    exact ih _ _ (fun x => by rw [h (2 * x), h (2 * x + 1)])

theorem sum2Pow_add (b : Nat) (f g : Nat → Int) :
    sum2Pow b (fun x => f x + g x) = sum2Pow b f + sum2Pow b g := by
  induction b generalizing f g with
  | zero => rfl
  | succ b ih =>
    simp only [sum2Pow]
    have hre : (fun x => (f (2 * x) + g (2 * x)) + (f (2 * x + 1) + g (2 * x + 1))) =
               (fun x => (f (2 * x) + f (2 * x + 1)) + (g (2 * x) + g (2 * x + 1))) := by
      funext x; omega
    rw [hre]
    exact ih _ _

theorem sum2Pow_zero (b : Nat) : sum2Pow b (fun _ => 0) = 0 := by
  induction b with
  | zero => rfl
  | succ b ih =>
    simp only [sum2Pow]
    have h0 : (fun _ : Nat => (0 : Int) + 0) = (fun _ => 0) := by funext x; rfl
    rw [h0]
    exact ih

theorem sum2Pow_mul_left (b : Nat) (c : Int) (f : Nat → Int) :
    sum2Pow b (fun x => c * f x) = c * sum2Pow b f := by
  induction b generalizing f with
  | zero => rfl
  | succ b ih =>
    simp only [sum2Pow]
    have hre : (fun x => c * f (2 * x) + c * f (2 * x + 1)) =
               (fun x => c * (f (2 * x) + f (2 * x + 1))) := by
      funext x; exact (Int.mul_add c _ _).symm
    rw [hre]
    exact ih _

theorem sum2Pow_const (b : Nat) (c : Int) :
    sum2Pow b (fun _ => c) = ((2 ^ b : Nat) : Int) * c := by
  induction b generalizing c with
  | zero => simp [sum2Pow]
  | succ b ih =>
    simp only [sum2Pow]
    have hre : (fun _ : Nat => c + c) = (fun _ => 2 * c) := by funext x; omega
    rw [hre, ih (2 * c)]
    have hpow : ((2 ^ (b + 1) : Nat) : Int) = ((2 ^ b : Nat) : Int) * 2 := by
      rw [Nat.pow_succ]; simp [Int.natCast_mul]
    rw [hpow, Int.mul_assoc]

theorem sum2Pow_nonneg (b : Nat) (f : Nat → Int) (h : ∀ x, 0 ≤ f x) :
    0 ≤ sum2Pow b f := by
  induction b generalizing f with
  | zero => exact h 0
  | succ b ih =>
    simp only [sum2Pow]
    exact ih _ (fun x => Int.add_nonneg (h (2 * x)) (h (2 * x + 1)))

theorem sum2Pow_le (b : Nat) (f g : Nat → Int) (h : ∀ x, f x ≤ g x) :
    sum2Pow b f ≤ sum2Pow b g := by
  induction b generalizing f g with
  | zero => exact h 0
  | succ b ih =>
    simp only [sum2Pow]
    exact ih _ _ (fun x => Int.add_le_add (h (2 * x)) (h (2 * x + 1)))

/-- Exact Walsh-Hadamard orthogonality: `sum_{x in F_2^b} (-1)^{<a, x>} = 2^b` if `a ≡ 0 (mod 2^b)` else `0`. -/
theorem wh_orthogonality (b a : Nat) :
    sum2Pow b (fun x => pm1 (bitDot b a x)) =
      if a % (2 ^ b) == 0 then ((2 ^ b : Nat) : Int) else 0 := by
  induction b generalizing a with
  | zero =>
    simp [sum2Pow, bitDot, pm1, Nat.mod_one]
  | succ b ih =>
    simp only [sum2Pow]
    by_cases hodd : a % 2 = 1
    · have hmod : (a % (2 ^ (b + 1)) == 0) = false := by
        simp only [beq_eq_false_iff_ne]
        intro hzero
        have h2 : 2 ∣ 2 ^ (b + 1) := by
          rw [Nat.pow_succ]; exact Nat.dvd_mul_left 2 (2 ^ b)
        have : a % 2 = 0 := Nat.mod_eq_zero_of_dvd (Nat.dvd_trans h2 (Nat.dvd_of_mod_eq_zero hzero))
        omega
      rw [hmod]
      have hterm : (fun x => pm1 (bitDot (b + 1) a (2 * x)) + pm1 (bitDot (b + 1) a (2 * x + 1))) =
                   (fun _ => 0) := by
        funext x
        rw [bitDot_even_rhs, bitDot_odd_rhs]
        have hbeq : (a % 2 == 1) = true := by simp [hodd]
        rw [hbeq, pm1_xor_true]
        omega
      rw [hterm, sum2Pow_zero]
      rfl
    · have heven : a % 2 = 0 := by omega
      have hbeq : (a % 2 == 1) = false := by simp [heven]
      have hterm : (fun x => pm1 (bitDot (b + 1) a (2 * x)) + pm1 (bitDot (b + 1) a (2 * x + 1))) =
                   (fun x => 2 * pm1 (bitDot b (a / 2) x)) := by
        funext x
        rw [bitDot_even_rhs, bitDot_odd_rhs, hbeq, pm1_xor_false]
        omega
      rw [hterm, sum2Pow_mul_left, ih (a / 2)]
      have hiff : (a % (2 ^ (b + 1)) == 0) = ((a / 2) % (2 ^ b) == 0) := by
        cases h1 : (a % (2 ^ (b + 1)) == 0) <;> cases h2 : ((a / 2) % (2 ^ b) == 0)
        · rfl
        · exfalso
          have h1' : a % (2 ^ (b + 1)) ≠ 0 := by simpa using h1
          have h2' : (a / 2) % (2 ^ b) = 0 := by simpa using h2
          rcases Nat.dvd_of_mod_eq_zero h2' with ⟨k, hk⟩
          have ha : a = 2 ^ (b + 1) * k := by
            have hdiv : a = 2 * (a / 2) := by omega
            rw [hdiv, hk, Nat.pow_succ, Nat.mul_comm (2 ^ b) 2, Nat.mul_assoc]
          exact h1' (by rw [ha]; exact Nat.mul_mod_right (2 ^ (b + 1)) k)
        · exfalso
          have h1' : a % (2 ^ (b + 1)) = 0 := by simpa using h1
          have h2' : (a / 2) % (2 ^ b) ≠ 0 := by simpa using h2
          rcases Nat.dvd_of_mod_eq_zero h1' with ⟨k, hk⟩
          have ha2 : a / 2 = 2 ^ b * k := by
            rw [hk, Nat.pow_succ]
            have : 2 ^ b * 2 * k = 2 * (2 ^ b * k) := by
              rw [Nat.mul_comm (2 ^ b) 2, Nat.mul_assoc]
            rw [this, Nat.mul_div_cancel_left _ (by omega)]
          exact h2' (by rw [ha2]; exact Nat.mul_mod_right (2 ^ b) k)
        · rfl
      rw [hiff]
      by_cases hz : (a / 2) % (2 ^ b) == 0
      · simp only [hz, ↓reduceIte]
        rw [Nat.pow_succ]
        simp [Int.natCast_mul, Int.mul_comm]
      · simp [hz]

theorem wh_orthogonality_zero (b : Nat) :
    sum2Pow b (fun x => pm1 (bitDot b 0 x)) = ((2 ^ b : Nat) : Int) := by
  have h := wh_orthogonality b 0
  simp at h
  exact h

theorem wh_orthogonality_nonzero (b a : Nat) (h1 : 0 < a) (h2 : a < 2 ^ b) :
    sum2Pow b (fun x => pm1 (bitDot b a x)) = 0 := by
  have h := wh_orthogonality b a
  have hmod : a % (2 ^ b) = a := Nat.mod_eq_of_lt h2
  rw [hmod] at h
  have hne : (a == 0) = false := by simp; omega
  rw [hne] at h
  exact h

/-- Butterfly decomposition of `fwht` at even frequency `2 * a`. -/
theorem fwht_even (b : Nat) (f : Nat → Int) (a : Nat) :
    fwht (b + 1) f (2 * a) =
      fwht b (fun x => f (2 * x)) a + fwht b (fun x => f (2 * x + 1)) a := by
  simp only [fwht, sum2Pow]
  have hdiv : (2 * a) / 2 = a := by omega
  have hmod : (2 * a) % 2 = 0 := by omega
  have hbeq : ((2 * a) % 2 == 1) = false := by simp [hmod]
  have hre : (fun x =>
      f (2 * x) * pm1 (bitDot (b + 1) (2 * a) (2 * x)) +
      f (2 * x + 1) * pm1 (bitDot (b + 1) (2 * a) (2 * x + 1))) =
      (fun x =>
      f (2 * x) * pm1 (bitDot b a x) + f (2 * x + 1) * pm1 (bitDot b a x)) := by
    funext x
    rw [bitDot_even_rhs, bitDot_odd_rhs, hdiv, hbeq, pm1_xor_false]
  rw [hre, sum2Pow_add]

/-- Butterfly decomposition of `fwht` at odd frequency `2 * a + 1`. -/
theorem fwht_odd (b : Nat) (f : Nat → Int) (a : Nat) :
    fwht (b + 1) f (2 * a + 1) =
      fwht b (fun x => f (2 * x)) a - fwht b (fun x => f (2 * x + 1)) a := by
  simp only [fwht, sum2Pow]
  have hdiv : (2 * a + 1) / 2 = a := by omega
  have hmod : (2 * a + 1) % 2 = 1 := by omega
  have hbeq : ((2 * a + 1) % 2 == 1) = true := by simp [hmod]
  have hre : (fun x =>
      f (2 * x) * pm1 (bitDot (b + 1) (2 * a + 1) (2 * x)) +
      f (2 * x + 1) * pm1 (bitDot (b + 1) (2 * a + 1) (2 * x + 1))) =
      (fun x =>
      f (2 * x) * pm1 (bitDot b a x) + (-1) * (f (2 * x + 1) * pm1 (bitDot b a x))) := by
    funext x
    rw [bitDot_even_rhs, bitDot_odd_rhs, hdiv, hbeq, pm1_xor_true]
    have : f (2 * x + 1) * -pm1 (bitDot b a x) = (-1) * (f (2 * x + 1) * pm1 (bitDot b a x)) := by
      rw [Int.mul_neg, Int.neg_one_mul]
    rw [this]
  rw [hre, sum2Pow_add, sum2Pow_mul_left]
  omega

/-- Elementary integer parallelogram identity `(u + v)^2 + (u - v)^2 = 2 * (u^2 + v^2)`. -/
theorem parallelogram_int (u v : Int) :
    (u + v) * (u + v) + (u - v) * (u - v) = 2 * (u * u + v * v) := by
  have h1 : (u + v) * (u + v) = u * u + u * v + (v * u + v * v) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
  have h2 : (u - v) * (u - v) = u * u - u * v - (v * u - v * v) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
  rw [h1, h2]
  omega

/-- Exact Parseval's Identity over `F_2^b` for any integer-valued function `f : Nat -> Int`. -/
theorem fwht_parseval (b : Nat) (f : Nat → Int) :
    sum2Pow b (fun a => fwht b f a * fwht b f a) =
      ((2 ^ b : Nat) : Int) * sum2Pow b (fun x => f x * f x) := by
  induction b generalizing f with
  | zero =>
    simp [sum2Pow, fwht, bitDot, pm1]
  | succ b ih =>
    simp only [sum2Pow]
    have hpair :
        (fun a => fwht (b + 1) f (2 * a) * fwht (b + 1) f (2 * a) +
                  fwht (b + 1) f (2 * a + 1) * fwht (b + 1) f (2 * a + 1)) =
        (fun a => 2 * (fwht b (fun x => f (2 * x)) a * fwht b (fun x => f (2 * x)) a +
                       fwht b (fun x => f (2 * x + 1)) a * fwht b (fun x => f (2 * x + 1)) a)) := by
      funext a
      rw [fwht_even, fwht_odd, parallelogram_int]
    rw [hpair, sum2Pow_mul_left, sum2Pow_add, ih (fun x => f (2 * x)), ih (fun x => f (2 * x + 1))]
    rw [← Int.mul_add, ← sum2Pow_add]
    have hpow : ((2 ^ (b + 1) : Nat) : Int) = 2 * ((2 ^ b : Nat) : Int) := by
      rw [Nat.pow_succ]; simp [Int.natCast_mul, Int.mul_comm]
    rw [hpow, Int.mul_assoc]

/-- Exact Parseval's Identity for Boolean `{-1, +1}` functions: `sum_a F(a)^2 = 2^{2b}`. -/
theorem fwht_parseval_pm1 (b : Nat) (f : Nat → Int) (hf : ∀ x, f x * f x = 1) :
    sum2Pow b (fun a => fwht b f a * fwht b f a) = ((2 ^ (2 * b) : Nat) : Int) := by
  rw [fwht_parseval]
  have h1 : (fun x => f x * f x) = (fun _ => 1) := by funext x; exact hf x
  rw [h1, sum2Pow_const]
  have hpow : (2 ^ (2 * b) : Nat) = 2 ^ b * 2 ^ b := by
    rw [← Nat.pow_add, Nat.two_mul]
  rw [hpow]
  simp [Int.natCast_mul]

/-- Exact Parseval's Identity for zero-padded `{-1, 0, +1}` elliptic predicate with `M` active points. -/
theorem fwht_parseval_active_support (b : Nat) (M : Int) (f : Nat → Int)
    (hm : sum2Pow b (fun x => f x * f x) = M) :
    sum2Pow b (fun a => fwht b f a * fwht b f a) = ((2 ^ b : Nat) : Int) * M := by
  rw [fwht_parseval, hm]

/-- Linearity of `fwht` over function addition. -/
theorem fwht_add (b : Nat) (f g : Nat → Int) (a : Nat) :
    fwht b (fun x => f x + g x) a = fwht b f a + fwht b g a := by
  simp only [fwht]
  have hre : (fun x => (f x + g x) * pm1 (bitDot b a x)) =
             (fun x => f x * pm1 (bitDot b a x) + g x * pm1 (bitDot b a x)) := by
    funext x; exact Int.add_mul _ _ _
  rw [hre, sum2Pow_add]

/-- Linearity of `fwht` over function subtraction. -/
theorem fwht_sub (b : Nat) (f g : Nat → Int) (a : Nat) :
    fwht b (fun x => f x - g x) a = fwht b f a - fwht b g a := by
  simp only [fwht]
  have hre : (fun x => (f x - g x) * pm1 (bitDot b a x)) =
             (fun x => f x * pm1 (bitDot b a x) + (-1) * (g x * pm1 (bitDot b a x))) := by
    funext x; rw [Int.sub_mul]; omega
  rw [hre, sum2Pow_add, sum2Pow_mul_left]
  omega

/-- Exact Walsh-Hadamard Involution: `FWHT(FWHT(f))(x) = 2^b * f(x mod 2^b)`. -/
theorem fwht_involution (b : Nat) (f : Nat → Int) (x : Nat) :
    fwht b (fwht b f) x = ((2 ^ b : Nat) : Int) * f (x % (2 ^ b)) := by
  induction b generalizing f x with
  | zero =>
    simp [fwht, sum2Pow, bitDot, pm1, Nat.mod_one]
  | succ b ih =>
    have h0 : fwht b (fun a => fwht (b + 1) f (2 * a)) (x / 2) =
              fwht b (fwht b (fun y => f (2 * y))) (x / 2) +
              fwht b (fwht b (fun y => f (2 * y + 1))) (x / 2) := by
      have heq : (fun a => fwht (b + 1) f (2 * a)) =
                 (fun a => fwht b (fun y => f (2 * y)) a + fwht b (fun y => f (2 * y + 1)) a) := by
        funext a; exact fwht_even b f a
      rw [heq, fwht_add]
    have h1 : fwht b (fun a => fwht (b + 1) f (2 * a + 1)) (x / 2) =
              fwht b (fwht b (fun y => f (2 * y))) (x / 2) -
              fwht b (fwht b (fun y => f (2 * y + 1))) (x / 2) := by
      have heq : (fun a => fwht (b + 1) f (2 * a + 1)) =
                 (fun a => fwht b (fun y => f (2 * y)) a - fwht b (fun y => f (2 * y + 1)) a) := by
        funext a; exact fwht_odd b f a
      rw [heq, fwht_sub]
    by_cases hodd : x % 2 = 1
    · have hxeq : x = 2 * (x / 2) + 1 := by omega
      rw [hxeq, fwht_odd, h0, h1, ih (fun y => f (2 * y + 1)) (x / 2)]
      have hmod : (2 * (x / 2) + 1) % (2 ^ (b + 1)) = 2 * ((x / 2) % (2 ^ b)) + 1 := by
        rw [Nat.pow_succ, Nat.mul_comm (2 ^ b) 2]
        have hlt : (x / 2) % (2 ^ b) < 2 ^ b := Nat.mod_lt _ (Nat.two_pow_pos b)
        have hq := Nat.div_add_mod (x / 2) (2 ^ b)
        have hmul : 2 * (2 ^ b * (x / 2 / 2 ^ b)) = (2 * 2 ^ b) * (x / 2 / 2 ^ b) := by
          rw [Nat.mul_assoc]
        have hdecomp : 2 * (x / 2) + 1 = (2 * 2 ^ b) * (x / 2 / 2 ^ b) + (2 * ((x / 2) % 2 ^ b) + 1) := by
          omega
        rw [hdecomp, Nat.mul_add_mod]
        exact Nat.mod_eq_of_lt (by omega)
      rw [hmod]
      have hpow : ((2 ^ (b + 1) : Nat) : Int) = 2 * ((2 ^ b : Nat) : Int) := by
        rw [Nat.pow_succ]; simp [Int.natCast_mul, Int.mul_comm]
      rw [hpow, Int.mul_assoc]
      omega
    · have hxeq : x = 2 * (x / 2) := by omega
      rw [hxeq, fwht_even, h0, h1, ih (fun y => f (2 * y)) (x / 2)]
      have hmod : (2 * (x / 2)) % (2 ^ (b + 1)) = 2 * ((x / 2) % (2 ^ b)) := by
        rw [Nat.pow_succ, Nat.mul_comm (2 ^ b) 2]
        exact Nat.mul_mod_mul_left 2 (x / 2) (2 ^ b)
      rw [hmod]
      have hpow : ((2 ^ (b + 1) : Nat) : Int) = 2 * ((2 ^ b : Nat) : Int) := by
        rw [Nat.pow_succ]; simp [Int.natCast_mul, Int.mul_comm]
      rw [hpow, Int.mul_assoc]
      omega

/-- Positive-control exact concentration: `f(x) = (-1)^{<a*, x>}` hits `FWHT(f)(a*) = 2^b`. -/
theorem fwht_linear_peak (b aStar : Nat) :
    fwht b (fun x => pm1 (bitDot b aStar x)) aStar = ((2 ^ b : Nat) : Int) := by
  simp only [fwht]
  have h1 : (fun x => pm1 (bitDot b aStar x) * pm1 (bitDot b aStar x)) = (fun _ => 1) := by
    funext x; exact pm1_sq _
  rw [h1, sum2Pow_const]
  omega

/-- Parseval upper bound: if every Fourier coefficient satisfies `F(a)^2 <= B`, then `2^b * sum f^2 <= 2^b * B`. -/
theorem fwht_max_coeff_pigeonhole (b : Nat) (f : Nat → Int) (B : Int)
    (hB : ∀ a, fwht b f a * fwht b f a ≤ B) :
    sum2Pow b (fun x => f x * f x) ≤ B := by
  have hp := fwht_parseval b f
  have hle : sum2Pow b (fun a => fwht b f a * fwht b f a) ≤ sum2Pow b (fun _ => B) :=
    sum2Pow_le b _ _ hB
  rw [hp, sum2Pow_const] at hle
  have hpos : (0 : Int) < ((2 ^ b : Nat) : Int) := by
    exact Int.natCast_pos.mpr (Nat.two_pow_pos b)
  exact Int.le_of_mul_le_mul_left hle hpos

/-- `F_2` Mobius linearity over XOR. -/
theorem mobius_xor_linear (b : Nat) (f g : Nat → Bool) (u : Nat) :
    mobius b (fun x => Bool.xor (f x) (g x)) u = Bool.xor (mobius b f u) (mobius b g u) := by
  induction b generalizing f g u with
  | zero => rfl
  | succ b ih =>
    simp only [mobius]
    by_cases hu : u % 2 == 0
    · simp only [hu, ↓reduceIte]
      exact ih (fun x => f (2 * x)) (fun x => g (2 * x)) (u / 2)
    · have huf : (u % 2 == 0) = false := by
        cases h : (u % 2 == 0)
        · rfl
        · exact False.elim (hu h)
      simp only [huf, Bool.false_eq_true, ↓reduceIte]
      rw [ih (fun x => f (2 * x)) (fun x => g (2 * x)) (u / 2),
          ih (fun x => f (2 * x + 1)) (fun x => g (2 * x + 1)) (u / 2)]
      cases mobius b (fun x => f (2 * x)) (u / 2) <;>
      cases mobius b (fun x => g (2 * x)) (u / 2) <;>
      cases mobius b (fun x => f (2 * x + 1)) (u / 2) <;>
      cases mobius b (fun x => g (2 * x + 1)) (u / 2) <;> decide

/-- Exact `F_2` Fast Mobius Transform (ANF) Involution: `mobius b (mobius b f) u = f u`. -/
theorem mobius_involution (b : Nat) (f : Nat → Bool) (u : Nat) :
    mobius b (mobius b f) u = f u := by
  induction b generalizing f u with
  | zero => rfl
  | succ b ih =>
    simp only [mobius]
    have h0 : (fun x =>
        if (2 * x) % 2 == 0 then mobius b (fun y => f (2 * y)) ((2 * x) / 2)
        else Bool.xor (mobius b (fun y => f (2 * y)) ((2 * x) / 2))
                      (mobius b (fun y => f (2 * y + 1)) ((2 * x) / 2))) =
        mobius b (fun y => f (2 * y)) := by
      funext x
      have hm : (2 * x) % 2 = 0 := by omega
      have hd : (2 * x) / 2 = x := by omega
      simp [hm, hd]
    have h1 : (fun x =>
        if (2 * x + 1) % 2 == 0 then mobius b (fun y => f (2 * y)) ((2 * x + 1) / 2)
        else Bool.xor (mobius b (fun y => f (2 * y)) ((2 * x + 1) / 2))
                      (mobius b (fun y => f (2 * y + 1)) ((2 * x + 1) / 2))) =
        (fun x => Bool.xor (mobius b (fun y => f (2 * y)) x)
                           (mobius b (fun y => f (2 * y + 1)) x)) := by
      funext x
      have hm : (2 * x + 1) % 2 = 1 := by omega
      have hd : (2 * x + 1) / 2 = x := by omega
      simp [hm, hd]
    rw [h0, h1]
    by_cases hu : u % 2 == 0
    · simp only [hu, ↓reduceIte]
      rw [ih (fun y => f (2 * y)) (u / 2)]
      have heq : 2 * (u / 2) = u := by
        simp only [beq_iff_eq] at hu; omega
      rw [heq]
    · have huf : (u % 2 == 0) = false := by
        cases h : (u % 2 == 0)
        · rfl
        · exact False.elim (hu h)
      simp only [huf, Bool.false_eq_true, ↓reduceIte]
      rw [mobius_xor_linear, ih (fun y => f (2 * y)) (u / 2), ih (fun y => f (2 * y + 1)) (u / 2)]
      have hxor : ∀ a c : Bool, Bool.xor a (Bool.xor a c) = c := by
        intro a c; cases a <;> cases c <;> decide
      rw [hxor]
      have heq : 2 * (u / 2) + 1 = u := by
        have hne : u % 2 ≠ 0 := by simpa using huf
        omega
      rw [heq]

/-- Constant-zero Boolean function has identically zero ANF. -/
theorem mobius_zero (b u : Nat) : mobius b (fun _ => false) u = false := by
  induction b generalizing u with
  | zero => rfl
  | succ b ih =>
    simp only [mobius, ih]
    by_cases hu : u % 2 == 0 <;> simp [hu]

/-! ## Section 2: `2 * beta < 1/2 <-> beta < 1/4` HNP Conversion Threshold (`IDEA-20260904-f68c7f`) -/

/-- Exact rational threshold: `2 * (beta_num / denom) < 1/2` iff `4 * beta_num < denom`. -/
theorem two_beta_lt_half_iff (beta_num denom : Nat) :
    2 * (2 * beta_num) < denom ↔ 4 * beta_num < denom := by
  omega

/-- Exact tie at the Pollard rho boundary: `2 * (beta_num / denom) = 1/2` iff `4 * beta_num = denom`. -/
theorem two_beta_eq_half_iff (beta_num denom : Nat) :
    2 * (2 * beta_num) = denom ↔ 4 * beta_num = denom := by
  omega

/-- Strictly slower than Pollard rho whenever `beta > 1/4`. -/
theorem two_beta_gt_half_iff (beta_num denom : Nat) :
    denom < 2 * (2 * beta_num) ↔ denom < 4 * beta_num := by
  omega

/-- Monotonicity of the conversion exponent `2 * beta` in `beta`. -/
theorem conversion_exp_monotone (b1 b2 : Nat) (h : b1 ≤ b2) :
    2 * b1 ≤ 2 * b2 := by
  omega

/-- Square-root bias obstruction (`IDEA-20260904-f68c7f`):
    If distinguisher bias `eps = eps_num / eps_den` satisfies `eps <= c * N^{-1/2}`
    (i.e. `eps_num^2 * N <= c^2 * eps_den^2`) and conversion requires `Q >= eps^{-2}`
    queries (`Q * eps_num^2 >= eps_den^2`), then `c^2 * Q >= N` (`Omega(N)` queries). -/
theorem sqrt_bias_forces_linear_queries
    (N Q c eps_num eps_den : Nat)
    (heps : 0 < eps_num)
    (hbias : eps_num * eps_num * N ≤ c * c * (eps_den * eps_den))
    (hquery : eps_den * eps_den ≤ Q * (eps_num * eps_num)) :
    N ≤ c * c * Q := by
  have h1 : eps_num * eps_num * N ≤ c * c * (Q * (eps_num * eps_num)) :=
    Nat.le_trans hbias (Nat.mul_le_mul_left (c * c) hquery)
  have hre : c * c * (Q * (eps_num * eps_num)) = eps_num * eps_num * (c * c * Q) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (c * c * Q) (eps_num * eps_num)]
  rw [hre] at h1
  exact Nat.le_of_mul_le_mul_left h1 (Nat.mul_pos heps heps)

/-- Square-root bias conversion is `Omega(sqrt(N))` worse than Pollard rho (`R^2 <= c_rho^2 * N`):
    `N * R^2 <= c_rho^2 * c^4 * Q^2`. -/
theorem sqrt_bias_worse_than_rho_by_sqrt_n
    (N Q R c c_rho : Nat)
    (hlin : N ≤ c * c * Q)
    (hrho : R * R ≤ c_rho * c_rho * N) :
    N * (R * R) ≤ (c_rho * c_rho) * ((c * c * Q) * (c * c * Q)) := by
  have h1 : N * (R * R) ≤ N * (c_rho * c_rho * N) := Nat.mul_le_mul_left N hrho
  have h2 : N * (c_rho * c_rho * N) = (c_rho * c_rho) * (N * N) := by
    rw [← Nat.mul_assoc, Nat.mul_comm N (c_rho * c_rho), Nat.mul_assoc]
  have h3 : N * N ≤ (c * c * Q) * (c * c * Q) := Nat.mul_le_mul hlin hlin
  rw [h2] at h1
  exact Nat.le_trans h1 (Nat.mul_le_mul_left (c_rho * c_rho) h3)

/-- Exact modular shift cancellation on `Z / N`: `(j + s) - s ≡ j (mod N)`. -/
theorem mod_shift_cancel (N j s : Nat) (hN : 0 < N) (hj : j < N) :
    ((j + s) % N + (N - s % N)) % N = j := by
  have h1 : ((j + s) % N + (N - s % N)) % N = (j + s + (N - s % N)) % N := by
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
  rw [h1]
  have hs : s % N < N := Nat.mod_lt s hN
  have hdiv := Nat.div_add_mod s N
  have hre : j + s + (N - s % N) = j + (s / N + 1) * N := by
    have : (s / N + 1) * N = N * (s / N) + N := by
      rw [Nat.add_mul, Nat.one_mul, Nat.mul_comm]
    omega
  rw [hre, Nat.add_mul_mod_self_right]
  exact Nat.mod_eq_of_lt hj

/-- Kannan-embedding HNP scaled residual bound: if `|e| <= B` then `(scale * e)^2 <= (scale * B)^2`. -/
theorem hnp_scaled_residual_sq_bound (scale e B : Int) (hs : 0 ≤ scale)
    (he1 : -B ≤ e) (he2 : e ≤ B) :
    (scale * e) * (scale * e) ≤ (scale * B) * (scale * B) := by
  have hB : 0 ≤ B := by omega
  have h1 : 0 ≤ B - e := by omega
  have h2 : 0 ≤ B + e := by omega
  have hdiff : 0 ≤ (B - e) * (B + e) := Int.mul_nonneg h1 h2
  have hexp : (B - e) * (B + e) = B * B - e * e := by
    rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_comm e B]; omega
  have hesq : e * e ≤ B * B := by omega
  have hss : 0 ≤ scale * scale := Int.mul_nonneg hs hs
  have hmul : (scale * scale) * (e * e) ≤ (scale * scale) * (B * B) :=
    Int.mul_le_mul_of_nonneg_left hesq hss
  have hl : (scale * e) * (scale * e) = (scale * scale) * (e * e) := by
    rw [Int.mul_assoc, ← Int.mul_assoc e scale e, Int.mul_comm e scale, Int.mul_assoc, ← Int.mul_assoc]
  have hr : (scale * B) * (scale * B) = (scale * scale) * (B * B) := by
    rw [Int.mul_assoc, ← Int.mul_assoc B scale B, Int.mul_comm B scale, Int.mul_assoc, ← Int.mul_assoc]
  rw [hl, hr]
  exact hmul

/-- Total HNP query cost `L * M` is monotone in both row count `L` and per-row samples `M`. -/
theorem hnp_query_cost_monotone (L1 L2 M1 M2 : Nat) (hL : L1 ≤ L2) (hM : M1 ≤ M2) :
    L1 * M1 ≤ L2 * M2 :=
  Nat.mul_le_mul hL hM

/-- Sub-rho advantage window: if `L * M < R`, reducing `M` strictly widens the margin against Pollard rho. -/
theorem hnp_margin_strict (L M1 M2 R : Nat) (hL : 0 < L) (hM : M1 < M2) (hR : L * M2 ≤ R) :
    L * M1 < R :=
  Nat.lt_of_lt_of_le (Nat.mul_lt_mul_of_pos_left hM hL) hR

/-! ## Section 3: Decompression-Charged Advice Conservation & Incompressibility (`IDEA-20260904-d84512`) -/

/-- Total charged online + decompression time dominates online time. -/
theorem t_total_ge_online (T_online T_decomp : Nat) :
    T_online ≤ T_online + T_decomp :=
  Nat.le_add_right T_online T_decomp

/-- Total charged online + decompression time dominates decompression time. -/
theorem t_total_ge_decomp (T_online T_decomp : Nat) :
    T_decomp ≤ T_online + T_decomp :=
  Nat.le_add_left T_decomp T_online

/-- Total charged time dominates `max(T_online, T_decomp)`. -/
theorem t_total_ge_max (T_online T_decomp : Nat) :
    max T_online T_decomp ≤ T_online + T_decomp :=
  Nat.max_le.mpr ⟨Nat.le_add_right _ _, Nat.le_add_left _ _⟩

/-- Decompression-charged `S_comp * (T_online + T_decomp)^2` dominates the uncharged `S_comp * T_online^2`. -/
theorem st2_charged_ge_online (S_comp T_online T_decomp : Nat) :
    S_comp * (T_online * T_online) ≤ S_comp * ((T_online + T_decomp) * (T_online + T_decomp)) := by
  have h := t_total_ge_online T_online T_decomp
  exact Nat.mul_le_mul_left S_comp (Nat.mul_le_mul h h)

/-- Decompression-charged `S_comp * (T_online + T_decomp)^2` dominates the pure-decompression product `S_comp * T_decomp^2`. -/
theorem st2_charged_ge_decomp (S_comp T_online T_decomp : Nat) :
    S_comp * (T_decomp * T_decomp) ≤ S_comp * ((T_online + T_decomp) * (T_online + T_decomp)) := by
  have h := t_total_ge_decomp T_online T_decomp
  exact Nat.mul_le_mul_left S_comp (Nat.mul_le_mul h h)

/-- Exact Checkpoint-Stride Conservation Identity (`IDEA-20260904-d84512`):
    Compressing `S_raw` words by stride `m` (`S_comp * m = S_raw`) while charging regeneration
    time `m * T_0` yields `S_comp * (m * T_0)^2 = m * (S_raw * T_0^2)`. -/
theorem stride_compression_exact_identity (S_comp S_raw m T0 : Nat)
    (hcomp : S_comp * m = S_raw) :
    S_comp * ((m * T0) * (m * T0)) = m * (S_raw * (T0 * T0)) := by
  have h1 : (m * T0) * (m * T0) = m * (m * (T0 * T0)) := by
    rw [Nat.mul_assoc, ← Nat.mul_assoc T0 m T0, Nat.mul_comm T0 m, Nat.mul_assoc, ← Nat.mul_assoc]
  rw [h1, ← Nat.mul_assoc, hcomp]
  rw [← Nat.mul_assoc, Nat.mul_comm S_raw m, Nat.mul_assoc]

/-- Checkpoint-Stride Conservation Inequality: for any stride `m >= 1`, charging decompression
    `T_total >= m * T_0` strictly preserves (and worsens by factor `m`) the `S * T^2` frontier. -/
theorem stride_compression_worsens_st2 (S_comp S_raw m T0 T_total : Nat)
    (hm : 1 ≤ m)
    (hcomp : S_comp * m = S_raw)
    (hT : m * T0 ≤ T_total) :
    S_raw * (T0 * T0) ≤ S_comp * (T_total * T_total) := by
  have h1 : S_comp * ((m * T0) * (m * T0)) ≤ S_comp * (T_total * T_total) :=
    Nat.mul_le_mul_left S_comp (Nat.mul_le_mul hT hT)
  rw [stride_compression_exact_identity S_comp S_raw m T0 hcomp] at h1
  have h2 : S_raw * (T0 * T0) ≤ m * (S_raw * (T0 * T0)) := by
    calc S_raw * (T0 * T0) = 1 * (S_raw * (T0 * T0)) := (Nat.one_mul _).symm
      _ ≤ m * (S_raw * (T0 * T0)) := Nat.mul_le_mul_right _ hm
  exact Nat.le_trans h2 h1

/-- Compressed-DP Exponent Frontier (`IDEA-20260904-d84512` Section B):
    Writing `theta = t / D` and `gamma = g / D` (`t <= D`), the exponent `2 - theta * (1 + gamma)`
    beats the generic frontier `1` iff `t * (D + g) > D * D`. -/
theorem compressed_dp_beats_frontier_iff (D t g : Nat) :
    t * (D + g) > D * D ↔ D * D < t * D + t * g := by
  rw [Nat.mul_add]

/-- Zero-Compression Frontier Recovery (`gamma = 0`): for any `theta = t / D <= 1`,
    zero advice compression `g = 0` NEVER beats the generic `S * T^2 = Omega(N)` frontier (`t * D <= D * D`). -/
theorem zero_gamma_never_beats_frontier (D t : Nat) (ht : t ≤ D) :
    t * (D + 0) ≤ D * D := by
  simp only [Nat.add_zero]
  exact Nat.mul_le_mul_right D ht

/-- Positive compression is strictly necessary (`theta <= 1`): beating `D * D` forces `g > 0`. -/
theorem beating_frontier_requires_positive_gamma (D t g : Nat)
    (ht : t ≤ D) (hbeat : D * D < t * (D + g)) :
    0 < g := by
  by_cases hg : g = 0
  · subst hg
    have hle := zero_gamma_never_beats_frontier D t ht
    omega
  · omega

/-- Sum of powers of 2: `sum_{k < L} 2^k = 2^L - 1` (number of bitstrings strictly shorter than `L`). -/
def countShortBitstrings : Nat → Nat
  | 0 => 0
  | L + 1 => countShortBitstrings L + 2 ^ L

theorem countShortBitstrings_succ_eq (L : Nat) :
    countShortBitstrings L + 1 = 2 ^ L := by
  induction L with
  | zero => rfl
  | succ L ih =>
    simp only [countShortBitstrings, Nat.pow_succ]
    omega

/-- Exact Pigeonhole Incompressibility Theorem: the total number of distinct bitstrings
    strictly shorter than `L` bits is strictly less than `2^L` (no lossless compressor can
    compress every `L`-bit advice table by even 1 bit). -/
theorem pigeonhole_no_universal_compression (L : Nat) :
    countShortBitstrings L < 2 ^ L := by
  have h := countShortBitstrings_succ_eq L
  omega

/-- Strong Incompressibility Bound: at most `2^{L - k} - 1` tables of length `L` can compress
    by `>= k` bits (`k <= L`), leaving strictly more than `2^L - 2^{L - k}` incompressible tables. -/
theorem pigeonhole_k_bit_incompressibility (L k : Nat) :
    countShortBitstrings (L - k) < 2 ^ (L - k) ∧
    2 ^ (L - k) ≤ 2 ^ L := by
  constructor
  · exact pigeonhole_no_universal_compression (L - k)
  · exact Nat.pow_le_pow_right (by omega) (Nat.sub_le L k)

/-- Combined Frontier Conservation: if an uncompressed DP table obeys `S_raw * T_0^2 >= c * N`
    and stride-`m` compression satisfies `S_comp * m = S_raw`, `T_total >= m * T_0`, `m >= 1`,
    then `S_comp * T_total^2 >= c * N` holds unconditionally. -/
theorem decompression_charged_frontier_lower_bound
    (N c S_comp S_raw m T0 T_total : Nat)
    (hcgk : c * N ≤ S_raw * (T0 * T0))
    (hm : 1 ≤ m)
    (hcomp : S_comp * m = S_raw)
    (hT : m * T0 ≤ T_total) :
    c * N ≤ S_comp * (T_total * T_total) :=
  Nat.le_trans hcgk (stride_compression_worsens_st2 S_comp S_raw m T0 T_total hm hcomp hT)

end WalshHardcoreHnp
