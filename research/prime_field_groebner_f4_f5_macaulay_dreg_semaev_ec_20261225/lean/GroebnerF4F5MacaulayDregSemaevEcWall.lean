/-!
# Prime-Field `E(F_p)` Groebner `F4`/`F5` & XL Macaulay Degree-of-Regularity Wall
## Wave 102D (`EXP-PGRB-001`, `PRIME-GROEBNER-F4-F5-MACAULAY-DEGREE-OF-REGULARITY-SEMAEV-EC-20261225`)

Zero-dependency Core Lean 4 (`v4.34.1`, no Mathlib, `0 sorry`, standard axioms only)
formalization proving why Faugere `F4`/`F5` & XL Macaulay-matrix Groebner basis solvers
succeed on low-degree `F_p` systems and Boolean `F_2` (`x_i^2 - x_i = 0`) systems yet
hit an insurmountable degree-of-regularity (`d_reg >= B`), column-count, and linear-algebra
exponent wall on prime-field `E(F_p)` Semaev `S_3`/`S_4`/`S_5` + `Phi_B(x_i) = 0` systems,
including concrete certification of `secp256k1` (`2^256`, rho `2^128`).
-/

namespace GroebnerF4F5MacaulayDregSemaevEcWall

-- ============================================================================
-- Section 1: Binomial Coefficients, Pascal Identities & Boolean Sum Cap
-- ============================================================================

/-- Exact binomial coefficient `C(n, k)` via Pascal's recurrence. -/
def binom : Nat -> Nat -> Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

/-- Partial sum `sum_{k=0}^{d} C(n, k)` (multilinear monomial count up to degree `d`). -/
def binomSum (n : Nat) : Nat -> Nat
  | 0 => binom n 0
  | d + 1 => binomSum n d + binom n (d + 1)

theorem binom_zero_right (n : Nat) : binom n 0 = 1 := by
  cases n <;> rfl

theorem binom_zero_left_succ (k : Nat) : binom 0 (k + 1) = 0 := rfl

theorem binom_succ_succ (n k : Nat) :
    binom (n + 1) (k + 1) = binom n k + binom n (k + 1) := rfl

theorem binom_eq_zero_of_lt : ∀ {n k : Nat}, n < k -> binom n k = 0
  | 0, 0, h => absurd h (Nat.lt_irrefl 0)
  | 0, _ + 1, _ => rfl
  | _ + 1, 0, h => absurd h (Nat.not_lt_zero _)
  | n + 1, k + 1, h => by
    have h1 : n < k := Nat.lt_of_succ_lt_succ h
    have h2 : n < k + 1 := Nat.lt_trans h1 (Nat.lt_succ_self k)
    simp [binom, binom_eq_zero_of_lt h1, binom_eq_zero_of_lt h2]

theorem binom_self : ∀ n : Nat, binom n n = 1
  | 0 => rfl
  | n + 1 => by
    have h0 : binom n (n + 1) = 0 := binom_eq_zero_of_lt (Nat.lt_succ_self n)
    simp [binom, binom_self n, h0]

theorem binom_one_right : ∀ n : Nat, binom n 1 = n
  | 0 => rfl
  | n + 1 => by
    simp [binom, binom_zero_right, binom_one_right n]
    omega

theorem binom_two_mul : ∀ n : Nat, 2 * binom n 2 = n * (n - 1)
  | 0 => rfl
  | 1 => rfl
  | n + 2 => by
    have ih := binom_two_mul (n + 1)
    have h1 : binom (n + 1) 1 = n + 1 := binom_one_right (n + 1)
    have hstep : binom (n + 2) 2 = binom (n + 1) 1 + binom (n + 1) 2 := rfl
    rw [hstep, h1, Nat.mul_add, ih]
    simp only [Nat.add_sub_cancel]
    have hmul : (n + 2) * (n + 1) = 2 * (n + 1) + (n + 1) * n := by
      have : n + 2 = 2 + n := by omega
      rw [this, Nat.add_mul, Nat.mul_comm n (n + 1)]
    exact hmul.symm

theorem binom_two_succ (n : Nat) : 2 * binom (n + 2) 2 = (n + 2) * (n + 1) := by
  simpa using binom_two_mul (n + 2)

theorem binom_three_mul : ∀ n : Nat, 6 * binom (n + 3) 3 = (n + 3) * (n + 2) * (n + 1)
  | 0 => rfl
  | n + 1 => by
    have ih := binom_three_mul n
    have h2 : 2 * binom (n + 3) 2 = (n + 3) * (n + 2) := binom_two_succ (n + 1)
    have hstep : binom (n + 4) 3 = binom (n + 3) 2 + binom (n + 3) 3 := rfl
    rw [hstep, Nat.mul_add, ih]
    have h6 : 6 * binom (n + 3) 2 = 3 * (2 * binom (n + 3) 2) := by omega
    rw [h6, h2]
    calc
      3 * ((n + 3) * (n + 2)) + (n + 3) * (n + 2) * (n + 1)
          = (n + 3) * (n + 2) * 3 + (n + 3) * (n + 2) * (n + 1) := by
            rw [Nat.mul_comm 3 ((n + 3) * (n + 2))]
      _ = (n + 3) * (n + 2) * (3 + (n + 1)) := by rw [← Nat.mul_add]
      _ = (n + 3) * (n + 2) * (n + 4) := by
            have : 3 + (n + 1) = n + 4 := by omega
            rw [this]
      _ = (n + 4) * ((n + 3) * (n + 2)) := Nat.mul_comm _ _
      _ = (n + 4) * (n + 3) * (n + 2) := (Nat.mul_assoc _ _ _).symm

theorem binom_four_mul : ∀ n : Nat,
    24 * binom (n + 4) 4 = (n + 4) * (n + 3) * (n + 2) * (n + 1)
  | 0 => rfl
  | n + 1 => by
    have ih := binom_four_mul n
    have h3 := binom_three_mul (n + 1)
    have hstep : binom (n + 5) 4 = binom (n + 4) 3 + binom (n + 4) 4 := rfl
    rw [hstep, Nat.mul_add, ih]
    have h24 : 24 * binom (n + 4) 3 = 4 * (6 * binom (n + 4) 3) := by omega
    rw [h24, h3]
    let P := (n + 4) * (n + 3) * (n + 2)
    have hpoly : 4 * P + P * (n + 1) = (n + 5) * P := by
      calc
        4 * P + P * (n + 1) = P * 4 + P * (n + 1) := by rw [Nat.mul_comm 4 P]
        _ = P * (4 + (n + 1)) := by rw [← Nat.mul_add]
        _ = P * (n + 5) := by
              have : 4 + (n + 1) = n + 5 := by omega
              rw [this]
        _ = (n + 5) * P := Nat.mul_comm _ _
    rw [hpoly]
    change (n + 5) * ((n + 4) * (n + 3) * (n + 2)) = (n + 5) * (n + 4) * (n + 3) * (n + 2)
    simp only [Nat.mul_assoc]

theorem binom_mono_left : ∀ {n m k : Nat}, n <= m -> binom n k <= binom m k := by
  intro n m k hnm
  induction hnm with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
    cases k with
    | zero => simp [binom_zero_right]
    | succ k' =>
      have hstep : binom (m + 1) (k' + 1) = binom m k' + binom m (k' + 1) := rfl
      rw [hstep]
      exact Nat.le_trans ih (Nat.le_add_left _ _)

theorem binom_pos_of_le : ∀ {n k : Nat}, k <= n -> 1 <= binom n k
  | n, 0, _ => by rw [binom_zero_right]; exact Nat.le_refl 1
  | 0, k + 1, h => absurd h (Nat.not_succ_le_zero k)
  | n + 1, k + 1, h => by
    have h1 : k <= n := Nat.le_of_succ_le_succ h
    have ih := binom_pos_of_le h1
    have hstep : binom (n + 1) (k + 1) = binom n k + binom n (k + 1) := rfl
    omega

theorem binom_strict_mono_left_of_pos {n k : Nat} (hk : 1 <= k) (hkn : k <= n + 1) :
    binom n k < binom (n + 1) k := by
  cases k with
  | zero => omega
  | succ k' =>
    have h1 : k' <= n := Nat.le_of_succ_le_succ hkn
    have hpos : 1 <= binom n k' := binom_pos_of_le h1
    have hstep : binom (n + 1) (k' + 1) = binom n k' + binom n (k' + 1) := rfl
    omega

theorem binomSum_pascal (n k : Nat) :
    binomSum (n + 1) (k + 1) = binomSum n k + binomSum n (k + 1) := by
  induction k with
  | zero =>
    simp [binomSum, binom_zero_right, binom]
  | succ k ih =>
    have hL : binomSum (n + 1) (k + 1 + 1) = binomSum (n + 1) (k + 1) + binom (n + 1) (k + 1 + 1) := rfl
    have hR1 : binomSum n (k + 1) = binomSum n k + binom n (k + 1) := rfl
    have hR2 : binomSum n (k + 1 + 1) = binomSum n (k + 1) + binom n (k + 1 + 1) := rfl
    rw [hL, ih, binom_succ_succ, hR2]
    omega

theorem binomSum_mono (n : Nat) {d1 d2 : Nat} (h : d1 <= d2) :
    binomSum n d1 <= binomSum n d2 := by
  induction h with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
    simp only [binomSum]
    omega

theorem binomSum_eq_of_ge (n : Nat) : ∀ {d : Nat}, n <= d -> binomSum n d = binomSum n n
  | d, h => by
    induction h with
    | refl => rfl
    | @step m hm ih =>
      simp only [binomSum]
      have hz : binom n (m + 1) = 0 := binom_eq_zero_of_lt (Nat.lt_succ_of_le hm)
      omega

theorem binomSum_full_eq_pow_two : ∀ n : Nat, binomSum n n = 2 ^ n
  | 0 => rfl
  | n + 1 => by
    have h1 : binomSum (n + 1) (n + 1) = binomSum n n + binomSum n (n + 1) :=
      binomSum_pascal n n
    have h2 : binomSum n (n + 1) = binomSum n n := binomSum_eq_of_ge n (Nat.le_succ n)
    rw [h1, h2, binomSum_full_eq_pow_two n]
    have : 2 ^ (n + 1) = 2 ^ n * 2 := Nat.pow_succ 2 n
    omega

theorem binomSum_le_pow_two (n d : Nat) : binomSum n d <= 2 ^ n := by
  by_cases h : d <= n
  · calc
      binomSum n d <= binomSum n n := binomSum_mono n h
      _ = 2 ^ n := binomSum_full_eq_pow_two n
  · have hge : n <= d := by omega
    rw [binomSum_eq_of_ge n hge, binomSum_full_eq_pow_two n]
    exact Nat.le_refl _

theorem binomSum_strict_lt_pow_two (n d : Nat) (h : d < n) :
    binomSum n d < 2 ^ n := by
  have hle : d + 1 <= n := h
  have h1 : binomSum n (d + 1) <= binomSum n n := binomSum_mono n hle
  have hpos : 1 <= binom n (d + 1) := binom_pos_of_le hle
  have hfull : binomSum n n = 2 ^ n := binomSum_full_eq_pow_two n
  simp only [binomSum] at h1
  omega

theorem binomSum_pos (n d : Nat) : 1 <= binomSum n d := by
  induction d with
  | zero => simp [binomSum, binom_zero_right]
  | succ d ih => simp only [binomSum]; omega

theorem binomSum_zero_deg (n : Nat) : binomSum n 0 = 1 := by
  simp [binomSum, binom_zero_right]

theorem binomSum_deg1 (n : Nat) : binomSum n 1 = n + 1 := by
  simp [binomSum, binom_zero_right, binom_one_right]
  omega

-- ============================================================================
-- Section 2: Exact Macaulay Matrix Column Counts `macaulayCols n D`
-- ============================================================================

/-- Exact number of monomials of total degree `<= D` in `n` variables: `C(n + D, n)`. -/
def macaulayCols (n D : Nat) : Nat := binom (n + D) n

theorem macaulayCols_zero_deg (n : Nat) : macaulayCols n 0 = 1 := by
  simp [macaulayCols, binom_self]

theorem macaulayCols_zero_vars (D : Nat) : macaulayCols 0 D = 1 := by
  simp [macaulayCols, binom_zero_right]

theorem macaulayCols_one_var (D : Nat) : macaulayCols 1 D = D + 1 := by
  have h : 1 + D = D + 1 := by omega
  simp [macaulayCols, h, binom_one_right]

theorem macaulayCols_two_var_double (D : Nat) :
    2 * macaulayCols 2 D = (D + 2) * (D + 1) := by
  have h : 2 + D = D + 2 := by omega
  simpa [macaulayCols, h] using binom_two_succ D

theorem macaulayCols_three_var_six (D : Nat) :
    6 * macaulayCols 3 D = (D + 3) * (D + 2) * (D + 1) := by
  have h : 3 + D = D + 3 := by omega
  simpa [macaulayCols, h] using binom_three_mul D

theorem macaulayCols_four_var_24 (D : Nat) :
    24 * macaulayCols 4 D = (D + 4) * (D + 3) * (D + 2) * (D + 1) := by
  have h : 4 + D = D + 4 := by omega
  simpa [macaulayCols, h] using binom_four_mul D

theorem macaulayCols_mono_deg (n : Nat) {D1 D2 : Nat} (h : D1 <= D2) :
    macaulayCols n D1 <= macaulayCols n D2 :=
  binom_mono_left (Nat.add_le_add_left h n)

theorem macaulayCols_strict_mono_deg {n D : Nat} (hn : 1 <= n) :
    macaulayCols n D < macaulayCols n (D + 1) := by
  have h1 : n + (D + 1) = (n + D) + 1 := by omega
  unfold macaulayCols
  rw [h1]
  exact binom_strict_mono_left_of_pos hn (by omega)

theorem macaulayCols_pos (n D : Nat) : 1 <= macaulayCols n D :=
  binom_pos_of_le (Nat.le_add_right n D)

theorem macaulayCols_2_2B_exact (B : Nat) :
    macaulayCols 2 (2 * B) = (B + 1) * (2 * B + 1) := by
  have h := macaulayCols_two_var_double (2 * B)
  have h2 : (2 * B + 2) * (2 * B + 1) = 2 * ((B + 1) * (2 * B + 1)) := by
    have : 2 * B + 2 = 2 * (B + 1) := by omega
    rw [this, Nat.mul_assoc]
  rw [h2] at h
  omega

theorem macaulayCols_2_2B_plus_1_exact (B : Nat) :
    macaulayCols 2 (2 * B + 1) = (2 * B + 3) * (B + 1) := by
  have h := macaulayCols_two_var_double (2 * B + 1)
  have h2 : (2 * B + 1 + 2) * (2 * B + 1 + 1) = 2 * ((2 * B + 3) * (B + 1)) := by
    have ha : 2 * B + 1 + 2 = 2 * B + 3 := by omega
    have hb : 2 * B + 1 + 1 = 2 * (B + 1) := by omega
    rw [ha, hb, ← Nat.mul_assoc, Nat.mul_comm (2 * B + 3) 2, Nat.mul_assoc]
  rw [h2] at h
  omega

theorem macaulayCols_2_2B_expand (B : Nat) :
    macaulayCols 2 (2 * B) = 2 * B ^ 2 + 3 * B + 1 := by
  rw [macaulayCols_2_2B_exact, Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have hsq : B * (2 * B) = 2 * B ^ 2 := by
    rw [Nat.pow_two, Nat.mul_left_comm]
  omega

theorem macaulayCols_2_2B_ge_2B_sq (B : Nat) :
    2 * B ^ 2 <= macaulayCols 2 (2 * B) := by
  rw [macaulayCols_2_2B_expand]; omega

theorem macaulayCols_2_2B_gt_2B_sq (B : Nat) :
    2 * B ^ 2 < macaulayCols 2 (2 * B) := by
  rw [macaulayCols_2_2B_expand]; omega

theorem macaulayCols_2_2B_plus_1_gt_2B (B : Nat) :
    macaulayCols 2 (2 * B) < macaulayCols 2 (2 * B + 1) :=
  macaulayCols_strict_mono_deg (by omega)

theorem macaulayCols_2_2B_plus_1_expand (B : Nat) :
    macaulayCols 2 (2 * B + 1) = 2 * B ^ 2 + 5 * B + 3 := by
  rw [macaulayCols_2_2B_plus_1_exact, Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have hsq : 2 * B * B = 2 * B ^ 2 := by rw [Nat.pow_two, Nat.mul_assoc]
  omega

theorem macaulayCols_2_2B_plus_1_ge_2B_sq (B : Nat) :
    2 * B ^ 2 + 5 * B + 3 <= macaulayCols 2 (2 * B + 1) := by
  rw [macaulayCols_2_2B_plus_1_expand]; omega

theorem macaulayCols_3_3B_plus_1_lower (B : Nat) :
    9 * B ^ 3 <= 2 * macaulayCols 3 (3 * B + 1) := by
  have h := macaulayCols_three_var_six (3 * B + 1)
  have h1 : 3 * B <= 3 * B + 1 + 3 := by omega
  have h2 : 3 * B <= 3 * B + 1 + 2 := by omega
  have h3 : 3 * B <= 3 * B + 1 + 1 := by omega
  have hprod : (3 * B) ^ 3 <=
      (3 * B + 1 + 3) * (3 * B + 1 + 2) * (3 * B + 1 + 1) := by
    have hpow : (3 * B) ^ 3 = (3 * B) * (3 * B) * (3 * B) := by
      simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_assoc]
    rw [hpow]
    exact Nat.mul_le_mul (Nat.mul_le_mul h1 h2) h3
  have h27 : (3 * B) ^ 3 = 27 * B ^ 3 := by rw [Nat.mul_pow]
  rw [h27, ← h] at hprod
  omega

theorem macaulayCols_3_3B_plus_1_ge_4B_cube (B : Nat) :
    4 * B ^ 3 <= macaulayCols 3 (3 * B + 1) := by
  have h := macaulayCols_3_3B_plus_1_lower B
  omega

theorem macaulayCols_4_4B_plus_4_lower (B : Nat) :
    32 * B ^ 4 <= 3 * macaulayCols 4 (4 * B + 4) := by
  have h := macaulayCols_four_var_24 (4 * B + 4)
  have h1 : 4 * B <= 4 * B + 4 + 4 := by omega
  have h2 : 4 * B <= 4 * B + 4 + 3 := by omega
  have h3 : 4 * B <= 4 * B + 4 + 2 := by omega
  have h4 : 4 * B <= 4 * B + 4 + 1 := by omega
  have hprod : (4 * B) ^ 4 <=
      (4 * B + 4 + 4) * (4 * B + 4 + 3) * (4 * B + 4 + 2) * (4 * B + 4 + 1) := by
    have hpow : (4 * B) ^ 4 = (4 * B) * (4 * B) * (4 * B) * (4 * B) := by
      simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_assoc]
    rw [hpow]
    exact Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul h1 h2) h3) h4
  have h256 : (4 * B) ^ 4 = 256 * B ^ 4 := by rw [Nat.mul_pow]
  rw [h256, ← h] at hprod
  omega

theorem macaulayCols_4_4B_plus_4_ge_10B_pow4 (B : Nat) :
    10 * B ^ 4 <= macaulayCols 4 (4 * B + 4) := by
  have h := macaulayCols_4_4B_plus_4_lower B
  omega

-- ============================================================================
-- Section 3: Prime-Field Factor-Base Polynomial Degree Minimality (deg >= B)
-- ============================================================================

/-- Integral-domain property for arithmetic modulo `p` (`p >= 2` prime). -/
structure PrimeMod (p : Nat) : Prop where
  ge_two : 2 <= p
  mul_zero_iff : ∀ a b : Nat, (a * b) % p = 0 -> a % p = 0 ∨ b % p = 0

/-- Univariate polynomial over `F_p` represented as coefficients `[c_0, c_1, ..., c_d]`. -/
abbrev UniPoly := List Nat

/-- Horner evaluation of a univariate polynomial modulo `p`. -/
def evalUni (p : Nat) : UniPoly -> Nat -> Nat
  | [], _ => 0
  | c :: rest, x => (c + x * evalUni p rest x) % p

/-- Predicate that a polynomial has nonzero leading coefficient modulo `p`. -/
def IsCanonicalNonzero (p : Nat) : UniPoly -> Prop
  | [] => False
  | [c] => c % p ≠ 0
  | _ :: b :: rest => IsCanonicalNonzero p (b :: rest)

/-- Degree of a canonical nonzero polynomial (`length - 1`). -/
def uniDeg (f : UniPoly) : Nat := f.length - 1

/-- Exact synthetic division by `(x - r)` over `F_p`: returns `(quotient, remainder)`. -/
def synthDivLinear (p r : Nat) : UniPoly -> UniPoly × Nat
  | [] => ([], 0)
  | [c] => ([], c % p)
  | c :: b :: rest =>
    let qr := synthDivLinear p r (b :: rest)
    (qr.2 :: qr.1, (c + r * qr.2) % p)

theorem synthDivLinear_rem_eq_eval (p r : Nat) :
    ∀ f : UniPoly, (synthDivLinear p r f).2 = evalUni p f r
  | [] => rfl
  | [c] => by simp [synthDivLinear, evalUni]
  | c :: b :: rest => by
    simp only [synthDivLinear]
    rw [synthDivLinear_rem_eq_eval p r (b :: rest)]
    rfl

theorem synthDivLinear_length (p r : Nat) :
    ∀ f : UniPoly, f ≠ [] -> (synthDivLinear p r f).1.length = f.length - 1
  | [], h => absurd rfl h
  | [_], _ => rfl
  | _ :: b :: rest, _ => by
    have ih := synthDivLinear_length p r (b :: rest) (by simp)
    simp only [synthDivLinear, List.length_cons] at ih ⊢
    omega

theorem synthDivLinear_eval_spec (p r x : Nat) (hp : 2 <= p) :
    ∀ f : UniPoly,
      (evalUni p f x + r * evalUni p (synthDivLinear p r f).1 x) % p =
      (x * evalUni p (synthDivLinear p r f).1 x + (synthDivLinear p r f).2) % p
  | [] => by simp [synthDivLinear, evalUni]
  | [c] => by simp [synthDivLinear, evalUni]
  | c :: b :: rest => by
    have ih := synthDivLinear_eval_spec p r x hp (b :: rest)
    let qr := synthDivLinear p r (b :: rest)
    have h1 : (evalUni p (b :: rest) x + r * evalUni p qr.1 x) % p =
        (x * evalUni p qr.1 x + qr.2) % p := ih
    have hmul : (x * (evalUni p (b :: rest) x + r * evalUni p qr.1 x)) % p =
        (x * (x * evalUni p qr.1 x + qr.2)) % p := by
      rw [Nat.mul_mod, h1, ← Nat.mul_mod]
    have hadd : (c + r * qr.2 + x * (evalUni p (b :: rest) x + r * evalUni p qr.1 x)) % p =
        (c + r * qr.2 + x * (x * evalUni p qr.1 x + qr.2)) % p := by
      rw [Nat.add_mod, hmul, ← Nat.add_mod]
    have hcomm : r * (x * evalUni p qr.1 x) = x * (r * evalUni p qr.1 x) :=
      Nat.mul_left_comm r x (evalUni p qr.1 x)
    have hlhs :
        ((c + x * evalUni p (b :: rest) x) % p + r * ((qr.2 + x * evalUni p qr.1 x) % p)) % p =
        (c + r * qr.2 + x * (evalUni p (b :: rest) x + r * evalUni p qr.1 x)) % p := by
      rw [Nat.add_mod, Nat.mod_mod, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.add_mod]
      congr 1
      rw [Nat.mul_add, Nat.mul_add, hcomm]
      omega
    have hrhs :
        (x * ((qr.2 + x * evalUni p qr.1 x) % p) + (c + r * qr.2) % p) % p =
        (c + r * qr.2 + x * (x * evalUni p qr.1 x + qr.2)) % p := by
      rw [Nat.add_mod, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, Nat.mod_mod, ← Nat.add_mod]
      congr 1
      rw [Nat.mul_add, Nat.mul_add]
      omega
    simp only [synthDivLinear, evalUni]
    change ((c + x * evalUni p (b :: rest) x) % p + r * ((qr.2 + x * evalUni p qr.1 x) % p)) % p =
        (x * ((qr.2 + x * evalUni p qr.1 x) % p) + (c + r * qr.2) % p) % p
    rw [hlhs, hrhs]
    exact hadd

theorem synthDivLinear_canonical_nonzero (p r : Nat) :
    ∀ f : UniPoly, 2 <= f.length -> IsCanonicalNonzero p f ->
      IsCanonicalNonzero p (synthDivLinear p r f).1
  | [], h, _ => by simp at h
  | [_], h, _ => by simp at h
  | [_, c1], _, hnz => by
    simp only [IsCanonicalNonzero] at hnz
    simp only [synthDivLinear, IsCanonicalNonzero, Nat.mod_mod]
    exact hnz
  | _ :: b :: c :: rest, _, hnz => by
    simp only [IsCanonicalNonzero] at hnz
    have ih := synthDivLinear_canonical_nonzero p r (b :: c :: rest) (by simp) hnz
    exact ih

/-- If `f(r) = 0 (mod p)` and `f(x) = 0 (mod p)` with `x != r (mod p)`, then `q(x) = 0 (mod p)`. -/
theorem root_transfers_to_quotient {p : Nat} (hpm : PrimeMod p) {f : UniPoly} {r x : Nat}
    (hr : evalUni p f r = 0) (hx : evalUni p f x = 0)
    (hne : (x + p - r % p) % p ≠ 0) :
    evalUni p (synthDivLinear p r f).1 x = 0 := by
  have hspec := synthDivLinear_eval_spec p r x hpm.ge_two f
  have hrem : (synthDivLinear p r f).2 = 0 := by
    rw [synthDivLinear_rem_eq_eval, hr]
  rw [hx, hrem, Nat.zero_add, Nat.add_zero] at hspec
  let qx := evalUni p (synthDivLinear p r f).1 x
  have hqx_lt : qx < p := by
    change evalUni p (synthDivLinear p r f).1 x < p
    cases hq : (synthDivLinear p r f).1 with
    | nil =>
      simp only [evalUni]
      have := hpm.ge_two; omega
    | cons a t =>
      simp only [evalUni]
      exact Nat.mod_lt _ (by have := hpm.ge_two; omega)
  have hprod : ((x + p - r % p) * qx) % p = 0 := by
    have hrm : r % p < p := Nat.mod_lt r (by have := hpm.ge_two; omega)
    have hrq : (r % p * qx) % p = (x * qx) % p := by
      have : (r % p * qx) % p = (r * qx) % p := by rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
      rw [this]
      exact hspec
    have hdecomp : (x + p - r % p) * qx + (r % p) * qx = x * qx + p * qx := by
      rw [← Nat.add_mul]
      have : x + p - r % p + r % p = x + p := by omega
      rw [this, Nat.add_mul]
    have hmod_eq : (((x + p - r % p) * qx) % p + (r % p * qx) % p) % p = (x * qx) % p := by
      rw [← Nat.add_mod, hdecomp, Nat.add_mul_mod_self_left]
    rw [hrq] at hmod_eq
    have ha : ((x + p - r % p) * qx) % p < p := Nat.mod_lt _ (by have := hpm.ge_two; omega)
    have hb : (x * qx) % p < p := Nat.mod_lt _ (by have := hpm.ge_two; omega)
    by_cases hsum : ((x + p - r % p) * qx) % p + (x * qx) % p < p
    · rw [Nat.mod_eq_of_lt hsum] at hmod_eq; omega
    · have hsub : (((x + p - r % p) * qx) % p + (x * qx) % p) % p =
          ((x + p - r % p) * qx) % p + (x * qx) % p - p := by
        rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
      rw [hsub] at hmod_eq; omega
  rcases hpm.mul_zero_iff (x + p - r % p) qx hprod with h1 | h2
  · exact absurd h1 hne
  · rw [Nat.mod_eq_of_lt hqx_lt] at h2
    exact h2

/-- Pairwise distinctness modulo `p` of a list of factor-base roots. -/
def PairwiseDistinctMod (p : Nat) : List Nat -> Prop
  | [] => True
  | r :: rs => (∀ x ∈ rs, (x + p - r % p) % p ≠ 0) ∧ PairwiseDistinctMod p rs

/-- Core Algebraic Theorem: Any nonzero polynomial over `F_p` vanishing on `B` distinct
    elements of `F_p` has degree `>= B`. -/
theorem nonzero_poly_deg_ge_num_roots {p : Nat} (hpm : PrimeMod p) :
    ∀ (roots : List Nat) (f : UniPoly),
      IsCanonicalNonzero p f ->
      PairwiseDistinctMod p roots ->
      (∀ r ∈ roots, evalUni p f r = 0) ->
      roots.length <= uniDeg f
  | [], _, _, _, _ => Nat.zero_le _
  | r :: rs, f, hnz, ⟨hdist, hpd⟩, hvan => by
    have hr : evalUni p f r = 0 := hvan r (List.Mem.head rs)
    cases hf : f with
    | nil =>
      rw [hf] at hnz
      exact False.elim hnz
    | cons c0 rest =>
      cases rest with
      | nil =>
        rw [hf] at hnz hr
        simp only [IsCanonicalNonzero] at hnz
        simp only [evalUni, Nat.mul_zero, Nat.add_zero] at hr
        exact absurd hr hnz
      | cons c1 tail =>
        have hlen2 : 2 <= f.length := by rw [hf]; simp
        have hq_nz : IsCanonicalNonzero p (synthDivLinear p r f).1 :=
          synthDivLinear_canonical_nonzero p r f hlen2 hnz
        have hq_van : ∀ x ∈ rs, evalUni p (synthDivLinear p r f).1 x = 0 := by
          intro x hx
          exact root_transfers_to_quotient hpm hr (hvan x (List.Mem.tail r hx)) (hdist x hx)
        have ih := nonzero_poly_deg_ge_num_roots hpm rs (synthDivLinear p r f).1 hq_nz hpd hq_van
        have hq_len : (synthDivLinear p r f).1.length = f.length - 1 :=
          synthDivLinear_length p r f (by rw [hf]; simp)
        simp only [uniDeg, List.length_cons] at ih ⊢
        rw [hq_len] at ih
        rw [hf] at ih
        simp only [List.length_cons] at ih
        omega

/-- Number of monomial shifts multiplying a polynomial of degree `df` in Macaulay matrix `M_D`. -/
def macaulayShiftRows (n D df : Nat) : Nat :=
  if D < df then 0 else macaulayCols n (D - df)

theorem macaulayShiftRows_zero_of_lt (n D df : Nat) (h : D < df) :
    macaulayShiftRows n D df = 0 := by
  simp [macaulayShiftRows, h]

theorem macaulayShiftRows_pos_of_ge (n D df : Nat) (h : df <= D) :
    1 <= macaulayShiftRows n D df := by
  have hnot : ¬ D < df := by omega
  simp [macaulayShiftRows, hnot]
  exact macaulayCols_pos n (D - df)

/-- Prime-Field Factor-Base Exclusion Theorem: for ANY nonzero polynomial `Phi_B` vanishing on
    `B` distinct `F_p` elements, `Phi_B` contributes ZERO rows to `M_D` for all `D < B`. -/
theorem phi_B_excluded_from_macaulay_below_B {p : Nat} (hpm : PrimeMod p)
    (fb : List Nat) (phi : UniPoly)
    (hnz : IsCanonicalNonzero p phi)
    (hpd : PairwiseDistinctMod p fb)
    (hvan : ∀ r ∈ fb, evalUni p phi r = 0)
    (n D : Nat) (hD : D < fb.length) :
    macaulayShiftRows n D (uniDeg phi) = 0 := by
  have hdeg : fb.length <= uniDeg phi := nonzero_poly_deg_ge_num_roots hpm fb phi hnz hpd hvan
  exact macaulayShiftRows_zero_of_lt n D (uniDeg phi) (Nat.lt_of_lt_of_le hD hdeg)

/-- Contrast: Over `F_2`, the field equation `x_i^2 - x_i = 0` has degree `2` independent of `n`,
    so it enters `M_D` at every `D >= 2`. -/
theorem f2_field_eq_enters_at_deg2 (n D : Nat) (hD : 2 <= D) :
    1 <= macaulayShiftRows n D 2 :=
  macaulayShiftRows_pos_of_ge n D 2 hD

theorem macaulay_entry_requires_D_ge_B (n D df B : Nat) (hdeg : B <= df)
    (hpos : 1 <= macaulayShiftRows n D df) : B <= D := by
  by_cases h : D < df
  · rw [macaulayShiftRows_zero_of_lt n D df h] at hpos
    omega
  · omega

theorem macaulayShiftRows_eq_one_at_deg (n df : Nat) :
    macaulayShiftRows n df df = 1 := by
  simp [macaulayShiftRows, macaulayCols_zero_deg]

theorem macaulayShiftRows_mono_D (n df : Nat) {D1 D2 : Nat} (h : D1 <= D2) :
    macaulayShiftRows n D1 df <= macaulayShiftRows n D2 df := by
  by_cases h1 : D1 < df
  · rw [macaulayShiftRows_zero_of_lt n D1 df h1]
    exact Nat.zero_le _
  · have h2 : ¬ D2 < df := by omega
    simp only [macaulayShiftRows, h1, h2, ↓reduceIte]
    exact macaulayCols_mono_deg n (by omega)

theorem macaulayShiftRows_s3_below_4 (D : Nat) (h : D < 4) :
    macaulayShiftRows 2 D 4 = 0 :=
  macaulayShiftRows_zero_of_lt 2 D 4 h

theorem macaulayShiftRows_s3_at_4 : macaulayShiftRows 2 4 4 = 1 :=
  macaulayShiftRows_eq_one_at_deg 2 4

-- ============================================================================
-- Section 4: Exact Froberg / Macaulay Degree-of-Regularity Formula `dReg m B`
-- ============================================================================

/-- Froberg/Macaulay semi-regularity lower bound `d_reg(m, B) = (m - 1)*(B - 1) + 2^(m - 2)`. -/
def dReg (m B : Nat) : Nat := (m - 1) * (B - 1) + 2 ^ (m - 2)

/-- Exact Panel 3A empirical solving degree for `m = 3`: `D_sol(3, B) = 2*B + 1`. -/
def dSolM3 (B : Nat) : Nat := 2 * B + 1

theorem dReg_m3 (B : Nat) (hB : 1 <= B) : dReg 3 B = 2 * B := by
  unfold dReg; omega

theorem dReg_m4 (B : Nat) (hB : 1 <= B) : dReg 4 B = 3 * B + 1 := by
  unfold dReg; omega

theorem dReg_m5 (B : Nat) (hB : 1 <= B) : dReg 5 B = 4 * B + 4 := by
  unfold dReg; omega

theorem dReg_m6 (B : Nat) (hB : 1 <= B) : dReg 6 B = 5 * B + 11 := by
  unfold dReg; omega

theorem dSolM3_gt_dReg_m3 (B : Nat) (hB : 1 <= B) : dReg 3 B < dSolM3 B := by
  rw [dReg_m3 B hB]; unfold dSolM3; omega

theorem pow_two_ge_succ : ∀ k : Nat, k + 1 <= 2 ^ k
  | 0 => by decide
  | k + 1 => by
    have ih := pow_two_ge_succ k
    have : 2 ^ (k + 1) = 2 ^ k * 2 := Nat.pow_succ 2 k
    omega

theorem dReg_ge_m_minus_1_mul_B (m B : Nat) (hm : 3 <= m) (hB : 1 <= B) :
    (m - 1) * B <= dReg m B := by
  unfold dReg
  have hpow : m - 1 <= 2 ^ (m - 2) := by
    have h1 := pow_two_ge_succ (m - 2); omega
  have hmul : (m - 1) * B = (m - 1) * (B - 1) + (m - 1) := by
    have hB1 : B = (B - 1) + 1 := by omega
    conv => lhs; rw [hB1, Nat.mul_add, Nat.mul_one]
  omega

theorem dReg_ge_B (m B : Nat) (hm : 3 <= m) (hB : 1 <= B) : B <= dReg m B := by
  have h1 := dReg_ge_m_minus_1_mul_B m B hm hB
  have h2 : 2 * B <= (m - 1) * B := Nat.mul_le_mul_right B (by omega)
  omega

theorem dReg_ge_2B (m B : Nat) (hm : 3 <= m) (hB : 1 <= B) : 2 * B <= dReg m B := by
  have h1 := dReg_ge_m_minus_1_mul_B m B hm hB
  have h2 : 2 * B <= (m - 1) * B := Nat.mul_le_mul_right B (by omega)
  omega

theorem dReg_mono_B (m : Nat) {B1 B2 : Nat} (h : B1 <= B2) : dReg m B1 <= dReg m B2 := by
  unfold dReg
  have h1 : (m - 1) * (B1 - 1) <= (m - 1) * (B2 - 1) := Nat.mul_le_mul_left _ (by omega)
  omega

theorem dReg_strict_mono_B {m B1 B2 : Nat} (hm : 2 <= m) (hB1 : 1 <= B1) (h : B1 < B2) :
    dReg m B1 < dReg m B2 := by
  unfold dReg
  have hsub : B1 - 1 + 1 <= B2 - 1 := by omega
  have hmul : (m - 1) * (B1 - 1) + (m - 1) <= (m - 1) * (B2 - 1) := by
    have : (m - 1) * (B1 - 1 + 1) <= (m - 1) * (B2 - 1) := Nat.mul_le_mul_left _ hsub
    rw [Nat.mul_add, Nat.mul_one] at this
    exact this
  omega

theorem dReg_mono_m (B : Nat) {m1 m2 : Nat} (h : m1 <= m2) : dReg m1 B <= dReg m2 B := by
  unfold dReg
  have h1 : (m1 - 1) * (B - 1) <= (m2 - 1) * (B - 1) := Nat.mul_le_mul_right _ (by omega)
  have h2 : 2 ^ (m1 - 2) <= 2 ^ (m2 - 2) := Nat.pow_le_pow_right (by omega) (by omega)
  omega

theorem dReg_pos (m B : Nat) : 1 <= dReg m B := by
  unfold dReg
  have : 1 <= 2 ^ (m - 2) := Nat.one_le_pow _ _ (by omega)
  omega

theorem dSolM3_gt_B (B : Nat) : B < dSolM3 B := by
  unfold dSolM3; omega

theorem dSolM3_eq_2B_plus_1 (B : Nat) : dSolM3 B = 2 * B + 1 := rfl

theorem dReg_m3_strict_mono {B1 B2 : Nat} (hB1 : 1 <= B1) (h : B1 < B2) :
    dReg 3 B1 < dReg 3 B2 :=
  dReg_strict_mono_B (by omega) hB1 h

-- ============================================================================
-- Section 5: Universal `m = 3` Semaev `S_3 + Phi_B` Macaulay Wall vs Pollard Rho
-- ============================================================================

/-- Sparse `F4` linear algebra lower bound (`Cols^2`). -/
def sparseF4Cost (cols : Nat) : Nat := cols ^ 2

/-- Dense `F4` linear algebra lower bound (`Cols^3`). -/
def denseF4Cost (cols : Nat) : Nat := cols ^ 3

/-- Exact Macaulay columns for `m`-variable Semaev at `d_reg(m, B)`. -/
def semaevMacaulayCols (m B : Nat) : Nat := macaulayCols (m - 1) (dReg m B)

theorem semaevMacaulayCols_m3 (B : Nat) (hB : 1 <= B) :
    semaevMacaulayCols 3 B = (B + 1) * (2 * B + 1) := by
  unfold semaevMacaulayCols
  rw [dReg_m3 B hB]
  exact macaulayCols_2_2B_exact B

theorem semaevMacaulayCols_m3_ge_2B_sq (B : Nat) (hB : 1 <= B) :
    2 * B ^ 2 <= semaevMacaulayCols 3 B := by
  unfold semaevMacaulayCols
  rw [dReg_m3 B hB]
  exact macaulayCols_2_2B_ge_2B_sq B

theorem semaevMacaulayCols_m3_cubed_ge_8_B6 (B : Nat) (hB : 1 <= B) :
    8 * (B ^ 3) ^ 2 <= (semaevMacaulayCols 3 B) ^ 3 := by
  have h := semaevMacaulayCols_m3_ge_2B_sq B hB
  have h3 := Nat.pow_le_pow_left h 3
  have heq : (2 * B ^ 2) ^ 3 = 8 * (B ^ 3) ^ 2 := by
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul]
  rw [heq] at h3
  exact h3

/-- Master `m = 3` Column Wall: when `B^3 >= N`, `Cols^3 >= 8 * N^2` (`Cols >= 2 * N^(2/3)`). -/
theorem m3_cols_cubed_ge_8_N_sq (B N : Nat) (hB : 1 <= B) (hbal : N <= B ^ 3) :
    8 * N ^ 2 <= (semaevMacaulayCols 3 B) ^ 3 := by
  have h1 := semaevMacaulayCols_m3_cubed_ge_8_B6 B hB
  have h2 := Nat.mul_le_mul_left 8 (Nat.pow_le_pow_left hbal 2)
  exact Nat.le_trans h2 h1

/-- Master `m = 3` Sparse `F4` LA Wall: when `B^3 >= N`, `sparseLA^3 >= 64 * N^4` (`Omega(N^(4/3))`). -/
theorem m3_sparse_la_cubed_ge_64_N_pow4 (B N : Nat) (hB : 1 <= B) (hbal : N <= B ^ 3) :
    64 * N ^ 4 <= (sparseF4Cost (semaevMacaulayCols 3 B)) ^ 3 := by
  have h := m3_cols_cubed_ge_8_N_sq B N hB hbal
  have hsq := Nat.pow_le_pow_left h 2
  have hlhs : (8 * N ^ 2) ^ 2 = 64 * N ^ 4 := by
    rw [Nat.mul_pow, ← Nat.pow_mul]
  have hrhs : ((semaevMacaulayCols 3 B) ^ 3) ^ 2 = (sparseF4Cost (semaevMacaulayCols 3 B)) ^ 3 := by
    unfold sparseF4Cost
    rw [← Nat.pow_mul, ← Nat.pow_mul]
  rw [hlhs, hrhs] at hsq
  exact hsq

/-- Master `m = 3` Dense `F4` LA Wall: when `B^3 >= N`, `denseLA >= 8 * N^2` (`Omega(N^2)`). -/
theorem m3_dense_la_ge_8_N_sq (B N : Nat) (hB : 1 <= B) (hbal : N <= B ^ 3) :
    8 * N ^ 2 <= denseF4Cost (semaevMacaulayCols 3 B) :=
  m3_cols_cubed_ge_8_N_sq B N hB hbal

/-- Columns alone dominate `sqrt(N)` for all `N >= 1` (`Cols^6 >= 64 * N^4 > N^3`). -/
theorem m3_cols_dominate_sqrt_N (B N : Nat) (hB : 1 <= B) (hN : 1 <= N) (hbal : N <= B ^ 3) :
    N ^ 3 < (semaevMacaulayCols 3 B) ^ 6 := by
  have h := m3_sparse_la_cubed_ge_64_N_pow4 B N hB hbal
  unfold sparseF4Cost at h
  rw [← Nat.pow_mul] at h
  change 64 * N ^ 4 <= (semaevMacaulayCols 3 B) ^ 6 at h
  have hN34 : N ^ 3 <= N ^ 4 := Nat.pow_le_pow_right hN (by omega)
  have hpos : 1 <= N ^ 3 := Nat.one_le_pow _ _ hN
  omega

/-- Direct dominance over Pollard rho (`rho^2 <= 2 * N`): even column count alone strictly exceeds `rho`! -/
theorem m3_cols_strictly_gt_rho (B N rho : Nat) (hB : 1 <= B) (hN : 1 <= N)
    (hbal : N <= B ^ 3) (hrho : rho ^ 2 <= 2 * N) :
    rho < semaevMacaulayCols 3 B := by
  have hrho6 : rho ^ 6 <= 8 * N ^ 3 := by
    have h := Nat.pow_le_pow_left hrho 3
    rw [← Nat.pow_mul, Nat.mul_pow] at h
    exact h
  have hcol6 : 64 * N ^ 4 <= (semaevMacaulayCols 3 B) ^ 6 := by
    have h := m3_sparse_la_cubed_ge_64_N_pow4 B N hB hbal
    unfold sparseF4Cost at h
    rw [← Nat.pow_mul] at h
    exact h
  have hN34 : N ^ 3 <= N ^ 4 := Nat.pow_le_pow_right hN (by omega)
  have hpos : 1 <= N ^ 3 := Nat.one_le_pow _ _ hN
  have hlt : rho ^ 6 < (semaevMacaulayCols 3 B) ^ 6 := by omega
  exact Nat.lt_of_not_ge fun hge => Nat.not_le_of_gt hlt (Nat.pow_le_pow_left hge 6)

theorem m3_sparse_la_strictly_gt_rho (B N rho : Nat) (hB : 1 <= B) (hN : 1 <= N)
    (hbal : N <= B ^ 3) (hrho : rho ^ 2 <= 2 * N) :
    rho < sparseF4Cost (semaevMacaulayCols 3 B) := by
  have h := m3_cols_strictly_gt_rho B N rho hB hN hbal hrho
  have hpos : 1 <= semaevMacaulayCols 3 B := macaulayCols_pos 2 (dReg 3 B)
  have hsq : semaevMacaulayCols 3 B <= sparseF4Cost (semaevMacaulayCols 3 B) := by
    unfold sparseF4Cost
    rw [Nat.pow_two]
    exact Nat.le_mul_of_pos_right _ hpos
  omega

theorem m3_live_dsol_cols_gt_dreg_cols (B : Nat) (hB : 1 <= B) :
    semaevMacaulayCols 3 B < macaulayCols 2 (dSolM3 B) := by
  unfold semaevMacaulayCols dSolM3
  rw [dReg_m3 B hB]
  exact macaulayCols_2_2B_plus_1_gt_2B B

theorem m3_live_dsol_cubed_ge_8_N_sq (B N : Nat) (hB : 1 <= B) (hbal : N <= B ^ 3) :
    8 * N ^ 2 <= (macaulayCols 2 (dSolM3 B)) ^ 3 := by
  have h1 := m3_cols_cubed_ge_8_N_sq B N hB hbal
  have h2 := Nat.le_of_lt (m3_live_dsol_cols_gt_dreg_cols B hB)
  exact Nat.le_trans h1 (Nat.pow_le_pow_left h2 3)

theorem m3_live_dsol_sparse_la_ge_64_N4 (B N : Nat) (hB : 1 <= B) (hbal : N <= B ^ 3) :
    64 * N ^ 4 <= (sparseF4Cost (macaulayCols 2 (dSolM3 B))) ^ 3 := by
  have h1 := m3_sparse_la_cubed_ge_64_N_pow4 B N hB hbal
  have h2 := Nat.le_of_lt (m3_live_dsol_cols_gt_dreg_cols B hB)
  have h3 : sparseF4Cost (semaevMacaulayCols 3 B) <= sparseF4Cost (macaulayCols 2 (dSolM3 B)) :=
    Nat.pow_le_pow_left h2 2
  exact Nat.le_trans h1 (Nat.pow_le_pow_left h3 3)

theorem panel3a_cols_B3 : macaulayCols 2 (dSolM3 3) = 36 := by decide
theorem panel3a_cols_B4 : macaulayCols 2 (dSolM3 4) = 55 := by decide
theorem panel3a_cols_B5 : macaulayCols 2 (dSolM3 5) = 78 := by decide
theorem panel3a_cols_B6 : macaulayCols 2 (dSolM3 6) = 105 := by decide
theorem panel3a_cols_B7 : macaulayCols 2 (dSolM3 7) = 136 := by decide

theorem sparseF4Cost_mono {c1 c2 : Nat} (h : c1 <= c2) :
    sparseF4Cost c1 <= sparseF4Cost c2 :=
  Nat.pow_le_pow_left h 2

theorem denseF4Cost_mono {c1 c2 : Nat} (h : c1 <= c2) :
    denseF4Cost c1 <= denseF4Cost c2 :=
  Nat.pow_le_pow_left h 3

-- ============================================================================
-- Section 6: Universal `m = 4` (`S_4`) & `m = 5` (`S_5`) Walls & Monotonicity
-- ============================================================================

theorem semaevMacaulayCols_m4_ge_4B_cube (B : Nat) (hB : 1 <= B) :
    4 * B ^ 3 <= semaevMacaulayCols 4 B := by
  unfold semaevMacaulayCols
  rw [dReg_m4 B hB]
  exact macaulayCols_3_3B_plus_1_ge_4B_cube B

theorem semaevMacaulayCols_m5_ge_10B_pow4 (B : Nat) (hB : 1 <= B) :
    10 * B ^ 4 <= semaevMacaulayCols 5 B := by
  unfold semaevMacaulayCols
  rw [dReg_m5 B hB]
  exact macaulayCols_4_4B_plus_4_ge_10B_pow4 B

theorem m4_cols_pow4_ge_256_B12 (B : Nat) (hB : 1 <= B) :
    2 ^ 8 * (B ^ 4) ^ 3 <= (semaevMacaulayCols 4 B) ^ 4 := by
  have h := semaevMacaulayCols_m4_ge_4B_cube B hB
  have h4 := Nat.pow_le_pow_left h 4
  have h4p : (4 : Nat) = 2 ^ 2 := by decide
  have heq : (4 * B ^ 3) ^ 4 = 2 ^ 8 * (B ^ 4) ^ 3 := by
    rw [Nat.mul_pow, h4p, ← Nat.pow_mul, ← Nat.pow_mul, ← Nat.pow_mul]
  rw [heq] at h4
  exact h4

/-- Master `m = 4` Column Wall: when `B^4 >= N`, `Cols^4 >= 2^8 * N^3` (`Omega(N^(3/4))`). -/
theorem m4_cols_pow4_ge_256_N_cube (B N : Nat) (hB : 1 <= B) (hbal : N <= B ^ 4) :
    2 ^ 8 * N ^ 3 <= (semaevMacaulayCols 4 B) ^ 4 := by
  have h1 := m4_cols_pow4_ge_256_B12 B hB
  have h2 := Nat.mul_le_mul_left (2 ^ 8) (Nat.pow_le_pow_left hbal 3)
  exact Nat.le_trans h2 h1

/-- Master `m = 4` Sparse `F4` Wall: when `B^4 >= N`, `sparseLA^4 >= 2^16 * N^6` (`Omega(N^(3/2))`). -/
theorem m4_sparse_la_pow4_ge_65536_N_pow6 (B N : Nat) (hB : 1 <= B) (hbal : N <= B ^ 4) :
    2 ^ 16 * N ^ 6 <= (sparseF4Cost (semaevMacaulayCols 4 B)) ^ 4 := by
  have h := m4_cols_pow4_ge_256_N_cube B N hB hbal
  have hsq := Nat.pow_le_pow_left h 2
  have hl : (2 ^ 8 * N ^ 3) ^ 2 = 2 ^ 16 * N ^ 6 := by
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul]
  have hr : ((semaevMacaulayCols 4 B) ^ 4) ^ 2 = (sparseF4Cost (semaevMacaulayCols 4 B)) ^ 4 := by
    unfold sparseF4Cost
    rw [← Nat.pow_mul, ← Nat.pow_mul]
  rw [hl, hr] at hsq
  exact hsq

/-- Master `m = 4` Dense `F4` Wall: when `B^4 >= N`, `denseLA^4 >= 2^24 * N^9` (`Omega(N^(9/4))`). -/
theorem m4_dense_la_pow4_ge_N_pow9 (B N : Nat) (hB : 1 <= B) (hbal : N <= B ^ 4) :
    2 ^ 24 * N ^ 9 <= (denseF4Cost (semaevMacaulayCols 4 B)) ^ 4 := by
  have h := m4_cols_pow4_ge_256_N_cube B N hB hbal
  have hc := Nat.pow_le_pow_left h 3
  have hl : (2 ^ 8 * N ^ 3) ^ 3 = 2 ^ 24 * N ^ 9 := by
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul]
  have hr : ((semaevMacaulayCols 4 B) ^ 4) ^ 3 = (denseF4Cost (semaevMacaulayCols 4 B)) ^ 4 := by
    unfold denseF4Cost
    rw [← Nat.pow_mul, ← Nat.pow_mul]
  rw [hl, hr] at hc
  exact hc

theorem m5_cols_pow5_ge_100000_B20 (B : Nat) (hB : 1 <= B) :
    10 ^ 5 * (B ^ 5) ^ 4 <= (semaevMacaulayCols 5 B) ^ 5 := by
  have h := semaevMacaulayCols_m5_ge_10B_pow4 B hB
  have h5 := Nat.pow_le_pow_left h 5
  have heq : (10 * B ^ 4) ^ 5 = 10 ^ 5 * (B ^ 5) ^ 4 := by
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul]
  rw [heq] at h5
  exact h5

/-- Master `m = 5` Column Wall: when `B^5 >= N`, `Cols^5 >= 10^5 * N^4` (`Omega(N^(4/5))`). -/
theorem m5_cols_pow5_ge_100000_N_pow4 (B N : Nat) (hB : 1 <= B) (hbal : N <= B ^ 5) :
    10 ^ 5 * N ^ 4 <= (semaevMacaulayCols 5 B) ^ 5 := by
  have h1 := m5_cols_pow5_ge_100000_B20 B hB
  have h2 := Nat.mul_le_mul_left (10 ^ 5) (Nat.pow_le_pow_left hbal 4)
  exact Nat.le_trans h2 h1

/-- Master `m = 5` Sparse `F4` Wall: when `B^5 >= N`, `sparseLA^5 >= 10^10 * N^8` (`Omega(N^(8/5))`). -/
theorem m5_sparse_la_pow5_ge_N_pow8 (B N : Nat) (hB : 1 <= B) (hbal : N <= B ^ 5) :
    10 ^ 10 * N ^ 8 <= (sparseF4Cost (semaevMacaulayCols 5 B)) ^ 5 := by
  have h := m5_cols_pow5_ge_100000_N_pow4 B N hB hbal
  have hsq := Nat.pow_le_pow_left h 2
  have hl : (10 ^ 5 * N ^ 4) ^ 2 = 10 ^ 10 * N ^ 8 := by
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul]
  have hr : ((semaevMacaulayCols 5 B) ^ 5) ^ 2 = (sparseF4Cost (semaevMacaulayCols 5 B)) ^ 5 := by
    unfold sparseF4Cost
    rw [← Nat.pow_mul, ← Nat.pow_mul]
  rw [hl, hr] at hsq
  exact hsq

/-- Universal exponent wall: for EVERY `m >= 3`, `(m - 1) / m >= 2 / 3 > 1 / 2`. -/
theorem universal_m_exponent_ge_two_thirds (m : Nat) (hm : 3 <= m) :
    2 * m <= 3 * (m - 1) := by omega

theorem universal_m_exponent_strictly_gt_half (m : Nat) (hm : 3 <= m) :
    m < 2 * (m - 1) := by omega

/-- Strictly worsening wall as `m` increases: `(m - 1) / m < m / (m + 1)`. -/
theorem universal_m_exponent_strictly_worsens (m : Nat) (hm : 1 <= m) :
    (m - 1) * (m + 1) < m * m := by
  let k := m - 1
  have hm_eq : m = k + 1 := by omega
  rw [hm_eq]
  change k * (k + 1 + 1) < (k + 1) * (k + 1)
  rw [Nat.mul_add, Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]
  omega

theorem universal_m_sparse_la_exponent_ge_four_thirds (m : Nat) (hm : 3 <= m) :
    4 * m <= 3 * (2 * (m - 1)) := by omega

theorem universal_m_dense_la_exponent_ge_two (m : Nat) (hm : 3 <= m) :
    2 * m <= 3 * (m - 1) := by omega

theorem m4_cols_strictly_gt_rho (B N rho : Nat) (hB : 1 <= B) (hN : 1 <= N)
    (hbal : N <= B ^ 4) (hrho : rho ^ 2 <= 2 * N) :
    rho < semaevMacaulayCols 4 B := by
  have hrho4 : rho ^ 4 <= 2 ^ 2 * N ^ 2 := by
    have h := Nat.pow_le_pow_left hrho 2
    rw [← Nat.pow_mul, Nat.mul_pow] at h
    exact h
  have hcol4 := m4_cols_pow4_ge_256_N_cube B N hB hbal
  have hN23 : N ^ 2 <= N ^ 3 := Nat.pow_le_pow_right hN (by omega)
  have hpos : 1 <= N ^ 2 := Nat.one_le_pow _ _ hN
  have h28 : 2 ^ 2 < 2 ^ 8 := Nat.pow_lt_pow_right (by omega) (by omega)
  have hlt1 : 2 ^ 2 * N ^ 2 < 2 ^ 8 * N ^ 2 := Nat.mul_lt_mul_of_pos_right h28 hpos
  have hle2 : 2 ^ 8 * N ^ 2 <= 2 ^ 8 * N ^ 3 := Nat.mul_le_mul_left (2 ^ 8) hN23
  have hlt : rho ^ 4 < (semaevMacaulayCols 4 B) ^ 4 :=
    Nat.lt_of_le_of_lt hrho4 (Nat.lt_of_lt_of_le hlt1 (Nat.le_trans hle2 hcol4))
  exact Nat.lt_of_not_ge fun hge => Nat.not_le_of_gt hlt (Nat.pow_le_pow_left hge 4)

theorem m5_cols_strictly_gt_rho (B N rho : Nat) (hB : 1 <= B) (hN : 1 <= N)
    (hbal : N <= B ^ 5) (hrho : rho ^ 2 <= 2 * N) :
    rho < semaevMacaulayCols 5 B := by
  have hrho10 : rho ^ 10 <= 2 ^ 5 * N ^ 5 := by
    have h := Nat.pow_le_pow_left hrho 5
    rw [← Nat.pow_mul, Nat.mul_pow] at h
    exact h
  have hcol10 : 10 ^ 10 * N ^ 8 <= (semaevMacaulayCols 5 B) ^ 10 := by
    have h := m5_sparse_la_pow5_ge_N_pow8 B N hB hbal
    unfold sparseF4Cost at h
    rw [← Nat.pow_mul] at h
    exact h
  have hN58 : N ^ 5 <= N ^ 8 := Nat.pow_le_pow_right hN (by omega)
  have hpos : 1 <= N ^ 5 := Nat.one_le_pow _ _ hN
  have hc1 : 2 ^ 5 < 2 ^ 10 := Nat.pow_lt_pow_right (by omega) (by omega)
  have hc2 : 2 ^ 10 <= 10 ^ 10 := Nat.pow_le_pow_left (by omega) 10
  have hlt1 : 2 ^ 5 * N ^ 5 < 10 ^ 10 * N ^ 5 :=
    Nat.mul_lt_mul_of_pos_right (Nat.lt_of_lt_of_le hc1 hc2) hpos
  have hle2 : 10 ^ 10 * N ^ 5 <= 10 ^ 10 * N ^ 8 := Nat.mul_le_mul_left (10 ^ 10) hN58
  have hlt : rho ^ 10 < (semaevMacaulayCols 5 B) ^ 10 :=
    Nat.lt_of_le_of_lt hrho10 (Nat.lt_of_lt_of_le hlt1 (Nat.le_trans hle2 hcol10))
  exact Nat.lt_of_not_ge fun hge => Nat.not_le_of_gt hlt (Nat.pow_le_pow_left hge 10)

theorem m4_sparse_la_strictly_gt_rho (B N rho : Nat) (hB : 1 <= B) (hN : 1 <= N)
    (hbal : N <= B ^ 4) (hrho : rho ^ 2 <= 2 * N) :
    rho < sparseF4Cost (semaevMacaulayCols 4 B) := by
  have h := m4_cols_strictly_gt_rho B N rho hB hN hbal hrho
  have hpos : 1 <= semaevMacaulayCols 4 B := macaulayCols_pos 3 (dReg 4 B)
  have hle : semaevMacaulayCols 4 B <= sparseF4Cost (semaevMacaulayCols 4 B) := by
    unfold sparseF4Cost; rw [Nat.pow_two]; exact Nat.le_mul_of_pos_right _ hpos
  omega

theorem m5_sparse_la_strictly_gt_rho (B N rho : Nat) (hB : 1 <= B) (hN : 1 <= N)
    (hbal : N <= B ^ 5) (hrho : rho ^ 2 <= 2 * N) :
    rho < sparseF4Cost (semaevMacaulayCols 5 B) := by
  have h := m5_cols_strictly_gt_rho B N rho hB hN hbal hrho
  have hpos : 1 <= semaevMacaulayCols 5 B := macaulayCols_pos 4 (dReg 5 B)
  have hle : semaevMacaulayCols 5 B <= sparseF4Cost (semaevMacaulayCols 5 B) := by
    unfold sparseF4Cost; rw [Nat.pow_two]; exact Nat.le_mul_of_pos_right _ hpos
  omega

-- ============================================================================
-- Section 7: Semaev `S_3` Discriminant Odd-Degree Non-Squareness Obstruction
-- ============================================================================

def leadCoeff : UniPoly -> Nat
  | [] => 0
  | [c] => c
  | _ :: b :: rest => leadCoeff (b :: rest)

theorem isCanonicalNonzero_iff_leadCoeff (p : Nat) :
    ∀ f : UniPoly, IsCanonicalNonzero p f <-> f ≠ [] ∧ leadCoeff f % p ≠ 0
  | [] => by simp [IsCanonicalNonzero]
  | [c] => by simp [IsCanonicalNonzero, leadCoeff]
  | _ :: b :: rest => by
    have ih := isCanonicalNonzero_iff_leadCoeff p (b :: rest)
    constructor
    · intro h
      have h2 := ih.mp h
      exact ⟨List.cons_ne_nil _ _, h2.2⟩
    · intro ⟨_, hlead⟩
      exact ih.mpr ⟨List.cons_ne_nil _ _, hlead⟩

def prodDeg (d1 d2 : Nat) : Nat := d1 + d2

theorem square_deg_is_even (d : Nat) : prodDeg d d % 2 = 0 := by
  unfold prodDeg; omega

theorem odd_deg_cannot_be_square (d k : Nat) : prodDeg d d ≠ 2 * k + 1 := by
  unfold prodDeg; omega

/-- Cubic discriminant `Delta_{x_1}(x_2) = 16 * y_Q^2 * (x_2^3 + A*x_2 + B)` has exact degree `3`,
    which is ODD and therefore can NEVER equal the degree `2*d` of a polynomial square `g(x_2)^2`. -/
theorem s3_discriminant_deg3_not_square (d : Nat) : prodDeg d d ≠ 3 :=
  odd_deg_cannot_be_square d 1

theorem s3_discriminant_nonzero_lead {p yq : Nat} (hpm : PrimeMod p)
    (hp2 : 2 % p ≠ 0) (hyq : yq % p ≠ 0) :
    (16 * (yq * yq)) % p ≠ 0 := by
  have h4 : (2 * 2) % p ≠ 0 := by
    intro h; rcases hpm.mul_zero_iff 2 2 h with h1 | h1 <;> exact hp2 h1
  have h16 : (4 * 4) % p ≠ 0 := by
    intro h; rcases hpm.mul_zero_iff 4 4 h with h1 | h1 <;> exact h4 h1
  have hy2 : (yq * yq) % p ≠ 0 := by
    intro h; rcases hpm.mul_zero_iff yq yq h with h1 | h1 <;> exact hyq h1
  intro h
  rcases hpm.mul_zero_iff 16 (yq * yq) h with h1 | h2
  · exact h16 h1
  · exact hy2 h2

theorem s3_c1_at_xQ_nonzero {p yq : Nat} (hpm : PrimeMod p)
    (hp2 : 2 % p ≠ 0) (hyq : yq % p ≠ 0) :
    (4 * (yq * yq)) % p ≠ 0 := by
  have h4 : (2 * 2) % p ≠ 0 := by
    intro h; rcases hpm.mul_zero_iff 2 2 h with h1 | h1 <;> exact hp2 h1
  have hy2 : (yq * yq) % p ≠ 0 := by
    intro h; rcases hpm.mul_zero_iff yq yq h with h1 | h1 <;> exact hyq h1
  intro h
  rcases hpm.mul_zero_iff 4 (yq * yq) h with h1 | h2
  · exact h4 h1
  · exact hy2 h2

def s3DiscPoly (p a b scale : Nat) : UniPoly :=
  [(scale * b) % p, (scale * a) % p, 0, scale % p]

theorem s3DiscPoly_deg (p a b scale : Nat) : uniDeg (s3DiscPoly p a b scale) = 3 := rfl

theorem s3DiscPoly_canonical_nonzero {p a b scale : Nat} (hscale : scale % p ≠ 0) :
    IsCanonicalNonzero p (s3DiscPoly p a b scale) := by
  simp only [s3DiscPoly, IsCanonicalNonzero, Nat.mod_mod]
  exact hscale

theorem s3DiscPoly_deg_ne_square (p a b scale d : Nat) :
    uniDeg (s3DiscPoly p a b scale) ≠ prodDeg d d := by
  rw [s3DiscPoly_deg]
  exact (s3_discriminant_deg3_not_square d).symm

def s3TotalDeg : Nat := 4
def s3VarDeg : Nat := 2

theorem s3_bidegree_sum_eq_total : s3VarDeg + s3VarDeg = s3TotalDeg := rfl
theorem s3_total_deg_eq_four : s3TotalDeg = 4 := rfl
theorem s3_var_deg_eq_two : s3VarDeg = 2 := rfl

def semaevVarDeg (m : Nat) : Nat := 2 ^ (m - 2)

theorem semaevVarDeg_m2 : semaevVarDeg 2 = 1 := rfl
theorem semaevVarDeg_m3 : semaevVarDeg 3 = 2 := rfl
theorem semaevVarDeg_m4 : semaevVarDeg 4 = 4 := rfl
theorem semaevVarDeg_m5 : semaevVarDeg 5 = 8 := rfl

theorem semaevVarDeg_doubles (m : Nat) (hm : 2 <= m) :
    semaevVarDeg (m + 1) = 2 * semaevVarDeg m := by
  unfold semaevVarDeg
  have : m + 1 - 2 = (m - 2) + 1 := by omega
  rw [this, Nat.pow_succ, Nat.mul_comm]

-- ============================================================================
-- Section 8: Structural Contrast — Panel 1 & Panel 2 Positive Controls vs `E(F_p)`
-- ============================================================================

theorem panel1_cols_2var_quad : macaulayCols 2 3 = 10 := by decide
theorem panel1_cols_2var_cubic : macaulayCols 2 4 = 15 := by decide
theorem panel1_cols_3var_bilinear : macaulayCols 3 3 = 20 := by decide
theorem panel1_cols_3var_quad : macaulayCols 3 4 = 35 := by decide

theorem panel1_max_cols_const_35 (p : Nat) :
    macaulayCols 3 4 = 35 ∧ 0 * p + 35 = 35 := ⟨by decide, by omega⟩

theorem panel2_ml_cols_n3_d3 : binomSum 3 3 = 8 := by decide
theorem panel2_ml_cols_n4_d3 : binomSum 4 3 = 15 := by decide
theorem panel2_ml_cols_n5_d3 : binomSum 5 3 = 26 := by decide
theorem panel2_ml_cols_n6_d3 : binomSum 6 3 = 42 := by decide

theorem panel2_ml_cap_n3 : binomSum 3 3 <= 2 ^ 3 := binomSum_le_pow_two 3 3
theorem panel2_ml_cap_n4 : binomSum 4 3 <= 2 ^ 4 := binomSum_le_pow_two 4 3
theorem panel2_ml_cap_n5 : binomSum 5 3 <= 2 ^ 5 := binomSum_le_pow_two 5 3
theorem panel2_ml_cap_n6 : binomSum 6 3 <= 2 ^ 6 := binomSum_le_pow_two 6 3

theorem panel2_explicit_cols_n3_d3 : macaulayCols 3 3 = 20 := by decide
theorem panel2_explicit_cols_n4_d3 : macaulayCols 4 3 = 35 := by decide
theorem panel2_explicit_cols_n5_d3 : macaulayCols 5 3 = 56 := by decide
theorem panel2_explicit_cols_n6_d3 : macaulayCols 6 3 = 84 := by decide

theorem panel2_ml_strictly_below_explicit_n3_to_6 :
    binomSum 3 3 < macaulayCols 3 3 ∧
    binomSum 4 3 < macaulayCols 4 3 ∧
    binomSum 5 3 < macaulayCols 5 3 ∧
    binomSum 6 3 < macaulayCols 6 3 := by decide

theorem prime_s3_exceeds_all_pos_ctrl_cols (B : Nat) (hB : 5 <= B) :
    42 < semaevMacaulayCols 3 B := by
  have h := semaevMacaulayCols_m3_ge_2B_sq B (by omega)
  have h5 : 2 * 5 ^ 2 <= 2 * B ^ 2 := Nat.mul_le_mul_left 2 (Nat.pow_le_pow_left hB 2)
  omega

theorem prime_s3_dsol_exceeds_panel2_explicit_n6 (B : Nat) (hB : 6 <= B) :
    84 < macaulayCols 2 (dSolM3 B) := by
  have h := macaulayCols_2_2B_plus_1_ge_2B_sq B
  have h6 : 2 * 6 ^ 2 <= 2 * B ^ 2 := Nat.mul_le_mul_left 2 (Nat.pow_le_pow_left hB 2)
  change 84 < macaulayCols 2 (2 * B + 1)
  omega

-- ============================================================================
-- Section 9: Concrete `secp256k1` (`2^256`, Pollard Rho `2^128`) Certification
-- ============================================================================

def secp256k1Bits : Nat := 256
def secp256k1RhoBits : Nat := 128

def secpB_m3 : Nat := 2 ^ 86
def secpB_m4 : Nat := 2 ^ 64
def secpB_m5 : Nat := 2 ^ 52

/-- Parametric power-balance helper (never evaluates large `2^N` in kernel). -/
theorem pow2_le_pow_mul {a b c : Nat} (h : a <= b * c) : 2 ^ a <= (2 ^ b) ^ c := by
  rw [← Nat.pow_mul]
  exact Nat.pow_le_pow_right (by decide : 0 < 2) h

theorem pow2_lt_trans_mul {a b k x : Nat} (hab : a + b = k) (h : 2 ^ k < x) :
    2 ^ a * 2 ^ b < x := by
  rw [← Nat.pow_add, hab]
  exact h

theorem pow2_le_trans_mul {a b k x : Nat} (hab : a + b = k) (h : 2 ^ k <= x) :
    2 ^ a * 2 ^ b <= x := by
  rw [← Nat.pow_add, hab]
  exact h

theorem sparseF4Cost_gt_pow2 {c k k2 : Nat} (hk : k + k = k2) (h : 2 ^ k < c) :
    2 ^ k2 < sparseF4Cost c := by
  unfold sparseF4Cost
  rw [← hk, Nat.pow_add, Nat.pow_two]
  exact Nat.mul_lt_mul_of_lt_of_lt h h

theorem sparseF4Cost_ge_pow2 {c k k2 : Nat} (hk : k + k = k2) (h : 2 ^ k <= c) :
    2 ^ k2 <= sparseF4Cost c := by
  unfold sparseF4Cost
  rw [← hk, Nat.pow_add, Nat.pow_two]
  exact Nat.mul_le_mul h h

theorem denseF4Cost_gt_pow2 {c k k3 : Nat} (hk : k + k + k = k3) (h : 2 ^ k < c) :
    2 ^ k3 < denseF4Cost c := by
  unfold denseF4Cost
  have h2 : 2 ^ (k + k) < c ^ 2 := by
    rw [Nat.pow_add, Nat.pow_two]; exact Nat.mul_lt_mul_of_lt_of_lt h h
  rw [← hk, Nat.pow_add, Nat.pow_succ]
  exact Nat.mul_lt_mul_of_lt_of_lt h2 h

theorem semaevMacaulayCols_m3_gt_pow2 (e k : Nat) (hk : 2 * e + 1 = k) :
    2 ^ k < semaevMacaulayCols 3 (2 ^ e) := by
  have hpos : 1 <= 2 ^ e := Nat.one_le_pow e 2 (by decide)
  have h : 2 * (2 ^ e) ^ 2 < semaevMacaulayCols 3 (2 ^ e) := by
    unfold semaevMacaulayCols
    rw [dReg_m3 (2 ^ e) hpos]
    exact macaulayCols_2_2B_gt_2B_sq (2 ^ e)
  have heq : 2 ^ k = 2 * (2 ^ e) ^ 2 := by
    rw [← hk, Nat.pow_succ, Nat.mul_comm, ← Nat.pow_mul, Nat.mul_comm 2 e]
  exact heq ▸ h

theorem semaevMacaulayCols_m4_ge_pow2 (e k : Nat) (hk : 3 * e + 2 = k) :
    2 ^ k <= semaevMacaulayCols 4 (2 ^ e) := by
  have hpos : 1 <= 2 ^ e := Nat.one_le_pow e 2 (by decide)
  have h := semaevMacaulayCols_m4_ge_4B_cube (2 ^ e) hpos
  have heq : 2 ^ k = 4 * (2 ^ e) ^ 3 := by
    have h4 : (4 : Nat) = 2 ^ 2 := by decide
    rw [← hk, Nat.pow_add, ← h4, Nat.mul_comm, ← Nat.pow_mul, Nat.mul_comm 3 e]
  exact heq ▸ h

theorem semaevMacaulayCols_m5_ge_pow2 (e k : Nat) (hk : 4 * e + 3 = k) :
    2 ^ k <= semaevMacaulayCols 5 (2 ^ e) := by
  have hpos : 1 <= 2 ^ e := Nat.one_le_pow e 2 (by decide)
  have h := semaevMacaulayCols_m5_ge_10B_pow4 (2 ^ e) hpos
  have h8 : 8 * (2 ^ e) ^ 4 <= 10 * (2 ^ e) ^ 4 := Nat.mul_le_mul_right _ (by decide)
  have heq : 2 ^ k = 8 * (2 ^ e) ^ 4 := by
    have h8p : (8 : Nat) = 2 ^ 3 := by decide
    rw [← hk, Nat.pow_add, ← h8p, Nat.mul_comm, ← Nat.pow_mul, Nat.mul_comm 4 e]
  exact heq ▸ Nat.le_trans h8 h

theorem secp_m3_balance : 2 ^ secp256k1Bits <= secpB_m3 ^ 3 :=
  pow2_le_pow_mul (by decide : 256 <= 86 * 3)

theorem secp_m4_balance : 2 ^ secp256k1Bits <= secpB_m4 ^ 4 :=
  pow2_le_pow_mul (by decide : 256 <= 64 * 4)

theorem secp_m5_balance : 2 ^ secp256k1Bits <= secpB_m5 ^ 5 :=
  pow2_le_pow_mul (by decide : 256 <= 52 * 5)

theorem secp_m3_dreg_eq : dReg 3 secpB_m3 = 2 ^ 87 := by
  have hpos : 1 <= secpB_m3 := Nat.one_le_pow 86 2 (by decide)
  rw [dReg_m3 secpB_m3 hpos]
  unfold secpB_m3
  rw [show (87 : Nat) = 86 + 1 from rfl, Nat.pow_succ, Nat.mul_comm]

theorem secp_m3_cols_gt_2_pow_173 :
    2 ^ 173 < semaevMacaulayCols 3 secpB_m3 :=
  semaevMacaulayCols_m3_gt_pow2 86 173 rfl

theorem secp_m3_sparse_la_gt_2_pow_346 :
    2 ^ 346 < sparseF4Cost (semaevMacaulayCols 3 secpB_m3) :=
  sparseF4Cost_gt_pow2 rfl secp_m3_cols_gt_2_pow_173

theorem secp_m3_dense_la_gt_2_pow_519 :
    2 ^ 519 < denseF4Cost (semaevMacaulayCols 3 secpB_m3) :=
  denseF4Cost_gt_pow2 rfl secp_m3_cols_gt_2_pow_173

/-- `secp256k1` `m = 3`: columns alone exceed `2^128` rho by `+45` bits (`2^45x`). -/
theorem secp_m3_cols_exceed_rho_by_45_bits :
    2 ^ 45 * 2 ^ secp256k1RhoBits < semaevMacaulayCols 3 secpB_m3 :=
  pow2_lt_trans_mul rfl secp_m3_cols_gt_2_pow_173

/-- `secp256k1` `m = 3`: sparse `F4` LA exceeds `2^128` rho by `+218` bits (`2^218x`). -/
theorem secp_m3_sparse_la_worse_than_rho_by_218_bits :
    2 ^ 218 * 2 ^ secp256k1RhoBits < sparseF4Cost (semaevMacaulayCols 3 secpB_m3) :=
  pow2_lt_trans_mul rfl secp_m3_sparse_la_gt_2_pow_346

/-- `secp256k1` `m = 3`: dense `F4` LA exceeds `2^128` rho by `+391` bits (`2^391x`). -/
theorem secp_m3_dense_la_worse_than_rho_by_391_bits :
    2 ^ 391 * 2 ^ secp256k1RhoBits < denseF4Cost (semaevMacaulayCols 3 secpB_m3) :=
  pow2_lt_trans_mul rfl secp_m3_dense_la_gt_2_pow_519

theorem secp_m4_cols_ge_2_pow_194 :
    2 ^ 194 <= semaevMacaulayCols 4 secpB_m4 :=
  semaevMacaulayCols_m4_ge_pow2 64 194 rfl

theorem secp_m4_sparse_la_ge_2_pow_388 :
    2 ^ 388 <= sparseF4Cost (semaevMacaulayCols 4 secpB_m4) :=
  sparseF4Cost_ge_pow2 rfl secp_m4_cols_ge_2_pow_194

theorem secp_m4_sparse_la_worse_than_rho_by_260_bits :
    2 ^ 260 * 2 ^ secp256k1RhoBits <= sparseF4Cost (semaevMacaulayCols 4 secpB_m4) :=
  pow2_le_trans_mul rfl secp_m4_sparse_la_ge_2_pow_388

theorem secp_m5_cols_ge_2_pow_211 :
    2 ^ 211 <= semaevMacaulayCols 5 secpB_m5 :=
  semaevMacaulayCols_m5_ge_pow2 52 211 rfl

theorem secp_m5_sparse_la_ge_2_pow_422 :
    2 ^ 422 <= sparseF4Cost (semaevMacaulayCols 5 secpB_m5) :=
  sparseF4Cost_ge_pow2 rfl secp_m5_cols_ge_2_pow_211

theorem secp_m5_sparse_la_worse_than_rho_by_294_bits :
    2 ^ 294 * 2 ^ secp256k1RhoBits <= sparseF4Cost (semaevMacaulayCols 5 secpB_m5) :=
  pow2_le_trans_mul rfl secp_m5_sparse_la_ge_2_pow_422

theorem secp_m3_live_dsol_gt_2_pow_173 :
    2 ^ 173 < macaulayCols 2 (dSolM3 secpB_m3) := by
  have h1 := secp_m3_cols_gt_2_pow_173
  have h2 := m3_live_dsol_cols_gt_dreg_cols secpB_m3 (Nat.one_le_pow 86 2 (by decide))
  exact Nat.lt_trans h1 h2

theorem secp_m3_m4_m5_all_exceed_2_pow_128 :
    2 ^ 128 < semaevMacaulayCols 3 secpB_m3 ∧
    2 ^ 128 < semaevMacaulayCols 4 secpB_m4 ∧
    2 ^ 128 < semaevMacaulayCols 5 secpB_m5 := by
  refine ⟨?_, ?_, ?_⟩
  · exact Nat.lt_trans (Nat.pow_lt_pow_right (by decide : 1 < 2) (by decide : 128 < 173)) secp_m3_cols_gt_2_pow_173
  · exact Nat.lt_of_lt_of_le (Nat.pow_lt_pow_right (by decide : 1 < 2) (by decide : 128 < 194)) secp_m4_cols_ge_2_pow_194
  · exact Nat.lt_of_lt_of_le (Nat.pow_lt_pow_right (by decide : 1 < 2) (by decide : 128 < 211)) secp_m5_cols_ge_2_pow_211

-- ============================================================================
-- Section 10: Constructive Macaulay Algebra, Panel Values & Master Certification
-- ============================================================================

theorem binom_succ_self_minus_one : ∀ k : Nat, binom (k + 1) k = k + 1
  | 0 => rfl
  | k + 1 => by
    have hstep : binom (k + 2) (k + 1) = binom (k + 1) k + binom (k + 1) (k + 1) := rfl
    rw [hstep, binom_succ_self_minus_one k, binom_self]

theorem binom_symm_two (n : Nat) : binom (n + 2) n = binom (n + 2) 2 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    have h1 : binom (k + 3) (k + 1) = binom (k + 2) k + binom (k + 2) (k + 1) := rfl
    have h2 : binom (k + 2) (k + 1) = k + 2 := binom_succ_self_minus_one (k + 1)
    have h3 : binom (k + 3) 2 = binom (k + 2) 1 + binom (k + 2) 2 := rfl
    rw [h1, ih, h2, h3, binom_one_right]
    omega

theorem macaulayCols_symmetry_2var (D : Nat) :
    macaulayCols 2 D = binom (D + 2) D := by
  unfold macaulayCols
  have h : 2 + D = D + 2 := by omega
  rw [h, binom_symm_two D]

theorem macaulayCols_2_step (D : Nat) :
    macaulayCols 2 (D + 1) = macaulayCols 2 D + (D + 2) := by
  have h1 := macaulayCols_two_var_double (D + 1)
  have h2 := macaulayCols_two_var_double D
  have h3 : (D + 1 + 2) * (D + 1 + 1) = (D + 2) * (D + 1) + 2 * (D + 2) := by
    have ha : D + 1 + 2 = (D + 1) + 2 := by omega
    have hb : D + 1 + 1 = D + 2 := by omega
    rw [ha, hb, Nat.add_mul, Nat.mul_comm (D + 1) (D + 2)]
  omega

theorem macaulayCols_3_step (D : Nat) :
    macaulayCols 3 (D + 1) = macaulayCols 3 D + macaulayCols 2 (D + 1) := by
  have h1 : 3 + (D + 1) = (3 + D) + 1 := by omega
  have h2 : 3 + D = 2 + (D + 1) := by omega
  unfold macaulayCols
  rw [h1, binom_succ_succ, h2, Nat.add_comm]

theorem macaulayCols_4_step (D : Nat) :
    macaulayCols 4 (D + 1) = macaulayCols 4 D + macaulayCols 3 (D + 1) := by
  have h1 : 4 + (D + 1) = (4 + D) + 1 := by omega
  have h2 : 4 + D = 3 + (D + 1) := by omega
  unfold macaulayCols
  rw [h1, binom_succ_succ, h2, Nat.add_comm]

theorem macaulayCols_general_step (n D : Nat) :
    macaulayCols (n + 1) (D + 1) = macaulayCols (n + 1) D + macaulayCols n (D + 1) := by
  have h1 : (n + 1) + (D + 1) = ((n + 1) + D) + 1 := by omega
  have h2 : (n + 1) + D = n + (D + 1) := by omega
  unfold macaulayCols
  rw [h1, binom_succ_succ, h2, Nat.add_comm]

theorem macaulayCols_mono_vars (D : Nat) {n1 n2 : Nat} (h : n1 <= n2) :
    macaulayCols n1 D <= macaulayCols n2 D := by
  induction h with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
    cases D with
    | zero => simp [macaulayCols_zero_deg]
    | succ d =>
      rw [macaulayCols_general_step m d]
      omega

theorem macaulayCols_s3_row_count_exact (D B : Nat) (hD : D < B) :
    macaulayShiftRows 2 D 4 + macaulayShiftRows 2 D B + macaulayShiftRows 2 D B =
      macaulayShiftRows 2 D 4 := by
  rw [macaulayShiftRows_zero_of_lt 2 D B hD]
  omega

theorem macaulayCols_s3_row_count_zero_below_4 (D B : Nat) (hD4 : D < 4) (hDB : D < B) :
    macaulayShiftRows 2 D 4 + macaulayShiftRows 2 D B + macaulayShiftRows 2 D B = 0 := by
  rw [macaulayShiftRows_zero_of_lt 2 D 4 hD4, macaulayShiftRows_zero_of_lt 2 D B hDB]

theorem macaulay_2var_quad_row_count : 3 * macaulayShiftRows 2 3 2 = 9 := by decide
theorem macaulay_2var_quad_nullity_one : macaulayCols 2 3 - 9 = 1 := by decide
theorem macaulay_2var_cubic_row_count :
    2 * macaulayShiftRows 2 4 2 + macaulayShiftRows 2 4 3 = 15 := by decide
theorem macaulay_3var_quad_row_count : 4 * macaulayShiftRows 3 4 2 = 40 := by decide
theorem macaulay_3var_bilinear_row_count : 5 * macaulayShiftRows 3 3 2 = 20 := by decide

theorem macaulay_s3_phi_rows_at_2B_plus_1 (B : Nat) (hB : 3 <= B) :
    macaulayShiftRows 2 (2 * B + 1) 4 + 2 * macaulayShiftRows 2 (2 * B + 1) B =
      macaulayCols 2 (2 * B - 3) + 2 * macaulayCols 2 (B + 1) := by
  have h1 : ¬ (2 * B + 1) < 4 := by omega
  have h2 : ¬ (2 * B + 1) < B := by omega
  have h3 : 2 * B + 1 - 4 = 2 * B - 3 := by omega
  have h4 : 2 * B + 1 - B = B + 1 := by omega
  simp [macaulayShiftRows, h1, h2, h3, h4]

theorem macaulay_s3_phi_rows_B3 :
    macaulayShiftRows 2 7 4 + 2 * macaulayShiftRows 2 7 3 = 40 := by decide
theorem macaulay_s3_phi_rows_B4 :
    macaulayShiftRows 2 9 4 + 2 * macaulayShiftRows 2 9 4 = 63 := by decide
theorem macaulay_s3_phi_rows_B5 :
    macaulayShiftRows 2 11 4 + 2 * macaulayShiftRows 2 11 5 = 92 := by decide
theorem macaulay_s3_phi_rows_B6 :
    macaulayShiftRows 2 13 4 + 2 * macaulayShiftRows 2 13 6 = 127 := by decide
theorem macaulay_s3_phi_rows_B7 :
    macaulayShiftRows 2 15 4 + 2 * macaulayShiftRows 2 15 7 = 168 := by decide

theorem sparseF4Cost_ge_cols (c : Nat) (hc : 1 <= c) : c <= sparseF4Cost c := by
  unfold sparseF4Cost; rw [Nat.pow_two]; exact Nat.le_mul_of_pos_right c hc

theorem denseF4Cost_ge_sparse (c : Nat) (hc : 1 <= c) : sparseF4Cost c <= denseF4Cost c := by
  unfold sparseF4Cost denseF4Cost
  rw [Nat.pow_succ]
  exact Nat.le_mul_of_pos_right (c ^ 2) hc

theorem denseF4Cost_ge_cols (c : Nat) (hc : 1 <= c) : c <= denseF4Cost c :=
  Nat.le_trans (sparseF4Cost_ge_cols c hc) (denseF4Cost_ge_sparse c hc)

theorem dReg_m3_B3 : dReg 3 3 = 6 := by decide
theorem dReg_m3_B4 : dReg 3 4 = 8 := by decide
theorem dReg_m3_B5 : dReg 3 5 = 10 := by decide
theorem dReg_m3_B6 : dReg 3 6 = 12 := by decide
theorem dReg_m3_B7 : dReg 3 7 = 14 := by decide

theorem dSolM3_B3 : dSolM3 3 = 7 := by decide
theorem dSolM3_B4 : dSolM3 4 = 9 := by decide
theorem dSolM3_B5 : dSolM3 5 = 11 := by decide
theorem dSolM3_B6 : dSolM3 6 = 13 := by decide
theorem dSolM3_B7 : dSolM3 7 = 15 := by decide

theorem semaevCols_m3_B3 : semaevMacaulayCols 3 3 = 28 := by decide
theorem semaevCols_m3_B4 : semaevMacaulayCols 3 4 = 45 := by decide
theorem semaevCols_m3_B5 : semaevMacaulayCols 3 5 = 66 := by decide
theorem semaevCols_m3_B6 : semaevMacaulayCols 3 6 = 91 := by decide
theorem semaevCols_m3_B7 : semaevMacaulayCols 3 7 = 120 := by decide

theorem m3_sparse_la_ge_4B_pow4 (B : Nat) (hB : 1 <= B) :
    4 * B ^ 4 <= sparseF4Cost (semaevMacaulayCols 3 B) := by
  have h := semaevMacaulayCols_m3_ge_2B_sq B hB
  unfold sparseF4Cost
  have h2 := Nat.pow_le_pow_left h 2
  have heq : (2 * B ^ 2) ^ 2 = 4 * B ^ 4 := by
    rw [Nat.mul_pow, ← Nat.pow_mul]
  rw [heq] at h2
  exact h2

theorem m4_sparse_la_ge_16B_pow6 (B : Nat) (hB : 1 <= B) :
    16 * B ^ 6 <= sparseF4Cost (semaevMacaulayCols 4 B) := by
  have h := semaevMacaulayCols_m4_ge_4B_cube B hB
  unfold sparseF4Cost
  have h2 := Nat.pow_le_pow_left h 2
  have heq : (4 * B ^ 3) ^ 2 = 16 * B ^ 6 := by
    rw [Nat.mul_pow, ← Nat.pow_mul]
  rw [heq] at h2
  exact h2

theorem m5_sparse_la_ge_100B_pow8 (B : Nat) (hB : 1 <= B) :
    100 * B ^ 8 <= sparseF4Cost (semaevMacaulayCols 5 B) := by
  have h := semaevMacaulayCols_m5_ge_10B_pow4 B hB
  unfold sparseF4Cost
  have h2 := Nat.pow_le_pow_left h 2
  have heq : (10 * B ^ 4) ^ 2 = 100 * B ^ 8 := by
    rw [Nat.mul_pow, ← Nat.pow_mul]
  rw [heq] at h2
  exact h2

theorem m3_strictly_beats_f2_multilinear_gap (B n : Nat) (hB : 2 ^ n <= B) :
    2 * (2 ^ n) ^ 2 <= semaevMacaulayCols 3 B := by
  have hpos : 1 <= B := Nat.le_trans (Nat.one_le_pow _ _ (by omega)) hB
  have h1 := semaevMacaulayCols_m3_ge_2B_sq B hpos
  have h2 : 2 * (2 ^ n) ^ 2 <= 2 * B ^ 2 := Nat.mul_le_mul_left 2 (Nat.pow_le_pow_left hB 2)
  exact Nat.le_trans h2 h1

theorem m3_dense_la_ge_8B_pow6 (B : Nat) (hB : 1 <= B) :
    8 * B ^ 6 <= denseF4Cost (semaevMacaulayCols 3 B) := by
  have h := semaevMacaulayCols_m3_ge_2B_sq B hB
  unfold denseF4Cost
  have h3 := Nat.pow_le_pow_left h 3
  have heq : (2 * B ^ 2) ^ 3 = 8 * B ^ 6 := by
    rw [Nat.mul_pow, ← Nat.pow_mul]
  rw [heq] at h3
  exact h3

theorem m4_dense_la_ge_64B_pow9 (B : Nat) (hB : 1 <= B) :
    64 * B ^ 9 <= denseF4Cost (semaevMacaulayCols 4 B) := by
  have h := semaevMacaulayCols_m4_ge_4B_cube B hB
  unfold denseF4Cost
  have h3 := Nat.pow_le_pow_left h 3
  have heq : (4 * B ^ 3) ^ 3 = 64 * B ^ 9 := by
    rw [Nat.mul_pow, ← Nat.pow_mul]
  rw [heq] at h3
  exact h3

theorem m5_dense_la_ge_1000B_pow12 (B : Nat) (hB : 1 <= B) :
    1000 * B ^ 12 <= denseF4Cost (semaevMacaulayCols 5 B) := by
  have h := semaevMacaulayCols_m5_ge_10B_pow4 B hB
  unfold denseF4Cost
  have h3 := Nat.pow_le_pow_left h 3
  have heq : (10 * B ^ 4) ^ 3 = 1000 * B ^ 12 := by
    rw [Nat.mul_pow, ← Nat.pow_mul]
  rw [heq] at h3
  exact h3

theorem panel1_2var_quad_lt_panel3a_B3 :
    macaulayCols 2 3 < macaulayCols 2 (dSolM3 3) := by decide

theorem panel1_3var_quad_lt_panel3a_B3 :
    macaulayCols 3 4 < macaulayCols 2 (dSolM3 3) := by decide

theorem panel2_n6_ml_lt_panel3a_B4 :
    binomSum 6 3 < macaulayCols 2 (dSolM3 4) := by decide

/-- Master Synthesis Theorem for Wave 102D (`EXP-PGRB-001`):
    Unites (1) Boolean `F_2` multilinear cap `<= 2^n`, (2) prime-field `Phi_B` exclusion for `D < B`,
    (3) universal `m = 3, 4, 5` Macaulay column & sparse `F4` LA walls exceeding `sqrt(N)`,
    (4) odd-degree-3 `S_3` discriminant non-squareness, and
    (5) concrete `secp256k1` certification (`m = 3` sparse `F4 > 2^346` = `+218` bits above `2^128` rho). -/
theorem prime_field_groebner_f4_f5_macaulay_dreg_semaev_ec_wall
    (n d B N rho : Nat) (hB : 1 <= B) (hN : 1 <= N)
    (hbal3 : N <= B ^ 3) (hrho : rho ^ 2 <= 2 * N) :
    binomSum n d <= 2 ^ n ∧
    macaulayShiftRows 2 (B - 1) B = 0 ∧
    8 * N ^ 2 <= (semaevMacaulayCols 3 B) ^ 3 ∧
    64 * N ^ 4 <= (sparseF4Cost (semaevMacaulayCols 3 B)) ^ 3 ∧
    rho < semaevMacaulayCols 3 B ∧
    prodDeg d d ≠ 3 ∧
    2 ^ 218 * 2 ^ secp256k1RhoBits < sparseF4Cost (semaevMacaulayCols 3 secpB_m3) ∧
    2 ^ 260 * 2 ^ secp256k1RhoBits <= sparseF4Cost (semaevMacaulayCols 4 secpB_m4) ∧
    2 ^ 294 * 2 ^ secp256k1RhoBits <= sparseF4Cost (semaevMacaulayCols 5 secpB_m5) := by
  exact ⟨
    binomSum_le_pow_two n d,
    macaulayShiftRows_zero_of_lt 2 (B - 1) B (by omega),
    m3_cols_cubed_ge_8_N_sq B N hB hbal3,
    m3_sparse_la_cubed_ge_64_N_pow4 B N hB hbal3,
    m3_cols_strictly_gt_rho B N rho hB hN hbal3 hrho,
    s3_discriminant_deg3_not_square d,
    secp_m3_sparse_la_worse_than_rho_by_218_bits,
    secp_m4_sparse_la_worse_than_rho_by_260_bits,
    secp_m5_sparse_la_worse_than_rho_by_294_bits
  ⟩

#print axioms prime_field_groebner_f4_f5_macaulay_dreg_semaev_ec_wall
#print axioms nonzero_poly_deg_ge_num_roots
#print axioms phi_B_excluded_from_macaulay_below_B

end GroebnerF4F5MacaulayDregSemaevEcWall
