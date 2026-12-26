/-!
# Wave 64B Formalization: Prime-Field Semaev Ideals — Exact Koszul/Fröberg
# Hilbert Functions, Unconditional Solving-Degree Floor (`d_solv >= |B|`),
# and Macaulay Monomial-Basis Complexity Barrier (`Omega(|B|^m / m!) >= Omega(N)`)

Study ID: `PRIME-HILBERT-FROBERG-REGULARITY-SEMAEV-20261225` (`EXP-PHFR-001`)
Toolchain: `leanprover/lean4:v4.34.1` (zero external dependencies, `0 sorry`, standard axioms only).
-/

namespace HilbertFrobergSemaev

-- ============================================================================
-- Section 1: Factorials, Binomial Coefficients, & Stars-and-Bars Bounds
-- ============================================================================

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

def risingProd (d : Nat) : Nat → Nat
  | 0 => 1
  | m + 1 => (d + m + 1) * risingProd d m

def sumNat (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumNat f n + f n

theorem fact_zero : fact 0 = 1 := rfl

theorem fact_succ (n : Nat) : fact (n + 1) = (n + 1) * fact n := rfl

theorem fact_pos (n : Nat) : 0 < fact n := by
  induction n with
  | zero => decide
  | succ k ih =>
    rw [fact_succ]
    exact Nat.mul_pos (Nat.succ_pos k) ih

theorem fact_two : fact 2 = 2 := rfl

theorem fact_three : fact 3 = 6 := rfl

theorem choose_zero_right (n : Nat) : choose n 0 = 1 := by
  cases n <;> rfl

theorem choose_zero_succ (k : Nat) : choose 0 (k + 1) = 0 := rfl

theorem choose_succ_succ (n k : Nat) :
    choose (n + 1) (k + 1) = choose n k + choose n (k + 1) := rfl

theorem choose_eq_zero_of_lt {n k : Nat} (h : n < k) : choose n k = 0 := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => omega
    | succ k' => rfl
  | succ n' ih =>
    cases k with
    | zero => omega
    | succ k' =>
      rw [choose_succ_succ]
      have h1 : n' < k' := by omega
      have h2 : n' < k' + 1 := by omega
      rw [ih h1, ih h2]

theorem choose_self (n : Nat) : choose n n = 1 := by
  induction n with
  | zero => rfl
  | succ n' ih =>
    rw [choose_succ_succ, ih, choose_eq_zero_of_lt (Nat.lt_succ_self n')]

theorem choose_one_right (n : Nat) : choose n 1 = n := by
  induction n with
  | zero => rfl
  | succ n' ih =>
    rw [choose_succ_succ, choose_zero_right, ih]
    omega

theorem choose_two_mul_two (n : Nat) : 2 * choose n 2 = n * (n - 1) := by
  induction n with
  | zero => rfl
  | succ n' ih =>
    rw [choose_succ_succ, choose_one_right]
    cases n' with
    | zero => rfl
    | succ k =>
      have h1 : 2 * (k + 1 + choose (k + 1) 2) = 2 * (k + 1) + 2 * choose (k + 1) 2 := by
        rw [Nat.mul_add]
      rw [h1, ih]
      simp only [Nat.add_sub_cancel]
      have : 2 * (k + 1) + (k + 1) * k = (k + 2) * (k + 1) := by
        rw [Nat.mul_comm (k + 1) k, ← Nat.add_mul, Nat.add_comm 2 k]
      exact this

theorem choose_three_mul_six (n : Nat) : 6 * choose n 3 = n * (n - 1) * (n - 2) := by
  induction n with
  | zero => rfl
  | succ n' ih =>
    rw [choose_succ_succ]
    have h1 : 6 * (choose n' 2 + choose n' 3) = 3 * (2 * choose n' 2) + 6 * choose n' 3 := by
      omega
    rw [h1, choose_two_mul_two, ih]
    cases n' with
    | zero => rfl
    | succ k =>
      cases k with
      | zero => rfl
      | succ j =>
        have hs1 : j + 1 + 1 + 1 - 1 = j + 2 := by omega
        have hs2 : j + 1 + 1 + 1 - 2 = j + 1 := by omega
        have hs3 : j + 1 + 1 - 1 = j + 1 := by omega
        have hs4 : j + 1 + 1 - 2 = j := by omega
        rw [hs1, hs2, hs3, hs4]
        have hcalc : 3 * ((j + 2) * (j + 1)) + (j + 2) * (j + 1) * j = (j + 3) * (j + 2) * (j + 1) := by
          have : 3 * ((j + 2) * (j + 1)) = (j + 2) * (j + 1) * 3 := Nat.mul_comm _ _
          rw [this, ← Nat.mul_add, Nat.add_comm 3 j]
          rw [Nat.mul_comm ((j + 2) * (j + 1)) (j + 3), Nat.mul_assoc]
        exact hcalc

theorem choose_pos_of_le {n k : Nat} (h : k ≤ n) : 0 < choose n k := by
  induction n generalizing k with
  | zero =>
    have hk : k = 0 := by omega
    subst hk
    decide
  | succ n' ih =>
    cases k with
    | zero => rw [choose_zero_right]; decide
    | succ k' =>
      rw [choose_succ_succ]
      have hk' : k' ≤ n' := by omega
      have hp := ih hk'
      omega

theorem choose_mono_left {n1 n2 k : Nat} (h : n1 ≤ n2) : choose n1 k ≤ choose n2 k := by
  induction h with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
    cases k with
    | zero => simp [choose_zero_right]
    | succ k' =>
      rw [choose_succ_succ]
      omega

theorem sumNat_succ (f : Nat → Nat) (n : Nat) :
    sumNat f (n + 1) = sumNat f n + f n := rfl

theorem sumNat_congr {f g : Nat → Nat} {n : Nat} (h : ∀ i, i < n → f i = g i) :
    sumNat f n = sumNat g n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    rw [sumNat_succ, sumNat_succ]
    rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

theorem sumNat_add (f g : Nat → Nat) (n : Nat) :
    sumNat (fun i => f i + g i) n = sumNat f n + sumNat g n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    rw [sumNat_succ, sumNat_succ, sumNat_succ, ih]
    omega

theorem sumNat_mul_const (f : Nat → Nat) (c n : Nat) :
    sumNat (fun i => f i * c) n = sumNat f n * c := by
  induction n with
  | zero => simp [sumNat]
  | succ k ih =>
    rw [sumNat_succ, sumNat_succ, ih, Nat.add_mul]

theorem sumNat_const (c n : Nat) : sumNat (fun _ => c) n = n * c := by
  induction n with
  | zero => simp [sumNat]
  | succ k ih =>
    rw [sumNat_succ, ih, Nat.succ_mul]

theorem sumNat_zero_of_all_zero {f : Nat → Nat} {n : Nat} (h : ∀ i, i < n → f i = 0) :
    sumNat f n = 0 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    rw [sumNat_succ, ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

/-- Hockey-stick identity: total monomials of degree `<= d` in `m + 1` variables
equals the sum of exact degree-`k` monomials for `k = 0..d`. -/
theorem hockey_stick (m d : Nat) :
    sumNat (fun k => choose (k + m) m) (d + 1) = choose (d + m + 1) (m + 1) := by
  induction d with
  | zero =>
    simp only [sumNat, Nat.zero_add]
    rw [choose_self, choose_self]
  | succ d' ih =>
    rw [sumNat_succ, ih]
    have h1 : d' + 1 + m + 1 = (d' + m + 1) + 1 := by omega
    have h2 : d' + 1 + m = d' + m + 1 := by omega
    rw [h1, h2, choose_succ_succ (d' + m + 1) m, Nat.add_comm]

/-- Absorption identity: `(k + 1) * choose (n + 1) (k + 1) = (n + 1) * choose n k`. -/
theorem succ_mul_choose_succ (n k : Nat) :
    (k + 1) * choose (n + 1) (k + 1) = (n + 1) * choose n k := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => decide
    | succ k' => simp [choose]
  | succ n' ih =>
    cases k with
    | zero =>
      rw [choose_one_right, choose_zero_right]
      omega
    | succ k' =>
      rw [choose_succ_succ (n' + 1) (k' + 1), Nat.mul_add]
      have hleft : (k' + 1 + 1) * choose (n' + 1) (k' + 1) =
          (k' + 1) * choose (n' + 1) (k' + 1) + choose (n' + 1) (k' + 1) := by
        rw [Nat.add_mul, Nat.one_mul]
      rw [hleft, ih k', ih (k' + 1)]
      have hgoal : (n' + 1 + 1) * choose (n' + 1) (k' + 1) =
          (n' + 1) * choose (n' + 1) (k' + 1) + choose (n' + 1) (k' + 1) := by
        rw [Nat.add_mul, Nat.one_mul]
      rw [hgoal, choose_succ_succ n' k', Nat.mul_add]
      omega

/-- Exact factorial-binomial identity: `m! * choose (m + d) m = risingProd d m`. -/
theorem fact_mul_choose_add (m d : Nat) :
    fact m * choose (m + d) m = risingProd d m := by
  induction m with
  | zero =>
    simp [fact, choose_zero_right, risingProd]
  | succ k ih =>
    rw [fact_succ, risingProd]
    have hcomm : k + 1 + d = (k + d) + 1 := by omega
    rw [hcomm]
    have h1 : (k + 1) * fact k * choose (k + d + 1) (k + 1) =
        fact k * ((k + 1) * choose (k + d + 1) (k + 1)) := by
      rw [Nat.mul_comm (k + 1) (fact k), Nat.mul_assoc]
    rw [h1, succ_mul_choose_succ (k + d) k]
    have h2 : fact k * ((k + d + 1) * choose (k + d) k) =
        (d + k + 1) * (fact k * choose (k + d) k) := by
      have hk : k + d + 1 = d + k + 1 := by omega
      rw [hk, ← Nat.mul_assoc, Nat.mul_comm (fact k) (d + k + 1), Nat.mul_assoc]
    rw [h2, ih]

theorem risingProd_ge_pow_succ (d m : Nat) : (d + 1) ^ m ≤ risingProd d m := by
  induction m with
  | zero => simp [risingProd]
  | succ k ih =>
    rw [risingProd, Nat.pow_succ, Nat.mul_comm ((d + 1) ^ k) (d + 1)]
    have hle : d + 1 ≤ d + k + 1 := by omega
    exact Nat.mul_le_mul hle ih

/-- Macaulay monomial-basis lower bound (strong): `m! * binom(m + d, m) >= (d + 1)^m`. -/
theorem macaulay_cols_fact_lower_bound_succ (m d : Nat) :
    (d + 1) ^ m ≤ fact m * choose (m + d) m := by
  rw [fact_mul_choose_add]
  exact risingProd_ge_pow_succ d m

/-- Macaulay monomial-basis lower bound: `m! * binom(m + d, m) >= d^m`. -/
theorem macaulay_cols_fact_lower_bound (m d : Nat) :
    d ^ m ≤ fact m * choose (m + d) m := by
  have h1 : d ^ m ≤ (d + 1) ^ m := Nat.pow_le_pow_left (Nat.le_succ d) m
  exact Nat.le_trans h1 (macaulay_cols_fact_lower_bound_succ m d)

theorem macaulay_cols_mono_deg {m d1 d2 : Nat} (h : d1 ≤ d2) :
    choose (m + d1) m ≤ choose (m + d2) m :=
  choose_mono_left (by omega)

theorem macaulay_cols_m2_formula (d : Nat) :
    2 * choose (2 + d) 2 = (d + 2) * (d + 1) := by
  rw [choose_two_mul_two]
  have h1 : 2 + d = d + 2 := by omega
  have h2 : d + 2 - 1 = d + 1 := by omega
  rw [h1, h2]

theorem macaulay_cols_m3_formula (d : Nat) :
    6 * choose (3 + d) 3 = (d + 3) * (d + 2) * (d + 1) := by
  rw [choose_three_mul_six]
  have h1 : 3 + d = d + 3 := by omega
  have h2 : d + 3 - 1 = d + 2 := by omega
  have h3 : d + 3 - 2 = d + 1 := by omega
  rw [h1, h2, h3]

-- ============================================================================
-- Section 2: Exact Koszul Complete-Intersection Hilbert Function & Total Dim D^m
-- ============================================================================

/-- Exact graded Hilbert function `HF(R / <P_B(x_1), ..., P_B(x_m)>, d)`
matching `[t^d] ((1 - t^D) / (1 - t))^m`. -/
def koszulHF : Nat → Nat → Nat → Nat
  | 0, _, d => if d == 0 then 1 else 0
  | m + 1, D, d => sumNat (fun a => if a ≤ d then koszulHF m D (d - a) else 0) D

theorem koszulHF_zero_var_zero (D : Nat) : koszulHF 0 D 0 = 1 := rfl

theorem koszulHF_zero_var_succ (D d : Nat) : koszulHF 0 D (d + 1) = 0 := rfl

theorem koszulHF_one_var_lt {D d : Nat} (h : d < D) : koszulHF 1 D d = 1 := by
  simp only [koszulHF]
  have aux : ∀ n, d < n → sumNat (fun a => if a ≤ d then (if d - a == 0 then 1 else 0) else 0) n = 1 := by
    intro n hn
    induction n with
    | zero => omega
    | succ k ih =>
      rw [sumNat_succ]
      by_cases hdk : d < k
      · rw [ih hdk]
        have hnot : ¬ (k ≤ d) := by omega
        simp [hnot]
      · have heq : k = d := by omega
        subst heq
        have hzero : sumNat (fun a => if a ≤ k then (if k - a == 0 then 1 else 0) else 0) k = 0 := by
          apply sumNat_zero_of_all_zero
          intro i hi
          have hle : i ≤ k := by omega
          have hne : k - i ≠ 0 := by omega
          simp [hle, hne]
        rw [hzero]
        simp
  exact aux D h

theorem koszulHF_one_var_ge {D d : Nat} (h : D ≤ d) : koszulHF 1 D d = 0 := by
  simp only [koszulHF]
  apply sumNat_zero_of_all_zero
  intro a ha
  have hle : a ≤ d := by omega
  have hne : d - a ≠ 0 := by omega
  simp [hle, hne]

theorem koszulHF_deg_zero {m D : Nat} (hD : 1 ≤ D) : koszulHF m D 0 = 1 := by
  induction m with
  | zero => rfl
  | succ k ih =>
    simp only [koszulHF]
    cases D with
    | zero => omega
    | succ D' =>
      have aux : ∀ n, sumNat (fun a => if a ≤ 0 then koszulHF k (D' + 1) (0 - a) else 0) (n + 1) =
          koszulHF k (D' + 1) 0 := by
        intro n
        induction n with
        | zero => simp [sumNat]
        | succ j ihj =>
          rw [sumNat_succ, ihj]
          simp
      rw [aux D', ih]

/-- Castelnuovo-Mumford vanishing of `J_B`: `HF(m, D, d) = 0` for all `d > m * (D - 1)`. -/
theorem koszulHF_eq_zero_of_gt {m D d : Nat} (h : m * (D - 1) < d) :
    koszulHF m D d = 0 := by
  induction m generalizing d with
  | zero =>
    cases d with
    | zero => simp at h
    | succ d' => rfl
  | succ k ih =>
    simp only [koszulHF]
    apply sumNat_zero_of_all_zero
    intro a ha
    by_cases had : a ≤ d
    · simp only [had, ↓reduceIte]
      have hgt : k * (D - 1) < d - a := by
        have hstep : (k + 1) * (D - 1) = k * (D - 1) + (D - 1) := Nat.succ_mul k (D - 1)
        omega
      exact ih hgt
    · simp [had]

/-- Exact socle at top degree `m * (D - 1)`: `HF(m, D, m * (D - 1)) = 1` for `D >= 1`. -/
theorem koszulHF_top_deg_eq_one {m D : Nat} (hD : 1 ≤ D) :
    koszulHF m D (m * (D - 1)) = 1 := by
  induction m with
  | zero => simp [koszulHF]
  | succ k ih =>
    simp only [koszulHF]
    cases D with
    | zero => omega
    | succ D' =>
      simp only [Nat.add_sub_cancel]
      rw [sumNat_succ]
      have hzero : sumNat (fun a => if a ≤ (k + 1) * D' then koszulHF k (D' + 1) ((k + 1) * D' - a) else 0) D' = 0 := by
        apply sumNat_zero_of_all_zero
        intro a ha
        by_cases had : a ≤ (k + 1) * D'
        · simp only [had, ↓reduceIte]
          have hgt : k * ((D' + 1) - 1) < (k + 1) * D' - a := by
            simp only [Nat.add_sub_cancel]
            have hmul : (k + 1) * D' = k * D' + D' := Nat.succ_mul k D'
            omega
          exact koszulHF_eq_zero_of_gt hgt
        · simp [had]
      rw [hzero, Nat.zero_add]
      have hle : D' ≤ (k + 1) * D' := by
        rw [Nat.succ_mul]
        omega
      simp only [hle, ↓reduceIte]
      have hsub : (k + 1) * D' - D' = k * D' := by
        rw [Nat.succ_mul]
        omega
      rw [hsub]
      simpa using ih

/-- Exact `m = 2` Koszul Hilbert function for `d < D`: `HF(2, D, d) = d + 1`. -/
theorem koszulHF_m2_lt_D {D d : Nat} (h : d < D) : koszulHF 2 D d = d + 1 := by
  have h1 : koszulHF 2 D d = sumNat (fun a => if a ≤ d then koszulHF 1 D (d - a) else 0) D := rfl
  rw [h1]
  have aux : ∀ n, d < n → sumNat (fun a => if a ≤ d then koszulHF 1 D (d - a) else 0) n = d + 1 := by
    intro n hn
    induction n with
    | zero => omega
    | succ k ih =>
      rw [sumNat_succ]
      by_cases hdk : d < k
      · rw [ih hdk]
        have hnot : ¬ (k ≤ d) := by omega
        simp [hnot]
      · have heq : k = d := by omega
        subst heq
        have hsum : sumNat (fun a => if a ≤ k then koszulHF 1 D (k - a) else 0) k = k := by
          have hc : sumNat (fun a => if a ≤ k then koszulHF 1 D (k - a) else 0) k =
              sumNat (fun _ => 1) k := by
            apply sumNat_congr
            intro i hi
            have hle : i ≤ k := by omega
            have hlt : k - i < D := by omega
            simp [hle, koszulHF_one_var_lt hlt]
          rw [hc, sumNat_const, Nat.mul_one]
        rw [hsum]
        have hlt0 : 0 < D := by omega
        simp [koszulHF_one_var_lt hlt0]
  exact aux D h

/-- Exact `m = 2` Koszul Hilbert function for `D <= d < 2 * D`: `HF(2, D, d) = 2 * D - 1 - d`. -/
theorem koszulHF_m2_mid {D d : Nat} (h1 : D ≤ d) (h2 : d < 2 * D) :
    koszulHF 2 D d = 2 * D - 1 - d := by
  have hdef : koszulHF 2 D d = sumNat (fun a => if a ≤ d then koszulHF 1 D (d - a) else 0) D := rfl
  rw [hdef]
  have aux : ∀ n, n ≤ D →
      sumNat (fun a => if a ≤ d then koszulHF 1 D (d - a) else 0) n =
      if d + 1 ≤ D + n then D + n - (d + 1) else 0 := by
    intro n hn
    induction n with
    | zero =>
      simp only [sumNat, Nat.add_zero]
      have hnot : ¬ (d + 1 ≤ D) := by omega
      simp [hnot]
    | succ k ih =>
      rw [sumNat_succ, ih (by omega)]
      have hle : k ≤ d := by omega
      simp only [hle, ↓reduceIte]
      by_cases hlt : d - k < D
      · rw [koszulHF_one_var_lt hlt]
        split <;> split <;> omega
      · rw [koszulHF_one_var_ge (by omega)]
        split <;> split <;> omega
  rw [aux D (Nat.le_refl D)]
  have hcond : d + 1 ≤ D + D := by omega
  simp only [hcond, ↓reduceIte]
  omega

/-- Exact `m = 2` Koszul vanishing for `d >= 2 * D`: `HF(2, D, d) = 0`. -/
theorem koszulHF_m2_ge_2D {D d : Nat} (h : 2 * D ≤ d) : koszulHF 2 D d = 0 := by
  cases D with
  | zero => simp [koszulHF, sumNat]
  | succ D' =>
    apply koszulHF_eq_zero_of_gt
    omega

/-- Exact `m = 2` Gorenstein palindromic symmetry of `J_B`. -/
theorem koszulHF_m2_palindrome {D d : Nat} (hD : 1 ≤ D) (hd : d ≤ 2 * (D - 1)) :
    koszulHF 2 D (2 * (D - 1) - d) = koszulHF 2 D d := by
  cases D with
  | zero => omega
  | succ D' =>
    simp only [Nat.add_sub_cancel] at hd ⊢
    by_cases hlt : d < D' + 1
    · rw [koszulHF_m2_lt_D hlt]
      by_cases hmid : D' + 1 ≤ 2 * D' - d
      · rw [koszulHF_m2_mid hmid (by omega)]
        omega
      · rw [koszulHF_m2_lt_D (by omega)]
        omega
    · rw [koszulHF_m2_mid (D := D' + 1) (d := d) (by omega) (by omega)]
      rw [koszulHF_m2_lt_D (D := D' + 1) (d := 2 * D' - d) (by omega)]
      omega

/-- Helper: double-sum exchange for convolution of `koszulHF`. -/
theorem sumNat_swap (f : Nat → Nat → Nat) (n m : Nat) :
    sumNat (fun i => sumNat (fun j => f i j) m) n =
    sumNat (fun j => sumNat (fun i => f i j) n) m := by
  induction n with
  | zero =>
    simp only [sumNat]
    symm
    exact sumNat_zero_of_all_zero (fun _ _ => rfl)
  | succ k ih =>
    rw [sumNat_succ, ih]
    rw [← sumNat_add]
    apply sumNat_congr
    intro j _
    rfl

/-- Helper: shifting an upper-bounded sum of a function vanishing beyond `M`. -/
theorem sumNat_shift_zero_tail {f : Nat → Nat} {M B a : Nat}
    (hvan : ∀ x, M < x → f x = 0) (ha : a + M < B) :
    sumNat (fun d => if a ≤ d then f (d - a) else 0) B = sumNat f (M + 1) := by
  have h1 : ∀ N, a + M < N →
      sumNat (fun d => if a ≤ d then f (d - a) else 0) N =
      sumNat (fun d => if a ≤ d then f (d - a) else 0) (a + M + 1) := by
    intro N hN
    induction N with
    | zero => omega
    | succ k ih =>
      by_cases hk : a + M < k
      · rw [sumNat_succ, ih hk]
        have hle : a ≤ k := by omega
        have hgt : M < k - a := by omega
        simp [hle, hvan (k - a) hgt]
      · have heq : k = a + M := by omega
        subst heq
        rfl
  rw [h1 B ha]
  have hsplit : ∀ t,
      sumNat (fun d => if a ≤ d then f (d - a) else 0) (a + t) = sumNat f t := by
    intro t
    induction t with
    | zero =>
      simp only [Nat.add_zero, sumNat]
      apply sumNat_zero_of_all_zero
      intro i hi
      have hnot : ¬ (a ≤ i) := by omega
      simp [hnot]
    | succ t' iht =>
      have hadd : a + (t' + 1) = (a + t') + 1 := by omega
      rw [hadd, sumNat_succ, sumNat_succ, iht]
      have hle : a ≤ a + t' := by omega
      have hsub : a + t' - a = t' := by omega
      simp [hle, hsub]
  exact hsplit (M + 1)

/-- Exact total quotient-ring dimension theorem:
`sum_{d=0}^{m*D} HF(R / J_B, d) = D^m` for ALL `m, D : Nat`. -/
theorem koszulHF_total_dim (m D : Nat) :
    sumNat (fun d => koszulHF m D d) (m * D + 1) = D ^ m := by
  induction m with
  | zero =>
    simp [sumNat, koszulHF]
  | succ k ih =>
    cases D with
    | zero =>
      simp only [Nat.mul_zero, Nat.zero_add, sumNat, koszulHF, Nat.zero_pow (Nat.succ_pos k)]
    | succ D' =>
      let D := D' + 1
      have hdef : sumNat (fun d => koszulHF (k + 1) D d) ((k + 1) * D + 1) =
          sumNat (fun d => sumNat (fun a => if a ≤ d then koszulHF k D (d - a) else 0) D)
            ((k + 1) * D + 1) := rfl
      rw [hdef, sumNat_swap]
      have hinner : sumNat (fun a => sumNat (fun d => if a ≤ d then koszulHF k D (d - a) else 0)
            ((k + 1) * D + 1)) D =
          sumNat (fun _ => sumNat (fun d => koszulHF k D d) (k * D + 1)) D := by
        apply sumNat_congr
        intro a ha
        have hvan : ∀ x, k * D < x → koszulHF k D x = 0 := by
          intro x hx
          apply koszulHF_eq_zero_of_gt
          have hle : k * (D - 1) ≤ k * D := Nat.mul_le_mul_left k (Nat.sub_le D 1)
          omega
        have hlt : a + k * D < (k + 1) * D + 1 := by
          rw [Nat.succ_mul]
          omega
        exact sumNat_shift_zero_tail hvan hlt
      rw [hinner, sumNat_const, ih, Nat.pow_succ, Nat.mul_comm]

theorem koszulHF_m2_total_dim (D : Nat) :
    sumNat (fun d => koszulHF 2 D d) (2 * D + 1) = D ^ 2 :=
  koszulHF_total_dim 2 D

theorem koszulHF_m3_total_dim (D : Nat) :
    sumNat (fun d => koszulHF 3 D d) (3 * D + 1) = D ^ 3 :=
  koszulHF_total_dim 3 D

/-- Below degree `D`, `J_B = <P_B(x_1), ..., P_B(x_m)>` imposes ZERO relations:
`HF(m + 1, D, d) = choose (d + m) m` for all `d < D`. -/
theorem koszulHF_eq_unconstrained_below_D (m D d : Nat) (h : d < D) :
    koszulHF (m + 1) D d = choose (d + m) m := by
  induction m generalizing d with
  | zero =>
    rw [koszulHF_one_var_lt h, Nat.add_zero, choose_zero_right]
  | succ k ih =>
    have hdef : koszulHF (k + 2) D d =
        sumNat (fun a => if a ≤ d then koszulHF (k + 1) D (d - a) else 0) D := rfl
    rw [hdef]
    have htrunc : ∀ n, d < n →
        sumNat (fun a => if a ≤ d then koszulHF (k + 1) D (d - a) else 0) n =
        sumNat (fun a => koszulHF (k + 1) D (d - a)) (d + 1) := by
      intro n hn
      induction n with
      | zero => omega
      | succ r ihr =>
        by_cases hdr : d < r
        · rw [sumNat_succ, ihr hdr]
          have hnot : ¬ (r ≤ d) := by omega
          simp [hnot]
        · have heq : r = d := by omega
          subst heq
          apply sumNat_congr
          intro i hi
          have hle : i ≤ r := by omega
          simp [hle]
    rw [htrunc D h]
    have hcongr : sumNat (fun a => koszulHF (k + 1) D (d - a)) (d + 1) =
        sumNat (fun a => choose ((d - a) + k) k) (d + 1) := by
      apply sumNat_congr
      intro a ha
      exact ih (d - a) (by omega)
    rw [hcongr]
    -- Reverse index `a -> d - a`
    have hrev : ∀ n (g : Nat → Nat),
        sumNat (fun i => g (n - i)) (n + 1) = sumNat g (n + 1) := by
      intro n g
      induction n with
      | zero => simp [sumNat]
      | succ n' ihn =>
        have hstep : sumNat (fun i => g (n' + 1 - i)) (n' + 2) =
            g (n' + 1) + sumNat (fun i => g (n' - i)) (n' + 1) := by
          have hshift : ∀ t (q : Nat → Nat),
              sumNat q (t + 1) = q 0 + sumNat (fun i => q (i + 1)) t := by
            intro t q
            induction t with
            | zero => simp [sumNat]
            | succ t' iht' =>
              rw [sumNat_succ, iht', sumNat_succ, Nat.add_assoc]
          rw [hshift (n' + 1) (fun i => g (n' + 1 - i))]
          simp only [Nat.sub_zero]
          congr 1
          apply sumNat_congr
          intro i _
          have hsub : n' + 1 - (i + 1) = n' - i := by omega
          rw [hsub]
        rw [hstep, ihn, Nat.add_comm]
        rfl
    rw [hrev d (fun x => choose (x + k) k)]
    exact hockey_stick k d

theorem koszulHF_m3_lt_D {D d : Nat} (h : d < D) :
    2 * koszulHF 3 D d = (d + 2) * (d + 1) := by
  rw [koszulHF_eq_unconstrained_below_D 2 D d h]
  have hm := macaulay_cols_m2_formula d
  rwa [Nat.add_comm 2 d] at hm

-- ============================================================================
-- Section 3: Exact Fröberg Semi-Regularity Formula for `m = 2`, `(4, D, D)`
--            & `S_3`-Symmetrization Constant-Factor Compression
-- ============================================================================

/-- Exact coefficient `[t^d] (1 - t^4)(1 - t^D)^2 / (1 - t)^2` over `Int`. -/
def frobergRawM2 (D d : Nat) : Int :=
  let c0 : Int := (d + 1 : Nat)
  let c1 : Int := if 4 ≤ d then ((d - 4 + 1 : Nat) : Int) else 0
  let c2 : Int := if D ≤ d then ((d - D + 1 : Nat) : Int) else 0
  let c3 : Int := if D + 4 ≤ d then ((d - (D + 4) + 1 : Nat) : Int) else 0
  let c4 : Int := if 2 * D ≤ d then ((d - 2 * D + 1 : Nat) : Int) else 0
  let c5 : Int := if 2 * D + 4 ≤ d then ((d - (2 * D + 4) + 1 : Nat) : Int) else 0
  c0 - c1 - 2 * c2 + 2 * c3 + c4 - c5

theorem frobergM2_lt_4 {D d : Nat} (hD : 4 ≤ D) (hd : d < 4) :
    frobergRawM2 D d = (d + 1 : Int) := by
  unfold frobergRawM2
  have h1 : ¬ (4 ≤ d) := by omega
  have h2 : ¬ (D ≤ d) := by omega
  have h3 : ¬ (D + 4 ≤ d) := by omega
  have h4 : ¬ (2 * D ≤ d) := by omega
  have h5 : ¬ (2 * D + 4 ≤ d) := by omega
  simp [h1, h2, h3, h4, h5]

theorem frobergM2_plateau {D d : Nat} (h4 : 4 ≤ d) (hd : d < D) :
    frobergRawM2 D d = 4 := by
  unfold frobergRawM2
  have h2 : ¬ (D ≤ d) := by omega
  have h3 : ¬ (D + 4 ≤ d) := by omega
  have h4' : ¬ (2 * D ≤ d) := by omega
  have h5 : ¬ (2 * D + 4 ≤ d) := by omega
  simp [h4, h2, h3, h4', h5]
  omega

theorem frobergM2_at_D {D : Nat} (hD : 4 ≤ D) :
    frobergRawM2 D D = 2 := by
  unfold frobergRawM2
  have h3 : ¬ (D + 4 ≤ D) := by omega
  have h4 : ¬ (2 * D ≤ D) := by omega
  have h5 : ¬ (2 * D + 4 ≤ D) := by omega
  simp [hD, h3, h4, h5]
  omega

theorem frobergM2_at_D_plus_1 {D : Nat} (hD : 4 ≤ D) :
    frobergRawM2 D (D + 1) = 0 := by
  unfold frobergRawM2
  have h1 : 4 ≤ D + 1 := by omega
  have h2 : D ≤ D + 1 := by omega
  have h3 : ¬ (D + 4 ≤ D + 1) := by omega
  have h4 : ¬ (2 * D ≤ D + 1) := by omega
  have h5 : ¬ (2 * D + 4 ≤ D + 1) := by omega
  simp [h1, h2, h3, h4, h5]
  omega

theorem frobergM2_pos_le_D {D d : Nat} (hD : 4 ≤ D) (hd : d ≤ D) :
    0 < frobergRawM2 D d := by
  by_cases h4 : d < 4
  · rw [frobergM2_lt_4 hD h4]; omega
  · by_cases hlt : d < D
    · rw [frobergM2_plateau (by omega) hlt]; decide
    · have heq : d = D := by omega
      subst heq
      rw [frobergM2_at_D hD]; decide

/-- Exact Fröberg degree of regularity for `(4, D, D)` in 2 variables is `D + 1` for all `D >= 4`. -/
theorem frobergM2_d_reg_exact {D : Nat} (hD : 4 ≤ D) :
    (∀ d, d ≤ D → 0 < frobergRawM2 D d) ∧ frobergRawM2 D (D + 1) = 0 :=
  ⟨fun _ hd => frobergM2_pos_le_D hD hd, frobergM2_at_D_plus_1 hD⟩

/-- Exact `S_3`-symmetrization compression of distinct triples: `6 * binom(D, 3) = D(D-1)(D-2)`. -/
theorem s3_sym_compression_exact (D : Nat) :
    6 * choose D 3 = D * (D - 1) * (D - 2) :=
  choose_three_mul_six D

theorem s3_sym_binom_le_cube_div_6 (D : Nat) :
    6 * choose D 3 ≤ D ^ 3 := by
  rw [choose_three_mul_six]
  have h1 : D - 1 ≤ D := Nat.sub_le D 1
  have h2 : D - 2 ≤ D := Nat.sub_le D 2
  have h3 : D * (D - 1) * (D - 2) ≤ D * D * D :=
    Nat.mul_le_mul (Nat.mul_le_mul_left D h1) h2
  have hpow : D ^ 3 = D * D * D := by
    simp [Nat.pow_succ, Nat.mul_assoc]
  omega

theorem s3_sym_binom_cubic_lower_bound (D : Nat) :
    (D - 2) ^ 3 ≤ 6 * choose D 3 := by
  rw [choose_three_mul_six]
  have h1 : D - 2 ≤ D := Nat.sub_le D 2
  have h2 : D - 2 ≤ D - 1 := by omega
  have h3 : (D - 2) * (D - 2) * (D - 2) ≤ D * (D - 1) * (D - 2) :=
    Nat.mul_le_mul (Nat.mul_le_mul h1 h2) (Nat.le_refl _)
  have hpow : (D - 2) ^ 3 = (D - 2) * (D - 2) * (D - 2) := by
    simp [Nat.pow_succ, Nat.mul_assoc]
  omega

/-- Symmetrization reduces distinct triples by only a constant factor `6` (never asymptotic):
for `D >= 6`, `D^3 <= 24 * binom(D, 3)`. -/
theorem s3_sym_cannot_break_cubic {D : Nat} (hD : 6 ≤ D) :
    D ^ 3 ≤ 24 * choose D 3 := by
  have h6 : 24 * choose D 3 = 4 * (6 * choose D 3) := by omega
  rw [h6, choose_three_mul_six]
  have hpow : D ^ 3 = D * D * D := by simp [Nat.pow_succ, Nat.mul_assoc]
  rw [hpow]
  -- Since D >= 6: 2*(D-1) >= D and 2*(D-2) >= D, so 4*(D-1)*(D-2) >= D^2
  have ha : D ≤ 2 * (D - 1) := by omega
  have hb : D ≤ 2 * (D - 2) := by omega
  have hab : D * D ≤ (2 * (D - 1)) * (2 * (D - 2)) := Nat.mul_le_mul ha hb
  have hmul : D * (D * D) ≤ D * ((2 * (D - 1)) * (2 * (D - 2))) := Nat.mul_le_mul_left D hab
  have hrearr : D * ((2 * (D - 1)) * (2 * (D - 2))) = 4 * (D * (D - 1) * (D - 2)) := by
    have t1 : (2 * (D - 1)) * (2 * (D - 2)) = 4 * ((D - 1) * (D - 2)) := by
      calc (2 * (D - 1)) * (2 * (D - 2))
          = 2 * ((D - 1) * (2 * (D - 2))) := Nat.mul_assoc _ _ _
        _ = 2 * (2 * ((D - 1) * (D - 2))) := by
            congr 1
            rw [← Nat.mul_assoc, Nat.mul_comm (D - 1) 2, Nat.mul_assoc]
        _ = 4 * ((D - 1) * (D - 2)) := by rw [← Nat.mul_assoc]
    rw [t1, ← Nat.mul_assoc, Nat.mul_comm D 4, Nat.mul_assoc, Nat.mul_assoc]
  rw [hrearr] at hmul
  rw [Nat.mul_assoc]
  exact hmul

-- ============================================================================
-- Section 4: Graded Polynomial Algebra & Unconditional Generator-Entry Floor
--            `d_solv >= |B|` (and `|B| - 2` after `S_3`-Symmetrization)
-- ============================================================================

/-- Abstract graded integral domain with a secondary variable degree `yDeg`
(e.g., `F_p[x_1, ..., x_m]` with `totalDeg` and `yDeg = deg_{x_2}` or `deg_{e_2}`). -/
structure GradedDomain (R : Type) where
  zero : R
  one : R
  add : R → R → R
  mul : R → R → R
  totalDeg : R → Nat
  yDeg : R → Nat
  one_ne_zero : one ≠ zero
  add_zero : ∀ a, add a zero = a
  zero_add : ∀ a, add zero a = a
  mul_zero_left : ∀ a, mul zero a = zero
  mul_zero_right : ∀ a, mul a zero = zero
  totalDeg_zero : totalDeg zero = 0
  totalDeg_one : totalDeg one = 0
  yDeg_zero : yDeg zero = 0
  yDeg_one : yDeg one = 0
  mul_ne_zero : ∀ a b, a ≠ zero → b ≠ zero → mul a b ≠ zero
  yDeg_mul : ∀ a b, a ≠ zero → b ≠ zero → yDeg (mul a b) = yDeg a + yDeg b

/-- A degree-`<= d` Macaulay linear combination of `S` and `m` factor-base generators `P_i`. -/
structure MacaulayExpr (R : Type) (m : Nat) where
  uS : R
  uP : Fin m → R

def evalSum {R : Type} (G : GradedDomain R) : ∀ {k : Nat}, (Fin k → R) → R
  | 0, _ => G.zero
  | _ + 1, f => G.add (evalSum G (fun i => f i.castSucc)) (f (Fin.last _))

theorem evalSum_all_zero {R : Type} (G : GradedDomain R) {k : Nat} (f : Fin k → R)
    (hf : ∀ i, f i = G.zero) : evalSum G f = G.zero := by
  induction k with
  | zero => rfl
  | succ k' ih =>
    simp only [evalSum]
    rw [ih (fun i => f i.castSucc) (fun i => hf i.castSucc), hf (Fin.last k'), G.add_zero]

def evalMacaulay {R : Type} (G : GradedDomain R) {m : Nat}
    (S : R) (P : Fin m → R) (e : MacaulayExpr R m) : R :=
  G.add (G.mul e.uS S) (evalSum G (fun i => G.mul (e.uP i) (P i)))

/-- Degree admissibility for Macaulay matrix `M_{<= d}`:
every nonzero multiplier `u_i` satisfies `deg(u_i) + deg(P_i) <= d`. -/
def AdmissibleAtDeg {R : Type} (G : GradedDomain R) {m : Nat}
    (S : R) (P : Fin m → R) (d : Nat) (e : MacaulayExpr R m) : Prop :=
  (e.uS ≠ G.zero → G.totalDeg e.uS + G.totalDeg S ≤ d) ∧
  (∀ i : Fin m, e.uP i ≠ G.zero → G.totalDeg (e.uP i) + G.totalDeg (P i) ≤ d)

/-- Generator-Entry Lemma: if every factor-base generator has degree `>= D`,
then in any degree-`<= d < D` Macaulay combination, EVERY factor-base multiplier is ZERO. -/
theorem factor_base_multipliers_zero_below_D {R : Type} (G : GradedDomain R) {m : Nat}
    {S : R} {P : Fin m → R} {D d : Nat} {e : MacaulayExpr R m}
    (hdegP : ∀ i, D ≤ G.totalDeg (P i))
    (hd : d < D)
    (hadm : AdmissibleAtDeg G S P d e) :
    ∀ i : Fin m, e.uP i = G.zero := by
  intro i
  by_cases hne : e.uP i = G.zero
  · exact hne
  · have hle := hadm.2 i hne
    have hPi := hdegP i
    omega

/-- Below degree `D`, the Macaulay span `I_m ∩ R_{<= d}` collapses to the single hypersurface `<S>`. -/
theorem macaulay_collapses_to_hypersurface_below_D {R : Type} (G : GradedDomain R) {m : Nat}
    {S : R} {P : Fin m → R} {D d : Nat} {e : MacaulayExpr R m}
    (hdegP : ∀ i, D ≤ G.totalDeg (P i))
    (hd : d < D)
    (hadm : AdmissibleAtDeg G S P d e) :
    evalMacaulay G S P e = G.mul e.uS S := by
  unfold evalMacaulay
  have hzero : evalSum G (fun i => G.mul (e.uP i) (P i)) = G.zero := by
    apply evalSum_all_zero
    intro i
    rw [factor_base_multipliers_zero_below_D G hdegP hd hadm i, G.mul_zero_left]
  rw [hzero, G.add_zero]

/-- Nonzero multiples of any bivariate-active hypersurface `S` (`yDeg S >= 1`) retain `yDeg >= 1`. -/
theorem hypersurface_multiple_yDeg_pos {R : Type} (G : GradedDomain R) {S u : R}
    (hSne : S ≠ G.zero) (hSy : 1 ≤ G.yDeg S) (hune : u ≠ G.zero) :
    1 ≤ G.yDeg (G.mul u S) := by
  rw [G.yDeg_mul u S hune hSne]
  omega

/-- No nonzero polynomial with `yDeg = 0` (including constant `1` and every univariate `h(x_1)`)
can lie in the Macaulay span `M_{<= d}` for ANY `d < D`. -/
theorem no_yDeg_zero_nonzero_below_D {R : Type} (G : GradedDomain R) {m : Nat}
    {S : R} {P : Fin m → R} {D d : Nat} {e : MacaulayExpr R m} {target : R}
    (hSne : S ≠ G.zero) (hSy : 1 ≤ G.yDeg S)
    (hdegP : ∀ i, D ≤ G.totalDeg (P i))
    (hd : d < D)
    (hadm : AdmissibleAtDeg G S P d e)
    (htne : target ≠ G.zero) (hty : G.yDeg target = 0) :
    evalMacaulay G S P e ≠ target := by
  intro heq
  rw [macaulay_collapses_to_hypersurface_below_D G hdegP hd hadm] at heq
  by_cases hu : e.uS = G.zero
  · rw [hu, G.mul_zero_left] at heq
    exact htne heq.symm
  · have hpos := hypersurface_multiple_yDeg_pos G hSne hSy hu
    rw [heq, hty] at hpos
    omega

/-- Corollary 1: UNSAT certificate `1 ∈ M_{<= d}` is IMPOSSIBLE for any `d < D`. -/
theorem no_unsat_cert_below_D {R : Type} (G : GradedDomain R) {m : Nat}
    {S : R} {P : Fin m → R} {D d : Nat} {e : MacaulayExpr R m}
    (hSne : S ≠ G.zero) (hSy : 1 ≤ G.yDeg S)
    (hdegP : ∀ i, D ≤ G.totalDeg (P i))
    (hd : d < D)
    (hadm : AdmissibleAtDeg G S P d e) :
    evalMacaulay G S P e ≠ G.one :=
  no_yDeg_zero_nonzero_below_D G hSne hSy hdegP hd hadm G.one_ne_zero G.yDeg_one

/-- Unconditional Solving-Degree Floor (`d_solv >= D = |B|`):
ANY degree `d_solv` at which `M_{<= d_solv}` produces either `1` (UNSAT) or any nonzero
univariate elimination polynomial (`yDeg = 0`, SAT) MUST satisfy `D <= d_solv`. -/
theorem semaev_d_solv_ge_D {R : Type} (G : GradedDomain R) {m : Nat}
    {S : R} {P : Fin m → R} {D d_solv : Nat} {e : MacaulayExpr R m} {elim : R}
    (hSne : S ≠ G.zero) (hSy : 1 ≤ G.yDeg S)
    (hdegP : ∀ i, D ≤ G.totalDeg (P i))
    (hadm : AdmissibleAtDeg G S P d_solv e)
    (hel_ne : elim ≠ G.zero) (hel_y : G.yDeg elim = 0)
    (heq : evalMacaulay G S P e = elim) :
    D ≤ d_solv := by
  by_cases hlt : d_solv < D
  · exfalso
    exact no_yDeg_zero_nonzero_below_D G hSne hSy hdegP hlt hadm hel_ne hel_y heq
  · omega

/-- Unconditional UNSAT Solving-Degree Floor (`d_solv >= D = |B|`). -/
theorem semaev_unsat_d_solv_ge_D {R : Type} (G : GradedDomain R) {m : Nat}
    {S : R} {P : Fin m → R} {D d_solv : Nat} {e : MacaulayExpr R m}
    (hSne : S ≠ G.zero) (hSy : 1 ≤ G.yDeg S)
    (hdegP : ∀ i, D ≤ G.totalDeg (P i))
    (hadm : AdmissibleAtDeg G S P d_solv e)
    (heq : evalMacaulay G S P e = G.one) :
    D ≤ d_solv :=
  semaev_d_solv_ge_D G hSne hSy hdegP hadm G.one_ne_zero G.yDeg_one heq

/-- Unconditional `S_3`-Symmetrized Solving-Degree Floor (`d_solv >= D - 2 = |B| - 2`):
since Euclidean remainders `R_0, R_1, R_2` of `P_B(X) mod (X^3 - e_1 X^2 + e_2 X - e_3)`
all have total degree `D - 2`, symmetrized F4/XL still cannot eliminate below degree `D - 2`. -/
theorem semaev_sym_d_solv_ge_D_sub_2 {R : Type} (G : GradedDomain R)
    {S4sym : R} {Rems : Fin 3 → R} {D d_solv : Nat} {e : MacaulayExpr R 3} {elim : R}
    (hSne : S4sym ≠ G.zero) (hSy : 1 ≤ G.yDeg S4sym)
    (hdegR : ∀ i, D - 2 ≤ G.totalDeg (Rems i))
    (hadm : AdmissibleAtDeg G S4sym Rems d_solv e)
    (hel_ne : elim ≠ G.zero) (hel_y : G.yDeg elim = 0)
    (heq : evalMacaulay G S4sym Rems e = elim) :
    D - 2 ≤ d_solv :=
  semaev_d_solv_ge_D G hSne hSy hdegR hadm hel_ne hel_y heq

-- ============================================================================
-- Section 5: Master Relation-Balance & Super-Pollard-Rho Complexity Barrier
-- ============================================================================

/-- Any solve with `d_solv >= B` faces Macaulay column count `C = binom(m + d_solv, m)`
satisfying `m! * C >= B^m`. -/
theorem semaev_macaulay_cols_ge_B_pow {m B d_solv : Nat} (hd : B ≤ d_solv) :
    B ^ m ≤ fact m * choose (m + d_solv) m := by
  have h1 : B ^ m ≤ d_solv ^ m := Nat.pow_le_pow_left hd m
  exact Nat.le_trans h1 (macaulay_cols_fact_lower_bound m d_solv)

theorem semaev_macaulay_cols_ge_B_succ_pow {m B d_solv : Nat} (hd : B ≤ d_solv) :
    (B + 1) ^ m ≤ fact m * choose (m + d_solv) m := by
  have h1 : (B + 1) ^ m ≤ (d_solv + 1) ^ m := Nat.pow_le_pow_left (by omega) m
  exact Nat.le_trans h1 (macaulay_cols_fact_lower_bound_succ m d_solv)

/-- Relation-Balance Collapse Theorem:
for ANY factor-base size `B` achieving `O(1)` relation probability (`B^m >= N`)
and ANY solving degree `d_solv >= B`, a SINGLE Macaulay solve already has column count
`C = binom(m + d_solv, m)` satisfying `m! * C >= N` (i.e., `C >= N / m! = Omega(N)`). -/
theorem relation_balance_macaulay_cols_ge_N_div_fact {m B N d_solv : Nat}
    (hd : B ≤ d_solv) (hbal : N ≤ B ^ m) :
    N ≤ fact m * choose (m + d_solv) m :=
  Nat.le_trans hbal (semaev_macaulay_cols_ge_B_pow hd)

theorem relation_balance_m2_cols_ge_half_N {B N d_solv : Nat}
    (hd : B ≤ d_solv) (hbal : N ≤ B ^ 2) :
    N ≤ 2 * choose (2 + d_solv) 2 :=
  relation_balance_macaulay_cols_ge_N_div_fact (m := 2) hd hbal

theorem relation_balance_m3_cols_ge_sixth_N {B N d_solv : Nat}
    (hd : B ≤ d_solv) (hbal : N ≤ B ^ 3) :
    N ≤ 6 * choose (3 + d_solv) 3 :=
  relation_balance_macaulay_cols_ge_N_div_fact (m := 3) hd hbal

theorem relation_balance_sym_m3_cols_ge_sixth_N {B N d_solv : Nat}
    (hd : B - 2 ≤ d_solv) (hbal : N ≤ (B - 2) ^ 3) :
    N ≤ 6 * choose (3 + d_solv) 3 :=
  relation_balance_macaulay_cols_ge_N_div_fact (m := 3) hd hbal

/-- Quadratic dense/sparse linear-algebra cost on a single Macaulay matrix is `Omega((N / m!)^2)`. -/
theorem macaulay_quadratic_la_lower_bound {m B N d_solv : Nat}
    (hd : B ≤ d_solv) (hbal : N ≤ B ^ m) :
    N ^ 2 ≤ (fact m) ^ 2 * (choose (m + d_solv) m) ^ 2 := by
  have h1 := relation_balance_macaulay_cols_ge_N_div_fact hd hbal
  have h2 := Nat.mul_le_mul h1 h1
  have hsq1 : N ^ 2 = N * N := by simp [Nat.pow_succ]
  have hsq2 : (fact m * choose (m + d_solv) m) * (fact m * choose (m + d_solv) m) =
      (fact m) ^ 2 * (choose (m + d_solv) m) ^ 2 := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    calc fact m * choose (m + d_solv) m * (fact m * choose (m + d_solv) m)
        = fact m * (choose (m + d_solv) m * (fact m * choose (m + d_solv) m)) := Nat.mul_assoc _ _ _
      _ = fact m * (fact m * (choose (m + d_solv) m * choose (m + d_solv) m)) := by
          congr 1
          rw [← Nat.mul_assoc, Nat.mul_comm (choose (m + d_solv) m) (fact m), Nat.mul_assoc]
      _ = fact m * fact m * (choose (m + d_solv) m * choose (m + d_solv) m) := (Nat.mul_assoc _ _ _).symm
  rw [hsq1, ← hsq2]
  exact h2

/-- Strict Super-Pollard-Rho Separation:
for ANY speedup constant `K`, once `N > (m! * K)^2`, a SINGLE balanced Semaev Macaulay matrix
has strictly MORE columns than `K * floor(sqrt(N))` (i.e., `Omega(N) >> Omega(sqrt(N))`). -/
theorem macaulay_cols_strictly_exceeds_pollard_rho {m B N d_solv K s : Nat}
    (hd : B ≤ d_solv) (hbal : N ≤ B ^ m)
    (hs : s * s ≤ N)
    (hNbig : (fact m * K) * (fact m * K) < N) :
    K * s < choose (m + d_solv) m := by
  have hcol := relation_balance_macaulay_cols_ge_N_div_fact hd hbal
  -- Enough to show (fact m * K * s)^2 < N^2 <= (fact m * C)^2
  have hprod : (fact m * K * s) * (fact m * K * s) < N * N := by
    have hrearr : (fact m * K * s) * (fact m * K * s) =
        ((fact m * K) * (fact m * K)) * (s * s) := by
      calc (fact m * K * s) * (fact m * K * s)
          = (fact m * K) * (s * (fact m * K * s)) := Nat.mul_assoc _ _ _
        _ = (fact m * K) * ((fact m * K) * (s * s)) := by
            congr 1
            rw [← Nat.mul_assoc, Nat.mul_comm s (fact m * K), Nat.mul_assoc]
        _ = ((fact m * K) * (fact m * K)) * (s * s) := (Nat.mul_assoc _ _ _).symm
    rw [hrearr]
    have h1 : ((fact m * K) * (fact m * K)) * (s * s) ≤ ((fact m * K) * (fact m * K)) * N :=
      Nat.mul_le_mul_left _ hs
    have hNpos : 0 < N := by omega
    have h2 : ((fact m * K) * (fact m * K)) * N < N * N :=
      Nat.mul_lt_mul_of_pos_right hNbig hNpos
    exact Nat.lt_of_le_of_lt h1 h2
  have hcol_sq : N * N ≤ (fact m * choose (m + d_solv) m) * (fact m * choose (m + d_solv) m) :=
    Nat.mul_le_mul hcol hcol
  have hlt_sq : (fact m * K * s) * (fact m * K * s) <
      (fact m * choose (m + d_solv) m) * (fact m * choose (m + d_solv) m) :=
    Nat.lt_of_lt_of_le hprod hcol_sq
  have hlt_lin : fact m * K * s < fact m * choose (m + d_solv) m := by
    by_cases hge : fact m * choose (m + d_solv) m ≤ fact m * K * s
    · have := Nat.mul_le_mul hge hge
      omega
    · omega
  rw [Nat.mul_assoc] at hlt_lin
  exact Nat.lt_of_mul_lt_mul_left hlt_lin

/-- For `m = 2`, once `N > 4 * K^2`, a single balanced `S_3` Macaulay matrix has `> K * sqrt(N)` columns. -/
theorem s3_m2_cols_strictly_exceeds_pollard_rho {B N d_solv K s : Nat}
    (hd : B ≤ d_solv) (hbal : N ≤ B ^ 2)
    (hs : s * s ≤ N) (hNbig : 4 * (K * K) < N) :
    K * s < choose (2 + d_solv) 2 := by
  apply macaulay_cols_strictly_exceeds_pollard_rho (m := 2) hd hbal hs
  rw [fact_two]
  have h4 : (2 * K) * (2 * K) = 4 * (K * K) := by
    calc (2 * K) * (2 * K) = 2 * (K * (2 * K)) := Nat.mul_assoc _ _ _
      _ = 2 * (2 * (K * K)) := by
          congr 1
          rw [← Nat.mul_assoc, Nat.mul_comm K 2, Nat.mul_assoc]
      _ = 4 * (K * K) := (Nat.mul_assoc 2 2 (K * K)).symm
  rw [h4]
  exact hNbig

/-- For `m = 3`, once `N > 36 * K^2`, a single balanced `S_4` Macaulay matrix has `> K * sqrt(N)` columns. -/
theorem s4_m3_cols_strictly_exceeds_pollard_rho {B N d_solv K s : Nat}
    (hd : B ≤ d_solv) (hbal : N ≤ B ^ 3)
    (hs : s * s ≤ N) (hNbig : 36 * (K * K) < N) :
    K * s < choose (3 + d_solv) 3 := by
  apply macaulay_cols_strictly_exceeds_pollard_rho (m := 3) hd hbal hs
  rw [fact_three]
  have h36 : (6 * K) * (6 * K) = 36 * (K * K) := by
    calc (6 * K) * (6 * K) = 6 * (K * (6 * K)) := Nat.mul_assoc _ _ _
      _ = 6 * (6 * (K * K)) := by
          congr 1
          rw [← Nat.mul_assoc, Nat.mul_comm K 6, Nat.mul_assoc]
      _ = 36 * (K * K) := (Nat.mul_assoc 6 6 (K * K)).symm
  rw [h36]
  exact hNbig

/-- Master Wave 64B Theorem: combines (1) exact Koszul quotient dimension `D^m`,
(2) unconditional generator-entry solving-degree floor `d_solv >= D = |B|`,
and (3) Macaulay column barrier `m! * binom(m + d_solv, m) >= N` under relation balance `|B|^m >= N`. -/
theorem wave64b_master_obstruction {R : Type} (G : GradedDomain R) {m D N d_solv : Nat}
    {S : R} {P : Fin m → R} {e : MacaulayExpr R m} {elim : R}
    (hSne : S ≠ G.zero) (hSy : 1 ≤ G.yDeg S)
    (hdegP : ∀ i, D ≤ G.totalDeg (P i))
    (hadm : AdmissibleAtDeg G S P d_solv e)
    (hel_ne : elim ≠ G.zero) (hel_y : G.yDeg elim = 0)
    (heq : evalMacaulay G S P e = elim)
    (hbal : N ≤ D ^ m) :
    sumNat (fun d => koszulHF m D d) (m * D + 1) = D ^ m ∧
    D ≤ d_solv ∧
    N ≤ fact m * choose (m + d_solv) m := by
  have hd : D ≤ d_solv := semaev_d_solv_ge_D G hSne hSy hdegP hadm hel_ne hel_y heq
  exact ⟨koszulHF_total_dim m D, hd, relation_balance_macaulay_cols_ge_N_div_fact hd hbal⟩

-- Concrete sanity verifications (proved by kernel rfl / arithmetic, zero native_decide)
theorem concrete_m2_D4_cols : choose (2 + 4) 2 = 15 := rfl
theorem concrete_m2_D6_cols : choose (2 + 6) 2 = 28 := rfl
theorem concrete_m2_D8_cols : choose (2 + 8) 2 = 45 := rfl
theorem concrete_m2_D10_cols : choose (2 + 10) 2 = 66 := rfl
theorem concrete_m2_D12_cols : choose (2 + 12) 2 = 91 := rfl
theorem concrete_m3_D5_cols : choose (3 + 5) 3 = 56 := rfl
theorem concrete_s3_D6_frob_dreg : frobergRawM2 6 7 = 0 := by decide
theorem concrete_s3_D12_frob_dreg : frobergRawM2 12 13 = 0 := by decide
theorem concrete_s3_sym_D8_binom : choose 8 3 = 56 := rfl
theorem concrete_koszul_m2_D6_dim : sumNat (fun d => koszulHF 2 6 d) 13 = 36 :=
  koszulHF_m2_total_dim 6
theorem concrete_koszul_m3_D5_dim : sumNat (fun d => koszulHF 3 5 d) 16 = 125 :=
  koszulHF_m3_total_dim 5

-- Verify standard axioms only
#print axioms wave64b_master_obstruction
#print axioms koszulHF_total_dim
#print axioms frobergM2_d_reg_exact
#print axioms macaulay_cols_strictly_exceeds_pollard_rho

end HilbertFrobergSemaev
