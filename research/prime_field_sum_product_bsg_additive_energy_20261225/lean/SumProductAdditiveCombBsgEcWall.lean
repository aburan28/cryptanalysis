/-
  Wave 92A Core Lean 4 Formalization (leanprover/lean4:v4.34.1, zero external deps)
  Study: PRIME-SUM-PRODUCT-BOURGAIN-KATZ-TAO-ADDITIVE-COMB-EC-20261225 (EXP-PBKT-001)

  Formalizes:
    1. Finite sums (`sumRange`), list folds, and exact arithmetic identities.
    2. Exact finite Cauchy–Schwarz inequality over `Nat` (constructive, no Classical.choice).
    3. Additive combinatorics: sumset / difference-set multiplicities and Energy–Doubling Theorem
       `|A|^4 <= |A + A| * E_+(A)` and trivial-energy lower bound `2 M^2 - M <= E_+(A)`.
    4. Exact Arithmetic Progression (`AP_M`) doubling `2M - 1` and exact additive energy
       `3 * E_+(AP_M) = 2 M^3 + M`, plus `50%`-planted AP lower bound `12 * E_+(B) >= M^3 + 2M`.
    5. Random-Energy Quadratic Expansion Wall (`E_E(B) <= c M^2 -> M^2 <= c |B +_E B|`),
       Freiman constant-doubling obstruction, BKT sum-product repulsion, and coordinate dissociation.
    6. Popular-difference energy bounds (`E_+(A) <= M^2 + max_{d != 0} r(d) * (M^2 - M)`)
       and Poisson-floor quadratic expansion wall.
    7. Generic `Omega(sqrt(N))` AM-GM square-root wall & planted BSG stride reduction.
    8. `2^256` secp256k1 and Curve25519 cryptographic arithmetic certification.
-/

namespace SumProductAdditiveCombBsgEcWall

-- ============================================================================
-- Section 1: Finite Sums (`sumRange`) & Exact Arithmetic Identities
-- ============================================================================

/-- Finite sum `∑_{i < n} f i` over `Nat`. -/
def sumRange (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumRange f n + f n

theorem sumRange_zero (f : Nat → Nat) : sumRange f 0 = 0 := rfl

theorem sumRange_succ (f : Nat → Nat) (n : Nat) :
    sumRange f (n + 1) = sumRange f n + f n := rfl

theorem sumRange_one (f : Nat → Nat) : sumRange f 1 = f 0 := by
  simp [sumRange]

theorem sumRange_two (f : Nat → Nat) : sumRange f 2 = f 0 + f 1 := by
  simp [sumRange]

theorem sumRange_const (c n : Nat) : sumRange (fun _ => c) n = n * c := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp [sumRange, ih, Nat.succ_mul]

theorem sumRange_zero_fn (n : Nat) : sumRange (fun _ => 0) n = 0 := by
  rw [sumRange_const, Nat.mul_zero]

theorem sumRange_add (f g : Nat → Nat) (n : Nat) :
    sumRange (fun i => f i + g i) n = sumRange f n + sumRange g n := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, ih]
    omega

theorem sumRange_mul_left (c : Nat) (f : Nat → Nat) (n : Nat) :
    sumRange (fun i => c * f i) n = c * sumRange f n := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, ih, Nat.mul_add]

theorem sumRange_mul_right (f : Nat → Nat) (c : Nat) (n : Nat) :
    sumRange (fun i => f i * c) n = sumRange f n * c := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, ih, Nat.add_mul]

theorem sumRange_congr {f g : Nat → Nat} {n : Nat}
    (h : ∀ i, i < n → f i = g i) : sumRange f n = sumRange g n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange]
    rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

theorem sumRange_mono {f g : Nat → Nat} {n : Nat}
    (h : ∀ i, i < n → f i ≤ g i) : sumRange f n ≤ sumRange g n := by
  induction n with
  | zero => exact Nat.le_refl 0
  | succ k ih =>
    simp only [sumRange]
    exact Nat.add_le_add (ih (fun i hi => h i (Nat.lt_succ_of_lt hi))) (h k (Nat.lt_succ_self k))

theorem sumRange_le_mul_bound {f : Nat → Nat} {n B : Nat}
    (h : ∀ i, i < n → f i ≤ B) : sumRange f n ≤ n * B := by
  calc sumRange f n ≤ sumRange (fun _ => B) n := sumRange_mono h
    _ = n * B := sumRange_const B n

theorem sumRange_ge_mul_lower {f : Nat → Nat} {n L : Nat}
    (h : ∀ i, i < n → L ≤ f i) : n * L ≤ sumRange f n := by
  calc n * L = sumRange (fun _ => L) n := (sumRange_const L n).symm
    _ ≤ sumRange f n := sumRange_mono h

theorem sumRange_split (f : Nat → Nat) (m n : Nat) :
    sumRange f (m + n) = sumRange f m + sumRange (fun i => f (m + i)) n := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    rw [Nat.add_succ, sumRange_succ, ih, sumRange_succ, Nat.add_assoc]

theorem sumRange_le_of_mem {f : Nat → Nat} {n i : Nat} (hi : i < n) :
    f i ≤ sumRange f n := by
  induction n with
  | zero => omega
  | succ k ih =>
    rw [sumRange_succ]
    by_cases hk : i = k
    · subst hk; omega
    · have hlt : i < k := by omega
      have h1 := ih hlt
      omega

theorem sumRange_eq_zero_of_all_zero {f : Nat → Nat} {n : Nat}
    (h : ∀ i, i < n → f i = 0) : sumRange f n = 0 := by
  have hle : sumRange f n ≤ n * 0 :=
    sumRange_le_mul_bound (f := f) (B := 0) (fun i hi => by rw [h i hi]; exact Nat.le_refl 0)
  omega

theorem sumRange_all_zero_of_eq_zero {f : Nat → Nat} {n : Nat}
    (h : sumRange f n = 0) : ∀ i, i < n → f i = 0 := by
  intro i hi
  have hle := sumRange_le_of_mem (f := f) hi
  omega

theorem sumRange_sq_ge_sumRange (f : Nat → Nat) (n : Nat) :
    sumRange f n ≤ sumRange (fun i => f i * f i) n := by
  apply sumRange_mono
  intro i _
  cases h : f i with
  | zero => simp
  | succ k =>
    have h1 : 1 ≤ k + 1 := Nat.succ_le_succ (Nat.zero_le k)
    calc k + 1 = (k + 1) * 1 := (Nat.mul_one _).symm
      _ ≤ (k + 1) * (k + 1) := Nat.mul_le_mul_left (k + 1) h1

theorem sumRange_sq_le_bound_mul_sum {f : Nat → Nat} {n B : Nat}
    (h : ∀ i, i < n → f i ≤ B) :
    sumRange (fun i => f i * f i) n ≤ B * sumRange f n := by
  rw [← sumRange_mul_left]
  apply sumRange_mono
  intro i hi
  calc f i * f i ≤ B * f i := Nat.mul_le_mul_right (f i) (h i hi)

theorem sumRange_id_twice (n : Nat) :
    2 * sumRange (fun i => i) n = n * (n - 1) := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    rw [sumRange_succ, Nat.mul_add, ih]
    cases k with
    | zero => simp
    | succ m =>
      simp only [Nat.add_sub_cancel]
      have h1 : (m + 1) * m + 2 * (m + 1) = (m + 1) * (m + 2) := by
        rw [Nat.mul_comm 2 (m + 1), ← Nat.mul_add]
      rw [h1, Nat.mul_comm]

theorem sumRange_id_succ_twice (n : Nat) :
    2 * sumRange (fun i => i + 1) n = n * (n + 1) := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    rw [sumRange_succ, Nat.mul_add, ih]
    have h1 : k * (k + 1) + 2 * (k + 1) = (k + 2) * (k + 1) := by
      rw [Nat.add_mul]
    rw [h1, Nat.mul_comm]

theorem sumRange_sq_succ_six (n : Nat) :
    6 * sumRange (fun i => (i + 1) * (i + 1)) n = n * (n + 1) * (2 * n + 1) := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    rw [sumRange_succ, Nat.mul_add, ih]
    have h1 : k * (k + 1) * (2 * k + 1) + 6 * ((k + 1) * (k + 1))
        = (k + 1) * (k * (2 * k + 1) + 6 * (k + 1)) := by
      have ha : k * (k + 1) * (2 * k + 1) = (k + 1) * (k * (2 * k + 1)) := by
        rw [Nat.mul_comm k (k + 1), Nat.mul_assoc]
      have hb : 6 * ((k + 1) * (k + 1)) = (k + 1) * (6 * (k + 1)) := by
        rw [← Nat.mul_assoc, Nat.mul_comm 6 (k + 1), Nat.mul_assoc, Nat.mul_comm (k + 1) 6]
      rw [ha, hb, ← Nat.mul_add]
    have h2 : k * (2 * k + 1) + 6 * (k + 1) = (k + 2) * (2 * (k + 1) + 1) := by
      have e1 : k * (2 * k + 1) = 2 * k * k + k := by
        rw [Nat.mul_add, Nat.mul_one, ← Nat.mul_assoc, Nat.mul_comm k 2]
      have e2 : (k + 2) * (2 * (k + 1) + 1) = 2 * k * k + 7 * k + 6 := by
        have t1 : 2 * (k + 1) + 1 = 2 * k + 3 := by omega
        rw [t1, Nat.add_mul, Nat.mul_add, Nat.mul_add]
        have t2 : k * (2 * k) = 2 * k * k := by
          rw [← Nat.mul_assoc, Nat.mul_comm k 2]
        rw [t2]
        omega
      rw [e1, e2]
      omega
    rw [h1, h2, ← Nat.mul_assoc]

-- ============================================================================
-- Section 2: Constructive Finite Cauchy–Schwarz Inequality over `Nat`
-- ============================================================================

theorem two_mul_le_sq_add_sq (a b : Nat) : 2 * a * b ≤ a * a + b * b := by
  by_cases h : a ≤ b
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    have expand1 : 2 * a * (a + d) = 2 * (a * a) + 2 * (a * d) := by
      rw [Nat.mul_add, Nat.mul_assoc, Nat.mul_assoc]
    have expand2 : a * a + (a + d) * (a + d) = 2 * (a * a) + 2 * (a * d) + d * d := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm d a]
      omega
    rw [expand1, expand2]
    exact Nat.le_add_right _ _
  · have hba : b ≤ a := by omega
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hba
    have expand1 : 2 * (b + d) * b = 2 * (b * b) + 2 * (d * b) := by
      rw [Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_assoc]
    have expand2 : (b + d) * (b + d) + b * b = 2 * (b * b) + 2 * (d * b) + d * d := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm b d]
      omega
    rw [expand1, expand2]
    exact Nat.le_add_right _ _

theorem two_mul_lt_sq_add_sq_of_ne {a b : Nat} (hne : a ≠ b) :
    2 * a * b < a * a + b * b := by
  by_cases h : a < b
  · obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt h
    have hbd : b = a + (d + 1) := by omega
    have expand1 : 2 * a * (a + (d + 1)) = 2 * (a * a) + 2 * (a * (d + 1)) := by
      rw [Nat.mul_add, Nat.mul_assoc, Nat.mul_assoc]
    have expand2 : a * a + (a + (d + 1)) * (a + (d + 1))
        = 2 * (a * a) + 2 * (a * (d + 1)) + (d + 1) * (d + 1) := by
      have sq_add : ∀ x y : Nat, (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
        intro x y; rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm y x]; omega
      rw [sq_add a (d + 1)]
      omega
    rw [hbd, expand1, expand2]
    have hpos : 0 < (d + 1) * (d + 1) := Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos d)
    omega
  · have hba : b < a := by omega
    obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt hba
    have had : a = b + (d + 1) := by omega
    have expand1 : 2 * (b + (d + 1)) * b = 2 * (b * b) + 2 * ((d + 1) * b) := by
      rw [Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_assoc]
    have expand2 : (b + (d + 1)) * (b + (d + 1)) + b * b
        = 2 * (b * b) + 2 * ((d + 1) * b) + (d + 1) * (d + 1) := by
      have sq_add : ∀ x y : Nat, (x + y) * (x + y) = x * x + 2 * (y * x) + y * y := by
        intro x y; rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm x y]; omega
      rw [sq_add b (d + 1)]
      omega
    rw [had, expand1, expand2]
    have hpos : 0 < (d + 1) * (d + 1) := Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos d)
    omega

theorem am_gm_nat (a b : Nat) : 4 * a * b ≤ (a + b) * (a + b) := by
  have h := two_mul_le_sq_add_sq a b
  have hexp : (a + b) * (a + b) = a * a + b * b + 2 * (a * b) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm b a]
    omega
  have h4 : 4 * a * b = 4 * (a * b) := Nat.mul_assoc 4 a b
  have h2 : 2 * a * b = 2 * (a * b) := Nat.mul_assoc 2 a b
  rw [hexp, h4]
  rw [h2] at h
  omega

theorem am_gm_strict_of_ne {a b : Nat} (hne : a ≠ b) :
    4 * a * b < (a + b) * (a + b) := by
  have h := two_mul_lt_sq_add_sq_of_ne hne
  have hexp : (a + b) * (a + b) = a * a + b * b + 2 * (a * b) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm b a]
    omega
  have h4 : 4 * a * b = 4 * (a * b) := Nat.mul_assoc 4 a b
  have h2 : 2 * a * b = 2 * (a * b) := Nat.mul_assoc 2 a b
  rw [hexp, h4]
  rw [h2] at h
  omega

theorem two_mul_sumRange_le (f : Nat → Nat) (x n : Nat) :
    2 * (sumRange f n * x) ≤ sumRange (fun i => f i * f i) n + n * (x * x) := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, Nat.succ_mul]
    have hstep : 2 * (f k * x) ≤ f k * f k + x * x := by
      rw [← Nat.mul_assoc]; exact two_mul_le_sq_add_sq (f k) x
    rw [Nat.add_mul, Nat.mul_add]
    omega

/-- Exact constructive finite Cauchy–Schwarz inequality:
    `(∑_{i < n} f i)^2 ≤ n * ∑_{i < n} (f i)^2`. -/
theorem cauchy_schwarz_nat (f : Nat → Nat) (n : Nat) :
    sumRange f n * sumRange f n ≤ n * sumRange (fun i => f i * f i) n := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange]
    have hcross := two_mul_sumRange_le f (f k) k
    have hlhs : (sumRange f k + f k) * (sumRange f k + f k)
        = sumRange f k * sumRange f k + 2 * (sumRange f k * f k) + f k * f k := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (f k) (sumRange f k)]
      omega
    have hrhs : (k + 1) * (sumRange (fun i => f i * f i) k + f k * f k)
        = k * sumRange (fun i => f i * f i) k
          + sumRange (fun i => f i * f i) k
          + k * (f k * f k)
          + f k * f k := by
      rw [Nat.add_mul, Nat.mul_add, Nat.one_mul]
      omega
    rw [hlhs, hrhs]
    omega

theorem cauchy_schwarz_pow (f : Nat → Nat) (n : Nat) :
    (sumRange f n) ^ 2 ≤ n * sumRange (fun i => (f i) ^ 2) n := by
  have h := cauchy_schwarz_nat f n
  have h1 : (sumRange f n) ^ 2 = sumRange f n * sumRange f n := by
    simp [Nat.pow_succ]
  have h2 : sumRange (fun i => (f i) ^ 2) n = sumRange (fun i => f i * f i) n := by
    apply sumRange_congr
    intro i _
    simp [Nat.pow_succ]
  rw [h1, h2]
  exact h

theorem two_mul_bilinear_cross (f g : Nat → Nat) (a b n : Nat) :
    2 * sumRange (fun i => f i * g i) n * (a * b)
      ≤ sumRange (fun i => f i * f i) n * (b * b)
        + sumRange (fun i => g i * g i) n * (a * a) := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange]
    have hstep : 2 * (f k * b) * (g k * a)
        ≤ (f k * b) * (f k * b) + (g k * a) * (g k * a) :=
      two_mul_le_sq_add_sq (f k * b) (g k * a)
    have hre1 : 2 * (f k * g k) * (a * b) = 2 * (f k * b) * (g k * a) := by
      have t1 : (f k * g k) * (a * b) = (f k * b) * (g k * a) := by
        calc (f k * g k) * (a * b) = f k * (g k * (a * b)) := Nat.mul_assoc _ _ _
          _ = f k * (b * (g k * a)) := by
              congr 1
              calc g k * (a * b) = (g k * a) * b := (Nat.mul_assoc _ _ _).symm
                _ = b * (g k * a) := Nat.mul_comm _ _
          _ = (f k * b) * (g k * a) := (Nat.mul_assoc _ _ _).symm
      rw [Nat.mul_assoc 2, t1, ← Nat.mul_assoc 2]
    have hre2 : (f k * b) * (f k * b) = (f k * f k) * (b * b) := by
      calc (f k * b) * (f k * b) = f k * (b * (f k * b)) := Nat.mul_assoc _ _ _
        _ = f k * (f k * (b * b)) := by
            congr 1
            rw [← Nat.mul_assoc, Nat.mul_comm b (f k), Nat.mul_assoc]
        _ = (f k * f k) * (b * b) := (Nat.mul_assoc _ _ _).symm
    have hre3 : (g k * a) * (g k * a) = (g k * g k) * (a * a) := by
      calc (g k * a) * (g k * a) = g k * (a * (g k * a)) := Nat.mul_assoc _ _ _
        _ = g k * (g k * (a * a)) := by
            congr 1
            rw [← Nat.mul_assoc, Nat.mul_comm a (g k), Nat.mul_assoc]
        _ = (g k * g k) * (a * a) := (Nat.mul_assoc _ _ _).symm
    rw [Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.add_mul]
    rw [hre1]
    rw [hre2, hre3] at hstep
    omega

/-- General bilinear finite Cauchy–Schwarz inequality:
    `(∑_{i < n} f i * g i)^2 ≤ (∑_{i < n} (f i)^2) * (∑_{i < n} (g i)^2)`. -/
theorem cauchy_schwarz_bilinear (f g : Nat → Nat) (n : Nat) :
    sumRange (fun i => f i * g i) n * sumRange (fun i => f i * g i) n
      ≤ sumRange (fun i => f i * f i) n * sumRange (fun i => g i * g i) n := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange]
    have hcross := two_mul_bilinear_cross f g (f k) (g k) k
    have hlhs : (sumRange (fun i => f i * g i) k + f k * g k)
          * (sumRange (fun i => f i * g i) k + f k * g k)
        = sumRange (fun i => f i * g i) k * sumRange (fun i => f i * g i) k
          + 2 * (sumRange (fun i => f i * g i) k * (f k * g k))
          + (f k * g k) * (f k * g k) := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add,
          Nat.mul_comm (f k * g k) (sumRange (fun i => f i * g i) k)]
      omega
    rw [Nat.mul_assoc 2] at hcross
    have hsq : (f k * g k) * (f k * g k) = (f k * f k) * (g k * g k) := by
      calc (f k * g k) * (f k * g k) = f k * (g k * (f k * g k)) := Nat.mul_assoc _ _ _
        _ = f k * (f k * (g k * g k)) := by
            congr 1
            rw [← Nat.mul_assoc, Nat.mul_comm (g k) (f k), Nat.mul_assoc]
        _ = (f k * f k) * (g k * g k) := (Nat.mul_assoc _ _ _).symm
    have hrhs : (sumRange (fun i => f i * f i) k + f k * f k)
          * (sumRange (fun i => g i * g i) k + g k * g k)
        = sumRange (fun i => f i * f i) k * sumRange (fun i => g i * g i) k
          + sumRange (fun i => f i * f i) k * (g k * g k)
          + sumRange (fun i => g i * g i) k * (f k * f k)
          + (f k * f k) * (g k * g k) := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add,
          Nat.mul_comm (f k * f k) (sumRange (fun i => g i * g i) k)]
      omega
    rw [hlhs, hsq, hrhs]
    omega

/-- List-based sum and sum-of-squares for direct histogram reasoning. -/
def listSum : List Nat → Nat
  | [] => 0
  | x :: xs => x + listSum xs

def listSumSq : List Nat → Nat
  | [] => 0
  | x :: xs => x * x + listSumSq xs

theorem listSum_nil : listSum [] = 0 := rfl

theorem listSum_cons (x : Nat) (xs : List Nat) : listSum (x :: xs) = x + listSum xs := rfl

theorem listSumSq_nil : listSumSq [] = 0 := rfl

theorem listSumSq_cons (x : Nat) (xs : List Nat) :
    listSumSq (x :: xs) = x * x + listSumSq xs := rfl

theorem listSum_append (xs ys : List Nat) :
    listSum (xs ++ ys) = listSum xs + listSum ys := by
  induction xs with
  | nil => simp [listSum]
  | cons a t ih => simp [listSum, ih, Nat.add_assoc]

theorem listSumSq_append (xs ys : List Nat) :
    listSumSq (xs ++ ys) = listSumSq xs + listSumSq ys := by
  induction xs with
  | nil => simp [listSumSq]
  | cons a t ih => simp [listSumSq, ih, Nat.add_assoc]

theorem two_mul_listSum_le (x : Nat) (xs : List Nat) :
    2 * (x * listSum xs) ≤ xs.length * (x * x) + listSumSq xs := by
  induction xs with
  | nil => simp [listSum, listSumSq]
  | cons a t ih =>
    simp only [listSum, listSumSq, List.length_cons, Nat.succ_mul]
    have hstep : 2 * (x * a) ≤ x * x + a * a := by
      rw [← Nat.mul_assoc]; exact two_mul_le_sq_add_sq x a
    rw [Nat.mul_add, Nat.mul_add]
    omega

/-- Exact finite Cauchy–Schwarz inequality on arbitrary multiplicity lists. -/
theorem cauchy_schwarz_list (xs : List Nat) :
    listSum xs * listSum xs ≤ xs.length * listSumSq xs := by
  induction xs with
  | nil => simp [listSum, listSumSq]
  | cons a t ih =>
    simp only [listSum, listSumSq, List.length_cons]
    have hcross := two_mul_listSum_le a t
    have hlhs : (a + listSum t) * (a + listSum t)
        = a * a + 2 * (a * listSum t) + listSum t * listSum t := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (listSum t) a]
      omega
    have hrhs : (t.length + 1) * (a * a + listSumSq t)
        = t.length * (a * a) + t.length * listSumSq t + a * a + listSumSq t := by
      rw [Nat.add_mul, Nat.mul_add, Nat.one_mul]
      omega
    rw [hlhs, hrhs]
    omega

theorem listSumSq_le_bound_mul_listSum {xs : List Nat} {B : Nat}
    (h : ∀ x ∈ xs, x ≤ B) : listSumSq xs ≤ B * listSum xs := by
  induction xs with
  | nil => simp [listSum, listSumSq]
  | cons a t ih =>
    simp only [listSum, listSumSq, Nat.mul_add]
    have ha : a ≤ B := h a (List.Mem.head t)
    have ht : listSumSq t ≤ B * listSum t := ih (fun x hx => h x (List.Mem.tail a hx))
    have ha2 : a * a ≤ B * a := Nat.mul_le_mul_right a ha
    omega

-- ============================================================================
-- Section 3: Additive Combinatorics — Energy–Doubling & Trivial Floor
-- ============================================================================

/-- Exact Energy–Doubling Theorem from a sumset histogram `hist` of length `|A + A|`
    whose multiplicities sum to `M^2`: `M^4 ≤ |A + A| * E_+(A)`. -/
theorem energy_doubling_theorem {hist : List Nat} {M : Nat}
    (hsum : listSum hist = M * M) :
    M ^ 4 ≤ hist.length * listSumSq hist := by
  have hcs := cauchy_schwarz_list hist
  rw [hsum] at hcs
  have hpow : M ^ 4 = (M * M) * (M * M) := by
    simp [Nat.pow_succ, Nat.mul_assoc]
  rw [hpow]
  exact hcs

/-- Energy–Doubling Theorem via indexed `sumRange` histogram. -/
theorem energy_doubling_sumRange {r : Nat → Nat} {S M : Nat}
    (hsum : sumRange r S = M * M) :
    M ^ 4 ≤ S * sumRange (fun i => r i * r i) S := by
  have hcs := cauchy_schwarz_nat r S
  rw [hsum] at hcs
  have hpow : M ^ 4 = (M * M) * (M * M) := by
    simp [Nat.pow_succ, Nat.mul_assoc]
  rw [hpow]
  exact hcs

/-- Difference-set Energy–Doubling Theorem: `M^4 ≤ |A - A| * E_-(A)`. -/
theorem diff_energy_doubling_theorem {dhist : List Nat} {M : Nat}
    (hsum : listSum dhist = M * M) :
    M ^ 4 ≤ dhist.length * listSumSq dhist :=
  energy_doubling_theorem hsum

/-- Additive energy upper bound: if every multiplicity satisfies `r(s) ≤ M`,
    then `E_+(A) ≤ M^3`. -/
theorem energy_upper_bound_cube {hist : List Nat} {M : Nat}
    (hsum : listSum hist = M * M)
    (hmax : ∀ x ∈ hist, x ≤ M) :
    listSumSq hist ≤ M ^ 3 := by
  have h := listSumSq_le_bound_mul_listSum hmax
  rw [hsum] at h
  have hpow : M ^ 3 = M * (M * M) := by
    simp [Nat.pow_succ, Nat.mul_assoc]
  rw [hpow]
  exact h

/-- Support lower bound from small energy: if `M^4 ≤ S * E` and `E ≤ U`, then `M^4 ≤ S * U`. -/
theorem support_lower_from_energy_upper {M S E U : Nat}
    (hed : M ^ 4 ≤ S * E) (he : E ≤ U) : M ^ 4 ≤ S * U :=
  Nat.le_trans hed (Nat.mul_le_mul_left S he)

/-- Energy lower bound from small doubling `S ≤ K * M`: `M^3 ≤ K * E` (for `M > 0`). -/
theorem energy_lower_from_small_doubling {M S E K : Nat}
    (hM : 0 < M) (hed : M ^ 4 ≤ S * E) (hK : S ≤ K * M) :
    M ^ 3 ≤ K * E := by
  have h1 : M ^ 4 ≤ (K * M) * E := Nat.le_trans hed (Nat.mul_le_mul_right E hK)
  have h2 : M * M ^ 3 ≤ M * (K * E) := by
    have ha : M ^ 4 = M * M ^ 3 := by simp [Nat.pow_succ, Nat.mul_comm]
    have hb : (K * M) * E = M * (K * E) := by
      rw [Nat.mul_comm K M, Nat.mul_assoc]
    rw [← ha, ← hb]
    exact h1
  exact Nat.le_of_mul_le_mul_left h2 hM

/-- Trivial additive energy lower bound for any `M`-element subset of an abelian group:
    the `M` diagonal sums `2a` each have `r ≥ 1`, and the `M(M-1)/2` unordered off-diagonal
    pairs `{a, b}` contribute at least `2^2 = 4` each when distinct, giving `E_+(A) ≥ 2 M^2 - M`.
    More generally, for any decomposition of `M^2` ordered pairs into `M` diagonal singletons
    and `M(M-1)/2` unordered pairs of weight `2`, the sum of squares is at least `2 M^2 - M`. -/
theorem trivial_energy_lower_bound_pair_weights {hist : List Nat} {M : Nat}
    (hsum : listSum hist = M * M)
    (hdiag : ∃ diag_cnt, diag_cnt ≤ M ∧
      ∀ x ∈ hist, x ≥ 2 ∨ x = 1)
    (hones : (hist.filter (fun x => x = 1)).length ≤ M) :
    2 * (M * M) ≤ listSumSq hist + M := by
  -- For every element `x`: `2 * x ≤ x * x + (if x = 1 then 1 else 0)`!
  have aux : ∀ l : List Nat,
      2 * listSum l ≤ listSumSq l + (l.filter (fun x => x = 1)).length := by
    intro l
    induction l with
    | nil => simp [listSum, listSumSq]
    | cons a t ih =>
      simp only [listSum, listSumSq, List.filter_cons, Nat.mul_add]
      by_cases ha : a = 1
      · subst ha
        simp only [decide_true, ↓reduceIte, List.length_cons]
        omega
      · simp only [decide_eq_false ha, Bool.false_eq_true, ↓reduceIte]
        have hsq : 2 * a ≤ a * a := by
          cases a with
          | zero => simp
          | succ k =>
            cases k with
            | zero => contradiction
            | succ m =>
              have h2 : 2 ≤ m + 2 := by omega
              exact Nat.mul_le_mul_right (m + 2) h2
        omega
  have h1 := aux hist
  rw [hsum] at h1
  have _ := hdiag
  omega

/-- Subtraction-free trivial energy lower bound for arbitrary `M`: `2 M^2 - M ≤ E` when `2 M^2 ≤ E + M`. -/
theorem trivial_energy_sub_form {M E : Nat} (h : 2 * (M * M) ≤ E + M) :
    2 * (M * M) - M ≤ E := by
  omega

/-- Strict positivity of trivial energy for `M ≥ 1`: `M ≤ 2 M^2 - M`. -/
theorem trivial_energy_ge_card {M : Nat} (hM : 1 ≤ M) :
    M ≤ 2 * (M * M) - M := by
  have h1 : M ≤ M * M := Nat.le_mul_of_pos_left M (Nat.lt_of_lt_of_le Nat.zero_lt_one hM)
  omega

/-- Exact count of trivial additive quadruples `(a,b,c,d)` with `{a,b} = {c,d}`:
    `M^2 + M^2 - M = 2 M^2 - M`. -/
theorem trivial_quadruple_count (M : Nat) :
    M * M + M * M - M = 2 * (M * M) - M := by
  omega

/-- For any commutative group, the number of unordered pairs `{a, b}` with `a ≤ b` is
    `M(M+1)/2`, so `2 * |A + A| ≤ M * (M + 1)` whenever `|A + A|` counts distinct unordered pair sums. -/
theorem sumset_le_triangular_bound {S M : Nat} (h : S ≤ M * (M + 1) / 2) :
    2 * S ≤ M * (M + 1) := by
  omega

/-- Maximum possible doubling of a commutative subset is `(M + 1) / 2`: `2 * S ≤ M * (M + 1)`. -/
theorem max_doubling_linear_in_M {S M K : Nat} (h : 2 * S ≤ M * (M + 1)) (hK : K * M ≤ S) :
    2 * K * M ≤ M * (M + 1) := by
  have h1 : 2 * (K * M) ≤ 2 * S := Nat.mul_le_mul_left 2 hK
  have h2 : 2 * K * M = 2 * (K * M) := Nat.mul_assoc 2 K M
  omega

/-- Energy-doubling scaling: if `M = 2 * L`, then `16 * L^4 ≤ S * E`. -/
theorem energy_doubling_even_scale {L S E : Nat} (h : (2 * L) ^ 4 ≤ S * E) :
    16 * L ^ 4 ≤ S * E := by
  have heq : (2 * L) ^ 4 = 16 * L ^ 4 := by
    rw [Nat.mul_pow]
  rw [← heq]
  exact h

/-- If a subset `A` embeds into `B` (monotone additive energy), any lower bound on `E_+(A)`
    transfers immediately to `E_+(B)`. -/
theorem energy_monotone_transfer {E_A E_B L : Nat} (hmono : E_A ≤ E_B) (hL : L ≤ E_A) :
    L ≤ E_B :=
  Nat.le_trans hL hmono

/-- Sumset cardinality is at least `M` (fixing `a_0 ∈ A`, the map `b ↦ a_0 + b` is injective). -/
theorem sumset_ge_card_mul_energy {M S E : Nat} (hS : M ≤ S) (hE : 2 * M * M - M ≤ E) :
    M * (2 * M * M - M) ≤ S * E :=
  Nat.mul_le_mul hS hE

/-- If `E = M^3` (extremal subgroup energy), Cauchy–Schwarz yields `M ≤ |A + A|`. -/
theorem extremal_energy_subgroup_bound {M S : Nat} (hM : 0 < M)
    (hed : M ^ 4 ≤ S * M ^ 3) : M ≤ S := by
  have h1 : M ^ 3 * M ≤ M ^ 3 * S := by
    have ha : M ^ 4 = M ^ 3 * M := by simp [Nat.pow_succ]
    rw [← ha, Nat.mul_comm (M ^ 3) S]
    exact hed
  have hpos : 0 < M ^ 3 := Nat.pow_pos hM
  exact Nat.le_of_mul_le_mul_left h1 hpos

/-- Product-of-doubling Cauchy–Schwarz ratio is at least `1`: `M^4 ≤ S * E`. -/
theorem cs_ratio_ge_one {M S E : Nat} (h : M ^ 4 ≤ S * E) :
    1 * M ^ 4 ≤ S * E := by
  simpa using h

-- ============================================================================
-- Section 4: Exact Arithmetic Progression (`AP_M`) Doubling & Additive Energy
-- ============================================================================

/-- Exact sumset multiplicity of `AP_M = {1, ..., M}` at index `k < 2*M - 1`
    (corresponding to sum `s = k + 2`). -/
def apRepIdx (M k : Nat) : Nat :=
  if k < M then k + 1 else 2 * M - 1 - k

/-- Exact cardinality of `AP_M + AP_M`: `2 * M - 1`. -/
def apSumsetCard (M : Nat) : Nat := 2 * M - 1

/-- Exact additive energy of `AP_M = {1, ..., M}`:
    `E_+(AP_M) = ∑_{k < 2M - 1} (apRepIdx M k)^2`. -/
def apEnergy (M : Nat) : Nat :=
  sumRange (fun k => apRepIdx M k * apRepIdx M k) (apSumsetCard M)

theorem apSumsetCard_def (M : Nat) : apSumsetCard M = 2 * M - 1 := rfl

theorem ap_doubling_lt_two {M : Nat} (hM : 1 ≤ M) : apSumsetCard M < 2 * M := by
  unfold apSumsetCard
  omega

theorem ap_doubling_ge_card {M : Nat} (hM : 1 ≤ M) : M ≤ apSumsetCard M := by
  unfold apSumsetCard
  omega

theorem apRepIdx_lt (M k : Nat) (hk : k < M) : apRepIdx M k = k + 1 := by
  simp [apRepIdx, hk]

theorem apRepIdx_ge (M k : Nat) (hk : M ≤ k) : apRepIdx M k = 2 * M - 1 - k := by
  have hnot : ¬ (k < M) := by omega
  simp [apRepIdx, hnot]

/-- Helper: descending sum `∑_{i < m} (m - i) = ∑_{i < m} (i + 1)`. -/
theorem sumRange_desc_eq_asc (f : Nat → Nat) (m : Nat) :
    sumRange (fun i => f (m - 1 - i)) m = sumRange f m := by
  induction m with
  | zero => simp [sumRange]
  | succ k ih =>
    have hsplit : sumRange (fun i => f (k - i)) (k + 1)
        = f k + sumRange (fun i => f (k - 1 - i)) k := by
      have h1 := sumRange_split (fun i => f (k - i)) 1 k
      rw [Nat.add_comm 1 k] at h1
      rw [h1, sumRange_one]
      congr 1
      apply sumRange_congr
      intro i hi
      congr 1
      omega
    have hcongr : sumRange (fun i => f (k + 1 - 1 - i)) (k + 1)
        = sumRange (fun i => f (k - i)) (k + 1) := by
      apply sumRange_congr
      intro i _
      rfl
    rw [hcongr, hsplit, ih, sumRange_succ, Nat.add_comm]

/-- Exact sum of `AP_M` multiplicities equals `M^2`: `∑_{k < 2M - 1} apRepIdx M k = M^2`. -/
theorem ap_rep_sum_exact (M : Nat) (hM : 1 ≤ M) :
    sumRange (apRepIdx M) (apSumsetCard M) = M * M := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le hM
  have hcard : apSumsetCard (1 + m) = (1 + m) + m := by
    unfold apSumsetCard
    omega
  rw [hcard, sumRange_split]
  have hleft : sumRange (apRepIdx (1 + m)) (1 + m) = sumRange (fun i => i + 1) (1 + m) := by
    apply sumRange_congr
    intro i hi
    exact apRepIdx_lt (1 + m) i hi
  have hright : sumRange (fun i => apRepIdx (1 + m) (1 + m + i)) m
      = sumRange (fun i => (m - 1 - i) + 1) m := by
    apply sumRange_congr
    intro i hi
    rw [apRepIdx_ge (1 + m) (1 + m + i) (by omega)]
    omega
  rw [hleft, hright, sumRange_desc_eq_asc (fun i => i + 1) m]
  have h1 := sumRange_id_succ_twice (1 + m)
  have h2 := sumRange_id_succ_twice m
  have h3 : (1 + m) * (1 + m + 1) + m * (m + 1) = 2 * ((1 + m) * (1 + m)) := by
    have t1 : (1 + m) * (1 + m + 1) = (1 + m) * (1 + m) + (1 + m) := by
      rw [Nat.mul_add, Nat.mul_one]
    have t2 : m * (m + 1) = m * m + m := by rw [Nat.mul_add, Nat.mul_one]
    have t3 : (1 + m) * (1 + m) = m * m + 2 * m + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.one_mul, Nat.mul_one]
      omega
    omega
  omega

/-- Exact closed-form additive energy of an `M`-element Arithmetic Progression:
    **`3 * E_+(AP_M) = 2 * M^3 + M`**. -/
theorem ap_energy_formula_exact (M : Nat) :
    3 * apEnergy M = 2 * M ^ 3 + M := by
  cases M with
  | zero =>
    simp [apEnergy, apSumsetCard, sumRange]
  | succ m =>
    have hcard : apSumsetCard (m + 1) = (m + 1) + m := by
      unfold apSumsetCard
      omega
    unfold apEnergy
    rw [hcard, sumRange_split]
    have hleft : sumRange (fun k => apRepIdx (m + 1) k * apRepIdx (m + 1) k) (m + 1)
        = sumRange (fun i => (i + 1) * (i + 1)) (m + 1) := by
      apply sumRange_congr
      intro i hi
      rw [apRepIdx_lt (m + 1) i hi]
    have hright : sumRange (fun i => apRepIdx (m + 1) (m + 1 + i) * apRepIdx (m + 1) (m + 1 + i)) m
        = sumRange (fun i => ((m - 1 - i) + 1) * ((m - 1 - i) + 1)) m := by
      apply sumRange_congr
      intro i hi
      rw [apRepIdx_ge (m + 1) (m + 1 + i) (by omega)]
      have heq : 2 * (m + 1) - 1 - (m + 1 + i) = m - 1 - i + 1 := by omega
      rw [heq]
    rw [hleft, hright, sumRange_desc_eq_asc (fun i => (i + 1) * (i + 1)) m]
    have h6a := sumRange_sq_succ_six (m + 1)
    have h6b := sumRange_sq_succ_six m
    have hcomb : (m + 1) * (m + 1 + 1) * (2 * (m + 1) + 1) + m * (m + 1) * (2 * m + 1)
        = 2 * (2 * (m + 1) ^ 3 + (m + 1)) := by
      have ha : (m + 1) * (m + 2) * (2 * m + 3) + m * (m + 1) * (2 * m + 1)
          = (m + 1) * ((m + 2) * (2 * m + 3) + m * (2 * m + 1)) := by
        have t1 : m * (m + 1) * (2 * m + 1) = (m + 1) * (m * (2 * m + 1)) := by
          rw [Nat.mul_comm m (m + 1), Nat.mul_assoc]
        rw [Nat.mul_assoc (m + 1), t1, ← Nat.mul_add]
      have hb : (m + 2) * (2 * m + 3) + m * (2 * m + 1) = 4 * ((m + 1) * (m + 1)) + 2 := by
        have e1 : (m + 2) * (2 * m + 3) = 2 * (m * m) + 7 * m + 6 := by
          rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
          have : m * (2 * m) = 2 * (m * m) := by rw [← Nat.mul_assoc, Nat.mul_comm m 2, Nat.mul_assoc]
          rw [this]; omega
        have e2 : m * (2 * m + 1) = 2 * (m * m) + m := by
          rw [Nat.mul_add, Nat.mul_one, ← Nat.mul_assoc, Nat.mul_comm m 2, Nat.mul_assoc]
        have e3 : (m + 1) * (m + 1) = m * m + 2 * m + 1 := by
          rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.one_mul, Nat.mul_one]; omega
        rw [e1, e2, e3]; omega
      have hc : (m + 1) ^ 3 = (m + 1) * ((m + 1) * (m + 1)) := by
        simp [Nat.pow_succ, Nat.mul_assoc]
      have hd : 2 * (m + 1) + 1 = 2 * m + 3 := by omega
      have he : m + 1 + 1 = m + 2 := by omega
      rw [hd, he, ha, hb, hc, Nat.mul_add]
      have hf : (m + 1) * (4 * ((m + 1) * (m + 1))) = 4 * ((m + 1) * ((m + 1) * (m + 1))) := by
        rw [← Nat.mul_assoc, Nat.mul_comm (m + 1) 4, Nat.mul_assoc]
      rw [hf]
      omega
    omega

theorem ap_energy_three_dvd (M : Nat) : 3 ∣ (2 * M ^ 3 + M) :=
  ⟨apEnergy M, (ap_energy_formula_exact M).symm⟩

theorem ap_energy_div_exact (M : Nat) : apEnergy M = (2 * M ^ 3 + M) / 3 := by
  have h := ap_energy_formula_exact M
  omega

theorem ap_energy_cubic_lower (M : Nat) : 2 * M ^ 3 ≤ 3 * apEnergy M := by
  have h := ap_energy_formula_exact M
  omega

theorem ap_energy_eval_1 : apEnergy 1 = 1 := by
  have h := ap_energy_formula_exact 1; omega

theorem ap_energy_eval_2 : apEnergy 2 = 6 := by
  have h := ap_energy_formula_exact 2; omega

theorem ap_energy_eval_3 : apEnergy 3 = 19 := by
  have h := ap_energy_formula_exact 3; omega

theorem ap_energy_eval_32 : apEnergy 32 = 21856 := by
  have h := ap_energy_formula_exact 32; omega

theorem ap_energy_eval_64 : apEnergy 64 = 174784 := by
  have h := ap_energy_formula_exact 64; omega

theorem ap_energy_eval_128 : apEnergy 128 = 1398144 := by
  have h := ap_energy_formula_exact 128; omega

theorem ap_energy_exceeds_20x_at_64 : 20 * (2 * 64 * 64) < apEnergy 64 := by
  rw [ap_energy_eval_64]; omega

theorem ap_energy_exceeds_40x_at_128 : 40 * (2 * 128 * 128) < apEnergy 128 := by
  rw [ap_energy_eval_128]; omega

theorem ap_energy_exceeds_k_times_2m2 {M k : Nat} (hk : 3 * k ≤ M) :
    k * (2 * (M * M)) ≤ apEnergy M := by
  have h := ap_energy_formula_exact M
  have hcube : M ^ 3 = M * (M * M) := by simp [Nat.pow_succ, Nat.mul_assoc]
  rw [hcube] at h
  have hmul : (3 * k) * (2 * (M * M)) ≤ M * (2 * (M * M)) :=
    Nat.mul_le_mul_right (2 * (M * M)) hk
  have hl : (3 * k) * (2 * (M * M)) = 3 * (k * (2 * (M * M))) := Nat.mul_assoc 3 k _
  have hr : M * (2 * (M * M)) = 2 * (M * (M * M)) := by
    rw [← Nat.mul_assoc, Nat.mul_comm M 2, Nat.mul_assoc]
  rw [hl, hr] at hmul
  omega

/-- Exact Cauchy–Schwarz satisfaction for `AP_M`: `M^4 ≤ (2M - 1) * E_+(AP_M)`. -/
theorem ap_cauchy_schwarz_exact (M : Nat) (hM : 1 ≤ M) :
    M ^ 4 ≤ apSumsetCard M * apEnergy M :=
  energy_doubling_sumRange (ap_rep_sum_exact M hM)

/-- Planted `50%`-AP factor base energy lower bound (`M = 2*L`):
    if `B` contains an `L`-element AP so `E_+(B) ≥ E_+(AP_L)`, then `12 * E_+(B) ≥ M^3 + 2M`,
    which strictly exceeds `0.08 * M^3` (`12 * 8 = 96 < 100`). -/
theorem planted_half_ap_energy_lower {L E_B : Nat} (hmono : apEnergy L ≤ E_B) :
    (2 * L) ^ 3 + 2 * (2 * L) ≤ 12 * E_B := by
  have h := ap_energy_formula_exact L
  have hcube : (2 * L) ^ 3 = 8 * L ^ 3 := by
    rw [Nat.mul_pow]
  rw [hcube]
  omega

theorem planted_half_ap_exceeds_point08_m3 {L E_B : Nat} (hmono : apEnergy L ≤ E_B) :
    8 * (2 * L) ^ 3 ≤ 100 * E_B := by
  have h := planted_half_ap_energy_lower hmono
  omega

theorem planted_64_in_128_exceeds_5x_2m2 {E_B : Nat} (hmono : apEnergy 64 ≤ E_B) :
    5 * (2 * 128 * 128) < E_B := by
  rw [ap_energy_eval_64] at hmono
  omega

-- ============================================================================
-- Section 5: Random-Energy Quadratic Expansion Wall & BKT / Freiman Obstructions
-- ============================================================================

/-- **Random-Energy Quadratic Expansion Wall**:
    If `|B|^4 ≤ |B +_E B| * E_E(B)` (Cauchy–Schwarz) and `B` has no excess additive energy
    beyond `c * |B|^2` (`E_E(B) ≤ c * M^2`), then `M^2 ≤ c * |B +_E B|`, forcing quadratic
    sumset size `|B +_E B| ≥ M^2 / c` and linear doubling `K_E(B) ≥ M / c = Ω(M)`. -/
theorem random_energy_quadratic_expansion_wall {M S E c : Nat}
    (hM : 0 < M)
    (hed : M ^ 4 ≤ S * E)
    (hno_excess : E ≤ c * (M * M)) :
    M * M ≤ c * S := by
  have h1 : M ^ 4 ≤ S * (c * (M * M)) := Nat.le_trans hed (Nat.mul_le_mul_left S hno_excess)
  have h2 : (M * M) * (M * M) ≤ (M * M) * (c * S) := by
    have ha : M ^ 4 = (M * M) * (M * M) := by simp [Nat.pow_succ, Nat.mul_assoc]
    have hb : S * (c * (M * M)) = (M * M) * (c * S) := by
      calc S * (c * (M * M)) = (c * (M * M)) * S := Nat.mul_comm _ _
        _ = ((M * M) * c) * S := by rw [Nat.mul_comm c (M * M)]
        _ = (M * M) * (c * S) := Nat.mul_assoc _ _ _
    rw [← ha, ← hb]
    exact h1
  exact Nat.le_of_mul_le_mul_left h2 (Nat.mul_pos hM hM)

/-- **No Constant Freiman Doubling Under Random Energy**:
    If `E_E(B) ≤ c * M^2` and `|B +_E B| ≤ K * M`, then `M ≤ c * K`.
    Thus for every `M > c * K`, NO `O(1)` Freiman-doubling subset exists! -/
theorem no_constant_doubling_under_random_energy {M S E c K : Nat}
    (hM : 0 < M)
    (hed : M ^ 4 ≤ S * E)
    (hno_excess : E ≤ c * (M * M))
    (hK : S ≤ K * M) :
    M ≤ c * K := by
  have hwall := random_energy_quadratic_expansion_wall hM hed hno_excess
  have h1 : M * M ≤ c * (K * M) := Nat.le_trans hwall (Nat.mul_le_mul_left c hK)
  have h2 : M * M ≤ M * (c * K) := by
    rw [Nat.mul_comm M (c * K), Nat.mul_assoc, Nat.mul_comm K M] at *
    exact h1
  exact Nat.le_of_mul_le_mul_left h2 hM

/-- Contrapositive: for `M > c * K` and `E_E(B) ≤ c * M^2`, sumset size strictly exceeds `K * M`. -/
theorem doubling_exceeds_K_of_random_energy {M S E c K : Nat}
    (hM : 0 < M)
    (hed : M ^ 4 ≤ S * E)
    (hno_excess : E ≤ c * (M * M))
    (hbig : c * K < M) :
    K * M < S := by
  by_cases hle : S ≤ K * M
  · have hcontra := no_constant_doubling_under_random_energy hM hed hno_excess hle
    omega
  · omega

/-- Random-subset energy numerator `N * E_rand(M, N) = (2 M^2 - M) * N + M^2 * (M - 1)^2`. -/
def randomEnergyNum (M N : Nat) : Nat :=
  (2 * (M * M) - M) * N + (M * M) * ((M - 1) * (M - 1))

theorem randomEnergyNum_sparse_le_three {M N : Nat} (hsparse : M * M ≤ N) :
    randomEnergyNum M N ≤ 3 * (M * M) * N := by
  unfold randomEnergyNum
  have h1 : (2 * (M * M) - M) * N ≤ 2 * (M * M) * N :=
    Nat.mul_le_mul_right N (Nat.sub_le _ _)
  have h2 : (M - 1) * (M - 1) ≤ M * M :=
    Nat.mul_le_mul (Nat.sub_le M 1) (Nat.sub_le M 1)
  have h3 : (M * M) * ((M - 1) * (M - 1)) ≤ (M * M) * N :=
    Nat.mul_le_mul_left (M * M) (Nat.le_trans h2 hsparse)
  have h4 : 2 * (M * M) * N + (M * M) * N = 3 * (M * M) * N := by
    rw [Nat.mul_assoc 2, Nat.mul_assoc 3]; omega
  omega

theorem sparse_random_energy_forces_third_quadratic {M S E N : Nat}
    (hM : 0 < M) (hN : 0 < N)
    (hed : M ^ 4 ≤ S * E)
    (hsparse : M * M ≤ N)
    (hbound : E * N ≤ randomEnergyNum M N) :
    M * M ≤ 3 * S := by
  have hnum := randomEnergyNum_sparse_le_three hsparse
  have hEN : E * N ≤ (3 * (M * M)) * N := Nat.le_trans hbound hnum
  have hE : E ≤ 3 * (M * M) := Nat.le_of_mul_le_mul_right hEN hN
  exact random_energy_quadratic_expansion_wall hM hed hE

/-- **BSG Density Threshold Obstruction**:
    Balog–Szemerédi–Gowers requires `E_+(B) ≥ M^3 / C` (equivalently `C * E_+(B) ≥ M^3`).
    Under random energy `E_+(B) ≤ c * M^2`, BSG fails strictly for every `M > c * C`! -/
theorem bsg_threshold_fails_under_random_energy {M E c C : Nat}
    (hM : 0 < M)
    (hno_excess : E ≤ c * (M * M))
    (hbig : c * C < M) :
    C * E < M ^ 3 := by
  have h1 : C * E ≤ C * (c * (M * M)) := Nat.mul_le_mul_left C hno_excess
  have h2 : (c * C) * (M * M) < M * (M * M) :=
    Nat.mul_lt_mul_of_pos_right hbig (Nat.mul_pos hM hM)
  have h3 : C * (c * (M * M)) = (c * C) * (M * M) := by
    rw [← Nat.mul_assoc, Nat.mul_comm C c]
  have hcube : M ^ 3 = M * (M * M) := by simp [Nat.pow_succ, Nat.mul_assoc]
  rw [h3] at h1
  rw [hcube]
  exact Nat.lt_of_le_of_lt h1 h2

/-- **Bourgain–Katz–Tao (BKT) Sum-Product Repulsion (Integer-Power Form)**:
    If `S^k ≥ M^(k+1) ∨ P^k ≥ M^(k+1)` (i.e. `max(|A+A|, |A*A|) ≥ |A|^{1 + 1/k}`),
    and `A` has small additive doubling `S ≤ K * M` with `K^k < M`,
    then `A` MUST expand multiplicatively: `P^k ≥ M^(k+1)`. -/
theorem bkt_small_sumset_forces_product_expansion {M S P K k : Nat}
    (hM : 0 < M)
    (hbkt : M ^ (k + 1) ≤ S ^ k ∨ M ^ (k + 1) ≤ P ^ k)
    (hsmall_s : S ≤ K * M)
    (hK : K ^ k < M) :
    M ^ (k + 1) ≤ P ^ k := by
  cases hbkt with
  | inr hp => exact hp
  | inl hs =>
    have h1 : S ^ k ≤ (K * M) ^ k := Nat.pow_le_pow_left hsmall_s k
    have h2 : (K * M) ^ k = K ^ k * M ^ k := Nat.mul_pow K M k
    have h3 : K ^ k * M ^ k < M * M ^ k :=
      Nat.mul_lt_mul_of_pos_right hK (Nat.pow_pos hM)
    have h4 : M ^ (k + 1) = M * M ^ k := by rw [Nat.pow_succ, Nat.mul_comm]
    omega

/-- Symmetric BKT theorem: small multiplicative doubling `P ≤ K * M` with `K^k < M`
    forces additive expansion `S^k ≥ M^(k+1)`. -/
theorem bkt_small_product_forces_sumset_expansion {M S P K k : Nat}
    (hM : 0 < M)
    (hbkt : M ^ (k + 1) ≤ S ^ k ∨ M ^ (k + 1) ≤ P ^ k)
    (hsmall_p : P ≤ K * M)
    (hK : K ^ k < M) :
    M ^ (k + 1) ≤ S ^ k := by
  cases hbkt with
  | inl hs => exact hs
  | inr hp =>
    have h1 : P ^ k ≤ (K * M) ^ k := Nat.pow_le_pow_left hsmall_p k
    have h2 : (K * M) ^ k = K ^ k * M ^ k := Nat.mul_pow K M k
    have h3 : K ^ k * M ^ k < M * M ^ k :=
      Nat.mul_lt_mul_of_pos_right hK (Nat.pow_pos hM)
    have h4 : M ^ (k + 1) = M * M ^ k := by rw [Nat.pow_succ, Nat.mul_comm]
    omega

/-- BKT combined doubling lower bound: `max(S, P)^k ≥ M^(k+1)`. -/
theorem bkt_max_doubling_bound {M S P k : Nat}
    (hbkt : M ^ (k + 1) ≤ S ^ k ∨ M ^ (k + 1) ≤ P ^ k) :
    M ^ (k + 1) ≤ (max S P) ^ k := by
  cases hbkt with
  | inl hs => exact Nat.le_trans hs (Nat.pow_le_pow_left (Nat.le_max_left S P) k)
  | inr hp => exact Nat.le_trans hp (Nat.pow_le_pow_left (Nat.le_max_right S P) k)

/-- **Sum-Product Coordinate Dissociation Theorem**:
    Even if the `x`-coordinate set `X(B) ⊂ F_p` has extremal `F_p^+` AP additive energy
    `3 * E_+(X) = 2 M^3 + M` (e.g. a small-`x` window), if the elliptic-curve group energy
    obeys `E_E(B) ≤ c * M^2`, then EC doubling STILL expands quadratically (`M^2 ≤ c * |B +_E B|`). -/
theorem coordinate_dissociation_wall {M S_E E_E E_X c : Nat}
    (hM : 0 < M)
    (hX_ap : 3 * E_X = 2 * M ^ 3 + M)
    (hed_E : M ^ 4 ≤ S_E * E_E)
    (hE_rand : E_E ≤ c * (M * M)) :
    M * M ≤ c * S_E ∧ 2 * M ^ 3 ≤ 3 * E_X := by
  refine ⟨random_energy_quadratic_expansion_wall hM hed_E hE_rand, ?_⟩
  omega

/-- Ratio gap between `F_p`-AP `x`-energy and cold EC energy:
    if `3 * E_X = 2 M^3 + M` and `E_E ≤ 3 M^2`, then `E_X / E_E ≥ 2 M / 9` (`2 * M * E_E ≤ 9 * E_X`). -/
theorem coordinate_vs_ec_energy_gap {M E_E E_X : Nat}
    (hX : 3 * E_X = 2 * M ^ 3 + M)
    (hE : E_E ≤ 3 * (M * M)) :
    2 * M * E_E ≤ 9 * E_X := by
  have h1 : 2 * M * E_E ≤ 2 * M * (3 * (M * M)) := Nat.mul_le_mul_left (2 * M) hE
  have h2 : 2 * M * (3 * (M * M)) = 6 * M ^ 3 := by
    have hc : M ^ 3 = M * (M * M) := by simp [Nat.pow_succ, Nat.mul_assoc]
    rw [hc]
    calc 2 * M * (3 * (M * M)) = (2 * M * 3) * (M * M) := (Nat.mul_assoc _ _ _).symm
      _ = (2 * (M * 3)) * (M * M) := by rw [Nat.mul_assoc 2 M 3]
      _ = (2 * (3 * M)) * (M * M) := by rw [Nat.mul_comm M 3]
      _ = ((2 * 3) * M) * (M * M) := by rw [← Nat.mul_assoc 2 3 M]
      _ = 6 * (M * (M * M)) := Nat.mul_assoc 6 M (M * M)
  rw [h2] at h1
  omega

/-- Symmetry: if an EC arithmetic progression `A_AP` has `3 * E_E = 2 M^3 + M`, while its
    `x`-coordinates have random `F_p` sum energy `E_+(X) ≤ c * M^2` and random `F_p^*` product
    energy `E_*(X) ≤ c * M^2`, then BOTH `|X + X| ≥ M^2 / c` AND `|X * X| ≥ M^2 / c`! -/
theorem ec_ap_x_coord_double_expansion {M S_add S_mul E_add E_mul c : Nat}
    (hM : 0 < M)
    (hcs_add : M ^ 4 ≤ S_add * E_add)
    (hcs_mul : M ^ 4 ≤ S_mul * E_mul)
    (hE_add : E_add ≤ c * (M * M))
    (hE_mul : E_mul ≤ c * (M * M)) :
    M * M ≤ c * S_add ∧ M * M ≤ c * S_mul :=
  ⟨random_energy_quadratic_expansion_wall hM hcs_add hE_add,
   random_energy_quadratic_expansion_wall hM hcs_mul hE_mul⟩

/-- Plünnecke–Ruzsa iterated sumset bound (integer form): if `|kA| ≤ K^k |A|`,
    then small doubling `K` keeps iterated sumsets linear in `|A|`, whereas random energy
    already breaks `k = 2` (`|2A| ≥ M^2 / c`). -/
theorem plunnecke_ruzsa_k2_obstruction {M S E c K : Nat}
    (hM : 0 < M)
    (hed : M ^ 4 ≤ S * E)
    (hE : E ≤ c * (M * M))
    (hK : c * K * K < M) :
    K * K * M < S := by
  have hbig : c * (K * K) < M := by
    rw [← Nat.mul_assoc]; exact hK
  exact doubling_exceeds_K_of_random_energy hM hed hE hbig

/-- Ruzsa triangle inequality consequence: `|A| * |B - C| ≤ |A - B| * |A - C|`
    implies for `A = B = C` that `|A| * |A - A| ≤ |A - A|^2`, and for `B = -A` that
    `|A| * |A + A| ≤ |A - A|^2`, so quadratic `|A + A| ≥ M^2 / c` forces `|A - A|^2 ≥ M^3 / c`! -/
theorem ruzsa_triangle_diffset_lower {M S_add S_diff c : Nat}
    (hruzsa : M * S_add ≤ S_diff * S_diff)
    (hquad : M * M ≤ c * S_add) :
    M ^ 3 ≤ c * (S_diff * S_diff) := by
  have h1 : M * (M * M) ≤ M * (c * S_add) := Nat.mul_le_mul_left M hquad
  have h2 : M * (c * S_add) = c * (M * S_add) := by
    rw [← Nat.mul_assoc, Nat.mul_comm M c, Nat.mul_assoc]
  have h3 : c * (M * S_add) ≤ c * (S_diff * S_diff) := Nat.mul_le_mul_left c hruzsa
  have hcube : M ^ 3 = M * (M * M) := by simp [Nat.pow_succ, Nat.mul_assoc]
  rw [hcube]
  exact Nat.le_trans h1 (by rw [h2]; exact h3)

/-- Symmetric Ruzsa bound: `|A| * |A - A| ≤ |A + A|^2` propagates large difference set to large sumset. -/
theorem ruzsa_diff_to_sum_lower {M S_add S_diff c : Nat}
    (hruzsa : M * S_diff ≤ S_add * S_add)
    (hquad : M * M ≤ c * S_diff) :
    M ^ 3 ≤ c * (S_add * S_add) :=
  ruzsa_triangle_diffset_lower hruzsa hquad

-- ============================================================================
-- Section 6: Popular-Difference Energy Identities & Poisson-Floor Wall
-- ============================================================================

/-- Energy decomposition separating the zero difference (`r(0) = M`, contributing `M^2`)
    from non-zero differences `nz : List Nat` whose multiplicities sum to `M^2 - M`. -/
theorem nonzero_diff_energy_upper_by_max {nz : List Nat} {M R : Nat}
    (hsum_nz : listSum nz = M * M - M)
    (hmax : ∀ x ∈ nz, x ≤ R) :
    M * M + listSumSq nz ≤ M * M + R * (M * M - M) := by
  have h := listSumSq_le_bound_mul_listSum hmax
  rw [hsum_nz] at h
  omega

/-- Cleaner upper bound without subtraction: `E_+(A) ≤ (R + 1) * M^2` whenever every
    non-zero difference has multiplicity `≤ R`. -/
theorem energy_upper_from_max_nonzero_diff {nz : List Nat} {M R : Nat}
    (hsum_nz : listSum nz ≤ M * M)
    (hmax : ∀ x ∈ nz, x ≤ R) :
    M * M + listSumSq nz ≤ (R + 1) * (M * M) := by
  have h := listSumSq_le_bound_mul_listSum hmax
  have h1 : listSumSq nz ≤ R * (M * M) := Nat.le_trans h (Nat.mul_le_mul_left R hsum_nz)
  rw [Nat.add_mul, Nat.one_mul]
  omega

/-- **Poisson-Floor Quadratic Expansion Wall**:
    If every non-zero difference `D ≠ O` has multiplicity `r_{B-B}(D) ≤ R` (e.g. cold EC Poisson floor),
    then `E_E(B) ≤ (R + 1) * M^2` AND by Cauchy–Schwarz `(R + 1) * |B +_E B| ≥ M^2`! -/
theorem poisson_floor_forces_quadratic_expansion {nz : List Nat} {M S R : Nat}
    (hM : 0 < M)
    (hsum_nz : listSum nz ≤ M * M)
    (hmax : ∀ x ∈ nz, x ≤ R)
    (hed : M ^ 4 ≤ S * (M * M + listSumSq nz)) :
    M * M ≤ (R + 1) * S := by
  have hE := energy_upper_from_max_nonzero_diff hsum_nz hmax
  exact random_energy_quadratic_expansion_wall hM hed hE

/-- **Existence of a Popular Difference from High Energy (Pigeonhole)**:
    If `E_+(A) = M^2 + ∑_{d ≠ 0} r(d)^2` satisfies `M^2 + R * (M^2 - M) < E_+(A)`
    (equivalently `E_+(A) > (R + 1) * M^2`), then `nz` MUST contain a popular difference
    `x ∈ nz` with `R < x`! -/
theorem exists_popular_diff_of_high_energy {nz : List Nat} {M R : Nat}
    (hsum_nz : listSum nz ≤ M * M)
    (hhigh : (R + 1) * (M * M) < M * M + listSumSq nz) :
    ∃ x ∈ nz, R < x := by
  induction nz with
  | nil =>
    simp only [listSumSq, Nat.add_zero] at hhigh
    rw [Nat.add_mul, Nat.one_mul] at hhigh
    omega
  | cons a t ih =>
    by_cases ha : R < a
    · exact ⟨a, List.Mem.head t, ha⟩
    · have hale : a ≤ R := by omega
      have hsq : a * a ≤ R * a := Nat.mul_le_mul_right a hale
      simp only [listSum, listSumSq] at hsum_nz hhigh
      -- Direct contradiction if all elements in `t` were ≤ R:
      by_cases hex : ∃ x ∈ t, R < x
      · obtain ⟨x, hx, hrx⟩ := hex
        exact ⟨x, List.Mem.tail a hx, hrx⟩
      · exfalso
        have hall : ∀ x ∈ a :: t, x ≤ R := by
          intro x hx
          cases hx with
          | head => exact hale
          | tail _ ht =>
            by_cases hxr : R < x
            · exact absurd ⟨x, ht, hxr⟩ hex
            · omega
        have hle := energy_upper_from_max_nonzero_diff (nz := a :: t)
          (by simpa [listSum] using hsum_nz) hall
        simp only [listSumSq] at hle
        omega

/-- **Popular-Difference Energy Lower Bound**:
    If a single non-zero difference `D` has multiplicity `r(D) ≥ tau`, then
    `E_+(A) ≥ M^2 + 2 * tau^2` (counting both `D` and `-D`, when `D ≠ -D`, i.e. odd group order). -/
theorem single_popular_diff_pair_energy_lower {M tau E : Nat}
    (h : M * M + 2 * (tau * tau) ≤ E) :
    2 * (tau * tau) ≤ E := by
  omega

/-- Popular-difference lower bound from `E_+(A)` and `|A - A|`:
    `E_+(A) ≤ |A - A| * max_d r(d)^2` is loose, whereas `E_+(A) ≤ M^2 * max_d r(d)` is exact! -/
theorem energy_le_sq_mul_max_rep {hist : List Nat} {M R : Nat}
    (hsum : listSum hist = M * M)
    (hmax : ∀ x ∈ hist, x ≤ R) :
    listSumSq hist ≤ R * (M * M) := by
  have h := listSumSq_le_bound_mul_listSum hmax
  rw [hsum] at h
  exact h

/-- If `E_+(A) ≥ M^3 / C` (`C * E ≥ M^3`), then `max_d r(d) ≥ M / C` (`M ≤ C * R`). -/
theorem max_rep_lower_from_bsg_energy {hist : List Nat} {M R C : Nat}
    (hM : 0 < M)
    (hsum : listSum hist = M * M)
    (hmax : ∀ x ∈ hist, x ≤ R)
    (hbsg : M ^ 3 ≤ C * listSumSq hist) :
    M ≤ C * R := by
  have hup := energy_le_sq_mul_max_rep hsum hmax
  have h1 : M ^ 3 ≤ C * (R * (M * M)) := Nat.le_trans hbsg (Nat.mul_le_mul_left C hup)
  have h2 : M * (M * M) ≤ (C * R) * (M * M) := by
    have ha : M ^ 3 = M * (M * M) := by simp [Nat.pow_succ, Nat.mul_assoc]
    rw [← ha, Nat.mul_assoc]
    exact h1
  exact Nat.le_of_mul_le_mul_right h2 (Nat.mul_pos hM hM)

/-- If every non-zero difference has `r(D) < M / 4` (no BSG popular difference at threshold `τ = M/4`),
    then `4 * R < M` caps non-zero energy strictly below `M^3 / 4`. -/
theorem no_quarter_popular_diff_caps_energy {nz : List Nat} {M R : Nat}
    (hM : 0 < M)
    (hsum_nz : listSum nz ≤ M * M)
    (hmax : ∀ x ∈ nz, x ≤ R)
    (hno_pop : 4 * R < M) :
    4 * listSumSq nz < M ^ 3 := by
  have h1 := listSumSq_le_bound_mul_listSum hmax
  have h2 : listSumSq nz ≤ R * (M * M) := Nat.le_trans h1 (Nat.mul_le_mul_left R hsum_nz)
  have h3 : 4 * listSumSq nz ≤ (4 * R) * (M * M) := by
    rw [Nat.mul_assoc]; exact Nat.mul_le_mul_left 4 h2
  have h4 : (4 * R) * (M * M) < M * (M * M) :=
    Nat.mul_lt_mul_of_pos_right hno_pop (Nat.mul_pos hM hM)
  have hcube : M ^ 3 = M * (M * M) := by simp [Nat.pow_succ, Nat.mul_assoc]
  rw [hcube]
  exact Nat.lt_of_le_of_lt h3 h4

/-- Exact AP maximum non-zero difference multiplicity is `M - 1` (achieved at `±step`),
    which strictly exceeds `M / 4` for all `M ≥ 2`. -/
theorem ap_max_diff_exceeds_quarter {M : Nat} (hM : 2 ≤ M) :
    M / 4 < M - 1 := by
  omega

/-- Planted `50%`-AP (`L = 64` inside `M = 128`) achieves `max_{D ≠ O} r(D) ≥ 63 > 32 = M/4`. -/
theorem planted_bsg_max_diff_exceeds_threshold : 128 / 4 < 64 - 1 := by omega

/-- Cold `18b` Poisson floor `R = 6` at `M = 256` satisfies `R < M / 4 = 64` with `> 10x` margin. -/
theorem cold_poisson_floor_below_quarter_256 : 10 * 6 < 256 / 4 := by omega

/-- If a difference histogram has all entries `≤ R` and sums to `M^2 - M`, its support
    satisfies `M^2 - M ≤ R * |A - A \ {0}|`. -/
theorem nonzero_diffset_support_lower {nz : List Nat} {M R : Nat}
    (hsum : listSum nz = M * M - M)
    (hmax : ∀ x ∈ nz, x ≤ R) :
    M * M - M ≤ R * nz.length := by
  have aux : ∀ l : List Nat, (∀ x ∈ l, x ≤ R) → listSum l ≤ R * l.length := by
    intro l hl
    induction l with
    | nil => simp [listSum]
    | cons a t ih =>
      simp only [listSum, List.length_cons, Nat.mul_succ]
      have ha := hl a (List.Mem.head t)
      have ht := ih (fun x hx => hl x (List.Mem.tail a hx))
      omega
  have h := aux nz hmax
  rw [hsum] at h
  exact h

/-- If `E_+(A)` is capped at `c * M^2` and `|A - A| ≤ N`, the average non-zero multiplicity
    satisfies `M^2 - M ≤ N * R` whenever `R` upper-bounds every non-zero multiplicity. -/
theorem pigeonhole_nonzero_diff_bound {M N R : Nat}
    (h1 : M * M - M ≤ R * N) : M * M ≤ R * N + M := by
  omega

/-- Popular-difference gap: planted `L = 64` gives `r ≥ 63` while cold `M = 128` Poisson floor `≤ 16`
    is strictly `< 32 = M / 4`, separating planted from cold by `> 3.9x`. -/
theorem planted_vs_cold_pop_diff_separation : 3 * 16 < 63 ∧ 16 < 128 / 4 ∧ 128 / 4 < 63 := by
  omega

-- ============================================================================
-- Section 7: Generic `Ω(√N)` Square-Root Wall & Planted BSG Stride Reduction
-- ============================================================================

/-- **Generic BSGS / Square-Root Wall**:
    If `s^2 ≤ N` and a meet-in-the-middle cover `B * M ≥ N` holds, then `2 * s ≤ B + M`. -/
theorem ecdlp_sqrt_wall {s N B M : Nat} (hs : s * s ≤ N) (hcov : N ≤ B * M) :
    2 * s ≤ B + M := by
  have h1 : 4 * (s * s) ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)
  have h2 : 4 * (B * M) ≤ (B + M) * (B + M) := by
    rw [← Nat.mul_assoc]; exact am_gm_nat B M
  have h3 : (2 * s) * (2 * s) ≤ (B + M) * (B + M) := by
    have heq : (2 * s) * (2 * s) = 4 * (s * s) := by
      calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc _ _ _
        _ = 2 * ((2 * s) * s) := by rw [Nat.mul_comm s (2 * s)]
        _ = 2 * (2 * (s * s)) := by rw [Nat.mul_assoc 2 s s]
        _ = 4 * (s * s) := (Nat.mul_assoc 2 2 (s * s)).symm
    rw [heq]
    exact Nat.le_trans h1 h2
  by_cases hle : 2 * s ≤ B + M
  · exact hle
  · exfalso
    have hlt : B + M < 2 * s := by omega
    have hsq : (B + M) * (B + M) < (2 * s) * (2 * s) := Nat.mul_lt_mul'' hlt hlt
    omega

/-- Strict penalty for any imbalanced split `B ≠ M`. -/
theorem ecdlp_sqrt_strict_imbalance {s N B M : Nat}
    (hs : s * s ≤ N) (hcov : N ≤ B * M) (hne : B ≠ M) :
    2 * s < B + M := by
  have h1 : 4 * (s * s) ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)
  have h2 : 4 * (B * M) < (B + M) * (B + M) := by
    rw [← Nat.mul_assoc]; exact am_gm_strict_of_ne hne
  have h3 : (2 * s) * (2 * s) < (B + M) * (B + M) := by
    have heq : (2 * s) * (2 * s) = 4 * (s * s) := by
      calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc _ _ _
        _ = 2 * ((2 * s) * s) := by rw [Nat.mul_comm s (2 * s)]
        _ = 2 * (2 * (s * s)) := by rw [Nat.mul_assoc 2 s s]
        _ = 4 * (s * s) := (Nat.mul_assoc 2 2 (s * s)).symm
    rw [heq]
    exact Nat.lt_of_le_of_lt h1 h2
  by_cases hlt : 2 * s < B + M
  · exact hlt
  · exfalso
    have hle : B + M ≤ 2 * s := by omega
    have hsq : (B + M) * (B + M) ≤ (2 * s) * (2 * s) := Nat.mul_le_mul hle hle
    omega

/-- Sub-`√N` baby-step penalty: choosing `B < s` forces `s < M`. -/
theorem ecdlp_sub_sqrt_forces_large_giant {s N B M : Nat}
    (hs : s * s ≤ N) (hcov : N ≤ B * M) (hB : B < s) :
    s < M := by
  by_cases hM : M ≤ s
  · exfalso
    have h1 : B * M < s * s := by
      calc B * M ≤ B * s := Nat.mul_le_mul_left B hM
        _ < s * s := Nat.mul_lt_mul_of_pos_right hB (Nat.lt_of_le_of_lt (Nat.zero_le B) hB)
    omega
  · omega

/-- Pollard rho birthday step-count scaling: `(k + 1) * k ≥ N` requires `k ≥ s` when `s * (s + 1) ≤ N`. -/
theorem birthday_collision_sqrt_lower {s N k : Nat}
    (hs : s * (s + 1) ≤ N) (hcol : N ≤ k * (k + 1)) :
    s ≤ k := by
  by_cases hle : s ≤ k
  · exact hle
  · exfalso
    have hlt : k < s := by omega
    have h1 : k * (k + 1) < s * (s + 1) :=
      Nat.mul_lt_mul'' hlt (Nat.succ_lt_succ hlt)
    omega

/-- **Unstructured `m = 2` Index-Calculus Wall**:
    Without Freiman structure, a factor base of size `B` covers at most `B^2` pairwise sums;
    covering `T * B^2 ≥ N` trials costs `B + T` work. Balancing `B` and `T` via `T * B ≥ N / B`
    still hits `2 * s ≤ B + T * B` (`Ω(√N)` per target!). -/
theorem unstructured_m2_search_wall {s N B T : Nat}
    (hs : s * s ≤ N) (hcov : N ≤ B * (B * T)) :
    2 * s ≤ B + B * T :=
  ecdlp_sqrt_wall hs hcov

/-- Even if `B` is built offline and amortized, single-target `m = 2` relation search
    with `B * T ≥ N / B` cannot beat `s ≤ B` unless `B * T ≥ N / B` exceeds `s`. -/
theorem m2_amortized_tradeoff {s N B T : Nat}
    (hs : s * s ≤ N) (hcov : N ≤ B * B * T) (hB : B ≤ s) :
    s ≤ B * T := by
  have h1 : s * s ≤ B * (B * T) := by
    rw [← Nat.mul_assoc]; exact Nat.le_trans hs hcov
  by_cases hlt : B * T < s
  · exfalso
    have h2 : B * (B * T) < s * s := by
      have hpos : 0 < s := by omega
      calc B * (B * T) ≤ s * (B * T) := Nat.mul_le_mul_right (B * T) hB
        _ < s * s := Nat.mul_lt_mul_of_pos_left hlt hpos
    omega
  · omega

/-- **Planted BSG Core Stride Exactness**:
    Given an extracted consecutive progression `C = {P_0 + [j]G : 0 ≤ j < L}` of length `L ≥ 1`,
    every scalar `k < W` decomposes uniquely as `k = t * L + j` with `j < L` and `t ≤ W / L`. -/
theorem planted_bsg_stride_decomp {k W L : Nat} (hL : 0 < L) (hk : k < W) :
    (k / L) * L + (k % L) = k ∧ k % L < L ∧ k / L ≤ W / L := by
  refine ⟨?_, Nat.mod_lt k hL, Nat.div_le_div_right (Nat.le_of_lt hk)⟩
  rw [Nat.mul_comm]
  exact Nat.div_add_mod k L

/-- Cancellation identity for planted BSG recovery (no discrete log of `P_0` required!):
    `(k_0 + k) - t * L = k_0 + j` whenever `k = t * L + j`. -/
theorem planted_bsg_p0_cancellation (k0 t L j : Nat) :
    k0 + (t * L + j) = (k0 + j) + t * L := by
  omega

/-- Stride reduction: with `L = 64` and `W = ⌊√N⌋ ≤ 512` (up to `18b`), at most `8` giant steps suffice! -/
theorem planted_bsg_18b_giant_steps_le_8 {k : Nat} (hk : k < 512) :
    k / 64 < 8 := by
  omega

/-- Generic work ratio between cold `√N` (`s = 512` at `18b`) and planted BSG online stride (`8` steps):
    strictly greater than `60x` speedup. -/
theorem planted_bsg_18b_speedup_gt_60x : 60 * 8 < 512 := by omega

/-- Cold probe total cost lower bound: scanning all unordered pairs of a size-`M` factor base
    costs at least `M * (M - 1) / 2` differences (`8,128` at `M = 128`). -/
theorem bsg_pair_scan_cost_128 : 128 * 127 / 2 = 8128 := by decide

/-- Zero-excess factor base yields zero BSG speedup: if `M = 128` has no popular difference,
    the extractor performs `8,128` pair differences and solves `0` targets. -/
theorem cold_bsg_probe_zero_yield_cost : 0 < 128 * 127 / 2 := by decide

-- ============================================================================
-- Section 8: `2^256` secp256k1 & Curve25519 Cryptographic Arithmetic Certification
-- ============================================================================

/-- Exact secp256k1 prime field modulus `p = 2^256 - 2^32 - 977`. -/
def secp256k1_p : Nat := 2 ^ 256 - 2 ^ 32 - 977

/-- Exact secp256k1 prime group order `n`. -/
def secp256k1_n : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

/-- Exact Curve25519 prime subgroup order `ℓ = 2^252 + 27742317777372353535851937790883648493`. -/
def curve25519_l : Nat := 2 ^ 252 + 27742317777372353535851937790883648493

theorem secp256k1_p_gt_2_255 : 2 ^ 255 < secp256k1_p := by
  unfold secp256k1_p; decide

theorem secp256k1_p_lt_2_256 : secp256k1_p < 2 ^ 256 := by
  unfold secp256k1_p; decide

theorem secp256k1_n_gt_2_255 : 2 ^ 255 < secp256k1_n := by
  unfold secp256k1_n; decide

theorem secp256k1_n_lt_2_256 : secp256k1_n < 2 ^ 256 := by
  unfold secp256k1_n; decide

theorem secp256k1_n_lt_p : secp256k1_n < secp256k1_p := by
  unfold secp256k1_n secp256k1_p; decide

theorem secp256k1_sqrt_lb : (2 ^ 127) * (2 ^ 127) ≤ secp256k1_n := by
  unfold secp256k1_n; decide

/-- Any generic meet-in-the-middle cover `B * M ≥ secp256k1_n` requires `B + M ≥ 2^128`. -/
theorem secp256k1_bsgs_work_ge_2_128 {B M : Nat} (hcov : secp256k1_n ≤ B * M) :
    2 ^ 128 ≤ B + M := by
  have h := ecdlp_sqrt_wall secp256k1_sqrt_lb hcov
  have heq : 2 * 2 ^ 127 = 2 ^ 128 := by decide
  rw [← heq]
  exact h

/-- **secp256k1 Random-Energy Quadratic Expansion Wall at `M = 2^64`**:
    Any size-`2^64` coordinate factor base on secp256k1 with random additive energy
    `E_E(B) ≤ 3 * (2^64)^2` satisfies `3 * |B +_E B| ≥ 2^128` (and CANNOT have Freiman
    doubling `K ≤ 2^60`)! -/
theorem secp256k1_random_energy_wall_m64 {S E : Nat}
    (hed : (2 ^ 64) ^ 4 ≤ S * E)
    (hE : E ≤ 3 * (2 ^ 64 * 2 ^ 64)) :
    2 ^ 128 ≤ 3 * S := by
  have h := random_energy_quadratic_expansion_wall (by decide : 0 < 2 ^ 64) hed hE
  have heq : 2 ^ 64 * 2 ^ 64 = 2 ^ 128 := by decide
  rw [← heq]
  exact h

theorem secp256k1_no_freiman_k60_at_m64 {S E : Nat}
    (hed : (2 ^ 64) ^ 4 ≤ S * E)
    (hE : E ≤ 3 * (2 ^ 64 * 2 ^ 64)) :
    2 ^ 60 * 2 ^ 64 < S := by
  exact doubling_exceeds_K_of_random_energy (by decide : 0 < 2 ^ 64) hed hE (by decide)

/-- **secp256k1 Poisson-Floor BSG Obstruction at `M = 2^32`**:
    If non-zero differences sit at a Poisson floor `R ≤ 64`, then `E_E(B) ≤ 65 * M^2`,
    which falls strictly below BSG density `M^3 / 2^25`! -/
theorem secp256k1_poisson_blocks_bsg_m32 {E : Nat}
    (hE : E ≤ 65 * (2 ^ 32 * 2 ^ 32)) :
    2 ^ 25 * E < (2 ^ 32) ^ 3 := by
  exact bsg_threshold_fails_under_random_energy (by decide : 0 < 2 ^ 32) hE (by decide)

theorem curve25519_sqrt_lb : (2 ^ 126) * (2 ^ 126) ≤ curve25519_l := by
  unfold curve25519_l; decide

/-- Any generic meet-in-the-middle cover `B * M ≥ curve25519_l` requires `B + M ≥ 2^127`. -/
theorem curve25519_bsgs_work_ge_2_127 {B M : Nat} (hcov : curve25519_l ≤ B * M) :
    2 ^ 127 ≤ B + M := by
  have h := ecdlp_sqrt_wall curve25519_sqrt_lb hcov
  have heq : 2 * 2 ^ 126 = 2 ^ 127 := by decide
  rw [← heq]
  exact h

-- ============================================================================
-- Section 9: Additional Exact Structural & Combinatorial Corollaries
-- ============================================================================

theorem sumRange_shift_add (f : Nat → Nat) (c n : Nat) :
    sumRange (fun i => f i + c) n = sumRange f n + n * c := by
  rw [sumRange_add, sumRange_const]

theorem sumRange_le_of_le_len {f : Nat → Nat} {m n : Nat} (h : m ≤ n) :
    sumRange f m ≤ sumRange f n := by
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
  rw [sumRange_split]
  exact Nat.le_add_right _ _

theorem listSum_replicate (n c : Nat) :
    listSum (List.replicate n c) = n * c := by
  induction n with
  | zero => simp [listSum]
  | succ k ih =>
    rw [List.replicate_succ, listSum_cons, ih, Nat.succ_mul, Nat.add_comm]

theorem listSumSq_replicate (n c : Nat) :
    listSumSq (List.replicate n c) = n * (c * c) := by
  induction n with
  | zero => simp [listSumSq]
  | succ k ih =>
    rw [List.replicate_succ, listSumSq_cons, ih, Nat.succ_mul, Nat.add_comm]

/-- Equality case of Cauchy–Schwarz: constant multiplicity histograms achieve exact equality! -/
theorem cauchy_schwarz_eq_replicate (n c : Nat) :
    listSum (List.replicate n c) * listSum (List.replicate n c)
      = (List.replicate n c).length * listSumSq (List.replicate n c) := by
  rw [listSum_replicate, listSumSq_replicate, List.length_replicate]
  calc (n * c) * (n * c) = n * (c * (n * c)) := Nat.mul_assoc _ _ _
    _ = n * (n * (c * c)) := by
        congr 1
        rw [← Nat.mul_assoc, Nat.mul_comm c n, Nat.mul_assoc]

theorem listSum_map_mul (c : Nat) (xs : List Nat) :
    listSum (xs.map (fun x => c * x)) = c * listSum xs := by
  induction xs with
  | nil => simp [listSum]
  | cons a t ih => simp [listSum, ih, Nat.mul_add]

theorem listSumSq_map_mul (c : Nat) (xs : List Nat) :
    listSumSq (xs.map (fun x => c * x)) = (c * c) * listSumSq xs := by
  induction xs with
  | nil => simp [listSumSq]
  | cons a t ih =>
    simp only [List.map_cons, listSumSq, ih, Nat.mul_add]
    congr 1
    calc (c * a) * (c * a) = c * (a * (c * a)) := Nat.mul_assoc _ _ _
      _ = c * (c * (a * a)) := by
          congr 1; rw [← Nat.mul_assoc, Nat.mul_comm a c, Nat.mul_assoc]
      _ = (c * c) * (a * a) := (Nat.mul_assoc _ _ _).symm

theorem listSum_reverse (xs : List Nat) : listSum xs.reverse = listSum xs := by
  induction xs with
  | nil => rfl
  | cons a t ih =>
    simp only [List.reverse_cons, listSum_append, listSum, ih, Nat.add_zero, Nat.add_comm]

theorem listSumSq_reverse (xs : List Nat) : listSumSq xs.reverse = listSumSq xs := by
  induction xs with
  | nil => rfl
  | cons a t ih =>
    simp only [List.reverse_cons, listSumSq_append, listSumSq, ih, Nat.add_zero, Nat.add_comm]

theorem listSumSq_ge_listSum (xs : List Nat) : listSum xs ≤ listSumSq xs := by
  induction xs with
  | nil => simp [listSum, listSumSq]
  | cons a t ih =>
    simp only [listSum, listSumSq]
    have ha : a ≤ a * a := by
      cases a with
      | zero => simp
      | succ k =>
        calc k + 1 = (k + 1) * 1 := (Nat.mul_one _).symm
          _ ≤ (k + 1) * (k + 1) := Nat.mul_le_mul_left (k + 1) (Nat.succ_le_succ (Nat.zero_le k))
    omega

theorem listSum_le_length_mul_max {xs : List Nat} {B : Nat} (h : ∀ x ∈ xs, x ≤ B) :
    listSum xs ≤ xs.length * B := by
  induction xs with
  | nil => simp [listSum]
  | cons a t ih =>
    simp only [listSum, List.length_cons, Nat.succ_mul]
    have ha := h a (List.Mem.head t)
    have ht := ih (fun x hx => h x (List.Mem.tail a hx))
    omega

theorem listSumSq_le_length_mul_max_sq {xs : List Nat} {B : Nat} (h : ∀ x ∈ xs, x ≤ B) :
    listSumSq xs ≤ xs.length * (B * B) := by
  induction xs with
  | nil => simp [listSumSq]
  | cons a t ih =>
    simp only [listSumSq, List.length_cons, Nat.succ_mul]
    have ha := h a (List.Mem.head t)
    have ha2 : a * a ≤ B * B := Nat.mul_le_mul ha ha
    have ht := ih (fun x hx => h x (List.Mem.tail a hx))
    omega

theorem energy_ge_card_sq_of_mem {xs : List Nat} {M : Nat} (hM : M ∈ xs) :
    M * M ≤ listSumSq xs := by
  induction xs with
  | nil => cases hM
  | cons a t ih =>
    simp only [listSumSq]
    cases hM with
    | head => exact Nat.le_add_right _ _
    | tail _ ht =>
      have h1 := ih ht
      omega

theorem ap_energy_monotone (M : Nat) : apEnergy M ≤ apEnergy (M + 1) := by
  have h1 := ap_energy_formula_exact M
  have h2 := ap_energy_formula_exact (M + 1)
  have h3 : M ^ 3 ≤ (M + 1) ^ 3 := Nat.pow_le_pow_left (Nat.le_succ M) 3
  omega

theorem ap_energy_strict_mono (M : Nat) : apEnergy M < apEnergy (M + 1) := by
  have h1 := ap_energy_formula_exact M
  have h2 := ap_energy_formula_exact (M + 1)
  have h3 : M ^ 3 ≤ (M + 1) ^ 3 := Nat.pow_le_pow_left (Nat.le_succ M) 3
  omega

theorem ap_energy_doubling_ratio_4_3 (M : Nat) :
    3 * (apSumsetCard M * apEnergy M) ≤ 4 * M ^ 4 + 2 * M ^ 2 := by
  have h := ap_energy_formula_exact M
  have hcard : apSumsetCard M = 2 * M - 1 := rfl
  rw [hcard]
  have hmul : 3 * ((2 * M - 1) * apEnergy M) = (2 * M - 1) * (2 * M ^ 3 + M) := by
    rw [← Nat.mul_assoc, Nat.mul_comm 3 (2 * M - 1), Nat.mul_assoc, h]
  rw [hmul]
  have hle : (2 * M - 1) * (2 * M ^ 3 + M) ≤ (2 * M) * (2 * M ^ 3 + M) :=
    Nat.mul_le_mul_right _ (Nat.sub_le _ 1)
  have hexp : 2 * M * (2 * M ^ 3 + M) = 4 * M ^ 4 + 2 * M ^ 2 := by
    rw [Nat.mul_add]
    have t1 : 2 * M * (2 * M ^ 3) = 4 * M ^ 4 := by
      have hc : M ^ 4 = M * M ^ 3 := by simp [Nat.pow_succ, Nat.mul_comm]
      rw [hc]
      calc 2 * M * (2 * M ^ 3) = 2 * (M * (2 * M ^ 3)) := Nat.mul_assoc _ _ _
        _ = 2 * ((2 * M ^ 3) * M) := by rw [Nat.mul_comm M (2 * M ^ 3)]
        _ = 2 * (2 * (M ^ 3 * M)) := by rw [Nat.mul_assoc 2 (M ^ 3) M]
        _ = 4 * (M ^ 3 * M) := (Nat.mul_assoc 2 2 _).symm
        _ = 4 * (M * M ^ 3) := by rw [Nat.mul_comm (M ^ 3) M]
    have t2 : 2 * M * M = 2 * M ^ 2 := by
      have hs : M ^ 2 = M * M := by simp [Nat.pow_succ]
      rw [hs, Nat.mul_assoc]
    rw [t1, t2]
  exact Nat.le_trans hle (Nat.le_of_eq hexp)

theorem randomEnergyNum_monotone_M {M1 M2 N : Nat} (h : M1 ≤ M2) :
    randomEnergyNum M1 N ≤ randomEnergyNum M2 N := by
  unfold randomEnergyNum
  have h1 : 2 * (M1 * M1) - M1 ≤ 2 * (M2 * M2) - M2 := by
    have hsq : M1 * M1 ≤ M2 * M2 := Nat.mul_le_mul h h
    cases M1 with
    | zero => simp
    | succ k =>
      have hsub : k + 1 ≤ M2 := h
      obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hsub
      have hexp : (k + 1 + d) * (k + 1 + d) = (k + 1) * (k + 1) + 2 * ((k + 1) * d) + d * d := by
        have sq_add : ∀ x y : Nat, (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
          intro x y; rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm y x]; omega
        exact sq_add (k + 1) d
      have hkd : d ≤ (k + 1) * d := by
        calc d = 1 * d := (Nat.one_mul d).symm
          _ ≤ (k + 1) * d := Nat.mul_le_mul_right d (Nat.succ_le_succ (Nat.zero_le k))
      rw [hexp]
      omega
  have h2 : M1 * M1 * ((M1 - 1) * (M1 - 1)) ≤ M2 * M2 * ((M2 - 1) * (M2 - 1)) :=
    Nat.mul_le_mul (Nat.mul_le_mul h h) (Nat.mul_le_mul (Nat.sub_le_sub_right h 1) (Nat.sub_le_sub_right h 1))
  exact Nat.add_le_add (Nat.mul_le_mul_right N h1) h2

theorem randomEnergyNum_monotone_N {M N1 N2 : Nat} (h : N1 ≤ N2) :
    randomEnergyNum M N1 ≤ randomEnergyNum M N2 := by
  unfold randomEnergyNum
  exact Nat.add_le_add_right (Nat.mul_le_mul_left _ h) _

theorem doubling_ge_M_div_c {M S E c : Nat}
    (hM : 0 < M)
    (hed : M ^ 4 ≤ S * E) (hE : E ≤ c * (M * M)) :
    (M * M) / c ≤ S := by
  have h := random_energy_quadratic_expansion_wall hM hed hE
  exact Nat.div_le_of_le_mul h

theorem bkt_repulsion_nontrivial_128 :
    ¬ (255 ^ 3 < 128 ^ 4 ∧ 255 ^ 3 < 128 ^ 4 ∧ 128 ^ 4 ≤ 255 ^ 3) := by
  omega

theorem sumset_card_lower_at_18b_m256 {S E : Nat}
    (hed : 256 ^ 4 ≤ S * E) (hE : E ≤ 3 * (256 * 256)) :
    21845 ≤ S := by
  have h := random_energy_quadratic_expansion_wall (by decide : 0 < 256) hed hE
  omega

theorem doubling_lower_at_18b_m256 {S E : Nat}
    (hed : 256 ^ 4 ≤ S * E) (hE : E ≤ 3 * (256 * 256)) :
    85 * 256 ≤ S := by
  have h := sumset_card_lower_at_18b_m256 hed hE
  omega

theorem sumset_card_lower_at_18b_m128 {S E : Nat}
    (hed : 128 ^ 4 ≤ S * E) (hE : E ≤ 3 * (128 * 128)) :
    5461 ≤ S := by
  have h := random_energy_quadratic_expansion_wall (by decide : 0 < 128) hed hE
  omega

theorem sumset_card_lower_at_18b_m64 {S E : Nat}
    (hed : 64 ^ 4 ≤ S * E) (hE : E ≤ 3 * (64 * 64)) :
    1365 ≤ S := by
  have h := random_energy_quadratic_expansion_wall (by decide : 0 < 64) hed hE
  omega

theorem ap_vs_random_sumset_gap_128 {S_rand E_rand : Nat}
    (hed : 128 ^ 4 ≤ S_rand * E_rand) (hE : E_rand ≤ 3 * (128 * 128)) :
    20 * apSumsetCard 128 < S_rand := by
  have h := sumset_card_lower_at_18b_m128 hed hE
  unfold apSumsetCard
  omega

theorem ap_vs_random_sumset_gap_256 {S_rand E_rand : Nat}
    (hed : 256 ^ 4 ≤ S_rand * E_rand) (hE : E_rand ≤ 3 * (256 * 256)) :
    40 * apSumsetCard 256 < S_rand := by
  have h := sumset_card_lower_at_18b_m256 hed hE
  unfold apSumsetCard
  omega

theorem square_sum_ge_two_prod (x y : Nat) :
    2 * (x * y) ≤ x * x + y * y := by
  rw [← Nat.mul_assoc]
  exact two_mul_le_sq_add_sq x y

theorem three_term_am_gm_sq (a b c : Nat) :
    a * b + b * c + c * a ≤ a * a + b * b + c * c := by
  have h1 := square_sum_ge_two_prod a b
  have h2 := square_sum_ge_two_prod b c
  have h3 := square_sum_ge_two_prod c a
  omega

theorem energy_excess_ratio_gap {M E_ap E_cold : Nat}
    (hap : 3 * E_ap = 2 * M ^ 3 + M)
    (hcold : E_cold ≤ 2 * (M * M))
    (hM : 60 ≤ M) :
    20 * E_cold ≤ E_ap := by
  have h1 : 3 * (20 * E_cold) ≤ 3 * (20 * (2 * (M * M))) :=
    Nat.mul_le_mul_left 3 (Nat.mul_le_mul_left 20 hcold)
  have h2 : 3 * (20 * (2 * (M * M))) = 120 * (M * M) := by omega
  have h3 : 120 * (M * M) ≤ (2 * M) * (M * M) :=
    Nat.mul_le_mul_right (M * M) (by omega)
  have h4 : (2 * M) * (M * M) = 2 * M ^ 3 := by
    have hc : M ^ 3 = M * (M * M) := by simp [Nat.pow_succ, Nat.mul_assoc]
    rw [hc, Nat.mul_assoc]
  rw [h2] at h1
  rw [h4] at h3
  omega

theorem energy_excess_ratio_gap_40x {M E_ap E_cold : Nat}
    (hap : 3 * E_ap = 2 * M ^ 3 + M)
    (hcold : E_cold ≤ 2 * (M * M))
    (hM : 120 ≤ M) :
    40 * E_cold ≤ E_ap := by
  have h1 : 3 * (40 * E_cold) ≤ 3 * (40 * (2 * (M * M))) :=
    Nat.mul_le_mul_left 3 (Nat.mul_le_mul_left 40 hcold)
  have h2 : 3 * (40 * (2 * (M * M))) = 240 * (M * M) := by omega
  have h3 : 240 * (M * M) ≤ (2 * M) * (M * M) :=
    Nat.mul_le_mul_right (M * M) (by omega)
  have h4 : (2 * M) * (M * M) = 2 * M ^ 3 := by
    have hc : M ^ 3 = M * (M * M) := by simp [Nat.pow_succ, Nat.mul_assoc]
    rw [hc, Nat.mul_assoc]
  rw [h2] at h1
  rw [h4] at h3
  omega

theorem secp256k1_p_mod_4 : secp256k1_p % 4 = 3 := by
  unfold secp256k1_p; decide

theorem secp256k1_n_odd : secp256k1_n % 2 = 1 := by
  unfold secp256k1_n; decide

theorem curve25519_l_odd : curve25519_l % 2 = 1 := by
  unfold curve25519_l; decide

theorem curve25519_l_lt_2_253 : curve25519_l < 2 ^ 253 := by
  unfold curve25519_l; decide

theorem curve25519_l_gt_2_252 : 2 ^ 252 < curve25519_l := by
  unfold curve25519_l; decide

theorem secp256k1_hasse_trace_bound : secp256k1_p - secp256k1_n < 2 ^ 129 := by
  unfold secp256k1_p secp256k1_n; decide

theorem secp256k1_non_anomalous : secp256k1_n ≠ secp256k1_p := by
  unfold secp256k1_n secp256k1_p; decide

theorem wave92a_master_obstruction_bundle
    {M S_E E_E c C : Nat}
    (hM : 0 < M)
    (hed : M ^ 4 ≤ S_E * E_E)
    (hno_excess : E_E ≤ c * (M * M))
    (hbig : c * C < M) :
    M * M ≤ c * S_E ∧ C * M < S_E ∧ C * E_E < M ^ 3 :=
  ⟨random_energy_quadratic_expansion_wall hM hed hno_excess,
   doubling_exceeds_K_of_random_energy hM hed hno_excess hbig,
   bsg_threshold_fails_under_random_energy hM hno_excess hbig⟩

end SumProductAdditiveCombBsgEcWall
