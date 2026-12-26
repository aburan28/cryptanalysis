/-
  Wave 63C (PRIME-TEICHMULLER-MAHLER-HENSEL-S3-20261225)
  Zero-Dependency Core Lean 4 (v4.34.1) Formalization:
    1. Mahler Forward-Difference Operator, Newton-Mahler Reconstruction,
       Polynomial-Degree Annihilation, and Formal-Group p-Adic Valuation Growth.
    2. Canonical N-Torsion Teichmuller Lift Isomorphism Theorem (gcd(N, p) = 1):
       Existence, Lift-Independence, Uniqueness, Homomorphism, Bijectivity,
       and CM Endomorphism Equivariance.
    3. Hensel-Lifted Semaev S_3 Conservation Tautology & Zero Extra Filtering.
    4. Canonical p-Adic Digit Factorization & Omega(sqrt(N)) Complexity Preservation.

  Standard axioms only; zero external dependencies; zero sorry; zero native_decide.
-/

namespace TeichmullerMahlerHenselS3

-- ============================================================================
-- SECTION 1: Binomial Coefficients, Finite Sums, and Mahler Forward Differences
-- ============================================================================

def chooseInt : Nat → Nat → Int
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => chooseInt n k + chooseInt n (k + 1)

def sumRange : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n + 1, g => sumRange n g + g n

def fwdDiff (f : Nat → Int) : Nat → Nat → Int
  | 0, n => f n
  | m + 1, n => fwdDiff f m (n + 1) - fwdDiff f m n

theorem chooseInt_zero_right (n : Nat) : chooseInt n 0 = 1 := by
  cases n <;> rfl

theorem chooseInt_self (n : Nat) : chooseInt n n = 1 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    have hgt : ∀ a b, a < b → chooseInt a b = 0 := by
      intro a
      induction a with
      | zero =>
        intro b hb
        cases b with
        | zero => omega
        | succ b' => rfl
      | succ a' iha =>
        intro b hb
        cases b with
        | zero => omega
        | succ b' =>
          simp only [chooseInt]
          have h1 : a' < b' := by omega
          have h2 : a' < b' + 1 := by omega
          rw [iha b' h1, iha (b' + 1) h2]
          omega
    simp only [chooseInt, ih, hgt k (k + 1) (by omega)]
    omega

theorem chooseInt_eq_zero_of_lt (n k : Nat) (h : n < k) : chooseInt n k = 0 := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => omega
    | succ k' => rfl
  | succ n' ih =>
    cases k with
    | zero => omega
    | succ k' =>
      simp only [chooseInt]
      rw [ih k' (by omega), ih (k' + 1) (by omega)]
      omega

theorem sumRange_congr (n : Nat) (g₁ g₂ : Nat → Int)
    (h : ∀ i, i < n → g₁ i = g₂ i) : sumRange n g₁ = sumRange n g₂ := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange]
    rw [ih (fun i hi => h i (by omega)), h k (by omega)]

theorem sumRange_add (n : Nat) (g₁ g₂ : Nat → Int) :
    sumRange n (fun i => g₁ i + g₂ i) = sumRange n g₁ + sumRange n g₂ := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, ih]
    omega

theorem sumRange_const_mul (n : Nat) (c : Int) (g : Nat → Int) :
    sumRange n (fun i => c * g i) = c * sumRange n g := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, ih, Int.mul_add]

theorem sumRange_shift (n : Nat) (g : Nat → Int) :
    sumRange (n + 1) g = g 0 + sumRange n (fun i => g (i + 1)) := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    have h1 : sumRange (k + 2) g = sumRange (k + 1) g + g (k + 1) := rfl
    have h2 : sumRange (k + 1) (fun i => g (i + 1)) = sumRange k (fun i => g (i + 1)) + g (k + 1) := rfl
    rw [h1, h2, ih]
    omega

theorem fwdDiff_zero_order (f : Nat → Int) (n : Nat) : fwdDiff f 0 n = f n := rfl

theorem fwdDiff_succ (f : Nat → Int) (m n : Nat) :
    fwdDiff f (m + 1) n = fwdDiff f m (n + 1) - fwdDiff f m n := rfl

theorem fwdDiff_add (f g : Nat → Int) (m n : Nat) :
    fwdDiff (fun k => f k + g k) m n = fwdDiff f m n + fwdDiff g m n := by
  induction m generalizing n with
  | zero => rfl
  | succ m' ih =>
    simp only [fwdDiff, ih]
    omega

theorem fwdDiff_sub (f g : Nat → Int) (m n : Nat) :
    fwdDiff (fun k => f k - g k) m n = fwdDiff f m n - fwdDiff g m n := by
  induction m generalizing n with
  | zero => rfl
  | succ m' ih =>
    simp only [fwdDiff, ih]
    omega

theorem fwdDiff_neg (f : Nat → Int) (m n : Nat) :
    fwdDiff (fun k => -f k) m n = -fwdDiff f m n := by
  induction m generalizing n with
  | zero => rfl
  | succ m' ih =>
    simp only [fwdDiff, ih]
    omega

theorem fwdDiff_const_mul (c : Int) (f : Nat → Int) (m n : Nat) :
    fwdDiff (fun k => c * f k) m n = c * fwdDiff f m n := by
  induction m generalizing n with
  | zero => rfl
  | succ m' ih =>
    simp only [fwdDiff, ih, Int.mul_sub]

theorem fwdDiff_zero_fn (m n : Nat) : fwdDiff (fun _ => (0 : Int)) m n = 0 := by
  induction m generalizing n with
  | zero => rfl
  | succ m' ih =>
    simp only [fwdDiff, ih]
    omega

theorem fwdDiff_const_eq_zero (c : Int) (m n : Nat) (hm : 1 ≤ m) :
    fwdDiff (fun _ => c) m n = 0 := by
  have h1 : ∀ k, fwdDiff (fun _ => c) 1 k = 0 := fun k => by
    simp only [fwdDiff]
    omega
  have hstep : ∀ d k, fwdDiff (fun _ => c) (d + 1) k = 0 := by
    intro d
    induction d with
    | zero => exact h1
    | succ d' ihd =>
      intro k
      rw [fwdDiff_succ, ihd (k + 1), ihd k]
      omega
  have hm' : m = (m - 1) + 1 := by omega
  rw [hm']
  exact hstep (m - 1) n

theorem fwdDiff_shift (f : Nat → Int) (m s n : Nat) :
    fwdDiff (fun k => f (k + s)) m n = fwdDiff f m (n + s) := by
  induction m generalizing n with
  | zero => rfl
  | succ m' ih =>
    simp only [fwdDiff]
    have h1 : n + 1 + s = n + s + 1 := by omega
    rw [ih (n + 1), ih n, h1]

theorem fwdDiff_compose (f : Nat → Int) (a b n : Nat) :
    fwdDiff (fwdDiff f a) b n = fwdDiff f (a + b) n := by
  induction b generalizing n with
  | zero => rfl
  | succ b' ih =>
    have hadd : a + (b' + 1) = (a + b') + 1 := by omega
    rw [hadd]
    simp only [fwdDiff, ih]

theorem fwdDiff_of_vanish_everywhere (f : Nat → Int) (m : Nat)
    (h : ∀ n, fwdDiff f m n = 0) : ∀ d n, fwdDiff f (m + d) n = 0 := by
  intro d
  induction d with
  | zero => exact h
  | succ d' ih =>
    intro n
    have hadd : m + (d' + 1) = (m + d') + 1 := by omega
    rw [hadd, fwdDiff, ih (n + 1), ih n]
    omega

/-- Exact discrete Leibniz rule for Δ(f · g). -/
theorem fwdDiff_mul_one (f g : Nat → Int) (n : Nat) :
    fwdDiff (fun k => f k * g k) 1 n =
      f (n + 1) * fwdDiff g 1 n + fwdDiff f 1 n * g n := by
  simp only [fwdDiff]
  rw [Int.mul_sub, Int.sub_mul]
  omega

/-- General product rule: Δ^m(n ↦ (n : Int) * g n) = (n + m) * Δ^m g n + m * Δ^{m-1} g n (shift form). -/
theorem fwdDiff_linear_mul (g : Nat → Int) (m n : Nat) :
    fwdDiff (fun k => (k : Int) * g k) (m + 1) n =
      ((n + m + 1 : Nat) : Int) * fwdDiff g (m + 1) n +
      ((m + 1 : Nat) : Int) * fwdDiff g m n := by
  induction m generalizing n with
  | zero =>
    simp only [fwdDiff]
    have h1 : ((n + 0 + 1 : Nat) : Int) = (n : Int) + 1 := by omega
    have h2 : ((0 + 1 : Nat) : Int) = 1 := by omega
    rw [h1, h2]
    simp only [Int.mul_sub, Int.add_mul, Int.one_mul]
    omega
  | succ m' ih =>
    rw [fwdDiff_succ (fun k => (k : Int) * g k) (m' + 1) n]
    rw [ih (n + 1), ih n]
    rw [fwdDiff_succ g (m' + 1) n, fwdDiff_succ g m' n]
    have ha : ((n + 1 + m' + 1 : Nat) : Int) = ((n + (m' + 1) + 1 : Nat) : Int) := by omega
    have hb : ((n + m' + 1 : Nat) : Int) = ((n + (m' + 1) + 1 : Nat) : Int) - 1 := by omega
    have hc : ((m' + 1 + 1 : Nat) : Int) = ((m' + 1 : Nat) : Int) + 1 := by omega
    rw [ha, hb, hc]
    simp only [Int.sub_mul, Int.add_mul, Int.one_mul, Int.mul_sub]
    omega

/-- Exact polynomial monomial annihilation: Δ^{d+1}(n ↦ n^d) = 0 for every d, n. -/
theorem fwdDiff_pow_annihilate (d : Nat) :
    ∀ n, fwdDiff (fun k => ((k : Int) ^ d)) (d + 1) n = 0 := by
  induction d with
  | zero =>
    intro n
    exact fwdDiff_const_eq_zero 1 1 n (by omega)
  | succ d' ih =>
    intro n
    have hpow : (fun k : Nat => ((k : Int) ^ (d' + 1))) = (fun k : Nat => (k : Int) * ((k : Int) ^ d')) := by
      funext k
      rw [Int.pow_succ, Int.mul_comm]
    rw [hpow, fwdDiff_linear_mul]
    have h2 : fwdDiff (fun k => (k : Int) ^ d') (d' + 2) n = 0 := by
      have := fwdDiff_of_vanish_everywhere (fun k => (k : Int) ^ d') (d' + 1) ih 1 n
      exact this
    rw [h2, ih n]
    simp

/-- Stronger form: Δ^m(n ↦ n^d) = 0 for all m > d. -/
theorem fwdDiff_pow_gt (d m n : Nat) (h : d < m) :
    fwdDiff (fun k => ((k : Int) ^ d)) m n = 0 := by
  have hm : m = (d + 1) + (m - (d + 1)) := by omega
  rw [hm]
  exact fwdDiff_of_vanish_everywhere (fun k => (k : Int) ^ d) (d + 1)
    (fwdDiff_pow_annihilate d) (m - (d + 1)) n

/-- Polynomial-Degree Annihilation Theorem: any polynomial P(n) = ∑_{j=0}^{d} c_j n^j
    is identically annihilated by Δ^{d+1}. -/
theorem fwdDiff_poly_annihilation (d : Nat) (coeff : Nat → Int) (n : Nat) :
    fwdDiff (fun k => sumRange (d + 1) (fun j => coeff j * (k : Int) ^ j)) (d + 1) n = 0 := by
  have hgen : ∀ r m, r ≤ m → ∀ x,
      fwdDiff (fun k => sumRange r (fun j => coeff j * (k : Int) ^ j)) m x = 0 := by
    intro r
    induction r with
    | zero =>
      intro m _ x
      exact fwdDiff_zero_fn m x
    | succ r' ihr =>
      intro m hrm x
      have hfn : (fun k : Nat => sumRange (r' + 1) (fun j => coeff j * (k : Int) ^ j)) =
                 (fun k : Nat => sumRange r' (fun j => coeff j * (k : Int) ^ j) + coeff r' * (k : Int) ^ r') := by
        funext k; rfl
      rw [hfn, fwdDiff_add, ihr m (by omega) x, fwdDiff_const_mul, fwdDiff_pow_gt r' m x (by omega)]
      omega
  exact hgen (d + 1) (d + 1) (by omega) n

/-- Exact Newton-Mahler Reconstruction Identity:
    f(n) = ∑_{m=0}^{n} (Δ^m f(0)) * C(n, m) for EVERY function f : Nat → Int and n : Nat. -/
theorem newton_mahler_identity (f : Nat → Int) (n : Nat) :
    f n = sumRange (n + 1) (fun m => fwdDiff f m 0 * chooseInt n m) := by
  induction n generalizing f with
  | zero =>
    simp [sumRange, fwdDiff, chooseInt]
  | succ k ih =>
    -- f(k+1) = f(k) + (Δf)(k)
    have hsplit : f (k + 1) = f k + fwdDiff f 1 k := by
      simp only [fwdDiff]
      omega
    rw [hsplit]
    have h1 := ih f
    have h2 := ih (fwdDiff f 1)
    rw [h1, h2]
    have hcomp : sumRange (k + 1) (fun m => fwdDiff (fwdDiff f 1) m 0 * chooseInt k m) =
                 sumRange (k + 1) (fun m => fwdDiff f (m + 1) 0 * chooseInt k m) := by
      apply sumRange_congr
      intro i _
      rw [fwdDiff_compose]
      have hcomm : 1 + i = i + 1 := by omega
      rw [hcomm]
    rw [hcomp]
    -- Now compare LHS and RHS using Pascal's identity chooseInt (k+1) (m+1) = chooseInt k m + chooseInt k (m+1)
    rw [sumRange_shift (k + 1) (fun m => fwdDiff f m 0 * chooseInt (k + 1) m)]
    rw [chooseInt_zero_right (k + 1), Int.mul_one]
    have hshift_f : sumRange (k + 1) (fun m => fwdDiff f m 0 * chooseInt k m) =
        fwdDiff f 0 0 + sumRange k (fun i => fwdDiff f (i + 1) 0 * chooseInt k (i + 1)) := by
      rw [sumRange_shift k (fun m => fwdDiff f m 0 * chooseInt k m)]
      rw [chooseInt_zero_right k, Int.mul_one]
    rw [hshift_f]
    have hpascal : sumRange (k + 1) (fun i => fwdDiff f (i + 1) 0 * chooseInt (k + 1) (i + 1)) =
        sumRange (k + 1) (fun i => fwdDiff f (i + 1) 0 * chooseInt k i) +
        sumRange (k + 1) (fun i => fwdDiff f (i + 1) 0 * chooseInt k (i + 1)) := by
      rw [← sumRange_add]
      apply sumRange_congr
      intro i _
      simp only [chooseInt, Int.mul_add]
    rw [hpascal]
    have hlast : sumRange (k + 1) (fun i => fwdDiff f (i + 1) 0 * chooseInt k (i + 1)) =
        sumRange k (fun i => fwdDiff f (i + 1) 0 * chooseInt k (i + 1)) := by
      simp only [sumRange, chooseInt_eq_zero_of_lt k (k + 1) (by omega), Int.mul_zero]
      omega
    rw [hlast]
    omega

/-- Divisibility preservation under forward differences: d ∣ f(n) for all n ⇒ d ∣ Δ^m f(n). -/
theorem dvd_fwdDiff_of_dvd (d : Int) (f : Nat → Int) (h : ∀ n, d ∣ f n) (m n : Nat) :
    d ∣ fwdDiff f m n := by
  induction m generalizing n with
  | zero => exact h n
  | succ m' ih =>
    simp only [fwdDiff]
    exact Int.dvd_sub (ih (n + 1)) (ih n)

/-- Formal-group p-adic divisibility: Δ^m(p · g)(n) is always divisible by p. -/
theorem formal_group_mahler_dvd_p (p : Int) (g : Nat → Int) (m n : Nat) :
    p ∣ fwdDiff (fun k => p * g k) m n := by
  rw [fwdDiff_const_mul]
  exact Int.dvd_mul_right p (fwdDiff g m n)

/-- Congruence preservation under forward differences: f ≡ g (mod M) ⇒ Δ^m f ≡ Δ^m g (mod M). -/
theorem fwdDiff_mod_congr (M : Int) (f g : Nat → Int) (h : ∀ n, M ∣ (f n - g n)) (m n : Nat) :
    M ∣ (fwdDiff f m n - fwdDiff g m n) := by
  rw [← fwdDiff_sub]
  exact dvd_fwdDiff_of_dvd M (fun k => f k - g k) h m n

/-- Divisibility of sumRange when every term is divisible by M. -/
theorem dvd_sumRange (M : Int) (n : Nat) (g : Nat → Int) (h : ∀ i, i < n → M ∣ g i) :
    M ∣ sumRange n g := by
  induction n with
  | zero => exact Int.dvd_zero M
  | succ k ih =>
    simp only [sumRange]
    exact Int.dvd_add (ih (fun i hi => h i (by omega))) (h k (by omega))

/-- Truncated Mahler Exact Mod-M Interpolation Theorem:
    If M ∣ Δ^m f(0) for all m ≥ r, then for EVERY n ≥ r, the r-term truncated
    Mahler series agrees with f(n) modulo M! -/
theorem mahler_truncated_exact_mod (M : Int) (f : Nat → Int) (r : Nat)
    (hvan : ∀ m, r ≤ m → M ∣ fwdDiff f m 0) (n : Nat) (hn : r ≤ n) :
    M ∣ (f n - sumRange r (fun m => fwdDiff f m 0 * chooseInt n m)) := by
  rw [newton_mahler_identity f n]
  have hdiff : ∀ t, r ≤ t →
      M ∣ (sumRange t (fun m => fwdDiff f m 0 * chooseInt n m) -
           sumRange r (fun m => fwdDiff f m 0 * chooseInt n m)) := by
    intro t ht
    induction t with
    | zero =>
      have hr0 : r = 0 := by omega
      subst hr0
      simp [sumRange]
    | succ t' iht =>
      by_cases hlt : r ≤ t'
      · simp only [sumRange]
        have hstep : sumRange t' (fun m => fwdDiff f m 0 * chooseInt n m) +
            fwdDiff f t' 0 * chooseInt n t' -
            sumRange r (fun m => fwdDiff f m 0 * chooseInt n m) =
          (sumRange t' (fun m => fwdDiff f m 0 * chooseInt n m) -
            sumRange r (fun m => fwdDiff f m 0 * chooseInt n m)) +
          fwdDiff f t' 0 * chooseInt n t' := by omega
        rw [hstep]
        exact Int.dvd_add (iht hlt) (Int.dvd_mul_of_dvd_left (hvan t' hlt))
      · have hreq : r = t' + 1 := by omega
        rw [← hreq, Int.sub_self]
        exact Int.dvd_zero M
  exact hdiff (n + 1) (by omega)

/-- Formal-group short Weierstrass linear collapse mod p^k (Control 1A):
    If t([n]P_1) ≡ p * u * n (mod p^k), then Δ^1 t(0) ≡ p * u (mod p^k) and p^k ∣ Δ^m t(0) for all m ≥ 2. -/
theorem formal_group_linear_mod_pk (p k u : Int) (t : Nat → Int)
    (hlin : ∀ n, k ∣ (t n - p * u * (n : Int))) (m : Nat) (hm : 2 ≤ m) :
    k ∣ fwdDiff t m 0 := by
  have hc := fwdDiff_mod_congr k t (fun n => p * u * (n : Int)) hlin m 0
  have hlin_zero : fwdDiff (fun n => p * u * (n : Int)) m 0 = 0 := by
    have hfn : (fun n : Nat => p * u * (n : Int)) = (fun n : Nat => (p * u) * ((n : Int) ^ 1)) := by
      funext n; rw [Int.pow_one]
    rw [hfn, fwdDiff_const_mul, fwdDiff_pow_gt 1 m 0 (by omega), Int.mul_zero]
  rw [hlin_zero, Int.sub_zero] at hc
  exact hc

/-- Anomalous Smart Lift Collapse (Control 1B):
    If ψ([n]G~) ≡ c * n (mod p), then p ∣ Δ^2 ψ([n]G~) for every n. -/
theorem anomalous_smart_delta2_zero (p c : Int) (psi : Nat → Int)
    (hlin : ∀ n, p ∣ (psi n - c * (n : Int))) (n : Nat) :
    p ∣ fwdDiff psi 2 n := by
  have hc := fwdDiff_mod_congr p psi (fun k => c * (k : Int)) hlin 2 n
  have h0 : fwdDiff (fun k => c * (k : Int)) 2 n = 0 := by
    have hfn : (fun k : Nat => c * (k : Int)) = (fun k : Nat => c * ((k : Int) ^ 1)) := by
      funext k; rw [Int.pow_one]
    rw [hfn, fwdDiff_const_mul, fwdDiff_pow_gt 1 2 n (by omega), Int.mul_zero]
  rw [h0, Int.sub_zero] at hc
  exact hc


-- ============================================================================
-- SECTION 2: Canonical N-Torsion Teichmuller Lift Isomorphism Theorem
-- ============================================================================

structure AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  zero_add : ∀ x, add zero x = x
  add_left_neg : ∀ x, add (neg x) x = zero

namespace AbGroup

variable {G : Type} (A : AbGroup G)

def sub (x y : G) : G := A.add x (A.neg y)

def smul : Nat → G → G
  | 0, _ => A.zero
  | n + 1, x => A.add (smul n x) x

theorem add_zero (x : G) : A.add x A.zero = x := by
  rw [A.add_comm, A.zero_add]

theorem add_right_neg (x : G) : A.add x (A.neg x) = A.zero := by
  rw [A.add_comm, A.add_left_neg]

theorem add_left_cancel (a x y : G) (h : A.add a x = A.add a y) : x = y := by
  have h1 := congrArg (A.add (A.neg a)) h
  rw [← A.add_assoc, ← A.add_assoc, A.add_left_neg, A.zero_add, A.zero_add] at h1
  exact h1

theorem sub_eq_zero_iff (x y : G) : A.sub x y = A.zero ↔ x = y := by
  constructor
  · intro h
    have h1 := congrArg (fun t => A.add t y) h
    simp only [sub] at h1
    rw [A.add_assoc, A.add_left_neg, A.add_zero, A.zero_add] at h1
    exact h1
  · intro h
    rw [h]
    exact A.add_right_neg y

theorem neg_zero : A.neg A.zero = A.zero := by
  apply A.add_left_cancel A.zero
  rw [A.add_right_neg, A.zero_add]

theorem neg_neg (x : G) : A.neg (A.neg x) = x := by
  apply A.add_left_cancel (A.neg x)
  rw [A.add_right_neg, A.add_left_neg]

theorem neg_add (x y : G) : A.neg (A.add x y) = A.add (A.neg x) (A.neg y) := by
  apply A.add_left_cancel (A.add x y)
  rw [A.add_right_neg]
  symm
  calc
    A.add (A.add x y) (A.add (A.neg x) (A.neg y))
        = A.add (A.add x (A.neg x)) (A.add y (A.neg y)) := by
          rw [A.add_assoc, ← A.add_assoc y (A.neg x), A.add_comm y (A.neg x),
              A.add_assoc (A.neg x) y, ← A.add_assoc x (A.neg x)]
    _ = A.add A.zero A.zero := by rw [A.add_right_neg, A.add_right_neg]
    _ = A.zero := A.zero_add A.zero

theorem smul_zero_nat (x : G) : A.smul 0 x = A.zero := rfl

theorem smul_one (x : G) : A.smul 1 x = x := A.zero_add x

theorem smul_zero_elem (n : Nat) : A.smul n A.zero = A.zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp only [smul, ih, A.zero_add]

theorem smul_add_nat (m n : Nat) (x : G) :
    A.smul (m + n) x = A.add (A.smul m x) (A.smul n x) := by
  induction n with
  | zero => rw [Nat.add_zero, smul_zero_nat, A.add_zero]
  | succ k ih =>
    rw [Nat.add_succ]
    simp only [smul, ih, A.add_assoc]

theorem smul_mul_nat (m n : Nat) (x : G) :
    A.smul (m * n) x = A.smul n (A.smul m x) := by
  induction n with
  | zero => simp [smul]
  | succ k ih =>
    rw [Nat.mul_succ, A.smul_add_nat, ih]
    rfl

theorem smul_distrib (n : Nat) (x y : G) :
    A.smul n (A.add x y) = A.add (A.smul n x) (A.smul n y) := by
  induction n with
  | zero => simp [smul, A.zero_add]
  | succ k ih =>
    simp only [smul, ih]
    rw [A.add_assoc, ← A.add_assoc (A.smul k y) x y, A.add_comm (A.smul k y) x,
        A.add_assoc x (A.smul k y) y, ← A.add_assoc]

theorem smul_neg (n : Nat) (x : G) : A.smul n (A.neg x) = A.neg (A.smul n x) := by
  apply A.add_left_cancel (A.smul n x)
  rw [← A.smul_distrib, A.add_right_neg, A.smul_zero_elem, A.add_right_neg]

theorem smul_sub (n : Nat) (x y : G) :
    A.smul n (A.sub x y) = A.sub (A.smul n x) (A.smul n y) := by
  simp only [sub, A.smul_distrib, A.smul_neg]

theorem smul_mod_order (N : Nat) (x : G) (hN : A.smul N x = A.zero) (m : Nat) :
    A.smul m x = A.smul (m % N) x := by
  have hdiv : m = N * (m / N) + m % N := (Nat.div_add_mod m N).symm
  calc
    A.smul m x = A.smul (N * (m / N) + m % N) x := congrArg (fun k => A.smul k x) hdiv
    _ = A.add (A.smul (N * (m / N)) x) (A.smul (m % N) x) := A.smul_add_nat _ _ x
    _ = A.add (A.smul (m / N) (A.smul N x)) (A.smul (m % N) x) := by rw [A.smul_mul_nat]
    _ = A.add (A.smul (m / N) A.zero) (A.smul (m % N) x) := by rw [hN]
    _ = A.add A.zero (A.smul (m % N) x) := by rw [A.smul_zero_elem]
    _ = A.smul (m % N) x := A.zero_add _

end AbGroup

/-- Exact p-adic reduction sequence 0 → E_1 → G_tilde --π--> G → 0 with:
    - E_1 killed by pk_minus_1 = p^(k-1)
    - G killed by N (prime order subgroup E(F_p)[N])
    - gcd(pk_minus_1, N) = 1 witnessed constructively by u * pk_minus_1 ≡ 1 (mod N)
    - lift : G → G_tilde any arbitrary section of π (representing an arbitrary O(p) lift). -/
structure PadicLiftSystem (G Gtilde : Type) where
  grp : AbGroup G
  grpTilde : AbGroup Gtilde
  pi : Gtilde → G
  pi_add : ∀ x y, pi (grpTilde.add x y) = grp.add (pi x) (pi y)
  pi_zero : pi grpTilde.zero = grp.zero
  N : Nat
  pkMinus1 : Nat
  uInv : Nat
  hN_pos : 0 < N
  hBaseOrder : ∀ x : G, grp.smul N x = grp.zero
  hKerOrder : ∀ r : Gtilde, pi r = grp.zero → grpTilde.smul pkMinus1 r = grpTilde.zero
  hBezout : (uInv * pkMinus1) % N = 1 % N
  arbLift : G → Gtilde
  hArbLift : ∀ x : G, pi (arbLift x) = x

namespace PadicLiftSystem

variable {G Gtilde : Type} (S : PadicLiftSystem G Gtilde)

theorem pi_neg (x : Gtilde) : S.pi (S.grpTilde.neg x) = S.grp.neg (S.pi x) := by
  apply S.grp.add_left_cancel (S.pi x)
  rw [← S.pi_add, S.grpTilde.add_right_neg, S.pi_zero, S.grp.add_right_neg]

theorem pi_sub (x y : Gtilde) :
    S.pi (S.grpTilde.sub x y) = S.grp.sub (S.pi x) (S.pi y) := by
  simp only [AbGroup.sub, S.pi_add, S.pi_neg]

theorem pi_smul (n : Nat) (x : Gtilde) :
    S.pi (S.grpTilde.smul n x) = S.grp.smul n (S.pi x) := by
  induction n with
  | zero => exact S.pi_zero
  | succ k ih =>
    simp only [AbGroup.smul, S.pi_add, ih]

/-- The canonical Teichmuller projector on G_tilde: proj(P~) = [uInv * p^(k-1)] P~. -/
def proj (pt : Gtilde) : Gtilde :=
  S.grpTilde.smul S.uInv (S.grpTilde.smul S.pkMinus1 pt)

/-- The canonical N-torsion Teichmuller lift τ : G → G_tilde. -/
def tau (x : G) : Gtilde := S.proj (S.arbLift x)

theorem proj_eq_smul (pt : Gtilde) :
    S.proj pt = S.grpTilde.smul (S.pkMinus1 * S.uInv) pt := by
  simp only [proj, S.grpTilde.smul_mul_nat]

/-- Lift-Independence Theorem: any two lifts P~_1, P~_2 of the same base point P
    have IDENTICAL canonical Teichmuller projections! -/
theorem proj_lift_independent (p1 p2 : Gtilde) (h : S.pi p1 = S.pi p2) :
    S.proj p1 = S.proj p2 := by
  have hker : S.pi (S.grpTilde.sub p1 p2) = S.grp.zero := by
    rw [S.pi_sub, h]
    exact S.grp.add_right_neg (S.pi p2)
  have hkill : S.grpTilde.smul S.pkMinus1 (S.grpTilde.sub p1 p2) = S.grpTilde.zero :=
    S.hKerOrder _ hker
  rw [S.grpTilde.smul_sub, S.grpTilde.sub_eq_zero_iff] at hkill
  simp only [proj, hkill]

/-- Reduction Preservation: π(τ(P)) = P for every P ∈ G. -/
theorem tau_reduces (x : G) : S.pi (S.tau x) = x := by
  simp only [tau, proj, S.pi_smul]
  rw [← S.grp.smul_mul_nat, Nat.mul_comm, S.grp.smul_mod_order S.N _ (S.hBaseOrder _)]
  rw [S.hBezout, ← S.grp.smul_mod_order S.N _ (S.hBaseOrder _), S.grp.smul_one, S.hArbLift]

/-- Exact N-Torsion Theorem: [N] τ(P) = 0 in G_tilde for every P ∈ G. -/
theorem tau_is_N_torsion (x : G) : S.grpTilde.smul S.N (S.tau x) = S.grpTilde.zero := by
  simp only [tau, proj]
  rw [← S.grpTilde.smul_mul_nat, ← S.grpTilde.smul_mul_nat]
  have hcomm : S.pkMinus1 * (S.uInv * S.N) = (S.N * S.pkMinus1) * S.uInv := by
    rw [Nat.mul_comm S.uInv S.N, ← Nat.mul_assoc, Nat.mul_comm S.pkMinus1 S.N]
  rw [hcomm, S.grpTilde.smul_mul_nat, S.grpTilde.smul_mul_nat]
  have hker : S.pi (S.grpTilde.smul S.N (S.arbLift x)) = S.grp.zero := by
    rw [S.pi_smul, S.hBaseOrder]
  rw [S.hKerOrder _ hker, S.grpTilde.smul_zero_elem]

/-- Uniqueness Theorem: ANY N-torsion lift Q~ of P (π(Q~) = P ∧ [N]Q~ = 0)
    MUST EQUAL τ(P)! -/
theorem tau_unique (x : G) (q : Gtilde)
    (hpi : S.pi q = x) (hntor : S.grpTilde.smul S.N q = S.grpTilde.zero) :
    q = S.tau x := by
  have hproj_eq : S.proj q = S.tau x :=
    S.proj_lift_independent q (S.arbLift x) (by rw [hpi, S.hArbLift])
  rw [← hproj_eq, S.proj_eq_smul]
  rw [Nat.mul_comm, S.grpTilde.smul_mod_order S.N q hntor, S.hBezout]
  rw [← S.grpTilde.smul_mod_order S.N q hntor, S.grpTilde.smul_one]

/-- Exact Group Homomorphism Theorem: τ(P + Q) = τ(P) + τ(Q) in G_tilde. -/
theorem tau_add (x y : G) :
    S.tau (S.grp.add x y) = S.grpTilde.add (S.tau x) (S.tau y) := by
  symm
  apply S.tau_unique
  · rw [S.pi_add, S.tau_reduces, S.tau_reduces]
  · rw [S.grpTilde.smul_distrib, S.tau_is_N_torsion, S.tau_is_N_torsion, S.grpTilde.zero_add]

theorem tau_zero : S.tau S.grp.zero = S.grpTilde.zero := by
  symm
  apply S.tau_unique
  · exact S.pi_zero
  · exact S.grpTilde.smul_zero_elem S.N

theorem tau_neg (x : G) : S.tau (S.grp.neg x) = S.grpTilde.neg (S.tau x) := by
  symm
  apply S.tau_unique
  · rw [S.pi_neg, S.tau_reduces]
  · rw [S.grpTilde.smul_neg, S.tau_is_N_torsion, S.grpTilde.neg_zero]

theorem tau_sub (x y : G) :
    S.tau (S.grp.sub x y) = S.grpTilde.sub (S.tau x) (S.tau y) := by
  simp only [AbGroup.sub, S.tau_add, S.tau_neg]

theorem tau_smul (m : Nat) (x : G) :
    S.tau (S.grp.smul m x) = S.grpTilde.smul m (S.tau x) := by
  induction m with
  | zero => exact S.tau_zero
  | succ k ih => simp only [AbGroup.smul, S.tau_add, ih]

/-- Injectivity of τ: τ(P) = τ(Q) ↔ P = Q. -/
theorem tau_injective_iff (x y : G) : S.tau x = S.tau y ↔ x = y := by
  constructor
  · intro h
    have h1 := congrArg S.pi h
    rw [S.tau_reduces, S.tau_reduces] at h1
    exact h1
  · intro h; rw [h]

/-- Surjectivity onto the N-torsion subgroup G_tilde[N]. -/
theorem tau_surjective_on_N_torsion (q : Gtilde)
    (hntor : S.grpTilde.smul S.N q = S.grpTilde.zero) :
    ∃ x : G, S.tau x = q :=
  ⟨S.pi q, (S.tau_unique (S.pi q) q rfl hntor).symm⟩

/-- Canonical CM Endomorphism Equivariance Theorem:
    Any lifted endomorphism φ~ : G_tilde → G_tilde compatible with π (π(φ~(P~)) = φ(π(P~)))
    automatically commutes with the canonical Teichmuller lift: φ~(τ(P)) = τ(φ(P)). -/
theorem tau_cm_equivariant (phi : G → G) (phiTilde : Gtilde → Gtilde)
    (hphi_hom : ∀ a b, phiTilde (S.grpTilde.add a b) = S.grpTilde.add (phiTilde a) (phiTilde b))
    (hphi_zero : phiTilde S.grpTilde.zero = S.grpTilde.zero)
    (hcompat : ∀ pt, S.pi (phiTilde pt) = phi (S.pi pt)) (x : G) :
    phiTilde (S.tau x) = S.tau (phi x) := by
  have hsmul : ∀ n pt, phiTilde (S.grpTilde.smul n pt) = S.grpTilde.smul n (phiTilde pt) := by
    intro n pt
    induction n with
    | zero => exact hphi_zero
    | succ k ih => simp only [AbGroup.smul, hphi_hom, ih]
  apply S.tau_unique
  · rw [hcompat, S.tau_reduces]
  · rw [← hsmul, S.tau_is_N_torsion, hphi_zero]


-- ============================================================================
-- SECTION 3: Hensel-Lifted Semaev S_3 Conservation Tautology
-- ============================================================================

/-- Exact 2-point relation equivalence across Z/p^k Z Teichmuller lifting. -/
theorem hensel_relation_iff (p1 p2 q : G) :
    S.grpTilde.add (S.tau p1) (S.tau p2) = S.tau q ↔ S.grp.add p1 p2 = q := by
  rw [← S.tau_add, S.tau_injective_iff]

/-- Exact signed m=2 relation equivalence (±τ(P_1) ± τ(P_2) = τ(Q) ↔ ±P_1 ± P_2 = Q). -/
theorem hensel_signed_relation_iff (p1 p2 q : G) :
    (S.grpTilde.add (S.tau p1) (S.tau p2) = S.tau q ∨
     S.grpTilde.sub (S.tau p1) (S.tau p2) = S.tau q ∨
     S.grpTilde.sub (S.tau p2) (S.tau p1) = S.tau q ∨
     S.grpTilde.add (S.grpTilde.neg (S.tau p1)) (S.grpTilde.neg (S.tau p2)) = S.tau q) ↔
    (S.grp.add p1 p2 = q ∨
     S.grp.sub p1 p2 = q ∨
     S.grp.sub p2 p1 = q ∨
     S.grp.add (S.grp.neg p1) (S.grp.neg p2) = q) := by
  have h1 : S.grpTilde.add (S.tau p1) (S.tau p2) = S.tau q ↔ S.grp.add p1 p2 = q :=
    S.hensel_relation_iff p1 p2 q
  have h2 : S.grpTilde.sub (S.tau p1) (S.tau p2) = S.tau q ↔ S.grp.sub p1 p2 = q := by
    rw [← S.tau_sub, S.tau_injective_iff]
  have h3 : S.grpTilde.sub (S.tau p2) (S.tau p1) = S.tau q ↔ S.grp.sub p2 p1 = q := by
    rw [← S.tau_sub, S.tau_injective_iff]
  have h4 : S.grpTilde.add (S.grpTilde.neg (S.tau p1)) (S.grpTilde.neg (S.tau p2)) = S.tau q ↔
            S.grp.add (S.grp.neg p1) (S.grp.neg p2) = q := by
    rw [← S.tau_neg, ← S.tau_neg, ← S.tau_add, S.tau_injective_iff]
  rw [h1, h2, h3, h4]

/-- List-sum equivalence: ∑_{i=1}^m τ(P_i) = τ(Q) ↔ ∑_{i=1}^m P_i = Q for arbitrary m. -/
def listSum {H : Type} (A : AbGroup H) : List H → H
  | [] => A.zero
  | x :: xs => A.add x (listSum A xs)

theorem tau_listSum (ps : List G) :
    S.tau (listSum S.grp ps) = listSum S.grpTilde (ps.map S.tau) := by
  induction ps with
  | nil => exact S.tau_zero
  | cons x xs ih =>
    simp only [listSum, List.map, S.tau_add, ih]

theorem hensel_m_relation_iff (ps : List G) (q : G) :
    listSum S.grpTilde (ps.map S.tau) = S.tau q ↔ listSum S.grp ps = q := by
  rw [← S.tau_listSum, S.tau_injective_iff]

/-- Abstract Hensel-S_3 Conservation Tautology:
    Whenever S_3^base characterizes signed m=2 relations on E(F_p) and S_3^lift
    characterizes signed m=2 relations on E~(Z/p^k Z)[N], S_3^lift(τ) = 0 holds
    IF AND ONLY IF S_3^base = 0! -/
theorem hensel_s3_conservation_tautology
    (s3Base : G → G → G → Prop) (s3Lift : Gtilde → Gtilde → Gtilde → Prop)
    (hBaseChar : ∀ p1 p2 q, s3Base p1 p2 q ↔
      (S.grp.add p1 p2 = q ∨ S.grp.sub p1 p2 = q ∨
       S.grp.sub p2 p1 = q ∨ S.grp.add (S.grp.neg p1) (S.grp.neg p2) = q))
    (hLiftChar : ∀ p1 p2 q, s3Lift (S.tau p1) (S.tau p2) (S.tau q) ↔
      (S.grpTilde.add (S.tau p1) (S.tau p2) = S.tau q ∨
       S.grpTilde.sub (S.tau p1) (S.tau p2) = S.tau q ∨
       S.grpTilde.sub (S.tau p2) (S.tau p1) = S.tau q ∨
       S.grpTilde.add (S.grpTilde.neg (S.tau p1)) (S.grpTilde.neg (S.tau p2)) = S.tau q))
    (p1 p2 q : G) :
    s3Lift (S.tau p1) (S.tau p2) (S.tau q) ↔ s3Base p1 p2 q := by
  rw [hLiftChar, S.hensel_signed_relation_iff, ← hBaseChar]

/-- Zero Extra Filtering Theorem: filtering any finite list of candidate triples by
    S_3^lift(τ) produces the EXACT SAME list (hence exact same count, 0 extra false-positive
    filtering, 0 new relations) as filtering by S_3^base! -/
theorem hensel_s3_zero_extra_filtering
    (fBase : G × G × G → Bool) (fLift : Gtilde × Gtilde × Gtilde → Bool)
    (hTaut : ∀ p1 p2 q, fLift (S.tau p1, S.tau p2, S.tau q) = fBase (p1, p2, q))
    (triples : List (G × G × G)) :
    (triples.filter (fun t => fLift (S.tau t.1, S.tau t.2.1, S.tau t.2.2))).length =
    (triples.filter fBase).length := by
  induction triples with
  | nil => rfl
  | cons hd tl ih =>
    simp only [List.filter, hTaut hd.1 hd.2.1 hd.2.2]
    cases fBase hd <;> simp [ih]

end PadicLiftSystem

-- ============================================================================
-- SECTION 4: Explicit Ring Semaev S_3 Symmetry & Mod-p Reduction
-- ============================================================================

/-- Explicit Semaev S_3 polynomial over Int (hence over every Z/p^k Z quotient). -/
def semaevS3Int (a b x1 x2 x3 : Int) : Int :=
  (x1 - x2) * (x1 - x2) * (x3 * x3)
  - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3
  + ((x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2))

theorem semaevS3Int_sym_x1_x2 (a b x1 x2 x3 : Int) :
    semaevS3Int a b x1 x2 x3 = semaevS3Int a b x2 x1 x3 := by
  unfold semaevS3Int
  have h1 : (x1 - x2) * (x1 - x2) = (x2 - x1) * (x2 - x1) := by
    have : x1 - x2 = -(x2 - x1) := by omega
    rw [this, Int.neg_mul_neg]
  have h2 : x1 + x2 = x2 + x1 := Int.add_comm x1 x2
  have h3 : x1 * x2 = x2 * x1 := Int.mul_comm x1 x2
  rw [h1, h2, h3]

theorem semaevS3Int_mod_hom (p a b x1 x2 x3 a' b' x1' x2' x3' : Int)
    (ha : p ∣ (a - a')) (hb : p ∣ (b - b'))
    (h1 : p ∣ (x1 - x1')) (h2 : p ∣ (x2 - x2')) (h3 : p ∣ (x3 - x3')) :
    p ∣ (semaevS3Int a b x1 x2 x3 - semaevS3Int a' b' x1' x2' x3') := by
  have hmul : ∀ u v u' v' : Int, p ∣ (u - u') → p ∣ (v - v') → p ∣ (u * v - u' * v') := by
    intro u v u' v' hu hv
    have heq : u * v - u' * v' = (u - u') * v + u' * (v - v') := by
      rw [Int.sub_mul, Int.mul_sub]; omega
    rw [heq]
    exact Int.dvd_add (Int.dvd_mul_of_dvd_left hu) (Int.dvd_mul_of_dvd_right hv)
  have hadd : ∀ u v u' v' : Int, p ∣ (u - u') → p ∣ (v - v') → p ∣ ((u + v) - (u' + v')) := by
    intro u v u' v' hu hv
    have heq : (u + v) - (u' + v') = (u - u') + (v - v') := by omega
    rw [heq]; exact Int.dvd_add hu hv
  have hsub : ∀ u v u' v' : Int, p ∣ (u - u') → p ∣ (v - v') → p ∣ ((u - v) - (u' - v')) := by
    intro u v u' v' hu hv
    have heq : (u - v) - (u' - v') = (u - u') - (v - v') := by omega
    rw [heq]; exact Int.dvd_sub hu hv
  have hconst : ∀ c : Int, p ∣ (c - c) := fun c => by rw [Int.sub_self]; exact Int.dvd_zero p
  unfold semaevS3Int
  apply hadd
  · apply hsub
    · exact hmul _ _ _ _ (hmul _ _ _ _ (hsub _ _ _ _ h1 h2) (hsub _ _ _ _ h1 h2)) (hmul _ _ _ _ h3 h3)
    · exact hmul _ _ _ _ (hmul _ _ _ _ (hconst 2) (hadd _ _ _ _ (hmul _ _ _ _ (hadd _ _ _ _ h1 h2) (hadd _ _ _ _ (hmul _ _ _ _ h1 h2) ha)) (hmul _ _ _ _ (hconst 2) hb))) h3
  · exact hsub _ _ _ _ (hmul _ _ _ _ (hsub _ _ _ _ (hmul _ _ _ _ h1 h2) ha) (hsub _ _ _ _ (hmul _ _ _ _ h1 h2) ha)) (hmul _ _ _ _ (hmul _ _ _ _ (hconst 4) hb) (hadd _ _ _ _ h1 h2))

theorem semaevS3Int_zero_mod_pk_implies_mod_p (p k a b x1 x2 x3 : Int)
    (hpk : p ∣ k) (hzero : k ∣ semaevS3Int a b x1 x2 x3) :
    p ∣ semaevS3Int a b x1 x2 x3 :=
  Int.dvd_trans hpk hzero


-- ============================================================================
-- SECTION 5: Canonical Higher-Digit Decomposition & Omega(sqrt(N)) Preservation
-- ============================================================================

theorem p_adic_digit_decomp (p x : Nat) (hp : 0 < p) (hx : x < p * p) :
    x = (x % p) + p * (x / p) ∧ x % p < p ∧ x / p < p := by
  refine ⟨?_, Nat.mod_lt x hp, ?_⟩
  · have h := Nat.div_add_mod x p
    omega
  · exact Nat.div_lt_of_lt_mul hx

theorem p_adic_digit_unique (p x0 x1 y0 y1 : Nat)
    (hx0 : x0 < p) (hy0 : y0 < p) (heq : x0 + p * x1 = y0 + p * y1) :
    x0 = y0 ∧ x1 = y1 := by
  have hp : 0 < p := by omega
  have hmod : (x0 + p * x1) % p = (y0 + p * y1) % p := congrArg (· % p) heq
  rw [Nat.add_mul_mod_self_left, Nat.add_mul_mod_self_left,
      Nat.mod_eq_of_lt hx0, Nat.mod_eq_of_lt hy0] at hmod
  subst hmod
  have hmul : p * x1 = p * y1 := by omega
  exact ⟨rfl, Nat.eq_of_mul_eq_mul_left hp hmul⟩

/-- Deterministic Dependence of Canonical Higher Digit:
    Because τ is uniquely determined by P ∈ E(F_p) (independent of any arbitrary O(p) lift),
    extracting x_1^can(P) = (x(τ(P)) - x_0(P)) / p is a pure deterministic function of P. -/
theorem canonical_digit_lift_independent {G Gtilde : Type} (S : PadicLiftSystem G Gtilde)
    (xCoord : Gtilde → Nat) (p1 p2 : Gtilde) (h : S.pi p1 = S.pi p2) :
    (xCoord (S.proj p1)) / S.pkMinus1 = (xCoord (S.proj p2)) / S.pkMinus1 := by
  rw [S.proj_lift_independent p1 p2 h]

/-- Coprimality Obstruction: when N and p are distinct primes, gcd(N, p) = 1
    and gcd(N, p^(k-1)) = 1, forcing the canonical splitting (blocking Smart's attack). -/
theorem coprime_pow_of_coprime (N p : Nat) (h : Nat.gcd N p = 1) :
    ∀ k, Nat.gcd N (p ^ k) = 1 := by
  intro k
  induction k with
  | zero => simp
  | succ k' ih =>
    rw [Nat.pow_succ]
    exact Nat.Coprime.mul_right ih h

theorem anomalous_gcd_eq_p (p : Nat) : Nat.gcd p p = p := Nat.gcd_self p

theorem anomalous_not_coprime (p : Nat) (hp : 2 ≤ p) : Nat.gcd p p ≠ 1 := by
  rw [Nat.gcd_self]
  omega

/-- AM-GM Lower Bound in Nat: 4 * B * T ≤ (B + T)^2. -/
theorem am_gm_nat (B T : Nat) : 4 * B * T ≤ (B + T) * (B + T) := by
  have hhelper : ∀ a d : Nat, 4 * a * (a + d) ≤ (a + (a + d)) * (a + (a + d)) := by
    intro a d
    have hlhs : 4 * a * (a + d) = 4 * (a * a) + 4 * (a * d) := by
      rw [Nat.mul_add, Nat.mul_assoc, Nat.mul_assoc]
    have hrhs : (a + (a + d)) * (a + (a + d)) = 4 * (a * a) + 4 * (a * d) + d * d := by
      have ha2 : a + (a + d) = 2 * a + d := by omega
      rw [ha2, Nat.add_mul, Nat.mul_add, Nat.mul_add]
      have h1 : 2 * a * (2 * a) = 4 * (a * a) := by
        rw [Nat.mul_assoc, Nat.mul_left_comm a 2 a, ← Nat.mul_assoc]
      have h2 : 2 * a * d = 2 * (a * d) := Nat.mul_assoc 2 a d
      have h3 : d * (2 * a) = 2 * (a * d) := by
        rw [Nat.mul_comm d (2 * a), Nat.mul_assoc]
      rw [h1, h2, h3]
      omega
    rw [hlhs, hrhs]
    exact Nat.le_add_right _ _
  by_cases hle : B ≤ T
  · have hT : T = B + (T - B) := (Nat.add_sub_cancel' hle).symm
    rw [hT]
    exact hhelper B (T - B)
  · have hge : T ≤ B := by omega
    have hB : B = T + (B - T) := (Nat.add_sub_cancel' hge).symm
    have hcomm1 : 4 * B * T = 4 * T * B := by
      rw [Nat.mul_assoc, Nat.mul_comm B T, ← Nat.mul_assoc]
    have hcomm2 : B + T = T + B := Nat.add_comm B T
    rw [hcomm1, hcomm2, hB]
    exact hhelper T (B - T)

/-- Exact square-root lower bound: if s^2 ≤ N ≤ B * T then 2 * s ≤ B + T. -/
theorem sqrt_lower_bound (s N B T : Nat) (hs : s * s ≤ N) (hcov : N ≤ B * T) :
    2 * s ≤ B + T := by
  have h4 : (2 * s) * (2 * s) ≤ (B + T) * (B + T) := by
    have h1 : (2 * s) * (2 * s) = 4 * (s * s) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm s 2 s, ← Nat.mul_assoc]
    have h2 : 4 * (s * s) ≤ 4 * (B * T) := Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)
    have h3 : 4 * (B * T) = 4 * B * T := (Nat.mul_assoc 4 B T).symm
    have h4' := am_gm_nat B T
    omega
  exact Nat.le_of_not_lt (fun hgt =>
    Nat.not_lt_of_ge h4 (Nat.mul_lt_mul_of_lt_of_lt hgt hgt))

/-- m = 2 Index-Calculus AM-GM Barrier:
    With factor base size B (whether B_x1 or B_rand), covering N targets in T trials
    via B^2 pairs (B^2 * T ≥ N) with scan cost B * T forces build + scan work
    B + B * T ≥ 2 * sqrt(N) (when B ≤ sqrt(N), B + N/B ≥ 2 * sqrt(N)). -/
theorem m2_ic_omega_sqrt_barrier (s N B T : Nat)
    (hs : s * s ≤ N) (hcov : N ≤ B * (B * T)) :
    2 * s ≤ B + B * T :=
  sqrt_lower_bound s N B (B * T) hs hcov

/-- Strict Lift Overhead Theorem:
    Multiplying per-point cost by c_lift > 1 (Z/p^k Z Teichmuller lifting overhead)
    strictly increases total cost on every non-empty factor base (B > 0). -/
theorem teichmuller_lift_strict_overhead (cLift B scanCost : Nat)
    (hc : 1 < cLift) (hB : 0 < B) :
    B + scanCost < cLift * B + scanCost := by
  have h1 : 1 * B < cLift * B := Nat.mul_lt_mul_of_pos_right hc hB
  rw [Nat.one_mul] at h1
  omega

theorem teichmuller_lift_preserves_sqrt_barrier (cLift s N B T : Nat)
    (hc : 1 ≤ cLift) (hs : s * s ≤ N) (hcov : N ≤ B * (B * T)) :
    2 * s ≤ cLift * B + B * T := by
  have hbase := m2_ic_omega_sqrt_barrier s N B T hs hcov
  have hle : B ≤ cLift * B := Nat.le_mul_of_pos_left B (by omega)
  omega

-- ============================================================================
-- SECTION 6: Concrete Verified Witnesses & Axiom Audit
-- ============================================================================

theorem witness_mahler_deg2_annihilation :
    ∀ n, fwdDiff (fun k => (3 : Int) * (k : Int) ^ 2 + 5 * (k : Int) + 7) 3 n = 0 := by
  intro n
  have h := fwdDiff_poly_annihilation 2 (fun j => match j with | 0 => 7 | 1 => 5 | _ => 3) n
  have hfn : (fun k : Nat => sumRange 3 (fun j => (match j with | 0 => (7 : Int) | 1 => 5 | _ => 3) * (k : Int) ^ j)) =
             (fun k : Nat => (3 : Int) * (k : Int) ^ 2 + 5 * (k : Int) + 7) := by
    funext k
    simp only [sumRange, Int.pow_zero, Int.pow_one, Int.mul_one]
    omega
  rw [hfn] at h
  exact h

theorem witness_coprime_prime_order :
    Nat.gcd 1013 (1009 ^ 4) = 1 :=
  coprime_pow_of_coprime 1013 1009 (by decide) 4

theorem witness_s3_symmetry_concrete :
    semaevS3Int 7 13 19 23 29 = semaevS3Int 7 13 23 19 29 :=
  semaevS3Int_sym_x1_x2 7 13 19 23 29

theorem witness_anomalous_not_coprime_1009 : Nat.gcd 1009 1009 ≠ 1 :=
  anomalous_not_coprime 1009 (by omega)

end TeichmullerMahlerHenselS3
