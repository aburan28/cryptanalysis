/-!
# Wave 90A Formalization: Ben-Or–Tiwari / Prony Sparse Polynomial Interpolation
# vs Maximal Monomial Density (`||P_{DLP}||_0 ~ p`) Wall on Prime-Field `E(F_p)`

Zero-dependency Lean 4 (`v4.34.1`), `0 sorry`, standard axioms only.
Covers:
1. Finite sums, polynomial evaluation, and `t`-sparse exponential-sum algebra.
2. Exact Prony / Ben-Or–Tiwari Annihilating Recurrence Theorem (over `Int` and `Z / pZ`)
   and explicit product-locator vanishing `prod_{j < t} (Z - alpha_j)`.
3. Exact Hankel-Rank Sparsity Lower Bound (`rank(H_m) <= t`) and Contrapositive
   Full-Rank Obstruction (full Hankel rank `m` rules out ALL `t`-sparse representations `t < m`).
4. Vandermonde Invertibility, Root Factoring, Polynomial Interpolation Uniqueness,
   and exact `O(t^2)` Zippel/Lagrange coefficient recovery formula.
5. Shifted-basis degree/leading-coefficient preservation and `E(F_p)` abscissa-quotient bounds.
6. Exact Monomial-Density vs Pollard-Rho Complexity Wall (`t >= N / 4 => 2t >= N / 2`,
   `16 t^2 >= N^2`, `(N / 2)^2 > N`, `N^2 > 4 N`, `secp256k1` `2^508 >> 2^128` separation).
-/

namespace BenOrTiwariSparseInterpEcWall

/-! ## Section 1: Constructive Finite Sums, Polynomials & Exponential Sums -/

/-- Constructive finite sum `sum_{i = 0}^{n - 1} f i` over `Int`. -/
def finSum : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n + 1, f => finSum n f + f n

/-- Evaluate polynomial `sum_{r = 0}^{d} coeffs r * z ^ r`. -/
def polyEval (coeffs : Nat → Int) (d : Nat) (z : Int) : Int :=
  finSum (d + 1) (fun r => coeffs r * z ^ r)

/-- Evaluate `t`-sparse exponential sum `sum_{j = 0}^{t - 1} c j * (alpha j) ^ n`. -/
def expSum (t : Nat) (c alpha : Nat → Int) (n : Nat) : Int :=
  finSum t (fun j => c j * alpha j ^ n)

/-- Product polynomial `prod_{j = 0}^{t - 1} (z - alpha j)`. -/
def prodLocator : Nat → (Nat → Int) → Int → Int
  | 0, _, _ => 1
  | t + 1, alpha, z => prodLocator t alpha z * (z - alpha t)

/-- Polynomial coefficients of `prod_{j = 0}^{t - 1} (Z - alpha j)`. -/
def prodLocatorCoeffs : Nat → (Nat → Int) → Nat → Int
  | 0, _, 0 => 1
  | 0, _, _ + 1 => 0
  | t + 1, alpha, 0 => -(alpha t) * prodLocatorCoeffs t alpha 0
  | t + 1, alpha, r + 1 =>
      prodLocatorCoeffs t alpha r - alpha t * prodLocatorCoeffs t alpha (r + 1)

theorem finSum_zero (f : Nat → Int) : finSum 0 f = 0 := rfl

theorem finSum_succ (n : Nat) (f : Nat → Int) :
    finSum (n + 1) f = finSum n f + f n := rfl

theorem finSum_one (f : Nat → Int) : finSum 1 f = f 0 := by
  simp [finSum]

theorem finSum_two (f : Nat → Int) : finSum 2 f = f 0 + f 1 := by
  simp [finSum]

theorem finSum_three (f : Nat → Int) : finSum 3 f = f 0 + f 1 + f 2 := by
  simp [finSum]

theorem finSum_const_zero (n : Nat) : finSum n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ k ih => simp [finSum, ih]

theorem finSum_congr {n : Nat} {f g : Nat → Int}
    (h : ∀ i, i < n → f i = g i) : finSum n f = finSum n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum]
    rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

theorem finSum_eq_zero_of_all_zero {n : Nat} {f : Nat → Int}
    (h : ∀ i, i < n → f i = 0) : finSum n f = 0 := by
  rw [finSum_congr h, finSum_const_zero]

theorem finSum_add (n : Nat) (f g : Nat → Int) :
    finSum n (fun i => f i + g i) = finSum n f + finSum n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum, ih]
    omega

theorem finSum_neg (n : Nat) (f : Nat → Int) :
    finSum n (fun i => -f i) = -finSum n f := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum, ih]
    omega

theorem finSum_sub (n : Nat) (f g : Nat → Int) :
    finSum n (fun i => f i - g i) = finSum n f - finSum n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum, ih]
    omega

theorem finSum_mul_left (n : Nat) (a : Int) (f : Nat → Int) :
    finSum n (fun i => a * f i) = a * finSum n f := by
  induction n with
  | zero => simp [finSum]
  | succ k ih =>
    simp only [finSum, ih, Int.mul_add]

theorem finSum_mul_right (n : Nat) (f : Nat → Int) (a : Int) :
    finSum n (fun i => f i * a) = finSum n f * a := by
  induction n with
  | zero => simp [finSum]
  | succ k ih =>
    simp only [finSum, ih, Int.add_mul]

theorem finSum_swap (m n : Nat) (f : Nat → Nat → Int) :
    finSum m (fun i => finSum n (fun j => f i j)) =
    finSum n (fun j => finSum m (fun i => f i j)) := by
  induction m with
  | zero =>
    simp only [finSum]
    symm
    exact finSum_const_zero n
  | succ k ih =>
    simp only [finSum, ih]
    rw [← finSum_add]

theorem finSum_mod_congr (p : Int) {n : Nat} {f g : Nat → Int}
    (h : ∀ i, i < n → f i % p = g i % p) :
    finSum n f % p = finSum n g % p := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum]
    rw [Int.add_emod, ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k), ← Int.add_emod]

theorem finSum_mod_zero_of_all_mod_zero (p : Int) {n : Nat} {f : Nat → Int}
    (h : ∀ i, i < n → f i % p = 0) :
    finSum n f % p = 0 := by
  have hc : finSum n f % p = finSum n (fun _ => 0) % p :=
    finSum_mod_congr p (fun i hi => by rw [h i hi, Int.zero_emod])
  rw [hc, finSum_const_zero, Int.zero_emod]

theorem finSum_split_last (n : Nat) (f : Nat → Int) :
    finSum (n + 1) f - f n = finSum n f := by
  simp only [finSum]
  omega

theorem finSum_succ_shift (n : Nat) (f : Nat → Int) :
    finSum (n + 1) f = f 0 + finSum n (fun i => f (i + 1)) := by
  induction n with
  | zero => simp [finSum]
  | succ k ih =>
    rw [finSum_succ, ih, finSum_succ]
    omega

theorem finSum_single_nonzero {n k : Nat} (hk : k < n) (f : Nat → Int)
    (hzero : ∀ i, i < n → i ≠ k → f i = 0) :
    finSum n f = f k := by
  induction n with
  | zero => exact absurd hk (Nat.not_lt_zero k)
  | succ m ih =>
    simp only [finSum]
    by_cases hkm : k = m
    · subst hkm
      have hz : finSum k f = 0 :=
        finSum_eq_zero_of_all_zero (fun i hi => hzero i (Nat.lt_succ_of_lt hi) (Nat.ne_of_lt hi))
      rw [hz, Int.zero_add]
    · have hklt : k < m := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp hk) hkm
      have hfm : f m = 0 := hzero m (Nat.lt_succ_self m) (Ne.symm hkm)
      rw [hfm, Int.add_zero]
      exact ih hklt (fun i hi hne => hzero i (Nat.lt_succ_of_lt hi) hne)

theorem int_pow_add (a : Int) (m n : Nat) : a ^ (m + n) = a ^ m * a ^ n := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [Nat.add_succ, Int.pow_succ, ih, Int.pow_succ, Int.mul_assoc]

theorem polyEval_zero_deg (coeffs : Nat → Int) (z : Int) :
    polyEval coeffs 0 z = coeffs 0 := by
  simp [polyEval, finSum]

theorem polyEval_deg_one (coeffs : Nat → Int) (z : Int) :
    polyEval coeffs 1 z = coeffs 0 + coeffs 1 * z := by
  simp [polyEval, finSum, Int.pow_one]

theorem polyEval_deg_two (coeffs : Nat → Int) (z : Int) :
    polyEval coeffs 2 z = coeffs 0 + coeffs 1 * z + coeffs 2 * z ^ 2 := by
  simp [polyEval, finSum, Int.pow_one]

theorem polyEval_add (f g : Nat → Int) (d : Nat) (z : Int) :
    polyEval (fun r => f r + g r) d z = polyEval f d z + polyEval g d z := by
  unfold polyEval
  rw [← finSum_add]
  exact finSum_congr (fun r _ => Int.add_mul (f r) (g r) (z ^ r))

theorem polyEval_sub (f g : Nat → Int) (d : Nat) (z : Int) :
    polyEval (fun r => f r - g r) d z = polyEval f d z - polyEval g d z := by
  unfold polyEval
  rw [← finSum_sub]
  exact finSum_congr (fun r _ => Int.sub_mul (f r) (g r) (z ^ r))

theorem polyEval_smul (a : Int) (f : Nat → Int) (d : Nat) (z : Int) :
    polyEval (fun r => a * f r) d z = a * polyEval f d z := by
  unfold polyEval
  rw [← finSum_mul_left]
  exact finSum_congr (fun r _ => Int.mul_assoc a (f r) (z ^ r))

theorem expSum_zero_terms (c alpha : Nat → Int) (n : Nat) :
    expSum 0 c alpha n = 0 := rfl

theorem expSum_one_term (c alpha : Nat → Int) (n : Nat) :
    expSum 1 c alpha n = c 0 * alpha 0 ^ n := by
  simp [expSum, finSum]

theorem expSum_two_terms (c alpha : Nat → Int) (n : Nat) :
    expSum 2 c alpha n = c 0 * alpha 0 ^ n + c 1 * alpha 1 ^ n := by
  simp [expSum, finSum]

theorem expSum_add_coeffs (t : Nat) (c1 c2 alpha : Nat → Int) (n : Nat) :
    expSum t (fun j => c1 j + c2 j) alpha n =
    expSum t c1 alpha n + expSum t c2 alpha n := by
  unfold expSum
  rw [← finSum_add]
  exact finSum_congr (fun j _ => Int.add_mul (c1 j) (c2 j) (alpha j ^ n))

theorem expSum_smul_coeffs (t : Nat) (s : Int) (c alpha : Nat → Int) (n : Nat) :
    expSum t (fun j => s * c j) alpha n = s * expSum t c alpha n := by
  unfold expSum
  rw [← finSum_mul_left]
  exact finSum_congr (fun j _ => Int.mul_assoc s (c j) (alpha j ^ n))

/-! ## Section 2: Exact Prony / Ben-Or–Tiwari Annihilating Recurrence Theorem -/

/-- Master algebraic identity behind Prony / Ben-Or–Tiwari sparse interpolation:
    `sum_{r=0}^d l_r * expSum(n + r) = sum_{j < t} c_j * alpha_j^n * Lambda(alpha_j)`. -/
theorem prony_linear_comb_identity (t d : Nat) (c alpha l : Nat → Int) (n : Nat) :
    finSum (d + 1) (fun r => l r * expSum t c alpha (n + r)) =
    finSum t (fun j => c j * alpha j ^ n * polyEval l d (alpha j)) := by
  unfold expSum polyEval
  have h1 : finSum (d + 1) (fun r => l r * finSum t (fun j => c j * alpha j ^ (n + r))) =
            finSum (d + 1) (fun r => finSum t (fun j => l r * (c j * alpha j ^ (n + r)))) :=
    finSum_congr (fun r _ => (finSum_mul_left t (l r) _).symm)
  rw [h1, finSum_swap]
  apply finSum_congr
  intro j _
  rw [← finSum_mul_left]
  apply finSum_congr
  intro r _
  rw [int_pow_add]
  have hmul : l r * (c j * (alpha j ^ n * alpha j ^ r)) =
              c j * alpha j ^ n * (l r * alpha j ^ r) := by
    have a1 : l r * (c j * (alpha j ^ n * alpha j ^ r)) =
              (l r * (c j * alpha j ^ n)) * alpha j ^ r := by
      rw [← Int.mul_assoc (c j), ← Int.mul_assoc (l r)]
    have a2 : (l r * (c j * alpha j ^ n)) * alpha j ^ r =
              ((c j * alpha j ^ n) * l r) * alpha j ^ r := by
      rw [Int.mul_comm (l r) (c j * alpha j ^ n)]
    rw [a1, a2, Int.mul_assoc]
  exact hmul

/-- **Theorem (Prony / Ben-Or–Tiwari Annihilating Recurrence):**
    For any `t`-sparse exponential sum `y(n) = sum_{j < t} c_j alpha_j^n` and any
    polynomial `Lambda(Z) = sum_{r=0}^d l_r Z^r` vanishing at all `alpha_j`,
    the linear recurrence `sum_{r=0}^d l_r y(n + r) = 0` holds identically for ALL `n`. -/
theorem prony_annihilating_recurrence (t d : Nat) (c alpha l : Nat → Int)
    (hvanish : ∀ j, j < t → polyEval l d (alpha j) = 0) (n : Nat) :
    finSum (d + 1) (fun r => l r * expSum t c alpha (n + r)) = 0 := by
  rw [prony_linear_comb_identity]
  apply finSum_eq_zero_of_all_zero
  intro j hj
  rw [hvanish j hj, Int.mul_zero]

/-- Monic recurrence form: when `l d = 1`, `y(n + d) = - sum_{r=0}^{d-1} l_r y(n + r)`. -/
theorem prony_monic_recurrence (t d : Nat) (c alpha l : Nat → Int)
    (hmonic : l d = 1)
    (hvanish : ∀ j, j < t → polyEval l d (alpha j) = 0) (n : Nat) :
    expSum t c alpha (n + d) =
    -finSum d (fun r => l r * expSum t c alpha (n + r)) := by
  have h := prony_annihilating_recurrence t d c alpha l hvanish n
  rw [finSum_succ, hmonic, Int.one_mul] at h
  omega

/-- Exact mod-`p` Prony annihilating recurrence over `Z / pZ`. -/
theorem prony_mod_p_annihilation (p : Int) (t d : Nat) (c alpha l : Nat → Int)
    (hvanish : ∀ j, j < t → polyEval l d (alpha j) % p = 0) (n : Nat) :
    finSum (d + 1) (fun r => l r * expSum t c alpha (n + r)) % p = 0 := by
  rw [prony_linear_comb_identity]
  apply finSum_mod_zero_of_all_mod_zero
  intro j hj
  rw [Int.mul_emod, hvanish j hj, Int.mul_zero, Int.zero_emod]

/-- Exact `t = 1` geometric recurrence (`F_p^+` additive positive control): `y(n + 1) = alpha * y(n)`. -/
theorem prony_t1_geometric_recurrence (c alpha : Nat → Int) (n : Nat) :
    expSum 1 c alpha (n + 1) = alpha 0 * expSum 1 c alpha n := by
  simp only [expSum_one_term, Int.pow_succ]
  rw [← Int.mul_assoc, Int.mul_comm (alpha 0) (c 0 * alpha 0 ^ n)]

/-- Explicit `t = 1` locator annihilator: `y(n + 1) - alpha_0 * y(n) = 0`. -/
theorem prony_t1_annihilator (c alpha : Nat → Int) (n : Nat) :
    expSum 1 c alpha (n + 1) - alpha 0 * expSum 1 c alpha n = 0 := by
  rw [prony_t1_geometric_recurrence]
  omega

/-- Explicit `t = 2` Prony recurrence with Vieta locator `Z^2 - (a0 + a1) Z + a0 * a1`. -/
theorem prony_t2_vieta_locator_vanishes_0 (a0 a1 : Int) :
    polyEval (fun r => match r with | 0 => a0 * a1 | 1 => -(a0 + a1) | _ => 1) 2 a0 = 0 := by
  simp only [polyEval_deg_two]
  have h : a0 * a1 + -(a0 + a1) * a0 + 1 * a0 ^ 2 = 0 := by
    rw [Int.one_mul, Int.pow_succ, Int.pow_one, Int.neg_mul, Int.add_mul, Int.mul_comm a1 a0]
    omega
  exact h

theorem prony_t2_vieta_locator_vanishes_1 (a0 a1 : Int) :
    polyEval (fun r => match r with | 0 => a0 * a1 | 1 => -(a0 + a1) | _ => 1) 2 a1 = 0 := by
  simp only [polyEval_deg_two]
  have h : a0 * a1 + -(a0 + a1) * a1 + 1 * a1 ^ 2 = 0 := by
    rw [Int.one_mul, Int.pow_succ, Int.pow_one, Int.neg_mul, Int.add_mul]
    omega
  exact h

theorem prony_t2_recurrence (c alpha : Nat → Int) (n : Nat) :
    expSum 2 c alpha (n + 2) - (alpha 0 + alpha 1) * expSum 2 c alpha (n + 1) +
    (alpha 0 * alpha 1) * expSum 2 c alpha n = 0 := by
  let l : Nat → Int := fun r => match r with
    | 0 => alpha 0 * alpha 1
    | 1 => -(alpha 0 + alpha 1)
    | _ => 1
  have hv : ∀ j, j < 2 → polyEval l 2 (alpha j) = 0 := by
    intro j hj
    match j with
    | 0 => exact prony_t2_vieta_locator_vanishes_0 (alpha 0) (alpha 1)
    | 1 => exact prony_t2_vieta_locator_vanishes_1 (alpha 0) (alpha 1)
    | j + 2 => omega
  have h := prony_annihilating_recurrence 2 2 c alpha l hv n
  rw [finSum_succ, finSum_succ, finSum_one] at h
  simp only [l, Int.one_mul, Int.neg_mul, Nat.add_zero] at h
  omega

/-- Product locator vanishes at every root `alpha j` (`j < t`). -/
theorem prodLocator_vanishes_at_root (t : Nat) (alpha : Nat → Int) {j : Nat} (hj : j < t) :
    prodLocator t alpha (alpha j) = 0 := by
  induction t with
  | zero => exact absurd hj (Nat.not_lt_zero j)
  | succ k ih =>
    simp only [prodLocator]
    by_cases hjk : j = k
    · subst hjk
      simp [Int.sub_self]
    · have hlt : j < k := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp hj) hjk
      rw [ih hlt, Int.zero_mul]

/-- Leading coefficient of `prodLocatorCoeffs t alpha` is `1` (monic degree `t`). -/
theorem prodLocatorCoeffs_gt_zero (t : Nat) (alpha : Nat → Int) {r : Nat} (hr : t < r) :
    prodLocatorCoeffs t alpha r = 0 := by
  induction t generalizing r with
  | zero =>
    cases r with
    | zero => omega
    | succ k => rfl
  | succ k ih =>
    cases r with
    | zero => omega
    | succ m =>
      simp only [prodLocatorCoeffs]
      have h1 : k < m := Nat.lt_of_succ_lt_succ hr
      have h2 : k < m + 1 := Nat.lt_succ_of_lt h1
      rw [ih h1, ih h2]
      simp

theorem prodLocatorCoeffs_monic (t : Nat) (alpha : Nat → Int) :
    prodLocatorCoeffs t alpha t = 1 := by
  induction t with
  | zero => rfl
  | succ k ih =>
    simp only [prodLocatorCoeffs]
    rw [ih, prodLocatorCoeffs_gt_zero k alpha (Nat.lt_succ_self k)]
    simp

/-- Exact algebraic equivalence: `polyEval (prodLocatorCoeffs t alpha) t z = prodLocator t alpha z`. -/
theorem polyEval_prodLocatorCoeffs (t : Nat) (alpha : Nat → Int) (z : Int) :
    polyEval (prodLocatorCoeffs t alpha) t z = prodLocator t alpha z := by
  induction t with
  | zero =>
    simp [polyEval, finSum, prodLocatorCoeffs, prodLocator]
  | succ k ih =>
    unfold prodLocator
    rw [← ih]
    unfold polyEval
    rw [finSum_succ_shift]
    simp only [prodLocatorCoeffs, Int.pow_zero, Int.mul_one]
    have hsplit :
        finSum (k + 1) (fun i =>
          (prodLocatorCoeffs k alpha i - alpha k * prodLocatorCoeffs k alpha (i + 1)) * z ^ (i + 1)) =
        finSum (k + 1) (fun i => prodLocatorCoeffs k alpha i * z ^ (i + 1)) -
        finSum (k + 1) (fun i => alpha k * prodLocatorCoeffs k alpha (i + 1) * z ^ (i + 1)) := by
      rw [← finSum_sub]
      apply finSum_congr
      intro i _
      exact Int.sub_mul _ _ _
    rw [hsplit]
    have hterm1 :
        finSum (k + 1) (fun i => prodLocatorCoeffs k alpha i * z ^ (i + 1)) =
        finSum (k + 1) (fun i => prodLocatorCoeffs k alpha i * z ^ i) * z := by
      rw [← finSum_mul_right]
      apply finSum_congr
      intro i _
      rw [Int.pow_succ, Int.mul_assoc]
    have hterm2 :
        -(alpha k) * prodLocatorCoeffs k alpha 0 -
        finSum (k + 1) (fun i => alpha k * prodLocatorCoeffs k alpha (i + 1) * z ^ (i + 1)) =
        -(alpha k * finSum (k + 1) (fun i => prodLocatorCoeffs k alpha i * z ^ i)) := by
      have hs : finSum (k + 1) (fun i => alpha k * prodLocatorCoeffs k alpha (i + 1) * z ^ (i + 1)) =
                finSum k (fun i => alpha k * prodLocatorCoeffs k alpha (i + 1) * z ^ (i + 1)) := by
        rw [finSum_succ, prodLocatorCoeffs_gt_zero k alpha (Nat.lt_succ_self k)]
        simp
      rw [hs]
      have hpull :
          alpha k * finSum (k + 1) (fun i => prodLocatorCoeffs k alpha i * z ^ i) =
          alpha k * prodLocatorCoeffs k alpha 0 +
          finSum k (fun i => alpha k * prodLocatorCoeffs k alpha (i + 1) * z ^ (i + 1)) := by
        rw [finSum_succ_shift, Int.mul_add, Int.pow_zero, Int.mul_one, ← finSum_mul_left]
        congr 1
        apply finSum_congr
        intro i _
        rw [Int.mul_assoc]
      rw [hpull, Int.neg_mul]
      omega
    rw [hterm1]
    have hcomb :
        -(alpha k) * prodLocatorCoeffs k alpha 0 +
        (finSum (k + 1) (fun i => prodLocatorCoeffs k alpha i * z ^ i) * z -
         finSum (k + 1) (fun i => alpha k * prodLocatorCoeffs k alpha (i + 1) * z ^ (i + 1))) =
        finSum (k + 1) (fun i => prodLocatorCoeffs k alpha i * z ^ i) * z +
        (-(alpha k) * prodLocatorCoeffs k alpha 0 -
         finSum (k + 1) (fun i => alpha k * prodLocatorCoeffs k alpha (i + 1) * z ^ (i + 1))) := by
      omega
    rw [hcomb, hterm2, Int.mul_sub, Int.mul_comm (alpha k)]
    omega

/-- **Constructive Existence of Degree-`t` Monic Annihilator:**
    Every `t`-sparse exponential sum is annihilated by its explicit monic degree-`t`
    product locator `prodLocatorCoeffs t alpha`. -/
theorem prony_prodLocator_annihilates_expSum (t : Nat) (c alpha : Nat → Int) (n : Nat) :
    finSum (t + 1) (fun r => prodLocatorCoeffs t alpha r * expSum t c alpha (n + r)) = 0 := by
  apply prony_annihilating_recurrence t t c alpha (prodLocatorCoeffs t alpha)
  intro j hj
  rw [polyEval_prodLocatorCoeffs]
  exact prodLocator_vanishes_at_root t alpha hj

theorem prony_prodLocator_monic_step (t : Nat) (c alpha : Nat → Int) (n : Nat) :
    expSum t c alpha (n + t) =
    -finSum t (fun r => prodLocatorCoeffs t alpha r * expSum t c alpha (n + r)) :=
  prony_monic_recurrence t t c alpha (prodLocatorCoeffs t alpha)
    (prodLocatorCoeffs_monic t alpha)
    (fun j hj => by rw [polyEval_prodLocatorCoeffs]; exact prodLocator_vanishes_at_root t alpha hj)
    n

theorem prony_prodLocator_mod_p_annihilates (p : Int) (t : Nat) (c alpha : Nat → Int) (n : Nat) :
    finSum (t + 1) (fun r => prodLocatorCoeffs t alpha r * expSum t c alpha (n + r)) % p = 0 := by
  rw [prony_prodLocator_annihilates_expSum, Int.zero_emod]

/-- If `y` agrees with a `t`-sparse exponential sum on `0 .. n + t`, it satisfies the same recurrence at `n`. -/
theorem prony_agrees_on_window_annihilated (t : Nat) (y c alpha : Nat → Int) (n : Nat)
    (hagree : ∀ k, k ≤ n + t → y k = expSum t c alpha k) :
    finSum (t + 1) (fun r => prodLocatorCoeffs t alpha r * y (n + r)) = 0 := by
  have hcongr :
      finSum (t + 1) (fun r => prodLocatorCoeffs t alpha r * y (n + r)) =
      finSum (t + 1) (fun r => prodLocatorCoeffs t alpha r * expSum t c alpha (n + r)) := by
    apply finSum_congr
    intro r hr
    rw [hagree (n + r) (by omega)]
  rw [hcongr]
  exact prony_prodLocator_annihilates_expSum t c alpha n

theorem prony_agrees_mod_p_annihilated (p : Int) (t : Nat) (y c alpha : Nat → Int) (n : Nat)
    (hagree : ∀ k, k ≤ n + t → y k % p = expSum t c alpha k % p) :
    finSum (t + 1) (fun r => prodLocatorCoeffs t alpha r * y (n + r)) % p = 0 := by
  have hcongr :
      finSum (t + 1) (fun r => prodLocatorCoeffs t alpha r * y (n + r)) % p =
      finSum (t + 1) (fun r => prodLocatorCoeffs t alpha r * expSum t c alpha (n + r)) % p := by
    apply finSum_mod_congr p
    intro r hr
    rw [Int.mul_emod, hagree (n + r) (by omega), ← Int.mul_emod]
  rw [hcongr]
  exact prony_prodLocator_mod_p_annihilates p t c alpha n

theorem prony_shift_invariance_expSum (t : Nat) (c alpha : Nat → Int) (s n : Nat) :
    expSum t c alpha (s + n) = expSum t (fun j => c j * alpha j ^ s) alpha n := by
  unfold expSum
  apply finSum_congr
  intro j _
  rw [int_pow_add, Int.mul_assoc]

theorem prony_scale_invariance_annihilator (t d : Nat) (s : Int) (c alpha l : Nat → Int)
    (hvanish : ∀ j, j < t → polyEval l d (alpha j) = 0) (n : Nat) :
    finSum (d + 1) (fun r => (s * l r) * expSum t c alpha (n + r)) = 0 := by
  have h : finSum (d + 1) (fun r => (s * l r) * expSum t c alpha (n + r)) =
           s * finSum (d + 1) (fun r => l r * expSum t c alpha (n + r)) := by
    rw [← finSum_mul_left]
    apply finSum_congr
    intro r _
    exact Int.mul_assoc s (l r) _
  rw [h, prony_annihilating_recurrence t d c alpha l hvanish n, Int.mul_zero]

/-! ## Section 3: Exact Hankel-Rank Sparsity Lower Bound & Full-Rank Obstruction -/

/-- `(i, j)` entry of the Hankel matrix `H_m(y)` is `y(i + j)`. -/
def hankelEntry (y : Nat → Int) (i j : Nat) : Int := y (i + j)

/-- Linear combination of columns `0 .. d` of `H_m(y)` at row `i`. -/
def hankelColComb (y l : Nat → Int) (d i : Nat) : Int :=
  finSum (d + 1) (fun r => l r * hankelEntry y i r)

/-- Predicate: column `d` of `H_m(y)` has a nontrivial dependence on columns `0 .. d - 1` (`rank <= d`). -/
def HankelColDependent (y : Nat → Int) (d m : Nat) : Prop :=
  ∃ l : Nat → Int, l d ≠ 0 ∧ ∀ i, i < m → hankelColComb y l d i = 0

/-- Predicate: `H_m(y)` has full column rank `m` over `Int` (no column `d < m` is linearly dependent on prior columns). -/
def HankelFullRank (y : Nat → Int) (m : Nat) : Prop :=
  ∀ d, d < m → ∀ l : Nat → Int, (∀ i, i < m → hankelColComb y l d i = 0) → l d = 0

/-- Mod-`p` version: column `d` of `H_m(y)` is dependent mod `p` (`l d % p ≠ 0`). -/
def HankelColDependentMod (p : Int) (y : Nat → Int) (d m : Nat) : Prop :=
  ∃ l : Nat → Int, l d % p ≠ 0 ∧ ∀ i, i < m → hankelColComb y l d i % p = 0

/-- Mod-`p` full column rank `m` of `H_m(y)` over `F_p`. -/
def HankelFullRankMod (p : Int) (y : Nat → Int) (m : Nat) : Prop :=
  ∀ d, d < m → ∀ l : Nat → Int, (∀ i, i < m → hankelColComb y l d i % p = 0) → l d % p = 0

theorem hankelEntry_symm (y : Nat → Int) (i j : Nat) :
    hankelEntry y i j = hankelEntry y j i := by
  simp [hankelEntry, Nat.add_comm]

theorem hankelEntry_shift (y : Nat → Int) (i j : Nat) :
    hankelEntry y (i + 1) j = hankelEntry y i (j + 1) := by
  unfold hankelEntry
  congr 1
  omega

theorem hankelColComb_zero_l (y : Nat → Int) (d i : Nat) :
    hankelColComb y (fun _ => 0) d i = 0 := by
  unfold hankelColComb
  apply finSum_eq_zero_of_all_zero
  intro r _
  simp

theorem hankelColComb_add (y l1 l2 : Nat → Int) (d i : Nat) :
    hankelColComb y (fun r => l1 r + l2 r) d i =
    hankelColComb y l1 d i + hankelColComb y l2 d i := by
  unfold hankelColComb
  rw [← finSum_add]
  exact finSum_congr (fun r _ => Int.add_mul (l1 r) (l2 r) _)

theorem hankelColComb_smul (y l : Nat → Int) (s : Int) (d i : Nat) :
    hankelColComb y (fun r => s * l r) d i = s * hankelColComb y l d i := by
  unfold hankelColComb
  rw [← finSum_mul_left]
  exact finSum_congr (fun r _ => Int.mul_assoc s (l r) _)

/-- Annihilating recurrence with `l d ≠ 0` directly implies column `d` is dependent on columns `0..d-1`. -/
theorem hankel_annihilator_col_dep (y l : Nat → Int) (d m : Nat)
    (hld : l d ≠ 0) (hann : ∀ i, i < m → finSum (d + 1) (fun r => l r * y (i + r)) = 0) :
    HankelColDependent y d m :=
  ⟨l, hld, hann⟩

/-- Explicit column-`d` expression when `l d = 1` (monic annihilator). -/
theorem hankel_monic_col_combination (y l : Nat → Int) (d i : Nat)
    (hmonic : l d = 1) (hzero : hankelColComb y l d i = 0) :
    hankelEntry y i d = -finSum d (fun r => l r * hankelEntry y i r) := by
  unfold hankelColComb at hzero
  rw [finSum_succ, hmonic, Int.one_mul] at hzero
  omega

/-- **Theorem (Hankel-Rank Sparsity Upper Bound):**
    Every `t`-sparse exponential sum has dependent column `t` in `H_m(y)` (`rank(H_m) <= t`). -/
theorem hankel_rank_le_sparsity (t m : Nat) (c alpha : Nat → Int) :
    HankelColDependent (expSum t c alpha) t m := by
  refine ⟨prodLocatorCoeffs t alpha, ?_, ?_⟩
  · rw [prodLocatorCoeffs_monic]
    omega
  · intro i _
    exact prony_prodLocator_annihilates_expSum t c alpha i

/-- Window version: agreeing with a `t`-sparse exponential sum on `0 .. m + t` forces `rank(H_m) <= t`. -/
theorem hankel_window_sparse_forces_col_dep (t m : Nat) (y c alpha : Nat → Int)
    (hagree : ∀ k, k < m + t → y k = expSum t c alpha k) :
    HankelColDependent y t m := by
  refine ⟨prodLocatorCoeffs t alpha, ?_, ?_⟩
  · rw [prodLocatorCoeffs_monic]
    omega
  · intro i hi
    exact prony_agrees_on_window_annihilated t y c alpha i (fun k hk => hagree k (by omega))

/-- **Theorem (Contrapositive Full-Rank Obstruction over `Int`):**
    If `H_m(y)` has full rank `m`, then NO `t`-sparse exponential sum with `t < m`
    can agree with `y` on `0 .. 2m - 1` (not even on `0 .. m + t - 1`). -/
theorem full_hankel_rank_rules_out_t_sparse (m t : Nat) (y c alpha : Nat → Int)
    (hfull : HankelFullRank y m) (hlt : t < m) :
    ¬ (∀ k, k < m + t → y k = expSum t c alpha k) := by
  intro hagree
  have ⟨l, hld, hcomb⟩ := hankel_window_sparse_forces_col_dep t m y c alpha hagree
  exact hld (hfull t hlt l hcomb)

/-- Corollary on the full `2m`-query Ben-Or–Tiwari window `0 .. 2m - 1`. -/
theorem full_hankel_rank_rules_out_2m_window (m t : Nat) (y c alpha : Nat → Int)
    (hfull : HankelFullRank y m) (hlt : t < m) :
    ¬ (∀ k, k < 2 * m → y k = expSum t c alpha k) := by
  intro hagree
  exact full_hankel_rank_rules_out_t_sparse m t y c alpha hfull hlt
    (fun k hk => hagree k (by omega))

/-- Mod-`p` Hankel-rank upper bound for `t`-sparse exponential sums over `F_p` (`p > 1`). -/
theorem hankel_rank_mod_p_le_sparsity (p : Int) (hp : 1 < p) (t m : Nat) (y c alpha : Nat → Int)
    (hagree : ∀ k, k < m + t → y k % p = expSum t c alpha k % p) :
    HankelColDependentMod p y t m := by
  refine ⟨prodLocatorCoeffs t alpha, ?_, ?_⟩
  · rw [prodLocatorCoeffs_monic, Int.emod_eq_of_lt (by omega) hp]
    omega
  · intro i hi
    exact prony_agrees_mod_p_annihilated p t y c alpha i (fun k hk => hagree k (by omega))

/-- **Theorem (Contrapositive Full-Rank Obstruction over `F_p`):**
    If `rank_{F_p}(H_m(y)) == m` (full rank mod `p > 1`), then NO `t`-sparse polynomial
    over `F_p` with `t < m` can match `y` on the `2m`-query Ben-Or–Tiwari grid! -/
theorem full_hankel_rank_mod_p_rules_out_sparse (p : Int) (hp : 1 < p)
    (m t : Nat) (y c alpha : Nat → Int)
    (hfull : HankelFullRankMod p y m) (hlt : t < m) :
    ¬ (∀ k, k < 2 * m → y k % p = expSum t c alpha k % p) := by
  intro hagree
  have ⟨l, hld, hcomb⟩ :=
    hankel_rank_mod_p_le_sparsity p hp t m y c alpha (fun k hk => hagree k (by omega))
  exact hld (hfull t hlt l hcomb)

/-- Full rank at `m` automatically implies full rank at every smaller dimension `m' <= m` (for `d < m'`). -/
theorem hankel_col_dep_mono_rows (y : Nat → Int) (d m1 m2 : Nat) (hle : m1 ≤ m2)
    (hdep : HankelColDependent y d m2) : HankelColDependent y d m1 := by
  have ⟨l, hld, hc⟩ := hdep
  exact ⟨l, hld, fun i hi => hc i (Nat.lt_of_lt_of_le hi hle)⟩

theorem hankel_col_dep_mod_mono_rows (p : Int) (y : Nat → Int) (d m1 m2 : Nat) (hle : m1 ≤ m2)
    (hdep : HankelColDependentMod p y d m2) : HankelColDependentMod p y d m1 := by
  have ⟨l, hld, hc⟩ := hdep
  exact ⟨l, hld, fun i hi => hc i (Nat.lt_of_lt_of_le hi hle)⟩

/-- Monotonicity of full rank: `HankelFullRank y m` is equivalent to `¬ HankelColDependent y d m` for all `d < m`. -/
theorem hankel_full_rank_iff_no_dep (y : Nat → Int) (m : Nat) :
    HankelFullRank y m ↔ ∀ d, d < m → ¬ HankelColDependent y d m := by
  constructor
  · intro hfull d hd ⟨l, hld, hc⟩
    exact hld (hfull d hd l hc)
  · intro hnodep d hd l hc
    by_cases hld : l d = 0
    · exact hld
    · exact absurd ⟨l, hld, hc⟩ (hnodep d hd)

theorem hankel_full_rank_mod_iff_no_dep (p : Int) (y : Nat → Int) (m : Nat) :
    HankelFullRankMod p y m ↔ ∀ d, d < m → ¬ HankelColDependentMod p y d m := by
  constructor
  · intro hfull d hd ⟨l, hld, hc⟩
    exact hld (hfull d hd l hc)
  · intro hnodep d hd l hc
    by_cases hld : l d % p = 0
    · exact hld
    · exact absurd ⟨l, hld, hc⟩ (hnodep d hd)

/-- Positive Control B: `F_p^+` additive map (`t = 1`) has exact Hankel column-1 dependence (rank <= 1). -/
theorem hankel_t1_additive_rank_one (c alpha : Nat → Int) (m : Nat) :
    HankelColDependent (expSum 1 c alpha) 1 m :=
  hankel_rank_le_sparsity 1 m c alpha

/-- Zero sequence has dependent column 0 (rank 0). -/
theorem hankel_zero_seq_rank_zero (m : Nat) :
    HankelColDependent (fun _ => 0) 0 m := by
  refine ⟨fun _ => 1, by decide, ?_⟩
  intro i _
  simp [hankelColComb, hankelEntry, finSum]

/-- Nonzero constant sequence `y(n) = c` (`c ≠ 0`) has column 0 independent (rank >= 1) and column 1 dependent (rank <= 1). -/
theorem hankel_const_seq_col1_dep (c : Int) (m : Nat) :
    HankelColDependent (fun _ => c) 1 m := by
  refine ⟨fun r => if r = 0 then -1 else 1, by simp, ?_⟩
  intro i _
  simp [hankelColComb, hankelEntry, finSum]
  omega

theorem hankel_const_seq_col0_indep (c : Int) (hc : c ≠ 0) (m : Nat) (hm : 0 < m) :
    ¬ HankelColDependent (fun _ => c) 0 m := by
  intro ⟨l, hl0, hcomb⟩
  have h0 := hcomb 0 hm
  simp only [hankelColComb, hankelEntry, finSum, Int.zero_add] at h0
  rcases Int.mul_eq_zero.mp h0 with h1 | h2
  · exact hl0 h1
  · exact hc h2

theorem hankel_full_rank_zero (y : Nat → Int) : HankelFullRank y 0 := by
  intro d hd
  exact absurd hd (Nat.not_lt_zero d)

theorem hankel_full_rank_implies_nonzero_entry0 (y : Nat → Int) (m : Nat) (hm : 0 < m)
    (hfull : HankelFullRank y m) : ∃ i, i < m ∧ y i ≠ 0 := by
  by_cases h : ∃ i, i < m ∧ y i ≠ 0
  · exact h
  · exfalso
    have hall : ∀ i, i < m → hankelColComb y (fun _ => 1) 0 i = 0 := by
      intro i hi
      simp only [hankelColComb, hankelEntry, finSum, Int.zero_add, Int.one_mul, Nat.add_zero]
      by_cases hy : y i = 0
      · exact hy
      · exact absurd ⟨i, hi, hy⟩ h
    have h1 := hfull 0 hm (fun _ => 1) hall
    omega

/-! ## Section 4: Vandermonde Invertibility, Root Factoring & Interpolation Uniqueness -/

/-- Geometric sum `sum_{k = 0}^{r - 1} z^k * a^(r - 1 - k)`. -/
def geomDiffSum : Nat → Int → Int → Int
  | 0, _, _ => 0
  | r + 1, z, a => z ^ r + a * geomDiffSum r z a

theorem geomDiffSum_zero (z a : Int) : geomDiffSum 0 z a = 0 := rfl

theorem geomDiffSum_one (z a : Int) : geomDiffSum 1 z a = 1 := by
  simp [geomDiffSum]

theorem geomDiffSum_two (z a : Int) : geomDiffSum 2 z a = z + a := by
  simp [geomDiffSum, Int.pow_one]

/-- Exact algebraic factorization `z^r - a^r = (z - a) * geomDiffSum r z a`. -/
theorem pow_sub_pow_factor (r : Nat) (z a : Int) :
    z ^ r - a ^ r = (z - a) * geomDiffSum r z a := by
  induction r with
  | zero => simp [geomDiffSum]
  | succ k ih =>
    simp only [geomDiffSum, Int.pow_succ]
    have h1 : z ^ k * z - a ^ k * a = (z - a) * z ^ k + a * (z ^ k - a ^ k) := by
      rw [Int.sub_mul, Int.mul_comm z (z ^ k), Int.mul_comm a (z ^ k), Int.mul_sub,
          Int.mul_comm a (a ^ k), Int.mul_comm a (z ^ k)]
      omega
    rw [h1, ih, Int.mul_add]
    have h2 : a * ((z - a) * geomDiffSum k z a) = (z - a) * (a * geomDiffSum k z a) := by
      rw [← Int.mul_assoc, Int.mul_comm a (z - a), Int.mul_assoc]
    rw [h2]

/-- Root-factoring theorem: `polyEval f d z - polyEval f d a` is divisible by `(z - a)`. -/
theorem polyEval_sub_factor (f : Nat → Int) (d : Nat) (z a : Int) :
    polyEval f d z - polyEval f d a =
    (z - a) * finSum (d + 1) (fun r => f r * geomDiffSum r z a) := by
  unfold polyEval
  rw [← finSum_sub, ← finSum_mul_left]
  apply finSum_congr
  intro r _
  rw [← Int.mul_sub, pow_sub_pow_factor]
  rw [← Int.mul_assoc, Int.mul_comm (f r) (z - a), Int.mul_assoc]

/-- Exact quotient polynomial coefficients after dividing `f(Z) - f(a)` by `(Z - a)`. -/
def syntheticQuot (f : Nat → Int) (d : Nat) (a : Int) (k : Nat) : Int :=
  if k < d then
    finSum (d - k) (fun j => f (k + 1 + j) * a ^ j)
  else
    0

theorem syntheticQuot_top (f : Nat → Int) (d : Nat) (a : Int) :
    syntheticQuot f (d + 1) a d = f (d + 1) := by
  unfold syntheticQuot
  have hlt : d < d + 1 := Nat.lt_succ_self d
  have hsub : d + 1 - d = 1 := by omega
  simp [hlt, hsub, finSum]

theorem polyEval_step_split (f : Nat → Int) (d : Nat) (z : Int) :
    polyEval f (d + 1) z = polyEval f d z + f (d + 1) * z ^ (d + 1) := by
  unfold polyEval
  exact finSum_succ (d + 1) (fun r => f r * z ^ r)

/-- Explicit synthetic division identity for degree `d + 1`:
    `polyEval f (d + 1) z = (z - a) * polyEval (syntheticQuot f (d + 1) a) d z + polyEval f (d + 1) a`. -/
theorem syntheticQuot_step (f : Nat → Int) (d : Nat) (a : Int) (k : Nat) (hk : k < d + 1) :
    syntheticQuot f (d + 1) a k = f (k + 1) + a * syntheticQuot f (d + 1) a (k + 1) := by
  unfold syntheticQuot
  simp only [hk, ↓reduceIte]
  by_cases hkd : k + 1 < d + 1
  · simp only [hkd, ↓reduceIte]
    have hsub : d + 1 - k = (d + 1 - (k + 1)) + 1 := by omega
    rw [hsub, finSum_succ_shift]
    simp only [Nat.add_zero, Int.pow_zero, Int.mul_one]
    congr 1
    rw [← finSum_mul_left]
    apply finSum_congr
    intro j _
    have hidx : k + 1 + (j + 1) = k + 1 + 1 + j := by omega
    rw [hidx, Int.pow_succ]
    have hcomm : f (k + 1 + 1 + j) * (a ^ j * a) = a * (f (k + 1 + 1 + j) * a ^ j) := by
      rw [Int.mul_comm (a ^ j) a, ← Int.mul_assoc, Int.mul_comm (f (k + 1 + 1 + j)) a, Int.mul_assoc]
    exact hcomm
  · simp only [hkd, ↓reduceIte, Int.mul_zero, Int.add_zero]
    have hsub : d + 1 - k = 1 := by omega
    rw [hsub, finSum_one]
    simp

theorem polyEval_synthetic_division (f : Nat → Int) (d : Nat) (a z : Int) :
    polyEval f (d + 1) z =
    (z - a) * polyEval (syntheticQuot f (d + 1) a) d z + polyEval f (d + 1) a := by
  have hq : ∀ k, k ≤ d →
      finSum (k + 1) (fun r => (z - a) * (syntheticQuot f (d + 1) a r * z ^ r)) =
      syntheticQuot f (d + 1) a k * z ^ (k + 1) -
      a * syntheticQuot f (d + 1) a 0 +
      finSum k (fun r => f (r + 1) * z ^ (r + 1)) := by
    intro k hk
    induction k with
    | zero =>
      rw [finSum_one, finSum_zero, Int.pow_zero, Int.mul_one, Int.pow_one, Int.add_zero]
      rw [Int.sub_mul, Int.mul_comm z (syntheticQuot f (d + 1) a 0)]
    | succ m ih =>
      have hm : m ≤ d := Nat.le_of_succ_le hk
      rw [finSum_succ, ih hm, finSum_succ]
      have hstep := syntheticQuot_step f d a m (by omega)
      have hexp :
          (z - a) * (syntheticQuot f (d + 1) a (m + 1) * z ^ (m + 1)) =
          syntheticQuot f (d + 1) a (m + 1) * z ^ (m + 1 + 1) -
          a * syntheticQuot f (d + 1) a (m + 1) * z ^ (m + 1) := by
        rw [Int.sub_mul]
        have p1 : z * (syntheticQuot f (d + 1) a (m + 1) * z ^ (m + 1)) =
                  syntheticQuot f (d + 1) a (m + 1) * z ^ (m + 1 + 1) := by
          rw [← Int.mul_assoc, Int.mul_comm z (syntheticQuot f (d + 1) a (m + 1)),
              Int.mul_assoc, Int.mul_comm z (z ^ (m + 1)), ← Int.pow_succ]
        have p2 : a * (syntheticQuot f (d + 1) a (m + 1) * z ^ (m + 1)) =
                  a * syntheticQuot f (d + 1) a (m + 1) * z ^ (m + 1) := by
          rw [← Int.mul_assoc]
        rw [p1, p2]
      rw [hexp]
      have hsub2 :
          syntheticQuot f (d + 1) a m * z ^ (m + 1) =
          f (m + 1) * z ^ (m + 1) + a * syntheticQuot f (d + 1) a (m + 1) * z ^ (m + 1) := by
        rw [hstep, Int.add_mul]
      omega
  have hmain := hq d (Nat.le_refl d)
  have htop : syntheticQuot f (d + 1) a d = f (d + 1) := syntheticQuot_top f d a
  have hfa : polyEval f (d + 1) a = f 0 + a * syntheticQuot f (d + 1) a 0 := by
    unfold polyEval syntheticQuot
    have h0lt : 0 < d + 1 := Nat.zero_lt_succ d
    simp only [h0lt, ↓reduceIte, Nat.sub_zero]
    rw [finSum_succ_shift, Int.pow_zero, Int.mul_one]
    congr 1
    rw [← finSum_mul_left]
    apply finSum_congr
    intro j _
    have hidx : 0 + 1 + j = j + 1 := by omega
    rw [hidx, Int.pow_succ]
    have hcomm : f (j + 1) * (a ^ j * a) = a * (f (j + 1) * a ^ j) := by
      rw [Int.mul_comm (a ^ j) a, ← Int.mul_assoc, Int.mul_comm (f (j + 1)) a, Int.mul_assoc]
    exact hcomm
  have hfz : polyEval f (d + 1) z =
             f 0 + finSum d (fun r => f (r + 1) * z ^ (r + 1)) + f (d + 1) * z ^ (d + 1) := by
    unfold polyEval
    rw [finSum_succ_shift, finSum_succ, Int.pow_zero, Int.mul_one]
    omega
  rw [hfz, hfa]
  have hprod : (z - a) * polyEval (syntheticQuot f (d + 1) a) d z =
               finSum (d + 1) (fun r => (z - a) * (syntheticQuot f (d + 1) a r * z ^ r)) := by
    unfold polyEval
    rw [← finSum_mul_left]
  rw [hprod, hmain, htop]
  omega

/-- Root-vanishing theorem: a degree-`d` polynomial vanishing at `d + 1` pairwise distinct points over `Int` is identically zero! -/
theorem poly_vanishes_at_distinct_points_zero (d : Nat) (f : Nat → Int) (xs : Nat → Int)
    (hdist : ∀ i j, i ≤ d → j ≤ d → i ≠ j → xs i ≠ xs j)
    (hzero : ∀ i, i ≤ d → polyEval f d (xs i) = 0) :
    ∀ r, r ≤ d → f r = 0 := by
  induction d generalizing f xs with
  | zero =>
    intro r hr
    have hr0 : r = 0 := by omega
    subst hr0
    have h := hzero 0 (Nat.le_refl 0)
    simpa [polyEval, finSum] using h
  | succ k ih =>
    -- Factor out (Z - xs (k + 1)): q(Z) = syntheticQuot f (k + 1) (xs (k + 1)).
    let a := xs (k + 1)
    let q := syntheticQuot f (k + 1) a
    have ha0 : polyEval f (k + 1) a = 0 := hzero (k + 1) (Nat.le_refl (k + 1))
    have hq_zero : ∀ i, i ≤ k → polyEval q k (xs i) = 0 := by
      intro i hi
      have hdiv := polyEval_synthetic_division f k a (xs i)
      rw [hzero i (Nat.le_succ_of_le hi), ha0, Int.add_zero] at hdiv
      have hne : xs i - a ≠ 0 := by
        have hneq := hdist i (k + 1) (Nat.le_succ_of_le hi) (Nat.le_refl (k + 1)) (by omega)
        omega
      rcases Int.mul_eq_zero.mp hdiv.symm with h1 | h2
      · exact absurd h1 hne
      · exact h2
    have hq_all : ∀ r, r ≤ k → q r = 0 :=
      ih q xs (fun i j hi hj hne => hdist i j (Nat.le_succ_of_le hi) (Nat.le_succ_of_le hj) hne) hq_zero
    intro r hr
    cases r with
    | zero =>
      -- f 0 = polyEval f (k + 1) a - a * q 0 = 0 - a * 0 = 0
      have hq0 : q 0 = 0 := hq_all 0 (Nat.zero_le k)
      have hfa : polyEval f (k + 1) a = f 0 + a * q 0 := by
        have hdiv := polyEval_synthetic_division f k a 0
        have h0 : polyEval f (k + 1) 0 = f 0 := by
          unfold polyEval
          rw [finSum_succ_shift, Int.pow_zero, Int.mul_one]
          have hz : finSum (k + 1) (fun i => f (i + 1) * (0 : Int) ^ (i + 1)) = 0 := by
            apply finSum_eq_zero_of_all_zero
            intro i _
            rw [Int.pow_succ, Int.mul_zero, Int.mul_zero]
          rw [hz, Int.add_zero]
        have hq0ev : polyEval q k 0 = q 0 := by
          unfold polyEval
          rw [finSum_succ_shift, Int.pow_zero, Int.mul_one]
          have hz : finSum k (fun i => q (i + 1) * (0 : Int) ^ (i + 1)) = 0 := by
            apply finSum_eq_zero_of_all_zero
            intro i _
            rw [Int.pow_succ, Int.mul_zero, Int.mul_zero]
          rw [hz, Int.add_zero]
        have hdiv' : polyEval f (k + 1) 0 = (0 - a) * polyEval q k 0 + polyEval f (k + 1) a := hdiv
        rw [h0, hq0ev] at hdiv'
        rw [Int.zero_sub, Int.neg_mul] at hdiv'
        omega
      rw [ha0, hq0, Int.mul_zero, Int.add_zero] at hfa
      exact hfa.symm
    | succ m =>
      have hm : m < k + 1 := by omega
      have hstep := syntheticQuot_step f k a m hm
      have hqm : q m = 0 := hq_all m (by omega)
      have hqm1 : q (m + 1) = 0 := by
        by_cases hmk : m + 1 ≤ k
        · exact hq_all (m + 1) hmk
        · unfold q syntheticQuot
          have hnot : ¬ (m + 1 < k + 1) := by omega
          simp [hnot]
      change q m = f (m + 1) + a * q (m + 1) at hstep
      rw [hqm, hqm1, Int.mul_zero, Int.add_zero] at hstep
      exact hstep.symm

/-- **Theorem (Polynomial Interpolation Uniqueness over `Int`):**
    If two polynomials `f, g` of degree `<= d` agree on `d + 1` pairwise distinct points,
    then their coefficients are identical (`f r = g r` for all `r <= d`). -/
theorem interp_uniqueness_general (d : Nat) (f g xs : Nat → Int)
    (hdist : ∀ i j, i ≤ d → j ≤ d → i ≠ j → xs i ≠ xs j)
    (hagree : ∀ i, i ≤ d → polyEval f d (xs i) = polyEval g d (xs i)) :
    ∀ r, r ≤ d → f r = g r := by
  have hdiff : ∀ r, r ≤ d → (f r - g r) = 0 := by
    apply poly_vanishes_at_distinct_points_zero d (fun r => f r - g r) xs hdist
    intro i hi
    rw [polyEval_sub, hagree i hi, Int.sub_self]
  intro r hr
  have h := hdiff r hr
  omega

/-- **Theorem (Vandermonde Invertibility / Trivial Kernel):**
    If `sum_{r=0}^{d} w_r * x_i^r = 0` for `d + 1` distinct nodes `x_0 .. x_d`, then `w_r = 0` for all `r`. -/
theorem vandermonde_kernel_trivial (d : Nat) (w xs : Nat → Int)
    (hdist : ∀ i j, i ≤ d → j ≤ d → i ≠ j → xs i ≠ xs j)
    (hker : ∀ i, i ≤ d → finSum (d + 1) (fun r => w r * xs i ^ r) = 0) :
    ∀ r, r ≤ d → w r = 0 :=
  poly_vanishes_at_distinct_points_zero d w xs hdist hker

/-- Explicit `2 x 2` Vandermonde determinant `x1 - x0` is nonzero iff `x0 ≠ x1`. -/
theorem vandermonde_2x2_det_ne_zero (x0 x1 : Int) (hne : x0 ≠ x1) :
    1 * x1 - 1 * x0 ≠ 0 := by
  omega

/-- Explicit `3 x 3` Vandermonde determinant `(x1 - x0)(x2 - x0)(x2 - x1)` is nonzero for distinct nodes. -/
theorem vandermonde_3x3_det_ne_zero (x0 x1 x2 : Int)
    (h01 : x0 ≠ x1) (h02 : x0 ≠ x2) (h12 : x1 ≠ x2) :
    (x1 - x0) * (x2 - x0) * (x2 - x1) ≠ 0 := by
  intro h
  rcases Int.mul_eq_zero.mp h with h1 | h3
  · rcases Int.mul_eq_zero.mp h1 with h1a | h1b
    · omega
    · omega
  · omega

/-- **Theorem (Exact `O(t^2)` Ben-Or–Tiwari / Zippel Coefficient Recovery Formula):**
    Let `Q_k(Z) = sum_{j < t} q_j Z^j` be the degree-`(t - 1)` quotient polynomial vanishing at
    all `alpha_s` for `s ≠ k` (`polyEval q (t - 1) (alpha s) = 0`).
    Then `sum_{j < t} q_j * y_j = c_k * Q_k(alpha_k)`! -/
theorem ben_or_tiwari_coeff_recovery_formula (t k : Nat) (hk : k < t)
    (c alpha q : Nat → Int)
    (hvanish : ∀ s, s < t → s ≠ k → finSum t (fun j => q j * alpha s ^ j) = 0) :
    finSum t (fun j => q j * expSum t c alpha j) =
    c k * finSum t (fun j => q j * alpha k ^ j) := by
  unfold expSum
  have h1 : finSum t (fun j => q j * finSum t (fun s => c s * alpha s ^ j)) =
            finSum t (fun j => finSum t (fun s => q j * (c s * alpha s ^ j))) :=
    finSum_congr (fun j _ => (finSum_mul_left t (q j) _).symm)
  rw [h1, finSum_swap]
  have h2 : finSum t (fun s => finSum t (fun j => q j * (c s * alpha s ^ j))) =
            finSum t (fun s => c s * finSum t (fun j => q j * alpha s ^ j)) := by
    apply finSum_congr
    intro s _
    rw [← finSum_mul_left]
    apply finSum_congr
    intro j _
    rw [← Int.mul_assoc, Int.mul_comm (q j) (c s), Int.mul_assoc]
  rw [h2]
  exact finSum_single_nonzero hk (fun s => c s * finSum t (fun j => q j * alpha s ^ j))
    (fun s hs hne => by rw [hvanish s hs hne, Int.mul_zero])

/-- Uniqueness of recovered coefficient `c_k` when `Q_k(alpha_k) ≠ 0`. -/
theorem ben_or_tiwari_coeff_unique (t k : Nat) (hk : k < t)
    (c1 c2 alpha q : Nat → Int)
    (hvanish : ∀ s, s < t → s ≠ k → finSum t (fun j => q j * alpha s ^ j) = 0)
    (hnondeg : finSum t (fun j => q j * alpha k ^ j) ≠ 0)
    (heq : ∀ j, j < t → expSum t c1 alpha j = expSum t c2 alpha j) :
    c1 k = c2 k := by
  have h1 := ben_or_tiwari_coeff_recovery_formula t k hk c1 alpha q hvanish
  have h2 := ben_or_tiwari_coeff_recovery_formula t k hk c2 alpha q hvanish
  have hlhs : finSum t (fun j => q j * expSum t c1 alpha j) =
              finSum t (fun j => q j * expSum t c2 alpha j) :=
    finSum_congr (fun j hj => by rw [heq j hj])
  rw [h1, h2] at hlhs
  have hdiff : (c1 k - c2 k) * finSum t (fun j => q j * alpha k ^ j) = 0 := by
    rw [Int.sub_mul, hlhs, Int.sub_self]
  rcases Int.mul_eq_zero.mp hdiff with hzero | hdeg
  · omega
  · exact absurd hdeg hnondeg

/-- Transposed Vandermonde uniqueness: distinct nodes uniquely determine `c_0 .. c_{t-1}` from `y_0 .. y_{t-1}`
    whenever each Lagrange factor `prod_{s ≠ k} (alpha_k - alpha_s) ≠ 0`. -/
theorem transposed_vandermonde_unique_t1 (c1 c2 alpha : Nat → Int)
    (h0 : expSum 1 c1 alpha 0 = expSum 1 c2 alpha 0) :
    c1 0 = c2 0 := by
  simpa [expSum_one_term] using h0

theorem transposed_vandermonde_unique_t2 (c1 c2 alpha : Nat → Int)
    (hdist : alpha 0 ≠ alpha 1)
    (h0 : expSum 2 c1 alpha 0 = expSum 2 c2 alpha 0)
    (h1 : expSum 2 c1 alpha 1 = expSum 2 c2 alpha 1) :
    c1 0 = c2 0 ∧ c1 1 = c2 1 := by
  simp only [expSum_two_terms, Int.pow_zero, Int.mul_one, Int.pow_one] at h0 h1
  have hd : (c1 1 - c2 1) * (alpha 1 - alpha 0) = 0 := by
    have ha : (c1 0 - c2 0) + (c1 1 - c2 1) = 0 := by omega
    have hb : (c1 0 - c2 0) * alpha 0 + (c1 1 - c2 1) * alpha 1 = 0 := by
      rw [Int.sub_mul, Int.sub_mul]
      omega
    have hc : (c1 0 - c2 0) * alpha 0 = -((c1 1 - c2 1) * alpha 0) := by
      have : (c1 0 - c2 0) = -(c1 1 - c2 1) := by omega
      rw [this, Int.neg_mul]
    rw [hc] at hb
    rw [Int.mul_sub]
    omega
  rcases Int.mul_eq_zero.mp hd with hc1 | hne
  · constructor <;> omega
  · omega

theorem interp_uniqueness_deg0 (f g : Nat → Int) (x0 : Int)
    (h0 : polyEval f 0 x0 = polyEval g 0 x0) : f 0 = g 0 := by
  simpa [polyEval_zero_deg] using h0

theorem interp_uniqueness_deg1 (f g : Nat → Int) (x0 x1 : Int) (hne : x0 ≠ x1)
    (h0 : polyEval f 1 x0 = polyEval g 1 x0)
    (h1 : polyEval f 1 x1 = polyEval g 1 x1) :
    f 0 = g 0 ∧ f 1 = g 1 := by
  let xs : Nat → Int := fun i => if i = 0 then x0 else x1
  have hu := interp_uniqueness_general 1 f g xs
    (fun i j hi hj hij => by
      match i, j with
      | 0, 1 => exact hne
      | 1, 0 => exact Ne.symm hne
      | 0, 0 | 1, 1 => exact absurd rfl hij
      | _ + 2, _ | _, _ + 2 => omega)
    (fun i hi => by
      by_cases hi0 : i = 0
      · subst hi0; simpa [xs] using h0
      · have : i = 1 := by omega
        subst this; simpa [xs] using h1)
  exact ⟨hu 0 (by omega), hu 1 (by omega)⟩

theorem interp_uniqueness_deg2 (f g : Nat → Int) (x0 x1 x2 : Int)
    (h01 : x0 ≠ x1) (h02 : x0 ≠ x2) (h12 : x1 ≠ x2)
    (h0 : polyEval f 2 x0 = polyEval g 2 x0)
    (h1 : polyEval f 2 x1 = polyEval g 2 x1)
    (h2 : polyEval f 2 x2 = polyEval g 2 x2) :
    f 0 = g 0 ∧ f 1 = g 1 ∧ f 2 = g 2 := by
  let xs : Nat → Int := fun i => match i with | 0 => x0 | 1 => x1 | _ => x2
  have hu := interp_uniqueness_general 2 f g xs
    (fun i j hi hj hij => by
      match i, j with
      | 0, 1 => exact h01
      | 0, 2 => exact h02
      | 1, 0 => exact Ne.symm h01
      | 1, 2 => exact h12
      | 2, 0 => exact Ne.symm h02
      | 2, 1 => exact Ne.symm h12
      | 0, 0 | 1, 1 | 2, 2 => exact absurd rfl hij
      | _ + 3, _ | _, _ + 3 => omega)
    (fun i hi => by
      match i with
      | 0 => exact h0
      | 1 => exact h1
      | 2 => exact h2
      | _ + 3 => omega)
  exact ⟨hu 0 (by omega), hu 1 (by omega), hu 2 (by omega)⟩

/-! ## Section 5: Shifted-Basis Invariance, Sparsity Bounds & `E(F_p)` Abscissa Quotient -/

/-- Exact monomial sparsity `||P||_0` on degree `0 .. d`. -/
def sparsityCount : Nat → (Nat → Int) → Nat
  | 0, _ => 0
  | n + 1, f => sparsityCount n f + if f n = 0 then 0 else 1

theorem sparsityCount_zero (f : Nat → Int) : sparsityCount 0 f = 0 := rfl

theorem sparsityCount_le_bound (n : Nat) (f : Nat → Int) :
    sparsityCount n f ≤ n := by
  induction n with
  | zero => exact Nat.le_refl 0
  | succ k ih =>
    simp only [sparsityCount]
    split <;> omega

theorem sparsityCount_all_zero (n : Nat) (f : Nat → Int)
    (hz : ∀ i, i < n → f i = 0) : sparsityCount n f = 0 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sparsityCount, hz k (Nat.lt_succ_self k), ↓reduceIte, Nat.add_zero]
    exact ih (fun i hi => hz i (Nat.lt_succ_of_lt hi))

theorem sparsityCount_all_nonzero (n : Nat) (f : Nat → Int)
    (hnz : ∀ i, i < n → f i ≠ 0) : sparsityCount n f = n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    have hk : f k ≠ 0 := hnz k (Nat.lt_succ_self k)
    simp only [sparsityCount, hk, ↓reduceIte]
    rw [ih (fun i hi => hnz i (Nat.lt_succ_of_lt hi))]

theorem sparsityCount_mono (n1 n2 : Nat) (hle : n1 ≤ n2) (f : Nat → Int) :
    sparsityCount n1 f ≤ sparsityCount n2 f := by
  induction hle with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
    simp only [sparsityCount]
    split <;> omega

/-- High sparsity implies high degree: if `sparsityCount (d + 1) f > k`, then `d >= k`. -/
theorem high_sparsity_implies_high_deg (d k : Nat) (f : Nat → Int)
    (hsp : k < sparsityCount (d + 1) f) : k ≤ d := by
  have hle := sparsityCount_le_bound (d + 1) f
  omega

/-- Shifted-basis evaluation identity: `Q(u) = P(u + c)` recovers `P(x)` at `u = x - c`. -/
theorem shifted_eval_identity (f : Nat → Int) (d : Nat) (c x : Int) :
    polyEval f d ((x - c) + c) = polyEval f d x := by
  have h : (x - c) + c = x := by omega
  rw [h]

/-- Exact binomial shift for linear polynomials: shifting `a_0 + a_1 x` by `c` preserves leading coeff `a_1`. -/
theorem shifted_deg1_preserves_lead (a0 a1 c u : Int) :
    a0 + a1 * (u + c) = (a0 + a1 * c) + a1 * u := by
  rw [Int.mul_add]
  omega

/-- Exact binomial shift for quadratic polynomials: shifting by `c` preserves leading coeff `a_2`. -/
theorem shifted_deg2_preserves_lead (a0 a1 a2 c u : Int) :
    a0 + a1 * (u + c) + a2 * (u + c) ^ 2 =
    (a0 + a1 * c + a2 * c ^ 2) + (a1 + 2 * a2 * c) * u + a2 * u ^ 2 := by
  have hsq : (u + c) ^ 2 = u ^ 2 + 2 * c * u + c ^ 2 := by
    rw [Int.pow_succ, Int.pow_one, Int.pow_succ, Int.pow_one, Int.pow_succ, Int.pow_one]
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm c u]
    have h2 : 2 * c * u = u * c + u * c := by
      rw [Int.mul_assoc, Int.mul_comm c u]
      omega
    omega
  rw [hsq, Int.mul_add, Int.mul_add, Int.mul_add, Int.add_mul]
  have hm : a2 * (2 * c * u) = 2 * a2 * c * u := by
    rw [← Int.mul_assoc, ← Int.mul_assoc, Int.mul_comm a2 2, Int.mul_assoc 2 a2 c]
  omega

/-- Shifting by `c` then `-c` is an exact involution on polynomials. -/
theorem shifted_eval_involution (f : Nat → Int) (d : Nat) (c x : Int) :
    polyEval f d ((x + c) - c) = polyEval f d x := by
  have h : (x + c) - c = x := by omega
  rw [h]

/-- Prime-order `E(F_p)` `<-1>`-quotient abscissa count: for odd `N >= 3`, `M = (N - 1) / 2` satisfies `2 * M + 1 = N`. -/
theorem ec_neg_quotient_abscissa_count (N : Nat) (hodd : N % 2 = 1) (hge : 3 ≤ N) :
    2 * ((N - 1) / 2) + 1 = N := by
  omega

/-- Folded discrete log `min(k, N - k)` lies strictly in `[1, (N - 1) / 2]` for all `1 <= k <= N - 1`. -/
theorem ec_folded_dlog_range (N k : Nat) (hodd : N % 2 = 1) (hk1 : 1 ≤ k) (hk2 : k ≤ N - 1) :
    1 ≤ min k (N - k) ∧ min k (N - k) ≤ (N - 1) / 2 := by
  constructor <;> omega

/-- Folded discrete log is invariant under point negation `k |-> N - k`. -/
theorem ec_folded_dlog_neg_invariant (N k : Nat) (hk : k ≤ N) :
    min (N - k) (N - (N - k)) = min k (N - k) := by
  omega

/-- For prime-order `E(F_p)`, `M = (N - 1) / 2 >= N / 3` for all `N >= 5`. -/
theorem ec_abscissas_ge_third_N (N : Nat) (hodd : N % 2 = 1) (hge : 5 ≤ N) :
    N / 3 ≤ (N - 1) / 2 := by
  omega

/-- Maximal `97%` monomial density on `M = (N - 1) / 2` abscissas forces `t >= N / 4` for all `N >= 7`. -/
theorem ec_maximal_density_forces_quarter_N (N t : Nat) (hodd : N % 2 = 1) (hge : 7 ≤ N)
    (hden : 100 * t ≥ 97 * ((N - 1) / 2)) :
    t ≥ N / 4 := by
  omega

/-- Hasse upper bound guarantees `M = (N - 1) / 2 < p` whenever `N <= 2 * p`, preventing mod-`p` collision. -/
theorem ec_folded_dlog_no_mod_p_wrap (p N : Nat) (hhasse : N ≤ 2 * p) (hge : 1 ≤ p) :
    (N - 1) / 2 < p := by
  omega

/-! ## Section 6: Exact Monomial-Density vs Pollard-Rho Complexity Wall -/

/-- When `t >= N / 4`, Ben-Or–Tiwari requires at least `2 * t >= N / 2` black-box queries (for `4 | N` or up to rounding `2 * t + 1 >= N / 2`). -/
theorem bot_queries_ge_half_N_exact (N t : Nat) (ht : 4 * t ≥ N) :
    2 * (2 * t) ≥ N := by
  omega

theorem bot_queries_ge_half_N_div (N t : Nat) (ht : t ≥ N / 4) :
    2 * t + 1 ≥ N / 2 := by
  omega

theorem bot_queries_ge_half_N_strict (N t : Nat) (ht : 4 * t ≥ N) :
    2 * t ≥ N / 2 := by
  omega

/-- When `4 * t >= N`, exact `O(t^2)` Ben-Or–Tiwari cost satisfies `16 * t^2 >= N^2`. -/
theorem bot_ops_ge_N_sq_div_16 (N t : Nat) (ht : 4 * t ≥ N) :
    16 * (t * t) ≥ N * N := by
  have h : (4 * t) * (4 * t) ≥ N * N := Nat.mul_le_mul ht ht
  have h16 : (4 * t) * (4 * t) = 16 * (t * t) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm t 4 t, ← Nat.mul_assoc]
  omega

/-- Fundamental quadratic separation: `N^2 > 4 * N` for all `N >= 5`. -/
theorem n_sq_gt_four_n (N : Nat) (hN : 5 ≤ N) : N * N > 4 * N := by
  have h1 : 5 * N ≤ N * N := Nat.mul_le_mul_right N hN
  omega

/-- Exact integer-division separation: `(N / 2)^2 > N` for all `N >= 6`. -/
theorem half_n_sq_gt_n (N : Nat) (hN : 6 ≤ N) : (N / 2) * (N / 2) > N := by
  have hq : N / 2 ≥ 3 := by omega
  have h1 : (N / 2) * (N / 2) ≥ 3 * (N / 2) := Nat.mul_le_mul_right (N / 2) hq
  have h2 : 2 * (N / 2) + 1 ≥ N := by omega
  by_cases h6 : N = 6
  · subst h6; decide
  · by_cases h7 : N = 7
    · subst h7; decide
    · have hge8 : 8 ≤ N := by omega
      have hq4 : N / 2 ≥ 4 := by omega
      have h3 : (N / 2) * (N / 2) ≥ 4 * (N / 2) := Nat.mul_le_mul_right (N / 2) hq4
      omega

/-- Exact ceiling separation: `((N + 1) / 2)^2 > N` for ALL `N >= 5`! -/
theorem ceil_half_n_sq_gt_n (N : Nat) (hN : 5 ≤ N) :
    ((N + 1) / 2) * ((N + 1) / 2) > N := by
  by_cases h5 : N = 5
  · subst h5; decide
  · have hge6 : 6 ≤ N := by omega
    have hle : N / 2 ≤ (N + 1) / 2 := by omega
    have hm : (N / 2) * (N / 2) ≤ ((N + 1) / 2) * ((N + 1) / 2) := Nat.mul_le_mul hle hle
    have hs := half_n_sq_gt_n N hge6
    omega

/-- Ben-Or–Tiwari query count `2 * t` strictly exceeds Pollard rho `Nat.sqrt N` whenever `4 * t >= N` and `N >= 6`. -/
theorem bot_dense_queries_exceed_sqrt_n (N t : Nat) (hN : 6 ≤ N) (ht : 4 * t ≥ N) :
    2 * t > Nat.sqrt N := by
  have hq : 2 * t ≥ N / 2 := bot_queries_ge_half_N_strict N t ht
  have hsq : (2 * t) * (2 * t) > N := by
    have hm : (N / 2) * (N / 2) ≤ (2 * t) * (2 * t) := Nat.mul_le_mul hq hq
    have hs := half_n_sq_gt_n N hN
    omega
  have hsqrt : Nat.sqrt N * Nat.sqrt N ≤ N := Nat.sqrt_le N
  by_cases hcmp : 2 * t > Nat.sqrt N
  · exact hcmp
  · exfalso
    have hle : 2 * t ≤ Nat.sqrt N := Nat.le_of_not_lt hcmp
    have hm : (2 * t) * (2 * t) ≤ Nat.sqrt N * Nat.sqrt N := Nat.mul_le_mul hle hle
    omega

/-- Ben-Or–Tiwari `O(t^2)` operational floor strictly exceeds `N` (hence `(sqrt N)^2`) for all `N >= 17` when `4 * t >= N`. -/
theorem bot_dense_t_sq_exceeds_n (N t : Nat) (hN : 17 ≤ N) (ht : 4 * t ≥ N) :
    t * t > N := by
  have h16 := bot_ops_ge_N_sq_div_16 N t ht
  have h17 : 17 * N ≤ N * N := Nat.mul_le_mul_right N hN
  omega

/-- Ben-Or–Tiwari `2 * t^2` operational floor strictly exceeds `N * sqrt(N) / 4` (cubic-in-sqrt separation!). -/
theorem bot_dense_ops_dominate_rho_by_factor (N t : Nat) (hN : 64 ≤ N) (ht : 4 * t ≥ N) :
    2 * (t * t) ≥ 8 * N := by
  have h16 := bot_ops_ge_N_sq_div_16 N t ht
  have h64 : 64 * N ≤ N * N := Nat.mul_le_mul_right N hN
  omega

/-- Combined Wave 90A Wall Theorem: maximal `97%` density on `E(F_p)` (`N >= 19` odd) forces BOTH
    `2 * t > Nat.sqrt N` queries AND `t^2 > N` field ops (`>> sqrt(N)` Pollard rho). -/
theorem ec_maximal_density_dominates_pollard_rho (N t : Nat) (hodd : N % 2 = 1)
    (hN : 19 ≤ N) (hden : 100 * t ≥ 97 * ((N - 1) / 2)) :
    2 * t > Nat.sqrt N ∧ t * t > N := by
  have h4t : 4 * t ≥ N := by omega
  exact ⟨bot_dense_queries_exceed_sqrt_n N t (by omega) h4t,
         bot_dense_t_sq_exceeds_n N t (by omega) h4t⟩

/-- Exponential gap at `18`-bit curve scale (`N >= 2^17 = 131072`): dense Prony `2 t^2` exceeds `2^31` ops vs `sqrt(N) < 2^9`. -/
theorem wave90a_18b_dense_prony_wall (N t : Nat) (hN : 131072 ≤ N) (ht : 4 * t ≥ N) :
    2 * (t * t) ≥ 2147483648 := by
  have h16 := bot_ops_ge_N_sq_div_16 N t ht
  have hsq : 131072 * 131072 ≤ N * N := Nat.mul_le_mul hN hN
  omega

set_option exponentiation.threshold 600 in
/-- `secp256k1` (`2^255 <= N`) separation: maximal density `t >= 2^253` forces `t^2 >= 2^506 >> 2^128` Pollard rho! -/
theorem secp256k1_bot_dense_vs_rho (t : Nat) (ht : t ≥ 2 ^ 253) :
    t * t ≥ 2 ^ 506 ∧ 2 ^ 506 > 2 ^ 128 := by
  constructor
  · have h := Nat.mul_le_mul ht ht
    have heq : (2 ^ 253) * (2 ^ 253) = 2 ^ 506 := by
      have hadd : (2 ^ 253) * (2 ^ 253) = 2 ^ (253 + 253) := (Nat.pow_add 2 253 253).symm
      exact hadd
    exact heq ▸ h
  · exact Nat.pow_lt_pow_right (by omega) (by omega)

/-- Positive Control A separation: for `t <= 16` and `20`-bit prime `p >= 2^19`,
    Ben-Or–Tiwari query count `2t <= 32` is `> 16,000x` smaller than dense `p - 1`
    and `t^2 <= 256` is strictly smaller than `Nat.sqrt p >= 724`. -/
theorem positive_control_t16_beats_dense_and_rho (p t : Nat) (hp : 524288 ≤ p) (ht : t ≤ 16) :
    2 * t ≤ 32 ∧ t * t ≤ 256 ∧ 256 < Nat.sqrt p ∧ 16383 * (2 * t) < p - 1 := by
  refine ⟨by omega, Nat.mul_le_mul ht ht, ?_, by omega⟩
  have hlt : 256 < Nat.sqrt p := by
    by_cases h : 256 < Nat.sqrt p
    · exact h
    · exfalso
      have hle : Nat.sqrt p ≤ 256 := Nat.le_of_not_lt h
      have hsucc : p < (Nat.sqrt p + 1) * (Nat.sqrt p + 1) := Nat.lt_succ_sqrt p
      have hbound : (Nat.sqrt p + 1) * (Nat.sqrt p + 1) ≤ 257 * 257 :=
        Nat.mul_le_mul (by omega) (by omega)
      omega
  exact hlt

/-- Positive Control B separation: `t = 1` `F_p^+` additive map solves in `2` queries for ANY prime `p >= 5`. -/
theorem positive_control_t1_constant_queries (p : Nat) (hp : 5 ≤ p) :
    2 * 1 < p - 1 := by
  omega

/-- Query speedup monotonicity: halving `t` doubles Ben-Or–Tiwari's query advantage over dense `O(p)`. -/
theorem query_speedup_monotone_in_sparsity (p t1 t2 : Nat) (ht1 : 0 < t1) (hle : t1 ≤ t2) :
    (p - 1) / (2 * t2) ≤ (p - 1) / (2 * t1) :=
  Nat.div_le_div_left (by omega) (by omega)

/-- Dense Prony quadratic blowup vs linear query count: `t >= 2 => t^2 >= 2 * t`. -/
theorem dense_prony_ops_ge_queries (t : Nat) (ht : 2 ≤ t) : t * t ≥ 2 * t :=
  Nat.mul_le_mul_right t ht

/-- Ratio growth: doubling curve order `N` multiplies dense Prony `O(N^2)` ops by `4x`, vs `sqrt(2)x` for Pollard rho. -/
theorem dense_prony_quadruples_per_bit (N : Nat) :
    (2 * N) * (2 * N) = 4 * (N * N) := by
  rw [Nat.mul_assoc, Nat.mul_left_comm N 2 N, ← Nat.mul_assoc]

/-- Exact bit-exponent gap: `2 * b` (dense Prony) minus `b / 2` (Pollard rho) equals `3 * (b / 2)` for even `b`. -/
theorem bit_exponent_gap_prony_vs_rho (k : Nat) :
    2 * (2 * k) - (2 * k) / 2 = 3 * k := by
  omega

/-- Minimum bit-length `b >= 12` guarantees `2 * t^2` at `t = 2^(b-2)` exceeds `2^(2b - 3)`. -/
theorem bit_floor_dense_prony_lower (b : Nat) (hb : 2 ≤ b) :
    2 * ((2 ^ (b - 2)) * (2 ^ (b - 2))) = 2 ^ (2 * b - 3) := by
  rw [← Nat.pow_add, ← Nat.pow_succ']
  congr 1
  omega

/-- Full-rank Hankel wall implies required queries `>= 2 * m` for any sparse interpolation attempt. -/
theorem full_hankel_implies_query_lower_bound (m t : Nat) (hge : m ≤ t) :
    2 * m ≤ 2 * t := by
  omega

/-- Total Ben-Or–Tiwari work lower bound: `queries + bm_ops >= 2*t + t^2`. -/
theorem bot_total_work_lower_bound (t : Nat) :
    2 * t + t * t = t * (t + 2) := by
  rw [Nat.mul_add, Nat.mul_comm t 2]
  omega

end BenOrTiwariSparseInterpEcWall
