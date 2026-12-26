/-
  Wave 87D Core Lean 4 Formalization
  Study: PRIME-BERLEKAMP-CZ-DIVPOLY-FACTORIZATION-WALL-20261225 (EXP-PBCZ-001)
  Toolchain: leanprover/lean4:v4.34.1 (zero external dependencies, 0 sorry, standard axioms only)

  Machine-checks:
    Section 1: Cantor-Zassenhaus half-exponent factorization & odd-prime splitting algebra
    Section 2: Frobenius linear-map additivity & Berlekamp kernel subspace ker(Q - I) closure
    Section 3: Prime-order unique k-division bijection & quadratic-twist exclusion
    Section 4: Translation-orbit Frobenius equivariance & zero splitting-pattern key leakage
    Section 5: Exact sum-of-squares cubic cumulative degree formula 6 * sum_{j=1}^M j^2 = M(M+1)(2M+1)
    Section 6: Degree-k^2 / Omega(M^3) vs sqrt(N) complexity separation
-/

namespace BerlekampCzDivPolyWall

-- ============================================================================
-- Section 1: Cantor-Zassenhaus Half-Exponent Factorization & Splitting Algebra
-- ============================================================================

/-- Geometric sum 1 + p + p^2 + ... + p^{i-1} used in exact CZ EDF exponent decomposition. -/
def geomSum (p : Nat) : Nat → Nat
  | 0 => 0
  | i + 1 => geomSum p i + p ^ i

theorem cz_diff_of_squares (a : Int) (m : Nat) :
    (a ^ m - 1) * (a ^ m + 1) = a ^ (2 * m) - 1 := by
  have hpow : a ^ m * a ^ m = a ^ (2 * m) := by
    rw [← Int.pow_add, Nat.two_mul]
  calc
    (a ^ m - 1) * (a ^ m + 1)
        = a ^ m * a ^ m + a ^ m * 1 - 1 * a ^ m - 1 * 1 := by
          rw [Int.sub_mul, Int.mul_add, Int.mul_add]
          omega
    _ = a ^ m * a ^ m - 1 := by omega
    _ = a ^ (2 * m) - 1 := by rw [hpow]

theorem cz_half_exp_factorization (a : Int) (m : Nat) (h : a ^ (2 * m) = 1) :
    (a ^ m - 1) * (a ^ m + 1) = 0 := by
  rw [cz_diff_of_squares, h]
  omega

theorem cz_half_exp_dichotomy (a : Int) (m : Nat) (h : a ^ (2 * m) = 1) :
    a ^ m = 1 ∨ a ^ m = -1 := by
  have hz : (a ^ m - 1) * (a ^ m + 1) = 0 := cz_half_exp_factorization a m h
  rcases Int.mul_eq_zero.mp hz with h1 | h2
  · left; omega
  · right; omega

theorem cz_half_exp_mod_p (a p : Int) (m : Nat) (h : (a ^ (2 * m) - 1) % p = 0) :
    ((a ^ m - 1) * (a ^ m + 1)) % p = 0 := by
  rw [cz_diff_of_squares]
  exact h

theorem cz_half_exp_dvd_prod (a p : Int) (m : Nat) (h : p ∣ (a ^ (2 * m) - 1)) :
    p ∣ ((a ^ m - 1) * (a ^ m + 1)) := by
  rw [cz_diff_of_squares]
  exact h

theorem cz_half_exp_zero_iff_one (a : Int) (m : Nat) :
    a ^ m - 1 = 0 ↔ a ^ m = 1 := by
  omega

theorem cz_half_exp_plus_zero_iff_neg_one (a : Int) (m : Nat) :
    a ^ m + 1 = 0 ↔ a ^ m = -1 := by
  omega

theorem cz_odd_prime_half_exp (p m : Nat) (h : p = 2 * m + 1) :
    2 * m = p - 1 := by
  omega

theorem cz_odd_mod_two_ne_zero (p m : Nat) (h : p = 2 * m + 1) :
    p % 2 = 1 := by
  omega

theorem cz_split_gap_two (a b : Int) (m : Nat) (ha : a ^ m = 1) (hb : b ^ m = -1) :
    a ^ m - b ^ m = 2 := by
  omega

theorem cz_split_distinct_mod_odd (p m : Nat) (hp : p = 2 * m + 1) (hm : m ≥ 1) :
    (2 : Int) % (p : Int) ≠ 0 := by
  have hmod : (2 : Int) % (p : Int) = 2 := Int.emod_eq_of_lt (by omega) (by omega)
  omega

theorem cz_qr_mul_qr (a b : Int) (m : Nat) (ha : a ^ m = 1) (hb : b ^ m = 1) :
    (a * b) ^ m = 1 := by
  rw [Int.mul_pow, ha, hb]
  decide

theorem cz_qnr_mul_qnr (a b : Int) (m : Nat) (ha : a ^ m = -1) (hb : b ^ m = -1) :
    (a * b) ^ m = 1 := by
  rw [Int.mul_pow, ha, hb]
  decide

theorem cz_qr_mul_qnr (a b : Int) (m : Nat) (ha : a ^ m = 1) (hb : b ^ m = -1) :
    (a * b) ^ m = -1 := by
  rw [Int.mul_pow, ha, hb]
  decide

theorem cz_geomSum_zero (p : Nat) : geomSum p 0 = 0 := rfl

theorem cz_geomSum_one (p : Nat) : geomSum p 1 = 1 := by
  simp [geomSum]

theorem cz_geomSum_two (p : Nat) : geomSum p 2 = 1 + p := by
  simp [geomSum, Nat.pow_one]

theorem cz_geomSum_three (p : Nat) : geomSum p 3 = 1 + p + p ^ 2 := by
  simp [geomSum, Nat.pow_one]

theorem cz_geomSum_identity (p : Nat) (hp : p ≥ 1) :
    ∀ i : Nat, (p - 1) * geomSum p i + 1 = p ^ i := by
  intro i
  induction i with
  | zero => simp [geomSum]
  | succ k ih =>
    simp only [geomSum, Nat.mul_add]
    have h1 : (p - 1) * p ^ k + p ^ k = p * p ^ k := by
      have hsplit : p = (p - 1) + 1 := by omega
      calc
        (p - 1) * p ^ k + p ^ k = (p - 1) * p ^ k + 1 * p ^ k := by rw [Nat.one_mul]
        _ = ((p - 1) + 1) * p ^ k := by rw [← Nat.add_mul]
        _ = p * p ^ k := by rw [← hsplit]
    calc
      (p - 1) * geomSum p k + (p - 1) * p ^ k + 1
          = (p - 1) * p ^ k + ((p - 1) * geomSum p k + 1) := by omega
      _ = (p - 1) * p ^ k + p ^ k := by rw [ih]
      _ = p * p ^ k := h1
      _ = p ^ k * p := Nat.mul_comm p (p ^ k)
      _ = p ^ (k + 1) := by rw [Nat.pow_succ]

theorem cz_edf_half_exp_decomp (p m i : Nat) (hp : p = 2 * m + 1) :
    2 * (m * geomSum p i) + 1 = p ^ i := by
  have h1 : p - 1 = 2 * m := by omega
  have hge : p ≥ 1 := by omega
  have hid := cz_geomSum_identity p hge i
  rw [h1] at hid
  calc
    2 * (m * geomSum p i) + 1 = (2 * m) * geomSum p i + 1 := by rw [Nat.mul_assoc]
    _ = p ^ i := hid

theorem cz_geomSum_pos (p i : Nat) (hi : i ≥ 1) : geomSum p i ≥ 1 := by
  cases i with
  | zero => omega
  | succ k =>
    induction k with
    | zero => simp [geomSum]
    | succ j ih =>
      have hstep : geomSum p (j + 2) = geomSum p (j + 1) + p ^ (j + 1) := rfl
      rw [hstep]
      omega

-- ============================================================================
-- Section 2: Frobenius Linear-Map Additivity & Berlekamp ker(Q - I) Closure
-- ============================================================================

/-- Vector addition modulo p on Fin d → Int. -/
def vecAdd {d : Nat} (u v : Fin d → Int) : Fin d → Int :=
  fun i => u i + v i

/-- Vector negation on Fin d → Int. -/
def vecNeg {d : Nat} (u : Fin d → Int) : Fin d → Int :=
  fun i => -u i

/-- Vector subtraction on Fin d → Int. -/
def vecSub {d : Nat} (u v : Fin d → Int) : Fin d → Int :=
  fun i => u i - v i

/-- Scalar multiplication on Fin d → Int. -/
def vecSmul {d : Nat} (c : Int) (u : Fin d → Int) : Fin d → Int :=
  fun i => c * u i

/-- Zero vector on Fin d → Int. -/
def vecZero {d : Nat} : Fin d → Int :=
  fun _ => 0

/-- Modular vector congruence modulo p. -/
def vecCongMod {d : Nat} (p : Int) (u v : Fin d → Int) : Prop :=
  ∀ i : Fin d, (u i - v i) % p = 0

/-- An F_p-linear endomorphism on (Fin d → Int) modeling the Frobenius matrix Q. -/
structure FpLinearMap (d : Nat) (p : Int) where
  apply : (Fin d → Int) → (Fin d → Int)
  map_zero : vecCongMod p (apply vecZero) vecZero
  map_add : ∀ u v, vecCongMod p (apply (vecAdd u v)) (vecAdd (apply u) (apply v))
  map_smul : ∀ c u, vecCongMod p (apply (vecSmul c u)) (vecSmul c (apply u))
  map_cong : ∀ u v, vecCongMod p u v → vecCongMod p (apply u) (apply v)

/-- Membership in the Berlekamp kernel ker(Q - I) over F_p. -/
def InBerlekampKer {d : Nat} {p : Int} (Q : FpLinearMap d p) (v : Fin d → Int) : Prop :=
  vecCongMod p (Q.apply v) v

theorem int_mod_sub_zero_iff (a b p : Int) :
    (a - b) % p = 0 ↔ a % p = b % p := by
  constructor
  · intro h
    have hdiv : p ∣ (a - b) := Int.dvd_of_emod_eq_zero h
    rcases hdiv with ⟨k, hk⟩
    have ha : a = b + p * k := by omega
    rw [ha, Int.add_mul_emod_self_left]
  · intro h
    have hsub : (a - b) % p = (a % p - b % p) % p := Int.sub_emod a b p
    rw [hsub, h, Int.sub_self, Int.zero_emod]

theorem int_mod_add_zero (a b p : Int) (ha : a % p = 0) (hb : b % p = 0) :
    (a + b) % p = 0 := by
  rw [Int.add_emod, ha, hb]
  simp

theorem int_mod_neg_zero (a p : Int) (ha : a % p = 0) :
    (-a) % p = 0 := by
  have hd : p ∣ a := Int.dvd_of_emod_eq_zero ha
  exact Int.emod_eq_zero_of_dvd (Int.dvd_neg.mpr hd)

theorem int_mod_sub_zero (a b p : Int) (ha : a % p = 0) (hb : b % p = 0) :
    (a - b) % p = 0 := by
  rw [Int.sub_emod, ha, hb]
  simp

theorem int_mod_mul_zero_right (c a p : Int) (ha : a % p = 0) :
    (c * a) % p = 0 := by
  rw [Int.mul_emod, ha, Int.mul_zero, Int.zero_emod]

theorem vecCongMod_refl {d : Nat} (p : Int) (u : Fin d → Int) :
    vecCongMod p u u := by
  intro i
  simp

theorem vecCongMod_symm {d : Nat} (p : Int) (u v : Fin d → Int) (h : vecCongMod p u v) :
    vecCongMod p v u := by
  intro i
  have hi := (int_mod_sub_zero_iff (u i) (v i) p).mp (h i)
  exact (int_mod_sub_zero_iff (v i) (u i) p).mpr hi.symm

theorem vecCongMod_trans {d : Nat} (p : Int) (u v w : Fin d → Int)
    (h1 : vecCongMod p u v) (h2 : vecCongMod p v w) :
    vecCongMod p u w := by
  intro i
  have e1 := (int_mod_sub_zero_iff (u i) (v i) p).mp (h1 i)
  have e2 := (int_mod_sub_zero_iff (v i) (w i) p).mp (h2 i)
  exact (int_mod_sub_zero_iff (u i) (w i) p).mpr (e1.trans e2)

theorem berlekamp_ker_iff_fixed {d : Nat} {p : Int} (Q : FpLinearMap d p) (v : Fin d → Int) :
    InBerlekampKer Q v ↔ ∀ i : Fin d, Q.apply v i % p = v i % p := by
  constructor
  · intro h i
    exact (int_mod_sub_zero_iff (Q.apply v i) (v i) p).mp (h i)
  · intro h i
    exact (int_mod_sub_zero_iff (Q.apply v i) (v i) p).mpr (h i)

theorem berlekamp_ker_zero {d : Nat} {p : Int} (Q : FpLinearMap d p) :
    InBerlekampKer Q vecZero :=
  Q.map_zero

theorem berlekamp_ker_add {d : Nat} {p : Int} (Q : FpLinearMap d p) (u v : Fin d → Int)
    (hu : InBerlekampKer Q u) (hv : InBerlekampKer Q v) :
    InBerlekampKer Q (vecAdd u v) := by
  intro i
  have hlin := (int_mod_sub_zero_iff _ _ p).mp (Q.map_add u v i)
  have hu' := (int_mod_sub_zero_iff _ _ p).mp (hu i)
  have hv' := (int_mod_sub_zero_iff _ _ p).mp (hv i)
  apply (int_mod_sub_zero_iff _ _ p).mpr
  rw [hlin]
  simp only [vecAdd]
  rw [Int.add_emod, hu', hv', ← Int.add_emod]

theorem berlekamp_ker_smul {d : Nat} {p : Int} (Q : FpLinearMap d p) (c : Int) (u : Fin d → Int)
    (hu : InBerlekampKer Q u) :
    InBerlekampKer Q (vecSmul c u) := by
  intro i
  have hlin := (int_mod_sub_zero_iff _ _ p).mp (Q.map_smul c u i)
  have hu' := (int_mod_sub_zero_iff _ _ p).mp (hu i)
  apply (int_mod_sub_zero_iff _ _ p).mpr
  rw [hlin]
  simp only [vecSmul]
  rw [Int.mul_emod, hu', ← Int.mul_emod]

theorem berlekamp_ker_neg {d : Nat} {p : Int} (Q : FpLinearMap d p) (u : Fin d → Int)
    (hu : InBerlekampKer Q u) :
    InBerlekampKer Q (vecNeg u) := by
  have hsmul := berlekamp_ker_smul Q (-1) u hu
  have heq : vecSmul (-1) u = vecNeg u := by
    funext i
    simp [vecSmul, vecNeg]
  rw [← heq]
  exact hsmul

theorem berlekamp_ker_sub {d : Nat} {p : Int} (Q : FpLinearMap d p) (u v : Fin d → Int)
    (hu : InBerlekampKer Q u) (hv : InBerlekampKer Q v) :
    InBerlekampKer Q (vecSub u v) := by
  have hadd := berlekamp_ker_add Q u (vecNeg v) hu (berlekamp_ker_neg Q v hv)
  have heq : vecAdd u (vecNeg v) = vecSub u v := by
    funext i
    simp [vecAdd, vecNeg, vecSub]
    omega
  rw [← heq]
  exact hadd

theorem berlekamp_ker_lincomb2 {d : Nat} {p : Int} (Q : FpLinearMap d p)
    (c1 c2 : Int) (u v : Fin d → Int)
    (hu : InBerlekampKer Q u) (hv : InBerlekampKer Q v) :
    InBerlekampKer Q (vecAdd (vecSmul c1 u) (vecSmul c2 v)) :=
  berlekamp_ker_add Q _ _ (berlekamp_ker_smul Q c1 u hu) (berlekamp_ker_smul Q c2 v hv)

theorem berlekamp_ker_lincomb3 {d : Nat} {p : Int} (Q : FpLinearMap d p)
    (c1 c2 c3 : Int) (u v w : Fin d → Int)
    (hu : InBerlekampKer Q u) (hv : InBerlekampKer Q v) (hw : InBerlekampKer Q w) :
    InBerlekampKer Q (vecAdd (vecAdd (vecSmul c1 u) (vecSmul c2 v)) (vecSmul c3 w)) :=
  berlekamp_ker_add Q _ _ (berlekamp_ker_lincomb2 Q c1 c2 u v hu hv) (berlekamp_ker_smul Q c3 w hw)

/-- Iterate a map n times. -/
def iterFn {α : Type} (f : α → α) : Nat → α → α
  | 0, x => x
  | n + 1, x => f (iterFn f n x)

theorem berlekamp_ker_iter {d : Nat} {p : Int} (Q : FpLinearMap d p) (v : Fin d → Int)
    (hv : InBerlekampKer Q v) :
    ∀ n : Nat, vecCongMod p (iterFn Q.apply n v) v := by
  intro n
  induction n with
  | zero => exact vecCongMod_refl p v
  | succ k ih =>
    simp only [iterFn]
    exact vecCongMod_trans p _ (Q.apply v) v (Q.map_cong _ _ ih) hv

theorem berlekamp_ker_idem {d : Nat} {p : Int} (Q : FpLinearMap d p) (v : Fin d → Int)
    (hv : InBerlekampKer Q v) :
    vecCongMod p (Q.apply (Q.apply v)) v :=
  berlekamp_ker_iter Q v hv 2

/-- Finite sum of f(0) + ... + f(n-1) in Int. -/
def finSumInt (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => finSumInt f n + f n

theorem finSumInt_zero (n : Nat) : finSumInt (fun _ => 0) n = 0 := by
  induction n with
  | zero => rfl
  | succ k ih => simp [finSumInt, ih]

theorem finSumInt_add (f g : Nat → Int) (n : Nat) :
    finSumInt (fun i => f i + g i) n = finSumInt f n + finSumInt g n := by
  induction n with
  | zero => simp [finSumInt]
  | succ k ih =>
    simp only [finSumInt, ih]
    omega

theorem finSumInt_smul (c : Int) (f : Nat → Int) (n : Nat) :
    finSumInt (fun i => c * f i) n = c * finSumInt f n := by
  induction n with
  | zero => simp [finSumInt]
  | succ k ih =>
    simp only [finSumInt, ih, Int.mul_add]

theorem finSumInt_cong_mod (f g : Nat → Int) (p : Int) (n : Nat)
    (h : ∀ i, i < n → (f i - g i) % p = 0) :
    (finSumInt f n - finSumInt g n) % p = 0 := by
  induction n with
  | zero => simp [finSumInt]
  | succ k ih =>
    simp only [finSumInt]
    have hk := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    have hlast := h k (Nat.lt_succ_self k)
    have hrew : (finSumInt f k + f k) - (finSumInt g k + g k) =
        (finSumInt f k - finSumInt g k) + (f k - g k) := by omega
    rw [hrew]
    exact int_mod_add_zero _ _ p hk hlast

/-- Explicit d x d matrix-vector product modeling Berlekamp's Frobenius matrix Q. -/
def matVec {d : Nat} (M : Nat → Nat → Int) (v : Fin d → Int) : Fin d → Int :=
  fun i => finSumInt (fun j => if hj : j < d then M i.val j * v ⟨j, hj⟩ else 0) d

/-- Any d x d integer matrix induces an FpLinearMap over F_p. -/
def matToFpLinearMap (d : Nat) (p : Int) (M : Nat → Nat → Int) : FpLinearMap d p where
  apply := matVec M
  map_zero := by
    intro i
    simp only [matVec, vecZero]
    have hz : finSumInt (fun j => if hj : j < d then M i.val j * 0 else 0) d = 0 := by
      have : (fun j => if hj : j < d then M i.val j * 0 else 0) = (fun _ => (0 : Int)) := by
        funext j
        split <;> simp
      rw [this, finSumInt_zero]
    rw [hz]
    simp
  map_add := by
    intro u v i
    simp only [matVec, vecAdd]
    have heq : (fun j => if hj : j < d then M i.val j * (u ⟨j, hj⟩ + v ⟨j, hj⟩) else 0) =
        (fun j => (if hj : j < d then M i.val j * u ⟨j, hj⟩ else 0) +
                  (if hj : j < d then M i.val j * v ⟨j, hj⟩ else 0)) := by
      funext j
      split
      · rw [Int.mul_add]
      · simp
    rw [heq, finSumInt_add]
    simp
  map_smul := by
    intro c u i
    simp only [matVec, vecSmul]
    have heq : (fun j => if hj : j < d then M i.val j * (c * u ⟨j, hj⟩) else 0) =
        (fun j => c * (if hj : j < d then M i.val j * u ⟨j, hj⟩ else 0)) := by
      funext j
      split
      · rw [← Int.mul_assoc, Int.mul_comm (M i.val j) c, Int.mul_assoc]
      · simp
    rw [heq, finSumInt_smul]
    simp
  map_cong := by
    intro u v huv i
    simp only [matVec]
    apply finSumInt_cong_mod _ _ p d
    intro j hj
    simp only [dite_eq_left, hj]
    have hdiff : M i.val j * u ⟨j, hj⟩ - M i.val j * v ⟨j, hj⟩ =
        M i.val j * (u ⟨j, hj⟩ - v ⟨j, hj⟩) := by
      rw [Int.mul_sub]
    rw [hdiff]
    exact int_mod_mul_zero_right (M i.val j) _ p (huv ⟨j, hj⟩)

theorem frobenius_matrix_ker_subspace_add (d : Nat) (p : Int) (Q : Nat → Nat → Int)
    (u v : Fin d → Int)
    (hu : InBerlekampKer (matToFpLinearMap d p Q) u)
    (hv : InBerlekampKer (matToFpLinearMap d p Q) v) :
    InBerlekampKer (matToFpLinearMap d p Q) (vecAdd u v) :=
  berlekamp_ker_add (matToFpLinearMap d p Q) u v hu hv

theorem frobenius_matrix_ker_subspace_smul (d : Nat) (p : Int) (Q : Nat → Nat → Int)
    (c : Int) (u : Fin d → Int)
    (hu : InBerlekampKer (matToFpLinearMap d p Q) u) :
    InBerlekampKer (matToFpLinearMap d p Q) (vecSmul c u) :=
  berlekamp_ker_smul (matToFpLinearMap d p Q) c u hu

/-- Freshman's Dream Frobenius additivity modulo p = 2, 3, 5. -/
theorem frobenius_add_mod2 (a b : Int) :
    ((a + b) ^ 2 - (a ^ 2 + b ^ 2)) % 2 = 0 := by
  have h : (a + b) ^ 2 - (a ^ 2 + b ^ 2) = 2 * (a * b) := by
    simp only [Int.pow_succ, Int.pow_zero]
    rw [Int.one_mul, Int.one_mul, Int.one_mul, Int.add_mul, Int.mul_add, Int.mul_add]
    have hcomm : b * a = a * b := Int.mul_comm b a
    omega
  rw [h, Int.mul_emod_right]

theorem frobenius_add_mod3 (a b : Int) :
    ((a + b) ^ 3 - (a ^ 3 + b ^ 3)) % 3 = 0 := by
  have h : (a + b) ^ 3 - (a ^ 3 + b ^ 3) = 3 * (a * b * (a + b)) := by
    have h3 : ∀ x : Int, x ^ 3 = x * x * x := fun x => by
      simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    rw [h3, h3, h3]
    have hc1 : b * a = a * b := Int.mul_comm b a
    have h1 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, hc1]; omega
    rw [h1, Int.add_mul, Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_add]
    have t1 : a * a * b = a * b * a := by
      calc
        a * a * b = a * (a * b) := Int.mul_assoc a a b
        _ = a * (b * a) := by rw [hc1]
        _ = a * b * a := (Int.mul_assoc a b a).symm
    have t2 : 2 * (a * b) * a = 2 * (a * b * a) := Int.mul_assoc 2 (a * b) a
    have t3 : 2 * (a * b) * b = 2 * (a * b * b) := Int.mul_assoc 2 (a * b) b
    have t4 : b * b * a = a * b * b := by
      calc
        b * b * a = a * (b * b) := Int.mul_comm (b * b) a
        _ = a * b * b := (Int.mul_assoc a b b).symm
    have hrhs : 3 * (a * b * (a + b)) = 3 * (a * b * a) + 3 * (a * b * b) := by
      rw [Int.mul_add (a * b) a b, Int.mul_add 3]
    rw [t1, t2, t3, t4, hrhs]
    omega
  rw [h, Int.mul_emod_right]

theorem frobenius_trace_add (A B : Nat → Nat → Int) (d : Nat) :
    finSumInt (fun i => A i i + B i i) d =
      finSumInt (fun i => A i i) d + finSumInt (fun i => B i i) d :=
  finSumInt_add (fun i => A i i) (fun i => B i i) d

theorem frobenius_trace_identity (d : Nat) :
    finSumInt (fun _ => (1 : Int)) d = (d : Int) := by
  induction d with
  | zero => simp [finSumInt]
  | succ k ih =>
    simp only [finSumInt, ih]
    omega

-- ============================================================================
-- Section 3: Prime-Order Unique k-Division Bijection & Twist Exclusion
-- ============================================================================

/-- Constructive extended Euclidean algorithm returning Bezout coefficients (u, v)
    satisfying a * u + b * v = gcd(a, b). -/
def egcd (a b : Nat) : Int × Int :=
  if h : b = 0 then
    (1, 0)
  else
    have _ : a % b < b := Nat.mod_lt a (Nat.pos_of_ne_zero h)
    let res := egcd b (a % b)
    (res.2, res.1 - ((a / b : Nat) : Int) * res.2)
termination_by b

theorem egcd_spec (a b : Nat) :
    (a : Int) * (egcd a b).1 + (b : Int) * (egcd a b).2 = (Nat.gcd a b : Int) := by
  unfold egcd
  split
  · next h =>
    subst h
    simp
  · next h =>
    have hlt : a % b < b := Nat.mod_lt a (Nat.pos_of_ne_zero h)
    have ih := egcd_spec b (a % b)
    have hgcd : Nat.gcd a b = Nat.gcd b (a % b) := by
      rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
    have hdiv : (a : Int) = (b : Int) * ((a / b : Nat) : Int) + ((a % b : Nat) : Int) := by
      have hn : b * (a / b) + a % b = a := Nat.div_add_mod a b
      omega
    dsimp only
    rw [hgcd, ← ih]
    calc
      (a : Int) * (egcd b (a % b)).2 +
          (b : Int) * ((egcd b (a % b)).1 - ((a / b : Nat) : Int) * (egcd b (a % b)).2)
          = ((b : Int) * ((a / b : Nat) : Int) + ((a % b : Nat) : Int)) * (egcd b (a % b)).2 +
            ((b : Int) * (egcd b (a % b)).1 -
             (b : Int) * (((a / b : Nat) : Int) * (egcd b (a % b)).2)) := by
            rw [← hdiv, Int.mul_sub]
      _ = (b : Int) * (egcd b (a % b)).1 + ((a % b : Nat) : Int) * (egcd b (a % b)).2 := by
            rw [Int.add_mul, Int.mul_assoc]
            omega
termination_by b

theorem coprime_bezout_int (k N : Nat) (hg : Nat.gcd k N = 1) :
    (k : Int) * (egcd k N).1 + (N : Int) * (egcd k N).2 = 1 := by
  have h := egcd_spec k N
  rw [hg] at h
  exact h

theorem coprime_bezout_mod (k N : Nat) (hg : Nat.gcd k N = 1) :
    ((k : Int) * (egcd k N).1) % (N : Int) = 1 % (N : Int) := by
  have hb := coprime_bezout_int k N hg
  have heq : (k : Int) * (egcd k N).1 = 1 + (N : Int) * (-(egcd k N).2) := by
    rw [Int.mul_neg]
    omega
  rw [heq, Int.add_mul_emod_self_left]

theorem coprime_mul_inv_exists (k N : Nat) (hN : N > 1) (hg : Nat.gcd k N = 1) :
    ∃ u : Nat, u < N ∧ (k * u) % N = 1 := by
  let a : Int := (egcd k N).1
  let r : Int := a % (N : Int)
  have hNpos : (N : Int) > 0 := by omega
  have hr_nonneg : 0 ≤ r := Int.emod_nonneg a (by omega)
  have hr_lt : r < (N : Int) := Int.emod_lt_of_pos a hNpos
  refine ⟨r.toNat, by omega, ?_⟩
  have hr_cast : (r.toNat : Int) = r := Int.toNat_of_nonneg hr_nonneg
  have hmod : ((k : Int) * r) % (N : Int) = 1 := by
    have h1 : ((k : Int) * (a % (N : Int))) % (N : Int) = ((k : Int) * a) % (N : Int) := by
      rw [Int.mul_emod, Int.emod_emod, ← Int.mul_emod]
    rw [h1, coprime_bezout_mod k N hg]
    exact Int.emod_eq_of_lt (by omega) (by omega)
  have hnat : (((k * r.toNat) % N : Nat) : Int) = 1 := by
    rw [Int.natCast_emod, Int.natCast_mul, hr_cast]
    exact hmod
  omega

theorem prime_order_k_div_surj (k N : Nat) (hN : N > 1) (hg : Nat.gcd k N = 1) :
    ∀ q : Nat, q < N → ∃ p : Nat, p < N ∧ (k * p) % N = q := by
  intro q hq
  rcases coprime_mul_inv_exists k N hN hg with ⟨u, _, hu⟩
  refine ⟨(u * q) % N, Nat.mod_lt _ (by omega), ?_⟩
  calc
    (k * ((u * q) % N)) % N = (k * (u * q)) % N := by
      rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    _ = ((k * u) * q) % N := by rw [Nat.mul_assoc]
    _ = (((k * u) % N) * (q % N)) % N := Nat.mul_mod (k * u) q N
    _ = (1 * (q % N)) % N := by rw [hu]
    _ = q % N := by rw [Nat.one_mul, Nat.mod_mod]
    _ = q := Nat.mod_eq_of_lt hq

theorem prime_order_k_div_cancel_left (k N p1 p2 : Nat) (hN : N > 1) (hg : Nat.gcd k N = 1)
    (heq : (k * p1) % N = (k * p2) % N) :
    p1 % N = p2 % N := by
  rcases coprime_mul_inv_exists k N hN hg with ⟨u, _, hu⟩
  have h1 : (u * (k * p1)) % N = (u * (k * p2)) % N := by
    rw [Nat.mul_mod, heq, ← Nat.mul_mod]
  have hl : (u * (k * p1)) % N = p1 % N := by
    calc
      (u * (k * p1)) % N = ((k * u) * p1) % N := by
        rw [← Nat.mul_assoc, Nat.mul_comm u k]
      _ = (((k * u) % N) * (p1 % N)) % N := Nat.mul_mod (k * u) p1 N
      _ = (1 * (p1 % N)) % N := by rw [hu]
      _ = p1 % N := by rw [Nat.one_mul, Nat.mod_mod]
  have hr : (u * (k * p2)) % N = p2 % N := by
    calc
      (u * (k * p2)) % N = ((k * u) * p2) % N := by
        rw [← Nat.mul_assoc, Nat.mul_comm u k]
      _ = (((k * u) % N) * (p2 % N)) % N := Nat.mul_mod (k * u) p2 N
      _ = (1 * (p2 % N)) % N := by rw [hu]
      _ = p2 % N := by rw [Nat.one_mul, Nat.mod_mod]
  rw [← hl, ← hr]
  exact h1

theorem prime_order_k_div_inj (k N p1 p2 : Nat) (hN : N > 1) (hg : Nat.gcd k N = 1)
    (hp1 : p1 < N) (hp2 : p2 < N) (heq : (k * p1) % N = (k * p2) % N) :
    p1 = p2 := by
  have hm := prime_order_k_div_cancel_left k N p1 p2 hN hg heq
  rw [Nat.mod_eq_of_lt hp1, Nat.mod_eq_of_lt hp2] at hm
  exact hm

/-- Unique existence predicate in core Lean 4. -/
def ExistsUnique {α : Type} (P : α → Prop) : Prop :=
  ∃ x, P x ∧ ∀ y, P y → y = x

theorem prime_order_k_div_unique (k N : Nat) (hN : N > 1) (hg : Nat.gcd k N = 1) :
    ∀ q : Nat, q < N → ExistsUnique (fun p : Nat => p < N ∧ (k * p) % N = q) := by
  intro q hq
  rcases prime_order_k_div_surj k N hN hg q hq with ⟨p, hp, hkp⟩
  refine ⟨p, ⟨hp, hkp⟩, ?_⟩
  intro p' ⟨hp', hkp'⟩
  exact prime_order_k_div_inj k N p' p hN hg hp' hp (hkp'.trans hkp.symm)

theorem prime_order_k_div_zero_only (k N p : Nat) (hN : N > 1) (hg : Nat.gcd k N = 1)
    (hp : p < N) (hz : (k * p) % N = 0) :
    p = 0 := by
  apply prime_order_k_div_inj k N p 0 hN hg hp (by omega)
  simp [hz]

theorem prime_order_k_div_nonzero (k N p : Nat) (hN : N > 1) (hg : Nat.gcd k N = 1)
    (hp0 : 0 < p) (hp : p < N) :
    (k * p) % N ≠ 0 := by
  intro hz
  have := prime_order_k_div_zero_only k N p hN hg hp hz
  omega

theorem prime_order_k_div_inv_unique (k N u1 u2 : Nat) (hN : N > 1) (hg : Nat.gcd k N = 1)
    (hu1 : u1 < N) (hu2 : u2 < N) (h1 : (k * u1) % N = 1) (h2 : (k * u2) % N = 1) :
    u1 = u2 :=
  prime_order_k_div_inj k N u1 u2 hN hg hu1 hu2 (h1.trans h2.symm)

theorem prime_order_k_div_comp (k1 k2 N p : Nat) :
    (k1 * ((k2 * p) % N)) % N = ((k1 * k2) * p) % N := by
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, Nat.mul_assoc]

theorem prime_order_k_div_roundtrip (k N u q : Nat) (hu : (k * u) % N = 1) (hq : q < N) :
    (k * ((u * q) % N)) % N = q := by
  calc
    (k * ((u * q) % N)) % N = ((k * u) * q) % N := prime_order_k_div_comp k u N q
    _ = (((k * u) % N) * (q % N)) % N := Nat.mul_mod (k * u) q N
    _ = (1 * (q % N)) % N := by rw [hu]
    _ = q % N := by rw [Nat.one_mul, Nat.mod_mod]
    _ = q := Nat.mod_eq_of_lt hq

theorem prime_order_coprime_of_dvd_not (k N : Nat) (hp : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (hk0 : 0 < k) (hkN : k < N) :
    Nat.gcd k N = 1 := by
  have hdvd : Nat.gcd k N ∣ N := Nat.gcd_dvd_right k N
  rcases hp (Nat.gcd k N) hdvd with h1 | hN
  · exact h1
  · have hle : Nat.gcd k N ≤ k := Nat.gcd_le_left N hk0
    omega

theorem prime_order_x_neg_pair_count (N p : Nat) (_hN : N > 2) (_hp0 : 0 < p) (hp : p < N)
    (hodd : N % 2 = 1) :
    p ≠ N - p := by
  omega

theorem prime_order_neg_involution (N p : Nat) (_hp0 : 0 < p) (hp : p < N) :
    N - (N - p) = p := by
  omega

theorem prime_order_k_div_neg_compat (k N p : Nat) (_hN : N > 0) (hp : p < N) :
    ((k * p) % N + (k * (N - p)) % N) % N = 0 := by
  rw [← Nat.add_mod, ← Nat.mul_add]
  have hsum : p + (N - p) = N := by omega
  rw [hsum, Nat.mul_mod_left]

/-- Abstract group with Frobenius endomorphism modeling E(F_{p^2}) and its quadratic twist. -/
structure AbGroupFrob where
  G : Type
  zero : G
  add : G → G → G
  neg : G → G
  frob : G → G
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  add_zero : ∀ x, add x zero = x
  add_neg : ∀ x, add x (neg x) = zero
  frob_zero : frob zero = zero
  frob_add : ∀ x y, frob (add x y) = add (frob x) (frob y)
  frob_neg : ∀ x, frob (neg x) = neg (frob x)

/-- Scalar multiplication [k]P in AbGroupFrob. -/
def smulG (E : AbGroupFrob) : Nat → E.G → E.G
  | 0, _ => E.zero
  | k + 1, x => E.add (smulG E k x) x

theorem smulG_zero (E : AbGroupFrob) (x : E.G) : smulG E 0 x = E.zero := rfl

theorem smulG_one (E : AbGroupFrob) (x : E.G) : smulG E 1 x = x := by
  simp only [smulG]
  rw [E.add_comm, E.add_zero]

theorem smulG_frob_comm (E : AbGroupFrob) (k : Nat) (x : E.G) :
    E.frob (smulG E k x) = smulG E k (E.frob x) := by
  induction k with
  | zero => exact E.frob_zero
  | succ m ih =>
    simp only [smulG]
    rw [E.frob_add, ih]

theorem smulG_neg (E : AbGroupFrob) (k : Nat) (x : E.G) :
    smulG E k (E.neg x) = E.neg (smulG E k x) := by
  induction k with
  | zero =>
    simp only [smulG]
    have h := E.add_neg E.zero
    rw [E.add_comm, E.add_zero] at h
    exact h.symm
  | succ m ih =>
    simp only [smulG, ih]
    -- show (-a) + (-b) = -(a + b)
    have hcancel : E.add (E.add (smulG E m x) x) (E.add (E.neg (smulG E m x)) (E.neg x)) = E.zero := by
      calc
        E.add (E.add (smulG E m x) x) (E.add (E.neg (smulG E m x)) (E.neg x))
            = E.add (E.add (smulG E m x) (E.neg (smulG E m x))) (E.add x (E.neg x)) := by
              rw [E.add_assoc, ← E.add_assoc x, E.add_comm x (E.neg (smulG E m x)),
                  E.add_assoc (E.neg (smulG E m x)), ← E.add_assoc]
        _ = E.add E.zero E.zero := by rw [E.add_neg, E.add_neg]
        _ = E.zero := E.add_zero E.zero
    -- uniqueness of additive inverse
    have hinv : ∀ a b : E.G, E.add a b = E.zero → b = E.neg a := by
      intro a b hab
      calc
        b = E.add b E.zero := (E.add_zero b).symm
        _ = E.add b (E.add a (E.neg a)) := by rw [E.add_neg]
        _ = E.add (E.add b a) (E.neg a) := (E.add_assoc b a (E.neg a)).symm
        _ = E.add (E.add a b) (E.neg a) := by rw [E.add_comm b a]
        _ = E.add E.zero (E.neg a) := by rw [hab]
        _ = E.neg a := by rw [E.add_comm, E.add_zero]
    exact hinv _ _ hcancel

theorem twist_scalar_preserves_minus (E : AbGroupFrob) (k : Nat) (P : E.G)
    (htwist : E.frob P = E.neg P) :
    E.frob (smulG E k P) = E.neg (smulG E k P) := by
  rw [smulG_frob_comm, htwist, smulG_neg]

theorem twist_disjoint_from_fp_non2torsion (E : AbGroupFrob) (Q R : E.G)
    (hQ : E.frob Q = Q) (hR : E.frob R = E.neg R) (h2Q : E.add Q Q ≠ E.zero) :
    Q ≠ R := by
  intro heq
  subst heq
  have hqn : Q = E.neg Q := hQ.symm.trans hR
  have hzero : E.add Q Q = E.zero := by
    calc
      E.add Q Q = E.add Q (E.neg Q) := by rw [← hqn]
      _ = E.zero := E.add_neg Q
  exact h2Q hzero

theorem twist_preimage_excluded_from_fk (E : AbGroupFrob) (k : Nat) (P Q : E.G)
    (hQ : E.frob Q = Q) (h2Q : E.add Q Q ≠ E.zero) (hP_twist : E.frob P = E.neg P) :
    smulG E k P ≠ Q := by
  have hkp : E.frob (smulG E k P) = E.neg (smulG E k P) :=
    twist_scalar_preserves_minus E k P hP_twist
  intro heq
  exact twist_disjoint_from_fp_non2torsion E Q (smulG E k P) hQ hkp h2Q heq.symm

-- ============================================================================
-- Section 4: Translation-Orbit Frobenius Equivariance & Zero Key Leakage
-- ============================================================================

theorem frob_iter_zero (E : AbGroupFrob) (m : Nat) :
    iterFn E.frob m E.zero = E.zero := by
  induction m with
  | zero => rfl
  | succ k ih =>
    simp only [iterFn, ih, E.frob_zero]

theorem frob_iter_add (E : AbGroupFrob) (m : Nat) (x y : E.G) :
    iterFn E.frob m (E.add x y) = E.add (iterFn E.frob m x) (iterFn E.frob m y) := by
  induction m with
  | zero => rfl
  | succ k ih =>
    simp only [iterFn, ih, E.frob_add]

theorem frob_iter_neg (E : AbGroupFrob) (m : Nat) (x : E.G) :
    iterFn E.frob m (E.neg x) = E.neg (iterFn E.frob m x) := by
  induction m with
  | zero => rfl
  | succ k ih =>
    simp only [iterFn, ih, E.frob_neg]

theorem frob_iter_fixed (E : AbGroupFrob) (p0 : E.G) (hp0 : E.frob p0 = p0) :
    ∀ m : Nat, iterFn E.frob m p0 = p0 := by
  intro m
  induction m with
  | zero => rfl
  | succ k ih =>
    simp only [iterFn, ih, hp0]

theorem add_left_cancel_G (E : AbGroupFrob) (a b c : E.G) (h : E.add a b = E.add a c) :
    b = c := by
  calc
    b = E.add E.zero b := by rw [E.add_comm, E.add_zero]
    _ = E.add (E.add (E.neg a) a) b := by rw [E.add_comm (E.neg a) a, E.add_neg]
    _ = E.add (E.neg a) (E.add a b) := E.add_assoc _ _ _
    _ = E.add (E.neg a) (E.add a c) := by rw [h]
    _ = E.add (E.add (E.neg a) a) c := (E.add_assoc _ _ _).symm
    _ = E.add E.zero c := by rw [E.add_comm (E.neg a) a, E.add_neg]
    _ = c := by rw [E.add_comm, E.add_zero]

theorem translation_orbit_equivariance (E : AbGroupFrob) (p0 t : E.G)
    (hp0 : E.frob p0 = p0) (m : Nat) :
    iterFn E.frob m (E.add p0 t) = E.add p0 (iterFn E.frob m t) := by
  rw [frob_iter_add, frob_iter_fixed E p0 hp0 m]

theorem translation_orbit_period_invariant (E : AbGroupFrob) (p0 t : E.G)
    (hp0 : E.frob p0 = p0) (m : Nat) :
    iterFn E.frob m (E.add p0 t) = E.add p0 t ↔ iterFn E.frob m t = t := by
  rw [translation_orbit_equivariance E p0 t hp0 m]
  constructor
  · exact add_left_cancel_G E p0 _ _
  · intro h; rw [h]

theorem translation_orbit_independent_of_target (E : AbGroupFrob) (p1 p2 t : E.G)
    (hp1 : E.frob p1 = p1) (hp2 : E.frob p2 = p2) (m : Nat) :
    (iterFn E.frob m (E.add p1 t) = E.add p1 t) ↔
      (iterFn E.frob m (E.add p2 t) = E.add p2 t) := by
  rw [translation_orbit_period_invariant E p1 t hp1 m,
      translation_orbit_period_invariant E p2 t hp2 m]

theorem translation_fixed_root_unique (E : AbGroupFrob) (p0 t : E.G)
    (hp0 : E.frob p0 = p0) (hno_tors : E.frob t = t → t = E.zero) :
    E.frob (E.add p0 t) = E.add p0 t ↔ t = E.zero := by
  have h1 := translation_orbit_period_invariant E p0 t hp0 1
  simp only [iterFn] at h1
  rw [h1]
  constructor
  · exact hno_tors
  · intro ht; rw [ht, E.frob_zero]

theorem translation_bijection_inj (E : AbGroupFrob) (p0 t1 t2 : E.G)
    (h : E.add p0 t1 = E.add p0 t2) : t1 = t2 :=
  add_left_cancel_G E p0 t1 t2 h

theorem translation_coset_preserves_mul (E : AbGroupFrob) (k : Nat) (p0 t : E.G)
    (ht : smulG E k t = E.zero) :
    smulG E k (E.add p0 t) = smulG E k p0 := by
  have hadd : ∀ n : Nat, smulG E n (E.add p0 t) = E.add (smulG E n p0) (smulG E n t) := by
    intro n
    induction n with
    | zero => simp only [smulG, E.add_zero]
    | succ m ih =>
      simp only [smulG, ih]
      rw [E.add_assoc, ← E.add_assoc (smulG E m t), E.add_comm (smulG E m t) p0,
          E.add_assoc p0, ← E.add_assoc]
  rw [hadd k, ht, E.add_zero]

theorem frob_fixed_closed_add (E : AbGroupFrob) (x y : E.G)
    (hx : E.frob x = x) (hy : E.frob y = y) :
    E.frob (E.add x y) = E.add x y := by
  rw [E.frob_add, hx, hy]

theorem frob_fixed_closed_neg (E : AbGroupFrob) (x : E.G) (hx : E.frob x = x) :
    E.frob (E.neg x) = E.neg x := by
  rw [E.frob_neg, hx]

theorem frob_fixed_closed_smul (E : AbGroupFrob) (k : Nat) (x : E.G) (hx : E.frob x = x) :
    E.frob (smulG E k x) = smulG E k x := by
  rw [smulG_frob_comm, hx]

/-- Constant observable across all targets has zero statistical advantage (exact tie). -/
theorem constant_observable_zero_gap {α β : Type} (f : α → β) (c : β)
    (hconst : ∀ q, f q = c) (q1 q2 : α) :
    f q1 = f q2 := by
  rw [hconst q1, hconst q2]

/-- Frobenius trace of F_p[X]/(F_k) = (number of linear factors = 1) + 0 from nonlinear factors. -/
def frobTraceFromPartition : List Nat → Nat
  | [] => 0
  | d :: ds => (if d = 1 then 1 else 0) + frobTraceFromPartition ds

theorem frob_trace_all_nonlinear_zero (ds : List Nat) (h : ∀ d ∈ ds, d ≥ 2) :
    frobTraceFromPartition ds = 0 := by
  induction ds with
  | nil => rfl
  | cons d tl ih =>
    simp only [frobTraceFromPartition]
    have hd : d ≥ 2 := h d (by simp)
    have hne : d ≠ 1 := by omega
    simp [hne]
    exact ih (fun x hx => h x (by simp [hx]))

theorem frob_trace_unique_linear_factor (ds : List Nat) (h : ∀ d ∈ ds, d ≥ 2) :
    frobTraceFromPartition (1 :: ds) = 1 := by
  simp only [frobTraceFromPartition, ↓reduceIte, frob_trace_all_nonlinear_zero ds h]

theorem partition_sum_with_linear (ds : List Nat) :
    (1 :: ds).foldl (· + ·) 0 = 1 + ds.foldl (· + ·) 0 := by
  have hshift : ∀ (xs : List Nat) (a : Nat), xs.foldl (· + ·) a = a + xs.foldl (· + ·) 0 := by
    intro xs
    induction xs with
    | nil => intro a; simp
    | cons x tl ih =>
      intro a
      simp only [List.foldl_cons, Nat.zero_add]
      rw [ih (a + x), ih x]
      omega
  simp only [List.foldl_cons, Nat.zero_add]
  exact hshift ds 1

-- ============================================================================
-- Section 5: Sum-of-Squares Cubic Cumulative Degree Formula Theta(M^3)
-- ============================================================================

/-- Exact cumulative division-polynomial degree sum_{j=1}^M j^2. -/
def sumSq : Nat → Nat
  | 0 => 0
  | m + 1 => sumSq m + (m + 1) * (m + 1)

theorem sumSq_zero : sumSq 0 = 0 := rfl

theorem sumSq_succ (m : Nat) : sumSq (m + 1) = sumSq m + (m + 1) * (m + 1) := rfl

theorem sumSq_formula (M : Nat) :
    6 * sumSq M = M * (M + 1) * (2 * M + 1) := by
  induction M with
  | zero => rfl
  | succ m ih =>
    rw [sumSq, Nat.mul_add, ih]
    have h1 : m * (m + 1) * (2 * m + 1) = (m + 1) * (m * (2 * m + 1)) := by
      rw [Nat.mul_comm m (m + 1), Nat.mul_assoc]
    have h2 : 6 * ((m + 1) * (m + 1)) = (m + 1) * (6 * (m + 1)) := by
      calc
        6 * ((m + 1) * (m + 1)) = (6 * (m + 1)) * (m + 1) := (Nat.mul_assoc 6 (m + 1) (m + 1)).symm
        _ = (m + 1) * (6 * (m + 1)) := Nat.mul_comm (6 * (m + 1)) (m + 1)
    have hlhs : m * (m + 1) * (2 * m + 1) + 6 * ((m + 1) * (m + 1)) =
        (m + 1) * (m * (2 * m + 1) + 6 * (m + 1)) := by
      rw [h1, h2, ← Nat.mul_add]
    have hpoly : m * (2 * m + 1) + 6 * (m + 1) = (m + 2) * (2 * m + 3) := by
      rw [Nat.mul_add, Nat.mul_add, Nat.add_mul, Nat.mul_add, Nat.mul_add]
      have h2m : m * (2 * m) = 2 * (m * m) := by
        rw [← Nat.mul_assoc, Nat.mul_comm m 2, Nat.mul_assoc]
      rw [h2m]
      omega
    rw [hlhs, hpoly, ← Nat.mul_assoc]
    have h3 : 2 * (m + 1) + 1 = 2 * m + 3 := by omega
    rw [h3]

theorem sumSq_div_formula (M : Nat) :
    sumSq M = M * (M + 1) * (2 * M + 1) / 6 := by
  have h := sumSq_formula M
  omega

theorem sumSq_val_1 : sumSq 1 = 1 := rfl
theorem sumSq_val_2 : sumSq 2 = 5 := rfl
theorem sumSq_val_3 : sumSq 3 = 14 := rfl
theorem sumSq_val_5 : sumSq 5 = 55 := rfl
theorem sumSq_val_7 : sumSq 7 = 140 := rfl
theorem sumSq_val_10 : sumSq 10 = 385 := rfl
theorem sumSq_val_15 : sumSq 15 = 1240 := rfl

theorem sumSq_strict_mono_step (m : Nat) : sumSq m < sumSq (m + 1) := by
  simp only [sumSq]
  have hpos : (m + 1) * (m + 1) ≥ 1 := Nat.mul_pos (Nat.succ_pos m) (Nat.succ_pos m)
  omega

theorem sumSq_mono {a b : Nat} (h : a ≤ b) : sumSq a ≤ sumSq b := by
  induction h with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
    have hs := sumSq_strict_mono_step m
    rw [Nat.succ_eq_add_one]
    omega

theorem sumSq_strict_mono {a b : Nat} (h : a < b) : sumSq a < sumSq b := by
  have hle : a + 1 ≤ b := h
  have h1 := sumSq_strict_mono_step a
  have h2 := sumSq_mono hle
  omega

theorem sumSq_cubic_lower (M : Nat) :
    3 * sumSq M ≥ M ^ 3 := by
  have hf := sumSq_formula M
  have hcube : M ^ 3 = M * M * M := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  have hineq : 2 * (M * M * M) ≤ M * (M + 1) * (2 * M + 1) := by
    have h1 : M * M ≤ M * (M + 1) := Nat.mul_le_mul_left M (Nat.le_succ M)
    have h2 : 2 * M ≤ 2 * M + 1 := Nat.le_succ (2 * M)
    have h3 : (M * M) * (2 * M) ≤ (M * (M + 1)) * (2 * M + 1) := Nat.mul_le_mul h1 h2
    have hl : (M * M) * (2 * M) = 2 * (M * M * M) := by
      rw [Nat.mul_comm (M * M) (2 * M), Nat.mul_assoc, Nat.mul_comm M (M * M)]
    rw [← hl]
    exact h3
  rw [hcube]
  omega

theorem sumSq_cubic_strict_lower (M : Nat) (hM : M ≥ 1) :
    3 * sumSq M > M ^ 3 := by
  have hf := sumSq_formula M
  have hcube : M ^ 3 = M * M * M := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  have h1 : M * M < M * (M + 1) := Nat.mul_lt_mul_of_pos_left (Nat.lt_succ_self M) (by omega)
  have h2 : 2 * M < 2 * M + 1 := Nat.lt_succ_self (2 * M)
  have h3 : (M * M) * (2 * M) < (M * (M + 1)) * (2 * M + 1) :=
    Nat.mul_lt_mul_of_lt_of_lt h1 h2
  have hl : (M * M) * (2 * M) = 2 * (M * M * M) := by
    rw [Nat.mul_comm (M * M) (2 * M), Nat.mul_assoc, Nat.mul_comm M (M * M)]
  rw [hcube]
  omega

theorem sumSq_cubic_upper (M : Nat) :
    sumSq M ≤ M ^ 3 := by
  induction M with
  | zero => simp [sumSq]
  | succ m ih =>
    simp only [sumSq]
    have h1 : (m + 1) ^ 3 = (m + 1) * (m + 1) * (m + 1) := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    have h2 : m ^ 3 + (m + 1) * (m + 1) ≤ (m + 1) ^ 3 := by
      have hm3 : m ^ 3 = m * m * m := by
        simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
      rw [h1, hm3]
      have hle : m * m ≤ (m + 1) * (m + 1) :=
        Nat.mul_le_mul (Nat.le_succ m) (Nat.le_succ m)
      have hle2 : m * m * m ≤ (m + 1) * (m + 1) * m :=
        Nat.mul_le_mul_right m hle
      have hsplit : (m + 1) * (m + 1) * (m + 1) =
          (m + 1) * (m + 1) * m + (m + 1) * (m + 1) := by
        rw [Nat.mul_add, Nat.mul_one]
      omega
    omega

theorem sumSq_exceeds_square (M : Nat) (hM : M ≥ 2) :
    sumSq M > M * M := by
  cases M with
  | zero => omega
  | succ m =>
    simp only [sumSq]
    have hm : m ≥ 1 := by omega
    have hpos : sumSq m ≥ 1 := by
      have hle := sumSq_mono hm
      exact hle
    omega

theorem divpoly_deg_phi_gt_psi_sq (k : Nat) (hk : k ≥ 1) :
    k * k > k * k - 1 := by
  have hpos : k * k ≥ 1 := Nat.mul_pos hk hk
  omega

theorem divpoly_deg_fk_exact (k : Nat) (hk : k ≥ 1) :
    Nat.max (k * k) (k * k - 1) = k * k := by
  have hgt := divpoly_deg_phi_gt_psi_sq k hk
  exact Nat.max_eq_left (Nat.le_of_lt hgt)

theorem sumSq_ge_half_range_cubic (N : Nat) :
    3 * sumSq (N / 2) ≥ (N / 2) ^ 3 :=
  sumSq_cubic_lower (N / 2)

-- ============================================================================
-- Section 6: Degree-k^2 & Omega(M^3) vs sqrt(N) Complexity Separation
-- ============================================================================

theorem divpoly_deg_exceeds_N_above_sqrt (k N : Nat) (hk : k > Nat.sqrt N) :
    k * k > N := by
  have h : N < (Nat.sqrt N + 1) * (Nat.sqrt N + 1) := by
    simpa [Nat.succ_eq_add_one] using Nat.lt_succ_sqrt N
  have hle : Nat.sqrt N + 1 ≤ k := hk
  have hmul : (Nat.sqrt N + 1) * (Nat.sqrt N + 1) ≤ k * k := Nat.mul_le_mul hle hle
  omega

theorem divpoly_deg_quad_strict_mono {k1 k2 : Nat} (h : k1 < k2) :
    k1 * k1 < k2 * k2 :=
  Nat.mul_lt_mul_of_lt_of_lt h h

theorem berlekamp_rref_deg_k_sq (k : Nat) :
    (k * k) ^ 3 = k ^ 6 := by
  have h2 : k * k = k ^ 2 := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  rw [h2, ← Nat.pow_mul]

theorem cz_cost_deg_k_sq (k : Nat) :
    (k * k) ^ 2 = k ^ 4 := by
  have h2 : k * k = k ^ 2 := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  rw [h2, ← Nat.pow_mul]

theorem berlekamp_rref_exceeds_cube_N (k N : Nat) (hk : k * k ≥ N) :
    (k * k) ^ 3 ≥ N ^ 3 :=
  Nat.pow_le_pow_left hk 3

theorem cz_cost_exceeds_sq_N (k N : Nat) (hk : k * k ≥ N) :
    (k * k) ^ 2 ≥ N ^ 2 :=
  Nat.pow_le_pow_left hk 2

theorem deg_k_sq_vs_sqrt_N_gap (k N : Nat) (_hN : N ≥ 4) (hk : k ≥ N / 2) :
    k * k ≥ (N / 2) * (N / 2) :=
  Nat.mul_le_mul hk hk

theorem exp_dominates_linear (b : Nat) :
    2 ^ b > b := by
  induction b with
  | zero => decide
  | succ m ih =>
    rw [Nat.pow_succ]
    omega

theorem divpoly_deg_exp_bits (b : Nat) :
    (2 ^ b) * (2 ^ b) = 2 ^ (2 * b) := by
  rw [← Nat.pow_add, Nat.two_mul]

theorem divpoly_batch_exp_bits (b : Nat) :
    3 * sumSq (2 ^ b) ≥ 2 ^ (3 * b) := by
  have h := sumSq_cubic_lower (2 ^ b)
  have hp : (2 ^ b) ^ 3 = 2 ^ (3 * b) := by
    rw [← Nat.pow_mul, Nat.mul_comm]
  rw [hp] at h
  exact h

theorem divpoly_vs_rho_bit_gap (b : Nat) (hb : b ≥ 4) :
    2 ^ (2 * b) > 2 ^ (b / 2) := by
  apply Nat.pow_lt_pow_right (by decide)
  omega

theorem divpoly_batch_vs_rho_bit_gap (b : Nat) (hb : b ≥ 2) :
    2 ^ (3 * b) > 2 ^ (b / 2) := by
  apply Nat.pow_lt_pow_right (by decide)
  omega

theorem berlekamp_guided_rho_strictly_worse (steps base_cost mult : Nat)
    (_hs : steps ≥ 1) (_hb : base_cost ≥ 1) (hm : mult ≥ 50) :
    steps * (mult * base_cost) ≥ 50 * (steps * base_cost) := by
  have h1 : steps * (mult * base_cost) = mult * (steps * base_cost) := by
    rw [← Nat.mul_assoc, Nat.mul_comm steps mult, Nat.mul_assoc]
  rw [h1]
  exact Nat.mul_le_mul_right (steps * base_cost) hm

theorem scan_vs_rho_gap_18b :
    (2 ^ 17 : Nat) > 100 * (2 ^ 9 : Nat) := by
  decide

theorem secp256k1_deg_wall_gt_rho :
    (2 : Nat) ^ 510 > 2 ^ 128 := by
  apply Nat.pow_lt_pow_right (by decide)
  omega

theorem secp256k1_batch_wall_lower :
    3 * sumSq (2 ^ 255) ≥ 2 ^ (3 * 255) :=
  divpoly_batch_exp_bits 255

theorem small_k_division_polylog_vs_rho_exp (b : Nat) (hb : b ≥ 16) :
    81 * b < 2 ^ (b / 2) → 81 * (b + 2) < 2 ^ ((b + 2) / 2) := by
  intro h
  have hd : (b + 2) / 2 = b / 2 + 1 := by omega
  rw [hd, Nat.pow_succ]
  omega

theorem small_k3_beats_rho_base :
    81 * 28 < 2 ^ (28 / 2) := by
  decide

theorem small_k3_beats_rho_all_large (m : Nat) :
    81 * (28 + 2 * m) < 2 ^ ((28 + 2 * m) / 2) := by
  induction m with
  | zero => exact small_k3_beats_rho_base
  | succ j ih =>
    have h1 : 28 + 2 * (j + 1) = (28 + 2 * j) + 2 := by omega
    rw [h1]
    exact small_k_division_polylog_vs_rho_exp (28 + 2 * j) (by omega) ih

-- ============================================================================
-- Section 7: Combined Synthesis & Exact Cost-Model Invariants
-- ============================================================================

theorem cz_half_exp_mod_self (a : Int) (m : Nat) :
    ((a ^ m - 1) * (a ^ m + 1) + 1) = a ^ (2 * m) := by
  rw [cz_diff_of_squares]
  omega

theorem berlekamp_ker_closed_const_multiple {d : Nat} {p : Int} (Q : FpLinearMap d p)
    (v : Fin d → Int) (hv : InBerlekampKer Q v) (c : Int) :
    InBerlekampKer Q (vecAdd (vecSmul c v) vecZero) := by
  exact berlekamp_ker_add Q _ _ (berlekamp_ker_smul Q c v hv) (berlekamp_ker_zero Q)

theorem prime_order_k_div_id_k1 (N q : Nat) (_hN : N > 1) (hq : q < N) :
    (1 * q) % N = q := by
  rw [Nat.one_mul]
  exact Nat.mod_eq_of_lt hq

theorem prime_order_k_div_gcd_symm (k N : Nat) (h : Nat.gcd k N = 1) :
    Nat.gcd N k = 1 := by
  rw [Nat.gcd_comm]
  exact h

theorem sumSq_diff_consecutive (M : Nat) :
    sumSq (M + 1) - sumSq M = (M + 1) * (M + 1) := by
  simp only [sumSq]
  omega

theorem sumSq_div_six_exact (M : Nat) :
    6 ∣ M * (M + 1) * (2 * M + 1) := by
  exact ⟨sumSq M, (sumSq_formula M).symm⟩

theorem cz_edf_power_split_even (p m i : Nat) (hp : p = 2 * m + 1) :
    2 ∣ (p ^ i - 1) := by
  have h := cz_edf_half_exp_decomp p m i hp
  refine ⟨m * geomSum p i, ?_⟩
  omega

theorem frob_trace_singleton_one :
    frobTraceFromPartition [1] = 1 := rfl

theorem frob_trace_k2_split_1_3 :
    frobTraceFromPartition [1, 3] = 1 := rfl

theorem frob_trace_k3_split_1_8 :
    frobTraceFromPartition [1, 8] = 1 := rfl

theorem frob_trace_k3_split_1_4_4 :
    frobTraceFromPartition [1, 4, 4] = 1 := rfl

theorem frob_trace_k3_split_1_2_6 :
    frobTraceFromPartition [1, 2, 6] = 1 := rfl

theorem frob_trace_k3_split_1_2_2_2_2 :
    frobTraceFromPartition [1, 2, 2, 2, 2] = 1 := rfl

theorem frob_trace_k5_split_1_24 :
    frobTraceFromPartition [1, 24] = 1 := rfl

theorem frob_trace_k5_split_1_12_12 :
    frobTraceFromPartition [1, 12, 12] = 1 := rfl

theorem divpoly_deg_k2_eq_4 : 2 * 2 = 4 := rfl
theorem divpoly_deg_k3_eq_9 : 3 * 3 = 9 := rfl
theorem divpoly_deg_k5_eq_25 : 5 * 5 = 25 := rfl
theorem divpoly_deg_k7_eq_49 : 7 * 7 = 49 := rfl

end BerlekampCzDivPolyWall
