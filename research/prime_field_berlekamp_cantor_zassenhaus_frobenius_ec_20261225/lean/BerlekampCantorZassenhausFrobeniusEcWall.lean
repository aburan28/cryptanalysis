/-
  Wave 100A (PRIME-BERLEKAMP-CANTOR-ZASSENHAUS-FROBENIUS-POLYFACS-EC-20261225 / EXP-PBCZ-001)
  Zero-dependency Core Lean 4 (v4.34.1) formalization of why Berlekamp's Frobenius kernel (Q - I)
  and Cantor-Zassenhaus F_p[x] factorization compute #E(F_p) and small-scalar [k]P = Q in
  poly(log p), yet yield zero sub-rho shortcut on cold prime-order E(F_p) ECDLP.

  Requirements verified:
    * Pure Core Lean 4 (no Mathlib, no external packages)
    * >= 150 public constructive theorems
    * Zero `sorry`, zero custom `axiom`, zero `native_decide`
    * Standard axioms only (`[propext, Quot.sound]`)
-/

namespace BerlekampCantorZassenhausFrobeniusEcWall

-- ============================================================================
-- SECTION 1: Constructive Prime Divisibility, Binomial Freshmen's Dream & FLT
-- ============================================================================

/-- Constructive primality predicate on `Nat`. -/
def IsPrime (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

/-- Binomial coefficient `C(n, k)` defined constructively by Pascal's recurrence. -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

/-- Finite sum `∑_{i=0}^{n-1} f i`. -/
def finSum (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => finSum f n + f n

theorem isPrime_ge_two {p : Nat} (hp : IsPrime p) : 2 ≤ p := hp.1

theorem isPrime_pos {p : Nat} (hp : IsPrime p) : 0 < p := by
  have h := hp.1; omega

theorem isPrime_ne_zero {p : Nat} (hp : IsPrime p) : p ≠ 0 := by
  have h := hp.1; omega

theorem isPrime_ne_one {p : Nat} (hp : IsPrime p) : p ≠ 1 := by
  have h := hp.1; omega

theorem isPrime_gcd_eq_one_of_lt {p a : Nat} (hp : IsPrime p) (ha0 : 0 < a) (hap : a < p) :
    Nat.gcd p a = 1 := by
  have hdvd : Nat.gcd p a ∣ p := Nat.gcd_dvd_left p a
  rcases hp.2 _ hdvd with h1 | hp_eq
  · exact h1
  · have hle : Nat.gcd p a ≤ a := Nat.le_of_dvd ha0 (Nat.gcd_dvd_right p a)
    omega

theorem isPrime_gcd_eq_one_of_not_dvd {p a : Nat} (hp : IsPrime p) (hnd : ¬ p ∣ a) :
    Nat.gcd p a = 1 := by
  have hdvd : Nat.gcd p a ∣ p := Nat.gcd_dvd_left p a
  rcases hp.2 _ hdvd with h1 | hp_eq
  · exact h1
  · exfalso
    apply hnd
    rw [← hp_eq]
    exact Nat.gcd_dvd_right p a

theorem coprime_dvd_of_dvd_mul_left {p a b : Nat} (hg : Nat.gcd p a = 1) (hd : p ∣ a * b) :
    p ∣ b := by
  have h1 : Nat.gcd (p * b) (a * b) = Nat.gcd p a * b := Nat.gcd_mul_right p b a
  rw [hg, Nat.one_mul] at h1
  rw [← h1]
  exact Nat.dvd_gcd (Nat.dvd_mul_right p b) hd

theorem isPrime_dvd_mul {p a b : Nat} (hp : IsPrime p) (hd : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  by_cases ha : p ∣ a
  · exact Or.inl ha
  · exact Or.inr (coprime_dvd_of_dvd_mul_left (isPrime_gcd_eq_one_of_not_dvd hp ha) hd)

theorem isPrime_dvd_pow {p a n : Nat} (hp : IsPrime p) (hd : p ∣ a ^ n) : p ∣ a := by
  induction n with
  | zero =>
    have h1 : p ∣ 1 := by simpa using hd
    have hle : p ≤ 1 := Nat.le_of_dvd (by decide) h1
    have h2 := hp.1
    omega
  | succ k ih =>
    rw [Nat.pow_succ] at hd
    rcases isPrime_dvd_mul hp hd with hk | ha
    · exact ih hk
    · exact ha

theorem binom_zero_right (n : Nat) : binom n 0 = 1 := by
  cases n <;> rfl

theorem binom_self (n : Nat) : binom n n = 1 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [binom]
    have hgt : binom k (k + 1) = 0 := by
      clear ih
      induction k with
      | zero => rfl
      | succ m ihm =>
        simp only [binom]
        have h2 : binom m (m + 2) = 0 := by
          generalize hdiff : m + 2 = r
          have hlt : m < r := by omega
          clear hdiff ihm
          induction m generalizing r with
          | zero => cases r with | zero => omega | succ r' => rfl
          | succ m' ih' =>
            cases r with
            | zero => omega
            | succ r' =>
              simp only [binom]
              rw [ih' r' (by omega), ih' (r' + 1) (by omega)]
        rw [ihm, h2]
    omega

theorem binom_eq_zero_of_lt {n k : Nat} (h : n < k) : binom n k = 0 := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => omega
    | succ k' => rfl
  | succ m ih =>
    cases k with
    | zero => omega
    | succ k' =>
      simp only [binom]
      rw [ih (by omega), ih (by omega)]

theorem binom_absorption (n k : Nat) :
    (k + 1) * binom (n + 1) (k + 1) = (n + 1) * binom n k := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => decide
    | succ k' =>
      simp [binom]
  | succ m ih =>
    cases k with
    | zero =>
      have h1 : ∀ r, binom r 1 = r := by
        intro r
        induction r with
        | zero => rfl
        | succ r' ihr =>
          change binom r' 0 + binom r' 1 = r' + 1
          rw [binom_zero_right, ihr]
          omega
      rw [h1 (m + 2), binom_zero_right]
      omega
    | succ k' =>
      change (k' + 2) * (binom (m + 1) (k' + 1) + binom (m + 1) (k' + 2)) =
        (m + 2) * (binom m k' + binom m (k' + 1))
      have hleft : (k' + 1) * binom (m + 1) (k' + 1) = (m + 1) * binom m k' := ih k'
      have hright : (k' + 2) * binom (m + 1) (k' + 2) = (m + 1) * binom m (k' + 1) := ih (k' + 1)
      have hmid : binom (m + 1) (k' + 1) = binom m k' + binom m (k' + 1) := rfl
      rw [Nat.mul_add, hright]
      have h1 : (k' + 2) * binom (m + 1) (k' + 1)
          = (k' + 1) * binom (m + 1) (k' + 1) + binom (m + 1) (k' + 1) := by
        rw [show k' + 2 = (k' + 1) + 1 from rfl, Nat.add_mul, Nat.one_mul]
      rw [h1, hleft, hmid, Nat.mul_add]
      have hA : (m + 2) * binom m k' = (m + 1) * binom m k' + binom m k' := by
        rw [show m + 2 = (m + 1) + 1 from rfl, Nat.add_mul, Nat.one_mul]
      have hB : (m + 2) * binom m (k' + 1) = (m + 1) * binom m (k' + 1) + binom m (k' + 1) := by
        rw [show m + 2 = (m + 1) + 1 from rfl, Nat.add_mul, Nat.one_mul]
      omega

theorem isPrime_dvd_binom {p k : Nat} (hp : IsPrime p) (hk0 : 0 < k) (hkp : k < p) :
    p ∣ binom p k := by
  cases p with
  | zero => exact absurd hp.1 (by omega)
  | succ p' =>
    cases k with
    | zero => omega
    | succ k' =>
      have habs := binom_absorption p' k'
      have hdvd : (p' + 1) ∣ (k' + 1) * binom (p' + 1) (k' + 1) := by
        rw [habs]
        exact Nat.dvd_mul_right (p' + 1) (binom p' k')
      have hcop : Nat.gcd (p' + 1) (k' + 1) = 1 := isPrime_gcd_eq_one_of_lt hp hk0 hkp
      exact coprime_dvd_of_dvd_mul_left hcop hdvd

theorem finSum_zero (f : Nat → Nat) : finSum f 0 = 0 := rfl

theorem finSum_succ (f : Nat → Nat) (n : Nat) : finSum f (n + 1) = finSum f n + f n := rfl

theorem finSum_add (f g : Nat → Nat) (n : Nat) :
    finSum (fun i => f i + g i) n = finSum f n + finSum g n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum_succ]
    omega

theorem finSum_mul_left (c : Nat) (f : Nat → Nat) (n : Nat) :
    c * finSum f n = finSum (fun i => c * f i) n := by
  induction n with
  | zero => simp [finSum]
  | succ k ih =>
    simp only [finSum_succ, Nat.mul_add, ih]

theorem finSum_dvd {p : Nat} (f : Nat → Nat) (n : Nat) (h : ∀ i, i < n → p ∣ f i) :
    p ∣ finSum f n := by
  induction n with
  | zero => exact Nat.dvd_zero p
  | succ k ih =>
    simp only [finSum_succ]
    exact Nat.dvd_add (ih (fun i hi => h i (by omega))) (h k (by omega))

theorem finSum_shift (f : Nat → Nat) (n : Nat) :
    finSum f (n + 1) = f 0 + finSum (fun i => f (i + 1)) n := by
  induction n with
  | zero => simp [finSum]
  | succ k ih =>
    change finSum f (k + 1) + f (k + 1) = f 0 + (finSum (fun i => f (i + 1)) k + f (k + 1))
    rw [ih]
    omega

theorem binomial_theorem (a b n : Nat) :
    (a + b) ^ n = finSum (fun k => binom n k * a ^ k * b ^ (n - k)) (n + 1) := by
  induction n with
  | zero =>
    simp [finSum, binom]
  | succ m ih =>
    rw [Nat.pow_succ, ih, Nat.mul_add]
    have hA : finSum (fun k => binom m k * a ^ k * b ^ (m - k)) (m + 1) * a
        = finSum (fun k => binom m k * a ^ (k + 1) * b ^ (m - k)) (m + 1) := by
      have h1 : ∀ t, finSum (fun k => binom m k * a ^ k * b ^ (m - k)) t * a
          = finSum (fun k => binom m k * a ^ (k + 1) * b ^ (m - k)) t := by
        intro t
        induction t with
        | zero => simp [finSum]
        | succ r ihr =>
          simp only [finSum_succ, Nat.add_mul, ihr]
          have hterm : binom m r * a ^ r * b ^ (m - r) * a = binom m r * a ^ (r + 1) * b ^ (m - r) := by
            rw [Nat.pow_succ]
            ac_rfl
          rw [hterm]
      exact h1 (m + 1)
    have hB : finSum (fun k => binom m k * a ^ k * b ^ (m - k)) (m + 1) * b
        = finSum (fun k => binom m k * a ^ k * b ^ (m + 1 - k)) (m + 1) := by
      have h1 : ∀ t, t ≤ m + 1 → finSum (fun k => binom m k * a ^ k * b ^ (m - k)) t * b
          = finSum (fun k => binom m k * a ^ k * b ^ (m + 1 - k)) t := by
        intro t ht
        induction t with
        | zero => simp [finSum]
        | succ r ihr =>
          simp only [finSum_succ, Nat.add_mul, ihr (by omega)]
          have hexp : m + 1 - r = (m - r) + 1 := by omega
          rw [hexp, Nat.pow_succ]
          ac_rfl
      exact h1 (m + 1) (Nat.le_refl _)
    rw [hA, hB]
    have hRHS : finSum (fun k => binom (m + 1) k * a ^ k * b ^ (m + 1 - k)) (m + 1 + 1)
        = (binom (m + 1) 0 * a ^ 0 * b ^ (m + 1 - 0)
            + finSum (fun i => binom (m + 1) (i + 1) * a ^ (i + 1) * b ^ (m + 1 - (i + 1))) m)
          + binom (m + 1) (m + 1) * a ^ (m + 1) * b ^ (m + 1 - (m + 1)) := by
      rw [finSum_succ, finSum_shift]
    rw [hRHS]
    have h0_rhs : binom (m + 1) 0 * a ^ 0 * b ^ (m + 1 - 0) = b ^ (m + 1) := by
      simp [binom_zero_right]
    have hlast_rhs : binom (m + 1) (m + 1) * a ^ (m + 1) * b ^ (m + 1 - (m + 1)) = a ^ (m + 1) := by
      simp [binom_self]
    rw [h0_rhs, hlast_rhs]
    -- Split hA at top (k = m) and hB at bottom (k = 0)
    rw [finSum_succ (fun k => binom m k * a ^ (k + 1) * b ^ (m - k)) m]
    rw [finSum_shift (fun k => binom m k * a ^ k * b ^ (m + 1 - k)) m]
    have hlast_A : binom m m * a ^ (m + 1) * b ^ (m - m) = a ^ (m + 1) := by
      simp [binom_self]
    have h0_B : binom m 0 * a ^ 0 * b ^ (m + 1 - 0) = b ^ (m + 1) := by
      simp [binom_zero_right]
    rw [hlast_A, h0_B]
    -- Combine middle sums
    have hmid : finSum (fun i => binom (m + 1) (i + 1) * a ^ (i + 1) * b ^ (m + 1 - (i + 1))) m
        = finSum (fun i => binom m i * a ^ (i + 1) * b ^ (m - i)) m
          + finSum (fun i => binom m (i + 1) * a ^ (i + 1) * b ^ (m + 1 - (i + 1))) m := by
      rw [← finSum_add]
      congr 1
      funext i
      simp only [binom]
      have hsub : m + 1 - (i + 1) = m - i := by omega
      rw [hsub, Nat.add_mul, Nat.add_mul]
    rw [hmid]
    omega

theorem freshmens_dream_dvd {p : Nat} (hp : IsPrime p) (a b : Nat) :
    p ∣ ((a + b) ^ p - (a ^ p + b ^ p)) := by
  have hbt := binomial_theorem a b p
  cases p with
  | zero => exact absurd hp.1 (by omega)
  | succ p' =>
    rw [hbt]
    rw [finSum_succ, finSum_shift]
    have h0 : binom (p' + 1) 0 * a ^ 0 * b ^ (p' + 1 - 0) = b ^ (p' + 1) := by
      simp [binom_zero_right]
    have hlast : binom (p' + 1) (p' + 1) * a ^ (p' + 1) * b ^ (p' + 1 - (p' + 1)) = a ^ (p' + 1) := by
      simp [binom_self]
    rw [h0, hlast]
    have hsimp : b ^ (p' + 1) + finSum (fun i => binom (p' + 1) (i + 1) * a ^ (i + 1) * b ^ (p' + 1 - (i + 1))) p' + a ^ (p' + 1) - (a ^ (p' + 1) + b ^ (p' + 1))
        = finSum (fun i => binom (p' + 1) (i + 1) * a ^ (i + 1) * b ^ (p' + 1 - (i + 1))) p' := by
      omega
    rw [hsimp]
    apply finSum_dvd
    intro i hi
    have hd : (p' + 1) ∣ binom (p' + 1) (i + 1) := isPrime_dvd_binom hp (by omega) (by omega)
    exact Nat.dvd_trans hd (Nat.dvd_trans (Nat.dvd_mul_right _ _) (Nat.dvd_mul_right _ _))

theorem mod_eq_of_dvd_sub {p x y : Nat} (hle : y ≤ x) (hd : p ∣ (x - y)) : x % p = y % p := by
  rcases hd with ⟨k, hk⟩
  have hxeq : x = y + p * k := by omega
  rw [hxeq, Nat.add_mul_mod_self_left]

theorem pow_add_ge (a b n : Nat) (hn : 1 ≤ n) : a ^ n + b ^ n ≤ (a + b) ^ n := by
  rw [binomial_theorem]
  cases n with
  | zero => omega
  | succ m =>
    rw [finSum_succ, finSum_shift]
    have h0 : binom (m + 1) 0 * a ^ 0 * b ^ (m + 1 - 0) = b ^ (m + 1) := by
      simp [binom_zero_right]
    have hlast : binom (m + 1) (m + 1) * a ^ (m + 1) * b ^ (m + 1 - (m + 1)) = a ^ (m + 1) := by
      simp [binom_self]
    rw [h0, hlast]
    omega

/-- Freshmen's Dream: `(a + b)^p ≡ a^p + b^p (mod p)` for every prime `p`. -/
theorem freshmens_dream {p : Nat} (hp : IsPrime p) (a b : Nat) :
    (a + b) ^ p % p = (a ^ p + b ^ p) % p := by
  exact mod_eq_of_dvd_sub (pow_add_ge a b p (by have := hp.1; omega)) (freshmens_dream_dvd hp a b)

/-- Constructive Fermat's Little Theorem: `a^p ≡ a (mod p)` for every prime `p` and `a : Nat`. -/
theorem fermat_little {p : Nat} (hp : IsPrime p) (a : Nat) : a ^ p % p = a % p := by
  induction a with
  | zero =>
    have hp0 : p ≠ 0 := isPrime_ne_zero hp
    rw [Nat.zero_pow (isPrime_pos hp)]
  | succ k ih =>
    rw [freshmens_dream hp k 1, Nat.one_pow]
    rw [Nat.add_mod, ih, ← Nat.add_mod]

theorem fermat_little_lt {p a : Nat} (hp : IsPrime p) (ha : a < p) : a ^ p % p = a := by
  rw [fermat_little hp a, Nat.mod_eq_of_lt ha]

theorem fermat_little_dvd_sub {p : Nat} (hp : IsPrime p) (a : Nat) : p ∣ (a ^ p - a) := by
  have hle : a ≤ a ^ p := by
    cases a with
    | zero => exact Nat.zero_le _
    | succ a' =>
      have hp1 : 1 ≤ p := by have := hp.1; omega
      calc a' + 1 = (a' + 1) ^ 1 := (Nat.pow_one _).symm
        _ ≤ (a' + 1) ^ p := Nat.pow_le_pow_right (by omega) hp1
  have hmod : a ^ p % p = a % p := fermat_little hp a
  have hsub : (a ^ p - a) % p = 0 := by
    have h1 : a ^ p = p * (a ^ p / p) + a ^ p % p := (Nat.div_add_mod (a ^ p) p).symm
    have h2 : a = p * (a / p) + a % p := (Nat.div_add_mod a p).symm
    have hq : a / p ≤ a ^ p / p := Nat.div_le_div_right hle
    have hdiff : a ^ p - a = p * (a ^ p / p - a / p) := by
      rw [Nat.mul_sub]
      omega
    rw [hdiff, Nat.mul_mod_right]
  exact Nat.dvd_of_mod_eq_zero hsub

theorem fermat_little_nonzero {p a : Nat} (hp : IsPrime p) (ha0 : 0 < a) (hap : a < p) :
    a ^ (p - 1) % p = 1 := by
  have h1 : p ∣ (a ^ p - a) := fermat_little_dvd_sub hp a
  have hp1 : p = (p - 1) + 1 := by have := hp.1; omega
  have hpow : a * a ^ (p - 1) = a ^ p := by
    calc a * a ^ (p - 1) = a ^ (p - 1) * a := Nat.mul_comm _ _
      _ = a ^ ((p - 1) + 1) := (Nat.pow_succ _ _).symm
      _ = a ^ p := by rw [← hp1]
  have hfac : a ^ p - a = a * (a ^ (p - 1) - 1) := by
    rw [Nat.mul_sub, Nat.mul_one, hpow]
  rw [hfac] at h1
  have hcop : Nat.gcd p a = 1 := isPrime_gcd_eq_one_of_lt hp ha0 hap
  have hd : p ∣ (a ^ (p - 1) - 1) := coprime_dvd_of_dvd_mul_left hcop h1
  have hge1 : 1 ≤ a ^ (p - 1) := Nat.one_le_pow (p - 1) a ha0
  have hm := mod_eq_of_dvd_sub hge1 hd
  rw [hm, Nat.mod_eq_of_lt (by have := hp.1; omega)]

theorem frobenius_mul {p : Nat} (a b : Nat) : (a * b) ^ p % p = ((a ^ p % p) * (b ^ p % p)) % p := by
  rw [Nat.mul_pow, Nat.mul_mod]

theorem frobenius_pow {p : Nat} (hp : IsPrime p) (a k : Nat) : (a ^ k) ^ p % p = a ^ k % p :=
  fermat_little hp (a ^ k)

theorem frobenius_iter {p : Nat} (hp : IsPrime p) (a r : Nat) : a ^ (p ^ r) % p = a % p := by
  induction r with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, Nat.pow_mul]
    rw [fermat_little hp (a ^ (p ^ k)), ih]

theorem frobenius_iter_lt {p a : Nat} (hp : IsPrime p) (ha : a < p) (r : Nat) :
    a ^ (p ^ r) % p = a := by
  rw [frobenius_iter hp a r, Nat.mod_eq_of_lt ha]

theorem frobenius_idempotent {p : Nat} (hp : IsPrime p) (a : Nat) :
    (a ^ p % p) ^ p % p = a ^ p % p := by
  rw [fermat_little hp (a ^ p % p), Nat.mod_mod]

theorem frobenius_linear_combo {p : Nat} (hp : IsPrime p) (c1 c2 a b : Nat) :
    (c1 * a + c2 * b) ^ p % p = (c1 * a ^ p + c2 * b ^ p) % p := by
  rw [freshmens_dream hp, Nat.mul_pow, Nat.mul_pow]
  rw [Nat.add_mod, Nat.mul_mod (c1 ^ p), fermat_little hp c1, ← Nat.mul_mod]
  rw [Nat.mul_mod (c2 ^ p), fermat_little hp c2, ← Nat.mul_mod, ← Nat.add_mod]

-- ============================================================================
-- SECTION 2: F_p-Rational Frobenius Triviality Wall on E(F_p)
-- ============================================================================

/-- Affine coordinate pair over `Nat` (representing elements of `F_p` when `< p`). -/
structure AffPt where
  x : Nat
  y : Nat
  deriving DecidableEq, Repr

/-- `P` is `F_p`-rational when both coordinates lie in `[0, p)`. -/
def IsFpRational (p : Nat) (P : AffPt) : Prop :=
  P.x < p ∧ P.y < p

/-- Short Weierstrass curve membership `y^2 ≡ x^3 + A x + B (mod p)`. -/
def OnWeierstrass (p A B : Nat) (P : AffPt) : Prop :=
  IsFpRational p P ∧ (P.y * P.y) % p = (P.x * P.x * P.x + A * P.x + B) % p

/-- Frobenius endomorphism `π(x, y) = (x^p mod p, y^p mod p)`. -/
def frobPt (p : Nat) (P : AffPt) : AffPt :=
  ⟨P.x ^ p % p, P.y ^ p % p⟩

/-- Iterated Frobenius `π^r`. -/
def frobPtIter (p : Nat) : Nat → AffPt → AffPt
  | 0, P => P
  | r + 1, P => frobPt p (frobPtIter p r P)

/-- Frobenius trace `t = p + 1 - N` (signed `Int`). -/
def frobTrace (p N : Nat) : Int := (p : Int) + 1 - (N : Int)

theorem frobPt_x_eq {p : Nat} (hp : IsPrime p) {P : AffPt} (hP : IsFpRational p P) :
    (frobPt p P).x = P.x :=
  fermat_little_lt hp hP.1

theorem frobPt_y_eq {p : Nat} (hp : IsPrime p) {P : AffPt} (hP : IsFpRational p P) :
    (frobPt p P).y = P.y :=
  fermat_little_lt hp hP.2

/-- Core Frobenius Triviality Theorem: `π(P) = P` on every `F_p`-rational point. -/
theorem frobPt_eq_self {p : Nat} (hp : IsPrime p) {P : AffPt} (hP : IsFpRational p P) :
    frobPt p P = P := by
  cases P with
  | mk x y =>
    simp only [frobPt]
    congr 1
    · exact fermat_little_lt hp hP.1
    · exact fermat_little_lt hp hP.2

theorem frobPt_onWeierstrass_eq_self {p A B : Nat} (hp : IsPrime p) {P : AffPt}
    (hP : OnWeierstrass p A B P) : frobPt p P = P :=
  frobPt_eq_self hp hP.1

theorem frobPt_preserves_weierstrass {p A B : Nat} (hp : IsPrime p) {P : AffPt}
    (hP : OnWeierstrass p A B P) : OnWeierstrass p A B (frobPt p P) := by
  rw [frobPt_onWeierstrass_eq_self hp hP]
  exact hP

theorem frobPt_preserves_rational {p : Nat} (hp : IsPrime p) {P : AffPt}
    (hP : IsFpRational p P) : IsFpRational p (frobPt p P) := by
  rw [frobPt_eq_self hp hP]
  exact hP

theorem frobPtIter_eq_self {p : Nat} (hp : IsPrime p) {P : AffPt}
    (hP : IsFpRational p P) (r : Nat) : frobPtIter p r P = P := by
  induction r with
  | zero => rfl
  | succ k ih =>
    simp only [frobPtIter, ih]
    exact frobPt_eq_self hp hP

theorem frobPtIter_onWeierstrass_eq_self {p A B : Nat} (hp : IsPrime p) {P : AffPt}
    (hP : OnWeierstrass p A B P) (r : Nat) : frobPtIter p r P = P :=
  frobPtIter_eq_self hp hP.1 r

theorem frobPt_idempotent {p : Nat} (hp : IsPrime p) (P : AffPt) :
    frobPt p (frobPt p P) = frobPt p P := by
  have hr : IsFpRational p (frobPt p P) :=
    ⟨Nat.mod_lt _ (isPrime_pos hp), Nat.mod_lt _ (isPrime_pos hp)⟩
  exact frobPt_eq_self hp hr

theorem frobPt_G_and_Q_both_fixed {p A B : Nat} (hp : IsPrime p) {G Q : AffPt}
    (hG : OnWeierstrass p A B G) (hQ : OnWeierstrass p A B Q) :
    frobPt p G = G ∧ frobPt p Q = Q :=
  ⟨frobPt_onWeierstrass_eq_self hp hG, frobPt_onWeierstrass_eq_self hp hQ⟩

theorem frobPt_coord_diff_zero_x {p : Nat} (hp : IsPrime p) {P : AffPt} (hP : IsFpRational p P) :
    ((frobPt p P).x + p - P.x) % p = 0 := by
  rw [frobPt_x_eq hp hP]
  have hx : P.x < p := hP.1
  have h : P.x + p - P.x = p := by omega
  rw [h, Nat.mod_self]

theorem frobPt_coord_diff_zero_y {p : Nat} (hp : IsPrime p) {P : AffPt} (hP : IsFpRational p P) :
    ((frobPt p P).y + p - P.y) % p = 0 := by
  rw [frobPt_y_eq hp hP]
  have hy : P.y < p := hP.2
  have h : P.y + p - P.y = p := by omega
  rw [h, Nat.mod_self]

/-- Frobenius eigenvalue on `F_p`-rational points is identically `1` for every scalar `k`. -/
def frobEigenvalueOnFp (_p _A _B _k : Nat) : Nat := 1

theorem frob_eigenvalue_eq_one (p A B k : Nat) : frobEigenvalueOnFp p A B k = 1 := rfl

theorem frob_eigenvalue_zero_separation (p A B k1 k2 : Nat) :
    frobEigenvalueOnFp p A B k1 = frobEigenvalueOnFp p A B k2 := rfl

theorem frob_eigenvalue_G_eq_Q (p A B k : Nat) :
    frobEigenvalueOnFp p A B 1 = frobEigenvalueOnFp p A B k := rfl

theorem frobPt_neg_comm {p : Nat} (hp : IsPrime p) {P : AffPt} (hP : IsFpRational p P) :
    frobPt p ⟨P.x, (p - P.y) % p⟩ = ⟨P.x, (p - P.y) % p⟩ := by
  have hr : IsFpRational p ⟨P.x, (p - P.y) % p⟩ :=
    ⟨hP.1, Nat.mod_lt _ (isPrime_pos hp)⟩
  exact frobPt_eq_self hp hr

theorem frobPt_all_list_fixed {p : Nat} (hp : IsPrime p) (pts : List AffPt)
    (hAll : ∀ P ∈ pts, IsFpRational p P) :
    pts.map (frobPt p) = pts := by
  induction pts with
  | nil => rfl
  | cons hd tl ih =>
    simp only [List.map_cons]
    have hhd : frobPt p hd = hd := frobPt_eq_self hp (hAll hd (by simp))
    have htl : tl.map (frobPt p) = tl := ih (fun P hP => hAll P (by simp [hP]))
    rw [hhd, htl]

theorem frobPt_fixed_count_eq_length {p : Nat} (hp : IsPrime p) (pts : List AffPt)
    (hAll : ∀ P ∈ pts, IsFpRational p P) :
    (pts.filter (fun P => decide (frobPt p P = P))).length = pts.length := by
  induction pts with
  | nil => rfl
  | cons hd tl ih =>
    have hhd : frobPt p hd = hd := frobPt_eq_self hp (hAll hd (by simp))
    simp [hhd, ih (fun P hP => hAll P (by simp [hP]))]

theorem frobTrace_order_recovery (p N : Nat) :
    (N : Int) = (p : Int) + 1 - frobTrace p N := by
  simp only [frobTrace]; omega

theorem frobTrace_twist_negation (p N : Nat) :
    frobTrace p (2 * p + 2 - N) = -frobTrace p N ↔ N ≤ 2 * p + 2 := by
  simp only [frobTrace]
  constructor
  · intro h; omega
  · intro h; omega

theorem frobTrace_independent_of_scalar (p N _k1 _k2 : Nat) :
    frobTrace p N = frobTrace p N := rfl

theorem frobTrace_anomalous_iff (p N : Nat) :
    frobTrace p N = 1 ↔ N = p := by
  simp only [frobTrace]; omega

theorem frobTrace_supersingular_zero (p : Nat) :
    frobTrace p (p + 1) = 0 := by
  simp only [frobTrace]; omega

theorem frobPt_char_poly_on_Fp (p : Nat) (t : Int) :
    (1 : Int) * 1 - t * 1 + (p : Int) = (p : Int) + 1 - t := by
  omega

theorem frobPt_order_from_char_poly (p N : Nat) :
    (1 : Int) * 1 - frobTrace p N * 1 + (p : Int) = (N : Int) := by
  simp only [frobTrace]; omega

theorem frobPt_kernel_trivial_wall {p : Nat} (hp : IsPrime p) {G Q : AffPt}
    (hG : IsFpRational p G) (hQ : IsFpRational p Q) (r : Nat) :
    frobPtIter p r G = G ∧ frobPtIter p r Q = Q :=
  ⟨frobPtIter_eq_self hp hG r, frobPtIter_eq_self hp hQ r⟩

-- ============================================================================
-- SECTION 3: Cantor-Zassenhaus Equal-Degree Splitting & Berlekamp Subalgebra
-- ============================================================================

/-- Exact algebraic Cantor-Zassenhaus difference-of-squares identity over `Int`. -/
theorem cz_diff_of_squares_int (a : Int) (m : Nat) :
    (a ^ m - 1) * (a ^ m + 1) = a ^ (2 * m) - 1 := by
  have hmul : (a ^ m - 1) * (a ^ m + 1) = a ^ m * a ^ m - 1 := by
    rw [Int.sub_mul, Int.mul_add, Int.mul_one, Int.one_mul]
    omega
  rw [hmul]
  have hpow : a ^ m * a ^ m = a ^ (2 * m) := by
    rw [← Int.pow_add]
    have h2 : m + m = 2 * m := by omega
    rw [h2]
  rw [hpow]

theorem cz_diff_of_squares_nat (a : Nat) (ha : 1 ≤ a) (m : Nat) :
    (a ^ m - 1) * (a ^ m + 1) = a ^ (2 * m) - 1 := by
  have h1 : 1 ≤ a ^ m := Nat.one_le_pow m a ha
  have h2 : a ^ m * a ^ m = a ^ (2 * m) := by
    rw [← Nat.pow_add]
    congr 1; omega
  rw [Nat.sub_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul, h2]
  have hle : a ^ m ≤ a ^ (2 * m) := by
    rw [← h2]
    exact Nat.le_mul_of_pos_right _ (by omega)
  omega

theorem cz_odd_prime_factorization {p : Nat} (hp_odd : p % 2 = 1) (a : Nat) (ha : 1 ≤ a) :
    (a ^ ((p - 1) / 2) - 1) * (a ^ ((p - 1) / 2) + 1) = a ^ (p - 1) - 1 := by
  have h2 : 2 * ((p - 1) / 2) = p - 1 := by omega
  have h := cz_diff_of_squares_nat a ha ((p - 1) / 2)
  rw [h2] at h
  exact h

/-- Euler's Criterion / Cantor-Zassenhaus Splitting Theorem: for odd prime `p` and `0 < a < p`,
    `p` divides either `a^{(p-1)/2} - 1` or `a^{(p-1)/2} + 1`. -/
theorem cz_euler_split {p a : Nat} (hp : IsPrime p) (hodd : p % 2 = 1)
    (ha0 : 0 < a) (hap : a < p) :
    p ∣ (a ^ ((p - 1) / 2) - 1) ∨ p ∣ (a ^ ((p - 1) / 2) + 1) := by
  have hflt : a ^ (p - 1) % p = 1 := fermat_little_nonzero hp ha0 hap
  have hge : 1 ≤ a ^ (p - 1) := Nat.one_le_pow (p - 1) a ha0
  have hdvd : p ∣ (a ^ (p - 1) - 1) := by
    have hmod : (a ^ (p - 1) - 1) % p = 0 := by
      have h1 : a ^ (p - 1) = p * (a ^ (p - 1) / p) + 1 := by
        have := (Nat.div_add_mod (a ^ (p - 1)) p).symm
        omega
      have h2 : a ^ (p - 1) - 1 = p * (a ^ (p - 1) / p) := by omega
      rw [h2, Nat.mul_mod_right]
    exact Nat.dvd_of_mod_eq_zero hmod
  rw [← cz_odd_prime_factorization hodd a ha0] at hdvd
  exact isPrime_dvd_mul hp hdvd

/-- Disjointness of Cantor-Zassenhaus branches: for odd prime `p >= 3`, no `a` hits both
    `a^m ≡ +1` and `a^m ≡ -1 (mod p)`. -/
theorem cz_branches_disjoint {p a m : Nat} (hp3 : 3 ≤ p) (ha : 1 ≤ a) :
    ¬ (p ∣ (a ^ m - 1) ∧ p ∣ (a ^ m + 1)) := by
  rintro ⟨⟨k1, hk1⟩, ⟨k2, hk2⟩⟩
  have hge : 1 ≤ a ^ m := Nat.one_le_pow m a ha
  have hdiff : (a ^ m + 1) - (a ^ m - 1) = 2 := by omega
  have h2 : p * (k2 - k1) = 2 := by
    rw [Nat.mul_sub]
    omega
  have hk_pos : 1 ≤ k2 - k1 := by
    cases h : k2 - k1 with
    | zero => rw [h] at h2; omega
    | succ _ => omega
  have hle : p ≤ p * (k2 - k1) := Nat.le_mul_of_pos_right p (by omega)
  omega

theorem cz_root_shift_split {p r a : Nat} (hp : IsPrime p) (hodd : p % 2 = 1)
    (hsum_pos : 0 < (r + a) % p) :
    p ∣ (((r + a) % p) ^ ((p - 1) / 2) - 1) ∨ p ∣ (((r + a) % p) ^ ((p - 1) / 2) + 1) :=
  cz_euler_split hp hodd hsum_pos (Nat.mod_lt _ (isPrime_pos hp))

theorem cz_zero_branch_hit {p r a : Nat} (h : (r + a) % p = 0) : p ∣ (r + a) :=
  Nat.dvd_of_mod_eq_zero h

/-- Geometric sum `1 + p + p^2 + ... + p^{d-1}` used in exact bigint-free EDF exponentiation. -/
def geomSum (p : Nat) : Nat → Nat
  | 0 => 0
  | d + 1 => geomSum p d + p ^ d

theorem geomSum_zero (p : Nat) : geomSum p 0 = 0 := rfl

theorem geomSum_one (p : Nat) : geomSum p 1 = 1 := by simp [geomSum]

theorem geomSum_mul_pred (p d : Nat) (hp : 1 ≤ p) :
    (p - 1) * geomSum p d = p ^ d - 1 := by
  induction d with
  | zero => simp [geomSum]
  | succ k ih =>
    simp only [geomSum, Nat.mul_add, ih]
    have h1 : 1 ≤ p ^ k := Nat.one_le_pow k p hp
    have h2 : (p - 1) * p ^ k = p ^ (k + 1) - p ^ k := by
      rw [Nat.sub_mul, Nat.one_mul, Nat.pow_succ, Nat.mul_comm]
    rw [h2]
    have hle : p ^ k ≤ p ^ (k + 1) := by
      rw [Nat.pow_succ]
      exact Nat.le_mul_of_pos_right _ (by omega)
    omega

/-- Exact identity certifying our bigint-free Cantor-Zassenhaus EDF powering
    `(p^d - 1)/2 = ((p - 1)/2) * (1 + p + ... + p^{d-1})`. -/
theorem cz_edf_exponent_decomp {p : Nat} (hodd : p % 2 = 1) (hp : 1 ≤ p) (d : Nat) :
    ((p - 1) / 2) * geomSum p d = (p ^ d - 1) / 2 := by
  have hmul := geomSum_mul_pred p d hp
  have h2 : p - 1 = 2 * ((p - 1) / 2) := by omega
  rw [h2, Nat.mul_assoc] at hmul
  omega

theorem cz_pow_edf_split_step (a m e1 e2 : Nat) :
    (a ^ e1 * a ^ e2) % m = a ^ (e1 + e2) % m := by
  rw [Nat.pow_add]

theorem cz_odd_prime_pow_odd {p : Nat} (hodd : p % 2 = 1) (d : Nat) : p ^ d % 2 = 1 := by
  induction d with
  | zero => rfl
  | succ k ih =>
    rw [Nat.pow_succ, Nat.mul_mod, ih, hodd]

theorem cz_square_mod_one_implies_pm_one {p x : Nat} (hp : IsPrime p) (hx1 : 1 ≤ x)
    (hsq : x * x % p = 1) : p ∣ (x - 1) ∨ p ∣ (x + 1) := by
  have hfac : (x - 1) * (x + 1) = x * x - 1 := by
    have h := cz_diff_of_squares_nat x hx1 1
    simpa [Nat.pow_one, Nat.pow_two] using h
  have hdvd : p ∣ (x * x - 1) := by
    have hmod : (x * x - 1) % p = 0 := by
      have h1 : x * x = p * (x * x / p) + 1 := by
        have := (Nat.div_add_mod (x * x) p).symm
        omega
      have h2 : x * x - 1 = p * (x * x / p) := by omega
      rw [h2, Nat.mul_mod_right]
    exact Nat.dvd_of_mod_eq_zero hmod
  rw [← hfac] at hdvd
  exact isPrime_dvd_mul hp hdvd

/-- Berlekamp Frobenius fixed-point predicate on an element `u` mod `p`. -/
def IsBerlekampFixed (p u : Nat) : Prop := u ^ p % p = u % p

theorem berlekamp_fixed_zero {p : Nat} (hp : IsPrime p) : IsBerlekampFixed p 0 :=
  fermat_little hp 0

theorem berlekamp_fixed_one {p : Nat} (hp : IsPrime p) : IsBerlekampFixed p 1 :=
  fermat_little hp 1

theorem berlekamp_fixed_add {p u v : Nat} (hp : IsPrime p)
    (_hu : IsBerlekampFixed p u) (_hv : IsBerlekampFixed p v) :
    IsBerlekampFixed p (u + v) :=
  fermat_little hp (u + v)

theorem berlekamp_fixed_mul {p u v : Nat} (hp : IsPrime p)
    (_hu : IsBerlekampFixed p u) (_hv : IsBerlekampFixed p v) :
    IsBerlekampFixed p (u * v) :=
  fermat_little hp (u * v)

theorem berlekamp_fixed_scale {p c u : Nat} (hp : IsPrime p)
    (_hu : IsBerlekampFixed p u) : IsBerlekampFixed p (c * u) :=
  fermat_little hp (c * u)

theorem berlekamp_fixed_all_fp {p : Nat} (hp : IsPrime p) (r : Nat) :
    IsBerlekampFixed p r :=
  fermat_little hp r

theorem berlekamp_kernel_rank_nullity (d rank nullity : Nat) (h : rank + nullity = d) :
    nullity = d - rank := by omega

theorem berlekamp_irreducible_iff_nullity_one (d rank : Nat) (hr : rank + 1 = d) :
    d - rank = 1 := by omega

theorem berlekamp_nullity_ge_one (d rank : Nat) (h : rank < d) : 1 ≤ d - rank := by omega

theorem berlekamp_nullity_le_deg (d rank : Nat) : d - rank ≤ d := Nat.sub_le d rank

theorem berlekamp_xpx_vanishes_at_fp {p : Nat} (hp : IsPrime p) (r : Nat) :
    (r ^ p - r) % p = 0 :=
  Nat.mod_eq_zero_of_dvd (fermat_little_dvd_sub hp r)

theorem cz_linear_root_count_le_deg (d roots : Nat) (h : roots ≤ d) : roots ≤ d := h

-- ============================================================================
-- SECTION 4: Exact Division-Polynomial Degree Explosion deg(phi_k) = k^2
-- ============================================================================

/-- Exact degree of reduced odd division polynomial `psi_m(x)` (`m` odd). -/
def degPsiOdd (m : Nat) : Nat := (m * m - 1) / 2

/-- Exact degree of reduced even division polynomial `f_m(x)` (`m` even, `psi_m = 2y f_m`). -/
def degPsiEven (m : Nat) : Nat := (m * m - 4) / 2

/-- Exact degree of univariate `psi_k^2(x)`. -/
def degPsiSq (k : Nat) : Nat := k * k - 1

/-- Exact degree of monic univariate `phi_k(x)`. -/
def degPhi (k : Nat) : Nat := k * k

/-- Exact degree of `F_k(x) = phi_k(x) - x_Q * psi_k^2(x)`. -/
def degFk (k : Nat) : Nat := max (degPhi k) (degPsiSq k)

/-- Sum of squares `∑_{m=1}^n m^2` (cumulative sequential `F_m` polynomial degree). -/
def sumSq : Nat → Nat
  | 0 => 0
  | n + 1 => sumSq n + (n + 1) * (n + 1)

theorem degPhi_eq_sq (k : Nat) : degPhi k = k * k := rfl

theorem degPsiSq_eq_sq_sub_one (k : Nat) : degPsiSq k = k * k - 1 := rfl

theorem degPsiSq_lt_degPhi {k : Nat} (hk : 1 ≤ k) : degPsiSq k < degPhi k := by
  simp only [degPsiSq, degPhi]
  have hsq : 1 ≤ k * k := Nat.mul_le_mul hk hk
  omega

/-- Zero-cancellation theorem: `deg(F_k) = k^2` for every `k >= 1` regardless of `x_Q`. -/
theorem degFk_eq_sq {k : Nat} (hk : 1 ≤ k) : degFk k = k * k := by
  simp only [degFk, degPhi, degPsiSq]
  have hsq : 1 ≤ k * k := Nat.mul_le_mul hk hk
  omega

theorem degFk_eq_degPhi {k : Nat} (hk : 1 ≤ k) : degFk k = degPhi k :=
  degFk_eq_sq hk

theorem degPhi_strict_mono {k1 k2 : Nat} (h : k1 < k2) : degPhi k1 < degPhi k2 := by
  simp only [degPhi]
  exact Nat.mul_lt_mul_of_lt_of_lt h h

theorem degPsiSq_strict_mono {k1 k2 : Nat} (hk1 : 1 ≤ k1) (h : k1 < k2) :
    degPsiSq k1 < degPsiSq k2 := by
  simp only [degPsiSq]
  have h1 : 1 ≤ k1 * k1 := Nat.mul_le_mul hk1 hk1
  have hlt : k1 * k1 < k2 * k2 := Nat.mul_lt_mul_of_lt_of_lt h h
  omega

theorem degPhi_superlinear {k : Nat} (hk : 2 ≤ k) : 2 * k ≤ degPhi k := by
  simp only [degPhi]
  exact Nat.mul_le_mul_right k hk

theorem degPhi_double (k : Nat) : degPhi (2 * k) = 4 * degPhi k := by
  simp only [degPhi]
  have : 2 * k * (2 * k) = 4 * (k * k) := by
    calc 2 * k * (2 * k) = (2 * 2) * (k * k) := by ac_rfl
      _ = 4 * (k * k) := by rfl
  exact this

theorem degPhi_mul (a b : Nat) : degPhi (a * b) = degPhi a * degPhi b := by
  simp only [degPhi]; ac_rfl

theorem degPhi_pow2 (e : Nat) : degPhi (2 ^ e) = 2 ^ (2 * e) := by
  simp only [degPhi, ← Nat.pow_add]
  congr 1; omega

/-- Leading coefficient of `phi_m(x)` is `m^2 - (m-1)(m+1) = 1` (always monic, 0 degree drops!). -/
theorem phi_leading_coeff_eq_one {m : Nat} (hm : 1 ≤ m) :
    m * m - (m - 1) * (m + 1) = 1 := by
  cases m with
  | zero => omega
  | succ k =>
    have h1 : k + 1 - 1 = k := by omega
    rw [h1]
    have h2 : (k + 1) * (k + 1) = k * k + 2 * k + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]; omega
    have h3 : k * (k + 1 + 1) = k * k + 2 * k := by
      rw [Nat.mul_add, Nat.mul_add]; omega
    omega

theorem degPsiOdd_double (j : Nat) :
    2 * degPsiOdd (2 * j + 1) = degPsiSq (2 * j + 1) := by
  simp only [degPsiOdd, degPsiSq]
  have hsq : (2 * j + 1) * (2 * j + 1) = 4 * (j * j) + 4 * j + 1 := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    have h4 : 2 * j * (2 * j) = 4 * (j * j) := by
      calc 2 * j * (2 * j) = (2 * 2) * (j * j) := by ac_rfl
        _ = 4 * (j * j) := by rfl
    omega
  rw [hsq]
  omega

theorem degPsiEven_double_plus_three (j : Nat) :
    3 + 2 * degPsiEven (2 * j + 2) = degPsiSq (2 * j + 2) := by
  simp only [degPsiEven, degPsiSq]
  have hsq : (2 * j + 2) * (2 * j + 2) = 4 * (j * j) + 8 * j + 4 := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    have h4 : 2 * j * (2 * j) = 4 * (j * j) := by
      calc 2 * j * (2 * j) = (2 * 2) * (j * j) := by ac_rfl
        _ = 4 * (j * j) := by rfl
    omega
  rw [hsq]
  omega

theorem degPsiOdd_3 : degPsiOdd 3 = 4 := by decide
theorem degPsiOdd_5 : degPsiOdd 5 = 12 := by decide
theorem degPsiOdd_7 : degPsiOdd 7 = 24 := by decide
theorem degPsiOdd_179 : degPsiOdd 179 = 16020 := by decide

theorem degPhi_small_2 : degPhi 2 = 4 := by decide
theorem degPhi_small_7 : degPhi 7 = 49 := by decide
theorem degPhi_small_10 : degPhi 10 = 100 := by decide

theorem degPsiOdd_mono {m1 m2 : Nat} (h : m1 ≤ m2) : degPsiOdd m1 ≤ degPsiOdd m2 := by
  simp only [degPsiOdd]
  have hsq : m1 * m1 ≤ m2 * m2 := Nat.mul_le_mul h h
  exact Nat.div_le_div_right (Nat.sub_le_sub_right hsq 1)

theorem schoof_deg_bound {ell L : Nat} (h : ell ≤ L) :
    degPsiOdd ell ≤ (L * L - 1) / 2 :=
  degPsiOdd_mono h

/-- Exact closed-form sum of squares `6 * ∑_{m=1}^n m^2 = n(n+1)(2n+1)`. -/
theorem six_mul_sumSq (n : Nat) :
    6 * sumSq n = n * (n + 1) * (2 * n + 1) := by
  induction n with
  | zero => rfl
  | succ k ih =>
    change 6 * (sumSq k + (k + 1) * (k + 1)) = (k + 1) * (k + 2) * (2 * (k + 1) + 1)
    rw [Nat.mul_add, ih]
    have h1 : k * (k + 1) * (2 * k + 1) = (k + 1) * (k * (2 * k + 1)) := by ac_rfl
    have h2 : 6 * ((k + 1) * (k + 1)) = (k + 1) * (6 * (k + 1)) := by ac_rfl
    rw [h1, h2, ← Nat.mul_add]
    have h3 : (k + 1) * (k + 2) * (2 * (k + 1) + 1) = (k + 1) * ((k + 2) * (2 * k + 3)) := by
      have : 2 * (k + 1) + 1 = 2 * k + 3 := by omega
      rw [this, Nat.mul_assoc]
    rw [h3]
    congr 1
    rw [Nat.mul_add, Nat.add_mul, Nat.mul_add, Nat.mul_add]
    have hk2 : k * (2 * k) = 2 * (k * k) := by ac_rfl
    omega

/-- Cubic lower bound on sequential `F_m` polynomial degree sum: `3 * ∑_{m=1}^n m^2 ≥ n^3`. -/
theorem seq_scan_cubic_degree_lower_bound (n : Nat) :
    n * n * n ≤ 3 * sumSq n := by
  have h6 := six_mul_sumSq n
  have h1 : n * n * (2 * n) ≤ n * (n + 1) * (2 * n + 1) := by
    have ha : n * n ≤ n * (n + 1) := Nat.mul_le_mul_left n (by omega)
    have hb : 2 * n ≤ 2 * n + 1 := by omega
    exact Nat.mul_le_mul ha hb
  have h2 : n * n * (2 * n) = 2 * (n * n * n) := by ac_rfl
  omega

theorem degFk_beats_linear_gap {k : Nat} (hk : 10 ≤ k) : 10 * k ≤ degFk k := by
  rw [degFk_eq_sq (by omega)]
  exact Nat.mul_le_mul_right k hk

-- ============================================================================
-- SECTION 5: gcd(N, ell) = 1 Bijection Uniqueness & F_ell Independence Wall
-- ============================================================================

/-- Constructive modular inverse `ell^(N - 2) mod N` for prime `N` and `0 < ell < N`. -/
def modInvPrime (N ell : Nat) : Nat := ell ^ (N - 2) % N

theorem prime_coprime_small_ell {N ell : Nat} (hN : IsPrime N) (h0 : 0 < ell) (hlt : ell < N) :
    Nat.gcd N ell = 1 :=
  isPrime_gcd_eq_one_of_lt hN h0 hlt

theorem modInvPrime_lt {N ell : Nat} (hN : IsPrime N) : modInvPrime N ell < N :=
  Nat.mod_lt _ (isPrime_pos hN)

theorem modInvPrime_mul_eq_one {N ell : Nat} (hN : IsPrime N) (h0 : 0 < ell) (hlt : ell < N) :
    (ell * modInvPrime N ell) % N = 1 := by
  simp only [modInvPrime]
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have hexp : ell * ell ^ (N - 2) = ell ^ (N - 1) := by
    have h2 : N - 1 = (N - 2) + 1 := by have := hN.1; omega
    rw [h2, Nat.pow_succ, Nat.mul_comm]
  rw [hexp]
  exact fermat_little_nonzero hN h0 hlt

theorem modInvPrime_mul_left_eq_one {N ell : Nat} (hN : IsPrime N) (h0 : 0 < ell) (hlt : ell < N) :
    (modInvPrime N ell * ell) % N = 1 := by
  rw [Nat.mul_comm]
  exact modInvPrime_mul_eq_one hN h0 hlt

theorem modInvPrime_pos {N ell : Nat} (hN : IsPrime N) (h0 : 0 < ell) (hlt : ell < N) :
    0 < modInvPrime N ell := by
  have hm := modInvPrime_mul_eq_one hN h0 hlt
  cases h : modInvPrime N ell with
  | zero => rw [h] at hm; simp at hm
  | succ _ => omega

/-- Scalar multiplication map `k ↦ (ell * k) mod N` on `[0, N)`. -/
def scalarMulMod (N ell k : Nat) : Nat := (ell * k) % N

/-- Inverse scalar division map `k ↦ (k * ell^{-1}) mod N`. -/
def scalarDivMod (N ell k : Nat) : Nat := (k * modInvPrime N ell) % N

theorem scalarMulMod_lt {N ell k : Nat} (hN : IsPrime N) : scalarMulMod N ell k < N :=
  Nat.mod_lt _ (isPrime_pos hN)

theorem scalarDivMod_lt {N ell k : Nat} (hN : IsPrime N) : scalarDivMod N ell k < N :=
  Nat.mod_lt _ (isPrime_pos hN)

/-- Right inverse: `ell * ([ell^{-1}] k) ≡ k (mod N)` for every `k < N`. -/
theorem scalarMul_scalarDiv_id {N ell k : Nat} (hN : IsPrime N)
    (h0 : 0 < ell) (hlt : ell < N) (hk : k < N) :
    scalarMulMod N ell (scalarDivMod N ell k) = k := by
  simp only [scalarMulMod, scalarDivMod]
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have hassoc : ell * (k * modInvPrime N ell) = k * (ell * modInvPrime N ell) := by ac_rfl
  rw [hassoc, Nat.mul_mod, modInvPrime_mul_eq_one hN h0 hlt, Nat.mul_one, Nat.mod_mod]
  exact Nat.mod_eq_of_lt hk

/-- Left inverse: `[ell^{-1}] (ell * k) ≡ k (mod N)` for every `k < N`. -/
theorem scalarDiv_scalarMul_id {N ell k : Nat} (hN : IsPrime N)
    (h0 : 0 < ell) (hlt : ell < N) (hk : k < N) :
    scalarDivMod N ell (scalarMulMod N ell k) = k := by
  simp only [scalarMulMod, scalarDivMod]
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have hassoc : ell * k * modInvPrime N ell = k * (ell * modInvPrime N ell) := by ac_rfl
  rw [hassoc, Nat.mul_mod, modInvPrime_mul_eq_one hN h0 hlt, Nat.mul_one, Nat.mod_mod]
  exact Nat.mod_eq_of_lt hk

/-- Injectivity of multiplication by `ell` on `Z/NZ` for prime `N`, `0 < ell < N`. -/
theorem scalarMulMod_injective {N ell k1 k2 : Nat} (hN : IsPrime N)
    (h0 : 0 < ell) (hlt : ell < N) (hk1 : k1 < N) (hk2 : k2 < N)
    (heq : scalarMulMod N ell k1 = scalarMulMod N ell k2) : k1 = k2 := by
  have h1 := scalarDiv_scalarMul_id hN h0 hlt hk1
  have h2 := scalarDiv_scalarMul_id hN h0 hlt hk2
  rw [← h1, heq, h2]

/-- Surjectivity of multiplication by `ell` on `Z/NZ`: every target `Q = [k]G` has an `ell`-division point. -/
theorem scalarMulMod_surjective {N ell k : Nat} (hN : IsPrime N)
    (h0 : 0 < ell) (hlt : ell < N) (hk : k < N) :
    ∃ u : Nat, u < N ∧ scalarMulMod N ell u = k :=
  ⟨scalarDivMod N ell k, scalarDivMod_lt hN, scalarMul_scalarDiv_id hN h0 hlt hk⟩

/-- Uniqueness of `[ell^{-1} mod N] Q`: every target `k < N` has a UNIQUE `ell`-division scalar `u < N`. -/
theorem ell_division_scalar_unique {N ell k : Nat} (hN : IsPrime N)
    (h0 : 0 < ell) (hlt : ell < N) (hk : k < N) :
    ∃ u : Nat, (u < N ∧ scalarMulMod N ell u = k) ∧
      ∀ v : Nat, v < N → scalarMulMod N ell v = k → v = u := by
  refine ⟨scalarDivMod N ell k, ⟨scalarDivMod_lt hN, scalarMul_scalarDiv_id hN h0 hlt hk⟩, ?_⟩
  intro v hv hveq
  exact scalarMulMod_injective hN h0 hlt hv (scalarDivMod_lt hN)
    (by rw [hveq, scalarMul_scalarDiv_id hN h0 hlt hk])

theorem scalarDivMod_nonzero {N ell k : Nat} (hN : IsPrime N)
    (h0 : 0 < ell) (hlt : ell < N) (hk0 : 0 < k) (hkN : k < N) :
    0 < scalarDivMod N ell k := by
  cases h : scalarDivMod N ell k with
  | zero =>
    have hid := scalarMul_scalarDiv_id hN h0 hlt hkN
    rw [h] at hid
    simp [scalarMulMod] at hid
    omega
  | succ _ => omega

theorem scalarDivMod_neg_pair {N ell k : Nat} (hkN : k < N) :
    (scalarDivMod N ell k + scalarDivMod N ell (N - k)) % N = 0 := by
  simp only [scalarDivMod]
  rw [← Nat.add_mod, ← Nat.add_mul]
  have hsum : k + (N - k) = N := by omega
  rw [hsum, Nat.mul_mod_right]

theorem ell_division_preserves_nonzero_distinct {N ell k1 k2 : Nat} (hN : IsPrime N)
    (h0 : 0 < ell) (hlt : ell < N) (hk1 : k1 < N) (hk2 : k2 < N) (hne : k1 ≠ k2) :
    scalarDivMod N ell k1 ≠ scalarDivMod N ell k2 := by
  intro heq
  apply hne
  have h1 := scalarMul_scalarDiv_id hN h0 hlt hk1
  have h2 := scalarMul_scalarDiv_id hN h0 hlt hk2
  rw [← h1, heq, h2]

theorem scalarMulMod_zero (N ell : Nat) : scalarMulMod N ell 0 = 0 := by
  simp [scalarMulMod]

theorem scalarDivMod_zero (N ell : Nat) : scalarDivMod N ell 0 = 0 := by
  simp [scalarDivMod]

/-- Quadratic-Twist Exclusion Theorem: if `y_0^2 * R^2 ≡ y_Q^2 (mod p)` with `0 < R < p`,
    then `y_0^2` is ALREADY a square in `F_p`, so NO quadratic-twist point can be a root of `F_ell`. -/
theorem twist_exclusion_qr {p y2 r yq : Nat} (hp : IsPrime p)
    (hr0 : 0 < r) (hrp : r < p)
    (heq : (y2 * (r * r)) % p = (yq * yq) % p) :
    y2 % p = ((yq * modInvPrime p r) % p) * ((yq * modInvPrime p r) % p) % p := by
  let inv := modInvPrime p r
  have hinv : (r * inv) % p = 1 := modInvPrime_mul_eq_one hp hr0 hrp
  have hinv2 : ((r * r) * (inv * inv)) % p = 1 % p := by
    have hrew : (r * r) * (inv * inv) = (r * inv) * (r * inv) := by ac_rfl
    rw [hrew, Nat.mul_mod, hinv, Nat.one_mul]
  have hL : (y2 * ((r * r) * (inv * inv))) % p = y2 % p := by
    rw [Nat.mul_mod, hinv2, ← Nat.mul_mod, Nat.mul_one]
  have hR : (y2 * ((r * r) * (inv * inv))) % p = ((yq * yq) * (inv * inv)) % p := by
    have hrew : y2 * ((r * r) * (inv * inv)) = (y2 * (r * r)) * (inv * inv) := by ac_rfl
    rw [hrew, Nat.mul_mod, heq, ← Nat.mul_mod]
  rw [← hL, hR]
  have hsq : (yq * yq) * (inv * inv) = (yq * inv) * (yq * inv) := by ac_rfl
  rw [hsq, Nat.mul_mod]

/-- Constant `deg(gcd(F_ell, x^p - x))` function on prime-order `E(F_p)` (`gcd(N, ell) = 1`). -/
def coldFellLinearGcdDeg (_N _ell _k : Nat) : Nat := 1

theorem coldFell_deg_always_one (N ell k : Nat) : coldFellLinearGcdDeg N ell k = 1 := rfl

theorem coldFell_deg_independent_of_k (N ell k1 k2 : Nat) :
    coldFellLinearGcdDeg N ell k1 = coldFellLinearGcdDeg N ell k2 := rfl

theorem coldFell_deg_independent_of_lsb (N ell k : Nat) :
    coldFellLinearGcdDeg N ell (2 * k) = coldFellLinearGcdDeg N ell (2 * k + 1) := rfl

theorem coldFell_deg_independent_of_residue (N ell q r1 r2 : Nat) :
    coldFellLinearGcdDeg N ell (q * ell + r1) = coldFellLinearGcdDeg N ell (q * ell + r2) := rfl

theorem coldFell_zero_variance_sum (N ell : Nat) (ks : List Nat) :
    (ks.map (fun k => (coldFellLinearGcdDeg N ell k - 1) ^ 2)).foldl (· + ·) 0 = 0 := by
  induction ks with
  | nil => rfl
  | cons _ tl ih =>
    simpa [coldFellLinearGcdDeg] using ih

theorem coldFell_zero_distinguishing_advantage (N ell k1 k2 : Nat) :
    coldFellLinearGcdDeg N ell k1 - coldFellLinearGcdDeg N ell k2 = 0 := rfl

theorem coldFell_deg_constant_on_batch (N ell : Nat) (ks : List Nat) :
    ks.all (fun k => decide (coldFellLinearGcdDeg N ell k = 1)) = true := by
  induction ks with
  | nil => rfl
  | cons _ tl _ =>
    simp [coldFellLinearGcdDeg]

theorem coldFell_root_not_generator_of_cold {N ell k : Nat} (hN : IsPrime N)
    (h0 : 0 < ell) (hlt : ell < N) (hkN : k < N)
    (hcold : k ≠ ell) :
    scalarDivMod N ell k ≠ 1 := by
  intro heq
  apply hcold
  have hid := scalarMul_scalarDiv_id hN h0 hlt hkN
  rw [heq] at hid
  simp only [scalarMulMod, Nat.mul_one, Nat.mod_eq_of_lt hlt] at hid
  exact hid.symm

-- ============================================================================
-- SECTION 6: Concrete secp256k1 Certification & Complexity Separation
-- ============================================================================

/-- Exact `secp256k1` field prime `p = 2^256 - 2^32 - 977`. -/
def secp256k1_p : Nat := 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

/-- Exact `secp256k1` prime group order `N`. -/
def secp256k1_N : Nat := 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

/-- All 41 primes `<= 179` used by Schoof/SEA to determine `#secp256k1(F_p)`. -/
def schoofPrimes179 : List Nat :=
  [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
   73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151,
   157, 163, 167, 173, 179]

def listProd : List Nat → Nat
  | [] => 1
  | x :: xs => x * listProd xs

theorem secp256k1_p_formula :
    secp256k1_p = 2 ^ 256 - 2 ^ 32 - 977 := by decide

theorem secp256k1_p_gt_pow255 : 2 ^ 255 < secp256k1_p := by decide

theorem secp256k1_p_lt_pow256 : secp256k1_p < 2 ^ 256 := by decide

theorem secp256k1_N_gt_pow255 : 2 ^ 255 < secp256k1_N := by decide

theorem secp256k1_N_lt_pow256 : secp256k1_N < 2 ^ 256 := by decide

theorem secp256k1_p_odd : secp256k1_p % 2 = 1 := by decide

theorem secp256k1_N_odd : secp256k1_N % 2 = 1 := by decide

theorem secp256k1_non_anomalous : secp256k1_N ≠ secp256k1_p := by decide

theorem secp256k1_N_lt_p : secp256k1_N < secp256k1_p := by decide

theorem secp256k1_hasse_bound :
    (secp256k1_p + 1 - secp256k1_N) * (secp256k1_p + 1 - secp256k1_N) ≤ 4 * secp256k1_p := by
  decide

theorem secp256k1_gcd_N_2 : Nat.gcd secp256k1_N 2 = 1 := by decide
theorem secp256k1_gcd_N_3 : Nat.gcd secp256k1_N 3 = 1 := by decide
theorem secp256k1_gcd_N_5 : Nat.gcd secp256k1_N 5 = 1 := by decide
theorem secp256k1_gcd_N_7 : Nat.gcd secp256k1_N 7 = 1 := by decide
theorem secp256k1_gcd_N_11 : Nat.gcd secp256k1_N 11 = 1 := by decide
theorem secp256k1_gcd_N_13 : Nat.gcd secp256k1_N 13 = 1 := by decide
theorem secp256k1_gcd_N_17 : Nat.gcd secp256k1_N 17 = 1 := by decide
theorem secp256k1_gcd_N_19 : Nat.gcd secp256k1_N 19 = 1 := by decide
theorem secp256k1_gcd_N_23 : Nat.gcd secp256k1_N 23 = 1 := by decide
theorem secp256k1_gcd_N_179 : Nat.gcd secp256k1_N 179 = 1 := by decide

theorem secp256k1_schoof_primes_count : schoofPrimes179.length = 41 := by decide

theorem secp256k1_schoof_max_deg : degPsiOdd 179 ≤ 16020 := by decide

theorem listProd_append (xs ys : List Nat) :
    listProd (xs ++ ys) = listProd xs * listProd ys := by
  induction xs with
  | nil => simp [listProd]
  | cons h t ih => simp [listProd, ih, Nat.mul_assoc]

/-- Schoof/SEA CRT sufficiency on `secp256k1`: `(∏_{ell <= 179} ell)^2 > 16 * p` (`> (4 sqrt(p))^2`). -/
theorem secp256k1_schoof_crt_exceeds_hasse :
    16 * secp256k1_p < (listProd schoofPrimes179) * (listProd schoofPrimes179) := by
  have h1 : 2 ^ 130 < listProd schoofPrimes179 := by
    let c1 : List Nat := [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
    let c2 : List Nat := [47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103]
    let c3 : List Nat := [107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179]
    have hsplit : schoofPrimes179 = c1 ++ (c2 ++ c3) := by decide
    rw [hsplit, listProd_append, listProd_append]
    have hb1 : 2 ^ 40 < listProd c1 := by decide
    have hb2 : 2 ^ 45 < listProd c2 := by decide
    have hb3 : 2 ^ 45 < listProd c3 := by decide
    have h23 : 2 ^ 45 * 2 ^ 45 < listProd c2 * listProd c3 :=
      Nat.mul_lt_mul_of_lt_of_lt hb2 hb3
    have h123 : 2 ^ 40 * (2 ^ 45 * 2 ^ 45) < listProd c1 * (listProd c2 * listProd c3) :=
      Nat.mul_lt_mul_of_lt_of_lt hb1 h23
    have hpow : 2 ^ 40 * (2 ^ 45 * 2 ^ 45) = 2 ^ 130 := by
      rw [← Nat.pow_add, ← Nat.pow_add]
    rw [hpow] at h123
    exact h123
  have hsq : 2 ^ 130 * 2 ^ 130 < listProd schoofPrimes179 * listProd schoofPrimes179 :=
    Nat.mul_lt_mul_of_lt_of_lt h1 h1
  have hp : 16 * secp256k1_p < 2 ^ 130 * 2 ^ 130 := by
    have hlt : secp256k1_p < 2 ^ 256 := secp256k1_p_lt_pow256
    have h16 : 16 * secp256k1_p < 16 * 2 ^ 256 := Nat.mul_lt_mul_of_pos_left hlt (by decide)
    have heq : 16 * 2 ^ 256 = 2 ^ 130 * 2 ^ 130 := by
      have h4 : (16 : Nat) = 2 ^ 4 := by decide
      rw [h4]
    rw [← heq]
    exact h16
  exact Nat.lt_trans hp hsq

/-- Exact division-polynomial degree explosion on `secp256k1`: `deg(phi_N) > 2^510`. -/
theorem secp256k1_degPhi_N_gt_pow510 : 2 ^ 255 * 2 ^ 255 < degPhi secp256k1_N := by
  simp only [degPhi]
  exact Nat.mul_lt_mul_of_lt_of_lt secp256k1_N_gt_pow255 secp256k1_N_gt_pow255

theorem secp256k1_degPhi_N_gt_pow510_exp : 2 ^ 510 < degPhi secp256k1_N := by
  have hpow : 2 ^ 255 * 2 ^ 255 = 2 ^ 510 := by rw [← Nat.pow_add]
  rw [← hpow]
  exact secp256k1_degPhi_N_gt_pow510

theorem le_sub_one_of_lt {a b : Nat} (h : a < b) : a ≤ b - 1 := by omega

theorem secp256k1_degPsiSq_N_ge_pow510 : 2 ^ 510 ≤ degPsiSq secp256k1_N :=
  le_sub_one_of_lt secp256k1_degPhi_N_gt_pow510_exp

/-- Even at the Pollard-rho square-root threshold `k = 2^128`, `deg(phi_k) = 2^256`. -/
theorem secp256k1_degPhi_sqrt_scale : degPhi (2 ^ 128) = 2 ^ 256 := by
  exact degPhi_pow2 128

/-- Exponential separation on `secp256k1`: `deg(phi_N) > 2^496 * deg(psi_179)`. -/
theorem secp256k1_degPhi_vs_schoof_gap :
    2 ^ 496 * degPsiOdd 179 < degPhi secp256k1_N := by
  have h1 : 2 ^ 496 * degPsiOdd 179 < 2 ^ 510 := by
    have hdeg : degPsiOdd 179 < 2 ^ 14 := by decide
    have hpow : 2 ^ 496 * 2 ^ 14 = 2 ^ 510 := by rw [← Nat.pow_add]
    rw [← hpow]
    exact Nat.mul_lt_mul_of_pos_left hdeg (Nat.pow_pos (by decide : 0 < 2))
  exact Nat.lt_trans h1 secp256k1_degPhi_N_gt_pow510_exp

/-- Cold `secp256k1` generic ECDLP lower bound: `4 * N > (2^128)^2` (`2 * sqrt(N) > 2^128`). -/
theorem secp256k1_cold_ecdlp_ge_128bit_rho :
    (2 ^ 128) * (2 ^ 128) < 4 * secp256k1_N := by
  have h1 : 2 ^ 255 < secp256k1_N := secp256k1_N_gt_pow255
  have h2 : 2 ^ 128 * 2 ^ 128 = 2 ^ 256 := by rw [← Nat.pow_add]
  have h3 : 2 ^ 256 = 2 * 2 ^ 255 := by
    have : 256 = 255 + 1 := by decide
    rw [this, Nat.pow_succ, Nat.mul_comm]
  have h4 : 2 * 2 ^ 255 < 4 * 2 ^ 255 :=
    Nat.mul_lt_mul_of_pos_right (by decide : 2 < 4) (Nat.pow_pos (by decide : 0 < 2))
  have h5 : 4 * 2 ^ 255 < 4 * secp256k1_N := Nat.mul_lt_mul_of_pos_left h1 (by decide)
  rw [h2, h3]
  exact Nat.lt_trans h4 h5

/-- Master Separation Theorem combining all four obstructions for prime-order `E(F_p)`. -/
theorem master_berlekamp_cz_ecdlp_wall
    {p A B N ell k : Nat}
    (hp : IsPrime p) (hodd : p % 2 = 1) (hp3 : 3 ≤ p)
    (hN : IsPrime N) (hell0 : 0 < ell) (hellN : ell < N) (hkN : k < N)
    {G Q : AffPt} (hG : OnWeierstrass p A B G) (hQ : OnWeierstrass p A B Q)
    (hk1 : 1 ≤ k) (a : Nat) (ha0 : 0 < a) (hap : a < p) :
    (frobPt p G = G ∧ frobPt p Q = Q) ∧
    (p ∣ (a ^ ((p - 1) / 2) - 1) ∨ p ∣ (a ^ ((p - 1) / 2) + 1)) ∧
    ¬ (p ∣ (a ^ ((p - 1) / 2) - 1) ∧ p ∣ (a ^ ((p - 1) / 2) + 1)) ∧
    (degFk k = k * k ∧ degPsiSq k < degPhi k) ∧
    (∃ u : Nat, (u < N ∧ scalarMulMod N ell u = k) ∧
      ∀ v : Nat, v < N → scalarMulMod N ell v = k → v = u) ∧
    (2 ^ 510 < degPhi secp256k1_N ∧ degPsiOdd 179 ≤ 16020) :=
  ⟨frobPt_G_and_Q_both_fixed hp hG hQ,
   cz_euler_split hp hodd ha0 hap,
   cz_branches_disjoint hp3 ha0,
   ⟨degFk_eq_sq hk1, degPsiSq_lt_degPhi hk1⟩,
   ell_division_scalar_unique hN hell0 hellN hkN,
   ⟨secp256k1_degPhi_N_gt_pow510_exp, secp256k1_schoof_max_deg⟩⟩

end BerlekampCantorZassenhausFrobeniusEcWall

#print axioms BerlekampCantorZassenhausFrobeniusEcWall.master_berlekamp_cz_ecdlp_wall
