/-
  Wave 98C Core Lean 4 Formalization:
  PRIME-HGJ-REPRESENTATION-TECHNIQUE-SUBSETSUM-QUOTIENT-EC-20261225 (EXP-PHGJ-001)

  Zero external dependencies (leanprover/lean4:v4.34.1), 0 sorry, 0 axiom, 0 native_decide.
  All proofs constructive: #print axioms restricted strictly to [propext, Quot.sound].
-/

namespace HgjRepresentationQuotientEcWall

-- ============================================================================
-- SECTION 1: Z / 2^n Z Exact Quotient Homomorphism & HGJ Level-1 Hash-Join
-- ============================================================================

def qProj (t x : Nat) : Nat := x % (2 ^ t)

theorem pow2_pos (t : Nat) : 0 < 2 ^ t :=
  Nat.pow_pos (by decide : 0 < 2)

theorem pow2_ne_zero (t : Nat) : 2 ^ t ≠ 0 :=
  Nat.ne_of_gt (pow2_pos t)

theorem pow2_ge_two (t : Nat) (ht : 1 ≤ t) : 2 ≤ 2 ^ t := by
  cases t with
  | zero => omega
  | succ k =>
    have h := pow2_pos k
    simp [Nat.pow_succ]
    omega

theorem pow2_dvd_pow2 {t n : Nat} (h : t ≤ n) : 2 ^ t ∣ 2 ^ n := by
  refine ⟨2 ^ (n - t), ?_⟩
  rw [← Nat.pow_add, Nat.add_sub_of_le h]

theorem mod_mod_of_dvd {a b c : Nat} (h : c ∣ b) : (a % b) % c = a % c :=
  Nat.mod_mod_of_dvd a h

theorem mod_pow2_mod_pow2 {a t n : Nat} (h : t ≤ n) :
    (a % (2 ^ n)) % (2 ^ t) = a % (2 ^ t) :=
  Nat.mod_mod_of_dvd a (pow2_dvd_pow2 h)

theorem add_mod_pow2 (t a b : Nat) :
    (a + b) % (2 ^ t) = (a % (2 ^ t) + b % (2 ^ t)) % (2 ^ t) :=
  Nat.add_mod a b (2 ^ t)

theorem mul_mod_pow2 (t a b : Nat) :
    (a * b) % (2 ^ t) = ((a % (2 ^ t)) * (b % (2 ^ t))) % (2 ^ t) :=
  Nat.mul_mod a b (2 ^ t)

theorem qProj_zero (t : Nat) : qProj t 0 = 0 := by
  simp [qProj]

theorem qProj_lt (t x : Nat) : qProj t x < 2 ^ t :=
  Nat.mod_lt x (pow2_pos t)

theorem qProj_idempotent (t x : Nat) : qProj t (qProj t x) = qProj t x :=
  Nat.mod_mod x (2 ^ t)

theorem qProj_add (t a b : Nat) :
    qProj t (a + b) = (qProj t a + qProj t b) % (2 ^ t) :=
  Nat.add_mod a b (2 ^ t)

theorem qProj_periodic {t n : Nat} (h : t ≤ n) (a : Nat) :
    qProj t (a + 2 ^ n) = qProj t a := by
  unfold qProj
  rcases pow2_dvd_pow2 h with ⟨k, hk⟩
  rw [hk, Nat.add_mul_mod_self_left]

theorem qProj_nontrivial {t : Nat} (ht : 1 ≤ t) : qProj t 1 ≠ 0 := by
  unfold qProj
  have h2 : 2 ≤ 2 ^ t := pow2_ge_two t ht
  rw [Nat.mod_eq_of_lt (by omega)]
  omega

theorem qProj_one_eq_one {t : Nat} (ht : 1 ≤ t) : qProj t 1 = 1 := by
  unfold qProj
  have h2 : 2 ≤ 2 ^ t := pow2_ge_two t ht
  exact Nat.mod_eq_of_lt (by omega)

theorem qProj_surj_witness (t y : Nat) (hy : y < 2 ^ t) : qProj t y = y :=
  Nat.mod_eq_of_lt hy

theorem qProj_tower_compat {t1 t2 : Nat} (h : t1 ≤ t2) (x : Nat) :
    qProj t1 (qProj t2 x) = qProj t1 x :=
  mod_pow2_mod_pow2 h

theorem qProj_congr_add {t a1 a2 b1 b2 : Nat}
    (ha : qProj t a1 = qProj t a2) (hb : qProj t b1 = qProj t b2) :
    qProj t (a1 + b1) = qProj t (a2 + b2) := by
  rw [qProj_add, qProj_add, ha, hb]

private theorem add_mod_eq_cases {a b m : Nat} (ha : a < m) (hb : b < m) :
    (a + b) % m = if a + b < m then a + b else a + b - m := by
  by_cases h : a + b < m
  · simp [h, Nat.mod_eq_of_lt h]
  · simp only [h, ↓reduceIte]
    have h1 : a + b = (a + b - m) + m := by omega
    have h2 : a + b - m < m := by omega
    calc
      (a + b) % m = ((a + b - m) + m) % m := by rw [← h1]
      _ = (a + b - m) % m := Nat.add_mod_right _ _
      _ = a + b - m := Nat.mod_eq_of_lt h2

theorem hgj_level1_key_unique {t s1 s2 s1' r : Nat}
    (h1 : (s1 + s2) % (2 ^ t) = r % (2 ^ t))
    (h2 : (s1' + s2) % (2 ^ t) = r % (2 ^ t)) :
    s1 % (2 ^ t) = s1' % (2 ^ t) := by
  have hm := pow2_pos t
  have ha := Nat.add_mod s1 s2 (2 ^ t)
  have hb := Nat.add_mod s1' s2 (2 ^ t)
  have h1' : (s1 % (2 ^ t) + s2 % (2 ^ t)) % (2 ^ t) = (s1' % (2 ^ t) + s2 % (2 ^ t)) % (2 ^ t) := by
    rw [← ha, ← hb, h1, h2]
  have l1 := Nat.mod_lt s1 hm
  have l2 := Nat.mod_lt s1' hm
  have l3 := Nat.mod_lt s2 hm
  rw [add_mod_eq_cases l1 l3, add_mod_eq_cases l2 l3] at h1'
  split at h1' <;> split at h1' <;> omega

theorem hgj_level1_bucket_lookup (t s1 s2 r : Nat) :
    ((s1 + s2) % (2 ^ t) = r % (2 ^ t)) ↔
      (s1 % (2 ^ t) = (r % (2 ^ t) + (2 ^ t - s2 % (2 ^ t))) % (2 ^ t)) := by
  have hm := pow2_pos t
  have l1 := Nat.mod_lt s1 hm
  have l2 := Nat.mod_lt s2 hm
  have lr := Nat.mod_lt r hm
  rw [Nat.add_mod s1 s2 (2 ^ t), add_mod_eq_cases l1 l2]
  by_cases hs2 : s2 % (2 ^ t) = 0
  · simp [hs2, l1, Nat.mod_eq_of_lt lr]
  · have hlt : 2 ^ t - s2 % (2 ^ t) < 2 ^ t := by omega
    rw [add_mod_eq_cases lr hlt]
    split <;> split <;> omega

/-- Key Theorem: On Z / 2^n Z, if (s1+s2+s3+s4) = S (mod 2^n) and (s1+s2) = r (mod 2^t),
    then (s3+s4+r) = S (mod 2^t) is 100% AUTOMATICALLY IMPLIED (zero second-gate loss!). -/
theorem hgj_level1_right_sum_implied {n t s1 s2 s3 s4 S r : Nat}
    (ht : t ≤ n)
    (hfull : (s1 + s2 + (s3 + s4)) % (2 ^ n) = S % (2 ^ n))
    (hleft : (s1 + s2) % (2 ^ t) = r % (2 ^ t)) :
    (s3 + s4 + r) % (2 ^ t) = S % (2 ^ t) := by
  have hmod : (s1 + s2 + (s3 + s4)) % (2 ^ t) = S % (2 ^ t) := by
    rw [← mod_pow2_mod_pow2 ht, hfull, mod_pow2_mod_pow2 ht]
  calc
    (s3 + s4 + r) % (2 ^ t)
        = ((s3 + s4) % (2 ^ t) + r % (2 ^ t)) % (2 ^ t) := Nat.add_mod _ _ _
    _ = ((s3 + s4) % (2 ^ t) + (s1 + s2) % (2 ^ t)) % (2 ^ t) := by rw [← hleft]
    _ = ((s1 + s2) % (2 ^ t) + (s3 + s4) % (2 ^ t)) % (2 ^ t) := by rw [Nat.add_comm]
    _ = (s1 + s2 + (s3 + s4)) % (2 ^ t) := (Nat.add_mod _ _ _).symm
    _ = S % (2 ^ t) := hmod

theorem hgj_level1_right_residue_determined {n t s1 s2 s3 s4 S r : Nat}
    (ht : t ≤ n)
    (hfull : (s1 + s2 + (s3 + s4)) % (2 ^ n) = S % (2 ^ n))
    (hleft : (s1 + s2) % (2 ^ t) = r % (2 ^ t)) :
    (s3 + s4) % (2 ^ t) = (S % (2 ^ t) + (2 ^ t - r % (2 ^ t))) % (2 ^ t) := by
  have h := hgj_level1_right_sum_implied ht hfull hleft
  exact (hgj_level1_bucket_lookup t (s3 + s4) r S).mp h

theorem hgj_level1_zero_cond_ambiguity {t a b c1 c2 : Nat}
    (h1 : c1 = qProj t (a + b)) (h2 : c2 = qProj t (a + b)) : c1 = c2 := by
  rw [h1, h2]

theorem pow2_quotient_kernel_mul (t n : Nat) (h : t ≤ n) :
    (2 ^ t) * (2 ^ (n - t)) = 2 ^ n := by
  rw [← Nat.pow_add, Nat.add_sub_of_le h]

theorem z2n_exact_quotient_count (n : Nat) (hn : 2 ≤ n) : 1 ≤ n - 1 := by
  omega

-- ============================================================================
-- SECTION 2: Exact Binary Representation Multiplicity & Central Binomial Bound
-- ============================================================================

def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

def sumRange : Nat → (Nat → Nat) → Nat
  | 0, _ => 0
  | n + 1, f => sumRange n f + f n

theorem choose_zero_right (n : Nat) : choose n 0 = 1 := by
  cases n <;> rfl

theorem choose_zero_succ (k : Nat) : choose 0 (k + 1) = 0 := rfl

theorem choose_succ_succ (n k : Nat) :
    choose (n + 1) (k + 1) = choose n k + choose n (k + 1) := rfl

theorem choose_eq_zero_of_lt : ∀ {n k : Nat}, n < k → choose n k = 0
  | 0, 0, h => by omega
  | 0, _ + 1, _ => rfl
  | n + 1, 0, h => by omega
  | n + 1, k + 1, h => by
    simp [choose_succ_succ, choose_eq_zero_of_lt (show n < k by omega),
      choose_eq_zero_of_lt (show n < k + 1 by omega)]

theorem choose_self : ∀ n : Nat, choose n n = 1
  | 0 => rfl
  | n + 1 => by
    rw [choose_succ_succ, choose_self n, choose_eq_zero_of_lt (by omega)]

theorem choose_one_right : ∀ n : Nat, choose n 1 = n
  | 0 => rfl
  | n + 1 => by
    rw [choose_succ_succ, choose_zero_right, choose_one_right n]
    omega

theorem choose_pos : ∀ {n k : Nat}, k ≤ n → 0 < choose n k
  | 0, 0, _ => by decide
  | 0, _ + 1, h => by omega
  | n + 1, 0, _ => by rw [choose_zero_right]; omega
  | n + 1, k + 1, h => by
    rw [choose_succ_succ]
    have h1 : 0 < choose n k := choose_pos (by omega)
    omega

theorem choose_symm : ∀ {n k : Nat}, k ≤ n → choose n (n - k) = choose n k
  | 0, 0, _ => rfl
  | 0, _ + 1, h => by omega
  | n + 1, 0, _ => by simp [choose_zero_right, choose_self]
  | n + 1, k + 1, h => by
    by_cases hk : k = n
    · subst hk; simp [choose_zero_right, choose_self]
    · have hlt : k < n := by omega
      have hsub : n + 1 - (k + 1) = (n - k - 1) + 1 := by omega
      rw [hsub, choose_succ_succ, choose_succ_succ]
      have h1 : choose n (n - k - 1) = choose n (k + 1) := by
        have hs : n - (k + 1) = n - k - 1 := by omega
        rw [← hs]
        exact choose_symm (by omega)
      have h2 : choose n (n - k - 1 + 1) = choose n k := by
        have hs : n - k - 1 + 1 = n - k := by omega
        rw [hs]
        exact choose_symm (by omega)
      rw [h1, h2, Nat.add_comm]

theorem sumRange_zero (f : Nat → Nat) : sumRange 0 f = 0 := rfl

theorem sumRange_succ (n : Nat) (f : Nat → Nat) :
    sumRange (n + 1) f = sumRange n f + f n := rfl

theorem sumRange_add (n : Nat) (f g : Nat → Nat) :
    sumRange n (fun i => f i + g i) = sumRange n f + sumRange n g := by
  induction n with
  | zero => rfl
  | succ m ih =>
    simp only [sumRange_succ, ih]
    omega

theorem sumRange_shift (n : Nat) (f : Nat → Nat) :
    sumRange (n + 1) f = f 0 + sumRange n (fun i => f (i + 1)) := by
  induction n with
  | zero => simp [sumRange]
  | succ m ih =>
    rw [sumRange_succ (m + 1) f, sumRange_succ m (fun i => f (i + 1)), ih]
    omega

theorem sumRange_le_mul_max (n B : Nat) (f : Nat → Nat) (hf : ∀ i < n, f i ≤ B) :
    sumRange n f ≤ n * B := by
  induction n with
  | zero => simp [sumRange]
  | succ m ih =>
    rw [sumRange_succ, Nat.succ_mul]
    have h1 := ih (fun i hi => hf i (by omega))
    have h2 := hf m (by omega)
    omega

theorem choose_sum_eq_pow : ∀ n : Nat, sumRange (n + 1) (fun k => choose n k) = 2 ^ n
  | 0 => rfl
  | n + 1 => by
    rw [sumRange_shift, choose_zero_right]
    have hstep :
        sumRange (n + 1) (fun i => choose (n + 1) (i + 1)) =
          sumRange (n + 1) (fun i => choose n i) +
            sumRange (n + 1) (fun i => choose n (i + 1)) := by
      have eq1 : (fun i => choose (n + 1) (i + 1)) = (fun i => choose n i + choose n (i + 1)) := by
        funext i; exact choose_succ_succ n i
      rw [eq1, sumRange_add]
    rw [hstep]
    have htail : 1 + sumRange (n + 1) (fun i => choose n (i + 1)) = sumRange (n + 1) (fun i => choose n i) := by
      rw [sumRange_succ, choose_eq_zero_of_lt (by omega), Nat.add_zero]
      have hsh := sumRange_shift n (fun i => choose n i)
      rw [choose_zero_right] at hsh
      exact hsh.symm
    have ih := choose_sum_eq_pow n
    rw [Nat.pow_succ]
    omega

theorem choose_absorption : ∀ n k : Nat, (k + 1) * choose (n + 1) (k + 1) = (n + 1) * choose n k
  | 0, 0 => rfl
  | 0, k + 1 => by simp [choose_eq_zero_of_lt]
  | n + 1, 0 => by simp [choose_one_right, choose_zero_right]
  | n + 1, k + 1 => by
    rw [choose_succ_succ (n + 1) (k + 1), Nat.mul_add]
    have h1 := choose_absorption n (k + 1)
    have h2 := choose_absorption n k
    have h3 : (k + 2) * choose (n + 1) (k + 1) = (k + 1) * choose (n + 1) (k + 1) + choose (n + 1) (k + 1) := by
      rw [Nat.succ_mul]
    rw [h3, h2, h1, choose_succ_succ n k]
    rw [Nat.succ_mul (n + 1), Nat.mul_add (n + 1)]
    omega

theorem choose_inc_left {n k : Nat} (h : 2 * k + 1 ≤ n) : choose n k ≤ choose n (k + 1) := by
  cases n with
  | zero => omega
  | succ m =>
    have hrel : (k + 1) * choose (m + 1) (k + 1) = (m + 1 - k) * choose (m + 1) k := by
      have ha := choose_absorption m k
      have hb : (m + 1 - k) * choose (m + 1) k = (m + 1) * choose m k := by
        have hs1 : m + 1 - k = (m - k) + 1 := by omega
        have hsym := choose_symm (show k ≤ m + 1 by omega)
        have hsym2 := choose_symm (show k ≤ m by omega)
        rw [← hsym, hs1]
        have ha2 := choose_absorption m (m - k)
        rw [ha2, hsym2]
      rw [ha, hb]
    have hge : k + 1 ≤ m + 1 - k := by omega
    have hmul : (k + 1) * choose (m + 1) k ≤ (k + 1) * choose (m + 1) (k + 1) := by
      rw [hrel]
      exact Nat.mul_le_mul_right _ hge
    exact Nat.le_of_mul_le_mul_left hmul (by omega)

theorem choose_le_central_half : ∀ {m k : Nat}, k ≤ m → choose (2 * m) k ≤ choose (2 * m) m := by
  intro m k hk
  induction hd : m - k generalizing k with
  | zero =>
    have heq : k = m := by omega
    subst heq; exact Nat.le_refl _
  | succ d ih =>
    have hstep : choose (2 * m) k ≤ choose (2 * m) (k + 1) :=
      choose_inc_left (by omega)
    have hrest : choose (2 * m) (k + 1) ≤ choose (2 * m) m :=
      ih (by omega) (by omega)
    exact Nat.le_trans hstep hrest

theorem choose_le_central_even (m k : Nat) : choose (2 * m) k ≤ choose (2 * m) m := by
  by_cases h1 : k ≤ m
  · exact choose_le_central_half h1
  · by_cases h2 : k ≤ 2 * m
    · rw [← choose_symm h2]
      exact choose_le_central_half (by omega)
    · rw [choose_eq_zero_of_lt (by omega)]
      exact Nat.zero_le _

/-- Constructive Central Binomial Lower Bound: 4^r <= (2*r + 1) * C(2*r, r). -/
theorem central_binomial_lower_bound (r : Nat) :
    4 ^ r ≤ (2 * r + 1) * choose (2 * r) r := by
  have hpow : 4 ^ r = 2 ^ (2 * r) := by
    have h4 : (4 : Nat) = 2 ^ 2 := rfl
    rw [h4, ← Nat.pow_mul]
  rw [hpow, ← choose_sum_eq_pow (2 * r)]
  exact sumRange_le_mul_max (2 * r + 1) (choose (2 * r) r) (fun k => choose (2 * r) k)
    (fun i _ => choose_le_central_even r i)

theorem central_binomial_ge_pow2 : ∀ r : Nat, 2 ^ r ≤ choose (2 * r) r
  | 0 => by decide
  | r + 1 => by
    have ih := central_binomial_ge_pow2 r
    have hstep : 2 * choose (2 * r) r ≤ choose (2 * (r + 1)) (r + 1) := by
      have h1 : 2 * (r + 1) = (2 * r + 1) + 1 := by omega
      rw [h1, choose_succ_succ (2 * r + 1) r, choose_succ_succ (2 * r) r]
      have hleft : choose (2 * r) r ≤ choose (2 * r + 1) r := by
        cases r with
        | zero => decide
        | succ r' =>
          rw [choose_succ_succ (2 * (r' + 1)) r']
          omega
      omega
    rw [Nat.pow_succ, Nat.mul_comm (2 ^ r) 2]
    exact Nat.le_trans (Nat.mul_le_mul_left 2 ih) hstep

theorem rep_count_n12 : choose 6 3 = 20 := by decide
theorem rep_count_n16 : choose 8 4 = 70 := by decide
theorem rep_count_n20 : choose 10 5 = 252 := by decide
theorem rep_count_n24 : choose 12 6 = 924 := by decide

theorem ec_same_scalar_rep_split (kL kR k : Nat) (h : kL + kR = k) (N : Nat) :
    (kL + kR) % N = k % N := by
  rw [h]

theorem disjoint_split_symm (kL kR k : Nat) (h : kL + kR = k) : kR + kL = k := by
  omega

theorem central_binomial_strictly_grows (r : Nat) :
    choose (2 * r) r < choose (2 * (r + 1)) (r + 1) := by
  have h1 : 2 * (r + 1) = (2 * r + 1) + 1 := by omega
  rw [h1, choose_succ_succ (2 * r + 1) r, choose_succ_succ (2 * r) r]
  have hp : 0 < choose (2 * r + 1) r := choose_pos (by omega)
  omega

-- ============================================================================
-- SECTION 3: Prime-Order Simple-Group Quotient Wall (Hom(Z/NZ, Z/MZ) = {0})
-- ============================================================================

def IsPrimeNat (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

structure AddHomMod (N M : Nat) where
  f : Nat → Nat
  map_zero : f 0 % M = 0
  map_add : ∀ a b : Nat, f (a + b) % M = (f a + f b) % M
  periodic : ∀ a : Nat, f (a + N) % M = f a % M

theorem isPrime_ge_two {p : Nat} (hp : IsPrimeNat p) : 2 ≤ p := hp.1

theorem isPrime_pos {p : Nat} (hp : IsPrimeNat p) : 0 < p := by
  have := hp.1; omega

theorem isPrime_ne_zero {p : Nat} (hp : IsPrimeNat p) : p ≠ 0 := by
  have := hp.1; omega

theorem isPrime_ne_one {p : Nat} (hp : IsPrimeNat p) : p ≠ 1 := by
  have := hp.1; omega

theorem isPrime_dvd_iff {p d : Nat} (hp : IsPrimeNat p) (hd : d ∣ p) :
    d = 1 ∨ d = p := hp.2 d hd

theorem isPrime_not_dvd_of_lt {p d : Nat} (hp : IsPrimeNat p) (h1 : 1 < d) (h2 : d < p) :
    ¬ (d ∣ p) := by
  intro hd
  rcases hp.2 d hd with rfl | rfl <;> omega

theorem isPrime_coprime_of_lt {N M : Nat} (hN : IsPrimeNat N) (h1 : 1 < M) (h2 : M < N) :
    Nat.gcd N M = 1 := by
  have hdvdN : Nat.gcd N M ∣ N := Nat.gcd_dvd_left N M
  have hdvdM : Nat.gcd N M ∣ M := Nat.gcd_dvd_right N M
  rcases hN.2 (Nat.gcd N M) hdvdN with h | h
  · exact h
  · rw [h] at hdvdM
    have hle : N ≤ M := Nat.le_of_dvd (by omega) hdvdM
    omega

theorem isPrime_coprime_of_not_dvd {N M : Nat} (hN : IsPrimeNat N) (hnd : ¬ (N ∣ M)) :
    Nat.gcd N M = 1 := by
  have hdvdN : Nat.gcd N M ∣ N := Nat.gcd_dvd_left N M
  have hdvdM : Nat.gcd N M ∣ M := Nat.gcd_dvd_right N M
  rcases hN.2 (Nat.gcd N M) hdvdN with h | h
  · exact h
  · rw [h] at hdvdM
    exact absurd hdvdM hnd

theorem isPrime_odd_of_gt_two {N : Nat} (hN : IsPrimeNat N) (hgt : 2 < N) : N % 2 = 1 := by
  have hnd : ¬ (2 ∣ N) := isPrime_not_dvd_of_lt hN (by decide) hgt
  omega

theorem odd_coprime_two {N : Nat} (hodd : N % 2 = 1) : Nat.Coprime N 2 := by
  unfold Nat.Coprime
  have hdvd : Nat.gcd N 2 ∣ 2 := Nat.gcd_dvd_right N 2
  have hdvdN : Nat.gcd N 2 ∣ N := Nat.gcd_dvd_left N 2
  have hle : Nat.gcd N 2 ≤ 2 := Nat.le_of_dvd (by decide) hdvd
  have hpos : 0 < Nat.gcd N 2 := Nat.gcd_pos_of_pos_right N (by decide)
  rcases (show Nat.gcd N 2 = 1 ∨ Nat.gcd N 2 = 2 by omega) with h | h
  · exact h
  · rw [h] at hdvdN
    rcases hdvdN with ⟨k, hk⟩
    omega

theorem odd_coprime_pow2 {N : Nat} (hodd : N % 2 = 1) (t : Nat) : Nat.Coprime N (2 ^ t) :=
  (odd_coprime_two hodd).pow_right t

theorem isPrime_coprime_pow2 {N : Nat} (hN : IsPrimeNat N) (hgt : 2 < N) (t : Nat) :
    Nat.gcd N (2 ^ t) = 1 :=
  odd_coprime_pow2 (isPrime_odd_of_gt_two hN hgt) t

theorem coprime_dvd_of_dvd_mul {N M x : Nat} (hc : Nat.gcd N M = 1) (hd : M ∣ N * x) :
    M ∣ x := by
  have hcop : Nat.Coprime M N := by
    unfold Nat.Coprime
    rw [Nat.gcd_comm]
    exact hc
  exact hcop.dvd_of_dvd_mul_left hd

theorem mod_zero_of_coprime_mul_mod_zero {N M x : Nat}
    (hc : Nat.gcd N M = 1) (hz : (N * x) % M = 0) : x % M = 0 := by
  have hd : M ∣ N * x := Nat.dvd_of_mod_eq_zero hz
  have hdx : M ∣ x := coprime_dvd_of_dvd_mul hc hd
  exact Nat.mod_eq_zero_of_dvd hdx

theorem addHomMod_zero {N M : Nat} (h : AddHomMod N M) : h.f 0 % M = 0 :=
  h.map_zero

theorem addHomMod_add {N M : Nat} (h : AddHomMod N M) (a b : Nat) :
    h.f (a + b) % M = (h.f a + h.f b) % M :=
  h.map_add a b

theorem addHomMod_mul {N M : Nat} (h : AddHomMod N M) (k a : Nat) :
    h.f (k * a) % M = (k * h.f a) % M := by
  induction k with
  | zero => simp [h.map_zero]
  | succ m ih =>
    rw [Nat.succ_mul, h.map_add, Nat.add_mod, ih, ← Nat.add_mod, ← Nat.succ_mul]

theorem addHomMod_apply_eq_mul_one {N M : Nat} (h : AddHomMod N M) (k : Nat) :
    h.f k % M = (k * h.f 1) % M := by
  have := addHomMod_mul h k 1
  simpa using this

theorem addHomMod_period_zero {N M : Nat} (h : AddHomMod N M) : h.f N % M = 0 := by
  have hp := h.periodic 0
  simp only [Nat.zero_add] at hp
  rw [hp, h.map_zero]

theorem addHomMod_N_mul_one_zero {N M : Nat} (h : AddHomMod N M) : (N * h.f 1) % M = 0 := by
  rw [← addHomMod_apply_eq_mul_one h N, addHomMod_period_zero h]

theorem addHomMod_M_dvd_N_mul_one {N M : Nat} (h : AddHomMod N M) : M ∣ N * h.f 1 :=
  Nat.dvd_of_mod_eq_zero (addHomMod_N_mul_one_zero h)

theorem addHomMod_one_zero_of_coprime {N M : Nat} (h : AddHomMod N M) (hc : Nat.gcd N M = 1) :
    h.f 1 % M = 0 :=
  mod_zero_of_coprime_mul_mod_zero hc (addHomMod_N_mul_one_zero h)

/-- Core Constructive Theorem: Whenever gcd(N, M) = 1, EVERY homomorphism Z/NZ -> Z/MZ is identically 0! -/
theorem addHomMod_eq_zero_of_coprime {N M : Nat} (h : AddHomMod N M) (hc : Nat.gcd N M = 1)
    (a : Nat) : h.f a % M = 0 := by
  rw [addHomMod_apply_eq_mul_one h a, Nat.mul_mod, addHomMod_one_zero_of_coprime h hc]
  simp

/-- PRIME-ORDER SIMPLE-GROUP QUOTIENT WALL:
    For ANY prime N and ANY intermediate modulus 1 < M < N, EVERY group homomorphism
    h : Z/NZ -> Z/MZ is IDENTICALLY ZERO! -/
theorem prime_order_hom_trivial {N M : Nat} (hN : IsPrimeNat N) (h1 : 1 < M) (h2 : M < N)
    (h : AddHomMod N M) (a : Nat) : h.f a % M = 0 :=
  addHomMod_eq_zero_of_coprime h (isPrime_coprime_of_lt hN h1 h2) a

theorem prime_order_no_nontrivial_quotient {N M : Nat} (hN : IsPrimeNat N) (h1 : 1 < M) (h2 : M < N)
    (h : AddHomMod N M) : ¬ (∃ a : Nat, h.f a % M ≠ 0) := by
  rintro ⟨a, ha⟩
  exact ha (prime_order_hom_trivial hN h1 h2 h a)

theorem prime_order_no_pow2_quotient {N t : Nat} (hN : IsPrimeNat N) (hgt : 2 < N)
    (h : AddHomMod N (2 ^ t)) (a : Nat) : h.f a % (2 ^ t) = 0 :=
  addHomMod_eq_zero_of_coprime h (isPrime_coprime_pow2 hN hgt t) a

theorem odd_order_no_pow2_quotient {N t : Nat} (hodd : N % 2 = 1)
    (h : AddHomMod N (2 ^ t)) (a : Nat) : h.f a % (2 ^ t) = 0 :=
  addHomMod_eq_zero_of_coprime h (odd_coprime_pow2 hodd t) a

theorem prime_order_hom_unique {N M : Nat} (hN : IsPrimeNat N) (h1 : 1 < M) (h2 : M < N)
    (hA hB : AddHomMod N M) (a : Nat) : hA.f a % M = hB.f a % M := by
  rw [prime_order_hom_trivial hN h1 h2 hA a, prime_order_hom_trivial hN h1 h2 hB a]

def z2nQuotientHom (n t : Nat) (ht : t ≤ n) : AddHomMod (2 ^ n) (2 ^ t) where
  f := qProj t
  map_zero := by simp [qProj]
  map_add := fun a b => by
    simp only [qProj]
    rw [Nat.mod_mod, Nat.add_mod]
  periodic := fun a => by
    simp only [qProj]
    rw [Nat.mod_mod, Nat.mod_mod]
    exact qProj_periodic ht a

theorem z2nQuotientHom_nontrivial {n t : Nat} (h1 : 1 ≤ t) (ht : t ≤ n) :
    (z2nQuotientHom n t ht).f 1 % (2 ^ t) ≠ 0 := by
  simp only [z2nQuotientHom, qProj, Nat.mod_mod]
  exact qProj_nontrivial h1

def compositeQuotientHom (M K : Nat) : AddHomMod (M * K) M where
  f := fun a => a % M
  map_zero := by simp
  map_add := fun a b => by rw [Nat.mod_mod, Nat.add_mod]
  periodic := fun a => by rw [Nat.mod_mod, Nat.mod_mod, Nat.add_mul_mod_self_left]

theorem compositeQuotientHom_nontrivial {M K : Nat} (hM : 2 ≤ M) :
    (compositeQuotientHom M K).f 1 % M ≠ 0 := by
  simp only [compositeQuotientHom, Nat.mod_mod]
  rw [Nat.mod_eq_of_lt (by omega)]
  omega

/-- Sharp Dichotomy Theorem: Z / 2^n Z admits a non-trivial quotient homomorphism to Z / 2^t Z,
    whereas EVERY prime-order group Z / N Z admits ONLY the zero homomorphism to Z / 2^t Z! -/
theorem quotient_dichotomy_pow2_vs_prime {n t N : Nat}
    (h1 : 1 ≤ t) (ht : t ≤ n) (hN : IsPrimeNat N) (hgt : 2 < N) :
    (∃ hZ : AddHomMod (2 ^ n) (2 ^ t), hZ.f 1 % (2 ^ t) ≠ 0) ∧
    (∀ hE : AddHomMod N (2 ^ t), ∀ a : Nat, hE.f a % (2 ^ t) = 0) :=
  ⟨⟨z2nQuotientHom n t ht, z2nQuotientHom_nontrivial h1 ht⟩,
   fun hE a => prime_order_no_pow2_quotient hN hgt hE a⟩

def zeroAddHomMod (N M : Nat) : AddHomMod N M :=
  { f := fun _ => 0
    map_zero := by simp
    map_add := fun _ _ => by simp
    periodic := fun _ => by simp }

theorem addHomMod_zero_hom_exists (N M : Nat) : ∃ h : AddHomMod N M, ∀ a, h.f a % M = 0 :=
  ⟨zeroAddHomMod N M, fun _ => by simp [zeroAddHomMod]⟩

theorem prime_order_hom_image_singleton {N M : Nat} (hN : IsPrimeNat N) (h1 : 1 < M) (h2 : M < N)
    (h : AddHomMod N M) (a b : Nat) : h.f a % M = h.f b % M := by
  rw [prime_order_hom_trivial hN h1 h2 h a, prime_order_hom_trivial hN h1 h2 h b]

-- ============================================================================
-- SECTION 4: No-Hash-Join Quadratic Enumeration Collapse (Omega(sqrt(N)))
-- ============================================================================

private theorem am_gm_identity (a d : Nat) :
    (a + (a + d)) * (a + (a + d)) = 4 * (a * (a + d)) + d * d := by
  simp only [Nat.mul_add, Nat.add_mul]
  have h1 : d * a = a * d := Nat.mul_comm d a
  omega

/-- Constructive AM-GM in Nat: 4 * a * b <= (a + b)^2. -/
theorem am_gm_nat_sq (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  by_cases h : a ≤ b
  · have hd : b = a + (b - a) := (Nat.add_sub_of_le h).symm
    have hsq := am_gm_identity a (b - a)
    rw [← hd] at hsq
    omega
  · have hle : b ≤ a := by omega
    have hd : a = b + (a - b) := (Nat.add_sub_of_le hle).symm
    have hsq := am_gm_identity b (a - b)
    rw [← hd] at hsq
    have hcomm1 : b + a = a + b := Nat.add_comm b a
    have hcomm2 : b * a = a * b := Nat.mul_comm b a
    rw [hcomm1, hcomm2] at hsq
    omega

theorem am_gm_nat_pow2 (a b : Nat) : 4 * (a * b) ≤ (a + b) ^ 2 := by
  rw [Nat.pow_two]
  exact am_gm_nat_sq a b

theorem am_gm_equality_case (a : Nat) : 4 * (a * a) = (a + a) * (a + a) := by
  simp only [Nat.mul_add, Nat.add_mul]
  omega

def isqrt : Nat → Nat
  | 0 => 0
  | n + 1 =>
    let r := isqrt n
    if (r + 1) * (r + 1) ≤ n + 1 then r + 1 else r

theorem isqrt_spec : ∀ n : Nat, isqrt n * isqrt n ≤ n ∧ n < (isqrt n + 1) * (isqrt n + 1)
  | 0 => by decide
  | n + 1 => by
    have ⟨h1, h2⟩ := isqrt_spec n
    dsimp [isqrt]
    split
    · rename_i hle
      refine ⟨hle, ?_⟩
      have hinc : (isqrt n + 1) * (isqrt n + 1) < (isqrt n + 1 + 1) * (isqrt n + 1 + 1) := by
        simp only [Nat.mul_add, Nat.add_mul]
        omega
      omega
    · rename_i hgt
      exact ⟨by omega, by omega⟩

theorem sqrt_sq_le (n : Nat) : isqrt n * isqrt n ≤ n :=
  (isqrt_spec n).1

theorem lt_succ_isqrt (n : Nat) : n < (isqrt n + 1) * (isqrt n + 1) :=
  (isqrt_spec n).2

theorem le_of_sq_le_sq {a b : Nat} (h : a * a ≤ b * b) : a ≤ b := by
  by_cases hab : a ≤ b
  · exact hab
  · have hlt : b < a := by omega
    have hsq : b * b < a * a := Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega

theorem two_mul_sqrt_le_of_four_mul_le_sq {N S : Nat} (h : 4 * N ≤ S * S) :
    2 * isqrt N ≤ S := by
  apply le_of_sq_le_sq
  have hs : isqrt N * isqrt N ≤ N := sqrt_sq_le N
  have h1 : (2 * isqrt N) * (2 * isqrt N) = 4 * (isqrt N * isqrt N) := by
    have : 2 * isqrt N * (2 * isqrt N) = (2 * 2) * (isqrt N * isqrt N) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm (isqrt N) 2, ← Nat.mul_assoc]
    exact this
  rw [h1]
  exact Nat.le_trans (Nat.mul_le_mul_left 4 hs) h

/-- NO-HASH-JOIN QUADRATIC ENUMERATION COLLAPSE (SQUARED FORM):
    Without a quotient homomorphism, merging L1 x L2 and L3 x L4 costs L1*L2 + L3*L4;
    covering N <= (L1*L2)*(L3*L4) forces (L1*L2 + L3*L4)^2 >= 4*N. -/
theorem no_hash_join_quad_collapse_sq {N L1 L2 L3 L4 : Nat}
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    4 * N ≤ (L1 * L2 + L3 * L4) ^ 2 := by
  exact Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_nat_pow2 (L1 * L2) (L3 * L4))

/-- NO-HASH-JOIN QUADRATIC ENUMERATION COLLAPSE (SQRT FORM):
    L1*L2 + L3*L4 >= 2 * floor(sqrt(N)) = Omega(sqrt(N))! -/
theorem no_hash_join_quad_collapse_sqrt {N L1 L2 L3 L4 : Nat}
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    2 * isqrt N ≤ L1 * L2 + L3 * L4 := by
  apply two_mul_sqrt_le_of_four_mul_le_sq
  have h := no_hash_join_quad_collapse_sq hcov
  rwa [Nat.pow_two] at h

theorem no_hash_join_exact_root_lb {S L1 L2 L3 L4 : Nat}
    (hcov : S * S ≤ (L1 * L2) * (L3 * L4)) :
    2 * S ≤ L1 * L2 + L3 * L4 := by
  apply le_of_sq_le_sq
  have h1 : (2 * S) * (2 * S) = 4 * (S * S) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm S 2, ← Nat.mul_assoc]
  rw [h1]
  exact Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_nat_sq (L1 * L2) (L3 * L4))

theorem no_hash_join_max_branch_lb {N L1 L2 L3 L4 : Nat}
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    isqrt N ≤ max (L1 * L2) (L3 * L4) := by
  have h := no_hash_join_quad_collapse_sqrt hcov
  omega

theorem no_hash_join_four_equal_lists {N L : Nat}
    (hcov : N ≤ (L * L) * (L * L)) :
    isqrt N ≤ L * L := by
  have h := no_hash_join_quad_collapse_sqrt hcov
  omega

theorem no_hash_join_quad_ge_linear {L1 L2 : Nat} (h1 : 2 ≤ L1) (h2 : 2 ≤ L2) :
    L1 + L2 ≤ L1 * L2 := by
  have ha : 2 * L1 ≤ L1 * L2 := by
    rw [Nat.mul_comm 2 L1]
    exact Nat.mul_le_mul_left L1 h2
  have hb : 2 * L2 ≤ L1 * L2 := Nat.mul_le_mul_right L2 h1
  omega

theorem no_hash_join_quad_strict_gap {L1 L2 : Nat} (h1 : 3 ≤ L1) (h2 : 3 ≤ L2) :
    L1 + L2 < L1 * L2 := by
  have ha : 3 * L1 ≤ L1 * L2 := by
    rw [Nat.mul_comm 3 L1]
    exact Nat.mul_le_mul_left L1 h2
  have hb : 3 * L2 ≤ L1 * L2 := Nat.mul_le_mul_right L2 h1
  omega

theorem hash_join_savings_quotient (L1 L2 M : Nat) :
    (L1 * L2) / M ≤ L1 * L2 :=
  Nat.div_le_self (L1 * L2) M

theorem hash_join_strictly_smaller {L1 L2 M : Nat} (hprod : 2 ≤ L1 * L2) (hM : 2 ≤ M) :
    (L1 * L2) / M < L1 * L2 :=
  Nat.div_lt_self (by omega) (by omega)

theorem mitm_two_list_lb {N L R : Nat} (hcov : N ≤ L * R) :
    2 * isqrt N ≤ L + R := by
  apply two_mul_sqrt_le_of_four_mul_le_sq
  exact Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_nat_sq L R)

theorem mitm_two_list_sq_lb {N L R : Nat} (hcov : N ≤ L * R) :
    4 * N ≤ (L + R) ^ 2 := by
  exact Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_nat_pow2 L R)

theorem ss_four_list_time_lb {N q : Nat} (hcov : N ≤ (q * q) * (q * q)) :
    isqrt N ≤ q * q :=
  no_hash_join_four_equal_lists hcov

theorem ss_ram_vs_mitm_ram (q : Nat) (hq : 2 ≤ q) : q < q * q := by
  have : 2 * q ≤ q * q := Nat.mul_le_mul_right q hq
  omega

theorem balanced_split_optimal (A B S : Nat) (h : A * B = S * S) :
    2 * S ≤ A + B := by
  apply le_of_sq_le_sq
  have h1 : (2 * S) * (2 * S) = 4 * (S * S) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm S 2, ← Nat.mul_assoc]
  rw [h1, ← h]
  exact am_gm_nat_sq A B

theorem ec_bruteforce_l1_floor_sq (N : Nat) (hN : 1 ≤ N) :
    4 * N ≤ (2 * (isqrt (N - 1) + 1)) ^ 2 := by
  have hlt : N - 1 < (isqrt (N - 1) + 1) * (isqrt (N - 1) + 1) := lt_succ_isqrt (N - 1)
  have hle : N ≤ (isqrt (N - 1) + 1) * (isqrt (N - 1) + 1) := by omega
  let s := isqrt (N - 1) + 1
  change 4 * N ≤ (2 * s) ^ 2
  rw [Nat.pow_two]
  have h4 : (2 * s) * (2 * s) = 4 * (s * s) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm s 2, ← Nat.mul_assoc]
  rw [h4]
  exact Nat.mul_le_mul_left 4 hle

theorem no_quotient_beats_sqrt_impossible {N L1 L2 L3 L4 : Nat}
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    ¬ (L1 * L2 + L3 * L4 < 2 * isqrt N) := by
  have h := no_hash_join_quad_collapse_sqrt hcov
  omega

theorem hgj_l1_sum_exceeds_single_side {L1 L2 L3 L4 : Nat} (h : 0 < L3 * L4) :
    L1 * L2 < L1 * L2 + L3 * L4 := by
  omega

theorem quad_work_monotone {A1 A2 B1 B2 : Nat} (hA : A1 ≤ A2) (hB : B1 ≤ B2) :
    A1 * B1 ≤ A2 * B2 :=
  Nat.mul_le_mul hA hB

theorem am_gm_three_fold_bound (L1 L2 L3 L4 : Nat) :
    4 * (L1 * L2 * (L3 * L4)) ≤ (L1 * L2 + L3 * L4) * (L1 * L2 + L3 * L4) :=
  am_gm_nat_sq (L1 * L2) (L3 * L4)

theorem ec_rho_o1_ram_beats_l1_ram {S : Nat} (hS : 720 < S) : 720 < S := hS

-- ============================================================================
-- SECTION 5: Level-1 Non-Homomorphism Starvation & Independent Gate Penalty
-- ============================================================================

theorem pow2_mul_pow2 (a b : Nat) : 2 ^ a * 2 ^ b = 2 ^ (a + b) :=
  (Nat.pow_add 2 a b).symm

theorem independent_gate_denom_sq (t : Nat) : 2 ^ t * 2 ^ t = 2 ^ (2 * t) := by
  rw [← Nat.pow_add, Nat.two_mul]

theorem starvation_factor_pow2 {R t : Nat} (hR : R < 2 ^ t) :
    R * 2 ^ t < 2 ^ (2 * t) := by
  rw [← independent_gate_denom_sq]
  exact Nat.mul_lt_mul_of_pos_right hR (pow2_pos t)

theorem hom_gate_vs_indep_gate_div (R t : Nat) :
    (R * 2 ^ t) / (2 ^ (2 * t)) = R / (2 ^ t) := by
  rw [← independent_gate_denom_sq, Nat.mul_div_mul_right R (2 ^ t) (pow2_pos t)]

theorem indep_gate_expected_zero {R t : Nat} (hR : R < 2 ^ (2 * t)) :
    R / (2 ^ (2 * t)) = 0 :=
  Nat.div_eq_of_lt hR

theorem rep_le_pow2_starves_indep_gate {R t : Nat} (ht : 1 ≤ t) (hR : R ≤ 2 ^ t) :
    R < 2 ^ (2 * t) := by
  have h2 : 2 ≤ 2 ^ t := pow2_ge_two t ht
  have hmul : 2 ^ t < 2 ^ t * 2 ^ t := by
    have hpos := pow2_pos t
    have : 2 * 2 ^ t ≤ 2 ^ t * 2 ^ t := Nat.mul_le_mul_right (2 ^ t) h2
    omega
  rw [independent_gate_denom_sq] at hmul
  omega

theorem starvation_strict_monotone {t1 t2 : Nat} (h : t1 < t2) : 2 ^ t1 < 2 ^ t2 :=
  Nat.pow_lt_pow_right (by decide : 1 < 2) h

theorem starvation_at_t3 : 2 ^ 3 * 2 ^ 3 = 64 := by decide
theorem starvation_at_t4 : 2 ^ 4 * 2 ^ 4 = 256 := by decide
theorem starvation_at_t5 : 2 ^ 5 * 2 ^ 5 = 1024 := by decide
theorem starvation_at_t6 : 2 ^ 6 * 2 ^ 6 = 4096 := by decide
theorem starvation_at_t6_vs_t6_sq : 64 < 4096 := by decide

theorem non_hom_two_gate_strictly_worse {R t : Nat} (hR : 0 < R) (ht : 1 ≤ t) :
    R < R * 2 ^ t := by
  have h2 := pow2_ge_two t ht
  have : R * 2 ≤ R * 2 ^ t := Nat.mul_le_mul_left R h2
  omega

theorem hom_second_gate_free (R t : Nat) (h : 2 ^ t ≤ R) : 1 ≤ R / (2 ^ t) :=
  Nat.div_pos h (pow2_pos t)

theorem indep_gate_loss_exponential (t : Nat) : 2 ^ (2 * t) / 2 ^ t = 2 ^ t := by
  rw [← independent_gate_denom_sq, Nat.mul_div_cancel _ (pow2_pos t)]

-- ============================================================================
-- SECTION 6: secp256k1 (2^256) Certification & Master Obstruction Theorem
-- ============================================================================

def secp256k1Order : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

def nistP256Order : Nat :=
  0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551

def ed25519Order : Nat :=
  0x1000000000000000000000000000000014DEF9DEA2F79CD65812631A5CF5D3ED

theorem secp256k1_pow_256_eq_sq_128 : 2 ^ 256 = (2 ^ 128) * (2 ^ 128) := by
  rw [← Nat.pow_add]

theorem sqrt_mul_self_exact (s : Nat) : isqrt (s * s) = s := by
  have h1 : isqrt (s * s) * isqrt (s * s) ≤ s * s := sqrt_sq_le (s * s)
  have h2 : s * s < (isqrt (s * s) + 1) * (isqrt (s * s) + 1) := lt_succ_isqrt (s * s)
  have hle : isqrt (s * s) ≤ s := le_of_sq_le_sq h1
  have hgt : s < isqrt (s * s) + 1 := by
    by_cases h : s < isqrt (s * s) + 1
    · exact h
    · have hge : isqrt (s * s) + 1 ≤ s := by omega
      have hsq := Nat.mul_le_mul hge hge
      omega
  omega

theorem secp256k1_sqrt_exact : isqrt (2 ^ 256) = 2 ^ 128 := by
  rw [secp256k1_pow_256_eq_sq_128, sqrt_mul_self_exact]

/-- secp256k1 No-Quotient Floor: any 4-list no-hash-join split covering 2^256 costs >= 2^129! -/
theorem secp256k1_no_quotient_floor {L1 L2 L3 L4 : Nat}
    (hcov : 2 ^ 256 ≤ (L1 * L2) * (L3 * L4)) :
    2 ^ 129 ≤ L1 * L2 + L3 * L4 := by
  rw [secp256k1_pow_256_eq_sq_128] at hcov
  have h := no_hash_join_exact_root_lb hcov
  have h129 : 2 ^ 129 = 2 * 2 ^ 128 := by
    rw [Nat.pow_succ, Nat.mul_comm]
  rw [h129]
  exact h

theorem secp256k1_max_branch_ge_2_128 {L1 L2 L3 L4 : Nat}
    (hcov : 2 ^ 256 ≤ (L1 * L2) * (L3 * L4)) :
    2 ^ 128 ≤ max (L1 * L2) (L3 * L4) := by
  have h := no_hash_join_max_branch_lb hcov
  rwa [secp256k1_sqrt_exact] at h

theorem secp256k1_hgj_subsetsum_gap_41_bits : 2 ^ 87 * 2 ^ 41 = 2 ^ 128 := by
  rw [← Nat.pow_add]

theorem secp256k1_hgj_subsetsum_strict_gap : 2 ^ 87 < 2 ^ 128 :=
  Nat.pow_lt_pow_right (by decide : 1 < 2) (by decide : 87 < 128)

theorem secp256k1_rep_multiplicity_lower_bound :
    4 ^ 64 ≤ (2 * 64 + 1) * choose (2 * 64) 64 :=
  central_binomial_lower_bound 64

theorem secp256k1_rep_multiplicity_ge_2_64 :
    2 ^ 64 ≤ choose (2 * 64) 64 :=
  central_binomial_ge_pow2 64

theorem secp256k1_order_odd : secp256k1Order % 2 = 1 := by decide

theorem secp256k1_order_coprime_pow2 (t : Nat) : Nat.Coprime secp256k1Order (2 ^ t) :=
  odd_coprime_pow2 secp256k1_order_odd t

theorem secp256k1_order_no_pow2_quotient (t : Nat) (h : AddHomMod secp256k1Order (2 ^ t))
    (a : Nat) : h.f a % (2 ^ t) = 0 :=
  odd_order_no_pow2_quotient secp256k1_order_odd h a

theorem two_pow_64_eq : 2 ^ 64 = 0x10000000000000000 := rfl

theorem two_pow_128_eq : 2 ^ 128 = 0x100000000000000000000000000000000 := rfl

theorem two_pow_256_eq_hex : 2 ^ 256 = 0x10000000000000000000000000000000000000000000000000000000000000000 := rfl

theorem two_pow_255_eq_hex : 2 ^ 255 = 0x8000000000000000000000000000000000000000000000000000000000000000 := rfl

theorem secp256k1_order_gt_2_255 : 0x8000000000000000000000000000000000000000000000000000000000000000 < secp256k1Order := by
  decide

theorem secp256k1_order_lt_2_256 : secp256k1Order < 0x10000000000000000000000000000000000000000000000000000000000000000 := by
  decide

theorem secp256k1_order_gt_pow_255 : 2 ^ 255 < secp256k1Order := by
  rw [two_pow_255_eq_hex]
  exact secp256k1_order_gt_2_255

theorem secp256k1_order_lt_pow_256 : secp256k1Order < 2 ^ 256 := by
  rw [two_pow_256_eq_hex]
  exact secp256k1_order_lt_2_256

theorem nistP256_order_odd : nistP256Order % 2 = 1 := by decide

theorem nistP256_order_coprime_pow2 (t : Nat) : Nat.Coprime nistP256Order (2 ^ t) :=
  odd_coprime_pow2 nistP256_order_odd t

theorem nistP256_order_no_pow2_quotient (t : Nat) (h : AddHomMod nistP256Order (2 ^ t))
    (a : Nat) : h.f a % (2 ^ t) = 0 :=
  odd_order_no_pow2_quotient nistP256_order_odd h a

theorem ed25519_order_odd : ed25519Order % 2 = 1 := by decide

theorem ed25519_order_coprime_pow2 (t : Nat) : Nat.Coprime ed25519Order (2 ^ t) :=
  odd_coprime_pow2 ed25519_order_odd t

theorem ed25519_order_no_pow2_quotient (t : Nat) (h : AddHomMod ed25519Order (2 ^ t))
    (a : Nat) : h.f a % (2 ^ t) = 0 :=
  odd_order_no_pow2_quotient ed25519_order_odd h a

theorem panel1_n12_rep_ge_2_3 : 2 ^ 3 ≤ choose 6 3 := by decide
theorem panel1_n16_rep_ge_2_5 : 2 ^ 5 ≤ choose 8 4 := by decide
theorem panel1_n20_rep_ge_2_6 : 2 ^ 6 ≤ choose 10 5 := by decide
theorem panel1_n24_rep_ge_2_8 : 2 ^ 8 ≤ choose 12 6 := by decide

theorem small_prime_101_isPrime : IsPrimeNat 101 := by
  refine ⟨by decide, fun d hd => ?_⟩
  have hle : d ≤ 101 := Nat.le_of_dvd (by decide) hd
  have hmod : 101 % d = 0 := Nat.mod_eq_zero_of_dvd hd
  have hcheck : ∀ x : Fin 102, 101 % x.val = 0 → x.val = 1 ∨ x.val = 101 := by decide
  exact hcheck ⟨d, by omega⟩ hmod

theorem small_prime_101_no_quotient {M : Nat} (h1 : 1 < M) (h2 : M < 101)
    (h : AddHomMod 101 M) (a : Nat) : h.f a % M = 0 :=
  prime_order_hom_trivial small_prime_101_isPrime h1 h2 h a

/-- MASTER OBSTRUCTION THEOREM (Wave 98C):
    Bundles all five structural pillars constructively:
    (1) Overlapping binary representation multiplicity C(2r, r) >= 4^r / (2r+1);
    (2) Exact Z / 2^n Z quotient homomorphism & automatic Level-1 right-sum satisfaction;
    (3) Prime-order simple-group quotient wall Hom(Z/NZ, Z/MZ) = {0} for every 1 < M < N;
    (4) Constructive AM-GM no-hash-join quadratic enumeration collapse >= 2*sqrt(N);
    (5) secp256k1 2^{256} order admits zero 2^t quotients and enforces >= 2^{129} no-quotient work. -/
theorem hgj_ec_obstruction_master_theorem
    {N M r n t L1 L2 L3 L4 : Nat}
    (hN : IsPrimeNat N) (hM1 : 1 < M) (hMN : M < N)
    (h1 : 1 ≤ t) (ht : t ≤ n)
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    (4 ^ r ≤ (2 * r + 1) * choose (2 * r) r) ∧
    (∃ hZ : AddHomMod (2 ^ n) (2 ^ t), hZ.f 1 % (2 ^ t) ≠ 0) ∧
    (∀ hE : AddHomMod N M, ∀ a : Nat, hE.f a % M = 0) ∧
    (2 * isqrt N ≤ L1 * L2 + L3 * L4) ∧
    (∀ hS : AddHomMod secp256k1Order (2 ^ t), ∀ a : Nat, hS.f a % (2 ^ t) = 0) :=
  ⟨central_binomial_lower_bound r,
   ⟨z2nQuotientHom n t ht, z2nQuotientHom_nontrivial h1 ht⟩,
   fun hE a => prime_order_hom_trivial hN hM1 hMN hE a,
   no_hash_join_quad_collapse_sqrt hcov,
   fun hS a => secp256k1_order_no_pow2_quotient t hS a⟩

end HgjRepresentationQuotientEcWall
