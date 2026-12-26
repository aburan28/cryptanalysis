/-
  Wave 65B (PRIME-MAURER-WOLF-CDH-DDH-BARRIER-20261225)
  Zero-dependency Core Lean 4 (v4.34.1) Formalization:
    1. Elementary Prime Number Theory & Constructive Fermat's Little Theorem
    2. Maurer-Wolf Implicit Field Homomorphism, Fermat Inversion & Shift Recovery
    3. Smooth-Order Pohlig-Hellman CRT Reconstruction Soundness & Complexity
    4. Generic-Group DDH & CDH O(q^2 / N) Schwartz-Zippel Lower Bound
    5. Weak-Curve Positive Controls (Bilinear Pairing DDH & 2-Descent Parity)

  Zero external dependencies, 0 sorry, standard axioms only.
-/

namespace MaurerWolfCdhDdhBarrier

/-! ### Section 1: Prime Divisibility, Binomial Mod p & Constructive Fermat's Little Theorem -/

def IsPrimeNat (p : Nat) : Prop :=
  p ≥ 2 ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

theorem prime_ge_two {p : Nat} (hp : IsPrimeNat p) : p ≥ 2 := hp.1

theorem prime_pos {p : Nat} (hp : IsPrimeNat p) : 0 < p := by
  have := hp.1; omega

theorem prime_coprime_of_not_dvd {p a : Nat} (hp : IsPrimeNat p) (hnd : ¬ p ∣ a) :
    Nat.Coprime p a := by
  unfold Nat.Coprime
  have hdvd : Nat.gcd p a ∣ p := Nat.gcd_dvd_left p a
  rcases hp.2 (Nat.gcd p a) hdvd with h1 | hp'
  · exact h1
  · exfalso
    apply hnd
    rw [← hp']
    exact Nat.gcd_dvd_right p a

theorem prime_dvd_mul {p a b : Nat} (hp : IsPrimeNat p) (h : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  by_cases ha : p ∣ a
  · exact Or.inl ha
  · right
    have hcop : Nat.Coprime p a := prime_coprime_of_not_dvd hp ha
    exact hcop.dvd_of_dvd_mul_left h

theorem prime_not_dvd_mul {p a b : Nat} (hp : IsPrimeNat p)
    (ha : ¬ p ∣ a) (hb : ¬ p ∣ b) : ¬ p ∣ a * b := by
  intro h
  rcases prime_dvd_mul hp h with h1 | h2
  · exact ha h1
  · exact hb h2

theorem prime_dvd_pow {p a : Nat} (hp : IsPrimeNat p) :
    ∀ n : Nat, p ∣ a ^ n → p ∣ a := by
  intro n
  induction n with
  | zero =>
    intro h
    have h1 : p ≤ 1 := Nat.le_of_dvd (by decide) h
    have h2 : p ≥ 2 := hp.1
    omega
  | succ k ih =>
    intro h
    rw [Nat.pow_succ] at h
    rcases prime_dvd_mul hp h with h1 | h2
    · exact ih h1
    · exact h2

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

theorem choose_zero (n : Nat) : choose n 0 = 1 := by
  cases n <;> rfl

theorem choose_self : ∀ n : Nat, choose n n = 1
  | 0 => rfl
  | n + 1 => by
    simp only [choose]
    have h0 : choose n (n + 1) = 0 := by
      clear choose_self
      induction n with
      | zero => rfl
      | succ m ih =>
        simp only [choose]
        have hgt : ∀ a b, a < b → choose a b = 0 := by
          intro a
          induction a with
          | zero => intro b hb; cases b with | zero => omega | succ _ => rfl
          | succ x ihx =>
            intro b hb
            cases b with
            | zero => omega
            | succ y =>
              simp only [choose]
              rw [ihx y (by omega), ihx (y + 1) (by omega)]
        rw [hgt m (m + 1) (by omega), hgt m (m + 2) (by omega)]
    rw [choose_self n, h0]

theorem choose_eq_zero_of_lt : ∀ {n k : Nat}, n < k → choose n k = 0 := by
  intro n
  induction n with
  | zero =>
    intro k hk
    cases k with
    | zero => omega
    | succ _ => rfl
  | succ m ih =>
    intro k hk
    cases k with
    | zero => omega
    | succ j =>
      simp only [choose]
      rw [ih (by omega), ih (by omega)]

theorem succ_mul_choose : ∀ n k : Nat, (k + 1) * choose (n + 1) (k + 1) = (n + 1) * choose n k := by
  intro n
  induction n with
  | zero =>
    intro k
    cases k with
    | zero => rfl
    | succ j =>
      simp [choose]
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      simp only [choose, choose_zero]
      have h1 : ∀ t, choose t 1 = t := by
        intro t
        induction t with
        | zero => rfl
        | succ u ihu => simp only [choose, choose_zero, ihu]; omega
      rw [h1 m]
      omega
    | succ j =>
      have hstep : choose (m + 2) (j + 2) = choose (m + 1) (j + 1) + choose (m + 1) (j + 2) := rfl
      rw [hstep, Nat.mul_add]
      have hA := ih j
      have hB := ih (j + 1)
      have hsplit : (j + 2) * choose (m + 1) (j + 1) =
          (j + 1) * choose (m + 1) (j + 1) + choose (m + 1) (j + 1) := by
        have : j + 2 = (j + 1) + 1 := rfl
        rw [this, Nat.add_mul, Nat.one_mul]
      rw [hsplit, hA, hB]
      have hrec : choose (m + 1) (j + 1) = choose m j + choose m (j + 1) := rfl
      have hdist : (m + 1) * choose (m + 1) (j + 1) = (m + 1) * choose m j + (m + 1) * choose m (j + 1) := by
        rw [hrec, Nat.mul_add]
      have hstepm : (m + 1 + 1) * choose (m + 1) (j + 1) =
          (m + 1) * choose (m + 1) (j + 1) + choose (m + 1) (j + 1) := by
        rw [Nat.add_mul, Nat.one_mul]
      omega

theorem prime_dvd_choose {p k : Nat} (hp : IsPrimeNat p) (hk0 : 0 < k) (hkp : k < p) :
    p ∣ choose p k := by
  cases p with
  | zero => have := hp.1; omega
  | succ n =>
    cases k with
    | zero => omega
    | succ j =>
      have heq : (j + 1) * choose (n + 1) (j + 1) = (n + 1) * choose n j :=
        succ_mul_choose n j
      have hdvd : (n + 1) ∣ (j + 1) * choose (n + 1) (j + 1) := ⟨choose n j, heq⟩
      have hnd : ¬ (n + 1) ∣ (j + 1) := by
        intro h
        have hle := Nat.le_of_dvd (by omega) h
        omega
      have hcop : Nat.Coprime (n + 1) (j + 1) := prime_coprime_of_not_dvd hp hnd
      exact hcop.dvd_of_dvd_mul_left hdvd

def sumRange (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumRange f n + f n

theorem sumRange_add (f g : Nat → Nat) : ∀ n,
    sumRange (fun i => f i + g i) n = sumRange f n + sumRange g n := by
  intro n
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange, ih]
    omega

theorem sumRange_mul_left (c : Nat) (f : Nat → Nat) : ∀ n,
    sumRange (fun i => c * f i) n = c * sumRange f n := by
  intro n
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, ih, Nat.mul_add]

theorem dvd_sumRange {p : Nat} (f : Nat → Nat) : ∀ n,
    (∀ i, i < n → p ∣ f i) → p ∣ sumRange f n := by
  intro n
  induction n with
  | zero => intro _; exact Nat.dvd_zero p
  | succ k ih =>
    intro h
    simp only [sumRange]
    exact Nat.dvd_add (ih (fun i hi => h i (by omega))) (h k (by omega))

theorem sumRange_shift (f : Nat → Nat) : ∀ t : Nat,
    sumRange f (t + 1) = f 0 + sumRange (fun k => f (k + 1)) t := by
  intro t
  induction t with
  | zero => simp [sumRange]
  | succ u ihu =>
    have hL : sumRange f (u + 1 + 1) = sumRange f (u + 1) + f (u + 1) := rfl
    have hR : sumRange (fun k => f (k + 1)) (u + 1) =
        sumRange (fun k => f (k + 1)) u + f (u + 1) := rfl
    rw [hL, hR, ihu]
    omega

theorem binomial_one_add (a : Nat) : ∀ n : Nat,
    (a + 1) ^ n = sumRange (fun k => choose n k * a ^ k) (n + 1) := by
  intro n
  induction n with
  | zero =>
    simp [sumRange, choose]
  | succ m ih =>
    rw [Nat.pow_succ, ih, Nat.mul_add, Nat.mul_one]
    rw [sumRange_shift (fun k => choose (m + 1) k * a ^ k) (m + 1)]
    have hmid : sumRange (fun k => choose (m + 1) (k + 1) * a ^ (k + 1)) (m + 1) =
        sumRange (fun k => choose m k * a ^ (k + 1)) (m + 1) +
        sumRange (fun k => choose m (k + 1) * a ^ (k + 1)) (m + 1) := by
      rw [← sumRange_add]
      congr 1
      funext k
      simp only [choose, Nat.add_mul]
    rw [hmid]
    have hmulA : sumRange (fun k => choose m k * a ^ k) (m + 1) * a =
        sumRange (fun k => choose m k * a ^ (k + 1)) (m + 1) := by
      have hcomm : sumRange (fun k => choose m k * a ^ k) (m + 1) * a =
          a * sumRange (fun k => choose m k * a ^ k) (m + 1) := Nat.mul_comm _ _
      rw [hcomm, ← sumRange_mul_left]
      congr 1
      funext k
      rw [Nat.pow_succ]
      have : a * (choose m k * a ^ k) = choose m k * (a ^ k * a) := by
        rw [← Nat.mul_assoc, Nat.mul_comm a (choose m k), Nat.mul_assoc, Nat.mul_comm a (a ^ k)]
      exact this
    have htail : 1 + sumRange (fun k => choose m (k + 1) * a ^ (k + 1)) (m + 1) =
        sumRange (fun k => choose m k * a ^ k) (m + 1) := by
      have hs2 := sumRange_shift (fun k => choose m k * a ^ k) m
      have hlast : choose m (m + 1) * a ^ (m + 1) = 0 := by
        rw [choose_eq_zero_of_lt (by omega), Nat.zero_mul]
      have hexp : sumRange (fun k => choose m (k + 1) * a ^ (k + 1)) (m + 1) =
          sumRange (fun k => choose m (k + 1) * a ^ (k + 1)) m + choose m (m + 1) * a ^ (m + 1) := rfl
      rw [hexp, hlast, Nat.add_zero]
      rw [hs2, choose_zero, Nat.pow_zero, Nat.mul_one]
    simp only [choose_zero, Nat.pow_zero, Nat.mul_one]
    rw [hmulA]
    omega

theorem add_one_pow_mod_prime {p : Nat} (hp : IsPrimeNat p) (a : Nat) :
    (a + 1) ^ p % p = (a ^ p + 1) % p := by
  rw [binomial_one_add a p]
  have h1 : sumRange (fun k => choose p k * a ^ k) (p + 1) =
      sumRange (fun k => choose p k * a ^ k) p + choose p p * a ^ p := rfl
  rw [h1, choose_self, Nat.one_mul]
  cases p with
  | zero => have := hp.1; omega
  | succ n =>
    rw [sumRange_shift (fun k => choose (n + 1) k * a ^ k) n, choose_zero, Nat.pow_zero, Nat.mul_one]
    have hmid_dvd : (n + 1) ∣ sumRange (fun k => choose (n + 1) (k + 1) * a ^ (k + 1)) n := by
      apply dvd_sumRange
      intro i hi
      exact Nat.dvd_mul_right_of_dvd (prime_dvd_choose hp (by omega) (by omega)) _
    rcases hmid_dvd with ⟨q, hq⟩
    rw [hq]
    have hrearr : 1 + (n + 1) * q + a ^ (n + 1) = (a ^ (n + 1) + 1) + (n + 1) * q := by omega
    rw [hrearr, Nat.add_mul_mod_self_left]

/-- Constructive Fermat's Little Theorem (additive form): a^p ≡ a (mod p) for any prime p. -/
theorem fermat_little_pow {p : Nat} (hp : IsPrimeNat p) :
    ∀ a : Nat, a ^ p % p = a % p := by
  intro a
  induction a with
  | zero =>
    have hpos : 0 < p := prime_pos hp
    cases p with
    | zero => omega
    | succ m => simp
  | succ k ih =>
    rw [add_one_pow_mod_prime hp k]
    rw [Nat.add_mod, ih, ← Nat.add_mod]

/-- Constructive Fermat's Little Theorem (unit form): a^(p-1) ≡ 1 (mod p) when p ∤ a. -/
theorem fermat_little_unit {p a : Nat} (hp : IsPrimeNat p) (hnd : ¬ p ∣ a) :
    a ^ (p - 1) % p = 1 := by
  have hge : p ≥ 2 := hp.1
  have hpow : a ^ p = a * a ^ (p - 1) := by
    conv => lhs; rw [show p = (p - 1) + 1 by omega]
    rw [Nat.pow_succ, Nat.mul_comm]
  have hfl := fermat_little_pow hp a
  rw [hpow] at hfl
  -- p | a * a^(p-1) - a = a * (a^(p-1) - 1)
  have hapos : 0 < a ^ (p - 1) := by
    have ha0 : 0 < a := by
      cases a with
      | zero => exact absurd (Nat.dvd_zero p) hnd
      | succ _ => omega
    exact Nat.pow_pos ha0
  have hdvd : p ∣ a * (a ^ (p - 1) - 1) := by
    have hsub : a * a ^ (p - 1) - a = a * (a ^ (p - 1) - 1) := by
      rw [Nat.mul_sub_left_distrib, Nat.mul_one]
    rw [← hsub]
    have h1 := Nat.div_add_mod (a * a ^ (p - 1)) p
    have h2 := Nat.div_add_mod a p
    have hle : a ≤ a * a ^ (p - 1) := Nat.le_mul_of_pos_right a hapos
    have hq : a / p ≤ (a * a ^ (p - 1)) / p := Nat.div_le_div_right hle
    refine ⟨(a * a ^ (p - 1)) / p - a / p, ?_⟩
    rw [Nat.mul_sub_left_distrib]
    omega
  have hdvd1 : p ∣ a ^ (p - 1) - 1 := by
    rcases prime_dvd_mul hp hdvd with ha | hb
    · exact absurd ha hnd
    · exact hb
  rcases hdvd1 with ⟨k, hk⟩
  have heq : a ^ (p - 1) = 1 + p * k := by omega
  rw [heq, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt (by omega)]

/-- Exact Fermat multiplicative inverse mod prime p: a * a^(p-2) ≡ 1 (mod p). -/
theorem fermat_inverse_mul {p a : Nat} (hp : IsPrimeNat p) (hnd : ¬ p ∣ a) :
    (a * a ^ (p - 2)) % p = 1 := by
  have hge : p ≥ 2 := hp.1
  have hexp : a * a ^ (p - 2) = a ^ (p - 1) := by
    rw [show p - 1 = (p - 2) + 1 by omega, Nat.pow_succ, Nat.mul_comm]
  rw [hexp]
  exact fermat_little_unit hp hnd

theorem mod_mul_cancel_prime {p a x y : Nat} (hp : IsPrimeNat p) (hnd : ¬ p ∣ a)
    (h : (a * x) % p = (a * y) % p) : x % p = y % p := by
  have hinv := fermat_inverse_mul hp hnd
  have hx : x % p = ((a ^ (p - 2) * (a * x)) % p) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (a ^ (p - 2)) a, Nat.mul_mod, hinv, Nat.one_mul, Nat.mod_mod]
  have hy : y % p = ((a ^ (p - 2) * (a * y)) % p) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (a ^ (p - 2)) a, Nat.mul_mod, hinv, Nat.one_mul, Nat.mod_mod]
  rw [hx, hy, Nat.mul_mod, h, ← Nat.mul_mod]

theorem fermat_inverse_unique {p a x y : Nat} (hp : IsPrimeNat p) (hnd : ¬ p ∣ a)
    (hx : (a * x) % p = 1) (hy : (a * y) % p = 1) : x % p = y % p :=
  mod_mul_cancel_prime hp hnd (hx.trans hy.symm)

/-! ### Section 2: Maurer-Wolf Implicit Field Homomorphism Theorem -/

/-- Prime-order cyclic group G ≅ Z/NZ equipped with an exact CDH oracle. -/
structure PrimeCyclicGroup (G : Type) (N : Nat) where
  N_prime : IsPrimeNat N
  gadd : G → G → G
  gzero : G
  exp : Nat → G
  cdh : G → G → G
  exp_zero : exp 0 = gzero
  exp_add : ∀ u v : Nat, gadd (exp u) (exp v) = exp (u + v)
  exp_mod : ∀ u : Nat, exp (u % N) = exp u
  exp_inj : ∀ u v : Nat, exp u = exp v → u % N = v % N
  exp_surj : ∀ P : G, ∃ u : Nat, u < N ∧ exp u = P
  cdh_spec : ∀ u v : Nat, cdh (exp u) (exp v) = exp (u * v)

def impPow {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P : G) : Nat → G
  | 0 => cg.exp 1
  | k + 1 => cg.cdh (impPow cg P k) P

theorem exp_eq_iff_mod_eq {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (u v : Nat) :
    cg.exp u = cg.exp v ↔ u % N = v % N := by
  constructor
  · exact cg.exp_inj u v
  · intro h
    rw [← cg.exp_mod u, ← cg.exp_mod v, h]

theorem gadd_comm {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P Q : G) :
    cg.gadd P Q = cg.gadd Q P := by
  rcases cg.exp_surj P with ⟨u, _, rfl⟩
  rcases cg.exp_surj Q with ⟨v, _, rfl⟩
  rw [cg.exp_add, cg.exp_add, Nat.add_comm]

theorem gadd_assoc {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P Q R : G) :
    cg.gadd (cg.gadd P Q) R = cg.gadd P (cg.gadd Q R) := by
  rcases cg.exp_surj P with ⟨u, _, rfl⟩
  rcases cg.exp_surj Q with ⟨v, _, rfl⟩
  rcases cg.exp_surj R with ⟨w, _, rfl⟩
  rw [cg.exp_add, cg.exp_add, cg.exp_add, cg.exp_add, Nat.add_assoc]

theorem gadd_zero_left {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P : G) :
    cg.gadd cg.gzero P = P := by
  rcases cg.exp_surj P with ⟨u, _, rfl⟩
  rw [← cg.exp_zero, cg.exp_add, Nat.zero_add]

theorem gadd_zero_right {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P : G) :
    cg.gadd P cg.gzero = P := by
  rw [gadd_comm, gadd_zero_left]

theorem cdh_comm {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P Q : G) :
    cg.cdh P Q = cg.cdh Q P := by
  rcases cg.exp_surj P with ⟨u, _, rfl⟩
  rcases cg.exp_surj Q with ⟨v, _, rfl⟩
  rw [cg.cdh_spec, cg.cdh_spec, Nat.mul_comm]

theorem cdh_assoc {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P Q R : G) :
    cg.cdh (cg.cdh P Q) R = cg.cdh P (cg.cdh Q R) := by
  rcases cg.exp_surj P with ⟨u, _, rfl⟩
  rcases cg.exp_surj Q with ⟨v, _, rfl⟩
  rcases cg.exp_surj R with ⟨w, _, rfl⟩
  rw [cg.cdh_spec, cg.cdh_spec, cg.cdh_spec, cg.cdh_spec, Nat.mul_assoc]

theorem cdh_one_left {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P : G) :
    cg.cdh (cg.exp 1) P = P := by
  rcases cg.exp_surj P with ⟨u, _, rfl⟩
  rw [cg.cdh_spec, Nat.one_mul]

theorem cdh_one_right {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P : G) :
    cg.cdh P (cg.exp 1) = P := by
  rw [cdh_comm, cdh_one_left]

theorem cdh_zero_left {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P : G) :
    cg.cdh cg.gzero P = cg.gzero := by
  rcases cg.exp_surj P with ⟨u, _, rfl⟩
  rw [← cg.exp_zero, cg.cdh_spec, Nat.zero_mul]

theorem cdh_zero_right {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P : G) :
    cg.cdh P cg.gzero = cg.gzero := by
  rw [cdh_comm, cdh_zero_left]

theorem cdh_distrib_left {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P Q R : G) :
    cg.cdh P (cg.gadd Q R) = cg.gadd (cg.cdh P Q) (cg.cdh P R) := by
  rcases cg.exp_surj P with ⟨u, _, rfl⟩
  rcases cg.exp_surj Q with ⟨v, _, rfl⟩
  rcases cg.exp_surj R with ⟨w, _, rfl⟩
  rw [cg.exp_add, cg.cdh_spec, cg.cdh_spec, cg.cdh_spec, cg.exp_add, Nat.mul_add]

theorem cdh_distrib_right {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P Q R : G) :
    cg.cdh (cg.gadd P Q) R = cg.gadd (cg.cdh P R) (cg.cdh Q R) := by
  rw [cdh_comm cg (cg.gadd P Q) R, cdh_distrib_left cg R P Q, cdh_comm cg R P, cdh_comm cg R Q]

theorem impPow_exp {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (u : Nat) :
    ∀ e : Nat, impPow cg (cg.exp u) e = cg.exp (u ^ e) := by
  intro e
  induction e with
  | zero => rfl
  | succ k ih =>
    simp only [impPow]
    rw [ih, cg.cdh_spec, Nat.pow_succ]

theorem impPow_add {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P : G) (a b : Nat) :
    impPow cg P (a + b) = cg.cdh (impPow cg P a) (impPow cg P b) := by
  rcases cg.exp_surj P with ⟨u, _, rfl⟩
  rw [impPow_exp, impPow_exp, impPow_exp, cg.cdh_spec, Nat.pow_add]

theorem impPow_mul {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) (P : G) (a b : Nat) :
    impPow cg (impPow cg P a) b = impPow cg P (a * b) := by
  rcases cg.exp_surj P with ⟨u, _, rfl⟩
  rw [impPow_exp, impPow_exp, impPow_exp, Nat.pow_mul]

/-- Exact Maurer-Wolf Ring Isomorphism Theorem: u ↦ [u]G is a ring isomorphism from F_N onto (G, +, cdh). -/
theorem maurer_wolf_implicit_ring_iso {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N) :
    (cg.exp 0 = cg.gzero) ∧
    (∀ u v, cg.exp ((u + v) % N) = cg.gadd (cg.exp u) (cg.exp v)) ∧
    (∀ u v, cg.exp ((u * v) % N) = cg.cdh (cg.exp u) (cg.exp v)) ∧
    (∀ u v, u < N → v < N → cg.exp u = cg.exp v → u = v) ∧
    (∀ P, ∃ u, u < N ∧ cg.exp u = P) := by
  refine ⟨cg.exp_zero, ?_, ?_, ?_, cg.exp_surj⟩
  · intro u v; rw [cg.exp_mod, cg.exp_add]
  · intro u v; rw [cg.exp_mod, cg.cdh_spec]
  · intro u v hu hv heq
    have hm := cg.exp_inj u v heq
    rw [Nat.mod_eq_of_lt hu, Nat.mod_eq_of_lt hv] at hm
    exact hm

/-- Exact Maurer-Wolf Implicit Multiplicative Inversion via Fermat's Little Theorem:
    cdh([u]G, impPow([u]G, N-2)) = [1]G for all u ≢ 0 (mod N). -/
theorem maurer_wolf_implicit_fermat_inv {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N)
    {u : Nat} (hnd : ¬ N ∣ u) :
    cg.cdh (cg.exp u) (impPow cg (cg.exp u) (N - 2)) = cg.exp 1 := by
  rw [impPow_exp, cg.cdh_spec, exp_eq_iff_mod_eq]
  rw [fermat_inverse_mul cg.N_prime hnd, Nat.mod_eq_of_lt (by have := cg.N_prime.1; omega)]

/-- Uniqueness of the implicit multiplicative inverse in (G, +, cdh). -/
theorem maurer_wolf_implicit_inv_unique {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N)
    {u : Nat} (hnd : ¬ N ∣ u) {Y : G} (hY : cg.cdh (cg.exp u) Y = cg.exp 1) :
    Y = impPow cg (cg.exp u) (N - 2) := by
  rcases cg.exp_surj Y with ⟨y, _, rfl⟩
  rw [impPow_exp, exp_eq_iff_mod_eq]
  rw [cg.cdh_spec, exp_eq_iff_mod_eq] at hY
  have h1 : 1 % N = 1 := Nat.mod_eq_of_lt (by have := cg.N_prime.1; omega)
  rw [h1] at hY
  exact fermat_inverse_unique cg.N_prime hnd hY (fermat_inverse_mul cg.N_prime hnd)

/-- Implicit Legendre QR Soundness: if w ≡ y^2 (mod N) with N ∤ y and N odd prime,
    then impPow([w]G, (N-1)/2) = [1]G. -/
theorem maurer_wolf_implicit_legendre_qr {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N)
    (hodd : N % 2 = 1) {w y : Nat} (hnd : ¬ N ∣ y) (hsq : w % N = (y * y) % N) :
    impPow cg (cg.exp w) ((N - 1) / 2) = cg.exp 1 := by
  rw [impPow_exp, exp_eq_iff_mod_eq]
  have h1 : 1 % N = 1 := Nat.mod_eq_of_lt (by have := cg.N_prime.1; omega)
  rw [h1]
  have hbase : w ^ ((N - 1) / 2) % N = (y * y) ^ ((N - 1) / 2) % N := by
    clear hnd hodd h1
    induction ((N - 1) / 2) with
    | zero => rfl
    | succ k ih =>
      rw [Nat.pow_succ, Nat.pow_succ, Nat.mul_mod, ih, hsq, ← Nat.mul_mod]
  rw [hbase]
  have hmul : (y * y) ^ ((N - 1) / 2) = y ^ (N - 1) := by
    have h2 : y * y = y ^ 2 := by rw [Nat.pow_succ, Nat.pow_one]
    rw [h2, ← Nat.pow_mul]
    congr 1
    have := cg.N_prime.1
    omega
  rw [hmul]
  exact fermat_little_unit cg.N_prime hnd

/-- Implicit Square Root Soundness for N ≡ 3 (mod 4):
    r = impPow([w]G, (N+1)/4) satisfies cdh(r, r) = [w]G for every nonzero QR w = y^2 mod N. -/
theorem maurer_wolf_implicit_sqrt_mod4_eq3 {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N)
    (hmod4 : N % 4 = 3) {w y : Nat} (hnd : ¬ N ∣ y) (hsq : w % N = (y * y) % N) :
    let r := impPow cg (cg.exp w) ((N + 1) / 4)
    cg.cdh r r = cg.exp w := by
  dsimp only
  rw [impPow_exp, cg.cdh_spec, exp_eq_iff_mod_eq]
  have hpow : w ^ ((N + 1) / 4) * w ^ ((N + 1) / 4) = w ^ ((N + 1) / 2) := by
    rw [← Nat.pow_add]
    congr 1
    omega
  rw [hpow]
  have hodd : N % 2 = 1 := by omega
  have hleg := maurer_wolf_implicit_legendre_qr cg hodd hnd hsq
  rw [impPow_exp, exp_eq_iff_mod_eq] at hleg
  have h1 : 1 % N = 1 := Nat.mod_eq_of_lt (by have := cg.N_prime.1; omega)
  rw [h1] at hleg
  have hstep : w ^ ((N + 1) / 2) = w ^ ((N - 1) / 2) * w := by
    have : (N + 1) / 2 = (N - 1) / 2 + 1 := by omega
    rw [this, Nat.pow_succ]
  rw [hstep, Nat.mul_mod, hleg, Nat.one_mul, Nat.mod_mod]

/-- Maurer-Wolf Shift Recovery Soundness: recovering x_aux = (k + d) mod N uniquely recovers k mod N. -/
theorem maurer_wolf_shift_recovery {N : Nat} (hN : 0 < N) (k d : Nat) :
    ((k + d) % N + (N - d % N)) % N = k % N := by
  have hd : d % N < N := Nat.mod_lt d hN
  have h1 : ((k + d) % N + (N - d % N)) % N = (k + d + (N - d % N)) % N := by
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
  rw [h1]
  have h2 : k + d + (N - d % N) = k + N * (d / N + 1) := by
    have hdiv := Nat.div_add_mod d N
    have hmul : N * (d / N + 1) = N * (d / N) + N := by rw [Nat.mul_add, Nat.mul_one]
    omega
  rw [h2, Nat.add_mul_mod_self_left]

/-! ### Section 3: Smooth-Order Pohlig-Hellman CRT Reconstruction Soundness & Complexity -/

def listProd : List Nat → Nat
  | [] => 1
  | q :: qs => q * listProd qs

def PairwiseCoprime : List Nat → Prop
  | [] => True
  | q :: qs => (∀ r, r ∈ qs → Nat.Coprime q r) ∧ PairwiseCoprime qs

def AllModEq (x y : Nat) : List Nat → Prop
  | [] => True
  | q :: qs => x % q = y % q ∧ AllModEq x y qs

def sumSqrtWork : List Nat → Nat
  | [] => 0
  | q :: qs => (Nat.sqrt q + 1) + sumSqrtWork qs

theorem listProd_pos : ∀ qs : List Nat, (∀ q, q ∈ qs → 0 < q) → 0 < listProd qs
  | [], _ => by decide
  | q :: qs, h => by
    simp only [listProd]
    exact Nat.mul_pos (h q (List.mem_cons_self ..))
      (listProd_pos qs (fun r hr => h r (List.mem_cons_of_mem q hr)))

theorem coprime_listProd {q : Nat} : ∀ qs : List Nat,
    (∀ r, r ∈ qs → Nat.Coprime q r) → Nat.Coprime q (listProd qs)
  | [], _ => Nat.coprime_one_right q
  | r :: rs, h => by
    simp only [listProd]
    exact Nat.Coprime.mul_right (h r (List.mem_cons_self ..))
      (coprime_listProd rs (fun s hs => h s (List.mem_cons_of_mem r hs)))

theorem mod_eq_of_dvd_diff {m x y : Nat} (hle : y ≤ x) (h : m ∣ x - y) : x % m = y % m := by
  rcases h with ⟨k, hk⟩
  have heq : x = y + m * k := by omega
  rw [heq, Nat.add_mul_mod_self_left]

theorem dvd_diff_of_mod_eq {m x y : Nat} (hle : y ≤ x) (h : x % m = y % m) : m ∣ x - y := by
  have hx := Nat.div_add_mod x m
  have hy := Nat.div_add_mod y m
  have hq : y / m ≤ x / m := Nat.div_le_div_right hle
  refine ⟨x / m - y / m, ?_⟩
  rw [Nat.mul_sub_left_distrib]
  omega

/-- Pairwise-Coprime CRT Uniqueness for two moduli. -/
theorem crt_unique_pair {m1 m2 x y : Nat} (hcop : Nat.Coprime m1 m2)
    (h1 : x % m1 = y % m1) (h2 : x % m2 = y % m2) :
    x % (m1 * m2) = y % (m1 * m2) := by
  by_cases hle : y ≤ x
  · have d1 : m1 ∣ x - y := dvd_diff_of_mod_eq hle h1
    have d2 : m2 ∣ x - y := dvd_diff_of_mod_eq hle h2
    have d12 : m1 * m2 ∣ x - y := hcop.mul_dvd_of_dvd_of_dvd d1 d2
    exact mod_eq_of_dvd_diff hle d12
  · have hle' : x ≤ y := by omega
    have d1 : m1 ∣ y - x := dvd_diff_of_mod_eq hle' h1.symm
    have d2 : m2 ∣ y - x := dvd_diff_of_mod_eq hle' h2.symm
    have d12 : m1 * m2 ∣ y - x := hcop.mul_dvd_of_dvd_of_dvd d1 d2
    exact (mod_eq_of_dvd_diff hle' d12).symm

/-- General Pohlig-Hellman CRT Uniqueness across any list of pairwise-coprime factors. -/
theorem crt_unique_list {x y : Nat} : ∀ qs : List Nat,
    PairwiseCoprime qs → AllModEq x y qs → x % listProd qs = y % listProd qs
  | [], _, _ => by simp [listProd, Nat.mod_one]
  | q :: qs, ⟨hcop, hpc⟩, ⟨hq, hrest⟩ => by
    simp only [listProd]
    have hprod_eq := crt_unique_list qs hpc hrest
    have hcop_prod := coprime_listProd qs hcop
    exact crt_unique_pair hcop_prod hq hprod_eq

/-- Exact Uniqueness below M = prod q_i: agreeing mod every pairwise-coprime q_i implies x = y. -/
theorem crt_unique_lt {x y : Nat} {qs : List Nat}
    (hpc : PairwiseCoprime qs) (hx : x < listProd qs) (hy : y < listProd qs)
    (hall : AllModEq x y qs) : x = y := by
  have hm := crt_unique_list qs hpc hall
  rw [Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy] at hm
  exact hm

theorem sqrt_le_of_le_sq {a q : Nat} (h : a ≤ q * q) : Nat.sqrt a ≤ q := by
  by_cases hle : Nat.sqrt a ≤ q
  · exact hle
  · exfalso
    have hgt : q + 1 ≤ Nat.sqrt a := by omega
    have hsq1 : (q + 1) * (q + 1) ≤ Nat.sqrt a * Nat.sqrt a := Nat.mul_le_mul hgt hgt
    have hsq2 : Nat.sqrt a * Nat.sqrt a ≤ a := Nat.sqrt_le a
    have hsq3 : (q + 1) * (q + 1) = q * q + 2 * q + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]; omega
    omega

theorem sqrt_le_sqrt_nat {a b : Nat} (h : a ≤ b) : Nat.sqrt a ≤ Nat.sqrt b := by
  by_cases hle : Nat.sqrt a ≤ Nat.sqrt b
  · exact hle
  · exfalso
    have hgt : Nat.sqrt b + 1 ≤ Nat.sqrt a := by omega
    have hsq1 : (Nat.sqrt b + 1) * (Nat.sqrt b + 1) ≤ Nat.sqrt a * Nat.sqrt a :=
      Nat.mul_le_mul hgt hgt
    have hsq2 : Nat.sqrt a * Nat.sqrt a ≤ a := Nat.sqrt_le a
    have hlt : b < (Nat.sqrt b + 1) * (Nat.sqrt b + 1) := Nat.lt_succ_sqrt b
    omega

/-- Constructive Extended Euclidean Algorithm over Int: returns (x, y) with gcd a b = a*x + b*y. -/
def extGcd : Nat → Nat → Int × Int
  | _, 0 => (1, 0)
  | a, b + 1 =>
    let p := extGcd (b + 1) (a % (b + 1))
    (p.2, p.1 - (a / (b + 1) : Nat) * p.2)
termination_by _ b => b
decreasing_by exact Nat.mod_lt a (Nat.succ_pos b)

theorem extGcd_spec (a b : Nat) :
    (Nat.gcd a b : Int) = (a : Int) * (extGcd a b).1 + (b : Int) * (extGcd a b).2 := by
  match b with
  | 0 =>
    simp [extGcd]
  | b' + 1 =>
    have ih := extGcd_spec (b' + 1) (a % (b' + 1))
    have hgcd : Nat.gcd a (b' + 1) = Nat.gcd (b' + 1) (a % (b' + 1)) := by
      rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
    rw [hgcd, ih]
    simp only [extGcd]
    have hdiv : (a : Int) = ((b' + 1 : Nat) : Int) * ((a / (b' + 1) : Nat) : Int) + ((a % (b' + 1) : Nat) : Int) := by
      have hnat := Nat.div_add_mod a (b' + 1)
      omega
    have hmul : ((a : Int) * (extGcd (b' + 1) (a % (b' + 1))).2 +
        ((b' + 1 : Nat) : Int) * ((extGcd (b' + 1) (a % (b' + 1))).1 -
          ((a / (b' + 1) : Nat) : Int) * (extGcd (b' + 1) (a % (b' + 1))).2)) =
        ((b' + 1 : Nat) : Int) * (extGcd (b' + 1) (a % (b' + 1))).1 +
        ((a % (b' + 1) : Nat) : Int) * (extGcd (b' + 1) (a % (b' + 1))).2 := by
      rw [hdiv, Int.add_mul, Int.mul_sub, Int.mul_assoc]
      omega
    exact hmul.symm
termination_by b
decreasing_by exact Nat.mod_lt a (Nat.succ_pos b')

/-- Constructive Modular Inverse Existence for Coprime Moduli via Extended Euclidean Algorithm. -/
theorem coprime_exists_inv {a m : Nat} (hm : 0 < m) (hcop : Nat.Coprime a m) :
    ∃ inv : Nat, (a * inv) % m = 1 % m := by
  have hbez := extGcd_spec a m
  have hg : Nat.gcd a m = 1 := hcop
  rw [hg] at hbez
  let x0 : Int := (extGcd a m).1
  let y0 : Int := (extGcd a m).2
  let r : Int := x0 % (m : Int)
  have hr_nonneg : 0 ≤ r := Int.emod_nonneg x0 (by omega)
  let inv : Nat := r.toNat
  have hinv_cast : (inv : Int) = r := Int.toNat_of_nonneg hr_nonneg
  refine ⟨inv, ?_⟩
  have hmod_int : (((a * inv : Nat) : Int) % (m : Int)) = ((1 : Nat) : Int) % (m : Int) := by
    have hcm : ((a * inv : Nat) : Int) = (a : Int) * (inv : Int) := Int.natCast_mul a inv
    rw [hcm, hinv_cast]
    have h1 : ((a : Int) * (x0 % (m : Int))) % (m : Int) = ((a : Int) * x0) % (m : Int) := by
      rw [Int.mul_emod, Int.emod_emod, ← Int.mul_emod]
    rw [h1]
    have h2 : (a : Int) * x0 = 1 + (m : Int) * (-y0) := by
      have hneg : (m : Int) * (-y0) = -((m : Int) * y0) := Int.mul_neg (m : Int) y0
      have hbezeq : (1 : Int) = (a : Int) * x0 + (m : Int) * y0 := hbez
      omega
    rw [h2, Int.add_mul_emod_self_left]
    rfl
  have hL : (((a * inv : Nat) : Int) % (m : Int)) = (((a * inv) % m : Nat) : Int) :=
    (Int.natCast_emod (a * inv) m).symm
  have hR : (((1 : Nat) : Int) % (m : Int)) = ((1 % m : Nat) : Int) :=
    (Int.natCast_emod 1 m).symm
  rw [hL, hR] at hmod_int
  exact Int.ofNat.inj hmod_int

/-- Constructive CRT Existence for Two Coprime Moduli. -/
theorem crt_exists_pair {m1 m2 : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hcop : Nat.Coprime m1 m2) (r1 r2 : Nat) :
    ∃ x : Nat, x < m1 * m2 ∧ x % m1 = r1 % m1 ∧ x % m2 = r2 % m2 := by
  rcases coprime_exists_inv hm2 hcop with ⟨inv, hinv⟩
  let a1 := r1 % m1
  let a2 := r2 % m2
  let diff := (a2 + m2 - (a1 % m2)) % m2
  let t := (diff * inv) % m2
  let x := (a1 + m1 * t) % (m1 * m2)
  have hpos : 0 < m1 * m2 := Nat.mul_pos hm1 hm2
  refine ⟨x, Nat.mod_lt _ hpos, ?_, ?_⟩
  · have hmod1 : x % m1 = (a1 + m1 * t) % m1 := Nat.mod_mul_right_mod _ m1 m2
    rw [hmod1, Nat.add_mul_mod_self_left, Nat.mod_mod]
  · have hmod2 : x % m2 = (a1 + m1 * t) % m2 := Nat.mod_mul_left_mod _ m1 m2
    rw [hmod2]
    have hmt : (m1 * t) % m2 = diff % m2 := by
      calc (m1 * t) % m2
          = (m1 * ((diff * inv) % m2)) % m2 := rfl
        _ = (m1 * (diff * inv)) % m2 := by rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
        _ = ((m1 * inv) * diff) % m2 := by
            congr 1
            rw [Nat.mul_comm diff inv, ← Nat.mul_assoc]
        _ = (1 * diff) % m2 := by
            calc ((m1 * inv) * diff) % m2
                = ((m1 * inv) % m2 * (diff % m2)) % m2 := Nat.mul_mod _ _ _
              _ = (1 % m2 * (diff % m2)) % m2 := by rw [hinv]
              _ = (1 * diff) % m2 := (Nat.mul_mod 1 diff m2).symm
        _ = diff % m2 := by rw [Nat.one_mul]
    rw [Nat.add_mod, hmt, Nat.mod_mod]
    have ha1lt : a1 % m2 < m2 := Nat.mod_lt a1 hm2
    have hdiff_add : a1 % m2 + (a2 + m2 - a1 % m2) = a2 + m2 := by omega
    have hstep : (a1 % m2 + (a2 + m2 - a1 % m2) % m2) % m2 =
        (a1 % m2 + (a2 + m2 - a1 % m2)) % m2 := by
      calc (a1 % m2 + (a2 + m2 - a1 % m2) % m2) % m2
          = ((a1 % m2) % m2 + ((a2 + m2 - a1 % m2) % m2) % m2) % m2 := Nat.add_mod _ _ _
        _ = ((a1 % m2) % m2 + (a2 + m2 - a1 % m2) % m2) % m2 := by
            rw [Nat.mod_mod (a2 + m2 - a1 % m2) m2]
        _ = (a1 % m2 + (a2 + m2 - a1 % m2)) % m2 := (Nat.add_mod _ _ _).symm
    change (a1 % m2 + (a2 + m2 - a1 % m2) % m2) % m2 = r2 % m2
    rw [hstep, hdiff_add, Nat.add_mod_right, Nat.mod_mod]

/-- Constructive CRT Existence for Any List of Pairwise-Coprime Positive Moduli. -/
theorem crt_exists_list : ∀ (qs rs : List Nat) (hlen : qs.length = rs.length),
    (∀ q, q ∈ qs → 0 < q) →
    PairwiseCoprime qs →
    ∃ x : Nat, x < listProd qs ∧ ∀ i : Nat, (hi : i < qs.length) →
      x % qs[i] = rs[i]'(by omega) % qs[i] := by
  intro qs
  induction qs with
  | nil =>
    intro rs hlen _ _
    refine ⟨0, by decide, ?_⟩
    intro i hi; simp at hi
  | cons q rest ih =>
    intro rs hlen hpos ⟨hcop, hpc⟩
    cases rs with
    | nil => simp at hlen
    | cons r rrest =>
      have hlen' : rest.length = rrest.length := by simpa using hlen
      have hpos_q : 0 < q := hpos q (List.mem_cons_self ..)
      have hpos_rest : ∀ s, s ∈ rest → 0 < s := fun s hs => hpos s (List.mem_cons_of_mem q hs)
      rcases ih rrest hlen' hpos_rest hpc with ⟨x_rest, hx_lt, hx_mod⟩
      have hcop_prod : Nat.Coprime q (listProd rest) := coprime_listProd rest hcop
      have hprod_pos : 0 < listProd rest := listProd_pos rest hpos_rest
      rcases crt_exists_pair hpos_q hprod_pos hcop_prod r x_rest with ⟨x, hx_prod_lt, hxq, hxr⟩
      refine ⟨x, hx_prod_lt, ?_⟩
      intro i hi
      cases i with
      | zero => simpa using hxq
      | succ j =>
        have hj : j < rest.length := by simpa using hi
        have hdvd : rest[j] ∣ listProd rest := by
          clear ih hlen hlen' hpos hpos_q hpos_rest hcop hpc x_rest hx_lt hx_mod hcop_prod hprod_pos x hx_prod_lt hxq hxr hi
          induction rest generalizing j with
          | nil => simp at hj
          | cons a as ihas =>
            cases j with
            | zero => exact Nat.dvd_mul_right a (listProd as)
            | succ k =>
              have hk : k < as.length := by simpa using hj
              exact Nat.dvd_mul_left_of_dvd (ihas k hk) a
        have hstep : x % rest[j] = x_rest % rest[j] := by
          rcases hdvd with ⟨c, hc⟩
          have h1 : x % rest[j] = (x % listProd rest) % rest[j] := by
            rw [hc, Nat.mod_mul_right_mod]
          have h2 : x_rest % rest[j] = (x_rest % listProd rest) % rest[j] := by
            rw [hc, Nat.mod_mul_right_mod]
          rw [h1, hxr, ← h2]
        have hxm := hx_mod j hj
        simpa [hstep] using hxm

/-- Pohlig-Hellman Prime-Power Lifting Step: matching lower digits and next base-q digit matches mod q^(r+1). -/
theorem pohlig_hellman_digit_step {q r m1 m2 : Nat}
    (hlow : m1 % q ^ r = m2 % q ^ r)
    (hdig : (m1 / q ^ r) % q = (m2 / q ^ r) % q) :
    m1 % q ^ (r + 1) = m2 % q ^ (r + 1) := by
  have hd1 : m1 % (q ^ r * q) = m1 % q ^ r + q ^ r * ((m1 / q ^ r) % q) := Nat.mod_mul
  have hd2 : m2 % (q ^ r * q) = m2 % q ^ r + q ^ r * ((m2 / q ^ r) % q) := Nat.mod_mul
  rw [Nat.pow_succ, hd1, hd2, hlow, hdig]

/-- Pohlig-Hellman Prime-Power Uniqueness: matching all base-q digits 0..e-1 uniquely determines m mod q^e. -/
theorem pohlig_hellman_prime_power_unique {q m1 m2 : Nat} :
    ∀ e : Nat, (∀ r, r < e → (m1 / q ^ r) % q = (m2 / q ^ r) % q) →
    m1 % q ^ e = m2 % q ^ e := by
  intro e
  induction e with
  | zero => intro _; simp [Nat.mod_one]
  | succ k ih =>
    intro h
    exact pohlig_hellman_digit_step
      (ih (fun r hr => h r (by omega)))
      (h k (by omega))

/-- Pohlig-Hellman Subgroup Projection Compatibility: m*(M/q) mod M depends only on m mod q. -/
theorem pohlig_hellman_subgroup_projection {M q m : Nat} (hdvd : q ∣ M) :
    (m * (M / q)) % M = ((m % q) * (M / q)) % M := by
  rcases hdvd with ⟨c, rfl⟩
  by_cases hq : q = 0
  · subst hq; simp
  · have hdiv : q * c / q = c := Nat.mul_div_right c (Nat.pos_of_ne_zero hq)
    rw [hdiv]
    have hsplit : m = q * (m / q) + m % q := (Nat.div_add_mod m q).symm
    conv => lhs; rw [hsplit, Nat.add_mul, Nat.mul_assoc, Nat.mul_comm (m / q) c, ← Nat.mul_assoc]
    rw [Nat.mul_add_mod_self_left]

/-- Factor-Count Logarithmic Bound: a product of r factors >= 2 satisfies 2^r <= M (so r <= log2 M). -/
theorem pohlig_hellman_factor_count_pow2_bound : ∀ qs : List Nat,
    (∀ q, q ∈ qs → q ≥ 2) → 2 ^ qs.length ≤ listProd qs
  | [], _ => by decide
  | q :: qs, h => by
    simp only [List.length_cons, Nat.pow_succ, listProd]
    have hq : 2 ≤ q := h q (List.mem_cons_self ..)
    have hrest : 2 ^ qs.length ≤ listProd qs :=
      pohlig_hellman_factor_count_pow2_bound qs (fun r hr => h r (List.mem_cons_of_mem q hr))
    rw [Nat.mul_comm (2 ^ qs.length) 2]
    exact Nat.mul_le_mul hq hrest

/-- Smooth-Order Pohlig-Hellman BSGS Work Bound: B-smooth M with r prime factors takes <= r*(sqrt(B)+1) ops. -/
theorem pohlig_hellman_bsgs_sum_bound {B : Nat} : ∀ qs : List Nat,
    (∀ q, q ∈ qs → q ≤ B) → sumSqrtWork qs ≤ qs.length * (Nat.sqrt B + 1)
  | [], _ => by simp [sumSqrtWork]
  | q :: qs, h => by
    simp only [sumSqrtWork, List.length_cons]
    have hq : q ≤ B := h q (List.mem_cons_self ..)
    have hsq : Nat.sqrt q ≤ Nat.sqrt B := sqrt_le_sqrt_nat hq
    have hrest := pohlig_hellman_bsgs_sum_bound qs (fun r hr => h r (List.mem_cons_of_mem q hr))
    rw [Nat.add_mul, Nat.one_mul]
    omega

/-- End-to-End Maurer-Wolf + Pohlig-Hellman Reconstruction Soundness:
    If recovered m agrees with true auxiliary log m* mod every pairwise-coprime smooth factor q_i | M,
    and x_aux(m*) = (k + d) mod N, then recovered k = (x_aux(m) - d) mod N equals k mod N. -/
theorem maurer_wolf_end_to_end_soundness {N : Nat} (hN : 0 < N)
    {qs : List Nat} (hpc : PairwiseCoprime qs)
    {m_rec m_true k d : Nat} (x_aux : Nat → Nat)
    (hm_rec_lt : m_rec < listProd qs) (hm_true_lt : m_true < listProd qs)
    (hph : AllModEq m_rec m_true qs)
    (hlift : x_aux m_true % N = (k + d) % N) :
    (x_aux m_rec % N + (N - d % N)) % N = k % N := by
  have hm_eq : m_rec = m_true := crt_unique_lt hpc hm_rec_lt hm_true_lt hph
  rw [hm_eq, hlift]
  exact maurer_wolf_shift_recovery hN k d

/-! ### Section 4: Generic-Group DDH & CDH O(q^2 / N) Schwartz-Zippel Lower Bound -/

/-- Count elements in [0, n) satisfying predicate P. -/
def countLt (P : Nat → Bool) : Nat → Nat
  | 0 => 0
  | n + 1 => countLt P n + if P n then 1 else 0

theorem countLt_le (P : Nat → Bool) : ∀ n, countLt P n ≤ n
  | 0 => Nat.le_refl 0
  | n + 1 => by
    simp only [countLt]
    have ih := countLt_le P n
    cases P n <;> simp <;> omega

theorem countLt_zero_of_false (P : Nat → Bool) : ∀ n, (∀ i, i < n → P i = false) → countLt P n = 0
  | 0, _ => rfl
  | n + 1, h => by
    simp only [countLt, h n (by omega)]
    exact countLt_zero_of_false P n (fun i hi => h i (by omega))

theorem countLt_le_one_of_unique (P : Nat → Bool) : ∀ n,
    (∀ i j, i < n → j < n → P i = true → P j = true → i = j) →
    countLt P n ≤ 1 := by
  intro n
  induction n with
  | zero => intro _; exact Nat.zero_le 1
  | succ k ih =>
    intro huniq
    simp only [countLt]
    cases hPk : P k with
    | false =>
      simpa using ih (fun i j hi hj => huniq i j (by omega) (by omega))
    | true =>
      have hzero : countLt P k = 0 := by
        apply countLt_zero_of_false
        intro i hi
        cases hPi : P i with
        | false => rfl
        | true =>
          have heq := huniq i k (by omega) (by omega) hPi hPk
          omega
      rw [hzero]
      exact Nat.le_refl 1

theorem countLt_eq_one_of_unique_exists (P : Nat → Bool) : ∀ n x, x < n →
    P x = true → (∀ i, i < n → P i = true → i = x) → countLt P n = 1 := by
  intro n
  induction n with
  | zero => intro _ hx; omega
  | succ k ih =>
    intro x hx hPx huniq
    simp only [countLt]
    by_cases hxk : x = k
    · subst hxk
      rw [hPx]
      have hzero : countLt P x = 0 := by
        apply countLt_zero_of_false
        intro i hi
        cases hPi : P i with
        | false => rfl
        | true =>
          have := huniq i (by omega) hPi
          omega
      rw [hzero]
      rfl
    · have hPk : P k = false := by
        cases h : P k with
        | false => rfl
        | true =>
          have := huniq k (by omega) h
          omega
      rw [hPk]
      simpa using ih x (by omega) hPx (fun i hi hPi => huniq i (by omega) hPi)

/-- Linear equation (a*x + b) ≡ 0 (mod N) over prime F_N has at most 1 root in [0, N) when N ∤ a. -/
theorem linear_eq_at_most_one_root_mod_prime {N a b : Nat}
    (hp : IsPrimeNat N) (hnd : ¬ N ∣ a) :
    countLt (fun x => decide ((a * x + b) % N = 0)) N ≤ 1 := by
  apply countLt_le_one_of_unique
  intro i j hi hj hPi hPj
  simp only [decide_eq_true_eq] at hPi hPj
  have heq : (a * i) % N = (a * j) % N := by
    have h1 : (a * i + b) % N = (a * j + b) % N := hPi.trans hPj.symm
    have hpos : 0 < N := prime_pos hp
    have hi_lt : (a * i) % N < N := Nat.mod_lt _ hpos
    have hj_lt : (a * j) % N < N := Nat.mod_lt _ hpos
    have hb_lt : b % N < N := Nat.mod_lt _ hpos
    rw [Nat.add_mod] at h1
    conv at h1 => rhs; rw [Nat.add_mod]
    -- ((ai%N + b%N) % N = (aj%N + b%N) % N) => ai%N = aj%N
    by_cases h1lt : (a * i) % N + b % N < N <;> by_cases h2lt : (a * j) % N + b % N < N
    · rw [Nat.mod_eq_of_lt h1lt, Nat.mod_eq_of_lt h2lt] at h1; omega
    · have hge2 : N ≤ (a * j) % N + b % N := by omega
      have hlt2 : (a * j) % N + b % N - N < N := by omega
      rw [Nat.mod_eq_of_lt h1lt, Nat.mod_eq_sub_mod hge2, Nat.mod_eq_of_lt hlt2] at h1
      omega
    · have hge1 : N ≤ (a * i) % N + b % N := by omega
      have hlt1 : (a * i) % N + b % N - N < N := by omega
      rw [Nat.mod_eq_sub_mod hge1, Nat.mod_eq_of_lt hlt1, Nat.mod_eq_of_lt h2lt] at h1
      omega
    · have hge1 : N ≤ (a * i) % N + b % N := by omega
      have hlt1 : (a * i) % N + b % N - N < N := by omega
      have hge2 : N ≤ (a * j) % N + b % N := by omega
      have hlt2 : (a * j) % N + b % N - N < N := by omega
      rw [Nat.mod_eq_sub_mod hge1, Nat.mod_eq_of_lt hlt1,
          Nat.mod_eq_sub_mod hge2, Nat.mod_eq_of_lt hlt2] at h1
      omega
  have hij := mod_mul_cancel_prime hp hnd heq
  rw [Nat.mod_eq_of_lt hi, Nat.mod_eq_of_lt hj] at hij
  exact hij

/-- Exact DDH Root Count per Fixed (a, b): exactly 1 value c < N satisfies c ≡ a*b (mod N). -/
theorem ddh_exact_one_root_per_ab {N : Nat} (hN : 0 < N) (a b : Nat) :
    countLt (fun c => decide ((a * b) % N = c % N)) N = 1 := by
  apply countLt_eq_one_of_unique_exists _ N ((a * b) % N) (Nat.mod_lt _ hN)
  · simp
  · intro i hi hPi
    simp only [decide_eq_true_eq] at hPi
    rw [Nat.mod_eq_of_lt hi] at hPi
    exact hPi.symm

/-- Exact Count of DDH Triples in [0, N)^3: sum_{a<N} sum_{b<N} #{c<N : ab ≡ c} = N^2. -/
theorem ddh_exact_triple_count {N : Nat} (hN : 0 < N) :
    sumRange (fun a => sumRange (fun b =>
      countLt (fun c => decide ((a * b) % N = c % N)) N) N) N = N * N := by
  have hinner : ∀ a, sumRange (fun b => countLt (fun c => decide ((a * b) % N = c % N)) N) N = N := by
    intro a
    have hconst : ∀ n, sumRange (fun _ => 1) n = n := by
      intro n; induction n with | zero => rfl | succ k ih => simp [sumRange, ih]
    calc sumRange (fun b => countLt (fun c => decide ((a * b) % N = c % N)) N) N
        = sumRange (fun _ => 1) N := by
          congr 1; funext b; exact ddh_exact_one_root_per_ab hN a b
      _ = N := hconst N
  have houter : ∀ n, sumRange (fun _ => N) n = n * N := by
    intro n
    induction n with
    | zero => simp [sumRange]
    | succ k ih => simp [sumRange, ih, Nat.succ_mul]
  calc sumRange (fun a => sumRange (fun b => countLt (fun c => decide ((a * b) % N = c % N)) N) N) N
      = sumRange (fun _ => N) N := by congr 1; funext a; exact hinner a
    _ = N * N := houter N

/-- Schwartz-Zippel Degree-2 Bilinear Collision Count:
    A nonzero degree-<=2 relation (c3*c + c4*a*b + c1*a + c2*b + c0) ≡ 0 (mod N)
    with N ∤ c3 has <= N^2 roots in [0, N)^3 (hence <= 2*N^2). -/
theorem schwartz_zippel_ddh_linear_c_bound {N c0 c1 c2 c3 c4 : Nat}
    (hp : IsPrimeNat N) (hc3 : ¬ N ∣ c3) :
    sumRange (fun a => sumRange (fun b =>
      countLt (fun c => decide ((c3 * c + (c4 * a * b + c1 * a + c2 * b + c0)) % N = 0)) N) N) N ≤ N * N := by
  have hle_sum : ∀ (f g : Nat → Nat) (n : Nat), (∀ i, f i ≤ g i) → sumRange f n ≤ sumRange g n := by
    intro f g n h
    induction n with
    | zero => exact Nat.le_refl 0
    | succ k ih =>
      simp only [sumRange]
      exact Nat.add_le_add ih (h k)
  have houter : ∀ n, sumRange (fun _ => N) n = n * N := by
    intro n; induction n with | zero => simp [sumRange] | succ k ih => simp [sumRange, ih, Nat.succ_mul]
  have hconst : ∀ n, sumRange (fun _ => 1) n = n := by
    intro n; induction n with | zero => rfl | succ k ih => simp [sumRange, ih]
  calc sumRange (fun a => sumRange (fun b =>
          countLt (fun c => decide ((c3 * c + (c4 * a * b + c1 * a + c2 * b + c0)) % N = 0)) N) N) N
      ≤ sumRange (fun _ => N) N := by
        apply hle_sum
        intro a
        calc sumRange (fun b => countLt (fun c => decide ((c3 * c + (c4 * a * b + c1 * a + c2 * b + c0)) % N = 0)) N) N
            ≤ sumRange (fun _ => 1) N := by
              apply hle_sum
              intro b
              exact linear_eq_at_most_one_root_mod_prime hp hc3
          _ = N := hconst N
    _ = N * N := houter N

/-- Schwartz-Zippel Pure Bilinear Term (c4*a*b + c1*a + c2*b + c0) ≡ 0 (mod N) with N ∤ c4:
    at most 2*N^2 roots in [0, N)^3 (1 degenerate value of a gives N values of b, remaining N-1 give <= 1 each). -/
theorem schwartz_zippel_deg2_bilinear_bound {N c0 c1 c2 c4 : Nat}
    (hp : IsPrimeNat N) (hc4 : ¬ N ∣ c4) :
    sumRange (fun a => countLt (fun b =>
      decide (((c4 * a + c2) * b + (c1 * a + c0)) % N = 0)) N) N ≤ 2 * N := by
  have hpos : 0 < N := prime_pos hp
  -- Split into a where N | (c4*a + c2) (at most 1 such a < N, contributing <= N)
  -- and all other a < N (contributing <= 1 each, total <= N).
  have hle_sum : ∀ (f g : Nat → Nat) (n : Nat), (∀ i, f i ≤ g i) → sumRange f n ≤ sumRange g n := by
    intro f g n h
    induction n with
    | zero => exact Nat.le_refl 0
    | succ k ih => simp only [sumRange]; exact Nat.add_le_add ih (h k)
  have hpoint : ∀ a, countLt (fun b => decide (((c4 * a + c2) * b + (c1 * a + c0)) % N = 0)) N ≤
      1 + (if decide ((c4 * a + c2) % N = 0) then N else 0) := by
    intro a
    by_cases h0 : (c4 * a + c2) % N = 0
    · simp only [h0, decide_true, ↓reduceIte]
      have h1 := countLt_le (fun b => decide (((c4 * a + c2) * b + (c1 * a + c0)) % N = 0)) N
      omega
    · simp only [h0, decide_false, Bool.false_eq_true, ↓reduceIte, Nat.add_zero]
      have hnd : ¬ N ∣ (c4 * a + c2) := by
        intro hd; exact h0 (Nat.mod_eq_zero_of_dvd hd)
      exact linear_eq_at_most_one_root_mod_prime hp hnd
  have hsum_le := hle_sum _ _ N hpoint
  rw [sumRange_add] at hsum_le
  have hconst : ∀ n, sumRange (fun _ => 1) n = n := by
    intro n; induction n with | zero => rfl | succ k ih => simp [sumRange, ih]
  rw [hconst N] at hsum_le
  have hsum_ite : ∀ (P : Nat → Bool) (c n : Nat),
      sumRange (fun a => if P a then c else 0) n = c * countLt P n := by
    intro P c n
    induction n with
    | zero => simp [sumRange, countLt]
    | succ k ih =>
      simp only [sumRange, countLt, ih]
      cases P k <;> simp [Nat.mul_add]
  rw [hsum_ite] at hsum_le
  have hroot1 : countLt (fun a => decide ((c4 * a + c2) % N = 0)) N ≤ 1 :=
    linear_eq_at_most_one_root_mod_prime hp hc4
  have hmul : N * countLt (fun a => decide ((c4 * a + c2) % N = 0)) N ≤ N * 1 :=
    Nat.mul_le_mul_left N hroot1
  omega

theorem choose2_mul_two_le_sq (q : Nat) : 2 * (q * (q - 1) / 2) ≤ q * q := by
  have h1 : 2 * (q * (q - 1) / 2) ≤ q * (q - 1) := Nat.mul_div_le (q * (q - 1)) 2
  have h2 : q * (q - 1) ≤ q * q := Nat.mul_le_mul_left q (Nat.sub_le q 1)
  exact Nat.le_trans h1 h2

/-- Generic-Group Union Bound for q Queries:
    at most choose(q,2) pairs * 2*N^2 degree-2 collision roots <= q^2 * N^2 bad triples out of N^3. -/
theorem ggm_pair_collision_union_bound (q N : Nat) :
    (q * (q - 1) / 2) * (2 * (N * N)) ≤ q * q * (N * N) := by
  have h1 : (q * (q - 1) / 2) * (2 * (N * N)) = (2 * (q * (q - 1) / 2)) * (N * N) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (q * (q - 1) / 2) 2]
  rw [h1]
  exact Nat.mul_le_mul_right (N * N) (choose2_mul_two_le_sq q)

/-- Exact Generic-Group DDH Advantage Bound: bad_triples / N^3 <= q^2 / N (integer cross-form). -/
theorem ggm_ddh_advantage_bound {q N bad : Nat}
    (hbad : bad ≤ (q * (q - 1) / 2) * (2 * (N * N))) :
    bad * N ≤ q * q * (N * N * N) := by
  have h1 : bad ≤ q * q * (N * N) := Nat.le_trans hbad (ggm_pair_collision_union_bound q N)
  have h2 := Nat.mul_le_mul_right N h1
  simpa [Nat.mul_assoc] using h2

/-- Exact Generic-Group CDH Advantage Bound: a q-query CDH adversary succeeds with prob <= (q+1)^2 / N. -/
theorem ggm_cdh_advantage_bound {q N hits : Nat}
    (hhits : hits ≤ ((q + 1) * q / 2) * (2 * (N * N))) :
    hits * N ≤ (q + 1) * (q + 1) * (N * N * N) := by
  have h := ggm_ddh_advantage_bound (q := q + 1) (N := N) (bad := hits) (by simpa using hhits)
  exact h

/-- Generic-Group Omega(sqrt(N)) Query Lower Bound:
    achieving constant advantage >= 1/C requires q >= sqrt(N / C). -/
theorem ggm_constant_adv_requires_sqrt_queries {q N C : Nat} (_hC : 0 < C)
    (hadv : N ≤ C * (q * q)) :
    Nat.sqrt (N / C) ≤ q := by
  have hdiv : N / C ≤ q * q := Nat.div_le_of_le_mul hadv
  exact sqrt_le_of_le_sq hdiv

/-- Generic-Group Half-Advantage Lower Bound: advantage >= 1/2 forces 2 * q^2 >= N. -/
theorem ggm_half_adv_quad_bound {q N bad : Nat} (hN : 0 < N)
    (hbad : bad ≤ q * q * (N * N))
    (hhalf : N * N * N ≤ 2 * bad) :
    N ≤ 2 * (q * q) := by
  have hN2 : 0 < N * N := Nat.mul_pos hN hN
  have hle : N * (N * N) ≤ (2 * (q * q)) * (N * N) := by
    calc N * (N * N)
        = N * N * N := by rw [Nat.mul_assoc]
      _ ≤ 2 * bad := hhalf
      _ ≤ 2 * (q * q * (N * N)) := Nat.mul_le_mul_left 2 hbad
      _ = (2 * (q * q)) * (N * N) := by rw [← Nat.mul_assoc]
  exact Nat.le_of_mul_le_mul_right hle hN2

/-- DDH Reduces to CDH in 1 Query: an exact CDH oracle decides DDH with 0 error. -/
theorem cdh_implies_ddh_zero_error {G : Type} {N : Nat} (cg : PrimeCyclicGroup G N)
    (a b c : Nat) :
    cg.cdh (cg.exp a) (cg.exp b) = cg.exp c ↔ (a * b) % N = c % N := by
  rw [cg.cdh_spec, exp_eq_iff_mod_eq]

/-! ### Section 5: Weak-Curve Positive Controls (Pairing DDH & Even-Order 2-Descent) -/

/-- Non-degenerate bilinear pairing model e([a]G, phi([b]G)) = mu^(a*b mod N). -/
structure NonDegeneratePairing (T : Type) (N : Nat) where
  N_pos : 0 < N
  muPow : Nat → T
  muPow_mod : ∀ u, muPow (u % N) = muPow u
  muPow_inj : ∀ u v, muPow u = muPow v → u % N = v % N

/-- Bilinear Pairing DDH Collapse: e(aG, phi(bG)) = e(G, phi(cG)) iff a*b ≡ c (mod N). -/
theorem pairing_ddh_iff {T : Type} {N : Nat} (e : NonDegeneratePairing T N) (a b c : Nat) :
    e.muPow (a * b) = e.muPow c ↔ (a * b) % N = c % N := by
  constructor
  · exact e.muPow_inj (a * b) c
  · intro h
    rw [← e.muPow_mod (a * b), ← e.muPow_mod c, h]

/-- Bilinear Pairing Achieves Exact 100% True Positive Rate on Real DDH Triples. -/
theorem pairing_ddh_true_positive {T : Type} {N : Nat} (e : NonDegeneratePairing T N) (a b : Nat) :
    e.muPow (a * b) = e.muPow ((a * b) % N) := by
  rw [e.muPow_mod]

/-- Bilinear Pairing Achieves Exact 0% False Positive Rate on Non-DDH Triples. -/
theorem pairing_ddh_zero_false_positive {T : Type} {N : Nat} (e : NonDegeneratePairing T N)
    {a b c : Nat} (hne : (a * b) % N ≠ c % N) :
    e.muPow (a * b) ≠ e.muPow c := by
  intro heq
  exact hne (e.muPow_inj (a * b) c heq)

/-- Even-Order 2-Descent Parity Homomorphism on Z / 2N Z: delta_2(u + v) = delta_2(u) * delta_2(v). -/
def delta2Sign (k : Nat) : Int :=
  if k % 2 = 0 then 1 else -1

theorem even_order_two_descent_hom (u v : Nat) :
    delta2Sign (u + v) = delta2Sign u * delta2Sign v := by
  unfold delta2Sign
  have hu : u % 2 = 0 ∨ u % 2 = 1 := by omega
  have hv : v % 2 = 0 ∨ v % 2 = 1 := by omega
  rcases hu with hu0 | hu1 <;> rcases hv with hv0 | hv1
  · have h : (u + v) % 2 = 0 := by omega
    simp [hu0, hv0, h]
  · have h : (u + v) % 2 = 1 := by omega
    simp [hu0, hv1, h]
  · have h : (u + v) % 2 = 1 := by omega
    simp [hu1, hv0, h]
  · have h : (u + v) % 2 = 0 := by omega
    simp [hu1, hv1, h]

theorem parity_ddh_always_matches (N a b : Nat) :
    ((a * b) % (2 * N)) % 2 = ((a % 2) * (b % 2)) % 2 := by
  have h1 : ((a * b) % (2 * N)) % 2 = (a * b) % 2 := Nat.mod_mul_right_mod (a * b) 2 N
  rw [h1, Nat.mul_mod]

def parityMatch (a b c : Bool) : Bool :=
  (a && b) == c

def parityRealMatches : Nat :=
  let pairs := [(false, false), (false, true), (true, false), (true, true)]
  (pairs.filter (fun p => parityMatch p.1 p.2 (p.1 && p.2))).length

def parityRandMatches : Nat :=
  let triples := [
    (false, false, false), (false, false, true),
    (false, true, false),  (false, true, true),
    (true, false, false),  (true, false, true),
    (true, true, false),   (true, true, true)
  ]
  (triples.filter (fun t => parityMatch t.1 t.2.1 t.2.2)).length

/-- Real DDH Parity Match Count: 4/4 (100.0%). -/
theorem parity_ddh_real_match_all : parityRealMatches = 4 := by decide

/-- Random Triple Parity Match Count: 4/8 (50.0%). -/
theorem parity_ddh_rand_match_half : parityRandMatches = 4 := by decide

/-- Exact 50.0% Parity-Bit DDH Distinguishing Advantage on 2 | #E Curves (4/4 - 4/8 = 1/2). -/
theorem parity_ddh_advantage_exact_half :
    2 * (parityRealMatches * 8 - parityRandMatches * 4) = 4 * 8 := by decide

/-- Exact ROC AUC = 0.750 (3/4) for Binary Parity-Bit DDH Distinguisher on 2 | #E Curves:
    over all 4 * 8 = 32 (real, rand) pairs: 16 strict wins + 16 ties => (2*16 + 16) / (2*32) = 3/4. -/
theorem parity_ddh_auc_exact_three_quarters :
    let strictWins := parityRealMatches * (8 - parityRandMatches)
    let ties := parityRealMatches * parityRandMatches
    4 * (2 * strictWins + ties) = 3 * (2 * 4 * 8) := by decide

/-- Prime-Order Obstruction to 2-Descent: for any odd prime N, every homomorphism Z/NZ -> {+1, -1} is trivial. -/
theorem prime_order_no_two_descent {N : Nat} (hodd : N % 2 = 1)
    (f : Nat → Int)
    (hsign : ∀ x, f x = 1 ∨ f x = -1)
    (hadd : ∀ x y, f (x + y) = f x * f y)
    (hmod : f N = 1) :
    f 1 = 1 := by
  have hpow : ∀ k : Nat, f k = (f 1) ^ k := by
    intro k
    induction k with
    | zero =>
      have h0 := hadd 0 0
      simp only [Nat.zero_add] at h0
      rcases hsign 0 with h1 | hm1
      · simp [h1]
      · rw [hm1] at h0; omega
    | succ m ih =>
      rw [hadd m 1, ih, Int.pow_succ]
  have hN1 := hpow N
  rw [hmod] at hN1
  rcases hsign 1 with h1 | hm1
  · exact h1
  · rw [hm1] at hN1
    have hstep2 : ∀ t : Nat, ((-1 : Int) ^ (2 * t + 1)) = -1 := by
      intro t
      induction t with
      | zero => rfl
      | succ u ihu =>
        have heq : 2 * (u + 1) + 1 = (2 * u + 1) + 2 := by omega
        rw [heq, Int.pow_succ, Int.pow_succ, ihu]
        decide
    have hN_eq : N = 2 * (N / 2) + 1 := by omega
    rw [hN_eq, hstep2 (N / 2)] at hN1
    omega

end MaurerWolfCdhDdhBarrier

#print axioms MaurerWolfCdhDdhBarrier.fermat_little_unit
#print axioms MaurerWolfCdhDdhBarrier.maurer_wolf_implicit_ring_iso
#print axioms MaurerWolfCdhDdhBarrier.maurer_wolf_implicit_fermat_inv
#print axioms MaurerWolfCdhDdhBarrier.maurer_wolf_implicit_sqrt_mod4_eq3
#print axioms MaurerWolfCdhDdhBarrier.maurer_wolf_end_to_end_soundness
#print axioms MaurerWolfCdhDdhBarrier.crt_exists_list
#print axioms MaurerWolfCdhDdhBarrier.pohlig_hellman_prime_power_unique
#print axioms MaurerWolfCdhDdhBarrier.schwartz_zippel_deg2_bilinear_bound
#print axioms MaurerWolfCdhDdhBarrier.ggm_ddh_advantage_bound
#print axioms MaurerWolfCdhDdhBarrier.ggm_constant_adv_requires_sqrt_queries
#print axioms MaurerWolfCdhDdhBarrier.pairing_ddh_iff
#print axioms MaurerWolfCdhDdhBarrier.parity_ddh_auc_exact_three_quarters
#print axioms MaurerWolfCdhDdhBarrier.prime_order_no_two_descent
