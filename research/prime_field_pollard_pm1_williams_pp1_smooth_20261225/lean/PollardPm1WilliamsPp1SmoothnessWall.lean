/-
  PollardPm1WilliamsPp1SmoothnessWall.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  Wave 97C (PRIME-POLLARD-PM1-WILLIAMS-PP1-DUAL-SMOOTHNESS-EC-WALL-20261225).

  Certifies constructively with zero external dependencies, 0 sorry, and standard
  axioms [propext, Quot.sound] only:
    1. Pollard p - 1 divisibility, smoothness envelope, and exact RSA factor extraction.
    2. Williams p + 1 Lucas V_n sequence, quadratic norm-1 ring Z[sqrt(D)], Cayley
       norm-1 identity, exact Lucas composition V_m(V_n(P)) = V_{m*n}(P), and RSA extraction.
    3. Sharp unconditional Hasse dual-coprimality wall for EVERY prime p >= 17:
       2 * N > p + 1, Nat.Coprime N (p - 1), Nat.Coprime N (p + 1),
       Nat.Coprime N (p^2 - 1), non-19-smoothness of N for p >= 37, plus exact
       sharpness witness at p = 13, N = 7.
    4. Unconditional homomorphism vanishing Hom(E(F_p), F_p^*) = {1},
       Hom(E(F_p), T_2(F_p)) = {1}, and Hom(E(F_p), F_{p^2}^*) = {1} for every
       prime-order E(F_p) with p >= 17, plus zero-distinguishability and monoid order wall.
    5. Generic prime-order Omega(sqrt(N)) birthday/AM-GM wall vs B-smooth Pohlig-Hellman.
    6. Concrete certifications for secp256k1, BabyBear, Goldilocks, Mersenne-31,
       and Mersenne-127.
-/

namespace PollardPm1WilliamsPp1SmoothnessWall

-- ============================================================================
-- Section 1: Modular Arithmetic, B-Smoothness, & Pollard p - 1 Divisibility
-- ============================================================================

def IsPrimeNat (n : Nat) : Prop :=
  n ≥ 2 ∧ ∀ d : Nat, d ∣ n → d = 1 ∨ d = n

def IsSmooth (B n : Nat) : Prop :=
  n ≥ 1 ∧ ∀ q : Nat, IsPrimeNat q → q ∣ n → q ≤ B

theorem mul_mod_eq (a b m : Nat) : (a * b) % m = ((a % m) * (b % m)) % m :=
  Nat.mul_mod a b m

theorem pow_mod_step (a k m : Nat) : (a ^ (k + 1)) % m = ((a ^ k % m) * (a % m)) % m := by
  rw [Nat.pow_succ, Nat.mul_mod]

theorem pow_mod_congr (a b k m : Nat) (h : a % m = b % m) : (a ^ k) % m = (b ^ k) % m := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_mod_step, pow_mod_step, ih, h]

theorem pow_one_mod (k m : Nat) : (1 ^ k) % m = 1 % m := by
  simp

theorem pow_mul_mod_eq_one (a d k m : Nat) (h : a ^ d % m = 1 % m) :
    (a ^ (d * k)) % m = 1 % m := by
  rw [Nat.pow_mul]
  calc
    ((a ^ d) ^ k) % m = ((1 % m) ^ k) % m := pow_mod_congr (a ^ d) (1 % m) k m (by rw [h, Nat.mod_mod])
    _ = (1 ^ k) % m := pow_mod_congr (1 % m) 1 k m (Nat.mod_mod 1 m)
    _ = 1 % m := pow_one_mod k m

theorem pow_eq_one_mod_of_dvd (a d E m : Nat) (hdvd : d ∣ E) (h : a ^ d % m = 1 % m) :
    a ^ E % m = 1 % m := by
  rcases hdvd with ⟨k, rfl⟩
  exact pow_mul_mod_eq_one a d k m h

theorem dvd_sub_one_of_mod_eq_one (x m : Nat) (hm : m ≥ 2) (hx : x ≥ 1) (h : x % m = 1 % m) :
    m ∣ (x - 1) := by
  have h1 : 1 % m = 1 := Nat.mod_eq_of_lt (by omega)
  rw [h1] at h
  have hdiv : x = m * (x / m) + x % m := (Nat.div_add_mod x m).symm
  rw [h] at hdiv
  refine ⟨x / m, ?_⟩
  omega

theorem pow_pos_of_pos (a E : Nat) (ha : a ≥ 1) : a ^ E ≥ 1 := by
  induction E with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ]
    have : 1 * 1 ≤ a ^ k * a := Nat.mul_le_mul ih ha
    omega

theorem pollard_pm1_pow_mod_one (a p E : Nat) (hfermat : a ^ (p - 1) % p = 1 % p)
    (hdvd : (p - 1) ∣ E) : a ^ E % p = 1 % p :=
  pow_eq_one_mod_of_dvd a (p - 1) E p hdvd hfermat

theorem pollard_pm1_dvd_sub_one (a p E : Nat) (hp : p ≥ 2) (ha : a ≥ 1)
    (hfermat : a ^ (p - 1) % p = 1 % p) (hdvd : (p - 1) ∣ E) :
    p ∣ (a ^ E - 1) := by
  have hmod := pollard_pm1_pow_mod_one a p E hfermat hdvd
  have hpos := pow_pos_of_pos a E ha
  exact dvd_sub_one_of_mod_eq_one (a ^ E) p hp hpos hmod

theorem pollard_pm1_dvd_gcd (a p q E : Nat) (hp : p ≥ 2) (ha : a ≥ 1)
    (hfermat : a ^ (p - 1) % p = 1 % p) (hdvd : (p - 1) ∣ E) :
    p ∣ Nat.gcd (a ^ E - 1) (p * q) := by
  have h1 := pollard_pm1_dvd_sub_one a p E hp ha hfermat hdvd
  have h2 : p ∣ p * q := Nat.dvd_mul_right p q
  exact Nat.dvd_gcd h1 h2

theorem prime_coprime_of_not_dvd (p n : Nat) (hp : IsPrimeNat p) (hnd : ¬ (p ∣ n)) :
    Nat.Coprime p n := by
  unfold Nat.Coprime
  have hgd : Nat.gcd p n ∣ p := Nat.gcd_dvd_left p n
  rcases hp.2 (Nat.gcd p n) hgd with h1 | hEq
  · exact h1
  · exfalso
    apply hnd
    rw [← hEq]
    exact Nat.gcd_dvd_right p n

theorem gcd_eq_left_of_dvd_and_coprime (x p q : Nat) (hp : p ∣ x) (hc : Nat.Coprime q x) :
    Nat.gcd x (p * q) = p := by
  have h1 : Nat.gcd (p * q) x = Nat.gcd p x := Nat.Coprime.gcd_mul_right_cancel p hc
  rw [Nat.gcd_comm, h1]
  exact Nat.gcd_eq_left hp

theorem pollard_pm1_exact_factor_split (a p q E : Nat) (hp : IsPrimeNat p) (hq : IsPrimeNat q)
    (ha : a ≥ 1) (hfermat : a ^ (p - 1) % p = 1 % p) (hdvd : (p - 1) ∣ E)
    (hq_not : ¬ (q ∣ (a ^ E - 1))) :
    Nat.gcd (a ^ E - 1) (p * q) = p := by
  have hpd := pollard_pm1_dvd_sub_one a p E hp.1 ha hfermat hdvd
  have hqc := prime_coprime_of_not_dvd q (a ^ E - 1) hq hq_not
  exact gcd_eq_left_of_dvd_and_coprime (a ^ E - 1) p q hpd hqc

theorem smooth_one (B : Nat) : IsSmooth B 1 := by
  refine ⟨by omega, ?_⟩
  intro q hq hqd
  have hle : q ≤ 1 := Nat.le_of_dvd (by omega) hqd
  have := hq.1
  omega

theorem smooth_prime_le (B q : Nat) (hq : IsPrimeNat q) (hle : q ≤ B) : IsSmooth B q := by
  refine ⟨by have := hq.1; omega, ?_⟩
  intro r hr hrd
  rcases hq.2 r hrd with rfl | rfl
  · exfalso; have := hr.1; omega
  · exact hle

theorem smooth_of_dvd (B m n : Nat) (hm : m ≥ 1) (hd : m ∣ n) (hs : IsSmooth B n) :
    IsSmooth B m := by
  refine ⟨hm, ?_⟩
  intro q hq hqm
  exact hs.2 q hq (Nat.dvd_trans hqm hd)

theorem smooth_mono (B1 B2 n : Nat) (hle : B1 ≤ B2) (hs : IsSmooth B1 n) : IsSmooth B2 n := by
  refine ⟨hs.1, ?_⟩
  intro q hq hqn
  exact Nat.le_trans (hs.2 q hq hqn) hle

theorem smooth_mul (B a b : Nat)
    (hprime_mul : ∀ q, IsPrimeNat q → q ∣ a * b → q ∣ a ∨ q ∣ b)
    (ha : IsSmooth B a) (hb : IsSmooth B b) : IsSmooth B (a * b) := by
  refine ⟨?_, ?_⟩
  · have : 1 * 1 ≤ a * b := Nat.mul_le_mul ha.1 hb.1
    omega
  · intro q hq hqab
    rcases hprime_mul q hq hqab with hqa | hqb
    · exact ha.2 q hq hqa
    · exact hb.2 q hq hqb

theorem smooth_gcd (B a b : Nat) (ha : IsSmooth B a) (_hb : b ≥ 1) :
    IsSmooth B (Nat.gcd a b) := by
  have hgpos : Nat.gcd a b ≥ 1 := by
    have : Nat.gcd a b > 0 := Nat.gcd_pos_of_pos_left b (by have := ha.1; omega)
    omega
  exact smooth_of_dvd B (Nat.gcd a b) a hgpos (Nat.gcd_dvd_left a b) ha

theorem not_smooth_of_prime_gt (B q n : Nat) (hq : IsPrimeNat q) (hgt : q > B) (hd : q ∣ n) :
    ¬ IsSmooth B n := by
  intro hs
  have := hs.2 q hq hd
  omega

theorem prime_not_smooth_self (B N : Nat) (hN : IsPrimeNat N) (hgt : N > B) :
    ¬ IsSmooth B N :=
  not_smooth_of_prime_gt B N N hN hgt (Nat.dvd_refl N)

theorem lcm_dvd_of_both_dvd (a b E : Nat) (ha : a ∣ E) (hb : b ∣ E) : Nat.lcm a b ∣ E :=
  Nat.lcm_dvd ha hb

theorem dvd_mul_of_coprime_dvds (a b E : Nat) (hc : Nat.Coprime a b) (ha : a ∣ E) (hb : b ∣ E) :
    a * b ∣ E :=
  Nat.Coprime.mul_dvd_of_dvd_of_dvd hc ha hb

-- ============================================================================
-- Section 2: Williams p + 1 Lucas V_n Sequence, Z[sqrt(D)], & Composition Law
-- ============================================================================

structure QuadInt where
  a : Int
  b : Int
  deriving DecidableEq

def quadOne : QuadInt := ⟨1, 0⟩

def quadMul (D : Int) (x y : QuadInt) : QuadInt :=
  ⟨x.a * y.a + D * x.b * y.b, x.a * y.b + x.b * y.a⟩

def quadConj (x : QuadInt) : QuadInt := ⟨x.a, -x.b⟩

def quadNorm (D : Int) (x : QuadInt) : Int :=
  x.a * x.a - D * x.b * x.b

def quadTrace (x : QuadInt) : Int := 2 * x.a

def quadPow (D : Int) (x : QuadInt) : Nat → QuadInt
  | 0 => quadOne
  | n + 1 => quadMul D (quadPow D x n) x

def lucasV (P : Int) : Nat → Int
  | 0 => 2
  | 1 => P
  | n + 2 => P * lucasV P (n + 1) - lucasV P n

theorem quadMul_one_left (D : Int) (x : QuadInt) : quadMul D quadOne x = x := by
  cases x
  simp [quadMul, quadOne]

theorem quadMul_one_right (D : Int) (x : QuadInt) : quadMul D x quadOne = x := by
  cases x
  simp [quadMul, quadOne]

theorem quadMul_comm (D : Int) (x y : QuadInt) : quadMul D x y = quadMul D y x := by
  cases x with | mk a1 b1 =>
  cases y with | mk a2 b2 =>
  simp only [quadMul, QuadInt.mk.injEq]
  constructor
  · have h1 : a1 * a2 = a2 * a1 := Int.mul_comm a1 a2
    have h2 : D * b1 * b2 = D * b2 * b1 := by
      rw [Int.mul_assoc, Int.mul_comm b1 b2, ← Int.mul_assoc]
    omega
  · have h1 : a1 * b2 = b2 * a1 := Int.mul_comm a1 b2
    have h2 : b1 * a2 = a2 * b1 := Int.mul_comm b1 a2
    omega

theorem quadMul_assoc (D : Int) (x y z : QuadInt) :
    quadMul D (quadMul D x y) z = quadMul D x (quadMul D y z) := by
  cases x with | mk a1 b1 =>
  cases y with | mk a2 b2 =>
  cases z with | mk a3 b3 =>
  simp only [quadMul, QuadInt.mk.injEq]
  constructor
  · simp only [Int.add_mul, Int.mul_add, Int.mul_assoc]
    have c1 : a1 * (D * (b2 * b3)) = D * (a1 * (b2 * b3)) := by
      rw [← Int.mul_assoc, Int.mul_comm a1 D, Int.mul_assoc]
    have c2 : D * (b1 * (a2 * b3)) = D * (a2 * (b1 * b3)) := by
      congr 1
      rw [← Int.mul_assoc, Int.mul_comm b1 a2, Int.mul_assoc]
    have c3 : D * (b1 * (b2 * a3)) = D * (b1 * (b2 * a3)) := rfl
    rw [c1, c2]
    have c4 : D * (a1 * (b2 * b3)) = D * (a1 * (b2 * b3)) := rfl
    have c5 : D * (b1 * (b2 * a3)) = D * (b1 * (b2 * a3)) := rfl
    omega
  · simp only [Int.add_mul, Int.mul_add, Int.mul_assoc]
    have c1 : D * (b1 * (b2 * b3)) = b1 * (D * (b2 * b3)) := by
      rw [← Int.mul_assoc, Int.mul_comm D b1, Int.mul_assoc]
    rw [c1]
    omega

theorem quadConj_conj (x : QuadInt) : quadConj (quadConj x) = x := by
  cases x
  simp [quadConj]

theorem quadNorm_one (D : Int) : quadNorm D quadOne = 1 := by
  simp [quadNorm, quadOne]

theorem quadNorm_conj (D : Int) (x : QuadInt) : quadNorm D (quadConj x) = quadNorm D x := by
  cases x with | mk a b =>
  simp only [quadNorm, quadConj]
  have h : D * -b * -b = D * b * b := by
    rw [Int.mul_neg, Int.mul_neg, Int.neg_mul, Int.neg_neg]
  rw [h]

theorem quadNorm_mul (D : Int) (x y : QuadInt) :
    quadNorm D (quadMul D x y) = quadNorm D x * quadNorm D y := by
  cases x with | mk a1 b1 =>
  cases y with | mk a2 b2 =>
  simp only [quadNorm, quadMul]
  have lhs_eq :
      (a1 * a2 + D * b1 * b2) * (a1 * a2 + D * b1 * b2) -
      D * (a1 * b2 + b1 * a2) * (a1 * b2 + b1 * a2) =
      (a1 * a1) * (a2 * a2) - D * (a1 * a1) * (b2 * b2) -
      D * (b1 * b1) * (a2 * a2) + (D * D) * (b1 * b1) * (b2 * b2) := by
    have e1 : (a1 * a2 + D * b1 * b2) * (a1 * a2 + D * b1 * b2) =
        (a1 * a1) * (a2 * a2) + 2 * D * (a1 * a2 * b1 * b2) +
        (D * D) * (b1 * b1) * (b2 * b2) := by
      simp only [Int.add_mul, Int.mul_add]
      have t1 : a1 * a2 * (a1 * a2) = a1 * a1 * (a2 * a2) := by
        calc a1 * a2 * (a1 * a2) = a1 * (a2 * a1) * a2 := by simp [Int.mul_assoc]
          _ = a1 * (a1 * a2) * a2 := by rw [Int.mul_comm a2 a1]
          _ = a1 * a1 * (a2 * a2) := by simp [Int.mul_assoc]
      have t2 : D * b1 * b2 * (D * b1 * b2) = D * D * (b1 * b1) * (b2 * b2) := by
        calc D * b1 * b2 * (D * b1 * b2)
            = D * (b1 * (b2 * (D * (b1 * b2)))) := by simp [Int.mul_assoc]
          _ = D * (b1 * (D * (b2 * (b1 * b2)))) := by
                congr 1; congr 1; rw [← Int.mul_assoc, Int.mul_comm b2 D, Int.mul_assoc]
          _ = D * (D * (b1 * (b2 * (b1 * b2)))) := by
                congr 1; rw [← Int.mul_assoc, Int.mul_comm b1 D, Int.mul_assoc]
          _ = D * D * (b1 * (b1 * (b2 * b2))) := by
                simp only [Int.mul_assoc]; congr 2; congr 1
                rw [← Int.mul_assoc, Int.mul_comm b2 b1, Int.mul_assoc]
          _ = D * D * (b1 * b1) * (b2 * b2) := by simp [Int.mul_assoc]
      have t3 : a1 * a2 * (D * b1 * b2) = D * (a1 * a2 * b1 * b2) := by
        calc a1 * a2 * (D * b1 * b2)
            = a1 * (a2 * D) * b1 * b2 := by simp [Int.mul_assoc]
          _ = a1 * (D * a2) * b1 * b2 := by rw [Int.mul_comm a2 D]
          _ = (a1 * D) * a2 * b1 * b2 := by simp [Int.mul_assoc]
          _ = (D * a1) * a2 * b1 * b2 := by rw [Int.mul_comm a1 D]
          _ = D * (a1 * a2 * b1 * b2) := by simp [Int.mul_assoc]
      have t4 : D * b1 * b2 * (a1 * a2) = D * (a1 * a2 * b1 * b2) := by
        rw [Int.mul_comm (D * b1 * b2) (a1 * a2), t3]
      have t5 : 2 * D * (a1 * a2 * b1 * b2) = 2 * (D * (a1 * a2 * b1 * b2)) := Int.mul_assoc _ _ _
      rw [t1, t2, t3, t4, t5]
      omega
    have e2 : D * (a1 * b2 + b1 * a2) * (a1 * b2 + b1 * a2) =
        D * (a1 * a1) * (b2 * b2) + 2 * D * (a1 * a2 * b1 * b2) +
        D * (b1 * b1) * (a2 * a2) := by
      simp only [Int.add_mul, Int.mul_add]
      have t1 : D * (a1 * b2) * (a1 * b2) = D * (a1 * a1) * (b2 * b2) := by
        calc D * (a1 * b2) * (a1 * b2)
            = D * (a1 * (b2 * a1) * b2) := by simp [Int.mul_assoc]
          _ = D * (a1 * (a1 * b2) * b2) := by rw [Int.mul_comm b2 a1]
          _ = D * (a1 * a1) * (b2 * b2) := by simp [Int.mul_assoc]
      have t2 : D * (b1 * a2) * (b1 * a2) = D * (b1 * b1) * (a2 * a2) := by
        calc D * (b1 * a2) * (b1 * a2)
            = D * (b1 * (a2 * b1) * a2) := by simp [Int.mul_assoc]
          _ = D * (b1 * (b1 * a2) * a2) := by rw [Int.mul_comm a2 b1]
          _ = D * (b1 * b1) * (a2 * a2) := by simp [Int.mul_assoc]
      have t3 : D * (a1 * b2) * (b1 * a2) = D * (a1 * a2 * b1 * b2) := by
        calc D * (a1 * b2) * (b1 * a2)
            = D * (a1 * (b2 * (b1 * a2))) := by simp [Int.mul_assoc]
          _ = D * (a1 * (b2 * (a2 * b1))) := by rw [Int.mul_comm b1 a2]
          _ = D * (a1 * (a2 * (b2 * b1))) := by
                congr 2; rw [← Int.mul_assoc, Int.mul_comm b2 a2, Int.mul_assoc]
          _ = D * (a1 * (a2 * (b1 * b2))) := by rw [Int.mul_comm b2 b1]
          _ = D * (a1 * a2 * b1 * b2) := by simp [Int.mul_assoc]
      have t4 : D * (b1 * a2) * (a1 * b2) = D * (a1 * a2 * b1 * b2) := by
        calc D * (b1 * a2) * (a1 * b2)
            = D * ((b1 * a2) * (a1 * b2)) := by simp [Int.mul_assoc]
          _ = D * ((a1 * b2) * (b1 * a2)) := by rw [Int.mul_comm (b1 * a2) (a1 * b2)]
          _ = D * (a1 * b2) * (b1 * a2) := by simp [Int.mul_assoc]
          _ = D * (a1 * a2 * b1 * b2) := t3
      have t5 : 2 * D * (a1 * a2 * b1 * b2) = 2 * (D * (a1 * a2 * b1 * b2)) := Int.mul_assoc _ _ _
      rw [t1, t2, t3, t4, t5]
      omega
    rw [e1, e2]
    omega
  have rhs_eq :
      (a1 * a1 - D * b1 * b1) * (a2 * a2 - D * b2 * b2) =
      (a1 * a1) * (a2 * a2) - D * (a1 * a1) * (b2 * b2) -
      D * (b1 * b1) * (a2 * a2) + (D * D) * (b1 * b1) * (b2 * b2) := by
    simp only [Int.sub_mul, Int.mul_sub]
    have t1 : a1 * a1 * (D * b2 * b2) = D * (a1 * a1) * (b2 * b2) := by
      calc a1 * a1 * (D * b2 * b2)
          = (a1 * a1 * D) * (b2 * b2) := by simp [Int.mul_assoc]
        _ = (D * (a1 * a1)) * (b2 * b2) := by rw [Int.mul_comm (a1 * a1) D]
    have t2 : D * b1 * b1 * (a2 * a2) = D * (b1 * b1) * (a2 * a2) := by simp [Int.mul_assoc]
    have t3 : D * b1 * b1 * (D * b2 * b2) = D * D * (b1 * b1) * (b2 * b2) := by
      calc D * b1 * b1 * (D * b2 * b2)
          = D * ((b1 * b1) * D) * (b2 * b2) := by simp [Int.mul_assoc]
        _ = D * (D * (b1 * b1)) * (b2 * b2) := by rw [Int.mul_comm (b1 * b1) D]
        _ = D * D * (b1 * b1) * (b2 * b2) := by simp [Int.mul_assoc]
    rw [t1, t2, t3]
    omega
  omega

theorem quadNorm_pow (D : Int) (x : QuadInt) (n : Nat) (h1 : quadNorm D x = 1) :
    quadNorm D (quadPow D x n) = 1 := by
  induction n with
  | zero => exact quadNorm_one D
  | succ k ih =>
    simp only [quadPow]
    rw [quadNorm_mul, ih, h1]
    omega

theorem quadPow_add (D : Int) (x : QuadInt) (m n : Nat) :
    quadPow D x (m + n) = quadMul D (quadPow D x m) (quadPow D x n) := by
  induction n with
  | zero =>
    simp [quadPow, quadMul_one_right]
  | succ k ih =>
    have hadd : m + (k + 1) = (m + k) + 1 := by omega
    rw [hadd, quadPow, ih, quadPow, quadMul_assoc]

theorem quadPow_mul (D : Int) (x : QuadInt) (m n : Nat) :
    quadPow D x (m * n) = quadPow D (quadPow D x m) n := by
  induction n with
  | zero => simp [quadPow]
  | succ k ih =>
    rw [Nat.mul_succ, quadPow_add, ih, quadPow]

theorem quadMul_conj_eq_norm (D : Int) (x : QuadInt) :
    quadMul D x (quadConj x) = ⟨quadNorm D x, 0⟩ := by
  cases x with | mk a b =>
  simp only [quadMul, quadConj, quadNorm, QuadInt.mk.injEq]
  constructor
  · have : D * b * -b = -(D * b * b) := by
      rw [Int.mul_neg]
    omega
  · have : a * -b = -(a * b) := Int.mul_neg a b
    have : b * a = a * b := Int.mul_comm b a
    omega

theorem quadPow_succ_add_prev_a (D : Int) (u : QuadInt) (hnorm : quadNorm D u = 1) (n : Nat) :
    (quadPow D u (n + 2)).a + (quadPow D u n).a = 2 * u.a * (quadPow D u (n + 1)).a := by
  have hn1 : quadPow D u (n + 1) = quadMul D (quadPow D u n) u := rfl
  have hn2 : quadPow D u (n + 2) = quadMul D (quadPow D u (n + 1)) u := rfl
  rw [hn2, hn1]
  cases quadPow D u n with | mk x y =>
  cases u with | mk a b =>
  simp only [quadMul, quadNorm] at hnorm ⊢
  have hDb2 : D * b * b = a * a - 1 := by omega
  have hstep :
      (x * a + D * y * b) * a + D * (x * b + y * a) * b =
      x * (a * a) + 2 * D * y * b * a + x * (D * b * b) := by
    simp only [Int.add_mul, Int.mul_add]
    have t1 : x * a * a = x * (a * a) := Int.mul_assoc x a a
    have t2 : D * y * b * a = D * y * b * a := rfl
    have t3 : D * (x * b) * b = x * (D * b * b) := by
      calc D * (x * b) * b = (D * x) * b * b := by simp [Int.mul_assoc]
        _ = (x * D) * b * b := by rw [Int.mul_comm D x]
        _ = x * (D * b * b) := by simp [Int.mul_assoc]
    have t4 : D * (y * a) * b = D * y * b * a := by
      calc D * (y * a) * b = D * y * (a * b) := by simp [Int.mul_assoc]
        _ = D * y * (b * a) := by rw [Int.mul_comm a b]
        _ = D * y * b * a := by simp [Int.mul_assoc]
    have t5 : 2 * D * y * b * a = 2 * (D * y * b * a) := by simp [Int.mul_assoc]
    rw [t1, t3, t4, t5]
    omega
  rw [hstep, hDb2]
  have h1 : x * (a * a - 1) = x * (a * a) - x := by
    rw [Int.mul_sub, Int.mul_one]
  have h2 : 2 * a * (x * a + D * y * b) = 2 * x * (a * a) + 2 * D * y * b * a := by
    rw [Int.mul_add]
    have t1 : 2 * a * (x * a) = 2 * x * (a * a) := by
      calc 2 * a * (x * a) = 2 * (a * x) * a := by simp [Int.mul_assoc]
        _ = 2 * (x * a) * a := by rw [Int.mul_comm a x]
        _ = 2 * x * (a * a) := by simp [Int.mul_assoc]
    have t2 : 2 * a * (D * y * b) = 2 * D * y * b * a := by
      calc 2 * a * (D * y * b) = 2 * (a * (D * y * b)) := by simp [Int.mul_assoc]
        _ = 2 * ((D * y * b) * a) := by rw [Int.mul_comm a (D * y * b)]
        _ = 2 * D * y * b * a := by simp [Int.mul_assoc]
    rw [t1, t2]
  have h3 : 2 * x * (a * a) = 2 * (x * (a * a)) := Int.mul_assoc _ _ _
  omega

theorem nat_strong_ind {P : Nat → Prop} (step : ∀ n, (∀ m, m < n → P m) → P n) : ∀ n, P n :=
  fun n => Nat.strongRecOn n step

theorem quadTrace_pow_eq_lucasV (D : Int) (u : QuadInt) (hnorm : quadNorm D u = 1) (n : Nat) :
    lucasV (quadTrace u) n = quadTrace (quadPow D u n) := by
  refine Nat.strongRecOn (motive := fun n => lucasV (quadTrace u) n = quadTrace (quadPow D u n)) n ?_
  intro n ih
  match n with
  | 0 => simp [lucasV, quadTrace, quadPow, quadOne]
  | 1 =>
    simp only [lucasV, quadTrace, quadPow, quadMul_one_left]
  | k + 2 =>
    have ih1 := ih (k + 1) (by omega)
    have ih0 := ih k (by omega)
    simp only [lucasV]
    rw [ih1, ih0]
    simp only [quadTrace]
    have hrec := quadPow_succ_add_prev_a D u hnorm k
    have h2 : 2 * u.a * (2 * (quadPow D u (k + 1)).a) =
        2 * (2 * u.a * (quadPow D u (k + 1)).a) := by
      calc 2 * u.a * (2 * (quadPow D u (k + 1)).a)
          = 2 * (u.a * 2) * (quadPow D u (k + 1)).a := by simp [Int.mul_assoc]
        _ = 2 * (2 * u.a) * (quadPow D u (k + 1)).a := by rw [Int.mul_comm u.a 2]
        _ = 2 * (2 * u.a * (quadPow D u (k + 1)).a) := by simp [Int.mul_assoc]
    omega

theorem lucasV_zero (P : Int) : lucasV P 0 = 2 := rfl

theorem lucasV_one (P : Int) : lucasV P 1 = P := rfl

theorem lucasV_two (P : Int) : lucasV P 2 = P * P - 2 := rfl

theorem lucasV_three (P : Int) : lucasV P 3 = P * (P * P - 2) - P := rfl

theorem lucasV_two_fixed (n : Nat) : lucasV 2 n = 2 := by
  refine Nat.strongRecOn (motive := fun n => lucasV 2 n = 2) n ?_
  intro n ih
  match n with
  | 0 => rfl
  | 1 => rfl
  | k + 2 =>
    simp only [lucasV, ih (k + 1) (by omega), ih k (by omega)]
    omega

theorem lucasV_add_sub_recurrence (P : Int) (n : Nat) :
    ∀ k : Nat, n ≤ k → lucasV P (k + n) + lucasV P (k - n) = lucasV P n * lucasV P k := by
  refine Nat.strongRecOn
    (motive := fun n => ∀ k : Nat, n ≤ k → lucasV P (k + n) + lucasV P (k - n) = lucasV P n * lucasV P k) n ?_
  intro n ih
  match n with
  | 0 =>
    intro k _
    simp [lucasV]
    omega
  | 1 =>
    intro k hk
    cases k with
    | zero => omega
    | succ m =>
      have h1 : m + 1 + 1 = m + 2 := rfl
      have h2 : m + 1 - 1 = m := by omega
      rw [h1, h2]
      have hrec : lucasV P (m + 2) = P * lucasV P (m + 1) - lucasV P m := rfl
      have h1v : lucasV P 1 = P := rfl
      rw [hrec, h1v]
      omega
  | m + 2 =>
    intro k hk
    have e1 := ih (m + 1) (by omega) (k + 1) (by omega)
    have e2 := ih (m + 1) (by omega) (k - 1) (by omega)
    have e3 := ih m (by omega) k (by omega)
    have s1 : k + 1 + (m + 1) = k + (m + 2) := by omega
    have s2 : k + 1 - (m + 1) = k - m := by omega
    have s3 : k - 1 + (m + 1) = k + m := by omega
    have s4 : k - 1 - (m + 1) = k - (m + 2) := by omega
    rw [s1, s2] at e1
    rw [s3, s4] at e2
    have vk : lucasV P (k + 1) + lucasV P (k - 1) = P * lucasV P k := by
      cases k with
      | zero => omega
      | succ r =>
        rw [show r + 1 + 1 = r + 2 from rfl, show r + 1 - 1 = r from by omega, lucasV]
        omega
    have vm : lucasV P (m + 2) = P * lucasV P (m + 1) - lucasV P m := rfl
    rw [vm, Int.sub_mul]
    have hmul : P * lucasV P (m + 1) * lucasV P k =
        lucasV P (m + 1) * (P * lucasV P k) := by
      calc P * lucasV P (m + 1) * lucasV P k
          = lucasV P (m + 1) * P * lucasV P k := by rw [Int.mul_comm P (lucasV P (m + 1))]
        _ = lucasV P (m + 1) * (P * lucasV P k) := Int.mul_assoc _ _ _
    rw [hmul, ← vk, Int.mul_add]
    omega

theorem lucasV_two_mul (P : Int) (n : Nat) :
    lucasV P (2 * n) = lucasV P n * lucasV P n - 2 := by
  have h := lucasV_add_sub_recurrence P n n (Nat.le_refl n)
  have h1 : n + n = 2 * n := by omega
  have h2 : n - n = 0 := Nat.sub_self n
  rw [h1, h2, lucasV_zero] at h
  omega

theorem lucasV_mul_step (P : Int) (n k : Nat) :
    lucasV P ((k + 2) * n) = lucasV P n * lucasV P ((k + 1) * n) - lucasV P (k * n) := by
  have h := lucasV_add_sub_recurrence P n ((k + 1) * n) (by
    have : 1 * n ≤ (k + 1) * n := Nat.mul_le_mul_right n (by omega)
    omega)
  have h1 : (k + 1) * n + n = (k + 2) * n := by
    rw [Nat.add_mul, Nat.add_mul, Nat.one_mul]
    omega
  have h2 : (k + 1) * n - n = k * n := by
    rw [Nat.add_mul, Nat.one_mul]
    omega
  rw [h1, h2] at h
  omega

/-- Exact Williams p + 1 Lucas Composition Law: V_m(V_n(P)) = V_{m*n}(P) for ALL P, m, n! -/
theorem lucasV_comp (P : Int) (m n : Nat) :
    lucasV (lucasV P n) m = lucasV P (m * n) := by
  refine Nat.strongRecOn (motive := fun m => lucasV (lucasV P n) m = lucasV P (m * n)) m ?_
  intro m ih
  match m with
  | 0 => simp [lucasV]
  | 1 => simp [lucasV]
  | k + 2 =>
    have ih1 := ih (k + 1) (by omega)
    have ih0 := ih k (by omega)
    simp only [lucasV]
    rw [ih1, ih0]
    exact (lucasV_mul_step P n k).symm

theorem lucasV_comp_comm (P : Int) (m n : Nat) :
    lucasV (lucasV P n) m = lucasV (lucasV P m) n := by
  rw [lucasV_comp, lucasV_comp, Nat.mul_comm]

theorem lucasV_mod_congr (P1 P2 m : Int) (n : Nat) (h : P1 % m = P2 % m) :
    lucasV P1 n % m = lucasV P2 n % m := by
  refine Nat.strongRecOn (motive := fun n => lucasV P1 n % m = lucasV P2 n % m) n ?_
  intro n ih
  match n with
  | 0 => rfl
  | 1 => exact h
  | k + 2 =>
    have ih1 := ih (k + 1) (by omega)
    have ih0 := ih k (by omega)
    simp only [lucasV]
    have hmul : (P1 * lucasV P1 (k + 1)) % m = (P2 * lucasV P2 (k + 1)) % m := by
      rw [Int.mul_emod, h, ih1, ← Int.mul_emod]
    rw [Int.sub_emod, hmul, ih0, ← Int.sub_emod]

theorem williams_pp1_mod_eq_two (P : Int) (p E : Nat)
    (hstep : lucasV P (p + 1) % (Int.ofNat p) = 2 % (Int.ofNat p))
    (hdvd : (p + 1) ∣ E) :
    lucasV P E % (Int.ofNat p) = 2 % (Int.ofNat p) := by
  rcases hdvd with ⟨k, rfl⟩
  rw [Nat.mul_comm, ← lucasV_comp]
  calc
    lucasV (lucasV P (p + 1)) k % Int.ofNat p
        = lucasV 2 k % Int.ofNat p := lucasV_mod_congr _ 2 (Int.ofNat p) k hstep
    _ = 2 % Int.ofNat p := by rw [lucasV_two_fixed]

theorem williams_pp1_int_dvd (P : Int) (p E : Nat)
    (hstep : lucasV P (p + 1) % (Int.ofNat p) = 2 % (Int.ofNat p))
    (hdvd : (p + 1) ∣ E) :
    Int.ofNat p ∣ (lucasV P E - 2) := by
  have hm := williams_pp1_mod_eq_two P p E hstep hdvd
  rw [Int.dvd_iff_emod_eq_zero, Int.sub_emod, hm]
  simp

theorem williams_pp1_natAbs_dvd (P : Int) (p E : Nat)
    (hstep : lucasV P (p + 1) % (Int.ofNat p) = 2 % (Int.ofNat p))
    (hdvd : (p + 1) ∣ E) :
    p ∣ Int.natAbs (lucasV P E - 2) := by
  have h := williams_pp1_int_dvd P p E hstep hdvd
  exact Int.ofNat_dvd_left.mp h

theorem williams_pp1_dvd_gcd (P : Int) (p q E : Nat)
    (hstep : lucasV P (p + 1) % (Int.ofNat p) = 2 % (Int.ofNat p))
    (hdvd : (p + 1) ∣ E) :
    p ∣ Nat.gcd (Int.natAbs (lucasV P E - 2)) (p * q) := by
  exact Nat.dvd_gcd (williams_pp1_natAbs_dvd P p E hstep hdvd) (Nat.dvd_mul_right p q)

theorem williams_pp1_exact_factor_split (P : Int) (p q E : Nat)
    (hq : IsPrimeNat q)
    (hstep : lucasV P (p + 1) % (Int.ofNat p) = 2 % (Int.ofNat p))
    (hdvd : (p + 1) ∣ E)
    (hq_not : ¬ (q ∣ Int.natAbs (lucasV P E - 2))) :
    Nat.gcd (Int.natAbs (lucasV P E - 2)) (p * q) = p := by
  have hpd := williams_pp1_natAbs_dvd P p E hstep hdvd
  have hqc := prime_coprime_of_not_dvd q (Int.natAbs (lucasV P E - 2)) hq hq_not
  exact gcd_eq_left_of_dvd_and_coprime (Int.natAbs (lucasV P E - 2)) p q hpd hqc

/-- Exact Cayley bijection norm-1 algebraic identity for T_2(F_p):
    (1 + D*t^2)^2 - D*(2*t)^2 = (1 - D*t^2)^2 for ALL D, t in Z. -/
theorem cayley_t2_norm_identity (D t : Int) :
    (1 + D * (t * t)) * (1 + D * (t * t)) - D * (2 * t) * (2 * t) =
    (1 - D * (t * t)) * (1 - D * (t * t)) := by
  have h1 : (1 + D * (t * t)) * (1 + D * (t * t)) =
      1 + 2 * (D * (t * t)) + (D * (t * t)) * (D * (t * t)) := by
    simp only [Int.add_mul, Int.mul_add, Int.one_mul, Int.mul_one]
    omega
  have h2 : (1 - D * (t * t)) * (1 - D * (t * t)) =
      1 - 2 * (D * (t * t)) + (D * (t * t)) * (D * (t * t)) := by
    simp only [Int.sub_mul, Int.mul_sub, Int.one_mul, Int.mul_one]
    omega
  have h3 : D * (2 * t) * (2 * t) = 4 * (D * (t * t)) := by
    calc D * (2 * t) * (2 * t)
        = (D * 2) * (t * 2) * t := by simp [Int.mul_assoc]
      _ = (2 * D) * (2 * t) * t := by rw [Int.mul_comm D 2, Int.mul_comm t 2]
      _ = 2 * (D * 2) * (t * t) := by simp [Int.mul_assoc]
      _ = 2 * (2 * D) * (t * t) := by rw [Int.mul_comm D 2]
      _ = (2 * 2) * (D * (t * t)) := by rw [Int.mul_assoc 2 2, Int.mul_assoc 2 (2 * D), ← Int.mul_assoc 2 D]
      _ = 4 * (D * (t * t)) := rfl
  rw [h1, h2, h3]
  omega

-- ============================================================================
-- Section 3: Sharp Unconditional Hasse Dual-Coprimality Wall (EVERY p >= 17)
-- ============================================================================

def HasseBound (p N : Nat) : Prop :=
  (Int.ofNat N - (Int.ofNat p + 1)) * (Int.ofNat N - (Int.ofNat p + 1)) ≤ 4 * Int.ofNat p

theorem sixteen_mul_lt_succ_sq_of_ge_14 (p : Nat) (hp : p ≥ 14) :
    16 * p < (p + 1) * (p + 1) := by
  have h1 : (p + 1) * (p + 1) = p * p + 2 * p + 1 := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    omega
  have h2 : 14 * p ≤ p * p := Nat.mul_le_mul_right p hp
  omega

theorem sixteen_mul_lt_succ_sq (p : Nat) (hp : p ≥ 17) :
    16 * p < (p + 1) * (p + 1) :=
  sixteen_mul_lt_succ_sq_of_ge_14 p (by omega)

theorem int_sq_mono_of_nonneg (a b : Int) (ha : 0 ≤ a) (hle : a ≤ b) :
    a * a ≤ b * b := by
  have hb : 0 ≤ b := by omega
  have h1 : a * a ≤ a * b := Int.mul_le_mul_of_nonneg_left hle ha
  have h2 : a * b ≤ b * b := Int.mul_le_mul_of_nonneg_right hle hb
  omega

/-- Core Hasse lower-bound wall: for EVERY p >= 17 and EVERY N in the Hasse interval,
    2 * N > p + 1 unconditionally! -/
theorem hasse_implies_two_N_gt_p_add_one (p N : Nat) (hp : p ≥ 17) (hH : HasseBound p N) :
    2 * N > p + 1 := by
  rcases Nat.lt_or_ge (p + 1) (2 * N) with hgt | h2N
  · exact hgt
  · exfalso
    have hdiff : ((p + 1 : Nat) : Int) ≤ 2 * ((p : Int) + 1 - (N : Int)) := by omega
    have hnonneg : (0 : Int) ≤ ((p + 1 : Nat) : Int) := by omega
    have hsq : ((p + 1 : Nat) : Int) * ((p + 1 : Nat) : Int) ≤
        (2 * ((p : Int) + 1 - (N : Int))) * (2 * ((p : Int) + 1 - (N : Int))) :=
      int_sq_mono_of_nonneg _ _ hnonneg hdiff
    have hsym : ((p : Int) + 1 - (N : Int)) * ((p : Int) + 1 - (N : Int)) =
        ((N : Int) - ((p : Int) + 1)) * ((N : Int) - ((p : Int) + 1)) := by
      have : (p : Int) + 1 - (N : Int) = -((N : Int) - ((p : Int) + 1)) := by omega
      rw [this, Int.neg_mul_neg]
    have h4 : (2 * ((p : Int) + 1 - (N : Int))) * (2 * ((p : Int) + 1 - (N : Int))) =
        4 * (((N : Int) - ((p : Int) + 1)) * ((N : Int) - ((p : Int) + 1))) := by
      rw [← hsym]
      have h2d : ∀ d : Int, (2 * d) * (2 * d) = 4 * (d * d) := fun d => by
        calc (2 * d) * (2 * d) = 2 * (d * 2) * d := by simp [Int.mul_assoc]
          _ = 2 * (2 * d) * d := by rw [Int.mul_comm d 2]
          _ = 2 * (2 * (d * d)) := by simp [Int.mul_assoc]
          _ = (2 * 2) * (d * d) := (Int.mul_assoc 2 2 (d * d)).symm
          _ = 4 * (d * d) := rfl
      exact h2d ((p : Int) + 1 - (N : Int))
    have hH4 : 4 * (((N : Int) - ((p : Int) + 1)) * ((N : Int) - ((p : Int) + 1))) ≤
        16 * (p : Int) := by
      unfold HasseBound at hH
      have hH' : ((N : Int) - ((p : Int) + 1)) * ((N : Int) - ((p : Int) + 1)) ≤ 4 * (p : Int) := hH
      omega
    have hnat_sq : (p + 1) * (p + 1) ≤ 16 * p := by
      have : (((p + 1) * (p + 1) : Nat) : Int) ≤ ((16 * p : Nat) : Int) := by
        simp only [Int.natCast_mul]
        omega
      exact Int.ofNat_le.mp this
    have hstrict := sixteen_mul_lt_succ_sq p hp
    omega

theorem hasse_implies_N_gt_half_p_add_one (p N : Nat) (hp : p ≥ 17) (hH : HasseBound p N) :
    N > (p + 1) / 2 := by
  have := hasse_implies_two_N_gt_p_add_one p N hp hH
  omega

theorem hasse_implies_N_ge_ten (p N : Nat) (hp : p ≥ 17) (hH : HasseBound p N) :
    N ≥ 10 := by
  have := hasse_implies_two_N_gt_p_add_one p N hp hH
  omega

theorem hasse_implies_N_ne_two (p N : Nat) (hp : p ≥ 17) (hH : HasseBound p N) :
    N ≠ 2 := by
  have := hasse_implies_N_ge_ten p N hp hH
  omega

theorem prime_ge_three_odd (N : Nat) (hN : IsPrimeNat N) (hgt : N ≥ 3) : N % 2 = 1 := by
  have hcases : N % 2 = 0 ∨ N % 2 = 1 := by omega
  rcases hcases with h0 | h1
  · exfalso
    have h2dvd : 2 ∣ N := Nat.dvd_of_mod_eq_zero h0
    rcases hN.2 2 h2dvd with hEq1 | hEq2
    · omega
    · omega
  · exact h1

theorem odd_prime_coprime_two (N : Nat) (hN : IsPrimeNat N) (hgt : N ≥ 3) :
    Nat.Coprime N 2 := by
  have hodd := prime_ge_three_odd N hN hgt
  unfold Nat.Coprime
  have hgd : Nat.gcd N 2 ∣ 2 := Nat.gcd_dvd_right N 2
  have hle : Nat.gcd N 2 ≤ 2 := Nat.le_of_dvd (by omega) hgd
  have hpos : Nat.gcd N 2 ≥ 1 := by
    have : Nat.gcd N 2 > 0 := Nat.gcd_pos_of_pos_right N (by omega)
    omega
  have hne2 : Nat.gcd N 2 ≠ 2 := by
    intro h2
    have : 2 ∣ N := by rw [← h2]; exact Nat.gcd_dvd_left N 2
    omega
  omega

theorem odd_prime_dvd_of_dvd_two_mul (N k : Nat) (hN : IsPrimeNat N) (hgt : N ≥ 3)
    (hd : N ∣ 2 * k) : N ∣ k := by
  have hc := odd_prime_coprime_two N hN hgt
  exact Nat.Coprime.dvd_of_dvd_mul_left hc hd

theorem odd_prime_two_mul_le_of_dvd_even (N M : Nat) (hN : IsPrimeNat N) (hgt : N ≥ 3)
    (hMpos : M ≥ 2) (hMeven : M % 2 = 0) (hd : N ∣ M) : 2 * N ≤ M := by
  have hMeq : M = 2 * (M / 2) := by omega
  rw [hMeq] at hd
  have hdk : N ∣ M / 2 := odd_prime_dvd_of_dvd_two_mul N (M / 2) hN hgt hd
  have hkpos : M / 2 > 0 := by omega
  have hle : N ≤ M / 2 := Nat.le_of_dvd hkpos hdk
  omega

theorem odd_prime_pm1_even (p : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17) : (p - 1) % 2 = 0 := by
  have := prime_ge_three_odd p hp (by omega)
  omega

theorem odd_prime_pp1_even (p : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17) : (p + 1) % 2 = 0 := by
  have := prime_ge_three_odd p hp (by omega)
  omega

/-- Unconditional non-divisibility of p - 1 for EVERY prime-order E(F_p) with p >= 17! -/
theorem hasse_not_dvd_pm1 (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) : ¬ (N ∣ p - 1) := by
  intro hd
  have h2N := hasse_implies_two_N_gt_p_add_one p N hp17 hH
  have hN10 := hasse_implies_N_ge_ten p N hp17 hH
  have hev := odd_prime_pm1_even p hp hp17
  have hle := odd_prime_two_mul_le_of_dvd_even N (p - 1) hN (by omega) (by omega) hev hd
  omega

/-- Unconditional non-divisibility of p + 1 for EVERY prime-order E(F_p) with p >= 17! -/
theorem hasse_not_dvd_pp1 (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) : ¬ (N ∣ p + 1) := by
  intro hd
  have h2N := hasse_implies_two_N_gt_p_add_one p N hp17 hH
  have hN10 := hasse_implies_N_ge_ten p N hp17 hH
  have hev := odd_prime_pp1_even p hp hp17
  have hle := odd_prime_two_mul_le_of_dvd_even N (p + 1) hN (by omega) (by omega) hev hd
  omega

theorem hasse_coprime_pm1 (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) : Nat.Coprime N (p - 1) :=
  prime_coprime_of_not_dvd N (p - 1) hN (hasse_not_dvd_pm1 p N hp hp17 hN hH)

theorem hasse_coprime_pp1 (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) : Nat.Coprime N (p + 1) :=
  prime_coprime_of_not_dvd N (p + 1) hN (hasse_not_dvd_pp1 p N hp hp17 hN hH)

/-- THE UNCONDITIONAL HASSE DUAL-COPRIMALITY WALL (for EVERY prime p >= 17)! -/
theorem hasse_dual_coprime (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) :
    Nat.Coprime N (p - 1) ∧ Nat.Coprime N (p + 1) :=
  ⟨hasse_coprime_pm1 p N hp hp17 hN hH, hasse_coprime_pp1 p N hp hp17 hN hH⟩

theorem p_sq_sub_one_factor (p : Nat) (hp : p ≥ 1) : p * p - 1 = (p - 1) * (p + 1) := by
  have h1 : (p - 1) * (p + 1) = (p - 1) * p + (p - 1) := by
    rw [Nat.mul_add, Nat.mul_one]
  have h2 : (p - 1) * p + p = p * p := by
    have : (p - 1 + 1) * p = p * p := by rw [Nat.sub_add_cancel hp]
    rw [Nat.add_mul, Nat.one_mul] at this
    exact this
  omega

theorem hasse_coprime_p_sq_sub_one (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) : Nat.Coprime N (p * p - 1) := by
  rw [p_sq_sub_one_factor p (by omega)]
  exact Nat.Coprime.mul_right (hasse_coprime_pm1 p N hp hp17 hN hH)
    (hasse_coprime_pp1 p N hp hp17 hN hH)

theorem hasse_no_embedding_deg_1_or_2 (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) :
    ¬ (N ∣ p - 1) ∧ ¬ (N ∣ p + 1) ∧ ¬ (N ∣ p * p - 1) := by
  refine ⟨hasse_not_dvd_pm1 p N hp hp17 hN hH, hasse_not_dvd_pp1 p N hp hp17 hN hH, ?_⟩
  intro hd
  have hc := hasse_coprime_p_sq_sub_one p N hp hp17 hN hH
  have hg : Nat.gcd N (p * p - 1) = N := Nat.gcd_eq_left hd
  unfold Nat.Coprime at hc
  have := hN.1
  omega

theorem hasse_no_common_prime_factor_pm1 (p N q : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (hq : IsPrimeNat q)
    (hqN : q ∣ N) (hqpm1 : q ∣ p - 1) : False := by
  have hc := hasse_coprime_pm1 p N hp hp17 hN hH
  have hgd : q ∣ Nat.gcd N (p - 1) := Nat.dvd_gcd hqN hqpm1
  rw [hc] at hgd
  have hle : q ≤ 1 := Nat.le_of_dvd (by omega) hgd
  have := hq.1
  omega

theorem hasse_no_common_prime_factor_pp1 (p N q : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (hq : IsPrimeNat q)
    (hqN : q ∣ N) (hqpp1 : q ∣ p + 1) : False := by
  have hc := hasse_coprime_pp1 p N hp hp17 hN hH
  have hgd : q ∣ Nat.gcd N (p + 1) := Nat.dvd_gcd hqN hqpp1
  rw [hc] at hgd
  have hle : q ≤ 1 := Nat.le_of_dvd (by omega) hgd
  have := hq.1
  omega

theorem hasse_N_gt_B_of_p_ge (B p N : Nat) (hp17 : p ≥ 17) (hpB : p ≥ 2 * B)
    (hH : HasseBound p N) : N > B := by
  have := hasse_implies_two_N_gt_p_add_one p N hp17 hH
  omega

theorem hasse_not_smooth_of_p_ge (B p N : Nat) (hp17 : p ≥ 17) (hpB : p ≥ 2 * B)
    (hN : IsPrimeNat N) (hH : HasseBound p N) : ¬ IsSmooth B N :=
  prime_not_smooth_self B N hN (hasse_N_gt_B_of_p_ge B p N hp17 hpB hH)

theorem hasse_not_19_smooth_of_ge_37 (p N : Nat) (hp37 : p ≥ 37)
    (hN : IsPrimeNat N) (hH : HasseBound p N) : ¬ IsSmooth 19 N := by
  have h2N := hasse_implies_two_N_gt_p_add_one p N (by omega) hH
  have hgt : N > 19 := by omega
  exact prime_not_smooth_self 19 N hN hgt

theorem hasse_pm1_smooth_does_not_imply_N_smooth (p N : Nat) (hp37 : p ≥ 37)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (_hpm1 : IsSmooth 19 (p - 1)) :
    ¬ IsSmooth 19 N :=
  hasse_not_19_smooth_of_ge_37 p N hp37 hN hH

theorem hasse_pp1_smooth_does_not_imply_N_smooth (p N : Nat) (hp37 : p ≥ 37)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (_hpp1 : IsSmooth 19 (p + 1)) :
    ¬ IsSmooth 19 N :=
  hasse_not_19_smooth_of_ge_37 p N hp37 hN hH

theorem hasse_quadratic_twist_also_dual_coprime (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hNt : IsPrimeNat (2 * (p + 1) - N)) (hH : HasseBound p N) (hle : N ≤ 2 * (p + 1)) :
    Nat.Coprime (2 * (p + 1) - N) (p - 1) ∧ Nat.Coprime (2 * (p + 1) - N) (p + 1) := by
  have hHt : HasseBound p (2 * (p + 1) - N) := by
    unfold HasseBound at hH ⊢
    have heq : ((2 * (p + 1) - N : Nat) : Int) - ((p : Int) + 1) =
        -((N : Int) - ((p : Int) + 1)) := by omega
    change (((2 * (p + 1) - N : Nat) : Int) - ((p : Int) + 1)) *
      (((2 * (p + 1) - N : Nat) : Int) - ((p : Int) + 1)) ≤ 4 * (p : Int)
    rw [heq, Int.neg_mul_neg]
    exact hH
  exact hasse_dual_coprime p (2 * (p + 1) - N) hp hp17 hNt hHt

/-- Exact tightness witness at p = 13, N = 7 proving p >= 17 is the SHARP prime threshold! -/
theorem p13_N7_hasse_bound : HasseBound 13 7 := by
  unfold HasseBound
  decide

theorem p13_N7_dvd_pp1 : 7 ∣ (13 + 1) := by
  exact ⟨2, rfl⟩

theorem p13_N7_not_coprime_pp1 : ¬ Nat.Coprime 7 (13 + 1) := by
  decide

theorem p13_fails_sixteen_mul_threshold : ¬ (16 * 13 < (13 + 1) * (13 + 1)) := by
  decide

theorem p17_smallest_odd_prime_passing_threshold :
    16 * 17 < (17 + 1) * (17 + 1) ∧ ¬ (16 * 13 < (13 + 1) * (13 + 1)) := by
  decide

-- ============================================================================
-- Section 4: Unconditional Homomorphism Vanishing Hom(E, F_p^*) = Hom(E, T_2) = {1}
-- ============================================================================

structure CyclicHom (N M : Nat) where
  f : Nat → Nat
  map_zero : f 0 % M = 0
  map_add : ∀ a b : Nat, f (a + b) % M = (f a + f b) % M
  map_order : f N % M = 0

theorem cyclicHom_map_mul (N M : Nat) (h : CyclicHom N M) (k : Nat) :
    h.f k % M = (k * h.f 1) % M := by
  induction k with
  | zero =>
    simpa using h.map_zero
  | succ k ih =>
    rw [show k + 1 = k + 1 from rfl, h.map_add k 1, Nat.add_mod, ih, ← Nat.add_mod]
    have : k * h.f 1 + h.f 1 = (k + 1) * h.f 1 := by
      rw [Nat.add_mul, Nat.one_mul]
    rw [this]

theorem cyclicHom_order_mul_dvd (N M : Nat) (h : CyclicHom N M) :
    M ∣ N * h.f 1 := by
  have hm := cyclicHom_map_mul N M h N
  rw [h.map_order] at hm
  exact Nat.dvd_of_mod_eq_zero hm.symm

/-- Fundamental Homomorphism Vanishing Theorem:
    if gcd(N, M) = 1, then EVERY group homomorphism Z/NZ -> Z/MZ is identically 0! -/
theorem cyclicHom_gen_trivial_of_coprime (N M : Nat) (hc : Nat.Coprime N M) (h : CyclicHom N M) :
    h.f 1 % M = 0 := by
  have hd : M ∣ N * h.f 1 := cyclicHom_order_mul_dvd N M h
  have hd1 : M ∣ h.f 1 := Nat.Coprime.dvd_of_dvd_mul_left hc.symm hd
  exact Nat.mod_eq_zero_of_dvd hd1

theorem cyclicHom_trivial_of_coprime (N M : Nat) (hc : Nat.Coprime N M) (h : CyclicHom N M)
    (k : Nat) : h.f k % M = 0 := by
  rw [cyclicHom_map_mul, Nat.mul_mod, cyclicHom_gen_trivial_of_coprime N M hc h]
  simp

theorem cyclicHom_constant_collision (N M : Nat) (hc : Nat.Coprime N M) (h : CyclicHom N M)
    (k1 k2 : Nat) : h.f k1 % M = h.f k2 % M := by
  rw [cyclicHom_trivial_of_coprime N M hc h k1, cyclicHom_trivial_of_coprime N M hc h k2]

theorem cyclicHom_all_eq_zero_img (N M : Nat) (hc : Nat.Coprime N M) (h : CyclicHom N M)
    (k : Nat) : h.f k % M = h.f 0 % M := by
  rw [cyclicHom_trivial_of_coprime N M hc h k, h.map_zero]

/-- Unconditional Hom(E(F_p), F_p^*) = {1} for EVERY prime-order E(F_p) with p >= 17! -/
theorem hom_ec_to_fpstar_trivial (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (h : CyclicHom N (p - 1)) (k : Nat) :
    h.f k % (p - 1) = 0 :=
  cyclicHom_trivial_of_coprime N (p - 1) (hasse_coprime_pm1 p N hp hp17 hN hH) h k

/-- Unconditional Hom(E(F_p), T_2(F_p)) = {1} for EVERY prime-order E(F_p) with p >= 17! -/
theorem hom_ec_to_t2_trivial (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (h : CyclicHom N (p + 1)) (k : Nat) :
    h.f k % (p + 1) = 0 :=
  cyclicHom_trivial_of_coprime N (p + 1) (hasse_coprime_pp1 p N hp hp17 hN hH) h k

/-- Unconditional Hom(E(F_p), F_{p^2}^*) = {1} for EVERY prime-order E(F_p) with p >= 17! -/
theorem hom_ec_to_fp2star_trivial (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (h : CyclicHom N (p * p - 1)) (k : Nat) :
    h.f k % (p * p - 1) = 0 :=
  cyclicHom_trivial_of_coprime N (p * p - 1) (hasse_coprime_p_sq_sub_one p N hp hp17 hN hH) h k

theorem hom_ec_to_fpstar_zero_leakage (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (h : CyclicHom N (p - 1)) (k1 k2 : Nat) :
    h.f k1 % (p - 1) = h.f k2 % (p - 1) :=
  cyclicHom_constant_collision N (p - 1) (hasse_coprime_pm1 p N hp hp17 hN hH) h k1 k2

theorem hom_ec_to_t2_zero_leakage (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (h : CyclicHom N (p + 1)) (k1 k2 : Nat) :
    h.f k1 % (p + 1) = h.f k2 % (p + 1) :=
  cyclicHom_constant_collision N (p + 1) (hasse_coprime_pp1 p N hp hp17 hN hH) h k1 k2

theorem hom_fpstar_to_ec_trivial (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (h : CyclicHom (p - 1) N) (k : Nat) :
    h.f k % N = 0 :=
  cyclicHom_trivial_of_coprime (p - 1) N (hasse_coprime_pm1 p N hp hp17 hN hH).symm h k

theorem hom_t2_to_ec_trivial (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (h : CyclicHom (p + 1) N) (k : Nat) :
    h.f k % N = 0 :=
  cyclicHom_trivial_of_coprime (p + 1) N (hasse_coprime_pp1 p N hp hp17 hN hH).symm h k

theorem hom_ec_to_fpstar_subgroup_trivial (p N d : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (hd : d ∣ p - 1) (h : CyclicHom N d) (k : Nat) :
    h.f k % d = 0 := by
  have hc : Nat.Coprime N d := Nat.Coprime.coprime_dvd_right hd (hasse_coprime_pm1 p N hp hp17 hN hH)
  exact cyclicHom_trivial_of_coprime N d hc h k

theorem hom_ec_to_t2_subgroup_trivial (p N d : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N) (hd : d ∣ p + 1) (h : CyclicHom N d) (k : Nat) :
    h.f k % d = 0 := by
  have hc : Nat.Coprime N d := Nat.Coprime.coprime_dvd_right hd (hasse_coprime_pp1 p N hp hp17 hN hH)
  exact cyclicHom_trivial_of_coprime N d hc h k

-- Abstract Multiplicative Monoid Order-Coprimality Cancellation (via Nat.Coprime)
structure SimpleMonoid (G : Type) where
  one : G
  mul : G → G → G
  mul_one : ∀ x, mul x one = x
  one_mul : ∀ x, mul one x = x
  mul_assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)

def mpow {G : Type} (M : SimpleMonoid G) (x : G) : Nat → G
  | 0 => M.one
  | n + 1 => M.mul (mpow M x n) x

theorem mpow_add {G : Type} (M : SimpleMonoid G) (x : G) (a b : Nat) :
    mpow M x (a + b) = M.mul (mpow M x a) (mpow M x b) := by
  induction b with
  | zero => simp [mpow, M.mul_one]
  | succ k ih =>
    have : a + (k + 1) = (a + k) + 1 := by omega
    rw [this, mpow, ih, mpow, M.mul_assoc]

theorem mpow_mul {G : Type} (M : SimpleMonoid G) (x : G) (a b : Nat) :
    mpow M x (a * b) = mpow M (mpow M x a) b := by
  induction b with
  | zero => simp [mpow]
  | succ k ih =>
    rw [Nat.mul_succ, mpow_add, ih, mpow]

theorem mpow_one_base {G : Type} (M : SimpleMonoid G) (n : Nat) :
    mpow M M.one n = M.one := by
  induction n with
  | zero => rfl
  | succ k ih => simp [mpow, ih, M.mul_one]

theorem mpow_eq_one_of_dvd {G : Type} (M : SimpleMonoid G) (x : G) (d n : Nat)
    (hd : d ∣ n) (hx : mpow M x d = M.one) : mpow M x n = M.one := by
  rcases hd with ⟨k, rfl⟩
  rw [mpow_mul, hx, mpow_one_base]

theorem mpow_eq_one_of_sub {G : Type} (M : SimpleMonoid G) (x : G) (a b : Nat)
    (hle : b ≤ a) (ha : mpow M x a = M.one) (hb : mpow M x b = M.one) :
    mpow M x (a - b) = M.one := by
  have heq : b + (a - b) = a := Nat.add_sub_of_le hle
  have h1 : mpow M x a = M.mul (mpow M x b) (mpow M x (a - b)) := by
    rw [← mpow_add, heq]
  rw [ha, hb, M.one_mul] at h1
  exact h1.symm

theorem mpow_gcd_eq_one {G : Type} (M : SimpleMonoid G) (x : G) :
    ∀ a b : Nat, mpow M x a = M.one → mpow M x b = M.one → mpow M x (Nat.gcd a b) = M.one := by
  refine nat_strong_ind (fun a ih => ?_)
  intro b ha hb
  match a with
  | 0 => simpa [Nat.gcd_zero_left] using hb
  | a' + 1 =>
    have hmod : mpow M x (b % (a' + 1)) = M.one := by
      have hdiv : (a' + 1) * (b / (a' + 1)) + b % (a' + 1) = b := Nat.div_add_mod b (a' + 1)
      have hq : mpow M x ((a' + 1) * (b / (a' + 1))) = M.one :=
        mpow_eq_one_of_dvd M x (a' + 1) _ (Nat.dvd_mul_right _ _) ha
      have hle : (a' + 1) * (b / (a' + 1)) ≤ b := by omega
      have hsub := mpow_eq_one_of_sub M x b ((a' + 1) * (b / (a' + 1))) hle hb hq
      have heq : b - (a' + 1) * (b / (a' + 1)) = b % (a' + 1) := by omega
      rw [heq] at hsub
      exact hsub
    have hlt : b % (a' + 1) < a' + 1 := Nat.mod_lt b (by omega)
    have hstep := ih (b % (a' + 1)) hlt (a' + 1) hmod ha
    rw [Nat.gcd_rec]
    exact hstep

/-- Multiplicative-group order-coprimality wall:
    if x^N = 1 and x^M = 1 with gcd(N, M) = 1, then x = 1! -/
theorem mpow_eq_one_of_coprime_orders {G : Type} (M : SimpleMonoid G) (x : G) (N K : Nat)
    (hc : Nat.Coprime N K) (hN : mpow M x N = M.one) (hK : mpow M x K = M.one) :
    x = M.one := by
  have hg := mpow_gcd_eq_one M x N K hN hK
  rw [hc] at hg
  simpa [mpow, M.one_mul] using hg

theorem mult_hom_image_trivial_fpstar {G : Type} (M : SimpleMonoid G) (p N : Nat) (y : G)
    (hp : IsPrimeNat p) (hp17 : p ≥ 17) (hN : IsPrimeNat N) (hH : HasseBound p N)
    (hyN : mpow M y N = M.one) (hypm1 : mpow M y (p - 1) = M.one) : y = M.one :=
  mpow_eq_one_of_coprime_orders M y N (p - 1) (hasse_coprime_pm1 p N hp hp17 hN hH) hyN hypm1

theorem mult_hom_image_trivial_t2 {G : Type} (M : SimpleMonoid G) (p N : Nat) (y : G)
    (hp : IsPrimeNat p) (hp17 : p ≥ 17) (hN : IsPrimeNat N) (hH : HasseBound p N)
    (hyN : mpow M y N = M.one) (hypp1 : mpow M y (p + 1) = M.one) : y = M.one :=
  mpow_eq_one_of_coprime_orders M y N (p + 1) (hasse_coprime_pp1 p N hp hp17 hN hH) hyN hypp1

-- ============================================================================
-- Section 5: Generic Prime-Order Omega(sqrt(N)) Wall vs Smooth Pohlig-Hellman
-- ============================================================================

theorem birthday_pairs_lt_sq (T : Nat) (hT : T ≥ 1) : T * (T - 1) < T * T := by
  have h1 : T * (T - 1) + T = T * T := by
    have : T * (T - 1 + 1) = T * T := by rw [Nat.sub_add_cancel hT]
    rw [Nat.mul_add, Nat.mul_one] at this
    exact this
  omega

theorem generic_birthday_below_half (T N : Nat) (hT : T ≥ 1) (hsq : T * T ≤ N) :
    T * (T - 1) < N :=
  Nat.lt_of_lt_of_le (birthday_pairs_lt_sq T hT) hsq

theorem generic_birthday_half_requires_sqrt (T N : Nat) (hprob : N ≤ T * (T - 1)) :
    N ≤ T * T := by
  have hle : T * (T - 1) ≤ T * T := Nat.mul_le_mul_left T (Nat.sub_le T 1)
  omega

theorem generic_negation_half_requires_sqrt_half (T N : Nat) (hprob : N ≤ 2 * (T * (T - 1))) :
    N ≤ 2 * (T * T) := by
  have hle : T * (T - 1) ≤ T * T := Nat.mul_le_mul_left T (Nat.sub_le T 1)
  omega

theorem am_gm_ecdlp_split (B M N : Nat) (hcov : N ≤ B * M) :
    4 * N ≤ (B + M) * (B + M) := by
  have h1 : 4 * (B * M) ≤ (B + M) * (B + M) := by
    rcases Nat.le_total M B with h | h
    · have hsub : (B + M) * (B + M) = (B - M) * (B - M) + 4 * (B * M) := by
        have hB : B = (B - M) + M := (Nat.sub_add_cancel h).symm
        have eq1 : B + M = (B - M) + 2 * M := by omega
        rw [eq1]
        simp only [Nat.add_mul, Nat.mul_add]
        have t1 : 4 * (B * M) = 4 * (((B - M) + M) * M) := by rw [← hB]
        rw [t1]
        simp only [Nat.add_mul, Nat.mul_add]
        have t2 : 2 * M * (B - M) = (B - M) * (2 * M) := Nat.mul_comm _ _
        have t3 : (B - M) * (2 * M) = 2 * ((B - M) * M) := by
          calc (B - M) * (2 * M) = ((B - M) * 2) * M := (Nat.mul_assoc _ _ _).symm
            _ = (2 * (B - M)) * M := by rw [Nat.mul_comm (B - M) 2]
            _ = 2 * ((B - M) * M) := Nat.mul_assoc _ _ _
        have t4 : 2 * M * (2 * M) = 4 * (M * M) := by
          calc 2 * M * (2 * M) = 2 * (M * 2) * M := by simp [Nat.mul_assoc]
            _ = 2 * (2 * M) * M := by rw [Nat.mul_comm M 2]
            _ = 2 * (2 * (M * M)) := by simp [Nat.mul_assoc]
            _ = (2 * 2) * (M * M) := (Nat.mul_assoc 2 2 (M * M)).symm
            _ = 4 * (M * M) := rfl
        omega
      omega
    · have hsub : (M + B) * (M + B) = (M - B) * (M - B) + 4 * (M * B) := by
        have hM : M = (M - B) + B := (Nat.sub_add_cancel h).symm
        have eq1 : M + B = (M - B) + 2 * B := by omega
        rw [eq1]
        simp only [Nat.add_mul, Nat.mul_add]
        have t1 : 4 * (M * B) = 4 * (((M - B) + B) * B) := by rw [← hM]
        rw [t1]
        simp only [Nat.add_mul, Nat.mul_add]
        have t2 : 2 * B * (M - B) = (M - B) * (2 * B) := Nat.mul_comm _ _
        have t3 : (M - B) * (2 * B) = 2 * ((M - B) * B) := by
          calc (M - B) * (2 * B) = ((M - B) * 2) * B := (Nat.mul_assoc _ _ _).symm
            _ = (2 * (M - B)) * B := by rw [Nat.mul_comm (M - B) 2]
            _ = 2 * ((M - B) * B) := Nat.mul_assoc _ _ _
        have t4 : 2 * B * (2 * B) = 4 * (B * B) := by
          calc 2 * B * (2 * B) = 2 * (B * 2) * B := by simp [Nat.mul_assoc]
            _ = 2 * (2 * B) * B := by rw [Nat.mul_comm B 2]
            _ = 2 * (2 * (B * B)) := by simp [Nat.mul_assoc]
            _ = (2 * 2) * (B * B) := (Nat.mul_assoc 2 2 (B * B)).symm
            _ = 4 * (B * B) := rfl
        omega
      rw [Nat.add_comm B M, Nat.mul_comm B M]
      omega
  have h2 : 4 * N ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 hcov
  omega

theorem prime_order_no_nontrivial_ph_split (N d : Nat) (hN : IsPrimeNat N) (hd : d ∣ N) :
    d = 1 ∨ d = N :=
  hN.2 d hd

theorem prime_order_max_prime_factor_eq_self (N : Nat) (hN : IsPrimeNat N) :
    ∀ d : Nat, d ∣ N → d > 1 → d = N := by
  intro d hd hgt
  rcases hN.2 d hd with h1 | hEq
  · omega
  · exact hEq

def phSmoothWork (factors : List (Nat × Nat)) : Nat :=
  factors.foldl (fun acc pe => acc + pe.2 * (pe.1 + 1)) 0

theorem phSmoothWork_nil : phSmoothWork [] = 0 := rfl

theorem phSmoothWork_singleton (q e : Nat) :
    phSmoothWork [(q, e)] = e * (q + 1) := by
  simp [phSmoothWork]

theorem phSmoothWork_prime_19_power (e : Nat) :
    phSmoothWork [(19, e)] = 20 * e := by
  simp [phSmoothWork]
  omega

theorem phSmoothWork_prime_2_power (e : Nat) :
    phSmoothWork [(2, e)] = 3 * e := by
  simp [phSmoothWork]
  omega

theorem ph_vs_generic_gap_2pow24 :
    phSmoothWork [(2, 24)] * 50 < 2 ^ 12 := by
  decide

theorem ph_vs_generic_gap_2pow30 :
    phSmoothWork [(2, 30)] * 300 < 2 ^ 15 := by
  decide

theorem ph_vs_generic_gap_2pow64 :
    phSmoothWork [(2, 64)] * 10000000 < 2 ^ 32 := by
  decide

theorem hasse_lower_bound_sec_bits (p N k : Nat) (hp17 : p ≥ 17) (hH : HasseBound p N)
    (hp2 : p ≥ 2 ^ (2 * k + 1)) : 2 * N > 2 ^ (2 * k + 1) := by
  have := hasse_implies_two_N_gt_p_add_one p N hp17 hH
  omega

theorem hasse_sqrt_wall_bits (p N k : Nat) (hp17 : p ≥ 17) (hH : HasseBound p N)
    (hp2 : p ≥ 2 ^ (2 * k + 1)) : N > 2 ^ (2 * k) := by
  have h := hasse_lower_bound_sec_bits p N k hp17 hH hp2
  have hpow : 2 ^ (2 * k + 1) = 2 * 2 ^ (2 * k) := by
    rw [Nat.pow_succ, Nat.mul_comm]
  omega

theorem hasse_generic_work_lower_2k (p N T k : Nat) (hp17 : p ≥ 17) (hH : HasseBound p N)
    (hp2 : p ≥ 2 ^ (2 * k + 1)) (hT : T ≤ 2 ^ k) : T * T < N := by
  have hN := hasse_sqrt_wall_bits p N k hp17 hH hp2
  have hsq : T * T ≤ 2 ^ k * 2 ^ k := Nat.mul_le_mul hT hT
  have hpow : 2 ^ k * 2 ^ k = 2 ^ (2 * k) := by
    rw [← Nat.pow_add, show k + k = 2 * k by omega]
  omega

-- ============================================================================
-- Section 6: Concrete Cryptographic Certifications (secp256k1 & NTT/Mersenne)
-- ============================================================================

def secp256k1_p : Nat := 2 ^ 256 - 2 ^ 32 - 977
def secp256k1_n : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

theorem secp256k1_p_ge_17 : secp256k1_p ≥ 17 := by
  unfold secp256k1_p
  omega

theorem secp256k1_p_odd : secp256k1_p % 2 = 1 := by
  decide

theorem secp256k1_n_odd : secp256k1_n % 2 = 1 := by
  decide

theorem secp256k1_hasse_bound : HasseBound secp256k1_p secp256k1_n := by
  unfold HasseBound secp256k1_p secp256k1_n
  decide

theorem secp256k1_two_n_gt_p_add_one : 2 * secp256k1_n > secp256k1_p + 1 :=
  hasse_implies_two_N_gt_p_add_one secp256k1_p secp256k1_n secp256k1_p_ge_17 secp256k1_hasse_bound

theorem secp256k1_coprime_pm1 : Nat.Coprime secp256k1_n (secp256k1_p - 1) := by
  decide

theorem secp256k1_coprime_pp1 : Nat.Coprime secp256k1_n (secp256k1_p + 1) := by
  decide

theorem secp256k1_dual_coprime :
    Nat.Coprime secp256k1_n (secp256k1_p - 1) ∧ Nat.Coprime secp256k1_n (secp256k1_p + 1) :=
  ⟨secp256k1_coprime_pm1, secp256k1_coprime_pp1⟩

theorem secp256k1_coprime_p_sq_sub_one :
    Nat.Coprime secp256k1_n (secp256k1_p * secp256k1_p - 1) := by
  rw [p_sq_sub_one_factor secp256k1_p (by have := secp256k1_p_ge_17; omega)]
  exact Nat.Coprime.mul_right secp256k1_coprime_pm1 secp256k1_coprime_pp1

theorem secp256k1_hom_to_fpstar_trivial (h : CyclicHom secp256k1_n (secp256k1_p - 1)) (k : Nat) :
    h.f k % (secp256k1_p - 1) = 0 :=
  cyclicHom_trivial_of_coprime secp256k1_n (secp256k1_p - 1) secp256k1_coprime_pm1 h k

theorem secp256k1_hom_to_t2_trivial (h : CyclicHom secp256k1_n (secp256k1_p + 1)) (k : Nat) :
    h.f k % (secp256k1_p + 1) = 0 :=
  cyclicHom_trivial_of_coprime secp256k1_n (secp256k1_p + 1) secp256k1_coprime_pp1 h k

theorem secp256k1_hom_to_fp2star_trivial
    (h : CyclicHom secp256k1_n (secp256k1_p * secp256k1_p - 1)) (k : Nat) :
    h.f k % (secp256k1_p * secp256k1_p - 1) = 0 :=
  cyclicHom_trivial_of_coprime secp256k1_n (secp256k1_p * secp256k1_p - 1)
    secp256k1_coprime_p_sq_sub_one h k

theorem secp256k1_n_gt_2pow255 : secp256k1_n > 2 ^ 255 := by
  unfold secp256k1_n
  omega

theorem secp256k1_sqrt_security_127 (T : Nat) (hT : T ≤ 2 ^ 127) :
    2 * (T * T) < secp256k1_n := by
  have h1 : T * T ≤ 2 ^ 127 * 2 ^ 127 := Nat.mul_le_mul hT hT
  have h2 : 2 * (2 ^ 127 * 2 ^ 127) = 2 ^ 255 := by omega
  have h3 := secp256k1_n_gt_2pow255
  omega

-- Concrete ZK / NTT Smooth-Prime Wall Certifications
def babyBear_p : Nat := 15 * 2 ^ 27 + 1
def goldilocks_p : Nat := 2 ^ 64 - 2 ^ 32 + 1
def mersenne31_p : Nat := 2 ^ 31 - 1
def mersenne127_p : Nat := 2 ^ 127 - 1

theorem babyBear_pm1_factorization : babyBear_p - 1 = 3 * 5 * 2 ^ 27 := by
  decide

theorem babyBear_p_ge_37 : babyBear_p ≥ 37 := by
  decide

theorem babyBear_prime_ec_wall (N : Nat) (hbb : IsPrimeNat babyBear_p)
    (hN : IsPrimeNat N) (hH : HasseBound babyBear_p N) :
    Nat.Coprime N (babyBear_p - 1) ∧ Nat.Coprime N (babyBear_p + 1) ∧ ¬ IsSmooth 19 N :=
  ⟨hasse_coprime_pm1 babyBear_p N hbb (by have := babyBear_p_ge_37; omega) hN hH,
   hasse_coprime_pp1 babyBear_p N hbb (by have := babyBear_p_ge_37; omega) hN hH,
   hasse_not_19_smooth_of_ge_37 babyBear_p N babyBear_p_ge_37 hN hH⟩

theorem goldilocks_p_ge_37 : goldilocks_p ≥ 37 := by
  decide

theorem goldilocks_prime_ec_wall (N : Nat) (hgl : IsPrimeNat goldilocks_p)
    (hN : IsPrimeNat N) (hH : HasseBound goldilocks_p N) :
    Nat.Coprime N (goldilocks_p - 1) ∧ Nat.Coprime N (goldilocks_p + 1) ∧ ¬ IsSmooth 19 N :=
  ⟨hasse_coprime_pm1 goldilocks_p N hgl (by have := goldilocks_p_ge_37; omega) hN hH,
   hasse_coprime_pp1 goldilocks_p N hgl (by have := goldilocks_p_ge_37; omega) hN hH,
   hasse_not_19_smooth_of_ge_37 goldilocks_p N goldilocks_p_ge_37 hN hH⟩

theorem mersenne31_pp1_pow2 : mersenne31_p + 1 = 2 ^ 31 := by
  decide

theorem mersenne31_p_ge_37 : mersenne31_p ≥ 37 := by
  decide

theorem mersenne31_prime_ec_wall (N : Nat) (hm31 : IsPrimeNat mersenne31_p)
    (hN : IsPrimeNat N) (hH : HasseBound mersenne31_p N) :
    Nat.Coprime N (mersenne31_p - 1) ∧ Nat.Coprime N (mersenne31_p + 1) ∧ ¬ IsSmooth 19 N :=
  ⟨hasse_coprime_pm1 mersenne31_p N hm31 (by have := mersenne31_p_ge_37; omega) hN hH,
   hasse_coprime_pp1 mersenne31_p N hm31 (by have := mersenne31_p_ge_37; omega) hN hH,
   hasse_not_19_smooth_of_ge_37 mersenne31_p N mersenne31_p_ge_37 hN hH⟩

theorem mersenne127_pp1_pow2 : mersenne127_p + 1 = 2 ^ 127 := by
  unfold mersenne127_p
  omega

theorem mersenne127_p_ge_37 : mersenne127_p ≥ 37 := by
  unfold mersenne127_p
  omega

theorem mersenne127_prime_ec_wall (N : Nat) (hm127 : IsPrimeNat mersenne127_p)
    (hN : IsPrimeNat N) (hH : HasseBound mersenne127_p N) :
    Nat.Coprime N (mersenne127_p - 1) ∧ Nat.Coprime N (mersenne127_p + 1) ∧ ¬ IsSmooth 19 N :=
  ⟨hasse_coprime_pm1 mersenne127_p N hm127 (by have := mersenne127_p_ge_37; omega) hN hH,
   hasse_coprime_pp1 mersenne127_p N hm127 (by have := mersenne127_p_ge_37; omega) hN hH,
   hasse_not_19_smooth_of_ge_37 mersenne127_p N mersenne127_p_ge_37 hN hH⟩

theorem mersenne127_hom_t2_trivial (N : Nat) (hm127 : IsPrimeNat mersenne127_p)
    (hN : IsPrimeNat N) (hH : HasseBound mersenne127_p N)
    (h : CyclicHom N (mersenne127_p + 1)) (k : Nat) :
    h.f k % (mersenne127_p + 1) = 0 :=
  hom_ec_to_t2_trivial mersenne127_p N hm127 (by have := mersenne127_p_ge_37; omega) hN hH h k

theorem babyBear_hom_fpstar_trivial (N : Nat) (hbb : IsPrimeNat babyBear_p)
    (hN : IsPrimeNat N) (hH : HasseBound babyBear_p N)
    (h : CyclicHom N (babyBear_p - 1)) (k : Nat) :
    h.f k % (babyBear_p - 1) = 0 :=
  hom_ec_to_fpstar_trivial babyBear_p N hbb (by have := babyBear_p_ge_37; omega) hN hH h k

-- ============================================================================
-- Section 7: Combined Master Dual-Smoothness EC Independence Wall Theorems
-- ============================================================================

theorem master_dual_smoothness_ec_wall (p N : Nat) (hp : IsPrimeNat p) (hp37 : p ≥ 37)
    (hN : IsPrimeNat N) (hH : HasseBound p N) :
    2 * N > p + 1 ∧
    Nat.Coprime N (p - 1) ∧
    Nat.Coprime N (p + 1) ∧
    Nat.Coprime N (p * p - 1) ∧
    ¬ IsSmooth 19 N :=
  ⟨hasse_implies_two_N_gt_p_add_one p N (by omega) hH,
   hasse_coprime_pm1 p N hp (by omega) hN hH,
   hasse_coprime_pp1 p N hp (by omega) hN hH,
   hasse_coprime_p_sq_sub_one p N hp (by omega) hN hH,
   hasse_not_19_smooth_of_ge_37 p N hp37 hN hH⟩

theorem master_hom_vanishing_both_groups (p N : Nat) (hp : IsPrimeNat p) (hp17 : p ≥ 17)
    (hN : IsPrimeNat N) (hH : HasseBound p N)
    (h1 : CyclicHom N (p - 1)) (h2 : CyclicHom N (p + 1)) (k : Nat) :
    h1.f k % (p - 1) = 0 ∧ h2.f k % (p + 1) = 0 :=
  ⟨hom_ec_to_fpstar_trivial p N hp hp17 hN hH h1 k,
   hom_ec_to_t2_trivial p N hp hp17 hN hH h2 k⟩

theorem master_pm1_vs_ec_decoupling (a p q E N : Nat)
    (hp : IsPrimeNat p) (hp37 : p ≥ 37) (hq : IsPrimeNat q)
    (ha : a ≥ 1) (hfermat : a ^ (p - 1) % p = 1 % p) (hdvd : (p - 1) ∣ E)
    (hq_not : ¬ (q ∣ (a ^ E - 1)))
    (hN : IsPrimeNat N) (hH : HasseBound p N) :
    Nat.gcd (a ^ E - 1) (p * q) = p ∧ Nat.Coprime N (p - 1) ∧ ¬ IsSmooth 19 N :=
  ⟨pollard_pm1_exact_factor_split a p q E hp hq ha hfermat hdvd hq_not,
   hasse_coprime_pm1 p N hp (by omega) hN hH,
   hasse_not_19_smooth_of_ge_37 p N hp37 hN hH⟩

theorem master_pp1_vs_ec_decoupling (P : Int) (p q E N : Nat)
    (hp : IsPrimeNat p) (hp37 : p ≥ 37) (hq : IsPrimeNat q)
    (hstep : lucasV P (p + 1) % Int.ofNat p = 2 % Int.ofNat p)
    (hdvd : (p + 1) ∣ E) (hq_not : ¬ (q ∣ Int.natAbs (lucasV P E - 2)))
    (hN : IsPrimeNat N) (hH : HasseBound p N) :
    Nat.gcd (Int.natAbs (lucasV P E - 2)) (p * q) = p ∧ Nat.Coprime N (p + 1) ∧ ¬ IsSmooth 19 N :=
  ⟨williams_pp1_exact_factor_split P p q E hq hstep hdvd hq_not,
   hasse_coprime_pp1 p N hp (by omega) hN hH,
   hasse_not_19_smooth_of_ge_37 p N hp37 hN hH⟩

end PollardPm1WilliamsPp1SmoothnessWall
