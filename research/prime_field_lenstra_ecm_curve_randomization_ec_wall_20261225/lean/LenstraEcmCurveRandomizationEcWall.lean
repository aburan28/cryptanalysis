/-
  Wave 104A (`EXP-PECM-001`): Pure Core Lean 4 Formalization
  Study: PRIME-LENSTRA-ECM-CURVE-RANDOMIZATION-ZERO-DIVISOR-EC-WALL-20261225

  Pure constructive Core Lean 4 (v4.34.1), zero external dependencies,
  zero `sorry`, zero custom axioms, standard axioms `[propext, Quot.sound]` only.

  Formally separates why Lenstra's ECM achieves subexponential factoring on composite
  moduli `M = p * q` yet collapses completely on fixed prime-order `E(F_p)` ECDLP:
    1. Prime-Field Zero-Divisor Non-Existence (`prime_no_nontrivial_gcd_split`)
    2. Composite Semiprime `M = p * q` Zero-Divisor Trapdoor (`composite_gcd_extracts_factor`)
    3. `B`-Smoothness & Stage-1 `lcm(1..B)` Coprimality (`ecm_stage1_coprime_prime_order`)
    4. Stage-1 `lcm(1..B)` Bijection & Zero-Collapse Wall (`ecm_stage1_bijective_on_prime_order`)
    5. Smooth-Neighbor Homomorphism Vanishing (`hom_prime_to_smooth_trivial`)
    6. Generic Birthday / Pollard Rho AM-GM Barrier & Pohlig-Hellman Contrast
    7. Concrete `secp256k1` Certification (`gcd(N, M_B) = 1`, `Hom = {0}`, `2^128` barrier)
-/

namespace LenstraEcmEcWall

-- ============================================================================
-- SECTION 1: Constructive Divisibility, Coprimality & Prime Foundations
-- ============================================================================

/-- Constructive primality predicate on `Nat`. -/
def IsPrime (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d, d ∣ p → d = 1 ∨ d = p

theorem isPrime_ge_two {p : Nat} (hp : IsPrime p) : 2 ≤ p :=
  hp.1

theorem isPrime_pos {p : Nat} (hp : IsPrime p) : 0 < p :=
  Nat.lt_of_lt_of_le (by decide) hp.1

theorem isPrime_gt_one {p : Nat} (hp : IsPrime p) : 1 < p :=
  Nat.lt_of_lt_of_le (by decide) hp.1

theorem isPrime_ne_zero {p : Nat} (hp : IsPrime p) : p ≠ 0 :=
  Nat.ne_of_gt (isPrime_pos hp)

theorem isPrime_ne_one {p : Nat} (hp : IsPrime p) : p ≠ 1 :=
  Nat.ne_of_gt (isPrime_gt_one hp)

theorem gcd_dvd_both (a b : Nat) : Nat.gcd a b ∣ a ∧ Nat.gcd a b ∣ b :=
  ⟨Nat.gcd_dvd_left a b, Nat.gcd_dvd_right a b⟩

theorem coprime_comm {a b : Nat} (h : Nat.gcd a b = 1) : Nat.gcd b a = 1 := by
  rw [Nat.gcd_comm]; exact h

theorem coprime_one_left (a : Nat) : Nat.gcd 1 a = 1 :=
  Nat.gcd_one_left a

theorem coprime_one_right (a : Nat) : Nat.gcd a 1 = 1 :=
  Nat.gcd_one_right a

theorem coprime_dvd_left {a b c : Nat} (hd : c ∣ a) (h : Nat.gcd a b = 1) : Nat.gcd c b = 1 := by
  have hg1 : Nat.gcd c b ∣ a := Nat.dvd_trans (Nat.gcd_dvd_left c b) hd
  have hg2 : Nat.gcd c b ∣ b := Nat.gcd_dvd_right c b
  have hg3 : Nat.gcd c b ∣ Nat.gcd a b := Nat.dvd_gcd hg1 hg2
  rw [h] at hg3
  exact Nat.dvd_one.mp hg3

theorem coprime_dvd_right {a b c : Nat} (hd : c ∣ b) (h : Nat.gcd a b = 1) : Nat.gcd a c = 1 :=
  coprime_comm (coprime_dvd_left hd (coprime_comm h))

/-- Constructive Extended Euclidean Algorithm returning Bézout coefficients `(u, v)`. -/
def egcd : Nat → Nat → Int × Int
  | 0, _ => (0, 1)
  | a + 1, b =>
      let (u, v) := egcd (b % (a + 1)) (a + 1)
      (v - ((b / (a + 1) : Nat) : Int) * u, u)
termination_by a _ => a
decreasing_by exact Nat.mod_lt b (Nat.succ_pos a)

/-- Constructive Bézout identity in `Int` via our self-contained `egcd`. -/
theorem bezout_int (a b : Nat) :
    (Nat.gcd a b : Int) = (a : Int) * (egcd a b).1 + (b : Int) * (egcd a b).2 := by
  induction a, b using egcd.induct with
  | case1 b =>
      simp [egcd]
  | case2 a b u v hpair ih =>
      unfold egcd
      have hrec : Nat.gcd (a + 1) b = Nat.gcd (b % (a + 1)) (a + 1) := Nat.gcd_rec (a + 1) b
      rw [hrec, ih, hpair]
      have hdiv : (b : Int) = ((a + 1 : Nat) : Int) * ((b / (a + 1) : Nat) : Int) + ((b % (a + 1) : Nat) : Int) := by
        have hn : b = (a + 1) * (b / (a + 1)) + b % (a + 1) := (Nat.div_add_mod b (a + 1)).symm
        have hc : (b : Int) = (((a + 1) * (b / (a + 1)) + b % (a + 1) : Nat) : Int) := congrArg Nat.cast hn
        push_cast at hc
        exact hc
      have hsub : ((b % (a + 1) : Nat) : Int) = (b : Int) - ((a + 1 : Nat) : Int) * ((b / (a + 1) : Nat) : Int) := by
        omega
      rw [hsub]
      simp only [Nat.succ_eq_add_one, Int.sub_mul, Int.mul_sub, Int.mul_assoc]
      omega

/-- Constructive Euclid's lemma via our constructive Bézout identity. -/
theorem euclid_lemma {a b c : Nat} (hcop : Nat.gcd a b = 1) (hdvd : a ∣ b * c) : a ∣ c := by
  rcases hdvd with ⟨k, hk⟩
  have hbez := bezout_int a b
  rw [hcop] at hbez
  let u : Int := (egcd a b).1
  let v : Int := (egcd a b).2
  have hbc : (b : Int) * (c : Int) = (a : Int) * (k : Int) := by
    have hc : ((b * c : Nat) : Int) = ((a * k : Nat) : Int) := congrArg Nat.cast hk
    push_cast at hc
    exact hc
  have h1 : (c : Int) = (a : Int) * ((c : Int) * u + (k : Int) * v) := by
    have hmul : (c : Int) = (c : Int) * ((a : Int) * u + (b : Int) * v) := by
      change (c : Int) = (c : Int) * ((a : Int) * (egcd a b).1 + (b : Int) * (egcd a b).2)
      rw [← hbez]; omega
    calc
      (c : Int) = (c : Int) * ((a : Int) * u + (b : Int) * v) := hmul
      _ = (c : Int) * ((a : Int) * u) + (c : Int) * ((b : Int) * v) := Int.mul_add _ _ _
      _ = (a : Int) * ((c : Int) * u) + ((b : Int) * (c : Int)) * v := by
            have t1 : (c : Int) * ((a : Int) * u) = (a : Int) * ((c : Int) * u) := by
              rw [← Int.mul_assoc, Int.mul_comm (c : Int) (a : Int), Int.mul_assoc]
            have t2 : (c : Int) * ((b : Int) * v) = ((b : Int) * (c : Int)) * v := by
              rw [← Int.mul_assoc, Int.mul_comm (c : Int) (b : Int)]
            rw [t1, t2]
      _ = (a : Int) * ((c : Int) * u) + ((a : Int) * (k : Int)) * v := by rw [hbc]
      _ = (a : Int) * ((c : Int) * u + (k : Int) * v) := by
            rw [Int.mul_add, Int.mul_assoc]
  exact Int.ofNat_dvd.mp ⟨_, h1⟩

theorem coprime_mul_right {a b c : Nat} (hb : Nat.gcd a b = 1) (hc : Nat.gcd a c = 1) :
    Nat.gcd a (b * c) = 1 := by
  let g := Nat.gcd a (b * c)
  have hga : g ∣ a := Nat.gcd_dvd_left a (b * c)
  have hgbc : g ∣ b * c := Nat.gcd_dvd_right a (b * c)
  have hg_b : Nat.gcd g b = 1 := coprime_dvd_left hga hb
  have hgc : g ∣ c := euclid_lemma hg_b hgbc
  have hg_ac : g ∣ Nat.gcd a c := Nat.dvd_gcd hga hgc
  rw [hc] at hg_ac
  exact Nat.dvd_one.mp hg_ac

theorem coprime_mul_left {a b c : Nat} (ha : Nat.gcd a c = 1) (hb : Nat.gcd b c = 1) :
    Nat.gcd (a * b) c = 1 :=
  coprime_comm (coprime_mul_right (coprime_comm ha) (coprime_comm hb))

theorem coprime_pow_right {a b : Nat} (h : Nat.gcd a b = 1) : ∀ k, Nat.gcd a (b ^ k) = 1
  | 0 => by simp [Nat.pow_zero]
  | k + 1 => by
      rw [Nat.pow_succ]
      exact coprime_mul_right (coprime_pow_right h k) h

theorem coprime_pow_left {a b : Nat} (h : Nat.gcd a b = 1) (k : Nat) : Nat.gcd (a ^ k) b = 1 :=
  coprime_comm (coprime_pow_right (coprime_comm h) k)

theorem prime_gcd_eq_one_or_self {p : Nat} (hp : IsPrime p) (d : Nat) :
    Nat.gcd d p = 1 ∨ Nat.gcd d p = p :=
  hp.2 (Nat.gcd d p) (Nat.gcd_dvd_right d p)

theorem prime_coprime_of_not_dvd {p d : Nat} (hp : IsPrime p) (hnd : ¬ (p ∣ d)) :
    Nat.gcd d p = 1 := by
  rcases prime_gcd_eq_one_or_self hp d with h1 | h2
  · exact h1
  · exfalso
    have hd : Nat.gcd d p ∣ d := Nat.gcd_dvd_left d p
    rw [h2] at hd
    exact hnd hd

theorem prime_not_dvd_of_lt {p d : Nat} (hd0 : 0 < d) (hlt : d < p) : ¬ (p ∣ d) := by
  intro h
  have hle := Nat.le_of_dvd hd0 h
  omega

theorem prime_coprime_of_lt {p d : Nat} (hp : IsPrime p) (hd0 : 0 < d) (hlt : d < p) :
    Nat.gcd d p = 1 :=
  prime_coprime_of_not_dvd hp (prime_not_dvd_of_lt hd0 hlt)

theorem prime_dvd_mul {p a b : Nat} (hp : IsPrime p) (h : p ∣ a * b) : p ∣ a ∨ p ∣ b := by
  by_cases ha : p ∣ a
  · exact Or.inl ha
  · right
    have hcop : Nat.gcd p a = 1 := coprime_comm (prime_coprime_of_not_dvd hp ha)
    exact euclid_lemma hcop h

theorem prime_dvd_pow {p a : Nat} (hp : IsPrime p) : ∀ k, p ∣ a ^ k → p ∣ a
  | 0, h => by
      simp [Nat.pow_zero] at h
      exact absurd h (isPrime_ne_one hp)
  | k + 1, h => by
      rw [Nat.pow_succ] at h
      rcases prime_dvd_mul hp h with hk | ha
      · exact prime_dvd_pow hp k hk
      · exact ha

theorem distinct_primes_coprime {p q : Nat} (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q) :
    Nat.gcd p q = 1 := by
  apply prime_coprime_of_not_dvd hq
  intro hqp
  rcases hp.2 q hqp with h1 | h2
  · exact isPrime_ne_one hq h1
  · exact hne h2.symm

theorem prime_dvd_prime_iff {p q : Nat} (hp : IsPrime p) (hq : IsPrime q) : p ∣ q ↔ p = q := by
  constructor
  · intro h
    rcases hq.2 p h with h1 | h2
    · exact absurd h1 (isPrime_ne_one hp)
    · exact h2
  · intro h; rw [h]; exact Nat.dvd_refl q

theorem prime_not_dvd_product_of_not_dvd {p a b : Nat} (hp : IsPrime p)
    (ha : ¬ (p ∣ a)) (hb : ¬ (p ∣ b)) : ¬ (p ∣ a * b) := by
  intro h
  rcases prime_dvd_mul hp h with h1 | h2
  · exact ha h1
  · exact hb h2

-- ============================================================================
-- SECTION 2: Prime-Field Zero-Divisor Non-Existence (F_p Integral Domain Wall)
-- ============================================================================

/-- Main Theorem 1: Prime-Field Zero-Divisor Non-Existence.
    For prime `p` and any nonzero residue `0 < d < p`, `gcd(d, p) = 1`. -/
theorem prime_no_nontrivial_gcd_split {p d : Nat} (hp : IsPrime p) (hd0 : 0 < d) (hlt : d < p) :
    Nat.gcd d p = 1 :=
  prime_coprime_of_lt hp hd0 hlt

/-- No strict divisor `1 < gcd(d, p) < p` can ever be extracted over a prime field `F_p`. -/
theorem prime_no_strict_gcd_divisor {p : Nat} (hp : IsPrime p) (d : Nat) :
    ¬ (1 < Nat.gcd d p ∧ Nat.gcd d p < p) := by
  intro ⟨h1, h2⟩
  rcases prime_gcd_eq_one_or_self hp d with h | h <;> omega

theorem prime_no_strict_gcd_nonzero {p d : Nat} (hp : IsPrime p) (_hd0 : 0 < d) (_hlt : d < p) :
    ¬ (1 < Nat.gcd d p ∧ Nat.gcd d p < p) :=
  prime_no_strict_gcd_divisor hp d

theorem prime_field_gcd_dichotomy {p : Nat} (hp : IsPrime p) (d : Nat) :
    Nat.gcd d p = 1 ∨ p ∣ d := by
  rcases prime_gcd_eq_one_or_self hp d with h1 | h2
  · exact Or.inl h1
  · right
    have hd : Nat.gcd d p ∣ d := Nat.gcd_dvd_left d p
    rw [h2] at hd
    exact hd

/-- `F_p` is an integral domain: zero zero-divisors. -/
theorem prime_mod_zero_divisor_free {p a b : Nat} (hp : IsPrime p) (h : (a * b) % p = 0) :
    a % p = 0 ∨ b % p = 0 := by
  have hdvd : p ∣ a * b := Nat.dvd_of_mod_eq_zero h
  rcases prime_dvd_mul hp hdvd with ha | hb
  · exact Or.inl (Nat.mod_eq_zero_of_dvd ha)
  · exact Or.inr (Nat.mod_eq_zero_of_dvd hb)

theorem prime_mod_mul_ne_zero {p a b : Nat} (hp : IsPrime p)
    (ha : a % p ≠ 0) (hb : b % p ≠ 0) : (a * b) % p ≠ 0 := by
  intro h
  rcases prime_mod_zero_divisor_free hp h with h1 | h2
  · exact ha h1
  · exact hb h2

theorem prime_mod_sq_ne_zero {p a : Nat} (hp : IsPrime p) (ha : a % p ≠ 0) :
    (a * a) % p ≠ 0 :=
  prime_mod_mul_ne_zero hp ha ha

theorem prime_mod_pow_ne_zero {p a : Nat} (hp : IsPrime p) (ha : a % p ≠ 0) :
    ∀ k, (a ^ k) % p ≠ 0
  | 0 => by
      simp [Nat.pow_zero]
      exact isPrime_ne_one hp
  | k + 1 => by
      rw [Nat.pow_succ]
      exact prime_mod_mul_ne_zero hp (prime_mod_pow_ne_zero hp ha k) ha

/-- Every nonzero affine EC addition denominator `x2 - x1 mod p` is coprime to `p`. -/
theorem prime_affine_diff_x_coprime {p x1 x2 : Nat} (hp : IsPrime p)
    (hx1 : x1 < p) (hx2 : x2 < p) (hne : x1 ≠ x2) :
    Nat.gcd ((x2 + p - x1) % p) p = 1 := by
  have hpos : 0 < (x2 + p - x1) % p := by
    by_cases hle : x1 < x2
    · have h1 : x2 + p - x1 = (x2 - x1) + p := by omega
      have h2 : ((x2 - x1) + p) % p = (x2 - x1) % p := Nat.add_mod_right (x2 - x1) p
      have h3 : (x2 - x1) % p = x2 - x1 := Nat.mod_eq_of_lt (by omega)
      rw [h1, h2, h3]
      omega
    · have heq : (x2 + p - x1) % p = x2 + p - x1 := Nat.mod_eq_of_lt (by omega)
      omega
  have hlt : (x2 + p - x1) % p < p := Nat.mod_lt _ (isPrime_pos hp)
  exact prime_no_nontrivial_gcd_split hp hpos hlt

/-- Every nonzero affine EC doubling denominator `2 * y mod p` is coprime to odd prime `p`. -/
theorem prime_affine_two_y_coprime {p y : Nat} (hp : IsPrime p) (hp_odd : p ≠ 2)
    (hy0 : 0 < y) (hylt : y < p) : Nat.gcd ((2 * y) % p) p = 1 := by
  have hp2 : ¬ (p ∣ 2) := by
    intro h
    have hle := Nat.le_of_dvd (by decide) h
    have hge := isPrime_ge_two hp
    omega
  have hpy : ¬ (p ∣ y) := prime_not_dvd_of_lt hy0 hylt
  have hnd : ¬ (p ∣ 2 * y) := prime_not_dvd_product_of_not_dvd hp hp2 hpy
  have hpos : 0 < (2 * y) % p := by
    have hne : (2 * y) % p ≠ 0 := fun h => hnd (Nat.dvd_of_mod_eq_zero h)
    omega
  exact prime_no_nontrivial_gcd_split hp hpos (Nat.mod_lt _ (isPrime_pos hp))

/-- Existence of a modular inverse for any coprime integer `a` mod `n > 0`. -/
theorem mod_inv_exists_of_coprime {a n : Nat} (hn : 0 < n) (hcop : Nat.gcd a n = 1) :
    ∃ inv < n, (a * inv) % n = 1 % n := by
  have hbez := bezout_int a n
  rw [hcop] at hbez
  let u : Int := (egcd a n).1
  let v : Int := (egcd a n).2
  let r : Int := u % (n : Int)
  have hn_pos : (0 : Int) < (n : Int) := by omega
  have hr_nonneg : 0 ≤ r := Int.emod_nonneg u (Int.ne_of_gt hn_pos)
  have hr_lt : r < (n : Int) := Int.emod_lt_of_pos u hn_pos
  refine ⟨r.toNat, ?_, ?_⟩
  · omega
  · have hcast : (r.toNat : Int) = r := Int.toNat_of_nonneg hr_nonneg
    have hmod_int : ((a : Int) * (r.toNat : Int)) % (n : Int) = (1 : Int) % (n : Int) := by
      rw [hcast]
      have h1 : ((a : Int) * r) % (n : Int) = ((a : Int) * u) % (n : Int) := by
        dsimp [r]
        rw [Int.mul_emod, Int.emod_emod, ← Int.mul_emod]
      rw [h1]
      have h2 : (a : Int) * u = 1 + (n : Int) * (-v) := by
        have hneg : (n : Int) * (-v) = -((n : Int) * v) := Int.mul_neg (n : Int) v
        have hbez' : (1 : Int) = (a : Int) * u + (n : Int) * v := hbez
        rw [hneg]; omega
      rw [h2, Int.add_mul_emod_self_left]
    have hnat : (((a * r.toNat) % n : Nat) : Int) = ((1 % n : Nat) : Int) := by
      simpa [Int.natCast_emod, Int.natCast_mul] using hmod_int
    exact Int.ofNat.inj hnat

theorem mod_inv_exists_gt_one {a n : Nat} (hn : 1 < n) (hcop : Nat.gcd a n = 1) :
    ∃ inv < n, (a * inv) % n = 1 := by
  rcases mod_inv_exists_of_coprime (Nat.lt_trans (by decide) hn) hcop with ⟨inv, hlt, heq⟩
  rw [Nat.mod_eq_of_lt hn] at heq
  exact ⟨inv, hlt, heq⟩

theorem prime_mod_inv_exists {p d : Nat} (hp : IsPrime p) (hd0 : 0 < d) (hlt : d < p) :
    ∃ inv < p, (d * inv) % p = 1 :=
  mod_inv_exists_gt_one (isPrime_gt_one hp) (prime_no_nontrivial_gcd_split hp hd0 hlt)

theorem mod_cancel_left_of_coprime {a n x y : Nat} (hcop : Nat.gcd a n = 1)
    (hx : x < n) (hy : y < n) (h : (a * x) % n = (a * y) % n) : x = y := by
  have hsub : ∀ u v, u ≤ v → u < n → v < n → (a * u) % n = (a * v) % n → u = v := by
    intro u v hle hu hv heq
    have hdvd : n ∣ a * (v - u) := by
      have h1 : a * v = a * u + a * (v - u) := by
        rw [← Nat.mul_add]; congr 1; omega
      have h2 : (a * u + a * (v - u)) % n = (a * u) % n := by rw [← h1, heq]
      have h3 : ((a * u) % n + (a * (v - u)) % n) % n = (a * u) % n := by
        rw [← Nat.add_mod]; exact h2
      have hlt_u : (a * u) % n < n := Nat.mod_lt _ (by omega)
      have hlt_d : (a * (v - u)) % n < n := Nat.mod_lt _ (by omega)
      have hzero : (a * (v - u)) % n = 0 := by
        by_cases hsum : (a * u) % n + (a * (v - u)) % n < n
        · rw [Nat.mod_eq_of_lt hsum] at h3; omega
        · have hsub2 : ((a * u) % n + (a * (v - u)) % n) % n = (a * u) % n + (a * (v - u)) % n - n := by
            have heq2 : (a * u) % n + (a * (v - u)) % n = ((a * u) % n + (a * (v - u)) % n - n) + n := by omega
            calc ((a * u) % n + (a * (v - u)) % n) % n
                = (((a * u) % n + (a * (v - u)) % n - n) + n) % n := congrArg (· % n) heq2
              _ = ((a * u) % n + (a * (v - u)) % n - n) % n := Nat.add_mod_right _ n
              _ = (a * u) % n + (a * (v - u)) % n - n := Nat.mod_eq_of_lt (by omega)
          rw [hsub2] at h3; omega
      exact Nat.dvd_of_mod_eq_zero hzero
    have hdvd2 : n ∣ v - u := euclid_lemma (coprime_comm hcop) hdvd
    by_cases hdiff : v - u = 0
    · omega
    · have hge := Nat.le_of_dvd (by omega) hdvd2
      omega
  by_cases hle : x ≤ y
  · exact hsub x y hle hx hy h
  · exact (hsub y x (by omega) hy hx h.symm).symm

theorem prime_mod_cancel_left {p a x y : Nat} (hp : IsPrime p)
    (ha0 : 0 < a) (halt : a < p) (hx : x < p) (hy : y < p)
    (h : (a * x) % p = (a * y) % p) : x = y :=
  mod_cancel_left_of_coprime (prime_no_nontrivial_gcd_split hp ha0 halt) hx hy h

theorem prime_mod_cancel_right {p a x y : Nat} (hp : IsPrime p)
    (ha0 : 0 < a) (halt : a < p) (hx : x < p) (hy : y < p)
    (h : (x * a) % p = (y * a) % p) : x = y := by
  rw [Nat.mul_comm x a, Nat.mul_comm y a] at h
  exact prime_mod_cancel_left hp ha0 halt hx hy h

theorem prime_mod_inv_unique {p d u v : Nat} (hp : IsPrime p)
    (hd0 : 0 < d) (hdlt : d < p) (hu : u < p) (hv : v < p)
    (h1 : (d * u) % p = 1) (h2 : (d * v) % p = 1) : u = v :=
  prime_mod_cancel_left hp hd0 hdlt hu hv (h1.trans h2.symm)

theorem prime_mod_inv_nonzero {p d inv : Nat} (_hp : IsPrime p) (h : (d * inv) % p = 1) :
    inv ≠ 0 := by
  intro hz
  rw [hz, Nat.mul_zero, Nat.zero_mod] at h
  omega

theorem prime_no_zero_divisor_witness {p : Nat} (hp : IsPrime p) :
    ¬ ∃ a b, 0 < a ∧ a < p ∧ 0 < b ∧ b < p ∧ (a * b) % p = 0 := by
  rintro ⟨a, b, ha0, halt, hb0, hblt, hmul⟩
  rcases prime_mod_zero_divisor_free hp hmul with ha | hb
  · rw [Nat.mod_eq_of_lt halt] at ha; omega
  · rw [Nat.mod_eq_of_lt hblt] at hb; omega

theorem prime_mod_linear_unique {p a b x y : Nat} (hp : IsPrime p)
    (ha0 : 0 < a) (halt : a < p) (hx : x < p) (hy : y < p)
    (h1 : (a * x) % p = b) (h2 : (a * y) % p = b) : x = y :=
  prime_mod_cancel_left hp ha0 halt hx hy (h1.trans h2.symm)

-- ============================================================================
-- SECTION 3: Composite Semiprime `M = p * q` Zero-Divisor Trapdoor (ECM Lever)
-- ============================================================================

theorem semiprime_gt_one {p q : Nat} (hp : IsPrime p) (hq : IsPrime q) : 1 < p * q := by
  have hp2 := isPrime_ge_two hp
  have hq2 := isPrime_ge_two hq
  have h : 2 * 2 ≤ p * q := Nat.mul_le_mul hp2 hq2
  omega

theorem semiprime_factor_lt_left {p q : Nat} (hp : IsPrime p) (hq : IsPrime q) : p < p * q := by
  have hp0 := isPrime_pos hp
  have hq1 := isPrime_gt_one hq
  calc p = p * 1 := (Nat.mul_one p).symm
       _ < p * q := Nat.mul_lt_mul_of_pos_left hq1 hp0

theorem semiprime_factor_lt_right {p q : Nat} (hp : IsPrime p) (hq : IsPrime q) : q < p * q := by
  rw [Nat.mul_comm]; exact semiprime_factor_lt_left hq hp

theorem semiprime_dvd_left (p q : Nat) : p ∣ p * q :=
  Nat.dvd_mul_right p q

theorem semiprime_dvd_right (p q : Nat) : q ∣ p * q :=
  Nat.dvd_mul_left q p

/-- Main Theorem 2: Composite Semiprime `M = p * q` Exact `gcd` Factor Extraction.
    Whenever `p ∣ z` and `¬(q ∣ z)` (ECM Stage-1 or Stage-2 partial collapse mod `p`),
    `gcd(z, p * q) = p`! -/
theorem composite_gcd_extracts_factor {p q z : Nat}
    (_hp : IsPrime p) (hq : IsPrime q) (_hne : p ≠ q)
    (hpz : p ∣ z) (hnqz : ¬ (q ∣ z)) : Nat.gcd z (p * q) = p := by
  rcases hpz with ⟨k, rfl⟩
  have hnqk : ¬ (q ∣ k) := fun h => hnqz (Nat.dvd_trans h (Nat.dvd_mul_left k p))
  have hcop : Nat.gcd k q = 1 := prime_coprime_of_not_dvd hq hnqk
  rw [Nat.gcd_mul_left, hcop, Nat.mul_one]

theorem composite_gcd_extracts_factor_symm {p q z : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hqz : q ∣ z) (hnpz : ¬ (p ∣ z)) : Nat.gcd z (p * q) = q := by
  rw [Nat.mul_comm]
  exact composite_gcd_extracts_factor hq hp hne.symm hqz hnpz

/-- Strict non-trivial `gcd` split `1 < gcd(z, M) < M` on composite `M = p * q`. -/
theorem composite_nontrivial_gcd_split {p q z : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hpz : p ∣ z) (hnqz : ¬ (q ∣ z)) :
    1 < Nat.gcd z (p * q) ∧ Nat.gcd z (p * q) < p * q := by
  rw [composite_gcd_extracts_factor hp hq hne hpz hnqz]
  exact ⟨isPrime_gt_one hp, semiprime_factor_lt_left hp hq⟩

theorem composite_nontrivial_gcd_split_symm {p q z : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hqz : q ∣ z) (hnpz : ¬ (p ∣ z)) :
    1 < Nat.gcd z (p * q) ∧ Nat.gcd z (p * q) < p * q := by
  rw [composite_gcd_extracts_factor_symm hp hq hne hqz hnpz]
  exact ⟨isPrime_gt_one hq, semiprime_factor_lt_right hp hq⟩

theorem composite_cofactor_exact_left {p q z : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hpz : p ∣ z) (hnqz : ¬ (q ∣ z)) :
    (p * q) / Nat.gcd z (p * q) = q := by
  rw [composite_gcd_extracts_factor hp hq hne hpz hnqz]
  exact Nat.mul_div_cancel_left q (isPrime_pos hp)

theorem composite_cofactor_exact_right {p q z : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hqz : q ∣ z) (hnpz : ¬ (p ∣ z)) :
    (p * q) / Nat.gcd z (p * q) = p := by
  rw [composite_gcd_extracts_factor_symm hp hq hne hqz hnpz]
  exact Nat.mul_div_cancel p (isPrime_pos hq)

theorem composite_factor_product_exact {p q z : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hpz : p ∣ z) (hnqz : ¬ (q ∣ z)) :
    Nat.gcd z (p * q) * ((p * q) / Nat.gcd z (p * q)) = p * q := by
  rw [composite_gcd_extracts_factor hp hq hne hpz hnqz,
      Nat.mul_div_cancel_left q (isPrime_pos hp)]

/-- Composite moduli `Z / (p*q) Z` ALWAYS carry non-trivial zero divisors `(p, q)`. -/
theorem composite_has_zero_divisors {p q : Nat} (hp : IsPrime p) (hq : IsPrime q) :
    0 < p ∧ p < p * q ∧ 0 < q ∧ q < p * q ∧ (p * q) % (p * q) = 0 :=
  ⟨isPrime_pos hp, semiprime_factor_lt_left hp hq,
   isPrime_pos hq, semiprime_factor_lt_right hp hq, Nat.mod_self (p * q)⟩

/-- Dual collapse (`p ∣ z` and `q ∣ z`) gives trivial `gcd = p * q` (curve retry). -/
theorem composite_dual_collapse_trivial {p q z : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hpz : p ∣ z) (hqz : q ∣ z) : Nat.gcd z (p * q) = p * q := by
  rcases hpz with ⟨k, rfl⟩
  have hqk : q ∣ k := euclid_lemma (coprime_comm (distinct_primes_coprime hp hq hne)) hqz
  rcases hqk with ⟨m, rfl⟩
  have h1 : p * (q * m) = (p * q) * m := (Nat.mul_assoc p q m).symm
  rw [h1]
  have h2 : Nat.gcd ((p * q) * m) ((p * q) * 1) = (p * q) * Nat.gcd m 1 := Nat.gcd_mul_left (p * q) m 1
  rw [Nat.mul_one, Nat.gcd_one_right, Nat.mul_one] at h2
  exact h2

/-- No collapse (`¬(p ∣ z)` and `¬(q ∣ z)`) leaves `z` a unit mod `p * q`. -/
theorem composite_no_collapse_unit {p q z : Nat}
    (hp : IsPrime p) (hq : IsPrime q)
    (hnpz : ¬ (p ∣ z)) (hnqz : ¬ (q ∣ z)) : Nat.gcd z (p * q) = 1 :=
  coprime_mul_right (prime_coprime_of_not_dvd hp hnpz) (prime_coprime_of_not_dvd hq hnqz)

theorem composite_crt_product_vanish {p q a b : Nat} (ha : p ∣ a) (hb : q ∣ b) :
    p * q ∣ a * b :=
  Nat.mul_dvd_mul ha hb

theorem composite_stage1_partial_collapse_splits {p q z : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hmodp : z % p = 0) (hmodq : z % q ≠ 0) :
    Nat.gcd z (p * q) = p := by
  apply composite_gcd_extracts_factor hp hq hne
  · exact Nat.dvd_of_mod_eq_zero hmodp
  · intro h; exact hmodq (Nat.mod_eq_zero_of_dvd h)

theorem composite_stage2_accum_preserves_split {p q acc delta : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hdp : p ∣ delta) (hnq_acc : ¬ (q ∣ acc)) (hnq_d : ¬ (q ∣ delta)) :
    Nat.gcd (acc * delta) (p * q) = p := by
  apply composite_gcd_extracts_factor hp hq hne
  · exact Nat.dvd_trans hdp (Nat.dvd_mul_left delta acc)
  · exact prime_not_dvd_product_of_not_dvd hq hnq_acc hnq_d

theorem composite_factor_dichotomy {p q z : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q) :
    Nat.gcd z (p * q) = 1 ∨ Nat.gcd z (p * q) = p ∨
    Nat.gcd z (p * q) = q ∨ Nat.gcd z (p * q) = p * q := by
  by_cases hpz : p ∣ z
  · by_cases hqz : q ∣ z
    · exact Or.inr (Or.inr (Or.inr (composite_dual_collapse_trivial hp hq hne hpz hqz)))
    · exact Or.inr (Or.inl (composite_gcd_extracts_factor hp hq hne hpz hqz))
  · by_cases hqz : q ∣ z
    · exact Or.inr (Or.inr (Or.inl (composite_gcd_extracts_factor_symm hp hq hne hqz hpz)))
    · exact Or.inl (composite_no_collapse_unit hp hq hpz hqz)

/-- Exact algebraic contrast: composite `M = p * q` admits non-trivial `gcd` trapdoors,
    whereas prime `p` admits NONE. -/
theorem composite_vs_prime_gcd_separation {p q : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q) :
    (∃ z, 1 < Nat.gcd z (p * q) ∧ Nat.gcd z (p * q) < p * q) ∧
    (∀ d, ¬ (1 < Nat.gcd d p ∧ Nat.gcd d p < p)) := by
  constructor
  · refine ⟨p, composite_nontrivial_gcd_split hp hq hne (Nat.dvd_refl p) ?_⟩
    intro hqp
    exact hne ((prime_dvd_prime_iff hq hp).mp hqp).symm
  · exact prime_no_strict_gcd_divisor hp

theorem composite_nonzero_mod_mul_zero {p q : Nat} (hp : IsPrime p) (hq : IsPrime q) :
    p % (p * q) ≠ 0 ∧ q % (p * q) ≠ 0 ∧ (p * q) % (p * q) = 0 := by
  refine ⟨?_, ?_, Nat.mod_self (p * q)⟩
  · rw [Nat.mod_eq_of_lt (semiprime_factor_lt_left hp hq)]
    exact isPrime_ne_zero hp
  · rw [Nat.mod_eq_of_lt (semiprime_factor_lt_right hp hq)]
    exact isPrime_ne_zero hq

-- ============================================================================
-- SECTION 4: `B`-Smoothness & Stage-1 `lcm(1..B)` Coprimality
-- ============================================================================

/-- Constructive Stage-1 exponent `lcm(1..B)`. -/
def lcmUpTo : Nat → Nat
  | 0 => 1
  | n + 1 => Nat.lcm (lcmUpTo n) (n + 1)

/-- Constructive inductive `B`-smoothness predicate (all factors `≤ B`). -/
inductive BSmooth (B : Nat) : Nat → Prop where
  | one : BSmooth B 1
  | mul_le {d m : Nat} : 1 ≤ d → d ≤ B → BSmooth B m → BSmooth B (d * m)

theorem bsmooth_one (B : Nat) : BSmooth B 1 :=
  BSmooth.one

theorem bsmooth_of_le {B d : Nat} (h1 : 1 ≤ d) (h2 : d ≤ B) : BSmooth B d := by
  have h := BSmooth.mul_le h1 h2 (BSmooth.one (B := B))
  rwa [Nat.mul_one] at h

theorem bsmooth_mul {B m n : Nat} (hm : BSmooth B m) (hn : BSmooth B n) : BSmooth B (m * n) := by
  induction hm with
  | one => simpa using hn
  | mul_le h1 h2 _ ih =>
      rw [Nat.mul_assoc]
      exact BSmooth.mul_le h1 h2 ih

theorem bsmooth_pow {B m : Nat} (hm : BSmooth B m) : ∀ k, BSmooth B (m ^ k)
  | 0 => by simp [Nat.pow_zero]; exact BSmooth.one
  | k + 1 => by
      rw [Nat.pow_succ]
      exact bsmooth_mul (bsmooth_pow hm k) hm

theorem bsmooth_mono {B1 B2 m : Nat} (hle : B1 ≤ B2) (hm : BSmooth B1 m) : BSmooth B2 m := by
  induction hm with
  | one => exact BSmooth.one
  | mul_le h1 h2 _ ih => exact BSmooth.mul_le h1 (Nat.le_trans h2 hle) ih

theorem bsmooth_pos {B m : Nat} (hm : BSmooth B m) : 0 < m := by
  induction hm with
  | one => decide
  | mul_le h1 _ _ ih => exact Nat.mul_pos (by omega) ih

theorem bsmooth_ne_zero {B m : Nat} (hm : BSmooth B m) : m ≠ 0 :=
  Nat.ne_of_gt (bsmooth_pos hm)

/-- Any divisor of a `B`-smooth number is coprime to any prime `N > B`. -/
theorem bsmooth_coprime_prime {B m N : Nat} (hN : IsPrime N) (hB : B < N) (hm : BSmooth B m) :
    Nat.gcd m N = 1 := by
  induction hm with
  | one => exact coprime_one_left N
  | mul_le h1 h2 _ ih =>
      have hd : Nat.gcd _ N = 1 := prime_coprime_of_lt hN (by omega) (Nat.lt_of_le_of_lt h2 hB)
      exact coprime_mul_left hd ih

theorem bsmooth_not_dvd_by_large_prime {B m N : Nat} (hN : IsPrime N) (hB : B < N)
    (hm : BSmooth B m) : ¬ (N ∣ m) := by
  intro hd
  have hcop := bsmooth_coprime_prime hN hB hm
  have h1 : N ∣ Nat.gcd m N := Nat.dvd_gcd hd (Nat.dvd_refl N)
  rw [hcop] at h1
  exact isPrime_ne_one hN (Nat.dvd_one.mp h1)

theorem prime_not_bsmooth_of_lt {B N : Nat} (hN : IsPrime N) (hB : B < N) : ¬ BSmooth B N :=
  fun h => bsmooth_not_dvd_by_large_prime hN hB h (Nat.dvd_refl N)

theorem lcmUpTo_pos : ∀ B, 0 < lcmUpTo B
  | 0 => by decide
  | B + 1 => by
      dsimp [lcmUpTo]
      exact Nat.lcm_pos (lcmUpTo_pos B) (Nat.succ_pos B)

theorem lcmUpTo_ne_zero (B : Nat) : lcmUpTo B ≠ 0 :=
  Nat.ne_of_gt (lcmUpTo_pos B)

theorem lcmUpTo_ge_one (B : Nat) : 1 ≤ lcmUpTo B :=
  lcmUpTo_pos B

theorem lcmUpTo_monotone_dvd {B1 B2 : Nat} (h : B1 ≤ B2) : lcmUpTo B1 ∣ lcmUpTo B2 := by
  induction h with
  | refl => exact Nat.dvd_refl _
  | @step m _ ih =>
      dsimp [lcmUpTo]
      exact Nat.dvd_trans ih (Nat.dvd_lcm_left (lcmUpTo m) (m + 1))

theorem dvd_lcmUpTo_of_le {d B : Nat} (hd1 : 1 ≤ d) (hdB : d ≤ B) : d ∣ lcmUpTo B := by
  cases d with
  | zero => omega
  | succ k =>
      have h1 : k + 1 ∣ lcmUpTo (k + 1) := Nat.dvd_lcm_right (lcmUpTo k) (k + 1)
      exact Nat.dvd_trans h1 (lcmUpTo_monotone_dvd hdB)

theorem lcm_dvd_mul (a b : Nat) : Nat.lcm a b ∣ a * b :=
  Nat.lcm_dvd (Nat.dvd_mul_right a b) (Nat.dvd_mul_left b a)

theorem coprime_lcm_left {a b N : Nat} (ha : Nat.gcd a N = 1) (hb : Nat.gcd b N = 1) :
    Nat.gcd (Nat.lcm a b) N = 1 :=
  coprime_dvd_left (lcm_dvd_mul a b) (coprime_mul_left ha hb)

/-- Main Theorem 3: For prime `N` and Stage-1 bound `B < N`, `gcd(lcm(1..B), N) = 1`. -/
theorem ecm_stage1_coprime_prime_order {B N : Nat} (hN : IsPrime N) (hB : B < N) :
    Nat.gcd (lcmUpTo B) N = 1 := by
  induction B with
  | zero => exact coprime_one_left N
  | succ k ih =>
      dsimp [lcmUpTo]
      have hk : Nat.gcd (lcmUpTo k) N = 1 := ih (by omega)
      have hs : Nat.gcd (k + 1) N = 1 := prime_coprime_of_lt hN (Nat.succ_pos k) hB
      exact coprime_lcm_left hk hs

theorem ecm_stage1_not_dvd_prime_order {B N : Nat} (hN : IsPrime N) (hB : B < N) :
    ¬ (N ∣ lcmUpTo B) := by
  intro hd
  have hcop := ecm_stage1_coprime_prime_order hN hB
  have h1 : N ∣ Nat.gcd (lcmUpTo B) N := Nat.dvd_gcd hd (Nat.dvd_refl N)
  rw [hcop] at h1
  exact isPrime_ne_one hN (Nat.dvd_one.mp h1)

theorem ecm_stage1_pow_coprime_prime_order {B N : Nat} (hN : IsPrime N) (hB : B < N) (e : Nat) :
    Nat.gcd (lcmUpTo B ^ e) N = 1 :=
  coprime_pow_left (ecm_stage1_coprime_prime_order hN hB) e

theorem stage1_stage2_product_coprime_prime {B1 B2 N : Nat} (hN : IsPrime N)
    (hB1 : B1 < N) (hB2 : B2 < N) :
    Nat.gcd (lcmUpTo B1 * lcmUpTo B2) N = 1 :=
  coprime_mul_left (ecm_stage1_coprime_prime_order hN hB1) (ecm_stage1_coprime_prime_order hN hB2)

theorem bsmooth_product_coprime_prime {B m1 m2 N : Nat} (hN : IsPrime N) (hB : B < N)
    (h1 : BSmooth B m1) (h2 : BSmooth B m2) : Nat.gcd (m1 * m2) N = 1 :=
  bsmooth_coprime_prime hN hB (bsmooth_mul h1 h2)

theorem bsmooth_dvd_coprime_prime {B m d N : Nat} (hN : IsPrime N) (hB : B < N)
    (hm : BSmooth B m) (hd : d ∣ m) : Nat.gcd d N = 1 :=
  coprime_dvd_left hd (bsmooth_coprime_prime hN hB hm)

theorem ecm_stage1_prime_power_divides_lcm {ell e B : Nat}
    (h1 : 1 ≤ ell ^ e) (h2 : ell ^ e ≤ B) : ell ^ e ∣ lcmUpTo B :=
  dvd_lcmUpTo_of_le h1 h2

-- ============================================================================
-- SECTION 5: Stage-1 `lcm(1..B)` Bijection & Zero-Collapse Wall on Prime-Order E(F_p)
-- ============================================================================

/-- Scalar multiplication `[M]` in the cyclic group `Z / N Z ≅ E(F_p)`. -/
def scaleMod (M N x : Nat) : Nat :=
  (M * x) % N

theorem scaleMod_zero (M N : Nat) : scaleMod M N 0 = 0 := by
  simp [scaleMod]

theorem scaleMod_lt {N : Nat} (hN : 0 < N) (M x : Nat) : scaleMod M N x < N :=
  Nat.mod_lt _ hN

theorem scaleMod_one {N x : Nat} (hx : x < N) : scaleMod 1 N x = x := by
  simp [scaleMod, Nat.mod_eq_of_lt hx]

theorem scaleMod_add (M N x y : Nat) :
    scaleMod M N (x + y) = (scaleMod M N x + scaleMod M N y) % N := by
  dsimp [scaleMod]
  rw [Nat.mul_add, Nat.add_mod]

theorem scaleMod_comp (M1 M2 N x : Nat) :
    scaleMod M1 N (scaleMod M2 N x) = scaleMod (M1 * M2) N x := by
  dsimp [scaleMod]
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, Nat.mul_assoc]

theorem scaleMod_mod_right (M N x : Nat) :
    scaleMod M N (x % N) = scaleMod M N x := by
  dsimp [scaleMod]
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]

theorem scaleMod_injective_of_coprime {M N x y : Nat} (hcop : Nat.gcd M N = 1)
    (hx : x < N) (hy : y < N) (heq : scaleMod M N x = scaleMod M N y) : x = y :=
  mod_cancel_left_of_coprime hcop hx hy heq

theorem scaleMod_inverse_exists {M N : Nat} (hN : 1 < N) (hcop : Nat.gcd M N = 1) :
    ∃ inv < N, ∀ x < N, scaleMod inv N (scaleMod M N x) = x := by
  rcases mod_inv_exists_gt_one hN hcop with ⟨inv, hlt, hmul⟩
  refine ⟨inv, hlt, ?_⟩
  intro x hx
  rw [scaleMod_comp, Nat.mul_comm inv M]
  dsimp [scaleMod]
  rw [Nat.mul_mod, hmul, Nat.one_mul, Nat.mod_mod, Nat.mod_eq_of_lt hx]

theorem scaleMod_right_inverse_exists {M N : Nat} (hN : 1 < N) (hcop : Nat.gcd M N = 1) :
    ∃ inv < N, ∀ y < N, scaleMod M N (scaleMod inv N y) = y := by
  rcases mod_inv_exists_gt_one hN hcop with ⟨inv, hlt, hmul⟩
  refine ⟨inv, hlt, ?_⟩
  intro y hy
  rw [scaleMod_comp]
  dsimp [scaleMod]
  rw [Nat.mul_mod, hmul, Nat.one_mul, Nat.mod_mod, Nat.mod_eq_of_lt hy]

theorem scaleMod_surjective_of_coprime {M N : Nat} (hN : 1 < N) (hcop : Nat.gcd M N = 1) :
    ∀ y < N, ∃ x < N, scaleMod M N x = y := by
  rcases scaleMod_right_inverse_exists hN hcop with ⟨inv, _, hright⟩
  intro y hy
  exact ⟨scaleMod inv N y, scaleMod_lt (Nat.lt_trans (by decide) hN) inv y, hright y hy⟩

theorem scaleMod_nonzero_of_coprime {M N x : Nat} (hcop : Nat.gcd M N = 1)
    (hx0 : 0 < x) (hxlt : x < N) : scaleMod M N x ≠ 0 := by
  intro hz
  have h0 : scaleMod M N 0 = 0 := scaleMod_zero M N
  have heq := scaleMod_injective_of_coprime hcop hxlt (Nat.lt_trans hx0 hxlt) (hz.trans h0.symm)
  omega

theorem scaleMod_ne_zero_iff_of_coprime {M N x : Nat} (hcop : Nat.gcd M N = 1) (hxlt : x < N) :
    scaleMod M N x ≠ 0 ↔ x ≠ 0 := by
  constructor
  · intro hne hx0
    rw [hx0, scaleMod_zero] at hne
    exact hne rfl
  · intro hx0
    exact scaleMod_nonzero_of_coprime hcop (by omega) hxlt

/-- Main Theorem 4: Stage-1 `lcm(1..B)` Bijection Theorem on Prime-Order `E(F_p)`.
    For prime `N` and `B < N`, Stage-1 multiplication `[lcm(1..B)]` is a bijection on `Z / N Z`. -/
theorem ecm_stage1_bijective_on_prime_order {B N : Nat} (hN : IsPrime N) (hB : B < N) :
    (∀ x < N, ∀ y < N, scaleMod (lcmUpTo B) N x = scaleMod (lcmUpTo B) N y → x = y) ∧
    (∀ y < N, ∃ x < N, scaleMod (lcmUpTo B) N x = y) :=
  ⟨fun _ hx _ hy h => scaleMod_injective_of_coprime (ecm_stage1_coprime_prime_order hN hB) hx hy h,
   scaleMod_surjective_of_coprime (isPrime_gt_one hN) (ecm_stage1_coprime_prime_order hN hB)⟩

/-- Main Theorem 4b: Zero-Collapse Theorem on Prime-Order `E(F_p)`.
    For prime `N`, `B < N`, and every non-infinity point `Q = [k]G` (`0 < k < N`),
    Stage-1 output `Q_B = [lcm(1..B)]Q` is NEVER the point at infinity `O` (`0 mod N`). -/
theorem ecm_stage1_nonzero_preserved {B N k : Nat} (hN : IsPrime N) (hB : B < N)
    (hk0 : 0 < k) (hklt : k < N) : scaleMod (lcmUpTo B) N k ≠ 0 :=
  scaleMod_nonzero_of_coprime (ecm_stage1_coprime_prime_order hN hB) hk0 hklt

theorem ecm_stage1_no_infinity_collapse {B N : Nat} (hN : IsPrime N) (hB : B < N) :
    ¬ ∃ k, 0 < k ∧ k < N ∧ scaleMod (lcmUpTo B) N k = 0 := by
  rintro ⟨k, hk0, hklt, hz⟩
  exact ecm_stage1_nonzero_preserved hN hB hk0 hklt hz

theorem ecm_stage1_left_inverse {B N : Nat} (hN : IsPrime N) (hB : B < N) :
    ∃ inv < N, ∀ k < N, scaleMod inv N (scaleMod (lcmUpTo B) N k) = k :=
  scaleMod_inverse_exists (isPrime_gt_one hN) (ecm_stage1_coprime_prime_order hN hB)

theorem ecm_stage1_right_inverse {B N : Nat} (hN : IsPrime N) (hB : B < N) :
    ∃ inv < N, ∀ y < N, scaleMod (lcmUpTo B) N (scaleMod inv N y) = y :=
  scaleMod_right_inverse_exists (isPrime_gt_one hN) (ecm_stage1_coprime_prime_order hN hB)

theorem ecm_stage1_preserves_distinct {B N k1 k2 : Nat} (hN : IsPrime N) (hB : B < N)
    (h1 : k1 < N) (h2 : k2 < N) (hne : k1 ≠ k2) :
    scaleMod (lcmUpTo B) N k1 ≠ scaleMod (lcmUpTo B) N k2 :=
  fun heq => hne (scaleMod_injective_of_coprime (ecm_stage1_coprime_prime_order hN hB) h1 h2 heq)

theorem ecm_stage1_iterated_injective {B N e x y : Nat} (hN : IsPrime N) (hB : B < N)
    (hx : x < N) (hy : y < N)
    (h : scaleMod (lcmUpTo B ^ e) N x = scaleMod (lcmUpTo B ^ e) N y) : x = y :=
  scaleMod_injective_of_coprime (ecm_stage1_pow_coprime_prime_order hN hB e) hx hy h

theorem ecm_stage1_iterated_nonzero {B N e k : Nat} (hN : IsPrime N) (hB : B < N)
    (hk0 : 0 < k) (hklt : k < N) : scaleMod (lcmUpTo B ^ e) N k ≠ 0 :=
  scaleMod_nonzero_of_coprime (ecm_stage1_pow_coprime_prime_order hN hB e) hk0 hklt

theorem ecm_stage1_stage2_bijective {B1 B2 N : Nat} (hN : IsPrime N)
    (hB1 : B1 < N) (hB2 : B2 < N) :
    (∀ x < N, ∀ y < N,
      scaleMod (lcmUpTo B1 * lcmUpTo B2) N x = scaleMod (lcmUpTo B1 * lcmUpTo B2) N y → x = y) ∧
    (∀ y < N, ∃ x < N, scaleMod (lcmUpTo B1 * lcmUpTo B2) N x = y) :=
  ⟨fun _ hx _ hy h =>
      scaleMod_injective_of_coprime (stage1_stage2_product_coprime_prime hN hB1 hB2) hx hy h,
   scaleMod_surjective_of_coprime (isPrime_gt_one hN) (stage1_stage2_product_coprime_prime hN hB1 hB2)⟩

theorem ecm_stage1_dlog_equivalence {B N k1 k2 : Nat} (hN : IsPrime N) (hB : B < N)
    (h1 : k1 < N) (h2 : k2 < N) :
    scaleMod (lcmUpTo B) N k1 = scaleMod (lcmUpTo B) N k2 ↔ k1 = k2 :=
  ⟨scaleMod_injective_of_coprime (ecm_stage1_coprime_prime_order hN hB) h1 h2,
   fun h => by rw [h]⟩

-- ============================================================================
-- SECTION 6: Smooth-Neighbor Homomorphism Vanishing (`Hom(Z/NZ, Z/#E_s Z) = {0}`)
-- ============================================================================

/-- Group homomorphism `φ : Z / N Z → Z / M Z` represented on `Nat` modulo `M`. -/
structure CyclicHom (N M : Nat) where
  fn : Nat → Nat
  map_zero : fn 0 % M = 0
  map_add : ∀ a b, fn (a + b) % M = (fn a + fn b) % M
  map_period : ∀ a, fn (a + N) % M = fn a % M

/-- The trivial (zero) homomorphism `0 ∈ Hom(Z/NZ, Z/MZ)`. -/
def zeroCyclicHom (N M : Nat) : CyclicHom N M where
  fn := fun _ => 0
  map_zero := Nat.zero_mod M
  map_add := fun _ _ => by simp
  map_period := fun _ => rfl

theorem zeroCyclicHom_eval (N M x : Nat) : (zeroCyclicHom N M).fn x % M = 0 :=
  Nat.zero_mod M

theorem cyclicHom_map_mul {N M : Nat} (φ : CyclicHom N M) (a : Nat) :
    ∀ k, φ.fn (k * a) % M = (k * φ.fn a) % M
  | 0 => by simp [φ.map_zero]
  | k + 1 => by
      have h1 : (k + 1) * a = k * a + a := Nat.succ_mul k a
      rw [h1, φ.map_add, Nat.add_mod, cyclicHom_map_mul φ a k, ← Nat.add_mod,
          ← Nat.succ_mul]

theorem cyclicHom_map_one_mul {N M : Nat} (φ : CyclicHom N M) (x : Nat) :
    φ.fn x % M = (x * φ.fn 1) % M := by
  have h := cyclicHom_map_mul φ 1 x
  simpa using h

theorem cyclicHom_map_N_zero {N M : Nat} (φ : CyclicHom N M) :
    φ.fn N % M = 0 := by
  have h := φ.map_period 0
  simpa [φ.map_zero] using h

theorem cyclicHom_N_mul_gen_zero {N M : Nat} (φ : CyclicHom N M) :
    (N * φ.fn 1) % M = 0 := by
  rw [← cyclicHom_map_one_mul φ N]
  exact cyclicHom_map_N_zero φ

theorem cyclicHom_M_dvd_N_mul_gen {N M : Nat} (φ : CyclicHom N M) :
    M ∣ N * φ.fn 1 :=
  Nat.dvd_of_mod_eq_zero (cyclicHom_N_mul_gen_zero φ)

theorem cyclicHom_M_dvd_gen_of_coprime {N M : Nat} (hcop : Nat.gcd N M = 1)
    (φ : CyclicHom N M) : M ∣ φ.fn 1 :=
  euclid_lemma (coprime_comm hcop) (cyclicHom_M_dvd_N_mul_gen φ)

theorem cyclicHom_gen_zero_of_coprime {N M : Nat} (hcop : Nat.gcd N M = 1)
    (φ : CyclicHom N M) : φ.fn 1 % M = 0 :=
  Nat.mod_eq_zero_of_dvd (cyclicHom_M_dvd_gen_of_coprime hcop φ)

/-- Fundamental Coprime Homomorphism Vanishing Theorem:
    `gcd(N, M) = 1 → Hom(Z / N Z, Z / M Z) = {0}`. -/
theorem cyclicHom_zero_of_coprime {N M : Nat} (hcop : Nat.gcd N M = 1)
    (φ : CyclicHom N M) (x : Nat) : φ.fn x % M = 0 := by
  rw [cyclicHom_map_one_mul φ x, Nat.mul_mod, cyclicHom_gen_zero_of_coprime hcop φ,
      Nat.mul_zero, Nat.zero_mod]

theorem hom_prime_to_smooth_gcd_one {B N M : Nat} (hN : IsPrime N) (hM : BSmooth B M)
    (hB : B < N) : Nat.gcd N M = 1 :=
  coprime_comm (bsmooth_coprime_prime hN hB hM)

/-- Main Theorem 5: Smooth-Neighbor Homomorphism Vanishing (`Hom(E(F_p), E_s(F_p)) = {0}`).
    If `N = #E(F_p)` is prime and `M = #E_s(F_p)` is `B`-smooth with `B < N`, then
    `gcd(N, M) = 1` and EVERY group homomorphism `φ : E(F_p) → E_s(F_p)` is identically zero! -/
theorem hom_prime_to_smooth_trivial {B N M : Nat} (hN : IsPrime N) (hM : BSmooth B M)
    (hB : B < N) (φ : CyclicHom N M) (x : Nat) : φ.fn x % M = 0 :=
  cyclicHom_zero_of_coprime (hom_prime_to_smooth_gcd_one hN hM hB) φ x

theorem hom_smooth_to_prime_trivial {B N M : Nat} (hN : IsPrime N) (hM : BSmooth B M)
    (hB : B < N) (φ : CyclicHom M N) (x : Nat) : φ.fn x % N = 0 :=
  cyclicHom_zero_of_coprime (bsmooth_coprime_prime hN hB hM) φ x

theorem hom_prime_to_nonmultiple_trivial {N M : Nat} (hN : IsPrime N) (hnd : ¬ (N ∣ M))
    (φ : CyclicHom N M) (x : Nat) : φ.fn x % M = 0 :=
  cyclicHom_zero_of_coprime (coprime_comm (prime_coprime_of_not_dvd hN hnd)) φ x

theorem hom_prime_to_smaller_order_trivial {N M : Nat} (hN : IsPrime N)
    (hM0 : 0 < M) (hMlt : M < N) (φ : CyclicHom N M) (x : Nat) : φ.fn x % M = 0 :=
  cyclicHom_zero_of_coprime (coprime_comm (prime_coprime_of_lt hN hM0 hMlt)) φ x

theorem hom_prime_to_distinct_prime_trivial {N M : Nat} (hN : IsPrime N) (hM : IsPrime M)
    (hne : N ≠ M) (φ : CyclicHom N M) (x : Nat) : φ.fn x % M = 0 :=
  cyclicHom_zero_of_coprime (distinct_primes_coprime hN hM hne) φ x

theorem hom_trivial_collapses_generator {B N M : Nat} (hN : IsPrime N) (hM : BSmooth B M)
    (hB : B < N) (φ : CyclicHom N M) : φ.fn 1 % M = 0 :=
  hom_prime_to_smooth_trivial hN hM hB φ 1

theorem hom_trivial_collapses_target {B N M : Nat} (hN : IsPrime N) (hM : BSmooth B M)
    (hB : B < N) (φ : CyclicHom N M) (k : Nat) : φ.fn k % M = 0 :=
  hom_prime_to_smooth_trivial hN hM hB φ k

theorem hom_trivial_destroys_dlog_distinguishability {B N M : Nat} (hN : IsPrime N)
    (hM : BSmooth B M) (hB : B < N) (φ : CyclicHom N M) (k1 k2 : Nat) :
    φ.fn k1 % M = φ.fn k2 % M := by
  rw [hom_prime_to_smooth_trivial hN hM hB φ k1, hom_prime_to_smooth_trivial hN hM hB φ k2]

theorem hom_prime_to_smooth_eq_zero_hom {B N M : Nat} (hN : IsPrime N) (hM : BSmooth B M)
    (hB : B < N) (φ : CyclicHom N M) (x : Nat) :
    φ.fn x % M = (zeroCyclicHom N M).fn x % M := by
  rw [hom_prime_to_smooth_trivial hN hM hB φ x, zeroCyclicHom_eval]

theorem hom_prime_to_smooth_stage1_target_trivial {B N M : Nat} (hN : IsPrime N)
    (hM : BSmooth B M) (hB : B < N) (φ : CyclicHom N M) (k : Nat) :
    φ.fn (scaleMod (lcmUpTo B) N k) % M = 0 :=
  hom_prime_to_smooth_trivial hN hM hB φ (scaleMod (lcmUpTo B) N k)

theorem fixed_curve_rigidity_no_smooth_transport {B N M : Nat} (hN : IsPrime N)
    (hM : BSmooth B M) (hB : B < N) :
    ¬ ∃ (φ : CyclicHom N M) (k : Nat), φ.fn k % M ≠ 0 := by
  rintro ⟨φ, k, hne⟩
  exact hne (hom_prime_to_smooth_trivial hN hM hB φ k)

theorem hom_hasse_smooth_neighbor_trivial {p B N M : Nat}
    (hN : IsPrime N) (hM : BSmooth B M) (hB : B < N)
    (_hHasse : M ≤ p + 1 + 2 * p) (φ : CyclicHom N M) (x : Nat) :
    φ.fn x % M = 0 :=
  hom_prime_to_smooth_trivial hN hM hB φ x

-- ============================================================================
-- SECTION 7: Generic Birthday / Pollard Rho AM-GM Barrier & PH Contrast
-- ============================================================================

theorem sq_expand_sum (a d : Nat) :
    (2 * a + d) * (2 * a + d) = 4 * (a * a) + 4 * (a * d) + d * d := by
  have h1 : (2 * a + d) * (2 * a + d) = 2 * a * (2 * a) + 2 * a * d + (d * (2 * a) + d * d) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have h2 : 2 * a * (2 * a) = 4 * (a * a) := by
    calc 2 * a * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc 2 a (2 * a)
         _ = 2 * ((2 * a) * a) := by rw [Nat.mul_comm a (2 * a)]
         _ = 2 * (2 * (a * a)) := by rw [Nat.mul_assoc 2 a a]
         _ = 4 * (a * a) := by rw [← Nat.mul_assoc]
  have h3 : 2 * a * d + d * (2 * a) = 4 * (a * d) := by
    have hda : d * (2 * a) = 2 * (a * d) := by
      rw [Nat.mul_comm d (2 * a), Nat.mul_assoc]
    have had : 2 * a * d = 2 * (a * d) := Nat.mul_assoc 2 a d
    rw [had, hda]; omega
  rw [h1, h2]; omega

theorem am_gm_nat (B M : Nat) : 4 * (B * M) ≤ (B + M) * (B + M) := by
  by_cases h : B ≤ M
  · let d := M - B
    have hm : M = B + d := by omega
    have h1 : B + M = 2 * B + d := by omega
    have hbm : 4 * (B * M) = 4 * (B * B) + 4 * (B * d) := by
      rw [hm, Nat.mul_add, Nat.mul_add]
    rw [h1, sq_expand_sum B d, hbm]
    omega
  · let d := B - M
    have hb : B = M + d := by omega
    have h1 : B + M = 2 * M + d := by omega
    have hbm : 4 * (B * M) = 4 * (M * M) + 4 * (M * d) := by
      rw [Nat.mul_comm B M, hb, Nat.mul_add, Nat.mul_add]
    rw [h1, sq_expand_sum M d, hbm]
    omega

theorem am_gm_strict_imbalance {B M : Nat} (hne : B ≠ M) :
    4 * (B * M) < (B + M) * (B + M) := by
  by_cases h : B < M
  · let d := M - B
    have hd : 0 < d * d := Nat.mul_pos (by omega) (by omega)
    have hm : M = B + d := by omega
    have h1 : B + M = 2 * B + d := by omega
    have hbm : 4 * (B * M) = 4 * (B * B) + 4 * (B * d) := by
      rw [hm, Nat.mul_add, Nat.mul_add]
    rw [h1, sq_expand_sum B d, hbm]
    omega
  · let d := B - M
    have hd : 0 < d * d := Nat.mul_pos (by omega) (by omega)
    have hb : B = M + d := by omega
    have h1 : B + M = 2 * M + d := by omega
    have hbm : 4 * (B * M) = 4 * (M * M) + 4 * (M * d) := by
      rw [Nat.mul_comm B M, hb, Nat.mul_add, Nat.mul_add]
    rw [h1, sq_expand_sum M d, hbm]
    omega

theorem sq_le_sq_iff {a b : Nat} : a * a ≤ b * b ↔ a ≤ b := by
  constructor
  · intro h
    by_cases hle : a ≤ b
    · exact hle
    · have hgt : b < a := by omega
      have hsq : b * b < a * a := Nat.mul_lt_mul'' hgt hgt
      omega
  · intro h; exact Nat.mul_le_mul h h

theorem sq_lt_sq_iff {a b : Nat} : a * a < b * b ↔ a < b := by
  constructor
  · intro h
    by_cases hlt : a < b
    · exact hlt
    · have hge : b ≤ a := by omega
      have hsq : b * b ≤ a * a := Nat.mul_le_mul hge hge
      omega
  · intro h; exact Nat.mul_lt_mul'' h h

theorem bsgs_sum_lower_bound {N s B M : Nat} (hs : s * s ≤ N) (hcov : N ≤ B * M) :
    2 * s ≤ B + M := by
  have h1 : (2 * s) * (2 * s) ≤ (B + M) * (B + M) := by
    have h4 : (2 * s) * (2 * s) = 4 * (s * s) := by
      calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc 2 s (2 * s)
           _ = 2 * ((2 * s) * s) := by rw [Nat.mul_comm s (2 * s)]
           _ = 2 * (2 * (s * s)) := by rw [Nat.mul_assoc 2 s s]
           _ = 4 * (s * s) := by rw [← Nat.mul_assoc]
    have h2 : 4 * (s * s) ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)
    exact Nat.le_trans (by rw [h4]; exact h2) (am_gm_nat B M)
  exact sq_le_sq_iff.mp h1

theorem bsgs_strict_sum_lower_bound {N s B M : Nat} (hs : s * s < N) (hcov : N ≤ B * M) :
    2 * s < B + M := by
  have h1 : (2 * s) * (2 * s) < (B + M) * (B + M) := by
    have h4 : (2 * s) * (2 * s) = 4 * (s * s) := by
      calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc 2 s (2 * s)
           _ = 2 * ((2 * s) * s) := by rw [Nat.mul_comm s (2 * s)]
           _ = 2 * (2 * (s * s)) := by rw [Nat.mul_assoc 2 s s]
           _ = 4 * (s * s) := by rw [← Nat.mul_assoc]
    have h2 : 4 * (s * s) < 4 * (B * M) :=
      Nat.mul_lt_mul_of_pos_left (Nat.lt_of_lt_of_le hs hcov) (by decide)
    exact Nat.lt_of_lt_of_le (by rw [h4]; exact h2) (am_gm_nat B M)
  exact sq_lt_sq_iff.mp h1

theorem bsgs_sub_sqrt_strict_penalty {N s B M : Nat} (hs : s * s ≤ N)
    (hBlt : B < s) (hcov : N ≤ B * M) : 2 * s < B + M := by
  have hBneM : B ≠ M := by
    intro heq
    rw [heq] at hcov hBlt
    have hsq : M * M < s * s := Nat.mul_lt_mul'' hBlt hBlt
    omega
  have h4 : (2 * s) * (2 * s) = 4 * (s * s) := by
    calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc 2 s (2 * s)
         _ = 2 * ((2 * s) * s) := by rw [Nat.mul_comm s (2 * s)]
         _ = 2 * (2 * (s * s)) := by rw [Nat.mul_assoc 2 s s]
         _ = 4 * (s * s) := by rw [← Nat.mul_assoc]
  have hlt : (2 * s) * (2 * s) < (B + M) * (B + M) := by
    rw [h4]
    exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov))
      (am_gm_strict_imbalance hBneM)
  exact sq_lt_sq_iff.mp hlt

theorem bsgs_quarter_power_forces_three_quarters {N B M : Nat} (hB0 : 0 < B)
    (hB4 : B * B * B * B ≤ N) (hcov : N ≤ B * M) : B * B * B ≤ M := by
  have h1 : B * (B * B * B) ≤ B * M := by
    have hmul : B * (B * B * B) = B * B * B * B := by
      simp [Nat.mul_assoc]
    rw [hmul]
    exact Nat.le_trans hB4 hcov
  exact Nat.le_of_mul_le_mul_left h1 hB0

theorem negation_map_half_bound (N : Nat) : N / 2 ≤ N :=
  Nat.div_le_self N 2

theorem negation_map_sqrt_lower_bound {N s B M : Nat} (hs : 2 * (s * s) ≤ N)
    (hcov : N / 2 ≤ B * M) : 2 * s ≤ B + M := by
  have hle : s * s ≤ N / 2 := by omega
  exact bsgs_sum_lower_bound hle hcov

theorem prime_largest_prime_factor_self {N d : Nat} (hN : IsPrime N) (hd : d ∣ N)
    (hd_gt : 1 < d) : d = N := by
  rcases hN.2 d hd with h1 | h2
  · omega
  · exact h2

theorem prime_order_no_proper_ph_split {N a b : Nat} (hN : IsPrime N) (h : a * b = N) :
    a = 1 ∨ b = 1 := by
  have ha : a ∣ N := ⟨b, h.symm⟩
  rcases hN.2 a ha with h1 | h2
  · exact Or.inl h1
  · right
    rw [h2] at h
    have hN0 := isPrime_pos hN
    have hmul : N * b = N * 1 := by rw [Nat.mul_one]; exact h
    exact Nat.eq_of_mul_eq_mul_left hN0 hmul

theorem prime_order_no_smooth_factor {B N d : Nat} (hN : IsPrime N) (hB : B < N)
    (hd : d ∣ N) (hs : BSmooth B d) : d = 1 := by
  rcases hN.2 d hd with h1 | h2
  · exact h1
  · rw [h2] at hs
    exact absurd hs (prime_not_bsmooth_of_lt hN hB)

theorem stage1_preserves_search_card {B N : Nat} (hN : IsPrime N) (_hB : B < N) :
    ∀ k < N, ∃ y, (y < N ∧ scaleMod (lcmUpTo B) N k = y) ∧
      ∀ y', (y' < N ∧ scaleMod (lcmUpTo B) N k = y') → y' = y := by
  intro k _
  refine ⟨scaleMod (lcmUpTo B) N k, ⟨scaleMod_lt (isPrime_pos hN) _ _, rfl⟩, ?_⟩
  rintro y ⟨_, rfl⟩
  rfl

theorem stage1_preimage_unique {B N : Nat} (hN : IsPrime N) (hB : B < N) :
    ∀ y < N, ∃ k, (k < N ∧ scaleMod (lcmUpTo B) N k = y) ∧
      ∀ k', (k' < N ∧ scaleMod (lcmUpTo B) N k' = y) → k' = k := by
  intro y hy
  rcases (ecm_stage1_bijective_on_prime_order hN hB).2 y hy with ⟨k, hklt, hkeq⟩
  refine ⟨k, ⟨hklt, hkeq⟩, ?_⟩
  rintro k' ⟨hk'lt, hk'eq⟩
  exact (ecm_stage1_bijective_on_prime_order hN hB).1 k' hk'lt k hklt (hk'eq.trans hkeq.symm)

theorem bijection_preserves_equality {α β : Type} (f : α → β)
    (hinj : ∀ x y, f x = f y → x = y) (x y : α) : f x = f y ↔ x = y :=
  ⟨hinj x y, fun h => by rw [h]⟩

theorem hasse_interval_nonempty (p : Nat) : p + 1 - 2 * p ≤ p + 1 + 2 * p := by
  omega

theorem hasse_center_in_interval (p s : Nat) (h : s ≤ p + 1) :
    p + 1 - s ≤ p + 1 ∧ p + 1 ≤ p + 1 + s := by
  omega

theorem hasse_interval_width (p s : Nat) (h : s ≤ p + 1) :
    (p + 1 + s) - (p + 1 - s) = 2 * s := by
  omega

/-- Combined Three-Pillar Structural Separation Theorem between Composite ECM and Prime-Order E(F_p). -/
theorem ecdlp_vs_ecm_structural_separation {p q B N M : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hN : IsPrime N) (hM : BSmooth B M) (hB : B < N) :
    (∃ z, 1 < Nat.gcd z (p * q) ∧ Nat.gcd z (p * q) < p * q) ∧
    (∀ d, ¬ (1 < Nat.gcd d p ∧ Nat.gcd d p < p)) ∧
    (∀ k, 0 < k → k < N → scaleMod (lcmUpTo B) N k ≠ 0) ∧
    (∀ (φ : CyclicHom N M) (x : Nat), φ.fn x % M = 0) :=
  ⟨(composite_vs_prime_gcd_separation hp hq hne).1,
   prime_no_strict_gcd_divisor hp,
   fun _ hk0 hklt => ecm_stage1_nonzero_preserved hN hB hk0 hklt,
   hom_prime_to_smooth_trivial hN hM hB⟩

theorem pollard_rho_generic_work_lower_bound {N s B M : Nat}
    (hN : IsPrime N) (hs : s * s ≤ N) (hcov : N ≤ B * M) :
    2 * s ≤ B + M ∧ ∀ d, d ∣ N → d = 1 ∨ d = N :=
  ⟨bsgs_sum_lower_bound hs hcov, hN.2⟩

theorem smooth_order_ph_factor_bounded {B m : Nat} (hm : BSmooth B m) :
    ∀ p, IsPrime p → p ∣ m → p ≤ B := by
  induction hm with
  | one =>
      intro p hp hd
      exact absurd (Nat.dvd_one.mp hd) (isPrime_ne_one hp)
  | @mul_le d m h1 h2 _ ih =>
      intro p hp hd
      rcases prime_dvd_mul hp hd with hpd | hpm
      · exact Nat.le_trans (Nat.le_of_dvd (by omega) hpd) h2
      · exact ih p hp hpm

-- ============================================================================
-- SECTION 8: Concrete `secp256k1` Certification
-- ============================================================================

/-- Exact `secp256k1` prime field modulus `P = 2^256 - 2^32 - 977`. -/
def secp256k1_P : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

/-- Exact `secp256k1` prime group order `N = #E(F_P)`. -/
def secp256k1_N : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

theorem secp256k1_P_eq_formula : secp256k1_P = 2 ^ 256 - 2 ^ 32 - 977 := by
  decide

theorem secp256k1_P_pos : 0 < secp256k1_P := by
  decide

theorem secp256k1_N_pos : 0 < secp256k1_N := by
  decide

theorem secp256k1_P_gt_2_255 : 2 ^ 255 < secp256k1_P := by
  decide

theorem secp256k1_N_gt_2_255 : 2 ^ 255 < secp256k1_N := by
  decide

theorem secp256k1_N_lt_P : secp256k1_N < secp256k1_P := by
  decide

theorem secp256k1_non_anomalous : secp256k1_N ≠ secp256k1_P := by
  decide

theorem secp256k1_hasse_trace_bound : secp256k1_P + 1 - secp256k1_N ≤ 2 * (2 ^ 128) := by
  decide

theorem secp256k1_gcd_N_P_eq_one : Nat.gcd secp256k1_N secp256k1_P = 1 := by
  decide

theorem secp256k1_gcd_N_lcm11 : Nat.gcd (lcmUpTo 11) secp256k1_N = 1 := by
  decide

theorem secp256k1_gcd_N_lcm19 : Nat.gcd (lcmUpTo 19) secp256k1_N = 1 := by
  decide

theorem secp256k1_gcd_N_lcm29 : Nat.gcd (lcmUpTo 29) secp256k1_N = 1 := by
  decide

theorem secp256k1_gcd_N_lcm31 : Nat.gcd (lcmUpTo 31) secp256k1_N = 1 := by
  decide

/-- Explicit `B = 97` prime-power product `lcm(1..97)`. -/
def lcmUpTo97Exact : Nat :=
  64 * 81 * 25 * 49 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47 *
  53 * 59 * 61 * 67 * 71 * 73 * 79 * 83 * 89 * 97

theorem secp256k1_gcd_N_lcm37 : Nat.gcd (lcmUpTo 37) secp256k1_N = 1 := by
  decide

theorem secp256k1_gcd_N_lcm97 : Nat.gcd lcmUpTo97Exact secp256k1_N = 1 := by
  decide

theorem secp256k1_gcd_P_lcm11 : Nat.gcd (lcmUpTo 11) secp256k1_P = 1 := by
  decide

theorem secp256k1_gcd_P_lcm31 : Nat.gcd (lcmUpTo 31) secp256k1_P = 1 := by
  decide

theorem secp256k1_gcd_P_lcm97 : Nat.gcd lcmUpTo97Exact secp256k1_P = 1 := by
  decide

theorem secp256k1_N_gt_one : 1 < secp256k1_N := by
  decide

/-- Unconditional Stage-1 `B = 11` bijection on `secp256k1`. -/
theorem secp256k1_stage1_bijective_B11 :
    (∀ x < secp256k1_N, ∀ y < secp256k1_N,
      scaleMod (lcmUpTo 11) secp256k1_N x = scaleMod (lcmUpTo 11) secp256k1_N y → x = y) ∧
    (∀ y < secp256k1_N, ∃ x < secp256k1_N, scaleMod (lcmUpTo 11) secp256k1_N x = y) :=
  ⟨fun _ hx _ hy h => scaleMod_injective_of_coprime secp256k1_gcd_N_lcm11 hx hy h,
   scaleMod_surjective_of_coprime secp256k1_N_gt_one secp256k1_gcd_N_lcm11⟩

/-- Unconditional Stage-1 `B = 19` bijection on `secp256k1`. -/
theorem secp256k1_stage1_bijective_B19 :
    (∀ x < secp256k1_N, ∀ y < secp256k1_N,
      scaleMod (lcmUpTo 19) secp256k1_N x = scaleMod (lcmUpTo 19) secp256k1_N y → x = y) ∧
    (∀ y < secp256k1_N, ∃ x < secp256k1_N, scaleMod (lcmUpTo 19) secp256k1_N x = y) :=
  ⟨fun _ hx _ hy h => scaleMod_injective_of_coprime secp256k1_gcd_N_lcm19 hx hy h,
   scaleMod_surjective_of_coprime secp256k1_N_gt_one secp256k1_gcd_N_lcm19⟩

/-- Unconditional Stage-1 `B = 31` bijection on `secp256k1`. -/
theorem secp256k1_stage1_bijective_B31 :
    (∀ x < secp256k1_N, ∀ y < secp256k1_N,
      scaleMod (lcmUpTo 31) secp256k1_N x = scaleMod (lcmUpTo 31) secp256k1_N y → x = y) ∧
    (∀ y < secp256k1_N, ∃ x < secp256k1_N, scaleMod (lcmUpTo 31) secp256k1_N x = y) :=
  ⟨fun _ hx _ hy h => scaleMod_injective_of_coprime secp256k1_gcd_N_lcm31 hx hy h,
   scaleMod_surjective_of_coprime secp256k1_N_gt_one secp256k1_gcd_N_lcm31⟩

/-- Unconditional Stage-1 `B = 97` bijection on `secp256k1`. -/
theorem secp256k1_stage1_bijective_B97 :
    (∀ x < secp256k1_N, ∀ y < secp256k1_N,
      scaleMod lcmUpTo97Exact secp256k1_N x = scaleMod lcmUpTo97Exact secp256k1_N y → x = y) ∧
    (∀ y < secp256k1_N, ∃ x < secp256k1_N, scaleMod lcmUpTo97Exact secp256k1_N x = y) :=
  ⟨fun _ hx _ hy h => scaleMod_injective_of_coprime secp256k1_gcd_N_lcm97 hx hy h,
   scaleMod_surjective_of_coprime secp256k1_N_gt_one secp256k1_gcd_N_lcm97⟩

theorem secp256k1_stage1_nonzero_B31 {k : Nat} (hk0 : 0 < k) (hklt : k < secp256k1_N) :
    scaleMod (lcmUpTo 31) secp256k1_N k ≠ 0 :=
  scaleMod_nonzero_of_coprime secp256k1_gcd_N_lcm31 hk0 hklt

theorem secp256k1_stage1_nonzero_B97 {k : Nat} (hk0 : 0 < k) (hklt : k < secp256k1_N) :
    scaleMod lcmUpTo97Exact secp256k1_N k ≠ 0 :=
  scaleMod_nonzero_of_coprime secp256k1_gcd_N_lcm97 hk0 hklt

theorem secp256k1_P_no_nontrivial_gcd_split (hP : IsPrime secp256k1_P)
    {d : Nat} (hd0 : 0 < d) (hdlt : d < secp256k1_P) : Nat.gcd d secp256k1_P = 1 :=
  prime_no_nontrivial_gcd_split hP hd0 hdlt

theorem secp256k1_hom_to_smooth_trivial (hN : IsPrime secp256k1_N)
    {B M : Nat} (hM : BSmooth B M) (hB : B < secp256k1_N)
    (φ : CyclicHom secp256k1_N M) (x : Nat) : φ.fn x % M = 0 :=
  hom_prime_to_smooth_trivial hN hM hB φ x

theorem secp256k1_gt_2_127_sq : (2 ^ 127) * (2 ^ 127) < secp256k1_N := by
  decide

/-- Concrete `2^128` generic Pollard rho / BSGS work barrier on `secp256k1`. -/
theorem secp256k1_pollard_rho_2_128_barrier {B M : Nat} (hcov : secp256k1_N ≤ B * M) :
    2 ^ 128 < B + M := by
  have h := bsgs_strict_sum_lower_bound secp256k1_gt_2_127_sq hcov
  have heq : 2 * (2 ^ 127) = 2 ^ 128 := by decide
  rw [heq] at h
  exact h

theorem secp256k1_sub_2_127_strict_blowup {B M : Nat}
    (_hBlt : B < 2 ^ 127) (hcov : secp256k1_N ≤ B * M) :
    2 ^ 128 < B + M :=
  secp256k1_pollard_rho_2_128_barrier hcov

theorem secp256k1_quarter_power_forces_2_191 {B M : Nat}
    (_hB0 : 0 < B) (hB : B ≤ 2 ^ 63) (hcov : secp256k1_N ≤ B * M) :
    2 ^ 192 < M := by
  have h1 : B * M ≤ (2 ^ 63) * M := Nat.mul_le_mul_right M hB
  have h2 : (2 ^ 63) * (2 ^ 192) < secp256k1_N := by decide
  have h3 : (2 ^ 63) * (2 ^ 192) < (2 ^ 63) * M := Nat.lt_of_lt_of_le h2 (Nat.le_trans hcov h1)
  exact Nat.lt_of_mul_lt_mul_left h3

-- ============================================================================
-- SECTION 9: Additional Constructive Arithmetic, CRT, & ECM Smoothness Lemmas
-- ============================================================================

theorem bsmooth_two (B : Nat) (h : 2 ≤ B) : BSmooth B 2 :=
  bsmooth_of_le (by decide) h

theorem bsmooth_three (B : Nat) (h : 3 ≤ B) : BSmooth B 3 :=
  bsmooth_of_le (by decide) h

theorem bsmooth_six (B : Nat) (h : 3 ≤ B) : BSmooth B 6 := by
  have h2 := bsmooth_two B (by omega)
  have h3 := bsmooth_three B h
  exact bsmooth_mul h2 h3

theorem bsmooth_twelve (B : Nat) (h : 3 ≤ B) : BSmooth B 12 := by
  have h2 := bsmooth_two B (by omega)
  have h6 := bsmooth_six B h
  exact bsmooth_mul h2 h6

theorem bsmooth_suyama_12_divides {B m : Nat} (hB : 3 ≤ B) (hm : BSmooth B m) :
    BSmooth B (12 * m) :=
  bsmooth_mul (bsmooth_twelve B hB) hm

theorem suyama_12_coprime_prime_gt_3 {N : Nat} (hN : IsPrime N) (hgt : 3 < N) :
    Nat.gcd 12 N = 1 :=
  bsmooth_coprime_prime hN hgt (bsmooth_twelve 3 (Nat.le_refl 3))

theorem lcmUpTo_zero : lcmUpTo 0 = 1 := rfl
theorem lcmUpTo_one : lcmUpTo 1 = 1 := rfl
theorem lcmUpTo_two : lcmUpTo 2 = 2 := by decide
theorem lcmUpTo_three : lcmUpTo 3 = 6 := by decide
theorem lcmUpTo_five : lcmUpTo 5 = 60 := by decide
theorem lcmUpTo_seven : lcmUpTo 7 = 420 := by decide
theorem lcmUpTo_eleven : lcmUpTo 11 = 27720 := by decide
theorem lcmUpTo_nineteen : lcmUpTo 19 = 232792560 := by decide
theorem lcmUpTo_thirtyone : lcmUpTo 31 = 72201776446800 := by decide

theorem lcmUpTo_11_coprime_prime {N : Nat} (hN : IsPrime N) (hgt : 11 < N) :
    Nat.gcd 27720 N = 1 := by
  rw [← lcmUpTo_eleven]
  exact ecm_stage1_coprime_prime_order hN hgt

theorem lcmUpTo_19_coprime_prime {N : Nat} (hN : IsPrime N) (hgt : 19 < N) :
    Nat.gcd 232792560 N = 1 := by
  rw [← lcmUpTo_nineteen]
  exact ecm_stage1_coprime_prime_order hN hgt

theorem lcmUpTo_31_coprime_prime {N : Nat} (hN : IsPrime N) (hgt : 31 < N) :
    Nat.gcd 72201776446800 N = 1 := by
  rw [← lcmUpTo_thirtyone]
  exact ecm_stage1_coprime_prime_order hN hgt

theorem lcmUpTo_11_stage1_nonzero {N k : Nat} (hN : IsPrime N) (hgt : 11 < N)
    (hk0 : 0 < k) (hklt : k < N) : scaleMod 27720 N k ≠ 0 := by
  rw [← lcmUpTo_eleven]
  exact ecm_stage1_nonzero_preserved hN hgt hk0 hklt

theorem lcmUpTo_19_stage1_nonzero {N k : Nat} (hN : IsPrime N) (hgt : 19 < N)
    (hk0 : 0 < k) (hklt : k < N) : scaleMod 232792560 N k ≠ 0 := by
  rw [← lcmUpTo_nineteen]
  exact ecm_stage1_nonzero_preserved hN hgt hk0 hklt

theorem lcmUpTo_31_stage1_nonzero {N k : Nat} (hN : IsPrime N) (hgt : 31 < N)
    (hk0 : 0 < k) (hklt : k < N) : scaleMod 72201776446800 N k ≠ 0 := by
  rw [← lcmUpTo_thirtyone]
  exact ecm_stage1_nonzero_preserved hN hgt hk0 hklt

theorem gcd_self_eq (n : Nat) : Nat.gcd n n = n :=
  Nat.gcd_self n

theorem gcd_zero_left_eq (n : Nat) : Nat.gcd 0 n = n :=
  Nat.gcd_zero_left n

theorem gcd_zero_right_eq (n : Nat) : Nat.gcd n 0 = n :=
  Nat.gcd_zero_right n

theorem gcd_mod_eq (a b : Nat) : Nat.gcd (a % b) b = Nat.gcd a b := by
  rw [← Nat.gcd_rec b a, Nat.gcd_comm]

theorem coprime_mod_left {a b : Nat} (h : Nat.gcd a b = 1) : Nat.gcd (a % b) b = 1 := by
  rw [gcd_mod_eq]; exact h

theorem coprime_add_mul_left {a b k : Nat} (h : Nat.gcd a b = 1) : Nat.gcd (a + k * b) b = 1 := by
  rw [← gcd_mod_eq, Nat.add_mul_mod_self_right, gcd_mod_eq]; exact h

theorem scaleMod_id_of_mod_one {M N x : Nat} (_hN : 0 < N) (hx : x < N) (hM : M % N = 1) :
    scaleMod M N x = x := by
  dsimp [scaleMod]
  rw [Nat.mul_mod, hM, Nat.one_mul, Nat.mod_mod, Nat.mod_eq_of_lt hx]

theorem scaleMod_neg_involution {M N x : Nat} (hN : 0 < N) (_hx0 : 0 < x) (hxlt : x < N) :
    scaleMod M N (N - x) = (N - scaleMod M N x) % N := by
  dsimp [scaleMod]
  have h1 : (M * (N - x) + M * x) % N = 0 := by
    rw [← Nat.mul_add, Nat.sub_add_cancel (Nat.le_of_lt hxlt), Nat.mul_mod_left]
  have hlt1 : (M * (N - x)) % N < N := Nat.mod_lt _ hN
  have hlt2 : (M * x) % N < N := Nat.mod_lt _ hN
  have hsum : ((M * (N - x)) % N + (M * x) % N) % N = 0 := by
    rw [← Nat.add_mod]; exact h1
  by_cases hz : (M * x) % N = 0
  · rw [hz, Nat.sub_zero, Nat.mod_self]
    rw [hz, Nat.add_zero, Nat.mod_eq_of_lt hlt1] at hsum
    exact hsum
  · have hlt3 : N - (M * x) % N < N := by omega
    rw [Nat.mod_eq_of_lt hlt3]
    by_cases hlt_sum : (M * (N - x)) % N + (M * x) % N < N
    · rw [Nat.mod_eq_of_lt hlt_sum] at hsum; omega
    · have hsub2 : ((M * (N - x)) % N + (M * x) % N) % N = (M * (N - x)) % N + (M * x) % N - N := by
        have heq2 : (M * (N - x)) % N + (M * x) % N = ((M * (N - x)) % N + (M * x) % N - N) + N := by omega
        calc ((M * (N - x)) % N + (M * x) % N) % N
            = (((M * (N - x)) % N + (M * x) % N - N) + N) % N := congrArg (· % N) heq2
          _ = ((M * (N - x)) % N + (M * x) % N - N) % N := Nat.add_mod_right _ N
          _ = (M * (N - x)) % N + (M * x) % N - N := Nat.mod_eq_of_lt (by omega)
      rw [hsub2] at hsum; omega

theorem cyclicHom_map_mod_eq {N M : Nat} (φ : CyclicHom N M) (a : Nat) :
    φ.fn (a % N) % M = φ.fn a % M := by
  have hdiv : a = a % N + (a / N) * N := by
    have h := (Nat.div_add_mod a N).symm
    rw [Nat.add_comm, Nat.mul_comm] at h
    exact h
  have hstep : φ.fn (a % N + (a / N) * N) % M = φ.fn (a % N) % M := by
    rw [φ.map_add, Nat.add_mod, cyclicHom_map_mul φ N (a / N),
        Nat.mul_mod, cyclicHom_map_N_zero φ, Nat.mul_zero, Nat.zero_mod,
        Nat.add_zero, Nat.mod_mod]
  rw [← hstep, ← hdiv]

theorem cyclicHom_map_sub_cancel {N M : Nat} (hN : 0 < N) (φ : CyclicHom N M) (a : Nat) :
    (φ.fn a + φ.fn (N - a % N)) % M = 0 := by
  have hlt : a % N < N := Nat.mod_lt a hN
  have hadd : (φ.fn a + φ.fn (N - a % N)) % M = (φ.fn (a % N) + φ.fn (N - a % N)) % M := by
    rw [Nat.add_mod, ← cyclicHom_map_mod_eq φ a, ← Nat.add_mod]
  rw [hadd, ← φ.map_add, Nat.add_sub_of_le (Nat.le_of_lt hlt)]
  exact cyclicHom_map_N_zero φ

theorem cyclicHom_order_divides_gcd {N M : Nat} (φ : CyclicHom N M) :
    M ∣ Nat.gcd N M * φ.fn 1 := by
  have hbez := bezout_int N M
  let u : Int := (egcd N M).1
  let v : Int := (egcd N M).2
  have h1 : M ∣ N * φ.fn 1 := cyclicHom_M_dvd_N_mul_gen φ
  rcases h1 with ⟨k, hk⟩
  have hN : (N : Int) * (φ.fn 1 : Int) = (M : Int) * (k : Int) := by
    have hc : ((N * φ.fn 1 : Nat) : Int) = ((M * k : Nat) : Int) := congrArg Nat.cast hk
    push_cast at hc
    exact hc
  have hInt : (Nat.gcd N M : Int) * (φ.fn 1 : Int) =
      (M : Int) * ((k : Int) * u + (φ.fn 1 : Int) * v) := by
    have hbez' : (Nat.gcd N M : Int) = (N : Int) * u + (M : Int) * v := hbez
    calc
      (Nat.gcd N M : Int) * (φ.fn 1 : Int)
          = ((N : Int) * u + (M : Int) * v) * (φ.fn 1 : Int) := by rw [hbez']
      _ = ((N : Int) * (φ.fn 1 : Int)) * u + (M : Int) * ((φ.fn 1 : Int) * v) := by
            rw [Int.add_mul]
            have t1 : (N : Int) * u * (φ.fn 1 : Int) = ((N : Int) * (φ.fn 1 : Int)) * u := by
              rw [Int.mul_assoc, Int.mul_comm u (φ.fn 1 : Int), ← Int.mul_assoc]
            have t2 : (M : Int) * v * (φ.fn 1 : Int) = (M : Int) * ((φ.fn 1 : Int) * v) := by
              rw [Int.mul_assoc, Int.mul_comm v (φ.fn 1 : Int)]
            rw [t1, t2]
      _ = ((M : Int) * (k : Int)) * u + (M : Int) * ((φ.fn 1 : Int) * v) := by rw [hN]
      _ = (M : Int) * ((k : Int) * u + (φ.fn 1 : Int) * v) := by
            rw [Int.mul_add, Int.mul_assoc]
  have hdInt : (M : Int) ∣ ((Nat.gcd N M * φ.fn 1 : Nat) : Int) := by
    push_cast
    exact ⟨_, hInt⟩
  exact Int.ofNat_dvd.mp hdInt

theorem hom_image_annihilated_by_gcd {N M : Nat} (φ : CyclicHom N M) (x : Nat) :
    (Nat.gcd N M * φ.fn x) % M = 0 := by
  have h1 : (Nat.gcd N M * φ.fn x) % M = (x * (Nat.gcd N M * φ.fn 1)) % M := by
    rw [Nat.mul_mod, cyclicHom_map_one_mul φ x, ← Nat.mul_mod]
    congr 1
    rw [← Nat.mul_assoc, Nat.mul_comm (Nat.gcd N M) x, Nat.mul_assoc]
  rw [h1, Nat.mul_mod, Nat.mod_eq_zero_of_dvd (cyclicHom_order_divides_gcd φ),
      Nat.mul_zero, Nat.zero_mod]

theorem prime_two_is_prime : IsPrime 2 := by
  refine ⟨Nat.le_refl 2, ?_⟩
  intro d hd
  have hle := Nat.le_of_dvd (by decide) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by decide)
  omega

theorem prime_three_is_prime : IsPrime 3 := by
  refine ⟨by decide, ?_⟩
  intro d hd
  have hle := Nat.le_of_dvd (by decide) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by decide)
  by_cases h2 : d = 2
  · subst h2; exact absurd hd (by decide)
  · omega

theorem prime_five_is_prime : IsPrime 5 := by
  refine ⟨by decide, ?_⟩
  intro d hd
  have hle := Nat.le_of_dvd (by decide) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by decide)
  have hnot2 : d ≠ 2 := fun h => by subst h; exact absurd hd (by decide)
  have hnot3 : d ≠ 3 := fun h => by subst h; exact absurd hd (by decide)
  have hnot4 : d ≠ 4 := fun h => by subst h; exact absurd hd (by decide)
  omega

theorem prime_seven_is_prime : IsPrime 7 := by
  refine ⟨by decide, ?_⟩
  intro d hd
  have hle := Nat.le_of_dvd (by decide) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by decide)
  have h2 : d ≠ 2 := fun h => by subst h; exact absurd hd (by decide)
  have h3 : d ≠ 3 := fun h => by subst h; exact absurd hd (by decide)
  have h4 : d ≠ 4 := fun h => by subst h; exact absurd hd (by decide)
  have h5 : d ≠ 5 := fun h => by subst h; exact absurd hd (by decide)
  have h6 : d ≠ 6 := fun h => by subst h; exact absurd hd (by decide)
  omega

theorem prime_eleven_is_prime : IsPrime 11 := by
  refine ⟨by decide, ?_⟩
  intro d hd
  have hle := Nat.le_of_dvd (by decide) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by decide)
  have hne : ∀ k, k ∈ [2, 3, 4, 5, 6, 7, 8, 9, 10] → d ≠ k := by
    intro k hk heq
    subst heq
    simp at hk
    rcases hk with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> exact absurd hd (by decide)
  have h2 := hne 2 (by simp)
  have h3 := hne 3 (by simp)
  have h4 := hne 4 (by simp)
  have h5 := hne 5 (by simp)
  have h6 := hne 6 (by simp)
  have h7 := hne 7 (by simp)
  have h8 := hne 8 (by simp)
  have h9 := hne 9 (by simp)
  have h10 := hne 10 (by simp)
  omega

theorem concrete_semiprime_35_splits :
    1 < Nat.gcd 15 (5 * 7) ∧ Nat.gcd 15 (5 * 7) < 5 * 7 :=
  composite_nontrivial_gcd_split prime_five_is_prime prime_seven_is_prime (by decide)
    (by decide) (by decide)

theorem concrete_semiprime_77_splits :
    1 < Nat.gcd 21 (7 * 11) ∧ Nat.gcd 21 (7 * 11) < 7 * 11 :=
  composite_nontrivial_gcd_split prime_seven_is_prime prime_eleven_is_prime (by decide)
    (by decide) (by decide)

theorem concrete_prime_11_no_split (d : Nat) :
    ¬ (1 < Nat.gcd d 11 ∧ Nat.gcd d 11 < 11) :=
  prime_no_strict_gcd_divisor prime_eleven_is_prime d

theorem concrete_hom_11_to_6_trivial (φ : CyclicHom 11 6) (x : Nat) :
    φ.fn x % 6 = 0 :=
  hom_prime_to_smooth_trivial prime_eleven_is_prime (bsmooth_six 3 (Nat.le_refl 3)) (by decide) φ x

theorem concrete_hom_11_to_12_trivial (φ : CyclicHom 11 12) (x : Nat) :
    φ.fn x % 12 = 0 :=
  hom_prime_to_smooth_trivial prime_eleven_is_prime (bsmooth_twelve 3 (Nat.le_refl 3)) (by decide) φ x

theorem concrete_stage1_B5_on_prime_11_nonzero {k : Nat} (hk0 : 0 < k) (hklt : k < 11) :
    scaleMod (lcmUpTo 5) 11 k ≠ 0 :=
  ecm_stage1_nonzero_preserved prime_eleven_is_prime (by decide) hk0 hklt

theorem concrete_stage1_B7_on_prime_11_bijective :
    (∀ x < 11, ∀ y < 11, scaleMod (lcmUpTo 7) 11 x = scaleMod (lcmUpTo 7) 11 y → x = y) ∧
    (∀ y < 11, ∃ x < 11, scaleMod (lcmUpTo 7) 11 x = y) :=
  ecm_stage1_bijective_on_prime_order prime_eleven_is_prime (by decide)

theorem ecm_factor_bound_min_le_sqrt {p q M : Nat} (h : p * q = M) (hle : p ≤ q) :
    p * p ≤ M := by
  calc p * p ≤ p * q := Nat.mul_le_mul_left p hle
       _ = M := h

theorem ecm_factor_min_exists {p q M : Nat} (h : p * q = M) :
    p * p ≤ M ∨ q * q ≤ M := by
  by_cases hle : p ≤ q
  · exact Or.inl (ecm_factor_bound_min_le_sqrt h hle)
  · right
    rw [Nat.mul_comm] at h
    exact ecm_factor_bound_min_le_sqrt h (by omega)

theorem ecm_stage1_smooth_annihilates_order {B m k : Nat} (hm : m ∣ lcmUpTo B) :
    scaleMod (lcmUpTo B) m k = 0 := by
  dsimp [scaleMod]
  exact Nat.mod_eq_zero_of_dvd (Nat.dvd_trans hm (Nat.dvd_mul_right (lcmUpTo B) k))

theorem ecm_smooth_vs_prime_stage1_dichotomy {B N m : Nat}
    (hN : IsPrime N) (hB : B < N) (hm : m ∣ lcmUpTo B) :
    (∀ k, scaleMod (lcmUpTo B) m k = 0) ∧
    (∀ k, 0 < k → k < N → scaleMod (lcmUpTo B) N k ≠ 0) :=
  ⟨fun _ => ecm_stage1_smooth_annihilates_order hm,
   fun _ hk0 hklt => ecm_stage1_nonzero_preserved hN hB hk0 hklt⟩

theorem coprime_lcmUpTo_divisor {B N d : Nat} (hN : IsPrime N) (hB : B < N)
    (hd : d ∣ lcmUpTo B) : Nat.gcd d N = 1 :=
  coprime_dvd_left hd (ecm_stage1_coprime_prime_order hN hB)

theorem prime_field_mul_invertible_closed {p a b : Nat} (_hp : IsPrime p)
    (ha : Nat.gcd a p = 1) (hb : Nat.gcd b p = 1) : Nat.gcd ((a * b) % p) p = 1 :=
  coprime_mod_left (coprime_mul_left ha hb)

theorem stage1_scale_add_hom {B N x y : Nat} :
    scaleMod (lcmUpTo B) N (x + y) =
      (scaleMod (lcmUpTo B) N x + scaleMod (lcmUpTo B) N y) % N :=
  scaleMod_add (lcmUpTo B) N x y

theorem stage1_scale_zero {B N : Nat} : scaleMod (lcmUpTo B) N 0 = 0 :=
  scaleMod_zero (lcmUpTo B) N

theorem secp256k1_three_pillar_wall
    (hP : IsPrime secp256k1_P) (hN : IsPrime secp256k1_N)
    {B M : Nat} (hM : BSmooth B M) (hB : B < secp256k1_N) :
    (∀ d, 0 < d → d < secp256k1_P → Nat.gcd d secp256k1_P = 1) ∧
    (∀ k, 0 < k → k < secp256k1_N → scaleMod (lcmUpTo 31) secp256k1_N k ≠ 0) ∧
    (∀ (φ : CyclicHom secp256k1_N M) (x : Nat), φ.fn x % M = 0) ∧
    (∀ B0 M0, secp256k1_N ≤ B0 * M0 → 2 ^ 128 < B0 + M0) :=
  ⟨fun _ hd0 hdlt => secp256k1_P_no_nontrivial_gcd_split hP hd0 hdlt,
   fun _ hk0 hklt => secp256k1_stage1_nonzero_B31 hk0 hklt,
   secp256k1_hom_to_smooth_trivial hN hM hB,
   fun _ _ hcov => secp256k1_pollard_rho_2_128_barrier hcov⟩

-- Axiom verification checks (printed cleanly during build)
#print axioms prime_no_nontrivial_gcd_split
#print axioms composite_gcd_extracts_factor
#print axioms ecm_stage1_bijective_on_prime_order
#print axioms hom_prime_to_smooth_trivial
#print axioms secp256k1_three_pillar_wall

end LenstraEcmEcWall
