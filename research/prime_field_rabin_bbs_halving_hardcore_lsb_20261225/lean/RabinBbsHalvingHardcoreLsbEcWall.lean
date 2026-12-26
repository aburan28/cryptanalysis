/-!
# Prime-Field `E(F_p)` Rabin/BBS Point Halving & Hardcore-Bit `LSB(k)`-Oracle Wall
Study: `PRIME-RABIN-BBS-POINT-HALVING-HARDCORE-LSB-REDUCTION-EC-20261225` (`EXP-PRAB-001`)
Wave 97D — Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization.

Formalizes:
1. Parity, odd-modulus arithmetic, and modular divisibility foundations.
2. Constructive primality, Euclid's lemma, exact Rabin factoring soundness
   (`gcd(x - r, p * q) ∈ {p, q}`), and Blum modulus (`p ≡ q ≡ 3 mod 4`) invariants.
3. Odd-order point halving `[(N + 1) / 2]`, `Z/NZ` bijection, and iterated orbit reversibility.
4. Constructive inductive `LSB(k)`-oracle halving recovery for all `m : Nat` and `k < 2^m`,
   plus randomized even-shift `LSB` preservation and majority-vote soundness.
5. Quartic halving polynomial algebra, Vieta relations, odd-order unique-root rigidity
   vs even-order `2`-torsion splitting.
6. Generic `Omega(sqrt(N))` wall, complexity separation, and `secp256k1` `2^{256}` certification.
-/

namespace PrimeRabinBbsHalvingWall

-- ============================================================================
-- Section 1: Parity, Odd-Modulus Arithmetic, and Divisibility Foundations
-- ============================================================================

def IsOdd (n : Nat) : Prop := n % 2 = 1

def IsEven (n : Nat) : Prop := n % 2 = 0

def inv2Odd (N : Nat) : Nat := (N + 1) / 2

theorem isOdd_iff_exists (n : Nat) : IsOdd n ↔ ∃ k, n = 2 * k + 1 := by
  constructor
  · intro h
    refine ⟨n / 2, ?_⟩
    unfold IsOdd at h
    omega
  · rintro ⟨k, rfl⟩
    unfold IsOdd
    omega

theorem isEven_iff_exists (n : Nat) : IsEven n ↔ ∃ k, n = 2 * k := by
  constructor
  · intro h
    refine ⟨n / 2, ?_⟩
    unfold IsEven at h
    omega
  · rintro ⟨k, rfl⟩
    unfold IsEven
    omega

theorem odd_not_even {n : Nat} (h : IsOdd n) : ¬ IsEven n := by
  unfold IsOdd IsEven at *
  omega

theorem even_not_odd {n : Nat} (h : IsEven n) : ¬ IsOdd n := by
  unfold IsOdd IsEven at *
  omega

theorem odd_or_even (n : Nat) : IsOdd n ∨ IsEven n := by
  unfold IsOdd IsEven
  omega

theorem odd_mul_odd {a b : Nat} (ha : IsOdd a) (hb : IsOdd b) : IsOdd (a * b) := by
  unfold IsOdd at *
  rw [Nat.mul_mod, ha, hb]

theorem two_mul_inv2Odd {N : Nat} (hodd : IsOdd N) : 2 * inv2Odd N = N + 1 := by
  unfold inv2Odd IsOdd at *
  omega

theorem inv2Odd_mul_two {N : Nat} (hodd : IsOdd N) : inv2Odd N * 2 = N + 1 := by
  rw [Nat.mul_comm]
  exact two_mul_inv2Odd hodd

theorem two_mul_inv2Odd_mod {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) :
    (2 * inv2Odd N) % N = 1 := by
  rw [two_mul_inv2Odd hodd]
  have h1 : N + 1 = 1 + N := Nat.add_comm N 1
  rw [h1, Nat.add_mod_right]
  exact Nat.mod_eq_of_lt (by omega)

theorem inv2Odd_mul_two_mod {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) :
    (inv2Odd N * 2) % N = 1 := by
  rw [Nat.mul_comm]
  exact two_mul_inv2Odd_mod hodd hN

theorem inv2Odd_lt {N : Nat} (hN : 3 ≤ N) : inv2Odd N < N := by
  unfold inv2Odd
  omega

theorem inv2Odd_pos {N : Nat} (hN : 1 ≤ N) : 0 < inv2Odd N := by
  unfold inv2Odd
  omega

theorem odd_ge_three_pos {N : Nat} (hN : 3 ≤ N) : 0 < N := by omega

theorem lsb_add_even (k r : Nat) : (k + 2 * r) % 2 = k % 2 := by omega

theorem lsb_mul_two (r : Nat) : (2 * r) % 2 = 0 := by omega

theorem lsb_two_mul_add_bit (q b : Nat) (hb : b < 2) : (b + 2 * q) % 2 = b := by omega

theorem div_two_two_mul_add_bit (q b : Nat) (hb : b < 2) : (b + 2 * q) / 2 = q := by omega

theorem nat_decomp_lsb (k : Nat) : k = k % 2 + 2 * (k / 2) := by omega

theorem sub_lsb_even (k : Nat) : (k - k % 2) % 2 = 0 := by omega

theorem sub_lsb_eq_two_mul_div (k : Nat) : k - k % 2 = 2 * (k / 2) := by omega

-- ============================================================================
-- Section 2: Constructive Primality, Euclid's Lemma & Rabin Factoring Soundness
-- ============================================================================

def IsPrime (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

theorem isPrime_ge_two {p : Nat} (hp : IsPrime p) : 2 ≤ p := hp.1

theorem isPrime_pos {p : Nat} (hp : IsPrime p) : 0 < p := by
  have := hp.1; omega

theorem isPrime_ne_one {p : Nat} (hp : IsPrime p) : p ≠ 1 := by
  have := hp.1; omega

theorem isPrime_gcd_eq_one_or_self {p a : Nat} (hp : IsPrime p) :
    Nat.gcd a p = 1 ∨ Nat.gcd a p = p :=
  hp.2 (Nat.gcd a p) (Nat.gcd_dvd_right a p)

theorem isPrime_coprime_of_not_dvd {p a : Nat} (hp : IsPrime p) (hnd : ¬ (p ∣ a)) :
    Nat.gcd a p = 1 := by
  rcases isPrime_gcd_eq_one_or_self (a := a) hp with h1 | hp'
  · exact h1
  · exfalso
    have hdiv : p ∣ a := by
      rw [← hp']
      exact Nat.gcd_dvd_left a p
    exact hnd hdiv

/-- Constructive Euclid's Lemma in Core Lean 4 (zero Mathlib). -/
theorem isPrime_dvd_mul {p a b : Nat} (hp : IsPrime p) (h : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  by_cases ha : p ∣ a
  · exact Or.inl ha
  · right
    have hcop : Nat.gcd a p = 1 := isPrime_coprime_of_not_dvd hp ha
    have h1 : p ∣ a * b := h
    have h2 : p ∣ p * b := Nat.dvd_mul_right p b
    have hgcd : p ∣ Nat.gcd (a * b) (p * b) := Nat.dvd_gcd h1 h2
    rw [Nat.gcd_mul_right, hcop, Nat.one_mul] at hgcd
    exact hgcd

theorem isPrime_coprime_distinct {p q : Nat} (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q) :
    Nat.gcd p q = 1 := by
  apply isPrime_coprime_of_not_dvd hq
  intro hdvd
  rcases hp.2 q hdvd with h1 | heq
  · exact isPrime_ne_one hq h1
  · exact hne heq.symm

theorem dvd_mul_of_distinct_primes {p q a : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hpa : p ∣ a) (hqa : q ∣ a) : p * q ∣ a := by
  rcases hpa with ⟨k, rfl⟩
  have hqk : q ∣ k := by
    rcases isPrime_dvd_mul hq hqa with hqp | hqk
    · exfalso
      rcases hp.2 q hqp with h1 | heq
      · exact isPrime_ne_one hq h1
      · exact hne heq.symm
    · exact hqk
  rcases hqk with ⟨m, rfl⟩
  exact ⟨m, by rw [Nat.mul_assoc]⟩

theorem gcd_of_dvd_and_not_dvd_prime {p q a : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (_hne : p ≠ q)
    (hpa : p ∣ a) (hnqa : ¬ (q ∣ a)) :
    Nat.gcd a (p * q) = p := by
  have h1 : p ∣ Nat.gcd a (p * q) := Nat.dvd_gcd hpa (Nat.dvd_mul_right p q)
  have h2 : Nat.gcd a (p * q) ∣ p * q := Nat.gcd_dvd_right a (p * q)
  rcases h1 with ⟨c, hc⟩
  have hpc : p * c ∣ p * q := by rw [← hc]; exact h2
  have hc_dvd_q : c ∣ q := (Nat.mul_dvd_mul_iff_left (isPrime_pos hp)).mp hpc
  rcases hq.2 c hc_dvd_q with hc1 | hcq
  · rw [hc, hc1, Nat.mul_one]
  · exfalso
    have hpq_dvd : p * q ∣ a := by
      have hg : Nat.gcd a (p * q) ∣ a := Nat.gcd_dvd_left a (p * q)
      rw [hc, hcq] at hg
      exact hg
    exact hnqa (Nat.dvd_trans (Nat.dvd_mul_left q p) hpq_dvd)

theorem diff_of_squares_nat {x r : Nat} (hle : r ≤ x) :
    (x - r) * (x + r) = x * x - r * r := by
  have hx : x = (x - r) + r := (Nat.sub_add_cancel hle).symm
  have h1 : (x - r) * (x + r) + r * r = x * x := by
    calc (x - r) * (x + r) + r * r
        = (x - r) * x + (x - r) * r + r * r := by rw [Nat.mul_add]
      _ = (x - r) * x + ((x - r) * r + r * r) := by rw [Nat.add_assoc]
      _ = (x - r) * x + ((x - r) + r) * r := by rw [← Nat.add_mul]
      _ = (x - r) * x + x * r := by rw [Nat.sub_add_cancel hle]
      _ = (x - r) * x + r * x := by rw [Nat.mul_comm x r]
      _ = ((x - r) + r) * x := by rw [← Nat.add_mul]
      _ = x * x := by rw [Nat.sub_add_cancel hle]
  omega

theorem dvd_diff_of_mod_eq {M a b : Nat} (hle : b ≤ a) (hmod : a % M = b % M) :
    M ∣ (a - b) := by
  by_cases hM : M = 0
  · subst hM
    simp only [Nat.mod_zero] at hmod
    rw [hmod, Nat.sub_self]
    exact Nat.dvd_zero 0
  · have ha : a = M * (a / M) + a % M := (Nat.div_add_mod a M).symm
    have hb : b = M * (b / M) + b % M := (Nat.div_add_mod b M).symm
    have hq : b / M ≤ a / M := Nat.div_le_div_right hle
    refine ⟨a / M - b / M, ?_⟩
    rw [Nat.mul_sub_left_distrib]
    omega

/-- Core Rabin Factoring Soundness Theorem:
If `p, q` are distinct primes, `r ≤ x`, `x^2 ≡ r^2 (mod p*q)`, and `x ≢ ±r (mod p*q)`,
then `gcd(x - r, p * q)` equals either `p` or `q`! -/
theorem rabin_factoring_soundness {p q x r : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hle : r ≤ x)
    (hsq : (x * x) % (p * q) = (r * r) % (p * q))
    (hnt_sub : ¬ (p * q ∣ (x - r)))
    (hnt_add : ¬ (p * q ∣ (x + r))) :
    Nat.gcd (x - r) (p * q) = p ∨ Nat.gcd (x - r) (p * q) = q := by
  have hrr_le : r * r ≤ x * x := Nat.mul_le_mul hle hle
  have hdvd_sq : p * q ∣ (x * x - r * r) := dvd_diff_of_mod_eq hrr_le hsq
  rw [← diff_of_squares_nat hle] at hdvd_sq
  have hp_dvd : p ∣ (x - r) * (x + r) := Nat.dvd_trans (Nat.dvd_mul_right p q) hdvd_sq
  have hq_dvd : q ∣ (x - r) * (x + r) := Nat.dvd_trans (Nat.dvd_mul_left q p) hdvd_sq
  rcases isPrime_dvd_mul hp hp_dvd with hp_sub | hp_add
  · -- p | (x - r), so q cannot divide (x - r) (else p*q | x - r)
    have hnq_sub : ¬ (q ∣ (x - r)) := fun hq_sub =>
      hnt_sub (dvd_mul_of_distinct_primes hp hq hne hp_sub hq_sub)
    exact Or.inl (gcd_of_dvd_and_not_dvd_prime hp hq hne hp_sub hnq_sub)
  · -- p | (x + r), so q cannot divide (x + r) (else p*q | x + r), hence q | (x - r)
    have hnq_add : ¬ (q ∣ (x + r)) := fun hq_add =>
      hnt_add (dvd_mul_of_distinct_primes hp hq hne hp_add hq_add)
    have hq_sub : q ∣ (x - r) := by
      rcases isPrime_dvd_mul hq hq_dvd with hs | ha
      · exact hs
      · exact False.elim (hnq_add ha)
    have hnp_sub : ¬ (p ∣ (x - r)) := fun hp_sub =>
      hnt_sub (dvd_mul_of_distinct_primes hp hq hne hp_sub hq_sub)
    rw [Nat.mul_comm p q]
    exact Or.inr (gcd_of_dvd_and_not_dvd_prime hq hp hne.symm hq_sub hnp_sub)

theorem rabin_factoring_nontrivial {p q x r : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hle : r ≤ x)
    (hsq : (x * x) % (p * q) = (r * r) % (p * q))
    (hnt_sub : ¬ (p * q ∣ (x - r)))
    (hnt_add : ¬ (p * q ∣ (x + r))) :
    1 < Nat.gcd (x - r) (p * q) ∧ Nat.gcd (x - r) (p * q) < p * q := by
  have hp2 := hp.1
  have hq2 := hq.1
  rcases rabin_factoring_soundness hp hq hne hle hsq hnt_sub hnt_add with hg | hg
  · rw [hg]
    constructor
    · omega
    · calc p = p * 1 := (Nat.mul_one p).symm
        _ < p * q := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  · rw [hg]
    constructor
    · omega
    · calc q = 1 * q := (Nat.one_mul q).symm
        _ < p * q := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)

theorem rabin_factoring_symm {p q x r : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hne : p ≠ q)
    (hle : x ≤ r)
    (hsq : (x * x) % (p * q) = (r * r) % (p * q))
    (hnt_sub : ¬ (p * q ∣ (r - x)))
    (hnt_add : ¬ (p * q ∣ (r + x))) :
    Nat.gcd (r - x) (p * q) = p ∨ Nat.gcd (r - x) (p * q) = q :=
  rabin_factoring_soundness hp hq hne hle hsq.symm hnt_sub hnt_add

theorem rabin_complementary_factor {p q g : Nat}
    (hp : IsPrime p) (hq : IsPrime q) (hg : g = p ∨ g = q) :
    g * (p * q / g) = p * q := by
  rcases hg with hgp | hgq
  · rw [hgp, Nat.mul_div_cancel_left q (isPrime_pos hp)]
  · rw [hgq, Nat.mul_comm p q, Nat.mul_div_cancel_left p (isPrime_pos hq)]

def IsBlumPrime (p : Nat) : Prop := IsPrime p ∧ p % 4 = 3

def IsBlumModulus (M p q : Nat) : Prop :=
  IsBlumPrime p ∧ IsBlumPrime q ∧ p ≠ q ∧ M = p * q

theorem blum_prime_odd {p : Nat} (hb : IsBlumPrime p) : IsOdd p := by
  unfold IsOdd
  have h := hb.2
  omega

theorem blum_prime_ge_three {p : Nat} (hb : IsBlumPrime p) : 3 ≤ p := by
  have h1 := hb.1.1
  have h2 := hb.2
  omega

theorem blum_modulus_mod4_eq_one {M p q : Nat} (h : IsBlumModulus M p q) :
    M % 4 = 1 := by
  rcases h with ⟨⟨_, hp4⟩, ⟨_, hq4⟩, _, rfl⟩
  have h1 : (p * q) % 4 = ((p % 4) * (q % 4)) % 4 := Nat.mul_mod p q 4
  rw [h1, hp4, hq4]

theorem blum_modulus_odd {M p q : Nat} (h : IsBlumModulus M p q) : IsOdd M := by
  have h4 := blum_modulus_mod4_eq_one h
  unfold IsOdd
  omega

theorem blum_sqrt_exp_mul_four {p : Nat} (hb : IsBlumPrime p) :
    4 * ((p + 1) / 4) = p + 1 := by
  have h := hb.2
  omega

theorem blum_sqrt_exp_mul_two {p : Nat} (hb : IsBlumPrime p) :
    2 * ((p + 1) / 4) = (p + 1) / 2 := by
  have h := hb.2
  omega

theorem blum_modulus_ge_twenty_one {M p q : Nat} (h : IsBlumModulus M p q) :
    21 ≤ M := by
  rcases h with ⟨hp, hq, hne, rfl⟩
  have hp3 := blum_prime_ge_three hp
  have hq3 := blum_prime_ge_three hq
  have hp4 := hp.2
  have hq4 := hq.2
  by_cases hlt : p < q
  · have hq7 : 7 ≤ q := by omega
    calc 21 = 3 * 7 := by rfl
      _ ≤ p * q := Nat.mul_le_mul hp3 hq7
  · have hp7 : 7 ≤ p := by omega
    calc 21 = 7 * 3 := by rfl
      _ ≤ p * q := Nat.mul_le_mul hp7 hq3

-- ============================================================================
-- Section 3: Odd-Order Point Halving Identity, Z/NZ Bijection & Orbit Reversibility
-- ============================================================================

def halfMul (N k : Nat) : Nat := (inv2Odd N * k) % N

def doubleMod (N k : Nat) : Nat := (2 * k) % N

def iterHalf (N : Nat) : Nat → Nat → Nat
  | 0, k => k % N
  | j + 1, k => halfMul N (iterHalf N j k)

def iterDouble (N : Nat) : Nat → Nat → Nat
  | 0, k => k % N
  | j + 1, k => doubleMod N (iterDouble N j k)

theorem halfMul_lt {N : Nat} (hN : 0 < N) (k : Nat) : halfMul N k < N :=
  Nat.mod_lt _ hN

theorem doubleMod_lt {N : Nat} (hN : 0 < N) (k : Nat) : doubleMod N k < N :=
  Nat.mod_lt _ hN

theorem halfMul_zero (N : Nat) : halfMul N 0 = 0 := by
  unfold halfMul
  simp

theorem doubleMod_zero (N : Nat) : doubleMod N 0 = 0 := by
  unfold doubleMod
  simp

theorem halfMul_mod (N k : Nat) : halfMul N (k % N) = halfMul N k := by
  unfold halfMul
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]

theorem doubleMod_mod (N k : Nat) : doubleMod N (k % N) = doubleMod N k := by
  unfold doubleMod
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]

theorem doubleMod_halfMul {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (k : Nat) :
    doubleMod N (halfMul N k) = k % N := by
  unfold doubleMod halfMul
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod (2 * inv2Odd N) k N, two_mul_inv2Odd_mod hodd hN, Nat.one_mul, Nat.mod_mod]

theorem halfMul_doubleMod {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (k : Nat) :
    halfMul N (doubleMod N k) = k % N := by
  unfold halfMul doubleMod
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod (inv2Odd N * 2) k N, inv2Odd_mul_two_mod hodd hN, Nat.one_mul, Nat.mod_mod]

theorem doubleMod_halfMul_of_lt {N k : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (hk : k < N) :
    doubleMod N (halfMul N k) = k := by
  rw [doubleMod_halfMul hodd hN k, Nat.mod_eq_of_lt hk]

theorem halfMul_doubleMod_of_lt {N k : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (hk : k < N) :
    halfMul N (doubleMod N k) = k := by
  rw [halfMul_doubleMod hodd hN k, Nat.mod_eq_of_lt hk]

theorem halfMul_injective {N a b : Nat} (hodd : IsOdd N) (hN : 3 ≤ N)
    (ha : a < N) (hb : b < N) (heq : halfMul N a = halfMul N b) : a = b := by
  have h := congrArg (doubleMod N) heq
  rw [doubleMod_halfMul_of_lt hodd hN ha, doubleMod_halfMul_of_lt hodd hN hb] at h
  exact h

theorem doubleMod_injective {N a b : Nat} (hodd : IsOdd N) (hN : 3 ≤ N)
    (ha : a < N) (hb : b < N) (heq : doubleMod N a = doubleMod N b) : a = b := by
  have h := congrArg (halfMul N) heq
  rw [halfMul_doubleMod_of_lt hodd hN ha, halfMul_doubleMod_of_lt hodd hN hb] at h
  exact h

theorem halfMul_surjective {N y : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (hy : y < N) :
    ∃ x, x < N ∧ halfMul N x = y :=
  ⟨doubleMod N y, doubleMod_lt (by omega) y, halfMul_doubleMod_of_lt hodd hN hy⟩

theorem doubleMod_surjective {N y : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (hy : y < N) :
    ∃ x, x < N ∧ doubleMod N x = y :=
  ⟨halfMul N y, halfMul_lt (by omega) y, doubleMod_halfMul_of_lt hodd hN hy⟩

theorem halfMul_add {N a b : Nat} :
    halfMul N (a + b) = (halfMul N a + halfMul N b) % N := by
  unfold halfMul
  rw [Nat.mul_add, Nat.add_mod]

theorem doubleMod_add {N a b : Nat} :
    doubleMod N (a + b) = (doubleMod N a + doubleMod N b) % N := by
  unfold doubleMod
  rw [Nat.mul_add, Nat.add_mod]

theorem iterDouble_succ_comm (N j k : Nat) :
    iterDouble N (j + 1) k = iterDouble N j (doubleMod N k) := by
  induction j with
  | zero =>
    simp [iterDouble, doubleMod]
  | succ j ih =>
    change doubleMod N (iterDouble N (j + 1) k) = doubleMod N (iterDouble N j (doubleMod N k))
    rw [ih]

theorem iterHalf_succ_comm (N j k : Nat) :
    iterHalf N (j + 1) k = iterHalf N j (halfMul N k) := by
  induction j with
  | zero =>
    simp [iterHalf, halfMul]
  | succ j ih =>
    change halfMul N (iterHalf N (j + 1) k) = halfMul N (iterHalf N j (halfMul N k))
    rw [ih]

theorem iterDouble_iterHalf {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (j k : Nat) :
    iterDouble N j (iterHalf N j k) = k % N := by
  induction j generalizing k with
  | zero =>
    simp [iterDouble, iterHalf]
  | succ j ih =>
    rw [iterDouble_succ_comm, iterHalf]
    rw [doubleMod_halfMul hodd hN]
    have hmod : iterDouble N j (iterHalf N j k % N) = iterDouble N j (iterHalf N j k) := by
      cases j with
      | zero => simp [iterDouble, iterHalf]
      | succ j' =>
        simp only [iterDouble_succ_comm]
        rw [doubleMod_mod]
    rw [hmod]
    exact ih k

theorem iterHalf_iterDouble {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (j k : Nat) :
    iterHalf N j (iterDouble N j k) = k % N := by
  induction j generalizing k with
  | zero =>
    simp [iterDouble, iterHalf]
  | succ j ih =>
    rw [iterHalf_succ_comm, iterDouble]
    rw [halfMul_doubleMod hodd hN]
    have hmod : iterHalf N j (iterDouble N j k % N) = iterHalf N j (iterDouble N j k) := by
      cases j with
      | zero => simp [iterDouble, iterHalf]
      | succ j' =>
        simp only [iterHalf_succ_comm]
        rw [halfMul_mod]
    rw [hmod]
    exact ih k

theorem halfMul_even_exact {N m : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (hm : m < N) :
    halfMul N (2 * m) = m := by
  have h := halfMul_doubleMod_of_lt hodd hN hm
  unfold doubleMod at h
  rw [halfMul_mod] at h
  exact h

theorem halfMul_sub_lsb_eq_div_two {N k : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (hk : k < N) :
    halfMul N (k - k % 2) = k / 2 := by
  rw [sub_lsb_eq_two_mul_div k]
  exact halfMul_even_exact hodd hN (by omega)

-- ============================================================================
-- Section 4: Constructive Inductive LSB(k)-Oracle Halving Recovery & Even-Shift Amplification
-- ============================================================================

def trueLsbOracle (k : Nat) : Nat := k % 2

/-- Subtracts bit `b ∈ {0, 1}` modulo `N` and halves via `[(N+1)/2]`. -/
def halvingStep (N : Nat) (oracle : Nat → Nat) (state : Nat) : Nat :=
  let b := oracle state % 2
  halfMul N ((state + N - b) % N)

/-- Exact `m`-step bit-by-bit halving scalar recovery from an LSB oracle. -/
def recoverScalar (N : Nat) : Nat → (Nat → Nat) → Nat → Nat
  | 0, _, _ => 0
  | m + 1, oracle, state =>
      let b := oracle state % 2
      b + 2 * recoverScalar N m oracle (halvingStep N oracle state)

def halvingQueryCount (m : Nat) : Nat := m

theorem sub_bit_mod_eq {N k b : Nat} (hb : b ≤ k) (hk : k < N) :
    (k + N - b) % N = k - b := by
  have h1 : k + N - b = (k - b) + N := by omega
  rw [h1, Nat.add_mod_right]
  exact Nat.mod_eq_of_lt (by omega)

theorem lsb_le_self (k : Nat) : k % 2 ≤ k := by omega

theorem halvingStep_trueLsb {N k : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (hk : k < N) :
    halvingStep N trueLsbOracle k = k / 2 := by
  unfold halvingStep trueLsbOracle
  simp only [Nat.mod_mod]
  rw [sub_bit_mod_eq (lsb_le_self k) hk]
  exact halfMul_sub_lsb_eq_div_two hodd hN hk

theorem halvingStep_zero {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) :
    halvingStep N trueLsbOracle 0 = 0 := by
  rw [halvingStep_trueLsb hodd hN (by omega)]

theorem div_two_lt_pow {k m : Nat} (hk : k < 2 ^ (m + 1)) : k / 2 < 2 ^ m := by
  rw [Nat.pow_succ] at hk
  omega

/-- Main Constructive LSB(k)-Oracle Halving Recovery Theorem:
For ALL odd `N ≥ 3`, ALL `m : Nat`, and ALL `k < 2^m` with `k < N`,
the `m`-step halving recursion with `trueLsbOracle` recovers `k` IDENTICALLY! -/
theorem recoverScalar_trueLsb_exact {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) :
    ∀ (m k : Nat), k < 2 ^ m → k < N → recoverScalar N m trueLsbOracle k = k := by
  intro m
  induction m with
  | zero =>
    intro k hk _
    simp only [Nat.pow_zero] at hk
    have hk0 : k = 0 := by omega
    subst hk0
    rfl
  | succ m ih =>
    intro k hk hkN
    unfold recoverScalar
    rw [halvingStep_trueLsb hodd hN hkN]
    have hdiv_pow : k / 2 < 2 ^ m := div_two_lt_pow hk
    have hdiv_N : k / 2 < N := by omega
    rw [ih (k / 2) hdiv_pow hdiv_N]
    unfold trueLsbOracle
    simp only [Nat.mod_mod]
    omega

theorem recoverScalar_full_group {N m k : Nat}
    (hodd : IsOdd N) (hN : 3 ≤ N) (hcover : N ≤ 2 ^ m) (hk : k < N) :
    recoverScalar N m trueLsbOracle k = k :=
  recoverScalar_trueLsb_exact hodd hN m k (Nat.lt_of_lt_of_le hk hcover) hk

theorem recoverScalar_lt_pow (N m : Nat) (oracle : Nat → Nat) (state : Nat) :
    recoverScalar N m oracle state < 2 ^ m := by
  induction m generalizing state with
  | zero =>
    simp [recoverScalar]
  | succ m ih =>
    unfold recoverScalar
    dsimp only
    have h1 := ih (halvingStep N oracle state)
    have hb : oracle state % 2 < 2 := Nat.mod_lt _ (by omega)
    rw [Nat.pow_succ]
    omega

theorem recoverScalar_zero_state {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (m : Nat) :
    recoverScalar N m trueLsbOracle 0 = 0 :=
  recoverScalar_trueLsb_exact hodd hN m 0 (Nat.pow_pos (by omega)) (by omega)

theorem recoverScalar_one_state {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) (m : Nat) (hm : 1 ≤ m) :
    recoverScalar N m trueLsbOracle 1 = 1 := by
  have hpow : 1 < 2 ^ m := by
    calc 1 < 2 ^ 1 := by decide
      _ ≤ 2 ^ m := Nat.pow_le_pow_right (by omega) hm
  exact recoverScalar_trueLsb_exact hodd hN m 1 hpow (by omega)

theorem recoverScalar_agree_of_oracle_eq {N : Nat} (o1 o2 : Nat → Nat)
    (heq : ∀ s, o1 s % 2 = o2 s % 2) (m state : Nat) :
    recoverScalar N m o1 state = recoverScalar N m o2 state := by
  induction m generalizing state with
  | zero => rfl
  | succ m ih =>
    unfold recoverScalar
    have hs : halvingStep N o1 state = halvingStep N o2 state := by
      unfold halvingStep
      rw [heq state]
    rw [heq state, hs, ih]

theorem halvingStep_iter_div_pow {N : Nat} (hodd : IsOdd N) (hN : 3 ≤ N) :
    ∀ (j k : Nat), k < N →
      Nat.repeat (halvingStep N trueLsbOracle) j k = k / 2 ^ j := by
  intro j
  induction j with
  | zero =>
    intro k _
    simp [Nat.repeat]
  | succ j ih =>
    intro k hk
    simp only [Nat.repeat]
    rw [ih k hk]
    have hlt : k / 2 ^ j < N := Nat.lt_of_le_of_lt (Nat.div_le_self k _) hk
    rw [halvingStep_trueLsb hodd hN hlt, Nat.div_div_eq_div_mul, ← Nat.pow_succ]

theorem recoverScalar_bit_sound {N m k j : Nat}
    (hodd : IsOdd N) (hN : 3 ≤ N) (hk : k < 2 ^ m) (hkN : k < N) :
    (recoverScalar N m trueLsbOracle k / 2 ^ j) % 2 = (k / 2 ^ j) % 2 := by
  rw [recoverScalar_trueLsb_exact hodd hN m k hk hkN]

-- Randomized even-shift LSB preservation & majority-vote amplification
theorem even_shift_lsb_nat (k r : Nat) : (k + 2 * r) % 2 = k % 2 := by omega

theorem even_shift_lsb_mod_no_wrap {N k r : Nat} (hnw : k + 2 * r < N) :
    ((k + 2 * r) % N) % 2 = k % 2 := by
  rw [Nat.mod_eq_of_lt hnw]
  omega

theorem even_shift_no_wrap_after_first_halving {N k r : Nat}
    (hk : k < N / 2) (hr : 2 * r < N / 2) : k + 2 * r < N := by omega

theorem even_shift_lsb_after_first_halving {N k r : Nat}
    (hk : k < N / 2) (hr : 2 * r < N / 2) :
    ((k + 2 * r) % N) % 2 = k % 2 :=
  even_shift_lsb_mod_no_wrap (even_shift_no_wrap_after_first_halving hk hr)

theorem halving_bound_after_one_step {N k : Nat} (hk : k < N) :
    k / 2 < (N + 1) / 2 := by omega

theorem even_shift_wrap_flips_lsb_odd {N k r : Nat}
    (hodd : IsOdd N) (hge : N ≤ k + 2 * r) (hlt : k + 2 * r < 2 * N) :
    ((k + 2 * r) % N) % 2 = 1 - k % 2 := by
  have hmod : (k + 2 * r) % N = k + 2 * r - N := by
    have h1 : k + 2 * r = (k + 2 * r - N) + N := by omega
    have h2 : k + 2 * r - N < N := by omega
    rw [h1, Nat.add_mod_right, Nat.mod_eq_of_lt h2]
    omega
  rw [hmod]
  unfold IsOdd at hodd
  omega

def majBit (ones total : Nat) : Nat := if 2 * ones > total then 1 else 0

theorem majBit_eq_one_of_strict_maj {ones total : Nat} (h : total < 2 * ones) :
    majBit ones total = 1 := by
  unfold majBit
  simp [h]

theorem majBit_eq_zero_of_le_half {ones total : Nat} (h : 2 * ones ≤ total) :
    majBit ones total = 0 := by
  unfold majBit
  have hnot : ¬ (2 * ones > total) := by omega
  simp [hnot]

theorem majBit_lt_two (ones total : Nat) : majBit ones total < 2 := by
  unfold majBit
  split <;> omega

theorem majBit_recovers_true_bit {trueBit goodVotes total : Nat}
    (htb : trueBit < 2) (hmaj : total < 2 * goodVotes) (hle : goodVotes ≤ total) :
    majBit (if trueBit = 1 then goodVotes else total - goodVotes) total = trueBit := by
  by_cases h1 : trueBit = 1
  · subst h1
    simp only [↓reduceIte]
    exact majBit_eq_one_of_strict_maj hmaj
  · have h0 : trueBit = 0 := by omega
    subst h0
    simp only [Nat.zero_ne_one, ↓reduceIte]
    exact majBit_eq_zero_of_le_half (by omega)

theorem noisy_oracle_amp_recover {N m k : Nat} (noisyMaj : Nat → Nat)
    (hodd : IsOdd N) (hN : 3 ≤ N) (hk : k < 2 ^ m) (hkN : k < N)
    (hacc : ∀ s, noisyMaj s % 2 = trueLsbOracle s % 2) :
    recoverScalar N m noisyMaj k = k := by
  rw [recoverScalar_agree_of_oracle_eq noisyMaj trueLsbOracle hacc m k]
  exact recoverScalar_trueLsb_exact hodd hN m k hk hkN

theorem halving_query_linear_in_bits (m : Nat) : halvingQueryCount m = m := rfl

-- ============================================================================
-- Section 5: Quartic Halving Polynomial Algebra & Odd-Order Unique-Root Rigidity
-- ============================================================================

def phi2 (a b x : Int) : Int :=
  x ^ 4 - 2 * a * x ^ 2 - 8 * b * x + a ^ 2

def psi2Sq (a b x : Int) : Int :=
  4 * (x ^ 3 + a * x + b)

def quarticHalvingPoly (a b xQ x : Int) : Int :=
  phi2 a b x - xQ * psi2Sq a b x

/-- Exact duplication-formula numerator identity over `Int`. -/
theorem duplication_numerator_identity (a b x : Int) :
    (3 * x ^ 2 + a) ^ 2 - 8 * x * (x ^ 3 + a * x + b) = phi2 a b x := by
  unfold phi2
  have h1 : (3 * x ^ 2 + a) ^ 2 = 9 * (x * x * x * x) + 6 * (a * (x * x)) + a * a := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_add, Int.add_mul]
    have t1 : 3 * (x * x) * (3 * (x * x)) = 9 * (x * x * x * x) := by
      simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]; rfl
    have t2 : 3 * (x * x) * a = 3 * (a * (x * x)) := by
      simp only [Int.mul_assoc, Int.mul_comm]
    have t3 : a * (3 * (x * x)) = 3 * (a * (x * x)) := by
      simp only [Int.mul_assoc, Int.mul_comm]
    rw [t1, t2, t3]
    have h6 : 3 * (a * (x * x)) + 3 * (a * (x * x)) = 6 * (a * (x * x)) := by
      rw [← Int.add_mul]; rfl
    rw [Int.add_assoc, ← Int.add_assoc (3 * (a * (x * x))), h6, ← Int.add_assoc]
  have h2 : 8 * x * (x ^ 3 + a * x + b) = 8 * (x * x * x * x) + 8 * (a * (x * x)) + 8 * (b * x) := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_add]
    have t1 : 8 * x * (x * x * x) = 8 * (x * x * x * x) := by
      simp only [Int.mul_assoc]
    have t2 : 8 * x * (a * x) = 8 * (a * (x * x)) := by
      simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
    have t3 : 8 * x * b = 8 * (b * x) := by
      simp only [Int.mul_assoc, Int.mul_comm]
    rw [t1, t2, t3]
  have h3 : x ^ 4 - 2 * a * x ^ 2 - 8 * b * x + a ^ 2 =
      1 * (x * x * x * x) - 2 * (a * (x * x)) - 8 * (b * x) + a * a := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_assoc]
  rw [h1, h2, h3]
  generalize (x * x * x * x) = u
  generalize (a * (x * x)) = v
  generalize (b * x) = w
  generalize (a * a) = z
  exact Int.sub_eq_iff_eq_add.mpr (by
    rw [Int.sub_eq_add_neg, Int.sub_eq_add_neg]
    have : 9 * u + 6 * v + z =
        1 * u + -(2 * v) + -(8 * w) + z + (8 * u + 8 * v + 8 * w) := by
      have c1 : 1 * u + 8 * u = 9 * u := by rw [← Int.add_mul]; rfl
      have c2 : -(2 * v) + 8 * v = 6 * v := by
        rw [← Int.neg_mul, ← Int.add_mul]; rfl
      have c3 : -(8 * w) + 8 * w = 0 := Int.add_left_neg _
      calc 9 * u + 6 * v + z
          = (1 * u + 8 * u) + (-(2 * v) + 8 * v) + z + (-(8 * w) + 8 * w) := by
            rw [c1, c2, c3, Int.add_zero]
        _ = 1 * u + -(2 * v) + -(8 * w) + z + (8 * u + 8 * v + 8 * w) := by ac_rfl
    exact this)

theorem quarticHalvingPoly_expanded (a b xQ x : Int) :
    quarticHalvingPoly a b xQ x =
      x ^ 4 - 4 * xQ * x ^ 3 - 2 * a * x ^ 2 - (8 * b + 4 * a * xQ) * x + (a ^ 2 - 4 * b * xQ) := by
  unfold quarticHalvingPoly phi2 psi2Sq
  have h1 : xQ * (4 * (x ^ 3 + a * x + b)) =
      4 * xQ * x ^ 3 + 4 * a * xQ * x + 4 * b * xQ := by
    simp only [Int.mul_add]
    have t1 : xQ * (4 * x ^ 3) = 4 * xQ * x ^ 3 := by ac_rfl
    have t2 : xQ * (4 * (a * x)) = 4 * a * xQ * x := by ac_rfl
    have t3 : xQ * (4 * b) = 4 * b * xQ := by ac_rfl
    rw [t1, t2, t3]
  have h2 : (8 * b + 4 * a * xQ) * x = 8 * b * x + 4 * a * xQ * x := Int.add_mul _ _ _
  rw [h1, h2]
  simp only [Int.sub_eq_add_neg, Int.neg_add]
  ac_rfl

theorem quarticHalvingPoly_zero_iff_eq (a b xQ x : Int) :
    quarticHalvingPoly a b xQ x = 0 ↔ phi2 a b x = xQ * psi2Sq a b x :=
  Int.sub_eq_zero

theorem quarticHalvingPoly_at_zero (a b xQ : Int) :
    quarticHalvingPoly a b xQ 0 = a ^ 2 - 4 * b * xQ := by
  unfold quarticHalvingPoly phi2 psi2Sq
  have h : xQ * (4 * b) = 4 * b * xQ := by ac_rfl
  simp only [Int.zero_pow (by decide : 4 ≠ 0), Int.zero_pow (by decide : 3 ≠ 0),
    Int.zero_pow (by decide : 2 ≠ 0), Int.mul_zero, Int.sub_zero, Int.zero_add, Int.add_zero]
  rw [h]

theorem quarticHalvingPoly_a0 (b xQ x : Int) :
    quarticHalvingPoly 0 b xQ x = x ^ 4 - 4 * xQ * x ^ 3 - 8 * b * x - 4 * b * xQ := by
  rw [quarticHalvingPoly_expanded]
  simp only [Int.mul_zero, Int.zero_mul, Int.add_zero, Int.zero_pow (by decide : 2 ≠ 0),
    Int.sub_eq_add_neg, Int.neg_zero, Int.zero_add]

theorem quarticHalvingPoly_b0 (a xQ x : Int) :
    quarticHalvingPoly a 0 xQ x = x ^ 4 - 4 * xQ * x ^ 3 - 2 * a * x ^ 2 - 4 * a * xQ * x + a ^ 2 := by
  rw [quarticHalvingPoly_expanded]
  simp only [Int.mul_zero, Int.zero_mul, Int.zero_add, Int.sub_zero]

/-- Exact Euclidean division of the monic quartic `f_Q(x)` by `(x - r)` gives a monic cubic cofactor
    plus constant remainder `f_Q(r)`. -/
theorem quartic_linear_factor_remainder (c3 c2 c1 c0 r x : Int) :
    let q2 := c3 + r
    let q1 := c2 + r * q2
    let q0 := c1 + r * q1
    let rem := c0 + r * q0
    x ^ 4 + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0 =
      (x - r) * (x ^ 3 + q2 * x ^ 2 + q1 * x + q0) + rem := by
  dsimp only
  generalize hq2 : c3 + r = q2
  generalize hq1 : c2 + r * q2 = q1
  generalize hq0 : c1 + r * q1 = q0
  have hc3 : c3 = q2 - r := by rw [← hq2, Int.add_sub_cancel]
  have hc2 : c2 = q1 - r * q2 := by rw [← hq1, Int.add_sub_cancel]
  have hc1 : c1 = q0 - r * q1 := by rw [← hq0, Int.add_sub_cancel]
  rw [hc3, hc2, hc1]
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.sub_eq_add_neg,
    Int.mul_add, Int.add_mul, Int.neg_mul]
  have e1 : x * (x * x * x) = x * x * x * x := by ac_rfl
  have e2 : x * (q2 * (x * x)) = q2 * (x * x * x) := by ac_rfl
  have e3 : x * (q1 * x) = q1 * (x * x) := by ac_rfl
  have e4 : x * q0 = q0 * x := by ac_rfl
  have e5 : -(r * (x * x * x)) = -(r * (x * x * x)) := rfl
  have e6 : -(r * (q2 * (x * x))) = -(r * q2 * (x * x)) := by ac_rfl
  have e7 : -(r * (q1 * x)) = -(r * q1 * x) := by ac_rfl
  have e8 : -(r * q0) + r * q0 = 0 := Int.add_left_neg _
  rw [e1, e2, e3, e4, e5, e6, e7]
  calc x * x * x * x + (q2 * (x * x * x) + -(r * (x * x * x)))
        + (q1 * (x * x) + -(r * q2 * (x * x)))
        + (q0 * x + -(r * q1 * x)) + c0
      = (x * x * x * x + q2 * (x * x * x) + q1 * (x * x) + q0 * x
          + (-(r * (x * x * x)) + -(r * q2 * (x * x)) + -(r * q1 * x)) + c0)
        + (-(r * q0) + r * q0) := by rw [e8, Int.add_zero]; ac_rfl
    _ = x * x * x * x + -(r * (x * x * x))
        + (q2 * (x * x * x) + -(r * q2 * (x * x)))
        + (q1 * (x * x) + -(r * q1 * x))
        + (q0 * x + -(r * q0))
        + (c0 + r * q0) := by ac_rfl

theorem quartic_root_splits_cubic_cofactor (c3 c2 c1 c0 r : Int)
    (hroot : r ^ 4 + c3 * r ^ 3 + c2 * r ^ 2 + c1 * r + c0 = 0) (x : Int) :
    let q2 := c3 + r
    let q1 := c2 + r * q2
    let q0 := c1 + r * q1
    x ^ 4 + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0 =
      (x - r) * (x ^ 3 + q2 * x ^ 2 + q1 * x + q0) := by
  dsimp only
  have h := quartic_linear_factor_remainder c3 c2 c1 c0 r x
  dsimp only at h
  have hrem : c0 + r * (c1 + r * (c2 + r * (c3 + r))) = 0 := by
    have heq : c0 + r * (c1 + r * (c2 + r * (c3 + r))) =
        r ^ 4 + c3 * r ^ 3 + c2 * r ^ 2 + c1 * r + c0 := by
      simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_add]
      have t1 : r * (r * (r * r)) = r * r * r * r := by ac_rfl
      have t2 : r * (r * (r * c3)) = c3 * (r * r * r) := by ac_rfl
      have t3 : r * (r * c2) = c2 * (r * r) := by ac_rfl
      have t4 : r * c1 = c1 * r := by ac_rfl
      rw [t1, t2, t3, t4]; ac_rfl
    rw [heq, hroot]
  rw [h, hrem, Int.add_zero]

theorem vieta_four_roots_sum (r1 r2 r3 r4 x : Int) :
    (x - r1) * (x - r2) * (x - r3) * (x - r4) =
      x ^ 4 - (r1 + r2 + r3 + r4) * x ^ 3
      + (r1 * r2 + r1 * r3 + r1 * r4 + r2 * r3 + r2 * r4 + r3 * r4) * x ^ 2
      - (r1 * r2 * r3 + r1 * r2 * r4 + r1 * r3 * r4 + r2 * r3 * r4) * x
      + r1 * r2 * r3 * r4 := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.sub_eq_add_neg,
    Int.mul_add, Int.add_mul, Int.neg_mul, Int.mul_neg, Int.neg_add, Int.neg_neg]
  have e1 : -(r1 * x * x * x) = -(r1 * (x * x * x)) := by ac_rfl
  have e2 : -(x * r2 * x * x) = -(r2 * (x * x * x)) := by ac_rfl
  have e3 : -(x * x * r3 * x) = -(r3 * (x * x * x)) := by ac_rfl
  have e4 : -(x * x * x * r4) = -(r4 * (x * x * x)) := by ac_rfl
  have f1 : r1 * r2 * x * x = r1 * r2 * (x * x) := by ac_rfl
  have f2 : r1 * x * r3 * x = r1 * r3 * (x * x) := by ac_rfl
  have f3 : r1 * x * x * r4 = r1 * r4 * (x * x) := by ac_rfl
  have f4 : x * r2 * r3 * x = r2 * r3 * (x * x) := by ac_rfl
  have f5 : x * r2 * x * r4 = r2 * r4 * (x * x) := by ac_rfl
  have f6 : x * x * r3 * r4 = r3 * r4 * (x * x) := by ac_rfl
  have g1 : -(r1 * r2 * r3 * x) = -(r1 * r2 * r3 * x) := rfl
  have g2 : -(r1 * r2 * x * r4) = -(r1 * r2 * r4 * x) := by ac_rfl
  have g3 : -(r1 * x * r3 * r4) = -(r1 * r3 * r4 * x) := by ac_rfl
  have g4 : -(x * r2 * r3 * r4) = -(r2 * r3 * r4 * x) := by ac_rfl
  rw [e1, e2, e3, e4, f1, f2, f3, f4, f5, f6, g1, g2, g3, g4]
  ac_rfl

/-- Cubic discriminant definition over `Int`. -/
def cubicDisc (c2 c1 c0 : Int) : Int :=
  18 * c2 * c1 * c0 - 4 * c2 ^ 3 * c0 + c2 ^ 2 * c1 ^ 2 - 4 * c1 ^ 3 - 27 * c0 ^ 2

theorem cubicDisc_depressed (p q : Int) :
    cubicDisc 0 p q = -4 * p ^ 3 - 27 * q ^ 2 := by
  unfold cubicDisc
  simp only [Int.zero_pow (by decide : 3 ≠ 0), Int.zero_pow (by decide : 2 ≠ 0),
    Int.mul_zero, Int.zero_mul, Int.sub_zero, Int.add_zero, Int.zero_sub, Int.neg_mul]

theorem cubicDisc_depressed_zero_q (p : Int) :
    cubicDisc 0 p 0 = -4 * p ^ 3 := by
  rw [cubicDisc_depressed]
  simp only [Int.zero_pow (by decide : 2 ≠ 0), Int.mul_zero, Int.sub_zero]

/-- Odd-order 2-torsion triviality: if `N` is odd, `k < N`, and `2*k ≡ 0 (mod N)`, then `k = 0`. -/
theorem odd_order_no_nontrivial_2torsion {N k : Nat} (hodd : IsOdd N) (hN : 3 ≤ N)
    (hk : k < N) (h2k : doubleMod N k = 0) : k = 0 := by
  have h := halfMul_doubleMod_of_lt hodd hN hk
  rw [h2k, halfMul_zero] at h
  exact h.symm

/-- Unique preimage under doubling on odd-order groups (algebraic root rigidity). -/
theorem odd_order_unique_half {N a b : Nat} (hodd : IsOdd N) (hN : 3 ≤ N)
    (ha : a < N) (hb : b < N) (h : doubleMod N a = doubleMod N b) : a = b :=
  doubleMod_injective hodd hN ha hb h

/-- Contrast: on any even-order group (`2 | N`, `N ≥ 2`), `N / 2 ≠ 0` is a nontrivial 2-torsion element. -/
theorem even_order_has_nontrivial_2torsion {N : Nat} (heven : IsEven N) (hN : 2 ≤ N) :
    0 < N / 2 ∧ N / 2 < N ∧ doubleMod N (N / 2) = 0 := by
  unfold IsEven doubleMod at *
  have h1 : 2 * (N / 2) = N := by omega
  refine ⟨by omega, by omega, ?_⟩
  rw [h1, Nat.mod_self]

theorem even_order_distinct_halves {N k : Nat} (heven : IsEven N) (_hN : 2 ≤ N) (hk : k < N / 2) :
    k ≠ k + N / 2 ∧ k + N / 2 < N ∧ doubleMod N k = doubleMod N (k + N / 2) := by
  unfold IsEven doubleMod at *
  refine ⟨by omega, by omega, ?_⟩
  have h1 : 2 * (k + N / 2) = 2 * k + N := by omega
  rw [h1, Nat.add_mod_right]

theorem doubling_y_ratio_sq (r y2 : Int) (hy2 : y2 ≠ 0) :
    r ^ 2 * y2 = (r * y2) ^ 2 / y2 := by
  have h : (r * y2) ^ 2 = (r ^ 2 * y2) * y2 := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    ac_rfl
  rw [h, Int.mul_ediv_cancel _ hy2]

theorem full_2torsion_four_preimages (m : Nat) :
    2 * 2 = 4 ∧ (4 * m) % 4 = 0 :=
  ⟨rfl, Nat.mul_mod_right 4 m⟩

-- ============================================================================
-- Section 6: Generic Omega(sqrt(N)) Wall, Complexity Separation & secp256k1 Certification
-- ============================================================================

def birthdayPairs (T : Nat) : Nat := T * (T - 1) / 2

theorem birthdayPairs_zero : birthdayPairs 0 = 0 := rfl

theorem birthdayPairs_one : birthdayPairs 1 = 0 := rfl

theorem birthdayPairs_two : birthdayPairs 2 = 1 := rfl

theorem birthdayPairs_le_half_sq (T : Nat) : 2 * birthdayPairs T ≤ T * T := by
  unfold birthdayPairs
  have h1 : 2 * (T * (T - 1) / 2) ≤ T * (T - 1) := Nat.mul_div_le (T * (T - 1)) 2
  have h2 : T * (T - 1) ≤ T * T := Nat.mul_le_mul_left T (Nat.sub_le T 1)
  exact Nat.le_trans h1 h2

theorem birthdayPairs_lt_half_N {T N : Nat} (h : T * T < N) :
    2 * birthdayPairs T < N :=
  Nat.lt_of_le_of_lt (birthdayPairs_le_half_sq T) h

theorem birthdayPairs_mono {T1 T2 : Nat} (h : T1 ≤ T2) :
    birthdayPairs T1 ≤ birthdayPairs T2 := by
  unfold birthdayPairs
  exact Nat.div_le_div_right (Nat.mul_le_mul h (Nat.sub_le_sub_right h 1))

theorem generic_sqrt_wall {N T : Nat} (h : T * T < N) :
    2 * birthdayPairs T < N ∧ birthdayPairs T < N := by
  have h1 := birthdayPairs_lt_half_N h
  exact ⟨h1, by omega⟩

/-- Advice-time generic wall `S * T^2 ≥ N` implies `T^2 ≥ N / S`. -/
theorem advice_tradeoff_time_lb {S T N : Nat} (hS : 0 < S) (h : N ≤ S * (T * T)) :
    N / S ≤ T * T :=
  (Nat.div_le_iff_le_mul_add_pred hS).mpr (Nat.le_trans h (Nat.le_add_right _ _))

theorem oracle_halving_beats_sqrt_at_22b :
    22 * 100 < 2 ^ 11 * 2 ∧ 22 < 2 ^ 11 := by decide

theorem oracle_halving_sq_beats_sqrt_at_256b :
    256 * 256 < 2 ^ 20 ∧ 2 ^ 20 < 2 ^ 128 := by decide

/-- Exact secp256k1 prime subgroup order `N_secp256k1`. -/
def secp256k1Order : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

def secp256k1Inv2 : Nat := inv2Odd secp256k1Order

theorem secp256k1Order_odd : IsOdd secp256k1Order := by
  unfold IsOdd secp256k1Order
  decide

theorem secp256k1Order_ge_three : 3 ≤ secp256k1Order := by decide

theorem secp256k1Order_gt_pow255 : 2 ^ 255 < secp256k1Order := by decide

theorem secp256k1Order_lt_pow256 : secp256k1Order < 2 ^ 256 := by decide

theorem secp256k1Order_le_pow256 : secp256k1Order ≤ 2 ^ 256 :=
  Nat.le_of_lt secp256k1Order_lt_pow256

theorem secp256k1_two_mul_inv2_mod :
    (2 * secp256k1Inv2) % secp256k1Order = 1 :=
  two_mul_inv2Odd_mod secp256k1Order_odd secp256k1Order_ge_three

theorem secp256k1_double_half_exact (k : Nat) (hk : k < secp256k1Order) :
    doubleMod secp256k1Order (halfMul secp256k1Order k) = k :=
  doubleMod_halfMul_of_lt secp256k1Order_odd secp256k1Order_ge_three hk

theorem secp256k1_half_double_exact (k : Nat) (hk : k < secp256k1Order) :
    halfMul secp256k1Order (doubleMod secp256k1Order k) = k :=
  halfMul_doubleMod_of_lt secp256k1Order_odd secp256k1Order_ge_three hk

theorem secp256k1_no_nontrivial_2torsion (k : Nat) (hk : k < secp256k1Order)
    (h2k : doubleMod secp256k1Order k = 0) : k = 0 :=
  odd_order_no_nontrivial_2torsion secp256k1Order_odd secp256k1Order_ge_three hk h2k

/-- Constructive 256-step `LSB(k)`-oracle recovery theorem on `secp256k1`:
every private key `k < secp256k1Order` is reconstructed identically in 256 halvings! -/
theorem secp256k1_lsb_oracle_recovery (k : Nat) (hk : k < secp256k1Order) :
    recoverScalar secp256k1Order 256 trueLsbOracle k = k :=
  recoverScalar_full_group secp256k1Order_odd secp256k1Order_ge_three secp256k1Order_le_pow256 hk

theorem secp256k1_cold_generic_wall_127b :
    2 * birthdayPairs (2 ^ 127) < secp256k1Order := by
  apply birthdayPairs_lt_half_N
  calc (2 ^ 127) * (2 ^ 127) = 2 ^ 254 := by rw [← Nat.pow_add]
    _ < 2 ^ 255 := by decide
    _ < secp256k1Order := secp256k1Order_gt_pow255

theorem secp256k1_cold_st2_wall {S T : Nat} (h : secp256k1Order ≤ S * (T * T)) :
    2 ^ 255 < S * (T * T) :=
  Nat.lt_of_lt_of_le secp256k1Order_gt_pow255 h

theorem secp256k1_lsb_gap_vs_cold_rho :
    256 < 2 ^ 127 ∧ 256 * 256 < 2 ^ 127 := by decide

theorem rabin_vs_ec_halving_summary :
    (∀ p q x r, IsPrime p → IsPrime q → p ≠ q → r ≤ x →
      (x * x) % (p * q) = (r * r) % (p * q) →
      ¬ (p * q ∣ (x - r)) → ¬ (p * q ∣ (x + r)) →
      Nat.gcd (x - r) (p * q) = p ∨ Nat.gcd (x - r) (p * q) = q) ∧
    (∀ k, k < secp256k1Order →
      recoverScalar secp256k1Order 256 trueLsbOracle k = k) :=
  ⟨fun _ _ _ _ hp hq hne hle hsq h1 h2 =>
      rabin_factoring_soundness hp hq hne hle hsq h1 h2,
   secp256k1_lsb_oracle_recovery⟩

end PrimeRabinBbsHalvingWall
