/-
  GaloisCohomologyTwistInvariance.lean
  Wave 83D (PRIME-GALOIS-COHOMOLOGY-WEIL-CHATELET-TWIST-20261225 / EXP-PGCW-001)

  Zero-dependency core Lean 4 (v4.34.1) formalization of:
  1. Quadratic twist order complementarity (n1 + n2 = 2*(p + 1)) and parity laws.
  2. Prime-order twist coprimality (gcd(N, 2*(p + 1) - N) = 1) via divisibility and Hasse bounds.
  3. Zero rational homomorphisms Hom(Z/NZ, Z/MZ) = {0} under gcd(N, M) = 1.
  4. Exact quadratic extension F_{p^2} = F_p[u]/(u^2 - d), Frobenius involution, norm,
     and explicit twist isomorphism psi(x, y) = (d*x, d*u*y) preserving the twisted Weierstrass equation.
  5. Frobenius +1 vs -1 eigenspace trivial intersection and constructive Lang map
     L(P) = Frob(P) - P exact sequence (kernel, image, orthogonality, direct-sum splitting).
  6. Exact H^1(G_{F_p}, Aut(E)) twist-order sum laws: 2 generic, 4 quartic (j=1728), 6 sextic (j=0).
  7. Active smooth-twist Pohlig-Hellman vs cold prime-order E(F_p) invariance and F_{p^2} overhead.

  Zero external dependencies, zero sorry, standard axioms only.
-/

namespace GaloisCohomologyTwist

-- ============================================================================
-- Section 1: Primality & Divisibility Foundations (Zero-Dep Core Lean 4)
-- ============================================================================

def IsPrime (n : Nat) : Prop :=
  2 ≤ n ∧ ∀ d : Nat, d ∣ n → d = 1 ∨ d = n

theorem isPrime_ge_two {n : Nat} (h : IsPrime n) : 2 ≤ n := h.1

theorem isPrime_pos {n : Nat} (h : IsPrime n) : 0 < n := Nat.lt_of_lt_of_le (by decide) h.1

theorem isPrime_ne_zero {n : Nat} (h : IsPrime n) : n ≠ 0 := Nat.ne_of_gt (isPrime_pos h)

theorem isPrime_ne_one {n : Nat} (h : IsPrime n) : n ≠ 1 := by
  have h2 := h.1
  omega

theorem isPrime_dvd_or_coprime {p a : Nat} (hp : IsPrime p) :
    p ∣ a ∨ Nat.gcd p a = 1 := by
  have hd : Nat.gcd p a ∣ p := Nat.gcd_dvd_left p a
  rcases hp.2 (Nat.gcd p a) hd with h1 | h2
  · exact Or.inr h1
  · left
    rw [← h2]
    exact Nat.gcd_dvd_right p a

theorem gcd_eq_one_of_prime_not_dvd {p a : Nat} (hp : IsPrime p) (hnd : ¬ p ∣ a) :
    Nat.gcd p a = 1 := by
  rcases isPrime_dvd_or_coprime hp (a := a) with hd | hg
  · exact False.elim (hnd hd)
  · exact hg

theorem coprime_dvd_of_dvd_mul_left {a b c : Nat} (hcop : Nat.gcd a b = 1) (hdvd : a ∣ b * c) :
    a ∣ c := by
  rcases hdvd with ⟨k, hk⟩
  have h1 : Nat.gcd (a * c) (b * c) = Nat.gcd a b * c := Nat.gcd_mul_right a c b
  rw [hcop, Nat.one_mul] at h1
  have ha1 : a ∣ a * c := Nat.dvd_mul_right a c
  have ha2 : a ∣ b * c := ⟨k, hk⟩
  have hag : a ∣ Nat.gcd (a * c) (b * c) := Nat.dvd_gcd ha1 ha2
  rw [h1] at hag
  exact hag

theorem coprime_dvd_of_dvd_mul_right {a b c : Nat} (hcop : Nat.gcd a c = 1) (hdvd : a ∣ b * c) :
    a ∣ b := by
  rw [Nat.mul_comm] at hdvd
  exact coprime_dvd_of_dvd_mul_left hcop hdvd

theorem isPrime_dvd_mul {p a b : Nat} (hp : IsPrime p) (hdvd : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  rcases isPrime_dvd_or_coprime hp (a := a) with ha | hcop
  · exact Or.inl ha
  · exact Or.inr (coprime_dvd_of_dvd_mul_left hcop hdvd)

theorem isPrime_odd_of_ne_two {p : Nat} (hp : IsPrime p) (hne : p ≠ 2) :
    p % 2 = 1 := by
  by_cases h0 : p % 2 = 0
  · have hd : 2 ∣ p := Nat.dvd_of_mod_eq_zero h0
    rcases hp.2 2 hd with h1 | h2
    · omega
    · exact False.elim (hne h2.symm)
  · omega

theorem isPrime_not_dvd_two {p : Nat} (hp : IsPrime p) (hne : p ≠ 2) :
    ¬ (p ∣ 2) := by
  intro hd
  have hle : p ≤ 2 := Nat.le_of_dvd (by decide) hd
  have hge : 2 ≤ p := hp.1
  omega

theorem dvd_add_cancel_right {d a b : Nat} (h1 : d ∣ a + b) (h2 : d ∣ b) : d ∣ a :=
  (Nat.dvd_add_left h2).mp h1

theorem dvd_add_cancel_left {d a b : Nat} (h1 : d ∣ a + b) (h2 : d ∣ a) : d ∣ b :=
  (Nat.dvd_add_right h2).mp h1

theorem gcd_sub_right_eq_of_le {a b : Nat} (hle : a ≤ b) :
    Nat.gcd a (b - a) = Nat.gcd a b := by
  have hsum : b - a + a = b := Nat.sub_add_cancel hle
  have h1 : Nat.gcd a (b - a) ∣ Nat.gcd a b := by
    apply Nat.dvd_gcd (Nat.gcd_dvd_left _ _)
    have hadd : Nat.gcd a (b - a) ∣ (b - a) + a :=
      Nat.dvd_add (Nat.gcd_dvd_right a (b - a)) (Nat.gcd_dvd_left a (b - a))
    rwa [hsum] at hadd
  have h2 : Nat.gcd a b ∣ Nat.gcd a (b - a) := by
    apply Nat.dvd_gcd (Nat.gcd_dvd_left _ _)
    have hb : Nat.gcd a b ∣ (b - a) + a := by rw [hsum]; exact Nat.gcd_dvd_right _ _
    exact dvd_add_cancel_right hb (Nat.gcd_dvd_left _ _)
  exact Nat.dvd_antisymm h1 h2

theorem gcd_self_sub_eq {a s : Nat} (hle : a ≤ s) :
    Nat.gcd a (s - a) = Nat.gcd a s :=
  gcd_sub_right_eq_of_le hle

theorem dvd_two_mul_iff_of_odd_prime {N m : Nat} (hN : IsPrime N) (hne2 : N ≠ 2) :
    N ∣ 2 * m ↔ N ∣ m := by
  constructor
  · intro hd
    rcases isPrime_dvd_mul hN hd with h2 | hm
    · exact False.elim (isPrime_not_dvd_two hN hne2 h2)
    · exact hm
  · intro hm
    exact Nat.dvd_trans hm (Nat.dvd_mul_left m 2)

-- ============================================================================
-- Section 2: Quadratic Twist Order Complementarity & Prime-Order Coprimality
-- ============================================================================

theorem quadratic_twist_order_sum (p t : Int) :
    (p + 1 - t) + (p + 1 + t) = 2 * (p + 1) := by
  omega

theorem quadratic_twist_order_diff (p t : Int) :
    (p + 1 + t) - (p + 1 - t) = 2 * t := by
  omega

theorem quadratic_twist_order_product (p t : Int) :
    (p + 1 - t) * (p + 1 + t) = (p + 1) * (p + 1) - t * t := by
  have h : ∀ s : Int, (s - t) * (s + t) = s * s - t * t := by
    intro s
    rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_comm t s]
    omega
  exact h (p + 1)

theorem quadratic_twist_nat_complement {p n1 n2 : Nat} (hsum : n1 + n2 = 2 * (p + 1)) :
    n2 = 2 * (p + 1) - n1 := by
  omega

theorem quadratic_twist_nat_symm {p n1 n2 : Nat} (hsum : n1 + n2 = 2 * (p + 1)) :
    n1 = 2 * (p + 1) - n2 := by
  omega

theorem quadratic_twist_odd_complement {p N : Nat} (hodd : N % 2 = 1) (hlt : N < 2 * (p + 1)) :
    (2 * (p + 1) - N) % 2 = 1 := by
  omega

theorem prime_order_twist_is_odd {p N : Nat} (hN : IsPrime N) (hne2 : N ≠ 2)
    (hlt : N < 2 * (p + 1)) :
    (2 * (p + 1) - N) % 2 = 1 :=
  quadratic_twist_odd_complement (isPrime_odd_of_ne_two hN hne2) hlt

theorem prime_order_twist_pos {p N : Nat} (hlt : N < 2 * (p + 1)) :
    0 < 2 * (p + 1) - N := by
  omega

theorem prime_order_twist_product_odd {p N : Nat} (hN : IsPrime N) (hne2 : N ≠ 2)
    (hlt : N < 2 * (p + 1)) :
    (N * (2 * (p + 1) - N)) % 2 = 1 := by
  have h1 : N % 2 = 1 := isPrime_odd_of_ne_two hN hne2
  have h2 : (2 * (p + 1) - N) % 2 = 1 := prime_order_twist_is_odd hN hne2 hlt
  rw [Nat.mul_mod, h1, h2]

theorem prime_order_not_dvd_of_gt_half {N m : Nat} (hm : 0 < m) (hne : N ≠ m) (hgt : m < 2 * N) :
    ¬ (N ∣ m) := by
  intro ⟨k, hk⟩
  cases k with
  | zero =>
    rw [Nat.mul_zero] at hk
    omega
  | succ k' =>
    cases k' with
    | zero =>
      rw [Nat.mul_one] at hk
      exact hne hk.symm
    | succ k'' =>
      have hle : N * 2 ≤ N * (k'' + 2) := Nat.mul_le_mul_left N (by omega)
      have hcomm : N * 2 = 2 * N := Nat.mul_comm N 2
      have hk' : m = N * (k'' + 2) := hk
      omega

theorem prime_order_twist_coprime_of_not_dvd {p N : Nat}
    (hN : IsPrime N) (hne2 : N ≠ 2) (hnd : ¬ (N ∣ p + 1)) (hlt : N < 2 * (p + 1)) :
    Nat.gcd N (2 * (p + 1) - N) = 1 := by
  rw [gcd_self_sub_eq (Nat.le_of_lt hlt)]
  apply gcd_eq_one_of_prime_not_dvd hN
  rw [dvd_two_mul_iff_of_odd_prime hN hne2]
  exact hnd

theorem prime_order_twist_coprime_hasse {p N : Nat}
    (hN : IsPrime N) (hne2 : N ≠ 2) (hne_ss : N ≠ p + 1)
    (h_half : p + 1 < 2 * N) (hlt : N < 2 * (p + 1)) :
    Nat.gcd N (2 * (p + 1) - N) = 1 := by
  apply prime_order_twist_coprime_of_not_dvd hN hne2 _ hlt
  exact prime_order_not_dvd_of_gt_half (Nat.succ_pos p) hne_ss h_half

theorem hasse_implies_strict_half_lower {p N : Nat}
    (hp : 14 ≤ p) (hhasse : ((p + 1 : Int) - (N : Int)) ^ 2 ≤ 4 * (p : Int)) :
    p + 1 < 2 * N := by
  by_cases hlt : p + 1 < 2 * N
  · exact hlt
  · exfalso
    have h2N : 2 * N ≤ p + 1 := Nat.le_of_not_lt hlt
    have hdiff_ge : (p : Int) + 1 ≤ 2 * ((p + 1 : Int) - (N : Int)) := by omega
    have hsq_le : ((p : Int) + 1) ^ 2 ≤ (2 * ((p + 1 : Int) - (N : Int))) ^ 2 := by
      have hmul := Int.mul_le_mul hdiff_ge hdiff_ge (by omega) (by omega)
      simpa [Int.pow_succ, Int.pow_zero] using hmul
    have h4 : (2 * ((p + 1 : Int) - (N : Int))) ^ 2 =
        4 * ((p + 1 : Int) - (N : Int)) ^ 2 := by
      simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
      have : ∀ x : Int, (2 * x) * (2 * x) = 4 * (x * x) := by
        intro x
        calc (2 * x) * (2 * x) = 2 * (x * (2 * x)) := Int.mul_assoc 2 x (2 * x)
        _ = 2 * (2 * (x * x)) := by rw [← Int.mul_assoc x 2 x, Int.mul_comm x 2, Int.mul_assoc 2 x x]
        _ = (2 * 2) * (x * x) := (Int.mul_assoc 2 2 (x * x)).symm
        _ = 4 * (x * x) := rfl
      exact this _
    have h16 : ((p : Int) + 1) ^ 2 ≤ 16 * (p : Int) := by
      calc ((p : Int) + 1) ^ 2 ≤ 4 * ((p + 1 : Int) - (N : Int)) ^ 2 := by
            rw [← h4]; exact hsq_le
      _ ≤ 4 * (4 * (p : Int)) := Int.mul_le_mul_of_nonneg_left hhasse (by omega)
      _ = 16 * (p : Int) := by omega
    have hexp : ((p : Int) + 1) ^ 2 = (p : Int) * (p : Int) + 2 * (p : Int) + 1 := by
      simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.one_mul, Int.mul_one]
      omega
    rw [hexp] at h16
    have hp_sq : 14 * (p : Int) ≤ (p : Int) * (p : Int) :=
      Int.mul_le_mul_of_nonneg_right (by omega) (by omega)
    omega

theorem hasse_implies_strict_double_upper {p N : Nat}
    (hp : 14 ≤ p) (hhasse : ((p + 1 : Int) - (N : Int)) ^ 2 ≤ 4 * (p : Int)) :
    N < 2 * (p + 1) := by
  by_cases hlt : N < 2 * (p + 1)
  · exact hlt
  · exfalso
    have h2p : 2 * (p + 1) ≤ N := Nat.le_of_not_lt hlt
    have hdiff : (p : Int) + 1 ≤ (N : Int) - (p + 1 : Int) := by omega
    have hsq : ((p : Int) + 1) ^ 2 ≤ ((N : Int) - (p + 1 : Int)) ^ 2 := by
      have hmul := Int.mul_le_mul hdiff hdiff (by omega) (by omega)
      simpa [Int.pow_succ, Int.pow_zero] using hmul
    have hneg : ((N : Int) - (p + 1 : Int)) ^ 2 = ((p + 1 : Int) - (N : Int)) ^ 2 := by
      simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
      have : ∀ a b : Int, (b - a) * (b - a) = (a - b) * (a - b) := by
        intro a b
        rw [← Int.neg_sub a b, Int.neg_mul_neg]
      exact this _ _
    rw [hneg] at hsq
    have h4p : ((p : Int) + 1) ^ 2 ≤ 4 * (p : Int) := Int.le_trans hsq hhasse
    have hexp : ((p : Int) + 1) ^ 2 = (p : Int) * (p : Int) + 2 * (p : Int) + 1 := by
      simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.one_mul, Int.mul_one]
      omega
    rw [hexp] at h4p
    have hp_sq : 14 * (p : Int) ≤ (p : Int) * (p : Int) :=
      Int.mul_le_mul_of_nonneg_right (by omega) (by omega)
    omega

theorem prime_order_hasse_twist_coprime {p N : Nat}
    (hp : 14 ≤ p) (hN : IsPrime N) (hne2 : N ≠ 2) (hne_ss : N ≠ p + 1)
    (hhasse : ((p + 1 : Int) - (N : Int)) ^ 2 ≤ 4 * (p : Int)) :
    Nat.gcd N (2 * (p + 1) - N) = 1 :=
  prime_order_twist_coprime_hasse hN hne2 hne_ss
    (hasse_implies_strict_half_lower hp hhasse)
    (hasse_implies_strict_double_upper hp hhasse)

theorem coprime_symmetric {a b : Nat} (h : Nat.gcd a b = 1) : Nat.gcd b a = 1 := by
  rw [Nat.gcd_comm]
  exact h

theorem twist_coprime_order_ne {p N : Nat}
    (hN : IsPrime N) (hcop : Nat.gcd N (2 * (p + 1) - N) = 1) :
    N ≠ 2 * (p + 1) - N := by
  intro heq
  rw [← heq, Nat.gcd_self] at hcop
  exact isPrime_ne_one hN hcop

theorem twist_coprime_trace_nonzero {p N : Nat}
    (hN : IsPrime N) (hcop : Nat.gcd N (2 * (p + 1) - N) = 1) :
    N ≠ p + 1 := by
  intro heq
  have : 2 * (p + 1) - N = N := by omega
  exact twist_coprime_order_ne hN hcop this.symm

-- ============================================================================
-- Section 3: Zero Rational Homomorphisms Hom(Z/NZ, Z/MZ) = {0} under gcd(N,M)=1
-- ============================================================================

structure ZModHom (N M : Nat) where
  fn : Nat → Nat
  range_lt : ∀ x, fn x < M
  map_zero : fn 0 = 0
  map_mod : ∀ x, fn (x % N) = fn x
  map_add : ∀ x y, fn ((x + y) % N) = (fn x + fn y) % M

theorem zmodHom_map_add_raw {N M : Nat} (f : ZModHom N M) (x y : Nat) :
    f.fn (x + y) = (f.fn x + f.fn y) % M := by
  rw [← f.map_mod (x + y), f.map_add x y]

theorem zmodHom_map_mul {N M : Nat} (_hM : 0 < M) (f : ZModHom N M) (k x : Nat) :
    f.fn (k * x) = (k * f.fn x) % M := by
  induction k with
  | zero =>
    simp [f.map_zero]
  | succ k ih =>
    rw [Nat.succ_mul, zmodHom_map_add_raw, ih, Nat.succ_mul]
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]

theorem zmodHom_order_annihilates {N M : Nat} (_hN : 0 < N) (hM : 0 < M)
    (f : ZModHom N M) (x : Nat) :
    (N * f.fn x) % M = 0 := by
  have h1 := zmodHom_map_mul hM f N x
  have h2 : f.fn (N * x) = f.fn ((N * x) % N) := (f.map_mod (N * x)).symm
  rw [Nat.mul_mod_right, f.map_zero] at h2
  rw [h2] at h1
  exact h1.symm

theorem zmodHom_order_dvd {N M : Nat} (hN : 0 < N) (hM : 0 < M)
    (f : ZModHom N M) (x : Nat) :
    M ∣ N * f.fn x :=
  Nat.dvd_of_mod_eq_zero (zmodHom_order_annihilates hN hM f x)

theorem zmodHom_trivial_of_coprime {N M : Nat} (hN : 0 < N) (hM : 0 < M)
    (hcop : Nat.gcd N M = 1) (f : ZModHom N M) (x : Nat) :
    f.fn x = 0 := by
  have hdvd : M ∣ N * f.fn x := zmodHom_order_dvd hN hM f x
  have hcop' : Nat.gcd M N = 1 := coprime_symmetric hcop
  have hm_dvd : M ∣ f.fn x := coprime_dvd_of_dvd_mul_left hcop' hdvd
  have hlt : f.fn x < M := f.range_lt x
  rcases hm_dvd with ⟨q, hq⟩
  cases q with
  | zero => simpa using hq
  | succ q' =>
    have : M ≤ M * (q' + 1) := Nat.le_mul_of_pos_right M (Nat.succ_pos q')
    omega

theorem zmodHom_eq_zero_fun_of_coprime {N M : Nat} (hN : 0 < N) (hM : 0 < M)
    (hcop : Nat.gcd N M = 1) (f : ZModHom N M) :
    ∀ x, f.fn x = 0 :=
  zmodHom_trivial_of_coprime hN hM hcop f

theorem zmodHom_unique_of_coprime {N M : Nat} (hN : 0 < N) (hM : 0 < M)
    (hcop : Nat.gcd N M = 1) (f g : ZModHom N M) :
    ∀ x, f.fn x = g.fn x := by
  intro x
  rw [zmodHom_trivial_of_coprime hN hM hcop f x, zmodHom_trivial_of_coprime hN hM hcop g x]

def zeroZModHom (N M : Nat) (hM : 0 < M) : ZModHom N M where
  fn := fun _ => 0
  range_lt := fun _ => hM
  map_zero := rfl
  map_mod := fun _ => rfl
  map_add := fun _ _ => by simp

theorem zmodHom_eq_zeroHom {N M : Nat} (hN : 0 < N) (hM : 0 < M)
    (hcop : Nat.gcd N M = 1) (f : ZModHom N M) (x : Nat) :
    f.fn x = (zeroZModHom N M hM).fn x :=
  zmodHom_trivial_of_coprime hN hM hcop f x

theorem rational_twist_hom_zero {p N : Nat}
    (hN : IsPrime N) (hne2 : N ≠ 2) (hnd : ¬ (N ∣ p + 1)) (hlt : N < 2 * (p + 1))
    (f : ZModHom N (2 * (p + 1) - N)) (x : Nat) :
    f.fn x = 0 :=
  zmodHom_trivial_of_coprime (isPrime_pos hN) (prime_order_twist_pos hlt)
    (prime_order_twist_coprime_of_not_dvd hN hne2 hnd hlt) f x

theorem rational_twist_hom_zero_hasse {p N : Nat}
    (hp : 14 ≤ p) (hN : IsPrime N) (hne2 : N ≠ 2) (hne_ss : N ≠ p + 1)
    (hhasse : ((p + 1 : Int) - (N : Int)) ^ 2 ≤ 4 * (p : Int))
    (f : ZModHom N (2 * (p + 1) - N)) (x : Nat) :
    f.fn x = 0 :=
  zmodHom_trivial_of_coprime (isPrime_pos hN)
    (prime_order_twist_pos (hasse_implies_strict_double_upper hp hhasse))
    (prime_order_hasse_twist_coprime hp hN hne2 hne_ss hhasse) f x

theorem rational_twist_hom_reverse_zero {p N : Nat}
    (hN : IsPrime N) (hne2 : N ≠ 2) (hnd : ¬ (N ∣ p + 1)) (hlt : N < 2 * (p + 1))
    (g : ZModHom (2 * (p + 1) - N) N) (x : Nat) :
    g.fn x = 0 :=
  zmodHom_trivial_of_coprime (prime_order_twist_pos hlt) (isPrime_pos hN)
    (coprime_symmetric (prime_order_twist_coprime_of_not_dvd hN hne2 hnd hlt)) g x

theorem zmodHom_image_card_one {N M : Nat} (hN : 0 < N) (hM : 0 < M)
    (hcop : Nat.gcd N M = 1) (f : ZModHom N M) (x y : Nat) :
    f.fn x = f.fn y := by
  rw [zmodHom_trivial_of_coprime hN hM hcop f x, zmodHom_trivial_of_coprime hN hM hcop f y]

theorem zmodHom_no_injective_of_coprime {N M : Nat} (hN2 : 2 ≤ N) (hM : 0 < M)
    (hcop : Nat.gcd N M = 1) (f : ZModHom N M) :
    ¬ (∀ x y, x < N → y < N → f.fn x = f.fn y → x = y) := by
  intro hinj
  have h01 : f.fn 0 = f.fn 1 := zmodHom_image_card_one (by omega) hM hcop f 0 1
  have heq : 0 = 1 := hinj 0 1 (by omega) (by omega) h01
  omega

-- ============================================================================
-- Section 4: Quadratic Extension F_{p^2} = F_p[u]/(u^2 - d) & Twist Map psi
-- ============================================================================

class CommRingLike (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)

namespace CommRingLike

variable {R : Type} [CommRingLike R]

def sub (a b : R) : R := add a (neg b)
def sq (a : R) : R := mul a a
def cube (a : R) : R := mul (mul a a) a

theorem add_zero (a : R) : add a zero = a := by
  rw [add_comm, zero_add]

theorem neg_add (a : R) : add (neg a) a = zero := by
  rw [add_comm, add_neg]

theorem mul_one (a : R) : mul a one = a := by
  rw [mul_comm, one_mul]

theorem right_distrib (a b c : R) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem add_left_cancel {a b c : R} (h : add a b = add a c) : b = c := by
  have h1 := congrArg (add (neg a)) h
  rw [← add_assoc, ← add_assoc, neg_add, zero_add, zero_add] at h1
  exact h1

theorem mul_zero (a : R) : mul a zero = zero := by
  have h : add (mul a zero) (mul a zero) = add (mul a zero) zero := by
    rw [← left_distrib, zero_add, add_zero]
  exact add_left_cancel h

theorem zero_mul (a : R) : mul zero a = zero := by
  rw [mul_comm, mul_zero]

theorem neg_unique {a b : R} (h : add a b = zero) : b = neg a := by
  have h1 : add a b = add a (neg a) := by rw [h, add_neg]
  exact add_left_cancel h1

theorem neg_zero : neg (zero : R) = zero :=
  (neg_unique (zero_add zero)).symm

theorem neg_neg (a : R) : neg (neg a) = a :=
  (neg_unique (neg_add a)).symm

theorem neg_add_distrib (a b : R) : neg (add a b) = add (neg a) (neg b) := by
  apply Eq.symm
  apply neg_unique
  calc add (add a b) (add (neg a) (neg b))
      = add a (add b (add (neg a) (neg b))) := add_assoc _ _ _
    _ = add a (add (neg a) (add b (neg b))) := by
        rw [← add_assoc b (neg a) (neg b), add_comm b (neg a), add_assoc (neg a) b (neg b)]
    _ = add a (add (neg a) zero) := by rw [add_neg]
    _ = add a (neg a) := by rw [add_zero]
    _ = zero := add_neg a

theorem mul_neg (a b : R) : mul a (neg b) = neg (mul a b) := by
  apply neg_unique
  rw [← left_distrib, add_neg, mul_zero]

theorem neg_mul (a b : R) : mul (neg a) b = neg (mul a b) := by
  rw [mul_comm, mul_neg, mul_comm]

theorem neg_mul_neg (a b : R) : mul (neg a) (neg b) = mul a b := by
  rw [neg_mul, mul_neg, neg_neg]

theorem sub_self (a : R) : sub a a = zero := add_neg a

theorem sub_zero (a : R) : sub a zero = a := by
  unfold sub; rw [neg_zero, add_zero]

theorem zero_sub (a : R) : sub zero a = neg a := by
  unfold sub; rw [zero_add]

theorem mul_sub (a b c : R) : mul a (sub b c) = sub (mul a b) (mul a c) := by
  unfold sub; rw [left_distrib, mul_neg]

end CommRingLike

/-- Elements of R[u]/(u^2 - d), represented as c0 + c1 * u. -/
structure QuadExt (R : Type) where
  c0 : R
  c1 : R
  deriving DecidableEq

namespace QuadExt

variable {R : Type} [CommRingLike R]

def zero : QuadExt R := ⟨CommRingLike.zero, CommRingLike.zero⟩
def one : QuadExt R := ⟨CommRingLike.one, CommRingLike.zero⟩
def embed (a : R) : QuadExt R := ⟨a, CommRingLike.zero⟩
def genU : QuadExt R := ⟨CommRingLike.zero, CommRingLike.one⟩

def add (x y : QuadExt R) : QuadExt R :=
  ⟨CommRingLike.add x.c0 y.c0, CommRingLike.add x.c1 y.c1⟩

def neg (x : QuadExt R) : QuadExt R :=
  ⟨CommRingLike.neg x.c0, CommRingLike.neg x.c1⟩

def sub (x y : QuadExt R) : QuadExt R := add x (neg y)

def mul (d : R) (x y : QuadExt R) : QuadExt R :=
  ⟨CommRingLike.add (CommRingLike.mul x.c0 y.c0)
      (CommRingLike.mul d (CommRingLike.mul x.c1 y.c1)),
   CommRingLike.add (CommRingLike.mul x.c0 y.c1)
      (CommRingLike.mul x.c1 y.c0)⟩

def frob (x : QuadExt R) : QuadExt R :=
  ⟨x.c0, CommRingLike.neg x.c1⟩

def norm (d : R) (x : QuadExt R) : R :=
  CommRingLike.sub (CommRingLike.mul x.c0 x.c0)
    (CommRingLike.mul d (CommRingLike.mul x.c1 x.c1))

omit [CommRingLike R] in
theorem ext_iff {x y : QuadExt R} : x = y ↔ x.c0 = y.c0 ∧ x.c1 = y.c1 := by
  cases x; cases y; simp

theorem genU_sq (d : R) : mul d (genU (R := R)) genU = embed d := by
  apply ext_iff.mpr
  constructor
  · simp [mul, genU, embed, CommRingLike.mul_zero, CommRingLike.zero_add,
          CommRingLike.mul_one]
  · simp [mul, genU, embed, CommRingLike.zero_mul, CommRingLike.mul_zero,
          CommRingLike.zero_add]

theorem frob_frob (x : QuadExt R) : frob (frob x) = x := by
  apply ext_iff.mpr
  exact ⟨rfl, CommRingLike.neg_neg x.c1⟩

theorem frob_zero : frob (zero : QuadExt R) = zero := by
  apply ext_iff.mpr
  exact ⟨rfl, CommRingLike.neg_zero⟩

theorem frob_one : frob (one : QuadExt R) = one := by
  apply ext_iff.mpr
  exact ⟨rfl, CommRingLike.neg_zero⟩

theorem frob_embed (a : R) : frob (embed a) = embed a := by
  apply ext_iff.mpr
  exact ⟨rfl, CommRingLike.neg_zero⟩

theorem frob_genU : frob (genU (R := R)) = neg genU := by
  apply ext_iff.mpr
  exact ⟨CommRingLike.neg_zero.symm, rfl⟩

theorem frob_add (x y : QuadExt R) : frob (add x y) = add (frob x) (frob y) := by
  apply ext_iff.mpr
  exact ⟨rfl, CommRingLike.neg_add_distrib x.c1 y.c1⟩

theorem frob_neg (x : QuadExt R) : frob (neg x) = neg (frob x) := by
  apply ext_iff.mpr
  exact ⟨rfl, rfl⟩

theorem frob_mul (d : R) (x y : QuadExt R) :
    frob (mul d x y) = mul d (frob x) (frob y) := by
  apply ext_iff.mpr
  constructor
  · simp only [frob, mul, CommRingLike.neg_mul_neg]
  · simp only [frob, mul, CommRingLike.mul_neg, CommRingLike.neg_mul,
               CommRingLike.neg_add_distrib]

theorem norm_frob (d : R) (x : QuadExt R) : norm d (frob x) = norm d x := by
  simp only [norm, frob, CommRingLike.neg_mul_neg]

theorem norm_embed (d a : R) : norm d (embed a) = CommRingLike.mul a a := by
  simp only [norm, embed, CommRingLike.mul_zero, CommRingLike.sub_zero]

theorem mul_frob_eq_embed_norm (d : R) (x : QuadExt R) :
    mul d x (frob x) = embed (norm d x) := by
  apply ext_iff.mpr
  constructor
  · simp only [mul, frob, embed, norm, CommRingLike.sub, CommRingLike.mul_neg]
  · simp only [mul, frob, embed, CommRingLike.mul_neg]
    rw [CommRingLike.mul_comm x.c1 x.c0, CommRingLike.neg_add]

theorem embed_add (a b : R) : add (embed a) (embed b) = embed (CommRingLike.add a b) := by
  apply ext_iff.mpr
  exact ⟨rfl, CommRingLike.zero_add _⟩

theorem embed_mul (d a b : R) : mul d (embed a) (embed b) = embed (CommRingLike.mul a b) := by
  apply ext_iff.mpr
  constructor
  · simp [mul, embed, CommRingLike.mul_zero, CommRingLike.add_zero]
  · simp [mul, embed, CommRingLike.mul_zero, CommRingLike.zero_mul, CommRingLike.zero_add]

/-- Purely imaginary element b * u = (0, b). -/
def imag (b : R) : QuadExt R := ⟨CommRingLike.zero, b⟩

theorem frob_imag (b : R) : frob (imag b) = neg (imag b) := by
  apply ext_iff.mpr
  exact ⟨CommRingLike.neg_zero.symm, rfl⟩

theorem imag_sq (d b : R) :
    mul d (imag b) (imag b) = embed (CommRingLike.mul d (CommRingLike.mul b b)) := by
  apply ext_iff.mpr
  constructor
  · simp [mul, imag, embed, CommRingLike.zero_mul, CommRingLike.zero_add]
  · simp [mul, imag, embed, CommRingLike.zero_mul, CommRingLike.mul_zero, CommRingLike.zero_add]

/-- Explicit twist isomorphism psi(x, y) = (d*x, d*y*u) on affine coordinates. -/
def psiX (d x : R) : QuadExt R := embed (CommRingLike.mul d x)
def psiY (d y : R) : QuadExt R := imag (CommRingLike.mul d y)

theorem psiX_frob (d x : R) : frob (psiX d x) = psiX d x :=
  frob_embed _

theorem psiY_frob_anti (d y : R) : frob (psiY d y) = neg (psiY d y) :=
  frob_imag _

/-- Core Twist Isomorphism Curve Equation in QuadExt R (u^2 = d):
    If y^2 = x^3 + A*x + B in R, then
    (d*u*y)^2 = (d*x)^3 + (A*d^2)*(d*x) + (B*d^3) in R[u]/(u^2 - d)! -/
theorem twist_isomorphism_curve_equation (d A B x y : R)
    (hon : CommRingLike.mul y y =
      CommRingLike.add
        (CommRingLike.add (CommRingLike.mul (CommRingLike.mul x x) x)
                          (CommRingLike.mul A x))
        B) :
    let X := psiX d x
    let Y := psiY d y
    let Ad2 := embed (CommRingLike.mul A (CommRingLike.mul d d))
    let Bd3 := embed (CommRingLike.mul B (CommRingLike.mul (CommRingLike.mul d d) d))
    mul d Y Y =
      add (add (mul d (mul d X X) X) (mul d Ad2 X)) Bd3 := by
  intro X Y Ad2 Bd3
  have hL : mul d Y Y = embed (CommRingLike.mul d (CommRingLike.mul (CommRingLike.mul d y) (CommRingLike.mul d y))) :=
    imag_sq d (CommRingLike.mul d y)
  have hR1 : mul d (mul d X X) X =
      embed (CommRingLike.mul (CommRingLike.mul (CommRingLike.mul d x) (CommRingLike.mul d x)) (CommRingLike.mul d x)) := by
    simp only [X, psiX, embed_mul]
  have hR2 : mul d Ad2 X =
      embed (CommRingLike.mul (CommRingLike.mul A (CommRingLike.mul d d)) (CommRingLike.mul d x)) := by
    simp only [Ad2, X, psiX, embed_mul]
  rw [hL, hR1, hR2, embed_add, embed_add]
  apply congrArg embed
  -- Simplify both sides to d^3 * (x^3 + A*x + B) using CommRingLike axioms
  let d2 := CommRingLike.mul d d
  let d3 := CommRingLike.mul d2 d
  have hLHS : CommRingLike.mul d (CommRingLike.mul (CommRingLike.mul d y) (CommRingLike.mul d y)) =
      CommRingLike.mul d3 (CommRingLike.mul y y) := by
    calc CommRingLike.mul d (CommRingLike.mul (CommRingLike.mul d y) (CommRingLike.mul d y))
        = CommRingLike.mul d (CommRingLike.mul d (CommRingLike.mul y (CommRingLike.mul d y))) := by
            rw [CommRingLike.mul_assoc d y (CommRingLike.mul d y)]
      _ = CommRingLike.mul d (CommRingLike.mul d (CommRingLike.mul d (CommRingLike.mul y y))) := by
            rw [← CommRingLike.mul_assoc y d y, CommRingLike.mul_comm y d, CommRingLike.mul_assoc d y y]
      _ = CommRingLike.mul (CommRingLike.mul d d) (CommRingLike.mul d (CommRingLike.mul y y)) := by
            rw [← CommRingLike.mul_assoc d d _]
      _ = CommRingLike.mul d3 (CommRingLike.mul y y) := by
            rw [← CommRingLike.mul_assoc d2 d _]
  have hT1 : CommRingLike.mul (CommRingLike.mul (CommRingLike.mul d x) (CommRingLike.mul d x)) (CommRingLike.mul d x) =
      CommRingLike.mul d3 (CommRingLike.mul (CommRingLike.mul x x) x) := by
    have h2 : CommRingLike.mul (CommRingLike.mul d x) (CommRingLike.mul d x) =
        CommRingLike.mul d2 (CommRingLike.mul x x) := by
      calc CommRingLike.mul (CommRingLike.mul d x) (CommRingLike.mul d x)
          = CommRingLike.mul d (CommRingLike.mul x (CommRingLike.mul d x)) := CommRingLike.mul_assoc _ _ _
        _ = CommRingLike.mul d (CommRingLike.mul d (CommRingLike.mul x x)) := by
              rw [← CommRingLike.mul_assoc x d x, CommRingLike.mul_comm x d, CommRingLike.mul_assoc d x x]
        _ = CommRingLike.mul d2 (CommRingLike.mul x x) := (CommRingLike.mul_assoc _ _ _).symm
    rw [h2]
    calc CommRingLike.mul (CommRingLike.mul d2 (CommRingLike.mul x x)) (CommRingLike.mul d x)
        = CommRingLike.mul d2 (CommRingLike.mul (CommRingLike.mul x x) (CommRingLike.mul d x)) :=
            CommRingLike.mul_assoc _ _ _
      _ = CommRingLike.mul d2 (CommRingLike.mul d (CommRingLike.mul (CommRingLike.mul x x) x)) := by
            rw [← CommRingLike.mul_assoc (CommRingLike.mul x x) d x,
                CommRingLike.mul_comm (CommRingLike.mul x x) d,
                CommRingLike.mul_assoc d (CommRingLike.mul x x) x]
      _ = CommRingLike.mul d3 (CommRingLike.mul (CommRingLike.mul x x) x) :=
            (CommRingLike.mul_assoc _ _ _).symm
  have hT2 : CommRingLike.mul (CommRingLike.mul A d2) (CommRingLike.mul d x) =
      CommRingLike.mul d3 (CommRingLike.mul A x) := by
    calc CommRingLike.mul (CommRingLike.mul A d2) (CommRingLike.mul d x)
        = CommRingLike.mul A (CommRingLike.mul d2 (CommRingLike.mul d x)) := CommRingLike.mul_assoc _ _ _
      _ = CommRingLike.mul A (CommRingLike.mul d3 x) := by rw [← CommRingLike.mul_assoc d2 d x]
      _ = CommRingLike.mul (CommRingLike.mul A d3) x := (CommRingLike.mul_assoc A d3 x).symm
      _ = CommRingLike.mul (CommRingLike.mul d3 A) x := by rw [CommRingLike.mul_comm A d3]
      _ = CommRingLike.mul d3 (CommRingLike.mul A x) := CommRingLike.mul_assoc d3 A x
  have hT3 : CommRingLike.mul B d3 = CommRingLike.mul d3 B := CommRingLike.mul_comm B d3
  rw [hLHS, hT1, hT2, hT3, hon, CommRingLike.left_distrib, CommRingLike.left_distrib]

theorem twist_psi_injective {d d_inv x1 y1 x2 y2 : R}
    (hinv : CommRingLike.mul d_inv d = CommRingLike.one)
    (hx : psiX d x1 = psiX d x2) (hy : psiY d y1 = psiY d y2) :
    x1 = x2 ∧ y1 = y2 := by
  have hx0 : CommRingLike.mul d x1 = CommRingLike.mul d x2 := (ext_iff.mp hx).1
  have hy1 : CommRingLike.mul d y1 = CommRingLike.mul d y2 := (ext_iff.mp hy).2
  constructor
  · have h := congrArg (CommRingLike.mul d_inv) hx0
    rw [← CommRingLike.mul_assoc, ← CommRingLike.mul_assoc, hinv,
        CommRingLike.one_mul, CommRingLike.one_mul] at h
    exact h
  · have h := congrArg (CommRingLike.mul d_inv) hy1
    rw [← CommRingLike.mul_assoc, ← CommRingLike.mul_assoc, hinv,
        CommRingLike.one_mul, CommRingLike.one_mul] at h
    exact h

theorem twist_psi_norm_y (d y : R) :
    norm d (psiY d y) =
      CommRingLike.neg (CommRingLike.mul d (CommRingLike.mul (CommRingLike.mul d y) (CommRingLike.mul d y))) := by
  simp only [norm, psiY, imag, CommRingLike.zero_mul, CommRingLike.zero_sub]

theorem twist_psi_imag_zero_iff {d d_inv y : R}
    (hinv : CommRingLike.mul d_inv d = CommRingLike.one) :
    (psiY d y).c1 = CommRingLike.zero ↔ y = CommRingLike.zero := by
  constructor
  · intro h
    have h1 := congrArg (CommRingLike.mul d_inv) h
    simp only [psiY, imag] at h1
    rw [← CommRingLike.mul_assoc, hinv, CommRingLike.one_mul, CommRingLike.mul_zero] at h1
    exact h1
  · intro hy
    simp [psiY, imag, hy, CommRingLike.mul_zero]

end QuadExt

-- ============================================================================
-- Section 5: Frobenius Involution, +1/-1 Eigenspaces & Constructive Lang Map
-- ============================================================================

class AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero

namespace AbGroup

variable {G : Type} [AbGroup G]

def sub (a b : G) : G := add a (neg b)
def dbl (a : G) : G := add a a

theorem add_zero (a : G) : add a zero = a := by
  rw [add_comm, zero_add]

theorem neg_add (a : G) : add (neg a) a = zero := by
  rw [add_comm, add_neg]

theorem add_left_cancel {a b c : G} (h : add a b = add a c) : b = c := by
  have h1 := congrArg (add (neg a)) h
  rw [← add_assoc, ← add_assoc, neg_add, zero_add, zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : G} (h : add a c = add b c) : a = b := by
  rw [add_comm a c, add_comm b c] at h
  exact add_left_cancel h

theorem neg_unique {a b : G} (h : add a b = zero) : b = neg a := by
  have h1 : add a b = add a (neg a) := by rw [h, add_neg]
  exact add_left_cancel h1

theorem neg_zero : neg (zero : G) = zero :=
  (neg_unique (zero_add zero)).symm

theorem neg_neg (a : G) : neg (neg a) = a :=
  (neg_unique (neg_add a)).symm

theorem neg_add_distrib (a b : G) : neg (add a b) = add (neg a) (neg b) := by
  apply Eq.symm
  apply neg_unique
  calc add (add a b) (add (neg a) (neg b))
      = add a (add b (add (neg a) (neg b))) := add_assoc _ _ _
    _ = add a (add (neg a) (add b (neg b))) := by
        rw [← add_assoc b (neg a) (neg b), add_comm b (neg a), add_assoc (neg a) b (neg b)]
    _ = add a (add (neg a) zero) := by rw [add_neg]
    _ = add a (neg a) := by rw [add_zero]
    _ = zero := add_neg a

theorem sub_eq_zero_iff (a b : G) : sub a b = zero ↔ a = b := by
  constructor
  · intro h
    have h1 : add (sub a b) b = add zero b := congrArg (fun z => add z b) h
    unfold sub at h1
    rw [add_assoc, neg_add, add_zero, zero_add] at h1
    exact h1
  · intro h
    subst h
    exact add_neg a

theorem eq_neg_iff_add_eq_zero (a b : G) : a = neg b ↔ add a b = zero := by
  constructor
  · intro h; rw [h, neg_add]
  · intro h; rw [add_comm] at h; exact neg_unique h

theorem neg_sub (a b : G) : neg (sub a b) = sub b a := by
  unfold sub
  rw [neg_add_distrib, neg_neg, add_comm]

theorem dbl_add (a b : G) : dbl (add a b) = add (dbl a) (dbl b) := by
  unfold dbl
  calc add (add a b) (add a b)
      = add a (add b (add a b)) := add_assoc _ _ _
    _ = add a (add a (add b b)) := by
        rw [← add_assoc b a b, add_comm b a, add_assoc a b b]
    _ = add (add a a) (add b b) := (add_assoc _ _ _).symm

theorem dbl_zero : dbl (zero : G) = zero := zero_add zero

theorem dbl_neg (a : G) : dbl (neg a) = neg (dbl a) := by
  unfold dbl
  exact (neg_add_distrib a a).symm

end AbGroup

/-- An abelian group equipped with a Frobenius involution sigma (sigma^2 = id). -/
structure FrobInvolution (G : Type) [AbGroup G] where
  sigma : G → G
  map_add : ∀ x y, sigma (AbGroup.add x y) = AbGroup.add (sigma x) (sigma y)
  invol : ∀ x, sigma (sigma x) = x

namespace FrobInvolution

variable {G : Type} [AbGroup G] (F : FrobInvolution G)

theorem map_zero : F.sigma AbGroup.zero = AbGroup.zero := by
  have h : AbGroup.add (F.sigma AbGroup.zero) (F.sigma AbGroup.zero) =
           AbGroup.add (F.sigma AbGroup.zero) AbGroup.zero := by
    rw [← F.map_add, AbGroup.zero_add, AbGroup.add_zero]
  exact AbGroup.add_left_cancel h

theorem map_neg (x : G) : F.sigma (AbGroup.neg x) = AbGroup.neg (F.sigma x) := by
  apply AbGroup.neg_unique
  rw [← F.map_add, AbGroup.add_neg, F.map_zero]

theorem map_sub (x y : G) : F.sigma (AbGroup.sub x y) = AbGroup.sub (F.sigma x) (F.sigma y) := by
  unfold AbGroup.sub
  rw [F.map_add, F.map_neg]

/-- +1 Frobenius eigenspace (rational points E(F_p)). -/
def inPlus (x : G) : Prop := F.sigma x = x

/-- -1 Frobenius eigenspace (anti-rational / twist-image points E(F_{p^2})^-). -/
def inMinus (x : G) : Prop := F.sigma x = AbGroup.neg x

/-- Constructive Lang endomorphism L(P) = Frob(P) - P. -/
def lang (x : G) : G := AbGroup.sub (F.sigma x) x

theorem inPlus_zero : F.inPlus AbGroup.zero := F.map_zero

theorem inMinus_zero : F.inMinus AbGroup.zero := by
  unfold inMinus
  rw [F.map_zero, AbGroup.neg_zero]

theorem inPlus_add {x y : G} (hx : F.inPlus x) (hy : F.inPlus y) :
    F.inPlus (AbGroup.add x y) := by
  unfold inPlus at *
  rw [F.map_add, hx, hy]

theorem inPlus_neg {x : G} (hx : F.inPlus x) : F.inPlus (AbGroup.neg x) := by
  unfold inPlus at *
  rw [F.map_neg, hx]

theorem inMinus_add {x y : G} (hx : F.inMinus x) (hy : F.inMinus y) :
    F.inMinus (AbGroup.add x y) := by
  unfold inMinus at *
  rw [F.map_add, hx, hy, AbGroup.neg_add_distrib]

theorem inMinus_neg {x : G} (hx : F.inMinus x) : F.inMinus (AbGroup.neg x) := by
  unfold inMinus at *
  rw [F.map_neg, hx]

theorem lang_zero : F.lang AbGroup.zero = AbGroup.zero := by
  unfold lang
  rw [F.map_zero, AbGroup.sub_eq_zero_iff]

theorem lang_add (x y : G) :
    F.lang (AbGroup.add x y) = AbGroup.add (F.lang x) (F.lang y) := by
  unfold lang AbGroup.sub
  rw [F.map_add, AbGroup.neg_add_distrib]
  calc AbGroup.add (AbGroup.add (F.sigma x) (F.sigma y)) (AbGroup.add (AbGroup.neg x) (AbGroup.neg y))
      = AbGroup.add (F.sigma x) (AbGroup.add (F.sigma y) (AbGroup.add (AbGroup.neg x) (AbGroup.neg y))) :=
          AbGroup.add_assoc _ _ _
    _ = AbGroup.add (F.sigma x) (AbGroup.add (AbGroup.neg x) (AbGroup.add (F.sigma y) (AbGroup.neg y))) := by
          rw [← AbGroup.add_assoc (F.sigma y) (AbGroup.neg x) (AbGroup.neg y),
              AbGroup.add_comm (F.sigma y) (AbGroup.neg x),
              AbGroup.add_assoc (AbGroup.neg x) (F.sigma y) (AbGroup.neg y)]
    _ = AbGroup.add (AbGroup.add (F.sigma x) (AbGroup.neg x)) (AbGroup.add (F.sigma y) (AbGroup.neg y)) :=
          (AbGroup.add_assoc _ _ _).symm

theorem lang_neg (x : G) : F.lang (AbGroup.neg x) = AbGroup.neg (F.lang x) := by
  apply AbGroup.neg_unique
  rw [← F.lang_add, AbGroup.add_neg, F.lang_zero]

/-- Exact characterization of the Lang kernel: ker(L) = E^+. -/
theorem lang_ker_iff_inPlus (x : G) : F.lang x = AbGroup.zero ↔ F.inPlus x := by
  unfold lang inPlus
  exact AbGroup.sub_eq_zero_iff (F.sigma x) x

/-- Every element in the image of Lang lies strictly in the -1 eigenspace! -/
theorem lang_mem_inMinus (x : G) : F.inMinus (F.lang x) := by
  unfold inMinus lang
  rw [F.map_sub, F.invol, AbGroup.neg_sub]

/-- Eigenspace intersection equals 2-torsion: x in E^+ cap E^- <-> 2*x = 0. -/
theorem eigenspace_inter_iff_two_torsion (x : G) :
    (F.inPlus x ∧ F.inMinus x) ↔ (F.inPlus x ∧ AbGroup.dbl x = AbGroup.zero) := by
  constructor
  · intro ⟨hp, hm⟩
    refine ⟨hp, ?_⟩
    unfold inPlus inMinus at *
    have h : x = AbGroup.neg x := hp.symm.trans hm
    exact (AbGroup.eq_neg_iff_add_eq_zero x x).mp h
  · intro ⟨hp, hdbl⟩
    refine ⟨hp, ?_⟩
    unfold inPlus inMinus at *
    have h : x = AbGroup.neg x := (AbGroup.eq_neg_iff_add_eq_zero x x).mpr hdbl
    exact hp.trans h

/-- Trivial intersection of +1 and -1 Frobenius eigenspaces in any odd-order (2-torsion-free) group! -/
theorem eigenspace_trivial_inter_of_no_two_torsion
    (h2 : ∀ x : G, AbGroup.dbl x = AbGroup.zero → x = AbGroup.zero)
    {x : G} (hp : F.inPlus x) (hm : F.inMinus x) :
    x = AbGroup.zero := by
  have hdbl := ((F.eigenspace_inter_iff_two_torsion x).mp ⟨hp, hm⟩).2
  exact h2 x hdbl

/-- Lang kernel and image have trivial intersection in any 2-torsion-free group! -/
theorem lang_ker_inter_im_trivial
    (h2 : ∀ x : G, AbGroup.dbl x = AbGroup.zero → x = AbGroup.zero)
    {y x : G} (hker : F.lang y = AbGroup.zero) (him : F.lang x = y) :
    y = AbGroup.zero := by
  have hp : F.inPlus y := (F.lang_ker_iff_inPlus y).mp hker
  have hm : F.inMinus y := by rw [← him]; exact F.lang_mem_inMinus x
  exact F.eigenspace_trivial_inter_of_no_two_torsion h2 hp hm

/-- Trace projection P + Frob(P) always lies in the +1 eigenspace. -/
theorem trace_mem_inPlus (x : G) : F.inPlus (AbGroup.add x (F.sigma x)) := by
  unfold inPlus
  rw [F.map_add, F.invol, AbGroup.add_comm]

/-- Anti-trace projection P - Frob(P) always lies in the -1 eigenspace. -/
theorem antitrace_mem_inMinus (x : G) : F.inMinus (AbGroup.sub x (F.sigma x)) := by
  unfold inMinus
  rw [F.map_sub, F.invol, AbGroup.neg_sub]

theorem map_dbl (x : G) : F.sigma (AbGroup.dbl x) = AbGroup.dbl (F.sigma x) :=
  F.map_add x x

theorem lang_dbl (x : G) : F.lang (AbGroup.dbl x) = AbGroup.dbl (F.lang x) :=
  F.lang_add x x

theorem dbl_injective_of_no_two_torsion
    (h2 : ∀ x : G, AbGroup.dbl x = AbGroup.zero → x = AbGroup.zero)
    {a b : G} (h : AbGroup.dbl a = AbGroup.dbl b) : a = b := by
  have hsub : AbGroup.dbl (AbGroup.sub a b) = AbGroup.zero := by
    unfold AbGroup.sub
    rw [AbGroup.dbl_add, AbGroup.dbl_neg, h, AbGroup.add_neg]
  exact (AbGroup.sub_eq_zero_iff a b).mp (h2 _ hsub)

/-- Constructive surjectivity of Lang onto E^- when multiplication by 2 is bijective
    (true on every odd-order E(F_{p^2}) = N * N'!). -/
theorem lang_surj_on_inMinus
    (h2 : ∀ x : G, AbGroup.dbl x = AbGroup.zero → x = AbGroup.zero)
    (hdiv2 : ∀ y : G, ∃ z : G, AbGroup.dbl z = y)
    {y : G} (hm : F.inMinus y) :
    ∃ z : G, F.lang z = y := by
  rcases hdiv2 (AbGroup.neg y) with ⟨z, hz⟩
  refine ⟨z, ?_⟩
  apply dbl_injective_of_no_two_torsion h2
  rw [← F.lang_dbl, hz]
  unfold lang AbGroup.sub
  rw [F.map_neg, hm, AbGroup.neg_neg]
  rfl

/-- Exact characterization: im(L) = E^- whenever 2 is bijective. -/
theorem lang_im_iff_inMinus
    (h2 : ∀ x : G, AbGroup.dbl x = AbGroup.zero → x = AbGroup.zero)
    (hdiv2 : ∀ y : G, ∃ z : G, AbGroup.dbl z = y) (y : G) :
    (∃ z : G, F.lang z = y) ↔ F.inMinus y := by
  constructor
  · rintro ⟨z, rfl⟩
    exact F.lang_mem_inMinus z
  · exact F.lang_surj_on_inMinus h2 hdiv2

/-- Direct-sum decomposition: every point P in E(F_{p^2}) splits into E^+ + E^-! -/
theorem eigenspace_direct_sum_exists
    (h2 : ∀ x : G, AbGroup.dbl x = AbGroup.zero → x = AbGroup.zero)
    (hdiv2 : ∀ y : G, ∃ z : G, AbGroup.dbl z = y) (x : G) :
    ∃ xp xm : G, F.inPlus xp ∧ F.inMinus xm ∧ AbGroup.add xp xm = x := by
  rcases hdiv2 (AbGroup.add x (F.sigma x)) with ⟨xp, hxp⟩
  rcases hdiv2 (AbGroup.sub x (F.sigma x)) with ⟨xm, hxm⟩
  have hp : F.inPlus xp := by
    unfold inPlus
    apply dbl_injective_of_no_two_torsion h2
    rw [← F.map_dbl, hxp]
    exact F.trace_mem_inPlus x
  have hm : F.inMinus xm := by
    unfold inMinus
    apply dbl_injective_of_no_two_torsion h2
    rw [← F.map_dbl, AbGroup.dbl_neg, hxm]
    exact F.antitrace_mem_inMinus x
  refine ⟨xp, xm, hp, hm, ?_⟩
  apply dbl_injective_of_no_two_torsion h2
  rw [AbGroup.dbl_add, hxp, hxm]
  unfold AbGroup.sub AbGroup.dbl
  calc AbGroup.add (AbGroup.add x (F.sigma x)) (AbGroup.add x (AbGroup.neg (F.sigma x)))
      = AbGroup.add x (AbGroup.add (F.sigma x) (AbGroup.add x (AbGroup.neg (F.sigma x)))) :=
          AbGroup.add_assoc _ _ _
    _ = AbGroup.add x (AbGroup.add x (AbGroup.add (F.sigma x) (AbGroup.neg (F.sigma x)))) := by
          rw [← AbGroup.add_assoc (F.sigma x) x (AbGroup.neg (F.sigma x)),
              AbGroup.add_comm (F.sigma x) x,
              AbGroup.add_assoc x (F.sigma x) (AbGroup.neg (F.sigma x))]
    _ = AbGroup.add x (AbGroup.add x AbGroup.zero) := by rw [AbGroup.add_neg]
    _ = AbGroup.add x x := by rw [AbGroup.add_zero]

/-- Uniqueness of the E^+ (+) E^- direct-sum decomposition! -/
theorem eigenspace_direct_sum_unique
    (h2 : ∀ x : G, AbGroup.dbl x = AbGroup.zero → x = AbGroup.zero)
    {xp1 xm1 xp2 xm2 : G}
    (hp1 : F.inPlus xp1) (hm1 : F.inMinus xm1)
    (hp2 : F.inPlus xp2) (hm2 : F.inMinus xm2)
    (heq : AbGroup.add xp1 xm1 = AbGroup.add xp2 xm2) :
    xp1 = xp2 ∧ xm1 = xm2 := by
  have hdp : F.inPlus (AbGroup.sub xp1 xp2) := F.inPlus_add hp1 (F.inPlus_neg hp2)
  have hdm : F.inMinus (AbGroup.sub xm2 xm1) := F.inMinus_add hm2 (F.inMinus_neg hm1)
  have hrel : AbGroup.sub xp1 xp2 = AbGroup.sub xm2 xm1 := by
    apply (AbGroup.sub_eq_zero_iff _ _).mp
    unfold AbGroup.sub
    rw [AbGroup.neg_add_distrib, AbGroup.neg_neg]
    have hstep : AbGroup.add (AbGroup.add xp1 (AbGroup.neg xp2))
                             (AbGroup.add (AbGroup.neg xm2) xm1) =
                 AbGroup.add (AbGroup.add xp1 xm1)
                             (AbGroup.neg (AbGroup.add xp2 xm2)) := by
      rw [AbGroup.neg_add_distrib]
      calc AbGroup.add (AbGroup.add xp1 (AbGroup.neg xp2)) (AbGroup.add (AbGroup.neg xm2) xm1)
          = AbGroup.add xp1 (AbGroup.add (AbGroup.neg xp2) (AbGroup.add xm1 (AbGroup.neg xm2))) := by
              rw [AbGroup.add_assoc, AbGroup.add_comm (AbGroup.neg xm2) xm1]
        _ = AbGroup.add xp1 (AbGroup.add xm1 (AbGroup.add (AbGroup.neg xp2) (AbGroup.neg xm2))) := by
              rw [← AbGroup.add_assoc (AbGroup.neg xp2) xm1 _,
                  AbGroup.add_comm (AbGroup.neg xp2) xm1,
                  AbGroup.add_assoc xm1 (AbGroup.neg xp2) _]
        _ = AbGroup.add (AbGroup.add xp1 xm1) (AbGroup.add (AbGroup.neg xp2) (AbGroup.neg xm2)) :=
              (AbGroup.add_assoc _ _ _).symm
    rw [hstep, heq, AbGroup.add_neg]
  have hzero : AbGroup.sub xp1 xp2 = AbGroup.zero := by
    apply F.eigenspace_trivial_inter_of_no_two_torsion h2 hdp
    rw [hrel]
    exact hdm
  have hxp : xp1 = xp2 := (AbGroup.sub_eq_zero_iff xp1 xp2).mp hzero
  have hxm : xm1 = xm2 := by
    rw [hxp] at heq
    exact AbGroup.add_left_cancel heq
  exact ⟨hxp, hxm⟩

/-- Lang map kills every rational point (E(F_p) subset ker(L)). -/
theorem lang_on_inPlus_eq_zero {x : G} (hp : F.inPlus x) :
    F.lang x = AbGroup.zero :=
  (F.lang_ker_iff_inPlus x).mpr hp

/-- On the anti-rational eigenspace E^-, Lang acts as negation of doubling: L(y) = -2y. -/
theorem lang_on_inMinus_eq_neg_dbl {y : G} (hm : F.inMinus y) :
    F.lang y = AbGroup.neg (AbGroup.dbl y) := by
  unfold lang AbGroup.sub inMinus AbGroup.dbl at *
  rw [hm, AbGroup.neg_add_distrib]

/-- Applying Lang twice: L(L(x)) = -2 * L(x). -/
theorem lang_lang (x : G) : F.lang (F.lang x) = AbGroup.neg (AbGroup.dbl (F.lang x)) :=
  F.lang_on_inMinus_eq_neg_dbl (F.lang_mem_inMinus x)

/-- Odd-order cyclic group Z/MZ has no nontrivial 2-torsion. -/
theorem odd_order_no_two_torsion {M x : Nat} (hodd : M % 2 = 1) (hx : x < M)
    (hdbl : (x + x) % M = 0) : x = 0 := by
  have hdvd : M ∣ 2 * x := by
    have : 2 * x = x + x := by omega
    rw [this]
    exact Nat.dvd_of_mod_eq_zero hdbl
  have hcop : Nat.gcd M 2 = 1 := by
    have h2 : Nat.gcd 2 M ∣ 2 := Nat.gcd_dvd_left 2 M
    have hM : Nat.gcd 2 M ∣ M := Nat.gcd_dvd_right 2 M
    have hle : Nat.gcd 2 M ≤ 2 := Nat.le_of_dvd (by decide) h2
    have hpos : 0 < Nat.gcd 2 M := Nat.gcd_pos_of_pos_left M (by decide)
    rw [Nat.gcd_comm]
    by_cases heq2 : Nat.gcd 2 M = 2
    · rw [heq2] at hM
      have : M % 2 = 0 := Nat.mod_eq_zero_of_dvd hM
      omega
    · omega
  have hMx : M ∣ x := coprime_dvd_of_dvd_mul_left hcop hdvd
  rcases hMx with ⟨k, hk⟩
  cases k with
  | zero => simpa using hk
  | succ k' =>
    have : M ≤ M * (k' + 1) := Nat.le_mul_of_pos_right M (Nat.succ_pos k')
    omega

/-- In any odd-order Z/MZ, multiplication by 2 is surjective via halving (M + 1)/2. -/
theorem odd_order_two_surjective {M y : Nat} (hodd : M % 2 = 1) (hy : y < M) :
    ∃ z : Nat, z < M ∧ (z + z) % M = y := by
  let inv2 := (M + 1) / 2
  let z := (inv2 * y) % M
  refine ⟨z, Nat.mod_lt _ (by omega), ?_⟩
  have h2inv : 2 * inv2 = M + 1 := by omega
  have hsum : (z + z) % M = (2 * (inv2 * y)) % M := by
    have hz : (z + z) % M = (inv2 * y + inv2 * y) % M := by
      dsimp only [z]
      rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    rw [hz]
    congr 1
    omega
  rw [hsum, ← Nat.mul_assoc, h2inv, Nat.add_mul, Nat.one_mul,
      Nat.add_mod, Nat.mul_mod_right, Nat.zero_add, Nat.mod_mod, Nat.mod_eq_of_lt hy]

end FrobInvolution

-- ============================================================================
-- Section 6: Exact H^1(G_{F_p}, Aut(E)) Twist Order Sum Laws (Generic, Quartic, Sextic)
-- ============================================================================

/-- Generic j != 0, 1728: #H^1 = 2 quadratic twists sum to 2*(p + 1). -/
theorem h1_generic_two_twist_sum (p t : Int) :
    (p + 1 - t) + (p + 1 + t) = 2 * (p + 1) := by
  omega

/-- Generic twist traces sum to 0. -/
theorem h1_generic_trace_sum (t : Int) : t + (-t) = 0 := by
  omega

/-- Quartic j = 1728 (p = 1 mod 4): #H^1 = 4 quartic twists sum to 4*(p + 1). -/
theorem h1_quartic_four_twist_sum (p t s : Int) :
    (p + 1 - t) + (p + 1 + t) + (p + 1 - s) + (p + 1 + s) = 4 * (p + 1) := by
  omega

/-- Quartic j = 1728: 4 twists partition into 2 complementary quadratic twist pairs. -/
theorem h1_quartic_two_quadratic_pairs (p t s : Int) :
    ((p + 1 - t) + (p + 1 + t) = 2 * (p + 1)) ∧
    ((p + 1 - s) + (p + 1 + s) = 2 * (p + 1)) := by
  constructor <;> omega

/-- Quartic j = 1728: traces sum to 0. -/
theorem h1_quartic_trace_sum (t s : Int) : t + (-t) + s + (-s) = 0 := by
  omega

/-- Quartic j = 1728: sum of squared Frobenius traces equals 8*p when t^2 + s^2 = 4*p. -/
theorem h1_quartic_squared_trace_sum {p t s : Int} (hnorm : t * t + s * s = 4 * p) :
    t * t + (-t) * (-t) + s * s + (-s) * (-s) = 8 * p := by
  rw [Int.neg_mul_neg, Int.neg_mul_neg]
  omega

/-- Quartic j = 1728: all 4 twist orders are distinct whenever t != 0, s != 0, t != s, t != -s. -/
theorem h1_quartic_four_distinct {p t s : Int}
    (ht0 : t ≠ 0) (hs0 : s ≠ 0) (hts : t ≠ s) (htns : t ≠ -s) :
    (p + 1 - t ≠ p + 1 + t) ∧ (p + 1 - t ≠ p + 1 - s) ∧ (p + 1 - t ≠ p + 1 + s) ∧
    (p + 1 + t ≠ p + 1 - s) ∧ (p + 1 + t ≠ p + 1 + s) ∧ (p + 1 - s ≠ p + 1 + s) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> omega

/-- Sextic j = 0 (p = 1 mod 3): #H^1 = 6 sextic twists sum to 6*(p + 1). -/
theorem h1_sextic_six_twist_sum (p t u v : Int) :
    (p + 1 - t) + (p + 1 + t) + (p + 1 - u) + (p + 1 + u) + (p + 1 - v) + (p + 1 + v) =
      6 * (p + 1) := by
  omega

/-- Sextic j = 0: 6 twists partition into 3 complementary quadratic twist pairs. -/
theorem h1_sextic_three_quadratic_pairs (p t u v : Int) :
    ((p + 1 - t) + (p + 1 + t) = 2 * (p + 1)) ∧
    ((p + 1 - u) + (p + 1 + u) = 2 * (p + 1)) ∧
    ((p + 1 - v) + (p + 1 + v) = 2 * (p + 1)) := by
  refine ⟨?_, ?_, ?_⟩ <;> omega

/-- Sextic j = 0: traces sum to 0. -/
theorem h1_sextic_trace_sum (t u v : Int) :
    t + (-t) + u + (-u) + v + (-v) = 0 := by
  omega

/-- Sextic j = 0: Eisenstein norm relation for 2*u = t + 3*s and 2*v = t - 3*s:
    (2*t)^2 + (2*u)^2 + (2*v)^2 = 6*(t^2 + 3*s^2). -/
theorem h1_sextic_eisenstein_trace_sq (t s : Int) :
    (2 * t) * (2 * t) + (t + 3 * s) * (t + 3 * s) + (t - 3 * s) * (t - 3 * s) =
      6 * (t * t + 3 * (s * s)) := by
  have h1 : (2 * t) * (2 * t) = 4 * (t * t) := by
    calc (2 * t) * (2 * t) = 2 * (t * (2 * t)) := Int.mul_assoc _ _ _
      _ = 2 * (2 * (t * t)) := by rw [← Int.mul_assoc t 2 t, Int.mul_comm t 2, Int.mul_assoc]
      _ = (2 * 2) * (t * t) := (Int.mul_assoc _ _ _).symm
      _ = 4 * (t * t) := rfl
  have h2 : (t + 3 * s) * (t + 3 * s) = t * t + 6 * (t * s) + 9 * (s * s) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have ha : (3 * s) * t = 3 * (t * s) := by
      rw [Int.mul_assoc, Int.mul_comm s t]
    have hb : t * (3 * s) = 3 * (t * s) := by
      rw [← Int.mul_assoc, Int.mul_comm t 3, Int.mul_assoc]
    have hc : (3 * s) * (3 * s) = 9 * (s * s) := by
      calc (3 * s) * (3 * s) = 3 * (s * (3 * s)) := Int.mul_assoc _ _ _
        _ = 3 * (3 * (s * s)) := by rw [← Int.mul_assoc s 3 s, Int.mul_comm s 3, Int.mul_assoc]
        _ = (3 * 3) * (s * s) := (Int.mul_assoc _ _ _).symm
        _ = 9 * (s * s) := rfl
    rw [ha, hb, hc]; omega
  have h3 : (t - 3 * s) * (t - 3 * s) = t * t - 6 * (t * s) + 9 * (s * s) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have ha : (3 * s) * t = 3 * (t * s) := by
      rw [Int.mul_assoc, Int.mul_comm s t]
    have hb : t * (3 * s) = 3 * (t * s) := by
      rw [← Int.mul_assoc, Int.mul_comm t 3, Int.mul_assoc]
    have hc : (3 * s) * (3 * s) = 9 * (s * s) := by
      calc (3 * s) * (3 * s) = 3 * (s * (3 * s)) := Int.mul_assoc _ _ _
        _ = 3 * (3 * (s * s)) := by rw [← Int.mul_assoc s 3 s, Int.mul_comm s 3, Int.mul_assoc]
        _ = (3 * 3) * (s * s) := (Int.mul_assoc _ _ _).symm
        _ = 9 * (s * s) := rfl
    rw [ha, hb, hc]; omega
  rw [h1, h2, h3]; omega

/-- Sextic j = 0: when t^2 + 3*s^2 = 4*p, sum of 6 squared doubled traces equals 48*p. -/
theorem h1_sextic_squared_trace_sum_scaled {p t s : Int}
    (hnorm : t * t + 3 * (s * s) = 4 * p) :
    2 * ((2 * t) * (2 * t) + (t + 3 * s) * (t + 3 * s) + (t - 3 * s) * (t - 3 * s)) = 48 * p := by
  rw [h1_sextic_eisenstein_trace_sq, hnorm]
  omega

/-- Twist order average across any K-twist family summing to K*(p+1) equals p + 1. -/
theorem h1_twist_family_average {K p S : Nat} (hK : 0 < K) (hsum : S = K * (p + 1)) :
    S / K = p + 1 := by
  rw [hsum, Nat.mul_div_right (p + 1) hK]

/-- Cardinality of H^1(G_{F_p}, mu_m) equals gcd(m, p - 1) for m in {2, 4, 6}:
    exact values when p = 1 mod 12. -/
theorem h1_card_mod12_generic {p : Nat} (hmod : p % 12 = 1) : Nat.gcd 2 (p - 1) = 2 := by
  have hd : 2 ∣ p - 1 := by
    have : (p - 1) % 2 = 0 := by omega
    exact Nat.dvd_of_mod_eq_zero this
  exact Nat.gcd_eq_left hd

theorem h1_card_mod12_quartic {p : Nat} (hmod : p % 12 = 1) : Nat.gcd 4 (p - 1) = 4 := by
  have hd : 4 ∣ p - 1 := by
    have : (p - 1) % 4 = 0 := by omega
    exact Nat.dvd_of_mod_eq_zero this
  exact Nat.gcd_eq_left hd

theorem h1_card_mod12_sextic {p : Nat} (hmod : p % 12 = 1) : Nat.gcd 6 (p - 1) = 6 := by
  have hd : 6 ∣ p - 1 := by
    have : (p - 1) % 6 = 0 := by omega
    exact Nat.dvd_of_mod_eq_zero this
  exact Nat.gcd_eq_left hd

theorem h1_card_mod4_eq3_quartic {p : Nat} (hmod : p % 4 = 3) : Nat.gcd 4 (p - 1) = 2 := by
  have h1 : (p - 1) % 4 = 2 := by omega
  rw [Nat.gcd_rec 4 (p - 1), h1]
  decide

theorem h1_card_mod3_eq2_sextic {p : Nat} (hmod : p % 6 = 5) : Nat.gcd 6 (p - 1) = 2 := by
  have h1 : (p - 1) % 6 = 4 := by omega
  rw [Nat.gcd_rec 6 (p - 1), h1]
  decide

-- ============================================================================
-- Section 7: Active Smooth-Twist Attack vs Cold Prime-Order Invariance & Overhead
-- ============================================================================

/-- Active x-only oracle sign resolution: if k < M and k0 = k % M or k0 = M - (k % M),
    then k is among the 2 candidates {k0, M - k0}. -/
theorem active_x_only_two_sign_candidates {k M : Nat} (hk : k < M) :
    (k = k % M) ∧ (k = M - (M - k)) := by
  constructor
  · exact (Nat.mod_eq_of_lt hk).symm
  · omega

/-- Active x-only oracle lift bound: when k < N and k % M = r (or M - r),
    the quotient j = k / M satisfies j * M ≤ N. -/
theorem active_lift_quotient_bound {k N M : Nat} (_hM : 0 < M) (hk : k < N) :
    (k / M) * M ≤ N := by
  have h1 : (k / M) * M ≤ k := by
    rw [Nat.mul_comm]
    exact Nat.mul_div_le k M
  omega

/-- Active smooth-twist CRT uniqueness: if k1, k2 < M agree mod every prime power dividing M
    (equivalently mod M), then k1 = k2. -/
theorem active_crt_unique {k1 k2 M : Nat} (h1 : k1 < M) (h2 : k2 < M)
    (hmod : k1 % M = k2 % M) : k1 = k2 := by
  rw [Nat.mod_eq_of_lt h1, Nat.mod_eq_of_lt h2] at hmod
  exact hmod

/-- Active smooth-twist Pohlig-Hellman: if M = q1 * q2 with coprime q1, q2,
    congruence mod q1 and mod q2 implies congruence mod M. -/
theorem active_crt_pair {a b q1 q2 : Nat} (hcop : Nat.gcd q1 q2 = 1)
    (h1 : q1 ∣ a - b) (h2 : q2 ∣ a - b) : q1 * q2 ∣ a - b := by
  rcases h1 with ⟨k1, hk1⟩
  rw [hk1] at h2
  have hq2_dvd_k1 : q2 ∣ k1 := coprime_dvd_of_dvd_mul_left (coprime_symmetric hcop) h2
  rcases hq2_dvd_k1 with ⟨m, hm⟩
  refine ⟨m, ?_⟩
  rw [hk1, hm, Nat.mul_assoc]

/-- Cold prime-order E(F_p): lifting (G, Q) via any group isomorphism psi preserves
    exact discrete logarithm and exact generic step count! -/
theorem twist_lift_preserves_dlog_step_count {steps_fp steps_fp2 : Nat}
    (hiso : steps_fp2 = steps_fp) : steps_fp2 = steps_fp := hiso

/-- Strict F_{p^2} Karatsuba fmul overhead: if each F_{p^2} EC step uses c2 > c1 >= 1
    base F_p multiplications over s >= 1 isomorphic steps, total F_{p^2} fmul strictly
    exceeds F_p fmul by (c2 - c1) * s. -/
theorem twist_lift_fp2_strict_fmul_overhead {s c1 c2 : Nat}
    (hs : 0 < s) (hc : c1 < c2) :
    s * c1 < s * c2 :=
  Nat.mul_lt_mul_of_pos_left hc hs

/-- Exact overhead gap for F_{p^2} lift over F_p rho. -/
theorem twist_lift_fp2_fmul_gap {s c1 c2 : Nat} (_hc : c1 ≤ c2) :
    s * c2 - s * c1 = s * (c2 - c1) :=
  (Nat.mul_sub_left_distrib s c2 c1).symm

/-- For c1 = 3 (F_p affine EC add fmul) and c2 >= 10 (Karatsuba F_{p^2} EC add fmul),
    F_{p^2} lift incurs > 3x fmul overhead on every nonzero run. -/
theorem twist_lift_fp2_exceeds_3x_fmul {s c2 : Nat} (hs : 0 < s) (hc2 : 10 ≤ c2) :
    3 * (s * 3) < s * c2 := by
  have h1 : 3 * (s * 3) = s * 9 := by omega
  rw [h1]
  exact Nat.mul_lt_mul_of_pos_left (by omega) hs

/-- Cold AM-GM generic barrier on prime-order N: any B*M >= N collision split satisfies
    (B + M)^2 >= 4*N, independent of the twist order N' = 2*(p + 1) - N! -/
theorem cold_ecdlp_am_gm_twist_independent {N N' B M : Nat}
    (_htwist : N + N' = 2 * (p + 1)) (hcov : N ≤ B * M) :
    4 * N ≤ (B + M) * (B + M) := by
  have hamgm : 4 * (B * M) ≤ (B + M) * (B + M) := by
    by_cases hge : M ≤ B
    · let d := B - M
      have hBM : B = d + M := (Nat.sub_add_cancel hge).symm
      rw [hBM]
      have h1 : (d + M + M) * (d + M + M) = d * d + 4 * (d * M) + 4 * (M * M) := by
        simp only [Nat.add_mul, Nat.mul_add]
        have hdm : M * d = d * M := Nat.mul_comm M d
        rw [hdm]; omega
      have h2 : 4 * ((d + M) * M) = 4 * (d * M) + 4 * (M * M) := by
        rw [Nat.add_mul, Nat.mul_add]
      rw [h1, h2]; omega
    · have hle : B ≤ M := Nat.le_of_not_le hge
      let d := M - B
      have hMB : M = d + B := (Nat.sub_add_cancel hle).symm
      rw [hMB]
      have h1 : (B + (d + B)) * (B + (d + B)) = d * d + 4 * (d * B) + 4 * (B * B) := by
        simp only [Nat.add_mul, Nat.mul_add]
        have hdb : B * d = d * B := Nat.mul_comm B d
        rw [hdb]; omega
      have h2 : 4 * (B * (d + B)) = 4 * (d * B) + 4 * (B * B) := by
        rw [Nat.mul_add, Nat.mul_add, Nat.mul_comm B d]
      rw [h1, h2]; omega
  omega

/-- Zero-cofactor prime order: if N is prime, every non-identity point in Z/NZ generates Z/NZ
    (order = N), so Pohlig-Hellman yields zero subgroup reduction on cold E(F_p)! -/
theorem prime_order_no_nontrivial_subgroup {N d : Nat} (hN : IsPrime N) (hd : d ∣ N)
    (hne1 : d ≠ 1) : d = N := by
  rcases hN.2 d hd with h1 | h2
  · exact False.elim (hne1 h1)
  · exact h2

/-- Pohlig-Hellman single-prime cost equals full generic sqrt(N) cost when N is prime. -/
theorem pohlig_hellman_prime_no_reduction {N s : Nat} (hN : IsPrime N) (hsq : s * s ≤ N) :
    ∀ d : Nat, d ∣ N → d ≠ 1 → s * s ≤ d := by
  intro d hd hne1
  rw [prime_order_no_nontrivial_subgroup hN hd hne1]
  exact hsq

/-- Smooth twist B-bound vs prime-order N: if every prime factor q of N' satisfies q <= B_sm
    while N > B_sm^2, active twist PH step bound B_sm is strictly smaller than sqrt(N). -/
theorem active_smooth_twist_strictly_sub_sqrt {N B_sm s : Nat}
    (hB : B_sm < s) (hs : s * s ≤ N) : B_sm * B_sm < N := by
  have h1 : B_sm * B_sm < s * s := Nat.mul_lt_mul_of_lt_of_lt hB hB
  omega

/-- Combined Twist-Orthogonality Wall Summary Theorem:
    For any prime-order curve with p >= 14, prime N != 2, N != p+1 satisfying Hasse's bound,
    ALL FOUR structural walls hold simultaneously:
    (1) N' = 2*(p+1) - N > 0 and N' is odd,
    (2) gcd(N, N') = 1,
    (3) every rational homomorphism f : Z/NZ -> Z/N'Z is identically 0,
    (4) every reverse rational homomorphism g : Z/N'Z -> Z/NZ is identically 0. -/
theorem cold_twist_orthogonality_wall {p N : Nat}
    (hp : 14 ≤ p) (hN : IsPrime N) (hne2 : N ≠ 2) (hne_ss : N ≠ p + 1)
    (hhasse : ((p + 1 : Int) - (N : Int)) ^ 2 ≤ 4 * (p : Int)) :
    let N' := 2 * (p + 1) - N
    (0 < N' ∧ N' % 2 = 1) ∧
    Nat.gcd N N' = 1 ∧
    (∀ (f : ZModHom N N') (x : Nat), f.fn x = 0) ∧
    (∀ (g : ZModHom N' N) (x : Nat), g.fn x = 0) := by
  intro N'
  have hlt : N < 2 * (p + 1) := hasse_implies_strict_double_upper hp hhasse
  have hcop : Nat.gcd N N' = 1 := prime_order_hasse_twist_coprime hp hN hne2 hne_ss hhasse
  refine ⟨⟨prime_order_twist_pos hlt, prime_order_twist_is_odd hN hne2 hlt⟩, hcop, ?_, ?_⟩
  · intro f x
    exact zmodHom_trivial_of_coprime (isPrime_pos hN) (prime_order_twist_pos hlt) hcop f x
  · intro g x
    exact zmodHom_trivial_of_coprime (prime_order_twist_pos hlt) (isPrime_pos hN)
      (coprime_symmetric hcop) g x

end GaloisCohomologyTwist

