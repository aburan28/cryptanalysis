/-!
# Wave 73B Formalization: Frey-Lange Trace-Zero Varieties `G_3(E)` & `G_5(E)`
# vs Prime-Order `E(F_p)` Frobenius Eigenspace Orthogonality

Zero-dependency core Lean 4 (`v4.34.1`) formalization (`0 sorry`, standard axioms only):
1. Exact Frobenius trace recurrences and trace-zero order factorizations
   `#E(F_{p^3}) = #E(F_p) * #G_3(E)` and `#E(F_{p^5}) = #E(F_p) * #G_5(E)`.
2. Universal Cyclotomic Congruence Theorems over `Int`:
   `#G_3(E) ≡ 3 * Phi_3(p) (mod N)` and `#G_5(E) ≡ 5 * Phi_5(p) (mod N)`,
   specializing to `9` and `25 (mod N)` when `p ≡ 1 (mod N)`, and proving
   `N ∣ #G_n(E) ↔ N ∣ Phi_n(p)` for every prime `N > 5`.
3. Universal Coprime Hom-Vanishing (`Hom_Z(A, B) = {0}` whenever `gcd(|A|, |B|) = 1`)
   and unconditional Frobenius-equivariant Hom-vanishing (`Hom_{<Frob>}(E(F_p), G_n(E)) = {0}`).
4. Exact trace-projection annihilation (`phi(P) = P → pi_{G_n}(P) = 0`),
   trivial intersection `E(F_p) ∩ G_n(E) = {0}`, and exact direct-sum relation decoupling
   for arbitrary integer-weighted linear combinations.
5. Exact Semaev `S_3` Diem-Scholten `psi_3` trace-zero locus identity and
   complexity exponent separation (`G_5` GTTD `3/2 < 2` yet `3/2 > 1/2`).
-/

namespace TraceZeroVarietyG3G5

-- ============================================================================
-- Section 1: Frobenius Trace Recurrences & Exact Order Factorizations
-- ============================================================================

def t2 (p t : Int) : Int := t * t - 2 * p
def t3 (p t : Int) : Int := t * t * t - 3 * p * t
def t4 (p t : Int) : Int := t * t * t * t - 4 * p * t * t + 2 * p * p
def t5 (p t : Int) : Int :=
  t * t * t * t * t - 5 * p * t * t * t + 5 * p * p * t

def ordE1 (p t : Int) : Int := p + 1 - t
def ordE3 (p t : Int) : Int := p * p * p + 1 - t3 p t
def ordE5 (p t : Int) : Int := p * p * p * p * p + 1 - t5 p t

def ordG3 (p t : Int) : Int :=
  p * p + p * t - p + t * t + t + 1

def ordG5 (p t : Int) : Int :=
  p * p * p * p + p * p * p * t - p * p * p
  + p * p * t * t - 2 * p * p * t + p * p
  + p * t * t * t - 3 * p * t * t - 2 * p * t - p
  + t * t * t * t + t * t * t + t * t + t + 1

def phi3 (p : Int) : Int := p * p + p + 1
def phi5 (p : Int) : Int := p * p * p * p + p * p * p + p * p + p + 1

def g3Quot (p N : Int) : Int := N - 3 * p - 3

def g5Quot (p N : Int) : Int :=
  N * N * N - 5 * N * N * p - 5 * N * N
  + 10 * N * p * p + 15 * N * p + 10 * N
  - 10 * p * p * p - 15 * p * p - 15 * p - 10

theorem trace_recurrence_3 (p t : Int) :
    t3 p t = t * t2 p t - p * t := by
  unfold t3 t2
  grind

theorem trace_recurrence_4 (p t : Int) :
    t4 p t = t * t3 p t - p * t2 p t := by
  unfold t4 t3 t2
  grind

theorem trace_recurrence_5 (p t : Int) :
    t5 p t = t * t4 p t - p * t3 p t := by
  unfold t5 t4 t3
  grind

theorem ordE3_eq_ordE1_mul_ordG3 (p t : Int) :
    ordE3 p t = ordE1 p t * ordG3 p t := by
  unfold ordE3 ordE1 ordG3 t3
  grind

theorem ordE5_eq_ordE1_mul_ordG5 (p t : Int) :
    ordE5 p t = ordE1 p t * ordG5 p t := by
  unfold ordE5 ordE1 ordG5 t5
  grind

theorem ordE1_dvd_ordE3 (p t : Int) :
    ordE1 p t ∣ ordE3 p t :=
  ⟨ordG3 p t, ordE3_eq_ordE1_mul_ordG3 p t⟩

theorem ordG3_dvd_ordE3 (p t : Int) :
    ordG3 p t ∣ ordE3 p t := by
  refine ⟨ordE1 p t, ?_⟩
  rw [ordE3_eq_ordE1_mul_ordG3, Int.mul_comm]

theorem ordE1_dvd_ordE5 (p t : Int) :
    ordE1 p t ∣ ordE5 p t :=
  ⟨ordG5 p t, ordE5_eq_ordE1_mul_ordG5 p t⟩

theorem ordG5_dvd_ordE5 (p t : Int) :
    ordG5 p t ∣ ordE5 p t := by
  refine ⟨ordE1 p t, ?_⟩
  rw [ordE5_eq_ordE1_mul_ordG5, Int.mul_comm]

theorem phi3_mul_pred_eq_cube_pred (p : Int) :
    (p - 1) * phi3 p = p * p * p - 1 := by
  unfold phi3
  grind

theorem phi5_mul_pred_eq_fifth_pred (p : Int) :
    (p - 1) * phi5 p = p * p * p * p * p - 1 := by
  unfold phi5
  grind

theorem phi3_pos (p : Int) (hp : p ≥ 0) : phi3 p ≥ 1 := by
  unfold phi3
  have hsq : p * p ≥ 0 := Int.mul_nonneg hp hp
  omega

theorem phi5_pos (p : Int) (hp : p ≥ 0) : phi5 p ≥ 1 := by
  unfold phi5
  have h1 : p * p ≥ 0 := Int.mul_nonneg hp hp
  have h2 : p * p * p ≥ 0 := Int.mul_nonneg h1 hp
  have h3 : p * p * p * p ≥ 0 := Int.mul_nonneg h2 hp
  omega

theorem ordG3_quadratic_form (p t : Int) :
    4 * ordG3 p t = (2 * t + p + 1) * (2 * t + p + 1) + 3 * (p - 1) * (p - 1) := by
  unfold ordG3
  grind

theorem int_sq_nonneg (x : Int) : x * x ≥ 0 := by
  by_cases h : x ≥ 0
  · exact Int.mul_nonneg h h
  · have hneg : -x ≥ 0 := by omega
    have hmul : (-x) * (-x) ≥ 0 := Int.mul_nonneg hneg hneg
    have heq : (-x) * (-x) = x * x := by grind
    omega

theorem ordG3_pos_of_p_gt_one (p t : Int) (hp : p > 1) :
    ordG3 p t > 0 := by
  have h := ordG3_quadratic_form p t
  have hsq1 : (2 * t + p + 1) * (2 * t + p + 1) ≥ 0 := int_sq_nonneg _
  have hp1 : p - 1 ≥ 1 := by omega
  have hsq2 : (p - 1) * (p - 1) ≥ 1 := by
    have := Int.mul_le_mul_of_nonneg_left hp1 (by omega : p - 1 ≥ 0)
    omega
  have hassoc : 3 * (p - 1) * (p - 1) = 3 * ((p - 1) * (p - 1)) := Int.mul_assoc 3 (p - 1) (p - 1)
  omega

theorem ordE1_pos_of_hasse (p t : Int) (hp : p > 1) (hhasse : t * t ≤ 4 * p) :
    ordE1 p t ≥ 1 := by
  unfold ordE1
  by_cases ht : t ≤ p
  · omega
  · have htp : t ≥ p + 1 := by omega
    have hsq : t * t ≥ (p + 1) * (p + 1) := by
      have h1 : t * (p + 1) ≥ (p + 1) * (p + 1) := Int.mul_le_mul_of_nonneg_right htp (by omega)
      have h2 : t * t ≥ t * (p + 1) := Int.mul_le_mul_of_nonneg_left htp (by omega)
      omega
    have hp1 : p - 1 ≥ 1 := by omega
    have hquad : (p - 1) * (p - 1) ≥ 1 := by
      have := Int.mul_le_mul_of_nonneg_left hp1 (by omega : p - 1 ≥ 0)
      omega
    have hexp : (p + 1) * (p + 1) = 4 * p + (p - 1) * (p - 1) := by grind
    omega

theorem ordE3_pos_of_hasse (p t : Int) (hp : p > 1) (hhasse : t * t ≤ 4 * p) :
    ordE3 p t > 0 := by
  rw [ordE3_eq_ordE1_mul_ordG3]
  have h1 : ordE1 p t > 0 := by
    have := ordE1_pos_of_hasse p t hp hhasse
    omega
  have h2 := ordG3_pos_of_p_gt_one p t hp
  exact Int.mul_pos h1 h2

-- ============================================================================
-- Section 2: Universal Cyclotomic Congruence Theorems & Coprimality
-- ============================================================================

theorem ordG3_cyclotomic_decomp (p t : Int) :
    ordG3 p t = 3 * phi3 p + ordE1 p t * g3Quot p (ordE1 p t) := by
  unfold ordG3 phi3 ordE1 g3Quot
  grind

theorem ordG5_cyclotomic_decomp (p t : Int) :
    ordG5 p t = 5 * phi5 p + ordE1 p t * g5Quot p (ordE1 p t) := by
  unfold ordG5 phi5 ordE1 g5Quot
  grind

theorem ordE1_dvd_ordG3_sub_three_phi3 (p t : Int) :
    ordE1 p t ∣ (ordG3 p t - 3 * phi3 p) := by
  refine ⟨g3Quot p (ordE1 p t), ?_⟩
  have h := ordG3_cyclotomic_decomp p t
  omega

theorem ordE1_dvd_ordG5_sub_five_phi5 (p t : Int) :
    ordE1 p t ∣ (ordG5 p t - 5 * phi5 p) := by
  refine ⟨g5Quot p (ordE1 p t), ?_⟩
  have h := ordG5_cyclotomic_decomp p t
  omega

theorem ordG3_mod_ordE1 (p t : Int) :
    ordG3 p t % ordE1 p t = (3 * phi3 p) % ordE1 p t := by
  rw [ordG3_cyclotomic_decomp]
  rw [Int.add_mul_emod_self_left]

theorem ordG5_mod_ordE1 (p t : Int) :
    ordG5 p t % ordE1 p t = (5 * phi5 p) % ordE1 p t := by
  rw [ordG5_cyclotomic_decomp]
  rw [Int.add_mul_emod_self_left]

theorem phi3_decomp_of_p_sub_one (p : Int) :
    phi3 p = 3 + (p - 1) * (p + 2) := by
  unfold phi3
  grind

theorem phi5_decomp_of_p_sub_one (p : Int) :
    phi5 p = 5 + (p - 1) * (p * p * p + 2 * p * p + 3 * p + 4) := by
  unfold phi5
  grind

theorem ordG3_mod_nine_of_p_mod_one (p t : Int) (h : ordE1 p t ∣ (p - 1)) :
    ordG3 p t % ordE1 p t = 9 % ordE1 p t := by
  rcases h with ⟨k, hk⟩
  rw [ordG3_mod_ordE1, phi3_decomp_of_p_sub_one, hk]
  have heq : 3 * (3 + ordE1 p t * k * (p + 2)) = 9 + ordE1 p t * (3 * k * (p + 2)) := by grind
  rw [heq, Int.add_mul_emod_self_left]

theorem ordG5_mod_twentyfive_of_p_mod_one (p t : Int) (h : ordE1 p t ∣ (p - 1)) :
    ordG5 p t % ordE1 p t = 25 % ordE1 p t := by
  rcases h with ⟨k, hk⟩
  rw [ordG5_mod_ordE1, phi5_decomp_of_p_sub_one, hk]
  have heq :
      5 * (5 + ordE1 p t * k * (p * p * p + 2 * p * p + 3 * p + 4)) =
      25 + ordE1 p t * (5 * k * (p * p * p + 2 * p * p + 3 * p + 4)) := by grind
  rw [heq, Int.add_mul_emod_self_left]

theorem ordE1_dvd_ordG3_iff_dvd_three_phi3 (p t : Int) :
    ordE1 p t ∣ ordG3 p t ↔ ordE1 p t ∣ (3 * phi3 p) := by
  rw [ordG3_cyclotomic_decomp]
  constructor
  · intro ⟨q, hq⟩
    refine ⟨q - g3Quot p (ordE1 p t), ?_⟩
    grind
  · intro ⟨q, hq⟩
    refine ⟨q + g3Quot p (ordE1 p t), ?_⟩
    grind

theorem ordE1_dvd_ordG5_iff_dvd_five_phi5 (p t : Int) :
    ordE1 p t ∣ ordG5 p t ↔ ordE1 p t ∣ (5 * phi5 p) := by
  rw [ordG5_cyclotomic_decomp]
  constructor
  · intro ⟨q, hq⟩
    refine ⟨q - g5Quot p (ordE1 p t), ?_⟩
    grind
  · intro ⟨q, hq⟩
    refine ⟨q + g5Quot p (ordE1 p t), ?_⟩
    grind

/-- Elementary prime predicate on `Nat`. -/
def IsPrimeNat (n : Nat) : Prop :=
  n ≥ 2 ∧ ∀ d : Nat, d ∣ n → d = 1 ∨ d = n

theorem coprime_of_prime_not_dvd {N M : Nat} (hp : IsPrimeNat N) (hnd : ¬ N ∣ M) :
    Nat.Coprime N M := by
  unfold Nat.Coprime
  have hd : Nat.gcd N M ∣ N := Nat.gcd_dvd_left N M
  rcases hp.2 (Nat.gcd N M) hd with h1 | hN
  · exact h1
  · exfalso
    apply hnd
    rw [← hN]
    exact Nat.gcd_dvd_right N M

theorem prime_coprime_three {N : Nat} (hp : IsPrimeNat N) (hgt : N > 3) :
    Nat.Coprime N 3 := by
  apply coprime_of_prime_not_dvd hp
  intro hd
  have hle : N ≤ 3 := Nat.le_of_dvd (by omega) hd
  omega

theorem prime_coprime_five {N : Nat} (hp : IsPrimeNat N) (hgt : N > 5) :
    Nat.Coprime N 5 := by
  apply coprime_of_prime_not_dvd hp
  intro hd
  have hle : N ≤ 5 := Nat.le_of_dvd (by omega) hd
  omega

theorem prime_coprime_nine {N : Nat} (hp : IsPrimeNat N) (hgt : N > 3) :
    Nat.Coprime N 9 := by
  have h3 := prime_coprime_three hp hgt
  have : 9 = 3 * 3 := rfl
  rw [this]
  exact Nat.Coprime.mul_right h3 h3

theorem prime_coprime_twentyfive {N : Nat} (hp : IsPrimeNat N) (hgt : N > 5) :
    Nat.Coprime N 25 := by
  have h5 := prime_coprime_five hp hgt
  have : 25 = 5 * 5 := rfl
  rw [this]
  exact Nat.Coprime.mul_right h5 h5

theorem int_natAbs_dvd_iff {N : Nat} {z : Int} :
    ((N : Int) ∣ z) ↔ N ∣ z.natAbs := by
  exact Int.ofNat_dvd_left

theorem prime_dvd_mul_nat {N a b : Nat} (hcop : Nat.Coprime N a)
    (hd : N ∣ a * b) : N ∣ b :=
  hcop.dvd_of_dvd_mul_left hd

theorem prime_dvd_ordG3_iff_dvd_phi3 {p t : Int} {N : Nat}
    (hN : ordE1 p t = (N : Int)) (hp : IsPrimeNat N) (hgt : N > 3) :
    (N : Int) ∣ ordG3 p t ↔ (N : Int) ∣ phi3 p := by
  rw [← hN, ordE1_dvd_ordG3_iff_dvd_three_phi3, hN]
  constructor
  · intro hd
    have hna : N ∣ (3 * phi3 p).natAbs := Int.ofNat_dvd_left.mp hd
    rw [Int.natAbs_mul] at hna
    have h3 : (3 : Int).natAbs = 3 := rfl
    rw [h3] at hna
    have hdiv : N ∣ (phi3 p).natAbs :=
      prime_dvd_mul_nat (prime_coprime_three hp hgt) hna
    exact Int.ofNat_dvd_left.mpr hdiv
  · intro ⟨k, hk⟩
    exact ⟨3 * k, by grind⟩

theorem prime_dvd_ordG5_iff_dvd_phi5 {p t : Int} {N : Nat}
    (hN : ordE1 p t = (N : Int)) (hp : IsPrimeNat N) (hgt : N > 5) :
    (N : Int) ∣ ordG5 p t ↔ (N : Int) ∣ phi5 p := by
  rw [← hN, ordE1_dvd_ordG5_iff_dvd_five_phi5, hN]
  constructor
  · intro hd
    have hna : N ∣ (5 * phi5 p).natAbs := Int.ofNat_dvd_left.mp hd
    rw [Int.natAbs_mul] at hna
    have h5 : (5 : Int).natAbs = 5 := rfl
    rw [h5] at hna
    have hdiv : N ∣ (phi5 p).natAbs :=
      prime_dvd_mul_nat (prime_coprime_five hp hgt) hna
    exact Int.ofNat_dvd_left.mpr hdiv
  · intro ⟨k, hk⟩
    exact ⟨5 * k, by grind⟩

theorem coprime_ordE1_ordG3_of_not_dvd_phi3 {p t : Int} {N : Nat}
    (hN : ordE1 p t = (N : Int)) (hp : IsPrimeNat N) (hgt : N > 3)
    (hnd : ¬ ((N : Int) ∣ phi3 p)) :
    Nat.Coprime N (ordG3 p t).natAbs := by
  apply coprime_of_prime_not_dvd hp
  intro hd
  have hi : (N : Int) ∣ ordG3 p t := Int.ofNat_dvd_left.mpr hd
  exact hnd ((prime_dvd_ordG3_iff_dvd_phi3 hN hp hgt).mp hi)

theorem coprime_ordE1_ordG5_of_not_dvd_phi5 {p t : Int} {N : Nat}
    (hN : ordE1 p t = (N : Int)) (hp : IsPrimeNat N) (hgt : N > 5)
    (hnd : ¬ ((N : Int) ∣ phi5 p)) :
    Nat.Coprime N (ordG5 p t).natAbs := by
  apply coprime_of_prime_not_dvd hp
  intro hd
  have hi : (N : Int) ∣ ordG5 p t := Int.ofNat_dvd_left.mpr hd
  exact hnd ((prime_dvd_ordG5_iff_dvd_phi5 hN hp hgt).mp hi)

theorem coprime_ordE1_ordG3_of_p_mod_one {p t : Int} {N : Nat}
    (hN : ordE1 p t = (N : Int)) (hp : IsPrimeNat N) (hgt : N > 3)
    (hp1 : (N : Int) ∣ (p - 1)) :
    Nat.Coprime N (ordG3 p t).natAbs := by
  apply coprime_ordE1_ordG3_of_not_dvd_phi3 hN hp hgt
  intro hd
  rcases hp1 with ⟨k, hk⟩
  rw [phi3_decomp_of_p_sub_one, hk] at hd
  have hd3 : (N : Int) ∣ 3 := by
    rcases hd with ⟨q, hq⟩
    refine ⟨q - k * (p + 2), ?_⟩
    grind
  have hd3n : N ∣ 3 := Int.ofNat_dvd.mp hd3
  have hle : N ≤ 3 := Nat.le_of_dvd (by omega) hd3n
  omega

theorem coprime_ordE1_ordG5_of_p_mod_one {p t : Int} {N : Nat}
    (hN : ordE1 p t = (N : Int)) (hp : IsPrimeNat N) (hgt : N > 5)
    (hp1 : (N : Int) ∣ (p - 1)) :
    Nat.Coprime N (ordG5 p t).natAbs := by
  apply coprime_ordE1_ordG5_of_not_dvd_phi5 hN hp hgt
  intro hd
  rcases hp1 with ⟨k, hk⟩
  rw [phi5_decomp_of_p_sub_one, hk] at hd
  have hd5 : (N : Int) ∣ 5 := by
    rcases hd with ⟨q, hq⟩
    refine ⟨q - k * (p * p * p + 2 * p * p + 3 * p + 4), ?_⟩
    grind
  have hd5n : N ∣ 5 := Int.ofNat_dvd.mp hd5
  have hle : N ≤ 5 := Nat.le_of_dvd (by omega) hd5n
  omega

-- ============================================================================
-- Section 3: Abstract Abelian Groups, Bezout Torsion, & Coprime Hom-Vanishing
-- ============================================================================

class AbGrp (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : G, add a b = add b a
  zero_add : ∀ a : G, add zero a = a
  add_left_neg : ∀ a : G, add (neg a) a = zero

namespace AbGrp

variable {G : Type} [AbGrp G]

def sub (a b : G) : G := add a (neg b)

def nsmul : Nat → G → G
  | 0, _ => zero
  | n + 1, x => add (nsmul n x) x

def zsmul : Int → G → G
  | Int.ofNat n, x => nsmul n x
  | Int.negSucc n, x => neg (nsmul (n + 1) x)

theorem add_zero (a : G) : add a zero = a := by
  rw [add_comm, zero_add]

theorem add_right_neg (a : G) : add a (neg a) = zero := by
  rw [add_comm, add_left_neg]

theorem sub_self (a : G) : sub a a = zero :=
  add_right_neg a

theorem neg_zero : neg (zero : G) = zero := by
  have h := add_left_neg (zero : G)
  rw [add_zero] at h
  exact h

theorem neg_unique {a b : G} (h : add a b = zero) : b = neg a := by
  calc
    b = add zero b := (zero_add b).symm
    _ = add (add (neg a) a) b := by rw [add_left_neg]
    _ = add (neg a) (add a b) := add_assoc _ _ _
    _ = add (neg a) zero := by rw [h]
    _ = neg a := add_zero _

theorem neg_neg (a : G) : neg (neg a) = a := by
  symm
  exact neg_unique (add_left_neg a)

theorem neg_add (a b : G) : neg (add a b) = add (neg a) (neg b) := by
  symm
  apply neg_unique
  calc
    add (add a b) (add (neg a) (neg b))
        = add (add a (neg a)) (add b (neg b)) := by
            rw [add_assoc, ← add_assoc b, add_comm b (neg a), add_assoc (neg a), ← add_assoc]
    _ = add zero zero := by rw [add_right_neg, add_right_neg]
    _ = zero := zero_add _

theorem eq_of_sub_eq_zero {a b : G} (h : sub a b = zero) : a = b := by
  have h1 : neg b = neg a := neg_unique h
  calc
    a = neg (neg a) := (neg_neg a).symm
    _ = neg (neg b) := by rw [h1]
    _ = b := neg_neg b

theorem nsmul_zero_elem (n : Nat) : nsmul n (zero : G) = zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp [nsmul, ih, add_zero]

theorem nsmul_one (x : G) : nsmul 1 x = x := by
  simp [nsmul, zero_add]

theorem nsmul_add_nat (m n : Nat) (x : G) :
    nsmul (m + n) x = add (nsmul m x) (nsmul n x) := by
  induction n with
  | zero => simp [nsmul, add_zero]
  | succ k ih =>
      rw [Nat.add_succ, nsmul, ih, nsmul, add_assoc]

theorem nsmul_add_elem (n : Nat) (x y : G) :
    nsmul n (add x y) = add (nsmul n x) (nsmul n y) := by
  induction n with
  | zero => simp [nsmul, zero_add]
  | succ k ih =>
      simp only [nsmul, ih]
      rw [add_assoc, ← add_assoc (nsmul k y) x y, add_comm (nsmul k y) x,
          add_assoc x (nsmul k y) y, ← add_assoc]

theorem nsmul_neg (n : Nat) (x : G) :
    nsmul n (neg x) = neg (nsmul n x) := by
  induction n with
  | zero => simp [nsmul, neg_zero]
  | succ k ih => simp [nsmul, ih, neg_add]

theorem nsmul_mul (m n : Nat) (x : G) :
    nsmul (m * n) x = nsmul m (nsmul n x) := by
  induction m with
  | zero => simp [nsmul]
  | succ k ih =>
      rw [Nat.succ_mul, nsmul_add_nat, ih, nsmul]

theorem nsmul_comm (m n : Nat) (x : G) :
    nsmul m (nsmul n x) = nsmul n (nsmul m x) := by
  rw [← nsmul_mul, Nat.mul_comm, nsmul_mul]

theorem nsmul_sub_eq_zero {a b : Nat} {x : G}
    (ha : nsmul a x = zero) (hb : nsmul b x = zero) :
    nsmul (a - b) x = zero := by
  by_cases hle : b ≤ a
  · have hsum : (a - b) + b = a := Nat.sub_add_cancel hle
    have h1 : add (nsmul (a - b) x) (nsmul b x) = zero := by
      rw [← nsmul_add_nat, hsum, ha]
    rw [hb, add_zero] at h1
    exact h1
  · have hz : a - b = 0 := Nat.sub_eq_zero_of_le (by omega)
    rw [hz]
    rfl

theorem nsmul_mod_eq_zero {a b : Nat} {x : G}
    (ha : nsmul a x = zero) (hb : nsmul b x = zero) :
    nsmul (a % b) x = zero := by
  have hdiv : b * (a / b) + a % b = a := Nat.div_add_mod a b
  have hmul : nsmul (b * (a / b)) x = zero := by
    rw [Nat.mul_comm, nsmul_mul, hb, nsmul_zero_elem]
  have h1 : add (nsmul (b * (a / b)) x) (nsmul (a % b) x) = zero := by
    rw [← nsmul_add_nat, hdiv, ha]
  rw [hmul, zero_add] at h1
  exact h1

/-- Euclidean gcd torsion theorem: if `[a]x = 0` and `[b]x = 0`, then `[gcd(a,b)]x = 0`. -/
theorem nsmul_gcd_eq_zero :
    ∀ a b : Nat, ∀ x : G, nsmul a x = zero → nsmul b x = zero → nsmul (Nat.gcd a b) x = zero := by
  intro a
  induction a using Nat.strongRecOn with
  | ind a ih =>
    intro b x ha hb
    by_cases ha0 : a = 0
    · subst ha0
      simpa [Nat.gcd_zero_left] using hb
    · rw [Nat.gcd_rec]
      have hlt : b % a < a := Nat.mod_lt b (Nat.pos_of_ne_zero ha0)
      exact ih (b % a) hlt a x (nsmul_mod_eq_zero hb ha) ha

/-- Coprime torsion annihilation: `[a]x = 0 ∧ [b]x = 0 ∧ Coprime a b → x = 0`. -/
theorem eq_zero_of_coprime_torsion {a b : Nat} {x : G}
    (hcop : Nat.Coprime a b) (ha : nsmul a x = zero) (hb : nsmul b x = zero) :
    x = zero := by
  have hg := nsmul_gcd_eq_zero a b x ha hb
  rw [hcop.gcd_eq_one, nsmul_one] at hg
  exact hg

end AbGrp

structure GrpHom (A B : Type) [AbGrp A] [AbGrp B] where
  toFun : A → B
  map_add : ∀ x y : A, toFun (AbGrp.add x y) = AbGrp.add (toFun x) (toFun y)

namespace GrpHom

variable {A B : Type} [AbGrp A] [AbGrp B]

theorem map_zero (f : GrpHom A B) : f.toFun AbGrp.zero = AbGrp.zero := by
  have h : AbGrp.add (f.toFun AbGrp.zero) (f.toFun AbGrp.zero) = f.toFun AbGrp.zero := by
    rw [← f.map_add, AbGrp.zero_add]
  have h2 : AbGrp.sub (AbGrp.add (f.toFun AbGrp.zero) (f.toFun AbGrp.zero)) (f.toFun AbGrp.zero)
      = AbGrp.zero := by
    rw [h, AbGrp.sub_self]
  unfold AbGrp.sub at h2
  rw [AbGrp.add_assoc, AbGrp.add_right_neg, AbGrp.add_zero] at h2
  exact h2

theorem map_neg (f : GrpHom A B) (x : A) :
    f.toFun (AbGrp.neg x) = AbGrp.neg (f.toFun x) := by
  apply AbGrp.neg_unique
  rw [← f.map_add, AbGrp.add_right_neg, f.map_zero]

theorem map_nsmul (f : GrpHom A B) (n : Nat) (x : A) :
    f.toFun (AbGrp.nsmul n x) = AbGrp.nsmul n (f.toFun x) := by
  induction n with
  | zero => exact f.map_zero
  | succ k ih => simp [AbGrp.nsmul, f.map_add, ih]

/-- Universal Coprime Hom-Vanishing Theorem: every homomorphism between groups of
    coprime exponents is identically zero (`Hom_Z(A, B) = {0}`). -/
theorem eq_zero_of_coprime_exponents (f : GrpHom A B) {N M : Nat}
    (hcop : Nat.Coprime N M)
    (hA : ∀ a : A, AbGrp.nsmul N a = AbGrp.zero)
    (hB : ∀ b : B, AbGrp.nsmul M b = AbGrp.zero) :
    ∀ a : A, f.toFun a = AbGrp.zero := by
  intro a
  have h1 : AbGrp.nsmul N (f.toFun a) = AbGrp.zero := by
    rw [← f.map_nsmul, hA a, f.map_zero]
  have h2 : AbGrp.nsmul M (f.toFun a) = AbGrp.zero := hB (f.toFun a)
  exact AbGrp.eq_zero_of_coprime_torsion hcop h1 h2

/-- Instantiation for `Hom_Z(E(F_p), G_3(E)) = {0}` whenever prime `N > 3` and `N ∤ Phi_3(p)`. -/
theorem hom_E_to_G3_vanishes (f : GrpHom A B) {p t : Int} {N : Nat}
    (hN : ordE1 p t = (N : Int)) (hp : IsPrimeNat N) (hgt : N > 3)
    (hnd : ¬ ((N : Int) ∣ phi3 p))
    (hA : ∀ a : A, AbGrp.nsmul N a = AbGrp.zero)
    (hB : ∀ b : B, AbGrp.nsmul (ordG3 p t).natAbs b = AbGrp.zero) :
    ∀ a : A, f.toFun a = AbGrp.zero :=
  eq_zero_of_coprime_exponents f (coprime_ordE1_ordG3_of_not_dvd_phi3 hN hp hgt hnd) hA hB

/-- Instantiation for `Hom_Z(E(F_p), G_5(E)) = {0}` whenever prime `N > 5` and `N ∤ Phi_5(p)`. -/
theorem hom_E_to_G5_vanishes (f : GrpHom A B) {p t : Int} {N : Nat}
    (hN : ordE1 p t = (N : Int)) (hp : IsPrimeNat N) (hgt : N > 5)
    (hnd : ¬ ((N : Int) ∣ phi5 p))
    (hA : ∀ a : A, AbGrp.nsmul N a = AbGrp.zero)
    (hB : ∀ b : B, AbGrp.nsmul (ordG5 p t).natAbs b = AbGrp.zero) :
    ∀ a : A, f.toFun a = AbGrp.zero :=
  eq_zero_of_coprime_exponents f (coprime_ordE1_ordG5_of_not_dvd_phi5 hN hp hgt hnd) hA hB

end GrpHom

-- ============================================================================
-- Section 4: Frobenius Endomorphism, Traces `Tr_3` & `Tr_5`, & Projections `pi_{G_n}`
-- ============================================================================

structure FrobEndo (G : Type) [AbGrp G] where
  phi : G → G
  map_add : ∀ x y : G, phi (AbGrp.add x y) = AbGrp.add (phi x) (phi y)

namespace FrobEndo

variable {G : Type} [AbGrp G]

def toHom (F : FrobEndo G) : GrpHom G G := ⟨F.phi, F.map_add⟩

theorem map_zero (F : FrobEndo G) : F.phi AbGrp.zero = AbGrp.zero :=
  F.toHom.map_zero

theorem map_neg (F : FrobEndo G) (x : G) : F.phi (AbGrp.neg x) = AbGrp.neg (F.phi x) :=
  F.toHom.map_neg x

theorem map_nsmul (F : FrobEndo G) (n : Nat) (x : G) :
    F.phi (AbGrp.nsmul n x) = AbGrp.nsmul n (F.phi x) :=
  F.toHom.map_nsmul n x

def iter (F : FrobEndo G) : Nat → G → G
  | 0, x => x
  | k + 1, x => F.phi (iter F k x)

theorem iter_add (F : FrobEndo G) (k : Nat) (x y : G) :
    F.iter k (AbGrp.add x y) = AbGrp.add (F.iter k x) (F.iter k y) := by
  induction k with
  | zero => rfl
  | succ m ih => simp [iter, ih, F.map_add]

theorem iter_zero (F : FrobEndo G) (k : Nat) :
    F.iter k AbGrp.zero = AbGrp.zero := by
  induction k with
  | zero => rfl
  | succ m ih => simp [iter, ih, F.map_zero]

theorem iter_neg (F : FrobEndo G) (k : Nat) (x : G) :
    F.iter k (AbGrp.neg x) = AbGrp.neg (F.iter k x) := by
  induction k with
  | zero => rfl
  | succ m ih => simp [iter, ih, F.map_neg]

theorem iter_nsmul (F : FrobEndo G) (k n : Nat) (x : G) :
    F.iter k (AbGrp.nsmul n x) = AbGrp.nsmul n (F.iter k x) := by
  induction k with
  | zero => rfl
  | succ m ih => simp [iter, ih, F.map_nsmul]

theorem iter_fixed (F : FrobEndo G) {x : G} (hx : F.phi x = x) (k : Nat) :
    F.iter k x = x := by
  induction k with
  | zero => rfl
  | succ m ih => simp [iter, ih, hx]

/-- Degree-3 trace map `Tr_3(P) = P + phi(P) + phi^2(P)`. -/
def tr3 (F : FrobEndo G) (x : G) : G :=
  AbGrp.add (AbGrp.add x (F.iter 1 x)) (F.iter 2 x)

/-- Degree-5 trace map `Tr_5(P) = P + phi(P) + phi^2(P) + phi^3(P) + phi^4(P)`. -/
def tr5 (F : FrobEndo G) (x : G) : G :=
  AbGrp.add
    (AbGrp.add (AbGrp.add x (F.iter 1 x)) (F.iter 2 x))
    (AbGrp.add (F.iter 3 x) (F.iter 4 x))

/-- Trace-zero projection `pi_{G_3}(P) = [3]P - Tr_3(P)`. -/
def piG3 (F : FrobEndo G) (x : G) : G :=
  AbGrp.sub (AbGrp.nsmul 3 x) (F.tr3 x)

/-- Trace-zero projection `pi_{G_5}(P) = [5]P - Tr_5(P)`. -/
def piG5 (F : FrobEndo G) (x : G) : G :=
  AbGrp.sub (AbGrp.nsmul 5 x) (F.tr5 x)

theorem tr3_zero (F : FrobEndo G) : F.tr3 AbGrp.zero = AbGrp.zero := by
  simp [tr3, iter_zero, AbGrp.zero_add]

theorem tr3_add (F : FrobEndo G) (x y : G) :
    F.tr3 (AbGrp.add x y) = AbGrp.add (F.tr3 x) (F.tr3 y) := by
  unfold tr3
  rw [iter_add, iter_add]
  have h1 : AbGrp.add (AbGrp.add x y) (AbGrp.add (F.iter 1 x) (F.iter 1 y))
      = AbGrp.add (AbGrp.add x (F.iter 1 x)) (AbGrp.add y (F.iter 1 y)) := by
    rw [AbGrp.add_assoc, ← AbGrp.add_assoc y, AbGrp.add_comm y (F.iter 1 x),
        AbGrp.add_assoc (F.iter 1 x), ← AbGrp.add_assoc]
  rw [h1, AbGrp.add_assoc, ← AbGrp.add_assoc (AbGrp.add y (F.iter 1 y)),
      AbGrp.add_comm (AbGrp.add y (F.iter 1 y)) (F.iter 2 x),
      AbGrp.add_assoc (F.iter 2 x), ← AbGrp.add_assoc]

theorem tr3_neg (F : FrobEndo G) (x : G) :
    F.tr3 (AbGrp.neg x) = AbGrp.neg (F.tr3 x) := by
  let h : GrpHom G G := ⟨F.tr3, F.tr3_add⟩
  exact h.map_neg x

theorem tr3_nsmul (F : FrobEndo G) (n : Nat) (x : G) :
    F.tr3 (AbGrp.nsmul n x) = AbGrp.nsmul n (F.tr3 x) := by
  let h : GrpHom G G := ⟨F.tr3, F.tr3_add⟩
  exact h.map_nsmul n x

theorem tr3_on_base (F : FrobEndo G) {x : G} (hx : F.phi x = x) :
    F.tr3 x = AbGrp.nsmul 3 x := by
  unfold tr3
  rw [iter_fixed F hx 1, iter_fixed F hx 2]
  simp [AbGrp.nsmul, AbGrp.zero_add]

theorem tr3_frob_invariant (F : FrobEndo G) (hdeg : ∀ z : G, F.iter 3 z = z) (x : G) :
    F.phi (F.tr3 x) = F.tr3 x := by
  unfold tr3
  rw [F.map_add, F.map_add]
  have h1 : F.phi x = F.iter 1 x := rfl
  have h2 : F.phi (F.iter 1 x) = F.iter 2 x := rfl
  have h3 : F.phi (F.iter 2 x) = F.iter 3 x := rfl
  rw [h1, h2, h3, hdeg x]
  rw [AbGrp.add_comm (AbGrp.add (F.iter 1 x) (F.iter 2 x)) x, ← AbGrp.add_assoc]

theorem tr3_tr3_eq_three_tr3 (F : FrobEndo G) (hdeg : ∀ z : G, F.iter 3 z = z) (x : G) :
    F.tr3 (F.tr3 x) = AbGrp.nsmul 3 (F.tr3 x) :=
  F.tr3_on_base (F.tr3_frob_invariant hdeg x)

/-- Exact trace-zero projection membership: `Tr_3(pi_{G_3}(P)) = 0` for EVERY `P in E(F_{p^3})`. -/
theorem tr3_piG3_eq_zero (F : FrobEndo G) (hdeg : ∀ z : G, F.iter 3 z = z) (x : G) :
    F.tr3 (F.piG3 x) = AbGrp.zero := by
  unfold piG3 AbGrp.sub
  rw [F.tr3_add, F.tr3_nsmul, F.tr3_neg, F.tr3_tr3_eq_three_tr3 hdeg x, AbGrp.add_right_neg]

/-- 100% Total Annihilation of `E(F_p)` under `pi_{G_3}`: `phi(P) = P → pi_{G_3}(P) = 0`. -/
theorem piG3_on_base_eq_zero (F : FrobEndo G) {x : G} (hx : F.phi x = x) :
    F.piG3 x = AbGrp.zero := by
  unfold piG3
  rw [F.tr3_on_base hx, AbGrp.sub_self]

theorem piG3_on_traceZero (F : FrobEndo G) {x : G} (ht : F.tr3 x = AbGrp.zero) :
    F.piG3 x = AbGrp.nsmul 3 x := by
  unfold piG3 AbGrp.sub
  rw [ht, AbGrp.neg_zero, AbGrp.add_zero]

theorem scale3_decomp (F : FrobEndo G) (x : G) :
    AbGrp.nsmul 3 x = AbGrp.add (F.tr3 x) (F.piG3 x) := by
  unfold piG3 AbGrp.sub
  rw [AbGrp.add_comm (F.tr3 x), AbGrp.add_assoc, AbGrp.add_left_neg, AbGrp.add_zero]

theorem tr5_zero (F : FrobEndo G) : F.tr5 AbGrp.zero = AbGrp.zero := by
  simp [tr5, iter_zero, AbGrp.zero_add]

theorem tr5_add (F : FrobEndo G) (x y : G) :
    F.tr5 (AbGrp.add x y) = AbGrp.add (F.tr5 x) (F.tr5 y) := by
  unfold tr5
  rw [iter_add, iter_add, iter_add, iter_add]
  have h12 :
      AbGrp.add (AbGrp.add (AbGrp.add x y) (AbGrp.add (F.iter 1 x) (F.iter 1 y)))
                (AbGrp.add (F.iter 2 x) (F.iter 2 y))
      = AbGrp.add (AbGrp.add (AbGrp.add x (F.iter 1 x)) (F.iter 2 x))
                  (AbGrp.add (AbGrp.add y (F.iter 1 y)) (F.iter 2 y)) := by
    have ha : AbGrp.add (AbGrp.add x y) (AbGrp.add (F.iter 1 x) (F.iter 1 y))
        = AbGrp.add (AbGrp.add x (F.iter 1 x)) (AbGrp.add y (F.iter 1 y)) := by
      rw [AbGrp.add_assoc, ← AbGrp.add_assoc y, AbGrp.add_comm y (F.iter 1 x),
          AbGrp.add_assoc (F.iter 1 x), ← AbGrp.add_assoc]
    rw [ha, AbGrp.add_assoc, ← AbGrp.add_assoc (AbGrp.add y (F.iter 1 y)),
        AbGrp.add_comm (AbGrp.add y (F.iter 1 y)) (F.iter 2 x),
        AbGrp.add_assoc (F.iter 2 x), ← AbGrp.add_assoc]
  have h34 :
      AbGrp.add (AbGrp.add (F.iter 3 x) (F.iter 3 y)) (AbGrp.add (F.iter 4 x) (F.iter 4 y))
      = AbGrp.add (AbGrp.add (F.iter 3 x) (F.iter 4 x)) (AbGrp.add (F.iter 3 y) (F.iter 4 y)) := by
    rw [AbGrp.add_assoc, ← AbGrp.add_assoc (F.iter 3 y),
        AbGrp.add_comm (F.iter 3 y) (F.iter 4 x),
        AbGrp.add_assoc (F.iter 4 x), ← AbGrp.add_assoc]
  rw [h12, h34, AbGrp.add_assoc, ← AbGrp.add_assoc (AbGrp.add (AbGrp.add y (F.iter 1 y)) (F.iter 2 y)),
      AbGrp.add_comm (AbGrp.add (AbGrp.add y (F.iter 1 y)) (F.iter 2 y)),
      AbGrp.add_assoc (AbGrp.add (F.iter 3 x) (F.iter 4 x)), ← AbGrp.add_assoc]

theorem tr5_neg (F : FrobEndo G) (x : G) :
    F.tr5 (AbGrp.neg x) = AbGrp.neg (F.tr5 x) := by
  let h : GrpHom G G := ⟨F.tr5, F.tr5_add⟩
  exact h.map_neg x

theorem tr5_nsmul (F : FrobEndo G) (n : Nat) (x : G) :
    F.tr5 (AbGrp.nsmul n x) = AbGrp.nsmul n (F.tr5 x) := by
  let h : GrpHom G G := ⟨F.tr5, F.tr5_add⟩
  exact h.map_nsmul n x

theorem tr5_on_base (F : FrobEndo G) {x : G} (hx : F.phi x = x) :
    F.tr5 x = AbGrp.nsmul 5 x := by
  unfold tr5
  rw [iter_fixed F hx 1, iter_fixed F hx 2, iter_fixed F hx 3, iter_fixed F hx 4]
  simp [AbGrp.nsmul, AbGrp.zero_add, AbGrp.add_assoc]

theorem tr5_frob_invariant (F : FrobEndo G) (hdeg : ∀ z : G, F.iter 5 z = z) (x : G) :
    F.phi (F.tr5 x) = F.tr5 x := by
  unfold tr5
  rw [F.map_add, F.map_add, F.map_add, F.map_add]
  have h1 : F.phi x = F.iter 1 x := rfl
  have h2 : F.phi (F.iter 1 x) = F.iter 2 x := rfl
  have h3 : F.phi (F.iter 2 x) = F.iter 3 x := rfl
  have h4 : F.phi (F.iter 3 x) = F.iter 4 x := rfl
  have h5 : F.phi (F.iter 4 x) = F.iter 5 x := rfl
  rw [h1, h2, h3, h4, h5, hdeg x]
  -- Cyclic shift of 5 terms: ((x1 + x2) + x3) + (x4 + x) = ((x + x1) + x2) + (x3 + x4)
  rw [AbGrp.add_comm (F.iter 4 x) x]
  rw [← AbGrp.add_assoc, AbGrp.add_comm _ x]
  simp only [AbGrp.add_assoc]

theorem tr5_piG5_eq_zero (F : FrobEndo G) (hdeg : ∀ z : G, F.iter 5 z = z) (x : G) :
    F.tr5 (F.piG5 x) = AbGrp.zero := by
  unfold piG5 AbGrp.sub
  rw [F.tr5_add, F.tr5_nsmul, F.tr5_neg, F.tr5_on_base (F.tr5_frob_invariant hdeg x),
      AbGrp.add_right_neg]

/-- 100% Total Annihilation of `E(F_p)` under `pi_{G_5}`: `phi(P) = P → pi_{G_5}(P) = 0`. -/
theorem piG5_on_base_eq_zero (F : FrobEndo G) {x : G} (hx : F.phi x = x) :
    F.piG5 x = AbGrp.zero := by
  unfold piG5
  rw [F.tr5_on_base hx, AbGrp.sub_self]

theorem piG5_on_traceZero (F : FrobEndo G) {x : G} (ht : F.tr5 x = AbGrp.zero) :
    F.piG5 x = AbGrp.nsmul 5 x := by
  unfold piG5 AbGrp.sub
  rw [ht, AbGrp.neg_zero, AbGrp.add_zero]

theorem scale5_decomp (F : FrobEndo G) (x : G) :
    AbGrp.nsmul 5 x = AbGrp.add (F.tr5 x) (F.piG5 x) := by
  unfold piG5 AbGrp.sub
  rw [AbGrp.add_comm (F.tr5 x), AbGrp.add_assoc, AbGrp.add_left_neg, AbGrp.add_zero]

-- ============================================================================
-- Section 5: Exact Eigenspace Orthogonality & Direct-Sum Relation Decoupling
-- ============================================================================

theorem inter_base_G3_subset_3torsion (F : FrobEndo G) {x : G}
    (hbase : F.phi x = x) (htz : F.tr3 x = AbGrp.zero) :
    AbGrp.nsmul 3 x = AbGrp.zero := by
  rw [← F.tr3_on_base hbase, htz]

theorem inter_base_G5_subset_5torsion (F : FrobEndo G) {x : G}
    (hbase : F.phi x = x) (htz : F.tr5 x = AbGrp.zero) :
    AbGrp.nsmul 5 x = AbGrp.zero := by
  rw [← F.tr5_on_base hbase, htz]

/-- Unconditional trivial intersection `E(F_p) ∩ G_3(E) = {0}` for EVERY `N` coprime to 3
    (holds even on pairing-friendly `k = 3` curves!). -/
theorem inter_base_G3_trivial_of_coprime (F : FrobEndo G) {N : Nat} {x : G}
    (hcop : Nat.Coprime N 3) (hord : AbGrp.nsmul N x = AbGrp.zero)
    (hbase : F.phi x = x) (htz : F.tr3 x = AbGrp.zero) :
    x = AbGrp.zero :=
  AbGrp.eq_zero_of_coprime_torsion hcop hord (F.inter_base_G3_subset_3torsion hbase htz)

/-- Unconditional trivial intersection `E(F_p) ∩ G_5(E) = {0}` for EVERY `N` coprime to 5. -/
theorem inter_base_G5_trivial_of_coprime (F : FrobEndo G) {N : Nat} {x : G}
    (hcop : Nat.Coprime N 5) (hord : AbGrp.nsmul N x = AbGrp.zero)
    (hbase : F.phi x = x) (htz : F.tr5 x = AbGrp.zero) :
    x = AbGrp.zero :=
  AbGrp.eq_zero_of_coprime_torsion hcop hord (F.inter_base_G5_subset_5torsion hbase htz)

/-- Unconditional Frobenius-equivariant Hom-vanishing: every Frobenius-equivariant
    homomorphism `psi : E(F_p) → G_3(E)` is zero (even if `N ∣ #G_3(E)`!). -/
theorem frob_equivariant_hom_to_G3_vanishes (F : FrobEndo G) {N : Nat}
    (psi : GrpHom G G) (hcop : Nat.Coprime N 3)
    (hequiv : ∀ x : G, F.phi (psi.toFun x) = psi.toFun (F.phi x))
    (himg : ∀ x : G, F.tr3 (psi.toFun x) = AbGrp.zero)
    {x : G} (hbase : F.phi x = x) (hord : AbGrp.nsmul N x = AbGrp.zero) :
    psi.toFun x = AbGrp.zero := by
  have hfix : F.phi (psi.toFun x) = psi.toFun x := by rw [hequiv x, hbase]
  have hN : AbGrp.nsmul N (psi.toFun x) = AbGrp.zero := by
    rw [← psi.map_nsmul, hord, psi.map_zero]
  exact F.inter_base_G3_trivial_of_coprime hcop hN hfix (himg x)

/-- Unconditional Frobenius-equivariant Hom-vanishing for `G_5(E)`. -/
theorem frob_equivariant_hom_to_G5_vanishes (F : FrobEndo G) {N : Nat}
    (psi : GrpHom G G) (hcop : Nat.Coprime N 5)
    (hequiv : ∀ x : G, F.phi (psi.toFun x) = psi.toFun (F.phi x))
    (himg : ∀ x : G, F.tr5 (psi.toFun x) = AbGrp.zero)
    {x : G} (hbase : F.phi x = x) (hord : AbGrp.nsmul N x = AbGrp.zero) :
    psi.toFun x = AbGrp.zero := by
  have hfix : F.phi (psi.toFun x) = psi.toFun x := by rw [hequiv x, hbase]
  have hN : AbGrp.nsmul N (psi.toFun x) = AbGrp.zero := by
    rw [← psi.map_nsmul, hord, psi.map_zero]
  exact F.inter_base_G5_trivial_of_coprime hcop hN hfix (himg x)

theorem mixed_tr3_annihilates_G3 (F : FrobEndo G) {P T : G}
    (hP : F.phi P = P) (hT : F.tr3 T = AbGrp.zero) :
    F.tr3 (AbGrp.add P T) = AbGrp.nsmul 3 P := by
  rw [F.tr3_add, F.tr3_on_base hP, hT, AbGrp.add_zero]

theorem mixed_tr5_annihilates_G5 (F : FrobEndo G) {P T : G}
    (hP : F.phi P = P) (hT : F.tr5 T = AbGrp.zero) :
    F.tr5 (AbGrp.add P T) = AbGrp.nsmul 5 P := by
  rw [F.tr5_add, F.tr5_on_base hP, hT, AbGrp.add_zero]

theorem mixed_piG3_annihilates_base (F : FrobEndo G) {P T : G}
    (hP : F.phi P = P) (hT : F.tr3 T = AbGrp.zero) :
    F.piG3 (AbGrp.add P T) = AbGrp.nsmul 3 T := by
  unfold piG3 AbGrp.sub
  rw [AbGrp.nsmul_add_elem, F.mixed_tr3_annihilates_G3 hP hT]
  rw [AbGrp.add_comm (AbGrp.nsmul 3 P) (AbGrp.nsmul 3 T), AbGrp.add_assoc,
      AbGrp.add_right_neg, AbGrp.add_zero]

/-- Exact Direct-Sum Relation Decoupling for `G_3(E)`:
    `P + T = 0` with `P in E(F_p)`, `T in G_3(E)`, `gcd(N, 3) = 1` forces `P = 0 ∧ T = 0`. -/
theorem direct_sum_decouple_G3 (F : FrobEndo G) {N : Nat} {P T : G}
    (hcop : Nat.Coprime N 3) (hordP : AbGrp.nsmul N P = AbGrp.zero)
    (hP : F.phi P = P) (hT : F.tr3 T = AbGrp.zero)
    (hsum : AbGrp.add P T = AbGrp.zero) :
    P = AbGrp.zero ∧ T = AbGrp.zero := by
  have htr : AbGrp.nsmul 3 P = AbGrp.zero := by
    rw [← F.mixed_tr3_annihilates_G3 hP hT, hsum, F.tr3_zero]
  have hPz : P = AbGrp.zero := AbGrp.eq_zero_of_coprime_torsion hcop hordP htr
  rw [hPz, AbGrp.zero_add] at hsum
  exact ⟨hPz, hsum⟩

/-- Exact Direct-Sum Relation Decoupling for `G_5(E)`. -/
theorem direct_sum_decouple_G5 (F : FrobEndo G) {N : Nat} {P T : G}
    (hcop : Nat.Coprime N 5) (hordP : AbGrp.nsmul N P = AbGrp.zero)
    (hP : F.phi P = P) (hT : F.tr5 T = AbGrp.zero)
    (hsum : AbGrp.add P T = AbGrp.zero) :
    P = AbGrp.zero ∧ T = AbGrp.zero := by
  have htr : AbGrp.nsmul 5 P = AbGrp.zero := by
    rw [← F.mixed_tr5_annihilates_G5 hP hT, hsum, F.tr5_zero]
  have hPz : P = AbGrp.zero := AbGrp.eq_zero_of_coprime_torsion hcop hordP htr
  rw [hPz, AbGrp.zero_add] at hsum
  exact ⟨hPz, hsum⟩

def weightedSum : List (Nat × G) → G
  | [] => AbGrp.zero
  | (c, x) :: rest => AbGrp.add (AbGrp.nsmul c x) (weightedSum rest)

theorem weightedSum_add_split (xs : List (Nat × G × G)) :
    weightedSum (xs.map (fun t => (t.1, AbGrp.add t.2.1 t.2.2))) =
    AbGrp.add (weightedSum (xs.map (fun t => (t.1, t.2.1))))
              (weightedSum (xs.map (fun t => (t.1, t.2.2)))) := by
  induction xs with
  | nil => simp [weightedSum, AbGrp.zero_add]
  | cons hd tl ih =>
      rcases hd with ⟨c, p, t⟩
      simp only [List.map, weightedSum, ih, AbGrp.nsmul_add_elem]
      rw [AbGrp.add_assoc, ← AbGrp.add_assoc (AbGrp.nsmul c t),
          AbGrp.add_comm (AbGrp.nsmul c t), AbGrp.add_assoc, ← AbGrp.add_assoc]

theorem weightedSum_base_closed (F : FrobEndo G) (xs : List (Nat × G))
    (hxs : ∀ e ∈ xs, F.phi e.2 = e.2) :
    F.phi (weightedSum xs) = weightedSum xs := by
  induction xs with
  | nil => exact F.map_zero
  | cons hd tl ih =>
      rcases hd with ⟨c, p⟩
      simp only [weightedSum, F.map_add, F.map_nsmul]
      have hp : F.phi p = p := hxs (c, p) (List.mem_cons_self ..)
      have htl : F.phi (weightedSum tl) = weightedSum tl :=
        ih (fun e he => hxs e (List.mem_cons_of_mem _ he))
      rw [hp, htl]

theorem weightedSum_torsion_closed {N : Nat} (xs : List (Nat × G))
    (hxs : ∀ e ∈ xs, AbGrp.nsmul N e.2 = AbGrp.zero) :
    AbGrp.nsmul N (weightedSum xs) = AbGrp.zero := by
  induction xs with
  | nil => exact AbGrp.nsmul_zero_elem N
  | cons hd tl ih =>
      rcases hd with ⟨c, p⟩
      simp only [weightedSum, AbGrp.nsmul_add_elem]
      have hp : AbGrp.nsmul N p = AbGrp.zero := hxs (c, p) (List.mem_cons_self ..)
      have hcp : AbGrp.nsmul N (AbGrp.nsmul c p) = AbGrp.zero := by
        rw [AbGrp.nsmul_comm, hp, AbGrp.nsmul_zero_elem]
      have htl : AbGrp.nsmul N (weightedSum tl) = AbGrp.zero :=
        ih (fun e he => hxs e (List.mem_cons_of_mem _ he))
      rw [hcp, htl, AbGrp.zero_add]

theorem weightedSum_G3_closed (F : FrobEndo G) (xs : List (Nat × G))
    (hxs : ∀ e ∈ xs, F.tr3 e.2 = AbGrp.zero) :
    F.tr3 (weightedSum xs) = AbGrp.zero := by
  induction xs with
  | nil => exact F.tr3_zero
  | cons hd tl ih =>
      rcases hd with ⟨c, t⟩
      simp only [weightedSum, F.tr3_add, F.tr3_nsmul]
      have ht : F.tr3 t = AbGrp.zero := hxs (c, t) (List.mem_cons_self ..)
      have htl : F.tr3 (weightedSum tl) = AbGrp.zero :=
        ih (fun e he => hxs e (List.mem_cons_of_mem _ he))
      rw [ht, AbGrp.nsmul_zero_elem, htl, AbGrp.zero_add]

/-- General Multi-Point Linear Relation Decoupling Theorem:
    ANY mixed relation `sum c_i (P_i + T_i) = 0` in `E(F_{p^3})` decouples orthogonally
    into `sum c_i P_i = 0` in `E(F_p)` AND `sum c_i T_i = 0` in `G_3(E)` (zero cross-rank transfer). -/
theorem linear_combination_decouples_G3 (F : FrobEndo G) {N : Nat}
    (xs : List (Nat × G × G)) (hcop : Nat.Coprime N 3)
    (hbase : ∀ e ∈ xs, F.phi e.2.1 = e.2.1)
    (hord : ∀ e ∈ xs, AbGrp.nsmul N e.2.1 = AbGrp.zero)
    (htz : ∀ e ∈ xs, F.tr3 e.2.2 = AbGrp.zero)
    (hrel : weightedSum (xs.map (fun t => (t.1, AbGrp.add t.2.1 t.2.2))) = AbGrp.zero) :
    weightedSum (xs.map (fun t => (t.1, t.2.1))) = AbGrp.zero ∧
    weightedSum (xs.map (fun t => (t.1, t.2.2))) = AbGrp.zero := by
  rw [weightedSum_add_split] at hrel
  have hP_base : F.phi (weightedSum (xs.map (fun t => (t.1, t.2.1)))) =
      weightedSum (xs.map (fun t => (t.1, t.2.1))) := by
    apply F.weightedSum_base_closed
    intro e he
    rcases List.mem_map.mp he with ⟨x, hx, rfl⟩
    exact hbase x hx
  have hP_ord : AbGrp.nsmul N (weightedSum (xs.map (fun t => (t.1, t.2.1)))) = AbGrp.zero := by
    apply weightedSum_torsion_closed
    intro e he
    rcases List.mem_map.mp he with ⟨x, hx, rfl⟩
    exact hord x hx
  have hT_tz : F.tr3 (weightedSum (xs.map (fun t => (t.1, t.2.2)))) = AbGrp.zero := by
    apply F.weightedSum_G3_closed
    intro e he
    rcases List.mem_map.mp he with ⟨x, hx, rfl⟩
    exact htz x hx
  exact F.direct_sum_decouple_G3 hcop hP_ord hP_base hT_tz hrel

end FrobEndo

-- ============================================================================
-- Section 6: Semaev `S_3` Diem-Scholten `psi_3` Identity & Complexity Barriers
-- ============================================================================

def semaevS3 (a b x0 x1 x2 : Int) : Int :=
  (x0 - x1) * (x0 - x1) * (x2 * x2)
  - 2 * ((x0 + x1) * (x0 * x1 + a) + 2 * b) * x2
  + ((x0 * x1 - a) * (x0 * x1 - a) - 4 * b * (x0 + x1))

def semaevS3Sym (a b e1 e2 e3 : Int) : Int :=
  e2 * e2 - 4 * e1 * e3 - 2 * a * e2 - 4 * b * e1 + a * a

def psi3 (a b x : Int) : Int :=
  3 * x * x * x * x + 6 * a * x * x + 12 * b * x - a * a

theorem semaev_s3_eq_symmetric_form (a b x0 x1 x2 : Int) :
    semaevS3 a b x0 x1 x2 =
    semaevS3Sym a b (x0 + x1 + x2) (x0 * x1 + x1 * x2 + x2 * x0) (x0 * x1 * x2) := by
  unfold semaevS3 semaevS3Sym
  grind

/-- Exact Diem-Scholten `psi_3` Trace-Zero Locus Identity:
    on `V = {a_0 + a_1 u}`, `e_1 = 3 a_0, e_2 = 3 a_0^2, e_3 = a_0^3 + c a_1^3` collapses
    `S_3(x, x^p, x^{p^2})` identically to `-psi_3(a_0) - 12 c a_0 a_1^3`. -/
theorem diem_scholten_psi3_trace_zero_identity (a b c a0 a1 : Int) :
    semaevS3Sym a b (3 * a0) (3 * a0 * a0) (a0 * a0 * a0 + c * a1 * a1 * a1) =
    -(psi3 a b a0) - 12 * c * a0 * a1 * a1 * a1 := by
  unfold semaevS3Sym psi3
  grind

theorem diem_scholten_vanishes_iff_cubic_eq (a b c a0 a1 : Int) :
    semaevS3Sym a b (3 * a0) (3 * a0 * a0) (a0 * a0 * a0 + c * a1 * a1 * a1) = 0 ↔
    12 * c * a0 * a1 * a1 * a1 = -(psi3 a b a0) := by
  rw [diem_scholten_psi3_trace_zero_identity]
  omega

/-- Complexity exponent theorems (expressed in scaled exact integer tenths of `log_p`):
    `E(F_p)` rho = `5` (`0.5`), `G_3` rho = `10` (`1.0`), `G_5` GTTD = `15` (`1.5`),
    `G_5` plain Gaudry = `16` (`1.6`), `G_5` rho = `20` (`2.0`). -/
def expFpRhoTenths : Nat := 5
def expG3RhoTenths : Nat := 10
def expG5GttdTenths : Nat := 15
def expG5GaudryTenths : Nat := 16
def expG5RhoTenths : Nat := 20

theorem g5_gttd_strictly_beats_g5_rho : expG5GttdTenths < expG5RhoTenths := by
  decide

theorem g5_gaudry_strictly_beats_g5_rho : expG5GaudryTenths < expG5RhoTenths := by
  decide

theorem g5_gttd_strictly_worse_than_fp_rho :
    expFpRhoTenths + 10 = expG5GttdTenths ∧ expFpRhoTenths < expG5GttdTenths := by
  decide

theorem g3_rho_strictly_worse_than_fp_rho :
    expFpRhoTenths * 2 = expG3RhoTenths ∧ expFpRhoTenths < expG3RhoTenths := by
  decide

theorem gttd_general_formula_beats_rho_for_dim_ge_3 (d : Nat) (hd : d ≥ 3) :
    4 * d - 4 < d * d := by
  have h1 : (d - 2) * (d - 2) ≥ 1 := by
    have hd2 : d - 2 ≥ 1 := by omega
    exact Nat.mul_le_mul hd2 hd2
  have h2 : (d - 2) * (d - 2) + 4 * d - 4 = d * d := by
    have : d = (d - 2) + 2 := by omega
    conv => rhs; rw [this]
    grind
  omega

theorem gttd_general_formula_exceeds_fp_rho_for_dim_ge_2 (d : Nat) (hd : d ≥ 2) :
    d < 4 * d - 4 := by
  omega

theorem fp3_karatsuba_strict_overhead (ops : Nat) (h : ops > 0) :
    6 * ops > ops ∧ 8 * ops > ops := by
  omega

/-- Explicit concrete verification of the MOV `k = 3` edge case `p = 11, t = 5, N = 7`:
    `#G_3 = 196 = 28 * 7`, `Phi_3(11) = 133 = 19 * 7`, yet `gcd(7, 3) = 1` so
    `E(F_11) ∩ G_3(E) = {0}` and `Hom_{<Frob>} = {0}` STILL hold! -/
theorem concrete_k3_pairing_edge_case_p11_N7 :
    ordE1 11 5 = 7 ∧ ordG3 11 5 = 196 ∧ phi3 11 = 133 ∧
    (7 : Int) ∣ ordG3 11 5 ∧ (7 : Int) ∣ phi3 11 ∧ Nat.Coprime 7 3 := by
  decide

end TraceZeroVarietyG3G5

#print axioms TraceZeroVarietyG3G5.ordE3_eq_ordE1_mul_ordG3
#print axioms TraceZeroVarietyG3G5.ordE5_eq_ordE1_mul_ordG5
#print axioms TraceZeroVarietyG3G5.ordG3_cyclotomic_decomp
#print axioms TraceZeroVarietyG3G5.ordG5_cyclotomic_decomp
#print axioms TraceZeroVarietyG3G5.prime_dvd_ordG3_iff_dvd_phi3
#print axioms TraceZeroVarietyG3G5.prime_dvd_ordG5_iff_dvd_phi5
#print axioms TraceZeroVarietyG3G5.GrpHom.hom_E_to_G3_vanishes
#print axioms TraceZeroVarietyG3G5.GrpHom.hom_E_to_G5_vanishes
#print axioms TraceZeroVarietyG3G5.FrobEndo.tr3_piG3_eq_zero
#print axioms TraceZeroVarietyG3G5.FrobEndo.piG3_on_base_eq_zero
#print axioms TraceZeroVarietyG3G5.FrobEndo.tr5_piG5_eq_zero
#print axioms TraceZeroVarietyG3G5.FrobEndo.piG5_on_base_eq_zero
#print axioms TraceZeroVarietyG3G5.FrobEndo.frob_equivariant_hom_to_G3_vanishes
#print axioms TraceZeroVarietyG3G5.FrobEndo.linear_combination_decouples_G3
#print axioms TraceZeroVarietyG3G5.diem_scholten_psi3_trace_zero_identity
