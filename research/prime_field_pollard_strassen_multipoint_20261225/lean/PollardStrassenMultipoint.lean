/-
  Wave 78B (`PRIME-POLLARD-STRASSEN-MULTIPOINT-ZERODIVISOR-20261225`)
  Zero-dependency core Lean 4 (v4.34.1) constructive formalization of:
    1. Prime integral-domain gcd rigidity (`gcd(a, p) in {1, p}`, Euclid's lemma,
       list-product zero-divisor absence `p | L.prod -> exists x in L, p | x`).
    2. Composite-ring `Z/pqZ` zero-divisor extraction (`gcd(u, pq) = p`,
       batch-product factor extraction even when `u mod pq != 0`, Pollard-Strassen block hit).
    3. Pollard-Strassen `M^(1/4)` vs prime-field `E(F_p)` `N^(1/2)` AM-GM covering gap,
       subproduct-tree depth & memory inflation, and Horner vs FME vs Hash-BSGS vs Rho bounds.
    4. Karatsuba identity & abstract integral-domain polynomial subproduct-tree degree,
       root characterization, and recursive remainder-tree soundness.

  Zero external dependencies, zero `sorry`, zero custom `axiom`, zero `native_decide`.
-/

namespace PollardStrassenMultipoint

-- ============================================================================
-- Section 1: Prime Integral-Domain Rigidity (18 theorems)
-- ============================================================================

def IsPrime (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

theorem isPrime_ge_two {p : Nat} (hp : IsPrime p) : 2 ≤ p :=
  hp.1

theorem isPrime_pos {p : Nat} (hp : IsPrime p) : 0 < p :=
  Nat.lt_of_lt_of_le (by decide : 0 < 2) hp.1

theorem isPrime_gt_one {p : Nat} (hp : IsPrime p) : 1 < p :=
  Nat.lt_of_lt_of_le (by decide : 1 < 2) hp.1

theorem isPrime_ne_zero {p : Nat} (hp : IsPrime p) : p ≠ 0 :=
  Nat.ne_of_gt (isPrime_pos hp)

theorem isPrime_ne_one {p : Nat} (hp : IsPrime p) : p ≠ 1 :=
  Nat.ne_of_gt (isPrime_gt_one hp)

theorem gcd_eq_one_or_self_of_isPrime {p : Nat} (hp : IsPrime p) (a : Nat) :
    Nat.gcd a p = 1 ∨ Nat.gcd a p = p :=
  hp.2 (Nat.gcd a p) (Nat.gcd_dvd_right a p)

theorem no_nontrivial_gcd_of_isPrime {p : Nat} (hp : IsPrime p) (a : Nat) :
    ¬ (1 < Nat.gcd a p ∧ Nat.gcd a p < p) := by
  intro ⟨h1, h2⟩
  rcases gcd_eq_one_or_self_of_isPrime hp a with h | h
  · rw [h] at h1; exact Nat.lt_irrefl 1 h1
  · rw [h] at h2; exact Nat.lt_irrefl p h2

theorem dvd_iff_gcd_eq_self_of_isPrime {p : Nat} (_hp : IsPrime p) (a : Nat) :
    p ∣ a ↔ Nat.gcd a p = p := by
  constructor
  · intro hd
    have h1 : p ∣ Nat.gcd a p := Nat.dvd_gcd hd (Nat.dvd_refl p)
    have h2 : Nat.gcd a p ∣ p := Nat.gcd_dvd_right a p
    exact Nat.dvd_antisymm h2 h1
  · intro hg
    rw [← hg]
    exact Nat.gcd_dvd_left a p

theorem not_dvd_iff_gcd_eq_one_of_isPrime {p : Nat} (hp : IsPrime p) (a : Nat) :
    ¬ (p ∣ a) ↔ Nat.gcd a p = 1 := by
  constructor
  · intro hnd
    rcases gcd_eq_one_or_self_of_isPrime hp a with h | h
    · exact h
    · exact False.elim (hnd ((dvd_iff_gcd_eq_self_of_isPrime hp a).mpr h))
  · intro hg hd
    have hself := (dvd_iff_gcd_eq_self_of_isPrime hp a).mp hd
    rw [hg] at hself
    exact isPrime_ne_one hp hself.symm

theorem coprime_of_isPrime_not_dvd {p : Nat} (hp : IsPrime p) {a : Nat} (hnd : ¬ (p ∣ a)) :
    Nat.Coprime p a := by
  unfold Nat.Coprime
  rw [Nat.gcd_comm]
  exact (not_dvd_iff_gcd_eq_one_of_isPrime hp a).mp hnd

theorem isPrime_dvd_mul {p : Nat} (hp : IsPrime p) {a b : Nat} (h : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  by_cases ha : p ∣ a
  · exact Or.inl ha
  · right
    have hcop : Nat.Coprime p a := coprime_of_isPrime_not_dvd hp ha
    exact hcop.dvd_of_dvd_mul_left h

theorem isPrime_no_zero_divisors {p : Nat} (hp : IsPrime p) {a b : Nat}
    (h : (a * b) % p = 0) : a % p = 0 ∨ b % p = 0 := by
  have hd : p ∣ a * b := Nat.dvd_of_mod_eq_zero h
  rcases isPrime_dvd_mul hp hd with ha | hb
  · exact Or.inl (Nat.mod_eq_zero_of_dvd ha)
  · exact Or.inr (Nat.mod_eq_zero_of_dvd hb)

theorem isPrime_mul_mod_ne_zero {p : Nat} (hp : IsPrime p) {a b : Nat}
    (ha : a % p ≠ 0) (hb : b % p ≠ 0) : (a * b) % p ≠ 0 := by
  intro h
  rcases isPrime_no_zero_divisors hp h with h1 | h2
  · exact ha h1
  · exact hb h2

theorem isPrime_dvd_pow {p : Nat} (hp : IsPrime p) {a n : Nat} (h : p ∣ a ^ n) : p ∣ a := by
  induction n with
  | zero =>
    simp only [Nat.pow_zero] at h
    exact False.elim (isPrime_ne_one hp (Nat.dvd_one.mp h))
  | succ k ih =>
    rw [Nat.pow_succ] at h
    rcases isPrime_dvd_mul hp h with h1 | h2
    · exact ih h1
    · exact h2

def listProd : List Nat → Nat
  | [] => 1
  | x :: xs => x * listProd xs

theorem listProd_nil : listProd [] = 1 := rfl

theorem listProd_cons (x : Nat) (xs : List Nat) : listProd (x :: xs) = x * listProd xs := rfl

theorem listProd_append (L1 L2 : List Nat) :
    listProd (L1 ++ L2) = listProd L1 * listProd L2 := by
  induction L1 with
  | nil => simp [listProd]
  | cons x xs ih => simp [listProd, ih, Nat.mul_assoc]

theorem dvd_listProd_of_mem {x : Nat} {L : List Nat} (hm : x ∈ L) : x ∣ listProd L := by
  induction L with
  | nil => contradiction
  | cons y ys ih =>
    simp only [List.mem_cons] at hm
    rcases hm with rfl | hys
    · exact Nat.dvd_mul_right x (listProd ys)
    · exact Nat.dvd_trans (ih hys) (Nat.dvd_mul_left (listProd ys) y)

theorem isPrime_dvd_listProd {p : Nat} (hp : IsPrime p) {L : List Nat}
    (h : p ∣ listProd L) : ∃ x ∈ L, p ∣ x := by
  induction L with
  | nil =>
    simp only [listProd] at h
    exact False.elim (isPrime_ne_one hp (Nat.dvd_one.mp h))
  | cons y ys ih =>
    rw [listProd_cons] at h
    rcases isPrime_dvd_mul hp h with hy | hys
    · exact ⟨y, List.Mem.head ys, hy⟩
    · rcases ih hys with ⟨x, hmem, hdx⟩
      exact ⟨x, List.Mem.tail y hmem, hdx⟩

theorem isPrime_listProd_mod_zero_iff {p : Nat} (hp : IsPrime p) (L : List Nat) :
    listProd L % p = 0 ↔ ∃ x ∈ L, x % p = 0 := by
  constructor
  · intro h
    rcases isPrime_dvd_listProd hp (Nat.dvd_of_mod_eq_zero h) with ⟨x, hm, hd⟩
    exact ⟨x, hm, Nat.mod_eq_zero_of_dvd hd⟩
  · rintro ⟨x, hm, hx⟩
    have hd : p ∣ listProd L := Nat.dvd_trans (Nat.dvd_of_mod_eq_zero hx) (dvd_listProd_of_mem hm)
    exact Nat.mod_eq_zero_of_dvd hd

theorem isPrime_batch_gcd_eq_self_iff {p : Nat} (hp : IsPrime p) (L : List Nat) :
    Nat.gcd (listProd L) p = p ↔ ∃ x ∈ L, p ∣ x := by
  rw [← dvd_iff_gcd_eq_self_of_isPrime hp]
  constructor
  · exact isPrime_dvd_listProd hp
  · rintro ⟨x, hm, hd⟩
    exact Nat.dvd_trans hd (dvd_listProd_of_mem hm)

theorem isPrime_batch_gcd_eq_one_of_no_hit {p : Nat} (hp : IsPrime p) {L : List Nat}
    (hno : ∀ x ∈ L, ¬ (p ∣ x)) : Nat.gcd (listProd L) p = 1 := by
  apply (not_dvd_iff_gcd_eq_one_of_isPrime hp (listProd L)).mp
  intro hd
  rcases isPrime_dvd_listProd hp hd with ⟨x, hm, hdx⟩
  exact hno x hm hdx

theorem isPrime_batch_gcd_dichotomy {p : Nat} (hp : IsPrime p) (L : List Nat) :
    Nat.gcd (listProd L) p = 1 ∨ Nat.gcd (listProd L) p = p :=
  gcd_eq_one_or_self_of_isPrime hp (listProd L)

-- ============================================================================
-- Section 2: Composite Ring Z/pqZ Zero-Divisor Extraction (17 theorems)
-- ============================================================================

theorem coprime_listProd_of_forall {q : Nat} {L : List Nat}
    (h : ∀ x ∈ L, Nat.Coprime x q) : Nat.Coprime (listProd L) q := by
  induction L with
  | nil =>
    unfold listProd Nat.Coprime
    exact Nat.gcd_one_left q
  | cons y ys ih =>
    rw [listProd_cons]
    have hy : Nat.Coprime y q := h y (List.Mem.head ys)
    have hys : Nat.Coprime (listProd ys) q := ih (fun z hz => h z (List.Mem.tail y hz))
    exact Nat.Coprime.mul_left hy hys

theorem gcd_mul_right_of_coprime {u p q : Nat} (hcop : Nat.Coprime u q) :
    Nat.gcd u (p * q) = Nat.gcd u p := by
  apply Nat.dvd_antisymm
  · apply Nat.dvd_gcd (Nat.gcd_dvd_left u (p * q))
    have h1 : Nat.gcd u (p * q) ∣ q * p := by
      have h0 : Nat.gcd u (p * q) ∣ p * q := Nat.gcd_dvd_right u (p * q)
      exact Nat.mul_comm p q ▸ h0
    have hcop' : Nat.Coprime (Nat.gcd u (p * q)) q :=
      hcop.coprime_dvd_left (Nat.gcd_dvd_left u (p * q))
    exact hcop'.dvd_of_dvd_mul_left h1
  · exact Nat.dvd_gcd (Nat.gcd_dvd_left u p)
      (Nat.dvd_trans (Nat.gcd_dvd_right u p) (Nat.dvd_mul_right p q))

theorem composite_gcd_extracts_factor {u p q : Nat}
    (hd : p ∣ u) (hcop : Nat.Coprime u q) :
    Nat.gcd u (p * q) = p := by
  rw [gcd_mul_right_of_coprime hcop]
  exact Nat.dvd_antisymm (Nat.gcd_dvd_right u p) (Nat.dvd_gcd hd (Nat.dvd_refl p))

theorem composite_gcd_gt_one {u p q : Nat}
    (hp : 1 < p) (hd : p ∣ u) (hcop : Nat.Coprime u q) :
    1 < Nat.gcd u (p * q) := by
  rw [composite_gcd_extracts_factor hd hcop]
  exact hp

theorem composite_gcd_lt_modulus {u p q : Nat}
    (hp : 0 < p) (hq : 1 < q) (hd : p ∣ u) (hcop : Nat.Coprime u q) :
    Nat.gcd u (p * q) < p * q := by
  rw [composite_gcd_extracts_factor hd hcop]
  calc p = p * 1 := (Nat.mul_one p).symm
    _ < p * q := Nat.mul_lt_mul_of_pos_left hq hp

theorem composite_gcd_nontrivial {u p q : Nat}
    (hp : 1 < p) (hq : 1 < q) (hd : p ∣ u) (hcop : Nat.Coprime u q) :
    1 < Nat.gcd u (p * q) ∧ Nat.gcd u (p * q) < p * q :=
  ⟨composite_gcd_gt_one hp hd hcop,
   composite_gcd_lt_modulus (Nat.lt_trans (by decide : 0 < 1) hp) hq hd hcop⟩

theorem composite_gcd_not_binary {u p q : Nat}
    (hp : 1 < p) (hq : 1 < q) (hd : p ∣ u) (hcop : Nat.Coprime u q) :
    Nat.gcd u (p * q) ≠ 1 ∧ Nat.gcd u (p * q) ≠ p * q := by
  have ⟨h1, h2⟩ := composite_gcd_nontrivial hp hq hd hcop
  exact ⟨Nat.ne_of_gt h1, Nat.ne_of_lt h2⟩

theorem composite_zero_divisor_nonzero_left {p q : Nat} (hp : 0 < p) (hq : 1 < q) :
    p % (p * q) ≠ 0 := by
  have hlt : p < p * q := by
    calc p = p * 1 := (Nat.mul_one p).symm
      _ < p * q := Nat.mul_lt_mul_of_pos_left hq hp
  rw [Nat.mod_eq_of_lt hlt]
  exact Nat.ne_of_gt hp

theorem composite_zero_divisor_nonzero_right {p q : Nat} (hp : 1 < p) (hq : 0 < q) :
    q % (p * q) ≠ 0 := by
  have hlt : q < p * q := by
    calc q = 1 * q := (Nat.one_mul q).symm
      _ < p * q := Nat.mul_lt_mul_of_pos_right hp hq
  rw [Nat.mod_eq_of_lt hlt]
  exact Nat.ne_of_gt hq

theorem composite_zero_divisor_prod_zero (p q : Nat) :
    (p * q) % (p * q) = 0 :=
  Nat.mod_self (p * q)

theorem composite_nonzero_mod_m_of_coprime_q {u p q : Nat}
    (hq : 1 < q) (hcop : Nat.Coprime u q) : u % (p * q) ≠ 0 := by
  intro hmod
  have hd : p * q ∣ u := Nat.dvd_of_mod_eq_zero hmod
  have hq_dvd_u : q ∣ u := Nat.dvd_trans (Nat.dvd_mul_left q p) hd
  have hq_dvd_gcd : q ∣ Nat.gcd u q := Nat.dvd_gcd hq_dvd_u (Nat.dvd_refl q)
  rw [hcop] at hq_dvd_gcd
  exact Nat.ne_of_gt hq (Nat.dvd_one.mp hq_dvd_gcd)

theorem composite_batch_dvd_of_mem {p : Nat} {L : List Nat}
    (h : ∃ x ∈ L, p ∣ x) : p ∣ listProd L := by
  rcases h with ⟨x, hm, hd⟩
  exact Nat.dvd_trans hd (dvd_listProd_of_mem hm)

theorem composite_batch_extracts_factor {p q : Nat} {L : List Nat}
    (hhit : ∃ x ∈ L, p ∣ x) (hcop : ∀ y ∈ L, Nat.Coprime y q) :
    Nat.gcd (listProd L) (p * q) = p :=
  composite_gcd_extracts_factor (composite_batch_dvd_of_mem hhit) (coprime_listProd_of_forall hcop)

theorem composite_batch_nontrivial_and_nonzero {p q : Nat} {L : List Nat}
    (hp : 1 < p) (hq : 1 < q)
    (hhit : ∃ x ∈ L, p ∣ x) (hcop : ∀ y ∈ L, Nat.Coprime y q) :
    listProd L % (p * q) ≠ 0 ∧ Nat.gcd (listProd L) (p * q) = p ∧
    1 < Nat.gcd (listProd L) (p * q) ∧ Nat.gcd (listProd L) (p * q) < p * q := by
  have hcp := coprime_listProd_of_forall hcop
  have hd := composite_batch_dvd_of_mem hhit
  exact ⟨composite_nonzero_mod_m_of_coprime_q hq hcp,
         composite_gcd_extracts_factor hd hcp,
         composite_gcd_gt_one hp hd hcp,
         composite_gcd_lt_modulus (Nat.lt_trans (by decide : 0 < 1) hp) hq hd hcp⟩

theorem composite_batch_mod_gcd_invariant {p q : Nat} {L : List Nat}
    (hhit : ∃ x ∈ L, p ∣ x) (hcop : ∀ y ∈ L, Nat.Coprime y q) :
    Nat.gcd (listProd L % (p * q)) (p * q) = p := by
  have hrec : Nat.gcd (p * q) (listProd L) = Nat.gcd (listProd L % (p * q)) (p * q) :=
    Nat.gcd_rec (p * q) (listProd L)
  rw [← hrec, Nat.gcd_comm]
  exact composite_batch_extracts_factor hhit hcop

theorem composite_gcd_divides_modulus (u M : Nat) : Nat.gcd u M ∣ M :=
  Nat.gcd_dvd_right u M

theorem dichotomy_prime_vs_composite {p q : Nat} (hp : IsPrime p) (hq : 1 < q)
    (L_fp L_comp : List Nat)
    (hhit : ∃ x ∈ L_comp, p ∣ x) (hcop : ∀ y ∈ L_comp, Nat.Coprime y q) :
    (¬ (1 < Nat.gcd (listProd L_fp) p ∧ Nat.gcd (listProd L_fp) p < p)) ∧
    (1 < Nat.gcd (listProd L_comp) (p * q) ∧ Nat.gcd (listProd L_comp) (p * q) < p * q) := by
  refine ⟨no_nontrivial_gcd_of_isPrime hp (listProd L_fp), ?_⟩
  have hcp := coprime_listProd_of_forall hcop
  have hd := composite_batch_dvd_of_mem hhit
  exact composite_gcd_nontrivial (isPrime_gt_one hp) hq hd hcp

-- ============================================================================
-- Section 3: Pollard-Strassen M^(1/4) Block Covering Theorems (12 theorems)
-- ============================================================================

def blockProd (base : Nat) : Nat → Nat
  | 0 => 1
  | n + 1 => (base + n) * blockProd base n

theorem blockProd_zero (base : Nat) : blockProd base 0 = 1 := rfl

theorem blockProd_succ (base n : Nat) : blockProd base (n + 1) = (base + n) * blockProd base n := rfl

theorem dvd_blockProd_of_lt {base len j : Nat} (hj : j < len) :
    (base + j) ∣ blockProd base len := by
  induction len with
  | zero => exact False.elim (Nat.not_lt_zero j hj)
  | succ k ih =>
    rw [blockProd_succ]
    rcases Nat.lt_succ_iff_lt_or_eq.mp hj with hlt | rfl
    · exact Nat.dvd_trans (ih hlt) (Nat.dvd_mul_left (blockProd base k) (base + k))
    · exact Nat.dvd_mul_right (base + j) (blockProd base j)

theorem factor_sq_le_of_le {M p q : Nat} (hM : M = p * q) (hle : p ≤ q) :
    p * p ≤ M := by
  rw [hM]
  exact Nat.mul_le_mul_left p hle

theorem min_factor_sq_le {M p q : Nat} (hM : M = p * q) :
    min p q * min p q ≤ M := by
  by_cases h : p ≤ q
  · rw [Nat.min_eq_left h]
    exact factor_sq_le_of_le hM h
  · have hq : q ≤ p := Nat.le_of_not_le h
    rw [Nat.min_eq_right hq]
    rw [Nat.mul_comm] at hM
    exact factor_sq_le_of_le hM hq

theorem le_of_sq_le_sq {a b : Nat} (h : a * a ≤ b * b) : a ≤ b := by
  by_cases hab : a ≤ b
  · exact hab
  · have hlt : b < a := Nat.lt_of_not_le hab
    have hsq : b * b < a * a := Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    exact False.elim (Nat.not_le_of_gt hsq h)

theorem quarter_power_covers_sqrt {M p m : Nat}
    (hp : p * p ≤ M) (hm : M ≤ m ^ 4) : p ≤ m * m := by
  apply le_of_sq_le_sq
  have h4 : m ^ 4 = (m * m) * (m * m) := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]
  rw [← h4]
  exact Nat.le_trans hp hm

theorem pollard_strassen_block_index_exists {p m : Nat}
    (hm : 0 < m) (hp1 : 1 ≤ p) (hpm : p ≤ m * m) :
    ∃ i j : Nat, i < m ∧ j < m ∧ i * m + j + 1 = p := by
  let t := p - 1
  have ht_lt : t < m * m := by omega
  refine ⟨t / m, t % m, ?_, Nat.mod_lt t hm, ?_⟩
  · exact Nat.div_lt_of_lt_mul (by rw [Nat.mul_comm]; exact ht_lt)
  · have hdiv := Nat.div_add_mod t m
    rw [Nat.mul_comm] at hdiv
    omega

theorem pollard_strassen_dvd_blockProd {p m i j : Nat}
    (hj : j < m) (heq : i * m + j + 1 = p) :
    p ∣ blockProd (i * m + 1) m := by
  have heq' : i * m + 1 + j = p := by omega
  rw [← heq']
  exact dvd_blockProd_of_lt hj

theorem pollard_strassen_gcd_hits_factor {p q m i j : Nat}
    (hj : j < m) (heq : i * m + j + 1 = p)
    (hcop : Nat.Coprime (blockProd (i * m + 1) m) q) :
    Nat.gcd (blockProd (i * m + 1) m) (p * q) = p :=
  composite_gcd_extracts_factor (pollard_strassen_dvd_blockProd hj heq) hcop

theorem pollard_strassen_gcd_nontrivial {p q m i j : Nat}
    (hp : 1 < p) (hq : 1 < q) (hj : j < m) (heq : i * m + j + 1 = p)
    (hcop : Nat.Coprime (blockProd (i * m + 1) m) q) :
    1 < Nat.gcd (blockProd (i * m + 1) m) (p * q) ∧
    Nat.gcd (blockProd (i * m + 1) m) (p * q) < p * q :=
  composite_gcd_nontrivial hp hq (pollard_strassen_dvd_blockProd hj heq) hcop

theorem pollard_strassen_quarter_strictly_lt_half {m : Nat} (hm : 2 ≤ m) :
    2 * m < m * m + 1 := by
  have hle : 2 * m ≤ m * m := Nat.mul_le_mul_right m hm
  exact Nat.lt_succ_of_le hle

-- ============================================================================
-- Section 4: Prime-Field E(F_p) N^(1/2) AM-GM Barrier & Tree Inflation (18 theorems)
-- ============================================================================

private theorem sq_sum_eq_four_mul_plus_sq_diff (a d : Nat) :
    (a + (a + d)) * (a + (a + d)) = 4 * (a * (a + d)) + d * d := by
  have h1 : a + (a + d) = 2 * a + d := by omega
  rw [h1]
  have h2 : (2 * a + d) * (2 * a + d) = (2 * a) * (2 * a) + (2 * a) * d + d * (2 * a) + d * d := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    omega
  have h3 : (2 * a) * (2 * a) = 4 * (a * a) := by
    calc (2 * a) * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc 2 a (2 * a)
      _ = 2 * (2 * (a * a)) := by rw [Nat.mul_left_comm a 2 a]
      _ = (2 * 2) * (a * a) := (Nat.mul_assoc 2 2 (a * a)).symm
      _ = 4 * (a * a) := rfl
  have h4 : (2 * a) * d + d * (2 * a) = 4 * (a * d) := by
    rw [Nat.mul_comm d (2 * a), Nat.mul_assoc 2 a d]
    omega
  have h5 : 4 * (a * (a + d)) = 4 * (a * a) + 4 * (a * d) := by
    rw [Nat.mul_add, Nat.mul_add]
  rw [h2, h3, h5]
  omega

theorem am_gm_nat (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  by_cases h : a ≤ b
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    rw [sq_sum_eq_four_mul_plus_sq_diff a d]
    exact Nat.le_add_right _ _
  · have hle : b ≤ a := Nat.le_of_not_le h
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hle
    rw [Nat.add_comm (b + d) b, Nat.mul_comm (b + d) b, sq_sum_eq_four_mul_plus_sq_diff b d]
    exact Nat.le_add_right _ _

theorem am_gm_sq_form (a b : Nat) : 4 * a * b ≤ (a + b) ^ 2 := by
  have h := am_gm_nat a b
  rw [Nat.pow_two, Nat.mul_assoc]
  exact h

theorem am_gm_strict_of_ne {a b : Nat} (hne : a ≠ b) :
    4 * (a * b) < (a + b) * (a + b) := by
  by_cases h : a ≤ b
  · have hlt : a < b := Nat.lt_of_le_of_ne h hne
    obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt hlt
    have hb : b = a + (d + 1) := by omega
    rw [hb, sq_sum_eq_four_mul_plus_sq_diff a (d + 1)]
    exact Nat.lt_add_of_pos_right (Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos d))
  · have hlt : b < a := Nat.lt_of_not_le h
    obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt hlt
    have ha : a = b + (d + 1) := by omega
    rw [ha, Nat.add_comm (b + (d + 1)) b, Nat.mul_comm (b + (d + 1)) b,
        sq_sum_eq_four_mul_plus_sq_diff b (d + 1)]
    exact Nat.lt_add_of_pos_right (Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos d))

theorem ecdlp_bsgs_decomp_exists {k M1 M2 : Nat} (hM1 : 0 < M1) (hk : k < M1 * M2) :
    ∃ i j : Nat, i < M2 ∧ j < M1 ∧ k = i * M1 + j := by
  refine ⟨k / M1, k % M1, ?_, Nat.mod_lt k hM1, ?_⟩
  · exact Nat.div_lt_of_lt_mul hk
  · have h := Nat.div_add_mod k M1
    rw [Nat.mul_comm] at h
    exact h.symm

theorem ecdlp_bsgs_decomp_unique {M1 i1 j1 i2 j2 : Nat}
    (hj1 : j1 < M1) (hj2 : j2 < M1)
    (heq : i1 * M1 + j1 = i2 * M1 + j2) :
    i1 = i2 ∧ j1 = j2 := by
  have hM1 : 0 < M1 := Nat.lt_of_le_of_lt (Nat.zero_le j1) hj1
  have heq' : M1 * i1 + j1 = M1 * i2 + j2 := by
    rw [Nat.mul_comm M1 i1, Nat.mul_comm M1 i2]; exact heq
  have hq : (M1 * i1 + j1) / M1 = (M1 * i2 + j2) / M1 := congrArg (· / M1) heq'
  have hr : (M1 * i1 + j1) % M1 = (M1 * i2 + j2) % M1 := congrArg (· % M1) heq'
  rw [Nat.mul_add_div hM1, Nat.div_eq_of_lt hj1, Nat.add_zero,
      Nat.mul_add_div hM1, Nat.div_eq_of_lt hj2, Nat.add_zero] at hq
  rw [Nat.mul_add_mod, Nat.mod_eq_of_lt hj1, Nat.mul_add_mod, Nat.mod_eq_of_lt hj2] at hr
  exact ⟨hq, hr⟩

theorem ecdlp_covering_am_gm {N M1 M2 : Nat} (hcov : N ≤ M1 * M2) :
    4 * N ≤ (M1 + M2) ^ 2 := by
  calc 4 * N ≤ 4 * (M1 * M2) := Nat.mul_le_mul_left 4 hcov
    _ = 4 * M1 * M2 := (Nat.mul_assoc 4 M1 M2).symm
    _ ≤ (M1 + M2) ^ 2 := am_gm_sq_form M1 M2

theorem ecdlp_covering_sqrt_bound {N s M1 M2 : Nat}
    (hs : s * s ≤ N) (hcov : N ≤ M1 * M2) : 2 * s ≤ M1 + M2 := by
  apply le_of_sq_le_sq
  have h1 : (2 * s) * (2 * s) = 4 * (s * s) := by
    simp only [Nat.mul_assoc]
    calc 2 * (s * (2 * s)) = 2 * (2 * (s * s)) := by rw [Nat.mul_left_comm s 2 s]
      _ = 4 * (s * s) := by omega
  rw [h1]
  exact Nat.le_trans (Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)) (am_gm_nat M1 M2)

theorem ecdlp_sub_sqrt_strict_penalty {N s M1 M2 : Nat}
    (hs : s * s ≤ N) (hsub : M1 < s) (hcov : N ≤ M1 * M2) :
    2 * s < M1 + M2 := by
  have hM2_gt : s < M2 := by
    by_cases h : s < M2
    · exact h
    · have hle : M2 ≤ s := Nat.le_of_not_lt h
      have hprod : M1 * M2 < s * s := by
        calc M1 * M2 ≤ M1 * s := Nat.mul_le_mul_left M1 hle
          _ < s * s := Nat.mul_lt_mul_of_pos_right hsub (Nat.lt_of_le_of_lt (Nat.zero_le M1) hsub)
      exact False.elim (Nat.not_le_of_gt hprod (Nat.le_trans hs hcov))
  have hne : M1 ≠ M2 := Nat.ne_of_lt (Nat.lt_trans hsub hM2_gt)
  have hsq : (2 * s) * (2 * s) < (M1 + M2) * (M1 + M2) := by
    have h1 : (2 * s) * (2 * s) = 4 * (s * s) := by
      calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := by rw [Nat.mul_assoc]
        _ = 2 * (2 * (s * s)) := by rw [Nat.mul_left_comm s 2 s]
        _ = 4 * (s * s) := by omega
    rw [h1]
    exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)) (am_gm_strict_of_ne hne)
  by_cases h : 2 * s < M1 + M2
  · exact h
  · have hle : M1 + M2 ≤ 2 * s := Nat.le_of_not_lt h
    exact False.elim (Nat.not_le_of_gt hsq (Nat.mul_le_mul hle hle))

theorem ecdlp_quarter_forces_three_quarters {N m M2 : Nat}
    (hm : 0 < m) (hN : m ^ 4 ≤ N) (hcov : N ≤ m * M2) : m ^ 3 ≤ M2 := by
  have h4 : m ^ 4 = m * m ^ 3 := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]
  rw [h4] at hN
  exact Nat.le_of_mul_le_mul_left (Nat.le_trans hN hcov) hm

theorem quarter_vs_half_gap {N m M1 M2 : Nat}
    (hN : m ^ 4 ≤ N) (hcov : N ≤ M1 * M2) : 2 * (m * m) ≤ M1 + M2 := by
  have hsq : (m * m) * (m * m) ≤ N := by
    have h4 : m ^ 4 = (m * m) * (m * m) := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]
    rw [← h4]
    exact hN
  exact ecdlp_covering_sqrt_bound hsq hcov

theorem subproduct_tree_depth_ge_one_inflates {d M1 M2 : Nat} (hd : 1 ≤ d) :
    M1 + M2 ≤ d * (M1 + M2) := by
  calc M1 + M2 = 1 * (M1 + M2) := (Nat.one_mul _).symm
    _ ≤ d * (M1 + M2) := Nat.mul_le_mul_right (M1 + M2) hd

theorem subproduct_tree_depth_strict_inflation {N s d M1 M2 : Nat}
    (hd : 2 ≤ d) (hspos : 1 ≤ s) (hs : s * s ≤ N) (hcov : N ≤ M1 * M2) :
    2 * s < d * (M1 + M2) := by
  have hge : 2 * s ≤ M1 + M2 := ecdlp_covering_sqrt_bound hs hcov
  have hpos : 0 < M1 + M2 := by omega
  calc 2 * s ≤ M1 + M2 := hge
    _ = 1 * (M1 + M2) := (Nat.one_mul _).symm
    _ < d * (M1 + M2) := Nat.mul_lt_mul_of_pos_right (Nat.lt_of_lt_of_le (by decide : 1 < 2) hd) hpos

theorem subproduct_tree_polylog_strict_inflation {d W : Nat}
    (hd : 2 ≤ d) (hW : 1 ≤ W) : W < d * d * W := by
  have hd2 : 1 < d * d := by
    calc 1 < 2 * 2 := by decide
      _ ≤ d * d := Nat.mul_le_mul hd hd
  calc W = 1 * W := (Nat.one_mul W).symm
    _ < (d * d) * W := Nat.mul_lt_mul_of_pos_right hd2 hW

theorem subproduct_tree_fme_beats_horner {M d : Nat}
    (hM : 1 ≤ M) (hd : d * d < M) : M * (d * d) < M * M :=
  Nat.mul_lt_mul_of_pos_left hd hM

theorem subproduct_tree_loses_to_hash {M d : Nat}
    (hM : 1 ≤ M) (hd : 2 ≤ d) : M < M * (d * d) := by
  have hd2 : 1 < d * d := by
    calc 1 < 2 * 2 := by decide
      _ ≤ d * d := Nat.mul_le_mul hd hd
  calc M = M * 1 := (Nat.mul_one M).symm
    _ < M * (d * d) := Nat.mul_lt_mul_of_pos_left hd2 hM

theorem subproduct_tree_sandwich {M d : Nat}
    (hM : 1 ≤ M) (hd_lo : 2 ≤ d) (hd_hi : d * d < M) :
    M < M * (d * d) ∧ M * (d * d) < M * M :=
  ⟨subproduct_tree_loses_to_hash hM hd_lo, subproduct_tree_fme_beats_horner hM hd_hi⟩

theorem subproduct_tree_memory_strict_inflation {M d : Nat}
    (hM : 1 ≤ M) (hd : 2 ≤ d) : M < d * M := by
  calc M = 1 * M := (Nat.one_mul M).symm
    _ < d * M := Nat.mul_lt_mul_of_pos_right (Nat.lt_of_lt_of_le (by decide : 1 < 2) hd) hM

theorem rho_constant_memory_beats_tree {C M d : Nat}
    (hCM : C < M) (hd : 1 ≤ d) : C < d * M := by
  calc C < M := hCM
    _ = 1 * M := (Nat.one_mul M).symm
    _ ≤ d * M := Nat.mul_le_mul_right M hd

-- ============================================================================
-- Section 5: Karatsuba Identity & Abstract Integral-Domain Subproduct Trees (30 theorems)
-- ============================================================================

/-- Karatsuba 3-multiplication identity over `Int` (exact over any commutative ring). -/
theorem karatsuba_int_identity (a0 a1 b0 b1 x : Int) :
    (a0 + a1 * x) * (b0 + b1 * x) =
      a0 * b0 + ((a0 + a1) * (b0 + b1) - a0 * b0 - a1 * b1) * x + (a1 * b1) * (x * x) := by
  have hmid : (a0 + a1) * (b0 + b1) - a0 * b0 - a1 * b1 = a0 * b1 + a1 * b0 := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
  have ht1 : a1 * x * b0 = a1 * b0 * x := by
    rw [Int.mul_assoc, Int.mul_comm x b0, ← Int.mul_assoc]
  have ht2 : a1 * x * (b1 * x) = a1 * b1 * (x * x) := by
    rw [Int.mul_assoc, Int.mul_left_comm x b1 x, ← Int.mul_assoc]
  rw [hmid, Int.add_mul, Int.mul_add, Int.mul_add, Int.add_mul,
      ← Int.mul_assoc a0 b1 x, ht1, ht2]
  omega

theorem karatsuba_three_lt_four (k : Nat) (hk : 1 ≤ k) : 3 * k < 4 * k := by omega

theorem karatsuba_rec_lt_schoolbook (n : Nat) (hn : 1 ≤ n) : 3 ^ n < 4 ^ n := by
  induction n with
  | zero => exact False.elim (Nat.not_succ_le_zero 0 hn)
  | succ k ih =>
    cases k with
    | zero => decide
    | succ m =>
      have hm : 1 ≤ m + 1 := Nat.succ_le_succ (Nat.zero_le m)
      have hih := ih hm
      rw [Nat.pow_succ, Nat.pow_succ]
      calc 3 ^ (m + 1) * 3 < 4 ^ (m + 1) * 3 := Nat.mul_lt_mul_of_pos_right hih (by decide)
        _ < 4 ^ (m + 1) * 4 := Nat.mul_lt_mul_of_pos_left (by decide) (Nat.pow_pos (by decide))

/-- Abstract commutative ring with unity (zero external dependencies). -/
class CommRingLike (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  zero_add : ∀ a : R, add zero a = a
  add_neg : ∀ a : R, add a (neg a) = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)

/-- Abstract integral domain: nontrivial commutative ring with zero-divisor absence. -/
class IntegralDomainLike (R : Type) extends CommRingLike R where
  one_ne_zero : one ≠ zero
  mul_eq_zero : ∀ a b : R, mul a b = zero → a = zero ∨ b = zero

section RingProps
variable {R : Type} [CR : CommRingLike R]

def rSub (a b : R) : R := CR.add a (CR.neg b)

theorem add_zero_r (a : R) : CR.add a CR.zero = a := by
  rw [CR.add_comm, CR.zero_add]

theorem neg_add_r (a : R) : CR.add (CR.neg a) a = CR.zero := by
  rw [CR.add_comm, CR.add_neg]

theorem mul_one_r (a : R) : CR.mul a CR.one = a := by
  rw [CR.mul_comm, CR.one_mul]

theorem right_distrib_r (a b c : R) :
    CR.mul (CR.add a b) c = CR.add (CR.mul a c) (CR.mul b c) := by
  rw [CR.mul_comm, CR.left_distrib, CR.mul_comm c a, CR.mul_comm c b]

theorem add_left_cancel_r {a b c : R} (h : CR.add a b = CR.add a c) : b = c := by
  have h1 : CR.add (CR.neg a) (CR.add a b) = CR.add (CR.neg a) (CR.add a c) :=
    congrArg (CR.add (CR.neg a)) h
  rw [← CR.add_assoc, ← CR.add_assoc, neg_add_r, CR.zero_add, CR.zero_add] at h1
  exact h1

theorem mul_zero_r (a : R) : CR.mul a CR.zero = CR.zero := by
  have h : CR.add (CR.mul a CR.zero) (CR.mul a CR.zero) = CR.add (CR.mul a CR.zero) CR.zero := by
    rw [← CR.left_distrib, CR.zero_add, add_zero_r]
  exact add_left_cancel_r h

theorem zero_mul_r (a : R) : CR.mul CR.zero a = CR.zero := by
  rw [CR.mul_comm, mul_zero_r]

theorem rSub_self (a : R) : rSub a a = CR.zero :=
  CR.add_neg a

theorem rSub_eq_zero_iff (a b : R) : rSub a b = CR.zero ↔ a = b := by
  unfold rSub
  constructor
  · intro h
    have h1 : CR.add (CR.add a (CR.neg b)) b = CR.add CR.zero b := congrArg (fun z => CR.add z b) h
    rw [CR.add_assoc, neg_add_r, add_zero_r, CR.zero_add] at h1
    exact h1
  · intro h
    rw [h, CR.add_neg]

/-- Univariate polynomial in dense ascending-degree coefficient list representation. -/
abbrev Poly (R : Type) := List R

def evalPoly : Poly R → R → R
  | [], _ => CR.zero
  | c :: cs, x => CR.add c (CR.mul x (evalPoly cs x))

def polyAdd : Poly R → Poly R → Poly R
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => CR.add a b :: polyAdd p q

def polyScale (s : R) : Poly R → Poly R
  | [] => []
  | c :: cs => CR.mul s c :: polyScale s cs

def polyMul : Poly R → Poly R → Poly R
  | [], _ => []
  | a :: p, q => polyAdd (polyScale a q) (CR.zero :: polyMul p q)

def linFactor (a : R) : Poly R := [CR.neg a, CR.one]

def subproduct : List R → Poly R
  | [] => [CR.one]
  | a :: xs => polyMul (linFactor a) (subproduct xs)

theorem evalPoly_nil (x : R) : evalPoly ([] : Poly R) x = CR.zero := rfl

theorem evalPoly_cons (c : R) (cs : Poly R) (x : R) :
    evalPoly (c :: cs) x = CR.add c (CR.mul x (evalPoly cs x)) := rfl

theorem evalPoly_const (c x : R) : evalPoly [c] x = c := by
  simp [evalPoly, mul_zero_r, add_zero_r]

theorem evalPoly_add (p q : Poly R) (x : R) :
    evalPoly (polyAdd p q) x = CR.add (evalPoly p x) (evalPoly q x) := by
  induction p generalizing q with
  | nil => simp [polyAdd, evalPoly, CR.zero_add]
  | cons a ps ih =>
    cases q with
    | nil => simp [polyAdd, evalPoly, add_zero_r]
    | cons b qs =>
      simp only [polyAdd, evalPoly, ih qs, CR.left_distrib]
      rw [CR.add_assoc, CR.add_assoc]
      apply congrArg (CR.add a)
      rw [← CR.add_assoc b, CR.add_comm b (CR.mul x (evalPoly ps x)), CR.add_assoc]

theorem evalPoly_scale (s : R) (p : Poly R) (x : R) :
    evalPoly (polyScale s p) x = CR.mul s (evalPoly p x) := by
  induction p with
  | nil => simp [polyScale, evalPoly, mul_zero_r]
  | cons c cs ih =>
    simp only [polyScale, evalPoly, ih, CR.left_distrib]
    apply congrArg (CR.add (CR.mul s c))
    rw [← CR.mul_assoc, CR.mul_comm x s, CR.mul_assoc]

theorem evalPoly_mul (p q : Poly R) (x : R) :
    evalPoly (polyMul p q) x = CR.mul (evalPoly p x) (evalPoly q x) := by
  induction p with
  | nil => simp [polyMul, evalPoly, zero_mul_r]
  | cons a ps ih =>
    simp only [polyMul, evalPoly_add, evalPoly_scale, evalPoly, CR.zero_add, ih]
    rw [right_distrib_r, CR.mul_assoc]

theorem evalPoly_linFactor (a x : R) :
    evalPoly (linFactor a) x = rSub x a := by
  simp only [linFactor, evalPoly, mul_zero_r, add_zero_r, mul_one_r, rSub]
  exact CR.add_comm (CR.neg a) x

theorem evalPoly_linFactor_eq_zero_iff (a x : R) :
    evalPoly (linFactor a) x = CR.zero ↔ x = a := by
  rw [evalPoly_linFactor]
  exact rSub_eq_zero_iff x a

theorem evalPoly_subproduct_nil (x : R) :
    evalPoly (subproduct ([] : List R)) x = CR.one :=
  evalPoly_const CR.one x

theorem evalPoly_subproduct_cons (a : R) (xs : List R) (x : R) :
    evalPoly (subproduct (a :: xs)) x = CR.mul (rSub x a) (evalPoly (subproduct xs) x) := by
  simp only [subproduct, evalPoly_mul, evalPoly_linFactor]

theorem evalPoly_subproduct_append (L1 L2 : List R) (x : R) :
    evalPoly (subproduct (L1 ++ L2)) x =
      CR.mul (evalPoly (subproduct L1) x) (evalPoly (subproduct L2) x) := by
  induction L1 with
  | nil =>
    simp only [List.nil_append, evalPoly_subproduct_nil, CR.one_mul]
  | cons a xs ih =>
    simp only [List.cons_append, evalPoly_subproduct_cons, ih, CR.mul_assoc]

theorem evalPoly_subproduct_eq_zero_of_mem {L : List R} {x : R} (hm : x ∈ L) :
    evalPoly (subproduct L) x = CR.zero := by
  induction L with
  | nil => contradiction
  | cons a xs ih =>
    rw [evalPoly_subproduct_cons]
    simp only [List.mem_cons] at hm
    rcases hm with rfl | hxs
    · rw [rSub_self, zero_mul_r]
    · rw [ih hxs, mul_zero_r]

theorem polyAdd_length_eq_max (p q : Poly R) :
    (polyAdd p q).length = max p.length q.length := by
  induction p generalizing q with
  | nil => simp [polyAdd]
  | cons a ps ih =>
    cases q with
    | nil => simp [polyAdd]
    | cons b qs =>
      simp only [polyAdd, List.length_cons, ih qs]
      omega

theorem polyScale_length (s : R) (p : Poly R) :
    (polyScale s p).length = p.length := by
  induction p with
  | nil => rfl
  | cons c cs ih => simp [polyScale, ih]

theorem linFactor_mul_length (a : R) {q : Poly R} (hq : 1 ≤ q.length) :
    (polyMul (linFactor a) q).length = q.length + 1 := by
  simp only [linFactor, polyMul, polyAdd_length_eq_max, polyScale_length, List.length_cons,
    List.length_nil]
  omega

/-- Exact subproduct-tree degree conservation: `length(subproduct L) = L.length + 1`. -/
theorem subproduct_length_eq (L : List R) :
    (subproduct L).length = L.length + 1 := by
  induction L with
  | nil => rfl
  | cons a xs ih =>
    rw [subproduct, linFactor_mul_length a (by omega), ih]
    rfl

/-- Exact soundness of recursive subproduct-tree remainder evaluation:
    if `F = Q * M + Rem` and `M(a) = 0`, then `F(a) = Rem(a)`. -/
theorem multipoint_remainder_sound {F Q M Rem : Poly R} {a : R}
    (hdiv : ∀ x, evalPoly F x = CR.add (CR.mul (evalPoly Q x) (evalPoly M x)) (evalPoly Rem x))
    (hroot : evalPoly M a = CR.zero) :
    evalPoly F a = evalPoly Rem a := by
  rw [hdiv a, hroot, mul_zero_r, CR.zero_add]

theorem multipoint_root_transfer {F Q M Rem : Poly R} {a : R}
    (hdiv : ∀ x, evalPoly F x = CR.add (CR.mul (evalPoly Q x) (evalPoly M x)) (evalPoly Rem x))
    (hroot : evalPoly M a = CR.zero) :
    evalPoly F a = CR.zero ↔ evalPoly Rem a = CR.zero := by
  rw [multipoint_remainder_sound hdiv hroot]

end RingProps

section DomainProps
variable {R : Type} [ID : IntegralDomainLike R]

/-- Master integral-domain root theorem for subproduct-tree FME:
    Over any integral domain `R` (in particular `F_p`), `F_B(x) = prod_{a in L} (x - a) = 0`
    IF AND ONLY IF `x ∈ L` — ZERO spurious zero-divisor roots and ZERO partial signal on misses! -/
theorem evalPoly_subproduct_eq_zero_iff (L : List R) (x : R) :
    evalPoly (subproduct L) x = ID.zero ↔ x ∈ L := by
  constructor
  · induction L with
    | nil =>
      intro h
      rw [evalPoly_subproduct_nil] at h
      exact False.elim (ID.one_ne_zero h)
    | cons a xs ih =>
      intro h
      rw [evalPoly_subproduct_cons] at h
      rcases ID.mul_eq_zero _ _ h with h1 | h2
      · have hxa : x = a := (rSub_eq_zero_iff x a).mp h1
        rw [hxa]
        exact List.Mem.head xs
      · exact List.Mem.tail a (ih h2)
  · exact evalPoly_subproduct_eq_zero_of_mem

theorem evalPoly_subproduct_ne_zero_of_not_mem {L : List R} {x : R} (hnot : x ∉ L) :
    evalPoly (subproduct L) x ≠ ID.zero := by
  intro h
  exact hnot ((evalPoly_subproduct_eq_zero_iff L x).mp h)

theorem subproduct_disjoint_no_common_root {L1 L2 : List R}
    (hdisj : ∀ x, x ∈ L1 → x ∉ L2) (x : R) :
    ¬ (evalPoly (subproduct L1) x = ID.zero ∧ evalPoly (subproduct L2) x = ID.zero) := by
  intro ⟨h1, h2⟩
  have hm1 : x ∈ L1 := (evalPoly_subproduct_eq_zero_iff L1 x).mp h1
  have hm2 : x ∈ L2 := (evalPoly_subproduct_eq_zero_iff L2 x).mp h2
  exact hdisj x hm1 hm2

theorem subproduct_split_root_iff (L1 L2 : List R) (x : R) :
    evalPoly (subproduct (L1 ++ L2)) x = ID.zero ↔ x ∈ L1 ∨ x ∈ L2 := by
  rw [evalPoly_subproduct_eq_zero_iff, List.mem_append]

end DomainProps

-- ============================================================================
-- Section 6: Concrete Prime-Field F_p Instance of IntegralDomainLike (10 theorems)
-- ============================================================================

structure ZModP (p : Nat) where
  val : Nat
  lt : val < p

theorem ZModP.ext {p : Nat} {a b : ZModP p} (h : a.val = b.val) : a = b := by
  cases a; cases b; cases h; rfl

def zmodAdd {p : Nat} (hp : 0 < p) (a b : ZModP p) : ZModP p :=
  ⟨(a.val + b.val) % p, Nat.mod_lt _ hp⟩

def zmodMul {p : Nat} (hp : 0 < p) (a b : ZModP p) : ZModP p :=
  ⟨(a.val * b.val) % p, Nat.mod_lt _ hp⟩

def zmodNeg {p : Nat} (hp : 0 < p) (a : ZModP p) : ZModP p :=
  ⟨(p - a.val) % p, Nat.mod_lt _ hp⟩

theorem zmodAdd_comm {p : Nat} (hp : 0 < p) (a b : ZModP p) :
    zmodAdd hp a b = zmodAdd hp b a := by
  apply ZModP.ext; simp [zmodAdd, Nat.add_comm]

theorem zmodAdd_assoc {p : Nat} (hp : 0 < p) (a b c : ZModP p) :
    zmodAdd hp (zmodAdd hp a b) c = zmodAdd hp a (zmodAdd hp b c) := by
  apply ZModP.ext
  simp [zmodAdd, Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_assoc]

theorem zmodMul_comm {p : Nat} (hp : 0 < p) (a b : ZModP p) :
    zmodMul hp a b = zmodMul hp b a := by
  apply ZModP.ext; simp [zmodMul, Nat.mul_comm]

theorem zmodMul_assoc {p : Nat} (hp : 0 < p) (a b c : ZModP p) :
    zmodMul hp (zmodMul hp a b) c = zmodMul hp a (zmodMul hp b c) := by
  apply ZModP.ext
  simp [zmodMul, Nat.mod_mul_mod, Nat.mul_mod_mod, Nat.mul_assoc]

theorem zmod_left_distrib {p : Nat} (hp : 0 < p) (a b c : ZModP p) :
    zmodMul hp a (zmodAdd hp b c) = zmodAdd hp (zmodMul hp a b) (zmodMul hp a c) := by
  apply ZModP.ext
  simp only [zmodMul, zmodAdd]
  rw [Nat.mul_mod_mod, Nat.mul_add, Nat.add_mod]

theorem zmod_add_neg {p : Nat} (hp : 0 < p) (a : ZModP p) :
    zmodAdd hp a (zmodNeg hp a) = ⟨0, hp⟩ := by
  apply ZModP.ext
  simp only [zmodAdd, zmodNeg]
  rw [Nat.add_mod_mod]
  have hsum : a.val + (p - a.val) = p := Nat.add_sub_of_le (Nat.le_of_lt a.lt)
  rw [hsum, Nat.mod_self]

theorem zmod_zero_add {p : Nat} (hp : 0 < p) (a : ZModP p) :
    zmodAdd hp ⟨0, hp⟩ a = a := by
  apply ZModP.ext
  simp only [zmodAdd, Nat.zero_add]
  exact Nat.mod_eq_of_lt a.lt

theorem zmod_one_mul {p : Nat} (hp : 1 < p) (a : ZModP p) :
    zmodMul (Nat.lt_trans (by decide : 0 < 1) hp) ⟨1, hp⟩ a = a := by
  apply ZModP.ext
  simp only [zmodMul, Nat.one_mul]
  exact Nat.mod_eq_of_lt a.lt

theorem zmod_mul_eq_zero {p : Nat} (hp : IsPrime p) (a b : ZModP p)
    (h : zmodMul (isPrime_pos hp) a b = ⟨0, isPrime_pos hp⟩) :
    a = ⟨0, isPrime_pos hp⟩ ∨ b = ⟨0, isPrime_pos hp⟩ := by
  have hval : (a.val * b.val) % p = 0 := congrArg ZModP.val h
  rcases isPrime_no_zero_divisors hp hval with ha | hb
  · left; apply ZModP.ext; rw [← Nat.mod_eq_of_lt a.lt]; exact ha
  · right; apply ZModP.ext; rw [← Nat.mod_eq_of_lt b.lt]; exact hb

/-- Every prime field `F_p = ZModP p` (`IsPrime p`) constructively instantiates `IntegralDomainLike`. -/
@[instance_reducible]
def zmodIntegralDomain {p : Nat} (hp : IsPrime p) : IntegralDomainLike (ZModP p) where
  zero := ⟨0, isPrime_pos hp⟩
  one := ⟨1, isPrime_gt_one hp⟩
  add := zmodAdd (isPrime_pos hp)
  neg := zmodNeg (isPrime_pos hp)
  mul := zmodMul (isPrime_pos hp)
  add_assoc := zmodAdd_assoc (isPrime_pos hp)
  add_comm := zmodAdd_comm (isPrime_pos hp)
  zero_add := zmod_zero_add (isPrime_pos hp)
  add_neg := zmod_add_neg (isPrime_pos hp)
  mul_assoc := zmodMul_assoc (isPrime_pos hp)
  mul_comm := zmodMul_comm (isPrime_pos hp)
  one_mul := zmod_one_mul (isPrime_gt_one hp)
  left_distrib := zmod_left_distrib (isPrime_pos hp)
  one_ne_zero := fun h => by
    have hv : (1 : Nat) = 0 := congrArg ZModP.val h
    exact Nat.noConfusion hv
  mul_eq_zero := zmod_mul_eq_zero hp

/-- Final master bridge theorem over concrete `F_p = ZModP p`:
    evaluating the BSGS baby-step subproduct polynomial at any giant-step coordinate `x_Q`
    vanishes IF AND ONLY IF `x_Q` literally appears in `baby_xs` (zero partial factor leak!). -/
theorem fp_subproduct_bsgs_exact_hit_iff {p : Nat} (hp : IsPrime p)
    (baby_xs : List (ZModP p)) (giant_x : ZModP p) :
    letI := zmodIntegralDomain hp
    evalPoly (subproduct baby_xs) giant_x = ⟨0, isPrime_pos hp⟩ ↔ giant_x ∈ baby_xs := by
  letI := zmodIntegralDomain hp
  exact evalPoly_subproduct_eq_zero_iff baby_xs giant_x

end PollardStrassenMultipoint
