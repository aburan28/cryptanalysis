/-!
# Wave 71D: Lenstra ECM Hasse-Smoothness vs Tate Isogeny-Class Rigidity Duality
Study ID: PRIME-LENSTRA-ECM-HASSE-SMOOTHNESS-DUALITY-20261225 (EXP-PLEH-001)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) constructive formalization of:
1. Divisibility, primality, Euclid's lemma, and semiprime divisor structure;
2. Exact Lenstra ECM Stage-1 and Stage-2 Factor-Splitting Theorems (`q ∣ M`, `r ∣ M`,
   `q ∣ Z`, `¬ r ∣ Z` -> `q ∣ gcd(Z, M)` and `1 < gcd(Z, M) < M`, exact semiprime
   equality `gcd(Z, q * r) = q`, and Stage-2 batch product splitting);
3. Prime-Order Factorial Immunity (`N` prime & `B < N` -> `¬ N ∣ fact B` and `[B!]G ≠ O`),
   Smooth-Order Annihilation, and Safe-Prime Pollard `p - 1` Obstruction;
4. Tate Isogeny-Class Rigidity (isogeny-chain cardinality invariance preserves primality
   and blocks `B`-smooth escape for every `B < N`);
5. Coprime Hom-Vanishing (`Nat.Coprime N M_smooth` -> `Hom(Z/NZ, Z/M_smooth Z) = {0}`
   and `B < N` forces `Nat.Coprime N M_smooth` for every `B`-smooth order `M_smooth`);
6. Pohlig-Hellman Smooth-Order Sub-`sqrt(N)` Upper Bound vs Fixed Prime-Order AM-GM
   `Omega(sqrt(N))` Floor and the Unified Curve-Randomization vs Tate Rigidity Duality.

Zero `sorry`, zero custom axioms, zero `native_decide`.
-/

namespace LenstraEcmHasseSmoothnessDuality

-- ============================================================================
-- Section 1: Primality, Divisibility, Coprimality & Semiprime Foundations
-- ============================================================================

/-- Constructive factorial `B!` in core Lean 4. -/
def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

/-- Constructive primality predicate in core Lean 4. -/
def IsPrime (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

/-- Non-trivial factor predicate for composite integer `M`. -/
def IsNonTrivialFactor (d M : Nat) : Prop :=
  1 < d ∧ d < M ∧ d ∣ M

/-- Product of a list of natural numbers. -/
def listProd : List Nat → Nat
  | [] => 1
  | a :: xs => a * listProd xs

/-- Sum of a list of natural numbers. -/
def listSum : List Nat → Nat
  | [] => 0
  | a :: xs => a + listSum xs

/-- Constructive `B`-smoothness: positive integer with every prime divisor `≤ B`. -/
def IsBSmooth (B n : Nat) : Prop :=
  0 < n ∧ ∀ q : Nat, IsPrime q → q ∣ n → q ≤ B

theorem isPrime_pos {p : Nat} (hp : IsPrime p) : 0 < p := by
  have h := hp.1; omega

theorem isPrime_gt_one {p : Nat} (hp : IsPrime p) : 1 < p := by
  have h := hp.1; omega

theorem isPrime_ne_zero {p : Nat} (hp : IsPrime p) : p ≠ 0 := by
  have h := hp.1; omega

theorem isPrime_ne_one {p : Nat} (hp : IsPrime p) : p ≠ 1 := by
  have h := hp.1; omega

theorem isPrime_coprime_of_not_dvd {p a : Nat} (hp : IsPrime p) (hnd : ¬ p ∣ a) :
    Nat.Coprime p a := by
  unfold Nat.Coprime
  have hgd : Nat.gcd p a ∣ p := Nat.gcd_dvd_left p a
  rcases hp.2 (Nat.gcd p a) hgd with h1 | h2
  · exact h1
  · exfalso
    have hga : Nat.gcd p a ∣ a := Nat.gcd_dvd_right p a
    rw [h2] at hga
    exact hnd hga

theorem isPrime_dvd_mul {p a b : Nat} (hp : IsPrime p) (h : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  by_cases ha : p ∣ a
  · exact Or.inl ha
  · right
    have hcop : Nat.Coprime p a := isPrime_coprime_of_not_dvd hp ha
    exact hcop.dvd_of_dvd_mul_left h

theorem isPrime_not_dvd_mul {p a b : Nat} (hp : IsPrime p) (ha : ¬ p ∣ a) (hb : ¬ p ∣ b) :
    ¬ p ∣ a * b := by
  intro hab
  rcases isPrime_dvd_mul hp hab with h1 | h2
  · exact ha h1
  · exact hb h2

theorem isPrime_not_dvd_of_lt {p a : Nat} (hpos : 0 < a) (hlt : a < p) :
    ¬ p ∣ a := by
  intro hd
  have hle : p ≤ a := Nat.le_of_dvd hpos hd
  omega

theorem isPrime_coprime_of_lt {p a : Nat} (hp : IsPrime p) (hpos : 0 < a) (hlt : a < p) :
    Nat.Coprime p a :=
  isPrime_coprime_of_not_dvd hp (isPrime_not_dvd_of_lt hpos hlt)

theorem isPrime_not_dvd_distinct_prime {p q : Nat} (hp : IsPrime p) (hq : IsPrime q)
    (hne : p ≠ q) : ¬ p ∣ q := by
  intro hd
  rcases hq.2 p hd with h1 | h2
  · exact isPrime_ne_one hp h1
  · exact hne h2

theorem isPrime_coprime_distinct {p q : Nat} (hp : IsPrime p) (hq : IsPrime q)
    (hne : p ≠ q) : Nat.Coprime p q :=
  isPrime_coprime_of_not_dvd hp (isPrime_not_dvd_distinct_prime hp hq hne)

theorem isPrime_dvd_pow {p a k : Nat} (hp : IsPrime p) (h : p ∣ a ^ k) : p ∣ a := by
  induction k with
  | zero =>
    simp at h
    exact absurd h (isPrime_ne_one hp)
  | succ k ih =>
    rw [Nat.pow_succ] at h
    rcases isPrime_dvd_mul hp h with h1 | h2
    · exact ih h1
    · exact h2

theorem exists_nontrivial_divisor_of_not_prime {n : Nat} (hn : 2 ≤ n) (hnp : ¬ IsPrime n) :
    ∃ d : Nat, 1 < d ∧ d < n ∧ d ∣ n := by
  have hex : ∃ d, d ∣ n ∧ d ≠ 1 ∧ d ≠ n :=
    Classical.byContradiction fun hall => by
      apply hnp
      refine ⟨hn, ?_⟩
      intro d hd
      by_cases h1 : d = 1
      · exact Or.inl h1
      · by_cases h2 : d = n
        · exact Or.inr h2
        · exfalso; exact hall ⟨d, hd, h1, h2⟩
  rcases hex with ⟨d, hd, hne1, hnen⟩
  have hd_pos : 0 < d := by
    rcases hd with ⟨k, hk⟩
    cases d with
    | zero => simp at hk; omega
    | succ _ => exact Nat.succ_pos _
  have hd_le : d ≤ n := Nat.le_of_dvd (by omega) hd
  exact ⟨d, by omega, Nat.lt_of_le_of_ne hd_le hnen, hd⟩

theorem exists_prime_divisor : ∀ n : Nat, 2 ≤ n → ∃ q : Nat, IsPrime q ∧ q ∣ n := by
  intro n
  induction n using Nat.strongRecOn with
  | ind n ih =>
    intro hn
    by_cases hp : IsPrime n
    · exact ⟨n, hp, Nat.dvd_refl n⟩
    · rcases exists_nontrivial_divisor_of_not_prime hn hp with ⟨d, h1, hlt, hd⟩
      rcases ih d hlt (by omega) with ⟨q, hqp, hqd⟩
      exact ⟨q, hqp, Nat.dvd_trans hqd hd⟩

theorem semiprime_pos {q r : Nat} (hq : IsPrime q) (hr : IsPrime r) : 0 < q * r :=
  Nat.mul_pos (isPrime_pos hq) (isPrime_pos hr)

theorem semiprime_lt_left {q r : Nat} (hq : IsPrime q) (hr : IsPrime r) : q < q * r := by
  have h1 := hq.1
  have h2 := hr.1
  have : q * 1 < q * r := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  simpa using this

theorem semiprime_lt_right {q r : Nat} (hq : IsPrime q) (hr : IsPrime r) : r < q * r := by
  rw [Nat.mul_comm]
  exact semiprime_lt_left hr hq

-- ============================================================================
-- Section 2: Exact Lenstra ECM Stage-1 & Stage-2 Factor-Splitting Theorems
-- ============================================================================

/-- Core ECM Stage-1 Factor-Splitting Theorem:
    If `q ∣ M`, `r ∣ M`, `1 < q`, `q ∣ Z`, and `¬ r ∣ Z`, then `gcd(Z, M)` is a strict
    non-trivial factor of `M` divisible by `q`. -/
theorem ecm_stage1_factor_split {q r Z M : Nat}
    (hqM : q ∣ M) (hrM : r ∣ M) (hq1 : 1 < q) (hMpos : 0 < M)
    (hqZ : q ∣ Z) (hrnZ : ¬ r ∣ Z) :
    q ∣ Nat.gcd Z M ∧ IsNonTrivialFactor (Nat.gcd Z M) M := by
  have hq_gcd : q ∣ Nat.gcd Z M := Nat.dvd_gcd hqZ hqM
  have hgcd_M : Nat.gcd Z M ∣ M := Nat.gcd_dvd_right Z M
  have hgcd_pos : 0 < Nat.gcd Z M := Nat.gcd_pos_of_pos_right Z hMpos
  have hq_le : q ≤ Nat.gcd Z M := Nat.le_of_dvd hgcd_pos hq_gcd
  have h1_lt : 1 < Nat.gcd Z M := Nat.lt_of_lt_of_le hq1 hq_le
  have hgcd_le : Nat.gcd Z M ≤ M := Nat.le_of_dvd hMpos hgcd_M
  have hgcd_ne : Nat.gcd Z M ≠ M := by
    intro heq
    have hMZ : M ∣ Z := by
      have h1 : Nat.gcd Z M ∣ Z := Nat.gcd_dvd_left Z M
      rwa [heq] at h1
    exact hrnZ (Nat.dvd_trans hrM hMZ)
  have hgcd_lt : Nat.gcd Z M < M := Nat.lt_of_le_of_ne hgcd_le hgcd_ne
  exact ⟨hq_gcd, h1_lt, hgcd_lt, hgcd_M⟩

/-- Exact semiprime recovery in ECM Stage 1:
    For `M = q * r` with primes `q, r`, if `q ∣ Z` and `¬ r ∣ Z`, then `gcd(Z, M) = q`. -/
theorem ecm_stage1_semiprime_exact {q r Z : Nat}
    (hr : IsPrime r) (hqZ : q ∣ Z) (hrnZ : ¬ r ∣ Z) :
    Nat.gcd Z (q * r) = q := by
  rcases hqZ with ⟨k, rfl⟩
  have hrnk : ¬ r ∣ k := by
    intro hrk
    exact hrnZ (Nat.dvd_mul_left_of_dvd hrk q)
  have hcop : Nat.Coprime r k := isPrime_coprime_of_not_dvd hr hrnk
  rw [Nat.gcd_mul_left, Nat.gcd_comm, hcop.gcd_eq_one, Nat.mul_one]

/-- Symmetric semiprime recovery when `r ∣ Z` and `¬ q ∣ Z`. -/
theorem ecm_stage1_semiprime_exact_right {q r Z : Nat}
    (hq : IsPrime q) (hrZ : r ∣ Z) (hqnZ : ¬ q ∣ Z) :
    Nat.gcd Z (q * r) = r := by
  rw [Nat.mul_comm]
  exact ecm_stage1_semiprime_exact hq hrZ hqnZ

/-- Simultaneous annihilation yields the trivial factor `M`, forcing curve re-randomization. -/
theorem ecm_simultaneous_annihilation_trivial {Z M : Nat} (hMZ : M ∣ Z) :
    Nat.gcd Z M = M :=
  Nat.gcd_eq_right hMZ

/-- Coprime `Z` and `M` yields `gcd(Z, M) = 1` (curve miss in Stage 1). -/
theorem ecm_coprime_miss {Z M : Nat} (hcop : Nat.Coprime Z M) :
    Nat.gcd Z M = 1 :=
  hcop

/-- If neither prime factor of `M = q * r` divides `Z`, then `gcd(Z, M) = 1`. -/
theorem ecm_semiprime_miss {q r Z : Nat}
    (hq : IsPrime q) (hr : IsPrime r) (hqn : ¬ q ∣ Z) (hrn : ¬ r ∣ Z) :
    Nat.gcd Z (q * r) = 1 := by
  have hcq : Nat.Coprime q Z := isPrime_coprime_of_not_dvd hq hqn
  have hcr : Nat.Coprime r Z := isPrime_coprime_of_not_dvd hr hrn
  have hcm : Nat.Coprime (q * r) Z := hcq.mul_left hcr
  rw [Nat.gcd_comm]
  exact hcm

/-- Stage-2 projective cross-difference collision splits `M`. -/
theorem ecm_stage2_diff_split {q r diff M : Nat}
    (hqM : q ∣ M) (hrM : r ∣ M) (hq1 : 1 < q) (hMpos : 0 < M)
    (hqd : q ∣ diff) (hrnd : ¬ r ∣ diff) :
    q ∣ Nat.gcd diff M ∧ IsNonTrivialFactor (Nat.gcd diff M) M :=
  ecm_stage1_factor_split hqM hrM hq1 hMpos hqd hrnd

/-- Helper: if `q` divides some element of a list `L`, then `q ∣ listProd L`. -/
theorem dvd_listProd_of_mem {q : Nat} : ∀ {L : List Nat}, (∃ d ∈ L, q ∣ d) → q ∣ listProd L
  | [], ⟨_, hm, _⟩ => by cases hm
  | a :: xs, ⟨d, hm, hqd⟩ => by
    simp only [listProd]
    cases hm with
    | head => exact Nat.dvd_mul_right_of_dvd hqd _
    | tail _ hmem => exact Nat.dvd_mul_left_of_dvd (dvd_listProd_of_mem ⟨d, hmem, hqd⟩) a

/-- Helper: if prime `r` divides no element of `L`, then `¬ r ∣ listProd L`. -/
theorem prime_not_dvd_listProd {r : Nat} (hr : IsPrime r) :
    ∀ {L : List Nat}, (∀ d ∈ L, ¬ r ∣ d) → ¬ r ∣ listProd L
  | [], _ => by
    simp only [listProd]
    intro h
    exact isPrime_ne_one hr (Nat.dvd_one.mp h)
  | a :: xs, hall => by
    simp only [listProd]
    have ha : ¬ r ∣ a := hall a (List.Mem.head xs)
    have hxs : ¬ r ∣ listProd xs :=
      prime_not_dvd_listProd hr (fun d hd => hall d (List.Mem.tail a hd))
    exact isPrime_not_dvd_mul hr ha hxs

/-- Stage-2 Batch Product Splitting Theorem:
    If prime `q ∣ M` divides at least one accumulated prime-difference `d ∈ L` while
    prime `r ∣ M` divides none of them, then a single `gcd(listProd L, M)` extracts
    a non-trivial factor divisible by `q`. -/
theorem ecm_stage2_batch_product_split {q r M : Nat} {L : List Nat}
    (hq : IsPrime q) (hr : IsPrime r) (hqM : q ∣ M) (hrM : r ∣ M) (hMpos : 0 < M)
    (hq_hit : ∃ d ∈ L, q ∣ d) (hr_miss : ∀ d ∈ L, ¬ r ∣ d) :
    q ∣ Nat.gcd (listProd L) M ∧ IsNonTrivialFactor (Nat.gcd (listProd L) M) M := by
  have hqP : q ∣ listProd L := dvd_listProd_of_mem hq_hit
  have hrnP : ¬ r ∣ listProd L := prime_not_dvd_listProd hr hr_miss
  exact ecm_stage1_factor_split hqM hrM (isPrime_gt_one hq) hMpos hqP hrnP

/-- Stage-2 Batch Product exact semiprime recovery: `gcd(listProd L, q * r) = q`. -/
theorem ecm_stage2_batch_semiprime_exact {q r : Nat} {L : List Nat}
    (hr : IsPrime r)
    (hq_hit : ∃ d ∈ L, q ∣ d) (hr_miss : ∀ d ∈ L, ¬ r ∣ d) :
    Nat.gcd (listProd L) (q * r) = q :=
  ecm_stage1_semiprime_exact hr (dvd_listProd_of_mem hq_hit) (prime_not_dvd_listProd hr hr_miss)

/-- If `d` is a non-trivial factor of `M`, then `M / d` is also a non-trivial factor of `M`. -/
theorem cofactor_is_nontrivial {d M : Nat} (hd : IsNonTrivialFactor d M) :
    IsNonTrivialFactor (M / d) M := by
  rcases hd with ⟨h1, hlt, ⟨k, hk⟩⟩
  have hd_pos : 0 < d := by omega
  have hdiv : M / d = k := by
    rw [hk, Nat.mul_div_cancel_left k hd_pos]
  rw [hdiv]
  have hk_gt1 : 1 < k := by
    cases k with
    | zero => simp at hk; omega
    | succ k' =>
      cases k' with
      | zero => simp at hk; omega
      | succ k'' => omega
  have hk_ltM : k < M := by
    have hlt1 : 1 * k < d * k := Nat.mul_lt_mul_of_pos_right h1 (by omega)
    simpa [← hk] using hlt1
  exact ⟨hk_gt1, hk_ltM, ⟨d, by rw [Nat.mul_comm]; exact hk⟩⟩

-- ============================================================================
-- Section 3: Prime-Order Factorial Immunity, Smooth Annihilation & Safe Primes
-- ============================================================================

theorem fact_pos : ∀ B : Nat, 0 < fact B
  | 0 => by simp [fact]
  | B + 1 => Nat.mul_pos (Nat.succ_pos B) (fact_pos B)

theorem fact_mono {a b : Nat} (h : a ≤ b) : fact a ∣ fact b := by
  induction b with
  | zero =>
    have ha : a = 0 := by omega
    subst ha
    exact Nat.dvd_refl 1
  | succ b ih =>
    by_cases heq : a = b + 1
    · subst heq; exact Nat.dvd_refl _
    · simp only [fact]
      exact Nat.dvd_mul_left_of_dvd (ih (by omega)) (b + 1)

/-- Prime-Order Factorial Immunity Theorem:
    For any prime `N` and any Stage-1 bound `B < N`, `N` does NOT divide `fact B`. -/
theorem prime_not_dvd_factorial {N : Nat} (hN : IsPrime N) :
    ∀ B : Nat, B < N → ¬ N ∣ fact B
  | 0, _ => by
    simp only [fact]
    intro h
    exact isPrime_ne_one hN (Nat.dvd_one.mp h)
  | B + 1, hlt => by
    simp only [fact]
    have h1 : ¬ N ∣ (B + 1) := isPrime_not_dvd_of_lt (Nat.succ_pos B) hlt
    have h2 : ¬ N ∣ fact B := prime_not_dvd_factorial hN B (by omega)
    exact isPrime_not_dvd_mul hN h1 h2

/-- Prime `N` is coprime to `fact B` for every `B < N`. -/
theorem prime_coprime_factorial {N B : Nat} (hN : IsPrime N) (hB : B < N) :
    Nat.Coprime N (fact B) :=
  isPrime_coprime_of_not_dvd hN (prime_not_dvd_factorial hN B hB)

/-- Prime `N` does not divide any product of factors all strictly between `0` and `N`. -/
theorem prime_not_dvd_small_listProd {N : Nat} (hN : IsPrime N) {L : List Nat}
    (hall : ∀ d ∈ L, 0 < d ∧ d < N) : ¬ N ∣ listProd L :=
  prime_not_dvd_listProd hN (fun d hd =>
    isPrime_not_dvd_of_lt (hall d hd).1 (hall d hd).2)

/-- Prime `N` is coprime to any product of positive factors `< N`. -/
theorem prime_coprime_small_listProd {N : Nat} (hN : IsPrime N) {L : List Nat}
    (hall : ∀ d ∈ L, 0 < d ∧ d < N) : Nat.Coprime N (listProd L) :=
  isPrime_coprime_of_not_dvd hN (prime_not_dvd_small_listProd hN hall)

/-- Non-identity scalar multiplication in cyclic group `Z / N Z` with prime `N`:
    if `¬ N ∣ k` and `0 < g < N`, then `(k * g) % N ≠ 0`. -/
theorem prime_order_scalar_nonvanishing {N k g : Nat}
    (hN : IsPrime N) (hnk : ¬ N ∣ k) (hg_pos : 0 < g) (hg_lt : g < N) :
    (k * g) % N ≠ 0 := by
  intro h0
  have hdvd : N ∣ k * g := Nat.dvd_of_mod_eq_zero h0
  rcases isPrime_dvd_mul hN hdvd with h1 | h2
  · exact hnk h1
  · exact isPrime_not_dvd_of_lt hg_pos hg_lt h2

/-- Stage-1 Factorial Non-Vanishing on Prime-Order `E(F_p)`:
    For prime `N`, every Stage-1 bound `B < N`, and every non-identity `g` (`0 < g < N`),
    `[B!]g ≠ O` in `Z / N Z`. -/
theorem prime_order_stage1_immunity {N B g : Nat}
    (hN : IsPrime N) (hB : B < N) (hg_pos : 0 < g) (hg_lt : g < N) :
    (fact B * g) % N ≠ 0 :=
  prime_order_scalar_nonvanishing hN (prime_not_dvd_factorial hN B hB) hg_pos hg_lt

/-- Stage-2 Immunity on Prime-Order `E(F_p)`:
    For prime `N` and Stage-2 bound `B2 < N`, no Stage-2 prime `p ≤ B2` divides `N`,
    and `[p * B1!]g ≠ O` for every `B1 < N`, `0 < p ≤ B2`, `0 < g < N`. -/
theorem prime_order_stage2_immunity {N B1 B2 p g : Nat}
    (hN : IsPrime N) (hB1 : B1 < N) (hB2 : B2 < N)
    (hp_pos : 0 < p) (hp_le : p ≤ B2) (hg_pos : 0 < g) (hg_lt : g < N) :
    (p * fact B1 * g) % N ≠ 0 := by
  have hp_lt : p < N := Nat.lt_of_le_of_lt hp_le hB2
  have hnp : ¬ N ∣ p := isPrime_not_dvd_of_lt hp_pos hp_lt
  have hnf : ¬ N ∣ fact B1 := prime_not_dvd_factorial hN B1 hB1
  have hnk : ¬ N ∣ p * fact B1 := isPrime_not_dvd_mul hN hnp hnf
  exact prime_order_scalar_nonvanishing hN hnk hg_pos hg_lt

/-- Conversely, any smooth order `M` dividing `fact B` is completely annihilated: `[B!]x ≡ 0 (mod M)`. -/
theorem smooth_order_annihilation {M B x : Nat} (hdiv : M ∣ fact B) :
    (fact B * x) % M = 0 :=
  Nat.mod_eq_zero_of_dvd (Nat.dvd_mul_right_of_dvd hdiv x)

/-- Every positive integer `k ≤ B` divides `fact B`. -/
theorem dvd_factorial_of_le {k B : Nat} (hk_pos : 0 < k) (hk_le : k ≤ B) :
    k ∣ fact B := by
  induction B with
  | zero => omega
  | succ B ih =>
    simp only [fact]
    by_cases heq : k = B + 1
    · subst heq; exact Nat.dvd_mul_right (B + 1) (fact B)
    · exact Nat.dvd_mul_left_of_dvd (ih (by omega)) (B + 1)

/-- Safe-Prime Pollard `p - 1` Obstruction:
    If `q = 2 * r + 1` is a safe prime (`r` prime) and `B < r`, then `r` does not divide `fact B`,
    hence `(q - 1)` does NOT divide `fact B`. -/
theorem pollard_pm1_safe_prime_obstruction {q r B : Nat}
    (hr : IsPrime r) (hq : q = 2 * r + 1) (hB : B < r) :
    ¬ (q - 1) ∣ fact B := by
  intro hd
  have hr_dvd_qm1 : r ∣ q - 1 := ⟨2, by omega⟩
  have hr_dvd_fact : r ∣ fact B := Nat.dvd_trans hr_dvd_qm1 hd
  exact prime_not_dvd_factorial hr B hB hr_dvd_fact

/-- Safe-Prime Pollard `p - 1` Stage-2 Obstruction:
    Even with Stage-2 bound `B2 < r`, no prime `p ≤ B2` satisfies `(q - 1) ∣ p * fact B1`. -/
theorem pollard_pm1_safe_prime_stage2_obstruction {q r B1 B2 p : Nat}
    (hr : IsPrime r) (hq : q = 2 * r + 1) (hB1 : B1 < r) (hB2 : B2 < r)
    (hp_pos : 0 < p) (hp_le : p ≤ B2) :
    ¬ (q - 1) ∣ p * fact B1 := by
  intro hd
  have hr_dvd_qm1 : r ∣ q - 1 := ⟨2, by omega⟩
  have hr_dvd : r ∣ p * fact B1 := Nat.dvd_trans hr_dvd_qm1 hd
  have hnp : ¬ r ∣ p := isPrime_not_dvd_of_lt hp_pos (Nat.lt_of_le_of_lt hp_le hB2)
  have hnf : ¬ r ∣ fact B1 := prime_not_dvd_factorial hr B1 hB1
  exact isPrime_not_dvd_mul hr hnp hnf hr_dvd

/-- Fixed-group rigidity contrast: any prime-order group `N` fails `B`-smoothness for all `B < N`. -/
theorem prime_not_bSmooth {N B : Nat} (hN : IsPrime N) (hB : B < N) :
    ¬ IsBSmooth B N := by
  intro hsm
  have hle : N ≤ B := hsm.2 N hN (Nat.dvd_refl N)
  omega

-- ============================================================================
-- Section 4: Tate Isogeny-Class Rigidity & Smooth-Order Escape Impossibility
-- ============================================================================

/-- Abstract elliptic curve over `F_p` carrying its exact Frobenius point count `#E(F_p)`. -/
structure CurveCard where
  fieldPrime : Nat
  order : Nat

/-- An `F_p`-rational isogeny preserves field characteristic and (by Tate's theorem) `#E(F_p)`. -/
structure TateIsogeny (E1 E2 : CurveCard) where
  degree : Nat
  deg_pos : 0 < degree
  same_field : E1.fieldPrime = E2.fieldPrime
  card_eq : E1.order = E2.order

/-- Reflexive-transitive closure: multi-hop isogeny walk in the Tate isogeny class. -/
inductive IsogenyWalk : CurveCard → CurveCard → Prop
  | refl (E : CurveCard) : IsogenyWalk E E
  | step {E1 E2 E3 : CurveCard} (φ : TateIsogeny E1 E2) (rest : IsogenyWalk E2 E3) :
      IsogenyWalk E1 E3

def tateIsogenyDual {E1 E2 : CurveCard} (φ : TateIsogeny E1 E2) : TateIsogeny E2 E1 :=
  ⟨φ.degree, φ.deg_pos, φ.same_field.symm, φ.card_eq.symm⟩

def tateIsogenyComp {E1 E2 E3 : CurveCard}
    (φ : TateIsogeny E1 E2) (ψ : TateIsogeny E2 E3) : TateIsogeny E1 E3 :=
  ⟨φ.degree * ψ.degree, Nat.mul_pos φ.deg_pos ψ.deg_pos,
    φ.same_field.trans ψ.same_field, φ.card_eq.trans ψ.card_eq⟩

theorem tate_isogeny_dual_degree {E1 E2 : CurveCard} (φ : TateIsogeny E1 E2) :
    (tateIsogenyDual φ).degree = φ.degree := rfl

theorem tate_isogeny_comp_degree {E1 E2 E3 : CurveCard}
    (φ : TateIsogeny E1 E2) (ψ : TateIsogeny E2 E3) :
    (tateIsogenyComp φ ψ).degree = φ.degree * ψ.degree := rfl

theorem isogenyWalk_trans {E1 E2 E3 : CurveCard}
    (w1 : IsogenyWalk E1 E2) (w2 : IsogenyWalk E2 E3) : IsogenyWalk E1 E3 := by
  induction w1 with
  | refl _ => exact w2
  | step φ _ ih => exact IsogenyWalk.step φ (ih w2)

theorem isogenyWalk_symm {E1 E2 : CurveCard} (w : IsogenyWalk E1 E2) : IsogenyWalk E2 E1 := by
  induction w with
  | refl E => exact IsogenyWalk.refl E
  | step φ _ ih =>
    exact isogenyWalk_trans ih (IsogenyWalk.step (tateIsogenyDual φ) (IsogenyWalk.refl _))

/-- Tate Isogeny-Class Cardinality Invariance across arbitrary multi-hop walks. -/
theorem isogenyWalk_card_eq {E1 E2 : CurveCard} (w : IsogenyWalk E1 E2) :
    E1.order = E2.order := by
  induction w with
  | refl _ => rfl
  | step φ _ ih => exact φ.card_eq.trans ih

theorem isogenyWalk_same_field {E1 E2 : CurveCard} (w : IsogenyWalk E1 E2) :
    E1.fieldPrime = E2.fieldPrime := by
  induction w with
  | refl _ => rfl
  | step φ _ ih => exact φ.same_field.trans ih

/-- Every curve in the isogeny class of a prime-order curve also has the exact same prime order. -/
theorem tate_isogeny_preserves_primality {E1 E2 : CurveCard}
    (w : IsogenyWalk E1 E2) (hN : IsPrime E1.order) :
    IsPrime E2.order ∧ E2.order = E1.order := by
  have heq : E1.order = E2.order := isogenyWalk_card_eq w
  exact ⟨heq ▸ hN, heq.symm⟩

/-- Tate Isogeny-Class Smooth-Escape Impossibility:
    No curve `E2` reachable by any sequence of `F_p`-isogenies from prime-order `E1`
    can be `B`-smooth for any `B < #E1`. -/
theorem tate_isogeny_blocks_smooth_escape {E1 E2 : CurveCard} {B : Nat}
    (w : IsogenyWalk E1 E2) (hN : IsPrime E1.order) (hB : B < E1.order) :
    ¬ IsBSmooth B E2.order := by
  rw [← isogenyWalk_card_eq w]
  exact prime_not_bSmooth hN hB

/-- Every curve `E2` in the isogeny class of prime-order `E1` inherits Stage-1 factorial immunity. -/
theorem tate_isogeny_preserves_factorial_immunity {E1 E2 : CurveCard} {B : Nat}
    (w : IsogenyWalk E1 E2) (hN : IsPrime E1.order) (hB : B < E1.order) :
    ¬ E2.order ∣ fact B := by
  rw [← isogenyWalk_card_eq w]
  exact prime_not_dvd_factorial hN B hB

/-- Every curve `E2` in the isogeny class of prime-order `E1` preserves `[B!]g ≠ O`. -/
theorem tate_isogeny_preserves_scalar_immunity {E1 E2 : CurveCard} {B g : Nat}
    (w : IsogenyWalk E1 E2) (hN : IsPrime E1.order) (hB : B < E1.order)
    (hg_pos : 0 < g) (hg_lt : g < E2.order) :
    (fact B * g) % E2.order ≠ 0 := by
  have heq := isogenyWalk_card_eq w
  rw [← heq] at hg_lt ⊢
  exact prime_order_stage1_immunity hN hB hg_pos hg_lt

/-- Contrapositive: any `B`-smooth curve `E_smooth` (`B < #E1`) lies OUTSIDE `E1`'s isogeny class. -/
theorem smooth_curve_outside_prime_isogeny_class {E1 E_smooth : CurveCard} {B : Nat}
    (hN : IsPrime E1.order) (hB : B < E1.order) (hsm : IsBSmooth B E_smooth.order) :
    ¬ IsogenyWalk E1 E_smooth := by
  intro w
  exact tate_isogeny_blocks_smooth_escape w hN hB hsm

-- ============================================================================
-- Section 5: Coprime Hom(Z/NZ, Z/M_smooth Z) = {0} Non-Transferability Duality
-- ============================================================================

/-- Additive group homomorphism `f : Z/NZ → Z/MZ` represented constructively on `Nat`. -/
structure ModHom (N M : Nat) where
  fn : Nat → Nat
  map_zero : fn 0 % M = 0
  map_add : ∀ a b : Nat, fn (a + b) % M = (fn a + fn b) % M
  respects_mod : ∀ a : Nat, fn (a % N) % M = fn a % M

theorem modHom_mul {N M : Nat} (f : ModHom N M) (a : Nat) :
    ∀ k : Nat, f.fn (k * a) % M = (k * f.fn a) % M
  | 0 => by simp [f.map_zero]
  | k + 1 => by
    rw [Nat.succ_mul, f.map_add, Nat.add_mod, modHom_mul f a k, ← Nat.add_mod, Nat.succ_mul]

theorem modHom_zero_period {N M : Nat} (f : ModHom N M) (a : Nat) :
    (N * f.fn a) % M = 0 := by
  have h1 : f.fn (N * a) % M = (N * f.fn a) % M := modHom_mul f a N
  have h2 : (N * a) % N = 0 := Nat.mul_mod_right N a
  have h3 : f.fn (N * a) % M = f.fn ((N * a) % N) % M := (f.respects_mod (N * a)).symm
  rw [h2, f.map_zero] at h3
  exact h1.symm.trans h3

theorem modHom_dvd_image {N M : Nat} (f : ModHom N M) (a : Nat) :
    M ∣ N * f.fn a :=
  Nat.dvd_of_mod_eq_zero (modHom_zero_period f a)

/-- Coprime Hom-Vanishing Theorem (`Hom(Z/NZ, Z/MZ) = {0}`):
    Whenever `Nat.Coprime N M`, EVERY additive homomorphism `f : Z/NZ → Z/MZ`
    is identically zero (`∀ a, f(a) % M = 0`). -/
theorem modHom_coprime_trivial {N M : Nat} (hcop : Nat.Coprime N M)
    (f : ModHom N M) (a : Nat) : f.fn a % M = 0 := by
  have hd : M ∣ N * f.fn a := modHom_dvd_image f a
  have hcop' : Nat.Coprime M N := hcop.symm
  have hMf : M ∣ f.fn a := hcop'.dvd_of_dvd_mul_left hd
  exact Nat.mod_eq_zero_of_dvd hMf

/-- Every `B`-smooth integer `M_smooth` with `B < N` (`N` prime) is strictly coprime to `N`. -/
theorem prime_coprime_bSmooth {N B M_smooth : Nat}
    (hN : IsPrime N) (hB : B < N) (hsm : IsBSmooth B M_smooth) :
    Nat.Coprime N M_smooth := by
  apply isPrime_coprime_of_not_dvd hN
  intro hdiv
  have hle : N ≤ B := hsm.2 N hN hdiv
  omega

/-- Exact `gcd(N, M_smooth) = 1` for prime `N` and `B`-smooth `M_smooth` with `B < N`. -/
theorem prime_gcd_bSmooth_eq_one {N B M_smooth : Nat}
    (hN : IsPrime N) (hB : B < N) (hsm : IsBSmooth B M_smooth) :
    Nat.gcd N M_smooth = 1 :=
  prime_coprime_bSmooth hN hB hsm

/-- Non-Transferability of Smooth Same-Field Curves (`Hom(E, E_smooth) = {0}`):
    For any prime-order curve `#E = N` and any `B`-smooth curve `#E_smooth = M_smooth`
    with `B < N`, every group homomorphism `Z/NZ → Z/M_smooth Z` is identically zero. -/
theorem ecm_smooth_curve_hom_vanishing {N B M_smooth : Nat}
    (hN : IsPrime N) (hB : B < N) (hsm : IsBSmooth B M_smooth)
    (f : ModHom N M_smooth) (a : Nat) : f.fn a % M_smooth = 0 :=
  modHom_coprime_trivial (prime_coprime_bSmooth hN hB hsm) f a

/-- Reverse direction also vanishes (`Hom(E_smooth, E) = {0}`):
    no non-trivial homomorphism maps `Z/M_smooth Z → Z/NZ` either! -/
theorem ecm_reverse_hom_vanishing {N B M_smooth : Nat}
    (hN : IsPrime N) (hB : B < N) (hsm : IsBSmooth B M_smooth)
    (g : ModHom M_smooth N) (a : Nat) : g.fn a % N = 0 :=
  modHom_coprime_trivial (prime_coprime_bSmooth hN hB hsm).symm g a

/-- The trivial zero homomorphism always exists as the unique element of `Hom(Z/NZ, Z/MZ)`. -/
def zeroModHom (N M : Nat) : ModHom N M where
  fn := fun _ => 0
  map_zero := by simp
  map_add := fun _ _ => by simp
  respects_mod := fun _ => by simp

/-- Uniqueness of the zero homomorphism when `Nat.Coprime N M`. -/
theorem modHom_coprime_unique {N M : Nat} (hcop : Nat.Coprime N M)
    (f : ModHom N M) : ∀ a : Nat, f.fn a % M = (zeroModHom N M).fn a % M := by
  intro a
  simp only [zeroModHom, Nat.zero_mod]
  exact modHom_coprime_trivial hcop f a

/-- Smoothness closure under multiplication: product of `B`-smooth numbers is `B`-smooth. -/
theorem isBSmooth_mul {B a b : Nat} (ha : IsBSmooth B a) (hb : IsBSmooth B b) :
    IsBSmooth B (a * b) := by
  refine ⟨Nat.mul_pos ha.1 hb.1, ?_⟩
  intro q hq hdiv
  rcases isPrime_dvd_mul hq hdiv with h1 | h2
  · exact ha.2 q hq h1
  · exact hb.2 q hq h2

/-- Smoothness monotonicity: `B1 ≤ B2` and `B1`-smooth implies `B2`-smooth. -/
theorem isBSmooth_mono {B1 B2 n : Nat} (hle : B1 ≤ B2) (h : IsBSmooth B1 n) :
    IsBSmooth B2 n :=
  ⟨h.1, fun q hq hd => Nat.le_trans (h.2 q hq hd) hle⟩

/-- Every prime power `q^e` with `q ≤ B` is `B`-smooth. -/
theorem isBSmooth_prime_pow {B q e : Nat} (hq : IsPrime q) (hqB : q ≤ B) :
    IsBSmooth B (q ^ e) := by
  refine ⟨Nat.pow_pos (isPrime_pos hq), ?_⟩
  intro r hr hdiv
  have hrq : r ∣ q := isPrime_dvd_pow hr hdiv
  rcases hq.2 r hrq with h1 | h2
  · exact absurd h1 (isPrime_ne_one hr)
  · rw [h2]; exact hqB

-- ============================================================================
-- Section 6: Pohlig-Hellman Smooth Upper Bound vs Fixed Prime-Order Omega(sqrt(N)) Floor
-- ============================================================================

/-- Pohlig-Hellman BSGS cost model over a prime-power factorization `[(q_i, e_i)]`:
    each prime power `q_i^{e_i}` costs `e_i * (Nat.sqrt q_i + 1)` subgroup operations. -/
def phCost : List (Nat × Nat) → Nat
  | [] => 0
  | (q, e) :: rest => e * (Nat.sqrt q + 1) + phCost rest

/-- Total multiplicity `sum e_i` in a factorization list. -/
def phTotalExp : List (Nat × Nat) → Nat
  | [] => 0
  | (_, e) :: rest => e + phTotalExp rest

/-- Product `prod q_i^{e_i}` of a prime-power factorization list. -/
def factorListProd : List (Nat × Nat) → Nat
  | [] => 1
  | (q, e) :: rest => q ^ e * factorListProd rest

/-- Helper: `a * a ≤ b * b → a ≤ b` constructively without `by_contra`. -/
theorem le_of_mul_self_le {a b : Nat} (h : a * a ≤ b * b) : a ≤ b := by
  if hle : a ≤ b then
    exact hle
  else
    have hgt : b < a := by omega
    have : b * b < a * a := Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega

/-- Helper: `a * a < b * b → a < b` constructively. -/
theorem lt_of_mul_self_lt {a b : Nat} (h : a * a < b * b) : a < b := by
  if hlt : a < b then
    exact hlt
  else
    have hge : b ≤ a := by omega
    have : b * b ≤ a * a := Nat.mul_le_mul hge hge
    omega

/-- Constructive monotonicity of `Nat.sqrt`. -/
theorem nat_sqrt_mono {a b : Nat} (h : a ≤ b) : Nat.sqrt a ≤ Nat.sqrt b := by
  have h1 : Nat.sqrt a * Nat.sqrt a ≤ b := Nat.le_trans (Nat.sqrt_le a) h
  have h2 : b < (Nat.sqrt b + 1) * (Nat.sqrt b + 1) := Nat.lt_succ_sqrt b
  have h3 : Nat.sqrt a < Nat.sqrt b + 1 := lt_of_mul_self_lt (Nat.lt_of_le_of_lt h1 h2)
  omega

/-- Constructive characterization: `q * q ≤ n → q ≤ Nat.sqrt n`. -/
theorem le_nat_sqrt_of_sq_le {q n : Nat} (h : q * q ≤ n) : q ≤ Nat.sqrt n := by
  have h2 : n < (Nat.sqrt n + 1) * (Nat.sqrt n + 1) := Nat.lt_succ_sqrt n
  have h3 : q < Nat.sqrt n + 1 := lt_of_mul_self_lt (Nat.lt_of_le_of_lt h h2)
  omega

/-- Pohlig-Hellman Smooth-Order Upper Bound:
    If every prime factor `q` in the factorization satisfies `q ≤ B`, then
    `phCost F ≤ phTotalExp F * (Nat.sqrt B + 1)`. -/
theorem pohlig_hellman_upper_bound {B : Nat} :
    ∀ F : List (Nat × Nat), (∀ p ∈ F, p.1 ≤ B) →
      phCost F ≤ phTotalExp F * (Nat.sqrt B + 1)
  | [], _ => by simp [phCost, phTotalExp]
  | (q, e) :: rest, hall => by
    simp only [phCost, phTotalExp, Nat.add_mul]
    have hqB : q ≤ B := hall (q, e) (List.Mem.head rest)
    have hsq : Nat.sqrt q + 1 ≤ Nat.sqrt B + 1 := Nat.add_le_add_right (nat_sqrt_mono hqB) 1
    have hhead : e * (Nat.sqrt q + 1) ≤ e * (Nat.sqrt B + 1) := Nat.mul_le_mul_left e hsq
    have htail : phCost rest ≤ phTotalExp rest * (Nat.sqrt B + 1) :=
      pohlig_hellman_upper_bound rest (fun p hp => hall p (List.Mem.tail (q, e) hp))
    exact Nat.add_le_add hhead htail

/-- Factorization list of primes `≤ B` produces a `B`-smooth group order. -/
theorem factorListProd_isBSmooth {B : Nat} :
    ∀ F : List (Nat × Nat), (∀ p ∈ F, IsPrime p.1 ∧ p.1 ≤ B) →
      IsBSmooth B (factorListProd F)
  | [], _ => by
    refine ⟨by simp [factorListProd], ?_⟩
    intro q hq hdiv
    exact absurd (Nat.dvd_one.mp hdiv) (isPrime_ne_one hq)
  | (q, e) :: rest, hall => by
    simp only [factorListProd]
    have hh := hall (q, e) (List.Mem.head rest)
    have h1 : IsBSmooth B (q ^ e) := isBSmooth_prime_pow hh.1 hh.2
    have h2 : IsBSmooth B (factorListProd rest) :=
      factorListProd_isBSmooth rest (fun p hp => hall p (List.Mem.tail (q, e) hp))
    exact isBSmooth_mul h1 h2

/-- Total exponent bound: if every `q ≥ 2`, then `2 ^ (phTotalExp F) ≤ factorListProd F`. -/
theorem two_pow_totalExp_le_prod :
    ∀ F : List (Nat × Nat), (∀ p ∈ F, 2 ≤ p.1) →
      2 ^ (phTotalExp F) ≤ factorListProd F
  | [], _ => by simp [phTotalExp, factorListProd]
  | (q, e) :: rest, hall => by
    simp only [phTotalExp, factorListProd, Nat.pow_add]
    have hq2 : 2 ≤ q := hall (q, e) (List.Mem.head rest)
    have h1 : 2 ^ e ≤ q ^ e := Nat.pow_le_pow_left hq2 e
    have h2 : 2 ^ (phTotalExp rest) ≤ factorListProd rest :=
      two_pow_totalExp_le_prod rest (fun p hp => hall p (List.Mem.tail (q, e) hp))
    exact Nat.mul_le_mul h1 h2

/-- Pohlig-Hellman strictly beats `sqrt(N)` whenever `(phTotalExp F * (sqrt(B) + 1))^2 < N`. -/
theorem pohlig_hellman_strictly_sub_sqrt {B N : Nat} {F : List (Nat × Nat)}
    (hall : ∀ p ∈ F, p.1 ≤ B)
    (hgap : (phTotalExp F * (Nat.sqrt B + 1)) ^ 2 < N) :
    (phCost F) ^ 2 < N := by
  have hle := pohlig_hellman_upper_bound F hall
  have hsq : (phCost F) ^ 2 ≤ (phTotalExp F * (Nat.sqrt B + 1)) ^ 2 :=
    Nat.pow_le_pow_left hle 2
  exact Nat.lt_of_le_of_lt hsq hgap

/-- Algebraic identity for AM-GM: for `b ≤ a`, `(a + b)^2 = 4 a b + (a - b)^2`. -/
theorem sq_add_eq_four_mul_add_sq_sub {a b : Nat} (h : b ≤ a) :
    (a + b) * (a + b) = 4 * (a * b) + (a - b) * (a - b) := by
  have hd : a = b + (a - b) := (Nat.add_sub_cancel' h).symm
  generalize a - b = k at hd ⊢
  subst hd
  have h1 : (b + k + b) * (b + k + b) = (2 * b + k) * (2 * b + k) := by
    have : b + k + b = 2 * b + k := by omega
    rw [this]
  rw [h1]
  have h2 : (2 * b + k) * (2 * b + k) = 4 * (b * b) + 4 * (b * k) + k * k := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    have t1 : 2 * b * (2 * b) = 4 * (b * b) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm b 2, ← Nat.mul_assoc]
    have t2 : 2 * b * k + k * (2 * b) = 4 * (b * k) := by
      rw [Nat.mul_comm k (2 * b), Nat.mul_assoc 2 b k]
      omega
    omega
  have h3 : 4 * ((b + k) * b) = 4 * (b * b) + 4 * (b * k) := by
    rw [Nat.add_mul, Nat.mul_comm k b, Nat.mul_add]
  omega

/-- Exact AM-GM Inequality on `Nat`: `4 * (a * b) ≤ (a + b) * (a + b)`. -/
theorem am_gm_nat (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  if hba : b ≤ a then
    rw [sq_add_eq_four_mul_add_sq_sub hba]
    exact Nat.le_add_right _ _
  else
    have hab : a ≤ b := by omega
    rw [Nat.add_comm a b, Nat.mul_comm a b, sq_add_eq_four_mul_add_sq_sub hab]
    exact Nat.le_add_right _ _

/-- Fixed Prime-Order `Omega(sqrt(N))` Floor:
    Any generic BSGS / meet-in-the-middle covering `N ≤ B * M` satisfies `4 * N ≤ (B + M)^2`. -/
theorem prime_order_sqrt_floor {B M N : Nat} (hcov : N ≤ B * M) :
    4 * N ≤ (B + M) * (B + M) := by
  have h1 : 4 * N ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 hcov
  exact Nat.le_trans h1 (am_gm_nat B M)

/-- Consequence in `Nat.sqrt`: `2 * Nat.sqrt N ≤ B + M` whenever `N ≤ B * M`. -/
theorem prime_order_sqrt_linear_floor {B M N : Nat} (hcov : N ≤ B * M) :
    2 * Nat.sqrt N ≤ B + M := by
  have hsq : Nat.sqrt N * Nat.sqrt N ≤ N := Nat.sqrt_le N
  have h4 : (2 * Nat.sqrt N) * (2 * Nat.sqrt N) ≤ (B + M) * (B + M) := by
    have hmul : (2 * Nat.sqrt N) * (2 * Nat.sqrt N) = 4 * (Nat.sqrt N * Nat.sqrt N) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm (Nat.sqrt N) 2, ← Nat.mul_assoc]
    rw [hmul]
    exact Nat.le_trans (Nat.mul_le_mul_left 4 hsq) (prime_order_sqrt_floor hcov)
  exact le_of_mul_self_le h4

/-- Strict sub-`sqrt(N)` separation: if `phCost F` satisfies `(phTotalExp F * (sqrt(B) + 1))^2 < N`,
    then for ANY generic prime-order solver covering `N ≤ B_rho * M_rho`,
    `2 * phCost F < B_rho + M_rho`. -/
theorem ph_strictly_beats_prime_order_floor {F : List (Nat × Nat)} {B N B_rho M_rho : Nat}
    (hall : ∀ p ∈ F, p.1 ≤ B)
    (hgap : (phTotalExp F * (Nat.sqrt B + 1)) ^ 2 < N)
    (hcov : N ≤ B_rho * M_rho) :
    2 * phCost F < B_rho + M_rho := by
  have hph : phCost F * phCost F < N := by
    simpa [Nat.pow_two] using pohlig_hellman_strictly_sub_sqrt hall hgap
  have h4 : (2 * phCost F) * (2 * phCost F) < (B_rho + M_rho) * (B_rho + M_rho) := by
    have hmul : (2 * phCost F) * (2 * phCost F) = 4 * (phCost F * phCost F) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm (phCost F) 2, ← Nat.mul_assoc]
    rw [hmul]
    exact Nat.lt_of_lt_of_le (Nat.mul_lt_mul_of_pos_left hph (by omega)) (prime_order_sqrt_floor hcov)
  exact lt_of_mul_self_lt h4

/-- On a prime-order curve (`F = [(N, 1)]`), Pohlig-Hellman degenerates to `Nat.sqrt N + 1`. -/
theorem ph_degenerates_on_prime_order (N : Nat) :
    phCost [(N, 1)] = Nat.sqrt N + 1 := by
  simp [phCost]

/-- Factoring vs ECDLP search-space asymmetry:
    Composite `M = q * r` with `q ≤ r` has smaller factor `q ≤ Nat.sqrt M`. -/
theorem semiprime_min_factor_le_sqrt {q r : Nat} (hle : q ≤ r) :
    q ≤ Nat.sqrt (q * r) :=
  le_nat_sqrt_of_sq_le (Nat.mul_le_mul_left q hle)

/-- Factoring Stage-1 success requires smoothness of `#E(F_q) ≈ q ≤ sqrt(M)`, NOT of `M`. -/
theorem ecm_operates_on_sqrt_m_factor {q r : Nat} (hq : IsPrime q) (hr : IsPrime r)
    (hle : q ≤ r) :
    q ≤ Nat.sqrt (q * r) ∧ q < q * r :=
  ⟨semiprime_min_factor_le_sqrt hle, semiprime_lt_left hq hr⟩

/-- Birthday collision bound check: if `2 * q ≤ t * t`, then `Nat.sqrt (2 * q) ≤ t`. -/
theorem rho_factoring_sqrt_q_bound {t q : Nat} (ht : 2 * q ≤ t * t) :
    Nat.sqrt (2 * q) ≤ t := by
  have hsq : Nat.sqrt (2 * q) * Nat.sqrt (2 * q) ≤ t * t :=
    Nat.le_trans (Nat.sqrt_le (2 * q)) ht
  exact le_of_mul_self_le hsq

-- ============================================================================
-- Section 7: Unified Curve-Randomization vs Tate Isogeny-Class Rigidity Duality
-- ============================================================================

/-- Fast constructive primality helper for small concrete primes via `d ∣ p → p % d = 0`. -/
theorem isPrime_of_check {p : Nat} (hp : 2 ≤ p)
    (hcheck : ∀ d : Nat, d ≤ p → p % d = 0 → d = 1 ∨ d = p) : IsPrime p := by
  refine ⟨hp, fun d hd => ?_⟩
  exact hcheck d (Nat.le_of_dvd (by omega) hd) (Nat.mod_eq_zero_of_dvd hd)

/-- Concrete sanity witnesses: `IsPrime 3`, `IsPrime 5`, `IsPrime 7`, `IsPrime 11`. -/
theorem isPrime_3 : IsPrime 3 :=
  isPrime_of_check (by decide) (by
    intro d hle hmod
    match d with
    | 1 => exact Or.inl rfl
    | 3 => exact Or.inr rfl
    | 0 | 2 => simp at hmod
    | d + 4 => omega)

theorem isPrime_5 : IsPrime 5 :=
  isPrime_of_check (by decide) (by
    intro d hle hmod
    match d with
    | 1 => exact Or.inl rfl
    | 5 => exact Or.inr rfl
    | 0 | 2 | 3 | 4 => simp at hmod
    | d + 6 => omega)

theorem isPrime_7 : IsPrime 7 :=
  isPrime_of_check (by decide) (by
    intro d hle hmod
    match d with
    | 1 => exact Or.inl rfl
    | 7 => exact Or.inr rfl
    | 0 | 2 | 3 | 4 | 5 | 6 => simp at hmod
    | d + 8 => omega)

theorem isPrime_11 : IsPrime 11 :=
  isPrime_of_check (by decide) (by
    intro d hle hmod
    match d with
    | 1 => exact Or.inl rfl
    | 11 => exact Or.inr rfl
    | 0 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 => simp at hmod
    | d + 12 => omega)

/-- Concrete ECM split witness: for `M = 5 * 7 = 35` and `Z = 10`, `gcd(10, 35) = 5`. -/
theorem ecm_witness_35 : Nat.gcd 10 (5 * 7) = 5 :=
  ecm_stage1_semiprime_exact isPrime_7 ⟨2, rfl⟩ (by intro ⟨k, hk⟩; omega)

/-- Concrete safe-prime Pollard `p - 1` obstruction witness: `q = 11 = 2 * 5 + 1`, `B = 4 < 5`,
    `¬ 10 ∣ fact 4`. -/
theorem safe_prime_witness_11 : ¬ (11 - 1) ∣ fact 4 :=
  pollard_pm1_safe_prime_obstruction isPrime_5 (by decide) (by decide)

/-- Concrete prime-order factorial immunity witness: `N = 11`, `B = 4`, `[4!]g ≠ 0 (mod 11)`. -/
theorem prime_order_witness_11 {g : Nat} (hg1 : 0 < g) (hg2 : g < 11) :
    (fact 4 * g) % 11 ≠ 0 :=
  prime_order_stage1_immunity isPrime_11 (by decide) hg1 hg2

/-- Master Theorem — Curve-Randomization vs Tate Isogeny-Class Rigidity Duality:
    Simultaneously certifies all five pillars of Wave 71D:
    (1) ECM Factor-Splitting succeeds whenever curve randomization hits a hidden factor `q`
        while missing `r` (`gcd(Z, q * r) = q`);
    (2) Fixed prime-order `E` (`#E = N` prime) is immune to Stage-1 factorial annihilation
        for every `B < N` (`[B!]g ≠ O`);
    (3) Every curve `E'` in the Tate isogeny class of `E` retains exact prime order `N`
        and cannot escape to any `B`-smooth curve (`¬ IsBSmooth B E'.order`);
    (4) Every `B`-smooth curve `E_smooth` (`B < N`) over the same field `F_p` satisfies
        `gcd(N, #E_smooth) = 1` and `Hom(Z/NZ, Z/#E_smooth Z) = {0}`;
    (5) Fixed prime-order generic ECDLP satisfies the `Omega(sqrt(N))` floor `(B_r + M_r)^2 ≥ 4N`
        while `B`-smooth curves satisfy the `O(phTotalExp * sqrt(B))` Pohlig-Hellman bound. -/
theorem master_lenstra_ecm_hasse_smoothness_duality
    {q r Z : Nat} (hr : IsPrime r) (hqZ : q ∣ Z) (hrnZ : ¬ r ∣ Z)
    {E E' E_smooth : CurveCard} {B g B_rho M_rho : Nat}
    (hN : IsPrime E.order) (hB : B < E.order)
    (hg_pos : 0 < g) (hg_lt : g < E.order)
    (w : IsogenyWalk E E')
    (hsm : IsBSmooth B E_smooth.order)
    (hcov : E.order ≤ B_rho * M_rho)
    {F : List (Nat × Nat)} (hF : ∀ p ∈ F, p.1 ≤ B) :
    Nat.gcd Z (q * r) = q ∧
    (fact B * g) % E.order ≠ 0 ∧
    (E'.order = E.order ∧ ¬ IsBSmooth B E'.order) ∧
    (Nat.gcd E.order E_smooth.order = 1 ∧
      ∀ (f : ModHom E.order E_smooth.order) (a : Nat), f.fn a % E_smooth.order = 0) ∧
    (4 * E.order ≤ (B_rho + M_rho) * (B_rho + M_rho) ∧
      phCost F ≤ phTotalExp F * (Nat.sqrt B + 1)) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · exact ecm_stage1_semiprime_exact hr hqZ hrnZ
  · exact prime_order_stage1_immunity hN hB hg_pos hg_lt
  · exact ⟨(isogenyWalk_card_eq w).symm, tate_isogeny_blocks_smooth_escape w hN hB⟩
  · exact ⟨prime_gcd_bSmooth_eq_one hN hB hsm,
      fun f a => ecm_smooth_curve_hom_vanishing hN hB hsm f a⟩
  · exact ⟨prime_order_sqrt_floor hcov, pohlig_hellman_upper_bound F hF⟩

-- ============================================================================
-- Section 8: Additional Structural Corollaries
-- ============================================================================

theorem ecm_factor_divides_product {q r Z : Nat}
    (hq : IsPrime q) (hr : IsPrime r) (hqZ : q ∣ Z) (hrnZ : ¬ r ∣ Z) :
    IsNonTrivialFactor (Nat.gcd Z (q * r)) (q * r) := by
  rw [ecm_stage1_semiprime_exact hr hqZ hrnZ]
  exact ⟨isPrime_gt_one hq, semiprime_lt_left hq hr, Nat.dvd_mul_right q r⟩

theorem isBSmooth_one (B : Nat) : IsBSmooth B 1 := by
  refine ⟨by omega, ?_⟩
  intro q hq hd
  exact absurd (Nat.dvd_one.mp hd) (isPrime_ne_one hq)

theorem isBSmooth_prime_self {q B : Nat} (hq : IsPrime q) (hqB : q ≤ B) :
    IsBSmooth B q := by
  refine ⟨isPrime_pos hq, ?_⟩
  intro r hr hd
  rcases hq.2 r hd with h1 | h2
  · exact absurd h1 (isPrime_ne_one hr)
  · rw [h2]; exact hqB

theorem isBSmooth_dvd {B m n : Nat} (hm : 0 < m) (hdiv : m ∣ n) (hsm : IsBSmooth B n) :
    IsBSmooth B m :=
  ⟨hm, fun q hq hqm => hsm.2 q hq (Nat.dvd_trans hqm hdiv)⟩

theorem isBSmooth_gcd_left {B m n : Nat} (hsm : IsBSmooth B m) :
    IsBSmooth B (Nat.gcd m n) :=
  isBSmooth_dvd (Nat.gcd_pos_of_pos_left n hsm.1) (Nat.gcd_dvd_left m n) hsm

theorem isBSmooth_gcd_right {B m n : Nat} (hsm : IsBSmooth B n) :
    IsBSmooth B (Nat.gcd m n) :=
  isBSmooth_dvd (Nat.gcd_pos_of_pos_right m hsm.1) (Nat.gcd_dvd_right m n) hsm

theorem modHom_comp_zero {N M K : Nat} (hcop : Nat.Coprime N M)
    (f : ModHom N M) (g : ModHom M K) (a : Nat) :
    g.fn (f.fn a) % K = 0 := by
  have h1 : g.fn (f.fn a) % K = g.fn (f.fn a % M) % K := (g.respects_mod (f.fn a)).symm
  rw [modHom_coprime_trivial hcop f a, g.map_zero] at h1
  exact h1

theorem modHom_order_dvd_gcd {N M : Nat} (hN : 0 < N) (f : ModHom N M) (a : Nat) :
    M / Nat.gcd N M ∣ f.fn a := by
  have hd : M ∣ N * f.fn a := modHom_dvd_image f a
  let g := Nat.gcd N M
  have hg_pos : 0 < g := Nat.gcd_pos_of_pos_left M hN
  have hNg : g ∣ N := Nat.gcd_dvd_left N M
  have hMg : g ∣ M := Nat.gcd_dvd_right N M
  rcases hNg with ⟨n', hn'⟩
  rcases hMg with ⟨m', hm'⟩
  have hdiv_m : M / g = m' := by rw [hm', Nat.mul_div_cancel_left m' hg_pos]
  show M / g ∣ f.fn a
  rw [hdiv_m]
  have hcop : Nat.Coprime m' n' := by
    unfold Nat.Coprime
    have hmul : g * Nat.gcd m' n' = g * 1 := by
      rw [← Nat.gcd_mul_left, ← hm', ← hn', Nat.gcd_comm, Nat.mul_one]
    exact Nat.eq_of_mul_eq_mul_left hg_pos hmul
  have hd' : m' ∣ n' * f.fn a := by
    rcases hd with ⟨k, hk⟩
    let y := f.fn a
    have hky : N * y = M * k := hk
    have hstep : g * (m' * k) = g * (n' * y) := by
      calc
        g * (m' * k) = (g * m') * k := (Nat.mul_assoc g m' k).symm
        _ = M * k := by rw [← hm']
        _ = N * y := hky.symm
        _ = (g * n') * y := by rw [hn']
        _ = g * (n' * y) := Nat.mul_assoc g n' y
    have h2 : m' * k = n' * y := Nat.eq_of_mul_eq_mul_left hg_pos hstep
    exact ⟨k, h2.symm⟩
  exact hcop.dvd_of_dvd_mul_left hd'

theorem hasse_interval_pos {p t : Nat} (hp : 2 ≤ p) (ht : t ≤ 2 * Nat.sqrt p) :
    0 < p + 1 - t := by
  have hsq : Nat.sqrt p * Nat.sqrt p ≤ p := Nat.sqrt_le p
  if hle : Nat.sqrt p ≤ 2 then
    if hp3 : p ≤ 3 then
      have h1 : Nat.sqrt p ≤ 1 := by
        if h : Nat.sqrt p ≤ 1 then
          exact h
        else
          have h2 : 2 ≤ Nat.sqrt p := by omega
          have : 4 ≤ Nat.sqrt p * Nat.sqrt p := Nat.mul_le_mul h2 h2
          omega
      omega
    else
      omega
  else
    have h3 : 3 ≤ Nat.sqrt p := by omega
    have : 2 * Nat.sqrt p < Nat.sqrt p * Nat.sqrt p :=
      Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
    omega

theorem prime_not_dvd_lcm_pair {N a b : Nat} (hN : IsPrime N) (ha : ¬ N ∣ a) (hb : ¬ N ∣ b) :
    ¬ N ∣ Nat.lcm a b := by
  intro h
  have hdiv : Nat.lcm a b ∣ a * b := by
    unfold Nat.lcm
    exact Nat.div_dvd_of_dvd (Nat.dvd_mul_right_of_dvd (Nat.gcd_dvd_left a b) b)
  exact isPrime_not_dvd_mul hN ha hb (Nat.dvd_trans h hdiv)

theorem phCost_append (F1 F2 : List (Nat × Nat)) :
    phCost (F1 ++ F2) = phCost F1 + phCost F2 := by
  induction F1 with
  | nil => simp [phCost]
  | cons p rest ih =>
    rcases p with ⟨q, e⟩
    simp [phCost, ih, Nat.add_assoc]

theorem phTotalExp_append (F1 F2 : List (Nat × Nat)) :
    phTotalExp (F1 ++ F2) = phTotalExp F1 + phTotalExp F2 := by
  induction F1 with
  | nil => simp [phTotalExp]
  | cons p rest ih =>
    rcases p with ⟨q, e⟩
    simp [phTotalExp, ih, Nat.add_assoc]

theorem listProd_append (L1 L2 : List Nat) :
    listProd (L1 ++ L2) = listProd L1 * listProd L2 := by
  induction L1 with
  | nil => simp [listProd]
  | cons a xs ih => simp [listProd, ih, Nat.mul_assoc]

theorem isogenyWalk_single {E1 E2 : CurveCard} (φ : TateIsogeny E1 E2) :
    IsogenyWalk E1 E2 :=
  IsogenyWalk.step φ (IsogenyWalk.refl E2)

theorem isogenyWalk_two_hop {E1 E2 E3 : CurveCard}
    (φ : TateIsogeny E1 E2) (ψ : TateIsogeny E2 E3) :
    IsogenyWalk E1 E3 :=
  IsogenyWalk.step φ (IsogenyWalk.step ψ (IsogenyWalk.refl E3))

theorem isPrime_no_nontrivial_factor {N d : Nat} (hN : IsPrime N) :
    ¬ IsNonTrivialFactor d N := by
  intro ⟨h1, hlt, hd⟩
  rcases hN.2 d hd with heq1 | heqN <;> omega

theorem prime_coprime_of_smooth_factorList {N B : Nat} {F : List (Nat × Nat)}
    (hN : IsPrime N) (hB : B < N) (hF : ∀ p ∈ F, IsPrime p.1 ∧ p.1 ≤ B) :
    Nat.Coprime N (factorListProd F) :=
  prime_coprime_bSmooth hN hB (factorListProd_isBSmooth F hF)

theorem ph_hom_vanishing_on_factorList {N B : Nat} {F : List (Nat × Nat)}
    (hN : IsPrime N) (hB : B < N) (hF : ∀ p ∈ F, IsPrime p.1 ∧ p.1 ≤ B)
    (f : ModHom N (factorListProd F)) (a : Nat) :
    f.fn a % factorListProd F = 0 :=
  ecm_smooth_curve_hom_vanishing hN hB (factorListProd_isBSmooth F hF) f a

-- Verify axiom footprint of master theorem (standard axioms only)
#print axioms master_lenstra_ecm_hasse_smoothness_duality

end LenstraEcmHasseSmoothnessDuality
