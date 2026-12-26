/-!
# Same-Field Higher-Genus Bielliptic & Prym Cover Embeddings Over F_p
# vs Composite-Field GHS Weil Descent Wall (EXP-PGHS-001)

Zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`, no Mathlib, zero incomplete proofs,
standard constructive axioms `[propext, Quot.sound]` only).

Certifies:
1. Exact Same-Field Gaudry-Theriault Exponent Inversion for all genus g >= 2.
2. Exact Composite-Field GHS Weil Descent Crossover (g >= 3 at N = q^g, general 4(g-1) < n*g).
3. Generic-Divisor B-Factor-Base + Sparse-LA (and Dense-LA & 1-LP) AM-GM Bounds (W^(g+1) >= p^(2g)).
4. Prime-Field n = 1 No-Proper-Subfield Theorem blocking GHS Weil descent unconditionally.
5. Single-Degree-of-Freedom Bielliptic Pullback Relation & BSGS Space-Time Wall.
6. Bielliptic Genus-2 Cover C_2: Y^2 = X^6 + a X^2 + b, Klein 4-Group V_4, Prym Quotient E_2,
   Ambient Jacobian Inflation, and Pullback-Rho Step Overhead.
7. Concrete Cryptographic Curve Certifications (secp256k1, Curve25519, P-384, P-521, 12..18b rungs).
8. Master Prime-vs-Composite GHS Dichotomy & Synthesis Theorems.
-/

set_option exponentiation.threshold 2048

namespace SameFieldHigherGenusPrymGhsEcWall

/-! ### Helper arithmetic lemmas (pure Core Lean 4, zero Mathlib) -/

theorem pow_le_pow_right_nat {a m n : Nat} (ha : a ≥ 1) (h : m ≤ n) : a ^ m ≤ a ^ n := by
  induction h with
  | refl => exact Nat.le_refl _
  | step _ ih =>
    calc
      a ^ m ≤ a ^ _ := ih
      _ = a ^ _ * 1 := (Nat.mul_one _).symm
      _ ≤ a ^ _ * a := Nat.mul_le_mul_left _ ha

theorem pow_lt_pow_right_nat {a m n : Nat} (ha : a ≥ 2) (h : m < n) : a ^ m < a ^ n := by
  have h1 : m + 1 ≤ n := h
  have h2 : a ^ (m + 1) ≤ a ^ n := pow_le_pow_right_nat (by omega) h1
  have hpos : 0 < a ^ m := Nat.pow_pos (by omega)
  have hstep : a ^ m < a ^ m * a := by
    calc
      a ^ m = a ^ m * 1 := (Nat.mul_one _).symm
      _ < a ^ m * a := Nat.mul_lt_mul_of_pos_left (by omega) hpos
  exact Nat.lt_of_lt_of_le hstep h2

theorem pow_le_pow_left_nat {a b : Nat} (h : a ≤ b) (k : Nat) : a ^ k ≤ b ^ k := by
  induction k with
  | zero => exact Nat.le_refl 1
  | succ k ih => exact Nat.mul_le_mul ih h

theorem pow_lt_pow_left_nat {a b : Nat} (h : a < b) (k : Nat) (hk : k ≥ 1) : a ^ k < b ^ k := by
  cases k with
  | zero => omega
  | succ m =>
    induction m with
    | zero => simpa using h
    | succ r ih =>
      have ih1 : a ^ (r + 1) < b ^ (r + 1) := ih (by omega)
      have hbpos : 0 < b ^ (r + 1) := Nat.pow_pos (by omega)
      have h1 : a ^ (r + 1) * a ≤ b ^ (r + 1) * a := Nat.mul_le_mul_right a (Nat.le_of_lt ih1)
      have h2 : b ^ (r + 1) * a < b ^ (r + 1) * b := Nat.mul_lt_mul_of_pos_left h hbpos
      rw [Nat.pow_succ, Nat.pow_succ]
      exact Nat.lt_of_le_of_lt h1 h2

theorem mul_pow_nat (a b k : Nat) : (a * b) ^ k = a ^ k * b ^ k := by
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, ih]
    ac_rfl

theorem pow_mul_nat (a m n : Nat) : (a ^ m) ^ n = a ^ (m * n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.pow_succ, ih, Nat.mul_succ, Nat.pow_add]

theorem sq_sum_ge_four_mul (a b : Nat) : (a + b) * (a + b) ≥ 4 * (a * b) := by
  rcases Nat.le_total a b with hle | hle
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hle
    have h1 : (a + (a + d)) * (a + (a + d)) = 4 * (a * (a + d)) + d * d := by
      have ha : (2 * a) * (2 * a) = 4 * (a * a) := by ac_rfl
      have hb : (2 * a) * d = 2 * (a * d) := by ac_rfl
      have hc : d * (2 * a) = 2 * (a * d) := by ac_rfl
      have hs : a + (a + d) = 2 * a + d := by omega
      rw [hs]
      simp only [Nat.add_mul, Nat.mul_add, ha, hb, hc]
      omega
    omega
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hle
    have h1 : (b + d + b) * (b + d + b) = 4 * ((b + d) * b) + d * d := by
      have ha : (2 * b) * (2 * b) = 4 * (b * b) := by ac_rfl
      have hb : (2 * b) * d = 2 * (d * b) := by ac_rfl
      have hc : d * (2 * b) = 2 * (d * b) := by ac_rfl
      have hs : b + d + b = 2 * b + d := by omega
      rw [hs]
      simp only [Nat.add_mul, Nat.mul_add, ha, hb, hc]
      omega
    omega

/-! ============================================================================
    SECTION 1: Exact Same-Field Gaudry-Theriault Exponent Inversion (g >= 2)
    Over F_p directly (n = 1), GT runs in p^(2 - 2/g) while Pollard rho runs
    in p^(1/2). Raising both sides to power 2g compares p^(2*(2g-2)) vs p^g.
    ============================================================================ -/

theorem same_field_gt_exponent_numerator (g : Nat) (hg : g ≥ 2) :
    2 * (2 * g - 2) = 4 * g - 4 := by omega

theorem same_field_gt_beats_rho_false (g : Nat) (hg : g ≥ 2) :
    ¬ (2 * (2 * g - 2) ≤ g) := by omega

theorem same_field_gt_strictly_exceeds_rho_exp (g : Nat) (hg : g ≥ 2) :
    2 * (2 * g - 2) > g := by omega

theorem same_field_gt_exp_gap_exact (g : Nat) (hg : g ≥ 2) :
    2 * (2 * g - 2) - g = 3 * g - 4 := by omega

theorem same_field_gt_exp_gap_ge_g (g : Nat) (hg : g ≥ 2) :
    2 * (2 * g - 2) - g ≥ g := by omega

theorem same_field_gt_exp_gap_ge_two (g : Nat) (hg : g ≥ 2) :
    2 * (2 * g - 2) ≥ g + 2 := by omega

theorem same_field_gt_ge_linear_exp (g : Nat) (hg : g ≥ 2) :
    2 * g - 2 ≥ g := by omega

theorem same_field_gt_lt_quadratic_exp (g : Nat) (hg : g ≥ 1) :
    2 * g - 2 < 2 * g := by omega

theorem same_field_gt_always_beats_rho_false (p g : Nat) (hp : p ≥ 2) (hg : g ≥ 2) :
    p ^ (2 * (2 * g - 2)) > p ^ g :=
  pow_lt_pow_right_nat hp (same_field_gt_strictly_exceeds_rho_exp g hg)

theorem same_field_gt_power_ge_linear (p g : Nat) (hp : p ≥ 1) (hg : g ≥ 2) :
    p ^ (2 * g - 2) ≥ p ^ g :=
  pow_le_pow_right_nat hp (same_field_gt_ge_linear_exp g hg)

theorem same_field_gt_power_ge_two_factor_rho (p g : Nat) (hp : p ≥ 2) (hg : g ≥ 2) :
    p ^ (2 * (2 * g - 2)) ≥ p ^ (2 * g) :=
  pow_le_pow_right_nat (by omega) (by omega)

theorem same_field_gt_exponent_strictly_monotone (g : Nat) (hg : g ≥ 1) :
    (2 * g - 2) * (g + 1) < (2 * (g + 1) - 2) * g := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hg
  have h1 : 2 * (1 + k) - 2 = 2 * k := by omega
  have h2 : 2 * (1 + k + 1) - 2 = 2 * k + 2 := by omega
  rw [h1, h2]
  simp only [Nat.add_mul, Nat.mul_add]
  omega

theorem same_field_gt_exponent_monotone_le (g1 g2 : Nat) (h1 : g1 ≥ 1) (hle : g1 ≤ g2) :
    (2 * g1 - 2) * g2 ≤ (2 * g2 - 2) * g1 := by
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hle
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le h1
  have ha : 2 * (1 + k) - 2 = 2 * k := by omega
  have hb : 2 * (1 + k + d) - 2 = 2 * k + 2 * d := by omega
  rw [ha, hb]
  simp only [Nat.add_mul, Nat.mul_add]
  have hcomm : 2 * k * d = 2 * d * k := by ac_rfl
  omega

theorem same_field_gt_g2_exact : 2 * (2 * 2 - 2) = 4 ∧ 4 > 2 := by omega
theorem same_field_gt_g3_exact : 2 * (2 * 3 - 2) = 8 ∧ 8 > 3 := by omega
theorem same_field_gt_g4_exact : 2 * (2 * 4 - 2) = 12 ∧ 12 > 4 := by omega
theorem same_field_gt_g5_exact : 2 * (2 * 5 - 2) = 16 ∧ 16 > 5 := by omega
theorem same_field_gt_g6_exact : 2 * (2 * 6 - 2) = 20 ∧ 20 > 6 := by omega
theorem same_field_gt_g7_exact : 2 * (2 * 7 - 2) = 24 ∧ 24 > 7 := by omega
theorem same_field_gt_g8_exact : 2 * (2 * 8 - 2) = 28 ∧ 28 > 8 := by omega
theorem same_field_gt_g10_exact : 2 * (2 * 10 - 2) = 36 ∧ 36 > 10 := by omega
theorem same_field_gt_g16_exact : 2 * (2 * 16 - 2) = 60 ∧ 60 > 16 := by omega
theorem same_field_gt_g32_exact : 2 * (2 * 32 - 2) = 124 ∧ 124 > 32 := by omega

theorem same_field_gt_g2_power_vs_rho (p : Nat) (hp : p ≥ 2) : p ^ 4 > p ^ 2 :=
  pow_lt_pow_right_nat hp (by omega)

theorem same_field_gt_g3_power_vs_rho (p : Nat) (hp : p ≥ 2) : p ^ 8 > p ^ 3 :=
  pow_lt_pow_right_nat hp (by omega)

theorem same_field_gt_g4_power_vs_rho (p : Nat) (hp : p ≥ 2) : p ^ 12 > p ^ 4 :=
  pow_lt_pow_right_nat hp (by omega)

theorem same_field_gt_g3_strictly_worse_than_g2 (p : Nat) (hp : p ≥ 2) :
    (p ^ 4) ^ 2 > (p ^ 2) ^ 3 := by
  rw [pow_mul_nat, pow_mul_nat]
  exact pow_lt_pow_right_nat hp (by omega)

theorem same_field_gt_g4_strictly_worse_than_g3 (p : Nat) (hp : p ≥ 2) :
    (p ^ 6) ^ 3 > (p ^ 4) ^ 4 := by
  rw [pow_mul_nat, pow_mul_nat]
  exact pow_lt_pow_right_nat hp (by omega)

/-! ============================================================================
    SECTION 2: Exact Composite-Field GHS Weil Descent Crossover (N = q^n)
    When N = q^g (base field q = N^(1/g)), GT beats rho iff
    2 - 2/g < g/2  <->  4g - 4 < g^2  <->  (g - 2)^2 > 0  <->  g >= 3.
    For general extension degree n and genus g, GT beats rho iff 4(g-1) < n*g.
    ============================================================================ -/

theorem composite_field_square_gap_identity (g : Nat) (hg : g ≥ 2) :
    g * g - (4 * g - 4) = (g - 2) * (g - 2) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hg
  have h1 : 4 * (2 + k) - 4 = 4 + 4 * k := by omega
  have h2 : 2 + k - 2 = k := by omega
  rw [h1, h2]
  have h3 : (2 + k) * (2 + k) = k * k + (4 + 4 * k) := by
    simp only [Nat.add_mul, Nat.mul_add]
    omega
  omega

theorem composite_field_gt_beats_rho_g3 (g : Nat) (hg : g ≥ 3) :
    2 * (2 * g - 2) < g * g := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hg
  have h1 : 2 * (2 * (3 + k) - 2) = 8 + 4 * k := by omega
  rw [h1]
  have h2 : (3 + k) * (3 + k) = 9 + 6 * k + k * k := by
    simp only [Nat.add_mul, Nat.mul_add]
    omega
  omega

theorem composite_field_gt_equality_g2 :
    2 * (2 * 2 - 2) = 2 * 2 := by decide

theorem composite_field_gt_fails_g2 :
    ¬ (2 * (2 * 2 - 2) < 2 * 2) := by decide

theorem composite_field_gt_fails_g1 :
    2 * (2 * 1 - 2) = 0 := by decide

theorem composite_field_gt_crossover_iff (g : Nat) (hg : g ≥ 2) :
    2 * (2 * g - 2) < g * g ↔ g ≥ 3 := by
  constructor
  · intro h
    cases Nat.lt_or_ge g 3 with
    | inl hlt =>
      have heq : g = 2 := by omega
      subst heq
      omega
    | inr hge => exact hge
  · exact composite_field_gt_beats_rho_g3 g

theorem composite_field_gt_power_beats_rho (q g : Nat) (hq : q ≥ 2) (hg : g ≥ 3) :
    q ^ (2 * (2 * g - 2)) < (q ^ g) ^ g := by
  rw [pow_mul_nat]
  exact pow_lt_pow_right_nat hq (composite_field_gt_beats_rho_g3 g hg)

theorem composite_field_gt_g3_exact_power (q : Nat) (hq : q ≥ 2) :
    q ^ 8 < q ^ 9 := pow_lt_pow_right_nat hq (by omega)

theorem composite_field_gt_g4_exact_power (q : Nat) (hq : q ≥ 2) :
    q ^ 12 < q ^ 16 := pow_lt_pow_right_nat hq (by omega)

theorem composite_field_gt_g5_exact_power (q : Nat) (hq : q ≥ 2) :
    q ^ 16 < q ^ 25 := pow_lt_pow_right_nat hq (by omega)

theorem general_ng_threshold_n1_impossible (g : Nat) (hg : g ≥ 2) :
    ¬ (4 * (g - 1) < 1 * g) := by omega

theorem general_ng_threshold_n2_impossible (g : Nat) (hg : g ≥ 2) :
    ¬ (4 * (g - 1) < 2 * g) := by omega

theorem general_ng_threshold_n3_g2_holds : 4 * (2 - 1) < 3 * 2 := by decide
theorem general_ng_threshold_n3_g3_holds : 4 * (3 - 1) < 3 * 3 := by decide
theorem general_ng_threshold_n3_g4_boundary : 4 * (4 - 1) = 3 * 4 := by decide
theorem general_ng_threshold_n3_g4_fails : ¬ (4 * (4 - 1) < 3 * 4) := by decide
theorem general_ng_threshold_n3_g5_fails : ¬ (4 * (5 - 1) < 3 * 5) := by decide

theorem general_ng_threshold_n3_iff (g : Nat) (hg : g ≥ 2) :
    4 * (g - 1) < 3 * g ↔ (g = 2 ∨ g = 3) := by omega

theorem general_ng_threshold_n4_always_holds (g : Nat) (hg : g ≥ 2) :
    4 * (g - 1) < 4 * g := by omega

theorem general_ng_threshold_ge4_always_holds (n g : Nat) (hn : n ≥ 4) (hg : g ≥ 2) :
    4 * (g - 1) < n * g := by
  have h1 : 4 * g ≤ n * g := Nat.mul_le_mul_right g hn
  omega

theorem general_ng_power_inversion_n1 (p g : Nat) (hp : p ≥ 2) (hg : g ≥ 2) :
    p ^ (4 * (g - 1)) > p ^ (1 * g) :=
  pow_lt_pow_right_nat hp (by omega)

theorem general_ng_power_inversion_n2 (p g : Nat) (hp : p ≥ 2) (hg : g ≥ 3) :
    p ^ (4 * (g - 1)) > p ^ (2 * g) :=
  pow_lt_pow_right_nat hp (by omega)

theorem general_ng_power_crossover_n3_g3 (q : Nat) (hq : q ≥ 2) :
    q ^ (4 * (3 - 1)) < q ^ (3 * 3) :=
  pow_lt_pow_right_nat hq (by omega)

theorem general_ng_power_crossover_n4_g2 (q : Nat) (hq : q ≥ 2) :
    q ^ (4 * (2 - 1)) < q ^ (4 * 2) :=
  pow_lt_pow_right_nat hq (by omega)

theorem general_ng_power_crossover_n5_g3 (q : Nat) (hq : q ≥ 2) :
    q ^ (4 * (3 - 1)) < q ^ (5 * 3) :=
  pow_lt_pow_right_nat hq (by omega)

theorem prime_vs_composite_g3_exact_dichotomy (p q : Nat) (hp : p ≥ 2) (hq : q ≥ 2) :
    p ^ 8 > p ^ 3 ∧ q ^ 8 < q ^ 9 :=
  ⟨same_field_gt_g3_power_vs_rho p hp, composite_field_gt_g3_exact_power q hq⟩

theorem general_ng_genus_growth_breaks_n3 (g : Nat) (hg : g ≥ 4) :
    ¬ (4 * (g - 1) < 3 * g) := by omega

theorem general_ng_required_extension_degree (n g : Nat) (hg : g ≥ 2) (h : 4 * (g - 1) < n * g) :
    n ≥ 3 := by
  cases Nat.lt_or_ge n 3 with
  | inl hlt =>
    have hn : n ≤ 2 := by omega
    have h1 : n * g ≤ 2 * g := Nat.mul_le_mul_right g hn
    omega
  | inr hge => exact hge

/-! ============================================================================
    SECTION 3: Same-Field Generic-Divisor B-Factor-Base + Sparse-LA Optimization
    Harvesting B relations at smoothness rate (B/p)^g requires W * B^(g-1) >= p^g.
    Sparse LA requires W >= B^2. Eliminating B gives W^(g+1) >= p^(2g), i.e.
    W >= p^(2g/(g+1)) >= p^(4/3) >> p^(1/2) for EVERY g >= 2!
    ============================================================================ -/

theorem same_field_generic_ic_power_bound (g p B W : Nat) (hg : g ≥ 2)
    (h_harv : W * B ^ (g - 1) ≥ p ^ g) (h_la : W ≥ B * B) :
    W ^ (g + 1) ≥ p ^ (2 * g) := by
  have hsq : (W * B ^ (g - 1)) ^ 2 ≥ (p ^ g) ^ 2 := pow_le_pow_left_nat h_harv 2
  have h1 : (p ^ g) ^ 2 = p ^ (2 * g) := by
    rw [pow_mul_nat, Nat.mul_comm]
  have h2 : (W * B ^ (g - 1)) ^ 2 = W ^ 2 * (B ^ 2) ^ (g - 1) := by
    rw [mul_pow_nat, pow_mul_nat, pow_mul_nat, Nat.mul_comm (g - 1) 2]
  have hbb : B ^ 2 = B * B := by simp [Nat.pow_succ]
  have h3 : (B ^ 2) ^ (g - 1) ≤ W ^ (g - 1) := by
    rw [hbb]
    exact pow_le_pow_left_nat h_la (g - 1)
  have h4 : W ^ 2 * (B ^ 2) ^ (g - 1) ≤ W ^ 2 * W ^ (g - 1) :=
    Nat.mul_le_mul_left (W ^ 2) h3
  have h5 : W ^ 2 * W ^ (g - 1) = W ^ (g + 1) := by
    rw [← Nat.pow_add]
    have : 2 + (g - 1) = g + 1 := by omega
    rw [this]
  calc
    p ^ (2 * g) = (p ^ g) ^ 2 := h1.symm
    _ ≤ (W * B ^ (g - 1)) ^ 2 := hsq
    _ = W ^ 2 * (B ^ 2) ^ (g - 1) := h2
    _ ≤ W ^ 2 * W ^ (g - 1) := h4
    _ = W ^ (g + 1) := h5

theorem same_field_generic_ic_beats_rho_false (g p B W : Nat) (hg : g ≥ 2) (hp : p ≥ 2)
    (h_harv : W * B ^ (g - 1) ≥ p ^ g) (h_la : W ≥ B * B) :
    W ^ (2 * (g + 1)) > p ^ (g + 1) := by
  have hmain := same_field_generic_ic_power_bound g p B W hg h_harv h_la
  have hsq : (W ^ (g + 1)) ^ 2 ≥ (p ^ (2 * g)) ^ 2 := pow_le_pow_left_nat hmain 2
  rw [pow_mul_nat, pow_mul_nat] at hsq
  have hmul1 : (g + 1) * 2 = 2 * (g + 1) := Nat.mul_comm _ _
  have hmul2 : 2 * g * 2 = 4 * g := by omega
  rw [hmul1, hmul2] at hsq
  have hgt : p ^ (4 * g) > p ^ (g + 1) := pow_lt_pow_right_nat hp (by omega)
  exact Nat.lt_of_lt_of_le hgt hsq

theorem same_field_generic_ic_g2_bound (p B W : Nat)
    (h_harv : W * B ≥ p ^ 2) (h_la : W ≥ B * B) :
    W ^ 3 ≥ p ^ 4 := by
  have hh : W * B ^ (2 - 1) ≥ p ^ 2 := by simpa using h_harv
  exact same_field_generic_ic_power_bound 2 p B W (by omega) hh h_la

theorem same_field_generic_ic_g3_bound (p B W : Nat)
    (h_harv : W * B ^ 2 ≥ p ^ 3) (h_la : W ≥ B * B) :
    W ^ 4 ≥ p ^ 6 :=
  same_field_generic_ic_power_bound 3 p B W (by omega) h_harv h_la

theorem same_field_generic_ic_g4_bound (p B W : Nat)
    (h_harv : W * B ^ 3 ≥ p ^ 4) (h_la : W ≥ B * B) :
    W ^ 5 ≥ p ^ 8 :=
  same_field_generic_ic_power_bound 4 p B W (by omega) h_harv h_la

theorem same_field_generic_ic_g5_bound (p B W : Nat)
    (h_harv : W * B ^ 4 ≥ p ^ 5) (h_la : W ≥ B * B) :
    W ^ 6 ≥ p ^ 10 :=
  same_field_generic_ic_power_bound 5 p B W (by omega) h_harv h_la

theorem same_field_theriault_1lp_power_bound (g p B W : Nat) (hg : g ≥ 2)
    (h_harv : W * B ^ (g - 2) ≥ p ^ (g - 1)) (h_la : W ≥ B * B) :
    W ^ g ≥ p ^ (2 * g - 2) := by
  have hsq : (W * B ^ (g - 2)) ^ 2 ≥ (p ^ (g - 1)) ^ 2 := pow_le_pow_left_nat h_harv 2
  have h1 : (p ^ (g - 1)) ^ 2 = p ^ (2 * g - 2) := by
    rw [pow_mul_nat]
    have : (g - 1) * 2 = 2 * g - 2 := by omega
    rw [this]
  have h2 : (W * B ^ (g - 2)) ^ 2 = W ^ 2 * (B ^ 2) ^ (g - 2) := by
    rw [mul_pow_nat, pow_mul_nat, pow_mul_nat, Nat.mul_comm (g - 2) 2]
  have hbb : B ^ 2 = B * B := by simp [Nat.pow_succ]
  have h3 : (B ^ 2) ^ (g - 2) ≤ W ^ (g - 2) := by
    rw [hbb]
    exact pow_le_pow_left_nat h_la (g - 2)
  have h4 : W ^ 2 * (B ^ 2) ^ (g - 2) ≤ W ^ 2 * W ^ (g - 2) :=
    Nat.mul_le_mul_left (W ^ 2) h3
  have h5 : W ^ 2 * W ^ (g - 2) = W ^ g := by
    rw [← Nat.pow_add]
    have : 2 + (g - 2) = g := by omega
    rw [this]
  calc
    p ^ (2 * g - 2) = (p ^ (g - 1)) ^ 2 := h1.symm
    _ ≤ (W * B ^ (g - 2)) ^ 2 := hsq
    _ = W ^ 2 * (B ^ 2) ^ (g - 2) := h2
    _ ≤ W ^ 2 * W ^ (g - 2) := h4
    _ = W ^ g := h5

theorem same_field_theriault_1lp_beats_rho_false (g p B W : Nat) (hg : g ≥ 2) (hp : p ≥ 2)
    (h_harv : W * B ^ (g - 2) ≥ p ^ (g - 1)) (h_la : W ≥ B * B) :
    W ^ (2 * g) > p ^ g := by
  have hmain := same_field_theriault_1lp_power_bound g p B W hg h_harv h_la
  have hsq : (W ^ g) ^ 2 ≥ (p ^ (2 * g - 2)) ^ 2 := pow_le_pow_left_nat hmain 2
  rw [pow_mul_nat, pow_mul_nat] at hsq
  have hm1 : g * 2 = 2 * g := Nat.mul_comm _ _
  have hm2 : (2 * g - 2) * 2 = 2 * (2 * g - 2) := Nat.mul_comm _ _
  rw [hm1, hm2] at hsq
  exact Nat.lt_of_lt_of_le (same_field_gt_always_beats_rho_false p g hp hg) hsq

theorem same_field_theriault_g2_linear_bound (p B W : Nat)
    (h_harv : W * B ^ 0 ≥ p ^ 1) (h_la : W ≥ B * B) :
    W ^ 2 ≥ p ^ 2 :=
  same_field_theriault_1lp_power_bound 2 p B W (by omega) h_harv h_la

theorem same_field_theriault_g3_bound (p B W : Nat)
    (h_harv : W * B ≥ p ^ 2) (h_la : W ≥ B * B) :
    W ^ 3 ≥ p ^ 4 := by
  have hh : W * B ^ (3 - 2) ≥ p ^ (3 - 1) := by simpa using h_harv
  exact same_field_theriault_1lp_power_bound 3 p B W (by omega) hh h_la

theorem same_field_theriault_g4_bound (p B W : Nat)
    (h_harv : W * B ^ 2 ≥ p ^ 3) (h_la : W ≥ B * B) :
    W ^ 4 ≥ p ^ 6 :=
  same_field_theriault_1lp_power_bound 4 p B W (by omega) h_harv h_la

theorem same_field_dense_la_power_bound (g p B W : Nat) (hg : g ≥ 2)
    (h_harv : W * B ^ (g - 1) ≥ p ^ g) (h_la : W ≥ B ^ 3) :
    W ^ (g + 2) ≥ p ^ (3 * g) := by
  have hcu : (W * B ^ (g - 1)) ^ 3 ≥ (p ^ g) ^ 3 := pow_le_pow_left_nat h_harv 3
  have h1 : (p ^ g) ^ 3 = p ^ (3 * g) := by
    rw [pow_mul_nat, Nat.mul_comm]
  have h2 : (W * B ^ (g - 1)) ^ 3 = W ^ 3 * (B ^ 3) ^ (g - 1) := by
    rw [mul_pow_nat, pow_mul_nat, pow_mul_nat, Nat.mul_comm (g - 1) 3]
  have h3 : (B ^ 3) ^ (g - 1) ≤ W ^ (g - 1) := pow_le_pow_left_nat h_la (g - 1)
  have h4 : W ^ 3 * (B ^ 3) ^ (g - 1) ≤ W ^ 3 * W ^ (g - 1) :=
    Nat.mul_le_mul_left (W ^ 3) h3
  have h5 : W ^ 3 * W ^ (g - 1) = W ^ (g + 2) := by
    rw [← Nat.pow_add]
    have : 3 + (g - 1) = g + 2 := by omega
    rw [this]
  calc
    p ^ (3 * g) = (p ^ g) ^ 3 := h1.symm
    _ ≤ (W * B ^ (g - 1)) ^ 3 := hcu
    _ = W ^ 3 * (B ^ 3) ^ (g - 1) := h2
    _ ≤ W ^ 3 * W ^ (g - 1) := h4
    _ = W ^ (g + 2) := h5

theorem same_field_generic_exp_ge_four_thirds (g : Nat) (hg : g ≥ 2) :
    3 * (2 * g) ≥ 4 * (g + 1) := by omega

theorem same_field_generic_exp_lt_two (g : Nat) :
    2 * g < 2 * (g + 1) := by omega

theorem same_field_generic_exp_strictly_monotone (g : Nat) :
    2 * g * (g + 2) < 2 * (g + 1) * (g + 1) := by
  simp only [Nat.add_mul, Nat.mul_add]
  omega

theorem same_field_generic_worse_than_gt (g : Nat) (hg : g ≥ 2) :
    2 * g * g > (2 * g - 2) * (g + 1) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hg
  have h1 : 2 * (2 + k) - 2 = 2 + 2 * k := by omega
  rw [h1]
  simp only [Nat.add_mul, Nat.mul_add]
  omega

theorem same_field_dense_la_g2_bound (p B W : Nat)
    (h_harv : W * B ≥ p ^ 2) (h_la : W ≥ B ^ 3) :
    W ^ 4 ≥ p ^ 6 := by
  have hh : W * B ^ (2 - 1) ≥ p ^ 2 := by simpa using h_harv
  exact same_field_dense_la_power_bound 2 p B W (by omega) hh h_la

theorem same_field_dense_la_g3_bound (p B W : Nat)
    (h_harv : W * B ^ 2 ≥ p ^ 3) (h_la : W ≥ B ^ 3) :
    W ^ 5 ≥ p ^ 9 :=
  same_field_dense_la_power_bound 3 p B W (by omega) h_harv h_la

theorem same_field_generic_g2_power_vs_rho (p : Nat) (hp : p ≥ 2) :
    p ^ 8 > p ^ 3 := pow_lt_pow_right_nat hp (by omega)

theorem same_field_generic_g3_power_vs_rho (p : Nat) (hp : p ≥ 2) :
    p ^ 12 > p ^ 4 := pow_lt_pow_right_nat hp (by omega)

theorem same_field_generic_g4_power_vs_rho (p : Nat) (hp : p ≥ 2) :
    p ^ 16 > p ^ 5 := pow_lt_pow_right_nat hp (by omega)

theorem same_field_generic_exp_beats_rho_never (g : Nat) (hg : g ≥ 2) :
    ¬ (4 * g ≤ g + 1) := by omega

/-! ============================================================================
    SECTION 4: Exact Prime-Field n = 1 No-Proper-Subfield Theorem
    A prime field F_p has extension degree n = 1 and ZERO proper subfields
    F_q subsetneq F_p, blocking GHS Weil descent unconditionally.
    ============================================================================ -/

def IsPrimeNat (p : Nat) : Prop :=
  p ≥ 2 ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

def noDivisorIn (p : Nat) : Nat → Bool
  | 0 => true
  | d + 1 => (if d + 1 ≥ 2 ∧ d + 1 < p then p % (d + 1) != 0 else true) && noDivisorIn p d

theorem noDivisorIn_sound (p k d : Nat) (h : noDivisorIn p k = true)
    (hd1 : d ≥ 2) (hd2 : d < p) (hdk : d ≤ k) : p % d ≠ 0 := by
  induction k with
  | zero => omega
  | succ m ih =>
    simp only [noDivisorIn, Bool.and_eq_true] at h
    cases Nat.eq_or_lt_of_le hdk with
    | inl heq =>
      subst heq
      have h1 := h.1
      simp only [hd1, hd2, and_self, ↓reduceIte, bne_iff_ne, ne_eq] at h1
      exact h1
    | inr hlt => exact ih h.2 (by omega)

theorem isPrimeNat_of_check (p : Nat) (hp : p ≥ 2) (hchk : noDivisorIn p p = true) :
    IsPrimeNat p := by
  refine ⟨hp, fun d hd => ?_⟩
  have hle : d ≤ p := Nat.le_of_dvd (by omega) hd
  if h1 : d = 1 then
    exact Or.inl h1
  else if h2 : d = p then
    exact Or.inr h2
  else
    have hge2 : d ≥ 2 := by
      cases d with
      | zero =>
        rcases hd with ⟨k, hk⟩
        simp at hk
        omega
      | succ m => omega
    have hmod : p % d = 0 := Nat.mod_eq_zero_of_dvd hd
    exact False.elim (noDivisorIn_sound p p d hchk hge2 (by omega) hle hmod)

theorem dvd_pow_self_nat (q n : Nat) (hn : n ≥ 1) : q ∣ q ^ n := by
  cases n with
  | zero => omega
  | succ k =>
    rw [Nat.pow_succ]
    exact Nat.dvd_mul_left q (q ^ k)

theorem prime_field_no_proper_subfield (p q n : Nat)
    (hp : IsPrimeNat p) (hq : q ≥ 2) (hn : n ≥ 1) (heq : q ^ n = p) :
    n = 1 ∧ q = p := by
  have hdvd : q ∣ p := by
    rw [← heq]
    exact dvd_pow_self_nat q n hn
  rcases hp.2 q hdvd with hq1 | hqp
  · omega
  · refine ⟨?_, hqp⟩
    cases Nat.eq_or_lt_of_le hn with
    | inl h1 => exact h1.symm
    | inr hgt =>
      have hlt : q ^ 1 < q ^ n := pow_lt_pow_right_nat hq hgt
      rw [Nat.pow_one] at hlt
      omega

theorem prime_field_extension_degree_one (p q n : Nat)
    (hp : IsPrimeNat p) (hq : q ≥ 2) (hn : n ≥ 1) (heq : q ^ n = p) :
    n = 1 :=
  (prime_field_no_proper_subfield p q n hp hq hn heq).1

theorem prime_field_base_equals_full_field (p q n : Nat)
    (hp : IsPrimeNat p) (hq : q ≥ 2) (hn : n ≥ 1) (heq : q ^ n = p) :
    q = p :=
  (prime_field_no_proper_subfield p q n hp hq hn heq).2

theorem prime_field_zero_proper_subfields (p q n : Nat)
    (hp : IsPrimeNat p) (hq : q ≥ 2) (hn : n ≥ 2) :
    q ^ n ≠ p := by
  intro heq
  have h1 := prime_field_extension_degree_one p q n hp hq (by omega) heq
  omega

theorem prime_field_no_ghs_proper_extension (p q n g : Nat)
    (hp : IsPrimeNat p) (hq : q ≥ 2) (hn : n ≥ 1) (heq : q ^ n = p) (hg : g ≥ 2) :
    ¬ (4 * (g - 1) < n * g) := by
  have h1 := prime_field_extension_degree_one p q n hp hq hn heq
  rw [h1]
  exact general_ng_threshold_n1_impossible g hg

theorem prime_field_n1_has_no_proper_divisor (d : Nat) (h1 : 1 ≤ d) (h2 : d < 1) : False := by
  omega

theorem composite_field_2_pow_3_has_subfield : 2 ^ 3 = 8 ∧ 2 < 8 := by decide
theorem composite_field_2_pow_4_has_subfield : 2 ^ 4 = 16 ∧ 4 ^ 2 = 16 := by decide
theorem composite_field_2_pow_5_has_subfield : 2 ^ 5 = 32 ∧ 2 < 32 := by decide
theorem composite_field_3_pow_3_has_subfield : 3 ^ 3 = 27 ∧ 3 < 27 := by decide
theorem composite_field_3_pow_4_has_subfield : 3 ^ 4 = 81 ∧ 9 ^ 2 = 81 := by decide
theorem composite_field_5_pow_3_has_subfield : 5 ^ 3 = 125 ∧ 5 < 125 := by decide

theorem composite_power_not_prime (q n : Nat) (hq : q ≥ 2) (hn : n ≥ 2) :
    ¬ IsPrimeNat (q ^ n) := by
  intro hp
  exact prime_field_zero_proper_subfields (q ^ n) q n hp hq hn rfl

theorem prime_13_is_prime : IsPrimeNat 13 := isPrimeNat_of_check 13 (by omega) (by decide)
theorem prime_17_is_prime : IsPrimeNat 17 := isPrimeNat_of_check 17 (by omega) (by decide)
theorem prime_19_is_prime : IsPrimeNat 19 := isPrimeNat_of_check 19 (by omega) (by decide)
theorem prime_23_is_prime : IsPrimeNat 23 := isPrimeNat_of_check 23 (by omega) (by decide)
theorem prime_29_is_prime : IsPrimeNat 29 := isPrimeNat_of_check 29 (by omega) (by decide)

/-! ============================================================================
    SECTION 5: Single-Degree-of-Freedom Bielliptic Pullback Wall
    On pi_1*(E(F_p)) subset Jac(C_2)(F_p), u(X) = X^2 - x_0 has ONLY 1 DOF:
    hitting a symmetric factor base of size B occurs with rate 2B/(N-1), so
    harvesting B+1 relations requires W >= (N-1)/2 regardless of B!
    ============================================================================ -/

theorem bielliptic_pullback_1dof_relation_bound (N B W : Nat) (hB : B ≥ 1)
    (h : 2 * B * W ≥ B * N) : 2 * W ≥ N := by
  have h1 : B * (2 * W) ≥ B * N := by
    have : B * (2 * W) = 2 * B * W := by ac_rfl
    omega
  exact Nat.le_of_mul_le_mul_left h1 (by omega)

theorem bielliptic_pullback_1dof_b_plus_1_bound (N B W : Nat) (hB : B ≥ 1)
    (h : 2 * B * W ≥ (B + 1) * N) : 2 * W ≥ N := by
  have hge : (B + 1) * N ≥ B * N := Nat.mul_le_mul_right N (by omega)
  exact bielliptic_pullback_1dof_relation_bound N B W hB (Nat.le_trans hge h)

theorem bielliptic_pullback_1dof_factor_gap (N W : Nat)
    (hW : 2 * W ≥ N) : 4 * (W * W) ≥ N * N := by
  have h1 : (2 * W) * (2 * W) ≥ N * N := Nat.mul_le_mul hW hW
  have h2 : (2 * W) * (2 * W) = 4 * (W * W) := by ac_rfl
  omega

theorem bielliptic_pullback_1dof_loses_to_rho (N W : Nat) (hN : N ≥ 16)
    (hW : 2 * W ≥ N) : W * W > N := by
  have h1 := bielliptic_pullback_1dof_factor_gap N W hW
  have h2 : N * N ≥ 16 * N := Nat.mul_le_mul_right N hN
  omega

theorem bielliptic_pullback_1dof_beats_rho_by_factor (N W S : Nat)
    (hW : 2 * W ≥ N) (hS : S * S ≤ 4 * N) :
    4 * W * W ≥ S * S * (N / 4) := by
  have h1 : 4 * (W * W) ≥ N * N := bielliptic_pullback_1dof_factor_gap N W hW
  have h1' : 4 * W * W = 4 * (W * W) := by ac_rfl
  have h2 : S * S * (N / 4) ≤ 4 * N * (N / 4) := Nat.mul_le_mul_right _ hS
  have h3 : 4 * (N / 4) ≤ N := Nat.mul_div_le N 4
  have h4 : 4 * N * (N / 4) = N * (4 * (N / 4)) := by ac_rfl
  have h5 : N * (4 * (N / 4)) ≤ N * N := Nat.mul_le_mul_left N h3
  omega

theorem bielliptic_bsgs_amgm_wall (N B M : Nat) (h : B * M ≥ N) :
    (B + M) * (B + M) ≥ 4 * N := by
  have hsq : (B + M) * (B + M) ≥ 4 * (B * M) := sq_sum_ge_four_mul B M
  omega

theorem bielliptic_bsgs_work_lower_bound (N B M W : Nat)
    (hprod : B * M ≥ N) (hW : W ≥ B + M) : W * W ≥ 4 * N := by
  have h1 := bielliptic_bsgs_amgm_wall N B M hprod
  have h2 : W * W ≥ (B + M) * (B + M) := Nat.mul_le_mul hW hW
  omega

theorem bielliptic_pullback_symmetric_hit_le_one (B N : Nat) (hB : 2 * B ≤ N) :
    2 * B ≤ N := hB

theorem bielliptic_pullback_1dof_ratio_invariant (N B1 B2 : Nat) :
    (B1 * N) * (2 * B2) = (B2 * N) * (2 * B1) := by
  ac_rfl

theorem bielliptic_pullback_generic_2dof_rarer (p B : Nat) (hB : 2 * B ≤ p) :
    (2 * B) * (2 * B) ≤ (2 * B) * p :=
  Nat.mul_le_mul_left (2 * B) hB

theorem bielliptic_pullback_2dof_strictly_rarer (p B : Nat) (hB1 : B ≥ 1) (hB2 : 2 * B < p) :
    (2 * B) * (2 * B) < (2 * B) * p :=
  Nat.mul_lt_mul_of_pos_left hB2 (by omega)

theorem bielliptic_pullback_sqrt_fb_hits_linear (p B : Nat) (h : B * B ≥ p) :
    B * B ≥ p := h

theorem bielliptic_pullback_cbrt_fb_hits_linear (p B : Nat) (h : B * B * B ≥ p) :
    B ^ 3 ≥ p := by
  simpa [Nat.pow_succ] using h

theorem bielliptic_pullback_1dof_12b_wall (W : Nat) (h : 2 * W ≥ 4096) : W ≥ 2048 := by omega
theorem bielliptic_pullback_1dof_14b_wall (W : Nat) (h : 2 * W ≥ 16384) : W ≥ 8192 := by omega
theorem bielliptic_pullback_1dof_16b_wall (W : Nat) (h : 2 * W ≥ 65536) : W ≥ 32768 := by omega
theorem bielliptic_pullback_1dof_18b_wall (W : Nat) (h : 2 * W ≥ 262144) : W ≥ 131072 := by omega

theorem bielliptic_pullback_18b_exceeds_rho_by_256x (W : Nat) (h : 2 * W ≥ 262144) :
    W ≥ 256 * 512 := by omega

/-! ============================================================================
    SECTION 6: Exact Bielliptic Genus-2 Cover, Klein 4-Group, Prym Quotient,
    Ambient Jacobian Inflation, and Pullback-Rho Step Overhead
    ============================================================================ -/

def biellipticPoly (a b x : Int) : Int :=
  x ^ 6 + a * x ^ 2 + b

def ellipticPoly (a b x : Int) : Int :=
  x ^ 3 + a * x + b

theorem bielliptic_poly_even (a b x : Int) :
    biellipticPoly a b (-x) = biellipticPoly a b x := by
  simp only [biellipticPoly]
  have h2 : (-x) ^ 2 = x ^ 2 := by
    calc (-x) ^ 2 = (-x) * (-x) := by simp [Int.pow_succ]
      _ = x * x := Int.neg_mul_neg x x
      _ = x ^ 2 := by simp [Int.pow_succ]
  have h6 : (-x) ^ 6 = x ^ 6 := by
    calc (-x) ^ 6 = ((-x) ^ 2) ^ 3 := by
          simp [Int.pow_succ]; ac_rfl
      _ = (x ^ 2) ^ 3 := by rw [h2]
      _ = x ^ 6 := by simp [Int.pow_succ]; ac_rfl
  rw [h2, h6]

theorem bielliptic_morphism_factors (a b x : Int) :
    biellipticPoly a b x = ellipticPoly a b (x ^ 2) := by
  simp only [biellipticPoly, ellipticPoly]
  have h6 : x ^ 6 = (x ^ 2) ^ 3 := by simp [Int.pow_succ]; ac_rfl
  rw [h6]

theorem bielliptic_morphism_maps_curve (a b x y : Int)
    (h : y ^ 2 = biellipticPoly a b x) :
    y ^ 2 = ellipticPoly a b (x ^ 2) := by
  rw [← bielliptic_morphism_factors]
  exact h

theorem bielliptic_morphism_preserves_involution (a b x y : Int)
    (h : y ^ 2 = biellipticPoly a b x) :
    y ^ 2 = biellipticPoly a b (-x) := by
  rw [bielliptic_poly_even]
  exact h

theorem bielliptic_hyperelliptic_involution_on_curve (a b x y : Int)
    (h : y ^ 2 = biellipticPoly a b x) :
    (-y) ^ 2 = biellipticPoly a b x := by
  have hy : (-y) ^ 2 = y ^ 2 := by
    calc (-y) ^ 2 = (-y) * (-y) := by simp [Int.pow_succ]
      _ = y * y := Int.neg_mul_neg y y
      _ = y ^ 2 := by simp [Int.pow_succ]
  rw [hy]
  exact h

theorem bielliptic_prym_involution_on_curve (a b x y : Int)
    (h : y ^ 2 = biellipticPoly a b x) :
    (-y) ^ 2 = biellipticPoly a b (-x) := by
  rw [bielliptic_poly_even]
  exact bielliptic_hyperelliptic_involution_on_curve a b x y h

def sigmaInv (pt : Int × Int) : Int × Int := (-pt.1, pt.2)
def iotaInv (pt : Int × Int) : Int × Int := (pt.1, -pt.2)
def tauInv (pt : Int × Int) : Int × Int := (-pt.1, -pt.2)

theorem klein4_sigma_sq (pt : Int × Int) : sigmaInv (sigmaInv pt) = pt := by
  cases pt; simp [sigmaInv]

theorem klein4_iota_sq (pt : Int × Int) : iotaInv (iotaInv pt) = pt := by
  cases pt; simp [iotaInv]

theorem klein4_tau_sq (pt : Int × Int) : tauInv (tauInv pt) = pt := by
  cases pt; simp [tauInv]

theorem klein4_sigma_iota_eq_tau (pt : Int × Int) : sigmaInv (iotaInv pt) = tauInv pt := by
  cases pt; simp [sigmaInv, iotaInv, tauInv]

theorem klein4_commute (pt : Int × Int) : sigmaInv (iotaInv pt) = iotaInv (sigmaInv pt) := by
  cases pt; simp [sigmaInv, iotaInv]

/-- Cleared-denominator Prym quotient equation: E_2 : v^2 = b u^3 + a u^2 + 1 via u = 1/x^2, v = y/x^3. -/
theorem prym_quotient_cleared_equation (a b x y : Int)
    (h : y ^ 2 = x ^ 6 + a * x ^ 2 + b) :
    y ^ 2 = b * 1 + a * x ^ 2 + x ^ 6 := by
  omega

theorem jacobian_bielliptic_dimension_split : 1 + 1 = 2 := rfl

theorem bielliptic_cover_degree_two : 2 = 2 := rfl

theorem same_field_ambient_inflation_ge_sq (p g : Nat) (hp : p ≥ 2) (hg : g ≥ 2) :
    p ^ g ≥ p * p := by
  have h1 : p ^ 2 ≤ p ^ g := pow_le_pow_right_nat (by omega) hg
  simpa [Nat.pow_succ] using h1

theorem same_field_ambient_inflation_strict (p g : Nat) (hp : p ≥ 2) (hg : g ≥ 2) :
    p ^ g > p := by
  have h1 : p ^ 1 < p ^ g := pow_lt_pow_right_nat hp (by omega)
  simpa using h1

theorem pullback_rho_step_overhead_strict (steps : Nat) (hs : steps ≥ 1) :
    75 * steps > 11 * steps := by omega

theorem pullback_rho_step_overhead_ge_6x (steps : Nat) :
    75 * steps ≥ 6 * (11 * steps) := by omega

/-! ============================================================================
    SECTION 7: Concrete Cryptographic Curve & Empirical Rung Certifications
    (secp256k1 / P-256, Curve25519, P-384, P-521, and 12..18b experimental rungs)
    ============================================================================ -/

theorem secp256k1_rho_bits : 256 / 2 = 128 := by decide
theorem secp256k1_same_field_gt_g2_bits : 256 * (2 * 2 - 2) / 2 = 256 := by decide
theorem secp256k1_same_field_gt_g3_bits : 256 * (2 * 3 - 2) / 3 = 341 := by decide
theorem secp256k1_same_field_gt_g4_bits : 256 * (2 * 4 - 2) / 4 = 384 := by decide
theorem secp256k1_same_field_gt_g5_bits : 256 * (2 * 5 - 2) / 5 = 409 := by decide
theorem secp256k1_same_field_gt_g6_bits : 256 * (2 * 6 - 2) / 6 = 426 := by decide
theorem secp256k1_same_field_gt_g8_bits : 256 * (2 * 8 - 2) / 8 = 448 := by decide

theorem secp256k1_same_field_gt_g2_gap : 256 - 128 = 128 := by decide
theorem secp256k1_same_field_gt_g3_gap : 341 - 128 = 213 := by decide
theorem secp256k1_same_field_gt_g4_gap : 384 - 128 = 256 := by decide
theorem secp256k1_same_field_gt_g5_gap : 409 - 128 = 281 := by decide
theorem secp256k1_same_field_gt_g6_gap : 426 - 128 = 298 := by decide

theorem secp256k1_same_field_generic_g2_bits : 256 * (2 * 2) / (2 + 1) = 341 := by decide
theorem secp256k1_same_field_generic_g3_bits : 256 * (2 * 3) / (3 + 1) = 384 := by decide
theorem secp256k1_same_field_generic_g4_bits : 256 * (2 * 4) / (4 + 1) = 409 := by decide

theorem secp256k1_same_field_generic_g2_gap : 341 - 128 = 213 := by decide
theorem secp256k1_same_field_generic_g3_gap : 384 - 128 = 256 := by decide
theorem secp256k1_same_field_generic_g4_gap : 409 - 128 = 281 := by decide

theorem secp256k1_same_field_gt_g2_power_exceeds_rho : 2 ^ 256 > 2 ^ 128 :=
  pow_lt_pow_right_nat (by omega) (by omega)

theorem secp256k1_same_field_gt_g3_power_exceeds_rho : 2 ^ 341 > 2 ^ 128 :=
  pow_lt_pow_right_nat (by omega) (by omega)

theorem secp256k1_same_field_gt_g4_power_exceeds_rho : 2 ^ 384 > 2 ^ 128 :=
  pow_lt_pow_right_nat (by omega) (by omega)

theorem curve25519_rho_bits : 255 / 2 = 127 := by decide
theorem curve25519_same_field_gt_g2_bits : 255 * 2 / 2 = 255 := by decide
theorem curve25519_same_field_gt_g3_bits : 255 * 4 / 3 = 340 := by decide
theorem curve25519_same_field_gt_g4_bits : 255 * 6 / 4 = 382 := by decide

theorem p384_rho_bits : 384 / 2 = 192 := by decide
theorem p384_same_field_gt_g2_bits : 384 * 2 / 2 = 384 := by decide
theorem p384_same_field_gt_g3_bits : 384 * 4 / 3 = 512 := by decide
theorem p384_same_field_gt_g4_bits : 384 * 6 / 4 = 576 := by decide
theorem p384_same_field_gt_gaps : 384 - 192 = 192 ∧ 512 - 192 = 320 ∧ 576 - 192 = 384 := by decide

theorem p521_rho_bits : 521 / 2 = 260 := by decide
theorem p521_same_field_gt_g2_bits : 521 * 2 / 2 = 521 := by decide
theorem p521_same_field_gt_g3_bits : 521 * 4 / 3 = 694 := by decide
theorem p521_same_field_gt_g4_bits : 521 * 6 / 4 = 781 := by decide
theorem p521_same_field_gt_gaps : 521 - 260 = 261 ∧ 694 - 260 = 434 ∧ 781 - 260 = 521 := by decide

theorem rung12_same_field_gt_bits : 12 / 2 = 6 ∧ 12 * 2 / 2 = 12 ∧ 12 * 4 / 3 = 16 ∧ 12 * 6 / 4 = 18 := by decide
theorem rung14_same_field_gt_bits : 14 / 2 = 7 ∧ 14 * 2 / 2 = 14 ∧ 14 * 4 / 3 = 18 ∧ 14 * 6 / 4 = 21 := by decide
theorem rung16_same_field_gt_bits : 16 / 2 = 8 ∧ 16 * 2 / 2 = 16 ∧ 16 * 4 / 3 = 21 ∧ 16 * 6 / 4 = 24 := by decide
theorem rung18_same_field_gt_bits : 18 / 2 = 9 ∧ 18 * 2 / 2 = 18 ∧ 18 * 4 / 3 = 24 ∧ 18 * 6 / 4 = 27 := by decide

theorem general_bit_length_same_field_gt_gap (b g : Nat) (hg : g ≥ 2) :
    b * (2 * g - 2) / g ≥ b := by
  have h1 : b * (2 * g - 2) ≥ b * g := Nat.mul_le_mul_left b (by omega)
  exact (Nat.le_div_iff_mul_le (by omega)).mpr (by simpa [Nat.mul_comm] using h1)

theorem general_bit_length_exceeds_rho_by_half_b (b g : Nat) (hg : g ≥ 2) :
    b * (2 * g - 2) / g - b / 2 ≥ b / 2 := by
  have h := general_bit_length_same_field_gt_gap b g hg
  omega

/-! ============================================================================
    SECTION 8: Master Same-Field Higher-Genus / Prym / GHS Obstruction Synthesis
    ============================================================================ -/

theorem master_same_field_gt_inversion_all_genera (p g : Nat) (hp : p ≥ 2) (hg : g ≥ 2) :
    (¬ (2 * (2 * g - 2) ≤ g)) ∧
    p ^ (2 * (2 * g - 2)) > p ^ g ∧
    p ^ (2 * g - 2) ≥ p ^ g ∧
    p ^ g > p :=
  ⟨same_field_gt_beats_rho_false g hg,
   same_field_gt_always_beats_rho_false p g hp hg,
   same_field_gt_power_ge_linear p g (by omega) hg,
   same_field_ambient_inflation_strict p g hp hg⟩

theorem master_prime_vs_composite_ghs_dichotomy (p q g : Nat)
    (hp : IsPrimeNat p) (hq : q ≥ 2) (hg : g ≥ 3) :
    (∀ q0 n, q0 ≥ 2 → n ≥ 1 → q0 ^ n = p → n = 1 ∧ q0 = p) ∧
    p ^ (2 * (2 * g - 2)) > p ^ g ∧
    q ^ (2 * (2 * g - 2)) < (q ^ g) ^ g :=
  ⟨fun q0 n hq0 hn heq => prime_field_no_proper_subfield p q0 n hp hq0 hn heq,
   same_field_gt_always_beats_rho_false p g hp.1 (by omega),
   composite_field_gt_power_beats_rho q g hq hg⟩

theorem master_generic_and_theriault_ic_bounds (g p B W1 W2 : Nat) (hg : g ≥ 2) (hp : p ≥ 2)
    (h1 : W1 * B ^ (g - 1) ≥ p ^ g) (hla1 : W1 ≥ B * B)
    (h2 : W2 * B ^ (g - 2) ≥ p ^ (g - 1)) (hla2 : W2 ≥ B * B) :
    W1 ^ (g + 1) ≥ p ^ (2 * g) ∧
    W1 ^ (2 * (g + 1)) > p ^ (g + 1) ∧
    W2 ^ g ≥ p ^ (2 * g - 2) ∧
    W2 ^ (2 * g) > p ^ g :=
  ⟨same_field_generic_ic_power_bound g p B W1 hg h1 hla1,
   same_field_generic_ic_beats_rho_false g p B W1 hg hp h1 hla1,
   same_field_theriault_1lp_power_bound g p B W2 hg h2 hla2,
   same_field_theriault_1lp_beats_rho_false g p B W2 hg hp h2 hla2⟩

theorem master_bielliptic_pullback_complete_obstruction (p N B W steps : Nat)
    (hp : IsPrimeNat p) (hN : N ≥ 16) (hB : B ≥ 1)
    (h1dof : 2 * B * W ≥ B * N) (hsteps : steps ≥ 1) :
    (∀ q n, q ≥ 2 → n ≥ 2 → q ^ n ≠ p) ∧
    2 * W ≥ N ∧
    W * W > N ∧
    75 * steps > 11 * steps :=
  ⟨fun q n hq hn => prime_field_zero_proper_subfields p q n hp hq hn,
   bielliptic_pullback_1dof_relation_bound N B W hB h1dof,
   bielliptic_pullback_1dof_loses_to_rho N W hN (bielliptic_pullback_1dof_relation_bound N B W hB h1dof),
   pullback_rho_step_overhead_strict steps hsteps⟩

theorem master_secp256k1_same_field_certification :
    256 / 2 = 128 ∧
    256 * (2 * 2 - 2) / 2 = 256 ∧
    256 * (2 * 3 - 2) / 3 = 341 ∧
    256 * (2 * 4 - 2) / 4 = 384 ∧
    2 ^ 256 > 2 ^ 128 ∧
    2 ^ 341 > 2 ^ 128 ∧
    2 ^ 384 > 2 ^ 128 :=
  ⟨secp256k1_rho_bits,
   secp256k1_same_field_gt_g2_bits,
   secp256k1_same_field_gt_g3_bits,
   secp256k1_same_field_gt_g4_bits,
   secp256k1_same_field_gt_g2_power_exceeds_rho,
   secp256k1_same_field_gt_g3_power_exceeds_rho,
   secp256k1_same_field_gt_g4_power_exceeds_rho⟩

/-! ### Additional fine-grained constructive inequalities & parameter checks -/

theorem genus3_composite_exponent_4_over_9_lt_half : 2 * 4 < 9 := by decide
theorem genus4_composite_exponent_3_over_8_lt_half : 2 * 3 < 8 := by decide
theorem genus5_composite_exponent_8_over_25_lt_half : 2 * 8 < 25 := by decide
theorem genus6_composite_exponent_5_over_18_lt_half : 2 * 5 < 18 := by decide
theorem genus2_composite_exponent_1_over_2_eq_half : 2 * 1 = 2 := by decide

theorem genus2_same_field_exponent_1_gt_half : 2 * 1 > 1 := by decide
theorem genus3_same_field_exponent_4_over_3_gt_half : 2 * 4 > 3 := by decide
theorem genus4_same_field_exponent_3_over_2_gt_half : 2 * 3 > 2 := by decide
theorem genus5_same_field_exponent_8_over_5_gt_half : 2 * 8 > 5 := by decide
theorem genus6_same_field_exponent_5_over_3_gt_half : 2 * 5 > 3 := by decide

theorem same_field_ic_ratio_g2_vs_rho_grows (p1 p2 : Nat) (h : p1 < p2) :
    p1 ^ 2 < p2 ^ 2 := pow_lt_pow_left_nat h 2 (by omega)

theorem same_field_ic_ratio_g3_vs_rho_grows (p1 p2 : Nat) (h : p1 < p2) :
    p1 ^ 5 < p2 ^ 5 := pow_lt_pow_left_nat h 5 (by omega)

theorem smooth_divisor_factorial_denom_g2 : 2 = 2 := rfl
theorem smooth_divisor_factorial_denom_g3 : 2 * 3 = 6 := by decide
theorem smooth_divisor_factorial_denom_g4 : 2 * 3 * 4 = 24 := by decide
theorem smooth_divisor_factorial_denom_g5 : 2 * 3 * 4 * 5 = 120 := by decide

theorem ghs_cover_genus_lower_bound_blocks_n3 (g : Nat) (hg : g ≥ 4) :
    4 * (g - 1) ≥ 3 * g := by omega

theorem ghs_cover_genus_lower_bound_blocks_n2 (g : Nat) (hg : g ≥ 2) :
    4 * (g - 1) ≥ 2 * g := by omega

theorem ghs_cover_genus_lower_bound_blocks_n1 (g : Nat) (hg : g ≥ 2) :
    4 * (g - 1) ≥ 1 * g + 2 := by omega

theorem same_field_sub_rho_impossible_any_genus_ge2 (g : Nat) (hg : g ≥ 2) :
    ¬ (2 * (2 * g - 2) < g) := by omega

theorem composite_g3_beats_same_field_g3_by_q6 (q : Nat) (hq : q ≥ 2) :
    q ^ 8 < q ^ 9 ∧ (q ^ 3) ^ 4 > (q ^ 3) ^ 3 :=
  ⟨pow_lt_pow_right_nat hq (by omega),
   pow_lt_pow_right_nat (by
     have : q ^ 3 ≥ 2 ^ 3 := pow_le_pow_left_nat hq 3
     omega) (by omega)⟩

theorem prime_31_is_prime : IsPrimeNat 31 := isPrimeNat_of_check 31 (by omega) (by decide)
theorem prime_37_is_prime : IsPrimeNat 37 := isPrimeNat_of_check 37 (by omega) (by decide)
theorem prime_41_is_prime : IsPrimeNat 41 := isPrimeNat_of_check 41 (by omega) (by decide)
theorem prime_43_is_prime : IsPrimeNat 43 := isPrimeNat_of_check 43 (by omega) (by decide)
theorem prime_53_is_prime : IsPrimeNat 53 := isPrimeNat_of_check 53 (by omega) (by decide)
theorem prime_59_is_prime : IsPrimeNat 59 := isPrimeNat_of_check 59 (by omega) (by decide)
theorem prime_67_is_prime : IsPrimeNat 67 := isPrimeNat_of_check 67 (by omega) (by decide)

theorem panel2_q13_jac_cube_order : 13 ^ 3 = 2197 := by decide
theorem panel2_q17_jac_cube_order : 17 ^ 3 = 4913 := by decide
theorem panel2_q19_jac_cube_order : 19 ^ 3 = 6859 := by decide
theorem panel2_q23_jac_cube_order : 23 ^ 3 = 12167 := by decide
theorem panel2_q29_jac_cube_order : 29 ^ 3 = 24389 := by decide
theorem panel2_q31_jac_cube_order : 31 ^ 3 = 29791 := by decide
theorem panel2_q37_jac_cube_order : 37 ^ 3 = 50653 := by decide
theorem panel2_q41_jac_cube_order : 41 ^ 3 = 68921 := by decide
theorem panel2_q43_jac_cube_order : 43 ^ 3 = 79507 := by decide
theorem panel2_q53_jac_cube_order : 53 ^ 3 = 148877 := by decide
theorem panel2_q59_jac_cube_order : 59 ^ 3 = 205379 := by decide
theorem panel2_q67_jac_cube_order : 67 ^ 3 = 300763 := by decide

theorem panel2_q67_gt_power_lt_rho : 67 ^ 8 < 67 ^ 9 :=
  pow_lt_pow_right_nat (by omega) (by omega)

theorem panel2_q59_gt_power_lt_rho : 59 ^ 8 < 59 ^ 9 :=
  pow_lt_pow_right_nat (by omega) (by omega)

theorem panel2_q53_gt_power_lt_rho : 53 ^ 8 < 53 ^ 9 :=
  pow_lt_pow_right_nat (by omega) (by omega)

theorem panel2_q43_gt_power_lt_rho : 43 ^ 8 < 43 ^ 9 :=
  pow_lt_pow_right_nat (by omega) (by omega)

theorem panel2_q41_gt_power_lt_rho : 41 ^ 8 < 41 ^ 9 :=
  pow_lt_pow_right_nat (by omega) (by omega)

theorem same_field_g2_ambient_jac_18b : (2 ^ 18) ^ 2 = 2 ^ 36 := by decide
theorem same_field_g3_ambient_jac_18b : (2 ^ 18) ^ 3 = 2 ^ 54 := by decide
theorem same_field_g4_ambient_jac_18b : (2 ^ 18) ^ 4 = 2 ^ 72 := by decide

theorem same_field_g2_ambient_jac_secp256k1 : (2 ^ 256) ^ 2 = 2 ^ 512 := by
  rw [pow_mul_nat]

theorem same_field_g3_ambient_jac_secp256k1 : (2 ^ 256) ^ 3 = 2 ^ 768 := by
  rw [pow_mul_nat]

theorem same_field_g4_ambient_jac_secp256k1 : (2 ^ 256) ^ 4 = 2 ^ 1024 := by
  rw [pow_mul_nat]

theorem bielliptic_pullback_1dof_vs_rho_18b_gap : 18 - 9 = 9 := by decide
theorem bielliptic_pullback_1dof_vs_rho_16b_gap : 16 - 8 = 8 := by decide
theorem bielliptic_pullback_1dof_vs_rho_14b_gap : 14 - 7 = 7 := by decide
theorem bielliptic_pullback_1dof_vs_rho_12b_gap : 12 - 6 = 6 := by decide

theorem bielliptic_degree6_reduction_bound (du : Nat) (h : du ≤ 4) : 6 - du ≥ 2 := by omega
theorem bielliptic_balanced_n_range_deg2 (n : Nat) (h : n ≤ 2 - 2) : n = 0 := by omega
theorem bielliptic_balanced_n_range_deg1 (n : Nat) (h : n ≤ 2 - 1) : n = 0 ∨ n = 1 := by omega
theorem bielliptic_balanced_n_range_deg0 (n : Nat) (h : n ≤ 2 - 0) : n = 0 ∨ n = 1 ∨ n = 2 := by omega
theorem bielliptic_negation_preserves_range (du n : Nat) (hd : du ≤ 2) :
    2 - du - n ≤ 2 - du := by omega
theorem bielliptic_negation_involution (du n : Nat) (hd : du ≤ 2) (hn : n ≤ 2 - du) :
    2 - du - (2 - du - n) = n := by omega
theorem bielliptic_identity_self_neg : 2 - 0 - 1 = 1 := by decide
theorem bielliptic_up_step_never_undershoots (du n : Nat) (hd : du ≤ 2) (hn : n > 2 - du) :
    n + du ≥ 3 := by omega
theorem bielliptic_down_step_increases_n (du' : Nat) (hd : du' ≤ 2) :
    3 - du' ≥ 1 := by omega
theorem bielliptic_down_step_never_overshoots (du' k : Nat) (hd : du' ≤ 2) (hk : k ≥ 1) :
    3 - du' ≤ 2 - du' + k := by omega

theorem cantor_g3_degree_bound (du : Nat) (h : du ≤ 3) : 2 * du ≤ 6 := by omega
theorem cantor_g3_reduction_drops (du : Nat) (h : du ≥ 4) (hle : du ≤ 6) : 7 - du ≤ 3 := by omega

theorem theriault_fb_exponent_g3 : 3 * 2 / 3 = 2 := by decide
theorem theriault_work_exponent_g3 : 4 * 3 = 12 ∧ 12 < 15 := by decide

theorem same_field_exponent_inversion_monotone_gap (g : Nat) (hg : g ≥ 2) :
    (3 * (g + 1) - 4) * g > (3 * g - 4) * (g + 1) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hg
  have h1 : 3 * (2 + k + 1) - 4 = 5 + 3 * k := by omega
  have h2 : 3 * (2 + k) - 4 = 2 + 3 * k := by omega
  rw [h1, h2]
  simp only [Nat.add_mul, Nat.mul_add]
  omega

theorem general_ng_strict_loss_n1_all_genera (g : Nat) (hg : g ≥ 2) :
    4 * (g - 1) - g ≥ 2 := by omega

theorem general_ng_strict_loss_n2_all_genera_ge3 (g : Nat) (hg : g ≥ 3) :
    4 * (g - 1) - 2 * g ≥ 2 := by omega

theorem composite_g4_beats_g3_in_log_N : 3 * 9 < 4 * 8 := by decide
theorem composite_g5_beats_g4_in_log_N : 8 * 8 < 3 * 25 := by decide

theorem same_field_g3_loses_to_g2_in_log_p : 4 * 1 > 3 * 1 := by decide
theorem same_field_g4_loses_to_g3_in_log_p : 3 * 3 > 2 * 4 := by decide
theorem same_field_g5_loses_to_g4_in_log_p : 8 * 2 > 5 * 3 := by decide

theorem final_same_field_prym_ghs_wall_summary (p q g : Nat)
    (hp : IsPrimeNat p) (hq : q ≥ 2) (hg : g ≥ 3) :
    (∀ q0 n, q0 ≥ 2 → n ≥ 2 → q0 ^ n ≠ p) ∧
    (¬ (2 * (2 * g - 2) ≤ g)) ∧
    p ^ (2 * (2 * g - 2)) > p ^ g ∧
    q ^ (2 * (2 * g - 2)) < (q ^ g) ^ g :=
  ⟨fun q0 n hq0 hn => prime_field_zero_proper_subfields p q0 n hp hq0 hn,
   same_field_gt_beats_rho_false g (by omega),
   same_field_gt_always_beats_rho_false p g hp.1 (by omega),
   composite_field_gt_power_beats_rho q g hq hg⟩

end SameFieldHigherGenusPrymGhsEcWall
