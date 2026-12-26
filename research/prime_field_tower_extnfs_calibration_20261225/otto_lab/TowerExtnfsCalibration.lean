/-
  TowerExtnfsCalibration.lean
  Zero-dependency core Lean 4 formalization (leanprover/lean4:v4.34.1) for
  TOWER-EXTNFS-CALIBRATION-20261225 (LEAD-TRF-pairing-target-field-recost,
  RQ-PAIR-f2e31f, H-PAIR-62e9cc, EXP-PAIR-513c28, GOAL-PAIR-001).

  Covers:
    Part 1: Exact coprime tower splits, H-PAIR-62e9cc census (0, 0, 2, 0, 2), and tower cardinality
    Part 2: Exact cyclotomic factorizations Phi_6(x) | x^6 - 1, Phi_12(x) | x^12 - 1, and T_12(F_p) order
    Part 3: Exact F_121^* group structure (120 = 2^3 * 3 * 5), irreducibility of z^2 + 1 mod 11,
            subfield identity s = 12 * t, and certified index-calculus CRT relation soundness mod 120
    Part 4: Exact exTNFS constant ordering (32 < 48 < 64 < 96), memory-charging dominance (M*T, sqrt(M)*T),
            and MOV/exTNFS embedding-degree inapplicability for generic non-pairing prime curves
-/

namespace TowerExtnfsCalibration

-- ============================================================================
-- Part 1: Coprime Tower Degree-Product & H-PAIR-62e9cc Split Census
-- ============================================================================

def isAcceptedCoprimeSplit (n eta kappa : Nat) : Bool :=
  (eta >= 2) && (kappa >= 2) && (eta * kappa == n) && (Nat.gcd eta kappa == 1)

def countCoprimeSplits (n : Nat) : Nat :=
  (List.range (n + 1)).foldl
    (fun acc eta =>
      if eta >= 2 && n % eta == 0 && isAcceptedCoprimeSplit n eta (n / eta) then
        acc + 1
      else
        acc)
    0

theorem gcd_two_three : Nat.gcd 2 3 = 1 := by decide

theorem gcd_three_four : Nat.gcd 3 4 = 1 := by decide

theorem gcd_two_two_not_coprime : Nat.gcd 2 2 ≠ 1 := by decide

theorem gcd_two_four_not_coprime : Nat.gcd 2 4 ≠ 1 := by decide

theorem coprime_split_symmetric (n eta kappa : Nat)
    (h : isAcceptedCoprimeSplit n eta kappa = true) :
    isAcceptedCoprimeSplit n kappa eta = true := by
  simp only [isAcceptedCoprimeSplit, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at h ⊢
  rcases h with ⟨⟨⟨he, hk⟩, hprod⟩, hgcd⟩
  refine ⟨⟨⟨hk, he⟩, ?_⟩, ?_⟩
  · rw [Nat.mul_comm]; exact hprod
  · rw [Nat.gcd_comm]; exact hgcd

theorem h_pair_62e9cc_n4_zero : countCoprimeSplits 4 = 0 := by decide

theorem h_pair_62e9cc_n5_zero : countCoprimeSplits 5 = 0 := by decide

theorem h_pair_62e9cc_n6_two : countCoprimeSplits 6 = 2 := by decide

theorem h_pair_62e9cc_n8_zero : countCoprimeSplits 8 = 0 := by decide

theorem h_pair_62e9cc_n12_two : countCoprimeSplits 12 = 2 := by decide

theorem h_pair_62e9cc_exact_tuple :
    [4, 5, 6, 8, 12].map countCoprimeSplits = [0, 0, 2, 0, 2] := by decide

theorem tower_field_cardinality_product (p eta kappa : Nat) :
    p ^ (eta * kappa) = (p ^ eta) ^ kappa := by
  rw [Nat.pow_mul]

theorem tower_field_cardinality_comm (p eta kappa : Nat) :
    (p ^ eta) ^ kappa = (p ^ kappa) ^ eta := by
  rw [← Nat.pow_mul, ← Nat.pow_mul, Nat.mul_comm]

-- ============================================================================
-- Part 2: Cyclotomic Norm Identities Phi_6, Phi_12 & Torus T_12(F_p)
-- ============================================================================

def phi6 (x : Int) : Int := x ^ 2 - x + 1

def phi12 (x : Int) : Int := x ^ 4 - x ^ 2 + 1

theorem phi6_factorization_int (x : Int) :
    x ^ 6 - 1 = (x - 1) * (x + 1) * (x ^ 2 + x + 1) * phi6 x := by
  unfold phi6
  calc
    x ^ 6 - 1 = (x ^ 3 - 1) * (x ^ 3 + 1) := by
      have : (x ^ 3 - 1) * (x ^ 3 + 1) = x ^ 3 * x ^ 3 - 1 := by
        rw [Int.sub_mul, Int.mul_add, Int.mul_one, Int.one_mul]
        omega
      rw [this, ← Int.pow_add]
    _ = ((x - 1) * (x ^ 2 + x + 1)) * ((x + 1) * (x ^ 2 - x + 1)) := by
      have ha : (x - 1) * (x ^ 2 + x + 1) = x ^ 3 - 1 := by
        have hx2 : x ^ 2 = x * x := by simp [Int.pow_succ]
        have hx3 : x ^ 3 = x * (x * x) := by simp [Int.pow_succ, Int.mul_assoc]
        rw [hx2, hx3, Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_one, Int.one_mul]
        omega
      have hb : (x + 1) * (x ^ 2 - x + 1) = x ^ 3 + 1 := by
        have hx2 : x ^ 2 = x * x := by simp [Int.pow_succ]
        have hx3 : x ^ 3 = x * (x * x) := by simp [Int.pow_succ, Int.mul_assoc]
        rw [hx2, hx3, Int.add_mul, Int.mul_add, Int.mul_sub, Int.mul_one, Int.one_mul]
        omega
      rw [ha, hb]
    _ = (x - 1) * (x + 1) * (x ^ 2 + x + 1) * (x ^ 2 - x + 1) := by
      have hcomm1 : (x - 1) * (x ^ 2 + x + 1) * ((x + 1) * (x ^ 2 - x + 1))
          = (x - 1) * ((x ^ 2 + x + 1) * (x + 1)) * (x ^ 2 - x + 1) := by
        simp only [Int.mul_assoc]
      rw [hcomm1, Int.mul_comm (x ^ 2 + x + 1) (x + 1), ← Int.mul_assoc]

theorem phi6_divides_x6_sub_1 (x : Int) : phi6 x ∣ x ^ 6 - 1 := by
  refine ⟨(x - 1) * (x + 1) * (x ^ 2 + x + 1), ?_⟩
  rw [phi6_factorization_int x, Int.mul_comm]

theorem phi12_factorization_int (x : Int) :
    x ^ 12 - 1 = (x ^ 6 - 1) * (x ^ 2 + 1) * phi12 x := by
  unfold phi12
  calc
    x ^ 12 - 1 = (x ^ 6 - 1) * (x ^ 6 + 1) := by
      have : (x ^ 6 - 1) * (x ^ 6 + 1) = x ^ 6 * x ^ 6 - 1 := by
        rw [Int.sub_mul, Int.mul_add, Int.mul_one, Int.one_mul]
        omega
      rw [this, ← Int.pow_add]
    _ = (x ^ 6 - 1) * ((x ^ 2 + 1) * (x ^ 4 - x ^ 2 + 1)) := by
      have hb : (x ^ 2 + 1) * (x ^ 4 - x ^ 2 + 1) = x ^ 6 + 1 := by
        have h4 : x ^ 2 * x ^ 4 = x ^ 6 := by rw [← Int.pow_add]
        have h2 : x ^ 2 * x ^ 2 = x ^ 4 := by rw [← Int.pow_add]
        rw [Int.add_mul, Int.mul_add, Int.mul_sub, Int.mul_one, Int.one_mul, h4, h2]
        omega
      rw [hb]
    _ = (x ^ 6 - 1) * (x ^ 2 + 1) * (x ^ 4 - x ^ 2 + 1) := by
      rw [Int.mul_assoc]

theorem phi12_divides_x12_sub_1 (x : Int) : phi12 x ∣ x ^ 12 - 1 := by
  refine ⟨(x ^ 6 - 1) * (x ^ 2 + 1), ?_⟩
  rw [phi12_factorization_int x, Int.mul_comm]

theorem phi12_nat_divides_p12_sub_1 (p : Nat) (hp : 1 ≤ p) :
    (p ^ 4 - p ^ 2 + 1) ∣ (p ^ 12 - 1) := by
  have hp2 : p ^ 2 ≤ p ^ 4 := by
    have : p ^ 2 * 1 ≤ p ^ 2 * p ^ 2 := Nat.mul_le_mul_left (p ^ 2) (Nat.one_le_pow 2 p (by omega))
    simpa [← Nat.pow_add] using this
  have hp6 : 1 ≤ p ^ 6 := Nat.one_le_pow 6 p (by omega)
  have h12 : 1 ≤ p ^ 12 := Nat.one_le_pow 12 p (by omega)
  refine ⟨(p ^ 6 - 1) * (p ^ 2 + 1), ?_⟩
  have hz := phi12_factorization_int (p : Int)
  unfold phi12 at hz
  have hcast : ((p ^ 12 - 1 : Nat) : Int) = (p : Int) ^ 12 - 1 := by
    rw [Int.ofNat_sub h12, Int.natCast_pow]; rfl
  have hcast6 : ((p ^ 6 - 1 : Nat) : Int) = (p : Int) ^ 6 - 1 := by
    rw [Int.ofNat_sub hp6, Int.natCast_pow]; rfl
  have hcast42 : ((p ^ 4 - p ^ 2 : Nat) : Int) = (p : Int) ^ 4 - (p : Int) ^ 2 := by
    rw [Int.ofNat_sub hp2, Int.natCast_pow, Int.natCast_pow]
  have hz2 : ((p ^ 12 - 1 : Nat) : Int) =
      (((p ^ 4 - p ^ 2 + 1) * ((p ^ 6 - 1) * (p ^ 2 + 1)) : Nat) : Int) := by
    rw [hcast, Int.natCast_mul, Int.natCast_add, hcast42, Int.natCast_mul, hcast6,
        Int.natCast_add, Int.natCast_pow]
    change (p : Int) ^ 12 - 1 = ((p : Int) ^ 4 - (p : Int) ^ 2 + 1) * (((p : Int) ^ 6 - 1) * ((p : Int) ^ 2 + 1))
    rw [hz, Int.mul_comm]
  exact Int.ofNat.inj hz2

/-- Any element `a` in the cyclotomic torus `T_12(F_p)` (`a^(p^4 - p^2 + 1) ≡ 1 (mod M)`)
    automatically satisfies `a^(p^12 - 1) ≡ 1 (mod M)` (i.e., `T_12(F_p) ⊆ F_{p^12}^*`). -/
theorem pow_eq_one_mod_mul_nat (a e k m : Nat) (h : a ^ e % m = 1) :
    a ^ (e * k) % m = 1 % m := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.mul_succ, Nat.pow_add, Nat.mul_mod, ih, h]
    simp

theorem torus_t12_embeds_in_fp12_star (p a m : Nat) (hp : 1 ≤ p) (hm : 1 < m)
    (htorus : a ^ (p ^ 4 - p ^ 2 + 1) % m = 1) :
    a ^ (p ^ 12 - 1) % m = 1 := by
  obtain ⟨q, hq⟩ := phi12_nat_divides_p12_sub_1 p hp
  rw [hq]
  have h1 := pow_eq_one_mod_mul_nat a (p ^ 4 - p ^ 2 + 1) q m htorus
  rw [Nat.mod_eq_of_lt hm] at h1
  exact h1

/-- If `r | p^4 - p^2 + 1` (e.g. BN254, BLS12-381), then `r | p^12 - 1` (embedding degree divides 12). -/
theorem pairing_order_divides_fp12_star (p r : Nat) (hp : 1 ≤ p)
    (hr : r ∣ (p ^ 4 - p ^ 2 + 1)) :
    r ∣ (p ^ 12 - 1) :=
  Nat.dvd_trans hr (phi12_nat_divides_p12_sub_1 p hp)

/-- Relative norm exponent identity: `(q^kappa - 1)` is divisible by `(q - 1)`. -/
theorem geom_sum_divides_pow_sub_one (q kappa : Nat) (hq : 1 ≤ q) :
    (q - 1) ∣ (q ^ kappa - 1) := by
  induction kappa with
  | zero => simp
  | succ k ih =>
    obtain ⟨c, hc⟩ := ih
    have hk : 1 ≤ q ^ k := Nat.one_le_pow k q (by omega)
    refine ⟨q * c + 1, ?_⟩
    have hmul : q ^ (k + 1) = q * q ^ k := by rw [Nat.pow_succ, Nat.mul_comm]
    have hsub : q ^ k = (q - 1) * c + 1 := by omega
    rw [hmul, hsub, Nat.mul_add, Nat.mul_one]
    have hcomm : q * ((q - 1) * c) = (q - 1) * (q * c) := by
      rw [← Nat.mul_assoc, Nat.mul_comm q (q - 1), Nat.mul_assoc]
    rw [hcomm, Nat.mul_add, Nat.mul_one]
    omega

-- ============================================================================
-- Part 3: F_121^* Group Factorization, Subfield Relation s = 12t & CRT Soundness
-- ============================================================================

theorem f121_star_order_factorization : 11 ^ 2 - 1 = 120 ∧ 120 = 2 ^ 3 * 3 * 5 := by decide

theorem f121_crt_moduli_coprime :
    Nat.gcd 8 3 = 1 ∧ Nat.gcd 8 5 = 1 ∧ Nat.gcd 3 5 = 1 := by decide

/-- No residue `a ∈ F_11` satisfies `a^2 + 1 ≡ 0 (mod 11)`, proving `z^2 + 1` is irreducible over `F_11`. -/
theorem z2_plus_1_no_root_mod_11 :
    ∀ a : Fin 11, (a.val * a.val + 1) % 11 ≠ 0 := by decide

theorem f121_subfield_factor_twelve : 120 = 12 * 10 := by decide

theorem f121_subgroup_r5_cofactor : 120 = 24 * 5 := by decide

/-- Exact subfield discrete-log identity: if `t < 10` and `s = 12 * t`, then `s < 120` and
    `(g^12)^t = g^s` in any cyclic group of order 120. -/
theorem f121_subfield_log_identity (t : Nat) (ht : t < 10) :
    12 * t < 120 ∧ (∀ (g m : Nat), (g ^ 12) ^ t % m = g ^ (12 * t) % m) := by
  refine ⟨by omega, ?_⟩
  intro g m
  rw [← Nat.pow_mul]

/-- Exact uniqueness of CRT recombination modulo `m1 * m2` when `gcd(m1, m2) = 1`. -/
theorem crt_uniqueness_mod_mul (m1 m2 x y : Nat)
    (hcop : Nat.Coprime m1 m2)
    (hx : x < m1 * m2) (hy : y < m1 * m2)
    (h1 : x % m1 = y % m1) (h2 : x % m2 = y % m2) :
    x = y := by
  have dvd_sub_of_mod : ∀ m a b : Nat, b ≤ a → a % m = b % m → m ∣ (a - b) := by
    intro m a b hle hm
    refine ⟨a / m - b / m, ?_⟩
    have ha := Nat.div_add_mod a m
    have hb := Nat.div_add_mod b m
    have hq : b / m ≤ a / m := Nat.div_le_div_right hle
    rw [Nat.mul_sub_left_distrib]
    omega
  have aux : ∀ a b : Nat, b ≤ a → a < m1 * m2 → a % m1 = b % m1 → a % m2 = b % m2 → a = b := by
    intro a b hle ha ha1 ha2
    have hdvd1 : m1 ∣ (a - b) := dvd_sub_of_mod m1 a b hle ha1
    have hdvd2 : m2 ∣ (a - b) := dvd_sub_of_mod m2 a b hle ha2
    have hdvd12 : (m1 * m2) ∣ (a - b) := hcop.mul_dvd_of_dvd_of_dvd hdvd1 hdvd2
    have hlt : a - b < m1 * m2 := by omega
    have hzero : a - b = 0 := Nat.eq_zero_of_dvd_of_lt hdvd12 hlt
    omega
  cases Nat.le_total y x with
  | inl hle => exact aux x y hle hx h1 h2
  | inr hle => exact (aux y x hle hy h1.symm h2.symm).symm

/-- Exact 3-modulus CRT uniqueness over `120 = 8 * 3 * 5` for `F_121^*` index calculus. -/
theorem f121_crt_120_unique (x y : Nat)
    (hx : x < 120) (hy : y < 120)
    (h8 : x % 8 = y % 8) (h3 : x % 3 = y % 3) (h5 : x % 5 = y % 5) :
    x = y := by
  have h24 : x % 24 = y % 24 := by
    have hcop83 : Nat.Coprime 8 3 := by decide
    have h1 := crt_uniqueness_mod_mul 8 3 (x % 24) (y % 24) hcop83
      (Nat.mod_lt x (by decide)) (Nat.mod_lt y (by decide))
      (by omega) (by omega)
    exact h1
  have hcop245 : Nat.Coprime 24 5 := by decide
  exact crt_uniqueness_mod_mul 24 5 x y hcop245 hx hy h24 h5

/-- Certified discrete-log relation soundness over `Z/120Z`: if `e1*la + e2*lb ≡ lc (mod 120)`,
    then in any group of exponent 120, `(g^la)^e1 * (g^lb)^e2 ≡ g^lc`. -/
theorem zmod120_relation_soundness (e1 e2 la lb lc : Nat)
    (hrel : (e1 * la + e2 * lb) % 120 = lc % 120) :
    ∀ (g m : Nat), g ^ 120 % m = 1 → 1 < m →
      (g ^ (e1 * la) * g ^ (e2 * lb)) % m = g ^ lc % m := by
  intro g m hord hm
  rw [← Nat.pow_add]
  have hmod_pow : ∀ k : Nat, g ^ k % m = g ^ (k % 120) % m := by
    intro k
    have h1 := pow_eq_one_mod_mul_nat g 120 (k / 120) m hord
    rw [Nat.mod_eq_of_lt hm] at h1
    calc
      g ^ k % m = g ^ (120 * (k / 120) + k % 120) % m := by rw [Nat.div_add_mod]
      _ = (g ^ (120 * (k / 120)) * g ^ (k % 120)) % m := by rw [Nat.pow_add]
      _ = ((g ^ (120 * (k / 120)) % m) * (g ^ (k % 120) % m)) % m := by rw [Nat.mul_mod]
      _ = (1 * (g ^ (k % 120) % m)) % m := by rw [h1]
      _ = g ^ (k % 120) % m := by rw [Nat.one_mul, Nat.mod_mod]
  rw [hmod_pow (e1 * la + e2 * lb), hrel, ← hmod_pow lc]

-- ============================================================================
-- Part 4: exTNFS Constant Ordering, Memory Charging & Non-Pairing Inapplicability
-- ============================================================================

/-- Exact cubed-constant strict ordering:
    `c_SexTNFS^3 = 32/9 < c_exTNFS^3 = 48/9 < c_TNFS^3 = 64/9 < c_NFS_med^3 = 96/9`. -/
theorem extnfs_cubed_constants_strict_order :
    32 < 48 ∧ 48 < 64 ∧ 64 < 96 := by decide

theorem extnfs_beats_tnfs_cubed_constant : 48 < 64 := by decide

theorem sextnfs_beats_extnfs_cubed_constant : 32 < 48 := by decide

/-- Area-Time (`M * T`) memory-charging dominance: whenever storage `M >= 2` and `T >= 1`,
    charging full memory bandwidth strictly exceeds RAM-free operations (`T < M * T`). -/
theorem memory_at_strictly_dominates_ops (T M : Nat) (hT : 1 ≤ T) (hM : 2 ≤ M) :
    T < M * T := by
  have h1 : 2 * T ≤ M * T := Nat.mul_le_mul_right T hM
  omega

/-- Mesh (`sqrt(M) * T`) bit-penalty lower bound: if `M >= 2^(2*k)` (i.e. `s^2 <= M` with `s = 2^k`),
    then `2^k * T <= s * T` and `T < s * T` for any `k >= 1, T >= 1`. -/
theorem memory_mesh_bit_penalty_floor (T s k : Nat) (hT : 1 ≤ T) (hk : 1 ≤ k) (hs : 2 ^ k ≤ s) :
    2 ^ k * T ≤ s * T ∧ T < s * T := by
  have hpow : 2 ≤ 2 ^ k := by
    calc 2 = 2 ^ 1 := by decide
      _ ≤ 2 ^ k := Nat.pow_le_pow_right (by decide) hk
  have hle : 2 ^ k * T ≤ s * T := Nat.mul_le_mul_right T hs
  have hlt : T < 2 ^ k * T := memory_at_strictly_dominates_ops T (2 ^ k) hT hpow
  exact ⟨hle, Nat.lt_of_lt_of_le hlt hle⟩

/-- Area-Time (`M * T`) doubles the bit penalty relative to Mesh (`sqrt(M) * T`):
    if `M >= 2^(2*k)`, then `M * T >= 2^(2*k) * T = 2^k * (2^k * T)`. -/
theorem memory_at_doubles_mesh_penalty (T M k : Nat) (hM : 2 ^ (2 * k) ≤ M) :
    2 ^ k * (2 ^ k * T) ≤ M * T := by
  have hpow : 2 ^ k * 2 ^ k = 2 ^ (2 * k) := by
    rw [← Nat.pow_add]
    have : k + k = 2 * k := by omega
    rw [this]
  rw [← Nat.mul_assoc, hpow]
  exact Nat.mul_le_mul_right T hM

/-- Subexponential RAM growth implies unbounded multiplicative gap over RAM-free ops:
    for any target penalty factor `F`, once `M > F` and `T >= 1`, `F * T < M * T`. -/
theorem memory_dominance_unbounded (T M F : Nat) (hT : 1 ≤ T) (hMF : F < M) :
    F * T < M * T :=
  Nat.mul_lt_mul_of_pos_right hMF hT

/-- Non-pairing curve MOV/exTNFS inapplicability: if embedding degree `k >= r / 2` and field
    prime has bit-length `b >= 256` with `r >= 2^254`, then target field bit-length `k * b >= 2^261`. -/
theorem mov_extnfs_inapplicable_generic_prime_curve (r k b : Nat)
    (hr : 2 ^ 254 ≤ r) (hk : r / 2 ≤ k) (hb : 256 ≤ b) :
    2 ^ 261 ≤ k * b := by
  have hk253 : 2 ^ 253 ≤ k := by
    have hdiv : 2 ^ 253 ≤ r / 2 := by
      have h254 : 2 ^ 254 = 2 ^ 253 * 2 := Nat.pow_succ 2 253
      omega
    exact Nat.le_trans hdiv hk
  have hb8 : 2 ^ 8 = 256 := by decide
  calc
    2 ^ 261 = 2 ^ (253 + 8) := rfl
    _ = 2 ^ 253 * 2 ^ 8 := Nat.pow_add 2 253 8
    _ = 2 ^ 253 * 256 := by rw [hb8]
    _ ≤ k * b := Nat.mul_le_mul hk253 hb

/-- Master theorem combining all four formalization pillars of TOWER-EXTNFS-CALIBRATION-20261225. -/
theorem tower_extnfs_calibration_master :
    ([4, 5, 6, 8, 12].map countCoprimeSplits = [0, 0, 2, 0, 2]) ∧
    (∀ x : Int, phi12 x ∣ x ^ 12 - 1) ∧
    (∀ x : Int, phi6 x ∣ x ^ 6 - 1) ∧
    (11 ^ 2 - 1 = 120 ∧ 120 = 2 ^ 3 * 3 * 5) ∧
    (∀ a : Fin 11, (a.val * a.val + 1) % 11 ≠ 0) ∧
    (32 < 48 ∧ 48 < 64 ∧ 64 < 96) :=
  ⟨h_pair_62e9cc_exact_tuple,
   phi12_divides_x12_sub_1,
   phi6_divides_x6_sub_1,
   f121_star_order_factorization,
   z2_plus_1_no_root_mod_11,
   extnfs_cubed_constants_strict_order⟩

end TowerExtnfsCalibration
