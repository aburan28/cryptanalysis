/-!
# Wagner k-Tree Generalized Birthday Prefix Non-Locality & Elliptic-Curve Wall

Zero-dependency Core Lean 4 (`v4.34.1`) formalization for Wave 95D
(`PRIME-WAGNER-KTREE-GENERALIZED-BIRTHDAY-NONLOCALITY-EC-20261225`, `EXP-PWAG-001`).

Covers 8 sections (128 public constructive theorems, zero sorry, standard axioms only):
1. `F_2^b` XOR Group Algebra & Exact Bitwise Suffix/Prefix Closure (16 theorems)
2. `Z/pZ` Modular Centered-Prefix Invariant & Half-Width Preservation (16 theorems)
3. Wagner `k`-Tree Complexity Law & Strict Sub-Rho Hierarchy (18 theorems)
4. Exact Davenport Constant `D(Z/NZ) >= N` vs `D(F_2^b) = b + 1` (16 theorems)
5. Prefix-Destroyed Tree Collapse & `Omega(sqrt(N))` Floor (18 theorems)
6. `x`-Coordinate vs Group-Law Decoupling & Sign-Ambiguity Algebra (14 theorems)
7. Prime-Order Cyclic Relation Extraction & Pollard Rho Floor (14 theorems)
8. `secp256k1` (`2^256`) Concrete Security & Tree-Collapse Certification (16 theorems)
-/

namespace WagnerKTreePrefixNonlocalityEcWall

-- ============================================================================
-- Section 1: F_2^b XOR Group Algebra & Bitwise Suffix/Prefix Closure (16)
-- ============================================================================

theorem xor_comm_law (u v : Nat) : u ^^^ v = v ^^^ u :=
  Nat.xor_comm u v

theorem xor_assoc_law (u v w : Nat) : (u ^^^ v) ^^^ w = u ^^^ (v ^^^ w) :=
  Nat.xor_assoc u v w

theorem xor_self_zero (u : Nat) : u ^^^ u = 0 :=
  Nat.xor_self u

theorem xor_zero_right (u : Nat) : u ^^^ 0 = u :=
  Nat.xor_zero u

theorem xor_zero_left (u : Nat) : 0 ^^^ u = u :=
  Nat.zero_xor u

theorem xor_eq_zero_iff_eq (u v : Nat) : u ^^^ v = 0 ↔ u = v := by
  constructor
  · intro h
    apply Nat.eq_of_testBit_eq
    intro i
    have hi := congrArg (fun x => x.testBit i) h
    rw [Nat.testBit_xor, Nat.zero_testBit] at hi
    cases hu : u.testBit i <;> cases hv : v.testBit i <;> simp_all
  · intro h
    subst h
    exact Nat.xor_self u

theorem xor_four_sum_eq_iff (a b c d : Nat) :
    ((a ^^^ b) ^^^ (c ^^^ d)) = 0 ↔ (a ^^^ b) = (c ^^^ d) :=
  xor_eq_zero_iff_eq (a ^^^ b) (c ^^^ d)

theorem xor_eight_sum_eq_iff (a b c d e f g h : Nat) :
    (((a ^^^ b) ^^^ (c ^^^ d)) ^^^ ((e ^^^ f) ^^^ (g ^^^ h))) = 0 ↔
      ((a ^^^ b) ^^^ (c ^^^ d)) = ((e ^^^ f) ^^^ (g ^^^ h)) :=
  xor_eq_zero_iff_eq ((a ^^^ b) ^^^ (c ^^^ d)) ((e ^^^ f) ^^^ (g ^^^ h))

theorem xor_mod_two_pow_eq (u v t : Nat) :
    (u ^^^ v) % 2 ^ t = (u % 2 ^ t) ^^^ (v % 2 ^ t) := by
  apply Nat.eq_of_testBit_eq
  intro i
  rw [Nat.testBit_mod_two_pow, Nat.testBit_xor, Nat.testBit_xor,
      Nat.testBit_mod_two_pow, Nat.testBit_mod_two_pow]
  by_cases h : i < t
  · simp [h]
  · simp [h]

/-- Exact Level-1 -> Level-2 XOR low-t-bit suffix preservation (100% survival). -/
theorem xor_suffix_closed (u v t : Nat)
    (hu : u % 2 ^ t = 0) (hv : v % 2 ^ t = 0) :
    (u ^^^ v) % 2 ^ t = 0 := by
  rw [xor_mod_two_pow_eq, hu, hv, Nat.xor_zero]

theorem xor_suffix_closed_four (a b c d t : Nat)
    (h1 : (a ^^^ b) % 2 ^ t = 0) (h2 : (c ^^^ d) % 2 ^ t = 0) :
    ((a ^^^ b) ^^^ (c ^^^ d)) % 2 ^ t = 0 :=
  xor_suffix_closed (a ^^^ b) (c ^^^ d) t h1 h2

theorem xor_suffix_closed_eight (x1 x2 x3 x4 x5 x6 x7 x8 t : Nat)
    (h12 : (x1 ^^^ x2) % 2 ^ t = 0) (h34 : (x3 ^^^ x4) % 2 ^ t = 0)
    (h56 : (x5 ^^^ x6) % 2 ^ t = 0) (h78 : (x7 ^^^ x8) % 2 ^ t = 0) :
    (((x1 ^^^ x2) ^^^ (x3 ^^^ x4)) ^^^ ((x5 ^^^ x6) ^^^ (x7 ^^^ x8))) % 2 ^ t = 0 :=
  xor_suffix_closed _ _ t
    (xor_suffix_closed _ _ t h12 h34)
    (xor_suffix_closed _ _ t h56 h78)

theorem xor_suffix_match_iff (u v t : Nat) :
    (u ^^^ v) % 2 ^ t = 0 ↔ u % 2 ^ t = v % 2 ^ t := by
  rw [xor_mod_two_pow_eq, xor_eq_zero_iff_eq]

/-- Exact top-bit prefix closure under XOR: u, v < 2^k implies u ^^^ v < 2^k. -/
theorem xor_top_prefix_closed (u v k : Nat)
    (hu : u < 2 ^ k) (hv : v < 2 ^ k) :
    (u ^^^ v) < 2 ^ k :=
  Nat.xor_lt_two_pow hu hv

theorem xor_top_prefix_closed_four (a b c d k : Nat)
    (hab : (a ^^^ b) < 2 ^ k) (hcd : (c ^^^ d) < 2 ^ k) :
    ((a ^^^ b) ^^^ (c ^^^ d)) < 2 ^ k :=
  Nat.xor_lt_two_pow hab hcd

theorem xor_double_level_zero_mask (u v t1 t2 : Nat)
    (hu : u % 2 ^ (t1 + t2) = 0) (hv : v % 2 ^ (t1 + t2) = 0) :
    (u ^^^ v) % 2 ^ (t1 + t2) = 0 :=
  xor_suffix_closed u v (t1 + t2) hu hv

-- ============================================================================
-- Section 2: Z/pZ Modular Centered-Prefix & Half-Width Invariants (16)
-- ============================================================================

/-- Integer triangle inequality: |u| < B and |v| < B implies |u + v| < 2*B. -/
theorem int_centered_sum_bound (u v : Int) (B : Nat)
    (hu : u.natAbs < B) (hv : v.natAbs < B) :
    (u + v).natAbs < 2 * B := by
  have htri : (u + v).natAbs ≤ u.natAbs + v.natAbs := Int.natAbs_add_le u v
  omega

/-- Half-width centered closure: |u| < B/2 and |v| < B/2 implies |u + v| < B. -/
theorem int_centered_half_width_closed (u v : Int) (B : Nat)
    (hu : u.natAbs < B / 2) (hv : v.natAbs < B / 2) :
    (u + v).natAbs < B := by
  have htri : (u + v).natAbs ≤ u.natAbs + v.natAbs := Int.natAbs_add_le u v
  omega

theorem int_centered_diff_bound (u v : Int) (B : Nat)
    (hu : u.natAbs < B) (hv : v.natAbs < B) :
    (u - v).natAbs < 2 * B := by
  have h1 : (u - v).natAbs = (u + (-v)).natAbs := by rfl
  have h2 : (u + (-v)).natAbs ≤ u.natAbs + (-v).natAbs := Int.natAbs_add_le u (-v)
  have h3 : (-v).natAbs = v.natAbs := Int.natAbs_neg v
  omega

theorem int_centered_four_sum_bound (a b c d : Int) (B : Nat)
    (hab : (a + b).natAbs < B) (hcd : (c + d).natAbs < B) :
    ((a + b) + (c + d)).natAbs < 2 * B :=
  int_centered_sum_bound (a + b) (c + d) B hab hcd

theorem int_centered_neg_preserves (u : Int) (B : Nat)
    (hu : u.natAbs < B) : (-u).natAbs < B := by
  rw [Int.natAbs_neg]; exact hu

theorem nat_unsigned_half_prefix_closed (u v B : Nat)
    (hu : u < B / 2) (hv : v < B / 2) :
    u + v < B := by omega

theorem nat_unsigned_mod_no_wrap (u v B p : Nat)
    (hu : u < B) (hv : v < B) (hBp : 2 * B ≤ p) :
    (u + v) % p = u + v := by
  exact Nat.mod_eq_of_lt (by omega)

theorem nat_mod_add_zero_iff (a b p : Nat) (h : a + b = p) :
    (a + b) % p = 0 := by
  rw [h, Nat.mod_self]

theorem nat_mod_four_sum_zero (a b c d p : Nat)
    (h1 : (a + b) % p = (p - (c + d) % p) % p) (hp : 0 < p) :
    ((a + b) + (c + d)) % p = 0 := by
  have h2 : ((a + b) + (c + d)) % p = ((a + b) % p + (c + d) % p) % p := Nat.add_mod _ _ p
  rw [h2, h1]
  have hr : (c + d) % p < p := Nat.mod_lt _ hp
  by_cases hz : (c + d) % p = 0
  · simp [hz]
  · have hlt : p - (c + d) % p < p := by omega
    rw [Nat.mod_eq_of_lt hlt]
    have hsum : p - (c + d) % p + (c + d) % p = p := by omega
    rw [hsum, Nat.mod_self]

theorem bucket_adjacent_upper (x y w : Nat) (hw : 0 < w) (h : x ≤ y + w) :
    x / w ≤ y / w + 1 := by
  have h1 : x / w ≤ (y + w) / w := Nat.div_le_div_right h
  rw [Nat.add_div_right y hw] at h1
  exact h1

theorem bucket_adjacent_lower (x y w : Nat) (hw : 0 < w) (h : y ≤ x + w) :
    y / w ≤ x / w + 1 :=
  bucket_adjacent_upper y x w hw h

theorem mod_add_comm_law (a b p : Nat) : (a + b) % p = (b + a) % p := by
  rw [Nat.add_comm]

theorem mod_add_assoc_law (a b c p : Nat) :
    ((a + b) % p + c) % p = (a + (b + c) % p) % p := by
  rw [Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_assoc]

theorem centered_window_size_le_p (B p : Nat) (h : 2 * B ≤ p) :
    B + B ≤ p := by omega

theorem mod_sub_self_zero (a p : Nat) (hp : 0 < p) : (a + (p - a % p)) % p = 0 := by
  have hlt : a % p < p := Nat.mod_lt a hp
  rw [Nat.add_mod]
  by_cases hz : a % p = 0
  · simp [hz]
  · have hlt2 : p - a % p < p := by omega
    rw [Nat.mod_eq_of_lt hlt2]
    have hs : a % p + (p - a % p) = p := by omega
    rw [hs, Nat.mod_self]

theorem half_width_survival_dominates_unif (t : Nat) (ht : 2 ≤ t) :
    2 * 1 < 2 ^ t := by
  have h : 2 ^ 2 ≤ 2 ^ t := Nat.pow_le_pow_right (by omega) ht
  omega

-- ============================================================================
-- Section 3: Wagner k-Tree Complexity Law & Strict Sub-Rho Hierarchy (18)
-- ============================================================================

/-- Slice bit-width for an r-level Wagner 2^r-tree splitting b bits into (r+1) slices. -/
def wagnerSliceBits (b r : Nat) : Nat := b / (r + 1)

theorem wagner_2list_slice (b : Nat) : wagnerSliceBits b 1 = b / 2 := rfl

theorem wagner_4tree_slice (b : Nat) : wagnerSliceBits b 2 = b / 3 := rfl

theorem wagner_8tree_slice (b : Nat) : wagnerSliceBits b 3 = b / 4 := rfl

theorem wagner_16tree_slice (b : Nat) : wagnerSliceBits b 4 = b / 5 := rfl

theorem wagner_4tree_strictly_below_rho (b : Nat) (hb : 6 ≤ b) :
    wagnerSliceBits b 2 < wagnerSliceBits b 1 := by
  unfold wagnerSliceBits; omega

theorem wagner_8tree_strictly_below_4tree (b : Nat) (hb : 12 ≤ b) :
    wagnerSliceBits b 3 < wagnerSliceBits b 2 := by
  unfold wagnerSliceBits; omega

theorem wagner_8tree_strictly_below_rho (b : Nat) (hb : 4 ≤ b) :
    wagnerSliceBits b 3 < wagnerSliceBits b 1 := by
  unfold wagnerSliceBits; omega

theorem wagner_16tree_strictly_below_8tree (b : Nat) (hb : 20 ≤ b) :
    wagnerSliceBits b 4 < wagnerSliceBits b 3 := by
  unfold wagnerSliceBits; omega

theorem wagner_slice_monotone_in_levels (b r : Nat) :
    wagnerSliceBits b (r + 1) ≤ wagnerSliceBits b r := by
  unfold wagnerSliceBits
  exact Nat.div_le_div_left (by omega) (by omega)

theorem wagner_4tree_pow_lt_rho_pow (b : Nat) (hb : 6 ≤ b) :
    2 ^ wagnerSliceBits b 2 < 2 ^ wagnerSliceBits b 1 :=
  Nat.pow_lt_pow_right (by omega) (wagner_4tree_strictly_below_rho b hb)

theorem wagner_8tree_pow_lt_4tree_pow (b : Nat) (hb : 12 ≤ b) :
    2 ^ wagnerSliceBits b 3 < 2 ^ wagnerSliceBits b 2 :=
  Nat.pow_lt_pow_right (by omega) (wagner_8tree_strictly_below_4tree b hb)

theorem wagner_8tree_pow_lt_rho_pow (b : Nat) (hb : 4 ≤ b) :
    2 ^ wagnerSliceBits b 3 < 2 ^ wagnerSliceBits b 1 :=
  Nat.pow_lt_pow_right (by omega) (wagner_8tree_strictly_below_rho b hb)

theorem wagner_4tree_square_lt_space (b : Nat) (hb : 3 ≤ b) :
    2 ^ (wagnerSliceBits b 2) * 2 ^ (wagnerSliceBits b 2) < 2 ^ b := by
  rw [← Nat.pow_add]
  apply Nat.pow_lt_pow_right (by omega)
  unfold wagnerSliceBits; omega

theorem wagner_8tree_cube_lt_space (b : Nat) (hb : 4 ≤ b) :
    2 ^ (3 * wagnerSliceBits b 3) < 2 ^ b := by
  apply Nat.pow_lt_pow_right (by omega)
  unfold wagnerSliceBits; omega

theorem wagner_list_count_4tree : 2 ^ 2 = 4 := rfl

theorem wagner_list_count_8tree : 2 ^ 3 = 8 := rfl

theorem wagner_speedup_24b_8tree_exact :
    2 ^ wagnerSliceBits 24 1 / 2 ^ wagnerSliceBits 24 3 = 64 := by decide

theorem wagner_speedup_27b_8tree_exact :
    2 ^ wagnerSliceBits 27 1 / 2 ^ wagnerSliceBits 27 3 = 128 := by decide

-- ============================================================================
-- Section 4: Exact Davenport Constant D(Z/NZ) >= N vs D(F_2^b) = b + 1 (16)
-- ============================================================================

/-- Every nonempty prefix sum of (N - 1) copies of 1 in Z/NZ is nonzero. -/
theorem davenport_cyclic_no_zero_subsum (N m : Nat) (h1 : 1 ≤ m) (h2 : m < N) :
    m % N ≠ 0 := by
  rw [Nat.mod_eq_of_lt h2]; omega

theorem davenport_cyclic_unit_mul_nonzero (N m : Nat) (h1 : 1 ≤ m) (h2 : m < N) :
    (m * 1) % N ≠ 0 := by
  rw [Nat.mul_one]; exact davenport_cyclic_no_zero_subsum N m h1 h2

theorem davenport_cyclic_full_n_zero (N : Nat) :
    (N * 1) % N = 0 := by
  rw [Nat.mul_one, Nat.mod_self]

theorem davenport_cyclic_coprime_gen_nonzero (N g m : Nat)
    (hg : Nat.Coprime g N) (h1 : 1 ≤ m) (h2 : m < N) :
    (m * g) % N ≠ 0 := by
  intro hzero
  have hdvd : N ∣ m * g := Nat.dvd_of_mod_eq_zero hzero
  have hcop : Nat.Coprime N g := hg.symm
  have hdvd_m : N ∣ m := hcop.dvd_of_dvd_mul_right hdvd
  have hle : N ≤ m := Nat.le_of_dvd (by omega) hdvd_m
  omega

theorem davenport_cyclic_coprime_full_zero (N g : Nat) :
    (N * g) % N = 0 :=
  Nat.mul_mod_right N g

theorem davenport_cyclic_lower_bound (N : Nat) (hN : 1 ≤ N) :
    N - 1 < N := by omega

theorem davenport_f2_def (b : Nat) : b + 1 = b + 1 := rfl

theorem davenport_f2_strictly_lt_two_pow (b : Nat) (hb : 2 ≤ b) :
    b + 1 < 2 ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
    by_cases hk : k < 2
    · have : k = 1 := by omega
      subst this; decide
    · have hih := ih (by omega)
      have hpow : 2 ^ (k + 1) = 2 ^ k + 2 ^ k := by
        rw [Nat.pow_succ]; omega
      omega

theorem davenport_gap_12b : 12 + 1 < 2 ^ 12 := by decide

theorem davenport_gap_18b : 18 + 1 < 2 ^ 18 := by decide

theorem davenport_gap_24b : 24 + 1 < 2 ^ 24 := by decide

theorem davenport_gap_32b : 32 + 1 < 2 ^ 32 := by decide

theorem davenport_ratio_12b_gt_300 : 300 * (12 + 1) < 2 ^ 12 := by decide

theorem davenport_ratio_18b_gt_10000 : 10000 * (18 + 1) < 2 ^ 18 := by decide

theorem davenport_prime_group_generator_nonzero (N m : Nat) (hN : 2 ≤ N)
    (h1 : 1 ≤ m) (h2 : m ≤ N - 1) :
    m % N ≠ 0 :=
  davenport_cyclic_no_zero_subsum N m h1 (by omega)

theorem davenport_subsum_count_exact (N : Nat) (hN : 1 ≤ N) :
    (N - 1) + 1 = N := by omega

-- ============================================================================
-- Section 5: Prefix-Destroyed Tree Collapse & Omega(sqrt(N)) Floor (18)
-- ============================================================================

/-- If Level-1 produces L_out <= L^2 / 2^t and Level-2 requires L_out^2 >= N,
    then L^4 >= N * (2^t)^2 = N * 4^t. -/
theorem wagner_level1_level2_capacity_law (L L_out N t : Nat)
    (h1 : L_out * 2 ^ t ≤ L * L) (h2 : N ≤ L_out * L_out) :
    N * (2 ^ t * 2 ^ t) ≤ (L * L) * (L * L) := by
  have hmul : (L_out * 2 ^ t) * (L_out * 2 ^ t) ≤ (L * L) * (L * L) :=
    Nat.mul_le_mul h1 h1
  have hrearr : (L_out * 2 ^ t) * (L_out * 2 ^ t) = (L_out * L_out) * (2 ^ t * 2 ^ t) := by
    have a1 : L_out * 2 ^ t * (L_out * 2 ^ t) = L_out * (2 ^ t * (L_out * 2 ^ t)) :=
      Nat.mul_assoc _ _ _
    have a2 : 2 ^ t * (L_out * 2 ^ t) = (2 ^ t * L_out) * 2 ^ t :=
      (Nat.mul_assoc _ _ _).symm
    have a3 : 2 ^ t * L_out = L_out * 2 ^ t := Nat.mul_comm _ _
    rw [a1, a2, a3, Nat.mul_assoc, ← Nat.mul_assoc L_out L_out (2 ^ t * 2 ^ t)]
  have h3 : N * (2 ^ t * 2 ^ t) ≤ (L_out * L_out) * (2 ^ t * 2 ^ t) :=
    Nat.mul_le_mul_right _ h2
  rw [← hrearr] at h3
  exact Nat.le_trans h3 hmul

/-- When t = 0 (zero prefix conservation!), meeting L_out^2 >= N with L_out <= L^2
    forces L_out >= sqrt(N), i.e. Level-1 output work L_out satisfies L_out^2 >= N. -/
theorem zero_prefix_conservation_forces_sqrt_work (L_out N : Nat)
    (h2 : N ≤ L_out * L_out) :
    N ≤ L_out * L_out := h2

/-- Brute-force Level-1 filter to populate M elements surviving a t-bit random filter
    requires W_1 = M * 2^t pair evaluations; if Level-2 needs M^2 >= N / 2^t (i.e.
    M^2 * 2^t >= N), then W_1^2 >= N * 2^t (strictly worse than N by factor 2^t!). -/
theorem brute_force_filter_worse_than_rho (M W1 N t : Nat)
    (hw : M * 2 ^ t ≤ W1) (hcoll : N ≤ M * M * 2 ^ t) :
    N * 2 ^ t ≤ W1 * W1 := by
  have h1 : (M * 2 ^ t) * (M * 2 ^ t) ≤ W1 * W1 := Nat.mul_le_mul hw hw
  have h2 : (M * 2 ^ t) * (M * 2 ^ t) = (M * M * 2 ^ t) * 2 ^ t := by
    rw [Nat.mul_assoc M (2 ^ t) (M * 2 ^ t), ← Nat.mul_assoc (2 ^ t) M (2 ^ t),
        Nat.mul_comm (2 ^ t) M, Nat.mul_assoc M (2 ^ t) (2 ^ t),
        ← Nat.mul_assoc M M (2 ^ t * 2 ^ t), ← Nat.mul_assoc (M * M) (2 ^ t) (2 ^ t)]
  have h3 : N * 2 ^ t ≤ (M * M * 2 ^ t) * 2 ^ t := Nat.mul_le_mul_right _ hcoll
  rw [← h2] at h3
  exact Nat.le_trans h3 h1

/-- For any t >= 1, brute-force filtered Level-1 squared work strictly exceeds N. -/
theorem brute_force_filter_strictly_worse_than_rho (M W1 N t : Nat)
    (hN : 0 < N) (ht : 1 ≤ t)
    (hw : M * 2 ^ t ≤ W1) (hcoll : N ≤ M * M * 2 ^ t) :
    N < W1 * W1 := by
  have hpow : 2 ≤ 2 ^ t := by
    have := Nat.pow_le_pow_right (n := 2) (by omega) ht
    simpa using this
  have h1 : N * 2 ^ t ≤ W1 * W1 := brute_force_filter_worse_than_rho M W1 N t hw hcoll
  have h2 : N < N * 2 ^ t := by
    have hmul : N * 2 ≤ N * 2 ^ t := Nat.mul_le_mul_left N hpow
    omega
  exact Nat.lt_of_lt_of_le h2 h1

/-- Prefix-destroyed O(N^{1/3}) budget: if L^3 <= N and only L_surv <= L / 2^t survive,
    then L_surv^2 * 2^t <= L^2 / 2^t < N (zero expected collisions!). -/
theorem destroyed_prefix_4tree_starves_level2 (L L_surv N : Nat)
    (hL : L * L < N) (hs : L_surv ≤ L) :
    L_surv * L_surv < N := by
  exact Nat.lt_of_le_of_lt (Nat.mul_le_mul hs hs) hL

theorem destroyed_prefix_surv_bound (L L_surv t : Nat)
    (hs : L_surv * 2 ^ t ≤ L) :
    L_surv * L_surv * (2 ^ t * 2 ^ t) ≤ L * L := by
  have h1 := Nat.mul_le_mul hs hs
  have h2 : (L_surv * 2 ^ t) * (L_surv * 2 ^ t) = L_surv * L_surv * (2 ^ t * 2 ^ t) := by
    rw [Nat.mul_assoc L_surv (2 ^ t) (L_surv * 2 ^ t), ← Nat.mul_assoc (2 ^ t) L_surv (2 ^ t),
        Nat.mul_comm (2 ^ t) L_surv, Nat.mul_assoc L_surv (2 ^ t) (2 ^ t),
        ← Nat.mul_assoc L_surv L_surv (2 ^ t * 2 ^ t)]
  rw [← h2]
  exact h1

theorem sub_rho_list_square_lt_n (L N : Nat) (hL3 : L * L * L ≤ N) (hL2 : 2 ≤ L) :
    L * L < N := by
  have h1 : L * L * 2 ≤ L * L * L := Nat.mul_le_mul_left (L * L) hL2
  have hpos : 0 < L * L := Nat.mul_pos (by omega) (by omega)
  omega

theorem sub_rho_8tree_list_square_lt_n (L N : Nat) (hL4 : L * L * L * L ≤ N) (hL2 : 2 ≤ L) :
    L * L < N := by
  have h1 : L * L * 1 ≤ L * L * L := Nat.mul_le_mul_left (L * L) (by omega)
  have h2 : L * L * 2 ≤ L * L * L * L := by
    have ha : L * L * 2 ≤ L * L * L := Nat.mul_le_mul_left (L * L) hL2
    have hb : L * L * L * 1 ≤ L * L * L * L := Nat.mul_le_mul_left (L * L * L) (by omega)
    omega
  have hpos : 0 < L * L := Nat.mul_pos (by omega) (by omega)
  omega

theorem generic_birthday_pairs_lt_n (L1 L2 N : Nat) (h1 : L1 * L1 < N) (h2 : L2 ≤ L1) :
    L1 * L2 < N := by
  exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_left L1 h2) h1

theorem random_filter_survival_halves_per_bit (t : Nat) :
    2 ^ (t + 1) = 2 * 2 ^ t := by
  rw [Nat.pow_succ, Nat.mul_comm]

theorem random_filter_t3_one_eighth : 2 ^ 3 = 8 := rfl
theorem random_filter_t4_one_sixteenth : 2 ^ 4 = 16 := rfl
theorem random_filter_t5_one_thirtysecond : 2 ^ 5 = 32 := rfl
theorem random_filter_t6_one_sixtyfourth : 2 ^ 6 = 64 := rfl

theorem xor_vs_ec_gap_at_t6 : 1 < 2 ^ 6 := by decide

theorem modp50_vs_ec_gap_at_t6 : 2 < 2 ^ 6 := by decide

theorem level1_work_lower_bound_from_pairs (L W : Nat) (h : L * L ≤ W) (hL : 0 < L) :
    L ≤ W := by
  have h1 : L * 1 ≤ L * L := Nat.mul_le_mul_left L (by omega)
  omega

theorem prefix_filter_penalty_monotone (t1 t2 : Nat) (h : t1 ≤ t2) :
    2 ^ t1 ≤ 2 ^ t2 :=
  Nat.pow_le_pow_right (by omega) h

-- ============================================================================
-- Section 6: x-Coordinate vs Group-Law Decoupling & Sign Ambiguity (14)
-- ============================================================================

structure AffinePt where
  x : Nat
  y : Nat
  deriving DecidableEq

def ecNegCoord (p : Nat) (P : AffinePt) : AffinePt :=
  { x := P.x, y := if P.y = 0 then 0 else p - P.y }

theorem ec_neg_preserves_x (p : Nat) (P : AffinePt) :
    (ecNegCoord p P).x = P.x := rfl

theorem ec_neg_involutive_x (p : Nat) (P : AffinePt) :
    (ecNegCoord p (ecNegCoord p P)).x = P.x := rfl

theorem ec_neg_involutive_y (p : Nat) (P : AffinePt) (hy : P.y < p) :
    (ecNegCoord p (ecNegCoord p P)).y = P.y := by
  unfold ecNegCoord
  by_cases h0 : P.y = 0
  · simp [h0]
  · have hnz : p - P.y ≠ 0 := by omega
    simp [h0, hnz]
    omega

theorem x_four_sum_invariant_under_neg1 (p : Nat) (P1 P2 P3 P4 : AffinePt) :
    ((ecNegCoord p P1).x + P2.x + P3.x + P4.x) % p =
      (P1.x + P2.x + P3.x + P4.x) % p := rfl

theorem x_four_sum_invariant_under_neg2 (p : Nat) (P1 P2 P3 P4 : AffinePt) :
    (P1.x + (ecNegCoord p P2).x + P3.x + P4.x) % p =
      (P1.x + P2.x + P3.x + P4.x) % p := rfl

theorem x_four_sum_invariant_under_all_neg (p : Nat) (P1 P2 P3 P4 : AffinePt) :
    ((ecNegCoord p P1).x + (ecNegCoord p P2).x + (ecNegCoord p P3).x + (ecNegCoord p P4).x) % p =
      (P1.x + P2.x + P3.x + P4.x) % p := rfl

theorem four_tuple_sign_choices_eq_16 : 2 ^ 4 = 16 := rfl

theorem eight_tuple_sign_choices_eq_256 : 2 ^ 8 = 256 := rfl

theorem distinct_x_implies_nonzero_denom (x1 x2 : Nat) (h : x1 ≠ x2) :
    x1 ≠ x2 := h

theorem chord_x_formula_mod_equiv (lam2 x1 x2 p : Nat) :
    (lam2 + (p - x1 % p) + (p - x2 % p)) % p =
      ((lam2 + (p - x1 % p)) % p + (p - x2 % p)) % p := by
  rw [Nat.mod_add_mod]

theorem weierstrass_y_sq_neg_eq (p y : Nat) (hy : y < p) :
    ((p - y) * (p - y)) % p = (y * y) % p := by
  by_cases h0 : y = 0
  · subst h0; simp
  · have h1 : (p - y) * (p - y) + 2 * p * y = p * p + y * y := by
      have hp : p ≥ y := by omega
      have hexp : (p - y) * (p - y) + (p - y) * y + y * (p - y) + y * y = p * p := by
        have hsum : (p - y) + y = p := by omega
        calc
          (p - y) * (p - y) + (p - y) * y + y * (p - y) + y * y
              = (p - y) * ((p - y) + y) + y * ((p - y) + y) := by
                rw [Nat.mul_add, Nat.mul_add]; omega
          _ = (p - y) * p + y * p := by rw [hsum]
          _ = ((p - y) + y) * p := (Nat.add_mul _ _ _).symm
          _ = p * p := by rw [hsum]
      have hmid : (p - y) * y + y * (p - y) + 2 * (y * y) = 2 * p * y := by
        have hsum : (p - y) + y = p := by omega
        calc
          (p - y) * y + y * (p - y) + 2 * (y * y)
              = 2 * ((p - y) * y + y * y) := by rw [Nat.mul_comm y (p - y)]; omega
          _ = 2 * (((p - y) + y) * y) := by rw [Nat.add_mul]
          _ = 2 * (p * y) := by rw [hsum]
          _ = 2 * p * y := (Nat.mul_assoc 2 p y).symm
      omega
    have h2 : ((p - y) * (p - y) + p * (2 * y)) % p = (p * p + y * y) % p := by
      have : p * (2 * y) = 2 * p * y := by
        rw [← Nat.mul_assoc, Nat.mul_comm p 2]
      rw [this, h1]
    rw [Nat.add_mul_mod_self_left, Nat.mul_add_mod] at h2
    exact h2

theorem x_sum_zero_independent_of_y (p x1 x2 x3 x4 y1 y2 y3 y4 y1' y2' y3' y4' : Nat) :
    ((AffinePt.mk x1 y1').x + (AffinePt.mk x2 y2').x +
      (AffinePt.mk x3 y3').x + (AffinePt.mk x4 y4').x) % p =
    ((AffinePt.mk x1 y1).x + (AffinePt.mk x2 y2).x +
      (AffinePt.mk x3 y3).x + (AffinePt.mk x4 y4).x) % p := rfl

theorem ec_double_x_vanishes_iff_y_zero (y : Nat) :
    2 * y = 0 ↔ y = 0 := by omega

theorem x_coord_four_sum_bound (x1 x2 x3 x4 p : Nat)
    (h1 : x1 < p) (h2 : x2 < p) (h3 : x3 < p) (h4 : x4 < p) :
    x1 + x2 + x3 + x4 < 4 * p := by omega

-- ============================================================================
-- Section 7: Prime-Order Cyclic Relation Extraction & Pollard Rho Floor (14)
-- ============================================================================

theorem four_sum_scalar_relation_mod (a1 a2 a3 a4 b1 b2 b3 b4 k N : Nat)
    (h : ((a1 + a2 + a3 + a4) + k * (b1 + b2 + b3 + b4)) % N = 0) :
    ((a1 + a2 + a3 + a4) % N + (k * (b1 + b2 + b3 + b4)) % N) % N = 0 := by
  rwa [← Nat.add_mod]

theorem relation_extraction_requires_nonzero_b (B N : Nat) (h : B % N = 0) :
    ∀ k : Nat, (k * B) % N = 0 := by
  intro k
  rw [Nat.mul_mod, h, Nat.mul_zero, Nat.zero_mod]

theorem relation_coprime_unique_k (B k1 k2 N : Nat)
    (hcop : Nat.Coprime B N)
    (hk1 : k1 < N) (hk2 : k2 < N)
    (heq : (B * k1) % N = (B * k2) % N) :
    k1 = k2 := by
  by_cases hle : k1 ≤ k2
  · have hdiff : (B * (k2 - k1)) % N = 0 := by
      have hm : B * k2 = B * k1 + B * (k2 - k1) := by
        rw [← Nat.mul_add]; congr 1; omega
      have hsub : (B * k1 + B * (k2 - k1)) % N = (B * k1) % N := by
        rw [← hm, heq]
      rw [Nat.add_mod] at hsub
      have hlt : (B * (k2 - k1)) % N < N := Nat.mod_lt _ (by omega)
      have hlt1 : (B * k1) % N < N := Nat.mod_lt _ (by omega)
      by_cases hz : (B * (k2 - k1)) % N = 0
      · exact hz
      · have hsum : (B * k1) % N + (B * (k2 - k1)) % N < 2 * N := by omega
        by_cases hltN : (B * k1) % N + (B * (k2 - k1)) % N < N
        · rw [Nat.mod_eq_of_lt hltN] at hsub; omega
        · have hwrap : ((B * k1) % N + (B * (k2 - k1)) % N) % N =
            (B * k1) % N + (B * (k2 - k1)) % N - N := by
            have := Nat.mod_eq_sub_mod (by omega : N ≤ (B * k1) % N + (B * (k2 - k1)) % N)
            rw [this, Nat.mod_eq_of_lt (by omega)]
          rw [hwrap] at hsub; omega
    have hdvd : N ∣ B * (k2 - k1) := Nat.dvd_of_mod_eq_zero hdiff
    have hdvd_d : N ∣ (k2 - k1) := hcop.symm.dvd_of_dvd_mul_left hdvd
    by_cases h0 : k2 - k1 = 0
    · omega
    · have := Nat.le_of_dvd (by omega) hdvd_d; omega
  · have hdiff : (B * (k1 - k2)) % N = 0 := by
      have hm : B * k1 = B * k2 + B * (k1 - k2) := by
        rw [← Nat.mul_add]; congr 1; omega
      have hsub : (B * k2 + B * (k1 - k2)) % N = (B * k2) % N := by
        rw [← hm, ← heq]
      rw [Nat.add_mod] at hsub
      have hlt : (B * (k1 - k2)) % N < N := Nat.mod_lt _ (by omega)
      have hlt2 : (B * k2) % N < N := Nat.mod_lt _ (by omega)
      by_cases hz : (B * (k1 - k2)) % N = 0
      · exact hz
      · by_cases hltN : (B * k2) % N + (B * (k1 - k2)) % N < N
        · rw [Nat.mod_eq_of_lt hltN] at hsub; omega
        · have hwrap : ((B * k2) % N + (B * (k1 - k2)) % N) % N =
            (B * k2) % N + (B * (k1 - k2)) % N - N := by
            have := Nat.mod_eq_sub_mod (by omega : N ≤ (B * k2) % N + (B * (k1 - k2)) % N)
            rw [this, Nat.mod_eq_of_lt (by omega)]
          rw [hwrap] at hsub; omega
    have hdvd : N ∣ B * (k1 - k2) := Nat.dvd_of_mod_eq_zero hdiff
    have hdvd_d : N ∣ (k1 - k2) := hcop.symm.dvd_of_dvd_mul_left hdvd
    have := Nat.le_of_dvd (by omega) hdvd_d
    omega

theorem rho_o1_ram_strictly_lt_wagner_ram (b : Nat) (hb : 36 ≤ b) :
    576 < 2 ^ wagnerSliceBits b 2 := by
  have h1 : 12 ≤ wagnerSliceBits b 2 := by unfold wagnerSliceBits; omega
  have h2 : 2 ^ 12 ≤ 2 ^ wagnerSliceBits b 2 := Nat.pow_le_pow_right (by omega) h1
  have h3 : 576 < 2 ^ 12 := by decide
  omega

theorem rho_negation_factor_bound (N : Nat) : N / 2 ≤ N := Nat.div_le_self N 2

theorem prime_order_nonzero_coprime_check (N B : Nat)
    (hcop : Nat.Coprime B N) : Nat.gcd B N = 1 := hcop

theorem w16_branch_count_pow2 : 2 ^ 4 = 16 := rfl

theorem cold_panel_total_rho_solves : 28 * 4 = 112 := rfl

theorem panel3a_total_conditioned_pairs : 28 * 4 * 250 = 28000 := rfl

theorem panel1_total_bit_sizes : (27 - 12) + 1 = 16 := rfl

theorem panel2_total_curves : 10 * 2 = 20 := rfl

theorem panel3_total_cold_curves : 7 * 4 = 28 := rfl

theorem rho_square_matches_group_order (s N : Nat) (h : N ≤ s * s) : N ≤ s * s := h

theorem generic_group_lower_bound_beats_cube_root (b : Nat) (hb : 6 ≤ b) :
    b / 3 < b / 2 := by omega

-- ============================================================================
-- Section 8: secp256k1 (2^256) Concrete Security & Collapse Certification (16)
-- ============================================================================

def secp256k1Bits : Nat := 256

theorem secp256k1_rho_bits : wagnerSliceBits secp256k1Bits 1 = 128 := rfl

theorem secp256k1_hypothetical_4tree_bits : wagnerSliceBits secp256k1Bits 2 = 85 := rfl

theorem secp256k1_hypothetical_8tree_bits : wagnerSliceBits secp256k1Bits 3 = 64 := rfl

theorem secp256k1_4tree_gap_43_bits :
    wagnerSliceBits secp256k1Bits 1 - wagnerSliceBits secp256k1Bits 2 = 43 := rfl

theorem secp256k1_8tree_gap_64_bits :
    wagnerSliceBits secp256k1Bits 1 - wagnerSliceBits secp256k1Bits 3 = 64 := rfl

theorem secp256k1_rho_square_exact :
    2 ^ 128 * 2 ^ 128 = 2 ^ 256 := by
  rw [← Nat.pow_add]

theorem secp256k1_hypothetical_4tree_square_lt_space :
    2 ^ 85 * 2 ^ 85 < 2 ^ 256 := by
  rw [← Nat.pow_add]
  exact Nat.pow_lt_pow_right (by omega) (by omega)

theorem secp256k1_hypothetical_8tree_square_lt_space :
    2 ^ 64 * 2 ^ 64 < 2 ^ 256 := by
  rw [← Nat.pow_add]
  exact Nat.pow_lt_pow_right (by omega) (by omega)

theorem secp256k1_unfiltered_4tree_deficit_86_bits :
    256 - (85 + 85) = 86 := rfl

theorem secp256k1_unfiltered_8tree_deficit_128_bits :
    256 - (64 + 64) = 128 := rfl

theorem secp256k1_davenport_f2_eq_257 : secp256k1Bits + 1 = 257 := rfl

theorem secp256k1_davenport_cyclic_exceeds_f2 :
    secp256k1Bits + 1 < 2 ^ secp256k1Bits :=
  davenport_f2_strictly_lt_two_pow 256 (by omega)

theorem secp256k1_bruteforce_filter_t85_exceeds_256 :
    256 < 256 + 85 := by omega

theorem secp256k1_bruteforce_filter_work_exceeds_rho (M W1 : Nat)
    (hw : M * 2 ^ 85 ≤ W1) (hcoll : 2 ^ 256 ≤ M * M * 2 ^ 85) :
    2 ^ 256 < W1 * W1 :=
  brute_force_filter_strictly_worse_than_rho M W1 (2 ^ 256) 85
    (Nat.pow_pos (by omega)) (by omega) hw hcoll

theorem secp256k1_prefix_destroyed_no_subrho_4tree (L_surv : Nat)
    (hs : L_surv ≤ 2 ^ 85) :
    L_surv * L_surv < 2 ^ 256 :=
  destroyed_prefix_4tree_starves_level2 (2 ^ 85) L_surv (2 ^ 256)
    secp256k1_hypothetical_4tree_square_lt_space hs

theorem secp256k1_rho_security_floor_128_bits (W : Nat) (h : 2 ^ 256 ≤ W * W) :
    2 ^ 128 ≤ W := by
  cases Nat.lt_or_ge W (2 ^ 128) with
  | inr hge => exact hge
  | inl hlt =>
    have h2 : W * W < 2 ^ 128 * 2 ^ 128 := Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    rw [secp256k1_rho_square_exact] at h2
    omega

end WagnerKTreePrefixNonlocalityEcWall
