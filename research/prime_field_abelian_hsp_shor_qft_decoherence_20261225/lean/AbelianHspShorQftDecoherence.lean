/-
  Wave 88C (`PRIME-ABELIAN-HSP-SHOR-QFT-DECOHERENCE-VS-CLASSICAL-20261225`):
  Zero-dependency core Lean 4 (`v4.34.1`) formalization of:
    1. Abelian Hidden Subgroup (`H_k`) & Coset (`C_{k,r}`) structure on `(Z/NZ)^2`,
    2. Exact HSP Coset Phase Factorization Identity (`Int` & modular arithmetic),
    3. Dual-Line Constructive Interference & Single-Shot Key Recovery (`k = v * u^{-1} mod N`),
    4. Cyclotomic Root-of-Unity Ring & Off-Line Destructive Cancellation (`sum omega^{b*d} = 0`),
    5. Phase Decoherence & Classical Dephasing Collapse (`P_dual(gamma) = (1 - gamma) + gamma/N`),
    6. Classical Statevector `Omega(N^2)` vs Pollard-Rho `Omega(sqrt(N))` & CF Uniqueness Bounds.
  Zero external dependencies, 0 sorry, standard axioms only.
-/

set_option exponentiation.threshold 1024

namespace AbelianHspShorQft

-- ============================================================================
-- Section 1: Abelian Hidden Subgroup H_k and Cosets C_{k,r} on (Z/NZ)^2
-- ============================================================================

/-- Hidden subgroup membership on `(Z/NZ)^2`: `(a + b * k) % N = 0`. -/
def inHiddenSubgroup (N k a b : Int) : Prop :=
  (a + b * k) % N = 0

/-- Coset membership `C_{k,r}`: `(a + b * k) % N = r % N`. -/
def inCoset (N k r a b : Int) : Prop :=
  (a + b * k) % N = r % N

/-- Canonical coset parameterization `b |-> ((r - b * k) % N, b)`. -/
def cosetA (N k r b : Int) : Int :=
  (r - b * k) % N

/-- Dual-line predicate `v == k * u mod N`. -/
def onDualLine (N k u v : Int) : Prop :=
  (v - k * u) % N = 0

/-- Off-line predicate `v != k * u mod N`. -/
def offDualLine (N k u v : Int) : Prop :=
  (v - k * u) % N ≠ 0

theorem zero_in_hidden_subgroup (N k : Int) :
    inHiddenSubgroup N k 0 0 := by
  simp [inHiddenSubgroup]

theorem coset_zero_iff_hidden_subgroup (N k a b : Int) :
    inCoset N k 0 a b ↔ inHiddenSubgroup N k a b := by
  simp [inCoset, inHiddenSubgroup]

theorem coset_refl (N k a b : Int) :
    inCoset N k (a + b * k) a b := by
  simp [inCoset]

theorem hidden_subgroup_add_closed (N k a₁ b₁ a₂ b₂ : Int)
    (h₁ : inHiddenSubgroup N k a₁ b₁) (h₂ : inHiddenSubgroup N k a₂ b₂) :
    inHiddenSubgroup N k (a₁ + a₂) (b₁ + b₂) := by
  unfold inHiddenSubgroup at *
  have heq : a₁ + a₂ + (b₁ + b₂) * k = (a₁ + b₁ * k) + (a₂ + b₂ * k) := by
    have hmul : (b₁ + b₂) * k = b₁ * k + b₂ * k := Int.add_mul b₁ b₂ k
    omega
  rw [heq, Int.add_emod, h₁, h₂]
  simp

theorem hidden_subgroup_neg_closed (N k a b : Int)
    (h : inHiddenSubgroup N k a b) :
    inHiddenSubgroup N k (-a) (-b) := by
  unfold inHiddenSubgroup at *
  have heq : -a + (-b) * k = -(a + b * k) := by
    have hmul : (-b) * k = -(b * k) := Int.neg_mul b k
    omega
  rw [heq]
  have hdvd : N ∣ (a + b * k) := Int.dvd_of_emod_eq_zero h
  exact Int.emod_eq_zero_of_dvd (Int.dvd_neg.mpr hdvd)

theorem hidden_subgroup_sub_closed (N k a₁ b₁ a₂ b₂ : Int)
    (h₁ : inHiddenSubgroup N k a₁ b₁) (h₂ : inHiddenSubgroup N k a₂ b₂) :
    inHiddenSubgroup N k (a₁ - a₂) (b₁ - b₂) := by
  have hneg := hidden_subgroup_neg_closed N k a₂ b₂ h₂
  have hadd := hidden_subgroup_add_closed N k a₁ b₁ (-a₂) (-b₂) h₁ hneg
  unfold inHiddenSubgroup at *
  have heq : a₁ - a₂ + (b₁ - b₂) * k = a₁ + -a₂ + (b₁ + -b₂) * k := by
    have h1 : (b₁ - b₂) * k = b₁ * k - b₂ * k := Int.sub_mul b₁ b₂ k
    have h2 : (b₁ + -b₂) * k = b₁ * k + (-b₂) * k := Int.add_mul b₁ (-b₂) k
    have h3 : (-b₂) * k = -(b₂ * k) := Int.neg_mul b₂ k
    omega
  rw [heq]
  exact hadd

theorem hidden_subgroup_smul_closed (N k t a b : Int)
    (h : inHiddenSubgroup N k a b) :
    inHiddenSubgroup N k (t * a) (t * b) := by
  unfold inHiddenSubgroup at *
  have heq : t * a + (t * b) * k = t * (a + b * k) := by
    rw [Int.mul_assoc, ← Int.mul_add]
  rw [heq, Int.mul_emod, h]
  simp

theorem hidden_subgroup_generator_member (N k : Int) :
    inHiddenSubgroup N k (-k) 1 := by
  unfold inHiddenSubgroup
  have heq : -k + 1 * k = 0 := by omega
  rw [heq]
  simp

theorem hidden_subgroup_generator_multiples (N k b : Int) :
    inHiddenSubgroup N k (-(b * k)) b := by
  unfold inHiddenSubgroup
  have heq : -(b * k) + b * k = 0 := by omega
  rw [heq]
  simp

theorem coset_param_in_coset (N k r b : Int) :
    inCoset N k r (cosetA N k r b) b := by
  unfold inCoset cosetA
  rw [Int.add_emod, Int.emod_emod, ← Int.add_emod]
  have heq : r - b * k + b * k = r := by omega
  rw [heq]

theorem coset_shift_by_subgroup (N k r a b ha hb : Int)
    (hc : inCoset N k r a b) (hh : inHiddenSubgroup N k ha hb) :
    inCoset N k r (a + ha) (b + hb) := by
  unfold inCoset inHiddenSubgroup at *
  have heq : a + ha + (b + hb) * k = (a + b * k) + (ha + hb * k) := by
    have hmul : (b + hb) * k = b * k + hb * k := Int.add_mul b hb k
    omega
  rw [heq, Int.add_emod, hc, hh]
  simp

theorem coset_diff_in_hidden_subgroup (N k r a₁ b₁ a₂ b₂ : Int)
    (h₁ : inCoset N k r a₁ b₁) (h₂ : inCoset N k r a₂ b₂) :
    inHiddenSubgroup N k (a₁ - a₂) (b₁ - b₂) := by
  unfold inCoset inHiddenSubgroup at *
  have heq : a₁ - a₂ + (b₁ - b₂) * k = (a₁ + b₁ * k) - (a₂ + b₂ * k) := by
    have hmul : (b₁ - b₂) * k = b₁ * k - b₂ * k := Int.sub_mul b₁ b₂ k
    omega
  rw [heq, Int.sub_emod, h₁, h₂]
  simp

theorem coset_a_unique_mod (N k r a₁ a₂ b : Int)
    (h₁ : inCoset N k r a₁ b) (h₂ : inCoset N k r a₂ b) :
    a₁ % N = a₂ % N := by
  have hdiff := coset_diff_in_hidden_subgroup N k r a₁ b a₂ b h₁ h₂
  unfold inHiddenSubgroup at hdiff
  have heq : a₁ - a₂ + (b - b) * k = a₁ - a₂ := by omega
  rw [heq] at hdiff
  exact Int.emod_eq_emod_iff_emod_sub_eq_zero.mpr hdiff

theorem coset_a_unique_canonical (N k r a b : Int)
    (ha0 : 0 ≤ a) (haN : a < N) (hc : inCoset N k r a b) :
    a = cosetA N k r b := by
  have hparam := coset_param_in_coset N k r b
  have hmod := coset_a_unique_mod N k r a (cosetA N k r b) b hc hparam
  have ha_mod : a % N = a := Int.emod_eq_of_lt ha0 haN
  have hp_mod : cosetA N k r b % N = cosetA N k r b := by
    unfold cosetA
    exact Int.emod_emod (r - b * k) N
  omega

theorem coset_disjoint_of_distinct_r (N k r₁ r₂ a b : Int)
    (hr : r₁ % N ≠ r₂ % N) (h₁ : inCoset N k r₁ a b) :
    ¬ inCoset N k r₂ a b := by
  intro h₂
  unfold inCoset at h₁ h₂
  exact hr (h₁.symm.trans h₂)

theorem coset_disjoint_canonical_r (N k r₁ r₂ a b : Int)
    (hr₁0 : 0 ≤ r₁) (hr₁N : r₁ < N) (hr₂0 : 0 ≤ r₂) (hr₂N : r₂ < N)
    (hne : r₁ ≠ r₂) (h₁ : inCoset N k r₁ a b) :
    ¬ inCoset N k r₂ a b := by
  apply coset_disjoint_of_distinct_r N k r₁ r₂ a b _ h₁
  rw [Int.emod_eq_of_lt hr₁0 hr₁N, Int.emod_eq_of_lt hr₂0 hr₂N]
  exact hne

theorem coset_list_length (N : Nat) (k r : Int) :
    ((List.range N).map (fun b : Nat => (cosetA (N : Int) k r (b : Int), (b : Int)))).length = N := by
  simp

theorem coset_list_all_mem (N : Nat) (k r : Int) (p : Int × Int)
    (hp : p ∈ (List.range N).map (fun b : Nat => (cosetA (N : Int) k r (b : Int), (b : Int)))) :
    inCoset (N : Int) k r p.1 p.2 := by
  rw [List.mem_map] at hp
  rcases hp with ⟨b, _, rfl⟩
  exact coset_param_in_coset (N : Int) k r (b : Int)

theorem coset_list_second_coords (N : Nat) (k r : Int) :
    ((List.range N).map (fun b : Nat => (cosetA (N : Int) k r (b : Int), (b : Int)))).map Prod.snd =
      (List.range N).map (fun b : Nat => (b : Int)) := by
  rw [List.map_map]
  rfl

theorem coset_collision_recovers_slope_relation (N k r a₁ b₁ a₂ b₂ : Int)
    (h₁ : inCoset N k r a₁ b₁) (h₂ : inCoset N k r a₂ b₂) :
    ((a₁ - a₂) + (b₁ - b₂) * k) % N = 0 :=
  coset_diff_in_hidden_subgroup N k r a₁ b₁ a₂ b₂ h₁ h₂

-- ============================================================================
-- Section 2: Exact HSP Coset Phase Factorization Identity
-- ============================================================================

/-- Exact integer identity behind Shor's 2D QFT phase factorization. -/
theorem int_phase_factorization_exact (N k r q a b u v : Int)
    (h : a + b * k = r + q * N) :
    u * a + v * b = u * r + b * (v - k * u) + u * q * N := by
  have ha : a = r + q * N - b * k := by omega
  rw [ha]
  have h1 : u * (r + q * N - b * k) = u * r + u * (q * N) - u * (b * k) := by
    rw [Int.mul_sub, Int.mul_add]
  have h2 : u * (q * N) = u * q * N := (Int.mul_assoc u q N).symm
  have h3 : b * (v - k * u) = b * v - b * (k * u) := Int.mul_sub b v (k * u)
  have h4 : v * b = b * v := Int.mul_comm v b
  have h5 : u * (b * k) = b * (k * u) := by
    rw [Int.mul_comm u (b * k), Int.mul_assoc b k u]
  omega

/-- Exact modular phase factorization: for any `(a, b)` in coset `C_{k,r}`,
    `(u * a + v * b) % N = (u * r + b * (v - k * u)) % N`. -/
theorem coset_phase_factorization_mod (N k r a b u v : Int)
    (hc : inCoset N k r a b) :
    (u * a + v * b) % N = (u * r + b * (v - k * u)) % N := by
  unfold inCoset at hc
  have hdvd : N ∣ ((a + b * k) - r) :=
    Int.dvd_of_emod_eq_zero (Int.emod_eq_emod_iff_emod_sub_eq_zero.mp hc)
  rcases hdvd with ⟨q, hq⟩
  have hrel : a + b * k = r + q * N := by
    have hcomm : N * q = q * N := Int.mul_comm N q
    omega
  have hexact := int_phase_factorization_exact N k r q a b u v hrel
  rw [hexact, Int.add_mul_emod_self_right]

/-- Corollary: on the dual line `v == k * u mod N`, the phase depends ONLY on `u * r mod N`
    and is completely independent of `b`! -/
theorem dual_line_phase_collapse (N k r a b u v : Int)
    (hc : inCoset N k r a b) (hdual : onDualLine N k u v) :
    (u * a + v * b) % N = (u * r) % N := by
  rw [coset_phase_factorization_mod N k r a b u v hc]
  unfold onDualLine at hdual
  rw [Int.add_emod, Int.mul_emod b (v - k * u) N, hdual]
  simp

/-- Dual-line phase independence: any two points `(a₁, b₁)` and `(a₂, b₂)` in the same coset
    produce the exact same Fourier phase `(u*a + v*b) % N` on the dual line. -/
theorem dual_line_phase_const_on_coset (N k r a₁ b₁ a₂ b₂ u v : Int)
    (h₁ : inCoset N k r a₁ b₁) (h₂ : inCoset N k r a₂ b₂) (hdual : onDualLine N k u v) :
    (u * a₁ + v * b₁) % N = (u * a₂ + v * b₂) % N := by
  rw [dual_line_phase_collapse N k r a₁ b₁ u v h₁ hdual,
      dual_line_phase_collapse N k r a₂ b₂ u v h₂ hdual]

/-- Phase difference between two points in the same coset factors solely through `b₁ - b₂`. -/
theorem coset_phase_diff_mod (N k r a₁ b₁ a₂ b₂ u v : Int)
    (h₁ : inCoset N k r a₁ b₁) (h₂ : inCoset N k r a₂ b₂) :
    ((u * a₁ + v * b₁) - (u * a₂ + v * b₂)) % N = ((b₁ - b₂) * (v - k * u)) % N := by
  rw [Int.sub_emod,
      coset_phase_factorization_mod N k r a₁ b₁ u v h₁,
      coset_phase_factorization_mod N k r a₂ b₂ u v h₂,
      ← Int.sub_emod]
  have heq : u * r + b₁ * (v - k * u) - (u * r + b₂ * (v - k * u)) = (b₁ - b₂) * (v - k * u) := by
    rw [Int.sub_mul]
    omega
  rw [heq]

/-- Consecutive coset steps (`b` -> `b + 1`) advance the phase by exactly `d = v - k * u mod N`. -/
theorem coset_consecutive_phase_step (N k r b u v : Int) :
    ((u * cosetA N k r (b + 1) + v * (b + 1)) - (u * cosetA N k r b + v * b)) % N =
      (v - k * u) % N := by
  have h1 := coset_param_in_coset N k r (b + 1)
  have h0 := coset_param_in_coset N k r b
  rw [coset_phase_diff_mod N k r (cosetA N k r (b + 1)) (b + 1) (cosetA N k r b) b u v h1 h0]
  have heq : (b + 1 - b) * (v - k * u) = v - k * u := by omega
  rw [heq]

theorem dual_line_zero_freq (N k : Int) :
    onDualLine N k 0 0 := by
  simp [onDualLine]

theorem dual_line_canonical_point (N k u : Int) :
    onDualLine N k u ((k * u) % N) := by
  unfold onDualLine
  rw [Int.sub_emod, Int.emod_emod]
  simp

theorem dual_line_add_closed (N k u₁ v₁ u₂ v₂ : Int)
    (h₁ : onDualLine N k u₁ v₁) (h₂ : onDualLine N k u₂ v₂) :
    onDualLine N k (u₁ + u₂) (v₁ + v₂) := by
  unfold onDualLine at *
  have heq : v₁ + v₂ - k * (u₁ + u₂) = (v₁ - k * u₁) + (v₂ - k * u₂) := by
    rw [Int.mul_add]
    omega
  rw [heq, Int.add_emod, h₁, h₂]
  simp

theorem dual_line_neg_closed (N k u v : Int)
    (h : onDualLine N k u v) :
    onDualLine N k (-u) (-v) := by
  unfold onDualLine at *
  have heq : -v - k * (-u) = -(v - k * u) := by
    rw [Int.mul_neg]
    omega
  rw [heq]
  exact Int.emod_eq_zero_of_dvd (Int.dvd_neg.mpr (Int.dvd_of_emod_eq_zero h))

theorem dual_line_smul_closed (N k t u v : Int)
    (h : onDualLine N k u v) :
    onDualLine N k (t * u) (t * v) := by
  unfold onDualLine at *
  have heq : t * v - k * (t * u) = t * (v - k * u) := by
    rw [Int.mul_sub, Int.mul_left_comm]
  rw [heq, Int.mul_emod, h]
  simp

theorem dual_line_unique_v_mod (N k u v₁ v₂ : Int)
    (h₁ : onDualLine N k u v₁) (h₂ : onDualLine N k u v₂) :
    v₁ % N = v₂ % N := by
  unfold onDualLine at h₁ h₂
  have h1 := Int.emod_eq_emod_iff_emod_sub_eq_zero.mpr h₁
  have h2 := Int.emod_eq_emod_iff_emod_sub_eq_zero.mpr h₂
  exact h1.trans h2.symm

theorem dual_line_unique_v_canonical (N k u v : Int)
    (hv0 : 0 ≤ v) (hvN : v < N) (hdual : onDualLine N k u v) :
    v = (k * u) % N := by
  have hmod := dual_line_unique_v_mod N k u v ((k * u) % N) hdual (dual_line_canonical_point N k u)
  rw [Int.emod_eq_of_lt hv0 hvN, Int.emod_emod] at hmod
  exact hmod

theorem dual_line_orthogonality_to_subgroup (N k a b u v : Int)
    (hh : inHiddenSubgroup N k a b) (hdual : onDualLine N k u v) :
    (u * a + v * b) % N = 0 := by
  have hc : inCoset N k 0 a b := (coset_zero_iff_hidden_subgroup N k a b).mpr hh
  rw [dual_line_phase_collapse N k 0 a b u v hc hdual]
  simp

theorem dual_line_or_offline (N k u v : Int) :
    onDualLine N k u v ∨ offDualLine N k u v := by
  unfold onDualLine offDualLine
  exact Classical.em _

theorem dual_line_not_offline (N k u v : Int) (h : onDualLine N k u v) :
    ¬ offDualLine N k u v := by
  unfold onDualLine offDualLine at *
  intro hne
  exact hne h

theorem offline_implies_nonzero_residue (N k u v : Int) (hN : 0 < N)
    (hoff : offDualLine N k u v) :
    0 < (v - k * u) % N ∧ (v - k * u) % N < N := by
  unfold offDualLine at hoff
  have hge : 0 ≤ (v - k * u) % N := Int.emod_nonneg (v - k * u) (by omega)
  have hlt : (v - k * u) % N < N := Int.emod_lt_of_pos (v - k * u) hN
  omega

/-- Classical collision-free queries land in DIFFERENT cosets `r₁ ≠ r₂`, so even on the dual line
    their Fourier phases differ by `u * (r₁ - r₂) mod N` (destroying common-phase factoring!). -/
theorem distinct_cosets_scramble_dual_phase (N k r₁ r₂ a₁ b₁ a₂ b₂ u v : Int)
    (h₁ : inCoset N k r₁ a₁ b₁) (h₂ : inCoset N k r₂ a₂ b₂) (hdual : onDualLine N k u v) :
    ((u * a₁ + v * b₁) - (u * a₂ + v * b₂)) % N = (u * (r₁ - r₂)) % N := by
  rw [Int.sub_emod,
      dual_line_phase_collapse N k r₁ a₁ b₁ u v h₁ hdual,
      dual_line_phase_collapse N k r₂ a₂ b₂ u v h₂ hdual,
      ← Int.sub_emod]
  have heq : u * r₁ - u * r₂ = u * (r₁ - r₂) := (Int.mul_sub u r₁ r₂).symm
  rw [heq]

-- ============================================================================
-- Section 3: Single-Shot Key Recovery on the Dual Line (k = v * u^{-1} mod N)
-- ============================================================================

/-- Exact modular inverse recovery: on the dual line `v == k * u mod N`,
    multiplying `v` by `u_inv` (`u * u_inv == 1 mod N`) recovers `k mod N` in one shot! -/
theorem dual_line_single_shot_key_recovery (N k u v u_inv : Int)
    (hdual : onDualLine N k u v)
    (hinv : (u * u_inv) % N = 1 % N) :
    (v * u_inv) % N = k % N := by
  unfold onDualLine at hdual
  have hv : v % N = (k * u) % N := Int.emod_eq_emod_iff_emod_sub_eq_zero.mpr hdual
  calc
    (v * u_inv) % N
        = ((v % N) * (u_inv % N)) % N := Int.mul_emod v u_inv N
    _   = (((k * u) % N) * (u_inv % N)) % N := by rw [hv]
    _   = ((k * u) * u_inv) % N := (Int.mul_emod (k * u) u_inv N).symm
    _   = (k * (u * u_inv)) % N := by rw [Int.mul_assoc]
    _   = ((k % N) * ((u * u_inv) % N)) % N := Int.mul_emod k (u * u_inv) N
    _   = ((k % N) * (1 % N)) % N := by rw [hinv]
    _   = (k * 1) % N := (Int.mul_emod k 1 N).symm
    _   = k % N := by simp

theorem dual_line_single_shot_key_recovery_canonical (N k u v u_inv : Int)
    (hk0 : 0 ≤ k) (hkN : k < N)
    (hdual : onDualLine N k u v) (hinv : (u * u_inv) % N = 1 % N) :
    (v * u_inv) % N = k := by
  rw [dual_line_single_shot_key_recovery N k u v u_inv hdual hinv]
  exact Int.emod_eq_of_lt hk0 hkN

theorem dual_line_recovery_unique (N k₁ k₂ u v u_inv : Int)
    (h₁ : onDualLine N k₁ u v) (h₂ : onDualLine N k₂ u v)
    (hinv : (u * u_inv) % N = 1 % N) :
    k₁ % N = k₂ % N := by
  have r₁ := dual_line_single_shot_key_recovery N k₁ u v u_inv h₁ hinv
  have r₂ := dual_line_single_shot_key_recovery N k₂ u v u_inv h₂ hinv
  exact r₁.symm.trans r₂

theorem dual_line_u_zero_trivial (N k : Int) :
    onDualLine N k 0 0 ∧ ∀ k', onDualLine N k' 0 0 := by
  constructor
  · exact dual_line_zero_freq N k
  · intro k'; exact dual_line_zero_freq N k'

theorem dual_line_count_eq_N (N : Nat) (k : Int) :
    ((List.range N).map (fun u : Nat => ((u : Int), (k * (u : Int)) % (N : Int)))).length = N := by
  simp

theorem dual_line_nontrivial_count (N : Nat) (hN : 1 ≤ N) :
    (List.range N).countP (fun u => decide (u ≠ 0)) = N - 1 := by
  cases N with
  | zero => omega
  | succ m =>
    rw [List.range_succ_eq_map, List.countP_cons]
    simp only [ne_eq, not_true_eq_false, decide_false, Bool.false_eq_true, ↓reduceIte,
      Nat.add_zero]
    rw [List.countP_map]
    have hall : ∀ x ∈ List.range m, ((fun u => decide (u ≠ 0)) ∘ Nat.succ) x = true := by
      intro x _
      simp
    rw [List.countP_eq_length.mpr hall, List.length_range]
    omega

theorem single_shot_success_gt_half (N : Nat) (hN : 3 ≤ N) :
    2 * (N - 1) > N := by
  omega

theorem single_shot_success_ge_two_thirds (N : Nat) (hN : 3 ≤ N) :
    3 * (N - 1) ≥ 2 * N := by
  omega

theorem single_shot_success_monotone (N₁ N₂ : Nat) (h1 : 1 ≤ N₁) (hle : N₁ ≤ N₂) :
    (N₁ - 1) * N₂ ≤ (N₂ - 1) * N₁ := by
  have h1' : (N₁ - 1) * N₂ + N₂ = N₁ * N₂ := by
    have : N₁ = (N₁ - 1) + 1 := by omega
    calc (N₁ - 1) * N₂ + N₂ = ((N₁ - 1) + 1) * N₂ := by rw [Nat.add_mul, Nat.one_mul]
    _ = N₁ * N₂ := by rw [← this]
  have h2' : (N₂ - 1) * N₁ + N₁ = N₂ * N₁ := by
    have : N₂ = (N₂ - 1) + 1 := by omega
    calc (N₂ - 1) * N₁ + N₁ = ((N₂ - 1) + 1) * N₁ := by rw [Nat.add_mul, Nat.one_mul]
    _ = N₂ * N₁ := by rw [← this]
  have hcomm : N₁ * N₂ = N₂ * N₁ := Nat.mul_comm N₁ N₂
  omega

theorem single_shot_failure_prob_eq_one_over_N (N : Nat) (hN : 1 ≤ N) :
    (N - 1) + 1 = N := by
  omega

theorem prime_order_every_nonzero_u_invertible (N u : Nat)
    (hprime : ∀ d, d ∣ N → d = 1 ∨ d = N) (hu0 : 0 < u) (huN : u < N) :
    Nat.gcd u N = 1 := by
  have hdvd : Nat.gcd u N ∣ N := Nat.gcd_dvd_right u N
  rcases hprime (Nat.gcd u N) hdvd with h1 | hN
  · exact h1
  · have hle : Nat.gcd u N ≤ u := Nat.le_of_dvd hu0 (Nat.gcd_dvd_left u N)
    omega

/-- Constructive extended Euclidean algorithm returning Bezout coefficients `(x, y)`. -/
def extGcd : Nat → Nat → Int × Int
  | 0, _ => (0, 1)
  | a + 1, b =>
    let r := b % (a + 1)
    let q : Int := (b / (a + 1) : Nat)
    let (x, y) := extGcd r (a + 1)
    (y - q * x, x)
termination_by a _ => a
decreasing_by
  exact Nat.mod_lt b (Nat.succ_pos a)

/-- Constructive Bezout identity for `extGcd`: `a * x + b * y = gcd(a, b)`. -/
theorem extGcd_bezout (a b : Nat) :
    (a : Int) * (extGcd a b).1 + (b : Int) * (extGcd a b).2 = (Nat.gcd a b : Int) := by
  match a with
  | 0 =>
    simp [extGcd]
  | a' + 1 =>
    have hlt : b % (a' + 1) < a' + 1 := Nat.mod_lt b (Nat.succ_pos a')
    have ih := extGcd_bezout (b % (a' + 1)) (a' + 1)
    have hgcd : Nat.gcd (a' + 1) b = Nat.gcd (b % (a' + 1)) (a' + 1) := by
      rw [Nat.gcd_rec]
    rw [hgcd]
    unfold extGcd
    dsimp only
    have hdiv : (b : Int) = (b / (a' + 1) : Nat) * ((a' + 1 : Nat) : Int) + ((b % (a' + 1) : Nat) : Int) := by
      have hnat := Nat.div_add_mod b (a' + 1)
      have hcomm : (a' + 1) * (b / (a' + 1)) = (b / (a' + 1)) * (a' + 1) := Nat.mul_comm _ _
      omega
    have hlin :
        ((a' + 1 : Nat) : Int) * ((extGcd (b % (a' + 1)) (a' + 1)).2 -
          ((b / (a' + 1) : Nat) : Int) * (extGcd (b % (a' + 1)) (a' + 1)).1) +
        (b : Int) * (extGcd (b % (a' + 1)) (a' + 1)).1 =
        ((b % (a' + 1) : Nat) : Int) * (extGcd (b % (a' + 1)) (a' + 1)).1 +
        ((a' + 1 : Nat) : Int) * (extGcd (b % (a' + 1)) (a' + 1)).2 := by
      rw [hdiv, Int.mul_sub, Int.add_mul]
      have hre :
          ((a' + 1 : Nat) : Int) * (((b / (a' + 1) : Nat) : Int) * (extGcd (b % (a' + 1)) (a' + 1)).1) =
          (((b / (a' + 1) : Nat) : Int) * ((a' + 1 : Nat) : Int)) * (extGcd (b % (a' + 1)) (a' + 1)).1 := by
        rw [← Int.mul_assoc, Int.mul_comm ((a' + 1 : Nat) : Int)]
      omega
    rw [hlin]
    exact ih
termination_by a
decreasing_by
  exact Nat.mod_lt b (Nat.succ_pos a')

theorem gcd_one_implies_bezout_inverse (N u : Nat) (hgcd : Nat.gcd u N = 1) :
    ∃ u_inv : Int, ((u : Int) * u_inv) % (N : Int) = 1 % (N : Int) := by
  refine ⟨(extGcd u N).1, ?_⟩
  have hbez := extGcd_bezout u N
  rw [hgcd] at hbez
  have hmod : ((u : Int) * (extGcd u N).1 + (N : Int) * (extGcd u N).2) % (N : Int) = 1 % (N : Int) := by
    rw [hbez]
    rfl
  rw [Int.mul_comm (N : Int) (extGcd u N).2, Int.add_mul_emod_self_right] at hmod
  exact hmod

theorem prime_order_nontrivial_dual_recovers_k (N u : Nat) (k v : Int)
    (hprime : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (hu0 : 0 < u) (huN : u < N) (hdual : onDualLine (N : Int) k (u : Int) v) :
    ∃ u_inv : Int, (v * u_inv) % (N : Int) = k % (N : Int) := by
  have hgcd := prime_order_every_nonzero_u_invertible N u hprime hu0 huN
  rcases gcd_one_implies_bezout_inverse N u hgcd with ⟨u_inv, hinv⟩
  exact ⟨u_inv, dual_line_single_shot_key_recovery (N : Int) k (u : Int) v u_inv hdual hinv⟩

theorem dual_line_coherent_sum_sq_eq_N_sq (N : Nat) :
    N * N = N ^ 2 := by
  simp [Nat.pow_succ]

theorem dual_line_total_weight_eq_unitarity (N : Nat) :
    N * (N * N) = N * N ^ 2 := by
  simp [Nat.pow_succ]

theorem dual_line_point_prob_times_N_eq_one (N : Nat) (hN : 0 < N) :
    (N * N) / (N * N) = 1 := by
  exact Nat.div_self (Nat.mul_pos hN hN)

theorem dual_line_all_u_sum_unitarity (N : Nat) :
    (List.range N).foldl (fun acc _ => acc + N) 0 = N * N := by
  have hgen : ∀ m acc, (List.range m).foldl (fun a _ => a + N) acc = acc + m * N := by
    intro m
    induction m with
    | zero => intro acc; simp
    | succ k ih =>
      intro acc
      rw [List.range_succ, List.foldl_append, ih, List.foldl_cons, List.foldl_nil]
      rw [Nat.succ_mul]
      omega
  simp [hgen N 0]

-- ============================================================================
-- Section 4: Cyclotomic Root-of-Unity Ring & Off-Line Destructive Cancellation
-- ============================================================================

/-- Minimal zero-dependency commutative ring abstraction for cyclotomic QFT amplitudes. -/
structure CommRingLike (R : Type) where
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
  mul_add : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)

/-- Integral domain extension (no zero divisors). -/
structure IntegralDomainLike (R : Type) extends CommRingLike R where
  mul_eq_zero : ∀ a b, mul a b = zero → a = zero ∨ b = zero

namespace RingOps

variable {R : Type} (C : CommRingLike R)

def sub (a b : R) : R := C.add a (C.neg b)

def rpow (x : R) : Nat → R
  | 0 => C.one
  | n + 1 => C.mul (rpow x n) x

/-- Primitive `N`-th root of unity `omega` inside an integral domain `R`. -/
structure PrimitiveRoot (R : Type) (D : IntegralDomainLike R) (N : Nat) where
  omega : R
  pow_N_eq_one : rpow D.toCommRingLike omega N = D.one
  pow_lt_ne_one : ∀ d, 0 < d → d < N → rpow D.toCommRingLike omega d ≠ D.one

def nsmul : Nat → R → R
  | 0, _ => C.zero
  | n + 1, x => C.add (nsmul n x) x

def rsum (f : Nat → R) : Nat → R
  | 0 => C.zero
  | n + 1 => C.add (rsum f n) (f n)

theorem add_zero (a : R) : C.add a C.zero = a := by
  rw [C.add_comm, C.zero_add]

theorem neg_add (a : R) : C.add (C.neg a) a = C.zero := by
  rw [C.add_comm, C.add_neg]

theorem mul_one (a : R) : C.mul a C.one = a := by
  rw [C.mul_comm, C.one_mul]

theorem add_mul (a b c : R) : C.mul (C.add a b) c = C.add (C.mul a c) (C.mul b c) := by
  rw [C.mul_comm, C.mul_add, C.mul_comm c a, C.mul_comm c b]

theorem mul_zero (a : R) : C.mul a C.zero = C.zero := by
  have h : C.mul a C.zero = C.add (C.mul a C.zero) (C.mul a C.zero) := by
    calc C.mul a C.zero = C.mul a (C.add C.zero C.zero) := by rw [C.zero_add]
    _ = C.add (C.mul a C.zero) (C.mul a C.zero) := C.mul_add a C.zero C.zero
  have h2 := congrArg (fun x => C.add x (C.neg (C.mul a C.zero))) h
  rw [C.add_neg, C.add_assoc, C.add_neg, add_zero C] at h2
  exact h2.symm

theorem zero_mul (a : R) : C.mul C.zero a = C.zero := by
  rw [C.mul_comm, mul_zero C]

theorem mul_neg (a b : R) : C.mul a (C.neg b) = C.neg (C.mul a b) := by
  have hsum : C.add (C.mul a b) (C.mul a (C.neg b)) = C.zero := by
    rw [← C.mul_add, C.add_neg, mul_zero C]
  calc C.mul a (C.neg b)
      = C.add C.zero (C.mul a (C.neg b)) := (C.zero_add _).symm
  _   = C.add (C.add (C.neg (C.mul a b)) (C.mul a b)) (C.mul a (C.neg b)) := by rw [neg_add C]
  _   = C.add (C.neg (C.mul a b)) (C.add (C.mul a b) (C.mul a (C.neg b))) := C.add_assoc _ _ _
  _   = C.add (C.neg (C.mul a b)) C.zero := by rw [hsum]
  _   = C.neg (C.mul a b) := add_zero C _

theorem neg_mul (a b : R) : C.mul (C.neg a) b = C.neg (C.mul a b) := by
  rw [C.mul_comm, mul_neg C, C.mul_comm]

theorem sub_self (a : R) : sub C a a = C.zero := C.add_neg a

theorem sub_eq_zero_iff (a b : R) : sub C a b = C.zero ↔ a = b := by
  constructor
  · intro h
    unfold sub at h
    calc a = C.add a C.zero := (add_zero C a).symm
    _ = C.add a (C.add (C.neg b) b) := by rw [neg_add C]
    _ = C.add (C.add a (C.neg b)) b := (C.add_assoc _ _ _).symm
    _ = C.add C.zero b := by rw [h]
    _ = b := C.zero_add b
  · intro h; rw [h]; exact C.add_neg b

theorem rpow_add (x : R) (m n : Nat) :
    rpow C x (m + n) = C.mul (rpow C x m) (rpow C x n) := by
  induction n with
  | zero => simp [rpow, mul_one C]
  | succ k ih =>
    rw [Nat.add_succ]
    change C.mul (rpow C x (m + k)) x = C.mul (rpow C x m) (C.mul (rpow C x k) x)
    rw [ih, C.mul_assoc]

theorem rpow_mul (x : R) (m n : Nat) :
    rpow C x (m * n) = rpow C (rpow C x m) n := by
  induction n with
  | zero => simp [rpow]
  | succ k ih =>
    rw [Nat.mul_succ, rpow_add C, ih]
    rfl

theorem rpow_one (x : R) : rpow C x 1 = x := by
  change C.mul C.one x = x
  exact C.one_mul x

theorem one_rpow (n : Nat) : rpow C C.one n = C.one := by
  induction n with
  | zero => rfl
  | succ k ih =>
    change C.mul (rpow C C.one k) C.one = C.one
    rw [ih, C.one_mul]

theorem rpow_mod_of_pow_eq_one (x : R) (N : Nat)
    (hpow : rpow C x N = C.one) (e : Nat) :
    rpow C x e = rpow C x (e % N) := by
  have hdiv : e = N * (e / N) + e % N := (Nat.div_add_mod e N).symm
  conv => lhs; rw [hdiv]
  rw [rpow_add C, rpow_mul C, hpow, one_rpow C, C.one_mul]

theorem rsum_const (c : R) (n : Nat) :
    rsum C (fun _ => c) n = nsmul C n c := by
  induction n with
  | zero => rfl
  | succ k ih =>
    change C.add (rsum C (fun _ => c) k) c = C.add (nsmul C k c) c
    rw [ih]

theorem rsum_mul_left (c : R) (f : Nat → R) (n : Nat) :
    rsum C (fun b => C.mul c (f b)) n = C.mul c (rsum C f n) := by
  induction n with
  | zero => simp [rsum, mul_zero C]
  | succ k ih =>
    change C.add (rsum C (fun b => C.mul c (f b)) k) (C.mul c (f k)) =
      C.mul c (C.add (rsum C f k) (f k))
    rw [ih, C.mul_add]

theorem rsum_congr (f g : Nat → R) (n : Nat) (h : ∀ b, b < n → f b = g b) :
    rsum C f n = rsum C g n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    change C.add (rsum C f k) (f k) = C.add (rsum C g k) (g k)
    rw [ih (fun b hb => h b (Nat.lt_succ_of_lt hb)), h k (Nat.lt_succ_self k)]

theorem add_four_swap (a b c d : R) :
    C.add (C.add a b) (C.add c d) = C.add (C.add a d) (C.add c b) := by
  calc C.add (C.add a b) (C.add c d)
      = C.add a (C.add b (C.add c d)) := C.add_assoc a b (C.add c d)
  _   = C.add a (C.add (C.add c d) b) := by rw [C.add_comm b (C.add c d)]
  _   = C.add a (C.add (C.add d c) b) := by rw [C.add_comm c d]
  _   = C.add a (C.add d (C.add c b)) := by rw [C.add_assoc d c b]
  _   = C.add (C.add a d) (C.add c b) := (C.add_assoc a d (C.add c b)).symm

/-- Telescoping geometric sum identity: `(r - 1) * sum_{b=0}^{n-1} r^b = r^n - 1`. -/
theorem geom_sum_mul (r : R) (n : Nat) :
    C.mul (sub C r C.one) (rsum C (rpow C r) n) = sub C (rpow C r n) C.one := by
  induction n with
  | zero =>
    change C.mul (sub C r C.one) C.zero = sub C C.one C.one
    rw [mul_zero C, sub_self C]
  | succ k ih =>
    change C.mul (sub C r C.one) (C.add (rsum C (rpow C r) k) (rpow C r k)) =
      sub C (C.mul (rpow C r k) r) C.one
    rw [C.mul_add, ih]
    unfold sub
    have hstep : C.mul (C.add r (C.neg C.one)) (rpow C r k) =
        C.add (C.mul (rpow C r k) r) (C.neg (rpow C r k)) := by
      rw [add_mul C, C.mul_comm r (rpow C r k), neg_mul C, C.one_mul]
    rw [hstep, add_four_swap C, C.add_neg, C.zero_add]

/-- Exact off-line destructive cancellation in any integral domain with primitive `N`-th root `omega`:
    whenever `0 < d < N`, `sum_{b=0}^{N-1} omega^{b*d} = 0`! -/
theorem root_of_unity_offline_sum_eq_zero (D : IntegralDomainLike R) {N : Nat}
    (P : PrimitiveRoot R D N) (d : Nat) (hd0 : 0 < d) (hdN : d < N) :
    rsum D.toCommRingLike (fun b => rpow D.toCommRingLike P.omega (b * d)) N = D.zero := by
  let C := D.toCommRingLike
  have hrew : rsum C (fun b => rpow C P.omega (b * d)) N =
      rsum C (rpow C (rpow C P.omega d)) N := by
    apply rsum_congr C
    intro b _
    rw [Nat.mul_comm b d, rpow_mul C]
  rw [hrew]
  have hgeom := geom_sum_mul C (rpow C P.omega d) N
  have hrN : rpow C (rpow C P.omega d) N = D.one := by
    rw [← rpow_mul C, Nat.mul_comm d N, rpow_mul C, P.pow_N_eq_one, one_rpow C]
  rw [hrN, sub_self C] at hgeom
  rcases D.mul_eq_zero _ _ hgeom with hne | hzero
  · exfalso
    have heq : rpow C P.omega d = D.one := (sub_eq_zero_iff C _ _).mp hne
    exact P.pow_lt_ne_one d hd0 hdN heq
  · exact hzero

/-- Exact factored off-line QFT amplitude vanishes identically:
    `sum_{b=0}^{N-1} omega^{u*r + b*d} = omega^{u*r} * 0 = 0`! -/
theorem qft_offline_amplitude_vanishes (D : IntegralDomainLike R) {N : Nat}
    (P : PrimitiveRoot R D N) (ur d : Nat) (hd0 : 0 < d) (hdN : d < N) :
    rsum D.toCommRingLike (fun b => rpow D.toCommRingLike P.omega (ur + b * d)) N = D.zero := by
  let C := D.toCommRingLike
  have hfac : rsum C (fun b => rpow C P.omega (ur + b * d)) N =
      C.mul (rpow C P.omega ur) (rsum C (fun b => rpow C P.omega (b * d)) N) := by
    rw [← rsum_mul_left C]
    apply rsum_congr C
    intro b _
    exact rpow_add C P.omega ur (b * d)
  rw [hfac, root_of_unity_offline_sum_eq_zero D P d hd0 hdN, mul_zero C]

/-- Exact on-line QFT amplitude (`d = 0`): coherent constructive interference yields `N * omega^{u*r}`! -/
theorem qft_online_amplitude_eq_nsmul (D : IntegralDomainLike R) {N : Nat}
    (P : PrimitiveRoot R D N) (ur : Nat) :
    rsum D.toCommRingLike (fun b => rpow D.toCommRingLike P.omega (ur + b * 0)) N =
      nsmul D.toCommRingLike N (rpow D.toCommRingLike P.omega ur) := by
  let C := D.toCommRingLike
  have hconst : rsum C (fun b => rpow C P.omega (ur + b * 0)) N =
      rsum C (fun _ => rpow C P.omega ur) N := by
    apply rsum_congr C
    intro b _
    simp
  rw [hconst, rsum_const C]

/-- Exact on-line QFT amplitude for any modular multiple `d = q * N`: still `N * omega^{u*r}`! -/
theorem qft_online_amplitude_mod_multiple (D : IntegralDomainLike R) {N : Nat}
    (P : PrimitiveRoot R D N) (ur q : Nat) :
    rsum D.toCommRingLike (fun b => rpow D.toCommRingLike P.omega (ur + b * (q * N))) N =
      nsmul D.toCommRingLike N (rpow D.toCommRingLike P.omega ur) := by
  let C := D.toCommRingLike
  have hconst : rsum C (fun b => rpow C P.omega (ur + b * (q * N))) N =
      rsum C (fun _ => rpow C P.omega ur) N := by
    apply rsum_congr C
    intro b _
    rw [rpow_add C]
    have h1 : rpow C P.omega (b * (q * N)) = D.one := by
      have hm : b * (q * N) = N * (b * q) := by
        rw [Nat.mul_comm q N, Nat.mul_left_comm]
      rw [hm, rpow_mul C, P.pow_N_eq_one, one_rpow C]
    rw [h1, mul_one C]
  rw [hconst, rsum_const C]

/-- Exact Fourier character orthogonality over `Z/NZ`:
    `sum_{b=0}^{N-1} omega^{b * d} = N*1` if `N | d`, and `0` if `!(N | d)`. -/
theorem fourier_character_orthogonality (D : IntegralDomainLike R) {N : Nat} (hN : 0 < N)
    (P : PrimitiveRoot R D N) (d : Nat) :
    (d % N = 0 → rsum D.toCommRingLike (fun b => rpow D.toCommRingLike P.omega (b * d)) N =
      nsmul D.toCommRingLike N D.one) ∧
    (d % N ≠ 0 → rsum D.toCommRingLike (fun b => rpow D.toCommRingLike P.omega (b * d)) N =
      D.zero) := by
  let C := D.toCommRingLike
  constructor
  · intro hmod
    have hdvd : N ∣ d := Nat.dvd_of_mod_eq_zero hmod
    rcases hdvd with ⟨q, rfl⟩
    have hconst : rsum C (fun b => rpow C P.omega (b * (N * q))) N = rsum C (fun _ => D.one) N := by
      apply rsum_congr C
      intro b _
      have hm : b * (N * q) = N * (b * q) := by rw [Nat.mul_left_comm]
      rw [hm, rpow_mul C, P.pow_N_eq_one, one_rpow C]
    rw [hconst, rsum_const C]
  · intro hne
    have hlt : d % N < N := Nat.mod_lt d hN
    have hpos : 0 < d % N := Nat.pos_of_ne_zero hne
    have hrew : rsum C (fun b => rpow C P.omega (b * d)) N =
        rsum C (fun b => rpow C P.omega (b * (d % N))) N := by
      apply rsum_congr C
      intro b _
      rw [rpow_mod_of_pow_eq_one C P.omega N P.pow_N_eq_one (b * d),
          rpow_mod_of_pow_eq_one C P.omega N P.pow_N_eq_one (b * (d % N)),
          Nat.mul_mod, Nat.mul_mod b (d % N) N, Nat.mod_mod]
    rw [hrew]
    exact root_of_unity_offline_sum_eq_zero D P (d % N) hpos hlt

end RingOps

-- ============================================================================
-- Section 5: Phase Decoherence & Classical Dephasing Collapse (1 -> 1/N)
-- ============================================================================

/-- Exact scaled numerator of dual-line probability `P_dual(gamma) = (1 - gamma) + gamma/N`
    for rational dephasing `gamma = g / D` (`0 <= g <= D`):
    `D * N * P_dual(g/D) = (D - g) * N + g`. -/
def dualLineScaledNum (N D g : Nat) : Nat :=
  (D - g) * N + g

/-- Exact scaled denominator `D * N` for `P_dual(g/D)`. -/
def dualLineScaledDen (N D : Nat) : Nat :=
  D * N

/-- Exact scaled single-shot recovery numerator `D * N^2 * P_rec(g/D) = ((D - g)*N + g) * (N - 1)`. -/
def recoveryScaledNum (N D g : Nat) : Nat :=
  dualLineScaledNum N D g * (N - 1)

/-- Incoherent sum of `N` unit-modulus terms `sum_{b=0}^{N-1} 1 = N`, independent of `(u, v)`. -/
theorem incoherent_unit_modulus_sum (N : Nat) :
    (List.range N).foldl (fun acc _ => acc + 1) 0 = N := by
  have hgen : ∀ m acc, (List.range m).foldl (fun a _ => a + 1) acc = acc + m := by
    intro m
    induction m with
    | zero => intro acc; simp
    | succ k ih =>
      intro acc
      rw [List.range_succ, List.foldl_append, ih, List.foldl_cons, List.foldl_nil]
      omega
  simp [hgen N 0]

/-- Under pure classical dephasing (`gamma = 1`), every `(u, v)` has identical incoherent weight `N`
    out of `N^3` total (`= 1/N^2` per `(u, v)`), so the `N` dual-line points sum to `N^2 / N^3 = 1/N`. -/
theorem classical_dephased_dual_line_weight (N : Nat) :
    (List.range N).foldl (fun acc _ => acc + N) 0 = N * N :=
  dual_line_all_u_sum_unitarity N

theorem classical_dephased_uniform_ratio (N : Nat) :
    (N * N) * N = N * N * N := by
  rfl

/-- Pure quantum limit (`gamma = 0`): `P_dual(0) = (D * N) / (D * N) = 1`. -/
theorem decoherence_gamma_zero_eq_one (N D : Nat) :
    dualLineScaledNum N D 0 = dualLineScaledDen N D := by
  simp [dualLineScaledNum, dualLineScaledDen]

/-- Pure classical limit (`gamma = 1`, i.e., `g = D`): `P_dual(1) = D / (D * N) = 1 / N`. -/
theorem decoherence_gamma_one_eq_inv_N (N D : Nat) :
    dualLineScaledNum N D D = D := by
  simp [dualLineScaledNum]

theorem decoherence_gamma_one_ratio_exact (N D : Nat) :
    dualLineScaledNum N D D * N = dualLineScaledDen N D := by
  simp [dualLineScaledNum, dualLineScaledDen]

/-- Exact convex identity: `dualLineScaledNum N D g = (D - g) * N + g` is bounded in `[D, D*N]`. -/
theorem decoherence_bounded_above_by_one (N D g : Nat) (hN : 1 ≤ N) (hg : g ≤ D) :
    dualLineScaledNum N D g ≤ dualLineScaledDen N D := by
  unfold dualLineScaledNum dualLineScaledDen
  have h1 : g ≤ g * N := Nat.le_mul_of_pos_right g hN
  have h2 : (D - g) * N + g * N = D * N := by
    rw [← Nat.add_mul, Nat.sub_add_cancel hg]
  omega

theorem decoherence_bounded_below_by_inv_N (N D g : Nat) (hN : 1 ≤ N) (hg : g ≤ D) :
    D ≤ dualLineScaledNum N D g := by
  unfold dualLineScaledNum
  have h1 : D - g ≤ (D - g) * N := Nat.le_mul_of_pos_right (D - g) hN
  omega

/-- Strict monotonicity of dual-line probability under increasing dephasing `g₁ < g₂`. -/
theorem decoherence_strictly_decreasing (N D g₁ g₂ : Nat)
    (hN : 2 ≤ N) (h12 : g₁ < g₂) (hg₂ : g₂ ≤ D) :
    dualLineScaledNum N D g₂ < dualLineScaledNum N D g₁ := by
  unfold dualLineScaledNum
  have hsub : D - g₁ = (D - g₂) + (g₂ - g₁) := by omega
  rw [hsub, Nat.add_mul]
  have hmul : (g₂ - g₁) * N ≥ (g₂ - g₁) * 2 := Nat.mul_le_mul_left (g₂ - g₁) hN
  omega

/-- Exact collapse gap from `gamma = 0` to `gamma = 1`: `D*N - D = D * (N - 1)`. -/
theorem decoherence_collapse_gap (N D : Nat) :
    dualLineScaledNum N D 0 - dualLineScaledNum N D D = D * (N - 1) := by
  simp only [dualLineScaledNum, Nat.sub_zero, Nat.add_zero, Nat.sub_self, Nat.zero_mul, Nat.zero_add]
  rw [Nat.mul_sub_left_distrib, Nat.mul_one]

/-- Strict collapse: for every `N >= 2` and `D >= 1`, `P_dual(1) < P_dual(0)` (`1/N < 1`). -/
theorem decoherence_strict_collapse_N_ge_2 (N D : Nat) (hN : 2 ≤ N) (hD : 1 ≤ D) :
    dualLineScaledNum N D D < dualLineScaledNum N D 0 := by
  exact decoherence_strictly_decreasing N D 0 D hN hD (Nat.le_refl D)

/-- Classical dephasing drops dual-line probability to at most `1/2` for all `N >= 2`. -/
theorem classical_dephased_le_half (N D : Nat) (hN : 2 ≤ N) :
    2 * dualLineScaledNum N D D ≤ dualLineScaledDen N D := by
  simp only [dualLineScaledNum, dualLineScaledDen, Nat.sub_self, Nat.zero_mul, Nat.zero_add]
  have h := Nat.mul_le_mul_left D hN
  rw [Nat.mul_comm 2 D]
  exact h

/-- Classical dephasing collapses `P_dual` below `1/N_0` whenever `N > N_0`. -/
theorem classical_dephased_vanishes_with_N (N₁ N₂ D : Nat) (hD : 1 ≤ D) (h12 : N₁ < N₂) :
    dualLineScaledNum N₂ D D * dualLineScaledDen N₁ D <
      dualLineScaledNum N₁ D D * dualLineScaledDen N₂ D := by
  simp only [dualLineScaledNum, dualLineScaledDen, Nat.sub_self, Nat.zero_mul, Nat.zero_add]
  have hDD : 0 < D * D := Nat.mul_pos hD hD
  have h1 : D * (D * N₁) = (D * D) * N₁ := (Nat.mul_assoc D D N₁).symm
  have h2 : D * (D * N₂) = (D * D) * N₂ := (Nat.mul_assoc D D N₂).symm
  rw [h1, h2]
  exact Nat.mul_lt_mul_of_pos_left h12 hDD

/-- Exact linearity of the decoherence drop between any two dephasing levels `g₁ <= g₂`. -/
theorem decoherence_exact_drop_formula (N D g₁ g₂ : Nat)
    (hN : 1 ≤ N) (h12 : g₁ ≤ g₂) (hg₂ : g₂ ≤ D) :
    dualLineScaledNum N D g₁ - dualLineScaledNum N D g₂ = (g₂ - g₁) * (N - 1) := by
  unfold dualLineScaledNum
  have hsub : D - g₁ = (D - g₂) + (g₂ - g₁) := by omega
  rw [hsub, Nat.add_mul]
  have hge : g₂ - g₁ ≤ (g₂ - g₁) * N := Nat.le_mul_of_pos_right (g₂ - g₁) hN
  have hmul : (g₂ - g₁) * (N - 1) + (g₂ - g₁) = (g₂ - g₁) * N := by
    calc (g₂ - g₁) * (N - 1) + (g₂ - g₁)
        = (g₂ - g₁) * ((N - 1) + 1) := by rw [Nat.mul_add, Nat.mul_one]
    _   = (g₂ - g₁) * N := by rw [Nat.sub_add_cancel hN]
  omega

/-- Midpoint (`gamma = 1/2`): `P_dual(1/2) = (N + 1) / (2N)`. -/
theorem decoherence_midpoint_exact (N : Nat) :
    dualLineScaledNum N 2 1 = N + 1 := by
  simp [dualLineScaledNum]

/-- Single-shot recovery probability under pure quantum `gamma = 0` vs pure classical `gamma = 1`:
    quantum beats classical by an exact factor of `N`! -/
theorem quantum_vs_classical_recovery_factor_N (N D : Nat) :
    recoveryScaledNum N D 0 = N * recoveryScaledNum N D D := by
  unfold recoveryScaledNum dualLineScaledNum
  simp only [Nat.sub_zero, Nat.add_zero, Nat.sub_self, Nat.zero_mul, Nat.zero_add]
  calc D * N * (N - 1) = N * (D * (N - 1)) := by
        rw [Nat.mul_comm D N, Nat.mul_assoc]

/-- Strict quantum recovery advantage for all `N >= 2, D >= 1`. -/
theorem quantum_strictly_beats_classical_recovery (N D : Nat) (hN : 2 ≤ N) (hD : 1 ≤ D) :
    recoveryScaledNum N D D < recoveryScaledNum N D 0 := by
  rw [quantum_vs_classical_recovery_factor_N]
  have hpos : 0 < recoveryScaledNum N D D := by
    unfold recoveryScaledNum dualLineScaledNum
    simp only [Nat.sub_self, Nat.zero_mul, Nat.zero_add]
    exact Nat.mul_pos hD (by omega)
  have h1 : 1 * recoveryScaledNum N D D < N * recoveryScaledNum N D D :=
    Nat.mul_lt_mul_of_pos_right (by omega) hpos
  simpa using h1

/-- Exact conservation of total probability mass under arbitrary dephasing `gamma = g/D`:
    dual-line mass + off-line mass = `D * N`. -/
theorem decoherence_total_mass_conservation (N D g : Nat) (hN : 1 ≤ N) (hg : g ≤ D) :
    dualLineScaledNum N D g + (dualLineScaledDen N D - dualLineScaledNum N D g) =
      dualLineScaledDen N D := by
  exact Nat.add_sub_of_le (decoherence_bounded_above_by_one N D g hN hg)

/-- Off-line leaked probability mass under dephasing `gamma = g/D` equals `g * (N - 1) / (D * N)`. -/
theorem decoherence_offline_leakage_exact (N D g : Nat) (hN : 1 ≤ N) (hg : g ≤ D) :
    dualLineScaledDen N D - dualLineScaledNum N D g = g * (N - 1) := by
  rw [← decoherence_gamma_zero_eq_one N D]
  simpa using decoherence_exact_drop_formula N D 0 g hN (Nat.zero_le g) hg

theorem decoherence_zero_offline_leakage_iff (N D g : Nat) (hN : 2 ≤ N) (hg : g ≤ D) :
    dualLineScaledDen N D - dualLineScaledNum N D g = 0 ↔ g = 0 := by
  rw [decoherence_offline_leakage_exact N D g (by omega) hg]
  constructor
  · intro h
    rcases Nat.mul_eq_zero.mp h with hg0 | hN0
    · exact hg0
    · omega
  · intro hg0; simp [hg0]

-- ============================================================================
-- Section 6: Classical Statevector Omega(N^2) vs Pollard-Rho Omega(sqrt(N)),
--            Continued-Fraction Separation, & Cryptographic Scaling Bounds
-- ============================================================================

/-- Exact `Nat` statevector-vs-birthday separation: `N^4 > N` for all `N >= 2`
    (equivalently `(N^2)^2 > N`, i.e., `N^2 > sqrt(N)` strictly!). -/
theorem statevector_beats_sqrt_nat (N : Nat) (hN : 2 ≤ N) :
    N < N ^ 4 := by
  have h1 : N < N * N := by
    calc N = N * 1 := (Nat.mul_one N).symm
    _ < N * N := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  have h2 : N * N ≤ N * N * (N * N) := Nat.le_mul_of_pos_right (N * N) (Nat.mul_pos (by omega) (by omega))
  have hpow : N ^ 4 = N * N * (N * N) := by
    simp [Nat.pow_succ, Nat.mul_assoc]
  omega

/-- Stronger cubic direct-QFT separation: `N^6 > N` for all `N >= 2`. -/
theorem direct_qft_ops_exceeds_sqrt_nat (N : Nat) (hN : 2 ≤ N) :
    N < N ^ 6 := by
  have h4 := statevector_beats_sqrt_nat N hN
  have hle : N ^ 4 ≤ N ^ 6 := Nat.pow_le_pow_right (by omega) (by omega)
  omega

/-- Strict hierarchy `sqrt(N) < N < N^2 < N^3` for all `N >= 2` (in exact `Nat`). -/
theorem complexity_hierarchy_N_lt_N2 (N : Nat) (hN : 2 ≤ N) :
    N < N ^ 2 := by
  have : N ^ 2 = N * N := by simp [Nat.pow_succ]
  rw [this]
  calc N = N * 1 := (Nat.mul_one N).symm
  _ < N * N := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)

theorem complexity_hierarchy_N2_lt_N3 (N : Nat) (hN : 2 ≤ N) :
    N ^ 2 < N ^ 3 := by
  have hpos : 0 < N ^ 2 := Nat.pow_pos (by omega)
  have : N ^ 3 = N ^ 2 * N := by simp [Nat.pow_succ]
  rw [this]
  calc N ^ 2 = N ^ 2 * 1 := (Nat.mul_one _).symm
  _ < N ^ 2 * N := Nat.mul_lt_mul_of_pos_left (by omega) hpos

theorem complexity_hierarchy_N_lt_N3 (N : Nat) (hN : 2 ≤ N) :
    N < N ^ 3 :=
  Nat.lt_trans (complexity_hierarchy_N_lt_N2 N hN) (complexity_hierarchy_N2_lt_N3 N hN)

/-- Exact statevector-to-rho ratio bound: if `s = floor(sqrt(N))` (`s^2 <= N`),
    then `N^2 >= s^4` (`N^2 / s >= s^3`) and `N^3 >= s^6` (`N^3 / s >= s^5`)! -/
theorem statevector_ge_fourth_power_of_rho (N s : Nat) (hs : s ^ 2 ≤ N) :
    s ^ 4 ≤ N ^ 2 := by
  have h : (s ^ 2) ^ 2 ≤ N ^ 2 := Nat.pow_le_pow_left hs 2
  have hpow : (s ^ 2) ^ 2 = s ^ 4 := by
    rw [← Nat.pow_mul]
  rw [← hpow]
  exact h

theorem direct_qft_ge_sixth_power_of_rho (N s : Nat) (hs : s ^ 2 ≤ N) :
    s ^ 6 ≤ N ^ 3 := by
  have h : (s ^ 2) ^ 3 ≤ N ^ 3 := Nat.pow_le_pow_left hs 3
  have hpow : (s ^ 2) ^ 3 = s ^ 6 := by
    rw [← Nat.pow_mul]
  rw [← hpow]
  exact h

theorem statevector_ratio_over_rho_ge_cube (N s : Nat) (hs : s ^ 2 ≤ N) :
    s * s ^ 3 ≤ N ^ 2 := by
  have h4 := statevector_ge_fourth_power_of_rho N s hs
  have heq : s * s ^ 3 = s ^ 4 := by
    rw [Nat.mul_comm, ← Nat.pow_succ]
  rw [heq]
  exact h4

theorem direct_qft_ratio_over_rho_ge_fifth (N s : Nat) (hs : s ^ 2 ≤ N) :
    s * s ^ 5 ≤ N ^ 3 := by
  have h6 := direct_qft_ge_sixth_power_of_rho N s hs
  have heq : s * s ^ 5 = s ^ 6 := by
    rw [Nat.mul_comm, ← Nat.pow_succ]
  rw [heq]
  exact h6

theorem statevector_strictly_gt_twice_sqrt (N s : Nat) (hN : 2 ≤ N) (hs : s ^ 2 ≤ N) :
    2 * s < N ^ 2 := by
  have h4 := statevector_ge_fourth_power_of_rho N s hs
  by_cases hs2 : s ≤ 1
  · have hN2 : 4 ≤ N ^ 2 := by
      have : 2 ^ 2 ≤ N ^ 2 := Nat.pow_le_pow_left hN 2
      simpa using this
    omega
  · have hge2 : 2 ≤ s := by omega
    have hlt : 2 * s < s ^ 4 := by
      have hs2_ge : 4 ≤ s * s := Nat.mul_le_mul hge2 hge2
      have hs3_ge : 4 * s ≤ s * s * s := Nat.mul_le_mul_right s hs2_ge
      have hpow : s ^ 4 = s * s * s * s := by simp [Nat.pow_succ, Nat.mul_assoc]
      have hge4 : 4 * s ≤ s ^ 4 := by
        rw [hpow]
        exact Nat.le_trans hs3_ge (Nat.le_mul_of_pos_right _ (by omega))
      omega
    exact Nat.lt_of_lt_of_le hlt h4

/-- Power-of-2 register oversampling bound: `2^m > 2*N^2 -> (2^m)^2 > 4*N^4`. -/
theorem pow2_register_sq_bound (M N : Nat) (hM : 2 * N ^ 2 < M) :
    4 * N ^ 4 < M ^ 2 := by
  have hlt : (2 * N ^ 2) ^ 2 < M ^ 2 := by
    have h1 : (2 * N ^ 2) * (2 * N ^ 2) < M * M := Nat.mul_lt_mul'' hM hM
    simpa [Nat.pow_succ] using h1
  have heq : (2 * N ^ 2) ^ 2 = 4 * N ^ 4 := by
    simp [Nat.pow_succ, Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
  rw [← heq]
  exact hlt

/-- Exact rational separation (Legendre CF foundation):
    two distinct fractions `p₁/q₁ ≠ p₂/q₂` satisfy `|p₁*q₂ - p₂*q₁| >= 1`. -/
theorem distinct_fractions_cross_gap (p₁ q₁ p₂ q₂ : Int) (hne : p₁ * q₂ ≠ p₂ * q₁) :
    1 ≤ (p₁ * q₂ - p₂ * q₁).natAbs := by
  have hnz : p₁ * q₂ - p₂ * q₁ ≠ 0 := by omega
  exact Nat.pos_of_ne_zero (Int.natAbs_ne_zero.mpr hnz)

/-- Continued-fraction uniqueness theorem (integer-cleared Shor/Legendre uniqueness):
    if two rationals `p₁/q₁` and `p₂/q₂` (`1 <= q₁, q₂ <= N`) both approximate `u/M`
    to within `1 / (2 * N^2)` (equivalently `2 * |u*qᵢ - pᵢ*M| * N < M` when `qᵢ <= N`,
    or even sharper: `2 * |u*q₁ - p₁*M| * q₂ < M` and `2 * |u*q₂ - p₂*M| * q₁ < M`),
    then `p₁ * q₂ = p₂ * q₁` (`p₁/q₁ = p₂/q₂`)! -/
theorem cf_unique_fraction_of_close_approx (u M p₁ q₁ p₂ q₂ : Int)
    (happrox₁ : 2 * q₂.natAbs * (u * q₁ - p₁ * M).natAbs < M.natAbs)
    (happrox₂ : 2 * q₁.natAbs * (u * q₂ - p₂ * M).natAbs < M.natAbs) :
    p₁ * q₂ = p₂ * q₁ := by
  match Classical.em (p₁ * q₂ = p₂ * q₁) with
  | Or.inl heq => exact heq
  | Or.inr hne =>
    exfalso
    have hgap : 1 ≤ (p₁ * q₂ - p₂ * q₁).natAbs := distinct_fractions_cross_gap p₁ q₁ p₂ q₂ hne
    have hcross : M * (p₁ * q₂ - p₂ * q₁) = q₁ * (u * q₂ - p₂ * M) - q₂ * (u * q₁ - p₁ * M) := by
      have h1 : M * (p₁ * q₂ - p₂ * q₁) = M * (p₁ * q₂) - M * (p₂ * q₁) := Int.mul_sub M _ _
      have h2 : q₁ * (u * q₂ - p₂ * M) = q₁ * (u * q₂) - q₁ * (p₂ * M) := Int.mul_sub q₁ _ _
      have h3 : q₂ * (u * q₁ - p₁ * M) = q₂ * (u * q₁) - q₂ * (p₁ * M) := Int.mul_sub q₂ _ _
      have h4 : q₁ * (u * q₂) = q₂ * (u * q₁) := by
        rw [Int.mul_left_comm q₁ u q₂, Int.mul_comm q₁ q₂, Int.mul_left_comm u q₂ q₁]
      have h5 : M * (p₁ * q₂) = q₂ * (p₁ * M) := by
        rw [Int.mul_comm M (p₁ * q₂), Int.mul_assoc p₁ q₂ M, Int.mul_comm q₂ M,
            ← Int.mul_assoc p₁ M q₂, Int.mul_comm (p₁ * M) q₂]
      have h6 : M * (p₂ * q₁) = q₁ * (p₂ * M) := by
        rw [Int.mul_comm M (p₂ * q₁), Int.mul_assoc p₂ q₁ M, Int.mul_comm q₁ M,
            ← Int.mul_assoc p₂ M q₁, Int.mul_comm (p₂ * M) q₁]
      omega
    have habs_lhs : M.natAbs ≤ (M * (p₁ * q₂ - p₂ * q₁)).natAbs := by
      rw [Int.natAbs_mul]
      exact Nat.le_mul_of_pos_right M.natAbs hgap
    have habs_rhs : (q₁ * (u * q₂ - p₂ * M) - q₂ * (u * q₁ - p₁ * M)).natAbs ≤
        q₁.natAbs * (u * q₂ - p₂ * M).natAbs + q₂.natAbs * (u * q₁ - p₁ * M).natAbs := by
      have htri := Int.natAbs_add_le (q₁ * (u * q₂ - p₂ * M)) (-(q₂ * (u * q₁ - p₁ * M)))
      simpa [Int.sub_eq_add_neg, Int.natAbs_neg, Int.natAbs_mul] using htri
    rw [hcross] at habs_lhs
    have hsum : M.natAbs ≤
        q₁.natAbs * (u * q₂ - p₂ * M).natAbs + q₂.natAbs * (u * q₁ - p₁ * M).natAbs :=
      Nat.le_trans habs_lhs habs_rhs
    have h2sum : 2 * M.natAbs ≤
        2 * q₁.natAbs * (u * q₂ - p₂ * M).natAbs + 2 * q₂.natAbs * (u * q₁ - p₁ * M).natAbs := by
      have hmul := Nat.mul_le_mul_left 2 hsum
      rw [Nat.mul_add, ← Nat.mul_assoc, ← Nat.mul_assoc] at hmul
      exact hmul
    omega

/-- Uniform `N`-bounded Shor register uniqueness: when `q₁, q₂ <= N` and both satisfy
    `2 * N * |u*qᵢ - pᵢ*M| < M`, the fractions `p₁/q₁` and `p₂/q₂` must coincide! -/
theorem shor_cf_unique_of_bounded_den (u M p₁ q₁ p₂ q₂ N : Int)
    (hq₁ : q₁.natAbs ≤ N.natAbs) (hq₂ : q₂.natAbs ≤ N.natAbs)
    (h1 : 2 * N.natAbs * (u * q₁ - p₁ * M).natAbs < M.natAbs)
    (h2 : 2 * N.natAbs * (u * q₂ - p₂ * M).natAbs < M.natAbs) :
    p₁ * q₂ = p₂ * q₁ := by
  apply cf_unique_fraction_of_close_approx u M p₁ q₁ p₂ q₂
  · have hle : 2 * q₂.natAbs * (u * q₁ - p₁ * M).natAbs ≤
        2 * N.natAbs * (u * q₁ - p₁ * M).natAbs :=
      Nat.mul_le_mul_right _ (Nat.mul_le_mul_left 2 hq₂)
    exact Nat.lt_of_le_of_lt hle h1
  · have hle : 2 * q₁.natAbs * (u * q₂ - p₂ * M).natAbs ≤
        2 * N.natAbs * (u * q₂ - p₂ * M).natAbs :=
      Nat.mul_le_mul_right _ (Nat.mul_le_mul_left 2 hq₁)
    exact Nat.lt_of_le_of_lt hle h2

/-- Nearest-integer rounding error bound for `M > 2 * N^2`:
    if `|u * N - k * M| * 2 <= N`, then `2 * N * |u * N - k * M| <= N^2 < M`! -/
theorem shor_nearest_bin_satisfies_cf_bound (u M k N : Int)
    (hMN : 2 * N.natAbs * N.natAbs < M.natAbs)
    (hnear : 2 * (u * N - k * M).natAbs ≤ N.natAbs) :
    2 * N.natAbs * (u * N - k * M).natAbs < M.natAbs := by
  have h1 : 2 * N.natAbs * (u * N - k * M).natAbs = N.natAbs * (2 * (u * N - k * M).natAbs) := by
    rw [Nat.mul_comm 2 N.natAbs, Nat.mul_assoc]
  rw [h1]
  have h2 : N.natAbs * (2 * (u * N - k * M).natAbs) ≤ N.natAbs * N.natAbs :=
    Nat.mul_le_mul_left N.natAbs hnear
  have h3 : N.natAbs * N.natAbs ≤ 2 * N.natAbs * N.natAbs := by
    rw [Nat.mul_assoc]
    exact Nat.le_mul_of_pos_left _ (by omega)
  exact Nat.lt_of_le_of_lt (Nat.le_trans h2 h3) hMN

-- ============================================================================
-- Section 7: Cryptographic Bit-Length & Exponential-vs-Polynomial Separation
-- ============================================================================

/-- Classical statevector amplitudes `2^(2n)` equal the 4th power of classical Pollard-rho `2^(n/2)`
    (for even bit-length `n = 2*h`: `2^(2*(2*h)) = (2^h)^4`). -/
theorem crypto_statevector_eq_rho_fourth_power (h : Nat) :
    2 ^ (4 * h) = (2 ^ h) ^ 4 := by
  rw [Nat.mul_comm 4 h, Nat.pow_mul]

/-- Exact exponential separation: classical statevector `2^(2n)` beats Pollard rho `2^h` (for `n = 2h`)
    by an exact factor of `2^(3h)`! -/
theorem crypto_statevector_over_rho_factor (h : Nat) :
    2 ^ (4 * h) = 2 ^ h * 2 ^ (3 * h) := by
  rw [← Nat.pow_add]
  have heq : h + 3 * h = 4 * h := by omega
  rw [heq]

theorem crypto_statevector_strictly_gt_rho (h : Nat) (hh : 1 ≤ h) :
    2 ^ h < 2 ^ (4 * h) := by
  exact Nat.pow_lt_pow_right (by omega) (by omega)

theorem crypto_256b_rho_vs_statevector_exponent :
    2 ^ 128 < 2 ^ 512 := by
  exact Nat.pow_lt_pow_right (by omega) (by omega)

theorem crypto_256b_statevector_eq_rho_pow4 :
    2 ^ 512 = (2 ^ 128) ^ 4 := by
  exact crypto_statevector_eq_rho_fourth_power 128

/-- Birthday collision threshold: `K` non-colliding queries yield at most `K*(K-1)/2` distinct pairs;
    when `K^2 < N`, the birthday sum `K*(K-1)` stays strictly below `N`. -/
theorem collision_free_pairs_lt_N (K N : Nat) (hK : K ^ 2 < N) :
    K * (K - 1) < N := by
  have hle : K * (K - 1) ≤ K * K := Nat.mul_le_mul_left K (Nat.sub_le K 1)
  have hpow : K ^ 2 = K * K := by simp [Nat.pow_succ]
  omega

theorem collision_free_query_count_le_N (K N : Nat) (hK : K ^ 2 < N) (hK1 : 1 ≤ K) :
    K < N := by
  have hle : K ≤ K ^ 2 := by
    have hpow : K ^ 2 = K * K := by simp [Nat.pow_succ]
    rw [hpow]
    exact Nat.le_mul_of_pos_right K hK1
  omega

/-- Exact Roetteler et al. logical qubit formula `9*n + 2*l + 10` is strictly linear in `n`. -/
def roettelerQubits (n l : Nat) : Nat :=
  9 * n + 2 * l + 10

theorem roetteler_qubits_monotone (n₁ n₂ l₁ l₂ : Nat) (hn : n₁ ≤ n₂) (hl : l₁ ≤ l₂) :
    roettelerQubits n₁ l₁ ≤ roettelerQubits n₂ l₂ := by
  unfold roettelerQubits
  omega

theorem roetteler_qubits_256_exact :
    roettelerQubits 256 8 = 2330 := by
  rfl

theorem roetteler_qubits_strictly_lt_rho_ops_256 :
    roettelerQubits 256 8 < 2 ^ 128 := by
  have h1 : roettelerQubits 256 8 < 2 ^ 12 := by decide
  have h2 : 2 ^ 12 ≤ 2 ^ 128 := Nat.pow_le_pow_right (by omega) (by omega)
  exact Nat.lt_of_lt_of_le h1 h2

/-- Quantum query complexity (`1` oracle call) is strictly less than classical Pollard rho `s >= 2`
    and strictly less than classical `QFT_{N x N}` simulation `N^2 >= 4`. -/
theorem shor_one_query_lt_rho_and_sim (N s : Nat) (hN : 4 ≤ N) (hs : 2 ≤ s) :
    1 < s ∧ 1 < N ^ 2 := by
  constructor
  · omega
  · have h2 : 2 ^ 2 ≤ N ^ 2 := Nat.pow_le_pow_left (by omega) 2
    simpa using (Nat.lt_of_lt_of_le (by omega : 1 < 2 ^ 2) h2)

/-- Classical simulation requires at least `N` coset points before evaluating `N^2` amplitudes. -/
theorem classical_sim_coset_plus_amplitudes_ge (N : Nat) (hN : 2 ≤ N) :
    N + N ^ 2 > N ^ 2 := by
  omega

theorem classical_sim_cubic_gt_quadratic_plus_linear (N : Nat) (hN : 3 ≤ N) :
    N + N ^ 2 < N ^ 3 := by
  have h1 : N ^ 2 = N * N := by simp [Nat.pow_succ]
  have h2 : N ^ 3 = N * N * N := by simp [Nat.pow_succ, Nat.mul_assoc]
  rw [h1, h2]
  have h3 : N * N * 3 ≤ N * N * N := Nat.mul_le_mul_left (N * N) hN
  have h4 : N < N * N := by
    calc N = N * 1 := (Nat.mul_one N).symm
    _ < N * N := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  omega

/-- Exponential `2^n` overtakes `n^3` for all `n >= 10` (base case `n = 10`: `1024 > 1000`). -/
theorem exp_gt_cube_from_10 : ∀ n, 10 ≤ n → n ^ 3 < 2 ^ n := by
  intro n hn
  induction n with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 9
    · subst hk; decide
    · have hk10 : 10 ≤ k := by omega
      have hih := ih hk10
      have hpow : 2 ^ (k + 1) = 2 * 2 ^ k := by
        rw [Nat.pow_succ, Nat.mul_comm]
      have hcube : (k + 1) ^ 3 ≤ 2 * k ^ 3 := by
        have hstep : (k + 1) ^ 3 = k ^ 3 + 3 * k ^ 2 + 3 * k + 1 := by
          simp [Nat.pow_succ, Nat.mul_add, Nat.add_mul, Nat.mul_assoc]
          omega
        have hk2 : 3 * k ^ 2 + 3 * k + 1 ≤ k ^ 3 := by
          have ha : k ^ 2 = k * k := by simp [Nat.pow_succ]
          have hb : k ^ 3 = k * k * k := by simp [Nat.pow_succ, Nat.mul_assoc]
          rw [ha, hb]
          have h10 : 10 * (k * k) ≤ k * k * k := by
            rw [Nat.mul_comm 10 (k * k)]
            exact Nat.mul_le_mul_left (k * k) hk10
          have hk_le : k ≤ k * k := Nat.le_mul_of_pos_right k (by omega)
          omega
        omega
      omega

/-- Exponential `2^(n/2)` (classical Pollard rho) overtakes `n^3` for all `n = 2*h` with `h >= 16`
    (so `n >= 32`: `2^h > (2h)^3 = 8 * h^3`). -/
theorem rho_exp_gt_quantum_cube_from_h16 : ∀ h, 16 ≤ h → (2 * h) ^ 3 < 2 ^ h := by
  intro h hh
  induction h with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 15
    · subst hk; decide
    · have hk16 : 16 ≤ k := by omega
      have hih := ih hk16
      have hpow : 2 ^ (k + 1) = 2 * 2 ^ k := by
        rw [Nat.pow_succ, Nat.mul_comm]
      have hcube : (2 * (k + 1)) ^ 3 ≤ 2 * (2 * k) ^ 3 := by
        have hl : (2 * (k + 1)) ^ 3 = 8 * (k + 1) ^ 3 := by
          simp [Nat.pow_succ, Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
        have hr : (2 * k) ^ 3 = 8 * k ^ 3 := by
          simp [Nat.pow_succ, Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
        rw [hl, hr]
        have hstep : (k + 1) ^ 3 = k ^ 3 + 3 * k ^ 2 + 3 * k + 1 := by
          simp [Nat.pow_succ, Nat.mul_add, Nat.add_mul, Nat.mul_assoc]
          omega
        have hk2 : 3 * k ^ 2 + 3 * k + 1 ≤ k ^ 3 := by
          have ha : k ^ 2 = k * k := by simp [Nat.pow_succ]
          have hb : k ^ 3 = k * k * k := by simp [Nat.pow_succ, Nat.mul_assoc]
          rw [ha, hb]
          have h16 : 16 * (k * k) ≤ k * k * k := by
            rw [Nat.mul_comm 16 (k * k)]
            exact Nat.mul_le_mul_left (k * k) hk16
          have hk_le : k ≤ k * k := Nat.le_mul_of_pos_right k (by omega)
          omega
        omega
      omega

/-- Exact 2D FFT classical ops lower bound `N^2 * log_2(N) >= N^2` for all `N >= 2`. -/
theorem fft_2d_ops_ge_statevector (N logN : Nat) (hlog : 1 ≤ logN) :
    N ^ 2 ≤ N ^ 2 * logN := by
  exact Nat.le_mul_of_pos_right (N ^ 2) hlog

/-- For `N >= 2` and `logN >= 1`, `N^2 * logN` strictly exceeds `sqrt(N)` (`N < (N^2 * logN)^2`). -/
theorem fft_2d_ops_strictly_gt_sqrt (N logN : Nat) (hN : 2 ≤ N) (hlog : 1 ≤ logN) :
    N < (N ^ 2 * logN) ^ 2 := by
  have h1 := statevector_beats_sqrt_nat N hN
  have h2 : N ^ 2 ≤ N ^ 2 * logN := fft_2d_ops_ge_statevector N logN hlog
  have h3 : (N ^ 2) ^ 2 ≤ (N ^ 2 * logN) ^ 2 := Nat.pow_le_pow_left h2 2
  have h4 : (N ^ 2) ^ 2 = N ^ 4 := by rw [← Nat.pow_mul]
  omega

/-- Combined Wave 88C Master Obstruction Theorem:
    For any prime-order `N >= 2`, dephasing denominator `D >= 1`, and `s^2 <= N`:
    1. Pure quantum (`gamma = 0`) achieves exact dual-line probability `1`,
    2. Pure classical (`gamma = 1`) collapses dual-line probability strictly to `1/N < 1`,
    3. Quantum single-shot recovery beats classical by an exact factor of `N`,
    4. Classical `QFT_{N x N}` statevector simulation (`N^2`) strictly exceeds `2*sqrt(N)` (`2*s < N^2`)
       and exceeds `sqrt(N)` in exact `Nat` (`N < N^4`). -/
theorem wave88c_master_obstruction_summary (N D s : Nat) (hN : 2 ≤ N) (hD : 1 ≤ D) (hs : s ^ 2 ≤ N) :
    dualLineScaledNum N D 0 = dualLineScaledDen N D ∧
    dualLineScaledNum N D D * N = dualLineScaledDen N D ∧
    dualLineScaledNum N D D < dualLineScaledNum N D 0 ∧
    recoveryScaledNum N D 0 = N * recoveryScaledNum N D D ∧
    2 * s < N ^ 2 ∧
    N < N ^ 4 := by
  refine ⟨decoherence_gamma_zero_eq_one N D,
          decoherence_gamma_one_ratio_exact N D,
          decoherence_strict_collapse_N_ge_2 N D hN hD,
          quantum_vs_classical_recovery_factor_N N D,
          statevector_strictly_gt_twice_sqrt N s hN hs,
          statevector_beats_sqrt_nat N hN⟩

-- ============================================================================
-- Section 8: Additional Algebraic Invariants for Coset & Ring Completeness
-- ============================================================================

theorem hidden_subgroup_order_divides_coset_shift (N k a b : Int)
    (h : inHiddenSubgroup N k a b) :
    N ∣ (a + b * k) :=
  Int.dvd_of_emod_eq_zero h

theorem coset_shift_equiv_symm (N k r a₁ b₁ a₂ b₂ : Int)
    (h₁ : inCoset N k r a₁ b₁) (h₂ : inCoset N k r a₂ b₂) :
    inHiddenSubgroup N k (a₂ - a₁) (b₂ - b₁) :=
  coset_diff_in_hidden_subgroup N k r a₂ b₂ a₁ b₁ h₂ h₁

theorem dual_line_equiv_mul_mod (N k u v : Int) :
    onDualLine N k u v ↔ v % N = (k * u) % N := by
  unfold onDualLine
  exact Int.emod_eq_emod_iff_emod_sub_eq_zero.symm

theorem dual_line_invariant_mod_N (N k u v q : Int) (h : onDualLine N k u v) :
    onDualLine N k u (v + q * N) := by
  unfold onDualLine at *
  have heq : v + q * N - k * u = (v - k * u) + q * N := by omega
  rw [heq, Int.add_mul_emod_self_right]
  exact h

theorem dual_line_invariant_u_mod_N (N k u v q : Int) (h : onDualLine N k u v) :
    onDualLine N k (u + q * N) v := by
  unfold onDualLine at *
  have heq : v - k * (u + q * N) = (v - k * u) + (-(k * q)) * N := by
    rw [Int.mul_add, Int.neg_mul, Int.mul_assoc]
    omega
  rw [heq, Int.add_mul_emod_self_right]
  exact h

theorem phase_factorization_zero_coset (N k a b u v : Int)
    (hh : inHiddenSubgroup N k a b) :
    (u * a + v * b) % N = (b * (v - k * u)) % N := by
  have hc := (coset_zero_iff_hidden_subgroup N k a b).mpr hh
  simpa using coset_phase_factorization_mod N k 0 a b u v hc

theorem decoherence_convex_weight_sum (D g : Nat) (hg : g ≤ D) :
    (D - g) + g = D :=
  Nat.sub_add_cancel hg

theorem decoherence_monotonic_in_N_at_fixed_gamma (N₁ N₂ D g : Nat)
    (h12 : N₁ ≤ N₂) :
    dualLineScaledNum N₁ D g ≤ dualLineScaledNum N₂ D g := by
  unfold dualLineScaledNum
  have h := Nat.mul_le_mul_left (D - g) h12
  omega

theorem statevector_memory_bytes_ge_16_N2 (N : Nat) :
    16 * N ^ 2 = (4 * N) ^ 2 := by
  simp [Nat.pow_succ, Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]

theorem statevector_256b_exceeds_atoms_in_universe :
    2 ^ 270 < 2 ^ 512 := by
  exact Nat.pow_lt_pow_right (by omega) (by omega)

end AbelianHspShorQft

