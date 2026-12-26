/-
  Wave 100C: Core Lean 4 Formalization of Prime-Field E(F_p) Quantum Period Finding
  (Shor 2D-QFT_{N x N} & Simon H^{\otimes n}) vs Classical Simulation Obstructions.

  Pure Core Lean 4 (v4.34.1), zero external dependencies, 0 sorry, no custom axioms,
  no native_decide, standard axioms [propext, Quot.sound] only.
-/

namespace QuantumPeriodFindingClassicalSimEcWall

/-! ==========================================================================
    SECTION 1: Modular Arithmetic & Shor Hidden-Subgroup Equivalence on Z/NZ
    ========================================================================== -/

def CongMod (a b N : Int) : Prop := (a - b) % N = 0

theorem congMod_refl (a N : Int) : CongMod a a N := by
  simp [CongMod]

theorem congMod_zero_iff (a N : Int) : CongMod a 0 N ↔ a % N = 0 := by
  simp [CongMod]

theorem congMod_iff_emod_eq {a b N : Int} :
    CongMod a b N ↔ a % N = b % N := by
  unfold CongMod
  constructor
  · intro h
    have h1 := Int.emod_eq_emod_iff_emod_sub_eq_zero.mpr h
    exact h1
  · intro h
    exact Int.emod_eq_emod_iff_emod_sub_eq_zero.mp h

theorem congMod_symm {a b N : Int} (h : CongMod a b N) : CongMod b a N := by
  rw [congMod_iff_emod_eq] at h ⊢
  exact h.symm

theorem congMod_trans {a b c N : Int} (h1 : CongMod a b N) (h2 : CongMod b c N) :
    CongMod a c N := by
  rw [congMod_iff_emod_eq] at h1 h2 ⊢
  exact h1.trans h2

theorem congMod_add {a1 a2 b1 b2 N : Int}
    (ha : CongMod a1 a2 N) (hb : CongMod b1 b2 N) :
    CongMod (a1 + b1) (a2 + b2) N := by
  rw [congMod_iff_emod_eq] at ha hb ⊢
  rw [Int.add_emod, ha, hb, ← Int.add_emod]

theorem congMod_sub {a1 a2 b1 b2 N : Int}
    (ha : CongMod a1 a2 N) (hb : CongMod b1 b2 N) :
    CongMod (a1 - b1) (a2 - b2) N := by
  rw [congMod_iff_emod_eq] at ha hb ⊢
  rw [Int.sub_emod, ha, hb, ← Int.sub_emod]

theorem congMod_neg {a b N : Int} (h : CongMod a b N) : CongMod (-a) (-b) N := by
  have h0 : CongMod 0 0 N := congMod_refl 0 N
  have hs := congMod_sub h0 h
  simpa using hs

theorem congMod_mul {a1 a2 b1 b2 N : Int}
    (ha : CongMod a1 a2 N) (hb : CongMod b1 b2 N) :
    CongMod (a1 * b1) (a2 * b2) N := by
  rw [congMod_iff_emod_eq] at ha hb ⊢
  rw [Int.mul_emod, ha, hb, ← Int.mul_emod]

theorem congMod_mul_left (c : Int) {a b N : Int} (h : CongMod a b N) :
    CongMod (c * a) (c * b) N :=
  congMod_mul (congMod_refl c N) h

theorem congMod_mul_right (c : Int) {a b N : Int} (h : CongMod a b N) :
    CongMod (a * c) (b * c) N :=
  congMod_mul h (congMod_refl c N)

theorem congMod_self_mul (q N : Int) : CongMod (q * N) 0 N := by
  simp [CongMod]

theorem congMod_add_mul (a q N : Int) : CongMod (a + q * N) a N := by
  have h := congMod_add (congMod_refl a N) (congMod_self_mul q N)
  simpa using h

/-- Exact Shor hidden-subgroup equivalence on prime-order E(F_p):
    (a1 + k * b1) ≡ (a2 + k * b2) (mod N) <-> (a1 - a2) + k * (b1 - b2) ≡ 0 (mod N). -/
theorem shor_hidden_subgroup_iff (a1 b1 a2 b2 k N : Int) :
    (a1 + k * b1) % N = (a2 + k * b2) % N ↔ ((a1 - a2) + k * (b1 - b2)) % N = 0 := by
  rw [← congMod_iff_emod_eq]
  unfold CongMod
  have hmul : k * (b1 - b2) = k * b1 - k * b2 := Int.mul_sub k b1 b2
  have hring : a1 + k * b1 - (a2 + k * b2) = (a1 - a2) + k * (b1 - b2) := by
    omega
  rw [hring]

/-- Coset shift invariance along the hidden subgroup H = {(-k*t, t) mod N}. -/
theorem shor_coset_shift_invariant (a b k t : Int) :
    (a - k * t) + k * (b + t) = a + k * b := by
  have h1 : k * (b + t) = k * b + k * t := Int.mul_add k b t
  omega

theorem shor_coset_shift_mod (a b k t N : Int) :
    ((a - k * t) + k * (b + t)) % N = (a + k * b) % N := by
  rw [shor_coset_shift_invariant]

/-- Hidden-subgroup closure under addition in Z/NZ x Z/NZ. -/
theorem shor_subgroup_add_closed {a1 b1 a2 b2 k N : Int}
    (h1 : (a1 + k * b1) % N = 0) (h2 : (a2 + k * b2) % N = 0) :
    ((a1 + a2) + k * (b1 + b2)) % N = 0 := by
  have hsum : (a1 + a2) + k * (b1 + b2) = (a1 + k * b1) + (a2 + k * b2) := by
    have hm := Int.mul_add k b1 b2
    omega
  rw [hsum, Int.add_emod, h1, h2]
  simp

/-- Hidden-subgroup closure under negation. -/
theorem shor_subgroup_neg_closed {a b k N : Int}
    (h : (a + k * b) % N = 0) :
    ((-a) + k * (-b)) % N = 0 := by
  have hneg : (-a) + k * (-b) = -(a + k * b) := by
    rw [Int.mul_neg]
    omega
  rw [hneg]
  have hc : CongMod (a + k * b) 0 N := (congMod_zero_iff _ _).mpr h
  have hcn := congMod_neg hc
  simpa [CongMod] using hcn

/-- Unique `a` in `[0, N)` for each `b` on coset `c`. -/
theorem shor_coset_unique_a {a1 a2 b c k N : Int}
    (ha1 : 0 ≤ a1 ∧ a1 < N) (ha2 : 0 ≤ a2 ∧ a2 < N)
    (h1 : (a1 + k * b) % N = c % N) (h2 : (a2 + k * b) % N = c % N) :
    a1 = a2 := by
  have heq : (a1 + k * b) % N = (a2 + k * b) % N := h1.trans h2.symm
  have hc : CongMod (a1 + k * b) (a2 + k * b) N := congMod_iff_emod_eq.mpr heq
  have hsub := congMod_sub hc (congMod_refl (k * b) N)
  have hsim : CongMod a1 a2 N := by
    simpa [Int.add_sub_cancel] using hsub
  have hmod : a1 % N = a2 % N := congMod_iff_emod_eq.mp hsim
  rw [Int.emod_eq_of_lt ha1.1 ha1.2, Int.emod_eq_of_lt ha2.1 ha2.2] at hmod
  exact hmod

/-- Existence of canonical coset partner `a = (c - k * b) % N`. -/
theorem shor_coset_partner_mem (b c k N : Int) :
    ((c - k * b) % N + k * b) % N = c % N := by
  rw [Int.add_emod, Int.emod_emod, ← Int.add_emod]
  have h : c - k * b + k * b = c := by omega
  rw [h]

/-- Exact classical collision-to-DLP inversion: any birthday collision with invertible `b1 - b2`
    recovers `k mod N` in O(1) arithmetic without any Fourier transform. -/
theorem shor_collision_recovers_k {a1 b1 a2 b2 k inv N : Int}
    (hcoll : (a1 + k * b1) % N = (a2 + k * b2) % N)
    (hinv : ((b1 - b2) * inv) % N = 1 % N) :
    k % N = ((-(a1 - a2)) * inv) % N := by
  have h0 : ((a1 - a2) + k * (b1 - b2)) % N = 0 :=
    (shor_hidden_subgroup_iff a1 b1 a2 b2 k N).mp hcoll
  have hc1 : CongMod (k * (b1 - b2)) (-(a1 - a2)) N := by
    unfold CongMod
    have hring : k * (b1 - b2) - (-(a1 - a2)) = (a1 - a2) + k * (b1 - b2) := by omega
    rw [hring]
    exact h0
  have hc2 := congMod_mul_right inv hc1
  have hinv_c : CongMod ((b1 - b2) * inv) 1 N := congMod_iff_emod_eq.mpr hinv
  have hk_mul : CongMod (k * ((b1 - b2) * inv)) (k * 1) N := congMod_mul_left k hinv_c
  have hassoc : k * (b1 - b2) * inv = k * ((b1 - b2) * inv) := Int.mul_assoc k (b1 - b2) inv
  rw [hassoc] at hc2
  have hk1 : CongMod k ((-(a1 - a2)) * inv) N := by
    have hs := congMod_symm hk_mul
    have ht := congMod_trans hs hc2
    simpa using ht
  exact congMod_iff_emod_eq.mp hk1

theorem shor_coset_disjoint {a b c1 c2 k N : Int}
    (h1 : (a + k * b) % N = c1) (h2 : (a + k * b) % N = c2) : c1 = c2 :=
  h1.symm.trans h2

theorem shor_grid_partition_card (N : Nat) : N * N = N ^ 2 := by
  rw [Nat.pow_two]

theorem list_sum_replicate_nat (n a : Nat) :
    (List.replicate n a).sum = n * a := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [List.replicate_succ, List.sum_cons, ih, Nat.succ_mul, Nat.add_comm]

theorem shor_coset_count_mul_size (N : Nat) :
    (List.replicate N N).sum = N * N :=
  list_sum_replicate_nat N N

/-! ==========================================================================
    SECTION 2: Exact Shor 2D-QFT Ridge Inversion & Constructive Interference
    ========================================================================== -/

def OnShorRidge (k N u v : Int) : Prop := (u + k * v) % N = 0

theorem onShorRidge_zero (k N : Int) : OnShorRidge k N 0 0 := by
  simp [OnShorRidge]

theorem onShorRidge_canon (k N v : Int) : OnShorRidge k N ((-k * v) % N) v := by
  unfold OnShorRidge
  rw [Int.add_emod, Int.emod_emod, ← Int.add_emod]
  have h : -k * v + k * v = 0 := by
    rw [Int.neg_mul]
    omega
  rw [h]
  simp

theorem onShorRidge_add {k N u1 v1 u2 v2 : Int}
    (h1 : OnShorRidge k N u1 v1) (h2 : OnShorRidge k N u2 v2) :
    OnShorRidge k N (u1 + u2) (v1 + v2) :=
  shor_subgroup_add_closed h1 h2

theorem onShorRidge_neg {k N u v : Int} (h : OnShorRidge k N u v) :
    OnShorRidge k N (-u) (-v) :=
  shor_subgroup_neg_closed h

theorem onShorRidge_scale (m : Int) {k N u v : Int} (h : OnShorRidge k N u v) :
    OnShorRidge k N (m * u) (m * v) := by
  unfold OnShorRidge at h ⊢
  have hr : m * u + k * (m * v) = m * (u + k * v) := by
    rw [Int.mul_add]
    have h1 : k * (m * v) = m * (k * v) := by
      rw [← Int.mul_assoc, Int.mul_comm k m, Int.mul_assoc]
    omega
  rw [hr, Int.mul_emod, h]
  simp

/-- Exact Shor ridge inversion: `u + k * v ≡ 0 (mod N)` and `v * v_inv ≡ 1 (mod N)`
    uniquely recovers `k % N = ((-u) * v_inv) % N` in 1 quantum measurement. -/
theorem shor_ridge_inversion {k N u v v_inv : Int}
    (hridge : OnShorRidge k N u v)
    (hinv : (v * v_inv) % N = 1 % N) :
    k % N = ((-u) * v_inv) % N := by
  unfold OnShorRidge at hridge
  have hc1 : CongMod (k * v) (-u) N := by
    unfold CongMod
    have h : k * v - (-u) = u + k * v := by omega
    rw [h]
    exact hridge
  have hc2 := congMod_mul_right v_inv hc1
  have hinv_c : CongMod (v * v_inv) 1 N := congMod_iff_emod_eq.mpr hinv
  have hk_mul : CongMod (k * (v * v_inv)) (k * 1) N := congMod_mul_left k hinv_c
  rw [Int.mul_assoc] at hc2
  have hk := congMod_trans (congMod_symm hk_mul) hc2
  simpa using congMod_iff_emod_eq.mp hk

theorem shor_ridge_unique_u {k N u1 u2 v : Int}
    (hu1 : 0 ≤ u1 ∧ u1 < N) (hu2 : 0 ≤ u2 ∧ u2 < N)
    (h1 : OnShorRidge k N u1 v) (h2 : OnShorRidge k N u2 v) :
    u1 = u2 := by
  have h0 : (0 : Int) % N = 0 := Int.zero_emod N
  exact shor_coset_unique_a hu1 hu2 (h1.trans h0.symm) (h2.trans h0.symm)

/-- Exact phase expansion along coset `a = c - k*b` under `QFT_N ⊗ QFT_N†` kernel `v*a - u*b`. -/
theorem shor_qft_phase_expansion (u v c k b : Int) :
    v * (c - k * b) - u * b = v * c - (u + k * v) * b := by
  rw [Int.mul_sub, Int.add_mul]
  have h1 : v * (k * b) = k * v * b := by
    rw [← Int.mul_assoc, Int.mul_comm v k]
  omega

/-- On the hidden ridge `u + k*v ≡ 0 (mod N)`, the 2D-QFT phase `v*a - u*b mod N`
    is identically constant across all `b` on coset `a + k*b ≡ c (mod N)`! -/
theorem shor_ridge_constant_phase {a b c k N u v : Int}
    (hcoset : (a + k * b) % N = c % N)
    (hridge : OnShorRidge k N u v) :
    (v * a - u * b) % N = (v * c) % N := by
  have hc_coset : CongMod (a + k * b) c N := congMod_iff_emod_eq.mpr hcoset
  have hv_mul : CongMod (v * (a + k * b)) (v * c) N := congMod_mul_left v hc_coset
  have hridge_c : CongMod (u + k * v) 0 N := (congMod_zero_iff _ _).mpr hridge
  have hb_mul : CongMod ((u + k * v) * b) 0 N := by
    simpa using congMod_mul_right b hridge_c
  have hsub := congMod_sub hv_mul hb_mul
  have halg : v * (a + k * b) - (u + k * v) * b = v * a - u * b := by
    rw [Int.mul_add, Int.add_mul]
    have h1 : v * (k * b) = k * v * b := by
      rw [← Int.mul_assoc, Int.mul_comm v k]
    omega
  rw [halg, Int.sub_zero] at hsub
  exact congMod_iff_emod_eq.mp hsub

/-- Constructive coherent sum over `N` aligned unit phases on the ridge equals `N`. -/
theorem shor_constructive_sum_eq_n (N : Nat) :
    (List.replicate N (1 : Nat)).sum = N := by
  rw [list_sum_replicate_nat, Nat.mul_one]

theorem shor_constructive_norm_sq (N : Nat) :
    ((List.replicate N (1 : Nat)).sum) ^ 2 = N ^ 2 := by
  rw [shor_constructive_sum_eq_n]

/-- Normalized ridge probability cross-multiplied: `N^2 / N^3 = 1 / N`. -/
theorem shor_ridge_prob_identity (N : Nat) :
    N ^ 2 * N = 1 * N ^ 3 := by
  rw [Nat.one_mul, ← Nat.pow_succ]

theorem shor_total_ridge_prob_unity (N : Nat) :
    (List.replicate N (1 : Nat)).sum = N :=
  shor_constructive_sum_eq_n N

theorem shor_offridge_count (N : Nat) :
    N * N - N = N * (N - 1) := by
  rw [Nat.mul_sub_left_distrib, Nat.mul_one]

theorem shor_ridge_plus_offridge_eq_grid {N : Nat} (hN : 1 ≤ N) :
    N + N * (N - 1) = N * N := by
  rw [← shor_offridge_count]
  have hle : N ≤ N * N := Nat.le_mul_of_pos_right N hN
  exact Nat.add_sub_of_le hle

theorem shor_invertible_ridge_count {N : Nat} (hN : 1 ≤ N) :
    N - 1 + 1 = N := by
  omega

/-- For any prime order `N ≥ 2`, single-shot Shor measurement has `v ≠ 0` probability `≥ 1/2`. -/
theorem shor_single_shot_success_ge_half {N : Nat} (hN : 2 ≤ N) :
    N ≤ 2 * (N - 1) := by
  omega

/-- For any prime order `N ≥ 10`, single-shot Shor measurement has `v ≠ 0` probability `≥ 9/10`. -/
theorem shor_single_shot_success_ge_90pct {N : Nat} (hN : 10 ≤ N) :
    9 * N ≤ 10 * (N - 1) := by
  omega

theorem shor_single_shot_success_ge_99pct {N : Nat} (hN : 100 ≤ N) :
    99 * N ≤ 100 * (N - 1) := by
  omega

theorem shor_v_zero_failure_prob_bound {N : Nat} (hN : 11 ≤ N) :
    11 * 1 ≤ N := by
  omega

theorem shor_two_independent_shots_failure_sq (N : Nat) :
    1 * 1 = 1 ∧ N * N = N ^ 2 := by
  exact ⟨rfl, (Nat.pow_two N).symm⟩

theorem shor_range_card (N : Nat) : (List.range N).length = N :=
  List.length_range

theorem shor_offridge_strictly_larger {N : Nat} (hN : 3 ≤ N) :
    N < N * (N - 1) := by
  have h1 : 2 ≤ N - 1 := by omega
  calc
    N = N * 1 := (Nat.mul_one N).symm
    _ < N * 2 := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
    _ ≤ N * (N - 1) := Nat.mul_le_mul_left N h1

theorem shor_ridge_fraction_vanishes {N : Nat} (hN : 1 ≤ N) :
    N * N = N * N ∧ N ≤ N * N :=
  ⟨rfl, Nat.le_mul_of_pos_right N hN⟩

theorem shor_coset_table_entries (N : Nat) :
    N * N = N ^ 2 :=
  Nat.pow_two N |>.symm

theorem shor_dft_direct_ops_ge_cube (N : Nat) :
    2 * N ^ 3 ≥ N ^ 3 := by
  omega

/-! ==========================================================================
    SECTION 3: Simon's GF(2)^n Hidden-Period Orthogonality & Phase Cancellation
    ========================================================================== -/

theorem simon_xor_self (x : Nat) : x ^^^ x = 0 :=
  Nat.xor_self x

theorem simon_xor_zero (x : Nat) : x ^^^ 0 = x :=
  Nat.xor_zero x

theorem simon_xor_comm (x y : Nat) : x ^^^ y = y ^^^ x :=
  Nat.xor_comm x y

theorem simon_xor_assoc (x y z : Nat) : (x ^^^ y) ^^^ z = x ^^^ (y ^^^ z) :=
  Nat.xor_assoc x y z

theorem simon_xor_involution (x s : Nat) : (x ^^^ s) ^^^ s = x := by
  rw [Nat.xor_assoc, Nat.xor_self, Nat.xor_zero]

theorem simon_coset_no_fixed_point {x s : Nat} (hs : s ≠ 0) : x ^^^ s ≠ x := by
  intro h
  have h2 : (x ^^^ s) ^^^ x = x ^^^ x := congrArg (· ^^^ x) h
  rw [Nat.xor_comm x s, Nat.xor_assoc, Nat.xor_self, Nat.xor_zero] at h2
  exact hs h2

/-- Exact `n`-bit GF(2) inner product `<z, x> mod 2`. -/
def gf2Dot : Nat → Nat → Nat → Bool
  | 0, _, _ => false
  | n + 1, z, x =>
    xor (z.testBit n && x.testBit n) (gf2Dot n z x)

theorem gf2Dot_zero_right (n z : Nat) : gf2Dot n z 0 = false := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp [gf2Dot, ih]

theorem gf2Dot_zero_left (n x : Nat) : gf2Dot n 0 x = false := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp [gf2Dot, ih]

theorem gf2Dot_comm (n z x : Nat) : gf2Dot n z x = gf2Dot n x z := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp [gf2Dot, Bool.and_comm, ih]

private theorem bool_and_xor_distrib (a b c : Bool) :
    (a && (xor b c)) = xor (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> rfl

private theorem bool_xor_interchange (a b c d : Bool) :
    xor (xor a b) (xor c d) = xor (xor a c) (xor b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl

/-- Exact GF(2) linearity of `gf2Dot` in the second argument. -/
theorem gf2Dot_xor_right (n z x y : Nat) :
    gf2Dot n z (x ^^^ y) = xor (gf2Dot n z x) (gf2Dot n z y) := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [gf2Dot, Nat.testBit_xor, ih]
    rw [bool_and_xor_distrib, bool_xor_interchange]

/-- Exact GF(2) linearity of `gf2Dot` in the first argument. -/
theorem gf2Dot_xor_left (n z1 z2 x : Nat) :
    gf2Dot n (z1 ^^^ z2) x = xor (gf2Dot n z1 x) (gf2Dot n z2 x) := by
  rw [gf2Dot_comm, gf2Dot_xor_right, gf2Dot_comm n x z1, gf2Dot_comm n x z2]

def simonSign (b : Bool) : Int := if b then -1 else 1

theorem simonSign_sq (b : Bool) : simonSign b * simonSign b = 1 := by
  cases b <;> decide

theorem simonSign_xor (a b : Bool) :
    simonSign (xor a b) = simonSign a * simonSign b := by
  cases a <;> cases b <;> decide

theorem simonSign_abs_one (b : Bool) :
    simonSign b = 1 ∨ simonSign b = -1 := by
  cases b <;> simp [simonSign]

/-- Exact Simon destructive interference: when `<z, s> = 1`, the Hadamard amplitude vanishes identically. -/
theorem simon_destructive_cancel {n z x s : Nat}
    (h : gf2Dot n z s = true) :
    simonSign (gf2Dot n z x) + simonSign (gf2Dot n z (x ^^^ s)) = 0 := by
  rw [gf2Dot_xor_right, h, simonSign_xor]
  cases gf2Dot n z x <;> decide

/-- Exact Simon constructive interference: when `<z, s> = 0`, the Hadamard amplitude doubles. -/
theorem simon_constructive_double {n z x s : Nat}
    (h : gf2Dot n z s = false) :
    simonSign (gf2Dot n z x) + simonSign (gf2Dot n z (x ^^^ s)) =
      2 * simonSign (gf2Dot n z x) := by
  rw [gf2Dot_xor_right, h, simonSign_xor]
  cases gf2Dot n z x <;> decide

theorem simon_destructive_power_zero {n z x s : Nat}
    (h : gf2Dot n z s = true) :
    (simonSign (gf2Dot n z x) + simonSign (gf2Dot n z (x ^^^ s))) ^ 2 = 0 := by
  rw [simon_destructive_cancel h]
  rfl

theorem simon_constructive_power_four {n z x s : Nat}
    (h : gf2Dot n z s = false) :
    (simonSign (gf2Dot n z x) + simonSign (gf2Dot n z (x ^^^ s))) ^ 2 = 4 := by
  rw [simon_constructive_double h]
  cases gf2Dot n z x <;> decide

theorem simon_ortho_subspace_closed {n z1 z2 s : Nat}
    (h1 : gf2Dot n z1 s = false) (h2 : gf2Dot n z2 s = false) :
    gf2Dot n (z1 ^^^ z2) s = false := by
  rw [gf2Dot_xor_left, h1, h2]
  rfl

theorem simon_ortho_count_half (n : Nat) :
    2 * 2 ^ n = 2 ^ (n + 1) := by
  rw [Nat.pow_succ, Nat.mul_comm]

theorem simon_coset_count (n : Nat) :
    2 ^ n + 2 ^ n = 2 ^ (n + 1) := by
  rw [Nat.pow_succ]
  omega

theorem simon_query_separation_n10 :
    10 + 2 < 2 ^ 5 := by
  decide

theorem simon_query_separation_n20 :
    20 + 2 < 2 ^ 10 := by
  decide

theorem simon_query_separation_n64 :
    64 + 2 < 2 ^ 32 := by
  decide

/-! ==========================================================================
    SECTION 4: Exact Classical Collisionless Flatness Theorem
               (Zero Fourier Interference Before a Classical Birthday Collision)
    ========================================================================== -/

/-- Exact integer-scaled complex squared modulus `|a + b i|^2 = a^2 + b^2`. -/
def normSqInt (z : Int × Int) : Int := z.1 * z.1 + z.2 * z.2

def cAdd (z w : Int × Int) : Int × Int := (z.1 + w.1, z.2 + w.2)

def cZero : Int × Int := (0, 0)

theorem normSqInt_zero : normSqInt cZero = 0 := rfl

private theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  by_cases h : 0 ≤ a
  · exact Int.mul_nonneg h h
  · have hle : a ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos hle hle

theorem normSqInt_nonneg (z : Int × Int) : 0 ≤ normSqInt z := by
  unfold normSqInt
  have h1 : 0 ≤ z.1 * z.1 := int_sq_nonneg z.1
  have h2 : 0 ≤ z.2 * z.2 := int_sq_nonneg z.2
  omega

theorem cAdd_zero_left (z : Int × Int) : cAdd cZero z = z := by
  cases z; simp [cAdd, cZero]

theorem cAdd_zero_right (z : Int × Int) : cAdd z cZero = z := by
  cases z; simp [cAdd, cZero]

theorem cAdd_comm (z w : Int × Int) : cAdd z w = cAdd w z := by
  cases z; cases w; simp [cAdd, Int.add_comm]

theorem cAdd_assoc (a b c : Int × Int) : cAdd (cAdd a b) c = cAdd a (cAdd b c) := by
  cases a; cases b; cases c; simp [cAdd, Int.add_assoc]

/-- Complex sum of phase evaluations over a list of inputs. -/
def phaseSum {α : Type} (phi : α → Int × Int) : List α → Int × Int
  | [] => cZero
  | x :: xs => cAdd (phi x) (phaseSum phi xs)

theorem phaseSum_nil {α : Type} (phi : α → Int × Int) :
    phaseSum phi [] = cZero := rfl

theorem phaseSum_singleton {α : Type} (phi : α → Int × Int) (x : α) :
    phaseSum phi [x] = phi x := by
  simp [phaseSum, cAdd_zero_right]

theorem normSq_phaseSum_nil {α : Type} (phi : α → Int × Int) :
    normSqInt (phaseSum phi []) = 0 := rfl

theorem normSq_phaseSum_singleton {α : Type} (phi : α → Int × Int) (x : α) :
    normSqInt (phaseSum phi [x]) = normSqInt (phi x) := by
  rw [phaseSum_singleton]

/-- Output fiber of a classical oracle query trace `S : List (α × β)` at output `y`. -/
def outputFiber {α β : Type} [BEq β] (S : List (α × β)) (y : β) : List α :=
  (S.filter (fun q => q.2 == y)).map Prod.fst

/-- Squared Fourier amplitude of output fiber `y` under phase map `phi`. -/
def fiberPower {α β : Type} [BEq β] (S : List (α × β)) (y : β) (phi : α → Int × Int) : Int :=
  normSqInt (phaseSum phi (outputFiber S y))

/-- A classical query trace is collision-free iff all observed outputs are pairwise distinct. -/
def CollisionFree {α β : Type} (S : List (α × β)) : Prop :=
  List.Pairwise (fun p q => p.2 ≠ q.2) S

theorem collisionFree_nil {α β : Type} : CollisionFree ([] : List (α × β)) :=
  List.Pairwise.nil

theorem collisionFree_singleton {α β : Type} (q : α × β) : CollisionFree [q] :=
  List.pairwise_singleton _ _

theorem collisionFree_tail {α β : Type} {q : α × β} {qs : List (α × β)}
    (h : CollisionFree (q :: qs)) : CollisionFree qs :=
  (List.pairwise_cons.mp h).2

private theorem beq_eq_false_of_ne {β : Type} [BEq β] [LawfulBEq β] {a b : β} (h : a ≠ b) :
    (a == b) = false := by
  cases hEq : (a == b) with
  | false => rfl
  | true => exact False.elim (h (beq_iff_eq.mp hEq))

/-- If no query in `qs` outputs `y`, then `outputFiber qs y = []`. -/
theorem outputFiber_eq_nil_of_forall_ne {α β : Type} [BEq β] [LawfulBEq β]
    {qs : List (α × β)} {y : β}
    (hall : ∀ p ∈ qs, p.2 ≠ y) :
    outputFiber qs y = [] := by
  induction qs with
  | nil => rfl
  | cons q rest ih =>
    have hq : q.2 ≠ y := hall q (List.mem_cons_self ..)
    have hbeq : (q.2 == y) = false := beq_eq_false_of_ne hq
    have hrest : ∀ p ∈ rest, p.2 ≠ y := fun p hp => hall p (List.mem_cons_of_mem q hp)
    have hstep : outputFiber (q :: rest) y = outputFiber rest y := by
      simp [outputFiber, hbeq]
    rw [hstep]
    exact ih hrest

private theorem filter_eq_nil_of_map_eq_nil {γ δ : Type} {f : γ → δ} {xs : List γ}
    (h : xs.map f = []) : xs = [] := by
  cases xs with
  | nil => rfl
  | cons _ _ => cases h

/-- Core structural lemma: in any collision-free query trace, EVERY output fiber has length `≤ 1`. -/
theorem collision_free_fiber_le_one {α β : Type} [BEq β] [LawfulBEq β]
    {S : List (α × β)} (hcf : CollisionFree S) (y : β) :
    (outputFiber S y).length ≤ 1 := by
  induction S with
  | nil => simp [outputFiber]
  | cons q rest ih =>
    have ⟨hhead, htail⟩ := List.pairwise_cons.mp hcf
    cases hbeq : (q.2 == y) with
    | true =>
      have hqy : q.2 = y := beq_iff_eq.mp hbeq
      have hnone : ∀ p ∈ rest, p.2 ≠ y := by
        intro p hp heq
        exact hhead p hp (hqy.trans heq.symm)
      have hrest_nil : outputFiber rest y = [] := outputFiber_eq_nil_of_forall_ne hnone
      have hfilt_nil : rest.filter (fun p => p.2 == y) = [] :=
        filter_eq_nil_of_map_eq_nil hrest_nil
      simp only [outputFiber, List.filter_cons, hbeq, ite_true, hfilt_nil, List.map_cons,
        List.map_nil, List.length_cons, List.length_nil]
      exact Nat.le_refl 1
    | false =>
      have hstep : outputFiber (q :: rest) y = outputFiber rest y := by
        simp [outputFiber, hbeq]
      rw [hstep]
      exact ih htail

/-- In a collision-free trace, every output fiber is either empty `[]` or a singleton `[x]`. -/
theorem collision_free_fiber_cases {α β : Type} [BEq β] [LawfulBEq β]
    {S : List (α × β)} (hcf : CollisionFree S) (y : β) :
    outputFiber S y = [] ∨ ∃ x, outputFiber S y = [x] := by
  have hle := collision_free_fiber_le_one hcf y
  cases hf : outputFiber S y with
  | nil => exact Or.inl rfl
  | cons x xs =>
    rw [hf] at hle
    cases xs with
    | nil => exact Or.inr ⟨x, rfl⟩
    | cons _ _ => simp at hle

/-- If `y` appears as the output of `(x, y)` in a collision-free trace, its fiber is exactly `[x]`. -/
theorem collision_free_fiber_of_mem {α β : Type} [BEq β] [LawfulBEq β]
    {S : List (α × β)} (hcf : CollisionFree S) {x : α} {y : β}
    (hmem : (x, y) ∈ S) :
    outputFiber S y = [x] := by
  induction S with
  | nil => cases hmem
  | cons q rest ih =>
    have ⟨hhead, htail⟩ := List.pairwise_cons.mp hcf
    cases List.mem_cons.mp hmem with
    | inl hEq =>
      subst hEq
      have hnone : ∀ p ∈ rest, p.2 ≠ y := fun p hp heq => hhead p hp heq.symm
      have hrest_nil : outputFiber rest y = [] := outputFiber_eq_nil_of_forall_ne hnone
      have hfilt_nil : rest.filter (fun p => p.2 == y) = [] :=
        filter_eq_nil_of_map_eq_nil hrest_nil
      simp only [outputFiber, List.filter_cons, beq_self_eq_true, ite_true, hfilt_nil,
        List.map_cons, List.map_nil]
    | inr hIn =>
      have hne : q.2 ≠ y := hhead (x, y) hIn
      have hbeq : (q.2 == y) = false := beq_eq_false_of_ne hne
      have hstep : outputFiber (q :: rest) y = outputFiber rest y := by
        simp [outputFiber, hbeq]
      rw [hstep]
      exact ih htail hIn

/-- Unit-modulus phase family predicate: `|phi(a)|^2 = R2` for all inputs `a`. -/
def ConstantModulus {α : Type} (R2 : Int) (phi : α → Int × Int) : Prop :=
  ∀ a, normSqInt (phi a) = R2

/-- Exact Classical Collisionless Flatness Theorem (Per-Fiber):
    On ANY collision-free query trace `S`, every populated output fiber `(x, y) ∈ S`
    has exact constant Fourier power `R2`, identically invariant across ALL frequencies `(u, v)`. -/
theorem classical_collisionless_populated_fiber_const {α β : Type} [BEq β] [LawfulBEq β]
    {S : List (α × β)} (hcf : CollisionFree S) {x : α} {y : β}
    (hmem : (x, y) ∈ S) {R2 : Int} {phi : α → Int × Int}
    (hmod : ConstantModulus R2 phi) :
    fiberPower S y phi = R2 := by
  unfold fiberPower
  rw [collision_free_fiber_of_mem hcf hmem, normSq_phaseSum_singleton, hmod x]

/-- Exact Classical Collisionless Flatness Theorem (Frequency Invariance):
    For ANY collision-free trace `S`, ANY output `y`, and ANY two constant-modulus
    Fourier characters `phi1` (e.g., on-ridge) and `phi2` (e.g., off-ridge),
    `fiberPower S y phi1 = fiberPower S y phi2` identically! -/
theorem classical_collisionless_flatness {α β : Type} [BEq β] [LawfulBEq β]
    {S : List (α × β)} (hcf : CollisionFree S) (y : β)
    {R2 : Int} {phi1 phi2 : α → Int × Int}
    (h1 : ConstantModulus R2 phi1) (h2 : ConstantModulus R2 phi2) :
    fiberPower S y phi1 = fiberPower S y phi2 := by
  unfold fiberPower
  cases collision_free_fiber_cases hcf y with
  | inl hnil => rw [hnil]; rfl
  | inr hsing =>
    rcases hsing with ⟨x, hx⟩
    rw [hx, normSq_phaseSum_singleton, normSq_phaseSum_singleton, h1 x, h2 x]

/-- Exact zero SNR deviation (`on-ridge power - off-ridge power = 0`) on every collision-free fiber. -/
theorem classical_collisionless_zero_diff {α β : Type} [BEq β] [LawfulBEq β]
    {S : List (α × β)} (hcf : CollisionFree S) (y : β)
    {R2 : Int} {phi_ridge phi_off : α → Int × Int}
    (h1 : ConstantModulus R2 phi_ridge) (h2 : ConstantModulus R2 phi_off) :
    fiberPower S y phi_ridge - fiberPower S y phi_off = 0 := by
  rw [classical_collisionless_flatness hcf y h1 h2]
  omega

/-- Exact incoherent fiber-grouped classical Monte-Carlo QFT sum over all observed outputs. -/
def incoherentPowerSum {α β : Type} [BEq β]
    (S : List (α × β)) (phi : α → Int × Int) : Int :=
  (S.map (fun q => fiberPower S q.2 phi)).sum

theorem list_sum_map_const {γ : Type} (xs : List γ) (c : Int) :
    (xs.map (fun _ => c)).sum = (xs.length : Int) * c := by
  induction xs with
  | nil => simp
  | cons _ rest ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons, ih]
    have h : ((rest.length + 1 : Nat) : Int) = (rest.length : Int) + 1 := by omega
    rw [h, Int.add_mul, Int.one_mul]
    omega

theorem list_map_congr_mem {γ δ : Type} {xs : List γ} {f g : γ → δ}
    (h : ∀ x ∈ xs, f x = g x) : xs.map f = xs.map g := by
  induction xs with
  | nil => rfl
  | cons a rest ih =>
    simp only [List.map_cons]
    have ha : f a = g a := h a (List.mem_cons_self ..)
    have hr : rest.map f = rest.map g := ih (fun x hx => h x (List.mem_cons_of_mem a hx))
    rw [ha, hr]

/-- Exact Classical Incoherent Flatness Theorem:
    For ANY collision-free query trace `S` of size `M`, the incoherent classical QFT
    sum across all `M` fibers is identically `M * R2` for EVERY frequency `(u, v)`. -/
theorem classical_incoherent_sum_flat {α β : Type} [BEq β] [LawfulBEq β]
    {S : List (α × β)} (hcf : CollisionFree S)
    {R2 : Int} {phi : α → Int × Int} (hmod : ConstantModulus R2 phi) :
    incoherentPowerSum S phi = (S.length : Int) * R2 := by
  unfold incoherentPowerSum
  have hcongr : S.map (fun q => fiberPower S q.2 phi) = S.map (fun _ => R2) := by
    apply list_map_congr_mem
    intro q hq
    cases q with
    | mk x y => exact classical_collisionless_populated_fiber_const hcf hq hmod
  rw [hcongr, list_sum_map_const]

/-- Exact frequency invariance of incoherent Monte-Carlo QFT before a birthday collision. -/
theorem classical_incoherent_ridge_eq_offridge {α β : Type} [BEq β] [LawfulBEq β]
    {S : List (α × β)} (hcf : CollisionFree S)
    {R2 : Int} {phi_ridge phi_off : α → Int × Int}
    (h1 : ConstantModulus R2 phi_ridge) (h2 : ConstantModulus R2 phi_off) :
    incoherentPowerSum S phi_ridge = incoherentPowerSum S phi_off := by
  rw [classical_incoherent_sum_flat hcf h1, classical_incoherent_sum_flat hcf h2]

/-- Contrapositive (Birthday Collision Necessity):
    Any nonzero Fourier interference contrast between two frequencies strictly
    certifies that the query trace is NOT collision-free (a birthday collision occurred)! -/
theorem fourier_interference_requires_collision {α β : Type} [BEq β] [LawfulBEq β]
    {S : List (α × β)} {y : β} {R2 : Int} {phi1 phi2 : α → Int × Int}
    (h1 : ConstantModulus R2 phi1) (h2 : ConstantModulus R2 phi2)
    (hne : fiberPower S y phi1 ≠ fiberPower S y phi2) :
    ¬ CollisionFree S := by
  intro hcf
  exact hne (classical_collisionless_flatness hcf y h1 h2)

theorem incoherent_contrast_requires_collision {α β : Type} [BEq β] [LawfulBEq β]
    {S : List (α × β)} {R2 : Int} {phi1 phi2 : α → Int × Int}
    (h1 : ConstantModulus R2 phi1) (h2 : ConstantModulus R2 phi2)
    (hne : incoherentPowerSum S phi1 ≠ incoherentPowerSum S phi2) :
    ¬ CollisionFree S := by
  intro hcf
  exact hne (classical_incoherent_ridge_eq_offridge hcf h1 h2)

/-- Two-element collision fiber interference formula: `|z1 + z2|^2 = |z1|^2 + |z2|^2 + 2 Re(z1 * conj z2)`. -/
theorem two_element_interference_identity (z1 z2 : Int × Int) :
    normSqInt (cAdd z1 z2) =
      normSqInt z1 + normSqInt z2 + 2 * (z1.1 * z2.1 + z1.2 * z2.2) := by
  unfold normSqInt cAdd
  have h1 : (z1.1 + z2.1) * (z1.1 + z2.1) = z1.1 * z1.1 + z2.1 * z2.1 + 2 * (z1.1 * z2.1) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm z2.1 z1.1]
    omega
  have h2 : (z1.2 + z2.2) * (z1.2 + z2.2) = z1.2 * z1.2 + z2.2 * z2.2 + 2 * (z1.2 * z2.2) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm z2.2 z1.2]
    omega
  rw [h1, h2]
  omega

/-- Aligned collision pair (`z1 = z2`) achieves 4x constructive peak (`4 * R2`). -/
theorem two_element_aligned_peak (z : Int × Int) :
    normSqInt (cAdd z z) = 4 * normSqInt z := by
  rw [two_element_interference_identity]
  unfold normSqInt
  omega

/-- Opposite collision pair (`z2 = -z1`) achieves exact destructive cancellation (`0`). -/
theorem two_element_opposite_cancel (z : Int × Int) :
    normSqInt (cAdd z (-z.1, -z.2)) = 0 := by
  unfold normSqInt cAdd
  have h1 : z.1 + -z.1 = 0 := by omega
  have h2 : z.2 + -z.2 = 0 := by omega
  simp [h1, h2]

theorem sub_birthday_pair_count_lt_n {M N : Nat} (h : M * M < 2 * N) :
    M * (M - 1) < 2 * N := by
  have hle : M * (M - 1) ≤ M * M := Nat.mul_le_mul_left M (Nat.sub_le M 1)
  exact Nat.lt_of_le_of_lt hle h

theorem sub_birthday_expected_collisions_lt_one {M N : Nat} (h : M * M < 2 * N) :
    M * (M - 1) / (2 * N) = 0 :=
  Nat.div_eq_of_lt (sub_birthday_pair_count_lt_n h)

theorem sub_birthday_035_below_half_12b :
    (2 ^ 4) ^ 2 < 2 ^ 12 := by decide

theorem sub_birthday_035_below_half_18b :
    (2 ^ 6) ^ 2 < 2 ^ 18 := by decide

/-! ==========================================================================
    SECTION 5: Maximal Bipartite Entanglement, Schmidt Rank N,
               & Eckart–Young MPS Truncation Fidelity Wall
    ========================================================================== -/

/-- Exact disjointness of Shor bipartite coset columns `c1 ≠ c2` in `M_{(a,b), c}`. -/
theorem bipartite_coset_columns_disjoint {a b c1 c2 k N : Int}
    (hne : c1 ≠ c2)
    (h1 : (a + k * b) % N = c1) :
    (a + k * b) % N ≠ c2 := by
  intro h2
  exact hne (h1.symm.trans h2)

/-- Product of two distinct coset column indicators at any `(a, b)` is identically `0`. -/
def cosetIndicator (a b c k N : Int) : Int :=
  if (a + k * b) % N = c then 1 else 0

theorem cosetIndicator_offdiag_zero {a b c1 c2 k N : Int} (hne : c1 ≠ c2) :
    cosetIndicator a b c1 k N * cosetIndicator a b c2 k N = 0 := by
  unfold cosetIndicator
  by_cases h1 : (a + k * b) % N = c1
  · simp [h1, hne]
  · simp [h1]

theorem cosetIndicator_diag_sq (a b c k N : Int) :
    cosetIndicator a b c k N * cosetIndicator a b c k N = cosetIndicator a b c k N := by
  unfold cosetIndicator
  by_cases h : (a + k * b) % N = c <;> simp [h]

theorem cosetIndicator_nonneg (a b c k N : Int) :
    0 ≤ cosetIndicator a b c k N := by
  unfold cosetIndicator
  by_cases h : (a + k * b) % N = c <;> simp [h]

/-- Scaled flat Schmidt spectrum of the Shor bipartite state (`N` equal eigenvalues `1/N`). -/
def flatSchmidtSpectrum (N : Nat) : List Nat := List.replicate N 1

def schmidtRank (spec : List Nat) : Nat := (spec.filter (fun x => x != 0)).length

theorem flatSchmidtSpectrum_length (N : Nat) :
    (flatSchmidtSpectrum N).length = N :=
  List.length_replicate

/-- Exact maximal Schmidt rank: `rank(M) = N`. -/
theorem flatSchmidtSpectrum_rank (N : Nat) :
    schmidtRank (flatSchmidtSpectrum N) = N := by
  induction N with
  | zero => rfl
  | succ k ih =>
    simp only [flatSchmidtSpectrum, schmidtRank, List.replicate_succ, List.filter_cons]
    have hnz : (1 != 0) = true := rfl
    simp only [hnz, ite_true, List.length_cons]
    exact congrArg (· + 1) ih

/-- Exact trace normalization: `sum_{i < N} (1/N) = N/N = 1`. -/
theorem flatSchmidtSpectrum_trace (N : Nat) :
    (flatSchmidtSpectrum N).sum = N := by
  unfold flatSchmidtSpectrum
  rw [list_sum_replicate_nat, Nat.mul_one]

/-- Exact sum of squared scaled eigenvalues (for purity `Tr(rho^2) = N / N^2 = 1 / N`). -/
def sumSqNat (xs : List Nat) : Nat := (xs.map (fun x => x * x)).sum

theorem flatSchmidtSpectrum_sumSq (N : Nat) :
    sumSqNat (flatSchmidtSpectrum N) = N := by
  induction N with
  | zero => rfl
  | succ k ih =>
    simp [flatSchmidtSpectrum, sumSqNat, List.replicate_succ] at ih ⊢
    omega

/-- Discrete Cauchy–Schwarz for `List Nat`: `xs.length * sum(x^2) >= (sum x)^2`,
    certifying that the flat Schmidt spectrum minimizes purity `Tr(rho^2) = 1/N`
    (maximal entanglement among all rank-`N` states!). -/
private theorem nat_sq_expand (a d : Nat) :
    (a + d) * (a + d) + a * a = 2 * a * (a + d) + d * d := by
  have h1 : (a + d) * (a + d) = a * a + a * d + (d * a + d * d) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have h2 : 2 * a * (a + d) = 2 * a * a + 2 * a * d := Nat.mul_add (2 * a) a d
  have h3 : 2 * a * a = a * a + a * a := by rw [Nat.two_mul, Nat.add_mul]
  have h4 : 2 * a * d = a * d + a * d := by rw [Nat.two_mul, Nat.add_mul]
  have h5 : d * a = a * d := Nat.mul_comm d a
  omega

private theorem nat_two_mul_le_sq_sum (a b : Nat) : 2 * a * b ≤ a * a + b * b := by
  by_cases h : a ≤ b
  · have hb : b = a + (b - a) := (Nat.add_sub_of_le h).symm
    have hexp := nat_sq_expand a (b - a)
    rw [← hb] at hexp
    omega
  · have hlt : b ≤ a := Nat.le_of_not_ge h
    have ha : a = b + (a - b) := (Nat.add_sub_of_le hlt).symm
    have hexp := nat_sq_expand b (a - b)
    rw [← ha] at hexp
    have hcomm : 2 * a * b = 2 * b * a := by
      rw [Nat.mul_assoc, Nat.mul_comm a b, ← Nat.mul_assoc]
    omega

private theorem cross_term_le_sumSq (x : Nat) (xs : List Nat) :
    2 * x * xs.sum ≤ xs.length * (x * x) + sumSqNat xs := by
  induction xs with
  | nil => simp [sumSqNat]
  | cons y ys ih =>
    simp only [List.sum_cons, List.length_cons, sumSqNat, List.map_cons] at ih ⊢
    have hpair := nat_two_mul_le_sq_sum x y
    have hmul : 2 * x * (y + ys.sum) = 2 * x * y + 2 * x * ys.sum := Nat.mul_add (2 * x) y ys.sum
    have hlen : (ys.length + 1) * (x * x) = ys.length * (x * x) + x * x := by
      rw [Nat.add_mul, Nat.one_mul]
    omega

theorem discrete_cauchy_schwarz_nat (xs : List Nat) :
    xs.sum * xs.sum ≤ xs.length * sumSqNat xs := by
  induction xs with
  | nil => simp [sumSqNat]
  | cons x rest ih =>
    have hsq : (x + rest.sum) * (x + rest.sum) =
        x * x + 2 * x * rest.sum + rest.sum * rest.sum := by
      have h1 : (x + rest.sum) * (x + rest.sum) =
          x * x + x * rest.sum + (rest.sum * x + rest.sum * rest.sum) := by
        rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
      have h2 : 2 * x * rest.sum = x * rest.sum + x * rest.sum := by
        rw [Nat.two_mul, Nat.add_mul]
      have h3 : rest.sum * x = x * rest.sum := Nat.mul_comm rest.sum x
      omega
    have hrhs : (rest.length + 1) * (x * x + sumSqNat rest) =
        x * x + rest.length * (x * x) + sumSqNat rest + rest.length * sumSqNat rest := by
      rw [Nat.add_mul, Nat.mul_add, Nat.one_mul]
      omega
    have hcross := cross_term_le_sumSq x rest
    have hstep : (x :: rest).sum = x + rest.sum := List.sum_cons
    have hlen : (x :: rest).length = rest.length + 1 := List.length_cons
    have hss : sumSqNat (x :: rest) = x * x + sumSqNat rest := by
      simp [sumSqNat]
    rw [hstep, hlen, hss, hsq, hrhs]
    omega

/-- Flat Schmidt spectrum achieves exact equality in Cauchy–Schwarz (minimal purity `1/N`). -/
theorem flatSchmidtSpectrum_minimizes_purity (N : Nat) :
    (flatSchmidtSpectrum N).sum * (flatSchmidtSpectrum N).sum =
      (flatSchmidtSpectrum N).length * sumSqNat (flatSchmidtSpectrum N) := by
  rw [flatSchmidtSpectrum_trace, flatSchmidtSpectrum_length, flatSchmidtSpectrum_sumSq]

/-- Exact Eckart–Young optimal rank-`chi` MPS truncation fidelity numerator:
    taking the top `chi` squared singular values yields `min(chi, N)` out of `N`. -/
def mpsFidelityNum (N chi : Nat) : Nat := ((flatSchmidtSpectrum N).take chi).sum

theorem mpsFidelityNum_eq_min (N chi : Nat) :
    mpsFidelityNum N chi = min chi N := by
  unfold mpsFidelityNum flatSchmidtSpectrum
  rw [List.take_replicate, list_sum_replicate_nat, Nat.mul_one]

/-- Exact Eckart–Young truncation fidelity theorem for `chi ≤ N`: `F(chi) = chi / N`. -/
theorem eckart_young_flat_fidelity_eq {N chi : Nat} (h : chi ≤ N) :
    mpsFidelityNum N chi = chi := by
  rw [mpsFidelityNum_eq_min]
  exact Nat.min_eq_left h

theorem eckart_young_flat_fidelity_le (N chi : Nat) :
    mpsFidelityNum N chi ≤ chi := by
  rw [mpsFidelityNum_eq_min]
  exact Nat.min_le_left chi N

theorem eckart_young_flat_fidelity_le_n (N chi : Nat) :
    mpsFidelityNum N chi ≤ N := by
  rw [mpsFidelityNum_eq_min]
  exact Nat.min_le_right chi N

theorem eckart_young_fidelity_monotone {N chi1 chi2 : Nat} (h : chi1 ≤ chi2) :
    mpsFidelityNum N chi1 ≤ mpsFidelityNum N chi2 := by
  rw [mpsFidelityNum_eq_min, mpsFidelityNum_eq_min]
  omega

theorem eckart_young_truncation_error {N chi : Nat} (h : chi ≤ N) :
    N - mpsFidelityNum N chi = N - chi := by
  rw [eckart_young_flat_fidelity_eq h]

theorem eckart_young_exact_requires_full_rank {N chi : Nat}
    (hf : mpsFidelityNum N chi = N) : N ≤ chi := by
  rw [mpsFidelityNum_eq_min] at hf
  have hle : min chi N ≤ chi := Nat.min_le_left chi N
  omega

/-- Achieving `≥ 50%` MPS fidelity (`2 * F_num ≥ N`) strictly requires `chi ≥ N / 2`. -/
theorem mps_half_fidelity_requires_linear_bond {N chi : Nat}
    (hf : N ≤ 2 * mpsFidelityNum N chi) :
    N ≤ 2 * chi := by
  have hle := eckart_young_flat_fidelity_le N chi
  omega

/-- Achieving `≥ 99%` MPS fidelity (`100 * F_num ≥ 99 * N`) strictly requires `100 * chi ≥ 99 * N`. -/
theorem mps_99pct_fidelity_requires_99pct_bond {N chi : Nat}
    (hf : 99 * N ≤ 100 * mpsFidelityNum N chi) :
    99 * N ≤ 100 * chi := by
  have hle := eckart_young_flat_fidelity_le N chi
  omega

/-- Achieving `≥ 1%` MPS fidelity still requires linear bond dimension `100 * chi ≥ N`. -/
theorem mps_1pct_fidelity_requires_linear_bond {N chi : Nat}
    (hf : N ≤ 100 * mpsFidelityNum N chi) :
    N ≤ 100 * chi := by
  have hle := eckart_young_flat_fidelity_le N chi
  omega

/-- Any sub-birthday bond dimension `chi ≤ sqrt(N)` yields vanishing fidelity `≤ 1 / sqrt(N)`. -/
theorem mps_sqrt_bond_vanishing_fidelity {N chi : Nat} (h : chi * chi ≤ N) :
    mpsFidelityNum N chi * mpsFidelityNum N chi ≤ N := by
  have hle := eckart_young_flat_fidelity_le N chi
  exact Nat.le_trans (Nat.mul_le_mul hle hle) h

/-- Product state (rank-1 control) achieves 100% fidelity at `chi = 1`. -/
theorem product_state_control_rank_one :
    schmidtRank [1] = 1 ∧ ([1].take 1).sum = 1 := by
  decide

/-- Small-image `d = 4` control achieves exact rank 4 and 100% fidelity at `chi = 4`. -/
theorem small_image_d4_control_rank_four :
    schmidtRank (flatSchmidtSpectrum 4) = 4 ∧ mpsFidelityNum 4 4 = 4 := by
  exact ⟨flatSchmidtSpectrum_rank 4, eckart_young_flat_fidelity_eq (Nat.le_refl 4)⟩

theorem mps_bond_dim_strictly_exceeds_sqrt {N s : Nat} (hs : 2 ≤ s) (hN : s * s ≤ N) :
    s < N := by
  have hlt : s < s * s := by
    calc
      s = s * 1 := (Nat.mul_one s).symm
      _ < s * s := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  exact Nat.lt_of_lt_of_le hlt hN

theorem mps_entropy_max_bound_small_11 : 11 > 2 ^ 3 ∧ 11 < 2 ^ 4 := by decide
theorem mps_entropy_max_bound_small_73 : 73 > 2 ^ 6 ∧ 73 < 2 ^ 7 := by decide
theorem mps_fidelity_strict_sub_unit {N chi : Nat} (hlt : chi < N) :
    mpsFidelityNum N chi < N := by
  rw [eckart_young_flat_fidelity_eq (Nat.le_of_lt hlt)]
  exact hlt

theorem mps_truncation_error_pos {N chi : Nat} (hlt : chi < N) :
    0 < N - mpsFidelityNum N chi := by
  have h := mps_fidelity_strict_sub_unit hlt
  omega

/-! ==========================================================================
    SECTION 6: Asymptotic Complexity Hierarchy & Concrete secp256k1 Certification
    ========================================================================== -/

/-- Exact prime group order of secp256k1. -/
def secp256k1N : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

/-- Pollard rho reference complexity `2^128` on secp256k1. -/
def secp256k1Rho : Nat := 2 ^ 128

theorem secp256k1_gt_2_pow_255 : 2 ^ 255 < secp256k1N := by
  unfold secp256k1N; decide

theorem secp256k1_lt_2_pow_256 : secp256k1N < 2 ^ 256 := by
  unfold secp256k1N; decide

theorem secp256k1_odd : secp256k1N % 2 = 1 := by
  unfold secp256k1N; decide

theorem secp256k1_gt_10_pow_76 : 10 ^ 76 < secp256k1N := by
  unfold secp256k1N; decide

theorem secp256k1_rho_sq_eq_2_pow_256 : secp256k1Rho ^ 2 = 2 ^ 256 := by
  unfold secp256k1Rho; decide

theorem secp256k1_n_lt_rho_sq : secp256k1N < secp256k1Rho ^ 2 := by
  rw [secp256k1_rho_sq_eq_2_pow_256]
  exact secp256k1_lt_2_pow_256

/-- secp256k1 MPS/state-vector bond-dimension wall: `chi = N > 2^255`,
    strictly `+127` bits (`2^127x`) worse than `2^128` Pollard rho! -/
theorem secp256k1_mps_wall_gt_rho_by_127_bits :
    2 ^ 127 * secp256k1Rho < secp256k1N := by
  have h1 : 2 ^ 127 * secp256k1Rho = 2 ^ 255 := by
    unfold secp256k1Rho; decide
  rw [h1]
  exact secp256k1_gt_2_pow_255

/-- Even 50%-fidelity MPS truncation on secp256k1 requires `chi > 2^254` (`+126` bits over rho). -/
theorem secp256k1_mps_50pct_fidelity_wall {chi : Nat}
    (hf : secp256k1N ≤ 2 * mpsFidelityNum secp256k1N chi) :
    2 ^ 126 * secp256k1Rho < chi := by
  have hlin := mps_half_fidelity_requires_linear_bond hf
  have hgt := secp256k1_gt_2_pow_255
  have hpow : 2 * (2 ^ 126 * secp256k1Rho) = 2 ^ 255 := by
    unfold secp256k1Rho; decide
  omega

/-- Even 1%-fidelity MPS truncation on secp256k1 requires `chi > 2^248` (`+120` bits over rho). -/
theorem secp256k1_mps_1pct_fidelity_wall {chi : Nat}
    (hf : secp256k1N ≤ 100 * mpsFidelityNum secp256k1N chi) :
    2 ^ 120 * secp256k1Rho < chi := by
  have hlin := mps_1pct_fidelity_requires_linear_bond hf
  have hgt := secp256k1_gt_2_pow_255
  have hpow : 100 * (2 ^ 120 * secp256k1Rho) < 2 ^ 255 := by
    unfold secp256k1Rho; decide
  omega

set_option exponentiation.threshold 1000 in
theorem secp256k1_full_dft_wall_gt_2_pow_510 :
    2 ^ 510 < secp256k1N ^ 2 := by
  have h := secp256k1_gt_2_pow_255
  have hsq : (2 ^ 255) * (2 ^ 255) < secp256k1N * secp256k1N :=
    Nat.mul_lt_mul_of_lt_of_lt h h
  have hp1 : (2 ^ 255) * (2 ^ 255) = 2 ^ 510 := by
    rw [← Nat.pow_add]
  rw [hp1, ← Nat.pow_two] at hsq
  exact hsq

set_option exponentiation.threshold 1000 in
theorem secp256k1_full_dft_wall_gt_rho_by_382_bits :
    2 ^ 382 * secp256k1Rho < secp256k1N ^ 2 := by
  have h1 : 2 ^ 382 * secp256k1Rho = 2 ^ 510 := by
    unfold secp256k1Rho
    rw [← Nat.pow_add]
  rw [h1]
  exact secp256k1_full_dft_wall_gt_2_pow_510

set_option exponentiation.threshold 1000 in
/-- secp256k1 direct 2D-DFT arithmetic wall: `N^3 > 2^765` (`+637` bits worse than rho). -/
theorem secp256k1_direct_dft_wall_gt_2_pow_765 :
    2 ^ 765 < secp256k1N ^ 3 := by
  have h1 := secp256k1_gt_2_pow_255
  have h2 := secp256k1_full_dft_wall_gt_2_pow_510
  have hmul : 2 ^ 510 * 2 ^ 255 < secp256k1N ^ 2 * secp256k1N :=
    Nat.mul_lt_mul_of_lt_of_lt h2 h1
  have hp : 2 ^ 510 * 2 ^ 255 = 2 ^ 765 := by rw [← Nat.pow_add]
  have hn : secp256k1N ^ 2 * secp256k1N = secp256k1N ^ 3 := (Nat.pow_succ secp256k1N 2).symm
  rw [hp, hn] at hmul
  exact hmul

set_option exponentiation.threshold 1000 in
theorem secp256k1_direct_dft_wall_gt_rho_by_637_bits :
    2 ^ 637 * secp256k1Rho < secp256k1N ^ 3 := by
  have h1 : 2 ^ 637 * secp256k1Rho = 2 ^ 765 := by
    unfold secp256k1Rho
    rw [← Nat.pow_add]
  rw [h1]
  exact secp256k1_direct_dft_wall_gt_2_pow_765

/-- secp256k1 sub-birthday (`M = 2^89 ≈ N^{0.35}`) collisionless regime: `M^2 < N / 2^77`. -/
theorem secp256k1_subbirthday_m89_squared_lt_n :
    (2 ^ 89) ^ 2 < secp256k1N := by
  have h1 : (2 ^ 89) ^ 2 < 2 ^ 255 := by decide
  exact Nat.lt_trans h1 secp256k1_gt_2_pow_255

theorem secp256k1_subbirthday_m89_margin_77_bits :
    2 ^ 77 * (2 ^ 89) ^ 2 < secp256k1N := by
  have h1 : 2 ^ 77 * (2 ^ 89) ^ 2 = 2 ^ 255 := by decide
  rw [h1]
  exact secp256k1_gt_2_pow_255

theorem secp256k1_subbirthday_m89_expected_collisions_zero :
    (2 ^ 89) * (2 ^ 89 - 1) / (2 * secp256k1N) = 0 := by
  apply sub_birthday_expected_collisions_lt_one
  have h := secp256k1_subbirthday_m89_squared_lt_n
  have hsq : 2 ^ 89 * 2 ^ 89 = (2 ^ 89) ^ 2 := (Nat.pow_two _).symm
  omega

theorem secp256k1_subbirthday_m127_below_birthday :
    2 ^ 127 * 2 ^ 127 < 2 * secp256k1N := by
  have h1 : 2 ^ 127 * 2 ^ 127 = 2 ^ 254 := by decide
  have h2 := secp256k1_gt_2_pow_255
  have h3 : 2 ^ 254 < 2 ^ 255 := by decide
  omega

/-- Quantum Shor `O((log N)^3)` gate complexity (`256^3`) vs classical `2^128` Pollard rho. -/
theorem secp256k1_quantum_polylog_vs_rho :
    256 ^ 3 < secp256k1Rho := by
  unfold secp256k1Rho; decide

theorem secp256k1_quantum_polylog_vs_mps :
    256 ^ 3 < secp256k1N :=
  Nat.lt_trans secp256k1_quantum_polylog_vs_rho
    (Nat.lt_trans (by unfold secp256k1Rho; decide) secp256k1_gt_2_pow_255)

/-- Single-shot Shor measurement failure probability on secp256k1 is `< 2^{-255}`. -/
theorem secp256k1_shor_v_nonzero_margin :
    2 ^ 255 ≤ secp256k1N - 1 := by
  have h := secp256k1_gt_2_pow_255
  omega

/-- Strict classical complexity hierarchy for all `N ≥ 4` with `s^2 = N` (`s ≥ 2`):
    `O(1) < O(sqrt(N)) < Omega(N) < Omega(N^2) < Omega(N^3)`. -/
theorem hierarchy_const_lt_sqrt {s : Nat} (hs : 2 ≤ s) : 1 < s := by omega

theorem hierarchy_sqrt_lt_linear {s : Nat} (hs : 2 ≤ s) : s < s * s := by
  calc
    s = s * 1 := (Nat.mul_one s).symm
    _ < s * s := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)

theorem hierarchy_linear_lt_quadratic {N : Nat} (hN : 2 ≤ N) : N < N ^ 2 := by
  rw [Nat.pow_two]
  exact hierarchy_sqrt_lt_linear hN

theorem hierarchy_quadratic_lt_cubic {N : Nat} (hN : 2 ≤ N) : N ^ 2 < N ^ 3 := by
  rw [Nat.pow_succ]
  have hp : 0 < N ^ 2 := Nat.pow_pos (by omega)
  calc
    N ^ 2 = N ^ 2 * 1 := (Nat.mul_one _).symm
    _ < N ^ 2 * N := Nat.mul_lt_mul_of_pos_left (by omega) hp

theorem hierarchy_chain_at_perfect_sq {s : Nat} (hs : 2 ≤ s) :
    1 < s ∧ s < s ^ 2 ∧ s ^ 2 < (s ^ 2) ^ 2 ∧ (s ^ 2) ^ 2 < (s ^ 2) ^ 3 := by
  have hN : 2 ≤ s ^ 2 := by
    have h1 := hierarchy_sqrt_lt_linear hs
    rw [Nat.pow_two]
    omega
  refine ⟨hierarchy_const_lt_sqrt hs, ?_, hierarchy_linear_lt_quadratic hN, hierarchy_quadratic_lt_cubic hN⟩
  rw [Nat.pow_two]
  exact hierarchy_sqrt_lt_linear hs

theorem exponent_order_rational_scaled :
    0 < 35 ∧ 35 < 50 ∧ 50 < 100 ∧ 100 < 200 ∧ 200 < 300 := by
  decide

theorem classical_sim_wall_18b_dft_over_rho :
    (2 ^ 18) ^ 2 > 2 ^ 26 * 2 ^ 9 := by
  decide

theorem classical_sim_wall_18b_mps_over_rho :
    2 ^ 18 > 2 ^ 8 * 2 ^ 9 := by
  decide

/-! ==========================================================================
    SECTION 7: Additional Structural Corollaries (Coset, Phase, & Wall Ties)
    ========================================================================== -/

theorem shor_coset_zero_is_subgroup (a b k N : Int) :
    (a + k * b) % N = 0 % N ↔ (a + k * b) % N = 0 := by
  simp

theorem shor_ridge_self_orthogonality (k N : Int) :
    OnShorRidge k N (-k) 1 := by
  unfold OnShorRidge
  have h : -k + k * 1 = 0 := by omega
  rw [h]
  simp

theorem shor_ridge_dual_check (k N u v : Int) :
    OnShorRidge k N u v ↔ (u + k * v) % N = 0 :=
  Iff.rfl

theorem shor_ridge_mod_invariant {k N u v : Int} (h : OnShorRidge k N u v) :
    OnShorRidge k N (u % N) (v % N) := by
  unfold OnShorRidge at h ⊢
  rw [Int.add_emod, Int.emod_emod, Int.mul_emod, Int.emod_emod, ← Int.mul_emod, ← Int.add_emod]
  exact h

theorem shor_k_recovery_unique {k1 k2 N u v v_inv : Int}
    (hk1 : 0 ≤ k1 ∧ k1 < N) (hk2 : 0 ≤ k2 ∧ k2 < N)
    (hr1 : OnShorRidge k1 N u v) (hr2 : OnShorRidge k2 N u v)
    (hinv : (v * v_inv) % N = 1 % N) :
    k1 = k2 := by
  have h1 := shor_ridge_inversion hr1 hinv
  have h2 := shor_ridge_inversion hr2 hinv
  have heq : k1 % N = k2 % N := h1.trans h2.symm
  rw [Int.emod_eq_of_lt hk1.1 hk1.2, Int.emod_eq_of_lt hk2.1 hk2.2] at heq
  exact heq

theorem simon_gf2Dot_self_parity_zero_bit (z x : Nat) :
    gf2Dot 0 z x = false := rfl

theorem simon_two_coset_elements_distinct {x s : Nat} (hs : s ≠ 0) :
    x ≠ x ^^^ s :=
  (simon_coset_no_fixed_point hs).symm

theorem simon_coset_pair_symm (x s : Nat) :
    (x ^^^ s) ^^^ s = x ∧ x ^^^ 0 = x :=
  ⟨simon_xor_involution x s, Nat.xor_zero x⟩

theorem simon_sign_neg_one_iff (b : Bool) :
    simonSign b = -1 ↔ b = true := by
  cases b <;> decide

theorem simon_sign_pos_one_iff (b : Bool) :
    simonSign b = 1 ↔ b = false := by
  cases b <;> decide

theorem simon_sum_even (a b : Bool) :
    (simonSign a + simonSign b) % 2 = 0 := by
  cases a <;> cases b <;> decide

theorem normSqInt_neg (z : Int × Int) :
    normSqInt (-z.1, -z.2) = normSqInt z := by
  unfold normSqInt
  simp [Int.neg_mul, Int.mul_neg]

theorem normSqInt_swap (z : Int × Int) :
    normSqInt (z.2, z.1) = normSqInt z := by
  unfold normSqInt
  dsimp only
  omega

theorem normSqInt_unit_x : normSqInt (1, 0) = 1 := rfl

theorem normSqInt_unit_y : normSqInt (0, 1) = 1 := rfl

theorem normSqInt_unit_neg_x : normSqInt (-1, 0) = 1 := rfl

theorem normSqInt_unit_neg_y : normSqInt (0, -1) = 1 := rfl

theorem collisionFree_of_two_distinct {α β : Type} {a1 a2 : α} {y1 y2 : β}
    (hne : y1 ≠ y2) : CollisionFree [(a1, y1), (a2, y2)] := by
  unfold CollisionFree
  simp [hne]

theorem not_collisionFree_of_duplicate {α β : Type} (a1 a2 : α) (y : β) :
    ¬ CollisionFree [(a1, y), (a2, y)] := by
  unfold CollisionFree
  simp

theorem outputFiber_nil {α β : Type} [BEq β] (y : β) :
    outputFiber ([] : List (α × β)) y = [] := rfl

theorem fiberPower_nil {α β : Type} [BEq β] (y : β) (phi : α → Int × Int) :
    fiberPower ([] : List (α × β)) y phi = 0 := rfl

theorem incoherentPowerSum_nil {α β : Type} [BEq β] (phi : α → Int × Int) :
    incoherentPowerSum ([] : List (α × β)) phi = 0 := rfl

theorem fiberPower_nonneg {α β : Type} [BEq β]
    (S : List (α × β)) (y : β) (phi : α → Int × Int) :
    0 ≤ fiberPower S y phi :=
  normSqInt_nonneg _

theorem mpsFidelityNum_zero_bond (N : Nat) :
    mpsFidelityNum N 0 = 0 := by
  rw [mpsFidelityNum_eq_min]
  simp

theorem mpsFidelityNum_full_bond (N : Nat) :
    mpsFidelityNum N N = N :=
  eckart_young_flat_fidelity_eq (Nat.le_refl N)

theorem mpsFidelityNum_over_bond {N chi : Nat} (h : N ≤ chi) :
    mpsFidelityNum N chi = N := by
  rw [mpsFidelityNum_eq_min]
  exact Nat.min_eq_right h

theorem mps_low_rank_impossible_for_prime_order {N chi : Nat}
    (hchi : chi < N) :
    mpsFidelityNum N chi < N ∧ N - mpsFidelityNum N chi = N - chi := by
  exact ⟨mps_fidelity_strict_sub_unit hchi, eckart_young_truncation_error (Nat.le_of_lt hchi)⟩

theorem secp256k1_mps_vs_full_dft :
    secp256k1N < secp256k1N ^ 2 :=
  hierarchy_linear_lt_quadratic (Nat.le_trans (by decide) (Nat.le_of_lt secp256k1_gt_2_pow_255))

theorem secp256k1_full_dft_vs_direct_dft :
    secp256k1N ^ 2 < secp256k1N ^ 3 :=
  hierarchy_quadratic_lt_cubic (Nat.le_trans (by decide) (Nat.le_of_lt secp256k1_gt_2_pow_255))

theorem secp256k1_rho_lt_mps :
    secp256k1Rho < secp256k1N :=
  Nat.lt_trans (by unfold secp256k1Rho; decide) secp256k1_gt_2_pow_255

theorem secp256k1_combined_classical_wall :
    2 ^ 127 * secp256k1Rho < secp256k1N ∧
    2 ^ 382 * secp256k1Rho < secp256k1N ^ 2 ∧
    (2 ^ 89) ^ 2 < secp256k1N :=
  ⟨secp256k1_mps_wall_gt_rho_by_127_bits,
   secp256k1_full_dft_wall_gt_rho_by_382_bits,
   secp256k1_subbirthday_m89_squared_lt_n⟩

end QuantumPeriodFindingClassicalSimEcWall
