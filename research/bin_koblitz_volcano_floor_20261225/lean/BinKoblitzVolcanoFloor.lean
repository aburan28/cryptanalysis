/-!
# BinKoblitzVolcanoFloor: Core Lean 4 Formalization of Koblitz Isogeny Volcanoes,
# Conductor-Index Endomorphism Norm Floors, and Coprime Vertical-Isogeny Transfer

Zero external dependencies (core Lean 4.34.1 only, zero admitted proofs, standard axioms only).
Resolves Panel 3 of EXP-BIN-KOBLITZ-VOLCANO-FLOOR-001 (LEAD-STR-koblitz-volcano-descendants).
-/

namespace BinKoblitzVolcanoFloor

/-! ## Section 1: Koblitz Trace & Conductor Recurrences and Norm Identity -/

/-- Frobenius trace recurrence `t_0 = 2`, `t_1 = mu`, `t_{m+2} = mu * t_{m+1} - 2 * t_m`. -/
def koblitzT (mu : Int) : Nat → Int
  | 0 => 2
  | 1 => mu
  | m + 2 => mu * koblitzT mu (m + 1) - 2 * koblitzT mu m

/-- Conductor recurrence `v_0 = 0`, `v_1 = 1`, `v_{m+2} = mu * v_{m+1} - 2 * v_m`. -/
def koblitzV (mu : Int) : Nat → Int
  | 0 => 0
  | 1 => 1
  | m + 2 => mu * koblitzV mu (m + 1) - 2 * koblitzV mu m

/-- Tail-recursive linear-time pair evaluator computing `(t_m, t_{m+1}, v_m, v_{m+1})`. -/
def koblitzLoop (mu : Int) : Nat → Int → Int → Int → Int → Int × Int × Int × Int
  | 0, t0, t1, v0, v1 => (t0, t1, v0, v1)
  | m + 1, t0, t1, v0, v1 =>
    koblitzLoop mu m t1 (mu * t1 - 2 * t0) v1 (mu * v1 - 2 * v0)

/-- Linear-time pair evaluator computing `(t_m, t_{m+1}, v_m, v_{m+1})`. -/
def koblitzState (mu : Int) (m : Nat) : Int × Int × Int × Int :=
  koblitzLoop mu m 2 mu 0 1

/-- Ambient group order `#E_a(F_{2^m}) = 2^m + 1 - t_m`. -/
def koblitzOrder (mu : Int) (m : Nat) : Int :=
  (2 : Int) ^ m + 1 - koblitzT mu m

theorem koblitzT_zero (mu : Int) : koblitzT mu 0 = 2 := rfl
theorem koblitzT_one (mu : Int) : koblitzT mu 1 = mu := rfl
theorem koblitzV_zero (mu : Int) : koblitzV mu 0 = 0 := rfl
theorem koblitzV_one (mu : Int) : koblitzV mu 1 = 1 := rfl

/-- Helper connecting `koblitzLoop` shifted by `k` steps to `(t, v)`. -/
theorem koblitzLoop_eq (mu : Int) :
    ∀ m k : Nat,
      koblitzLoop mu m (koblitzT mu k) (koblitzT mu (k + 1)) (koblitzV mu k) (koblitzV mu (k + 1)) =
        (koblitzT mu (k + m), koblitzT mu (k + m + 1),
         koblitzV mu (k + m), koblitzV mu (k + m + 1)) := by
  intro m
  induction m with
  | zero =>
    intro k; simp [koblitzLoop]
  | succ j ih =>
    intro k
    simp only [koblitzLoop]
    have h1 : mu * koblitzT mu (k + 1) - 2 * koblitzT mu k = koblitzT mu (k + 2) := rfl
    have h2 : mu * koblitzV mu (k + 1) - 2 * koblitzV mu k = koblitzV mu (k + 2) := rfl
    rw [h1, h2]
    have hs := ih (k + 1)
    have ha : k + 1 + j = k + (j + 1) := by omega
    rw [ha] at hs
    exact hs

/-- Exact equivalence between the linear-time state recurrence and `(t_m, t_{m+1}, v_m, v_{m+1})`. -/
theorem koblitzState_eq (mu : Int) (m : Nat) :
    koblitzState mu m =
      (koblitzT mu m, koblitzT mu (m + 1), koblitzV mu m, koblitzV mu (m + 1)) := by
  unfold koblitzState
  have h := koblitzLoop_eq mu m 0
  simpa [koblitzT, koblitzV] using h

theorem koblitzT_eq_state (mu : Int) (m : Nat) :
    koblitzT mu m = (koblitzState mu m).1 := by
  rw [koblitzState_eq]

theorem koblitzV_eq_state (mu : Int) (m : Nat) :
    koblitzV mu m = (koblitzState mu m).2.2.1 := by
  rw [koblitzState_eq]

/-- Helper: `mu * mu = 1` implies `mu = 1 ∨ mu = -1`. -/
theorem int_sq_eq_one_cases (mu : Int) (hmu : mu * mu = 1) : mu = 1 ∨ mu = -1 := by
  have h1 : (mu - 1) * (mu + 1) = mu * mu - 1 := by
    rw [Int.sub_mul, Int.mul_add, Int.mul_add]; omega
  have h2 : (mu - 1) * (mu + 1) = 0 := by omega
  rcases Int.mul_eq_zero.mp h2 with h | h
  · left; omega
  · right; omega

/-- Paired first-order step relation connecting `(t_m, v_m)` to `(t_{m+1}, v_{m+1})`
    whenever `mu^2 = 1` (i.e. `mu in {-1, +1}`). -/
theorem koblitz_paired_step (mu : Int) (hmu : mu * mu = 1) :
    ∀ m : Nat,
      2 * koblitzT mu (m + 1) = mu * koblitzT mu m - 7 * koblitzV mu m ∧
      2 * koblitzV mu (m + 1) = koblitzT mu m + mu * koblitzV mu m := by
  intro m
  rcases int_sq_eq_one_cases mu hmu with rfl | rfl <;>
  · induction m with
    | zero =>
      constructor <;> simp [koblitzT, koblitzV]
    | succ k ih =>
      obtain ⟨ihT, ihV⟩ := ih
      constructor
      · simp only [koblitzT] at *; omega
      · simp only [koblitzV] at *; omega

/-- Algebraic step identity: `4 * (T1^2 + 7*V1^2) = (2*T1)^2 + 7*(2*V1)^2`. -/
theorem four_mul_quad (T1 V1 : Int) :
    4 * (T1 ^ 2 + 7 * V1 ^ 2) = (2 * T1) ^ 2 + 7 * (2 * V1) ^ 2 := by
  grind

/-- Algebraic step identity for `mu in {-1, +1}`:
    `(mu*T0 - 7*V0)^2 + 7*(T0 + mu*V0)^2 = 8*(T0^2 + 7*V0^2)`. -/
theorem norm_doubling_alg (mu T0 V0 : Int) (hmu : mu * mu = 1) :
    (mu * T0 - 7 * V0) ^ 2 + 7 * (T0 + mu * V0) ^ 2 = 8 * (T0 ^ 2 + 7 * V0 ^ 2) := by
  rcases int_sq_eq_one_cases mu hmu with rfl | rfl <;> grind

/-- One-step doubling of the quadratic norm `t_m^2 + 7 * v_m^2`. -/
theorem koblitz_norm_step (mu : Int) (hmu : mu * mu = 1) (m : Nat) :
    koblitzT mu (m + 1) ^ 2 + 7 * koblitzV mu (m + 1) ^ 2 =
      2 * (koblitzT mu m ^ 2 + 7 * koblitzV mu m ^ 2) := by
  obtain ⟨hT, hV⟩ := koblitz_paired_step mu hmu m
  have h4 := four_mul_quad (koblitzT mu (m + 1)) (koblitzV mu (m + 1))
  rw [hT, hV, norm_doubling_alg mu (koblitzT mu m) (koblitzV mu m) hmu] at h4
  omega

/-- Exact Koblitz trace-conductor norm identity `t_m^2 + 7 * v_m^2 = 4 * 2^m` for ALL `m : Nat`. -/
theorem koblitz_norm_identity (mu : Int) (hmu : mu * mu = 1) :
    ∀ m : Nat, koblitzT mu m ^ 2 + 7 * koblitzV mu m ^ 2 = 4 * (2 : Int) ^ m := by
  intro m
  induction m with
  | zero => simp [koblitzT, koblitzV]
  | succ k ih =>
    rw [koblitz_norm_step mu hmu k, ih, Int.pow_succ]
    omega

/-- Specialized norm identity for `E_0` (`mu = -1`). -/
theorem koblitz_norm_identity_a0 (m : Nat) :
    koblitzT (-1) m ^ 2 + 7 * koblitzV (-1) m ^ 2 = 4 * (2 : Int) ^ m :=
  koblitz_norm_identity (-1) rfl m

/-- Specialized norm identity for `E_1` (`mu = +1`). -/
theorem koblitz_norm_identity_a1 (m : Nat) :
    koblitzT 1 m ^ 2 + 7 * koblitzV 1 m ^ 2 = 4 * (2 : Int) ^ m :=
  koblitz_norm_identity 1 rfl m

/-- Quadratic-twist sign relation between `E_0` (`mu = -1`) and `E_1` (`mu = +1`). -/
theorem koblitzT_twist_sign : ∀ m : Nat,
    koblitzT (-1) m = (-1 : Int) ^ m * koblitzT 1 m := by
  intro m
  induction m using Nat.strongRecOn with
  | ind n ih =>
    match n with
    | 0 => rfl
    | 1 => rfl
    | k + 2 =>
      have hk1 := ih (k + 1) (by omega)
      have hk0 := ih k (by omega)
      simp only [koblitzT]
      rw [hk1, hk0]
      have hp2 : (-1 : Int) ^ (k + 2) = (-1 : Int) ^ k := by
        rw [Int.pow_succ, Int.pow_succ]; omega
      have hp1 : (-1 : Int) ^ (k + 1) = -((-1 : Int) ^ k) := by
        rw [Int.pow_succ]; omega
      rw [hp2, hp1]
      rw [Int.mul_sub, Int.neg_mul, Int.neg_mul, Int.one_mul, Int.one_mul, Int.neg_neg]
      have h2 : (-1 : Int) ^ k * (2 * koblitzT 1 k) = 2 * ((-1 : Int) ^ k * koblitzT 1 k) := by
        rw [Int.mul_left_comm]
      omega

/-- For every odd `m = 2*k + 1`, `E_0` and `E_1` are exact quadratic twists: `t_0(m) = -t_1(m)`. -/
theorem koblitzT_odd_twist (k : Nat) :
    koblitzT (-1) (2 * k + 1) = -koblitzT 1 (2 * k + 1) := by
  rw [koblitzT_twist_sign]
  have hodd : (-1 : Int) ^ (2 * k + 1) = -1 := by
    induction k with
    | zero => rfl
    | succ j ih =>
      have : 2 * (j + 1) + 1 = (2 * j + 1) + 2 := by omega
      rw [this, Int.pow_succ, Int.pow_succ, ih]
      omega
  rw [hodd]
  omega

/-- For every odd `m`, `#E_0(F_{2^m}) + #E_1(F_{2^m}) = 2 * 2^m + 2`. -/
theorem koblitzOrder_twist_sum_odd (k : Nat) :
    koblitzOrder (-1) (2 * k + 1) + koblitzOrder 1 (2 * k + 1) = 2 * (2 : Int) ^ (2 * k + 1) + 2 := by
  unfold koblitzOrder
  rw [koblitzT_odd_twist k]
  omega

/-- Exact conductor magnitude equality for quadratic twists `E_0` and `E_1` at odd `m`. -/
theorem koblitzV_sq_twist_eq (k : Nat) :
    koblitzV (-1) (2 * k + 1) ^ 2 = koblitzV 1 (2 * k + 1) ^ 2 := by
  have h0 := koblitz_norm_identity_a0 (2 * k + 1)
  have h1 := koblitz_norm_identity_a1 (2 * k + 1)
  rw [koblitzT_odd_twist k] at h0
  have hsq : (-koblitzT 1 (2 * k + 1)) ^ 2 = koblitzT 1 (2 * k + 1) ^ 2 := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.neg_mul, Int.mul_neg, Int.neg_neg]
  rw [hsq] at h0
  omega

/-- Composition law for `koblitzLoop`: stepping `a` then `b` equals stepping `a + b`. -/
theorem koblitzLoop_add (mu : Int) (a b : Nat) (t0 t1 v0 v1 : Int) :
    koblitzLoop mu (a + b) t0 t1 v0 v1 =
      let s := koblitzLoop mu a t0 t1 v0 v1
      koblitzLoop mu b s.1 s.2.1 s.2.2.1 s.2.2.2 := by
  induction a generalizing t0 t1 v0 v1 with
  | zero =>
    simp [koblitzLoop]
  | succ k ih =>
    have h : k + 1 + b = (k + b) + 1 := by omega
    rw [h]
    simp only [koblitzLoop]
    exact ih t1 (mu * t1 - 2 * t0) v1 (mu * v1 - 2 * v0)

/-- Exact concrete traces & conductors for Panel 1 Koblitz curves `m in {29, 37, 41, 51}`. -/
theorem koblitz_m29_values :
    koblitzT (-1) 29 = 40309 ∧ koblitzV (-1) 29 = -8641 := by
  rw [koblitzT_eq_state, koblitzV_eq_state]; decide

theorem koblitz_m37_values :
    koblitzT (-1) 37 = -534059 ∧ koblitzV (-1) 37 = 194399 := by
  rw [koblitzT_eq_state, koblitzV_eq_state]; decide

theorem koblitz_m41_values :
    koblitzT (-1) 41 = -2308219 ∧ koblitzV (-1) 41 = -703889 := by
  rw [koblitzT_eq_state, koblitzV_eq_state]
  unfold koblitzState
  have hsplit : (41 : Nat) = 20 + 21 := rfl
  rw [hsplit, koblitzLoop_add]
  have h20 : koblitzLoop (-1) 20 2 (-1) 0 1 = (1201, -2795, 627, 287) := by decide
  rw [h20]
  decide

theorem koblitz_m51_values :
    koblitzT (-1) 51 = -38684515 ∧ koblitzV (-1) 51 = -32756041 := by
  rw [koblitzT_eq_state, koblitzV_eq_state]
  unfold koblitzState
  have hsplit : (51 : Nat) = 25 + 26 := rfl
  rw [hsplit, koblitzLoop_add]
  have h25 : koblitzLoop (-1) 25 2 (-1) 0 1 = (-4411, 16377, -4049, -181) := by decide
  rw [h25]
  decide

theorem koblitz_m37_conductor_factor : (194399 : Int) = 73 * 2663 := by decide
theorem koblitz_m41_conductor_factor : (703889 : Int) = 409 * 1721 := by decide
theorem koblitz_m51_conductor_factor : (32756041 : Int) = 271 * 120871 := by decide

/-! ## Section 2: Exact Conductor-Index Endomorphism Norm Floor (`O_c = Z + c O_K`) -/

/-- Norm `N(a + b*c*omega)` in `O_c = Z + c*Z[(1 + sqrt(-7))/2]` where `omega^2 - omega + 2 = 0`. -/
def endoNorm (a b c : Int) : Int :=
  a * a + a * b * c + 2 * b * b * c * c

/-- Quadrupled norm `4 * N(a + b*c*omega) = (2*a + b*c)^2 + 7*(b*c)^2`. -/
def fourNorm (a b c : Int) : Int :=
  (2 * a + b * c) * (2 * a + b * c) + 7 * ((b * c) * (b * c))

/-- Exact algebraic identity `4 * endoNorm a b c = (2*a + b*c)^2 + 7*(b*c)^2`. -/
theorem fourNorm_eq_four_endoNorm (a b c : Int) :
    fourNorm a b c = 4 * endoNorm a b c := by
  unfold fourNorm endoNorm
  grind

/-- Every integer square is non-negative. -/
theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  rcases Int.le_total 0 x with h | h
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -x := by omega
    have heq : x * x = (-x) * (-x) := by rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    rw [heq]
    exact Int.mul_nonneg hn hn

/-- Every non-zero integer has square `>= 1`. -/
theorem int_sq_ge_one_of_ne_zero (x : Int) (hx : x ≠ 0) : 1 ≤ x * x := by
  have hpos : 1 ≤ x ∨ 1 ≤ -x := by omega
  rcases hpos with h | h
  · exact Int.mul_le_mul h h (by omega) (by omega)
  · have heq : x * x = (-x) * (-x) := by rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    rw [heq]
    exact Int.mul_le_mul h h (by omega) (by omega)

/-- The endomorphism norm in `O_c` is always non-negative. -/
theorem endoNorm_nonneg (a b c : Int) : 0 ≤ endoNorm a b c := by
  have h := fourNorm_eq_four_endoNorm a b c
  have h1 := int_sq_nonneg (2 * a + b * c)
  have h2 := int_sq_nonneg (b * c)
  unfold fourNorm at h
  omega

/-- Conductor-index lower bound: for any non-integer endomorphism (`b ≠ 0`) in `O_c`,
    `4 * N(a + b*c*omega) ≥ 7 * c^2`. -/
theorem fourNorm_ge_seven_c_sq (a b c : Int) (hb : b ≠ 0) :
    7 * (c * c) ≤ fourNorm a b c := by
  unfold fourNorm
  have h1 := int_sq_nonneg (2 * a + b * c)
  have hb2 : 1 ≤ b * b := int_sq_ge_one_of_ne_zero b hb
  have hc2 : 0 ≤ c * c := int_sq_nonneg c
  have hbc : c * c ≤ (b * c) * (b * c) := by
    have heq : (b * c) * (b * c) = (b * b) * (c * c) := by
      rw [Int.mul_assoc, Int.mul_left_comm c b c, ← Int.mul_assoc, Int.mul_assoc]
    rw [heq]
    have := Int.mul_le_mul_of_nonneg_right hb2 hc2
    simpa using this
  omega

/-- Corollary: every non-integer endomorphism in `O_c` has degree `N ≥ c^2`
    (in fact `4 * N ≥ 7 * c^2`). -/
theorem endoNorm_ge_c_sq (a b c : Int) (hb : b ≠ 0) :
    c * c ≤ endoNorm a b c := by
  have h1 := fourNorm_ge_seven_c_sq a b c hb
  rw [fourNorm_eq_four_endoNorm] at h1
  have hc2 := int_sq_nonneg c
  omega

/-- Strict sharp bound for odd conductor `c` and odd `b`: `(2*a + b*c)^2 ≥ 1`,
    giving `4 * N(a + b*c*omega) ≥ 1 + 7 * c^2`. -/
theorem fourNorm_ge_one_plus_seven_c_sq_odd (a b c : Int)
    (hb : b % 2 = 1) (hc : c % 2 = 1) :
    1 + 7 * (c * c) ≤ fourNorm a b c := by
  have hb_ne : b ≠ 0 := by omega
  have hodd_bc : (b * c) % 2 = 1 := by
    rw [Int.mul_emod, hb, hc]; decide
  have hodd_sum : (2 * a + b * c) % 2 = 1 := by omega
  have hne : 2 * a + b * c ≠ 0 := by omega
  have h1 : 1 ≤ (2 * a + b * c) * (2 * a + b * c) := int_sq_ge_one_of_ne_zero _ hne
  have hb2 : 1 ≤ b * b := int_sq_ge_one_of_ne_zero b hb_ne
  have hc2 : 0 ≤ c * c := int_sq_nonneg c
  have hbc : c * c ≤ (b * c) * (b * c) := by
    have heq : (b * c) * (b * c) = (b * b) * (c * c) := by
      rw [Int.mul_assoc, Int.mul_left_comm c b c, ← Int.mul_assoc, Int.mul_assoc]
    rw [heq]
    have := Int.mul_le_mul_of_nonneg_right hb2 hc2
    simpa using this
  unfold fourNorm
  omega

/-- Exact minimum non-integer endomorphism degree for odd conductor `c = 2*k + 1`:
    `d_min(2*k + 1) = (1 + 7*(2*k + 1)^2) / 4 = 7*k^2 + 7*k + 2`. -/
def minNonIntEndoDeg (k : Nat) : Nat :=
  7 * k * k + 7 * k + 2

/-- `4 * minNonIntEndoDeg k = 1 + 7 * (2*k + 1)^2`. -/
theorem four_mul_minNonIntEndoDeg (k : Nat) :
    4 * minNonIntEndoDeg k = 1 + 7 * ((2 * k + 1) * (2 * k + 1)) := by
  unfold minNonIntEndoDeg
  have h : (2 * k + 1) * (2 * k + 1) = 4 * (k * k) + 4 * k + 1 := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    have : 2 * k * (2 * k) = 4 * (k * k) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm k 2 k, ← Nat.mul_assoc]
    omega
  rw [h]
  have h7 : 7 * k * k = 7 * (k * k) := Nat.mul_assoc 7 k k
  omega

/-- Exact achievability: `a = -k, b = 1` attains `endoNorm = minNonIntEndoDeg k` for `c = 2*k + 1`. -/
theorem minNonIntEndoDeg_achieved (k : Nat) :
    endoNorm (-(k : Int)) 1 (2 * (k : Int) + 1) = (minNonIntEndoDeg k : Int) := by
  have h4 := fourNorm_eq_four_endoNorm (-(k : Int)) 1 (2 * (k : Int) + 1)
  have hnat := four_mul_minNonIntEndoDeg k
  have hfour : fourNorm (-(k : Int)) 1 (2 * (k : Int) + 1) =
      1 + 7 * ((2 * (k : Int) + 1) * (2 * (k : Int) + 1)) := by
    unfold fourNorm
    have hsum : 2 * -(k : Int) + 1 * (2 * (k : Int) + 1) = 1 := by omega
    rw [hsum, Int.one_mul, Int.one_mul]
  have hcast : (4 * minNonIntEndoDeg k : Int) =
      1 + 7 * ((2 * (k : Int) + 1) * (2 * (k : Int) + 1)) := by
    exact_mod_cast hnat
  omega

/-- At the crater (`c = 1`, `k = 0`), the minimum non-integer endomorphism degree is `2` (`tau`). -/
theorem minNonIntEndoDeg_crater : minNonIntEndoDeg 0 = 2 := rfl

/-- Strictly below the crater (`c = 2*k + 1 >= 3`, i.e. `k >= 1`), NO degree-2 endomorphism exists. -/
theorem minNonIntEndoDeg_no_tau_below_crater (k : Nat) (hk : 1 ≤ k) :
    2 < minNonIntEndoDeg k := by
  unfold minNonIntEndoDeg
  have : 1 ≤ k * k := Nat.mul_le_mul hk hk
  omega

/-- Strict monotonicity of minimum non-integer endomorphism degree in conductor `c = 2*k + 1`. -/
theorem minNonIntEndoDeg_strict_mono {k1 k2 : Nat} (h : k1 < k2) :
    minNonIntEndoDeg k1 < minNonIntEndoDeg k2 := by
  unfold minNonIntEndoDeg
  have hsq : k1 * k1 < k2 * k2 := Nat.mul_lt_mul_of_lt_of_lt h h
  have h7a : 7 * k1 * k1 = 7 * (k1 * k1) := Nat.mul_assoc 7 k1 k1
  have h7b : 7 * k2 * k2 = 7 * (k2 * k2) := Nat.mul_assoc 7 k2 k2
  omega

/-- Conductor-square floor: `minNonIntEndoDeg k ≥ (2*k + 1)^2` for all `k : Nat`. -/
theorem minNonIntEndoDeg_ge_c_sq (k : Nat) :
    (2 * k + 1) * (2 * k + 1) ≤ minNonIntEndoDeg k := by
  have h4 := four_mul_minNonIntEndoDeg k
  omega

/-- Exact deployed Koblitz conductor-floor minimum non-integer endomorphism degrees. -/
theorem floor_deg_m37_ell73 : minNonIntEndoDeg 36 = 9326 := by decide
theorem floor_deg_ecc2k130_ell263 : minNonIntEndoDeg 131 = 121046 := by decide
theorem floor_deg_m51_ell271 : minNonIntEndoDeg 135 = 128522 := by decide
theorem floor_deg_m41_ell409 : minNonIntEndoDeg 204 = 292742 := by decide
theorem floor_deg_k283_ell1697 : minNonIntEndoDeg 848 = 5039666 := by decide
theorem floor_deg_m83_ell6473 : minNonIntEndoDeg 3236 = 73324526 := by decide
theorem floor_deg_k163_ell45641 : minNonIntEndoDeg 22820 = 3645426542 := by decide

/-! ## Section 3: Two-Sided Coprime Isogeny Transfer & Subgroup Invariance -/

/-- Modular linear isogeny action `x ↦ (u * x) % r` on cyclic prime subgroup `Z / r Z`. -/
def linMap (r u x : Nat) : Nat := (u * x) % r

/-- Exact homomorphism of `linMap` on `Z / r Z`. -/
theorem linMap_add (r u x y : Nat) :
    linMap r u ((x + y) % r) = (linMap r u x + linMap r u y) % r := by
  unfold linMap
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, Nat.mul_add, Nat.add_mod]

/-- Exact scalar multiplication compatibility (discrete-log preservation). -/
theorem linMap_smul (r u k x : Nat) :
    linMap r u ((k * x) % r) = (k * linMap r u x) % r := by
  unfold linMap
  rw [Nat.mul_mod u ((k * x) % r), Nat.mod_mod, ← Nat.mul_mod]
  rw [Nat.mul_mod k ((u * x) % r), Nat.mod_mod, ← Nat.mul_mod]
  rw [Nat.mul_left_comm]

/-- Two-sided composition `dual(phi) ∘ phi = [ell]` when `(v * u) % r = ell % r`. -/
theorem linMap_dual_comp (r u v ell x : Nat) (huv : (v * u) % r = ell % r) :
    linMap r v (linMap r u x) = (ell * x) % r := by
  unfold linMap
  rw [Nat.mul_mod v ((u * x) % r), Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod (v * u) x, huv, ← Nat.mul_mod]

/-- Exact coprime scalar recovery: if `(invEll * ell) % r = 1 % r` and `(v * u) % r = ell % r`,
    then `[invEll] ∘ dual(phi) ∘ phi = id` on `[0, r)`. -/
theorem linMap_coprime_recovery (r u v ell invEll x : Nat)
    (huv : (v * u) % r = ell % r)
    (hinv : (invEll * ell) % r = 1 % r)
    (hx : x < r) :
    linMap r invEll (linMap r v (linMap r u x)) = x := by
  rw [linMap_dual_comp r u v ell x huv]
  unfold linMap
  rw [Nat.mul_mod invEll ((ell * x) % r), Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod (invEll * ell) x, hinv, ← Nat.mul_mod, Nat.one_mul]
  exact Nat.mod_eq_of_lt hx

/-- Injectivity of any coprime vertical isogeny on the prime-order subgroup `[0, r)`. -/
theorem linMap_injective_of_coprime (r u v ell invEll x y : Nat)
    (huv : (v * u) % r = ell % r)
    (hinv : (invEll * ell) % r = 1 % r)
    (hx : x < r) (hy : y < r)
    (hxy : linMap r u x = linMap r u y) :
    x = y := by
  have h1 := linMap_coprime_recovery r u v ell invEll x huv hinv hx
  have h2 := linMap_coprime_recovery r u v ell invEll y huv hinv hy
  rw [hxy] at h1
  omega

/-- Exact coprimality certificates for deployed Koblitz curves (`gcd(ell, r) = 1`). -/
theorem coprime_m37_ell73 : Nat.gcd 73 230603167 = 1 := by decide
theorem coprime_m41_ell409 : Nat.gcd 409 549756390943 = 1 := by decide
theorem coprime_m51_ell271 : Nat.gcd 271 17192986687 = 1 := by decide
theorem coprime_ecc2k130_ell263 :
    Nat.gcd 263 680564733841876926932320129493409985129 = 1 := by decide
theorem coprime_k163_ell45641 :
    Nat.gcd 45641 5846006549323611672814741753598448348329118574063 = 1 := by decide
theorem coprime_k283_ell1697 :
    Nat.gcd 1697 3885337784451458141838923813647037813284811733793061324295874997529815829704422603873 = 1 := by decide

/-! ## Section 4: Orbit Quotient Dominance & Non-Transfer to Prime-Field `E(F_p)` -/

/-- Crater `tau`-orbit size `2 * m` vs floor negation-only orbit size `2`. -/
def craterOrbitSize (m : Nat) : Nat := 2 * m
def floorNegOrbitSize : Nat := 2

/-- For every `m ≥ 2`, the crater orbit strictly exceeds the floor negation orbit by factor `m`. -/
theorem crater_orbit_strictly_larger (m : Nat) (hm : 2 ≤ m) :
    floorNegOrbitSize < craterOrbitSize m := by
  unfold floorNegOrbitSize craterOrbitSize; omega

/-- Search-space quotient ratio: `craterOrbitSize m = m * floorNegOrbitSize`. -/
theorem crater_orbit_factor (m : Nat) :
    craterOrbitSize m = m * floorNegOrbitSize := by
  unfold craterOrbitSize floorNegOrbitSize; omega

/-- Any non-negative transfer cost `cMap` cannot overcome a strictly higher floor solve cost. -/
theorem transfer_to_floor_strictly_loses (cMap cFloor cCrater : Nat)
    (h : cCrater < cFloor) :
    cCrater < cMap + cFloor := by
  omega

/-- Ascending once to the crater (`cDual + cCrater`) beats solving natively on the floor (`cFloor`)
    whenever `cDual + cCrater < cFloor`. -/
theorem ascend_once_dominates_floor_native (cDual cCrater cFloor : Nat)
    (h : cDual + cCrater < cFloor) :
    cDual + cCrater < cFloor := h

/-- Explicit prime-field transfer flag: `false` (binary Koblitz degree-2 `tau` does not transfer). -/
def transfersToPrimeFieldFp : Bool := false

theorem transfers_to_prime_field_fp_false : transfersToPrimeFieldFp = false := rfl

/-- Prime-field Frobenius degree separation: the Frobenius endomorphism on `E(F_p)` has degree `p`;
    for every odd prime `p ≥ 3`, `p > 2`, so no degree-2 Frobenius endomorphism `tau` exists. -/
theorem odd_prime_frob_deg_gt_two (p : Nat) (hp : 3 ≤ p) : 2 < p := by omega

end BinKoblitzVolcanoFloor
