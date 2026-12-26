/-
  CheonAuxinFrontier.lean
  Zero-dependency core Lean 4 formalization (leanprover/lean4:v4.34.1) for
  CHEON-AUXIN-FRONTIER-20261225 (LEAD-RHO-cheon-toy-reproduction,
  LEAD-RHO-cheon-deployed-applicability, H-AUXIN-a86953, H-AUXIN-6db354).

  Covers:
    Part 1: Cheon r - 1 multiplicative-order reduction & two-stage decomposition
    Part 2: Exact AM-GM, supply-cap, cold D_max = 1 zero-speedup, and r + 1 cubic floor
    Part 3: Exact CRT composition soundness & Stage-2 cost reduction
    Part 4: Deployed-curve smooth-divisor certificates & H-AUXIN-a86953 exact arithmetic
-/

namespace CheonAuxinFrontier

-- ============================================================================
-- Part 1: Cheon r - 1 Multiplicative-Order Reduction & Two-Stage Decomposition
-- ============================================================================

theorem pow_mod_eq_of_mod_eq (a b k r : Nat) (h : a % r = b % r) :
    a ^ k % r = b ^ k % r := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, Nat.pow_succ, Nat.mul_mod, ih, h, ← Nat.mul_mod]

theorem pow_mul_mod_eq (a d m r : Nat) :
    a ^ (d * m) % r = (a ^ d) ^ m % r := by
  rw [Nat.pow_mul]

theorem pow_eq_one_mod_mul (a e k r : Nat) (h : a ^ e % r = 1) :
    a ^ (e * k) % r = 1 % r := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.mul_succ, Nat.pow_add, Nat.mul_mod, ih, h]
    simp

theorem pow_add_mul_order_mod (a s e k r : Nat) (h : a ^ e % r = 1) :
    a ^ (s + e * k) % r = a ^ s % r := by
  rw [Nat.pow_add, Nat.mul_mod, pow_eq_one_mod_mul a e k r h, ← Nat.mul_mod, Nat.mul_one]

/-- Core Cheon r - 1 subgroup order reduction: if `d ∣ r - 1` and `g^(r-1) ≡ 1 (mod r)`,
    then `(g^d)^((r-1)/d) ≡ 1 (mod r)`. -/
theorem cheon_subgroup_order_reduction (g r d : Nat)
    (hd : d ∣ r - 1) (hfermat : g ^ (r - 1) % r = 1) :
    (g ^ d) ^ ((r - 1) / d) % r = 1 := by
  rw [← Nat.pow_mul, Nat.mul_div_cancel' hd]
  exact hfermat

/-- Two-stage Cheon exponent split: for `d ∣ r - 1` with `d > 0` and `m = (r - 1) / d`,
    every `k < r - 1` decomposes as `k = k0 + k1 * m` with `k0 < m` and `k1 < d`. -/
theorem cheon_two_stage_decomp (r d k : Nat)
    (hd : d ∣ r - 1) (hk : k < r - 1) :
    let m := (r - 1) / d
    k = k % m + (k / m) * m ∧ k % m < m ∧ k / m < d := by
  intro m
  have hmul : d * m = r - 1 := Nat.mul_div_cancel' hd
  have hm_pos : 0 < m := by
    cases hm : m with
    | zero =>
      rw [hm, Nat.mul_zero] at hmul
      omega
    | succ _ => exact Nat.succ_pos _
  refine ⟨?_, Nat.mod_lt k hm_pos, ?_⟩
  · have hdiv := Nat.div_add_mod k m
    rw [Nat.mul_comm] at hdiv
    omega
  · rw [Nat.div_lt_iff_lt_mul hm_pos, hmul]
    exact hk

/-- Uniqueness of the two-stage representation `k = k0 + k1 * m` with `k0 < m`. -/
theorem cheon_two_stage_unique (m k0 k0' k1 k1' : Nat)
    (h0 : k0 < m) (h0' : k0' < m)
    (heq : k0 + k1 * m = k0' + k1' * m) :
    k0 = k0' ∧ k1 = k1' := by
  have hmod : (k0 + k1 * m) % m = (k0' + k1' * m) % m := congrArg (· % m) heq
  rw [Nat.add_mul_mod_self_right, Nat.add_mul_mod_self_right,
      Nat.mod_eq_of_lt h0, Nat.mod_eq_of_lt h0'] at hmod
  refine ⟨hmod, ?_⟩
  rw [hmod] at heq
  have hm_pos : 0 < m := Nat.lt_of_le_of_lt (Nat.zero_le _) h0
  have hmul : k1 * m = k1' * m := Nat.add_left_cancel heq
  exact Nat.eq_of_mul_eq_mul_right hm_pos hmul

/-- Stage 1 eliminates `k1`: raising `g^(k0 + k1 * m)` to the `d`-th power depends ONLY on `k0`. -/
theorem cheon_stage1_eliminates_k1 (g r d k0 k1 : Nat)
    (hd : d ∣ r - 1) (hfermat : g ^ (r - 1) % r = 1) :
    let m := (r - 1) / d
    g ^ (d * (k0 + k1 * m)) % r = g ^ (d * k0) % r := by
  intro m
  have hmul : d * m = r - 1 := Nat.mul_div_cancel' hd
  have hexp : d * (k0 + k1 * m) = d * k0 + (r - 1) * k1 := by
    rw [Nat.mul_add]
    have h1 : d * (k1 * m) = (d * m) * k1 := by
      rw [Nat.mul_comm k1 m, ← Nat.mul_assoc]
    rw [h1, hmul]
  rw [hexp]
  exact pow_add_mul_order_mod g (d * k0) (r - 1) k1 r hfermat

/-- Stage 2 algebraic factorization: `g^(k0 + k1 * m) ≡ g^k0 * (g^m)^k1 (mod r)`. -/
theorem cheon_stage2_factorization (g r m k0 k1 : Nat) :
    g ^ (k0 + k1 * m) % r = (g ^ k0 * (g ^ m) ^ k1) % r := by
  rw [Nat.pow_add, Nat.mul_comm k1 m, Nat.pow_mul]

/-- Stage 2 base `h = g^m` has order dividing `d`. -/
theorem cheon_stage2_base_order (g r d : Nat)
    (hd : d ∣ r - 1) (hfermat : g ^ (r - 1) % r = 1) :
    (g ^ ((r - 1) / d)) ^ d % r = 1 := by
  rw [← Nat.pow_mul, Nat.div_mul_cancel hd]
  exact hfermat

/-- Combined exponent lies strictly below `d * m = r - 1`. -/
theorem cheon_rm1_exponent_bound (m d k0 k1 : Nat) (h0 : k0 < m) (h1 : k1 < d) :
    k0 + k1 * m < d * m := by
  have h1le : k1 + 1 ≤ d := h1
  have hstep : (k1 + 1) * m ≤ d * m := Nat.mul_le_mul_right m h1le
  rw [Nat.succ_mul] at hstep
  omega

-- ============================================================================
-- Part 2: Exact AM-GM, Supply-Cap, Cold D_max = 1, and r + 1 Cubic Lower Bounds
-- ============================================================================

/-- Exact integer AM-GM inequality: `4 * a * b ≤ (a + b)^2`. -/
theorem am_gm_nat_sq (a b : Nat) : 4 * a * b ≤ (a + b) * (a + b) := by
  rcases Nat.le_total a b with h | h
  · obtain ⟨t, rfl⟩ := Nat.exists_eq_add_of_le h
    have hexp : (a + (a + t)) * (a + (a + t)) = 4 * a * (a + t) + t * t := by grind
    omega
  · obtain ⟨t, rfl⟩ := Nat.exists_eq_add_of_le h
    have hexp : (b + t + b) * (b + t + b) = 4 * (b + t) * b + t * t := by grind
    omega

/-- Cheon r - 1 AM-GM quartic floor: if `a ≥ sqrt(r/d)` (as `r ≤ a^2 * d`)
    and `b ≥ sqrt(d)` (as `d ≤ b^2`), then `16 * r ≤ (a + b)^4`, i.e., `a + b ≥ 2 * r^(1/4)`. -/
theorem cheon_rm1_quartic_am_gm_floor (r d a b : Nat)
    (ha : r ≤ a * a * d) (hb : d ≤ b * b) :
    16 * r ≤ (a + b) ^ 4 := by
  have hr : r ≤ (a * b) * (a * b) := by
    have h1 : a * a * d ≤ a * a * (b * b) := Nat.mul_le_mul_left (a * a) hb
    have h2 : a * a * (b * b) = (a * b) * (a * b) := by grind
    omega
  have ham := am_gm_nat_sq a b
  have hsq : (4 * a * b) * (4 * a * b) ≤ ((a + b) * (a + b)) * ((a + b) * (a + b)) :=
    Nat.mul_le_mul ham ham
  have hlhs : (4 * a * b) * (4 * a * b) = 16 * ((a * b) * (a * b)) := by grind
  have hrhs : ((a + b) * (a + b)) * ((a + b) * (a + b)) = (a + b) ^ 4 := by
    simp [Nat.pow_succ, Nat.mul_assoc]
  rw [hlhs, hrhs] at hsq
  have h16 : 16 * r ≤ 16 * ((a * b) * (a * b)) := Nat.mul_le_mul_left 16 hr
  exact Nat.le_trans h16 hsq

/-- Exact `Nat.sqrt` ceiling instantiation of Cheon r - 1 quartic floor for `d ∣ r`. -/
theorem cheon_rm1_nat_sqrt_floor (r d : Nat) (hd : d ∣ r) :
    16 * r ≤ (Nat.sqrt (r / d) + 1 + (Nat.sqrt d + 1)) ^ 4 := by
  have ha : r / d ≤ (Nat.sqrt (r / d) + 1) * (Nat.sqrt (r / d) + 1) := by
    exact Nat.le_of_lt (Nat.lt_succ_sqrt (r / d))
  have hb : d ≤ (Nat.sqrt d + 1) * (Nat.sqrt d + 1) := by
    exact Nat.le_of_lt (Nat.lt_succ_sqrt d)
  have hr : r ≤ (Nat.sqrt (r / d) + 1) * (Nat.sqrt (r / d) + 1) * d := by
    have hmul : (r / d) * d = r := Nat.div_mul_cancel hd
    have hle := Nat.mul_le_mul_right d ha
    omega
  exact cheon_rm1_quartic_am_gm_floor r d (Nat.sqrt (r / d) + 1) (Nat.sqrt d + 1) hr hb

/-- Supply-cap monotonicity: capping `0 < d ≤ D_max` forces `r / D_max ≤ r / d`. -/
theorem cheon_supply_cap_div_mono (r d d_max : Nat) (hd : 0 < d) (hcap : d ≤ d_max) :
    r / d_max ≤ r / d :=
  Nat.div_le_div_left hcap hd

/-- Supply-cap stage-1 lower bound: with `0 < d ≤ D_max` and `a^2 ≥ r / d`,
    total cost satisfies `(a + b)^2 ≥ r / D_max`. -/
theorem cheon_supply_cap_sq_lower_bound (r d d_max a b : Nat)
    (hd : 0 < d) (hcap : d ≤ d_max) (ha : r / d ≤ a * a) :
    r / d_max ≤ (a + b) * (a + b) := by
  have h1 : r / d_max ≤ r / d := cheon_supply_cap_div_mono r d d_max hd hcap
  have h2 : a * a ≤ (a + b) * (a + b) := Nat.mul_le_mul (Nat.le_add_right a b) (Nat.le_add_right a b)
  exact Nat.le_trans (Nat.le_trans h1 ha) h2

/-- Cold plain ECDLP (`D_max = 1`) forces `d = 1`. -/
theorem cheon_cold_dmax_one_forces_d_eq_one (d : Nat) (hd : 0 < d) (hcap : d ≤ 1) :
    d = 1 := by
  omega

/-- Cold plain ECDLP (`D_max = 1`) zero-speedup theorem: every stage-1 bound satisfies `a^2 ≥ r`
    and `(a + b)^2 ≥ r`, proving zero Cheon speedup without auxiliary inputs. -/
theorem cheon_cold_dmax_one_zero_speedup (r d a b : Nat)
    (hd : 0 < d) (hcap : d ≤ 1) (ha : r / d ≤ a * a) :
    r ≤ a * a ∧ r ≤ (a + b) * (a + b) := by
  have hd1 : d = 1 := cheon_cold_dmax_one_forces_d_eq_one d hd hcap
  rw [hd1, Nat.div_one] at ha
  refine ⟨ha, ?_⟩
  exact Nat.le_trans ha (Nat.mul_le_mul (Nat.le_add_right a b) (Nat.le_add_right a b))

/-- Exact 3-term weighted AM-GM identity for Cheon r + 1: `27 * u^2 * v ≤ (2 * u + v)^3`. -/
theorem am_gm_three_term_nat (u v : Nat) :
    27 * (u * u * v) ≤ (2 * u + v) ^ 3 := by
  rcases Nat.le_total u v with h | h
  · obtain ⟨t, rfl⟩ := Nat.exists_eq_add_of_le h
    have hexp : (2 * u + (u + t)) ^ 3 =
        27 * (u * u * (u + t)) + 9 * u * t * t + t * t * t := by grind
    omega
  · obtain ⟨t, rfl⟩ := Nat.exists_eq_add_of_le h
    have hexp : (2 * (v + t) + v) ^ 3 =
        27 * ((v + t) * (v + t) * v) + 9 * v * t * t + 8 * t * t * t := by grind
    omega

/-- Cheon r + 1 cubic lower bound (Cheon 2006 Theorem 2, linear-in-`d` cost `u + v` with
    `u ≥ sqrt((r+1)/d)` and `v ≥ d`): `27 * (r + 1) ≤ (2u + v)^3 ≤ 8 * (u + v)^3`. -/
theorem cheon_rp1_cubic_floor (r d u v : Nat)
    (hu : r + 1 ≤ u * u * d) (hv : d ≤ v) :
    27 * (r + 1) ≤ (2 * u + v) ^ 3 ∧ 27 * (r + 1) ≤ 8 * (u + v) ^ 3 := by
  have h1 : r + 1 ≤ u * u * v := Nat.le_trans hu (Nat.mul_le_mul_left (u * u) hv)
  have h2 : 27 * (r + 1) ≤ 27 * (u * u * v) := Nat.mul_le_mul_left 27 h1
  have h3 : 27 * (r + 1) ≤ (2 * u + v) ^ 3 := Nat.le_trans h2 (am_gm_three_term_nat u v)
  have h4 : 2 * u + v ≤ 2 * (u + v) := by omega
  have h5 : (2 * u + v) ^ 3 ≤ (2 * (u + v)) ^ 3 := Nat.pow_le_pow_left h4 3
  have h6 : (2 * (u + v)) ^ 3 = 8 * (u + v) ^ 3 := by
    rw [Nat.mul_pow]
  rw [h6] at h5
  exact ⟨h3, Nat.le_trans h3 h5⟩

-- ============================================================================
-- Part 3: Exact CRT Composition Soundness & Stage-2 Cost Reduction
-- ============================================================================

/-- Coprime divisibility: if `Nat.Coprime d1 d2`, `d1 ∣ n`, and `d2 ∣ n`, then `d1 * d2 ∣ n`. -/
theorem crt_divides_product_of_coprime (d1 d2 n : Nat)
    (hcop : Nat.Coprime d1 d2) (h1 : d1 ∣ n) (h2 : d2 ∣ n) :
    d1 * d2 ∣ n :=
  hcop.mul_dvd_of_dvd_of_dvd h1 h2

/-- Helper: equal residues mod `d` with `u ≤ v` imply `d ∣ v - u`. -/
theorem dvd_sub_of_mod_eq (d u v : Nat) (hle : u ≤ v) (hmod : u % d = v % d) :
    d ∣ (v - u) := by
  refine ⟨v / d - u / d, ?_⟩
  have hu := Nat.div_add_mod u d
  have hv := Nat.div_add_mod v d
  have hq : u / d ≤ v / d := Nat.div_le_div_right hle
  rw [Nat.mul_sub_left_distrib]
  omega

/-- Exact CRT uniqueness: residues `(u % d1, u % d2)` with `Nat.Coprime d1 d2` uniquely
    determine `u` in `[0, d1 * d2)`. -/
theorem crt_uniqueness_mod_mul (d1 d2 u v : Nat)
    (hcop : Nat.Coprime d1 d2)
    (hu : u < d1 * d2) (hv : v < d1 * d2)
    (h1 : u % d1 = v % d1) (h2 : u % d2 = v % d2) :
    u = v := by
  rcases Nat.le_total u v with hle | hle
  · have hd1 : d1 ∣ (v - u) := dvd_sub_of_mod_eq d1 u v hle h1
    have hd2 : d2 ∣ (v - u) := dvd_sub_of_mod_eq d2 u v hle h2
    have hmul : d1 * d2 ∣ (v - u) := crt_divides_product_of_coprime d1 d2 (v - u) hcop hd1 hd2
    rcases hmul with ⟨q, hq⟩
    cases q with
    | zero => omega
    | succ q' =>
      have : d1 * d2 ≤ v - u := by
        rw [hq, Nat.mul_succ]
        omega
      omega
  · have hd1 : d1 ∣ (u - v) := dvd_sub_of_mod_eq d1 v u hle h1.symm
    have hd2 : d2 ∣ (u - v) := dvd_sub_of_mod_eq d2 v u hle h2.symm
    have hmul : d1 * d2 ∣ (u - v) := crt_divides_product_of_coprime d1 d2 (u - v) hcop hd1 hd2
    rcases hmul with ⟨q, hq⟩
    cases q with
    | zero => omega
    | succ q' =>
      have : d1 * d2 ≤ u - v := by
        rw [hq, Nat.mul_succ]
        omega
      omega

/-- Stage 2a base `h1 = g^(d2 * m)` has order dividing `d1`. -/
theorem cheon_crt_stage2a_base_order (g r d1 d2 : Nat)
    (hd : d1 * d2 ∣ r - 1) (hfermat : g ^ (r - 1) % r = 1) :
    let m := (r - 1) / (d1 * d2)
    (g ^ (d2 * m)) ^ d1 % r = 1 := by
  intro m
  have hmul : (d1 * d2) * m = r - 1 := Nat.mul_div_cancel' hd
  have hexp : (d2 * m) * d1 = r - 1 := by grind
  rw [← Nat.pow_mul, hexp]
  exact hfermat

/-- Stage 2b base `h2 = g^(d1 * m)` has order dividing `d2`. -/
theorem cheon_crt_stage2b_base_order (g r d1 d2 : Nat)
    (hd : d1 * d2 ∣ r - 1) (hfermat : g ^ (r - 1) % r = 1) :
    let m := (r - 1) / (d1 * d2)
    (g ^ (d1 * m)) ^ d2 % r = 1 := by
  intro m
  have hmul : (d1 * d2) * m = r - 1 := Nat.mul_div_cancel' hd
  have hexp : (d1 * m) * d2 = r - 1 := by grind
  rw [← Nat.pow_mul, hexp]
  exact hfermat

/-- CRT Stage 2a isolates `u % d1` directly from the supplied auxiliary point `Q_{d2} = [x^{d2}]P`. -/
theorem cheon_crt_stage2a_isolates_u_mod_d1 (g r d1 d2 k0 u : Nat)
    (hd : d1 * d2 ∣ r - 1) (hfermat : g ^ (r - 1) % r = 1) :
    let m := (r - 1) / (d1 * d2)
    g ^ (d2 * (k0 + m * u)) % r = (g ^ (d2 * k0) * (g ^ (d2 * m)) ^ (u % d1)) % r := by
  intro m
  have hdiv : u = u % d1 + d1 * (u / d1) := by
    have h := Nat.div_add_mod u d1
    omega
  have hmul : (d1 * d2) * m = r - 1 := Nat.mul_div_cancel' hd
  have hexp : d2 * (k0 + m * u) = (d2 * k0 + (d2 * m) * (u % d1)) + (r - 1) * (u / d1) := by grind
  rw [hexp, pow_add_mul_order_mod g _ (r - 1) (u / d1) r hfermat, Nat.pow_add,
      Nat.pow_mul g (d2 * m) (u % d1)]

/-- CRT Stage 2b isolates `u % d2` directly from the supplied auxiliary point `Q_{d1} = [x^{d1}]P`. -/
theorem cheon_crt_stage2b_isolates_u_mod_d2 (g r d1 d2 k0 u : Nat)
    (hd : d1 * d2 ∣ r - 1) (hfermat : g ^ (r - 1) % r = 1) :
    let m := (r - 1) / (d1 * d2)
    g ^ (d1 * (k0 + m * u)) % r = (g ^ (d1 * k0) * (g ^ (d1 * m)) ^ (u % d2)) % r := by
  intro m
  have hdiv : u = u % d2 + d2 * (u / d2) := by
    have h := Nat.div_add_mod u d2
    omega
  have hmul : (d1 * d2) * m = r - 1 := Nat.mul_div_cancel' hd
  have hexp : d1 * (k0 + m * u) = (d1 * k0 + (d1 * m) * (u % d2)) + (r - 1) * (u / d2) := by grind
  rw [hexp, pow_add_mul_order_mod g _ (r - 1) (u / d2) r hfermat, Nat.pow_add,
      Nat.pow_mul g (d1 * m) (u % d2)]

/-- CRT Stage-2 strict cost reduction: `a + b < a * b` for all `a, b ≥ 3`, proving
    `sqrt(d1) + sqrt(d2) < sqrt(d1 * d2)` whenever `d1, d2 ≥ 9`. -/
theorem cheon_crt_stage2_strictly_cheaper (a b : Nat) (ha : 3 ≤ a) (hb : 3 ≤ b) :
    a + b < a * b := by
  have h1 : 3 * b ≤ a * b := Nat.mul_le_mul_right b ha
  have h2 : a * 3 ≤ a * b := Nat.mul_le_mul_left a hb
  omega

-- ============================================================================
-- Part 4: Exact Deployed-Curve Smooth-Divisor Certificates & H-AUXIN-a86953
-- ============================================================================

def rBLS12_381 : Nat :=
  52435875175126190479447740508185965837690552500527637822603658699938581184513

def rBN254 : Nat :=
  21888242871839275222246405745257275088548364400416034343698204186575808495617

def rSecp256k1 : Nat :=
  115792089237316195423570985008687907852837564279074904382605163141518161494337

def rP256 : Nat :=
  115792089210356248762697446949407573529996955224135760342422259061068512044369

def rCurve25519 : Nat :=
  7237005577332262213973186563042994240857116359379907606001950938285454250989

def rEd448 : Nat :=
  181709681073901722637330951972001133588410340171829515070372549795146003961539585716195755291692375963310293709091662304773755859649779

def rP384 : Nat :=
  39402006196394479212279040100143613805079739270465446667946905279627659399113263569398956308152294913554433653942643

def rP521 : Nat :=
  6864797660130609714981900799081393217269435300143305409394463459185543183397655394245057746333217197532963996371363321113864768612440380340372808892707005449

theorem bls12_381_rm1_pow2_32_div : 2 ^ 32 ∣ rBLS12_381 - 1 := by
  decide

theorem bls12_381_rm1_smooth_div :
    2 ^ 32 * 3 * 11 * 19 * 10177 ∣ rBLS12_381 - 1 := by
  decide

theorem bn254_rm1_pow2_28_mul9_div :
    2 ^ 28 * 9 * 13 * 29 ∣ rBN254 - 1 := by
  decide

theorem secp256k1_rm1_smooth_div :
    2 ^ 6 * 3 * 149 * 631 ∣ rSecp256k1 - 1 := by
  decide

theorem secp256k1_rp1_smooth_div :
    2 * 13 * 83 * 45751 * 509879 ∣ rSecp256k1 + 1 := by
  decide

theorem p256_rm1_smooth_div :
    2 ^ 4 * 3 * 71 * 131 * 373 ∣ rP256 - 1 := by
  decide

theorem curve25519_rm1_rp1_smooth_div :
    (2 ^ 2 * 3 * 11 ∣ rCurve25519 - 1) ∧ (2 * 5 * 7 * 103 ∣ rCurve25519 + 1) := by
  decide

theorem ed448_rm1_rp1_smooth_div :
    (2 * 3 * 19 ^ 2 * 97 * 227393 * 3009341 ∣ rEd448 - 1) ∧ (2 ^ 2 * 5 ∣ rEd448 + 1) := by
  decide

theorem p384_p521_small_smooth_div :
    (2 * 9 * 49 * 13 ∣ rP384 - 1) ∧
    (4 * 83 * 181 * 421 ∣ rP384 + 1) ∧
    (8 * 7 * 11 * 1283 ∣ rP521 - 1) ∧
    (2 * 9 * 25 ∣ rP521 + 1) := by
  decide

/-- Exact integer arithmetic contract of H-AUXIN-a86953 (EXP-AUXIN-25a29a):
    56-bit r, divisor d = 65536. -/
theorem h_auxin_a86953_exact_arithmetic :
    Nat.sqrt 65536 = 256 ∧
    2 * 256 = 512 ∧
    512 = 2 ^ 9 ∧
    (5 * 2 ^ 20) / 4 = 1310720 ∧
    5 ^ 10 = 8 * 4 ^ 10 + 1377017 ∧
    16 * 4 ^ 10 = 5 ^ 10 + 7011591 ∧
    9984 = 2 * 4375 + 1234 ∧
    5 * 9984 + 5 * 516 = 12 * 4375 ∧
    119808 = 24 * 4375 + 14808 ∧
    4380480000 = 3234765625 + 1145714375 ∧
    1752192 + 17388433 = 19140625 := by
  refine ⟨?_, by decide⟩
  have hle := Nat.sqrt_le 65536
  have hlt := Nat.lt_succ_sqrt 65536
  generalize Nat.sqrt 65536 = s at hle hlt ⊢
  have h1 : 256 ≤ s := by
    cases Nat.lt_or_ge s 256 with
    | inr h => exact h
    | inl h =>
      have hsq : s.succ * s.succ ≤ 256 * 256 := Nat.mul_le_mul h h
      omega
  have h2 : s ≤ 256 := by
    cases Nat.lt_or_ge 256 s with
    | inr h => exact h
    | inl h =>
      have hsq : 257 * 257 ≤ s * s := Nat.mul_le_mul h h
      omega
  omega

/-- Master theorem bundling Cheon r - 1 order reduction, cold D_max = 1 zero speedup,
    Cheon r + 1 cubic floor, CRT uniqueness, and deployed smooth-divisor certificates. -/
theorem cheon_auxin_frontier_master :
    (∀ g r d, d ∣ r - 1 → g ^ (r - 1) % r = 1 → (g ^ d) ^ ((r - 1) / d) % r = 1) ∧
    (∀ r d a b, 0 < d → d ≤ 1 → r / d ≤ a * a → r ≤ a * a ∧ r ≤ (a + b) * (a + b)) ∧
    (∀ r d u v, r + 1 ≤ u * u * d → d ≤ v → 27 * (r + 1) ≤ 8 * (u + v) ^ 3) ∧
    (∀ d1 d2 u v, Nat.Coprime d1 d2 → u < d1 * d2 → v < d1 * d2 →
      u % d1 = v % d1 → u % d2 = v % d2 → u = v) ∧
    (2 ^ 32 ∣ rBLS12_381 - 1) ∧
    (2 ^ 6 * 3 * 149 * 631 ∣ rSecp256k1 - 1) := by
  refine ⟨cheon_subgroup_order_reduction, cheon_cold_dmax_one_zero_speedup, ?_,
    crt_uniqueness_mod_mul, bls12_381_rm1_pow2_32_div, secp256k1_rm1_smooth_div⟩
  intro r d u v hu hv
  exact (cheon_rp1_cubic_floor r d u v hu hv).2

end CheonAuxinFrontier
