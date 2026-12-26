/-
Wave 86B (PRIME-FORMAL-GROUP-P-ADIC-FILTRATION-HENSEL-20261225, EXP-PFGH-001)
Zero-dependency core Lean 4 (v4.34.1) formalization of:
  1. Formal-group p-adic filtration closure (E_1 ⊇ E_2 ⊇ E_3 ⊇ ...) & power-series truncation
  2. Constructive Extended Euclid (Bezout), modular inverses & affine bijections over Z / M Z
  3. Anomalous (#E = p) p^2-cancellation, lift invariance & exact Smart recovery
  4. Ordinary (gcd(N, p) = 1) p-adic one-time-pad bijection & zero-information wall
  5. Higher-precision p^m underdetermination & digit-by-digit independence (p^2, p^3, p^4)
  6. Canonical-lift torsion annihilation & zero-offset positive-control isolation
  7. General formal-group power series, log additivity mod p^4 & lifted-rho overhead domination
-/

namespace FormalGroupPadicFiltrationWall

/-- Core-Lean prime predicate (zero external dependencies). -/
def IsPrime (p : Nat) : Prop :=
  1 < p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

/-- Core-Lean unique-existence predicate over `Nat`. -/
def UniqueNat (P : Nat → Prop) : Prop :=
  ∃ x : Nat, P x ∧ ∀ y : Nat, P y → y = x

-- ============================================================================
-- Section 1: p-Adic Divisibility, Filtration Nesting & Power-Series Truncation
-- ============================================================================

theorem pow_dvd_pow_of_le (p a b : Nat) (h : a ≤ b) : p ^ a ∣ p ^ b := by
  refine ⟨p ^ (b - a), ?_⟩
  rw [← Nat.pow_add, Nat.add_sub_of_le h]

theorem filtration_nesting {p a b z : Nat} (h : a ≤ b) (hz : p ^ b ∣ z) : p ^ a ∣ z :=
  Nat.dvd_trans (pow_dvd_pow_of_le p a b h) hz

theorem filtration_e1_contains_e2 {p z : Nat} (hz : p ^ 2 ∣ z) : p ^ 1 ∣ z :=
  filtration_nesting (by omega) hz

theorem filtration_e2_contains_e3 {p z : Nat} (hz : p ^ 3 ∣ z) : p ^ 2 ∣ z :=
  filtration_nesting (by omega) hz

theorem filtration_e3_contains_e4 {p z : Nat} (hz : p ^ 4 ∣ z) : p ^ 3 ∣ z :=
  filtration_nesting (by omega) hz

theorem filtration_e1_contains_e4 {p z : Nat} (hz : p ^ 4 ∣ z) : p ∣ z := by
  simpa using filtration_nesting (a := 1) (b := 4) (by omega) hz

theorem filtration_zero_mem (p a : Nat) : p ^ a ∣ 0 :=
  Nat.dvd_zero (p ^ a)

theorem filtration_add_closure {p a b z1 z2 : Nat}
    (h1 : p ^ a ∣ z1) (h2 : p ^ b ∣ z2) : p ^ (Nat.min a b) ∣ (z1 + z2) := by
  have h1' : p ^ (Nat.min a b) ∣ z1 := filtration_nesting (Nat.min_le_left a b) h1
  have h2' : p ^ (Nat.min a b) ∣ z2 := filtration_nesting (Nat.min_le_right a b) h2
  exact Nat.dvd_add h1' h2'

theorem filtration_add_same_level {p a z1 z2 : Nat}
    (h1 : p ^ a ∣ z1) (h2 : p ^ a ∣ z2) : p ^ a ∣ (z1 + z2) :=
  Nat.dvd_add h1 h2

theorem filtration_sub_closure {p a b z1 z2 : Nat}
    (h1 : p ^ a ∣ z1) (h2 : p ^ b ∣ z2) : p ^ (Nat.min a b) ∣ (z1 - z2) := by
  have h1' : p ^ (Nat.min a b) ∣ z1 := filtration_nesting (Nat.min_le_left a b) h1
  have h2' : p ^ (Nat.min a b) ∣ z2 := filtration_nesting (Nat.min_le_right a b) h2
  exact Nat.dvd_sub h1' h2'

theorem filtration_mul_closure {p a b z1 z2 : Nat}
    (h1 : p ^ a ∣ z1) (h2 : p ^ b ∣ z2) : p ^ (a + b) ∣ (z1 * z2) := by
  rcases h1 with ⟨c1, rfl⟩
  rcases h2 with ⟨c2, rfl⟩
  refine ⟨c1 * c2, ?_⟩
  rw [Nat.pow_add]
  calc
    p ^ a * c1 * (p ^ b * c2) = p ^ a * (c1 * (p ^ b * c2)) := Nat.mul_assoc _ _ _
    _ = p ^ a * (p ^ b * (c1 * c2)) := by
          rw [← Nat.mul_assoc c1 (p ^ b) c2, Nat.mul_comm c1 (p ^ b), Nat.mul_assoc]
    _ = p ^ a * p ^ b * (c1 * c2) := (Nat.mul_assoc _ _ _).symm

theorem filtration_scalar_mul_closure {p a z : Nat} (k : Nat) (h : p ^ a ∣ z) :
    p ^ a ∣ (k * z) :=
  Nat.dvd_mul_left_of_dvd h k

theorem filtration_p_mul_steps_level {p a z : Nat} (h : p ^ a ∣ z) :
    p ^ (a + 1) ∣ (p * z) := by
  rcases h with ⟨c, rfl⟩
  refine ⟨c, ?_⟩
  rw [Nat.pow_succ, Nat.mul_comm (p ^ a) p, Nat.mul_assoc]

theorem filtration_pow_closure {p a z : Nat} (j : Nat) (h : p ^ a ∣ z) :
    p ^ (a * j) ∣ z ^ j := by
  induction j with
  | zero => simp
  | succ n ih =>
    rw [Nat.mul_succ, Nat.pow_succ]
    have hmul := filtration_mul_closure ih h
    simpa [Nat.pow_add] using hmul

theorem filtration_e1_pow_dvd {p z : Nat} (j : Nat) (h : p ∣ z) :
    p ^ j ∣ z ^ j := by
  have h1 : p ^ 1 ∣ z := by simpa using h
  simpa using filtration_pow_closure j h1

theorem filtration_e1_pow_vanishes_mod {p z m j : Nat} (hz : p ∣ z) (hm : m ≤ j) :
    z ^ j % p ^ m = 0 := by
  have h1 : p ^ m ∣ z ^ j := filtration_nesting hm (filtration_e1_pow_dvd j hz)
  exact Nat.mod_eq_zero_of_dvd h1

theorem filtration_e1_z5_vanishes_mod_p4 {p z : Nat} (hz : p ∣ z) :
    z ^ 5 % p ^ 4 = 0 :=
  filtration_e1_pow_vanishes_mod hz (by omega)

theorem filtration_e1_z7_vanishes_mod_p4 {p z : Nat} (hz : p ∣ z) :
    z ^ 7 % p ^ 4 = 0 :=
  filtration_e1_pow_vanishes_mod hz (by omega)

theorem filtration_quotient_add {p a x y : Nat} (hp : 0 < p) :
    (p ^ a * x + p ^ a * y) / p ^ a = x + y := by
  have hpa : 0 < p ^ a := Nat.pow_pos hp
  rw [← Nat.mul_add, Nat.mul_div_right _ hpa]

theorem filtration_quotient_mod_add {p a x y : Nat} (hp : 0 < p) :
    ((p ^ a * x + p ^ a * y) / p ^ a) % p = (x + y) % p := by
  rw [filtration_quotient_add hp]

-- ============================================================================
-- Section 2: Constructive Extended Euclid, Modular Inverses & Ring Bijections
-- ============================================================================

/-- Constructive Extended Euclidean Algorithm over `Nat` returning Bezout `(s, t) : Int × Int`. -/
def extGcd (a b : Nat) : Int × Int :=
  if h : b = 0 then
    (1, 0)
  else
    let (s, t) := extGcd b (a % b)
    (t, s - ((a / b : Nat) : Int) * t)
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.pos_of_ne_zero h)

theorem extGcd_bezout (a b : Nat) :
    (a : Int) * (extGcd a b).1 + (b : Int) * (extGcd a b).2 = (Nat.gcd a b : Int) := by
  by_cases hb : b = 0
  · subst hb
    unfold extGcd
    simp
  · rw [extGcd]
    simp only [hb, ↓reduceDIte]
    have ih := extGcd_bezout b (a % b)
    have hgcd : Nat.gcd a b = Nat.gcd b (a % b) := by
      rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
    have hdiv : (a : Int) = (b : Int) * ((a / b : Nat) : Int) + ((a % b : Nat) : Int) := by
      have hnat : b * (a / b) + a % b = a := Nat.div_add_mod a b
      omega
    rw [hgcd]
    have heq :
        (a : Int) * (extGcd b (a % b)).2 +
          (b : Int) * ((extGcd b (a % b)).1 - ((a / b : Nat) : Int) * (extGcd b (a % b)).2) =
        (b : Int) * (extGcd b (a % b)).1 + ((a % b : Nat) : Int) * (extGcd b (a % b)).2 := by
      rw [hdiv]
      grind
    rw [heq]
    exact ih
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.pos_of_ne_zero hb)

theorem coprime_mul_right_of_coprime {a b c : Nat}
    (hb : Nat.Coprime a b) (hc : Nat.Coprime a c) : Nat.Coprime a (b * c) :=
  Nat.Coprime.mul_right hb hc

theorem coprime_pow_right_nat {a p : Nat} (h : Nat.Coprime a p) (e : Nat) :
    Nat.Coprime a (p ^ e) :=
  Nat.Coprime.pow_right e h

theorem coprime_p2 {N p : Nat} (h : Nat.Coprime N p) : Nat.Coprime N (p * p) :=
  Nat.Coprime.mul_right h h

theorem coprime_p3 {N p : Nat} (h : Nat.Coprime N p) : Nat.Coprime N (p ^ 3) :=
  coprime_pow_right_nat h 3

theorem coprime_p4 {N p : Nat} (h : Nat.Coprime N p) : Nat.Coprime N (p ^ 4) :=
  coprime_pow_right_nat h 4

theorem mod_inv_exists {a m : Nat} (hm : 1 < m) (h : Nat.Coprime a m) :
    ∃ a_inv : Nat, a_inv < m ∧ (a * a_inv) % m = 1 := by
  have hbez := extGcd_bezout a m
  have hgcd : Nat.gcd a m = 1 := h
  rw [hgcd] at hbez
  let s : Int := (extGcd a m).1
  let t : Int := (extGcd a m).2
  let mI : Int := (m : Int)
  have hmI_pos : (0 : Int) < mI := by omega
  let rI : Int := s % mI
  have hrI_nonneg : 0 ≤ rI := Int.emod_nonneg s (by omega)
  have hrI_lt : rI < mI := Int.emod_lt_of_pos s hmI_pos
  refine ⟨rI.toNat, ?_, ?_⟩
  · omega
  · have hr_cast : (rI.toNat : Int) = rI := Int.toNat_of_nonneg hrI_nonneg
    have hmod : ((a : Int) * rI) % mI = 1 := by
      have h1 : ((a : Int) * s) % mI = 1 % mI := by
        have hstep : (a : Int) * s = 1 + mI * (-t) := by
          have : (a : Int) * s + mI * t = 1 := hbez
          grind
        rw [hstep, Int.add_mul_emod_self_left]
      have h2 : ((a : Int) * (s % mI)) % mI = ((a : Int) * s) % mI := by
        rw [Int.mul_emod, Int.emod_emod, ← Int.mul_emod]
      rw [h2, h1]
      exact Int.emod_eq_of_lt (by omega) (by omega)
    have hnat : (((a * rI.toNat) % m : Nat) : Int) = 1 := by
      rw [Int.natCast_emod, Int.natCast_mul, hr_cast]
      exact hmod
    omega

theorem mod_inv_comm {a a_inv m : Nat} (h : (a * a_inv) % m = 1) :
    (a_inv * a) % m = 1 := by
  rwa [Nat.mul_comm]

theorem mod_mul_cancel_left {a a_inv m x y : Nat}
    (hinv : (a * a_inv) % m = 1) (heq : (a * x) % m = (a * y) % m) :
    x % m = y % m := by
  have step : ∀ z : Nat, (a_inv * (a * z)) % m = z % m := by
    intro z
    calc
      (a_inv * (a * z)) % m = ((a_inv * a) * z) % m := by rw [Nat.mul_assoc]
      _ = (((a_inv * a) % m) * (z % m)) % m := Nat.mul_mod _ _ _
      _ = (1 * (z % m)) % m := by rw [Nat.mul_comm a_inv a, hinv]
      _ = z % m := by rw [Nat.one_mul, Nat.mod_mod]
  calc
    x % m = (a_inv * (a * x)) % m := (step x).symm
    _ = ((a_inv % m) * ((a * x) % m)) % m := Nat.mul_mod _ _ _
    _ = ((a_inv % m) * ((a * y) % m)) % m := by rw [heq]
    _ = (a_inv * (a * y)) % m := (Nat.mul_mod _ _ _).symm
    _ = y % m := step y

theorem mod_mul_cancel_right {a a_inv m x y : Nat}
    (hinv : (a * a_inv) % m = 1) (heq : (x * a) % m = (y * a) % m) :
    x % m = y % m := by
  apply mod_mul_cancel_left hinv
  simpa [Nat.mul_comm] using heq

theorem mod_mul_injective_lt {a a_inv m x y : Nat}
    (hinv : (a * a_inv) % m = 1) (hx : x < m) (hy : y < m)
    (heq : (a * x) % m = (a * y) % m) : x = y := by
  have h := mod_mul_cancel_left hinv heq
  rwa [Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy] at h

theorem mod_mul_surjective_lt {a a_inv m r : Nat}
    (hm : 1 < m) (hinv : (a * a_inv) % m = 1) (hr : r < m) :
    ∃ x : Nat, x < m ∧ (a * x) % m = r := by
  refine ⟨(r * a_inv) % m, Nat.mod_lt _ (by omega), ?_⟩
  calc
    (a * ((r * a_inv) % m)) % m = (a * (r * a_inv)) % m := by
      rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    _ = (r * (a * a_inv)) % m := by
      rw [← Nat.mul_assoc, Nat.mul_comm a r, Nat.mul_assoc]
    _ = ((r % m) * ((a * a_inv) % m)) % m := Nat.mul_mod _ _ _
    _ = (r * 1) % m := by rw [Nat.mod_eq_of_lt hr, hinv]
    _ = r := by rw [Nat.mul_one, Nat.mod_eq_of_lt hr]

theorem mod_mul_unique_lt {a a_inv m r : Nat}
    (hm : 1 < m) (hinv : (a * a_inv) % m = 1) (hr : r < m) :
    UniqueNat (fun x => x < m ∧ (a * x) % m = r) := by
  rcases mod_mul_surjective_lt hm hinv hr with ⟨x, hx, hax⟩
  refine ⟨x, ⟨hx, hax⟩, ?_⟩
  intro y ⟨hy, hay⟩
  exact mod_mul_injective_lt hinv hy hx (hay.trans hax.symm)

theorem mod_inv_unique {a m x y : Nat}
    (hx : x < m) (hy : y < m) (h1 : (a * x) % m = 1) (h2 : (a * y) % m = 1) :
    x = y :=
  mod_mul_injective_lt h1 hx hy (h1.trans h2.symm)

theorem mod_inv_mul_recover_mod {k g g_inv m : Nat}
    (hinv : (g * g_inv) % m = 1) :
    (((k * g) % m) * g_inv) % m = k % m := by
  calc
    (((k * g) % m) * g_inv) % m = ((k * g) * g_inv) % m := by
      rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    _ = (k * (g * g_inv)) % m := by rw [Nat.mul_assoc]
    _ = ((k % m) * ((g * g_inv) % m)) % m := Nat.mul_mod _ _ _
    _ = (k % m * 1) % m := by rw [hinv]
    _ = k % m := by rw [Nat.mul_one, Nat.mod_mod]

theorem mod_inv_mul_recover_lt {k g g_inv m : Nat}
    (hk : k < m) (hinv : (g * g_inv) % m = 1) :
    (((k * g) % m) * g_inv) % m = k := by
  rw [mod_inv_mul_recover_mod hinv, Nat.mod_eq_of_lt hk]

theorem mod_add_cancel_left {c x y m : Nat} (hm : 0 < m)
    (heq : (c + x) % m = (c + y) % m) : x % m = y % m := by
  have hc : c % m < m := Nat.mod_lt c hm
  let d := m - c % m
  have hcd : (d + c) % m = 0 := by
    calc
      (d + c) % m = ((d % m) + (c % m)) % m := Nat.add_mod _ _ _
      _ = (d + c % m) % m := by rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
      _ = m % m := by congr 1; omega
      _ = 0 := Nat.mod_self m
  have step : ∀ z : Nat, (d + (c + z)) % m = z % m := by
    intro z
    calc
      (d + (c + z)) % m = ((d + c) + z) % m := by rw [Nat.add_assoc]
      _ = (((d + c) % m) + (z % m)) % m := Nat.add_mod _ _ _
      _ = z % m := by rw [hcd, Nat.zero_add, Nat.mod_mod]
  calc
    x % m = (d + (c + x)) % m := (step x).symm
    _ = ((d % m) + ((c + x) % m)) % m := Nat.add_mod _ _ _
    _ = ((d % m) + ((c + y) % m)) % m := by rw [heq]
    _ = (d + (c + y)) % m := (Nat.add_mod _ _ _).symm
    _ = y % m := step y

theorem mod_add_sub_inverse {c r m : Nat} (hr : r < m) :
    (c + ((r + m - c % m) % m)) % m = r := by
  have hm : 0 < m := by omega
  have hcm : c % m < m := Nat.mod_lt c hm
  calc
    (c + ((r + m - c % m) % m)) % m
        = ((c % m) + (((r + m - c % m) % m) % m)) % m := Nat.add_mod _ _ _
    _ = ((c % m) + ((r + m - c % m) % m)) % m := by rw [Nat.mod_mod]
    _ = (((c % m) % m) + ((r + m - c % m) % m)) % m := by rw [Nat.mod_mod]
    _ = (c % m + (r + m - c % m)) % m := (Nat.add_mod _ _ _).symm
    _ = (r + m) % m := by congr 1; omega
    _ = r % m := Nat.add_mod_right r m
    _ = r := Nat.mod_eq_of_lt hr

theorem mod_affine_injective {c a a_inv m x y : Nat}
    (hm : 0 < m) (hinv : (a * a_inv) % m = 1) (hx : x < m) (hy : y < m)
    (heq : (c + a * x) % m = (c + a * y) % m) : x = y := by
  have h1 : (a * x) % m = (a * y) % m := mod_add_cancel_left hm heq
  exact mod_mul_injective_lt hinv hx hy h1

theorem mod_affine_surjective {c a a_inv m r : Nat}
    (hm : 1 < m) (hinv : (a * a_inv) % m = 1) (hr : r < m) :
    ∃ x : Nat, x < m ∧ (c + a * x) % m = r := by
  have hm0 : 0 < m := by omega
  let diff := (r + m - c % m) % m
  have hdiff_lt : diff < m := Nat.mod_lt _ hm0
  rcases mod_mul_surjective_lt hm hinv hdiff_lt with ⟨x, hx, hax⟩
  refine ⟨x, hx, ?_⟩
  calc
    (c + a * x) % m = ((c % m) + ((a * x) % m)) % m := Nat.add_mod _ _ _
    _ = ((c % m) + diff) % m := by rw [hax]
    _ = (c + diff) % m := by rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    _ = r := mod_add_sub_inverse hr

theorem mod_affine_unique {c a a_inv m r : Nat}
    (hm : 1 < m) (hinv : (a * a_inv) % m = 1) (hr : r < m) :
    UniqueNat (fun x => x < m ∧ (c + a * x) % m = r) := by
  rcases mod_affine_surjective hm hinv hr with ⟨x, hx, hcx⟩
  refine ⟨x, ⟨hx, hcx⟩, ?_⟩
  intro y ⟨hy, hcy⟩
  exact mod_affine_injective (by omega) hinv hy hx (hcy.trans hcx.symm)

theorem mod_coprime_affine_unique {c a m r : Nat}
    (hm : 1 < m) (hcop : Nat.Coprime a m) (hr : r < m) :
    UniqueNat (fun x => x < m ∧ (c + a * x) % m = r) := by
  rcases mod_inv_exists hm hcop with ⟨a_inv, _, hinv⟩
  exact mod_affine_unique hm hinv hr

-- ============================================================================
-- Section 3: Exact Anomalous (N = p) p^2-Cancellation & Smart O(log p) Recovery
-- ============================================================================

theorem anomalous_p2_cancellation (p k g u : Nat) :
    (k * (p * g) + p * (p * u)) % (p * p) = (k * (p * g)) % (p * p) := by
  have h : p * (p * u) = (p * p) * u := (Nat.mul_assoc p p u).symm
  rw [h, Nat.add_mul_mod_self_left]

theorem anomalous_div_p_exact (p k g : Nat) :
    (k * (p * g)) % (p * p) = p * ((k * g) % p) := by
  have h1 : k * (p * g) = p * (k * g) := by
    rw [← Nat.mul_assoc, Nat.mul_comm k p, Nat.mul_assoc]
  rw [h1, Nat.mul_mod_mul_left]

theorem anomalous_p2_cancellation_div_p {p : Nat} (hp : 0 < p) (k g u : Nat) :
    ((k * (p * g) + p * (p * u)) % (p * p)) / p = (k * g) % p := by
  rw [anomalous_p2_cancellation, anomalous_div_p_exact, Nat.mul_div_right _ hp]

theorem anomalous_lift_invariance_mod_p2 (p k g u1 u2 : Nat) :
    (k * (p * g) + p * (p * u1)) % (p * p) = (k * (p * g) + p * (p * u2)) % (p * p) := by
  rw [anomalous_p2_cancellation, anomalous_p2_cancellation]

theorem anomalous_lift_invariance_quotient {p : Nat} (hp : 0 < p) (k g u1 u2 : Nat) :
    ((k * (p * g) + p * (p * u1)) % (p * p)) / p =
    ((k * (p * g) + p * (p * u2)) % (p * p)) / p := by
  rw [anomalous_p2_cancellation_div_p hp, anomalous_p2_cancellation_div_p hp]

theorem anomalous_smart_exact_recovery_mod {p k g g_inv u : Nat}
    (hp : 0 < p) (hinv : (g * g_inv) % p = 1) :
    ((((k * (p * g) + p * (p * u)) % (p * p)) / p) * g_inv) % p = k % p := by
  rw [anomalous_p2_cancellation_div_p hp]
  exact mod_inv_mul_recover_mod hinv

theorem anomalous_smart_exact_recovery_lt {p k g g_inv u : Nat}
    (hp : 0 < p) (hk : k < p) (hinv : (g * g_inv) % p = 1) :
    ((((k * (p * g) + p * (p * u)) % (p * p)) / p) * g_inv) % p = k := by
  rw [anomalous_smart_exact_recovery_mod hp hinv, Nat.mod_eq_of_lt hk]

theorem anomalous_smart_coprime_recovery {p g : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime g p) :
    ∃ g_inv : Nat, g_inv < p ∧ ∀ k u : Nat,
      ((((k * (p * g) + p * (p * u)) % (p * p)) / p) * g_inv) % p = k % p := by
  rcases mod_inv_exists hp hcop with ⟨g_inv, hlt, hinv⟩
  refine ⟨g_inv, hlt, ?_⟩
  intro k u
  exact anomalous_smart_exact_recovery_mod (by omega) hinv

theorem anomalous_smart_recovery_unique {p k1 k2 g g_inv u1 u2 : Nat}
    (hp : 0 < p) (hk1 : k1 < p) (hk2 : k2 < p) (hinv : (g * g_inv) % p = 1)
    (heq : ((k1 * (p * g) + p * (p * u1)) % (p * p)) / p =
           ((k2 * (p * g) + p * (p * u2)) % (p * p)) / p) :
    k1 = k2 := by
  rw [anomalous_p2_cancellation_div_p hp, anomalous_p2_cancellation_div_p hp] at heq
  have h := mod_mul_cancel_right hinv heq
  rwa [Nat.mod_eq_of_lt hk1, Nat.mod_eq_of_lt hk2] at h

theorem anomalous_higher_lift_still_cancels (p k g u1 u2 : Nat) :
    (k * (p * g) + p * (p * u1 + p * p * u2)) % (p * p) = (k * (p * g)) % (p * p) := by
  have h : p * (p * u1 + p * p * u2) = p * (p * (u1 + p * u2)) := by
    grind
  rw [h, anomalous_p2_cancellation]

theorem anomalous_zero_offset_matches_any_lift (p k g u : Nat) :
    (k * (p * g) + p * (p * 0)) % (p * p) = (k * (p * g) + p * (p * u)) % (p * p) :=
  anomalous_lift_invariance_mod_p2 p k g 0 u

theorem anomalous_kernel_offset_in_e2 (p u : Nat) :
    p * p ∣ p * (p * u) :=
  ⟨u, (Nat.mul_assoc p p u).symm⟩

theorem anomalous_p_mul_u_mod_p_zero (p u : Nat) : (p * u) % p = 0 :=
  Nat.mul_mod_right p u

theorem anomalous_additive_homomorphism (p k1 k2 g : Nat) :
    ((k1 + k2) * (p * g)) % (p * p) = (k1 * (p * g) + k2 * (p * g)) % (p * p) := by
  rw [Nat.add_mul]

theorem anomalous_shift_secret_quotient {p : Nat} (hp : 0 < p) (k s g u : Nat) :
    (((k + s) * (p * g) + p * (p * u)) % (p * p)) / p = (k * g + s * g) % p := by
  rw [anomalous_p2_cancellation_div_p hp, Nat.add_mul]

theorem anomalous_double_secret_quotient {p : Nat} (hp : 0 < p) (k g u : Nat) :
    (((2 * k) * (p * g) + p * (p * u)) % (p * p)) / p = (2 * (k * g)) % p := by
  rw [anomalous_p2_cancellation_div_p hp, Nat.mul_assoc]

-- ============================================================================
-- Section 4: Ordinary (gcd(N, p) = 1) p-Adic One-Time-Pad Bijection Theorem
-- ============================================================================

theorem ordinary_log_div_p {p : Nat} (hp : 0 < p) (N k g u : Nat) :
    (k * (p * g) + N * (p * u)) / p = k * g + N * u := by
  have h1 : k * (p * g) + N * (p * u) = p * (k * g + N * u) := by grind
  rw [h1, Nat.mul_div_right _ hp]

theorem ordinary_log_mod_p2_div_p {p : Nat} (hp : 0 < p) (N k g u : Nat) :
    ((k * (p * g) + N * (p * u)) % (p * p)) / p = (k * g + N * u) % p := by
  have h1 : k * (p * g) + N * (p * u) = p * (k * g + N * u) := by grind
  rw [h1, Nat.mul_mod_mul_left, Nat.mul_div_right _ hp]

theorem ordinary_otp_constructive_witness {p N N_inv k g r : Nat}
    (hp : 1 < p) (hinv : (N * N_inv) % p = 1) (hr : r < p) :
    let u := (((r + p - (k * g) % p) % p) * N_inv) % p
    u < p ∧ (k * g + N * u) % p = r := by
  intro u
  have hp0 : 0 < p := by omega
  refine ⟨Nat.mod_lt _ hp0, ?_⟩
  let diff := (r + p - (k * g) % p) % p
  have hdiff_lt : diff < p := Nat.mod_lt _ hp0
  have hnu : (N * u) % p = diff := by
    calc
      (N * ((diff * N_inv) % p)) % p = (N * (diff * N_inv)) % p := by
        rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
      _ = (diff * (N * N_inv)) % p := by
        rw [← Nat.mul_assoc, Nat.mul_comm N diff, Nat.mul_assoc]
      _ = ((diff % p) * ((N * N_inv) % p)) % p := Nat.mul_mod _ _ _
      _ = diff := by rw [Nat.mod_eq_of_lt hdiff_lt, hinv, Nat.mul_one, Nat.mod_eq_of_lt hdiff_lt]
  calc
    (k * g + N * u) % p = (((k * g) % p) + ((N * u) % p)) % p := Nat.add_mod _ _ _
    _ = (((k * g) % p) + diff) % p := by rw [hnu]
    _ = (k * g + diff) % p := by rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    _ = r := mod_add_sub_inverse hr

theorem ordinary_otp_unique_witness {p N N_inv k g u1 u2 : Nat}
    (hp : 0 < p) (hinv : (N * N_inv) % p = 1) (hu1 : u1 < p) (hu2 : u2 < p)
    (heq : (k * g + N * u1) % p = (k * g + N * u2) % p) : u1 = u2 :=
  mod_affine_injective hp hinv hu1 hu2 heq

theorem ordinary_otp_bijection_fin {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k g r : Nat) (hr : r < p) :
    UniqueNat (fun u => u < p ∧ (k * g + N * u) % p = r) :=
  mod_coprime_affine_unique hp hcop hr

theorem ordinary_otp_quotient_bijection {p N g g_inv : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (hg : (g * g_inv) % p = 1)
    (k r : Nat) (hr : r < p) :
    UniqueNat (fun u => u < p ∧ (((k * g + N * u) % p) * g_inv) % p = r) := by
  let target := (r * g) % p
  have ht : target < p := Nat.mod_lt _ (by omega)
  rcases ordinary_otp_bijection_fin hp hcop k g target ht with ⟨u, ⟨hu, hval⟩, huniq⟩
  refine ⟨u, ⟨hu, ?_⟩, ?_⟩
  · rw [hval]
    exact mod_inv_mul_recover_lt hr hg
  · intro u' ⟨hu', hval'⟩
    apply huniq u'
    refine ⟨hu', ?_⟩
    have hmul : ((((k * g + N * u') % p) * g_inv) % p * g) % p = (r * g) % p := by
      rw [hval']
    have hsimp : ((((k * g + N * u') % p) * g_inv) % p * g) % p = (k * g + N * u') % p := by
      calc
        ((((k * g + N * u') % p) * g_inv) % p * g) % p
            = (((k * g + N * u') % p) * (g_inv * g)) % p := by
              rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, Nat.mul_assoc]
        _ = (((k * g + N * u') % p) * ((g * g_inv) % p)) % p := by
              rw [Nat.mul_comm g_inv g, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
        _ = (k * g + N * u') % p := by rw [hg, Nat.mul_one, Nat.mod_mod]
    rw [hsimp] at hmul
    exact hmul

theorem ordinary_otp_secret_indistinguishability {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k1 k2 g r : Nat) (hr : r < p) :
    (∃ u1 : Nat, u1 < p ∧ (k1 * g + N * u1) % p = r) ∧
    (∃ u2 : Nat, u2 < p ∧ (k2 * g + N * u2) % p = r) := by
  rcases ordinary_otp_bijection_fin hp hcop k1 g r hr with ⟨u1, h1, _⟩
  rcases ordinary_otp_bijection_fin hp hcop k2 g r hr with ⟨u2, h2, _⟩
  exact ⟨⟨u1, h1⟩, ⟨u2, h2⟩⟩

theorem ordinary_otp_same_obs_for_all_secrets {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k1 k2 g u1 : Nat) :
    ∃ u2 : Nat, u2 < p ∧ (k1 * g + N * u1) % p = (k2 * g + N * u2) % p := by
  let r := (k1 * g + N * u1) % p
  have hr : r < p := Nat.mod_lt _ (by omega)
  rcases ordinary_otp_bijection_fin hp hcop k2 g r hr with ⟨u2, ⟨hu2, h2⟩, _⟩
  exact ⟨u2, hu2, h2.symm⟩

theorem ordinary_otp_affine_shift_formula (p N k g u c : Nat) :
    (k * g + N * (u + c)) % p = ((k * g + N * u) + c * N) % p := by
  rw [Nat.mul_add, ← Nat.add_assoc, Nat.mul_comm N c]

theorem ordinary_otp_affine_shift_distinct {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k g u c1 c2 : Nat)
    (hc1 : c1 < p) (hc2 : c2 < p) (hne : c1 ≠ c2) :
    (k * g + N * (u + c1)) % p ≠ (k * g + N * (u + c2)) % p := by
  intro heq
  rcases mod_inv_exists hp hcop with ⟨N_inv, _, hinv⟩
  rw [ordinary_otp_affine_shift_formula, ordinary_otp_affine_shift_formula] at heq
  have h1 : (c1 * N) % p = (c2 * N) % p := mod_add_cancel_left (by omega) heq
  have h2 : c1 % p = c2 % p := mod_mul_cancel_right hinv h1
  rw [Nat.mod_eq_of_lt hc1, Nat.mod_eq_of_lt hc2] at h2
  exact hne h2

theorem ordinary_otp_affine_shift_hits_all {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k g u r : Nat) (hr : r < p) :
    UniqueNat (fun c => c < p ∧ (k * g + N * (u + c)) % p = r) := by
  have heq_fn : ∀ c : Nat, (k * g + N * (u + c)) % p = ((k * g + N * u) + N * c) % p := by
    intro c
    rw [Nat.mul_add, ← Nat.add_assoc]
  rcases mod_coprime_affine_unique (c := k * g + N * u) hp hcop hr with ⟨c, ⟨hc, hval⟩, huniq⟩
  refine ⟨c, ⟨hc, by rwa [heq_fn]⟩, ?_⟩
  intro c' ⟨hc', hval'⟩
  apply huniq c'
  refine ⟨hc', ?_⟩
  rwa [← heq_fn]

theorem ordinary_otp_nonzero_delta {p N : Nat} (hp : 1 < p) (hcop : Nat.Coprime N p) :
    N % p ≠ 0 := by
  intro h0
  have hdvd : p ∣ N := Nat.dvd_of_mod_eq_zero h0
  have hgcd : p ∣ Nat.gcd N p := Nat.dvd_gcd hdvd (Nat.dvd_refl p)
  have h1 : Nat.gcd N p = 1 := hcop
  rw [h1] at hgcd
  have hle : p ≤ 1 := Nat.le_of_dvd (by omega) hgcd
  omega

theorem ordinary_otp_offset_determines_error {p N k g g_inv u : Nat}
    (hg : (g * g_inv) % p = 1) :
    (((k * g + N * u) % p) * g_inv) % p = (k + N * u * g_inv) % p := by
  calc
    (((k * g + N * u) % p) * g_inv) % p
        = ((k * g + N * u) * g_inv) % p := by
          rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    _ = (k * (g * g_inv) + N * u * g_inv) % p := by
          rw [Nat.add_mul, Nat.mul_assoc]
    _ = ((k * (g * g_inv)) % p + (N * u * g_inv) % p) % p := Nat.add_mod _ _ _
    _ = (((k % p) * ((g * g_inv) % p)) % p + (N * u * g_inv) % p) % p := by
          rw [Nat.mul_mod]
    _ = (k % p + (N * u * g_inv) % p) % p := by rw [hg, Nat.mul_one, Nat.mod_mod]
    _ = (k + N * u * g_inv) % p := (Nat.add_mod _ _ _).symm

theorem ordinary_otp_exact_hit_iff_zero_offset {p N k g g_inv u : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (hg : (g * g_inv) % p = 1) (hu : u < p) :
    ((((k * g + N * u) % p) * g_inv) % p = k % p) ↔ u = 0 := by
  rcases mod_inv_exists hp hcop with ⟨N_inv, _, hNinv⟩
  constructor
  · intro heq
    rw [ordinary_otp_offset_determines_error hg] at heq
    have h1 : (k + N * u * g_inv) % p = (k + 0) % p := by simpa using heq
    have h2 : (N * u * g_inv) % p = 0 := by
      have := mod_add_cancel_left (by omega) h1
      simpa using this
    have h3 : (N * u) % p = 0 := by
      have hstep : ((N * u * g_inv) * g) % p = 0 := by
        rw [Nat.mul_mod, h2]; simp
      have hre : ((N * u * g_inv) * g) % p = (N * u) % p := by
        calc
          ((N * u * g_inv) * g) % p = ((N * u) * (g_inv * g)) % p := by rw [Nat.mul_assoc]
          _ = (((N * u) % p) * ((g * g_inv) % p)) % p := by
                rw [Nat.mul_comm g_inv g, Nat.mul_mod]
          _ = (N * u) % p := by rw [hg, Nat.mul_one, Nat.mod_mod]
      rwa [hre] at hstep
    have h4 : (N * u) % p = (N * 0) % p := by simpa using h3
    have h5 := mod_mul_cancel_left hNinv h4
    simpa [Nat.mod_eq_of_lt hu] using h5
  · rintro rfl
    simp [mod_inv_mul_recover_mod hg]

theorem ordinary_otp_nonzero_offset_never_recovers {p N k g g_inv u : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (hg : (g * g_inv) % p = 1)
    (hu0 : 0 < u) (hu : u < p) :
    (((k * g + N * u) % p) * g_inv) % p ≠ k % p := by
  intro heq
  have h0 := (ordinary_otp_exact_hit_iff_zero_offset hp hcop hg hu).mp heq
  omega

theorem ordinary_otp_multi_lift_sum_bijection {p N L : Nat}
    (hp : 1 < p) (hcopN : Nat.Coprime N p) (k g r : Nat) (hr : r < p) :
    UniqueNat (fun u_sum => u_sum < p ∧ (L * (k * g) + N * u_sum) % p = r) :=
  mod_coprime_affine_unique hp hcopN hr

theorem ordinary_otp_prime_ne_coprime {N p : Nat}
    (hN : IsPrime N) (hp : IsPrime p) (hne : N ≠ p) : Nat.Coprime N p := by
  unfold Nat.Coprime
  have hdvdN : Nat.gcd N p ∣ N := Nat.gcd_dvd_left N p
  have hdvdp : Nat.gcd N p ∣ p := Nat.gcd_dvd_right N p
  rcases hN.2 (Nat.gcd N p) hdvdN with h1 | hEqN
  · exact h1
  · rw [hEqN] at hdvdp
    rcases hp.2 N hdvdp with hN1 | hNp
    · have := hN.1; omega
    · exact absurd hNp hne

-- ============================================================================
-- Section 5: Higher-Precision p^m Underdetermination & Digit Independence
-- ============================================================================

theorem higher_precision_coprime {N p : Nat} (h : Nat.Coprime N p) (m : Nat) :
    Nat.Coprime N (p ^ (m - 1)) :=
  coprime_pow_right_nat h (m - 1)

theorem higher_precision_pow_split {p m : Nat} (hm : 2 ≤ m) :
    p ^ m = p * p ^ (m - 1) := by
  have h : m = (m - 1) + 1 := by omega
  conv => lhs; rw [h, Nat.pow_succ, Nat.mul_comm]

theorem higher_precision_log_div_p {p m : Nat} (hp : 0 < p) (hm : 2 ≤ m) (N k g u : Nat) :
    ((k * (p * g) + N * (p * u)) % (p ^ m)) / p = (k * g + N * u) % (p ^ (m - 1)) := by
  have h1 : k * (p * g) + N * (p * u) = p * (k * g + N * u) := by grind
  rw [h1, higher_precision_pow_split hm, Nat.mul_mod_mul_left, Nat.mul_div_right _ hp]

theorem higher_precision_mod_gt_one {p m : Nat} (hp : 1 < p) (hm : 2 ≤ m) :
    1 < p ^ (m - 1) := by
  have h1 : 1 ≤ m - 1 := by omega
  have hpow : p ^ 1 ≤ p ^ (m - 1) := Nat.pow_le_pow_right (by omega) h1
  simp at hpow
  omega

theorem higher_precision_bijection {p N m : Nat}
    (hp : 1 < p) (hm : 2 ≤ m) (hcop : Nat.Coprime N p)
    (k g r : Nat) (hr : r < p ^ (m - 1)) :
    UniqueNat (fun u => u < p ^ (m - 1) ∧ (k * g + N * u) % (p ^ (m - 1)) = r) :=
  mod_coprime_affine_unique (higher_precision_mod_gt_one hp hm) (higher_precision_coprime hcop m) hr

theorem higher_precision_p3_underdetermined {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k g r : Nat) (hr : r < p ^ 2) :
    UniqueNat (fun u => u < p ^ 2 ∧ (k * g + N * u) % (p ^ 2) = r) :=
  higher_precision_bijection (m := 3) hp (by omega) hcop k g r hr

theorem higher_precision_p4_underdetermined {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k g r : Nat) (hr : r < p ^ 3) :
    UniqueNat (fun u => u < p ^ 3 ∧ (k * g + N * u) % (p ^ 3) = r) :=
  higher_precision_bijection (m := 4) hp (by omega) hcop k g r hr

theorem higher_precision_secret_indistinguishable {p N m : Nat}
    (hp : 1 < p) (hm : 2 ≤ m) (hcop : Nat.Coprime N p)
    (k1 k2 g r : Nat) (hr : r < p ^ (m - 1)) :
    (∃ u1 : Nat, u1 < p ^ (m - 1) ∧ (k1 * g + N * u1) % (p ^ (m - 1)) = r) ∧
    (∃ u2 : Nat, u2 < p ^ (m - 1) ∧ (k2 * g + N * u2) % (p ^ (m - 1)) = r) := by
  rcases higher_precision_bijection hp hm hcop k1 g r hr with ⟨u1, h1, _⟩
  rcases higher_precision_bijection hp hm hcop k2 g r hr with ⟨u2, h2, _⟩
  exact ⟨⟨u1, h1⟩, ⟨u2, h2⟩⟩

theorem higher_precision_quotient_bijection {p N m g g_inv : Nat}
    (hp : 1 < p) (hm : 2 ≤ m) (hcop : Nat.Coprime N p)
    (hg : (g * g_inv) % (p ^ (m - 1)) = 1)
    (k r : Nat) (hr : r < p ^ (m - 1)) :
    UniqueNat (fun u => u < p ^ (m - 1) ∧
      (((k * g + N * u) % (p ^ (m - 1))) * g_inv) % (p ^ (m - 1)) = r) := by
  let M := p ^ (m - 1)
  have hM : 1 < M := higher_precision_mod_gt_one hp hm
  have hcopM : Nat.Coprime N M := higher_precision_coprime hcop m
  exact ordinary_otp_quotient_bijection hM hcopM hg k r hr

theorem higher_precision_exact_hit_iff_zero_u {p N m k g g_inv u : Nat}
    (hp : 1 < p) (hm : 2 ≤ m) (hcop : Nat.Coprime N p)
    (hg : (g * g_inv) % (p ^ (m - 1)) = 1) (hu : u < p ^ (m - 1)) :
    ((((k * g + N * u) % (p ^ (m - 1))) * g_inv) % (p ^ (m - 1)) = k % (p ^ (m - 1))) ↔ u = 0 :=
  ordinary_otp_exact_hit_iff_zero_offset
    (higher_precision_mod_gt_one hp hm) (higher_precision_coprime hcop m) hg hu

theorem higher_precision_digit2_preserves_low (p N k g u0 u1 : Nat) :
    (k * g + N * (u0 + p * u1)) % p = (k * g + N * u0) % p := by
  have h : k * g + N * (u0 + p * u1) = (k * g + N * u0) + p * (N * u1) := by grind
  rw [h, Nat.add_mul_mod_self_left]

theorem higher_precision_digit2_shift_formula {p : Nat} (hp : 0 < p) (N k g u0 u1 : Nat) :
    ((k * g + N * (u0 + p * u1)) % (p * p)) / p =
    (((k * g + N * u0) / p) + N * u1) % p := by
  have hdiv : (k * g + N * (u0 + p * u1)) / p = (k * g + N * u0) / p + N * u1 := by
    have h : k * g + N * (u0 + p * u1) = (k * g + N * u0) + p * (N * u1) := by grind
    rw [h, Nat.add_mul_div_left _ _ hp]
  rw [Nat.mod_mul_right_div_self, hdiv]

theorem higher_precision_digit2_bijection {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k g u0 d2 : Nat) (hd2 : d2 < p) :
    UniqueNat (fun u1 => u1 < p ∧ ((k * g + N * (u0 + p * u1)) % (p * p)) / p = d2) := by
  rcases mod_coprime_affine_unique (c := (k * g + N * u0) / p) hp hcop hd2 with ⟨u1, ⟨hu1, hval⟩, huniq⟩
  refine ⟨u1, ⟨hu1, ?_⟩, ?_⟩
  · rwa [higher_precision_digit2_shift_formula (by omega)]
  · intro u1' ⟨hu1', hval'⟩
    rw [higher_precision_digit2_shift_formula (by omega)] at hval'
    exact huniq u1' ⟨hu1', hval'⟩

theorem higher_precision_digit3_preserves_low2 (p N k g u01 u2 : Nat) :
    (k * g + N * (u01 + p * p * u2)) % (p * p) = (k * g + N * u01) % (p * p) := by
  have h : k * g + N * (u01 + p * p * u2) = (k * g + N * u01) + (p * p) * (N * u2) := by grind
  rw [h, Nat.add_mul_mod_self_left]

theorem higher_precision_digit3_shift_formula {p : Nat} (hp : 0 < p) (N k g u01 u2 : Nat) :
    ((k * g + N * (u01 + p * p * u2)) % (p * p * p)) / (p * p) =
    (((k * g + N * u01) / (p * p)) + N * u2) % p := by
  have hp2 : 0 < p * p := Nat.mul_pos hp hp
  have hdiv : (k * g + N * (u01 + p * p * u2)) / (p * p) = (k * g + N * u01) / (p * p) + N * u2 := by
    have h : k * g + N * (u01 + p * p * u2) = (k * g + N * u01) + (p * p) * (N * u2) := by grind
    rw [h, Nat.add_mul_div_left _ _ hp2]
  rw [Nat.mod_mul_right_div_self, hdiv]

theorem higher_precision_digit3_bijection {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k g u01 d3 : Nat) (hd3 : d3 < p) :
    UniqueNat (fun u2 => u2 < p ∧ ((k * g + N * (u01 + p * p * u2)) % (p * p * p)) / (p * p) = d3) := by
  rcases mod_coprime_affine_unique (c := (k * g + N * u01) / (p * p)) hp hcop hd3 with ⟨u2, ⟨hu2, hval⟩, huniq⟩
  refine ⟨u2, ⟨hu2, ?_⟩, ?_⟩
  · rwa [higher_precision_digit3_shift_formula (by omega)]
  · intro u2' ⟨hu2', hval'⟩
    rw [higher_precision_digit3_shift_formula (by omega)] at hval'
    exact huniq u2' ⟨hu2', hval'⟩

theorem higher_precision_projection_consistency (p m x : Nat) (hm : 2 ≤ m) :
    (x % (p ^ m)) % (p ^ (m - 1)) = x % (p ^ (m - 1)) := by
  have hdvd : p ^ (m - 1) ∣ p ^ m := pow_dvd_pow_of_le p (m - 1) m (by omega)
  exact Nat.mod_mod_of_dvd x hdvd

theorem higher_precision_zero_offset_recovers_full {p m k g g_inv : Nat}
    (hk : k < p ^ (m - 1)) (hg : (g * g_inv) % (p ^ (m - 1)) = 1) :
    (((k * g + 0) % (p ^ (m - 1))) * g_inv) % (p ^ (m - 1)) = k := by
  simp [mod_inv_mul_recover_lt hk hg]

-- ============================================================================
-- Section 6: Canonical-Lift Torsion Annihilation & Zero-Offset Isolation
-- ============================================================================

theorem canonical_lift_annihilation_mod_p {p g : Nat} (hg : g % p = 0) (k : Nat) :
    (k * g) % p = 0 := by
  rw [Nat.mul_mod, hg]
  simp

theorem canonical_lift_annihilation_mod_pm {p m g : Nat}
    (hg : g % (p ^ (m - 1)) = 0) (k : Nat) :
    (k * g) % (p ^ (m - 1)) = 0 := by
  rw [Nat.mul_mod, hg]
  simp

theorem canonical_lift_collapses_all_secrets {p g : Nat} (hg : g % p = 0) (k1 k2 : Nat) :
    (k1 * g) % p = (k2 * g) % p := by
  rw [canonical_lift_annihilation_mod_p hg, canonical_lift_annihilation_mod_p hg]

theorem canonical_lift_collapses_all_secrets_pm {p m g : Nat}
    (hg : g % (p ^ (m - 1)) = 0) (k1 k2 : Nat) :
    (k1 * g) % (p ^ (m - 1)) = (k2 * g) % (p ^ (m - 1)) := by
  rw [canonical_lift_annihilation_mod_pm hg, canonical_lift_annihilation_mod_pm hg]

theorem canonical_lift_anomalous_blind {p g : Nat} (hg : g % p = 0) (k u : Nat) :
    (k * (p * g) + p * (p * u)) % (p * p) = 0 := by
  rw [anomalous_p2_cancellation, anomalous_div_p_exact, canonical_lift_annihilation_mod_p hg]
  simp

theorem canonical_lift_ordinary_pure_noise {p g : Nat} (hg : g % p = 0) (N k u : Nat) :
    (k * g + N * u) % p = (N * u) % p := by
  rw [Nat.add_mod, canonical_lift_annihilation_mod_p hg, Nat.zero_add, Nat.mod_mod]

theorem canonical_lift_no_inverse {p g : Nat} (hg : g % p = 0) :
    ¬ ∃ g_inv : Nat, (g * g_inv) % p = 1 := by
  rintro ⟨g_inv, hinv⟩
  rw [Nat.mul_mod, hg] at hinv
  simp at hinv

theorem canonical_lift_not_coprime {p g : Nat} (hp : 1 < p) (hg : g % p = 0) :
    ¬ Nat.Coprime g p := by
  intro hcop
  rcases mod_inv_exists hp hcop with ⟨g_inv, _, hinv⟩
  exact canonical_lift_no_inverse hg ⟨g_inv, hinv⟩

theorem noncanonical_shift_restores_coprimality {p g : Nat}
    (hp : 1 < p) (hg : g % p = 0) : Nat.Coprime (g + 1) p := by
  rcases Nat.dvd_of_mod_eq_zero hg with ⟨c, rfl⟩
  have h1 : (p * c + 1) % p = 1 := by
    rw [Nat.mul_add_mod, Nat.mod_eq_of_lt hp]
  unfold Nat.Coprime
  rw [Nat.gcd_comm, Nat.gcd_rec, h1]
  simp

theorem zero_offset_ordinary_recovers_k_mod_p {p N k g g_inv : Nat}
    (hg : (g * g_inv) % p = 1) :
    (((k * g + N * 0) % p) * g_inv) % p = k % p := by
  simp [mod_inv_mul_recover_mod hg]

theorem zero_offset_ordinary_recovers_k_lt_p {p N k g g_inv : Nat}
    (hk : k < p) (hg : (g * g_inv) % p = 1) :
    (((k * g + N * 0) % p) * g_inv) % p = k := by
  simp [mod_inv_mul_recover_lt hk hg]

theorem zero_offset_ordinary_two_candidates_hasse {p N k : Nat}
    (hk : k < N) (hhasse : N < 2 * p) :
    k = k % p ∨ k = k % p + p := by
  by_cases hlt : k < p
  · left; exact (Nat.mod_eq_of_lt hlt).symm
  · right
    have hk2 : k < 2 * p := by omega
    have hsub : k - p < p := by omega
    have hmod : k % p = k - p := by
      have : k = (k - p) + p := by omega
      conv => lhs; rw [this, Nat.add_mod_right, Nat.mod_eq_of_lt hsub]
    omega

theorem zero_offset_isolates_u_as_sole_barrier {p N k g u : Nat} (hp : 0 < p) :
    (k * g + N * u) % p = (k * g) % p ↔ (N * u) % p = 0 := by
  constructor
  · intro heq
    have h1 : (k * g + N * u) % p = (k * g + 0) % p := by simpa using heq
    have h2 := mod_add_cancel_left hp h1
    simpa using h2
  · intro h0
    rw [Nat.add_mod, h0, Nat.add_zero, Nat.mod_mod]

theorem zero_offset_barrier_iff_p_dvd_u {p N u : Nat}
    (hcop : Nat.Coprime N p) : (N * u) % p = 0 ↔ p ∣ u := by
  constructor
  · intro h0
    have hdvd : p ∣ N * u := Nat.dvd_of_mod_eq_zero h0
    exact (Nat.Coprime.symm hcop).dvd_of_dvd_mul_left hdvd
  · intro hdu
    rcases hdu with ⟨c, rfl⟩
    have : N * (p * c) = p * (N * c) := by grind
    rw [this, Nat.mul_mod_right]

-- ============================================================================
-- Section 7: Formal-Group Power Series, Log Additivity mod p^4 & Rho Domination
-- ============================================================================

/-- Truncated degree-3 general Weierstrass formal group law over `Int`:
    `F(z1, z2) = z1 + z2 - a1 * z1 * z2 - a2 * z1 * z2 * (z1 + z2)`. -/
def formalGroupLawDeg3 (a1 a2 z1 z2 : Int) : Int :=
  z1 + z2 - a1 * z1 * z2 - a2 * z1 * z2 * (z1 + z2)

/-- Exact degree-3 formal logarithm for isomorphic general Weierstrass `(a1 = 2, a2 = -1)`:
    `log_{E'_hat}(z) = z + z^2 + z^3`. -/
def formalLogGeneralIso (z : Int) : Int :=
  z + z * z + z * z * z

theorem formal_group_identity_left (a1 a2 z : Int) :
    formalGroupLawDeg3 a1 a2 0 z = z := by
  unfold formalGroupLawDeg3
  omega

theorem formal_group_identity_right (a1 a2 z : Int) :
    formalGroupLawDeg3 a1 a2 z 0 = z := by
  unfold formalGroupLawDeg3
  omega

theorem formal_group_comm (a1 a2 z1 z2 : Int) :
    formalGroupLawDeg3 a1 a2 z1 z2 = formalGroupLawDeg3 a1 a2 z2 z1 := by
  unfold formalGroupLawDeg3
  grind

theorem formal_group_iso_formula (z1 z2 : Int) :
    formalGroupLawDeg3 2 (-1) z1 z2 = z1 + z2 - 2 * z1 * z2 + z1 * z2 * (z1 + z2) := by
  unfold formalGroupLawDeg3
  grind

/-- Exact polynomial identity certifying that `log_{E'_hat}(F_{E'}(z1, z2)) - (log_{E'_hat}(z1) + log_{E'_hat}(z2))`
    is divisible by `p^4` whenever `p ∣ z1` and `p ∣ z2`. -/
theorem formal_log_iso_additive_mod_p4 (p u1 u2 : Int) :
    let z1 := p * u1
    let z2 := p * u2
    let f := formalGroupLawDeg3 2 (-1) z1 z2
    (p ^ 4 : Int) ∣ (formalLogGeneralIso f - (formalLogGeneralIso z1 + formalLogGeneralIso z2)) := by
  intro z1 z2 f
  let s := u1 + u2
  let q := u1 * u2
  let R : Int :=
    (2 * s * (q * s) + 4 * q * q) +
    (-4 * q * (q * s)) * p +
    (q * s * (q * s)) * p ^ 2 +
    (-6 * s * s * q) +
    (3 * s * s * (q * s) + 12 * s * q * q) * p +
    (-12 * s * q * (q * s) - 8 * q * q * q) * p ^ 2 +
    (3 * s * (q * s) * (q * s) + 12 * q * q * (q * s)) * p ^ 3 +
    (-6 * q * (q * s) * (q * s)) * p ^ 4 +
    ((q * s) * (q * s) * (q * s)) * p ^ 5
  refine ⟨R, ?_⟩
  dsimp only [z1, z2, f, s, q, R, formalLogGeneralIso, formalGroupLawDeg3]
  grind

theorem formal_group_iso_mod_p2_linear (p u1 u2 : Int) :
    (p ^ 2 : Int) ∣ (formalGroupLawDeg3 2 (-1) (p * u1) (p * u2) - (p * u1 + p * u2)) := by
  refine ⟨-2 * u1 * u2 + p * u1 * u2 * (u1 + u2), ?_⟩
  unfold formalGroupLawDeg3
  grind

theorem formal_group_iso_naive_z_fails_mod_p3 {p : Nat} (hp : 3 ≤ p) :
    (2 * p * p) % (p * p * p) ≠ 0 := by
  have hp0 : 0 < p := by omega
  have h1 : 2 * p < p * p := by
    calc
      2 * p < 3 * p := by omega
      _ ≤ p * p := Nat.mul_le_mul_right p hp
  have hlt : 2 * p * p < p * p * p := Nat.mul_lt_mul_of_pos_right h1 hp0
  have hpos : 0 < 2 * p * p := Nat.mul_pos (Nat.mul_pos (by omega) hp0) hp0
  rw [Nat.mod_eq_of_lt hlt]
  omega

theorem short_weierstrass_log_linear_mod_p4 {p z c5 : Nat} (hz : p ∣ z) :
    (z + c5 * z ^ 5) % (p ^ 4) = z % (p ^ 4) := by
  have h5 : z ^ 5 % (p ^ 4) = 0 := filtration_e1_z5_vanishes_mod_p4 hz
  rw [Nat.add_mod, Nat.mul_mod, h5]
  simp

theorem formal_log_zero_is_zero : formalLogGeneralIso 0 = 0 := by
  unfold formalLogGeneralIso
  omega

theorem lifted_rho_step_overhead_strict {c_fp c_lift steps : Nat}
    (hc : c_fp < c_lift) (hs : 0 < steps) :
    c_fp * steps < c_lift * steps :=
  Nat.mul_lt_mul_of_pos_right hc hs

theorem lifted_rho_overhead_4x {c_fp c_lift steps : Nat}
    (hc : 4 * c_fp ≤ c_lift) :
    4 * (c_fp * steps) ≤ c_lift * steps := by
  calc
    4 * (c_fp * steps) = (4 * c_fp) * steps := (Nat.mul_assoc 4 c_fp steps).symm
    _ ≤ c_lift * steps := Nat.mul_le_mul_right steps hc

theorem lifted_rho_overhead_strict_gt4 {c_fp c_lift steps : Nat}
    (hc : 4 * c_fp < c_lift) (hs : 0 < steps) :
    4 * (c_fp * steps) < c_lift * steps := by
  calc
    4 * (c_fp * steps) = (4 * c_fp) * steps := (Nat.mul_assoc 4 c_fp steps).symm
    _ < c_lift * steps := Nat.mul_lt_mul_of_pos_right hc hs

theorem lifted_rho_preserves_order {c_lift s1 s2 : Nat}
    (hs : s1 ≤ s2) : c_lift * s1 ≤ c_lift * s2 :=
  Nat.mul_le_mul_left c_lift hs

theorem lifted_rho_equal_steps_dominated {c_fp c_lift steps : Nat}
    (hc : c_fp ≤ c_lift) : c_fp * steps ≤ c_lift * steps :=
  Nat.mul_le_mul_right steps hc

-- ============================================================================
-- Section 8: Master Dichotomy & Corollaries (Anomalous Collapse vs Ordinary Wall)
-- ============================================================================

theorem anomalous_vs_ordinary_master_dichotomy {p N g : Nat}
    (hp : IsPrime p) (hN : IsPrime N) (hcop_g : Nat.Coprime g p) :
    (N = p →
      ∃ g_inv : Nat, g_inv < p ∧ ∀ k u : Nat,
        ((((k * (p * g) + N * (p * u)) % (p * p)) / p) * g_inv) % p = k % p) ∧
    (N ≠ p →
      ∀ m : Nat, 2 ≤ m → ∀ k r : Nat, r < p ^ (m - 1) →
        UniqueNat (fun u => u < p ^ (m - 1) ∧
          ((k * (p * g) + N * (p * u)) % (p ^ m)) / p = r)) := by
  have hp1 : 1 < p := hp.1
  have hp0 : 0 < p := by omega
  constructor
  · rintro rfl
    exact anomalous_smart_coprime_recovery hp1 hcop_g
  · intro hne m hm k r hr
    have hcopN : Nat.Coprime N p := ordinary_otp_prime_ne_coprime hN hp hne
    rcases higher_precision_bijection hp1 hm hcopN k g r hr with ⟨u, ⟨hu, hval⟩, huniq⟩
    refine ⟨u, ⟨hu, ?_⟩, ?_⟩
    · rwa [higher_precision_log_div_p hp0 hm]
    · intro u' ⟨hu', hval'⟩
      rw [higher_precision_log_div_p hp0 hm] at hval'
      exact huniq u' ⟨hu', hval'⟩

theorem ordinary_wall_holds_at_p2 {p N g : Nat}
    (hp : IsPrime p) (hN : IsPrime N) (hne : N ≠ p) (k r : Nat) (hr : r < p) :
    UniqueNat (fun u => u < p ∧ ((k * (p * g) + N * (p * u)) % (p * p)) / p = r) := by
  have hp1 : 1 < p := hp.1
  have hp0 : 0 < p := by omega
  have hcopN : Nat.Coprime N p := ordinary_otp_prime_ne_coprime hN hp hne
  rcases ordinary_otp_bijection_fin hp1 hcopN k g r hr with ⟨u, ⟨hu, hval⟩, huniq⟩
  refine ⟨u, ⟨hu, ?_⟩, ?_⟩
  · rwa [ordinary_log_mod_p2_div_p hp0]
  · intro u' ⟨hu', hval'⟩
    rw [ordinary_log_mod_p2_div_p hp0] at hval'
    exact huniq u' ⟨hu', hval'⟩

theorem ordinary_wall_holds_at_p3 {p N g : Nat}
    (hp : IsPrime p) (hN : IsPrime N) (hne : N ≠ p) (k r : Nat) (hr : r < p ^ 2) :
    UniqueNat (fun u => u < p ^ 2 ∧ ((k * (p * g) + N * (p * u)) % (p ^ 3)) / p = r) := by
  have hp1 : 1 < p := hp.1
  have hp0 : 0 < p := by omega
  have hcopN : Nat.Coprime N p := ordinary_otp_prime_ne_coprime hN hp hne
  rcases higher_precision_p3_underdetermined hp1 hcopN k g r hr with ⟨u, ⟨hu, hval⟩, huniq⟩
  refine ⟨u, ⟨hu, ?_⟩, ?_⟩
  · rwa [higher_precision_log_div_p hp0 (by omega)]
  · intro u' ⟨hu', hval'⟩
    rw [higher_precision_log_div_p hp0 (by omega)] at hval'
    exact huniq u' ⟨hu', hval'⟩

theorem ordinary_wall_holds_at_p4 {p N g : Nat}
    (hp : IsPrime p) (hN : IsPrime N) (hne : N ≠ p) (k r : Nat) (hr : r < p ^ 3) :
    UniqueNat (fun u => u < p ^ 3 ∧ ((k * (p * g) + N * (p * u)) % (p ^ 4)) / p = r) := by
  have hp1 : 1 < p := hp.1
  have hp0 : 0 < p := by omega
  have hcopN : Nat.Coprime N p := ordinary_otp_prime_ne_coprime hN hp hne
  rcases higher_precision_p4_underdetermined hp1 hcopN k g r hr with ⟨u, ⟨hu, hval⟩, huniq⟩
  refine ⟨u, ⟨hu, ?_⟩, ?_⟩
  · rwa [higher_precision_log_div_p hp0 (by omega)]
  · intro u' ⟨hu', hval'⟩
    rw [higher_precision_log_div_p hp0 (by omega)] at hval'
    exact huniq u' ⟨hu', hval'⟩

theorem ordinary_lift_perturbation_covers_fp {p N g : Nat}
    (hp : IsPrime p) (hN : IsPrime N) (hne : N ≠ p) (k u r : Nat) (hr : r < p) :
    UniqueNat (fun c => c < p ∧ (k * g + N * (u + c)) % p = r) :=
  ordinary_otp_affine_shift_hits_all hp.1 (ordinary_otp_prime_ne_coprime hN hp hne) k g u r hr

theorem anomalous_vs_ordinary_zero_offset_equivalence {p N k g g_inv : Nat}
    (hp : 0 < p) (hinv : (g * g_inv) % p = 1) :
    ((((k * (p * g) + p * (p * 0)) % (p * p)) / p) * g_inv) % p =
    ((((k * (p * g) + N * (p * 0)) % (p * p)) / p) * g_inv) % p := by
  rw [anomalous_smart_exact_recovery_mod hp hinv, ordinary_log_mod_p2_div_p hp]
  simp [mod_inv_mul_recover_mod hinv]

theorem anomalous_all_lifts_equal_zero_offset {p k g g_inv u : Nat}
    (hp : 0 < p) (hinv : (g * g_inv) % p = 1) :
    ((((k * (p * g) + p * (p * u)) % (p * p)) / p) * g_inv) % p =
    ((((k * (p * g) + p * (p * 0)) % (p * p)) / p) * g_inv) % p := by
  rw [anomalous_smart_exact_recovery_mod hp hinv, anomalous_smart_exact_recovery_mod hp hinv]

-- ============================================================================
-- Section 9: Additional Structural Lemmas on p-Adic Quotients & Lifting
-- ============================================================================

theorem coprime_symm_nat {a b : Nat} (h : Nat.Coprime a b) : Nat.Coprime b a :=
  Nat.Coprime.symm h

theorem coprime_one_left (n : Nat) : Nat.Coprime 1 n :=
  Nat.coprime_one_left n

theorem coprime_one_right (n : Nat) : Nat.Coprime n 1 :=
  Nat.coprime_one_right n

theorem pow_pos_of_gt_one {p : Nat} (hp : 1 < p) (e : Nat) : 0 < p ^ e :=
  Nat.pow_pos (by omega)

theorem filtration_sum_three_closure {p a b c z1 z2 z3 : Nat}
    (h1 : p ^ a ∣ z1) (h2 : p ^ b ∣ z2) (h3 : p ^ c ∣ z3) :
    p ^ (Nat.min (Nat.min a b) c) ∣ (z1 + z2 + z3) :=
  filtration_add_closure (filtration_add_closure h1 h2) h3

theorem filtration_mul_three_closure {p a b c z1 z2 z3 : Nat}
    (h1 : p ^ a ∣ z1) (h2 : p ^ b ∣ z2) (h3 : p ^ c ∣ z3) :
    p ^ (a + b + c) ∣ (z1 * z2 * z3) :=
  filtration_mul_closure (filtration_mul_closure h1 h2) h3

theorem filtration_e1_cubic_in_e3 {p z : Nat} (hz : p ∣ z) : p ^ 3 ∣ z ^ 3 :=
  filtration_e1_pow_dvd 3 hz

theorem filtration_e1_quartic_in_e4 {p z : Nat} (hz : p ∣ z) : p ^ 4 ∣ z ^ 4 :=
  filtration_e1_pow_dvd 4 hz

theorem filtration_e1_quad_in_e2 {p z : Nat} (hz : p ∣ z) : p ^ 2 ∣ z ^ 2 :=
  filtration_e1_pow_dvd 2 hz

theorem filtration_e2_quad_in_e4 {p z : Nat} (hz : p ^ 2 ∣ z) : p ^ 4 ∣ z ^ 2 := by
  simpa using filtration_pow_closure 2 hz

theorem mod_mul_preserves_zero {m a x : Nat} (hx : x % m = 0) : (a * x) % m = 0 := by
  rw [Nat.mul_mod, hx]; simp

theorem mod_add_zero_right (x m : Nat) : (x + 0) % m = x % m := by simp

theorem mod_add_mul_self (x y m : Nat) : (x + m * y) % m = x % m :=
  Nat.add_mul_mod_self_left x m y

theorem ordinary_otp_zero_secret_still_bijective {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (g r : Nat) (hr : r < p) :
    UniqueNat (fun u => u < p ∧ (0 * g + N * u) % p = r) :=
  ordinary_otp_bijection_fin hp hcop 0 g r hr

theorem ordinary_otp_unit_g_bijective {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k r : Nat) (hr : r < p) :
    UniqueNat (fun u => u < p ∧ (k + N * u) % p = r) := by
  simpa using ordinary_otp_bijection_fin hp hcop k 1 r hr

theorem ordinary_otp_neg_shift_distinct {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k g u : Nat) :
    (k * g + N * u) % p ≠ (k * g + N * (u + 1)) % p := by
  have := ordinary_otp_affine_shift_distinct hp hcop k g u 0 1 (by omega) hp (by omega)
  simpa using this

theorem higher_precision_p2_equals_fp {p N : Nat}
    (hp : 1 < p) (hcop : Nat.Coprime N p) (k g r : Nat) (hr : r < p) :
    UniqueNat (fun u => u < p ∧ (k * g + N * u) % p = r) := by
  simpa using higher_precision_bijection (m := 2) hp (by omega) hcop k g r (by simpa using hr)

theorem anomalous_p2_mod_p_vanishes (p k g u : Nat) :
    (k * (p * g) + p * (p * u)) % p = 0 := by
  have h1 : p ∣ k * (p * g) := ⟨k * g, by grind⟩
  have h2 : p ∣ p * (p * u) := ⟨p * u, rfl⟩
  exact Nat.mod_eq_zero_of_dvd (Nat.dvd_add h1 h2)

theorem ordinary_log_mod_p_vanishes (p N k g u : Nat) :
    (k * (p * g) + N * (p * u)) % p = 0 := by
  have h1 : p ∣ k * (p * g) := ⟨k * g, by grind⟩
  have h2 : p ∣ N * (p * u) := ⟨N * u, by grind⟩
  exact Nat.mod_eq_zero_of_dvd (Nat.dvd_add h1 h2)

theorem canonical_lift_e2_implies_g_zero_mod_p {p g : Nat}
    (h : p * p ∣ p * g) (hp : 0 < p) : g % p = 0 := by
  rcases h with ⟨c, hc⟩
  have h1 : p * g = p * (p * c) := by
    simpa [Nat.mul_assoc] using hc
  have h2 : g = p * c := Nat.eq_of_mul_eq_mul_left hp h1
  rw [h2, Nat.mul_mod_right]

theorem noncanonical_lift_iff_not_in_e2 {p g : Nat} (hp : 0 < p) :
    g % p ≠ 0 ↔ ¬ (p * p ∣ p * g) := by
  constructor
  · intro hne hdvd
    exact hne (canonical_lift_e2_implies_g_zero_mod_p hdvd hp)
  · intro hndvd h0
    rcases Nat.dvd_of_mod_eq_zero h0 with ⟨c, rfl⟩
    exact hndvd ⟨c, (Nat.mul_assoc p p c).symm⟩

theorem isPrime_two : IsPrime 2 := by
  refine ⟨by omega, ?_⟩
  intro d hd
  have hle : d ≤ 2 := Nat.le_of_dvd (by omega) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by omega)
  omega

theorem isPrime_three : IsPrime 3 := by
  refine ⟨by omega, ?_⟩
  intro d hd
  have hle : d ≤ 3 := Nat.le_of_dvd (by omega) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by omega)
  have hcases : d = 1 ∨ d = 2 ∨ d = 3 := by omega
  rcases hcases with rfl | rfl | rfl
  · left; rfl
  · rcases hd with ⟨k, hk⟩; omega
  · right; rfl

theorem prime_ge_five_coprime_two {p : Nat} (hp : IsPrime p) (h5 : 5 ≤ p) :
    Nat.Coprime 2 p :=
  ordinary_otp_prime_ne_coprime isPrime_two hp (by omega)

theorem prime_ge_five_coprime_three {p : Nat} (hp : IsPrime p) (h5 : 5 ≤ p) :
    Nat.Coprime 3 p :=
  ordinary_otp_prime_ne_coprime isPrime_three hp (by omega)

theorem prime_ge_five_coprime_two_p4 {p : Nat} (hp : IsPrime p) (h5 : 5 ≤ p) :
    Nat.Coprime 2 (p ^ 4) :=
  coprime_pow_right_nat (prime_ge_five_coprime_two hp h5) 4

theorem prime_ge_five_coprime_three_p4 {p : Nat} (hp : IsPrime p) (h5 : 5 ≤ p) :
    Nat.Coprime 3 (p ^ 4) :=
  coprime_pow_right_nat (prime_ge_five_coprime_three hp h5) 4

theorem hensel_lift_two_y_invertible {p y : Nat}
    (hp : IsPrime p) (h5 : 5 ≤ p) (hy : Nat.Coprime y p) (m : Nat) :
    Nat.Coprime (2 * y) (p ^ m) := by
  have h2 : Nat.Coprime 2 p := prime_ge_five_coprime_two hp h5
  have h2y : Nat.Coprime (2 * y) p := Nat.Coprime.mul_left h2 hy
  exact coprime_pow_right_nat h2y m

theorem formal_log_uniformizer_unit_invertible {p y : Nat}
    (hy : Nat.Coprime y p) (m : Nat) :
    Nat.Coprime y (p ^ m) :=
  coprime_pow_right_nat hy m

theorem hasse_bound_anomalous_unique_multiple {p N : Nat}
    (hdiv : p ∣ N) (hlo : 0 < N) (hhi : N < 2 * p) : N = p := by
  rcases hdiv with ⟨c, rfl⟩
  cases c with
  | zero => simp at hlo
  | succ k =>
    cases k with
    | zero => simp
    | succ m =>
      have hge : 2 * p ≤ p * (m + 1 + 1) := by
        calc
          2 * p = p * 2 := Nat.mul_comm 2 p
          _ ≤ p * (m + 1 + 1) := Nat.mul_le_mul_left p (by omega)
      omega

end FormalGroupPadicFiltrationWall

-- Axiom hygiene verification (standard axioms only: propext, Quot.sound, Classical.choice at most)
#print axioms FormalGroupPadicFiltrationWall.anomalous_vs_ordinary_master_dichotomy
#print axioms FormalGroupPadicFiltrationWall.formal_log_iso_additive_mod_p4
#print axioms FormalGroupPadicFiltrationWall.ordinary_otp_bijection_fin
#print axioms FormalGroupPadicFiltrationWall.higher_precision_bijection
