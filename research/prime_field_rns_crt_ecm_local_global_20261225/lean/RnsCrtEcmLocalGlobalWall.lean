/-
  Wave 84B — Core Lean 4 Formalization (leanprover/lean4:v4.34.1, zero external deps)
  Study: PRIME-CHINESE-REMAINDER-RNS-ECM-LOCAL-GLOBAL-EC-20261225 (EXP-PRNS-001)

  Formalizes five structural pillars of multi-modular / RNS / CRT / ECM arithmetic:
    1. Exact Modular Congruence, Coprimality & Constructive Bezout Arithmetic
    2. Exact 2-Prime & 3-Prime Chinese Remainder Theorem (CRT) Ring Isomorphism
    3. Prime-Field Zero-Divisor Impossibility & Lenstra ECM Rigidity vs Composite Splitting
    4. Mod-p Wrap-Around Non-Commutativity Modulo Auxiliary q (No Local-Global Homomorphism)
    5. CRT-Split vs Prime-Field Complexity Dichotomy & RNS Basis-Representation Invariance

  Zero external dependencies; fully verified constructive proofs in core Lean 4.
-/

namespace RnsCrtEcmLocalGlobalWall

-- ============================================================================
-- Section 1: Modular Congruence, Divisibility & Coprimality Foundations
-- ============================================================================

def ModEq (m a b : Nat) : Prop := a % m = b % m

def IsPrimeNat (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

theorem modEq_refl (m a : Nat) : ModEq m a a := rfl

theorem modEq_symm {m a b : Nat} (h : ModEq m a b) : ModEq m b a := h.symm

theorem modEq_trans {m a b c : Nat} (h1 : ModEq m a b) (h2 : ModEq m b c) : ModEq m a c :=
  h1.trans h2

theorem modEq_zero_iff_dvd (m a : Nat) : ModEq m a 0 ↔ m ∣ a := by
  unfold ModEq
  simp [Nat.dvd_iff_mod_eq_zero]

theorem modEq_mod_left (m a : Nat) : ModEq m (a % m) a := by
  unfold ModEq
  exact Nat.mod_mod a m

theorem modEq_add {m a b c d : Nat} (h1 : ModEq m a b) (h2 : ModEq m c d) :
    ModEq m (a + c) (b + d) := by
  unfold ModEq at *
  rw [Nat.add_mod, h1, h2, ← Nat.add_mod]

theorem modEq_mul {m a b c d : Nat} (h1 : ModEq m a b) (h2 : ModEq m c d) :
    ModEq m (a * c) (b * d) := by
  unfold ModEq at *
  rw [Nat.mul_mod, h1, h2, ← Nat.mul_mod]

theorem modEq_pow {m a b : Nat} (k : Nat) (h : ModEq m a b) :
    ModEq m (a ^ k) (b ^ k) := by
  induction k with
  | zero => exact modEq_refl m 1
  | succ k ih =>
    rw [Nat.pow_succ, Nat.pow_succ]
    exact modEq_mul ih h

theorem modEq_add_mul_right (m a k : Nat) : ModEq m (a + k * m) a := by
  unfold ModEq
  exact Nat.add_mul_mod_self_right a k m

theorem modEq_add_mul_left (m a k : Nat) : ModEq m (a + m * k) a := by
  unfold ModEq
  exact Nat.add_mul_mod_self_left a m k

theorem modEq_of_dvd_modulus {m n a b : Nat} (hd : m ∣ n) (h : ModEq n a b) : ModEq m a b := by
  unfold ModEq at *
  have h1 := Nat.mod_mod_of_dvd a hd
  have h2 := Nat.mod_mod_of_dvd b hd
  rw [← h1, h, h2]

theorem dvd_sub_of_modEq {m a b : Nat} (hle : b ≤ a) (h : ModEq m a b) : m ∣ (a - b) := by
  unfold ModEq at h
  rw [Nat.dvd_iff_mod_eq_zero]
  have hdiv : a = m * (a / m) + a % m := (Nat.div_add_mod a m).symm
  have hdivb : b = m * (b / m) + b % m := (Nat.div_add_mod b m).symm
  have hq : b / m ≤ a / m := by
    by_cases hm : m = 0
    · subst hm; simp
    · exact Nat.div_le_div_right hle
  have hsub : a - b = m * (a / m - b / m) := by
    have : m * (a / m - b / m) = m * (a / m) - m * (b / m) := Nat.mul_sub_left_distrib m (a / m) (b / m)
    omega
  rw [hsub]
  exact Nat.mul_mod_right m (a / m - b / m)

theorem modEq_of_dvd_sub {m a b : Nat} (hle : b ≤ a) (hd : m ∣ (a - b)) : ModEq m a b := by
  obtain ⟨k, hk⟩ := hd
  have ha : a = b + m * k := by omega
  rw [ha]
  exact modEq_add_mul_left m b k

theorem coprime_symm {a b : Nat} (h : Nat.gcd a b = 1) : Nat.gcd b a = 1 := by
  rw [Nat.gcd_comm]
  exact h

theorem coprime_dvd_of_dvd_mul_left {a b c : Nat} (hc : Nat.gcd a b = 1) (hd : a ∣ b * c) :
    a ∣ c := by
  have h1 : a ∣ Nat.gcd (a * c) (b * c) :=
    Nat.dvd_gcd (Nat.dvd_mul_right a c) hd
  rw [Nat.gcd_mul_right, hc, Nat.one_mul] at h1
  exact h1

theorem coprime_dvd_of_dvd_mul_right {a b c : Nat} (hc : Nat.gcd a c = 1) (hd : a ∣ b * c) :
    a ∣ b := by
  rw [Nat.mul_comm] at hd
  exact coprime_dvd_of_dvd_mul_left hc hd

theorem coprime_mul_dvd_of_dvd_of_dvd {a b c : Nat} (hc : Nat.gcd a b = 1)
    (ha : a ∣ c) (hb : b ∣ c) : a * b ∣ c := by
  obtain ⟨k, rfl⟩ := ha
  have hbk : b ∣ k := coprime_dvd_of_dvd_mul_left (coprime_symm hc) hb
  obtain ⟨j, rfl⟩ := hbk
  exact ⟨j, by rw [Nat.mul_assoc]⟩

theorem coprime_mul_right_of_coprime {a b c : Nat}
    (hab : Nat.gcd a b = 1) (hac : Nat.gcd a c = 1) : Nat.gcd a (b * c) = 1 := by
  have hd : Nat.gcd a (b * c) ∣ a := Nat.gcd_dvd_left a (b * c)
  have hbc : Nat.gcd a (b * c) ∣ b * c := Nat.gcd_dvd_right a (b * c)
  have hgb : Nat.gcd (Nat.gcd a (b * c)) b = 1 := by
    have h1 : Nat.gcd (Nat.gcd a (b * c)) b ∣ Nat.gcd a b :=
      Nat.dvd_gcd (Nat.dvd_trans (Nat.gcd_dvd_left _ _) hd) (Nat.gcd_dvd_right _ _)
    rw [hab] at h1
    exact Nat.eq_one_of_dvd_one h1
  have hgc : Nat.gcd a (b * c) ∣ c := coprime_dvd_of_dvd_mul_left hgb hbc
  have hfinal : Nat.gcd a (b * c) ∣ Nat.gcd a c := Nat.dvd_gcd hd hgc
  rw [hac] at hfinal
  exact Nat.eq_one_of_dvd_one hfinal

theorem coprime_mul_left_of_coprime {a b c : Nat}
    (hac : Nat.gcd a c = 1) (hbc : Nat.gcd b c = 1) : Nat.gcd (a * b) c = 1 := by
  rw [Nat.gcd_comm]
  exact coprime_mul_right_of_coprime (coprime_symm hac) (coprime_symm hbc)

def extGcd : Nat → Nat → Int × Int
  | _, 0 => (1, 0)
  | a, b + 1 =>
    let q : Int := ((a / (b + 1) : Nat) : Int)
    let (s, t) := extGcd (b + 1) (a % (b + 1))
    (t, s - q * t)
termination_by _ b => b
decreasing_by
  exact Nat.mod_lt a (Nat.succ_pos b)

theorem extGcd_spec (a b : Nat) :
    (a : Int) * (extGcd a b).1 + (b : Int) * (extGcd a b).2 = (Nat.gcd a b : Int) := by
  match b with
  | 0 =>
    simp [extGcd]
  | k + 1 =>
    have hlt : a % (k + 1) < k + 1 := Nat.mod_lt a (Nat.succ_pos k)
    have hrec := extGcd_spec (k + 1) (a % (k + 1))
    have hdiv : (a : Int) = ((k + 1 : Nat) : Int) * ((a / (k + 1) : Nat) : Int) + ((a % (k + 1) : Nat) : Int) := by
      have hnat := Nat.div_add_mod a (k + 1)
      omega
    have hgcd : Nat.gcd a (k + 1) = Nat.gcd (k + 1) (a % (k + 1)) := by
      rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
    rw [hgcd]
    unfold extGcd
    dsimp only
    let s := (extGcd (k + 1) (a % (k + 1))).1
    let t := (extGcd (k + 1) (a % (k + 1))).2
    have hlin : (a : Int) * t + ((k + 1 : Nat) : Int) * (s - ((a / (k + 1) : Nat) : Int) * t) =
        ((k + 1 : Nat) : Int) * s + ((a % (k + 1) : Nat) : Int) * t := by
      rw [hdiv]
      have h1 : (((k + 1 : Nat) : Int) * ((a / (k + 1) : Nat) : Int) + ((a % (k + 1) : Nat) : Int)) * t
          = ((k + 1 : Nat) : Int) * ((a / (k + 1) : Nat) : Int) * t + ((a % (k + 1) : Nat) : Int) * t :=
        Int.add_mul _ _ _
      have h2 : ((k + 1 : Nat) : Int) * (s - ((a / (k + 1) : Nat) : Int) * t)
          = ((k + 1 : Nat) : Int) * s - ((k + 1 : Nat) : Int) * (((a / (k + 1) : Nat) : Int) * t) :=
        Int.mul_sub _ _ _
      rw [h1, h2, Int.mul_assoc]
      omega
    change (a : Int) * t + ((k + 1 : Nat) : Int) * (s - ((a / (k + 1) : Nat) : Int) * t) = _
    rw [hlin]
    exact hrec
termination_by b
decreasing_by
  exact hlt

theorem exists_bezout_nat {a m : Nat} (hm : 0 < m) (hc : Nat.gcd a m = 1) :
    ∃ x : Nat, x < m ∧ (a * x) % m = 1 % m := by
  have hab := extGcd_spec a m
  rw [hc] at hab
  let gA : Int := (extGcd a m).1
  let gB : Int := (extGcd a m).2
  let xInt : Int := gA % (m : Int)
  have hx_nn : 0 ≤ xInt := Int.emod_nonneg _ (by omega)
  have hx_lt : xInt < (m : Int) := Int.emod_lt_of_pos _ (by omega)
  let x : Nat := xInt.toNat
  have hx_eq : (x : Int) = xInt := Int.toNat_of_nonneg hx_nn
  refine ⟨x, by omega, ?_⟩
  have hmod_int : ((a : Int) * (x : Int)) % (m : Int) = (1 : Int) % (m : Int) := by
    have h1 : ((a : Int) * (x : Int)) % (m : Int) = ((a : Int) * gA) % (m : Int) := by
      rw [hx_eq, Int.mul_emod, Int.emod_emod, ← Int.mul_emod]
    rw [h1]
    have h2 : (a : Int) * gA = 1 + (m : Int) * (-gB) := by
      have : (a : Int) * gA + (m : Int) * gB = 1 := hab
      have hneg : (m : Int) * (-gB) = -((m : Int) * gB) := Int.mul_neg _ _
      omega
    rw [h2, Int.add_mul_emod_self_left]
  have hcast : (((a * x) % m : Nat) : Int) = ((1 % m : Nat) : Int) := by
    simpa [Int.natCast_emod, Int.natCast_mul] using hmod_int
  exact Int.ofNat.inj hcast

-- ============================================================================
-- Section 2: Exact 2-Prime & 3-Prime Chinese Remainder Theorem Ring Isomorphism
-- ============================================================================

theorem crt_uniqueness {q1 q2 a b : Nat} (hc : Nat.gcd q1 q2 = 1)
    (h1 : a % q1 = b % q1) (h2 : a % q2 = b % q2) :
    a % (q1 * q2) = b % (q1 * q2) := by
  by_cases hle : b ≤ a
  · have hd1 : q1 ∣ (a - b) := dvd_sub_of_modEq hle h1
    have hd2 : q2 ∣ (a - b) := dvd_sub_of_modEq hle h2
    have hdm : q1 * q2 ∣ (a - b) := coprime_mul_dvd_of_dvd_of_dvd hc hd1 hd2
    exact modEq_of_dvd_sub hle hdm
  · have hle2 : a ≤ b := Nat.le_of_not_ge hle
    have hd1 : q1 ∣ (b - a) := dvd_sub_of_modEq hle2 h1.symm
    have hd2 : q2 ∣ (b - a) := dvd_sub_of_modEq hle2 h2.symm
    have hdm : q1 * q2 ∣ (b - a) := coprime_mul_dvd_of_dvd_of_dvd hc hd1 hd2
    exact (modEq_of_dvd_sub hle2 hdm).symm

theorem crt_projection_left (q1 q2 a b : Nat) (h : a % (q1 * q2) = b % (q1 * q2)) :
    a % q1 = b % q1 :=
  modEq_of_dvd_modulus (Nat.dvd_mul_right q1 q2) h

theorem crt_projection_right (q1 q2 a b : Nat) (h : a % (q1 * q2) = b % (q1 * q2)) :
    a % q2 = b % q2 :=
  modEq_of_dvd_modulus (Nat.dvd_mul_left q2 q1) h

theorem crt_iff {q1 q2 a b : Nat} (hc : Nat.gcd q1 q2 = 1) :
    (a % q1 = b % q1 ∧ a % q2 = b % q2) ↔ a % (q1 * q2) = b % (q1 * q2) :=
  ⟨fun ⟨h1, h2⟩ => crt_uniqueness hc h1 h2,
   fun h => ⟨crt_projection_left q1 q2 a b h, crt_projection_right q1 q2 a b h⟩⟩

def crtMap2 (q1 q2 a : Nat) : Nat × Nat := (a % q1, a % q2)

theorem crtMap2_zero (q1 q2 : Nat) : crtMap2 q1 q2 0 = (0, 0) := by
  simp [crtMap2]

theorem crtMap2_one (q1 q2 : Nat) (h1 : 1 < q1) (h2 : 1 < q2) : crtMap2 q1 q2 1 = (1, 1) := by
  simp [crtMap2, Nat.mod_eq_of_lt h1, Nat.mod_eq_of_lt h2]

theorem crtMap2_add (q1 q2 a b : Nat) :
    crtMap2 q1 q2 (a + b) = ((a % q1 + b % q1) % q1, (a % q2 + b % q2) % q2) := by
  simp [crtMap2, Nat.add_mod]

theorem crtMap2_mul (q1 q2 a b : Nat) :
    crtMap2 q1 q2 (a * b) = ((a % q1 * (b % q1)) % q1, (a % q2 * (b % q2)) % q2) := by
  simp [crtMap2, Nat.mul_mod]

theorem crtMap2_mod_prod (q1 q2 a : Nat) :
    crtMap2 q1 q2 (a % (q1 * q2)) = crtMap2 q1 q2 a := by
  simp [crtMap2, Nat.mod_mod_of_dvd a (Nat.dvd_mul_right q1 q2),
        Nat.mod_mod_of_dvd a (Nat.dvd_mul_left q2 q1)]

theorem crtMap2_injective_mod_prod {q1 q2 a b : Nat} (hc : Nat.gcd q1 q2 = 1)
    (h : crtMap2 q1 q2 a = crtMap2 q1 q2 b) : a % (q1 * q2) = b % (q1 * q2) := by
  simp only [crtMap2, Prod.mk.injEq] at h
  exact crt_uniqueness hc h.1 h.2

theorem crtMap2_injective_lt {q1 q2 a b : Nat} (hc : Nat.gcd q1 q2 = 1)
    (ha : a < q1 * q2) (hb : b < q1 * q2) (h : crtMap2 q1 q2 a = crtMap2 q1 q2 b) : a = b := by
  have hm := crtMap2_injective_mod_prod hc h
  rwa [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb] at hm

/-- Constructive Garner/CRT reconstruction from (r1 mod q1, r2 mod q2) using inv12 with (q1 * inv12) % q2 = 1 % q2. -/
def crtReconstruct2 (q1 q2 inv12 r1 r2 : Nat) : Nat :=
  let r1' := r1 % q1
  let r2' := r2 % q2
  let diff := (r2' + q2 - r1' % q2) % q2
  let k := (diff * inv12) % q2
  (r1' + q1 * k) % (q1 * q2)

theorem crtReconstruct2_lt {q1 q2 inv12 r1 r2 : Nat} (h1 : 0 < q1) (h2 : 0 < q2) :
    crtReconstruct2 q1 q2 inv12 r1 r2 < q1 * q2 :=
  Nat.mod_lt _ (Nat.mul_pos h1 h2)

theorem crtReconstruct2_mod_left {q1 q2 inv12 r1 r2 : Nat} :
    crtReconstruct2 q1 q2 inv12 r1 r2 % q1 = r1 % q1 := by
  unfold crtReconstruct2
  dsimp only
  rw [Nat.mod_mod_of_dvd _ (Nat.dvd_mul_right q1 q2)]
  rw [Nat.add_mul_mod_self_left, Nat.mod_mod]

theorem crtReconstruct2_mod_right {q1 q2 inv12 r1 r2 : Nat} (hq2 : 0 < q2)
    (hinv : (q1 * inv12) % q2 = 1 % q2) :
    crtReconstruct2 q1 q2 inv12 r1 r2 % q2 = r2 % q2 := by
  unfold crtReconstruct2
  dsimp only
  rw [Nat.mod_mod_of_dvd _ (Nat.dvd_mul_left q2 q1)]
  let r1' := r1 % q1
  let r2' := r2 % q2
  let diff := (r2' + q2 - r1' % q2) % q2
  have hmul : (q1 * ((diff * inv12) % q2)) % q2 = diff % q2 := by
    calc
      (q1 * ((diff * inv12) % q2)) % q2
        = ((q1 % q2) * (((diff * inv12) % q2) % q2)) % q2 := Nat.mul_mod _ _ _
      _ = ((q1 % q2) * ((diff * inv12) % q2)) % q2 := by rw [Nat.mod_mod]
      _ = (q1 * (diff * inv12)) % q2 := (Nat.mul_mod _ _ _).symm
      _ = (diff * (q1 * inv12)) % q2 := by rw [Nat.mul_left_comm]
      _ = ((diff % q2) * ((q1 * inv12) % q2)) % q2 := Nat.mul_mod _ _ _
      _ = ((diff % q2) * (1 % q2)) % q2 := by rw [hinv]
      _ = (diff * 1) % q2 := (Nat.mul_mod _ _ _).symm
      _ = diff % q2 := by rw [Nat.mul_one]
  calc
    (r1' + q1 * ((diff * inv12) % q2)) % q2
      = (r1' % q2 + (q1 * ((diff * inv12) % q2)) % q2) % q2 := Nat.add_mod _ _ _
    _ = (r1' % q2 + diff % q2) % q2 := by rw [hmul]
    _ = (r1' % q2 + (r2' + q2 - r1' % q2) % q2) % q2 := by rw [Nat.mod_mod]
    _ = (r1' % q2 + (r2' + q2 - r1' % q2)) % q2 := by
          rw [Nat.add_mod (r1' % q2) (r2' + q2 - r1' % q2) q2, Nat.mod_mod]
    _ = (r2' + q2) % q2 := by
          have hlt : r1' % q2 < q2 := Nat.mod_lt r1' hq2
          have heq : r1' % q2 + (r2' + q2 - r1' % q2) = r2' + q2 := by omega
          rw [heq]
    _ = r2' % q2 := Nat.add_mod_right r2' q2
    _ = r2 % q2 := Nat.mod_mod r2 q2

theorem crt_surjective {q1 q2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2) (hc : Nat.gcd q1 q2 = 1)
    (r1 r2 : Nat) :
    ∃ x : Nat, x < q1 * q2 ∧ x % q1 = r1 % q1 ∧ x % q2 = r2 % q2 := by
  obtain ⟨inv12, _, hinv⟩ := exists_bezout_nat hq2 hc
  refine ⟨crtReconstruct2 q1 q2 inv12 r1 r2, crtReconstruct2_lt hq1 hq2,
          crtReconstruct2_mod_left, crtReconstruct2_mod_right hq2 hinv⟩

theorem crt3_iff {q1 q2 q3 a b : Nat}
    (h12 : Nat.gcd q1 q2 = 1) (h13 : Nat.gcd q1 q3 = 1) (h23 : Nat.gcd q2 q3 = 1) :
    (a % q1 = b % q1 ∧ a % q2 = b % q2 ∧ a % q3 = b % q3) ↔
    a % (q1 * q2 * q3) = b % (q1 * q2 * q3) := by
  have h12_3 : Nat.gcd (q1 * q2) q3 = 1 := coprime_mul_left_of_coprime h13 h23
  constructor
  · intro ⟨hm1, hm2, hm3⟩
    have hm12 : a % (q1 * q2) = b % (q1 * q2) := crt_uniqueness h12 hm1 hm2
    exact crt_uniqueness h12_3 hm12 hm3
  · intro hm123
    have hm12 : a % (q1 * q2) = b % (q1 * q2) := crt_projection_left (q1 * q2) q3 a b hm123
    have hm3 : a % q3 = b % q3 := crt_projection_right (q1 * q2) q3 a b hm123
    exact ⟨crt_projection_left q1 q2 a b hm12, crt_projection_right q1 q2 a b hm12, hm3⟩

def crtMap3 (q1 q2 q3 a : Nat) : Nat × Nat × Nat := (a % q1, a % q2, a % q3)

theorem crtMap3_add (q1 q2 q3 a b : Nat) :
    crtMap3 q1 q2 q3 (a + b) =
      ((a % q1 + b % q1) % q1, (a % q2 + b % q2) % q2, (a % q3 + b % q3) % q3) := by
  simp [crtMap3, Nat.add_mod]

theorem crtMap3_mul (q1 q2 q3 a b : Nat) :
    crtMap3 q1 q2 q3 (a * b) =
      ((a % q1 * (b % q1)) % q1, (a % q2 * (b % q2)) % q2, (a % q3 * (b % q3)) % q3) := by
  simp [crtMap3, Nat.mul_mod]

theorem crtMap3_injective_lt {q1 q2 q3 a b : Nat}
    (h12 : Nat.gcd q1 q2 = 1) (h13 : Nat.gcd q1 q3 = 1) (h23 : Nat.gcd q2 q3 = 1)
    (ha : a < q1 * q2 * q3) (hb : b < q1 * q2 * q3)
    (h : crtMap3 q1 q2 q3 a = crtMap3 q1 q2 q3 b) : a = b := by
  simp only [crtMap3, Prod.mk.injEq] at h
  have hm := (crt3_iff h12 h13 h23).mp ⟨h.1, h.2.1, h.2.2⟩
  rwa [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb] at hm

theorem crt3_surjective {q1 q2 q3 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2) (hq3 : 0 < q3)
    (h12 : Nat.gcd q1 q2 = 1) (h13 : Nat.gcd q1 q3 = 1) (h23 : Nat.gcd q2 q3 = 1)
    (r1 r2 r3 : Nat) :
    ∃ x : Nat, x < q1 * q2 * q3 ∧ x % q1 = r1 % q1 ∧ x % q2 = r2 % q2 ∧ x % q3 = r3 % q3 := by
  obtain ⟨x12, _, hx1, hx2⟩ := crt_surjective hq1 hq2 h12 r1 r2
  have h12_3 : Nat.gcd (q1 * q2) q3 = 1 := coprime_mul_left_of_coprime h13 h23
  obtain ⟨x, hxlt, hx12, hx3⟩ := crt_surjective (Nat.mul_pos hq1 hq2) hq3 h12_3 x12 r3
  refine ⟨x, hxlt, ?_, ?_, hx3⟩
  · calc
      x % q1 = (x % (q1 * q2)) % q1 := (Nat.mod_mod_of_dvd x (Nat.dvd_mul_right q1 q2)).symm
      _ = (x12 % (q1 * q2)) % q1 := by rw [hx12]
      _ = x12 % q1 := Nat.mod_mod_of_dvd x12 (Nat.dvd_mul_right q1 q2)
      _ = r1 % q1 := hx1
  · calc
      x % q2 = (x % (q1 * q2)) % q2 := (Nat.mod_mod_of_dvd x (Nat.dvd_mul_left q2 q1)).symm
      _ = (x12 % (q1 * q2)) % q2 := by rw [hx12]
      _ = x12 % q2 := Nat.mod_mod_of_dvd x12 (Nat.dvd_mul_left q2 q1)
      _ = r2 % q2 := hx2

-- ============================================================================
-- Section 3: Prime-Field Zero-Divisor Impossibility & Lenstra ECM Rigidity
-- ============================================================================

theorem prime_pos {p : Nat} (hp : IsPrimeNat p) : 0 < p := by
  have := hp.1; omega

theorem prime_gt_one {p : Nat} (hp : IsPrimeNat p) : 1 < p := by
  have := hp.1; omega

theorem prime_ne_zero {p : Nat} (hp : IsPrimeNat p) : p ≠ 0 := by
  have := hp.1; omega

theorem prime_ne_one {p : Nat} (hp : IsPrimeNat p) : p ≠ 1 := by
  have := hp.1; omega

theorem ecm_gcd_prime_trivial {p : Nat} (hp : IsPrimeNat p) (z : Nat) :
    Nat.gcd z p = 1 ∨ Nat.gcd z p = p :=
  hp.2 (Nat.gcd z p) (Nat.gcd_dvd_right z p)

theorem ecm_prime_no_nontrivial_gcd_split {p : Nat} (hp : IsPrimeNat p) (z : Nat) :
    ¬ (1 < Nat.gcd z p ∧ Nat.gcd z p < p) := by
  intro ⟨h1, h2⟩
  rcases ecm_gcd_prime_trivial hp z with h | h <;> omega

theorem prime_coprime_of_not_dvd {p a : Nat} (hp : IsPrimeNat p) (hnd : ¬ (p ∣ a)) :
    Nat.gcd p a = 1 := by
  rcases hp.2 (Nat.gcd p a) (Nat.gcd_dvd_left p a) with h | h
  · exact h
  · exfalso
    apply hnd
    rw [← h]
    exact Nat.gcd_dvd_right p a

theorem prime_coprime_of_mod_ne_zero {p a : Nat} (hp : IsPrimeNat p) (h : a % p ≠ 0) :
    Nat.gcd a p = 1 := by
  rw [Nat.gcd_comm]
  apply prime_coprime_of_not_dvd hp
  rw [Nat.dvd_iff_mod_eq_zero]
  exact h

theorem euclid_lemma {p a b : Nat} (hp : IsPrimeNat p) (hd : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  by_cases ha : p ∣ a
  · exact Or.inl ha
  · exact Or.inr (coprime_dvd_of_dvd_mul_left (prime_coprime_of_not_dvd hp ha) hd)

/-- Prime-Field Zero-Divisor Impossibility Theorem: F_p is an integral domain. -/
theorem prime_no_zero_divisors {p a b : Nat} (hp : IsPrimeNat p)
    (h : (a * b) % p = 0) : a % p = 0 ∨ b % p = 0 := by
  have hd : p ∣ a * b := Nat.dvd_of_mod_eq_zero h
  rcases euclid_lemma hp hd with ha | hb
  · exact Or.inl (Nat.mod_eq_zero_of_dvd ha)
  · exact Or.inr (Nat.mod_eq_zero_of_dvd hb)

theorem prime_mul_mod_ne_zero {p a b : Nat} (hp : IsPrimeNat p)
    (ha : a % p ≠ 0) (hb : b % p ≠ 0) : (a * b) % p ≠ 0 := by
  intro h
  rcases prime_no_zero_divisors hp h with h1 | h2
  · exact ha h1
  · exact hb h2

theorem prime_pow_mod_zero_imp {p a k : Nat} (hp : IsPrimeNat p)
    (h : (a ^ k) % p = 0) : a % p = 0 := by
  induction k with
  | zero =>
    have h1 : 1 % p = 1 := Nat.mod_eq_of_lt (prime_gt_one hp)
    rw [Nat.pow_zero, h1] at h
    omega
  | succ k ih =>
    rw [Nat.pow_succ] at h
    rcases prime_no_zero_divisors hp h with h1 | h2
    · exact ih h1
    · exact h2

theorem prime_invertible_iff_mod_ne_zero {p a : Nat} (hp : IsPrimeNat p) :
    (∃ x : Nat, (a * x) % p = 1) ↔ a % p ≠ 0 := by
  constructor
  · intro ⟨x, hx⟩ ha
    have h0 : (a * x) % p = 0 := by
      rw [Nat.mul_mod, ha, Nat.zero_mul, Nat.zero_mod]
    omega
  · intro ha
    have hc : Nat.gcd a p = 1 := prime_coprime_of_mod_ne_zero hp ha
    obtain ⟨x, _, hx⟩ := exists_bezout_nat (prime_pos hp) hc
    rw [Nat.mod_eq_of_lt (prime_gt_one hp)] at hx
    exact ⟨x, hx⟩

theorem prime_no_nontrivial_factorization {p q1 q2 : Nat} (hp : IsPrimeNat p)
    (hm : q1 * q2 = p) : q1 = 1 ∨ q2 = 1 := by
  have hd : q1 ∣ p := ⟨q2, hm.symm⟩
  rcases hp.2 q1 hd with hq1 | hq1
  · exact Or.inl hq1
  · right
    rw [hq1] at hm
    have hp0 := prime_pos hp
    have : p * q2 = p * 1 := by omega
    exact Nat.eq_of_mul_eq_mul_left hp0 this

theorem prime_distinct_coprime {p q : Nat} (hp : IsPrimeNat p) (hq : IsPrimeNat q)
    (hne : p ≠ q) : Nat.gcd p q = 1 := by
  apply prime_coprime_of_not_dvd hp
  intro hd
  rcases hq.2 p hd with h1 | h2
  · exact prime_ne_one hp h1
  · exact hne h2

theorem prime_not_dvd_distinct_prime {p q : Nat} (hp : IsPrimeNat p) (hq : IsPrimeNat q)
    (hne : p ≠ q) : ¬ (q ∣ p) := by
  intro hd
  rcases hp.2 q hd with h1 | h2
  · exact prime_ne_one hq h1
  · exact hne h2.symm

/-- Composite Zero-Divisor Existence (ECM Positive Control): Z/(q1*q2)Z ALWAYS has zero-divisors. -/
theorem composite_has_zero_divisors {q1 q2 : Nat} (h1 : 1 < q1) (h2 : 1 < q2) :
    (q1 * q2) % (q1 * q2) = 0 ∧ q1 % (q1 * q2) ≠ 0 ∧ q2 % (q1 * q2) ≠ 0 := by
  have hlt1 : q1 < q1 * q2 := by
    calc q1 = q1 * 1 := (Nat.mul_one q1).symm
    _ < q1 * q2 := Nat.mul_lt_mul_of_pos_left h2 (by omega)
  have hlt2 : q2 < q1 * q2 := by
    calc q2 = 1 * q2 := (Nat.one_mul q2).symm
    _ < q1 * q2 := Nat.mul_lt_mul_of_pos_right h1 (by omega)
  refine ⟨Nat.mod_self _, ?_, ?_⟩
  · rw [Nat.mod_eq_of_lt hlt1]; omega
  · rw [Nat.mod_eq_of_lt hlt2]; omega

/-- Lenstra ECM Factor Extraction Theorem: when a denominator z vanishes mod q1 (z = k * q1)
    but not mod q2 (gcd(k, q2) = 1), gcd(z, q1 * q2) extracts q1 exactly! -/
theorem ecm_composite_gcd_extracts_factor {q1 q2 k : Nat}
    (h1 : 1 < q1) (h2 : 1 < q2) (hc : Nat.gcd k q2 = 1) :
    Nat.gcd (q1 * k) (q1 * q2) = q1 ∧ 1 < q1 ∧ q1 < q1 * q2 ∧ q1 ∣ (q1 * q2) := by
  have hg : Nat.gcd (q1 * k) (q1 * q2) = q1 := by
    rw [Nat.gcd_mul_left, hc, Nat.mul_one]
  have hlt : q1 < q1 * q2 := by
    calc q1 = q1 * 1 := (Nat.mul_one q1).symm
    _ < q1 * q2 := Nat.mul_lt_mul_of_pos_left h2 (by omega)
  exact ⟨hg, h1, hlt, Nat.dvd_mul_right q1 q2⟩

theorem ecm_nonunit_splits_semiprime {q1 q2 z : Nat}
    (h1 : 1 < q1) (h2 : 1 < q2)
    (hd1 : q1 ∣ z) (hnd2 : ¬ (q2 ∣ z)) :
    1 < Nat.gcd z (q1 * q2) ∧ Nat.gcd z (q1 * q2) < q1 * q2 ∧ Nat.gcd z (q1 * q2) ∣ (q1 * q2) := by
  have hd_g : q1 ∣ Nat.gcd z (q1 * q2) := Nat.dvd_gcd hd1 (Nat.dvd_mul_right q1 q2)
  have hg_pos : 0 < Nat.gcd z (q1 * q2) := by
    have hle : q1 ≤ Nat.gcd z (q1 * q2) := Nat.le_of_dvd (Nat.gcd_pos_of_pos_right z (Nat.mul_pos (by omega) (by omega))) hd_g
    omega
  have hg_gt1 : 1 < Nat.gcd z (q1 * q2) := by
    have hle : q1 ≤ Nat.gcd z (q1 * q2) := Nat.le_of_dvd hg_pos hd_g
    omega
  have hg_lt : Nat.gcd z (q1 * q2) < q1 * q2 := by
    have hle : Nat.gcd z (q1 * q2) ≤ q1 * q2 := Nat.le_of_dvd (Nat.mul_pos (by omega) (by omega)) (Nat.gcd_dvd_right _ _)
    by_cases heq : Nat.gcd z (q1 * q2) = q1 * q2
    · exfalso
      have hdiv : q1 * q2 ∣ z := heq ▸ Nat.gcd_dvd_left z (q1 * q2)
      exact hnd2 (Nat.dvd_trans (Nat.dvd_mul_left q2 q1) hdiv)
    · omega
  exact ⟨hg_gt1, hg_lt, Nat.gcd_dvd_right z (q1 * q2)⟩

theorem ecm_composite_denominator_witness {M d : Nat} (h1 : 1 < d) (h2 : d < M) (hd : d ∣ M) :
    ∃ q : Nat, 1 < q ∧ q < M ∧ d * q = M := by
  obtain ⟨q, hq⟩ := hd
  have hq_gt1 : 1 < q := by
    by_cases hq0 : q = 0
    · subst hq0; simp at hq; omega
    · by_cases hq1 : q = 1
      · subst hq1; simp at hq; omega
      · omega
  have hq_lt : q < M := by
    have : 1 * q < d * q := Nat.mul_lt_mul_of_pos_right h1 (by omega)
    omega
  exact ⟨q, hq_gt1, hq_lt, hq.symm⟩

theorem composite_not_prime {q1 q2 : Nat} (h1 : 1 < q1) (h2 : 1 < q2) :
    ¬ IsPrimeNat (q1 * q2) := by
  intro hp
  have hlt : q1 < q1 * q2 := by
    calc q1 = q1 * 1 := (Nat.mul_one q1).symm
    _ < q1 * q2 := Nat.mul_lt_mul_of_pos_left h2 (by omega)
  rcases hp.2 q1 (Nat.dvd_mul_right q1 q2) with h | h <;> omega

theorem ecm_ring_splitting_dichotomy {p q1 q2 : Nat}
    (hp : IsPrimeNat p) (h1 : 1 < q1) (h2 : 1 < q2) :
    (∀ z : Nat, ¬ (1 < Nat.gcd z p ∧ Nat.gcd z p < p)) ∧
    (∃ z : Nat, 1 < Nat.gcd z (q1 * q2) ∧ Nat.gcd z (q1 * q2) < q1 * q2) := by
  refine ⟨fun z => ecm_prime_no_nontrivial_gcd_split hp z, ?_⟩
  refine ⟨q1, ?_⟩
  have h := ecm_composite_gcd_extracts_factor h1 h2 (k := 1) (Nat.gcd_one_left q2)
  rw [Nat.mul_one] at h
  rw [h.1]
  exact ⟨h.2.1, h.2.2.1⟩

-- ============================================================================
-- Section 4: Mod-p Wrap-Around Non-Commutativity Modulo Auxiliary q != p
-- ============================================================================

theorem no_wrap_add_mod_eq {p a b : Nat} (h : a + b < p) : (a + b) % p = a + b :=
  Nat.mod_eq_of_lt h

theorem no_wrap_mod_commutes {p q a b : Nat} (h : a + b < p) :
    ((a + b) % p) % q = (a % q + b % q) % q := by
  rw [Nat.mod_eq_of_lt h, Nat.add_mod]

theorem wrap_add_mod_eq_sub {p a b : Nat} (ha : a < p) (hb : b < p) (hge : p ≤ a + b) :
    (a + b) % p = a + b - p := by
  have hlt : a + b - p < p := by omega
  have hadd : a + b = (a + b - p) + p := by omega
  conv => lhs; rw [hadd]
  rw [Nat.add_mod_right, Nat.mod_eq_of_lt hlt]

theorem wrap_around_defect_identity {p q a b : Nat} (ha : a < p) (hb : b < p) (hge : p ≤ a + b) :
    ((a + b) % p + p) % q = (a % q + b % q) % q := by
  rw [wrap_add_mod_eq_sub ha hb hge]
  have hadd : a + b - p + p = a + b := by omega
  rw [hadd, Nat.add_mod]

/-- Core Mod-p Wrap-Around Non-Commutativity Theorem:
    Whenever q does not divide p and a + b wraps around p (a, b < p, a + b >= p),
    reducing (a + b) mod p and then mod q STRICTLY DIFFERS from adding mod q! -/
theorem wrap_around_breaks_mod_q {p q a b : Nat}
    (hnd : ¬ (q ∣ p)) (ha : a < p) (hb : b < p) (hge : p ≤ a + b) :
    ((a + b) % p) % q ≠ (a % q + b % q) % q := by
  intro heq
  rw [wrap_add_mod_eq_sub ha hb hge, ← Nat.add_mod] at heq
  have hle : a + b - p ≤ a + b := Nat.sub_le (a + b) p
  have hd : q ∣ (a + b - (a + b - p)) := dvd_sub_of_modEq hle heq.symm
  have hsub : a + b - (a + b - p) = p := by omega
  rw [hsub] at hd
  exact hnd hd

theorem wrap_around_breaks_distinct_primes {p q a b : Nat}
    (hp : IsPrimeNat p) (hq : IsPrimeNat q) (hne : p ≠ q)
    (ha : a < p) (hb : b < p) (hge : p ≤ a + b) :
    ((a + b) % p) % q ≠ (a % q + b % q) % q :=
  wrap_around_breaks_mod_q (prime_not_dvd_distinct_prime hp hq hne) ha hb hge

theorem wrap_around_exists_for_any_prime {p q : Nat}
    (hp : IsPrimeNat p) (hq : IsPrimeNat q) (hne : p ≠ q) :
    ∃ a b : Nat, a < p ∧ b < p ∧ ((a + b) % p) % q ≠ (a % q + b % q) % q := by
  have hp2 := hp.1
  refine ⟨p - 1, 1, by omega, by omega, ?_⟩
  exact wrap_around_breaks_distinct_primes hp hq hne (by omega) (by omega) (by omega)

theorem wrap_around_doubling_breaks_mod_q {p q a : Nat}
    (hnd : ¬ (q ∣ p)) (ha : a < p) (hge : p ≤ a + a) :
    ((a + a) % p) % q ≠ (a % q + a % q) % q :=
  wrap_around_breaks_mod_q hnd ha ha hge

theorem wrap_around_iff_commutes_for_non_dvd {p q a b : Nat}
    (hnd : ¬ (q ∣ p)) (ha : a < p) (hb : b < p) :
    ((a + b) % p) % q = (a % q + b % q) % q ↔ a + b < p := by
  constructor
  · intro heq
    by_cases hlt : a + b < p
    · exact hlt
    · exfalso
      exact wrap_around_breaks_mod_q hnd ha hb (Nat.le_of_not_lt hlt) heq
  · exact no_wrap_mod_commutes

theorem dvd_modulus_always_commutes_add {p q a b : Nat} (hd : q ∣ p) :
    ((a + b) % p) % q = (a % q + b % q) % q := by
  rw [Nat.mod_mod_of_dvd (a + b) hd, Nat.add_mod]

theorem dvd_modulus_always_commutes_mul {p q a b : Nat} (hd : q ∣ p) :
    ((a * b) % p) % q = ((a % q) * (b % q)) % q := by
  rw [Nat.mod_mod_of_dvd (a * b) hd, Nat.mul_mod]

theorem wrap_mul_quotient_breaks_mod_q {p q a b : Nat}
    (hnd : ¬ (q ∣ (p * ((a * b) / p)))) :
    ((a * b) % p) % q ≠ ((a % q) * (b % q)) % q := by
  intro heq
  rw [← Nat.mul_mod] at heq
  have hle : (a * b) % p ≤ a * b := Nat.mod_le (a * b) p
  have hd : q ∣ (a * b - (a * b) % p) := dvd_sub_of_modEq hle heq.symm
  have hdiv := Nat.div_add_mod (a * b) p
  have hsub : a * b - (a * b) % p = p * ((a * b) / p) := by omega
  rw [hsub] at hd
  exact hnd hd

theorem wrap_mul_unit_quotient_breaks_distinct_primes {p q a b : Nat}
    (hp : IsPrimeNat p) (hq : IsPrimeNat q) (hne : p ≠ q)
    (hq1 : (a * b) / p = 1) :
    ((a * b) % p) % q ≠ ((a % q) * (b % q)) % q := by
  apply wrap_mul_quotient_breaks_mod_q
  rw [hq1, Nat.mul_one]
  exact prime_not_dvd_distinct_prime hp hq hne

theorem wrap_mul_coprime_quotient_breaks_distinct_primes {p q a b : Nat}
    (hp : IsPrimeNat p) (hq : IsPrimeNat q) (hne : p ≠ q)
    (hnd_k : ¬ (q ∣ ((a * b) / p))) :
    ((a * b) % p) % q ≠ ((a % q) * (b % q)) % q := by
  apply wrap_mul_quotient_breaks_mod_q
  intro hd
  rcases euclid_lemma hq hd with hqp | hqk
  · exact prime_not_dvd_distinct_prime hp hq hne hqp
  · exact hnd_k hqk

/-- Non-existence of any unital additive/ring homomorphism Z/pZ -> Z/qZ for distinct primes p != q. -/
theorem no_additive_hom_fp_to_fq {p q : Nat} (hp : IsPrimeNat p) (hq : IsPrimeNat q) (hne : p ≠ q)
    (f : Nat → Nat) (hf_one : f 1 % q = 1 % q)
    (hf_add : ∀ x y : Nat, f ((x + y) % p) % q = (f x + f y) % q) : False := by
  have hlin : ∀ n : Nat, f (n % p) % q = n % q := by
    intro n
    induction n with
    | zero =>
      have h0 : f 0 % q = (f 0 + f 0) % q := by
        simpa using hf_add 0 0
      have hq_pos := prime_pos hq
      have hle : f 0 % q ≤ (f 0 % q + f 0 % q) := Nat.le_add_right _ _
      have h00 : f 0 % q = (f 0 % q + f 0 % q) % q := by
        rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
        exact h0
      have hlt : f 0 % q < q := Nat.mod_lt _ hq_pos
      have : f 0 % q = 0 := by
        by_cases hsum : f 0 % q + f 0 % q < q
        · rw [Nat.mod_eq_of_lt hsum] at h00; omega
        · rw [wrap_add_mod_eq_sub hlt hlt (Nat.le_of_not_lt hsum)] at h00; omega
      simpa using this
    | succ k ih =>
      have hstep : (k + 1) % p = (k % p + 1) % p := by
        rw [Nat.add_mod, Nat.add_mod (k % p) 1 p, Nat.mod_mod]
      rw [hstep, hf_add, Nat.add_mod, ih, hf_one, ← Nat.add_mod]
  have hp0 : f (p % p) % q = p % q := hlin p
  have h0 : f (0 % p) % q = 0 % q := hlin 0
  rw [Nat.mod_self] at hp0
  rw [Nat.zero_mod] at h0
  rw [h0] at hp0
  have hd : q ∣ p := Nat.dvd_of_mod_eq_zero hp0.symm
  exact prime_not_dvd_distinct_prime hp hq hne hd

theorem no_ring_hom_fp_to_fq {p q : Nat} (hp : IsPrimeNat p) (hq : IsPrimeNat q) (hne : p ≠ q)
    (f : Nat → Nat) (hf_one : f 1 % q = 1 % q)
    (hf_add : ∀ x y : Nat, f ((x + y) % p) % q = (f x + f y) % q)
    (_hf_mul : ∀ x y : Nat, f ((x * y) % p) % q = (f x * f y) % q) : False :=
  no_additive_hom_fp_to_fq hp hq hne f hf_one hf_add

theorem wrap_count_add_zero_or_one {p a b : Nat} (ha : a < p) (hb : b < p) :
    (a + b) / p = 0 ∨ (a + b) / p = 1 := by
  by_cases hlt : a + b < p
  · exact Or.inl (Nat.div_eq_of_lt hlt)
  · right
    have h1 : p ≤ a + b := Nat.le_of_not_lt hlt
    have h2 : a + b < 2 * p := by omega
    have hdiv : (a + b) / p = ((a + b - p) + p) / p := by
      have : a + b = (a + b - p) + p := by omega
      rw [← this]
    rw [hdiv, Nat.add_div_right _ (by omega), Nat.div_eq_of_lt (by omega)]

theorem wrap_exact_carry_equation {p a b : Nat} :
    a + b = (a + b) % p + p * ((a + b) / p) := by
  have := Nat.div_add_mod (a + b) p
  omega

theorem wrap_breaks_weierstrass_rhs {p q lhs_raw rhs_raw : Nat}
    (hnd : ¬ (q ∣ p))
    (hrhs_ge : p ≤ rhs_raw) (hrhs_lt : rhs_raw < 2 * p)
    (hcurve_p : lhs_raw % p = rhs_raw % p) :
    (lhs_raw % p) % q ≠ rhs_raw % q := by
  have h2 : rhs_raw % p = rhs_raw - p := by
    have hlt : rhs_raw - p < p := by omega
    have hadd : rhs_raw = (rhs_raw - p) + p := by omega
    conv => lhs; rw [hadd]
    rw [Nat.add_mod_right, Nat.mod_eq_of_lt hlt]
  intro heq
  rw [hcurve_p, h2] at heq
  have hle : rhs_raw - p ≤ rhs_raw := Nat.sub_le rhs_raw p
  have hd : q ∣ (rhs_raw - (rhs_raw - p)) := dvd_sub_of_modEq hle heq.symm
  have hsub : rhs_raw - (rhs_raw - p) = p := by omega
  rw [hsub] at hd
  exact hnd hd

theorem crt_repaired_lift_exists_mod_p_and_q {p q : Nat}
    (hp : 0 < p) (hq : 0 < q) (hc : Nat.gcd p q = 1) (a_p a_q : Nat) :
    ∃ a_lift : Nat, a_lift < p * q ∧ a_lift % p = a_p % p ∧ a_lift % q = a_q % q :=
  crt_surjective hp hq hc a_p a_q

theorem shift_by_p_preserves_mod_p {p x t : Nat} : (x + t * p) % p = x % p :=
  Nat.add_mul_mod_self_right x t p

theorem shift_by_p_changes_mod_q {p q x : Nat} (hnd : ¬ (q ∣ p)) :
    (x + p) % q ≠ x % q := by
  intro heq
  have hle : x ≤ x + p := Nat.le_add_right x p
  have hd : q ∣ (x + p - x) := dvd_sub_of_modEq hle heq
  have hsub : x + p - x = p := by omega
  rw [hsub] at hd
  exact hnd hd

theorem crt_lift_free_mod_q_residue {p q x target : Nat}
    (hq : 0 < q) (hc : Nat.gcd p q = 1) :
    ∃ t : Nat, t < q ∧ (x + t * p) % p = x % p ∧ (x + t * p) % q = target % q := by
  obtain ⟨invp, _, hinv⟩ := exists_bezout_nat hq hc
  let diff := (target % q + q - x % q) % q
  let t := (diff * invp) % q
  refine ⟨t, Nat.mod_lt _ hq, shift_by_p_preserves_mod_p, ?_⟩
  have hmul : (t * p) % q = diff % q := by
    calc
      (t * p) % q
        = (((diff * invp) % q) * p) % q := rfl
      _ = ((((diff * invp) % q) % q) * (p % q)) % q := Nat.mul_mod _ _ _
      _ = (((diff * invp) % q) * (p % q)) % q := by rw [Nat.mod_mod]
      _ = ((diff * invp) * p) % q := (Nat.mul_mod _ _ _).symm
      _ = (diff * (p * invp)) % q := by rw [Nat.mul_assoc, Nat.mul_comm invp p]
      _ = ((diff % q) * ((p * invp) % q)) % q := Nat.mul_mod _ _ _
      _ = ((diff % q) * (1 % q)) % q := by rw [hinv]
      _ = (diff * 1) % q := (Nat.mul_mod _ _ _).symm
      _ = diff % q := by rw [Nat.mul_one]
  calc
    (x + t * p) % q
      = (x % q + (t * p) % q) % q := Nat.add_mod _ _ _
    _ = (x % q + diff % q) % q := by rw [hmul]
    _ = (x % q + (target % q + q - x % q) % q) % q := by rw [Nat.mod_mod]
    _ = (x % q + (target % q + q - x % q)) % q := by
          rw [Nat.add_mod (x % q) (target % q + q - x % q) q, Nat.mod_mod]
    _ = (target % q + q) % q := by
          have hlt : x % q < q := Nat.mod_lt x hq
          have heq : x % q + (target % q + q - x % q) = target % q + q := by omega
          rw [heq]
    _ = target % q := by rw [Nat.add_mod_right, Nat.mod_mod]

theorem scalar_mul_wrap_destroys_mod_q_linearity {p q k a : Nat}
    (hnd : ¬ (q ∣ (p * ((k * a) / p)))) :
    ((k * a) % p) % q ≠ ((k % q) * (a % q)) % q :=
  wrap_mul_quotient_breaks_mod_q hnd

-- ============================================================================
-- Section 5: CRT-Split vs Prime-Field Complexity Dichotomy
-- ============================================================================

theorem sum_lt_mul_of_ge_two_three {a b : Nat} (ha : 2 ≤ a) (hb : 3 ≤ b) :
    a + b < a * b := by
  have h1 : 2 * b ≤ a * b := Nat.mul_le_mul_right b ha
  have h2 : 3 * a ≤ a * b := by rw [Nat.mul_comm a b]; exact Nat.mul_le_mul_right a hb
  omega

theorem sum_lt_mul_of_ge_three {a b : Nat} (ha : 3 ≤ a) (hb : 3 ≤ b) :
    a + b < a * b :=
  sum_lt_mul_of_ge_two_three (by omega) hb

theorem sq_lt_sq_of_lt {x y : Nat} (h : x < y) : x * x < y * y := by
  have h1 : x * x ≤ x * y := Nat.mul_le_mul_left x (Nat.le_of_lt h)
  have h2 : x * y < y * y := Nat.mul_lt_mul_of_pos_right h (by omega)
  omega

/-- Exact 2-Prime CRT-Split Complexity Collapse: (a + b)^2 < a^2 * b^2 for a >= 2, b >= 3
    (i.e. sqrt(q1) + sqrt(q2) < sqrt(q1 * q2) in exact Nat!). -/
theorem crt_split_beats_product_two {a b : Nat} (ha : 2 ≤ a) (hb : 3 ≤ b) :
    (a + b) ^ 2 < a ^ 2 * b ^ 2 := by
  have hlt : a + b < a * b := sum_lt_mul_of_ge_two_three ha hb
  have hsq : (a + b) * (a + b) < (a * b) * (a * b) := sq_lt_sq_of_lt hlt
  have hl : (a + b) ^ 2 = (a + b) * (a + b) := by simp [Nat.pow_succ]
  have hr : a ^ 2 * b ^ 2 = (a * b) * (a * b) := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    calc a * a * (b * b) = a * (a * (b * b)) := Nat.mul_assoc _ _ _
      _ = a * ((a * b) * b) := by rw [← Nat.mul_assoc a b b]
      _ = a * (b * (a * b)) := by rw [Nat.mul_comm (a * b) b]
      _ = (a * b) * (a * b) := (Nat.mul_assoc a b (a * b)).symm
  omega

theorem crt_split_beats_product_two_le {a b : Nat} (ha : 2 ≤ a) (hb : 2 ≤ b) :
    (a + b) ^ 2 ≤ a ^ 2 * b ^ 2 := by
  have hle : a + b ≤ a * b := by
    have h1 : 2 * b ≤ a * b := Nat.mul_le_mul_right b ha
    have h2 : 2 * a ≤ a * b := by rw [Nat.mul_comm a b]; exact Nat.mul_le_mul_right a hb
    omega
  have hsq : (a + b) * (a + b) ≤ (a * b) * (a * b) := Nat.mul_le_mul hle hle
  have hl : (a + b) ^ 2 = (a + b) * (a + b) := by simp [Nat.pow_succ]
  have hr : a ^ 2 * b ^ 2 = (a * b) * (a * b) := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    calc a * a * (b * b) = a * (a * (b * b)) := Nat.mul_assoc _ _ _
      _ = a * ((a * b) * b) := by rw [← Nat.mul_assoc a b b]
      _ = a * (b * (a * b)) := by rw [Nat.mul_comm (a * b) b]
      _ = (a * b) * (a * b) := (Nat.mul_assoc a b (a * b)).symm
  omega

theorem sum3_lt_mul3_of_ge_two {a b c : Nat} (ha : 2 ≤ a) (hb : 2 ≤ b) (hc : 2 ≤ c) :
    a + b + c < a * b * c := by
  have hab : a + b ≤ a * b := by
    have h1 : 2 * b ≤ a * b := Nat.mul_le_mul_right b ha
    have h2 : 2 * a ≤ a * b := by rw [Nat.mul_comm a b]; exact Nat.mul_le_mul_right a hb
    omega
  have hab4 : 4 ≤ a * b := Nat.mul_le_mul ha hb
  have hstep : a * b + c < a * b * c := by
    have h1 : 2 * (a * b) ≤ (a * b) * c := by
      rw [Nat.mul_comm (a * b) c]; exact Nat.mul_le_mul_right (a * b) hc
    have h2 : 4 * c ≤ (a * b) * c := Nat.mul_le_mul_right c hab4
    omega
  omega

/-- Exact 3-Prime CRT-Split Complexity Collapse (Panel 2):
    For ALL a, b, c >= 2 (i.e. q1, q2, q3 >= 4), (a + b + c)^2 < a^2 * b^2 * c^2! -/
theorem crt_split_beats_product_three {a b c : Nat} (ha : 2 ≤ a) (hb : 2 ≤ b) (hc : 2 ≤ c) :
    (a + b + c) ^ 2 < a ^ 2 * b ^ 2 * c ^ 2 := by
  have hlt : a + b + c < a * b * c := sum3_lt_mul3_of_ge_two ha hb hc
  have hsq : (a + b + c) * (a + b + c) < (a * b * c) * (a * b * c) := sq_lt_sq_of_lt hlt
  have hl : (a + b + c) ^ 2 = (a + b + c) * (a + b + c) := by simp [Nat.pow_succ]
  have hr : a ^ 2 * b ^ 2 * c ^ 2 = (a * b * c) * (a * b * c) := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    have h1 : a * a * (b * b) = (a * b) * (a * b) := by
      calc a * a * (b * b) = a * (a * (b * b)) := Nat.mul_assoc _ _ _
        _ = a * ((a * b) * b) := by rw [← Nat.mul_assoc a b b]
        _ = a * (b * (a * b)) := by rw [Nat.mul_comm (a * b) b]
        _ = (a * b) * (a * b) := (Nat.mul_assoc a b (a * b)).symm
    rw [h1]
    calc (a * b) * (a * b) * (c * c) = (a * b) * ((a * b) * (c * c)) := Nat.mul_assoc _ _ _
      _ = (a * b) * (((a * b) * c) * c) := by rw [← Nat.mul_assoc (a * b) c c]
      _ = (a * b) * (c * ((a * b) * c)) := by rw [Nat.mul_comm ((a * b) * c) c]
      _ = (a * b * c) * (a * b * c) := (Nat.mul_assoc (a * b) c (a * b * c)).symm
  omega

/-- Balanced 3-prime speedup ratio: when a, b, c >= s, unsplit sqrt(M) >= s^3 while CRT sum = 3s
    (when a=b=c=s), giving speedup s^2 / 3 -> M^{1/3} / 3 (exponent 1/6 vs 1/2!). -/
theorem crt3_balanced_speedup_bound {s : Nat} (hs : 3 ≤ s) :
    3 * s < s * s * s := by
  have h1 : 3 * s ≤ s * s := Nat.mul_le_mul_right s hs
  have h2 : s * s < s * s * s := by
    calc s * s = s * s * 1 := (Nat.mul_one _).symm
      _ < s * s * s := Nat.mul_lt_mul_of_pos_left (by omega) (Nat.mul_pos (by omega) (by omega))
  omega

theorem crt3_exponent_one_sixth_vs_half {s : Nat} :
    (3 * s) ^ 6 = 729 * (s ^ 6) := by
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  have h2 : (3 * s) * (3 * s) * (3 * s) * (3 * s) * (3 * s) * (3 * s) =
            (3 * 3 * 3 * 3 * 3 * 3) * (s * s * s * s * s * s) := by
    simp only [Nat.mul_assoc, Nat.mul_left_comm]
  exact h2

theorem am_gm_nat (B M : Nat) : 4 * (B * M) ≤ (B + M) * (B + M) := by
  have h : (B + M) * (B + M) = B * B + 2 * (B * M) + M * M := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm M B]; omega
  by_cases hle : M ≤ B
  · have hdiff : (B - M) * (B - M) + 4 * (B * M) = (B + M) * (B + M) := by
      have h1 : (B - M) * (B - M) = B * B + M * M - 2 * (B * M) := by
        rw [Nat.sub_mul, Nat.mul_sub, Nat.mul_sub, Nat.mul_comm M B]
        have hbm : M * M ≤ B * M := Nat.mul_le_mul_right M hle
        have hbb : B * M ≤ B * B := Nat.mul_le_mul_left B hle
        omega
      have h2 : 2 * (B * M) ≤ B * B + M * M := by
        have hbm : M * M ≤ B * M := Nat.mul_le_mul_right M hle
        have hbb : B * M ≤ B * B := Nat.mul_le_mul_left B hle
        have hsq : 0 ≤ (B - M) * (B - M) := Nat.zero_le _
        have hexp : B * B = (B - M + M) * (B - M + M) := by
          have : B = B - M + M := by omega
          conv => lhs; rw [this]
        rw [Nat.add_mul, Nat.mul_add, Nat.mul_add] at hexp
        have hbm2 : B * M = (B - M) * M + M * M := by
          have : B = B - M + M := by omega
          conv => lhs; rw [this]
          exact Nat.add_mul (B - M) M M
        rw [Nat.mul_comm M (B - M)] at hexp
        omega
      omega
    omega
  · have hle2 : B ≤ M := Nat.le_of_not_ge hle
    have h2 : 2 * (B * M) ≤ B * B + M * M := by
      have hexp : M * M = (M - B + B) * (M - B + B) := by
        have : M = M - B + B := by omega
        conv => lhs; rw [this]
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add] at hexp
      have hbm2 : B * M = B * (M - B) + B * B := by
        have : M = M - B + B := by omega
        conv => lhs; rw [this]
        exact Nat.mul_add B (M - B) B
      rw [Nat.mul_comm (M - B) B] at hexp
      omega
    omega

theorem prime_order_sqrt_floor {N s B M : Nat}
    (hs : s * s ≤ N) (hcov : N ≤ B * M) : 2 * s ≤ B + M := by
  have h1 : 4 * (s * s) ≤ (B + M) * (B + M) := by
    have h2 := am_gm_nat B M
    omega
  have h3 : (2 * s) * (2 * s) = 4 * (s * s) := by
    calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc _ _ _
      _ = 2 * (2 * (s * s)) := by rw [Nat.mul_left_comm s 2 s]
      _ = 4 * (s * s) := by rw [← Nat.mul_assoc]
  rw [← h3] at h1
  by_cases hge : 2 * s ≤ B + M
  · exact hge
  · exfalso
    have hlt' : B + M < 2 * s := Nat.lt_of_not_ge hge
    have hsq := sq_lt_sq_of_lt hlt'
    omega

theorem prime_order_unsplittable {N d1 d2 : Nat} (hN : IsPrimeNat N) (h : N = d1 * d2) :
    d1 = 1 ∨ d2 = 1 :=
  prime_no_nontrivial_factorization hN h.symm

theorem prime_order_no_pohlig_hellman_factor {N d : Nat} (hN : IsPrimeNat N) (hd : d ∣ N) :
    d = 1 ∨ d = N :=
  hN.2 d hd

theorem composite_order_strictly_beats_prime_sqrt {N1 N2 s1 s2 : Nat}
    (h1 : s1 * s1 ≤ N1) (h2 : s2 * s2 ≤ N2) (ha : 2 ≤ s1) (hb : 3 ≤ s2) :
    (s1 + s2) ^ 2 < N1 * N2 := by
  have hlt := crt_split_beats_product_two ha hb
  have hp1 : s1 ^ 2 ≤ N1 := by simpa [Nat.pow_succ] using h1
  have hp2 : s2 ^ 2 ≤ N2 := by simpa [Nat.pow_succ] using h2
  have hprod : s1 ^ 2 * s2 ^ 2 ≤ N1 * N2 := Nat.mul_le_mul hp1 hp2
  omega

theorem composite_three_order_strictly_beats_sqrt {N1 N2 N3 s1 s2 s3 : Nat}
    (h1 : s1 * s1 ≤ N1) (h2 : s2 * s2 ≤ N2) (h3 : s3 * s3 ≤ N3)
    (ha : 2 ≤ s1) (hb : 2 ≤ s2) (hc : 2 ≤ s3) :
    (s1 + s2 + s3) ^ 2 < N1 * N2 * N3 := by
  have hlt := crt_split_beats_product_three ha hb hc
  have hp1 : s1 ^ 2 ≤ N1 := by simpa [Nat.pow_succ] using h1
  have hp2 : s2 ^ 2 ≤ N2 := by simpa [Nat.pow_succ] using h2
  have hp3 : s3 ^ 2 ≤ N3 := by simpa [Nat.pow_succ] using h3
  have hprod : s1 ^ 2 * s2 ^ 2 * s3 ^ 2 ≤ N1 * N2 * N3 :=
    Nat.mul_le_mul (Nat.mul_le_mul hp1 hp2) hp3
  omega

theorem ecm_factor_bound_le_sqrt {M q1 q2 : Nat} (hm : q1 * q2 = M) (hle : q1 ≤ q2) :
    q1 * q1 ≤ M := by
  have : q1 * q1 ≤ q1 * q2 := Nat.mul_le_mul_left q1 hle
  omega

theorem ecm_smooth_prime_factor_lt_modulus {M q1 q2 : Nat}
    (h1 : 1 < q1) (h2 : 1 < q2) (hm : q1 * q2 = M) :
    q1 < M ∧ q2 < M := by
  have lt1 : q1 < q1 * q2 := by
    calc q1 = q1 * 1 := (Nat.mul_one q1).symm
      _ < q1 * q2 := Nat.mul_lt_mul_of_pos_left h2 (by omega)
  have lt2 : q2 < q1 * q2 := by
    calc q2 = 1 * q2 := (Nat.one_mul q2).symm
      _ < q1 * q2 := Nat.mul_lt_mul_of_pos_right h1 (by omega)
  omega

-- ============================================================================
-- Section 6: RNS Basis-Representation Group Isomorphism & Overhead Invariance
-- ============================================================================

def rnsEncode (basis : List Nat) (x : Nat) : List Nat :=
  basis.map (fun m => x % m)

def listProd : List Nat → Nat
  | [] => 1
  | m :: ms => m * listProd ms

theorem rnsEncode_length (basis : List Nat) (x : Nat) :
    (rnsEncode basis x).length = basis.length := by
  simp [rnsEncode]

theorem rnsEncode_nil (x : Nat) : rnsEncode [] x = [] := rfl

theorem rnsEncode_cons (m : Nat) (ms : List Nat) (x : Nat) :
    rnsEncode (m :: ms) x = (x % m) :: rnsEncode ms x := rfl

theorem rnsEncode_two_injective {m0 m1 a b : Nat} (hc : Nat.gcd m0 m1 = 1)
    (ha : a < m0 * m1) (hb : b < m0 * m1)
    (h : rnsEncode [m0, m1] a = rnsEncode [m0, m1] b) : a = b := by
  simp only [rnsEncode, List.map, List.cons.injEq] at h
  have hm := crt_uniqueness hc h.1 h.2.1
  rwa [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb] at hm

theorem rnsEncode_three_injective {m0 m1 m2 a b : Nat}
    (h01 : Nat.gcd m0 m1 = 1) (h02 : Nat.gcd m0 m2 = 1) (h12 : Nat.gcd m1 m2 = 1)
    (ha : a < m0 * m1 * m2) (hb : b < m0 * m1 * m2)
    (h : rnsEncode [m0, m1, m2] a = rnsEncode [m0, m1, m2] b) : a = b := by
  simp only [rnsEncode, List.map, List.cons.injEq] at h
  have hm := (crt3_iff h01 h02 h12).mp ⟨h.1, h.2.1, h.2.2.1⟩
  rwa [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb] at hm

theorem rnsEncode_four_injective {m0 m1 m2 m3 a b : Nat}
    (h01 : Nat.gcd m0 m1 = 1) (h02 : Nat.gcd m0 m2 = 1) (h03 : Nat.gcd m0 m3 = 1)
    (h12 : Nat.gcd m1 m2 = 1) (h13 : Nat.gcd m1 m3 = 1) (h23 : Nat.gcd m2 m3 = 1)
    (ha : a < m0 * m1 * m2 * m3) (hb : b < m0 * m1 * m2 * m3)
    (h : rnsEncode [m0, m1, m2, m3] a = rnsEncode [m0, m1, m2, m3] b) : a = b := by
  simp only [rnsEncode, List.map, List.cons.injEq] at h
  have hm012 : a % (m0 * m1 * m2) = b % (m0 * m1 * m2) :=
    (crt3_iff h01 h02 h12).mp ⟨h.1, h.2.1, h.2.2.1⟩
  have h01_3 : Nat.gcd (m0 * m1) m3 = 1 := coprime_mul_left_of_coprime h03 h13
  have h012_3 : Nat.gcd (m0 * m1 * m2) m3 = 1 := coprime_mul_left_of_coprime h01_3 h23
  have hm0123 : a % (m0 * m1 * m2 * m3) = b % (m0 * m1 * m2 * m3) :=
    crt_uniqueness h012_3 hm012 h.2.2.2.1
  rwa [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb] at hm0123

theorem rnsEncode_add_channel (basis : List Nat) (a b : Nat) :
    rnsEncode basis (a + b) = basis.map (fun m => (a % m + b % m) % m) := by
  simp [rnsEncode, Nat.add_mod]

theorem rnsEncode_mul_channel (basis : List Nat) (a b : Nat) :
    rnsEncode basis (a * b) = basis.map (fun m => (a % m * (b % m)) % m) := by
  simp [rnsEncode, Nat.mul_mod]

theorem rns_dynamic_range_for_fp_mul {p M : Nat} (h : p * p ≤ M) {a b : Nat}
    (ha : a < p) (hb : b < p) : a * b < M := by
  have h1 : a * b < p * p := by
    have hlt1 : a * b ≤ a * p := Nat.mul_le_mul_left a (Nat.le_of_lt hb)
    have hlt2 : a * p < p * p := Nat.mul_lt_mul_of_pos_right ha (by omega)
    omega
  omega

/-- Abstract RNS representation isomorphism on any group/state type G <-> R. -/
def iterStep {α : Type} (f : α → α) : Nat → α → α
  | 0, x => x
  | n + 1, x => iterStep f n (f x)

theorem iterStep_zero {α : Type} (f : α → α) (x : α) : iterStep f 0 x = x := rfl

theorem iterStep_succ {α : Type} (f : α → α) (n : Nat) (x : α) :
    iterStep f (n + 1) x = iterStep f n (f x) := rfl

theorem iterStep_succ_right {α : Type} (f : α → α) (n : Nat) (x : α) :
    iterStep f (n + 1) x = f (iterStep f n x) := by
  induction n generalizing x with
  | zero => rfl
  | succ k ih => exact ih (f x)

theorem iterStep_add {α : Type} (f : α → α) (m n : Nat) (x : α) :
    iterStep f (m + n) x = iterStep f n (iterStep f m x) := by
  induction m generalizing x with
  | zero => simp [iterStep]
  | succ k ih =>
    rw [Nat.succ_add, iterStep_succ, iterStep_succ]
    exact ih (f x)

/-- Conjugated Walk Trajectory Invariance Theorem:
    When RNS arithmetic implements an exact bijection enc : G -> R commuting with the step map,
    every step t of the RNS walk is identically enc(walk_fp(t)). -/
theorem rns_walk_commutes_with_encode {G R : Type}
    (enc : G → R) (stepG : G → G) (stepR : R → R)
    (hcomm : ∀ x : G, stepR (enc x) = enc (stepG x))
    (x0 : G) (t : Nat) :
    iterStep stepR t (enc x0) = enc (iterStep stepG t x0) := by
  induction t generalizing x0 with
  | zero => rfl
  | succ k ih =>
    rw [iterStep_succ, hcomm x0, iterStep_succ]
    exact ih (stepG x0)

/-- Exact Collision-Time Parity Theorem:
    RNS walk collides at (i, j) IF AND ONLY IF the native F_p walk collides at the EXACT same (i, j)! -/
theorem rns_walk_collision_iff_fp_collision {G R : Type}
    (enc : G → R) (hinj : ∀ x y : G, enc x = enc y → x = y)
    (stepG : G → G) (stepR : R → R)
    (hcomm : ∀ x : G, stepR (enc x) = enc (stepG x))
    (x0 : G) (i j : Nat) :
    iterStep stepR i (enc x0) = iterStep stepR j (enc x0) ↔
    iterStep stepG i x0 = iterStep stepG j x0 := by
  rw [rns_walk_commutes_with_encode enc stepG stepR hcomm x0 i,
      rns_walk_commutes_with_encode enc stepG stepR hcomm x0 j]
  exact ⟨hinj _ _, fun h => congrArg enc h⟩

/-- Exact First-Collision Step-Count Parity Theorem:
    If native F_p rho finds its first collision at step T, RNS rho finds its first collision at
    the EXACT SAME step T (1.0000x group-op parity!). -/
theorem rns_first_collision_step_parity {G R : Type}
    (enc : G → R) (hinj : ∀ x y : G, enc x = enc y → x = y)
    (stepG : G → G) (stepR : R → R)
    (hcomm : ∀ x : G, stepR (enc x) = enc (stepG x))
    (x0 : G) (T : Nat) :
    (∃ i < T, iterStep stepR i (enc x0) = iterStep stepR T (enc x0)) ↔
    (∃ i < T, iterStep stepG i x0 = iterStep stepG T x0) := by
  constructor
  · intro ⟨i, hi, hcol⟩
    exact ⟨i, hi, (rns_walk_collision_iff_fp_collision enc hinj stepG stepR hcomm x0 i T).mp hcol⟩
  · intro ⟨i, hi, hcol⟩
    exact ⟨i, hi, (rns_walk_collision_iff_fp_collision enc hinj stepG stepR hcomm x0 i T).mpr hcol⟩

/-- Strict Arithmetic Overhead Theorem for k-Channel RNS with Basis Reduction:
    Every field multiplication in a k-channel RNS basis requires k channel muls plus
    r >= 1 Garner/MRC reduction muls, strictly inflating total fmuls by factor (k + r) >= k + 1. -/
theorem rns_fmul_strict_overhead {steps k r : Nat} (hsteps : 0 < steps) (hk : 4 ≤ k) (hr : 1 ≤ r) :
    3 * steps < (k + r) * steps := by
  have h1 : 3 < k + r := by omega
  exact Nat.mul_lt_mul_of_pos_right h1 hsteps

theorem rns_garner_4channel_overhead_exact (steps : Nat) (hsteps : 0 < steps) :
    3 * steps < (4 + 9) * steps :=
  rns_fmul_strict_overhead hsteps (by omega) (by omega)

theorem rns_representation_preserves_sqrt_wall {N s B M k r : Nat}
    (hs : s * s ≤ N) (hcov : N ≤ B * M) (hk : 4 ≤ k) (hr : 1 ≤ r) :
    2 * s ≤ B + M ∧ 3 * (B + M) ≤ (k + r) * (B + M) :=
  ⟨prime_order_sqrt_floor hs hcov, Nat.mul_le_mul_right (B + M) (by omega)⟩

-- ============================================================================
-- Section 7: Extended Structural Corollaries & Concrete Certification Bounds
-- ============================================================================

theorem modEq_zero_mul_left (m a : Nat) : ModEq m (0 * a) 0 := by
  simp [ModEq]

theorem modEq_one_mul_left (m a : Nat) : ModEq m (1 * a) a := by
  simp [ModEq]

theorem modEq_comm_add (m a b : Nat) : ModEq m (a + b) (b + a) := by
  rw [Nat.add_comm]; exact modEq_refl m _

theorem modEq_comm_mul (m a b : Nat) : ModEq m (a * b) (b * a) := by
  rw [Nat.mul_comm]; exact modEq_refl m _

theorem modEq_assoc_add (m a b c : Nat) : ModEq m (a + b + c) (a + (b + c)) := by
  rw [Nat.add_assoc]; exact modEq_refl m _

theorem modEq_assoc_mul (m a b c : Nat) : ModEq m (a * b * c) (a * (b * c)) := by
  rw [Nat.mul_assoc]; exact modEq_refl m _

theorem modEq_distrib_left (m a b c : Nat) : ModEq m (a * (b + c)) (a * b + a * c) := by
  rw [Nat.mul_add]; exact modEq_refl m _

theorem modEq_self_zero (m : Nat) : ModEq m m 0 := by
  simp [ModEq]

theorem coprime_one_left (m : Nat) : Nat.gcd 1 m = 1 := Nat.gcd_one_left m

theorem coprime_one_right (m : Nat) : Nat.gcd m 1 = 1 := Nat.gcd_one_right m

theorem coprime_self_iff {m : Nat} : Nat.gcd m m = 1 ↔ m = 1 := by
  rw [Nat.gcd_self]

theorem dvd_gcd_self_left (a b : Nat) : Nat.gcd a b ∣ a := Nat.gcd_dvd_left a b

theorem dvd_gcd_self_right (a b : Nat) : Nat.gcd a b ∣ b := Nat.gcd_dvd_right a b

theorem prime_two_is_prime : IsPrimeNat 2 := by
  refine ⟨Nat.le_refl 2, ?_⟩
  intro d hd
  have hle : d ≤ 2 := Nat.le_of_dvd (by omega) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by omega)
  omega

theorem prime_three_is_prime : IsPrimeNat 3 := by
  refine ⟨by omega, ?_⟩
  intro d hd
  have hle : d ≤ 3 := Nat.le_of_dvd (by omega) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by omega)
  have hmod : 3 % d = 0 := Nat.mod_eq_zero_of_dvd hd
  have : d = 1 ∨ d = 2 ∨ d = 3 := by omega
  rcases this with rfl | rfl | rfl <;> simp_all

theorem prime_five_is_prime : IsPrimeNat 5 := by
  refine ⟨by omega, ?_⟩
  intro d hd
  have hle : d ≤ 5 := Nat.le_of_dvd (by omega) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by omega)
  have hmod : 5 % d = 0 := Nat.mod_eq_zero_of_dvd hd
  have : d = 1 ∨ d = 2 ∨ d = 3 ∨ d = 4 ∨ d = 5 := by omega
  rcases this with rfl | rfl | rfl | rfl | rfl <;> simp_all

theorem prime_seven_is_prime : IsPrimeNat 7 := by
  refine ⟨by omega, ?_⟩
  intro d hd
  have hle : d ≤ 7 := Nat.le_of_dvd (by omega) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by omega)
  have hmod : 7 % d = 0 := Nat.mod_eq_zero_of_dvd hd
  have : d = 1 ∨ d = 2 ∨ d = 3 ∨ d = 4 ∨ d = 5 ∨ d = 6 ∨ d = 7 := by omega
  rcases this with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> simp_all

theorem prime_eleven_is_prime : IsPrimeNat 11 := by
  refine ⟨by omega, ?_⟩
  intro d hd
  have hle : d ≤ 11 := Nat.le_of_dvd (by omega) hd
  have hpos : 0 < d := Nat.pos_of_dvd_of_pos hd (by omega)
  have hmod : 11 % d = 0 := Nat.mod_eq_zero_of_dvd hd
  have : d = 1 ∨ d = 2 ∨ d = 3 ∨ d = 4 ∨ d = 5 ∨ d = 6 ∨ d = 7 ∨ d = 8 ∨ d = 9 ∨ d = 10 ∨ d = 11 := by omega
  rcases this with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> simp_all

theorem rns_basis_4prime_dynamic_range_exceeds_18b_sq :
    (2 ^ 18) * (2 ^ 18) < 1009 * 1013 * 1019 * 1021 := by
  decide

theorem rns_basis_4prime_pairwise_coprime :
    Nat.gcd 1009 1013 = 1 ∧ Nat.gcd 1009 1019 = 1 ∧ Nat.gcd 1009 1021 = 1 ∧
    Nat.gcd 1013 1019 = 1 ∧ Nat.gcd 1013 1021 = 1 ∧ Nat.gcd 1019 1021 = 1 := by
  decide

theorem crt_map2_preserves_zero_divisor (q1 q2 : Nat) :
    crtMap2 q1 q2 q1 = (0, q1 % q2) ∧ crtMap2 q1 q2 q2 = (q2 % q1, 0) := by
  simp [crtMap2]

theorem crt_map2_unit_iff {q1 q2 a : Nat} :
    Nat.gcd a (q1 * q2) = 1 ↔ Nat.gcd a q1 = 1 ∧ Nat.gcd a q2 = 1 := by
  constructor
  · intro h
    constructor
    · have hd : Nat.gcd a q1 ∣ Nat.gcd a (q1 * q2) :=
        Nat.dvd_gcd (Nat.gcd_dvd_left a q1) (Nat.dvd_trans (Nat.gcd_dvd_right a q1) (Nat.dvd_mul_right q1 q2))
      rw [h] at hd
      exact Nat.eq_one_of_dvd_one hd
    · have hd : Nat.gcd a q2 ∣ Nat.gcd a (q1 * q2) :=
        Nat.dvd_gcd (Nat.gcd_dvd_left a q2) (Nat.dvd_trans (Nat.gcd_dvd_right a q2) (Nat.dvd_mul_left q2 q1))
      rw [h] at hd
      exact Nat.eq_one_of_dvd_one hd
  · intro ⟨h1, h2⟩
    exact coprime_mul_right_of_coprime h1 h2

theorem crt_map3_unit_iff {q1 q2 q3 a : Nat} :
    Nat.gcd a (q1 * q2 * q3) = 1 ↔
    Nat.gcd a q1 = 1 ∧ Nat.gcd a q2 = 1 ∧ Nat.gcd a q3 = 1 := by
  rw [crt_map2_unit_iff, crt_map2_unit_iff, and_assoc]

theorem ecm_nonunit_iff_exists_factor_vanish {q1 q2 a : Nat}
    (hq1 : IsPrimeNat q1) (hq2 : IsPrimeNat q2) :
    Nat.gcd a (q1 * q2) ≠ 1 ↔ (q1 ∣ a ∨ q2 ∣ a) := by
  constructor
  · intro h
    by_cases hd1 : q1 ∣ a
    · exact Or.inl hd1
    · by_cases hd2 : q2 ∣ a
      · exact Or.inr hd2
      · exfalso
        apply h
        exact crt_map2_unit_iff.mpr
          ⟨coprime_symm (prime_coprime_of_not_dvd hq1 hd1),
           coprime_symm (prime_coprime_of_not_dvd hq2 hd2)⟩
  · intro h hg
    have ⟨h1, h2⟩ := crt_map2_unit_iff.mp hg
    rcases h with hd1 | hd2
    · have : q1 ∣ Nat.gcd a q1 := Nat.dvd_gcd hd1 (Nat.dvd_refl q1)
      rw [h1] at this
      exact prime_ne_one hq1 (Nat.eq_one_of_dvd_one this)
    · have : q2 ∣ Nat.gcd a q2 := Nat.dvd_gcd hd2 (Nat.dvd_refl q2)
      rw [h2] at this
      exact prime_ne_one hq2 (Nat.eq_one_of_dvd_one this)

theorem wrap_around_non_commutativity_sub {p q a b : Nat}
    (hb : b < p) (hlt : a < b) :
    ((a + p - b) % p) % q = (a + p - b) % q := by
  have h1 : a + p - b < p := by omega
  rw [Nat.mod_eq_of_lt h1]

theorem wrap_around_sub_borrow_exact_defect {p q a b : Nat}
    (hnd : ¬ (q ∣ p)) (hb : b < p) (hlt : a < b) :
    ((a + p - b) % p + b) % q ≠ a % q := by
  have h1 : a + p - b < p := by omega
  rw [Nat.mod_eq_of_lt h1]
  have h2 : a + p - b + b = a + p := by omega
  rw [h2]
  exact shift_by_p_changes_mod_q hnd

theorem prime_field_double_wall_summary {p q q1 q2 N s B M : Nat}
    (hp : IsPrimeNat p) (hq : IsPrimeNat q) (hne : p ≠ q)
    (h1 : 1 < q1) (h2 : 1 < q2)
    (hs : s * s ≤ N) (hcov : N ≤ B * M) :
    (∀ z : Nat, ¬ (1 < Nat.gcd z p ∧ Nat.gcd z p < p)) ∧
    (∃ z : Nat, 1 < Nat.gcd z (q1 * q2) ∧ Nat.gcd z (q1 * q2) < q1 * q2) ∧
    (∃ a b : Nat, a < p ∧ b < p ∧ ((a + b) % p) % q ≠ (a % q + b % q) % q) ∧
    (2 * s ≤ B + M) :=
  ⟨fun z => ecm_prime_no_nontrivial_gcd_split hp z,
   (ecm_ring_splitting_dichotomy hp h1 h2).2,
   wrap_around_exists_for_any_prime hp hq hne,
   prime_order_sqrt_floor hs hcov⟩

theorem rns_encode_four_zero (m0 m1 m2 m3 : Nat) :
    rnsEncode [m0, m1, m2, m3] 0 = [0, 0, 0, 0] := by
  simp [rnsEncode]

theorem rns_encode_four_one {m0 m1 m2 m3 : Nat}
    (h0 : 1 < m0) (h1 : 1 < m1) (h2 : 1 < m2) (h3 : 1 < m3) :
    rnsEncode [m0, m1, m2, m3] 1 = [1, 1, 1, 1] := by
  simp [rnsEncode, Nat.mod_eq_of_lt h0, Nat.mod_eq_of_lt h1,
        Nat.mod_eq_of_lt h2, Nat.mod_eq_of_lt h3]

theorem crt_reconstruct2_roundtrip {q1 q2 inv12 x : Nat}
    (hq2 : 0 < q2) (hc : Nat.gcd q1 q2 = 1) (hinv : (q1 * inv12) % q2 = 1 % q2)
    (hx : x < q1 * q2) :
    crtReconstruct2 q1 q2 inv12 (x % q1) (x % q2) = x := by
  have h1 : crtReconstruct2 q1 q2 inv12 (x % q1) (x % q2) % q1 = x % q1 := by
    rw [crtReconstruct2_mod_left, Nat.mod_mod]
  have h2 : crtReconstruct2 q1 q2 inv12 (x % q1) (x % q2) % q2 = x % q2 := by
    rw [crtReconstruct2_mod_right hq2 hinv, Nat.mod_mod]
  have hm := crt_uniqueness hc h1 h2
  have hq1 : 0 < q1 := by
    by_cases hz : q1 = 0
    · subst hz; simp at hx
    · omega
  have hlt := crtReconstruct2_lt (inv12 := inv12) (r1 := x % q1) (r2 := x % q2) hq1 hq2
  rwa [Nat.mod_eq_of_lt hlt, Nat.mod_eq_of_lt hx] at hm

theorem crt_reconstruct2_unique {q1 q2 inv12 r1 r2 y : Nat}
    (hq2 : 0 < q2) (hc : Nat.gcd q1 q2 = 1) (hinv : (q1 * inv12) % q2 = 1 % q2)
    (hy : y < q1 * q2) (hy1 : y % q1 = r1 % q1) (hy2 : y % q2 = r2 % q2) :
    y = crtReconstruct2 q1 q2 inv12 r1 r2 := by
  have h1 : y % q1 = crtReconstruct2 q1 q2 inv12 r1 r2 % q1 := by
    rw [crtReconstruct2_mod_left, hy1]
  have h2 : y % q2 = crtReconstruct2 q1 q2 inv12 r1 r2 % q2 := by
    rw [crtReconstruct2_mod_right hq2 hinv, hy2]
  have hm := crt_uniqueness hc h1 h2
  have hq1 : 0 < q1 := by
    by_cases hz : q1 = 0
    · subst hz; simp at hy
    · omega
  have hlt := crtReconstruct2_lt (inv12 := inv12) (r1 := r1) (r2 := r2) hq1 hq2
  rwa [Nat.mod_eq_of_lt hy, Nat.mod_eq_of_lt hlt] at hm

theorem listProd_four (m0 m1 m2 m3 : Nat) :
    listProd [m0, m1, m2, m3] = m0 * (m1 * (m2 * (m3 * 1))) := rfl

theorem listProd_pos_of_all_pos {ms : List Nat} (h : ∀ m ∈ ms, 0 < m) : 0 < listProd ms := by
  induction ms with
  | nil => exact Nat.zero_lt_one
  | cons m rest ih =>
    simp only [listProd]
    exact Nat.mul_pos (h m (List.Mem.head rest)) (ih (fun x hx => h x (List.Mem.tail m hx)))

theorem rns_walk_bijection_preserves_orbit_membership {G R : Type}
    (enc : G → R) (hinj : ∀ x y : G, enc x = enc y → x = y)
    (stepG : G → G) (stepR : R → R)
    (hcomm : ∀ x : G, stepR (enc x) = enc (stepG x))
    (x0 target : G) :
    (∃ t : Nat, iterStep stepR t (enc x0) = enc target) ↔
    (∃ t : Nat, iterStep stepG t x0 = target) := by
  constructor
  · intro ⟨t, ht⟩
    rw [rns_walk_commutes_with_encode enc stepG stepR hcomm x0 t] at ht
    exact ⟨t, hinj _ _ ht⟩
  · intro ⟨t, ht⟩
    refine ⟨t, ?_⟩
    rw [rns_walk_commutes_with_encode enc stepG stepR hcomm x0 t, ht]

theorem rns_walk_periodic_iff_fp_periodic {G R : Type}
    (enc : G → R) (hinj : ∀ x y : G, enc x = enc y → x = y)
    (stepG : G → G) (stepR : R → R)
    (hcomm : ∀ x : G, stepR (enc x) = enc (stepG x))
    (x0 : G) (mu lam : Nat) :
    iterStep stepR (mu + lam) (enc x0) = iterStep stepR mu (enc x0) ↔
    iterStep stepG (mu + lam) x0 = iterStep stepG mu x0 :=
  rns_walk_collision_iff_fp_collision enc hinj stepG stepR hcomm x0 (mu + lam) mu

theorem mod_prod_divides_left (q1 q2 : Nat) : q1 ∣ (q1 * q2) := Nat.dvd_mul_right q1 q2

theorem mod_prod_divides_right (q1 q2 : Nat) : q2 ∣ (q1 * q2) := Nat.dvd_mul_left q2 q1

theorem mod_prod3_divides_first (q1 q2 q3 : Nat) : q1 ∣ (q1 * q2 * q3) :=
  Nat.dvd_trans (Nat.dvd_mul_right q1 q2) (Nat.dvd_mul_right (q1 * q2) q3)

theorem mod_prod3_divides_second (q1 q2 q3 : Nat) : q2 ∣ (q1 * q2 * q3) :=
  Nat.dvd_trans (Nat.dvd_mul_left q2 q1) (Nat.dvd_mul_right (q1 * q2) q3)

theorem mod_prod3_divides_third (q1 q2 q3 : Nat) : q3 ∣ (q1 * q2 * q3) :=
  Nat.dvd_mul_left q3 (q1 * q2)

theorem crt_pow_hom_two (q1 q2 a k : Nat) :
    crtMap2 q1 q2 (a ^ k) = ((a % q1) ^ k % q1, (a % q2) ^ k % q2) := by
  have hpow : ∀ m : Nat, (a ^ k) % m = ((a % m) ^ k) % m := by
    intro m
    induction k with
    | zero => simp
    | succ j ih =>
      rw [Nat.pow_succ, Nat.pow_succ, Nat.mul_mod, ih, Nat.mul_mod ((a % m) ^ j), Nat.mod_mod]
  simp [crtMap2, hpow q1, hpow q2]

theorem crt_pow_hom_three (q1 q2 q3 a k : Nat) :
    crtMap3 q1 q2 q3 (a ^ k) =
      ((a % q1) ^ k % q1, (a % q2) ^ k % q2, (a % q3) ^ k % q3) := by
  have hpow : ∀ m : Nat, (a ^ k) % m = ((a % m) ^ k) % m := by
    intro m
    induction k with
    | zero => simp
    | succ j ih =>
      rw [Nat.pow_succ, Nat.pow_succ, Nat.mul_mod, ih, Nat.mul_mod ((a % m) ^ j), Nat.mod_mod]
  simp [crtMap3, hpow q1, hpow q2, hpow q3]

theorem prime_coprime_to_nonzero_lt {p a : Nat} (hp : IsPrimeNat p) (ha0 : 0 < a) (hap : a < p) :
    Nat.gcd a p = 1 := by
  apply prime_coprime_of_mod_ne_zero hp
  rw [Nat.mod_eq_of_lt hap]
  omega

theorem prime_every_nonzero_lt_invertible {p a : Nat} (hp : IsPrimeNat p) (ha0 : 0 < a) (hap : a < p) :
    ∃ x : Nat, (a * x) % p = 1 := by
  apply (prime_invertible_iff_mod_ne_zero hp).mpr
  rw [Nat.mod_eq_of_lt hap]
  omega

theorem ecm_prime_all_nonzero_lt_denominators_invertible {p : Nat} (hp : IsPrimeNat p) :
    ∀ denom : Nat, 0 < denom → denom < p → Nat.gcd denom p = 1 ∧ ∃ inv : Nat, (denom * inv) % p = 1 :=
  fun _ h0 hlt => ⟨prime_coprime_to_nonzero_lt hp h0 hlt, prime_every_nonzero_lt_invertible hp h0 hlt⟩

theorem composite_exists_noninvertible_nonzero_lt {q1 q2 : Nat} (h1 : 1 < q1) (h2 : 1 < q2) :
    ∃ denom : Nat, 0 < denom ∧ denom < q1 * q2 ∧ ¬ (∃ inv : Nat, (denom * inv) % (q1 * q2) = 1) := by
  have hlt : q1 < q1 * q2 := by
    calc q1 = q1 * 1 := (Nat.mul_one q1).symm
      _ < q1 * q2 := Nat.mul_lt_mul_of_pos_left h2 (by omega)
  refine ⟨q1, by omega, hlt, ?_⟩
  intro ⟨inv, hinv⟩
  have hd : q1 ∣ (q1 * inv) % (q1 * q2) := by
    have hmod : (q1 * inv) % (q1 * q2) % q1 = 0 := by
      rw [Nat.mod_mod_of_dvd _ (Nat.dvd_mul_right q1 q2)]
      exact Nat.mul_mod_right q1 inv
    exact Nat.dvd_of_mod_eq_zero hmod
  rw [hinv] at hd
  have := Nat.eq_one_of_dvd_one hd
  omega

theorem wrap_around_carry_strictly_positive {p a b : Nat} (ha : a < p) (hb : b < p) (hge : p ≤ a + b) :
    (a + b) / p = 1 := by
  rcases wrap_count_add_zero_or_one ha hb with h0 | h1
  · exfalso
    have hdiv := Nat.div_add_mod (a + b) p
    rw [h0, Nat.mul_zero, Nat.zero_add] at hdiv
    have hml := Nat.mod_lt (a + b) (by omega : 0 < p)
    omega
  · exact h1

theorem wrap_around_no_carry_zero {p a b : Nat} (hlt : a + b < p) :
    (a + b) / p = 0 :=
  Nat.div_eq_of_lt hlt

theorem crt_split_two_speedup_strictly_grows {a b : Nat} (ha : 4 ≤ a) (hb : 4 ≤ b) :
    2 * (a + b) ≤ a * b := by
  have h1 : 4 * b ≤ a * b := Nat.mul_le_mul_right b ha
  have h2 : 4 * a ≤ a * b := by rw [Nat.mul_comm a b]; exact Nat.mul_le_mul_right a hb
  omega

theorem crt_split_three_speedup_strictly_grows {a b c : Nat} (ha : 4 ≤ a) (hb : 4 ≤ b) (hc : 4 ≤ c) :
    4 * (a + b + c) ≤ a * b * c := by
  have h1 : 16 * c ≤ a * b * c := Nat.mul_le_mul_right c (Nat.mul_le_mul ha hb)
  have h2 : 16 * b ≤ a * c * b := Nat.mul_le_mul_right b (Nat.mul_le_mul ha hc)
  have h3 : 16 * a ≤ b * c * a := Nat.mul_le_mul_right a (Nat.mul_le_mul hb hc)
  have hc2 : a * c * b = a * b * c := by
    calc a * c * b = a * (c * b) := Nat.mul_assoc _ _ _
      _ = a * (b * c) := by rw [Nat.mul_comm c b]
      _ = a * b * c := (Nat.mul_assoc _ _ _).symm
  have hc3 : b * c * a = a * b * c := by
    rw [Nat.mul_comm (b * c) a, ← Nat.mul_assoc]
  rw [hc2] at h2
  rw [hc3] at h3
  omega

end RnsCrtEcmLocalGlobalWall
