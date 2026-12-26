/-
  Wave 107A Formalization: Residue Number System (RNS), Chinese Remainder
  Theorem (CRT), Garner Mixed-Radix Reconstruction, Prime-Order Indivisibility,
  Zero Ring-Homomorphism Obstruction, Pollard-Rho Representation Invariance,
  and Concrete secp256k1 Bounds.

  Study ID: PRIME-RESIDUE-NUMBER-SYSTEM-CRT-GARNER-DECOMPOSITION-EC-WALL-20261225
  Experiment ID: EXP-PRNS-001
  Toolchain: leanprover/lean4:v4.34.1 (pure core Lean 4, no Mathlib,
  zero sorry, zero custom axioms, zero native_decide, [propext, Quot.sound] only).
-/

namespace RnsCrtGarnerDecompositionEcWall

-- ============================================================================
-- Section 1: Divisibility, Coprimality & Modular Inverse Foundations
-- ============================================================================

abbrev Coprime (m n : Nat) : Prop := Nat.gcd m n = 1

abbrev IsModInv (a inv m : Nat) : Prop := (a * inv) % m = 1 % m

theorem coprime_comm (m n : Nat) : Coprime m n ↔ Coprime n m := by
  unfold Coprime
  rw [Nat.gcd_comm]

theorem coprime_symm {m n : Nat} (h : Coprime m n) : Coprime n m :=
  (coprime_comm m n).mp h

theorem coprime_one_left (n : Nat) : Coprime 1 n := by
  unfold Coprime
  exact Nat.gcd_one_left n

theorem coprime_one_right (n : Nat) : Coprime n 1 := by
  unfold Coprime
  exact Nat.gcd_one_right n

theorem coprime_self_iff (n : Nat) : Coprime n n ↔ n = 1 := by
  unfold Coprime
  rw [Nat.gcd_self]

theorem coprime_zero_left_iff (n : Nat) : Coprime 0 n ↔ n = 1 := by
  unfold Coprime
  rw [Nat.gcd_zero_left]

theorem coprime_zero_right_iff (n : Nat) : Coprime n 0 ↔ n = 1 := by
  unfold Coprime
  rw [Nat.gcd_zero_right]

theorem dvd_of_coprime_mul_dvd_left {a b c : Nat} (hcop : Coprime a b) (hdvd : a ∣ b * c) :
    a ∣ c := by
  have h1 : a ∣ Nat.gcd (a * c) (b * c) := by
    apply Nat.dvd_gcd
    · exact Nat.dvd_mul_right a c
    · exact hdvd
  rw [Nat.gcd_mul_right, hcop, Nat.one_mul] at h1
  exact h1

theorem dvd_of_coprime_mul_dvd_right {a b c : Nat} (hcop : Coprime a c) (hdvd : a ∣ b * c) :
    a ∣ b := by
  rw [Nat.mul_comm] at hdvd
  exact dvd_of_coprime_mul_dvd_left hcop hdvd

theorem coprime_mul_right {a b c : Nat} (hab : Coprime a b) (hac : Coprime a c) :
    Coprime a (b * c) := by
  unfold Coprime
  have h1 : Nat.gcd a (b * c) ∣ a := Nat.gcd_dvd_left a (b * c)
  have h2 : Nat.gcd a (b * c) ∣ b * c := Nat.gcd_dvd_right a (b * c)
  have hcop_gb : Coprime (Nat.gcd a (b * c)) b := by
    unfold Coprime
    have hgb_a : Nat.gcd (Nat.gcd a (b * c)) b ∣ a :=
      Nat.dvd_trans (Nat.gcd_dvd_left _ _) h1
    have hgb_b : Nat.gcd (Nat.gcd a (b * c)) b ∣ b := Nat.gcd_dvd_right _ _
    have hgb_1 : Nat.gcd (Nat.gcd a (b * c)) b ∣ Nat.gcd a b := Nat.dvd_gcd hgb_a hgb_b
    rw [hab] at hgb_1
    exact Nat.dvd_one.mp hgb_1
  have hgc : Nat.gcd a (b * c) ∣ c := dvd_of_coprime_mul_dvd_left hcop_gb h2
  have hg1 : Nat.gcd a (b * c) ∣ Nat.gcd a c := Nat.dvd_gcd h1 hgc
  rw [hac] at hg1
  exact Nat.dvd_one.mp hg1

theorem coprime_mul_left {a b c : Nat} (hac : Coprime a c) (hbc : Coprime b c) :
    Coprime (a * b) c :=
  coprime_symm (coprime_mul_right (coprime_symm hac) (coprime_symm hbc))

theorem coprime_of_mul_right_left {a b c : Nat} (h : Coprime a (b * c)) : Coprime a b := by
  unfold Coprime
  have h1 : Nat.gcd a b ∣ a := Nat.gcd_dvd_left a b
  have h2 : Nat.gcd a b ∣ b * c := Nat.dvd_trans (Nat.gcd_dvd_right a b) (Nat.dvd_mul_right b c)
  have h3 : Nat.gcd a b ∣ Nat.gcd a (b * c) := Nat.dvd_gcd h1 h2
  rw [h] at h3
  exact Nat.dvd_one.mp h3

theorem coprime_of_mul_right_right {a b c : Nat} (h : Coprime a (b * c)) : Coprime a c := by
  rw [Nat.mul_comm] at h
  exact coprime_of_mul_right_left h

theorem coprime_pow_right {a b : Nat} (h : Coprime a b) : ∀ k : Nat, Coprime a (b ^ k)
  | 0 => coprime_one_right a
  | k + 1 => by
    rw [Nat.pow_succ]
    exact coprime_mul_right (coprime_pow_right h k) h

theorem coprime_pow_left {a b : Nat} (h : Coprime a b) (k : Nat) : Coprime (a ^ k) b :=
  coprime_symm (coprime_pow_right (coprime_symm h) k)

theorem mul_dvd_of_coprime_dvd_dvd {a b n : Nat} (hcop : Coprime a b)
    (ha : a ∣ n) (hb : b ∣ n) : a * b ∣ n := by
  rcases ha with ⟨k, rfl⟩
  have hbk : b ∣ k := dvd_of_coprime_mul_dvd_left (coprime_symm hcop) hb
  rcases hbk with ⟨t, rfl⟩
  exact ⟨t, by rw [Nat.mul_assoc]⟩

theorem mod_mod_of_dvd {a b x : Nat} (h : a ∣ b) : (x % b) % a = x % a := by
  rcases h with ⟨k, rfl⟩
  exact Nat.mod_mul_right_mod x a k

theorem mod_eq_mod_of_dvd {a b x y : Nat} (hdvd : a ∣ b) (hxy : x % b = y % b) :
    x % a = y % a := by
  rw [← mod_mod_of_dvd hdvd, hxy, mod_mod_of_dvd hdvd]

theorem mod_eq_iff_dvd_diff {x y m : Nat} (hxy : y ≤ x) : x % m = y % m ↔ m ∣ (x - y) := by
  constructor
  · intro h
    have h1 : x = m * (x / m) + x % m := (Nat.div_add_mod x m).symm
    have h2 : y = m * (y / m) + y % m := (Nat.div_add_mod y m).symm
    have hq : y / m ≤ x / m := Nat.div_le_div_right hxy
    refine ⟨x / m - y / m, ?_⟩
    rw [Nat.mul_sub_left_distrib]
    omega
  · intro ⟨k, hk⟩
    have hx : x = y + m * k := by omega
    rw [hx, Nat.add_mul_mod_self_left]

theorem dvd_of_mod_eq_zero {a m : Nat} (h : a % m = 0) : m ∣ a :=
  Nat.dvd_of_mod_eq_zero h

theorem mod_eq_zero_of_dvd {a m : Nat} (h : m ∣ a) : a % m = 0 :=
  Nat.mod_eq_zero_of_dvd h

theorem eq_of_mod_eq_of_lt {x y m : Nat} (hx : x < m) (hy : y < m) (h : x % m = y % m) :
    x = y := by
  rw [Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy] at h
  exact h

theorem mod_inv_one (m : Nat) : IsModInv 1 1 m := by
  unfold IsModInv
  simp

theorem mod_inv_comm {a b m : Nat} (h : IsModInv a b m) : IsModInv b a m := by
  unfold IsModInv at *
  rw [Nat.mul_comm]
  exact h

theorem mod_inv_unique {a b1 b2 m : Nat} (h1 : IsModInv a b1 m) (h2 : IsModInv a b2 m) :
    b1 % m = b2 % m := by
  calc
    b1 % m = (b1 * 1) % m := by rw [Nat.mul_one]
    _ = ((b1 % m) * (1 % m)) % m := by rw [Nat.mul_mod]
    _ = ((b1 % m) * ((a * b2) % m)) % m := by rw [h2]
    _ = (b1 * (a * b2)) % m := by rw [← Nat.mul_mod]
    _ = ((a * b1) * b2) % m := by
      congr 1
      rw [← Nat.mul_assoc, Nat.mul_comm b1 a]
    _ = (((a * b1) % m) * (b2 % m)) % m := by rw [Nat.mul_mod]
    _ = ((1 % m) * (b2 % m)) % m := by rw [h1]
    _ = (1 * b2) % m := by rw [← Nat.mul_mod]
    _ = b2 % m := by rw [Nat.one_mul]

theorem mod_inv_mul_cancel_left {a inv x y m : Nat} (hinv : IsModInv a inv m)
    (h : (a * x) % m = (a * y) % m) : x % m = y % m := by
  calc
    x % m = (1 * x) % m := by rw [Nat.one_mul]
    _ = ((1 % m) * (x % m)) % m := by rw [Nat.mul_mod]
    _ = (((a * inv) % m) * (x % m)) % m := by rw [hinv]
    _ = ((a * inv) * x) % m := by rw [← Nat.mul_mod]
    _ = (inv * (a * x)) % m := by
      congr 1
      rw [Nat.mul_comm a inv, Nat.mul_assoc]
    _ = ((inv % m) * ((a * x) % m)) % m := by rw [Nat.mul_mod]
    _ = ((inv % m) * ((a * y) % m)) % m := by rw [h]
    _ = (inv * (a * y)) % m := by rw [← Nat.mul_mod]
    _ = ((a * inv) * y) % m := by
      congr 1
      rw [Nat.mul_comm a inv, Nat.mul_assoc]
    _ = (((a * inv) % m) * (y % m)) % m := by rw [Nat.mul_mod]
    _ = ((1 % m) * (y % m)) % m := by rw [hinv]
    _ = (1 * y) % m := by rw [← Nat.mul_mod]
    _ = y % m := by rw [Nat.one_mul]

theorem mod_inv_mul_cancel_right {a inv x y m : Nat} (hinv : IsModInv a inv m)
    (h : (x * a) % m = (y * a) % m) : x % m = y % m := by
  rw [Nat.mul_comm x a, Nat.mul_comm y a] at h
  exact mod_inv_mul_cancel_left hinv h

theorem mod_inv_coprime {a inv m : Nat} (_hm : 0 < m) (hinv : IsModInv a inv m) :
    Coprime a m := by
  unfold Coprime
  have hd_a : Nat.gcd a m ∣ a := Nat.gcd_dvd_left a m
  have hd_m : Nat.gcd a m ∣ m := Nat.gcd_dvd_right a m
  have hd_ai : Nat.gcd a m ∣ a * inv := Nat.dvd_trans hd_a (Nat.dvd_mul_right a inv)
  have hmod : (a * inv) % Nat.gcd a m = 1 % Nat.gcd a m :=
    mod_eq_mod_of_dvd hd_m hinv
  rw [mod_eq_zero_of_dvd hd_ai] at hmod
  have h1dvd : Nat.gcd a m ∣ 1 := dvd_of_mod_eq_zero hmod.symm
  exact Nat.dvd_one.mp h1dvd

theorem mod_inv_mul_prod {a b ia ib m : Nat} (ha : IsModInv a ia m) (hb : IsModInv b ib m) :
    IsModInv (a * b) (ia * ib) m := by
  unfold IsModInv at *
  calc
    (a * b * (ia * ib)) % m = ((a * ia) * (b * ib)) % m := by
      congr 1
      rw [Nat.mul_assoc, ← Nat.mul_assoc b ia ib, Nat.mul_comm b ia,
          Nat.mul_assoc, ← Nat.mul_assoc]
    _ = (((a * ia) % m) * ((b * ib) % m)) % m := by rw [Nat.mul_mod]
    _ = ((1 % m) * (1 % m)) % m := by rw [ha, hb]
    _ = (1 * 1) % m := by rw [← Nat.mul_mod]
    _ = 1 % m := by rw [Nat.mul_one]

theorem mod_inv_mod_arg {a inv m : Nat} (hinv : IsModInv a inv m) :
    IsModInv (a % m) (inv % m) m := by
  unfold IsModInv at *
  rw [← Nat.mul_mod]
  exact hinv

theorem coprime_mod_left {a m : Nat} (h : Coprime a m) : Coprime (a % m) m := by
  unfold Coprime at *
  rw [← Nat.gcd_rec, Nat.gcd_comm]
  exact h

-- ============================================================================
-- Section 2: Constructive 2-Modulus CRT & Garner Mixed-Radix Reconstruction
-- ============================================================================

def crt2Forward (m1 m2 x : Nat) : Nat × Nat := (x % m1, x % m2)

def garner2Digit (m1 m2 inv r1 r2 : Nat) : Nat :=
  (((r2 % m2) + m2 - ((r1 % m1) % m2)) * inv) % m2

def garner2 (m1 m2 inv r1 r2 : Nat) : Nat :=
  (r1 % m1) + m1 * garner2Digit m1 m2 inv r1 r2

theorem garner2Digit_lt {m1 m2 inv r1 r2 : Nat} (hm2 : 0 < m2) :
    garner2Digit m1 m2 inv r1 r2 < m2 :=
  Nat.mod_lt _ hm2

theorem garner2_lt {m1 m2 inv r1 r2 : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2) :
    garner2 m1 m2 inv r1 r2 < m1 * m2 := by
  unfold garner2
  have h1 : r1 % m1 < m1 := Nat.mod_lt r1 hm1
  have h2 : garner2Digit m1 m2 inv r1 r2 < m2 := garner2Digit_lt hm2
  have h3 : garner2Digit m1 m2 inv r1 r2 + 1 ≤ m2 := h2
  have h4 : m1 * garner2Digit m1 m2 inv r1 r2 + m1 ≤ m1 * m2 := by
    calc
      m1 * garner2Digit m1 m2 inv r1 r2 + m1
          = m1 * (garner2Digit m1 m2 inv r1 r2 + 1) := by rw [Nat.mul_add, Nat.mul_one]
      _ ≤ m1 * m2 := Nat.mul_le_mul_left m1 h3
  omega

theorem garner2_mod_left (m1 m2 inv r1 r2 : Nat) :
    garner2 m1 m2 inv r1 r2 % m1 = r1 % m1 := by
  unfold garner2
  rw [Nat.add_mul_mod_self_left, Nat.mod_mod]

theorem garner2_mod_right {m1 m2 inv r1 r2 : Nat} (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) :
    garner2 m1 m2 inv r1 r2 % m2 = r2 % m2 := by
  unfold garner2 garner2Digit
  have hlt : (r1 % m1) % m2 < m2 := Nat.mod_lt _ hm2
  have hle : (r1 % m1) % m2 ≤ r2 % m2 + m2 := by omega
  have hprod :
      (m1 * ((((r2 % m2) + m2 - ((r1 % m1) % m2)) * inv) % m2)) % m2
        = ((r2 % m2) + m2 - ((r1 % m1) % m2)) % m2 := by
    calc
      (m1 * ((((r2 % m2) + m2 - ((r1 % m1) % m2)) * inv) % m2)) % m2
          = ((m1 % m2) * (((((r2 % m2) + m2 - ((r1 % m1) % m2)) * inv) % m2) % m2)) % m2 := by
            rw [Nat.mul_mod]
      _ = ((m1 % m2) * ((((r2 % m2) + m2 - ((r1 % m1) % m2)) * inv) % m2)) % m2 := by
            rw [Nat.mod_mod]
      _ = (m1 * (((r2 % m2) + m2 - ((r1 % m1) % m2)) * inv)) % m2 := by rw [← Nat.mul_mod]
      _ = ((m1 * inv) * ((r2 % m2) + m2 - ((r1 % m1) % m2))) % m2 := by
            congr 1
            rw [Nat.mul_comm (((r2 % m2) + m2 - ((r1 % m1) % m2))) inv, Nat.mul_assoc]
      _ = (((m1 * inv) % m2) * (((r2 % m2) + m2 - ((r1 % m1) % m2)) % m2)) % m2 := by
            rw [Nat.mul_mod]
      _ = ((1 % m2) * (((r2 % m2) + m2 - ((r1 % m1) % m2)) % m2)) % m2 := by rw [hinv]
      _ = (1 * ((r2 % m2) + m2 - ((r1 % m1) % m2))) % m2 := by rw [← Nat.mul_mod]
      _ = ((r2 % m2) + m2 - ((r1 % m1) % m2)) % m2 := by rw [Nat.one_mul]
  calc
    (r1 % m1 + m1 * ((((r2 % m2) + m2 - ((r1 % m1) % m2)) * inv) % m2)) % m2
        = ((r1 % m1) % m2 + (m1 * ((((r2 % m2) + m2 - ((r1 % m1) % m2)) * inv) % m2)) % m2) % m2 := by
          rw [Nat.add_mod]
    _ = ((r1 % m1) % m2 + (((r2 % m2) + m2 - ((r1 % m1) % m2)) % m2)) % m2 := by rw [hprod]
    _ = (((r1 % m1) % m2 % m2) + (((r2 % m2) + m2 - ((r1 % m1) % m2)) % m2)) % m2 := by
          rw [Nat.mod_mod]
    _ = ((r1 % m1) % m2 + ((r2 % m2) + m2 - ((r1 % m1) % m2))) % m2 := by rw [← Nat.add_mod]
    _ = (r2 % m2 + m2) % m2 := by
          congr 1
          omega
    _ = r2 % m2 := by rw [Nat.add_mod_right, Nat.mod_mod]

theorem crt2_unique {m1 m2 x y : Nat} (hcop : Coprime m1 m2)
    (hx : x < m1 * m2) (hy : y < m1 * m2)
    (h1 : x % m1 = y % m1) (h2 : x % m2 = y % m2) : x = y := by
  cases Nat.decLe y x with
  | isTrue hle =>
    have hd1 : m1 ∣ (x - y) := (mod_eq_iff_dvd_diff hle).mp h1
    have hd2 : m2 ∣ (x - y) := (mod_eq_iff_dvd_diff hle).mp h2
    have hd12 : m1 * m2 ∣ (x - y) := mul_dvd_of_coprime_dvd_dvd hcop hd1 hd2
    have hlt : x - y < m1 * m2 := by omega
    have hzero : x - y = 0 := Nat.eq_zero_of_dvd_of_lt hd12 hlt
    omega
  | isFalse hle =>
    have hle' : x ≤ y := by omega
    have hd1 : m1 ∣ (y - x) := (mod_eq_iff_dvd_diff hle').mp h1.symm
    have hd2 : m2 ∣ (y - x) := (mod_eq_iff_dvd_diff hle').mp h2.symm
    have hd12 : m1 * m2 ∣ (y - x) := mul_dvd_of_coprime_dvd_dvd hcop hd1 hd2
    have hlt : y - x < m1 * m2 := by omega
    have hzero : y - x = 0 := Nat.eq_zero_of_dvd_of_lt hd12 hlt
    omega

theorem crt2_mod_eq_of_components {m1 m2 x y : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hcop : Coprime m1 m2) (h1 : x % m1 = y % m1) (h2 : x % m2 = y % m2) :
    x % (m1 * m2) = y % (m1 * m2) := by
  have hm12 : 0 < m1 * m2 := Nat.mul_pos hm1 hm2
  apply crt2_unique hcop (Nat.mod_lt x hm12) (Nat.mod_lt y hm12)
  · rw [mod_mod_of_dvd (Nat.dvd_mul_right m1 m2), mod_mod_of_dvd (Nat.dvd_mul_right m1 m2)]
    exact h1
  · rw [mod_mod_of_dvd (Nat.dvd_mul_left m2 m1), mod_mod_of_dvd (Nat.dvd_mul_left m2 m1)]
    exact h2

theorem crt2_left_inv {m1 m2 inv x : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) (hx : x < m1 * m2) :
    garner2 m1 m2 inv (x % m1) (x % m2) = x := by
  have hcop : Coprime m1 m2 := mod_inv_coprime hm2 hinv
  apply crt2_unique hcop (garner2_lt hm1 hm2) hx
  · rw [garner2_mod_left, Nat.mod_mod]
  · rw [garner2_mod_right hm2 hinv, Nat.mod_mod]

theorem crt2_right_inv {m1 m2 inv r1 r2 : Nat} (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) (hr1 : r1 < m1) (hr2 : r2 < m2) :
    crt2Forward m1 m2 (garner2 m1 m2 inv r1 r2) = (r1, r2) := by
  unfold crt2Forward
  rw [garner2_mod_left, garner2_mod_right hm2 hinv, Nat.mod_eq_of_lt hr1, Nat.mod_eq_of_lt hr2]

theorem crt2_injective {m1 m2 x y : Nat} (hcop : Coprime m1 m2)
    (hx : x < m1 * m2) (hy : y < m1 * m2)
    (h : crt2Forward m1 m2 x = crt2Forward m1 m2 y) : x = y := by
  unfold crt2Forward at h
  have h1 : x % m1 = y % m1 := congrArg Prod.fst h
  have h2 : x % m2 = y % m2 := congrArg Prod.snd h
  exact crt2_unique hcop hx hy h1 h2

theorem crt2_surjective {m1 m2 inv r1 r2 : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) (hr1 : r1 < m1) (hr2 : r2 < m2) :
    ∃ x : Nat, x < m1 * m2 ∧ crt2Forward m1 m2 x = (r1, r2) :=
  ⟨garner2 m1 m2 inv r1 r2, garner2_lt hm1 hm2, crt2_right_inv hm2 hinv hr1 hr2⟩

theorem crt2_bijective {m1 m2 inv : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) :
    (∀ x y, x < m1 * m2 → y < m1 * m2 → crt2Forward m1 m2 x = crt2Forward m1 m2 y → x = y) ∧
    (∀ r1 r2, r1 < m1 → r2 < m2 → ∃ x, x < m1 * m2 ∧ crt2Forward m1 m2 x = (r1, r2)) :=
  ⟨fun _ _ hx hy h => crt2_injective (mod_inv_coprime hm2 hinv) hx hy h,
   fun _ _ hr1 hr2 => crt2_surjective hm1 hm2 hinv hr1 hr2⟩

theorem garner2_zero {m1 m2 inv : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) :
    garner2 m1 m2 inv 0 0 = 0 := by
  have h := crt2_left_inv hm1 hm2 hinv (Nat.mul_pos hm1 hm2)
  simpa using h

theorem garner2_one {m1 m2 inv : Nat} (hm1 : 1 < m1) (hm2 : 1 < m2)
    (hinv : IsModInv m1 inv m2) :
    garner2 m1 m2 inv 1 1 = 1 := by
  have hm1p : 0 < m1 := by omega
  have hm2p : 0 < m2 := by omega
  have h1lt : 1 < m1 * m2 := by
    have : 2 * 2 ≤ m1 * m2 := Nat.mul_le_mul hm1 hm2
    omega
  have h := crt2_left_inv hm1p hm2p hinv h1lt
  rw [Nat.mod_eq_of_lt hm1, Nat.mod_eq_of_lt hm2] at h
  exact h

theorem crt2_add (m1 m2 a b : Nat) :
    crt2Forward m1 m2 (a + b) = (((a % m1) + (b % m1)) % m1, ((a % m2) + (b % m2)) % m2) := by
  unfold crt2Forward
  rw [Nat.add_mod a b m1, Nat.add_mod a b m2]

theorem crt2_mul (m1 m2 a b : Nat) :
    crt2Forward m1 m2 (a * b) = (((a % m1) * (b % m1)) % m1, ((a % m2) * (b % m2)) % m2) := by
  unfold crt2Forward
  rw [Nat.mul_mod a b m1, Nat.mul_mod a b m2]

theorem garner2_add_hom {m1 m2 inv a b : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) :
    garner2 m1 m2 inv (((a % m1) + (b % m1)) % m1) (((a % m2) + (b % m2)) % m2)
      = (a + b) % (m1 * m2) := by
  have hm12 : 0 < m1 * m2 := Nat.mul_pos hm1 hm2
  have hcop : Coprime m1 m2 := mod_inv_coprime hm2 hinv
  apply crt2_unique hcop (garner2_lt hm1 hm2) (Nat.mod_lt _ hm12)
  · rw [garner2_mod_left, Nat.mod_mod, mod_mod_of_dvd (Nat.dvd_mul_right m1 m2), ← Nat.add_mod]
  · rw [garner2_mod_right hm2 hinv, Nat.mod_mod, mod_mod_of_dvd (Nat.dvd_mul_left m2 m1), ← Nat.add_mod]

theorem garner2_mul_hom {m1 m2 inv a b : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) :
    garner2 m1 m2 inv (((a % m1) * (b % m1)) % m1) (((a % m2) * (b % m2)) % m2)
      = (a * b) % (m1 * m2) := by
  have hm12 : 0 < m1 * m2 := Nat.mul_pos hm1 hm2
  have hcop : Coprime m1 m2 := mod_inv_coprime hm2 hinv
  apply crt2_unique hcop (garner2_lt hm1 hm2) (Nat.mod_lt _ hm12)
  · rw [garner2_mod_left, Nat.mod_mod, mod_mod_of_dvd (Nat.dvd_mul_right m1 m2), ← Nat.mul_mod]
  · rw [garner2_mod_right hm2 hinv, Nat.mod_mod, mod_mod_of_dvd (Nat.dvd_mul_left m2 m1), ← Nat.mul_mod]

theorem rns2_dynamic_range_add {p a b M : Nat} (ha : a < p) (hb : b < p) (hM : 2 * p * p < M) :
    a + b < M := by
  have hp : 1 ≤ p := by omega
  have h2p : 2 * p ≤ 2 * p * p := by
    calc
      2 * p = 2 * p * 1 := by rw [Nat.mul_one]
      _ ≤ 2 * p * p := Nat.mul_le_mul_left (2 * p) hp
  omega

theorem rns2_dynamic_range_mul {p a b M : Nat} (ha : a < p) (hb : b < p) (hM : 2 * p * p < M) :
    a * b < M := by
  have hab : a * b < p * p := by
    calc
      a * b < p * b + p := by
        have h1 : a * b ≤ (p - 1) * b := Nat.mul_le_mul_right b (by omega)
        have h2 : (p - 1) * b + b = p * b := by
          rw [← Nat.succ_mul]
          have : (p - 1).succ = p := by omega
          rw [this]
        omega
      _ ≤ p * p := by
        have : b + 1 ≤ p := hb
        calc
          p * b + p = p * (b + 1) := by rw [Nat.mul_add, Nat.mul_one]
          _ ≤ p * p := Nat.mul_le_mul_left p this
  have hpp : p * p ≤ 2 * p * p := by
    rw [Nat.mul_assoc]
    exact Nat.le_mul_of_pos_left (p * p) (by omega)
  omega

theorem rns2_add_exact_int {p m1 m2 inv a b : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) (ha : a < p) (hb : b < p) (hM : 2 * p * p < m1 * m2) :
    garner2 m1 m2 inv (((a % m1) + (b % m1)) % m1) (((a % m2) + (b % m2)) % m2) = a + b := by
  rw [garner2_add_hom hm1 hm2 hinv]
  exact Nat.mod_eq_of_lt (rns2_dynamic_range_add ha hb hM)

theorem rns2_mul_exact_int {p m1 m2 inv a b : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) (ha : a < p) (hb : b < p) (hM : 2 * p * p < m1 * m2) :
    garner2 m1 m2 inv (((a % m1) * (b % m1)) % m1) (((a % m2) * (b % m2)) % m2) = a * b := by
  rw [garner2_mul_hom hm1 hm2 hinv]
  exact Nat.mod_eq_of_lt (rns2_dynamic_range_mul ha hb hM)

theorem rns2_add_mod_p_exact {p m1 m2 inv a b : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) (ha : a < p) (hb : b < p) (hM : 2 * p * p < m1 * m2) :
    garner2 m1 m2 inv (((a % m1) + (b % m1)) % m1) (((a % m2) + (b % m2)) % m2) % p
      = (a + b) % p := by
  rw [rns2_add_exact_int hm1 hm2 hinv ha hb hM]

theorem rns2_mul_mod_p_exact {p m1 m2 inv a b : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) (ha : a < p) (hb : b < p) (hM : 2 * p * p < m1 * m2) :
    garner2 m1 m2 inv (((a % m1) * (b % m1)) % m1) (((a % m2) * (b % m2)) % m2) % p
      = (a * b) % p := by
  rw [rns2_mul_exact_int hm1 hm2 hinv ha hb hM]

theorem rns2_sq_mod_p_exact {p m1 m2 inv a : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) (ha : a < p) (hM : 2 * p * p < m1 * m2) :
    garner2 m1 m2 inv (((a % m1) * (a % m1)) % m1) (((a % m2) * (a % m2)) % m2) % p
      = (a * a) % p :=
  rns2_mul_mod_p_exact hm1 hm2 hinv ha ha hM

theorem rns2_sub_mod_p_exact {p m1 m2 inv a b : Nat} (hm1 : 0 < m1) (hm2 : 0 < m2)
    (hinv : IsModInv m1 inv m2) (ha : a < p) (hb : b < p) (hM : 2 * p * p < m1 * m2) :
    garner2 m1 m2 inv (((a % m1) + ((p - b) % m1)) % m1) (((a % m2) + ((p - b) % m2)) % m2) % p
      = (a + (p - b)) % p := by
  have hlt : a + (p - b) < m1 * m2 := by
    have hp : 1 ≤ p := by omega
    have h2p : 2 * p ≤ 2 * p * p := by
      calc
        2 * p = 2 * p * 1 := by rw [Nat.mul_one]
        _ ≤ 2 * p * p := Nat.mul_le_mul_left (2 * p) hp
    omega
  rw [garner2_add_hom hm1 hm2 hinv, Nat.mod_eq_of_lt hlt]

-- ============================================================================
-- Section 3: Constructive 3-Modulus CRT & 3-Channel RNS/Garner Reconstruction
-- ============================================================================

def crt3Forward (m1 m2 m3 x : Nat) : Nat × Nat × Nat :=
  (x % m1, x % m2, x % m3)

def garner3 (m1 m2 m3 inv12 inv12_3 r1 r2 r3 : Nat) : Nat :=
  garner2 (m1 * m2) m3 inv12_3 (garner2 m1 m2 inv12 r1 r2) r3

theorem pairwise_coprime_prod {m1 m2 m3 : Nat}
    (h13 : Coprime m1 m3) (h23 : Coprime m2 m3) : Coprime (m1 * m2) m3 :=
  coprime_mul_left h13 h23

theorem garner3_lt {m1 m2 m3 inv12 inv12_3 r1 r2 r3 : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3) :
    garner3 m1 m2 m3 inv12 inv12_3 r1 r2 r3 < m1 * m2 * m3 := by
  unfold garner3
  exact garner2_lt (Nat.mul_pos hm1 hm2) hm3

theorem garner3_mod_1 {m1 m2 m3 inv12 inv12_3 r1 r2 r3 : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) :
    garner3 m1 m2 m3 inv12 inv12_3 r1 r2 r3 % m1 = r1 % m1 := by
  unfold garner3
  calc
    garner2 (m1 * m2) m3 inv12_3 (garner2 m1 m2 inv12 r1 r2) r3 % m1
        = (garner2 (m1 * m2) m3 inv12_3 (garner2 m1 m2 inv12 r1 r2) r3 % (m1 * m2)) % m1 := by
          rw [mod_mod_of_dvd (Nat.dvd_mul_right m1 m2)]
    _ = (garner2 m1 m2 inv12 r1 r2 % (m1 * m2)) % m1 := by rw [garner2_mod_left]
    _ = garner2 m1 m2 inv12 r1 r2 % m1 := by rw [Nat.mod_eq_of_lt (garner2_lt hm1 hm2)]
    _ = r1 % m1 := garner2_mod_left m1 m2 inv12 r1 r2

theorem garner3_mod_2 {m1 m2 m3 inv12 inv12_3 r1 r2 r3 : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hinv12 : IsModInv m1 inv12 m2) :
    garner3 m1 m2 m3 inv12 inv12_3 r1 r2 r3 % m2 = r2 % m2 := by
  unfold garner3
  calc
    garner2 (m1 * m2) m3 inv12_3 (garner2 m1 m2 inv12 r1 r2) r3 % m2
        = (garner2 (m1 * m2) m3 inv12_3 (garner2 m1 m2 inv12 r1 r2) r3 % (m1 * m2)) % m2 := by
          rw [mod_mod_of_dvd (Nat.dvd_mul_left m2 m1)]
    _ = (garner2 m1 m2 inv12 r1 r2 % (m1 * m2)) % m2 := by rw [garner2_mod_left]
    _ = garner2 m1 m2 inv12 r1 r2 % m2 := by rw [Nat.mod_eq_of_lt (garner2_lt hm1 hm2)]
    _ = r2 % m2 := garner2_mod_right hm2 hinv12

theorem garner3_mod_3 {m1 m2 m3 inv12 inv12_3 r1 r2 r3 : Nat}
    (hm3 : 0 < m3) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3) :
    garner3 m1 m2 m3 inv12 inv12_3 r1 r2 r3 % m3 = r3 % m3 := by
  unfold garner3
  exact garner2_mod_right hm3 hinv12_3

theorem crt3_unique {m1 m2 m3 x y : Nat}
    (h12 : Coprime m1 m2) (h13 : Coprime m1 m3) (h23 : Coprime m2 m3)
    (hx : x < m1 * m2 * m3) (hy : y < m1 * m2 * m3)
    (hm1 : 0 < m1) (hm2 : 0 < m2)
    (h1 : x % m1 = y % m1) (h2 : x % m2 = y % m2) (h3 : x % m3 = y % m3) : x = y := by
  have h12_mod : x % (m1 * m2) = y % (m1 * m2) := crt2_mod_eq_of_components hm1 hm2 h12 h1 h2
  exact crt2_unique (pairwise_coprime_prod h13 h23) hx hy h12_mod h3

theorem crt3_left_inv {m1 m2 m3 inv12 inv12_3 x : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3)
    (hx : x < m1 * m2 * m3) :
    garner3 m1 m2 m3 inv12 inv12_3 (x % m1) (x % m2) (x % m3) = x := by
  have h12 : Coprime m1 m2 := mod_inv_coprime hm2 hinv12
  have h12_3 : Coprime (m1 * m2) m3 := mod_inv_coprime hm3 hinv12_3
  have h13 : Coprime m1 m3 := coprime_symm (coprime_of_mul_right_left (coprime_symm h12_3))
  have h23 : Coprime m2 m3 := coprime_symm (coprime_of_mul_right_right (coprime_symm h12_3))
  apply crt3_unique h12 h13 h23 (garner3_lt hm1 hm2 hm3) hx hm1 hm2
  · rw [garner3_mod_1 hm1 hm2, Nat.mod_mod]
  · rw [garner3_mod_2 hm1 hm2 hinv12, Nat.mod_mod]
  · rw [garner3_mod_3 hm3 hinv12_3, Nat.mod_mod]

theorem crt3_right_inv {m1 m2 m3 inv12 inv12_3 r1 r2 r3 : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3)
    (hr1 : r1 < m1) (hr2 : r2 < m2) (hr3 : r3 < m3) :
    crt3Forward m1 m2 m3 (garner3 m1 m2 m3 inv12 inv12_3 r1 r2 r3) = (r1, r2, r3) := by
  unfold crt3Forward
  rw [garner3_mod_1 hm1 hm2, garner3_mod_2 hm1 hm2 hinv12, garner3_mod_3 hm3 hinv12_3,
      Nat.mod_eq_of_lt hr1, Nat.mod_eq_of_lt hr2, Nat.mod_eq_of_lt hr3]

theorem crt3_injective {m1 m2 m3 x y : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2)
    (h12 : Coprime m1 m2) (h13 : Coprime m1 m3) (h23 : Coprime m2 m3)
    (hx : x < m1 * m2 * m3) (hy : y < m1 * m2 * m3)
    (h : crt3Forward m1 m2 m3 x = crt3Forward m1 m2 m3 y) : x = y := by
  unfold crt3Forward at h
  have h1 : x % m1 = y % m1 := congrArg Prod.fst h
  have h23p : (x % m2, x % m3) = (y % m2, y % m3) := congrArg Prod.snd h
  have h2 : x % m2 = y % m2 := congrArg Prod.fst h23p
  have h3 : x % m3 = y % m3 := congrArg Prod.snd h23p
  exact crt3_unique h12 h13 h23 hx hy hm1 hm2 h1 h2 h3

theorem crt3_surjective {m1 m2 m3 inv12 inv12_3 r1 r2 r3 : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3)
    (hr1 : r1 < m1) (hr2 : r2 < m2) (hr3 : r3 < m3) :
    ∃ x : Nat, x < m1 * m2 * m3 ∧ crt3Forward m1 m2 m3 x = (r1, r2, r3) :=
  ⟨garner3 m1 m2 m3 inv12 inv12_3 r1 r2 r3, garner3_lt hm1 hm2 hm3,
   crt3_right_inv hm1 hm2 hm3 hinv12 hinv12_3 hr1 hr2 hr3⟩

theorem crt3_bijective {m1 m2 m3 inv12 inv12_3 : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3) :
    (∀ x y, x < m1 * m2 * m3 → y < m1 * m2 * m3 →
      crt3Forward m1 m2 m3 x = crt3Forward m1 m2 m3 y → x = y) ∧
    (∀ r1 r2 r3, r1 < m1 → r2 < m2 → r3 < m3 →
      ∃ x, x < m1 * m2 * m3 ∧ crt3Forward m1 m2 m3 x = (r1, r2, r3)) := by
  have h12 : Coprime m1 m2 := mod_inv_coprime hm2 hinv12
  have h12_3 : Coprime (m1 * m2) m3 := mod_inv_coprime hm3 hinv12_3
  have h13 : Coprime m1 m3 := coprime_symm (coprime_of_mul_right_left (coprime_symm h12_3))
  have h23 : Coprime m2 m3 := coprime_symm (coprime_of_mul_right_right (coprime_symm h12_3))
  exact ⟨fun _ _ hx hy h => crt3_injective hm1 hm2 h12 h13 h23 hx hy h,
         fun _ _ _ hr1 hr2 hr3 => crt3_surjective hm1 hm2 hm3 hinv12 hinv12_3 hr1 hr2 hr3⟩

theorem crt3_add (m1 m2 m3 a b : Nat) :
    crt3Forward m1 m2 m3 (a + b) =
      (((a % m1) + (b % m1)) % m1, ((a % m2) + (b % m2)) % m2, ((a % m3) + (b % m3)) % m3) := by
  unfold crt3Forward
  rw [Nat.add_mod a b m1, Nat.add_mod a b m2, Nat.add_mod a b m3]

theorem crt3_mul (m1 m2 m3 a b : Nat) :
    crt3Forward m1 m2 m3 (a * b) =
      (((a % m1) * (b % m1)) % m1, ((a % m2) * (b % m2)) % m2, ((a % m3) * (b % m3)) % m3) := by
  unfold crt3Forward
  rw [Nat.mul_mod a b m1, Nat.mul_mod a b m2, Nat.mul_mod a b m3]

theorem garner3_zero {m1 m2 m3 inv12 inv12_3 : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3) :
    garner3 m1 m2 m3 inv12 inv12_3 0 0 0 = 0 := by
  have h := crt3_left_inv hm1 hm2 hm3 hinv12 hinv12_3 (Nat.mul_pos (Nat.mul_pos hm1 hm2) hm3)
  simpa using h

theorem garner3_one {m1 m2 m3 inv12 inv12_3 : Nat}
    (hm1 : 1 < m1) (hm2 : 1 < m2) (hm3 : 1 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3) :
    garner3 m1 m2 m3 inv12 inv12_3 1 1 1 = 1 := by
  have hm1p : 0 < m1 := by omega
  have hm2p : 0 < m2 := by omega
  have hm3p : 0 < m3 := by omega
  have h1lt : 1 < m1 * m2 * m3 := by
    have h12 : 2 * 2 ≤ m1 * m2 := Nat.mul_le_mul hm1 hm2
    have h123 : 4 * 2 ≤ m1 * m2 * m3 := Nat.mul_le_mul h12 hm3
    omega
  have h := crt3_left_inv hm1p hm2p hm3p hinv12 hinv12_3 h1lt
  rw [Nat.mod_eq_of_lt hm1, Nat.mod_eq_of_lt hm2, Nat.mod_eq_of_lt hm3] at h
  exact h

theorem garner3_add_hom {m1 m2 m3 inv12 inv12_3 a b : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3) :
    garner3 m1 m2 m3 inv12 inv12_3
      (((a % m1) + (b % m1)) % m1)
      (((a % m2) + (b % m2)) % m2)
      (((a % m3) + (b % m3)) % m3) = (a + b) % (m1 * m2 * m3) := by
  have h12 : Coprime m1 m2 := mod_inv_coprime hm2 hinv12
  have h12_3 : Coprime (m1 * m2) m3 := mod_inv_coprime hm3 hinv12_3
  have h13 : Coprime m1 m3 := coprime_symm (coprime_of_mul_right_left (coprime_symm h12_3))
  have h23 : Coprime m2 m3 := coprime_symm (coprime_of_mul_right_right (coprime_symm h12_3))
  have hm123 : 0 < m1 * m2 * m3 := Nat.mul_pos (Nat.mul_pos hm1 hm2) hm3
  apply crt3_unique h12 h13 h23 (garner3_lt hm1 hm2 hm3) (Nat.mod_lt _ hm123) hm1 hm2
  · rw [garner3_mod_1 hm1 hm2, Nat.mod_mod,
        mod_mod_of_dvd (Nat.dvd_trans (Nat.dvd_mul_right m1 m2) (Nat.dvd_mul_right (m1 * m2) m3)),
        ← Nat.add_mod]
  · rw [garner3_mod_2 hm1 hm2 hinv12, Nat.mod_mod,
        mod_mod_of_dvd (Nat.dvd_trans (Nat.dvd_mul_left m2 m1) (Nat.dvd_mul_right (m1 * m2) m3)),
        ← Nat.add_mod]
  · rw [garner3_mod_3 hm3 hinv12_3, Nat.mod_mod,
        mod_mod_of_dvd (Nat.dvd_mul_left m3 (m1 * m2)), ← Nat.add_mod]

theorem garner3_mul_hom {m1 m2 m3 inv12 inv12_3 a b : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3) :
    garner3 m1 m2 m3 inv12 inv12_3
      (((a % m1) * (b % m1)) % m1)
      (((a % m2) * (b % m2)) % m2)
      (((a % m3) * (b % m3)) % m3) = (a * b) % (m1 * m2 * m3) := by
  have h12 : Coprime m1 m2 := mod_inv_coprime hm2 hinv12
  have h12_3 : Coprime (m1 * m2) m3 := mod_inv_coprime hm3 hinv12_3
  have h13 : Coprime m1 m3 := coprime_symm (coprime_of_mul_right_left (coprime_symm h12_3))
  have h23 : Coprime m2 m3 := coprime_symm (coprime_of_mul_right_right (coprime_symm h12_3))
  have hm123 : 0 < m1 * m2 * m3 := Nat.mul_pos (Nat.mul_pos hm1 hm2) hm3
  apply crt3_unique h12 h13 h23 (garner3_lt hm1 hm2 hm3) (Nat.mod_lt _ hm123) hm1 hm2
  · rw [garner3_mod_1 hm1 hm2, Nat.mod_mod,
        mod_mod_of_dvd (Nat.dvd_trans (Nat.dvd_mul_right m1 m2) (Nat.dvd_mul_right (m1 * m2) m3)),
        ← Nat.mul_mod]
  · rw [garner3_mod_2 hm1 hm2 hinv12, Nat.mod_mod,
        mod_mod_of_dvd (Nat.dvd_trans (Nat.dvd_mul_left m2 m1) (Nat.dvd_mul_right (m1 * m2) m3)),
        ← Nat.mul_mod]
  · rw [garner3_mod_3 hm3 hinv12_3, Nat.mod_mod,
        mod_mod_of_dvd (Nat.dvd_mul_left m3 (m1 * m2)), ← Nat.mul_mod]

theorem rns3_add_exact_int {p m1 m2 m3 inv12 inv12_3 a b : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3)
    (ha : a < p) (hb : b < p) (hM : 2 * p * p < m1 * m2 * m3) :
    garner3 m1 m2 m3 inv12 inv12_3
      (((a % m1) + (b % m1)) % m1)
      (((a % m2) + (b % m2)) % m2)
      (((a % m3) + (b % m3)) % m3) = a + b := by
  rw [garner3_add_hom hm1 hm2 hm3 hinv12 hinv12_3]
  exact Nat.mod_eq_of_lt (rns2_dynamic_range_add ha hb hM)

theorem rns3_mul_exact_int {p m1 m2 m3 inv12 inv12_3 a b : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3)
    (ha : a < p) (hb : b < p) (hM : 2 * p * p < m1 * m2 * m3) :
    garner3 m1 m2 m3 inv12 inv12_3
      (((a % m1) * (b % m1)) % m1)
      (((a % m2) * (b % m2)) % m2)
      (((a % m3) * (b % m3)) % m3) = a * b := by
  rw [garner3_mul_hom hm1 hm2 hm3 hinv12 hinv12_3]
  exact Nat.mod_eq_of_lt (rns2_dynamic_range_mul ha hb hM)

theorem rns3_add_mod_p_exact {p m1 m2 m3 inv12 inv12_3 a b : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3)
    (ha : a < p) (hb : b < p) (hM : 2 * p * p < m1 * m2 * m3) :
    garner3 m1 m2 m3 inv12 inv12_3
      (((a % m1) + (b % m1)) % m1)
      (((a % m2) + (b % m2)) % m2)
      (((a % m3) + (b % m3)) % m3) % p = (a + b) % p := by
  rw [rns3_add_exact_int hm1 hm2 hm3 hinv12 hinv12_3 ha hb hM]

theorem rns3_mul_mod_p_exact {p m1 m2 m3 inv12 inv12_3 a b : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3)
    (ha : a < p) (hb : b < p) (hM : 2 * p * p < m1 * m2 * m3) :
    garner3 m1 m2 m3 inv12 inv12_3
      (((a % m1) * (b % m1)) % m1)
      (((a % m2) * (b % m2)) % m2)
      (((a % m3) * (b % m3)) % m3) % p = (a * b) % p := by
  rw [rns3_mul_exact_int hm1 hm2 hm3 hinv12 hinv12_3 ha hb hM]

theorem rns3_sq_mod_p_exact {p m1 m2 m3 inv12 inv12_3 a : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3)
    (ha : a < p) (hM : 2 * p * p < m1 * m2 * m3) :
    garner3 m1 m2 m3 inv12 inv12_3
      (((a % m1) * (a % m1)) % m1)
      (((a % m2) * (a % m2)) % m2)
      (((a % m3) * (a % m3)) % m3) % p = (a * a) % p :=
  rns3_mul_mod_p_exact hm1 hm2 hm3 hinv12 hinv12_3 ha ha hM

theorem rns3_sub_mod_p_exact {p m1 m2 m3 inv12 inv12_3 a b : Nat}
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3)
    (ha : a < p) (hb : b < p) (hM : 2 * p * p < m1 * m2 * m3) :
    garner3 m1 m2 m3 inv12 inv12_3
      (((a % m1) + ((p - b) % m1)) % m1)
      (((a % m2) + ((p - b) % m2)) % m2)
      (((a % m3) + ((p - b) % m3)) % m3) % p = (a + (p - b)) % p := by
  have hlt : a + (p - b) < m1 * m2 * m3 := by
    have hp : 1 ≤ p := by omega
    have h2p : 2 * p ≤ 2 * p * p := by
      calc
        2 * p = 2 * p * 1 := by rw [Nat.mul_one]
        _ ≤ 2 * p * p := Nat.mul_le_mul_left (2 * p) hp
    omega
  rw [garner3_add_hom hm1 hm2 hm3 hinv12 hinv12_3, Nat.mod_eq_of_lt hlt]

-- ============================================================================
-- Section 4: Prime-Order Indivisibility & Pohlig-Hellman Split Impossibility
-- ============================================================================

def IsPrimeNat (N : Nat) : Prop :=
  2 ≤ N ∧ ∀ d : Nat, d ∣ N → d = 1 ∨ d = N

theorem prime_ge_two {N : Nat} (hN : IsPrimeNat N) : 2 ≤ N := hN.1

theorem prime_pos {N : Nat} (hN : IsPrimeNat N) : 0 < N := by
  have := hN.1; omega

theorem prime_ne_zero {N : Nat} (hN : IsPrimeNat N) : N ≠ 0 := by
  have := hN.1; omega

theorem prime_ne_one {N : Nat} (hN : IsPrimeNat N) : N ≠ 1 := by
  have := hN.1; omega

theorem prime_not_dvd_of_lt {N d : Nat} (hN : IsPrimeNat N) (hd1 : 1 < d) (hdN : d < N) :
    ¬ (d ∣ N) := by
  intro hdvd
  rcases hN.2 d hdvd with h1 | h2
  · omega
  · omega

theorem prime_gcd_eq_one_or_self {N d : Nat} (hN : IsPrimeNat N) :
    Nat.gcd N d = 1 ∨ Nat.gcd N d = N :=
  hN.2 (Nat.gcd N d) (Nat.gcd_dvd_left N d)

theorem prime_coprime_of_not_dvd {N d : Nat} (hN : IsPrimeNat N) (hnd : ¬ (N ∣ d)) :
    Coprime N d := by
  unfold Coprime
  rcases prime_gcd_eq_one_or_self (d := d) hN with h1 | h2
  · exact h1
  · exfalso
    have hd : Nat.gcd N d ∣ d := Nat.gcd_dvd_right N d
    rw [h2] at hd
    exact hnd hd

theorem prime_coprime_of_lt {N d : Nat} (hN : IsPrimeNat N) (hd0 : 0 < d) (hdN : d < N) :
    Coprime N d := by
  apply prime_coprime_of_not_dvd hN
  intro hdvd
  have hle : N ≤ d := Nat.le_of_dvd hd0 hdvd
  omega

theorem prime_coprime_small_divisor {N d : Nat} (hN : IsPrimeNat N) (hd1 : 1 < d) (hdN : d < N) :
    Coprime N d :=
  prime_coprime_of_lt hN (by omega) hdN

theorem prime_coprime_distinct {p q : Nat} (hp : IsPrimeNat p) (hq : IsPrimeNat q)
    (hne : p ≠ q) : Coprime p q := by
  apply prime_coprime_of_not_dvd hp
  intro hdvd
  rcases hq.2 p hdvd with h1 | h2
  · exact prime_ne_one hp h1
  · exact hne h2

theorem prime_dvd_mul {p a b : Nat} (hp : IsPrimeNat p) (hdvd : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  cases Nat.decEq (a % p) 0 with
  | isTrue h0 => exact Or.inl (Nat.dvd_of_mod_eq_zero h0)
  | isFalse hne =>
    right
    have ha : ¬ (p ∣ a) := fun h => hne (Nat.mod_eq_zero_of_dvd h)
    have hcop : Coprime p a := prime_coprime_of_not_dvd hp ha
    exact dvd_of_coprime_mul_dvd_left hcop hdvd

theorem prime_no_nontrivial_factor {N a b : Nat} (hN : IsPrimeNat N)
    (hprod : a * b = N) : a = 1 ∨ b = 1 := by
  have ha : a ∣ N := ⟨b, hprod.symm⟩
  rcases hN.2 a ha with h1 | h2
  · exact Or.inl h1
  · right
    rw [h2] at hprod
    have hpos : 0 < N := prime_pos hN
    have h1 : N * b = N * 1 := by rw [hprod, Nat.mul_one]
    exact Nat.eq_of_mul_eq_mul_left hpos h1

theorem prime_no_nontrivial_crt_split {N a b : Nat} (hN : IsPrimeNat N)
    (ha : 1 < a) (hb : 1 < b) : a * b ≠ N := by
  intro hprod
  rcases prime_no_nontrivial_factor hN hprod with h1 | h2
  · omega
  · omega

/-- Constructive extended Euclidean Bezout existence on `Nat`:
    for `Coprime d N` with `N > 1`, there exists `inv < N` with `(d * inv) % N = 1 % N`. -/
def findModInvAux (d N : Nat) : Nat → Nat
  | 0 => 0
  | fuel + 1 =>
    if (d * fuel) % N = 1 % N then fuel else findModInvAux d N fuel

theorem mul_mod_injective_of_coprime {N d x y : Nat} (hcop : Coprime N d)
    (hx : x < N) (hy : y < N) (heq : (d * x) % N = (d * y) % N) : x = y := by
  cases Nat.decLe y x with
  | isTrue hle =>
    have hdvd : N ∣ d * x - d * y := (mod_eq_iff_dvd_diff (Nat.mul_le_mul_left d hle)).mp heq
    rw [← Nat.mul_sub_left_distrib] at hdvd
    have hN : N ∣ (x - y) := dvd_of_coprime_mul_dvd_left hcop hdvd
    have hzero : x - y = 0 := Nat.eq_zero_of_dvd_of_lt hN (by omega)
    omega
  | isFalse hle =>
    have hle' : x ≤ y := by omega
    have hdvd : N ∣ d * y - d * x :=
      (mod_eq_iff_dvd_diff (Nat.mul_le_mul_left d hle')).mp heq.symm
    rw [← Nat.mul_sub_left_distrib] at hdvd
    have hN : N ∣ (y - x) := dvd_of_coprime_mul_dvd_left hcop hdvd
    have hzero : y - x = 0 := Nat.eq_zero_of_dvd_of_lt hN (by omega)
    omega

/-- Constructive finite pigeonhole principle on `Fin N → Fin N`:
    an injective function `f : Nat → Nat` mapping `[0, N)` into `[0, N)` is surjective. -/
def countHits (f : Nat → Nat) (target : Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => countHits f target n + if f n = target then 1 else 0

def sumHits (f : Nat → Nat) (M : Nat) : Nat → Nat
  | 0 => 0
  | k + 1 => sumHits f M k + countHits f k M

theorem countHits_le_one_of_inj {f : Nat → Nat} {N target : Nat}
    (hinj : ∀ x y, x < N → y < N → f x = f y → x = y) :
    ∀ n ≤ N, countHits f target n ≤ 1 := by
  intro n
  induction n with
  | zero => intro _; simp [countHits]
  | succ k ih =>
    intro hle
    simp only [countHits]
    cases Nat.decEq (f k) target with
    | isTrue hfk =>
      simp only [hfk, ↓reduceIte]
      have hzero : countHits f target k = 0 := by
        clear ih
        have aux : ∀ m ≤ k, countHits f target m = 0 := by
          intro m
          induction m with
          | zero => intro _; rfl
          | succ j ihj =>
            intro hjm
            simp only [countHits]
            have hne : f j ≠ target := by
              intro hfj
              have heq : j = k := hinj j k (by omega) (by omega) (hfj.trans hfk.symm)
              omega
            simp only [hne, ↓reduceIte, Nat.add_zero]
            exact ihj (by omega)
        exact aux k (Nat.le_refl k)
      omega
    | isFalse hfk =>
      simp only [hfk, ↓reduceIte, Nat.add_zero]
      exact ih (by omega)

theorem countHits_pos_iff_exists (f : Nat → Nat) (target : Nat) :
    ∀ n, 0 < countHits f target n ↔ ∃ x < n, f x = target := by
  intro n
  induction n with
  | zero =>
    constructor
    · intro h; exact absurd h (Nat.lt_irrefl 0)
    · rintro ⟨x, hx, _⟩; exact absurd hx (Nat.not_lt_zero x)
  | succ k ih =>
    unfold countHits
    cases Nat.decEq (f k) target with
    | isTrue hfk =>
      simp only [hfk, ↓reduceIte]
      constructor
      · intro _; exact ⟨k, Nat.lt_succ_self k, hfk⟩
      · intro _; exact Nat.succ_pos _
    | isFalse hfk =>
      simp only [hfk, ↓reduceIte, Nat.add_zero]
      constructor
      · intro hpos
        rcases ih.mp hpos with ⟨x, hx, hfx⟩
        exact ⟨x, Nat.lt_succ_of_lt hx, hfx⟩
      · rintro ⟨x, hx, hfx⟩
        have hne : x ≠ k := fun h => hfk (h ▸ hfx)
        exact ih.mpr ⟨x, Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp hx) hne, hfx⟩

theorem sumHits_step (f : Nat → Nat) (M K : Nat) (hM : f M < K) :
    sumHits f (M + 1) K = sumHits f M K + 1 := by
  induction K with
  | zero => omega
  | succ k ih =>
    simp only [sumHits, countHits]
    cases Nat.decEq (f M) k with
    | isTrue hfk =>
      simp only [hfk, ↓reduceIte]
      have hno : ∀ j, j ≤ k → sumHits f (M + 1) j = sumHits f M j := by
        intro j
        induction j with
        | zero => intro _; rfl
        | succ r ihr =>
          intro hr
          simp only [sumHits, countHits]
          have hne : f M ≠ r := by omega
          simp only [hne, ↓reduceIte, Nat.add_zero]
          rw [ihr (by omega)]
      rw [hno k (Nat.le_refl k)]
      omega
    | isFalse hfk =>
      simp only [hfk, ↓reduceIte, Nat.add_zero]
      rw [ih (by omega)]
      omega

theorem sumHits_eq_self (f : Nat → Nat) (N : Nat) (hrng : ∀ x < N, f x < N) :
    ∀ m ≤ N, sumHits f m N = m := by
  intro m
  induction m with
  | zero =>
    intro _
    have h0 : ∀ K, sumHits f 0 K = 0 := by
      intro K
      induction K with
      | zero => rfl
      | succ k ih => simp [sumHits, countHits, ih]
    exact h0 N
  | succ k ih =>
    intro hle
    rw [sumHits_step f k N (hrng k (by omega)), ih (by omega)]

theorem sumHits_le_of_le_one (f : Nat → Nat) (N : Nat)
    (hle1 : ∀ t, countHits f t N ≤ 1) :
    ∀ K, sumHits f N K ≤ K := by
  intro K
  induction K with
  | zero => simp [sumHits]
  | succ k ih =>
    simp only [sumHits]
    have := hle1 k
    omega

theorem countHits_eq_one_of_sum_eq (f : Nat → Nat) (N : Nat)
    (hle1 : ∀ t, countHits f t N ≤ 1)
    (hsum : sumHits f N N = N) :
    ∀ t < N, countHits f t N = 1 := by
  have aux : ∀ K ≤ N, sumHits f N K = K → ∀ t < K, countHits f t N = 1 := by
    intro K
    induction K with
    | zero => intro _ _ t ht; omega
    | succ k ih =>
      intro hKN hsk t ht
      simp only [sumHits] at hsk
      have hle_k : sumHits f N k ≤ k := sumHits_le_of_le_one f N hle1 k
      have hle_t : countHits f k N ≤ 1 := hle1 k
      have hck : countHits f k N = 1 := by omega
      have hsk' : sumHits f N k = k := by omega
      cases Nat.decEq t k with
      | isTrue htk => subst htk; exact hck
      | isFalse htk => exact ih (by omega) hsk' t (by omega)
  exact aux N (Nat.le_refl N) hsum

theorem finite_inj_implies_surj {f : Nat → Nat} {N : Nat}
    (hrng : ∀ x < N, f x < N)
    (hinj : ∀ x y, x < N → y < N → f x = f y → x = y) :
    ∀ t < N, ∃ x < N, f x = t := by
  intro t ht
  have hle1 : ∀ u, countHits f u N ≤ 1 := fun _ => countHits_le_one_of_inj hinj N (Nat.le_refl N)
  have hsum : sumHits f N N = N := sumHits_eq_self f N hrng N (Nat.le_refl N)
  have hct : countHits f t N = 1 := countHits_eq_one_of_sum_eq f N hle1 hsum t ht
  exact (countHits_pos_iff_exists f t N).mp (by omega)

theorem mul_mod_surjective_of_coprime {N d : Nat} (hN : 0 < N) (hcop : Coprime N d) :
    ∀ k < N, ∃ x < N, (d * x) % N = k := by
  apply finite_inj_implies_surj (f := fun x => (d * x) % N) (N := N)
  · intro x _; exact Nat.mod_lt _ hN
  · intro x y hx hy heq; exact mul_mod_injective_of_coprime hcop hx hy heq

theorem mul_mod_bijective_of_coprime {N d : Nat} (hN : 0 < N) (hcop : Coprime N d) :
    (∀ x y, x < N → y < N → (d * x) % N = (d * y) % N → x = y) ∧
    (∀ k < N, ∃ x < N, (d * x) % N = k) :=
  ⟨fun _ _ hx hy h => mul_mod_injective_of_coprime hcop hx hy h,
   mul_mod_surjective_of_coprime hN hcop⟩

theorem exists_mod_inv_of_coprime {N d : Nat} (hN : 0 < N) (hcop : Coprime N d) :
    ∃ inv < N, IsModInv d inv N := by
  rcases mul_mod_surjective_of_coprime hN hcop (1 % N) (Nat.mod_lt 1 hN) with ⟨inv, hlt, heq⟩
  exact ⟨inv, hlt, heq⟩

theorem prime_mul_d_injective {N d x y : Nat} (hN : IsPrimeNat N)
    (hd1 : 1 < d) (hdN : d < N) (hx : x < N) (hy : y < N)
    (heq : (d * x) % N = (d * y) % N) : x = y :=
  mul_mod_injective_of_coprime (prime_coprime_small_divisor hN hd1 hdN) hx hy heq

theorem prime_mul_d_surjective {N d : Nat} (hN : IsPrimeNat N)
    (hd1 : 1 < d) (hdN : d < N) :
    ∀ k < N, ∃ x < N, (d * x) % N = k :=
  mul_mod_surjective_of_coprime (prime_pos hN) (prime_coprime_small_divisor hN hd1 hdN)

theorem prime_mul_d_bijective {N d : Nat} (hN : IsPrimeNat N)
    (hd1 : 1 < d) (hdN : d < N) :
    (∀ x y, x < N → y < N → (d * x) % N = (d * y) % N → x = y) ∧
    (∀ k < N, ∃ x < N, (d * x) % N = k) :=
  mul_mod_bijective_of_coprime (prime_pos hN) (prime_coprime_small_divisor hN hd1 hdN)

/-- Prime-order quotient collapse: `E(F_p) / d E(F_p) = {O}` because every residue `k < N`
    lies in the image of multiplication by `d`, leaving zero non-trivial CRT quotients. -/
theorem prime_order_quotient_trivial {N d : Nat} (hN : IsPrimeNat N)
    (hd1 : 1 < d) (hdN : d < N) (k : Nat) (hk : k < N) :
    ∃ x < N, (d * x) % N = k :=
  prime_mul_d_surjective hN hd1 hdN k hk

theorem prime_order_zero_nontrivial_quotients {N d : Nat} (hN : IsPrimeNat N)
    (hd1 : 1 < d) (hdN : d < N) :
    ¬ ∃ k < N, ∀ x < N, (d * x) % N ≠ k := by
  rintro ⟨k, hk, hnone⟩
  rcases prime_order_quotient_trivial hN hd1 hdN k hk with ⟨x, hx, heq⟩
  exact hnone x hx heq

theorem prime_order_zero_torsion_kernel {N d x : Nat} (hN : IsPrimeNat N)
    (hd1 : 1 < d) (hdN : d < N) (hx : x < N) (h0 : (d * x) % N = 0) : x = 0 := by
  have hzero : (d * 0) % N = 0 := by simp
  exact prime_mul_d_injective hN hd1 hdN hx (prime_pos hN) (h0.trans hzero.symm)

theorem composite_order_has_nontrivial_kernel {a b : Nat} (ha : 1 < a) (hb : 1 < b) :
    ∃ x : Nat, 0 < x ∧ x < a * b ∧ (a * x) % (a * b) = 0 := by
  refine ⟨b, by omega, ?_, ?_⟩
  · calc
      b = 1 * b := by rw [Nat.one_mul]
      _ < a * b := Nat.mul_lt_mul_of_pos_right ha (by omega)
  · exact Nat.mod_self (a * b)

theorem composite_order_ph_cost_strictly_smaller {q1 q2 : Nat} (h1 : 4 ≤ q1) (h2 : 4 ≤ q2) :
    q1 + q2 < q1 * q2 := by
  have h : 4 * q2 ≤ q1 * q2 := Nat.mul_le_mul_right q2 h1
  have h' : q1 * 4 ≤ q1 * q2 := Nat.mul_le_mul_left q1 h2
  omega

theorem prime_order_ph_no_split_reduction {N : Nat} (hN : IsPrimeNat N) :
    ∀ d, 1 < d → d < N → Coprime N d ∧ ¬ (d ∣ N) :=
  fun _ hd1 hdN => ⟨prime_coprime_small_divisor hN hd1 hdN, prime_not_dvd_of_lt hN hd1 hdN⟩

theorem prime_order_max_prime_factor_is_self {N d : Nat} (hN : IsPrimeNat N)
    (hd : d ∣ N) (hd_prime : IsPrimeNat d) : d = N := by
  rcases hN.2 d hd with h1 | h2
  · exact absurd h1 (prime_ne_one hd_prime)
  · exact h2

-- ============================================================================
-- Section 5: Zero Ring-Homomorphism Obstruction Z/pZ -/-> Z/qZ & Lift Breakdown
-- ============================================================================

structure RingHomMod (p q : Nat) where
  f : Nat → Nat
  range_lt : ∀ x, f x < q
  map_zero : f 0 = 0
  map_one : f (1 % p) = 1 % q
  map_add : ∀ x y, f ((x + y) % p) = (f x + f y) % q
  map_mul : ∀ x y, f ((x * y) % p) = (f x * f y) % q
  respects_mod : ∀ x, f (x % p) = f x

theorem ring_hom_nat_cast {p q : Nat} (_hq : 0 < q) (h : RingHomMod p q) :
    ∀ k : Nat, h.f (k % p) = k % q := by
  intro k
  induction k with
  | zero =>
    rw [Nat.zero_mod, Nat.zero_mod]
    exact h.map_zero
  | succ n ih =>
    calc
      h.f ((n + 1) % p) = (h.f n + h.f 1) % q := h.map_add n 1
      _ = (h.f (n % p) + h.f (1 % p)) % q := by rw [h.respects_mod n, h.respects_mod 1]
      _ = (n % q + 1 % q) % q := by rw [ih, h.map_one]
      _ = (n + 1) % q := by rw [← Nat.add_mod]

theorem ring_hom_char_zero {p q : Nat} (hq : 0 < q) (h : RingHomMod p q) :
    p % q = 0 := by
  have h1 : h.f (p % p) = p % q := ring_hom_nat_cast hq h p
  rw [Nat.mod_self, h.map_zero] at h1
  exact h1.symm

theorem ring_hom_implies_dvd {p q : Nat} (hq : 0 < q) (h : RingHomMod p q) :
    q ∣ p :=
  dvd_of_mod_eq_zero (ring_hom_char_zero hq h)

theorem no_ring_hom_of_not_dvd {p q : Nat} (hq : 0 < q) (hnd : ¬ (q ∣ p)) :
    RingHomMod p q → False :=
  fun h => hnd (ring_hom_implies_dvd hq h)

theorem no_ring_hom_of_mod_ne_zero {p q : Nat} (hq : 0 < q) (hne : p % q ≠ 0) :
    RingHomMod p q → False :=
  fun h => hne (ring_hom_char_zero hq h)

theorem no_ring_hom_of_coprime {p m : Nat} (hm : 1 < m) (hcop : Coprime p m) :
    RingHomMod p m → False := by
  intro h
  have hdvd : m ∣ p := ring_hom_implies_dvd (by omega) h
  have hgd : m ∣ Nat.gcd p m := Nat.dvd_gcd hdvd (Nat.dvd_refl m)
  rw [hcop] at hgd
  have hm1 : m = 1 := Nat.dvd_one.mp hgd
  omega

theorem no_ring_hom_distinct_primes {p q : Nat} (hp : IsPrimeNat p) (hq : IsPrimeNat q)
    (hne : p ≠ q) : RingHomMod p q → False :=
  no_ring_hom_of_coprime hq.1 (prime_coprime_distinct hp hq hne)

theorem no_ring_hom_prime_to_smaller {p m : Nat} (hp : IsPrimeNat p)
    (hm1 : 1 < m) (hmp : m < p) : RingHomMod p m → False :=
  no_ring_hom_of_coprime hm1 (prime_coprime_small_divisor hp hm1 hmp)

theorem no_ring_hom_prime_to_larger {p q : Nat} (hp : IsPrimeNat p)
    (hq : p < q) : RingHomMod p q → False := by
  apply no_ring_hom_of_mod_ne_zero (by omega)
  rw [Nat.mod_eq_of_lt hq]
  exact prime_ne_zero hp

theorem ring_hom_self_exists (p : Nat) (hp : 0 < p) : Nonempty (RingHomMod p p) :=
  ⟨{ f := fun x => x % p
     range_lt := fun x => Nat.mod_lt x hp
     map_zero := Nat.zero_mod p
     map_one := Nat.mod_mod 1 p
     map_add := fun x y => by rw [Nat.mod_mod, Nat.add_mod]
     map_mul := fun x y => by rw [Nat.mod_mod, Nat.mul_mod]
     respects_mod := fun x => Nat.mod_mod x p }⟩

theorem ring_hom_divisor_exists {p q : Nat} (hq : 0 < q) (hdvd : q ∣ p) :
    Nonempty (RingHomMod p q) :=
  ⟨{ f := fun x => x % q
     range_lt := fun x => Nat.mod_lt x hq
     map_zero := Nat.zero_mod q
     map_one := mod_mod_of_dvd hdvd
     map_add := fun x y => by rw [mod_mod_of_dvd hdvd, Nat.add_mod]
     map_mul := fun x y => by rw [mod_mod_of_dvd hdvd, Nat.mul_mod]
     respects_mod := fun x => mod_mod_of_dvd hdvd }⟩

theorem ring_hom_exists_iff_dvd {p q : Nat} (hq : 0 < q) :
    Nonempty (RingHomMod p q) ↔ q ∣ p :=
  ⟨fun ⟨h⟩ => ring_hom_implies_dvd hq h, fun hdvd => ring_hom_divisor_exists hq hdvd⟩

/-- Carry-wrap breakdown: adding a non-multiple-of-`m` wrap `k * p` destroys residue mod `m`
    whenever `Coprime p m`. -/
theorem carry_wrap_breaks_mod {p m x k : Nat} (hcop : Coprime p m) (hnd : ¬ (m ∣ k)) :
    (x + k * p) % m ≠ x % m := by
  intro heq
  have h1 : (x + k * p) - x = k * p := by omega
  have hdvd : m ∣ k * p := by
    have hdiff := (mod_eq_iff_dvd_diff (x := x + k * p) (y := x) (by omega)).mp heq
    rwa [h1] at hdiff
  exact hnd (dvd_of_coprime_mul_dvd_right (coprime_symm hcop) hdvd)

theorem single_carry_wrap_breaks_mod {p m x : Nat} (hm : 1 < m) (hcop : Coprime p m) :
    (x + p) % m ≠ x % m := by
  have hnd : ¬ (m ∣ 1) := by
    intro h
    have := Nat.dvd_one.mp h
    omega
  have h := carry_wrap_breaks_mod (x := x) (k := 1) hcop hnd
  rwa [Nat.one_mul] at h

theorem mod_p_add_wrap_breaks_mod_m {p m a b : Nat} (hm : 1 < m) (hcop : Coprime p m)
    (ha : a < p) (hb : b < p) (hwrap : p ≤ a + b) :
    ((a + b) % p) % m ≠ (a + b) % m := by
  have hlt : a + b < 2 * p := by omega
  have hmod : (a + b) % p = a + b - p := by
    have h1 : a + b = (a + b - p) + p := by omega
    calc
      (a + b) % p = ((a + b - p) + p) % p := by rw [← h1]
      _ = (a + b - p) % p := Nat.add_mod_right (a + b - p) p
      _ = a + b - p := Nat.mod_eq_of_lt (by omega)
  rw [hmod]
  intro heq
  have h2 : ((a + b - p) + p) % m = (a + b - p) % m := by
    have hsum : (a + b - p) + p = a + b := by omega
    rw [hsum]
    exact heq.symm
  exact single_carry_wrap_breaks_mod hm hcop h2

theorem weierstrass_lift_residual_breaks_curve_eq {p m lhs rhs k : Nat}
    (hcop : Coprime p m) (heq_lift : lhs = rhs + k * p) (hnd : ¬ (m ∣ k)) :
    lhs % m ≠ rhs % m := by
  rw [heq_lift]
  exact carry_wrap_breaks_mod hcop hnd

theorem weierstrass_lift_nonzero_wrap_off_curve {p m lhs rhs : Nat}
    (hm : 1 < m) (hcop : Coprime p m) (heq_lift : lhs = rhs + p) :
    lhs % m ≠ rhs % m := by
  rw [heq_lift]
  exact single_carry_wrap_breaks_mod hm hcop

theorem no_homomorphic_coord_reduction_for_prime_field {p m : Nat} (hp : IsPrimeNat p)
    (hm1 : 1 < m) (hmp : m < p) :
    (RingHomMod p m → False) ∧ (∀ x, (x + p) % m ≠ x % m) :=
  ⟨no_ring_hom_prime_to_smaller hp hm1 hmp,
   fun _ => single_carry_wrap_breaks_mod hm1 (prime_coprime_small_divisor hp hm1 hmp)⟩

theorem lift_reduction_distinct_primes_breaks {p q : Nat} (hp : IsPrimeNat p) (hq : IsPrimeNat q)
    (hne : p ≠ q) :
    (RingHomMod p q → False) ∧ (∀ x, (x + p) % q ≠ x % q) :=
  ⟨no_ring_hom_distinct_primes hp hq hne,
   fun _ => single_carry_wrap_breaks_mod hq.1 (prime_coprime_distinct hp hq hne)⟩

theorem naive_crt_lift_impossible_all_small_primes {p : Nat} (hp : IsPrimeNat p) :
    ∀ q, IsPrimeNat q → q < p → RingHomMod p q → False :=
  fun _ hq hlt => no_ring_hom_distinct_primes hp hq (by omega)

-- ============================================================================
-- Section 6: Representation-Invariance of Pollard Rho & Generic Group Walks
-- ============================================================================

def iterStep {α : Type} (step : α → α) : Nat → α → α
  | 0, x => x
  | n + 1, x => iterStep step n (step x)

theorem iterStep_zero {α : Type} (step : α → α) (x : α) :
    iterStep step 0 x = x := rfl

theorem iterStep_one {α : Type} (step : α → α) (x : α) :
    iterStep step 1 x = step x := rfl

theorem iterStep_succ_left {α : Type} (step : α → α) (n : Nat) (x : α) :
    iterStep step (n + 1) x = iterStep step n (step x) := rfl

theorem iterStep_succ_right {α : Type} (step : α → α) (n : Nat) (x : α) :
    iterStep step (n + 1) x = step (iterStep step n x) := by
  induction n generalizing x with
  | zero => rfl
  | succ k ih =>
    simp only [iterStep]
    exact ih (step x)

theorem iterStep_add {α : Type} (step : α → α) (a b : Nat) (x : α) :
    iterStep step (a + b) x = iterStep step b (iterStep step a x) := by
  induction a generalizing x with
  | zero => simp [iterStep]
  | succ k ih =>
    rw [Nat.succ_add]
    simp only [iterStep]
    exact ih (step x)

theorem iterStep_comm_step {α : Type} (step : α → α) (n : Nat) (x : α) :
    iterStep step n (step x) = step (iterStep step n x) :=
  (iterStep_succ_right step n x)

structure WalkIso (A B : Type) where
  toB : A → B
  toA : B → A
  left_inv : ∀ x, toA (toB x) = x
  right_inv : ∀ y, toB (toA y) = y
  stepA : A → A
  stepB : B → B
  step_comm : ∀ x, toB (stepA x) = stepB (toB x)

theorem walkIso_toB_inj {A B : Type} (iso : WalkIso A B) {x y : A}
    (h : iso.toB x = iso.toB y) : x = y := by
  have := congrArg iso.toA h
  rw [iso.left_inv, iso.left_inv] at this
  exact this

theorem walkIso_toA_inj {A B : Type} (iso : WalkIso A B) {x y : B}
    (h : iso.toA x = iso.toA y) : x = y := by
  have := congrArg iso.toB h
  rw [iso.right_inv, iso.right_inv] at this
  exact this

theorem walkIso_step_comm_inv {A B : Type} (iso : WalkIso A B) (y : B) :
    iso.toA (iso.stepB y) = iso.stepA (iso.toA y) := by
  apply walkIso_toB_inj iso
  rw [iso.right_inv, iso.step_comm, iso.right_inv]

theorem walkIso_iter_comm {A B : Type} (iso : WalkIso A B) :
    ∀ (t : Nat) (x : A), iso.toB (iterStep iso.stepA t x) = iterStep iso.stepB t (iso.toB x)
  | 0, _ => rfl
  | n + 1, x => by
    simp only [iterStep]
    rw [walkIso_iter_comm iso n (iso.stepA x), iso.step_comm]

theorem walkIso_iter_comm_inv {A B : Type} (iso : WalkIso A B) :
    ∀ (t : Nat) (y : B), iso.toA (iterStep iso.stepB t y) = iterStep iso.stepA t (iso.toA y)
  | 0, _ => rfl
  | n + 1, y => by
    simp only [iterStep]
    rw [walkIso_iter_comm_inv iso n (iso.stepB y), walkIso_step_comm_inv iso y]

theorem walkIso_collision_iff {A B : Type} (iso : WalkIso A B) (x : A) (i j : Nat) :
    iterStep iso.stepA i x = iterStep iso.stepA j x ↔
    iterStep iso.stepB i (iso.toB x) = iterStep iso.stepB j (iso.toB x) := by
  constructor
  · intro h
    rw [← walkIso_iter_comm iso i x, ← walkIso_iter_comm iso j x, h]
  · intro h
    rw [← walkIso_iter_comm iso i x, ← walkIso_iter_comm iso j x] at h
    exact walkIso_toB_inj iso h

theorem walkIso_cycle_period_iff {A B : Type} (iso : WalkIso A B) (x : A) (mu lam : Nat) :
    iterStep iso.stepA (mu + lam) x = iterStep iso.stepA mu x ↔
    iterStep iso.stepB (mu + lam) (iso.toB x) = iterStep iso.stepB mu (iso.toB x) :=
  walkIso_collision_iff iso x (mu + lam) mu

theorem walkIso_floyd_step_iff {A B : Type} (iso : WalkIso A B) (x : A) (t : Nat) :
    iterStep iso.stepA t x = iterStep iso.stepA (2 * t) x ↔
    iterStep iso.stepB t (iso.toB x) = iterStep iso.stepB (2 * t) (iso.toB x) :=
  walkIso_collision_iff iso x t (2 * t)

theorem walkIso_brent_step_iff {A B : Type} (iso : WalkIso A B) (x : A) (pow lam : Nat) :
    iterStep iso.stepA (pow - 1) x = iterStep iso.stepA (pow - 1 + lam) x ↔
    iterStep iso.stepB (pow - 1) (iso.toB x) = iterStep iso.stepB (pow - 1 + lam) (iso.toB x) :=
  walkIso_collision_iff iso x (pow - 1) (pow - 1 + lam)

/-- Exact first-collision predicate invariance: if `t` is the minimal step at which a
    collision occurs in representation `A`, then `t` is the exact minimal collision step in `B`. -/
def IsFirstCollision {α : Type} (step : α → α) (x : α) (t : Nat) : Prop :=
  (∃ i < t, iterStep step i x = iterStep step t x) ∧
  (∀ s < t, ∀ i < s, iterStep step i x ≠ iterStep step s x)

theorem walkIso_first_collision_iff {A B : Type} (iso : WalkIso A B) (x : A) (t : Nat) :
    IsFirstCollision iso.stepA x t ↔ IsFirstCollision iso.stepB (iso.toB x) t := by
  unfold IsFirstCollision
  constructor
  · rintro ⟨⟨i, hi, hcol⟩, hmin⟩
    refine ⟨⟨i, hi, (walkIso_collision_iff iso x i t).mp hcol⟩, ?_⟩
    intro s hs j hj hcolB
    exact hmin s hs j hj ((walkIso_collision_iff iso x j s).mpr hcolB)
  · rintro ⟨⟨i, hi, hcol⟩, hmin⟩
    refine ⟨⟨i, hi, (walkIso_collision_iff iso x i t).mpr hcol⟩, ?_⟩
    intro s hs j hj hcolA
    exact hmin s hs j hj ((walkIso_collision_iff iso x j s).mp hcolA)

theorem first_collision_unique {α : Type} (step : α → α) (x : α) {t1 t2 : Nat}
    (h1 : IsFirstCollision step x t1) (h2 : IsFirstCollision step x t2) : t1 = t2 := by
  cases Nat.decLt t1 t2 with
  | isTrue hlt =>
    rcases h1.1 with ⟨i, hi, hcol⟩
    exact absurd hcol (h2.2 t1 hlt i hi)
  | isFalse hlt =>
    cases Nat.decLt t2 t1 with
    | isTrue hgt =>
      rcases h2.1 with ⟨i, hi, hcol⟩
      exact absurd hcol (h1.2 t2 hgt i hi)
    | isFalse hgt => omega

theorem walkIso_first_collision_equal {A B : Type} (iso : WalkIso A B) (x : A) {tA tB : Nat}
    (hA : IsFirstCollision iso.stepA x tA) (hB : IsFirstCollision iso.stepB (iso.toB x) tB) :
    tA = tB :=
  first_collision_unique iso.stepB (iso.toB x) ((walkIso_first_collision_iff iso x tA).mp hA) hB

/-- Transporting any step function `stepA` across a bijection `(toB, toA)` constructs a
    canonical `WalkIso` (directly modeling exact RNS/Garner representation of `E(F_p)`). -/
def transportWalkIso {A B : Type} (toB : A → B) (toA : B → A)
    (hL : ∀ x, toA (toB x) = x) (hR : ∀ y, toB (toA y) = y) (stepA : A → A) : WalkIso A B where
  toB := toB
  toA := toA
  left_inv := hL
  right_inv := hR
  stepA := stepA
  stepB := fun y => toB (stepA (toA y))
  step_comm := fun x => by rw [hL]

theorem transportWalkIso_step_parity {A B : Type} (toB : A → B) (toA : B → A)
    (hL : ∀ x, toA (toB x) = x) (hR : ∀ y, toB (toA y) = y)
    (stepA : A → A) (x : A) (tA tB : Nat)
    (hA : IsFirstCollision stepA x tA)
    (hB : IsFirstCollision (fun y => toB (stepA (toA y))) (toB x) tB) :
    tA = tB :=
  walkIso_first_collision_equal (transportWalkIso toB toA hL hR stepA) x hA hB

def walkIso_compose_symm {A B : Type} (iso : WalkIso A B) :
    WalkIso B A where
  toB := iso.toA
  toA := iso.toB
  left_inv := iso.right_inv
  right_inv := iso.left_inv
  stepA := iso.stepB
  stepB := iso.stepA
  step_comm := walkIso_step_comm_inv iso

def walkIso_compose {A B C : Type} (iso1 : WalkIso A B) (iso2 : WalkIso B C)
    (hmid : iso1.stepB = iso2.stepA) : WalkIso A C where
  toB := fun x => iso2.toB (iso1.toB x)
  toA := fun z => iso1.toA (iso2.toA z)
  left_inv := fun x => by rw [iso2.left_inv, iso1.left_inv]
  right_inv := fun z => by rw [iso1.right_inv, iso2.right_inv]
  stepA := iso1.stepA
  stepB := iso2.stepB
  step_comm := fun x => by rw [iso1.step_comm, hmid, iso2.step_comm]

theorem walkIso_partition_invariance {A B : Type} (iso : WalkIso A B) (partA : A → Nat) (x : A) :
    partA (iso.toA (iso.toB x)) = partA x := by
  rw [iso.left_inv]

theorem walkIso_rns_overhead_lower_bound {steps c_nat c_rns : Nat}
    (hc : c_nat ≤ c_rns) :
    steps * c_nat ≤ steps * c_rns :=
  Nat.mul_le_mul_left steps hc

theorem walkIso_rns_strict_overhead {steps c_nat c_rns : Nat}
    (hs : 0 < steps) (hc : c_nat < c_rns) :
    steps * c_nat < steps * c_rns :=
  Nat.mul_lt_mul_of_pos_left hc hs

-- ============================================================================
-- Section 7: Concrete secp256k1 Theorems & Wave 107A Master Obstruction
-- ============================================================================

def secp256k1P : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

def secp256k1N : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

theorem secp256k1P_gt_one : 1 < secp256k1P := by decide
theorem secp256k1N_gt_one : 1 < secp256k1N := by decide
theorem secp256k1N_lt_secp256k1P : secp256k1N < secp256k1P := by decide
theorem secp256k1N_coprime_p : Coprime secp256k1N secp256k1P :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 40941628639743503322851239010007462480163429100173688107602897596878261252961 secp256k1P)

-- Exact coprimality of secp256k1 group order N with all 25 primes q <= 97
theorem secp256k1N_coprime_2  : Coprime secp256k1N 2 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 1 2)
theorem secp256k1N_coprime_3  : Coprime secp256k1N 3 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 1 3)
theorem secp256k1N_coprime_5  : Coprime secp256k1N 5 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 3 5)
theorem secp256k1N_coprime_7  : Coprime secp256k1N 7 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 5 7)
theorem secp256k1N_coprime_11 : Coprime secp256k1N 11 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 4 11)
theorem secp256k1N_coprime_13 : Coprime secp256k1N 13 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 12 13)
theorem secp256k1N_coprime_17 : Coprime secp256k1N 17 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 5 17)
theorem secp256k1N_coprime_19 : Coprime secp256k1N 19 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 12 19)
theorem secp256k1N_coprime_23 : Coprime secp256k1N 23 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 3 23)
theorem secp256k1N_coprime_29 : Coprime secp256k1N 29 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 23 29)
theorem secp256k1N_coprime_31 : Coprime secp256k1N 31 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 7 31)
theorem secp256k1N_coprime_37 : Coprime secp256k1N 37 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 24 37)
theorem secp256k1N_coprime_41 : Coprime secp256k1N 41 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 32 41)
theorem secp256k1N_coprime_43 : Coprime secp256k1N 43 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 3 43)
theorem secp256k1N_coprime_47 : Coprime secp256k1N 47 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 31 47)
theorem secp256k1N_coprime_53 : Coprime secp256k1N 53 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 50 53)
theorem secp256k1N_coprime_59 : Coprime secp256k1N 59 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 46 59)
theorem secp256k1N_coprime_61 : Coprime secp256k1N 61 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 23 61)
theorem secp256k1N_coprime_67 : Coprime secp256k1N 67 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 64 67)
theorem secp256k1N_coprime_71 : Coprime secp256k1N 71 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 31 71)
theorem secp256k1N_coprime_73 : Coprime secp256k1N 73 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 47 73)
theorem secp256k1N_coprime_79 : Coprime secp256k1N 79 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 50 79)
theorem secp256k1N_coprime_83 : Coprime secp256k1N 83 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 82 83)
theorem secp256k1N_coprime_89 : Coprime secp256k1N 89 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 48 89)
theorem secp256k1N_coprime_97 : Coprime secp256k1N 97 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1N 69 97)

def smallPrimesLe97 : List Nat :=
  [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]

theorem secp256k1N_coprime_all_small_primes_le_97 :
    ∀ q ∈ smallPrimesLe97, Coprime secp256k1N q := by
  intro q hq
  simp only [smallPrimesLe97, List.mem_cons, List.not_mem_nil, or_false] at hq
  rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
                 rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact secp256k1N_coprime_2
  · exact secp256k1N_coprime_3
  · exact secp256k1N_coprime_5
  · exact secp256k1N_coprime_7
  · exact secp256k1N_coprime_11
  · exact secp256k1N_coprime_13
  · exact secp256k1N_coprime_17
  · exact secp256k1N_coprime_19
  · exact secp256k1N_coprime_23
  · exact secp256k1N_coprime_29
  · exact secp256k1N_coprime_31
  · exact secp256k1N_coprime_37
  · exact secp256k1N_coprime_41
  · exact secp256k1N_coprime_43
  · exact secp256k1N_coprime_47
  · exact secp256k1N_coprime_53
  · exact secp256k1N_coprime_59
  · exact secp256k1N_coprime_61
  · exact secp256k1N_coprime_67
  · exact secp256k1N_coprime_71
  · exact secp256k1N_coprime_73
  · exact secp256k1N_coprime_79
  · exact secp256k1N_coprime_83
  · exact secp256k1N_coprime_89
  · exact secp256k1N_coprime_97

theorem secp256k1N_mul_bijective_le_97 :
    ∀ q ∈ smallPrimesLe97,
      (∀ x y, x < secp256k1N → y < secp256k1N →
        (q * x) % secp256k1N = (q * y) % secp256k1N → x = y) ∧
      (∀ k < secp256k1N, ∃ x < secp256k1N, (q * x) % secp256k1N = k) := by
  intro q hq
  exact mul_mod_bijective_of_coprime (by decide : 0 < secp256k1N)
    (secp256k1N_coprime_all_small_primes_le_97 q hq)

-- Exact coprimality and zero ring-homomorphism theorems for secp256k1P
theorem secp256k1P_coprime_2  : Coprime secp256k1P 2 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 1 2)
theorem secp256k1P_coprime_3  : Coprime secp256k1P 3 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 1 3)
theorem secp256k1P_coprime_5  : Coprime secp256k1P 5 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 2 5)
theorem secp256k1P_coprime_7  : Coprime secp256k1P 7 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 1 7)
theorem secp256k1P_coprime_11 : Coprime secp256k1P 11 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 8 11)
theorem secp256k1P_coprime_13 : Coprime secp256k1P 13 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 8 13)
theorem secp256k1P_coprime_17 : Coprime secp256k1P 17 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 2 17)
theorem secp256k1P_coprime_19 : Coprime secp256k1P 19 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 10 19)
theorem secp256k1P_coprime_23 : Coprime secp256k1P 23 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 3 23)
theorem secp256k1P_coprime_29 : Coprime secp256k1P 29 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 13 29)
theorem secp256k1P_coprime_31 : Coprime secp256k1P 31 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 12 31)
theorem secp256k1P_coprime_37 : Coprime secp256k1P 37 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 6 37)
theorem secp256k1P_coprime_41 : Coprime secp256k1P 41 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 17 41)
theorem secp256k1P_coprime_43 : Coprime secp256k1P 43 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 18 43)
theorem secp256k1P_coprime_47 : Coprime secp256k1P 47 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 45 47)
theorem secp256k1P_coprime_53 : Coprime secp256k1P 53 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 26 53)
theorem secp256k1P_coprime_59 : Coprime secp256k1P 59 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 6 59)
theorem secp256k1P_coprime_61 : Coprime secp256k1P 61 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 22 61)
theorem secp256k1P_coprime_67 : Coprime secp256k1P 67 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 2 67)
theorem secp256k1P_coprime_71 : Coprime secp256k1P 71 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 47 71)
theorem secp256k1P_coprime_73 : Coprime secp256k1P 73 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 68 73)
theorem secp256k1P_coprime_79 : Coprime secp256k1P 79 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 11 79)
theorem secp256k1P_coprime_83 : Coprime secp256k1P 83 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 47 83)
theorem secp256k1P_coprime_89 : Coprime secp256k1P 89 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 61 89)
theorem secp256k1P_coprime_97 : Coprime secp256k1P 97 :=
  mod_inv_coprime (by decide) (by rfl : IsModInv secp256k1P 46 97)

theorem secp256k1P_coprime_all_small_primes_le_97 :
    ∀ q ∈ smallPrimesLe97, Coprime secp256k1P q := by
  intro q hq
  simp only [smallPrimesLe97, List.mem_cons, List.not_mem_nil, or_false] at hq
  rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
                 rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact secp256k1P_coprime_2
  · exact secp256k1P_coprime_3
  · exact secp256k1P_coprime_5
  · exact secp256k1P_coprime_7
  · exact secp256k1P_coprime_11
  · exact secp256k1P_coprime_13
  · exact secp256k1P_coprime_17
  · exact secp256k1P_coprime_19
  · exact secp256k1P_coprime_23
  · exact secp256k1P_coprime_29
  · exact secp256k1P_coprime_31
  · exact secp256k1P_coprime_37
  · exact secp256k1P_coprime_41
  · exact secp256k1P_coprime_43
  · exact secp256k1P_coprime_47
  · exact secp256k1P_coprime_53
  · exact secp256k1P_coprime_59
  · exact secp256k1P_coprime_61
  · exact secp256k1P_coprime_67
  · exact secp256k1P_coprime_71
  · exact secp256k1P_coprime_73
  · exact secp256k1P_coprime_79
  · exact secp256k1P_coprime_83
  · exact secp256k1P_coprime_89
  · exact secp256k1P_coprime_97

theorem secp256k1_no_ring_hom_5  : RingHomMod secp256k1P 5  → False :=
  no_ring_hom_of_coprime (by decide) secp256k1P_coprime_5

theorem secp256k1_no_ring_hom_7  : RingHomMod secp256k1P 7  → False :=
  no_ring_hom_of_coprime (by decide) secp256k1P_coprime_7

theorem secp256k1_no_ring_hom_11 : RingHomMod secp256k1P 11 → False :=
  no_ring_hom_of_coprime (by decide) secp256k1P_coprime_11

theorem secp256k1_no_ring_hom_13 : RingHomMod secp256k1P 13 → False :=
  no_ring_hom_of_coprime (by decide) secp256k1P_coprime_13

theorem secp256k1_no_ring_hom_17 : RingHomMod secp256k1P 17 → False :=
  no_ring_hom_of_coprime (by decide) secp256k1P_coprime_17

theorem secp256k1_no_ring_hom_le_97 :
    ∀ q ∈ smallPrimesLe97, RingHomMod secp256k1P q → False := by
  intro q hq
  have hgt : 1 < q := by
    simp only [smallPrimesLe97, List.mem_cons, List.not_mem_nil, or_false] at hq
    rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
                   rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
      decide
  exact no_ring_hom_of_coprime hgt (secp256k1P_coprime_all_small_primes_le_97 q hq)

theorem secp256k1_no_ring_hom_all_lt (hp : IsPrimeNat secp256k1P) :
    ∀ q : Nat, 1 < q → q < secp256k1P → RingHomMod secp256k1P q → False :=
  fun _ hq1 hqP => no_ring_hom_prime_to_smaller hp hq1 hqP

theorem secp256k1_no_ph_split_all_lt (hN : IsPrimeNat secp256k1N) :
    ∀ d : Nat, 1 < d → d < secp256k1N → Coprime secp256k1N d ∧ ¬ (d ∣ secp256k1N) :=
  prime_order_ph_no_split_reduction hN

theorem secp256k1_rns_carry_wrap_breaks_le_97 :
    ∀ q ∈ smallPrimesLe97, ∀ x : Nat, (x + secp256k1P) % q ≠ x % q := by
  intro q hq x
  have hgt : 1 < q := by
    simp only [smallPrimesLe97, List.mem_cons, List.not_mem_nil, or_false] at hq
    rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
                   rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
      decide
  exact single_carry_wrap_breaks_mod hgt (secp256k1P_coprime_all_small_primes_le_97 q hq)

-- Concrete 2-modulus & 3-modulus Garner RNS examples (kernel-verified)
theorem garner2_example_251_257 :
    IsModInv 251 214 257 ∧ garner2 251 257 214 (12345 % 251) (12345 % 257) = 12345 :=
  ⟨rfl, rfl⟩

theorem garner3_example_251_257_263 :
    IsModInv 251 214 257 ∧
    IsModInv (251 * 257) 179 263 ∧
    garner3 251 257 263 214 179 (1234567 % 251) (1234567 % 257) (1234567 % 263) = 1234567 :=
  ⟨rfl, rfl, rfl⟩

-- Wave 107A Master Obstruction Synthesis Theorem
theorem wave107a_rns_crt_garner_master_wall
    {p N m1 m2 m3 inv12 inv12_3 : Nat}
    (hp : IsPrimeNat p) (hN : IsPrimeNat N)
    (hm1 : 0 < m1) (hm2 : 0 < m2) (hm3 : 0 < m3)
    (hinv12 : IsModInv m1 inv12 m2) (hinv12_3 : IsModInv (m1 * m2) inv12_3 m3)
    (hM : 2 * p * p < m1 * m2 * m3)
    {A B : Type} (iso : WalkIso A B) :
    -- 1. Exact 3-channel RNS/Garner parity for F_p add & mul
    (∀ a b, a < p → b < p →
      garner3 m1 m2 m3 inv12 inv12_3
        (((a % m1) + (b % m1)) % m1)
        (((a % m2) + (b % m2)) % m2)
        (((a % m3) + (b % m3)) % m3) % p = (a + b) % p ∧
      garner3 m1 m2 m3 inv12 inv12_3
        (((a % m1) * (b % m1)) % m1)
        (((a % m2) * (b % m2)) % m2)
        (((a % m3) * (b % m3)) % m3) % p = (a * b) % p) ∧
    -- 2. Prime-order indivisibility: 0 non-trivial CRT quotients / Pohlig-Hellman splits
    (∀ d, 1 < d → d < N → Coprime N d ∧ ¬ (d ∣ N) ∧ ∀ k < N, ∃ x < N, (d * x) % N = k) ∧
    -- 3. Zero ring-homomorphism obstruction: no Z/pZ -> Z/mZ for 1 < m < p
    (∀ m, 1 < m → m < p → (RingHomMod p m → False) ∧ ∀ x, (x + p) % m ≠ x % m) ∧
    -- 4. Exact Pollard-rho collision step invariance under any representation isomorphism
    (∀ x t, IsFirstCollision iso.stepA x t ↔ IsFirstCollision iso.stepB (iso.toB x) t) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro a b ha hb
    exact ⟨rns3_add_mod_p_exact hm1 hm2 hm3 hinv12 hinv12_3 ha hb hM,
           rns3_mul_mod_p_exact hm1 hm2 hm3 hinv12 hinv12_3 ha hb hM⟩
  · intro d hd1 hdN
    exact ⟨prime_coprime_small_divisor hN hd1 hdN,
           prime_not_dvd_of_lt hN hd1 hdN,
           prime_order_quotient_trivial hN hd1 hdN⟩
  · intro m hm1' hmp
    exact no_homomorphic_coord_reduction_for_prime_field hp hm1' hmp
  · intro x t
    exact walkIso_first_collision_iff iso x t

end RnsCrtGarnerDecompositionEcWall
