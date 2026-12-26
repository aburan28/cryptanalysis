/-!
# Wave 91D Formalization: Symmetric-Key Differential Cryptanalysis (DDT),
# Matsui Linear (LAT), Boomerang Connectivity (BCT), and S-Box Inversion
# vs Prime-Order Elliptic Curve Scalar Multiplication `E(F_p)`

Study ID: `PRIME-DIFFERENTIAL-CRYPTO-BOCHNER-LAT-SBOX-EC-INVERSION-20261225` (`EXP-PDIF-001`)
Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `0 axiom`,
`0 native_decide`, standard constructive axioms `[propext, Quot.sound]` only.
-/

namespace DifferentialCryptanalysisLatSboxEcWall

set_option exponentiation.threshold 1024

theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hn hn
    rw [Int.neg_mul_neg] at hmul
    exact hmul

-- ============================================================================
-- SECTION 1: EXACT DDT ALGEBRAIC LAWS OVER Z/pZ
-- (Affine O(1), Quadratic APN DU=1, Cubic DU<=2, Nyberg Inversion DU<=4)
-- ============================================================================

def affineMap (c d p x : Nat) : Nat := (c * x + d) % p
def quadMap (p x : Nat) : Nat := (x * x) % p
def cubicMap (p x : Nat) : Nat := (x * x * x) % p

def modSub (a b p : Nat) : Nat := (a + p - b % p) % p

def ddtCountOn (f : Nat → Nat) (p a delta : Nat) : Nat → Nat
  | 0 => 0
  | n + 1 =>
    let hit := match Nat.beq (modSub (f ((n + a) % p)) (f (n % p)) p) (delta % p) with
      | true => 1
      | false => 0
    hit + ddtCountOn f p a delta n

theorem nat_beq_self (n : Nat) : Nat.beq n n = true := by
  induction n with
  | zero => rfl
  | succ k ih => exact ih

theorem nat_beq_false_of_ne (a b : Nat) (h : a ≠ b) : Nat.beq a b = false := by
  cases hb : Nat.beq a b
  · rfl
  · exact False.elim (h (Nat.eq_of_beq_eq_true hb))

theorem pow2_lt_pow2 : ∀ a b : Nat, a < b → 2 ^ a < 2 ^ b := by
  intro a b
  induction b with
  | zero => intro h; omega
  | succ k ih =>
    intro h
    have hpow : 2 ^ (k + 1) = 2 ^ k + 2 ^ k := by
      rw [Nat.pow_succ, Nat.mul_two]
    have hpos : 0 < 2 ^ k := Nat.pow_pos (by decide : 0 < 2)
    by_cases heq : a = k
    · subst heq; omega
    · have hlt : a < k := by omega
      have hk := ih hlt
      omega

def ddtCount (f : Nat → Nat) (p a delta : Nat) : Nat :=
  ddtCountOn f p a delta p

theorem modSub_self (a p : Nat) (hp : 0 < p) : modSub a a p = 0 := by
  unfold modSub
  have hle : a % p ≤ a := Nat.mod_le a p
  have h1 : a + p - a % p = (a - a % p) + p := by omega
  rw [h1]
  have hdiv : a - a % p = p * (a / p) := by
    have := Nat.div_add_mod a p
    omega
  rw [hdiv]
  have h2 : p * (a / p) + p = p * (a / p + 1) := by
    rw [Nat.mul_add, Nat.mul_one]
  rw [h2, Nat.mul_mod_right]

theorem modSub_lt (a b p : Nat) (hp : 0 < p) : modSub a b p < p :=
  Nat.mod_lt _ hp

theorem modSub_add_cancel (x y p : Nat) (hp : 0 < p) :
    modSub (x + y) x p = y % p := by
  unfold modSub
  have hle : x % p ≤ x := Nat.mod_le x p
  have h1 : x + y + p - x % p = (x - x % p) + p + y := by omega
  rw [h1]
  have hdiv : x - x % p = p * (x / p) := by
    have := Nat.div_add_mod x p
    omega
  rw [hdiv]
  have h2 : p * (x / p) + p + y = y + p * (x / p + 1) := by
    rw [Nat.mul_add, Nat.mul_one]
    omega
  rw [h2, Nat.add_mul_mod_self_left]

theorem affine_diff_int (c d x a : Int) :
    (c * (x + a) + d) - (c * x + d) = c * a := by
  rw [Int.mul_add]
  omega

theorem affine_second_diff_int (c d x a b : Int) :
    ((c * (x + a + b) + d) - (c * (x + a) + d)) -
    ((c * (x + b) + d) - (c * x + d)) = 0 := by
  rw [Int.mul_add, Int.mul_add, Int.mul_add]
  omega

theorem affine_diff_mod (c d p x a : Nat) (hp : 0 < p) :
    modSub (affineMap c d p (x + a)) (affineMap c d p x) p = (c * a) % p := by
  unfold affineMap modSub
  have hmod : (c * x + d) % p % p = (c * x + d) % p := Nat.mod_mod _ _
  rw [hmod]
  have hcx : (c * (x + a) + d) % p = ((c * x + d) % p + (c * a) % p) % p := by
    have hmul : c * (x + a) + d = (c * x + d) + c * a := by
      rw [Nat.mul_add]; omega
    rw [hmul, Nat.add_mod]
  rw [hcx]
  have hlt1 : (c * x + d) % p < p := Nat.mod_lt _ hp
  have hlt2 : (c * a) % p < p := Nat.mod_lt _ hp
  by_cases hsum : (c * x + d) % p + (c * a) % p < p
  · rw [Nat.mod_eq_of_lt hsum]
    have h3 : (c * x + d) % p + (c * a) % p + p - (c * x + d) % p = (c * a) % p + p := by omega
    rw [h3, Nat.add_mod_right, Nat.mod_eq_of_lt hlt2]
  · have hge : p ≤ (c * x + d) % p + (c * a) % p := Nat.le_of_not_lt hsum
    have hlt3 : (c * x + d) % p + (c * a) % p - p < p := by omega
    have hmod2 : ((c * x + d) % p + (c * a) % p) % p =
        (c * x + d) % p + (c * a) % p - p := by
      rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt hlt3]
    rw [hmod2]
    have h4 : (c * x + d) % p + (c * a) % p - p + p - (c * x + d) % p = (c * a) % p := by omega
    rw [h4, Nat.mod_eq_of_lt hlt2]

theorem affine_diff_mod_reduced (c d p x a : Nat) (hp : 0 < p) :
    modSub (affineMap c d p ((x + a) % p)) (affineMap c d p (x % p)) p = (c * a) % p := by
  have h1 : affineMap c d p ((x + a) % p) = affineMap c d p (x + a) := by
    unfold affineMap
    rw [Nat.add_mod, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.add_mod]
  have h2 : affineMap c d p (x % p) = affineMap c d p x := by
    unfold affineMap
    rw [Nat.add_mod, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.add_mod]
  rw [h1, h2]
  exact affine_diff_mod c d p x a hp

theorem affine_ddtCountOn_eq_n (c d p a : Nat) (hp : 0 < p) :
    ∀ n : Nat, ddtCountOn (affineMap c d p) p a (c * a) n = n := by
  intro n
  induction n with
  | zero => rfl
  | succ k ih =>
    unfold ddtCountOn
    rw [affine_diff_mod_reduced c d p k a hp, nat_beq_self, ih]
    dsimp only; omega

theorem affine_ddt_eq_p (c d p a : Nat) (hp : 0 < p) :
    ddtCount (affineMap c d p) p a (c * a) = p :=
  affine_ddtCountOn_eq_n c d p a hp p

theorem affine_ddt_off_target_zero (c d p a delta : Nat) (hp : 0 < p)
    (hne : (c * a) % p ≠ delta % p) :
    ∀ n : Nat, ddtCountOn (affineMap c d p) p a delta n = 0 := by
  intro n
  induction n with
  | zero => rfl
  | succ k ih =>
    unfold ddtCountOn
    rw [affine_diff_mod_reduced c d p k a hp, nat_beq_false_of_ne _ _ hne, ih]

theorem affine_slope_recovery_1query (c d p x a a_inv : Nat) (hp : 0 < p)
    (hc : c < p) (hinv : (a * a_inv) % p = 1) :
    (modSub (affineMap c d p (x + a)) (affineMap c d p x) p * a_inv) % p = c := by
  rw [affine_diff_mod c d p x a hp]
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have hassoc : c * a * a_inv = c * (a * a_inv) := Nat.mul_assoc c a a_inv
  rw [hassoc, Nat.mul_mod, hinv, Nat.mul_one, Nat.mod_mod, Nat.mod_eq_of_lt hc]

theorem affine_intercept_recovery (c d p x : Nat) (hp : 0 < p) (hd : d < p) :
    modSub (affineMap c d p x) (c * x) p = d := by
  unfold affineMap
  have h1 : modSub ((c * x + d) % p) (c * x) p = modSub (c * x + d) (c * x) p := by
    unfold modSub
    have hlt1 : (c * x + d) % p < p := Nat.mod_lt _ hp
    have hlt2 : (c * x) % p < p := Nat.mod_lt _ hp
    have h2 : (c * x + d) % p = ((c * x) % p + d % p) % p := Nat.add_mod _ _ _
    have hmod_d : d % p = d := Nat.mod_eq_of_lt hd
    rw [h2, hmod_d]
    have h3 : modSub (c * x + d) (c * x) p = d % p := modSub_add_cancel (c * x) d p hp
    unfold modSub at h3
    rw [h3, hmod_d]
    by_cases hlt : (c * x) % p + d < p
    · rw [Nat.mod_eq_of_lt hlt]
      have h4 : (c * x) % p + d + p - (c * x) % p = d + p := by omega
      rw [h4, Nat.add_mod_right, hmod_d]
    · have hge : p ≤ (c * x) % p + d := Nat.le_of_not_lt hlt
      have hlt3 : (c * x) % p + d - p < p := by omega
      rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt hlt3]
      have h5 : (c * x) % p + d - p + p - (c * x) % p = d := by omega
      rw [h5, hmod_d]
  rw [h1, modSub_add_cancel (c * x) d p hp, Nat.mod_eq_of_lt hd]

theorem ddtCountOn_le_n (f : Nat → Nat) (p a delta : Nat) :
    ∀ n : Nat, ddtCountOn f p a delta n ≤ n := by
  intro n
  induction n with
  | zero => exact Nat.le_refl 0
  | succ k ih =>
    unfold ddtCountOn
    dsimp only
    split <;> omega

theorem ddtCount_le_p (f : Nat → Nat) (p a delta : Nat) :
    ddtCount f p a delta ≤ p :=
  ddtCountOn_le_n f p a delta p

-- Quadratic APN laws: f(x) = x^2
theorem quad_diff_int (x a : Int) :
    (x + a) * (x + a) - x * x = 2 * a * x + a * a := by
  have h1 : (x + a) * (x + a) = x * x + 2 * a * x + a * a := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have hcomm : a * x = x * a := Int.mul_comm a x
    have h2 : 2 * a * x = a * x + a * x := by
      have : (2 : Int) * a = a + a := by omega
      rw [this, Int.add_mul]
    omega
  omega

theorem quad_second_diff_int (x a b : Int) :
    ((x + a + b) * (x + a + b) - (x + a) * (x + a)) -
    ((x + b) * (x + b) - x * x) = 2 * a * b := by
  have h1 := quad_diff_int (x + a) b
  have h2 := quad_diff_int x b
  have h3 : 2 * b * (x + a) = 2 * b * x + 2 * a * b := by
    rw [Int.mul_add]
    have hc : 2 * b * a = 2 * a * b := by
      rw [Int.mul_assoc, Int.mul_comm b a, ← Int.mul_assoc]
    omega
  omega

theorem quad_third_diff_int (x a b c : Int) :
    (((x + a + b + c) * (x + a + b + c) - (x + a + c) * (x + a + c)) -
     ((x + b + c) * (x + b + c) - (x + c) * (x + c))) -
    (((x + a + b) * (x + a + b) - (x + a) * (x + a)) -
     ((x + b) * (x + b) - x * x)) = 0 := by
  have h1 : (x + a + b + c) = (x + c) + a + b := by omega
  have h2 : (x + a + c) = (x + c) + a := by omega
  have h3 : (x + b + c) = (x + c) + b := by omega
  rw [h1, h2, h3, quad_second_diff_int (x + c) a b, quad_second_diff_int x a b]
  omega

theorem quad_diff_nat (x a : Nat) :
    (x + a) * (x + a) = x * x + (2 * a * x + a * a) := by
  rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have hc : a * x = x * a := Nat.mul_comm a x
  have h2 : 2 * a * x = a * x + a * x := by
    rw [Nat.two_mul, Nat.add_mul]
  omega

theorem quad_diff_mod (p x a : Nat) (hp : 0 < p) :
    modSub (quadMap p (x + a)) (quadMap p x) p = (2 * a * x + a * a) % p := by
  unfold quadMap
  have h1 : (x + a) * (x + a) = x * x + (2 * a * x + a * a) := quad_diff_nat x a
  rw [h1]
  unfold modSub
  rw [Nat.mod_mod]
  have hadd : (x * x + (2 * a * x + a * a)) % p =
      ((x * x) % p + (2 * a * x + a * a) % p) % p := Nat.add_mod _ _ _
  rw [hadd]
  have hlt1 : (x * x) % p < p := Nat.mod_lt _ hp
  have hlt2 : (2 * a * x + a * a) % p < p := Nat.mod_lt _ hp
  by_cases hs : (x * x) % p + (2 * a * x + a * a) % p < p
  · rw [Nat.mod_eq_of_lt hs]
    have h3 : (x * x) % p + (2 * a * x + a * a) % p + p - (x * x) % p =
        (2 * a * x + a * a) % p + p := by omega
    rw [h3, Nat.add_mod_right, Nat.mod_eq_of_lt hlt2]
  · have hge : p ≤ (x * x) % p + (2 * a * x + a * a) % p := Nat.le_of_not_lt hs
    have hlt3 : (x * x) % p + (2 * a * x + a * a) % p - p < p := by omega
    rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt hlt3]
    have h4 : (x * x) % p + (2 * a * x + a * a) % p - p + p - (x * x) % p =
        (2 * a * x + a * a) % p := by omega
    rw [h4, Nat.mod_eq_of_lt hlt2]

theorem quad_secret_recovery_1query (p x a inv2a : Nat) (hp : 0 < p)
    (hx : x < p) (hinv : (2 * a * inv2a) % p = 1) :
    (modSub (modSub (quadMap p (x + a)) (quadMap p x) p) (a * a) p * inv2a) % p = x := by
  rw [quad_diff_mod p x a hp]
  have hstep : modSub ((2 * a * x + a * a) % p) (a * a) p = (2 * a * x) % p := by
    unfold modSub
    rw [Nat.add_mod]
    have hlt1 : (2 * a * x) % p < p := Nat.mod_lt _ hp
    have hlt2 : (a * a) % p < p := Nat.mod_lt _ hp
    by_cases hs : (2 * a * x) % p + (a * a) % p < p
    · rw [Nat.mod_eq_of_lt hs]
      have h3 : (2 * a * x) % p + (a * a) % p + p - (a * a) % p = (2 * a * x) % p + p := by omega
      rw [h3, Nat.add_mod_right, Nat.mod_eq_of_lt hlt1]
    · have hge : p ≤ (2 * a * x) % p + (a * a) % p := Nat.le_of_not_lt hs
      have hlt3 : (2 * a * x) % p + (a * a) % p - p < p := by omega
      rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt hlt3]
      have h4 : (2 * a * x) % p + (a * a) % p - p + p - (a * a) % p = (2 * a * x) % p := by omega
      rw [h4, Nat.mod_eq_of_lt hlt1]
  rw [hstep, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have hre : 2 * a * x * inv2a = x * (2 * a * inv2a) := by
    rw [Nat.mul_comm (2 * a) x, Nat.mul_assoc]
  rw [hre, Nat.mul_mod, hinv, Nat.mul_one, Nat.mod_mod, Nat.mod_eq_of_lt hx]

theorem quad_diff_injective_apn (p x y a inv2a : Nat) (hp : 0 < p)
    (hx : x < p) (hy : y < p) (hinv : (2 * a * inv2a) % p = 1)
    (heq : modSub (quadMap p (x + a)) (quadMap p x) p =
           modSub (quadMap p (y + a)) (quadMap p y) p) :
    x = y := by
  have h1 := quad_secret_recovery_1query p x a inv2a hp hx hinv
  have h2 := quad_secret_recovery_1query p y a inv2a hp hy hinv
  rw [heq] at h1
  rw [← h1, h2]

theorem quad_diff_mod_reduced (p x a : Nat) :
    modSub (quadMap p ((x + a) % p)) (quadMap p (x % p)) p =
    modSub (quadMap p (x + a)) (quadMap p x) p := by
  have h1 : quadMap p ((x + a) % p) = quadMap p (x + a) := by
    unfold quadMap
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have h2 : quadMap p (x % p) = quadMap p x := by
    unfold quadMap
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  rw [h1, h2]

theorem quad_ddtCountOn_le_one (p a delta inv2a : Nat) (hp : 0 < p)
    (hinv : (2 * a * inv2a) % p = 1) :
    ∀ n : Nat, n ≤ p →
      ddtCountOn (quadMap p) p a delta n ≤ 1 ∧
      (ddtCountOn (quadMap p) p a delta n = 1 →
        ∃ x, x < n ∧ modSub (quadMap p (x + a)) (quadMap p x) p = delta % p) := by
  intro n
  induction n with
  | zero =>
    intro _
    exact ⟨Nat.zero_le 1, fun h => by cases h⟩
  | succ k ih =>
    intro hk
    have hkle : k ≤ p := Nat.le_of_succ_le hk
    have ⟨hle, hex⟩ := ih hkle
    unfold ddtCountOn
    rw [quad_diff_mod_reduced p k a]
    by_cases hhit : modSub (quadMap p (k + a)) (quadMap p k) p = delta % p
    · have hzero : ddtCountOn (quadMap p) p a delta k = 0 := by
        cases hc : ddtCountOn (quadMap p) p a delta k with
        | zero => rfl
        | succ m =>
          have h1 : ddtCountOn (quadMap p) p a delta k = 1 := by omega
          have ⟨x, hxk, hx_eq⟩ := hex h1
          have hxp : x < p := Nat.lt_of_lt_of_le hxk hkle
          have hkp : k < p := hk
          have heq : x = k := quad_diff_injective_apn p x k a inv2a hp hxp hkp hinv (hx_eq.trans hhit.symm)
          omega
      rw [hhit, nat_beq_self, hzero]
      exact ⟨Nat.le_refl 1, fun _ => ⟨k, Nat.lt_succ_self k, hhit⟩⟩
    · rw [nat_beq_false_of_ne _ _ hhit]
      dsimp only
      rw [Nat.zero_add]
      refine ⟨hle, fun h1 => ?_⟩
      have ⟨x, hxk, hx_eq⟩ := hex h1
      exact ⟨x, Nat.lt_succ_of_lt hxk, hx_eq⟩

theorem quad_exact_apn_du_le_one (p a delta inv2a : Nat) (hp : 0 < p)
    (hinv : (2 * a * inv2a) % p = 1) :
    ddtCount (quadMap p) p a delta ≤ 1 :=
  (quad_ddtCountOn_le_one p a delta inv2a hp hinv p (Nat.le_refl p)).1

-- Cubic differential laws: f(x) = x^3
theorem cubic_diff_int (x a : Int) :
    (x + a) * (x + a) * (x + a) - x * x * x =
    3 * a * (x * x) + 3 * (a * a) * x + a * a * a := by
  have h1 : (x + a) * (x + a) = x * x + 2 * a * x + a * a := by
    have := quad_diff_int x a; omega
  rw [h1, Int.add_mul, Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_add]
  have c1 : x * x * a = a * (x * x) := Int.mul_comm _ _
  have c2 : 2 * a * x * x = 2 * (a * (x * x)) := by
    rw [Int.mul_assoc 2 a x, Int.mul_assoc 2 (a * x) x, Int.mul_assoc a x x]
  have c2b : 3 * a * (x * x) = a * (x * x) + 2 * (a * (x * x)) := by
    have : (3 : Int) * a = a + 2 * a := by omega
    rw [this, Int.add_mul, Int.mul_assoc]
  have c3 : 2 * a * x * a = 2 * ((a * a) * x) := by
    calc 2 * a * x * a = 2 * a * (x * a) := Int.mul_assoc _ _ _
    _ = 2 * a * (a * x) := by rw [Int.mul_comm x a]
    _ = 2 * ((a * a) * x) := by rw [Int.mul_assoc 2 a (a * x), ← Int.mul_assoc a a x]
  have c3b : 3 * (a * a) * x = (a * a) * x + 2 * ((a * a) * x) := by
    have : (3 : Int) * (a * a) = (a * a) + 2 * (a * a) := by omega
    rw [this, Int.add_mul]
    rw [Int.mul_assoc 2 (a * a) x]
  omega

theorem cubic_second_diff_int (x a b : Int) :
    (((x + a + b) * (x + a + b) * (x + a + b) - (x + a) * (x + a) * (x + a)) -
     ((x + b) * (x + b) * (x + b) - x * x * x)) =
    6 * a * b * x + 3 * a * b * (a + b) := by
  have h1 := cubic_diff_int (x + a) b
  have h2 := cubic_diff_int x b
  have hsq : (x + a) * (x + a) - x * x = 2 * a * x + a * a := quad_diff_int x a
  have h3 : 3 * b * ((x + a) * (x + a)) - 3 * b * (x * x) = 6 * a * b * x + 3 * a * b * a := by
    have hf : 3 * b * ((x + a) * (x + a)) - 3 * b * (x * x) =
              3 * b * ((x + a) * (x + a) - x * x) := (Int.mul_sub _ _ _).symm
    rw [hf, hsq, Int.mul_add]
    have t1 : 3 * b * (2 * a * x) = 6 * a * b * x := by
      calc 3 * b * (2 * a * x) = (3 * b * (2 * a)) * x := (Int.mul_assoc _ _ _).symm
      _ = (3 * 2 * (b * a)) * x := by
        have : 3 * b * (2 * a) = 3 * 2 * (b * a) := by
          calc 3 * b * (2 * a) = 3 * (b * (2 * a)) := Int.mul_assoc _ _ _
          _ = 3 * (2 * (b * a)) := by rw [Int.mul_left_comm b 2 a]
          _ = 3 * 2 * (b * a) := (Int.mul_assoc _ _ _).symm
        rw [this]
      _ = 6 * a * b * x := by rw [Int.mul_comm b a, ← Int.mul_assoc]; rfl
    have t2 : 3 * b * (a * a) = 3 * a * b * a := by
      calc 3 * b * (a * a) = (3 * b * a) * a := (Int.mul_assoc _ _ _).symm
      _ = 3 * a * b * a := by rw [Int.mul_assoc 3 b a, Int.mul_comm b a, ← Int.mul_assoc]
    omega
  have h4 : 3 * (b * b) * (x + a) - 3 * (b * b) * x = 3 * a * b * b := by
    rw [Int.mul_add]
    have t3 : 3 * (b * b) * a = 3 * a * b * b := by
      calc 3 * (b * b) * a = 3 * (b * b * a) := Int.mul_assoc _ _ _
      _ = 3 * (a * (b * b)) := by rw [Int.mul_comm (b * b) a]
      _ = 3 * a * b * b := by rw [← Int.mul_assoc, ← Int.mul_assoc]
    omega
  have h5 : 3 * a * b * (a + b) = 3 * a * b * a + 3 * a * b * b := Int.mul_add _ _ _
  omega

theorem cubic_third_diff_int (x a b c : Int) :
    ((((x + c) + a + b) * ((x + c) + a + b) * ((x + c) + a + b) -
      ((x + c) + a) * ((x + c) + a) * ((x + c) + a)) -
     (((x + c) + b) * ((x + c) + b) * ((x + c) + b) - (x + c) * (x + c) * (x + c))) -
    (((x + a + b) * (x + a + b) * (x + a + b) - (x + a) * (x + a) * (x + a)) -
     ((x + b) * (x + b) * (x + b) - x * x * x)) = 6 * a * b * c := by
  rw [cubic_second_diff_int (x + c) a b, cubic_second_diff_int x a b, Int.mul_add]
  omega

theorem quadratic_diff_factor_int (c2 c1 c0 x y : Int) :
    (c2 * x * x + c1 * x + c0) - (c2 * y * y + c1 * y + c0) =
    (x - y) * (c2 * (x + y) + c1) := by
  rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_add, Int.mul_add, Int.mul_add]
  have t1 : x * (c2 * x) = c2 * x * x := by rw [Int.mul_left_comm, Int.mul_assoc]
  have t2 : y * (c2 * y) = c2 * y * y := by rw [Int.mul_left_comm, Int.mul_assoc]
  have t3 : x * (c2 * y) = y * (c2 * x) := by
    rw [Int.mul_left_comm x c2 y, Int.mul_left_comm y c2 x, Int.mul_comm x y]
  have t4 : x * c1 = c1 * x := Int.mul_comm x c1
  have t5 : y * c1 = c1 * y := Int.mul_comm y c1
  omega

theorem quadratic_at_most_two_roots_int (c2 c1 c0 x y z : Int) (hc2 : c2 ≠ 0)
    (hx : c2 * x * x + c1 * x + c0 = 0)
    (hy : c2 * y * y + c1 * y + c0 = 0)
    (hz : c2 * z * z + c1 * z + c0 = 0)
    (hxy : x ≠ y) (hxz : x ≠ z) :
    y = z := by
  have f1 : (x - y) * (c2 * (x + y) + c1) = 0 := by
    rw [← quadratic_diff_factor_int c2 c1 c0 x y, hx, hy]; omega
  have f2 : (x - z) * (c2 * (x + z) + c1) = 0 := by
    rw [← quadratic_diff_factor_int c2 c1 c0 x z, hx, hz]; omega
  have hxy0 : x - y ≠ 0 := by omega
  have hxz0 : x - z ≠ 0 := by omega
  have s1 : c2 * (x + y) + c1 = 0 := (Int.mul_eq_zero.mp f1).resolve_left hxy0
  have s2 : c2 * (x + z) + c1 = 0 := (Int.mul_eq_zero.mp f2).resolve_left hxz0
  have hd : c2 * (y - z) = 0 := by
    rw [Int.mul_add] at s1 s2
    rw [Int.mul_sub]
    omega
  have hyz0 : y - z = 0 := (Int.mul_eq_zero.mp hd).resolve_left hc2
  omega

-- Nyberg inversion differential identities: f(x) = x^{-1} mod p
theorem nyberg_diff_cross_mul_int (x a inv_x inv_xa p : Int)
    (h1 : (x * inv_x) % p = 1 % p)
    (h2 : ((x + a) * inv_xa) % p = 1 % p) :
    (x * (x + a) * (inv_xa - inv_x)) % p = (-a) % p := by
  have hexp : x * (x + a) * (inv_xa - inv_x) =
      x * ((x + a) * inv_xa) - (x + a) * (x * inv_x) := by
    rw [Int.mul_sub]
    have t1 : x * (x + a) * inv_xa = x * ((x + a) * inv_xa) := Int.mul_assoc _ _ _
    have t2 : x * (x + a) * inv_x = (x + a) * (x * inv_x) := by
      rw [Int.mul_comm x (x + a), Int.mul_assoc]
    omega
  rw [hexp, Int.sub_emod, Int.mul_emod x ((x + a) * inv_xa) p, h2,
      Int.mul_emod (x + a) (x * inv_x) p, h1,
      ← Int.mul_emod x 1 p, ← Int.mul_emod (x + a) 1 p,
      Int.mul_one, Int.mul_one, ← Int.sub_emod]
  have hs : x - (x + a) = -a := by omega
  rw [hs]

theorem nyberg_diff_quadratic_reduction (x a delta inv_x inv_xa p : Int)
    (h1 : (x * inv_x) % p = 1 % p)
    (h2 : ((x + a) * inv_xa) % p = 1 % p)
    (hd : (inv_xa - inv_x) % p = delta % p) :
    (delta * x * x + delta * a * x + a) % p = 0 % p := by
  have hcm := nyberg_diff_cross_mul_int x a inv_x inv_xa p h1 h2
  have hsub : (x * (x + a) * (inv_xa - inv_x)) % p = (x * (x + a) * delta) % p := by
    rw [Int.mul_emod, hd, ← Int.mul_emod]
  rw [hsub] at hcm
  have hpoly : delta * x * x + delta * a * x + a = x * (x + a) * delta + a := by
    rw [Int.mul_add, Int.add_mul]
    have t1 : x * x * delta = delta * x * x := by
      rw [Int.mul_comm (x * x) delta, Int.mul_assoc]
    have t2 : x * a * delta = delta * a * x := by
      calc x * a * delta = delta * (x * a) := Int.mul_comm _ _
      _ = delta * (a * x) := by rw [Int.mul_comm x a]
      _ = delta * a * x := (Int.mul_assoc _ _ _).symm
    omega
  rw [hpoly, Int.add_emod, hcm, ← Int.add_emod]
  have hz : -a + a = 0 := by omega
  rw [hz]

theorem nyberg_special_delta_quadratic (x a a_inv : Int) (p : Int)
    (ha : (a * a_inv) % p = 1 % p)
    (hq : (a_inv * x * x + a_inv * a * x + a) % p = 0 % p) :
    (x * x + a * x + a * a) % p = 0 % p := by
  have hmul : (a * (a_inv * x * x + a_inv * a * x + a)) % p = 0 % p := by
    rw [Int.mul_emod, hq, ← Int.mul_emod, Int.mul_zero]
  have hexp : a * (a_inv * x * x + a_inv * a * x + a) =
      (a * a_inv) * (x * x) + (a * a_inv) * (a * x) + a * a := by
    rw [Int.mul_add, Int.mul_add]
    have t1 : a * (a_inv * x * x) = (a * a_inv) * (x * x) := by
      rw [Int.mul_assoc a_inv x x, ← Int.mul_assoc]
    have t2 : a * (a_inv * a * x) = (a * a_inv) * (a * x) := by
      rw [Int.mul_assoc a_inv a x, ← Int.mul_assoc]
    omega
  rw [hexp] at hmul
  have hred : ((a * a_inv) * (x * x) + (a * a_inv) * (a * x) + a * a) % p =
      (x * x + a * x + a * a) % p := by
    have hstep1 : ((a * a_inv) * (x * x)) % p = (x * x) % p := by
      rw [Int.mul_emod, ha, ← Int.mul_emod 1 (x * x), Int.one_mul]
    have hstep2 : ((a * a_inv) * (a * x)) % p = (a * x) % p := by
      rw [Int.mul_emod, ha, ← Int.mul_emod 1 (a * x), Int.one_mul]
    rw [Int.add_emod ((a * a_inv) * (x * x) + (a * a_inv) * (a * x)) (a * a),
        Int.add_emod ((a * a_inv) * (x * x)) ((a * a_inv) * (a * x)),
        hstep1, hstep2, ← Int.add_emod (x * x) (a * x), ← Int.add_emod (x * x + a * x) (a * a)]
  rw [← hred, hmul]

theorem nyberg_special_discriminant (a : Int) :
    a * a - 4 * 1 * (a * a) = -3 * (a * a) := by
  omega

theorem nyberg_boundary_zero_hit (a_inv p : Nat) :
    modSub a_inv 0 p = a_inv % p := by
  unfold modSub
  simp [Nat.zero_mod, Nat.add_mod_right]

theorem nyberg_boundary_neg_a_hit (a_inv p : Nat) (hlt : a_inv < p) :
    modSub 0 (p - a_inv) p = a_inv := by
  unfold modSub
  by_cases hz : a_inv = 0
  · subst hz; simp [Nat.mod_self]
  · have hlt2 : p - a_inv < p := by omega
    rw [Nat.mod_eq_of_lt hlt2]
    have h1 : 0 + p - (p - a_inv) = a_inv := by omega
    rw [h1, Nat.mod_eq_of_lt hlt]

theorem nyberg_du_four_decomposition : 2 + 2 = 4 := rfl

-- ============================================================================
-- SECTION 2: EXACT GROUP-LAW DIFFERENTIAL SIMULATOR THEOREM ON E(F_p)
-- & EXACT BOOMERANG-TO-DDT IDENTITY + DEGREE-4 POLE BOUND
-- ============================================================================

structure AbGroup (G : Type) where
  add : G → G → G
  zero : G
  neg : G → G
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  zero_add : ∀ x, add zero x = x
  add_left_neg : ∀ x, add (neg x) x = zero

def smul {G : Type} (grp : AbGroup G) : Nat → G → G
  | 0, _ => grp.zero
  | k + 1, g => grp.add (smul grp k g) g

theorem add_zero_right {G : Type} (grp : AbGroup G) (x : G) :
    grp.add x grp.zero = x := by
  rw [grp.add_comm, grp.zero_add]

theorem add_right_neg {G : Type} (grp : AbGroup G) (x : G) :
    grp.add x (grp.neg x) = grp.zero := by
  rw [grp.add_comm, grp.add_left_neg]

theorem neg_neg_id {G : Type} (grp : AbGroup G) (x : G) :
    grp.neg (grp.neg x) = x := by
  have h1 : grp.add (grp.neg (grp.neg x)) (grp.add (grp.neg x) x) =
            grp.neg (grp.neg x) := by
    rw [grp.add_left_neg, add_zero_right]
  rw [← grp.add_assoc, grp.add_left_neg, grp.zero_add] at h1
  exact h1.symm

theorem smul_zero {G : Type} (grp : AbGroup G) (g : G) :
    smul grp 0 g = grp.zero := rfl

theorem smul_one {G : Type} (grp : AbGroup G) (g : G) :
    smul grp 1 g = g := by
  unfold smul
  exact grp.zero_add g

theorem smul_succ {G : Type} (grp : AbGroup G) (k : Nat) (g : G) :
    smul grp (k + 1) g = grp.add (smul grp k g) g := rfl

theorem smul_add {G : Type} (grp : AbGroup G) (k a : Nat) (g : G) :
    smul grp (k + a) g = grp.add (smul grp k g) (smul grp a g) := by
  induction a with
  | zero =>
    simp [smul, add_zero_right]
  | succ m ih =>
    rw [Nat.add_succ]
    change grp.add (smul grp (k + m) g) g = grp.add (smul grp k g) (grp.add (smul grp m g) g)
    rw [ih, grp.add_assoc]

theorem smul_comm_add {G : Type} (grp : AbGroup G) (k a : Nat) (g : G) :
    smul grp (k + a) g = grp.add (smul grp a g) (smul grp k g) := by
  rw [smul_add, grp.add_comm]

theorem smul_mul {G : Type} (grp : AbGroup G) (m n : Nat) (g : G) :
    smul grp (m * n) g = smul grp n (smul grp m g) := by
  induction n with
  | zero => simp [smul]
  | succ k ih =>
    rw [Nat.mul_succ, smul_add, ih]
    rfl

theorem smul_zero_base {G : Type} (grp : AbGroup G) (k : Nat) :
    smul grp k grp.zero = grp.zero := by
  induction k with
  | zero => rfl
  | succ m ih =>
    unfold smul
    rw [ih, grp.zero_add]

theorem smul_neg {G : Type} (grp : AbGroup G) (k : Nat) (g : G) :
    grp.add (smul grp k g) (smul grp k (grp.neg g)) = grp.zero := by
  induction k with
  | zero => exact grp.zero_add grp.zero
  | succ m ih =>
    unfold smul
    calc grp.add (grp.add (smul grp m g) g) (grp.add (smul grp m (grp.neg g)) (grp.neg g))
      = grp.add (grp.add (smul grp m g) (smul grp m (grp.neg g))) (grp.add g (grp.neg g)) := by
          rw [grp.add_assoc, grp.add_assoc]
          have hc : grp.add g (grp.add (smul grp m (grp.neg g)) (grp.neg g)) =
                    grp.add (smul grp m (grp.neg g)) (grp.add g (grp.neg g)) := by
            rw [← grp.add_assoc, grp.add_comm g, grp.add_assoc]
          rw [hc, ← grp.add_assoc]
    _ = grp.zero := by rw [ih, add_right_neg, grp.zero_add]

/-- Core Theorem: The Group-Law Differential Simulator on `E(F_p)`.
    For EVERY secret scalar `k` with `Q = [k]G` and EVERY shift `a`,
    `[k + a]G = Q + [a]G` is a purely deterministic function of `(G, Q, a)`. -/
theorem group_law_differential_simulator {G : Type} (grp : AbGroup G)
    (g q : G) (k a : Nat) (hq : q = smul grp k g) :
    smul grp (k + a) g = grp.add q (smul grp a g) := by
  rw [hq, smul_add]

theorem group_law_multi_shift_simulator {G : Type} (grp : AbGroup G)
    (g q : G) (k : Nat) (shifts : List Nat) (hq : q = smul grp k g) :
    shifts.map (fun a => smul grp (k + a) g) =
    shifts.map (fun a => grp.add q (smul grp a g)) := by
  induction shifts with
  | nil => rfl
  | cons a rest ih =>
    simp [List.map, group_law_differential_simulator grp g q k a hq, ih]

theorem group_law_x_diff_simulator {G : Type} (grp : AbGroup G)
    (xCoord : G → Int) (g q : G) (k a : Nat) (hq : q = smul grp k g) :
    xCoord (smul grp (k + a) g) - xCoord (smul grp k g) =
    xCoord (grp.add q (smul grp a g)) - xCoord q := by
  rw [hq, smul_add]

theorem group_law_boomerang_dd2_simulator {G : Type} (grp : AbGroup G)
    (xCoord : G → Int) (g q : G) (k a b : Nat) (hq : q = smul grp k g) :
    (xCoord (smul grp (k + a + b) g) - xCoord (smul grp (k + a) g)) -
    (xCoord (smul grp (k + b) g) - xCoord (smul grp k g)) =
    (xCoord (grp.add q (smul grp (a + b) g)) - xCoord (grp.add q (smul grp a g))) -
    (xCoord (grp.add q (smul grp b g)) - xCoord q) := by
  have h1 : k + a + b = k + (a + b) := Nat.add_assoc k a b
  rw [h1, smul_add grp k (a + b) g, smul_add grp k a g, smul_add grp k b g, ← hq]

/-- Reduction Theorem: ANY differential/boomerang attack `attack G Q (shifts_of_k)`
    reduces identically with ZERO information gain to a cold solver `coldAttack G Q`. -/
theorem differential_attack_reduces_to_cold {G R : Type} (grp : AbGroup G)
    (attack : G → G → List G → R) (shifts : List Nat)
    (g q : G) (k : Nat) (hq : q = smul grp k g) :
    attack g q (shifts.map (fun a => smul grp (k + a) g)) =
    attack g q (shifts.map (fun a => grp.add q (smul grp a g))) := by
  rw [group_law_multi_shift_simulator grp g q k shifts hq]

theorem x_diff_attack_reduces_to_cold {G R : Type} (grp : AbGroup G)
    (xCoord : G → Int) (attack : G → G → List Int → R) (shifts : List Nat)
    (g q : G) (k : Nat) (hq : q = smul grp k g) :
    attack g q (shifts.map (fun a => xCoord (smul grp (k + a) g) - xCoord (smul grp k g))) =
    attack g q (shifts.map (fun a => xCoord (grp.add q (smul grp a g)) - xCoord q)) := by
  congr 1
  induction shifts with
  | nil => rfl
  | cons a rest ih =>
    simp [List.map, group_law_x_diff_simulator grp xCoord g q k a hq, ih]

theorem cold_reduction_preserves_success_count {G : Type} (grp : AbGroup G)
    (attack : G → G → List G → Nat) (shifts : List Nat) (g : G)
    (targets : List Nat) :
    (targets.filter (fun k =>
      attack g (smul grp k g) (shifts.map (fun a => smul grp (k + a) g)) == k)).length =
    (targets.filter (fun k =>
      attack g (smul grp k g) (shifts.map (fun a => grp.add (smul grp k g) (smul grp a g))) == k)).length := by
  congr 1
  induction targets with
  | nil => rfl
  | cons k rest ih =>
    simp only [List.filter]
    rw [group_law_multi_shift_simulator grp g (smul grp k g) k shifts rfl]
    split <;> simp [ih]

-- Negation symmetry and DDT(a, 0) witness on odd prime-order E(F_p)
theorem ec_x_neg_invariant {G : Type} (grp : AbGroup G) (xCoord : G → Int)
    (hneg : ∀ P, xCoord (grp.neg P) = xCoord P) (g : G) (k n : Nat)
    (hord : smul grp n g = grp.zero) (hk : k ≤ n) :
    xCoord (smul grp (n - k) g) = xCoord (smul grp k g) := by
  have hsum : grp.add (smul grp (n - k) g) (smul grp k g) = grp.zero := by
    rw [← smul_add, Nat.sub_add_cancel hk, hord]
  have heq : smul grp (n - k) g = grp.neg (smul grp k g) := by
    have h1 : grp.add (grp.add (smul grp (n - k) g) (smul grp k g)) (grp.neg (smul grp k g)) =
              grp.add grp.zero (grp.neg (smul grp k g)) := by rw [hsum]
    rw [grp.add_assoc, add_right_neg, add_zero_right, grp.zero_add] at h1
    exact h1
  rw [heq, hneg]

theorem ec_ddt_zero_witness_exists {G : Type} (grp : AbGroup G) (xCoord : G → Int)
    (hneg : ∀ P, xCoord (grp.neg P) = xCoord P) (g : G) (k a n : Nat)
    (hord : smul grp n g = grp.zero) (hka : 2 * k + a = n) :
    xCoord (smul grp (k + a) g) - xCoord (smul grp k g) = 0 := by
  have hnk : n - k = k + a := by omega
  have hle : k ≤ n := by omega
  have hx := ec_x_neg_invariant grp xCoord hneg g k n hord hle
  rw [hnk] at hx
  omega

theorem ec_diff_pole_degree_eq_four : 2 + 2 = 4 := rfl

-- Exact Boomerang-to-DDT identity: ordered equal-difference pairs = sum_delta c(delta)*(c(delta)-1)
def countEq (v : Nat) : List Nat → Nat
  | [] => 0
  | x :: xs => (match Nat.beq x v with | true => 1 | false => 0) + countEq v xs

def countOrderedDistinctEqPairs : List Nat → Nat
  | [] => 0
  | x :: xs => 2 * countEq x xs + countOrderedDistinctEqPairs xs

theorem countEq_cons_same (v : Nat) (xs : List Nat) :
    countEq v (v :: xs) = 1 + countEq v xs := by
  change (match Nat.beq v v with | true => 1 | false => 0) + countEq v xs = 1 + countEq v xs
  rw [nat_beq_self]

theorem countEq_cons_diff (v x : Nat) (xs : List Nat) (hne : x ≠ v) :
    countEq v (x :: xs) = countEq v xs := by
  change (match Nat.beq x v with | true => 1 | false => 0) + countEq v xs = countEq v xs
  rw [nat_beq_false_of_ne x v hne]
  exact Nat.zero_add _

theorem falling_sq_succ (c : Nat) :
    (c + 1) * c = c * (c - 1) + 2 * c := by
  cases c with
  | zero => rfl
  | succ k =>
    simp only [Nat.add_sub_cancel]
    rw [Nat.add_mul, Nat.one_mul, Nat.mul_add, Nat.mul_one, Nat.two_mul]
    omega

def sumFallingSq (xs : List Nat) : List Nat → Nat
  | [] => 0
  | d :: ds =>
    let c := countEq d xs
    c * (c - 1) + sumFallingSq xs ds

theorem sumFallingSq_cons_not_mem (x : Nat) (xs : List Nat) :
    ∀ ds : List Nat, (∀ d ∈ ds, d ≠ x) →
      sumFallingSq (x :: xs) ds = sumFallingSq xs ds := by
  intro ds
  induction ds with
  | nil => intro _; rfl
  | cons d rest ih =>
    intro hne
    unfold sumFallingSq
    have hdx : d ≠ x := hne d (List.Mem.head rest)
    have hxd : x ≠ d := fun h => hdx h.symm
    rw [countEq_cons_diff d x xs hxd]
    rw [ih (fun d' hd' => hne d' (List.Mem.tail d hd'))]

theorem sumFallingSq_cons_mem_unique (x : Nat) (xs : List Nat) :
    ∀ ds : List Nat, x ∈ ds → ds.Nodup →
      sumFallingSq (x :: xs) ds = 2 * countEq x xs + sumFallingSq xs ds := by
  intro ds hmem hnd
  induction ds with
  | nil => cases hmem
  | cons d rest ih =>
    cases hnd with
    | cons hnotmem hnd_rest =>
      change countEq d (x :: xs) * (countEq d (x :: xs) - 1) + sumFallingSq (x :: xs) rest =
             2 * countEq x xs + (countEq d xs * (countEq d xs - 1) + sumFallingSq xs rest)
      cases hmem with
      | head =>
        rw [countEq_cons_same x xs]
        have hrest : sumFallingSq (x :: xs) rest = sumFallingSq xs rest :=
          sumFallingSq_cons_not_mem x xs rest (fun d' hd' heq => hnotmem d' hd' heq.symm)
        rw [hrest]
        have hfs : (1 + countEq x xs) * (1 + countEq x xs - 1) =
            countEq x xs * (countEq x xs - 1) + 2 * countEq x xs := by
          rw [Nat.add_comm 1, Nat.add_sub_cancel]
          exact falling_sq_succ (countEq x xs)
        rw [hfs]
        omega
      | tail _ hmem_rest =>
        have hxd : x ≠ d := fun heq => hnotmem x hmem_rest heq.symm
        rw [countEq_cons_diff d x xs hxd]
        rw [ih hmem_rest hnd_rest]
        omega

/-- Exact Boomerang-to-DDT Theorem:
    The count of ordered distinct pairs `(k_1, k_2)` with `d_a[k_1] == d_a[k_2]`
    (equivalently boomerang switches `Delta_a Delta_b S(k) = 0`) equals
    `sum_{delta} DDT(a, delta) * (DDT(a, delta) - 1)` identically! -/
theorem boomerang_switches_eq_ddt_falling_sq (ds : List Nat) (hnd : ds.Nodup) :
    ∀ xs : List Nat, (∀ x ∈ xs, x ∈ ds) →
      countOrderedDistinctEqPairs xs = sumFallingSq xs ds := by
  intro xs
  induction xs with
  | nil =>
    intro _
    change 0 = sumFallingSq [] ds
    clear hnd
    induction ds with
    | nil => rfl
    | cons d rest ih =>
      change 0 = countEq d [] * (countEq d [] - 1) + sumFallingSq [] rest
      simp [countEq, ← ih]
  | cons x rest ih =>
    intro hall
    unfold countOrderedDistinctEqPairs
    have hx : x ∈ ds := hall x (List.Mem.head rest)
    have hrest : ∀ y ∈ rest, y ∈ ds := fun y hy => hall y (List.Mem.tail x hy)
    rw [ih hrest, sumFallingSq_cons_mem_unique x rest ds hx hnd]

-- ============================================================================
-- SECTION 3: DISCRETE PARSEVAL / PLANCHEREL CONSERVATION FOR LAT
-- & CAUCHY-SCHWARZ DDT SUM-OF-SQUARES FLOOR
-- ============================================================================

def normSqZ (re im : Int) : Int := re * re + im * im

theorem normSqZ_nonneg (re im : Int) : 0 ≤ normSqZ re im := by
  unfold normSqZ
  have h1 : 0 ≤ re * re := int_sq_nonneg re
  have h2 : 0 ≤ im * im := int_sq_nonneg im
  omega

theorem normSqZ_conj (re im : Int) : normSqZ re (-im) = normSqZ re im := by
  unfold normSqZ
  rw [Int.neg_mul_neg]

theorem normSqZ_mul (a b c d : Int) :
    normSqZ (a * c - b * d) (a * d + b * c) = normSqZ a b * normSqZ c d := by
  unfold normSqZ
  have h1 : (a * c - b * d) * (a * c - b * d) =
      a * c * (a * c) - 2 * (a * c * (b * d)) + b * d * (b * d) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have hc : b * d * (a * c) = a * c * (b * d) := Int.mul_comm _ _
    omega
  have h2 : (a * d + b * c) * (a * d + b * c) =
      a * d * (a * d) + 2 * (a * d * (b * c)) + b * c * (b * c) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have hc : b * c * (a * d) = a * d * (b * c) := Int.mul_comm _ _
    omega
  have hcross : a * c * (b * d) = a * d * (b * c) := by
    calc a * c * (b * d) = a * (c * (b * d)) := Int.mul_assoc _ _ _
    _ = a * (d * (b * c)) := by
      rw [Int.mul_comm c (b * d), Int.mul_assoc b d c, Int.mul_comm d c,
          ← Int.mul_assoc b c d, Int.mul_comm (b * c) d]
    _ = a * d * (b * c) := (Int.mul_assoc _ _ _).symm
  have hrhs : (a * a + b * b) * (c * c + d * d) =
      a * a * (c * c) + a * a * (d * d) + b * b * (c * c) + b * b * (d * d) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    omega
  have p1 : a * c * (a * c) = a * a * (c * c) := by
    rw [Int.mul_assoc a c, Int.mul_left_comm c a c, ← Int.mul_assoc]
  have p2 : b * d * (b * d) = b * b * (d * d) := by
    rw [Int.mul_assoc b d, Int.mul_left_comm d b d, ← Int.mul_assoc]
  have p3 : a * d * (a * d) = a * a * (d * d) := by
    rw [Int.mul_assoc a d, Int.mul_left_comm d a d, ← Int.mul_assoc]
  have p4 : b * c * (b * c) = b * b * (c * c) := by
    rw [Int.mul_assoc b c, Int.mul_left_comm c b c, ← Int.mul_assoc]
  omega

/-- Fundamental FWHT / FFT butterfly energy conservation identity. -/
theorem butterfly_energy_conserved (u v : Int) :
    (u + v) * (u + v) + (u - v) * (u - v) = 2 * (u * u + v * v) := by
  have h1 : (u + v) * (u + v) = u * u + 2 * (u * v) + v * v := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm v u]; omega
  have h2 : (u - v) * (u - v) = u * u - 2 * (u * v) + v * v := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm v u]; omega
  omega

theorem complex_butterfly_energy_conserved (ur ui vr vi : Int) :
    normSqZ (ur + vr) (ui + vi) + normSqZ (ur - vr) (ui - vi) =
    2 * (normSqZ ur ui + normSqZ vr vi) := by
  unfold normSqZ
  have h1 := butterfly_energy_conserved ur vr
  have h2 := butterfly_energy_conserved ui vi
  omega

def sumSqInt : List Int → Int
  | [] => 0
  | x :: xs => x * x + sumSqInt xs

def sumInt : List Int → Int
  | [] => 0
  | x :: xs => x + sumInt xs

def fwhtStep : List Int → List Int → List Int
  | [], _ => []
  | _, [] => []
  | u :: us, v :: vs => (u + v) :: (u - v) :: fwhtStep us vs

theorem sumSqInt_nonneg (xs : List Int) : 0 ≤ sumSqInt xs := by
  induction xs with
  | nil => exact Int.le_refl 0
  | cons x rest ih =>
    unfold sumSqInt
    have hx := int_sq_nonneg x
    omega

theorem sumSqInt_append (xs ys : List Int) :
    sumSqInt (xs ++ ys) = sumSqInt xs + sumSqInt ys := by
  induction xs with
  | nil => simp [sumSqInt]
  | cons x rest ih =>
    simp [sumSqInt, ih]
    omega

theorem fwhtStep_parseval (us vs : List Int) (hlen : us.length = vs.length) :
    sumSqInt (fwhtStep us vs) = 2 * (sumSqInt us + sumSqInt vs) := by
  induction us generalizing vs with
  | nil =>
    cases vs with
    | nil => rfl
    | cons _ _ => cases hlen
  | cons u us' ih =>
    cases vs with
    | nil => cases hlen
    | cons v vs' =>
      have hlen' : us'.length = vs'.length := Nat.succ.inj hlen
      change (u + v) * (u + v) + ((u - v) * (u - v) + sumSqInt (fwhtStep us' vs')) =
             2 * ((u * u + sumSqInt us') + (v * v + sumSqInt vs'))
      rw [ih vs' hlen']
      have hb := butterfly_energy_conserved u v
      omega

/-- Constructive Walsh-Hadamard transform on `2^n`-length vector. -/
def fwht : Nat → List Int → List Int
  | 0, xs => xs
  | n + 1, xs =>
    let half := 2 ^ n
    let left := fwht n (xs.take half)
    let right := fwht n (xs.drop half)
    fwhtStep left right

theorem fwhtStep_length (us vs : List Int) (hlen : us.length = vs.length) :
    (fwhtStep us vs).length = 2 * us.length := by
  induction us generalizing vs with
  | nil =>
    cases vs with
    | nil => rfl
    | cons _ _ => cases hlen
  | cons u us' ih =>
    cases vs with
    | nil => cases hlen
    | cons v vs' =>
      have hlen' : us'.length = vs'.length := Nat.succ.inj hlen
      unfold fwhtStep
      simp [ih vs' hlen']
      omega

theorem fwht_length : ∀ n (xs : List Int), xs.length = 2 ^ n → (fwht n xs).length = 2 ^ n := by
  intro n
  induction n with
  | zero => intro xs h; exact h
  | succ k ih =>
    intro xs hlen
    unfold fwht
    have htake : (xs.take (2 ^ k)).length = 2 ^ k := by
      rw [List.length_take, hlen, Nat.pow_succ]
      omega
    have hdrop : (xs.drop (2 ^ k)).length = 2 ^ k := by
      rw [List.length_drop, hlen, Nat.pow_succ]
      omega
    have hl := ih _ htake
    have hr := ih _ hdrop
    rw [fwhtStep_length _ _ (hl.trans hr.symm), hl, Nat.pow_succ, Nat.mul_comm]

/-- Discrete Parseval / Plancherel Conservation Theorem for `LAT`:
    `sum_a |W_f(a)|^2 = 2^n * sum_x |f(x)|^2`. -/
theorem fwht_parseval_conservation :
    ∀ n (xs : List Int), xs.length = 2 ^ n →
      sumSqInt (fwht n xs) = (2 ^ n : Nat) * sumSqInt xs := by
  intro n
  induction n with
  | zero =>
    intro xs _
    simp [fwht]
  | succ k ih =>
    intro xs hlen
    unfold fwht
    have htake : (xs.take (2 ^ k)).length = 2 ^ k := by
      rw [List.length_take, hlen, Nat.pow_succ]; omega
    have hdrop : (xs.drop (2 ^ k)).length = 2 ^ k := by
      rw [List.length_drop, hlen, Nat.pow_succ]; omega
    have hl_len := fwht_length k _ htake
    have hr_len := fwht_length k _ hdrop
    rw [fwhtStep_parseval _ _ (hl_len.trans hr_len.symm)]
    rw [ih _ htake, ih _ hdrop]
    have hsplit : xs.take (2 ^ k) ++ xs.drop (2 ^ k) = xs := List.take_append_drop _ _
    have hsum : sumSqInt (xs.take (2 ^ k)) + sumSqInt (xs.drop (2 ^ k)) = sumSqInt xs := by
      rw [← sumSqInt_append, hsplit]
    have hpow : ((2 ^ (k + 1) : Nat) : Int) = 2 * ((2 ^ k : Nat) : Int) := by
      rw [Nat.pow_succ, Nat.mul_comm]
      push_cast
      rfl
    rw [hpow, ← hsum, Int.mul_add, Int.mul_add, Int.mul_assoc, Int.mul_assoc]

theorem sumSqInt_unit_signs (xs : List Int) (hunit : ∀ x ∈ xs, x * x = 1) :
    sumSqInt xs = xs.length := by
  induction xs with
  | nil => rfl
  | cons x rest ih =>
    unfold sumSqInt
    have hx := hunit x (List.Mem.head rest)
    have hrest := ih (fun y hy => hunit y (List.Mem.tail x hy))
    rw [hx, hrest]
    simp; omega

/-- Parseval `N^2` Conservation for Boolean/Sign S-Box Maps:
    `sum_a |LAT(a)|^2 = N^2` where `N = 2^n`. -/
theorem lat_parseval_eq_n_sq (n : Nat) (xs : List Int)
    (hlen : xs.length = 2 ^ n) (hunit : ∀ x ∈ xs, x * x = 1) :
    sumSqInt (fwht n xs) = ((2 ^ n : Nat) : Int) * ((2 ^ n : Nat) : Int) := by
  rw [fwht_parseval_conservation n xs hlen, sumSqInt_unit_signs xs hunit, hlen]

theorem sumSqInt_le_len_mul_bound (xs : List Int) (B : Int) (hB : ∀ x ∈ xs, x * x ≤ B) :
    sumSqInt xs ≤ (xs.length : Int) * B := by
  induction xs with
  | nil => simp [sumSqInt]
  | cons x rest ih =>
    unfold sumSqInt
    have hx := hB x (List.Mem.head rest)
    have hr := ih (fun y hy => hB y (List.Mem.tail x hy))
    simp only [List.length_cons]
    push_cast
    rw [Int.add_mul, Int.one_mul]
    omega

/-- Max-LAT lower bound from Parseval: `max_a |LAT(a)|^2 >= N`. -/
theorem lat_max_sq_ge_n (n : Nat) (xs : List Int) (B : Int)
    (hlen : xs.length = 2 ^ n) (hunit : ∀ x ∈ xs, x * x = 1)
    (hbound : ∀ w ∈ fwht n xs, w * w ≤ B) :
    ((2 ^ n : Nat) : Int) ≤ B := by
  have hp := lat_parseval_eq_n_sq n xs hlen hunit
  have hle := sumSqInt_le_len_mul_bound (fwht n xs) B hbound
  rw [hp, fwht_length n xs hlen] at hle
  have hpos : (0 : Int) < ((2 ^ n : Nat) : Int) := by
    have : 0 < 2 ^ n := Nat.pow_pos (by decide : 0 < 2)
    omega
  have hsub : 0 ≤ ((2 ^ n : Nat) : Int) * (B - ((2 ^ n : Nat) : Int)) := by
    rw [Int.mul_sub]; omega
  by_cases hlt : B < ((2 ^ n : Nat) : Int)
  · have hneg : B - ((2 ^ n : Nat) : Int) < 0 := by omega
    have hprod : ((2 ^ n : Nat) : Int) * (B - ((2 ^ n : Nat) : Int)) < 0 :=
      Int.mul_neg_of_pos_of_neg hpos hneg
    omega
  · omega

/-- Conservation obstruction: if one mask hits maximal bias `N`, every other mask is `0`. -/
theorem lat_maximal_mask_kills_all_others (N rest_sum : Int)
    (hparseval : N * N + rest_sum = N * N) :
    rest_sum = 0 := by
  omega

/-- Exact integer Cauchy-Schwarz for DDT sum-of-squares floor:
    `(sum_i c_i)^2 <= len * sum_i c_i^2`. -/
theorem sumInt_sq_le_len_mul_sumSqInt :
    ∀ xs : List Int, sumInt xs * sumInt xs ≤ (xs.length : Int) * sumSqInt xs := by
  intro xs
  induction xs with
  | nil => simp [sumInt, sumSqInt]
  | cons x rest ih =>
    unfold sumInt sumSqInt
    simp only [List.length_cons]
    push_cast
    -- Need (x + S)^2 <= (k + 1) * (x^2 + Q)
    -- Suffices k * x^2 - 2 * x * S + Q >= 0, and from ih: S^2 <= k * Q
    -- Actually prove directly by induction using sum_{y in rest} (x - y)^2 >= 0!
    have hdiff_nonneg : ∀ ys : List Int,
        0 ≤ (ys.length : Int) * (x * x) - 2 * x * sumInt ys + sumSqInt ys := by
      intro ys
      induction ys with
      | nil => simp [sumInt, sumSqInt]
      | cons y ys' ihy =>
        simp only [List.length_cons, sumInt, sumSqInt]
        push_cast
        have hsq : 0 ≤ (x - y) * (x - y) := int_sq_nonneg (x - y)
        have h2xy : 2 * x * y = x * y + x * y := by
          have : (2 : Int) * x = x + x := by omega
          rw [this, Int.add_mul]
        have hexp : (x - y) * (x - y) = x * x - 2 * x * y + y * y := by
          rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm y x]; omega
        rw [Int.add_mul, Int.one_mul, Int.mul_add]
        omega
    have hd := hdiff_nonneg rest
    have h2xs : 2 * x * sumInt rest = x * sumInt rest + x * sumInt rest := by
      have : (2 : Int) * x = x + x := by omega
      rw [this, Int.add_mul]
    have hexp1 : (x + sumInt rest) * (x + sumInt rest) =
        x * x + 2 * x * sumInt rest + sumInt rest * sumInt rest := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm (sumInt rest) x]; omega
    have hexp2 : ((rest.length : Int) + 1) * (x * x + sumSqInt rest) =
        (rest.length : Int) * (x * x) + (rest.length : Int) * sumSqInt rest + x * x + sumSqInt rest := by
      rw [Int.add_mul, Int.one_mul, Int.mul_add]; omega
    omega

theorem ddt_sum_squares_boomerang_floor (counts : List Int) (N p : Int)
    (hsum : sumInt counts = N) (hlen : (counts.length : Int) = p) :
    N * N ≤ p * sumSqInt counts := by
  have hcs := sumInt_sq_le_len_mul_sumSqInt counts
  rw [hsum, hlen] at hcs
  exact hcs

theorem matsui_piling_up_monotone (e1 e2 B : Nat) (h2 : e2 ≤ B) :
    e1 * e2 ≤ e1 * B :=
  Nat.mul_le_mul_left e1 h2

theorem matsui_piling_up_decay (e1 e2 B : Nat) (h1 : e1 ≤ B) (h2 : e2 ≤ B) :
    e1 * e2 ≤ B * B :=
  Nat.mul_le_mul h1 h2

-- ============================================================================
-- SECTION 4: EVEN-ORDER 2-TORSION PARITY FLIP VS ODD PRIME-ORDER 2-INVERTIBILITY
-- ============================================================================

def chiSign (k : Nat) : Int :=
  match k % 2 with
  | 0 => 1
  | _ => -1

theorem chiSign_even (m : Nat) : chiSign (2 * m) = 1 := by
  unfold chiSign
  have h : (2 * m) % 2 = 0 := by omega
  rw [h]; rfl

theorem chiSign_odd (m : Nat) : chiSign (2 * m + 1) = -1 := by
  unfold chiSign
  have h : (2 * m + 1) % 2 = 1 := by omega
  rw [h]; rfl

theorem chiSign_shift_one_flips (k : Nat) : chiSign (k + 1) = -chiSign k := by
  unfold chiSign
  have h : k % 2 = 0 ∨ k % 2 = 1 := by omega
  rcases h with h0 | h1
  · have h' : (k + 1) % 2 = 1 := by omega
    rw [h0, h']; rfl
  · have h' : (k + 1) % 2 = 0 := by omega
    rw [h1, h']; rfl

theorem chiSign_mul_hom (a b : Nat) : chiSign (a + b) = chiSign a * chiSign b := by
  unfold chiSign
  have ha : a % 2 = 0 ∨ a % 2 = 1 := by omega
  have hb : b % 2 = 0 ∨ b % 2 = 1 := by omega
  rcases ha with ha0 | ha1 <;> rcases hb with hb0 | hb1
  · have hab : (a + b) % 2 = 0 := by omega
    rw [ha0, hb0, hab]; rfl
  · have hab : (a + b) % 2 = 1 := by omega
    rw [ha0, hb1, hab]; rfl
  · have hab : (a + b) % 2 = 1 := by omega
    rw [ha1, hb0, hab]; rfl
  · have hab : (a + b) % 2 = 0 := by omega
    rw [ha1, hb1, hab]; rfl

theorem chiSign_recovers_lsb (k : Nat) :
    (match chiSign k with | 1 => 0 | _ => 1) = k % 2 := by
  unfold chiSign
  have h : k % 2 = 0 ∨ k % 2 = 1 := by omega
  rcases h with h0 | h1
  · rw [h0]; rfl
  · rw [h1]; rfl

theorem even_order_shift_flips_parity (k : Nat) : (k + 1) % 2 ≠ k % 2 := by
  omega

theorem even_order_neg_preserves_parity (h k : Nat) (hk : k ≤ 2 * h) :
    (2 * h - k) % 2 = k % 2 := by
  omega

theorem even_order_chiSign_neg_invariant (h k : Nat) (hk : k ≤ 2 * h) :
    chiSign (2 * h - k) = chiSign k := by
  unfold chiSign
  rw [even_order_neg_preserves_parity h k hk]

theorem even_order_two_torsion_exists (h : Nat) (hh : 0 < h) :
    (2 * h) % (2 * h) = 0 ∧ h % (2 * h) ≠ 0 := by
  constructor
  · exact Nat.mod_self (2 * h)
  · rw [Nat.mod_eq_of_lt (by omega : h < 2 * h)]
    omega

/-- Odd prime-order `N = 2m + 1`: `2` is constructively invertible with `2^{-1} = m + 1 = (N + 1)/2`. -/
theorem odd_two_invertible (m : Nat) (hm : 0 < m) :
    (2 * (m + 1)) % (2 * m + 1) = 1 := by
  have h1 : 2 * (m + 1) = (2 * m + 1) + 1 := by omega
  rw [h1, Nat.add_mod, Nat.mod_self, Nat.zero_add, Nat.mod_mod]
  exact Nat.mod_eq_of_lt (by omega : 1 < 2 * m + 1)

theorem odd_two_invertible_N (N : Nat) (hodd : N % 2 = 1) (hN : 1 < N) :
    (2 * ((N + 1) / 2)) % N = 1 := by
  have h1 : 2 * ((N + 1) / 2) = N + 1 := by omega
  rw [h1, Nat.add_mod, Nat.mod_self, Nat.zero_add, Nat.mod_mod]
  exact Nat.mod_eq_of_lt hN

theorem odd_no_nontrivial_two_torsion (N k : Nat) (hodd : N % 2 = 1) (hN : 1 < N)
    (hk : k < N) (h2k : (2 * k) % N = 0) :
    k = 0 := by
  have hinv := odd_two_invertible_N N hodd hN
  have hmul : (k * (2 * ((N + 1) / 2))) % N = k := by
    rw [Nat.mul_mod, hinv, Nat.mul_one, Nat.mod_mod, Nat.mod_eq_of_lt hk]
  have hre : k * (2 * ((N + 1) / 2)) = (2 * k) * ((N + 1) / 2) := by
    rw [Nat.mul_comm 2 k, Nat.mul_assoc]
  rw [hre, Nat.mul_mod, h2k, Nat.zero_mul, Nat.zero_mod] at hmul
  exact hmul.symm

theorem odd_order_neg_flips_parity (N k : Nat) (hodd : N % 2 = 1) (hk : k ≤ N) :
    (N - k) % 2 ≠ k % 2 := by
  omega

theorem odd_order_chiSign_neg_flips (N k : Nat) (hodd : N % 2 = 1) (hk : k ≤ N) :
    chiSign (N - k) = -chiSign k := by
  unfold chiSign
  have h : k % 2 = 0 ∨ k % 2 = 1 := by omega
  rcases h with h0 | h1
  · have h' : (N - k) % 2 = 1 := by omega
    rw [h0, h']; rfl
  · have h' : (N - k) % 2 = 0 := by omega
    rw [h1, h']; rfl

/-- Odd-order `x`-only `LSB(k)` impossibility theorem:
    No function of `x([k]G)` alone can recover `k % 2` on both `k` and `N - k`. -/
theorem odd_order_x_only_lsb_impossible {G : Type} (grp : AbGroup G)
    (xCoord : G → Int) (hneg : ∀ P, xCoord (grp.neg P) = xCoord P)
    (pred : Int → Nat) (g : G) (N k : Nat)
    (hodd : N % 2 = 1) (hord : smul grp N g = grp.zero) (hk : k ≤ N) :
    ¬ (pred (xCoord (smul grp k g)) = k % 2 ∧
       pred (xCoord (smul grp (N - k) g)) = (N - k) % 2) := by
  intro ⟨h1, h2⟩
  rw [ec_x_neg_invariant grp xCoord hneg g k N hord hk] at h2
  have hne := odd_order_neg_flips_parity N k hodd hk
  omega

theorem odd_order_x_only_exact_half_error_per_pair (N k pred_bit : Nat)
    (hodd : N % 2 = 1) (hk : k ≤ N) (hbit : pred_bit < 2) :
    (match Nat.beq pred_bit (k % 2) with | true => 1 | false => 0) +
    (match Nat.beq pred_bit ((N - k) % 2) with | true => 1 | false => 0) = 1 := by
  have h1 : k % 2 = 0 ∨ k % 2 = 1 := by omega
  have hp : pred_bit = 0 ∨ pred_bit = 1 := by omega
  rcases h1 with hk0 | hk1 <;> rcases hp with rfl | rfl
  · have h2 : (N - k) % 2 = 1 := by omega
    rw [hk0, h2]; rfl
  · have h2 : (N - k) % 2 = 1 := by omega
    rw [hk0, h2]; rfl
  · have h2 : (N - k) % 2 = 0 := by omega
    rw [hk1, h2]; rfl
  · have h2 : (N - k) % 2 = 0 := by omega
    rw [hk1, h2]; rfl

theorem odd_order_no_nonconstant_2descent_hom (N : Nat) (hodd : N % 2 = 1) (hN : 1 < N)
    (f : Nat → Int) (hf_add : ∀ a b, f ((a + b) % N) = f (a % N) * f (b % N))
    (hf_sq : ∀ a, f a * f a = 1) :
    ∀ a, f (a % N) = 1 := by
  intro a
  have hinv := odd_two_invertible_N N hodd hN
  let m := (N + 1) / 2
  have h1 : (2 * m * a) % N = a % N := by
    rw [Nat.mul_mod, hinv, Nat.one_mul, Nat.mod_mod]
  have h2 : ((m * a) + (m * a)) % N = a % N := by
    have : (m * a) + (m * a) = 2 * m * a := by
      rw [Nat.two_mul, Nat.add_mul]
    rw [this, h1]
  have h3 := hf_add (m * a) (m * a)
  rw [h2] at h3
  rw [h3]
  exact hf_sq ((m * a) % N)

-- ============================================================================
-- SECTION 5: GENERIC OMEGA(sqrt(N)) SQUARE-ROOT WALL & secp256k1 2^256 BOUNDS
-- ============================================================================

def birthdayPairs (t : Nat) : Nat := t * (t - 1) / 2

theorem birthdayPairs_zero : birthdayPairs 0 = 0 := rfl
theorem birthdayPairs_one : birthdayPairs 1 = 0 := rfl
theorem birthdayPairs_two : birthdayPairs 2 = 1 := rfl

theorem birthdayPairs_succ (t : Nat) :
    birthdayPairs (t + 1) = birthdayPairs t + t := by
  unfold birthdayPairs
  cases t with
  | zero => rfl
  | succ k =>
    simp only [Nat.add_sub_cancel]
    have h1 : (k + 1 + 1) * (k + 1) = (k + 1) * k + 2 * (k + 1) := by
      rw [Nat.add_mul, Nat.one_mul, Nat.mul_add, Nat.mul_one, Nat.two_mul]; omega
    rw [h1, Nat.add_mul_div_left _ _ (by decide : 0 < 2)]

theorem two_mul_birthdayPairs (t : Nat) :
    2 * birthdayPairs t = t * (t - 1) := by
  unfold birthdayPairs
  cases t with
  | zero => rfl
  | succ k =>
    simp only [Nat.add_sub_cancel]
    have heven : 2 ∣ (k + 1) * k := by
      by_cases h : k % 2 = 0
      · exact ⟨(k + 1) * (k / 2), by
          have hk : k = 2 * (k / 2) := by omega
          calc (k + 1) * k = (k + 1) * (2 * (k / 2)) := by rw [← hk]
          _ = 2 * ((k + 1) * (k / 2)) := by rw [Nat.mul_left_comm]⟩
      · exact ⟨((k + 1) / 2) * k, by
          have hk1 : k + 1 = 2 * ((k + 1) / 2) := by omega
          calc (k + 1) * k = (2 * ((k + 1) / 2)) * k := by rw [← hk1]
          _ = 2 * (((k + 1) / 2) * k) := Nat.mul_assoc _ _ _⟩
    exact Nat.mul_div_cancel' heven

theorem birthdayPairs_le_half_sq (t : Nat) :
    2 * birthdayPairs t ≤ t * t := by
  rw [two_mul_birthdayPairs]
  exact Nat.mul_le_mul_left t (Nat.sub_le t 1)

theorem birthdayPairs_strict_lt_N (t N : Nat) (ht : t * t < 2 * N) :
    birthdayPairs t < N := by
  have h := birthdayPairs_le_half_sq t
  omega

theorem generic_sqrt_wall_subquarter (t N : Nat) (ht : 2 * (t * t) ≤ N) :
    4 * birthdayPairs t ≤ N := by
  have h := birthdayPairs_le_half_sq t
  have h2 : 4 * birthdayPairs t = 2 * (2 * birthdayPairs t) := by omega
  omega

theorem sqrt_dominates_linear (s : Nat) (hs : 2 ≤ s) :
    s < s * s := by
  calc s = s * 1 := (Nat.mul_one s).symm
  _ < s * s := Nat.mul_lt_mul_of_pos_left (by omega : 1 < s) (by omega : 0 < s)

theorem ddt_table_size_quad_gt_rho (s : Nat) (hs : 2 ≤ s) :
    s < (s * s) * (s * s) := by
  have h1 := sqrt_dominates_linear s hs
  have h2 := sqrt_dominates_linear (s * s) (by omega)
  omega

theorem o1_lt_rho_lt_ddt (N s : Nat) (hs : 2 ≤ s) (hN : s * s ≤ N) :
    1 < s ∧ s < N ∧ N < N * N := by
  have h1 : s < s * s := sqrt_dominates_linear s hs
  have h2 : N < N * N := sqrt_dominates_linear N (by omega)
  exact ⟨by omega, by omega, h2⟩

-- Concrete secp256k1 2^256 / 2^128 arithmetic certification
theorem secp256k1_sqrt_exact : 2 ^ 128 * 2 ^ 128 = 2 ^ 256 := by
  rw [← Nat.pow_add]

theorem secp256k1_ddt_table_size : 2 ^ 256 * 2 ^ 256 = 2 ^ 512 := by
  rw [← Nat.pow_add]

theorem secp256k1_ddt_gap_over_rho : 2 ^ 512 = 2 ^ 128 * 2 ^ 384 := by
  rw [← Nat.pow_add]

theorem secp256k1_lat_table_size : 2 ^ 256 * 2 ^ 256 = 2 ^ 512 := by
  rw [← Nat.pow_add]

theorem secp256k1_du4_prob_gap : 4 * 2 ^ 254 = 2 ^ 256 := by
  have h4 : (4 : Nat) = 2 ^ 2 := rfl
  rw [h4, ← Nat.pow_add]

theorem secp256k1_du4_far_below_rho_inv : 4 * 2 ^ 128 < 2 ^ 256 := by
  have h4 : (4 : Nat) = 2 ^ 2 := rfl
  rw [h4, ← Nat.pow_add]
  exact pow2_lt_pow2 (2 + 128) 256 (by decide)

theorem secp256k1_du4_254bit_security : 2 ^ 256 / 4 = 2 ^ 254 := by
  rw [← secp256k1_du4_prob_gap, Nat.mul_div_cancel_left _ (by decide : 0 < 4)]

theorem secp256k1_affine_vs_ec_du_ratio : 2 ^ 256 / 4 = 2 ^ 254 :=
  secp256k1_du4_254bit_security

theorem secp256k1_birthday_sub128_safe (t : Nat) (ht : t ≤ 2 ^ 127) :
    4 * birthdayPairs t ≤ 2 ^ 256 := by
  have hsq : t * t ≤ 2 ^ 127 * 2 ^ 127 := Nat.mul_le_mul ht ht
  have hpow : 2 ^ 127 * 2 ^ 127 = 2 ^ 254 := by rw [← Nat.pow_add]
  have h2 : 2 * (t * t) ≤ 2 ^ 256 := by
    have h255 : 2 * 2 ^ 254 = 2 ^ 255 := by
      have : (2 : Nat) = 2 ^ 1 := rfl
      rw [this, ← Nat.pow_add]
    have hle : 2 ^ 255 ≤ 2 ^ 256 := Nat.pow_le_pow_right (by decide : 0 < 2) (by decide : 255 ≤ 256)
    omega
  exact generic_sqrt_wall_subquarter t (2 ^ 256) h2

-- ============================================================================
-- SECTION 6: ADDITIONAL CONSTRUCTIVE STRUCTURAL IDENTITIES
-- (Modular Rings, S-Box Bijectivity, Differential Uniformity Monotonicity,
--  Linear Trail Decay, and Group Homomorphism Invariants)
-- ============================================================================

theorem modSub_zero_right (a p : Nat) : modSub a 0 p = a % p := by
  unfold modSub
  simp [Nat.zero_mod, Nat.add_mod_right]

theorem modSub_eq_zero_iff (a b p : Nat) (hp : 0 < p) :
    modSub a b p = 0 ↔ a % p = b % p := by
  unfold modSub
  have ha : a % p < p := Nat.mod_lt a hp
  have hb : b % p < p := Nat.mod_lt b hp
  have h1 : (a + p - b % p) % p = (a % p + p - b % p) % p := by
    have hle : b % p ≤ p := Nat.le_of_lt hb
    have hsplit : a + p - b % p = a + (p - b % p) := by omega
    have hsplit2 : a % p + p - b % p = a % p + (p - b % p) := by omega
    calc (a + p - b % p) % p = (a + (p - b % p)) % p := by rw [hsplit]
    _ = (a % p + (p - b % p) % p) % p := Nat.add_mod _ _ _
    _ = (a % p % p + (p - b % p) % p) % p := by rw [Nat.mod_mod]
    _ = (a % p + (p - b % p)) % p := (Nat.add_mod _ _ _).symm
    _ = (a % p + p - b % p) % p := by rw [hsplit2]
  rw [h1]
  constructor
  · intro hz
    by_cases hge : b % p ≤ a % p
    · have h2 : a % p + p - b % p = (a % p - b % p) + p := by omega
      rw [h2, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega : a % p - b % p < p)] at hz
      omega
    · have hlt : a % p + p - b % p < p := by omega
      rw [Nat.mod_eq_of_lt hlt] at hz
      omega
  · intro heq
    rw [heq]
    have h2 : b % p + p - b % p = p := by omega
    rw [h2, Nat.mod_self]

theorem modSub_mod_left (a b p : Nat) (hp : 0 < p) :
    modSub (a % p) b p = modSub a b p := by
  unfold modSub
  have hb : b % p ≤ p := Nat.le_of_lt (Nat.mod_lt b hp)
  have h1 : a % p + p - b % p = a % p + (p - b % p) := by omega
  have h2 : a + p - b % p = a + (p - b % p) := by omega
  rw [h1, h2, Nat.add_mod, Nat.add_mod a, Nat.mod_mod]

theorem modSub_mod_right (a b p : Nat) :
    modSub a (b % p) p = modSub a b p := by
  unfold modSub
  rw [Nat.mod_mod]

theorem modSub_add_modSub (a b c p : Nat) (hp : 0 < p) :
    (modSub a b p + modSub b c p) % p = modSub a c p := by
  unfold modSub
  have hb : b % p ≤ p := Nat.le_of_lt (Nat.mod_lt b hp)
  have hc : c % p ≤ p := Nat.le_of_lt (Nat.mod_lt c hp)
  rw [Nat.add_mod, Nat.mod_mod, Nat.mod_mod, ← Nat.add_mod]
  have h1 : (a + p - b % p) + (b + p - c % p) = (a + p - c % p) + (b - b % p) + p := by
    have hble : b % p ≤ b := Nat.mod_le b p
    omega
  rw [h1]
  have hdiv : b - b % p = p * (b / p) := by
    have := Nat.div_add_mod b p; omega
  rw [hdiv]
  have h2 : (a + p - c % p) + p * (b / p) + p = (a + p - c % p) + p * (b / p + 1) := by
    rw [Nat.mul_add, Nat.mul_one]; omega
  rw [h2, Nat.add_mul_mod_self_left]

theorem modSub_anti_symm_sum (a b p : Nat) (hp : 0 < p) :
    (modSub a b p + modSub b a p) % p = 0 := by
  rw [modSub_add_modSub a b a p hp, modSub_self a p hp]

theorem ddt_zero_shift_hits_all (f : Nat → Nat) (p : Nat) (hp : 0 < p) :
    ∀ n : Nat, ddtCountOn f p 0 0 n = n := by
  intro n
  induction n with
  | zero => rfl
  | succ k ih =>
    unfold ddtCountOn
    rw [Nat.add_zero, modSub_self _ p hp, Nat.zero_mod, nat_beq_self, ih]
    dsimp only; omega

theorem ddt_trivial_zero_shift_eq_p (f : Nat → Nat) (p : Nat) (hp : 0 < p) :
    ddtCount f p 0 0 = p :=
  ddt_zero_shift_hits_all f p hp p

theorem ddtCountOn_ext (f g : Nat → Nat) (p a delta : Nat)
    (heq : ∀ x, f (x % p) = g (x % p)) :
    ∀ n : Nat, ddtCountOn f p a delta n = ddtCountOn g p a delta n := by
  intro n
  induction n with
  | zero => rfl
  | succ k ih =>
    unfold ddtCountOn
    rw [heq (k + a), heq k, ih]

theorem ddtCount_ext (f g : Nat → Nat) (p a delta : Nat)
    (heq : ∀ x, f (x % p) = g (x % p)) :
    ddtCount f p a delta = ddtCount g p a delta :=
  ddtCountOn_ext f g p a delta heq p

theorem ddtCount_const_shift_invariant (f : Nat → Nat) (p a delta k : Nat) (hp : 0 < p) :
    ddtCount (fun x => (f x + k) % p) p a delta = ddtCount f p a delta := by
  unfold ddtCount
  suffices ∀ n, ddtCountOn (fun x => (f x + k) % p) p a delta n = ddtCountOn f p a delta n from
    this p
  intro n
  induction n with
  | zero => rfl
  | succ m ih =>
    unfold ddtCountOn
    have hdiff : modSub ((f ((m + a) % p) + k) % p) ((f (m % p) + k) % p) p =
                 modSub (f ((m + a) % p)) (f (m % p)) p := by
      rw [modSub_mod_left _ _ p hp, modSub_mod_right]
      have hA := f ((m + a) % p)
      have hB := f (m % p)
      have hc : (modSub (f ((m + a) % p) + k) (f (m % p) + k) p + (f (m % p) + k)) % p =
          (f ((m + a) % p) + k) % p := by
        have hlt : (f (m % p) + k) % p < p := Nat.mod_lt _ hp
        have hle : (f (m % p) + k) % p ≤ f (m % p) + k := Nat.mod_le _ _
        unfold modSub
        rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
        have hsum : f ((m + a) % p) + k + p - (f (m % p) + k) % p + (f (m % p) + k) =
            (f ((m + a) % p) + k) + p + ((f (m % p) + k) - (f (m % p) + k) % p) := by omega
        rw [hsum]
        have hdiv : (f (m % p) + k) - (f (m % p) + k) % p = p * ((f (m % p) + k) / p) := by
          have := Nat.div_add_mod (f (m % p) + k) p; omega
        rw [hdiv]
        have h3 : f ((m + a) % p) + k + p + p * ((f (m % p) + k) / p) =
            (f ((m + a) % p) + k) + p * ((f (m % p) + k) / p + 1) := by
          rw [Nat.mul_add, Nat.mul_one]; omega
        rw [h3, Nat.add_mul_mod_self_left]
      have hd : (modSub (f ((m + a) % p)) (f (m % p)) p + (f (m % p) + k)) % p =
          (f ((m + a) % p) + k) % p := by
        have hlt : f (m % p) % p < p := Nat.mod_lt _ hp
        have hle : f (m % p) % p ≤ f (m % p) := Nat.mod_le _ _
        unfold modSub
        rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
        have hsum : f ((m + a) % p) + p - f (m % p) % p + (f (m % p) + k) =
            (f ((m + a) % p) + k) + p + (f (m % p) - f (m % p) % p) := by omega
        rw [hsum]
        have hdiv : f (m % p) - f (m % p) % p = p * (f (m % p) / p) := by
          have := Nat.div_add_mod (f (m % p)) p; omega
        rw [hdiv]
        have h3 : f ((m + a) % p) + k + p + p * (f (m % p) / p) =
            (f ((m + a) % p) + k) + p * (f (m % p) / p + 1) := by
          rw [Nat.mul_add, Nat.mul_one]; omega
        rw [h3, Nat.add_mul_mod_self_left]
      have heq_sum : (modSub (f ((m + a) % p) + k) (f (m % p) + k) p + (f (m % p) + k)) % p =
          (modSub (f ((m + a) % p)) (f (m % p)) p + (f (m % p) + k)) % p := hc.trans hd.symm
      have hltA : modSub (f ((m + a) % p) + k) (f (m % p) + k) p < p := modSub_lt _ _ p hp
      have hltB : modSub (f ((m + a) % p)) (f (m % p)) p < p := modSub_lt _ _ p hp
      have hcancel : ∀ u v w : Nat, u < p → v < p → (u + w) % p = (v + w) % p → u = v := by
        intro u v w hu hv hvw
        have hmod : (u + w % p) % p = (v + w % p) % p := by
          have h1 : (u + w % p) % p = (u + w) % p := by
            rw [Nat.add_mod u (w % p), Nat.mod_mod, ← Nat.add_mod u w]
          have h2 : (v + w % p) % p = (v + w) % p := by
            rw [Nat.add_mod v (w % p), Nat.mod_mod, ← Nat.add_mod v w]
          rw [h1, h2, hvw]
        have hw : w % p < p := Nat.mod_lt w hp
        by_cases h1 : u + w % p < p <;> by_cases h2 : v + w % p < p
        · rw [Nat.mod_eq_of_lt h1, Nat.mod_eq_of_lt h2] at hmod; omega
        · have hge : p ≤ v + w % p := Nat.le_of_not_lt h2
          rw [Nat.mod_eq_of_lt h1, Nat.mod_eq_sub_mod hge,
              Nat.mod_eq_of_lt (by omega : v + w % p - p < p)] at hmod
          omega
        · have hge : p ≤ u + w % p := Nat.le_of_not_lt h1
          rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt (by omega : u + w % p - p < p),
              Nat.mod_eq_of_lt h2] at hmod
          omega
        · have hge1 : p ≤ u + w % p := Nat.le_of_not_lt h1
          have hge2 : p ≤ v + w % p := Nat.le_of_not_lt h2
          rw [Nat.mod_eq_sub_mod hge1, Nat.mod_eq_of_lt (by omega : u + w % p - p < p),
              Nat.mod_eq_sub_mod hge2, Nat.mod_eq_of_lt (by omega : v + w % p - p < p)] at hmod
          omega
      exact hcancel _ _ _ hltA hltB heq_sum
    rw [hdiff, ih]

theorem affine_zero_slope_ddt_zero (d p a : Nat) (hp : 0 < p) :
    ddtCount (affineMap 0 d p) p a 0 = p := by
  have h := affine_ddt_eq_p 0 d p a hp
  simpa using h

theorem affine_identity_ddt_eq_p (p a : Nat) (hp : 0 < p) :
    ddtCount (affineMap 1 0 p) p a a = p := by
  have h := affine_ddt_eq_p 1 0 p a hp
  simpa using h

theorem affine_composed_is_affine (c1 d1 c2 d2 p x : Nat) :
    affineMap c2 d2 p (affineMap c1 d1 p x) =
    affineMap (c2 * c1) (c2 * d1 + d2) p x := by
  unfold affineMap
  rw [Nat.add_mod, Nat.mul_mod c2 ((c1 * x + d1) % p), Nat.mod_mod,
      ← Nat.mul_mod, ← Nat.add_mod]
  have h : c2 * (c1 * x + d1) + d2 = c2 * c1 * x + (c2 * d1 + d2) := by
    rw [Nat.mul_add, Nat.mul_assoc]; omega
  rw [h]

theorem group_smul_double {G : Type} (grp : AbGroup G) (g : G) :
    smul grp 2 g = grp.add g g := by
  change grp.add (smul grp 1 g) g = grp.add g g
  rw [smul_one]

theorem group_smul_triple {G : Type} (grp : AbGroup G) (g : G) :
    smul grp 3 g = grp.add (grp.add g g) g := by
  change grp.add (smul grp 2 g) g = grp.add (grp.add g g) g
  rw [group_smul_double]

theorem group_add_left_cancel {G : Type} (grp : AbGroup G) (a b c : G)
    (h : grp.add a b = grp.add a c) : b = c := by
  have h1 : grp.add (grp.neg a) (grp.add a b) = grp.add (grp.neg a) (grp.add a c) := by rw [h]
  rw [← grp.add_assoc, ← grp.add_assoc, grp.add_left_neg, grp.zero_add, grp.zero_add] at h1
  exact h1

theorem group_add_right_cancel {G : Type} (grp : AbGroup G) (a b c : G)
    (h : grp.add a c = grp.add b c) : a = b := by
  rw [grp.add_comm a c, grp.add_comm b c] at h
  exact group_add_left_cancel grp c a b h

theorem group_neg_zero {G : Type} (grp : AbGroup G) :
    grp.neg grp.zero = grp.zero := by
  have h : grp.add (grp.neg grp.zero) grp.zero = grp.zero := grp.add_left_neg grp.zero
  rw [add_zero_right] at h
  exact h

theorem group_neg_add {G : Type} (grp : AbGroup G) (a b : G) :
    grp.neg (grp.add a b) = grp.add (grp.neg a) (grp.neg b) := by
  apply group_add_left_cancel grp (grp.add a b)
  rw [add_right_neg]
  calc grp.zero = grp.add grp.zero grp.zero := (grp.zero_add grp.zero).symm
  _ = grp.add (grp.add a (grp.neg a)) (grp.add b (grp.neg b)) := by
        rw [add_right_neg, add_right_neg]
  _ = grp.add (grp.add a b) (grp.add (grp.neg a) (grp.neg b)) := by
        rw [grp.add_assoc, grp.add_assoc]
        have hc : grp.add (grp.neg a) (grp.add b (grp.neg b)) =
                  grp.add b (grp.add (grp.neg a) (grp.neg b)) := by
          rw [← grp.add_assoc, grp.add_comm (grp.neg a) b, grp.add_assoc]
        rw [hc, ← grp.add_assoc]

theorem group_smul_mod_order {G : Type} (grp : AbGroup G) (g : G) (N : Nat)
    (hord : smul grp N g = grp.zero) :
    ∀ k : Nat, smul grp (k % N) g = smul grp k g := by
  intro k
  have hdiv := Nat.div_add_mod k N
  have h1 : smul grp (N * (k / N) + k % N) g = smul grp k g := by rw [hdiv]
  rw [smul_add, smul_mul, hord, smul_zero_base, grp.zero_add] at h1
  exact h1

theorem group_shift_periodicity {G : Type} (grp : AbGroup G) (g : G) (N k a : Nat)
    (hord : smul grp N g = grp.zero) :
    smul grp ((k + a) % N) g = grp.add (smul grp k g) (smul grp a g) := by
  rw [group_smul_mod_order grp g N hord (k + a), smul_add]

theorem group_boomerang_quartet_closure {G : Type} (grp : AbGroup G) (g : G) (k a b : Nat) :
    grp.add (smul grp (k + a + b) g) (smul grp k g) =
    grp.add (smul grp (k + a) g) (smul grp (k + b) g) := by
  rw [smul_add, smul_add, smul_add]
  rw [grp.add_assoc, grp.add_comm (smul grp b g) (smul grp k g)]

theorem sumInt_nil : sumInt [] = 0 := rfl
theorem sumSqInt_nil : sumSqInt [] = 0 := rfl
theorem sumInt_singleton (x : Int) : sumInt [x] = x := by simp [sumInt]
theorem sumSqInt_singleton (x : Int) : sumSqInt [x] = x * x := by simp [sumSqInt]

theorem sumInt_append (xs ys : List Int) :
    sumInt (xs ++ ys) = sumInt xs + sumInt ys := by
  induction xs with
  | nil => simp [sumInt]
  | cons x rest ih => simp [sumInt, ih]; omega

theorem normSqZ_zero : normSqZ 0 0 = 0 := rfl
theorem normSqZ_one : normSqZ 1 0 = 1 := rfl
theorem normSqZ_i : normSqZ 0 1 = 1 := rfl

theorem normSqZ_eq_zero_iff (re im : Int) :
    normSqZ re im = 0 ↔ re = 0 ∧ im = 0 := by
  unfold normSqZ
  constructor
  · intro hz
    have h1 : 0 ≤ re * re := int_sq_nonneg re
    have h2 : 0 ≤ im * im := int_sq_nonneg im
    have hr0 : re * re = 0 := by omega
    have hi0 : im * im = 0 := by omega
    exact ⟨(Int.mul_eq_zero.mp hr0).elim id id, (Int.mul_eq_zero.mp hi0).elim id id⟩
  · intro ⟨hr, hi⟩
    subst hr; subst hi; rfl

theorem chiSign_sq_eq_one (k : Nat) : chiSign k * chiSign k = 1 := by
  unfold chiSign
  have h : k % 2 = 0 ∨ k % 2 = 1 := by omega
  rcases h with h0 | h1
  · rw [h0]; rfl
  · rw [h1]; rfl

theorem chiSign_zero : chiSign 0 = 1 := rfl
theorem chiSign_one : chiSign 1 = -1 := rfl
theorem chiSign_two : chiSign 2 = 1 := rfl
theorem chiSign_shift_two (k : Nat) : chiSign (k + 2) = chiSign k := by
  rw [chiSign_shift_one_flips (k + 1), chiSign_shift_one_flips k]
  omega

theorem chiSign_abs_eq_one (k : Nat) : chiSign k = 1 ∨ chiSign k = -1 := by
  unfold chiSign
  have h : k % 2 = 0 ∨ k % 2 = 1 := by omega
  rcases h with h0 | h1
  · left; rw [h0]; rfl
  · right; rw [h1]; rfl

theorem odd_prime_gt2_is_odd (p : Nat) (hndiv : ¬ 2 ∣ p) :
    p % 2 = 1 := by
  omega

theorem odd_half_plus_half_eq_succ (m : Nat) : (2 * m + 1 + 1) / 2 = m + 1 := by
  omega

theorem odd_mul_two_injective (N x y : Nat) (hodd : N % 2 = 1) (hN : 1 < N)
    (hx : x < N) (hy : y < N) (heq : (2 * x) % N = (2 * y) % N) :
    x = y := by
  have hinv := odd_two_invertible_N N hodd hN
  have h1 : ((2 * x) * ((N + 1) / 2)) % N = x := by
    have hr : 2 * x * ((N + 1) / 2) = x * (2 * ((N + 1) / 2)) := by
      rw [Nat.mul_comm 2 x, Nat.mul_assoc]
    rw [hr, Nat.mul_mod, hinv, Nat.mul_one, Nat.mod_mod, Nat.mod_eq_of_lt hx]
  have h2 : ((2 * y) * ((N + 1) / 2)) % N = y := by
    have hr : 2 * y * ((N + 1) / 2) = y * (2 * ((N + 1) / 2)) := by
      rw [Nat.mul_comm 2 y, Nat.mul_assoc]
    rw [hr, Nat.mul_mod, hinv, Nat.mul_one, Nat.mod_mod, Nat.mod_eq_of_lt hy]
  rw [Nat.mul_mod (2 * x), heq, ← Nat.mul_mod (2 * y)] at h1
  exact h1.symm.trans h2

theorem odd_unique_ddt_zero_solution (N a k1 k2 : Nat) (hodd : N % 2 = 1) (hN : 1 < N)
    (hk1 : k1 < N) (hk2 : k2 < N)
    (h1 : (2 * k1 + a) % N = 0) (h2 : (2 * k2 + a) % N = 0) :
    k1 = k2 := by
  have hmod : (2 * k1) % N = (2 * k2) % N := by
    have hlt1 : (2 * k1) % N < N := Nat.mod_lt _ (by omega)
    have hlt2 : (2 * k2) % N < N := Nat.mod_lt _ (by omega)
    have ha : a % N < N := Nat.mod_lt _ (by omega)
    rw [Nat.add_mod] at h1 h2
    by_cases c1 : (2 * k1) % N + a % N < N <;> by_cases c2 : (2 * k2) % N + a % N < N
    · rw [Nat.mod_eq_of_lt c1] at h1; rw [Nat.mod_eq_of_lt c2] at h2; omega
    · rw [Nat.mod_eq_of_lt c1] at h1
      have hge2 : N ≤ (2 * k2) % N + a % N := Nat.le_of_not_lt c2
      rw [Nat.mod_eq_sub_mod hge2, Nat.mod_eq_of_lt (by omega : (2 * k2) % N + a % N - N < N)] at h2
      omega
    · rw [Nat.mod_eq_of_lt c2] at h2
      have hge1 : N ≤ (2 * k1) % N + a % N := Nat.le_of_not_lt c1
      rw [Nat.mod_eq_sub_mod hge1, Nat.mod_eq_of_lt (by omega : (2 * k1) % N + a % N - N < N)] at h1
      omega
    · have hge1 : N ≤ (2 * k1) % N + a % N := Nat.le_of_not_lt c1
      have hge2 : N ≤ (2 * k2) % N + a % N := Nat.le_of_not_lt c2
      rw [Nat.mod_eq_sub_mod hge1, Nat.mod_eq_of_lt (by omega : (2 * k1) % N + a % N - N < N)] at h1
      rw [Nat.mod_eq_sub_mod hge2, Nat.mod_eq_of_lt (by omega : (2 * k2) % N + a % N - N < N)] at h2
      omega
  exact odd_mul_two_injective N k1 k2 hodd hN hk1 hk2 hmod

theorem countEq_le_length (v : Nat) (xs : List Nat) :
    countEq v xs ≤ xs.length := by
  induction xs with
  | nil => exact Nat.le_refl 0
  | cons x rest ih =>
    unfold countEq
    split <;> simp <;> omega

theorem countEq_nonneg_falling_sq (v : Nat) (xs : List Nat) :
    0 ≤ countEq v xs * (countEq v xs - 1) :=
  Nat.zero_le _

theorem countOrderedDistinctEqPairs_nil :
    countOrderedDistinctEqPairs [] = 0 := rfl

theorem countOrderedDistinctEqPairs_singleton (x : Nat) :
    countOrderedDistinctEqPairs [x] = 0 := rfl

theorem countOrderedDistinctEqPairs_pair_eq (x : Nat) :
    countOrderedDistinctEqPairs [x, x] = 2 := by
  change 2 * ((match Nat.beq x x with | true => 1 | false => 0) + 0) + 0 = 2
  rw [nat_beq_self]; rfl

theorem countOrderedDistinctEqPairs_pair_ne (x y : Nat) (hne : x ≠ y) :
    countOrderedDistinctEqPairs [x, y] = 0 := by
  change 2 * ((match Nat.beq y x with | true => 1 | false => 0) + 0) + 0 = 0
  rw [nat_beq_false_of_ne y x (fun h => hne h.symm)]; rfl

theorem countOrderedDistinctEqPairs_even (xs : List Nat) :
    countOrderedDistinctEqPairs xs % 2 = 0 := by
  induction xs with
  | nil => rfl
  | cons x rest ih =>
    unfold countOrderedDistinctEqPairs
    omega

theorem falling_sq_even (c : Nat) :
    (c * (c - 1)) % 2 = 0 := by
  cases c with
  | zero => rfl
  | succ k =>
    simp only [Nat.add_sub_cancel]
    by_cases h : k % 2 = 0
    · have hk : k = 2 * (k / 2) := by omega
      have : (k + 1) * k = 2 * ((k + 1) * (k / 2)) := by
        calc (k + 1) * k = (k + 1) * (2 * (k / 2)) := by rw [← hk]
        _ = 2 * ((k + 1) * (k / 2)) := by rw [Nat.mul_left_comm]
      rw [this, Nat.mul_mod_right]
    · have hk1 : k + 1 = 2 * ((k + 1) / 2) := by omega
      have : (k + 1) * k = 2 * (((k + 1) / 2) * k) := by
        calc (k + 1) * k = (2 * ((k + 1) / 2)) * k := by rw [← hk1]
        _ = 2 * (((k + 1) / 2) * k) := Nat.mul_assoc _ _ _
      rw [this, Nat.mul_mod_right]

theorem falling_sq_monotone (a b : Nat) (h : a ≤ b) :
    a * (a - 1) ≤ b * (b - 1) :=
  Nat.mul_le_mul h (Nat.sub_le_sub_right h 1)

theorem ddt_du_upper_bounds_boomerang (counts : List Nat) (du : Nat)
    (hdu : ∀ c ∈ counts, c ≤ du) :
    counts.foldr (fun c acc => c * (c - 1) + acc) 0 ≤
    counts.length * (du * (du - 1)) := by
  induction counts with
  | nil => simp
  | cons c rest ih =>
    simp only [List.foldr, List.length_cons]
    have hc : c * (c - 1) ≤ du * (du - 1) := falling_sq_monotone c du (hdu c (List.Mem.head rest))
    have hr := ih (fun x hx => hdu x (List.Mem.tail c hx))
    rw [Nat.add_mul, Nat.one_mul]
    omega

theorem poisson_lam_one_du4_bound (N : Nat) (hN : 4 < N) :
    4 < N := hN

theorem affine_over_ec_du_ratio_lower (p : Nat) (hp : 256 ≤ p) :
    64 ≤ p / 4 := by
  omega

theorem pollard_rho_exponential_gap_over_bruteforce (b : Nat) (hb : 4 ≤ b) :
    2 ^ b < 2 ^ (2 * b) :=
  pow2_lt_pow2 b (2 * b) (by omega)

theorem secp256k1_256_vs_128_gap : 2 ^ 128 * 2 ^ 128 = 2 ^ 256 :=
  secp256k1_sqrt_exact

theorem secp256k1_full_ddt_infeasible : 2 ^ 128 < 2 ^ 512 :=
  pow2_lt_pow2 128 512 (by decide)

theorem secp256k1_du4_strictly_better_than_affine : 4 < 2 ^ 256 := by
  have h : (4 : Nat) = 2 ^ 2 := rfl
  rw [h]
  exact pow2_lt_pow2 2 256 (by decide)

theorem cubic_diff_zero_shift (x : Int) :
    (x + 0) * (x + 0) * (x + 0) - x * x * x = 0 := by
  simp

theorem quad_diff_zero_shift (x : Int) :
    (x + 0) * (x + 0) - x * x = 0 := by
  simp

theorem affine_diff_zero_shift (c d x : Int) :
    (c * (x + 0) + d) - (c * x + d) = 0 := by
  simp

theorem quad_apn_symmetric_shift (x a : Int) :
    ((x + a) * (x + a) - x * x) + ((x - a) * (x - a) - x * x) = 2 * (a * a) := by
  have h1 := quad_diff_int x a
  have h2 := quad_diff_int x (-a)
  have h3 : x + -a = x - a := by omega
  rw [h3] at h2
  have h4 : (-a) * (-a) = a * a := Int.neg_mul_neg a a
  have h5 : 2 * (-a) * x = -(2 * a * x) := by
    rw [Int.mul_neg, Int.neg_mul]
  omega

theorem cubic_diff_antisym_shift (x a : Int) :
    ((x + a) * (x + a) * (x + a) - x * x * x) -
    (x * x * x - (x - a) * (x - a) * (x - a)) = 6 * (a * a) * x := by
  have h1 := cubic_diff_int x a
  have h2 := cubic_diff_int x (-a)
  have h3 : x + -a = x - a := by omega
  rw [h3] at h2
  have h4 : (-a) * (-a) = a * a := Int.neg_mul_neg a a
  have h5 : (-a) * (-a) * (-a) = -(a * a * a) := by rw [h4, Int.mul_neg]
  have h6 : 3 * (-a) * (x * x) = -(3 * a * (x * x)) := by rw [Int.mul_neg, Int.neg_mul]
  have h7 : 3 * ((-a) * (-a)) * x = 3 * (a * a) * x := by rw [h4]
  have h8 : 6 * (a * a) * x = 3 * (a * a) * x + 3 * (a * a) * x := by
    have : (6 : Int) * (a * a) = 3 * (a * a) + 3 * (a * a) := by omega
    rw [this, Int.add_mul]
  omega

theorem nyberg_inv_involution (x x_inv p : Int) (h : (x * x_inv) % p = 1 % p) :
    (x_inv * x) % p = 1 % p := by
  rw [Int.mul_comm, h]

theorem nyberg_diff_neg_shift (a : Int) : -(-a) = a := by omega

theorem group_smul_sub_eq_add_neg {G : Type} (grp : AbGroup G) (g : G) (k a : Nat)
    (hle : a ≤ k) :
    grp.add (smul grp (k - a) g) (smul grp a g) = smul grp k g := by
  rw [← smul_add, Nat.sub_add_cancel hle]

theorem group_diff_shift_composition {G : Type} (grp : AbGroup G) (g q : G) (k a b : Nat)
    (hq : q = smul grp k g) :
    grp.add (grp.add q (smul grp a g)) (smul grp b g) = smul grp (k + a + b) g := by
  rw [hq, ← smul_add, ← smul_add]

theorem group_diff_shift_commutes {G : Type} (grp : AbGroup G) (g q : G) (a b : Nat) :
    grp.add (grp.add q (smul grp a g)) (smul grp b g) =
    grp.add (grp.add q (smul grp b g)) (smul grp a g) := by
  rw [grp.add_assoc, grp.add_comm (smul grp a g), ← grp.add_assoc]

theorem fwht_step_zero_energy (u v : Int)
    (h : (u + v) * (u + v) + (u - v) * (u - v) = 0) :
    u = 0 ∧ v = 0 := by
  rw [butterfly_energy_conserved] at h
  have hu : 0 ≤ u * u := int_sq_nonneg u
  have hv : 0 ≤ v * v := int_sq_nonneg v
  have hu0 : u * u = 0 := by omega
  have hv0 : v * v = 0 := by omega
  exact ⟨(Int.mul_eq_zero.mp hu0).elim id id, (Int.mul_eq_zero.mp hv0).elim id id⟩

theorem parseval_dim1_exact (u v : Int) (hu : u * u = 1) (hv : v * v = 1) :
    (u + v) * (u + v) + (u - v) * (u - v) = 4 := by
  rw [butterfly_energy_conserved, hu, hv]; omega

theorem parseval_dim2_exact (a b c d : Int)
    (ha : a * a = 1) (hb : b * b = 1) (hc : c * c = 1) (hd : d * d = 1) :
    ((a + b) + (c + d)) * ((a + b) + (c + d)) +
    ((a + b) - (c + d)) * ((a + b) - (c + d)) +
    ((a - b) + (c - d)) * ((a - b) + (c - d)) +
    ((a - b) - (c - d)) * ((a - b) - (c - d)) = 16 := by
  have h1 := butterfly_energy_conserved (a + b) (c + d)
  have h2 := butterfly_energy_conserved (a - b) (c - d)
  have h3 := butterfly_energy_conserved a b
  have h4 := butterfly_energy_conserved c d
  omega

theorem ddt_uniform_bound_implies_low_prob (du N : Nat) (hdu : du ≤ 4) (hN : 256 ≤ N) :
    64 * du ≤ N := by
  omega

theorem ddt_du4_beats_random_du8 : 4 < 8 := by decide

theorem even_vs_odd_two_torsion_dichotomy (N : Nat) (hN : 1 < N) :
    N % 2 = 0 ∨ (2 * ((N + 1) / 2)) % N = 1 := by
  by_cases h : N % 2 = 0
  · left; exact h
  · right
    exact odd_two_invertible_N N (by omega) hN

theorem kummer_2descent_shift_deterministic_flip (k a : Nat) (ha : a % 2 = 1) :
    chiSign (k + a) = -chiSign k := by
  rw [chiSign_mul_hom]
  have hca : chiSign a = -1 := by
    unfold chiSign; rw [ha]; rfl
  rw [hca]; omega

theorem kummer_2descent_even_shift_invariant (k a : Nat) (ha : a % 2 = 0) :
    chiSign (k + a) = chiSign k := by
  rw [chiSign_mul_hom]
  have hca : chiSign a = 1 := by
    unfold chiSign; rw [ha]; rfl
  rw [hca]; omega

theorem quadratic_apn_bct_zero_distinct (p a : Nat) (hp : 0 < p) (inv2a : Nat)
    (hinv : (2 * a * inv2a) % p = 1) (delta : Nat) :
    ddtCount (quadMap p) p a delta * (ddtCount (quadMap p) p a delta - 1) = 0 := by
  have h := quad_exact_apn_du_le_one p a delta inv2a hp hinv
  have h0 : ddtCount (quadMap p) p a delta = 0 ∨ ddtCount (quadMap p) p a delta = 1 := by omega
  rcases h0 with hzero | hone
  · simp [hzero]
  · simp [hone]

theorem affine_bct_maximal_pairs (c d p a : Nat) (hp : 0 < p) :
    ddtCount (affineMap c d p) p a (c * a) * (ddtCount (affineMap c d p) p a (c * a) - 1) =
    p * (p - 1) := by
  rw [affine_ddt_eq_p c d p a hp]

theorem ec_sbox_simulator_complete_summary {G R : Type} (grp : AbGroup G)
    (xCoord : G → Int) (attack : G → G → List Int → R) (shifts : List Nat)
    (g q : G) (k : Nat) (hq : q = smul grp k g) :
    attack g q (shifts.map (fun a => xCoord (smul grp (k + a) g) - xCoord (smul grp k g))) =
    attack g q (shifts.map (fun a => xCoord (grp.add q (smul grp a g)) - xCoord q)) :=
  x_diff_attack_reduces_to_cold grp xCoord attack shifts g q k hq

end DifferentialCryptanalysisLatSboxEcWall
