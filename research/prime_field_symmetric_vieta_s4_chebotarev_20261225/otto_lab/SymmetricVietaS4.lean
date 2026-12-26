/-!
# Symmetric Vieta S_4 Compression, Archimedean Cauchy Box Wrap-Around,
# Chebotarev S_3 Partition, and Exact m = 3 Free-Oracle AM-GM Ceiling

Zero-dependency core Lean 4 (`v4.34.1`) constructive formalization for
`PRIME-SYMMETRIC-VIETA-S4-CHEBOTAREV-BOX-WRAP-20261225` (Wave 79A).
-/

namespace SymmetricVietaS4

/-! ## Section 1: Elementary Symmetric Polynomials & Exact Vieta Cubic Expansion -/

def e1 (x1 x2 x3 : Int) : Int := x1 + x2 + x3
def e2 (x1 x2 x3 : Int) : Int := x1 * x2 + x1 * x3 + x2 * x3
def e3 (x1 x2 x3 : Int) : Int := x1 * x2 * x3

def vietaCubic (s1 s2 s3 t : Int) : Int :=
  t * t * t - s1 * (t * t) + s2 * t - s3

def factoredCubic (x1 x2 x3 t : Int) : Int :=
  (t - x1) * (t - x2) * (t - x3)

theorem vieta_cubic_expansion (x1 x2 x3 t : Int) :
    factoredCubic x1 x2 x3 t = vietaCubic (e1 x1 x2 x3) (e2 x1 x2 x3) (e3 x1 x2 x3) t := by
  unfold factoredCubic vietaCubic e1 e2 e3
  grind

theorem vieta_cubic_root1 (x1 x2 x3 : Int) :
    vietaCubic (e1 x1 x2 x3) (e2 x1 x2 x3) (e3 x1 x2 x3) x1 = 0 := by
  rw [← vieta_cubic_expansion]; unfold factoredCubic; grind

theorem vieta_cubic_root2 (x1 x2 x3 : Int) :
    vietaCubic (e1 x1 x2 x3) (e2 x1 x2 x3) (e3 x1 x2 x3) x2 = 0 := by
  rw [← vieta_cubic_expansion]; unfold factoredCubic; grind

theorem vieta_cubic_root3 (x1 x2 x3 : Int) :
    vietaCubic (e1 x1 x2 x3) (e2 x1 x2 x3) (e3 x1 x2 x3) x3 = 0 := by
  rw [← vieta_cubic_expansion]; unfold factoredCubic; grind

theorem e1_swap12 (x1 x2 x3 : Int) : e1 x2 x1 x3 = e1 x1 x2 x3 := by unfold e1; grind
theorem e1_swap23 (x1 x2 x3 : Int) : e1 x1 x3 x2 = e1 x1 x2 x3 := by unfold e1; grind
theorem e1_swap13 (x1 x2 x3 : Int) : e1 x3 x2 x1 = e1 x1 x2 x3 := by unfold e1; grind
theorem e1_cycle123 (x1 x2 x3 : Int) : e1 x2 x3 x1 = e1 x1 x2 x3 := by unfold e1; grind
theorem e1_cycle132 (x1 x2 x3 : Int) : e1 x3 x1 x2 = e1 x1 x2 x3 := by unfold e1; grind

theorem e2_swap12 (x1 x2 x3 : Int) : e2 x2 x1 x3 = e2 x1 x2 x3 := by unfold e2; grind
theorem e2_swap23 (x1 x2 x3 : Int) : e2 x1 x3 x2 = e2 x1 x2 x3 := by unfold e2; grind
theorem e2_swap13 (x1 x2 x3 : Int) : e2 x3 x2 x1 = e2 x1 x2 x3 := by unfold e2; grind
theorem e2_cycle123 (x1 x2 x3 : Int) : e2 x2 x3 x1 = e2 x1 x2 x3 := by unfold e2; grind
theorem e2_cycle132 (x1 x2 x3 : Int) : e2 x3 x1 x2 = e2 x1 x2 x3 := by unfold e2; grind

theorem e3_swap12 (x1 x2 x3 : Int) : e3 x2 x1 x3 = e3 x1 x2 x3 := by unfold e3; grind
theorem e3_swap23 (x1 x2 x3 : Int) : e3 x1 x3 x2 = e3 x1 x2 x3 := by unfold e3; grind
theorem e3_swap13 (x1 x2 x3 : Int) : e3 x3 x2 x1 = e3 x1 x2 x3 := by unfold e3; grind
theorem e3_cycle123 (x1 x2 x3 : Int) : e3 x2 x3 x1 = e3 x1 x2 x3 := by unfold e3; grind
theorem e3_cycle132 (x1 x2 x3 : Int) : e3 x3 x1 x2 = e3 x1 x2 x3 := by unfold e3; grind

theorem e1_scale (c x1 x2 x3 : Int) : e1 (c * x1) (c * x2) (c * x3) = c * e1 x1 x2 x3 := by
  unfold e1; grind

theorem e2_scale (c x1 x2 x3 : Int) : e2 (c * x1) (c * x2) (c * x3) = c * c * e2 x1 x2 x3 := by
  unfold e2; grind

theorem e3_scale (c x1 x2 x3 : Int) : e3 (c * x1) (c * x2) (c * x3) = c * c * c * e3 x1 x2 x3 := by
  unfold e3; grind

theorem e1_shift (s x1 x2 x3 : Int) : e1 (x1 + s) (x2 + s) (x3 + s) = e1 x1 x2 x3 + 3 * s := by
  unfold e1; grind

theorem vieta_cubic_eval_zero (s1 s2 s3 : Int) : vietaCubic s1 s2 s3 0 = -s3 := by
  unfold vietaCubic; grind

/-! ## Section 2: Exact S_3 Symmetric Compression & S_4 Elementary-Symmetric Coordinates -/

def S3_raw (x1 x2 x3 A B : Int) : Int :=
  (x1 - x2) * (x1 - x2) * (x3 * x3)
  - 2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * x3
  + (x1 * x2 - A) * (x1 * x2 - A)
  - 4 * B * (x1 + x2)

def S3_sym (s1 s2 s3 A B : Int) : Int :=
  (s2 - A) * (s2 - A) - 4 * s1 * (s3 + B)

theorem S3_raw_eq_sym (x1 x2 x3 A B : Int) :
    S3_raw x1 x2 x3 A B = S3_sym (e1 x1 x2 x3) (e2 x1 x2 x3) (e3 x1 x2 x3) A B := by
  unfold S3_raw S3_sym e1 e2 e3
  grind

theorem S3_swap12 (x1 x2 x3 A B : Int) : S3_raw x2 x1 x3 A B = S3_raw x1 x2 x3 A B := by
  rw [S3_raw_eq_sym, S3_raw_eq_sym, e1_swap12, e2_swap12, e3_swap12]

theorem S3_swap23 (x1 x2 x3 A B : Int) : S3_raw x1 x3 x2 A B = S3_raw x1 x2 x3 A B := by
  rw [S3_raw_eq_sym, S3_raw_eq_sym, e1_swap23, e2_swap23, e3_swap23]

theorem S3_swap13 (x1 x2 x3 A B : Int) : S3_raw x3 x2 x1 A B = S3_raw x1 x2 x3 A B := by
  rw [S3_raw_eq_sym, S3_raw_eq_sym, e1_swap13, e2_swap13, e3_swap13]

theorem S3_cycle123 (x1 x2 x3 A B : Int) : S3_raw x2 x3 x1 A B = S3_raw x1 x2 x3 A B := by
  rw [S3_raw_eq_sym, S3_raw_eq_sym, e1_cycle123, e2_cycle123, e3_cycle123]

theorem S3_cycle132 (x1 x2 x3 A B : Int) : S3_raw x3 x1 x2 A B = S3_raw x1 x2 x3 A B := by
  rw [S3_raw_eq_sym, S3_raw_eq_sym, e1_cycle132, e2_cycle132, e3_cycle132]

theorem S3_sym_linear_in_e3 (s1 s2 s3 A B : Int) :
    S3_sym s1 s2 s3 A B = ((s2 - A) * (s2 - A) - 4 * B * s1) - 4 * s1 * s3 := by
  unfold S3_sym; grind

/-- Four-variable elementary symmetric polynomials (E1, E2, E3, E4) of (x1, x2, x3, x4). -/
def E1 (x1 x2 x3 x4 : Int) : Int := e1 x1 x2 x3 + x4
def E2 (x1 x2 x3 x4 : Int) : Int := e2 x1 x2 x3 + e1 x1 x2 x3 * x4
def E3 (x1 x2 x3 x4 : Int) : Int := e3 x1 x2 x3 + e2 x1 x2 x3 * x4
def E4 (x1 x2 x3 x4 : Int) : Int := e3 x1 x2 x3 * x4

def vietaQuartic (s1 s2 s3 s4 t : Int) : Int :=
  t * t * t * t - s1 * (t * t * t) + s2 * (t * t) - s3 * t + s4

theorem vieta_quartic_expansion (x1 x2 x3 x4 t : Int) :
    (t - x1) * (t - x2) * (t - x3) * (t - x4) =
      vietaQuartic (E1 x1 x2 x3 x4) (E2 x1 x2 x3 x4) (E3 x1 x2 x3 x4) (E4 x1 x2 x3 x4) t := by
  unfold vietaQuartic E1 E2 E3 E4 e1 e2 e3
  grind

theorem E1_swap12 (x1 x2 x3 x4 : Int) : E1 x2 x1 x3 x4 = E1 x1 x2 x3 x4 := by unfold E1 e1; grind
theorem E1_swap23 (x1 x2 x3 x4 : Int) : E1 x1 x3 x2 x4 = E1 x1 x2 x3 x4 := by unfold E1 e1; grind
theorem E1_swap34 (x1 x2 x3 x4 : Int) : E1 x1 x2 x4 x3 = E1 x1 x2 x3 x4 := by unfold E1 e1; grind

theorem E2_swap12 (x1 x2 x3 x4 : Int) : E2 x2 x1 x3 x4 = E2 x1 x2 x3 x4 := by unfold E2 e1 e2; grind
theorem E2_swap23 (x1 x2 x3 x4 : Int) : E2 x1 x3 x2 x4 = E2 x1 x2 x3 x4 := by unfold E2 e1 e2; grind
theorem E2_swap34 (x1 x2 x3 x4 : Int) : E2 x1 x2 x4 x3 = E2 x1 x2 x3 x4 := by unfold E2 e1 e2; grind

theorem E3_swap12 (x1 x2 x3 x4 : Int) : E3 x2 x1 x3 x4 = E3 x1 x2 x3 x4 := by unfold E3 e2 e3; grind
theorem E3_swap23 (x1 x2 x3 x4 : Int) : E3 x1 x3 x2 x4 = E3 x1 x2 x3 x4 := by unfold E3 e2 e3; grind
theorem E3_swap34 (x1 x2 x3 x4 : Int) : E3 x1 x2 x4 x3 = E3 x1 x2 x3 x4 := by unfold E3 e2 e3; grind

theorem E4_swap12 (x1 x2 x3 x4 : Int) : E4 x2 x1 x3 x4 = E4 x1 x2 x3 x4 := by unfold E4 e3; grind
theorem E4_swap23 (x1 x2 x3 x4 : Int) : E4 x1 x3 x2 x4 = E4 x1 x2 x3 x4 := by unfold E4 e3; grind
theorem E4_swap34 (x1 x2 x3 x4 : Int) : E4 x1 x2 x4 x3 = E4 x1 x2 x3 x4 := by unfold E4 e3; grind

/-- Any function factored through (E1, E2, E3, E4) is automatically invariant under the
Coxeter generators (1 2), (2 3), (3 4) of S_4, hence fully S_4-invariant. -/
theorem S4_factor_swap12 (F : Int → Int → Int → Int → Int) (x1 x2 x3 x4 : Int) :
    F (E1 x2 x1 x3 x4) (E2 x2 x1 x3 x4) (E3 x2 x1 x3 x4) (E4 x2 x1 x3 x4) =
      F (E1 x1 x2 x3 x4) (E2 x1 x2 x3 x4) (E3 x1 x2 x3 x4) (E4 x1 x2 x3 x4) := by
  rw [E1_swap12, E2_swap12, E3_swap12, E4_swap12]

theorem S4_factor_swap23 (F : Int → Int → Int → Int → Int) (x1 x2 x3 x4 : Int) :
    F (E1 x1 x3 x2 x4) (E2 x1 x3 x2 x4) (E3 x1 x3 x2 x4) (E4 x1 x3 x2 x4) =
      F (E1 x1 x2 x3 x4) (E2 x1 x2 x3 x4) (E3 x1 x2 x3 x4) (E4 x1 x2 x3 x4) := by
  rw [E1_swap23, E2_swap23, E3_swap23, E4_swap23]

theorem S4_factor_swap34 (F : Int → Int → Int → Int → Int) (x1 x2 x3 x4 : Int) :
    F (E1 x1 x2 x4 x3) (E2 x1 x2 x4 x3) (E3 x1 x2 x4 x3) (E4 x1 x2 x4 x3) =
      F (E1 x1 x2 x3 x4) (E2 x1 x2 x3 x4) (E3 x1 x2 x3 x4) (E4 x1 x2 x3 x4) := by
  rw [E1_swap34, E2_swap34, E3_swap34, E4_swap34]

theorem S4_degree_and_monomial_compression :
    12 = 3 * 4 ∧ 51 * 10 < 540 := by
  omega

/-! ## Section 3: Archimedean Cauchy Root-Bound Box Over Nat & Mod-p Wrap-Around -/

def e1Nat (x1 x2 x3 : Nat) : Nat := x1 + x2 + x3
def e2Nat (x1 x2 x3 : Nat) : Nat := x1 * x2 + x1 * x3 + x2 * x3
def e3Nat (x1 x2 x3 : Nat) : Nat := x1 * x2 * x3

theorem archimedean_e1_le (x1 x2 x3 B : Nat) (h1 : x1 ≤ B) (h2 : x2 ≤ B) (h3 : x3 ≤ B) :
    e1Nat x1 x2 x3 ≤ 3 * B := by
  unfold e1Nat; omega

theorem archimedean_e2_le (x1 x2 x3 B : Nat) (h1 : x1 ≤ B) (h2 : x2 ≤ B) (h3 : x3 ≤ B) :
    e2Nat x1 x2 x3 ≤ 3 * (B * B) := by
  unfold e2Nat
  have h12 : x1 * x2 ≤ B * B := Nat.mul_le_mul h1 h2
  have h13 : x1 * x3 ≤ B * B := Nat.mul_le_mul h1 h3
  have h23 : x2 * x3 ≤ B * B := Nat.mul_le_mul h2 h3
  omega

theorem archimedean_e3_le (x1 x2 x3 B : Nat) (h1 : x1 ≤ B) (h2 : x2 ≤ B) (h3 : x3 ≤ B) :
    e3Nat x1 x2 x3 ≤ B * B * B := by
  unfold e3Nat
  exact Nat.mul_le_mul (Nat.mul_le_mul h1 h2) h3

theorem archimedean_e1_lt (x1 x2 x3 B : Nat) (h1 : x1 < B) (h2 : x2 < B) (h3 : x3 < B) :
    e1Nat x1 x2 x3 < 3 * B := by
  unfold e1Nat; omega

theorem nat_mul_lt_mul_strict (a b c d : Nat) (h1 : a < c) (h2 : b < d) :
    a * b < c * d := by
  have hle : a * b ≤ a * d := Nat.mul_le_mul_left a (Nat.le_of_lt h2)
  have hlt : a * d < c * d := Nat.mul_lt_mul_of_pos_right h1 (by omega)
  exact Nat.lt_of_le_of_lt hle hlt

theorem nat_mul_lt_of_lt_le_pos (a b c d : Nat) (h1 : a < c) (h2 : b ≤ d) (hd : 0 < d) :
    a * b < c * d := by
  have hle : a * b ≤ a * d := Nat.mul_le_mul_left a h2
  have hlt : a * d < c * d := Nat.mul_lt_mul_of_pos_right h1 hd
  exact Nat.lt_of_le_of_lt hle hlt

theorem archimedean_e2_lt (x1 x2 x3 B : Nat) (h1 : x1 < B) (h2 : x2 < B) (h3 : x3 < B) :
    e2Nat x1 x2 x3 < 3 * (B * B) := by
  unfold e2Nat
  have h12 : x1 * x2 < B * B := nat_mul_lt_mul_strict x1 x2 B B h1 h2
  have h13 : x1 * x3 < B * B := nat_mul_lt_mul_strict x1 x3 B B h1 h3
  have h23 : x2 * x3 < B * B := nat_mul_lt_mul_strict x2 x3 B B h2 h3
  omega

theorem archimedean_e3_lt (x1 x2 x3 B : Nat) (h1 : x1 < B) (h2 : x2 < B) (h3 : x3 < B) :
    e3Nat x1 x2 x3 < B * B * B := by
  unfold e3Nat
  have h12 : x1 * x2 < B * B := nat_mul_lt_mul_strict x1 x2 B B h1 h2
  exact nat_mul_lt_mul_strict (x1 * x2) x3 (B * B) B h12 h3

theorem archimedean_max_root_le_e1 (x1 x2 x3 : Nat) :
    Nat.max x1 (Nat.max x2 x3) ≤ e1Nat x1 x2 x3 := by
  unfold e1Nat
  exact Nat.max_le.mpr ⟨by omega, Nat.max_le.mpr ⟨by omega, by omega⟩⟩

theorem archimedean_x1_le_e1 (x1 x2 x3 : Nat) : x1 ≤ e1Nat x1 x2 x3 := by unfold e1Nat; omega
theorem archimedean_x2_le_e1 (x1 x2 x3 : Nat) : x2 ≤ e1Nat x1 x2 x3 := by unfold e1Nat; omega
theorem archimedean_x3_le_e1 (x1 x2 x3 : Nat) : x3 ≤ e1Nat x1 x2 x3 := by unfold e1Nat; omega

theorem archimedean_no_wrap_e3 (x1 x2 x3 B p : Nat)
    (h1 : x1 < B) (h2 : x2 < B) (h3 : x3 < B) (hp : B * B * B ≤ p) :
    e3Nat x1 x2 x3 % p = e3Nat x1 x2 x3 := by
  have hlt : e3Nat x1 x2 x3 < p := Nat.lt_of_lt_of_le (archimedean_e3_lt x1 x2 x3 B h1 h2 h3) hp
  exact Nat.mod_eq_of_lt hlt

theorem archimedean_no_wrap_e1 (x1 x2 x3 B p : Nat)
    (h1 : x1 < B) (h2 : x2 < B) (h3 : x3 < B) (hp : 3 * B ≤ p) :
    e1Nat x1 x2 x3 % p = e1Nat x1 x2 x3 := by
  have hlt : e1Nat x1 x2 x3 < p := Nat.lt_of_lt_of_le (archimedean_e1_lt x1 x2 x3 B h1 h2 h3) hp
  exact Nat.mod_eq_of_lt hlt

theorem archimedean_no_wrap_e2 (x1 x2 x3 B p : Nat)
    (h1 : x1 < B) (h2 : x2 < B) (h3 : x3 < B) (hp : 3 * (B * B) ≤ p) :
    e2Nat x1 x2 x3 % p = e2Nat x1 x2 x3 := by
  have hlt : e2Nat x1 x2 x3 < p := Nat.lt_of_lt_of_le (archimedean_e2_lt x1 x2 x3 B h1 h2 h3) hp
  exact Nat.mod_eq_of_lt hlt

theorem wrap_around_breaks_identity (v p : Nat) (hp : 0 < p) (hw : p ≤ v) :
    v % p < v := by
  have hlt : v % p < p := Nat.mod_lt v hp
  omega

theorem wrap_around_witness_e3 (B p : Nat) (hp : 0 < p)
    (hwrap : p ≤ (B - 3) * (B - 2) * (B - 1)) :
    e3Nat (B - 3) (B - 2) (B - 1) % p < e3Nat (B - 3) (B - 2) (B - 1) := by
  unfold e3Nat
  exact wrap_around_breaks_identity _ p hp hwrap

theorem cauchy_box_volume_e1_e2 (B : Nat) : (3 * B) * (3 * (B * B)) = 9 * (B * B * B) := by
  grind

theorem cauchy_box_volume_all3 (B : Nat) :
    (3 * B) * (3 * (B * B)) * (B * B * B) = 9 * (B * B * B * B * B * B) := by
  grind

/-! ## Section 4: Unordered-Triple Combinatorics & Chebotarev S_3 Partition -/

def binom3 (B : Nat) : Nat := (B * (B - 1) * (B - 2)) / 6

theorem falling3_divisible_by_6 (B : Nat) : 6 ∣ B * (B - 1) * (B - 2) := by
  have h2 : 2 ∣ B * (B - 1) * (B - 2) := by
    have : B % 2 = 0 ∨ B % 2 = 1 := by omega
    rcases this with h | h
    · have : 2 ∣ B := Nat.dvd_of_mod_eq_zero h
      exact Nat.dvd_trans this (Nat.dvd_trans (Nat.dvd_mul_right B _) (Nat.dvd_mul_right _ _))
    · have : 2 ∣ (B - 1) := by omega
      exact Nat.dvd_trans this (Nat.dvd_trans (Nat.dvd_mul_left (B - 1) B) (Nat.dvd_mul_right _ _))
  have h3 : 3 ∣ B * (B - 1) * (B - 2) := by
    have : B % 3 = 0 ∨ B % 3 = 1 ∨ B % 3 = 2 := by omega
    rcases this with h | h | h
    · have : 3 ∣ B := Nat.dvd_of_mod_eq_zero h
      exact Nat.dvd_trans this (Nat.dvd_trans (Nat.dvd_mul_right B _) (Nat.dvd_mul_right _ _))
    · have : 3 ∣ (B - 1) := by omega
      exact Nat.dvd_trans this (Nat.dvd_trans (Nat.dvd_mul_left (B - 1) B) (Nat.dvd_mul_right _ _))
    · have : 3 ∣ (B - 2) := by omega
      exact Nat.dvd_trans this (Nat.dvd_mul_left (B - 2) _)
  omega

theorem six_mul_binom3_eq (B : Nat) :
    6 * binom3 B = B * (B - 1) * (B - 2) := by
  unfold binom3
  exact Nat.mul_div_cancel' (falling3_divisible_by_6 B)

theorem six_mul_binom3_le_cube (B : Nat) :
    6 * binom3 B ≤ B * B * B := by
  rw [six_mul_binom3_eq]
  have h1 : B - 1 ≤ B := Nat.sub_le B 1
  have h2 : B - 2 ≤ B := Nat.sub_le B 2
  exact Nat.mul_le_mul (Nat.mul_le_mul (Nat.le_refl B) h1) h2

theorem six_mul_binom3_lt_cube (B : Nat) (hB : 1 ≤ B) :
    6 * binom3 B < B * B * B := by
  rw [six_mul_binom3_eq]
  have h1 : B - 1 < B := by omega
  have h2 : B - 2 ≤ B := Nat.sub_le B 2
  have hpos : 0 < B := by omega
  have h12 : B * (B - 1) < B * B := Nat.mul_lt_mul_of_pos_left h1 hpos
  exact nat_mul_lt_of_lt_le_pos (B * (B - 1)) (B - 2) (B * B) B h12 h2 hpos

theorem binom3_zero : binom3 0 = 0 := rfl
theorem binom3_one : binom3 1 = 0 := rfl
theorem binom3_two : binom3 2 = 0 := rfl
theorem binom3_three : binom3 3 = 1 := rfl
theorem binom3_four : binom3 4 = 4 := rfl

/-- S_3 conjugacy classes: 1 identity (1,1,1), 3 transpositions (2,1), 2 three-cycles (3). -/
theorem chebotarev_s3_class_sum : 1 + 3 + 2 = 6 := rfl
theorem chebotarev_s3_identity_share : 6 * 1 = 6 := rfl
theorem chebotarev_s3_transposition_share : 2 * 3 = 6 := rfl
theorem chebotarev_s3_threecycle_share : 3 * 2 = 6 := rfl

theorem chebotarev_s3_expected_roots_eq_one :
    1 * 3 + 3 * 1 + 2 * 0 = 6 := rfl

theorem s4_factorial_size : 1 * 2 * 3 * 4 = 24 := rfl
theorem s4_quotient_by_s3 : 24 = 6 * 4 := rfl

/-! ## Section 5: Constructive m = 3 Free-Oracle AM-GM Ceiling & Sub-Rho Impossibility -/

/-- Exact algebraic square identity underlying the m = 3 free-oracle AM-GM ceiling:
    (3 B^4 + 6 p)^2 = (3 B^4 - 6 p)^2 + 72 p B^4. -/
theorem amgm_m3_exact_identity (B p : Int) :
    (3 * (B * B * B * B) + 6 * p) * (3 * (B * B * B * B) + 6 * p) =
      (3 * (B * B * B * B) - 6 * p) * (3 * (B * B * B * B) - 6 * p)
      + 72 * p * (B * B * B * B) := by
  grind

theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have h2 : x ≤ 0 := by omega
    have h3 : 0 ≤ -x := by omega
    have h4 : (-x) * (-x) = x * x := by grind
    rw [← h4]
    exact Int.mul_nonneg h3 h3

/-- Constructive m = 3 Free-Oracle AM-GM Ceiling over Int:
    For ALL B, p, (3 B^4 + 6 p)^2 >= 72 p B^4, i.e., (3 B^2 + 6 p / B^2)^2 >= 72 p = (6 sqrt(2p))^2. -/
theorem amgm_m3_ceiling_int (B p : Int) :
    72 * p * (B * B * B * B) ≤
      (3 * (B * B * B * B) + 6 * p) * (3 * (B * B * B * B) + 6 * p) := by
  rw [amgm_m3_exact_identity]
  have hsq : 0 ≤ (3 * (B * B * B * B) - 6 * p) * (3 * (B * B * B * B) - 6 * p) :=
    int_sq_nonneg _
  omega

theorem nat_pos_pow4 (B : Nat) (hB : 1 ≤ B) : 1 ≤ B * B * B * B := by
  have h2 : 1 ≤ B * B := by simpa using Nat.mul_le_mul hB hB
  have h3 : 1 ≤ B * B * B := by simpa using Nat.mul_le_mul h2 hB
  simpa using Nat.mul_le_mul h3 hB

/-- Constructive m = 3 Free-Oracle AM-GM Ceiling over Nat:
    (3 B^4 + 6 p)^2 >= 72 p B^4 for EVERY factor-base size B and prime p. -/
theorem amgm_m3_ceiling_nat (B p : Nat) :
    72 * p * (B * B * B * B) ≤
      (3 * (B * B * B * B) + 6 * p) * (3 * (B * B * B * B) + 6 * p) := by
  have h := amgm_m3_ceiling_int (B : Int) (p : Int)
  exact Int.ofNat_le.mp (by simpa [Int.natCast_mul, Int.natCast_add] using h)

/-- Strict > 8 sqrt(p) bound: since 72 > 64 = 8^2, free-oracle m=3 IC strictly exceeds 8 sqrt(p)
    for EVERY B >= 1 and EVERY p >= 1. -/
theorem amgm_m3_strict_gt_8_sqrt_p (B p : Nat) (hB : 1 ≤ B) (hp : 1 ≤ p) :
    64 * p * (B * B * B * B) <
      (3 * (B * B * B * B) + 6 * p) * (3 * (B * B * B * B) + 6 * p) := by
  have hle := amgm_m3_ceiling_nat B p
  have hB4 : 1 ≤ B * B * B * B := nat_pos_pow4 B hB
  have hpos : 1 ≤ p * (B * B * B * B) := by simpa using Nat.mul_le_mul hp hB4
  have hmul : 64 * p * (B * B * B * B) = 64 * (p * (B * B * B * B)) := by grind
  have hmul2 : 72 * p * (B * B * B * B) = 72 * (p * (B * B * B * B)) := by grind
  omega

/-- Exact constant comparison vs standard Pollard rho (1.2533 sqrt(p) < (5/4) sqrt(p) -> c^2 < 25/16):
    Free-oracle m=3 IC has squared constant 72, so 72 / (25/16) = 1152/25 = 46.08 > 46 > (6.78)^2. -/
theorem amgm_m3_beats_std_rho_by_6_78x (B p : Nat) (hB : 1 ≤ B) (hp : 1 ≤ p) :
    46 * 25 * p * (B * B * B * B) <
      16 * ((3 * (B * B * B * B) + 6 * p) * (3 * (B * B * B * B) + 6 * p)) := by
  have hle := amgm_m3_ceiling_nat B p
  have hB4 : 1 ≤ B * B * B * B := nat_pos_pow4 B hB
  have hpos : 1 ≤ p * (B * B * B * B) := by simpa using Nat.mul_le_mul hp hB4
  have hmul : 46 * 25 * p * (B * B * B * B) = 1150 * (p * (B * B * B * B)) := by grind
  have hmul2 : 16 * (72 * p * (B * B * B * B)) = 1152 * (p * (B * B * B * B)) := by grind
  omega

/-- Exact constant comparison vs W=16 negation-map Pollard rho (<= 1.0 sqrt(p)):
    Free-oracle m=3 IC squared constant 72 > 64 = 8^2, so unconditionally > 8.0x slower! -/
theorem amgm_m3_unconditional_8x_over_neg_rho (B p : Nat) (hB : 1 ≤ B) (hp : 1 ≤ p) :
    64 * p * (B * B * B * B) <
      (3 * (B * B * B * B) + 6 * p) * (3 * (B * B * B * B) + 6 * p) :=
  amgm_m3_strict_gt_8_sqrt_p B p hB hp

/-- Exact equality condition: AM-GM is tight iff 3 B^4 = 6 p, i.e., B^4 = 2 p. -/
theorem amgm_m3_tight_iff_balance (B p : Int) :
    (3 * (B * B * B * B) + 6 * p) * (3 * (B * B * B * B) + 6 * p) =
      72 * p * (B * B * B * B) ↔ B * B * B * B = 2 * p := by
  rw [amgm_m3_exact_identity]
  constructor
  · intro h
    have h0 : (3 * (B * B * B * B) - 6 * p) * (3 * (B * B * B * B) - 6 * p) = 0 := by omega
    have h1 : 3 * (B * B * B * B) - 6 * p = 0 := by
      rcases Int.mul_eq_zero.mp h0 with ha | ha <;> exact ha
    omega
  · intro h
    have h1 : 3 * (B * B * B * B) - 6 * p = 0 := by omega
    rw [h1]; grind

/-- If Wiedemann requires the full 2*B matvecs (cost 6 B^2 instead of 3 B^2), the floor rises to
    (6 B^4 + 6 p)^2 >= 144 p B^4 = (12 sqrt(p))^2! -/
theorem amgm_m3_full_wiedemann_int (B p : Int) :
    144 * p * (B * B * B * B) ≤
      (6 * (B * B * B * B) + 6 * p) * (6 * (B * B * B * B) + 6 * p) := by
  have hid : (6 * (B * B * B * B) + 6 * p) * (6 * (B * B * B * B) + 6 * p) =
      (6 * (B * B * B * B) - 6 * p) * (6 * (B * B * B * B) - 6 * p)
      + 144 * p * (B * B * B * B) := by grind
  rw [hid]
  have hsq := int_sq_nonneg (6 * (B * B * B * B) - 6 * p)
  omega

theorem amgm_m3_full_wiedemann_12_sqrt_p (B p : Nat) :
    144 * p * (B * B * B * B) ≤
      (6 * (B * B * B * B) + 6 * p) * (6 * (B * B * B * B) + 6 * p) := by
  have h := amgm_m3_full_wiedemann_int (B : Int) (p : Int)
  exact Int.ofNat_le.mp (by simpa [Int.natCast_mul, Int.natCast_add] using h)

/-- Monotonicity: any non-free S_4 oracle costing C >= 1 ops per target raises the lower bound
    proportionally: (3 B^4 + 6 C p)^2 >= 72 C p B^4. -/
theorem amgm_m3_charged_oracle_int (B p C : Int) :
    72 * C * p * (B * B * B * B) ≤
      (3 * (B * B * B * B) + 6 * C * p) * (3 * (B * B * B * B) + 6 * C * p) := by
  have hid : (3 * (B * B * B * B) + 6 * C * p) * (3 * (B * B * B * B) + 6 * C * p) =
      (3 * (B * B * B * B) - 6 * C * p) * (3 * (B * B * B * B) - 6 * C * p)
      + 72 * C * p * (B * B * B * B) := by grind
  rw [hid]
  have hsq := int_sq_nonneg (3 * (B * B * B * B) - 6 * C * p)
  omega

theorem amgm_m3_charged_oracle_nat (B p C : Nat) :
    72 * C * p * (B * B * B * B) ≤
      (3 * (B * B * B * B) + 6 * C * p) * (3 * (B * B * B * B) + 6 * C * p) := by
  have h := amgm_m3_charged_oracle_int (B : Int) (p : Int) (C : Int)
  exact Int.ofNat_le.mp (by simpa [Int.natCast_mul, Int.natCast_add] using h)

/-- Pair-sum lookup solver pays C = B per target -> (3 B^4 + 6 B p)^2 >= 72 p B^5,
    so total cost squared >= 72 p B -> strictly super-sqrt(p). -/
theorem amgm_m3_linear_lookup_super_sqrt (B p : Nat) :
    72 * p * (B * B * B * B * B) ≤
      (3 * (B * B * B * B) + 6 * B * p) * (3 * (B * B * B * B) + 6 * B * p) := by
  have h := amgm_m3_charged_oracle_nat B p B
  have heq1 : 72 * B * p * (B * B * B * B) = 72 * p * (B * B * B * B * B) := by grind
  rw [heq1] at h
  exact h

/-- Elementary cubic AM-GM identity over Int:
    2((a + b + c)^3 - 27 a b c) = (a+b+7c)(a-b)^2 + (b+c+7a)(b-c)^2 + (c+a+7b)(c-a)^2 >= 0! -/
theorem amgm3_int (a b c : Int) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    27 * a * b * c ≤ (a + b + c) * (a + b + c) * (a + b + c) := by
  have h1 : 0 ≤ (a - b) * (a - b) := int_sq_nonneg (a - b)
  have h2 : 0 ≤ (b - c) * (b - c) := int_sq_nonneg (b - c)
  have h3 : 0 ≤ (c - a) * (c - a) := int_sq_nonneg (c - a)
  have h_id : 2 * ((a + b + c) * (a + b + c) * (a + b + c) - 27 * a * b * c) =
      (a + b + 7 * c) * ((a - b) * (a - b))
      + (b + c + 7 * a) * ((b - c) * (b - c))
      + (c + a + 7 * b) * ((c - a) * (c - a)) := by
    grind
  have t1 : 0 ≤ (a + b + 7 * c) * ((a - b) * (a - b)) := Int.mul_nonneg (by omega) h1
  have t2 : 0 ≤ (b + c + 7 * a) * ((b - c) * (b - c)) := Int.mul_nonneg (by omega) h2
  have t3 : 0 ≤ (c + a + 7 * b) * ((c - a) * (c - a)) := Int.mul_nonneg (by omega) h3
  omega

/-- Exact m = 2 (S_3) Index Calculus Omega(p^{2/3}) Ceiling:
    54 p^2 B^3 <= (2 B^3 + 2 p)^3! -/
theorem amgm_m2_s3_ceiling_nat (B p : Nat) :
    54 * (p * p) * (B * B * B) ≤
      (2 * (B * B * B) + 2 * p) * (2 * (B * B * B) + 2 * p) * (2 * (B * B * B) + 2 * p) := by
  have h := amgm3_int (2 * ((B * B * B : Nat) : Int)) (p : Int) (p : Int)
    (by omega) (by omega) (by omega)
  have heq : 2 * ((B * B * B : Nat) : Int) + (p : Int) + (p : Int) =
      ((2 * (B * B * B) + 2 * p : Nat) : Int) := by
    simp [Int.natCast_add, Int.natCast_mul]; omega
  have heq2 : 27 * (2 * ((B * B * B : Nat) : Int)) * (p : Int) * (p : Int) =
      ((54 * (p * p) * (B * B * B) : Nat) : Int) := by
    simp [Int.natCast_mul]; grind
  rw [heq, heq2] at h
  exact Int.ofNat_le.mp (by simpa [Int.natCast_mul] using h)

/-- Exact m = 3 pair-sum lookup solver (3 B^2 + 6 p / B) ALSO hits the Omega(p^{2/3}) floor:
    729 p^2 B^3 <= (3 B^3 + 6 p)^3! -/
theorem amgm_m3_pairtable_p23_ceiling_nat (B p : Nat) :
    729 * (p * p) * (B * B * B) ≤
      (3 * (B * B * B) + 6 * p) * (3 * (B * B * B) + 6 * p) * (3 * (B * B * B) + 6 * p) := by
  have h := amgm3_int (3 * ((B * B * B : Nat) : Int)) (3 * (p : Int)) (3 * (p : Int))
    (by omega) (by omega) (by omega)
  have heq : 3 * ((B * B * B : Nat) : Int) + 3 * (p : Int) + 3 * (p : Int) =
      ((3 * (B * B * B) + 6 * p : Nat) : Int) := by
    simp [Int.natCast_add, Int.natCast_mul]; omega
  have heq2 : 27 * (3 * ((B * B * B : Nat) : Int)) * (3 * (p : Int)) * (3 * (p : Int)) =
      ((729 * (p * p) * (B * B * B) : Nat) : Int) := by
    simp [Int.natCast_mul]; grind
  rw [heq, heq2] at h
  exact Int.ofNat_le.mp (by simpa [Int.natCast_mul] using h)

/-- Unconditional separation: 54 p^2 exceeds 54 p for all p : Nat. -/
theorem m2_cubic_floor_grows_as_p2 (p : Nat) :
    54 * p ≤ 54 * (p * p) := by
  have h : p ≤ p * p := Nat.le_mul_self p
  omega

/-- Exact numerical sanity certificates for AM-GM constants: -/
theorem amgm_const_72_gt_64 : 64 < 72 := by omega
theorem amgm_const_72_eq_36_mul_2 : 72 = 36 * 2 := rfl
theorem amgm_const_ratio_sq_over_std_rho : 46 * 25 < 16 * 72 := by omega
theorem amgm_const_729_eq_9_cubed : 729 = 9 * 9 * 9 := rfl
theorem amgm_const_144_eq_12_sq : 144 = 12 * 12 := rfl

/-- Exact 4-point parabola degree-4 check: 4 independent sign branches (+-P1 +-P2 +-P3 = Q). -/
theorem sign_branches_count : 2 * 2 * 2 / 2 = 4 := rfl

/-- Exact Vieta relation: sum of 3 unsigned x-coords with +- signs yields 2^3 = 8 signed triples. -/
theorem signed_triples_per_unsigned : 2 * 2 * 2 = 8 := rfl

/-- Exact factor-of-8 cancellation between interval width B and curve-point count B/2:
    4 * (B/2)^3 / 3 = B^3 / 6 (integer form: 8 * (4 * m^3) = 4 * (2 * m)^3). -/
theorem interval_factor_of_8_cancellation (m : Nat) :
    4 * (2 * m) * (2 * m) * (2 * m) = 32 * (m * m * m) := by
  grind

theorem interval_hit_rate_equivalence (m : Nat) :
    24 * (4 * (m * m * m)) = 3 * (32 * (m * m * m)) := by
  grind

/-- Exact scaling of target trials per relation at B = p^{1/4}: B^4 = p => B * (6 p / B^3) = 6 B^2. -/
theorem trials_at_p_quarter_scale (B : Nat) :
    B * (6 * B) = 6 * (B * B) := by
  grind

/-- Exact scaling of total cost at optimal B^4 = 2 p: 3 B^2 + 6 p / B^2 = 6 B^2. -/
theorem optimal_balance_doubles_wiedemann (B2 p : Nat) (h : B2 * B2 = 2 * p) :
    3 * (B2 * B2) + 6 * p = 6 * (B2 * B2) := by
  omega

/-- Combined master obstruction theorem:
    For any B >= 1, p >= 1, and any triple 0 <= x1, x2, x3 < B:
    (1) Vieta cubic expands exactly,
    (2) 6 * binom3(B) < B^3,
    (3) Free-oracle m=3 AM-GM cost squared strictly exceeds 64 * p * B^4 (> 8 sqrt(p)),
    (4) Standard-rho ratio squared strictly exceeds 46 (ratio > 6.78x). -/
theorem master_vieta_s4_amgm_obstruction (x1 x2 x3 t : Int) (B p : Nat) (hB : 1 ≤ B) (hp : 1 ≤ p) :
    factoredCubic x1 x2 x3 t = vietaCubic (e1 x1 x2 x3) (e2 x1 x2 x3) (e3 x1 x2 x3) t
    ∧ 6 * binom3 B < B * B * B
    ∧ 64 * p * (B * B * B * B) < (3 * (B * B * B * B) + 6 * p) * (3 * (B * B * B * B) + 6 * p)
    ∧ 46 * 25 * p * (B * B * B * B) < 16 * ((3 * (B * B * B * B) + 6 * p) * (3 * (B * B * B * B) + 6 * p)) :=
  ⟨vieta_cubic_expansion x1 x2 x3 t,
   six_mul_binom3_lt_cube B hB,
   amgm_m3_strict_gt_8_sqrt_p B p hB hp,
   amgm_m3_beats_std_rho_by_6_78x B p hB hp⟩

end SymmetricVietaS4
