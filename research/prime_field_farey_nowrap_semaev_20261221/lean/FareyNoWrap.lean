/-
  FareyNoWrap.lean — Core Lean 4 (zero external dependencies)
  Formalizes:
  1. The exact integer no-wrap lemma (`|z| < p` and `p ∣ z` implies `z = 0` over `Int`).
  2. Wang-Guy-Davenport Farey rational uniqueness (`2 * M^2 < p` implies at most one
     reduced fraction `u / v` of height `<= M` per residue class mod `p`).
  3. Denominator clearing of Semaev's third summation polynomial
     `v1^2 * v2^2 * v3^2 * S_3(u1/v1, u2/v2, u3/v3) = F_Z(u1, v1, u2, v2, u3, v3)`
     over any commutative ring `R` where `v1, v2, v3` are invertible, together with
     the equivalence `S_3 = 0 ↔ F_Z = 0`.
  4. Binary-quadratic decomposition `F_Z = alpha * u2^2 + beta * u2 * v2 + gamma * v2^2`
     and the homogenized Weierstrass quarter-discriminant identity
     `betaHalf^2 - alpha * gamma = 4 * v1 * vR * W(u1, v1) * W(uR, vR)`.
  5. Explicit integer triangle-inequality box bound
     `|F_Z| <= ((|A| + 3)^2 + 12 * |B|) * H^4 * M^2` and the master strict no-wrap
     theorem (`((|A| + 3)^2 + 12 * |B|) * H^4 * M^2 < p` and `p ∣ F_Z` implies `F_Z = 0`).
-/

namespace FareyNoWrap

open Lean.Grind

/-! ## 1. Exact integer no-wrap lemma and Farey uniqueness over `Int` -/

/-- Over `Nat`, if `0 < n`, `m < n`, and `n ∣ m`, then `m = 0`. -/
theorem nat_eq_zero_of_dvd_of_lt {n m : Nat} (_hn : 0 < n) (hlt : m < n) (hdvd : n ∣ m) :
    m = 0 := by
  rcases hdvd with ⟨k, rfl⟩
  cases k with
  | zero => simp
  | succ k' =>
    have hge : n ≤ n * (k' + 1) := Nat.le_mul_of_pos_right n (Nat.succ_pos k')
    omega

/-- Absolute value on `Int` defined cleanly in core Lean 4. -/
def iabs (z : Int) : Int :=
  if z ≥ 0 then z else -z

theorem iabs_nonneg (z : Int) : 0 ≤ iabs z := by
  unfold iabs
  split <;> omega

theorem le_iabs (z : Int) : z ≤ iabs z := by
  unfold iabs
  split <;> omega

theorem neg_le_iabs (z : Int) : -z ≤ iabs z := by
  unfold iabs
  split <;> omega

theorem iabs_neg (z : Int) : iabs (-z) = iabs z := by
  unfold iabs
  split <;> split <;> omega

theorem iabs_add_le (a b : Int) : iabs (a + b) ≤ iabs a + iabs b := by
  unfold iabs
  split <;> split <;> split <;> omega

theorem iabs_sub_le (a b : Int) : iabs (a - b) ≤ iabs a + iabs b := by
  unfold iabs
  split <;> split <;> split <;> omega

theorem iabs_eq_natAbs (z : Int) : iabs z = (z.natAbs : Int) := by
  unfold iabs
  omega

theorem iabs_mul (a b : Int) : iabs (a * b) = iabs a * iabs b := by
  rw [iabs_eq_natAbs, iabs_eq_natAbs, iabs_eq_natAbs, Int.natAbs_mul, Int.natCast_mul]

/-- Exact integer no-wrap lemma: if `|z| < p` and `p ∣ z` over `Int`, then `z = 0`. -/
theorem int_eq_zero_of_dvd_of_iabs_lt {p z : Int} (hlt : iabs z < p) (hdvd : p ∣ z) :
    z = 0 := by
  have hp_pos : 0 < p := by
    have h0 := iabs_nonneg z
    omega
  have hnat_dvd : p.natAbs ∣ z.natAbs := Int.natAbs_dvd_natAbs.mpr hdvd
  have hnat_pos : 0 < p.natAbs := by omega
  have hnat_lt : z.natAbs < p.natAbs := by
    have h1 := iabs_eq_natAbs z
    omega
  have hz0 : z.natAbs = 0 := nat_eq_zero_of_dvd_of_lt hnat_pos hnat_lt hnat_dvd
  exact Int.natAbs_eq_zero.mp hz0

/-- Product bound for non-negative upper bounds on `|a|` and `|b|`. -/
theorem mul_le_mul_of_nonneg {a b c d : Int}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hac : a ≤ c) (hbd : b ≤ d) :
    a * b ≤ c * d := by
  have hc : 0 ≤ c := Int.le_trans ha hac
  have h1 : a * b ≤ c * b := Int.mul_le_mul_of_nonneg_right hac hb
  have h2 : c * b ≤ c * d := Int.mul_le_mul_of_nonneg_left hbd hc
  exact Int.le_trans h1 h2

theorem iabs_mul_le {a b A B : Int} (ha : iabs a ≤ A) (hb : iabs b ≤ B) :
    iabs (a * b) ≤ A * B := by
  rw [iabs_mul]
  exact mul_le_mul_of_nonneg (iabs_nonneg a) (iabs_nonneg b) ha hb

/-- Wang-Guy-Davenport Farey rational uniqueness: when `2 * M^2 < p`, two pairs
    `(u1, v1)` and `(u2, v2)` of height `<= M` representing the same residue mod `p`
    (`p ∣ u1 * v2 - u2 * v1`) satisfy `u1 * v2 = u2 * v1` over `Int`. -/
theorem farey_unique_of_two_mul_sq_lt {p M u1 v1 u2 v2 : Int}
    (h2M : 2 * (M * M) < p)
    (hu1 : iabs u1 ≤ M) (hv1 : iabs v1 ≤ M)
    (hu2 : iabs u2 ≤ M) (hv2 : iabs v2 ≤ M)
    (hdvd : p ∣ (u1 * v2 - u2 * v1)) :
    u1 * v2 = u2 * v1 := by
  have h1 : iabs (u1 * v2) ≤ M * M := iabs_mul_le hu1 hv2
  have h2 : iabs (u2 * v1) ≤ M * M := iabs_mul_le hu2 hv1
  have hdiff : iabs (u1 * v2 - u2 * v1) < p := by
    have hsub := iabs_sub_le (u1 * v2) (u2 * v1)
    omega
  have hzero : u1 * v2 - u2 * v1 = 0 := int_eq_zero_of_dvd_of_iabs_lt hdiff hdvd
  omega

/-! ## 2. Semaev `S_3` denominator clearing and discriminant identity over `CommRing` -/

/-- Semaev's third summation polynomial `S_3(x1, x2, x3)` on `y^2 = x^3 + A x + B`. -/
def semaev3 {R : Type u} [CommRing R] (A B x1 x2 x3 : R) : R :=
  (x1 - x2) * (x1 - x2) * (x3 * x3)
  - 2 * ((x1 * x2 + A) * (x1 + x2) + 2 * B) * x3
  + (x1 * x2 - A) * (x1 * x2 - A)
  - 4 * B * (x1 + x2)

/-- Symmetric denominator-cleared integer/ring Semaev polynomial `F_Z`. -/
def fZ {R : Type u} [CommRing R] (A B u1 v1 u2 v2 u3 v3 : R) : R :=
  (u1 * u1 * (u2 * u2) * (v3 * v3)
    + u1 * u1 * (v2 * v2) * (u3 * u3)
    + v1 * v1 * (u2 * u2) * (u3 * u3))
  - 2 * (u1 * u2 * u3) * (u1 * v2 * v3 + v1 * u2 * v3 + v1 * v2 * u3)
  - 2 * A * (v1 * v2 * v3) * (u1 * u2 * v3 + u1 * v2 * u3 + v1 * u2 * u3)
  - 4 * B * (v1 * v2 * v3) * (u1 * v2 * v3 + v1 * u2 * v3 + v1 * v2 * u3)
  + A * A * (v1 * v1 * (v2 * v2) * (v3 * v3))

/-- Coefficients of `F_Z` viewed as a binary quadratic form in `(u2, v2)`. -/
def alphaCoeff {R : Type u} [CommRing R] (u1 v1 uR vR : R) : R :=
  (u1 * vR - v1 * uR) * (u1 * vR - v1 * uR)

def betaHalf {R : Type u} [CommRing R] (A B u1 v1 uR vR : R) : R :=
  -((u1 * uR + A * v1 * vR) * (u1 * vR + v1 * uR) + 2 * B * (v1 * v1) * (vR * vR))

def betaCoeff {R : Type u} [CommRing R] (A B u1 v1 uR vR : R) : R :=
  2 * betaHalf A B u1 v1 uR vR

def gammaCoeff {R : Type u} [CommRing R] (A B u1 v1 uR vR : R) : R :=
  (u1 * uR - A * v1 * vR) * (u1 * uR - A * v1 * vR)
  - 4 * B * v1 * vR * (u1 * vR + v1 * uR)

/-- Homogenized Weierstrass cubic `W(u, v) = u^3 + A u v^2 + B v^3`. -/
def weierstrassHom {R : Type u} [CommRing R] (A B u v : R) : R :=
  u * u * u + A * u * (v * v) + B * (v * v * v)

/-- `F_Z` equals the binary quadratic form `alpha * u2^2 + beta * u2 * v2 + gamma * v2^2`. -/
theorem fZ_eq_biquad {R : Type u} [CommRing R] (A B u1 v1 u2 v2 uR vR : R) :
    fZ A B u1 v1 u2 v2 uR vR =
      alphaCoeff u1 v1 uR vR * (u2 * u2)
      + betaCoeff A B u1 v1 uR vR * (u2 * v2)
      + gammaCoeff A B u1 v1 uR vR * (v2 * v2) := by
  unfold fZ alphaCoeff betaCoeff betaHalf gammaCoeff
  grind

/-- Homogenized Weierstrass quarter-discriminant identity:
    `betaHalf^2 - alpha * gamma = 4 * v1 * vR * W(u1, v1) * W(uR, vR)`. -/
theorem fZ_quarter_discriminant {R : Type u} [CommRing R] (A B u1 v1 uR vR : R) :
    betaHalf A B u1 v1 uR vR * betaHalf A B u1 v1 uR vR
      - alphaCoeff u1 v1 uR vR * gammaCoeff A B u1 v1 uR vR =
    4 * v1 * vR * weierstrassHom A B u1 v1 * weierstrassHom A B uR vR := by
  unfold betaHalf alphaCoeff gammaCoeff weierstrassHom
  grind

/-- Denominator clearing of `S_3(u1/v1, u2/v2, u3/v3)` over any commutative ring `R`
    where `v1, v2, v3` are invertible. -/
theorem semaev3_clear_denom {R : Type u} [CommRing R]
    (A B u1 v1 v1_inv u2 v2 v2_inv u3 v3 v3_inv : R)
    (hv1 : v1 * v1_inv = 1) (hv2 : v2 * v2_inv = 1) (hv3 : v3 * v3_inv = 1) :
    (v1 * v1) * (v2 * v2) * (v3 * v3) *
      semaev3 A B (u1 * v1_inv) (u2 * v2_inv) (u3 * v3_inv) =
    fZ A B u1 v1 u2 v2 u3 v3 := by
  unfold semaev3 fZ
  grind

/-- When `v1, v2, v3` are invertible in `R`, `S_3(u1/v1, u2/v2, u3/v3) = 0` iff `F_Z = 0`. -/
theorem semaev3_zero_iff_fZ_zero {R : Type u} [CommRing R]
    (A B u1 v1 v1_inv u2 v2 v2_inv u3 v3 v3_inv : R)
    (hv1 : v1 * v1_inv = 1) (hv2 : v2 * v2_inv = 1) (hv3 : v3 * v3_inv = 1) :
    semaev3 A B (u1 * v1_inv) (u2 * v2_inv) (u3 * v3_inv) = 0 ↔
      fZ A B u1 v1 u2 v2 u3 v3 = 0 := by
  have hclear := semaev3_clear_denom A B u1 v1 v1_inv u2 v2 v2_inv u3 v3 v3_inv hv1 hv2 hv3
  constructor
  · intro hs
    rw [hs] at hclear
    grind
  · intro hf
    have hunit :
        ((v1 * v1) * (v2 * v2) * (v3 * v3)) *
        ((v1_inv * v1_inv) * (v2_inv * v2_inv) * (v3_inv * v3_inv)) = 1 := by
      grind
    have hmul :
        semaev3 A B (u1 * v1_inv) (u2 * v2_inv) (u3 * v3_inv) =
        ((v1_inv * v1_inv) * (v2_inv * v2_inv) * (v3_inv * v3_inv)) *
          fZ A B u1 v1 u2 v2 u3 v3 := by
      grind
    rw [hmul, hf]
    grind

/-! ## 3. Explicit integer box bound and master strict no-wrap theorem -/

/-- The analytical box constant `C(A, B) = (|A| + 3)^2 + 12 * |B|`. -/
def boxConst (A B : Int) : Int :=
  (iabs A + 3) * (iabs A + 3) + 12 * iabs B

/-- Monomial bound helper: `|x1 * x2 * x3 * x4 * y1 * y2| <= H^4 * M^2`. -/
theorem iabs_monom6_le {x1 x2 x3 x4 y1 y2 H M : Int}
    (hx1 : iabs x1 ≤ H) (hx2 : iabs x2 ≤ H) (hx3 : iabs x3 ≤ H) (hx4 : iabs x4 ≤ H)
    (hy1 : iabs y1 ≤ M) (hy2 : iabs y2 ≤ M) :
    iabs (x1 * x2 * x3 * x4 * y1 * y2) ≤ (H * H * H * H) * (M * M) := by
  have h12 : iabs (x1 * x2) ≤ H * H := iabs_mul_le hx1 hx2
  have h123 : iabs (x1 * x2 * x3) ≤ H * H * H := iabs_mul_le h12 hx3
  have h1234 : iabs (x1 * x2 * x3 * x4) ≤ H * H * H * H := iabs_mul_le h123 hx4
  have h12345 : iabs (x1 * x2 * x3 * x4 * y1) ≤ (H * H * H * H) * M := iabs_mul_le h1234 hy1
  have h123456 : iabs ((x1 * x2 * x3 * x4 * y1) * y2) ≤ ((H * H * H * H) * M) * M :=
    iabs_mul_le h12345 hy2
  have hassoc : ((H * H * H * H) * M) * M = (H * H * H * H) * (M * M) := by grind
  rw [← hassoc]
  exact h123456

/-- Explicit integer box bound: for `|u1|, |v1|, |u2|, |v2| <= H` and `|uR|, |vR| <= M`,
    `|F_Z(A, B, u1, v1, u2, v2, uR, vR)| <= C(A, B) * H^4 * M^2`. -/
theorem iabs_fZ_le_boxConst {A B u1 v1 u2 v2 uR vR H M : Int}
    (hu1 : iabs u1 ≤ H) (hv1 : iabs v1 ≤ H)
    (hu2 : iabs u2 ≤ H) (hv2 : iabs v2 ≤ H)
    (huR : iabs uR ≤ M) (hvR : iabs vR ≤ M) :
    iabs (fZ A B u1 v1 u2 v2 uR vR) ≤ boxConst A B * ((H * H * H * H) * (M * M)) := by
  let B6 := (H * H * H * H) * (M * M)
  have hB6_nonneg : 0 ≤ B6 := by
    have hH : 0 ≤ H := Int.le_trans (iabs_nonneg u1) hu1
    have hM : 0 ≤ M := Int.le_trans (iabs_nonneg uR) huR
    have hH2 : 0 ≤ H * H := mul_le_mul_of_nonneg (by omega) (by omega) hH hH
    have hH4 : 0 ≤ (H * H) * (H * H) := mul_le_mul_of_nonneg (by omega) (by omega) hH2 hH2
    have hM2 : 0 ≤ M * M := mul_le_mul_of_nonneg (by omega) (by omega) hM hM
    have hprod : 0 ≤ ((H * H) * (H * H)) * (M * M) :=
      mul_le_mul_of_nonneg (by omega) (by omega) hH4 hM2
    have heq : ((H * H) * (H * H)) * (M * M) = B6 := by dsimp [B6]; grind
    omega
  have m1 : iabs (u1 * u1 * u2 * u2 * vR * vR) ≤ B6 := iabs_monom6_le hu1 hu1 hu2 hu2 hvR hvR
  have m2 : iabs (u1 * u1 * v2 * v2 * uR * uR) ≤ B6 := iabs_monom6_le hu1 hu1 hv2 hv2 huR huR
  have m3 : iabs (v1 * v1 * u2 * u2 * uR * uR) ≤ B6 := iabs_monom6_le hv1 hv1 hu2 hu2 huR huR
  have m4 : iabs (u1 * u1 * u2 * v2 * uR * vR) ≤ B6 := iabs_monom6_le hu1 hu1 hu2 hv2 huR hvR
  have m5 : iabs (u1 * v1 * u2 * u2 * uR * vR) ≤ B6 := iabs_monom6_le hu1 hv1 hu2 hu2 huR hvR
  have m6 : iabs (u1 * v1 * u2 * v2 * uR * uR) ≤ B6 := iabs_monom6_le hu1 hv1 hu2 hv2 huR huR
  have m7 : iabs (u1 * v1 * u2 * v2 * vR * vR) ≤ B6 := iabs_monom6_le hu1 hv1 hu2 hv2 hvR hvR
  have m8 : iabs (u1 * v1 * v2 * v2 * uR * vR) ≤ B6 := iabs_monom6_le hu1 hv1 hv2 hv2 huR hvR
  have m9 : iabs (v1 * v1 * u2 * v2 * uR * vR) ≤ B6 := iabs_monom6_le hv1 hv1 hu2 hv2 huR hvR
  have m10 : iabs (v1 * v1 * v2 * v2 * uR * vR) ≤ B6 := iabs_monom6_le hv1 hv1 hv2 hv2 huR hvR
  have m11 : iabs (v1 * v1 * v2 * v2 * vR * vR) ≤ B6 := iabs_monom6_le hv1 hv1 hv2 hv2 hvR hvR
  -- Decompose fZ into sum of signed monomials and apply triangle inequality + iabs_mul.
  let t1 := (u1 * u1 * u2 * u2 * vR * vR) + (u1 * u1 * v2 * v2 * uR * uR)
            + (v1 * v1 * u2 * u2 * uR * uR)
  let t2 := -2 * ((u1 * u1 * u2 * v2 * uR * vR) + (u1 * v1 * u2 * u2 * uR * vR)
                  + (u1 * v1 * u2 * v2 * uR * uR))
  let sA := (u1 * v1 * u2 * v2 * vR * vR) + (u1 * v1 * v2 * v2 * uR * vR)
            + (v1 * v1 * u2 * v2 * uR * vR)
  let t3 := (-2 * A) * sA
  let sB := (u1 * v1 * v2 * v2 * vR * vR) + (v1 * v1 * u2 * v2 * vR * vR)
            + (v1 * v1 * v2 * v2 * uR * vR)
  -- Wait: check sB terms carefully!
  -- v1 * v2 * vR * (u1 * v2 * vR + v1 * u2 * vR + v1 * v2 * uR)
  -- = u1*v1*v2*v2*vR*vR + v1*v1*u2*v2*vR*vR + v1*v1*v2*v2*uR*vR!
  have mB1 : iabs (u1 * v1 * v2 * v2 * vR * vR) ≤ B6 := iabs_monom6_le hu1 hv1 hv2 hv2 hvR hvR
  have mB2 : iabs (v1 * v1 * u2 * v2 * vR * vR) ≤ B6 := iabs_monom6_le hv1 hv1 hu2 hv2 hvR hvR
  let t4 := (-4 * B) * sB
  let t5 := (A * A) * (v1 * v1 * v2 * v2 * vR * vR)
  have hfZ_eq : fZ A B u1 v1 u2 v2 uR vR = t1 + t2 + t3 + t4 + t5 := by
    unfold fZ
    dsimp [t1, t2, t3, t4, t5, sA, sB]
    grind
  have ht1 : iabs t1 ≤ 3 * B6 := by
    dsimp [t1]
    have h12 := iabs_add_le (u1 * u1 * u2 * u2 * vR * vR) (u1 * u1 * v2 * v2 * uR * uR)
    have h123 := iabs_add_le ((u1 * u1 * u2 * u2 * vR * vR) + (u1 * u1 * v2 * v2 * uR * uR))
      (v1 * v1 * u2 * u2 * uR * uR)
    omega
  have ht2 : iabs t2 ≤ 6 * B6 := by
    dsimp [t2]
    rw [iabs_mul]
    have hc : iabs (-2) = 2 := rfl
    rw [hc]
    have h12 := iabs_add_le (u1 * u1 * u2 * v2 * uR * vR) (u1 * v1 * u2 * u2 * uR * vR)
    have h123 := iabs_add_le ((u1 * u1 * u2 * v2 * uR * vR) + (u1 * v1 * u2 * u2 * uR * vR))
      (u1 * v1 * u2 * v2 * uR * uR)
    omega
  have hsA : iabs sA ≤ 3 * B6 := by
    dsimp [sA]
    have h12 := iabs_add_le (u1 * v1 * u2 * v2 * vR * vR) (u1 * v1 * v2 * v2 * uR * vR)
    have h123 := iabs_add_le ((u1 * v1 * u2 * v2 * vR * vR) + (u1 * v1 * v2 * v2 * uR * vR))
      (v1 * v1 * u2 * v2 * uR * vR)
    omega
  have ht3 : iabs t3 ≤ (6 * iabs A) * B6 := by
    dsimp [t3]
    rw [iabs_mul, iabs_mul]
    have hc : iabs (-2) = 2 := rfl
    rw [hc]
    have hA0 : 0 ≤ 2 * iabs A := by have := iabs_nonneg A; omega
    have hmul := Int.mul_le_mul_of_nonneg_left hsA hA0
    have heq : (2 * iabs A) * (3 * B6) = (6 * iabs A) * B6 := by grind
    omega
  have hsB : iabs sB ≤ 3 * B6 := by
    dsimp [sB]
    have h12 := iabs_add_le (u1 * v1 * v2 * v2 * vR * vR) (v1 * v1 * u2 * v2 * vR * vR)
    have h123 := iabs_add_le ((u1 * v1 * v2 * v2 * vR * vR) + (v1 * v1 * u2 * v2 * vR * vR))
      (v1 * v1 * v2 * v2 * uR * vR)
    omega
  have ht4 : iabs t4 ≤ (12 * iabs B) * B6 := by
    dsimp [t4]
    rw [iabs_mul, iabs_mul]
    have hc : iabs (-4) = 4 := rfl
    rw [hc]
    have hB0 : 0 ≤ 4 * iabs B := by have := iabs_nonneg B; omega
    have hmul := Int.mul_le_mul_of_nonneg_left hsB hB0
    have heq : (4 * iabs B) * (3 * B6) = (12 * iabs B) * B6 := by grind
    omega
  have ht5 : iabs t5 ≤ (iabs A * iabs A) * B6 := by
    dsimp [t5]
    rw [iabs_mul, iabs_mul]
    have hA2 : 0 ≤ iabs A * iabs A :=
      mul_le_mul_of_nonneg (by omega) (by omega) (iabs_nonneg A) (iabs_nonneg A)
    exact Int.mul_le_mul_of_nonneg_left m11 hA2
  rw [hfZ_eq]
  have ha1 := iabs_add_le t1 t2
  have ha2 := iabs_add_le (t1 + t2) t3
  have ha3 := iabs_add_le (t1 + t2 + t3) t4
  have ha4 := iabs_add_le (t1 + t2 + t3 + t4) t5
  have hbox :
      3 * B6 + 6 * B6 + (6 * iabs A) * B6 + (12 * iabs B) * B6 + (iabs A * iabs A) * B6 =
      boxConst A B * B6 := by
    unfold boxConst
    grind
  change iabs (t1 + t2 + t3 + t4 + t5) ≤ boxConst A B * B6
  omega

/-- Master Strict No-Wrap Theorem: inside `C(A, B) * H^4 * M^2 < p`, modular divisibility
    `p ∣ F_Z(A, B, u1, v1, u2, v2, uR, vR)` forces the exact integer equation `F_Z = 0`. -/
theorem strict_nowrap_fZ_eq_zero {p A B u1 v1 u2 v2 uR vR H M : Int}
    (hu1 : iabs u1 ≤ H) (hv1 : iabs v1 ≤ H)
    (hu2 : iabs u2 ≤ H) (hv2 : iabs v2 ≤ H)
    (huR : iabs uR ≤ M) (hvR : iabs vR ≤ M)
    (hstrict : boxConst A B * ((H * H * H * H) * (M * M)) < p)
    (hdvd : p ∣ fZ A B u1 v1 u2 v2 uR vR) :
    fZ A B u1 v1 u2 v2 uR vR = 0 := by
  have hle := iabs_fZ_le_boxConst (A := A) (B := B) hu1 hv1 hu2 hv2 huR hvR
  have hlt : iabs (fZ A B u1 v1 u2 v2 uR vR) < p := Int.lt_of_le_of_lt hle hstrict
  exact int_eq_zero_of_dvd_of_iabs_lt hlt hdvd

end FareyNoWrap
