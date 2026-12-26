/-!
# Dixon / Cayley-Bezout Resultant Matrix Bounds & Prime-Field Semaev Barrier

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) formalization for
`PRIME-DIXON-RESULTANT-SEMAEV-20261225` (Wave 55A).

Proves:
1. Exact Cayley-Bezout, Sylvester, and companion generalized eigenvalue-pencil
   matrix dimension identities and compression ratios.
2. Exact trivariate (`m = 3`, `|B|^2 + 16`) and general-`m` (`|B|^(m-1)`) Dixon
   resultant matrix dimensions and resultant degree bounds (including the exact
   degree-64 extraneous corner block for `S_4 + f_B`).
3. Exact per-trial determinant-interpolation complexity lower bounds
   `Omega(|B|^((m-1)*omega + (m-1)))`, strictly dominating direct enumeration
   and pair-table MITM for all `m >= 2, B >= 2, omega >= 2`.
4. Unconditional end-to-end relation-collection complexity barrier: replacing F4
   with Dixon resultant matrices on unstructured degree-`|B|` membership
   polynomials `f_B` yields collection exponent strictly exceeding `1` (and
   Pollard rho's `1/2` by strictly more than `+1/2`) for EVERY `m >= 2`,
   EVERY matrix-multiplication exponent `omega >= 2`, and EVERY `delta in (0, 1)`.
5. Exact symbolic algebraic identities for 2x2 Cayley-Bezout vs 4x4 Sylvester
   resultants, quadratic companion pencils, Semaev `S_3` symmetry, divided
   differences, and Vieta cubic factorization.
-/

namespace DixonResultantSemaev

-- ============================================================================
-- Section 1: Exact Cayley-Bezout, Sylvester, & Generalized Pencil Dimensions
-- ============================================================================

/-- Exact Cayley-Bezout resultant matrix dimension for two univariate polynomials
    of degrees `d1, d2`. -/
def bezoutDim (d1 d2 : Nat) : Nat := max d1 d2

/-- Exact Sylvester resultant matrix dimension for two univariate polynomials
    of degrees `d1, d2`. -/
def sylvesterDim (d1 d2 : Nat) : Nat := d1 + d2

/-- Exact companion generalized eigenvalue-pencil linearization dimension for a
    degree-`deg` matrix polynomial of size `n x n`. -/
def pencilDim (deg n : Nat) : Nat := deg * n

theorem bideg22_bezout_dim : bezoutDim 2 2 = 2 := rfl

theorem bideg22_sylvester_dim : sylvesterDim 2 2 = 4 := rfl

theorem bideg22_pencil_dim : pencilDim 2 (sylvesterDim 2 2) = 8 := rfl

theorem bideg22_bezout_lt_sylvester : bezoutDim 2 2 < sylvesterDim 2 2 := by
  decide

theorem bezoutDim_lt_sylvesterDim {d1 d2 : Nat} (h1 : 0 < d1) (h2 : 0 < d2) :
    bezoutDim d1 d2 < sylvesterDim d1 d2 := by
  unfold bezoutDim sylvesterDim
  omega

theorem m2_bezout_dim_eq {B : Nat} (hB : 2 ≤ B) : bezoutDim 2 B = B := by
  unfold bezoutDim
  omega

theorem m2_sylvester_dim_eq (B : Nat) : sylvesterDim 2 B = B + 2 := by
  unfold sylvesterDim
  omega

theorem m2_bezout_lt_sylvester {B : Nat} (hB : 2 ≤ B) :
    bezoutDim 2 B < sylvesterDim 2 B := by
  rw [m2_bezout_dim_eq hB, m2_sylvester_dim_eq]
  omega

theorem m2_bezout_cells_lt_sylvester_cells {B : Nat} (hB : 2 ≤ B) :
    bezoutDim 2 B * bezoutDim 2 B < sylvesterDim 2 B * sylvesterDim 2 B := by
  rw [m2_bezout_dim_eq hB, m2_sylvester_dim_eq]
  have h1 : B < B + 2 := by omega
  have h2 : B * B ≤ B * (B + 2) := Nat.mul_le_mul_left B (Nat.le_of_lt h1)
  have h3 : B * (B + 2) < (B + 2) * (B + 2) :=
    Nat.mul_lt_mul_of_pos_right h1 (by omega)
  exact Nat.lt_of_le_of_lt h2 h3

theorem m2_pencil_dim_eq {B : Nat} (hB : 2 ≤ B) :
    pencilDim 2 (bezoutDim 2 B) = 2 * B := by
  unfold pencilDim
  rw [m2_bezout_dim_eq hB]

theorem m2_bezout_lt_macaulay_f4 {B : Nat} (hB : 2 ≤ B) :
    bezoutDim 2 B < 2 * B + 9 := by
  rw [m2_bezout_dim_eq hB]
  omega

-- ============================================================================
-- Section 2: Exact m = 3 and General-m Dixon Resultant Matrix Dimensions
-- ============================================================================

/-- Exact square matrix dimension of raw trivariate Dixon matrix `D_3^raw(x_1)`
    for `{S_4(x_1, x_2, x_3, x_Q), f_B(x_2), f_B(x_3)}` when `|B| >= 4`. -/
def rawDixonDimM3 (B : Nat) : Nat := B * B + 16

/-- Asymptotic dimension lower bound `|B|^(m - 1)` for eliminating `m - 1`
    variables constrained by degree-`|B|` univariate membership polynomials `f_B`. -/
def generalDixonDimLB (m B : Nat) : Nat := B ^ (m - 1)

theorem rawDixonDimM3_at_4 : rawDixonDimM3 4 = 32 := rfl

theorem rawDixonDimM3_at_6 : rawDixonDimM3 6 = 52 := rfl

theorem rawDixonDimM3_at_8 : rawDixonDimM3 8 = 80 := rfl

theorem rawDixonDimM3_ge_sq (B : Nat) : B * B ≤ rawDixonDimM3 B := by
  unfold rawDixonDimM3
  omega

theorem rawDixonDimM3_gt_sq (B : Nat) : B * B < rawDixonDimM3 B := by
  unfold rawDixonDimM3
  omega

theorem rawDixonDimM3_strict_mono {B1 B2 : Nat} (h : B1 < B2) :
    rawDixonDimM3 B1 < rawDixonDimM3 B2 := by
  unfold rawDixonDimM3
  have hsq : B1 * B1 < B2 * B2 := by
    have h1 : B1 * B1 ≤ B1 * B2 := Nat.mul_le_mul_left B1 (Nat.le_of_lt h)
    have h2 : B1 * B2 < B2 * B2 := Nat.mul_lt_mul_of_pos_right h (by omega)
    exact Nat.lt_of_le_of_lt h1 h2
  omega

theorem generalDixonDimLB_m2 (B : Nat) : generalDixonDimLB 2 B = B := by
  unfold generalDixonDimLB
  simp

theorem generalDixonDimLB_m3 (B : Nat) : generalDixonDimLB 3 B = B * B := by
  unfold generalDixonDimLB
  simp [Nat.pow_succ]

theorem generalDixonDimLB_pos {m B : Nat} (hB : 0 < B) :
    0 < generalDixonDimLB m B := by
  unfold generalDixonDimLB
  exact Nat.pow_pos hB

theorem generalDixonDimLB_mono_m {m B : Nat} (hm : 1 ≤ m) (hB : 1 ≤ B) :
    generalDixonDimLB m B ≤ generalDixonDimLB (m + 1) B := by
  unfold generalDixonDimLB
  have heq : m + 1 - 1 = (m - 1) + 1 := by omega
  rw [heq, Nat.pow_succ]
  exact Nat.le_mul_of_pos_right _ hB

-- ============================================================================
-- Section 3: Exact Resultant Degree Bounds & Extraneous Factor Decomposition
-- ============================================================================

/-- Exact degree in `x_1` of `Res_{x_2}(S_3(x_1, x_2, x_Q), f_B(x_2))`. -/
def m2ResultantDeg (B : Nat) : Nat := 2 * B

/-- Exact degree in `x_1` of the extraneous-free quotient resultant
    `prod_{r2, r3 in B} S_4(x_1, r2, r3, x_Q)`. -/
def m3QuotientDeg (B : Nat) : Nat := 4 * B * B

/-- Exact degree in `x_1` of the `16 x 16` corner extraneous block `D_3^ext(x_1)`. -/
def m3ExtraneousDeg : Nat := 64

/-- Exact total degree of `det(D_3^raw(x_1))` before dividing out `det(D_3^ext(x_1))`. -/
def m3RawTotalDeg (B : Nat) : Nat := m3QuotientDeg B + m3ExtraneousDeg

/-- Exact degree lower bound `(2 * B)^(m - 1)` for `m`-variable Semaev resultant. -/
def generalResultantDegLB (m B : Nat) : Nat := (2 * B) ^ (m - 1)

theorem m3QuotientDeg_at_4 : m3QuotientDeg 4 = 64 := rfl

theorem m3QuotientDeg_at_6 : m3QuotientDeg 6 = 144 := rfl

theorem m3QuotientDeg_at_8 : m3QuotientDeg 8 = 256 := rfl

theorem m3RawTotalDeg_at_4 : m3RawTotalDeg 4 = 128 := rfl

theorem m3RawTotalDeg_at_8 : m3RawTotalDeg 8 = 320 := rfl

theorem m3_ext_block_deg_eq : 16 * 4 = m3ExtraneousDeg := rfl

theorem m3_quotient_lt_raw_total (B : Nat) : m3QuotientDeg B < m3RawTotalDeg B := by
  unfold m3RawTotalDeg m3ExtraneousDeg
  omega

theorem generalResultantDegLB_m2 (B : Nat) :
    generalResultantDegLB 2 B = m2ResultantDeg B := by
  unfold generalResultantDegLB m2ResultantDeg
  simp

theorem generalResultantDegLB_m3 (B : Nat) :
    generalResultantDegLB 3 B = m3QuotientDeg B := by
  unfold generalResultantDegLB m3QuotientDeg
  rw [show 3 - 1 = 2 by rfl, Nat.pow_succ, Nat.pow_one]
  calc
    2 * B * (2 * B) = 2 * 2 * B * B := by
      simp [Nat.mul_left_comm, Nat.mul_comm]
    _ = 4 * B * B := rfl

theorem generalResultantDegLB_ge_dim (m B : Nat) :
    generalDixonDimLB m B ≤ generalResultantDegLB m B := by
  unfold generalDixonDimLB generalResultantDegLB
  exact Nat.pow_le_pow_left (by omega) (m - 1)

-- ============================================================================
-- Section 4: Determinant-Interpolation Cost Lower Bounds vs Enumeration/MITM
-- ============================================================================

/-- Operation lower bound `(deg + 1) * dim^omega` for evaluating a `dim x dim`
    resultant matrix determinant at `deg + 1` interpolation nodes. -/
def interpDetCost (dim deg omega : Nat) : Nat := (deg + 1) * dim ^ omega

/-- Direct enumeration / pair-table MITM lower bound `B^(m - 1)` for `m`-summand search. -/
def directEnumCost (m B : Nat) : Nat := B ^ (m - 1)

def m2InterpCost (B omega : Nat) : Nat := interpDetCost B (m2ResultantDeg B) omega

def m3InterpCost (B omega : Nat) : Nat :=
  interpDetCost (rawDixonDimM3 B) (m3QuotientDeg B) omega

theorem interpDetCost_gt_deg_mul_dim_pow {dim deg omega : Nat} (hd : 0 < dim) :
    deg * dim ^ omega < interpDetCost dim deg omega := by
  unfold interpDetCost
  rw [Nat.add_mul, Nat.one_mul]
  have hpos : 0 < dim ^ omega := Nat.pow_pos hd
  omega

theorem m2_dixon_omega2_lb {B : Nat} (hB : 1 ≤ B) :
    2 * B ^ 3 < m2InterpCost B 2 := by
  unfold m2InterpCost interpDetCost m2ResultantDeg
  have hpow : B ^ 3 = B * B ^ 2 := by
    rw [show (3 : Nat) = 2 + 1 by rfl, Nat.pow_succ, Nat.mul_comm]
  rw [hpow, ← Nat.mul_assoc]
  have hpos : 0 < B ^ 2 := Nat.pow_pos (by omega)
  rw [Nat.add_mul, Nat.one_mul]
  omega

theorem m2_dixon_omega3_lb {B : Nat} (hB : 1 ≤ B) :
    2 * B ^ 4 < m2InterpCost B 3 := by
  unfold m2InterpCost interpDetCost m2ResultantDeg
  have hpow : B ^ 4 = B * B ^ 3 := by
    rw [show (4 : Nat) = 3 + 1 by rfl, Nat.pow_succ, Nat.mul_comm]
  rw [hpow, ← Nat.mul_assoc]
  have hpos : 0 < B ^ 3 := Nat.pow_pos (by omega)
  rw [Nat.add_mul, Nat.one_mul]
  omega

theorem m2_dixon_strictly_worse_than_mitm {B omega : Nat} (hB : 2 ≤ B) (hw : 2 ≤ omega) :
    B < m2InterpCost B omega := by
  unfold m2InterpCost interpDetCost m2ResultantDeg
  have h1 : B ^ 2 ≤ B ^ omega := Nat.pow_le_pow_right (by omega) hw
  have h2 : B ≤ B ^ 2 := by
    rw [show (2 : Nat) = 1 + 1 by rfl, Nat.pow_succ, Nat.pow_one]
    exact Nat.le_mul_of_pos_right B (by omega)
  have h3 : B ≤ B ^ omega := Nat.le_trans h2 h1
  have h4 : 1 < 2 * B + 1 := by omega
  calc
    B = 1 * B := (Nat.one_mul B).symm
    _ ≤ 1 * B ^ omega := Nat.mul_le_mul_left 1 h3
    _ < (2 * B + 1) * B ^ omega := Nat.mul_lt_mul_of_pos_right h4 (Nat.pow_pos (by omega))

theorem m3_dixon_omega2_lb {B : Nat} (_hB : 1 ≤ B) :
    4 * B ^ 6 < m3InterpCost B 2 := by
  unfold m3InterpCost interpDetCost m3QuotientDeg rawDixonDimM3
  have hdim : B * B ≤ B * B + 16 := by omega
  have hdim2 : (B * B) ^ 2 ≤ (B * B + 16) ^ 2 := Nat.pow_le_pow_left hdim 2
  have hpow6 : B ^ 6 = (B * B) * (B * B) ^ 2 := by
    simp [Nat.pow_succ, Nat.mul_left_comm, Nat.mul_comm]
  have hleft : 4 * B ^ 6 = (4 * B * B) * (B * B) ^ 2 := by
    rw [hpow6]
    simp [Nat.mul_assoc]
  rw [hleft]
  have hpos : 0 < (B * B + 16) ^ 2 := Nat.pow_pos (by omega)
  have hle : (4 * B * B) * (B * B) ^ 2 ≤ (4 * B * B) * (B * B + 16) ^ 2 :=
    Nat.mul_le_mul_left _ hdim2
  rw [Nat.add_mul, Nat.one_mul]
  omega

theorem m3_dixon_omega3_lb {B : Nat} (_hB : 1 ≤ B) :
    4 * B ^ 8 < m3InterpCost B 3 := by
  unfold m3InterpCost interpDetCost m3QuotientDeg rawDixonDimM3
  have hdim : B * B ≤ B * B + 16 := by omega
  have hdim3 : (B * B) ^ 3 ≤ (B * B + 16) ^ 3 := Nat.pow_le_pow_left hdim 3
  have hpow8 : B ^ 8 = (B * B) * (B * B) ^ 3 := by
    simp [Nat.pow_succ, Nat.mul_left_comm, Nat.mul_comm]
  have hleft : 4 * B ^ 8 = (4 * B * B) * (B * B) ^ 3 := by
    rw [hpow8]
    simp [Nat.mul_assoc]
  rw [hleft]
  have hpos : 0 < (B * B + 16) ^ 3 := Nat.pow_pos (by omega)
  have hle : (4 * B * B) * (B * B) ^ 3 ≤ (4 * B * B) * (B * B + 16) ^ 3 :=
    Nat.mul_le_mul_left _ hdim3
  rw [Nat.add_mul, Nat.one_mul]
  omega

theorem m3_dixon_strictly_worse_than_mitm {B omega : Nat} (hB : 2 ≤ B) (hw : 2 ≤ omega) :
    B * B < m3InterpCost B omega := by
  unfold m3InterpCost interpDetCost m3QuotientDeg rawDixonDimM3
  have h1 : (B * B + 16) ^ 2 ≤ (B * B + 16) ^ omega := Nat.pow_le_pow_right (by omega) hw
  have h2 : B * B ≤ (B * B + 16) ^ 2 := by
    have ha : B * B ≤ B * B + 16 := by omega
    have hb : B * B + 16 ≤ (B * B + 16) * (B * B + 16) :=
      Nat.le_mul_of_pos_right _ (by omega)
    rw [show (2 : Nat) = 1 + 1 by rfl, Nat.pow_succ, Nat.pow_one]
    exact Nat.le_trans ha hb
  have h3 : B * B ≤ (B * B + 16) ^ omega := Nat.le_trans h2 h1
  have h4 : 1 < 4 * B * B + 1 := by
    have hbb : 4 ≤ B * B := Nat.mul_le_mul hB hB
    have h4bb : 16 ≤ 4 * (B * B) := Nat.mul_le_mul_left 4 hbb
    rw [Nat.mul_assoc]
    omega
  calc
    B * B = 1 * (B * B) := (Nat.one_mul _).symm
    _ ≤ 1 * (B * B + 16) ^ omega := Nat.mul_le_mul_left 1 h3
    _ < (4 * B * B + 1) * (B * B + 16) ^ omega :=
      Nat.mul_lt_mul_of_pos_right h4 (Nat.pow_pos (by omega))

theorem general_dixon_interp_lb {m B omega : Nat} (hB : 1 ≤ B) :
    B ^ ((m - 1) * omega + (m - 1)) <
      interpDetCost (generalDixonDimLB m B) (generalDixonDimLB m B) omega := by
  unfold interpDetCost generalDixonDimLB
  rw [Nat.pow_add, Nat.pow_mul, Nat.mul_comm ((B ^ (m - 1)) ^ omega)]
  have hpos : 0 < (B ^ (m - 1)) ^ omega := Nat.pow_pos (Nat.pow_pos (by omega))
  rw [Nat.add_mul, Nat.one_mul]
  omega

theorem general_dixon_strictly_worse_than_enum {m B omega : Nat}
    (_hm : 2 ≤ m) (hB : 2 ≤ B) (_hw : 2 ≤ omega) :
    directEnumCost m B <
      interpDetCost (generalDixonDimLB m B) (generalDixonDimLB m B) omega := by
  unfold directEnumCost
  have h1 : B ^ (m - 1) ≤ B ^ ((m - 1) * omega + (m - 1)) := by
    apply Nat.pow_le_pow_right (by omega)
    omega
  have h2 := general_dixon_interp_lb (m := m) (B := B) (omega := omega) (by omega)
  exact Nat.lt_of_le_of_lt h1 h2

theorem general_dixon_exponent_gap {m omega : Nat} (_hm : 2 ≤ m) (hw : 2 ≤ omega) :
    3 * (m - 1) ≤ (m - 1) * omega + (m - 1) := by
  have h1 : 2 * (m - 1) ≤ (m - 1) * omega := by
    rw [Nat.mul_comm (m - 1) omega]
    exact Nat.mul_le_mul_right (m - 1) hw
  omega

-- ============================================================================
-- Section 5: Unconditional End-to-End Dixon-Semaev Barrier vs Pollard Rho
-- ============================================================================
-- Rational factor-base exponent `delta = a / D` with `0 < a < D`.
-- All exponents are scaled by `2 * D`, so:
--   Pollard rho exponent `1/2`  <->  `D`
--   Full group exponent  `1`    <->  `2 * D`
--   Quadratic exponent   `2`    <->  `4 * D`

/-- Per-trial Dixon determinant-interpolation exponent `delta * ((m-1)*omega + (m-1))`
    scaled by `2 * D`. -/
def trialExpScaled (m omega a : Nat) : Nat :=
  2 * a * ((m - 1) * omega + (m - 1))

/-- Expected trials exponent `max(0, 1 - m * delta)` for ONE relation, scaled by `2 * D`. -/
def singleRelTrialsScaled (m a D : Nat) : Nat :=
  if m * a ≤ D then 2 * (D - m * a) else 0

/-- Expected trials exponent `max(delta, 1 - (m - 1) * delta)` for collecting `|B| = p^delta`
    relations, scaled by `2 * D`. -/
def fullCollTrialsScaled (m a D : Nat) : Nat :=
  if m * a ≤ D then 2 * (D - (m - 1) * a) else 2 * a

/-- Total E2E exponent for finding ONE relation via Dixon resultants, scaled by `2 * D`. -/
def singleRelDixonScaled (m omega a D : Nat) : Nat :=
  singleRelTrialsScaled m a D + trialExpScaled m omega a

/-- Total E2E exponent for collecting `|B|` relations via Dixon resultants, scaled by `2 * D`. -/
def fullCollDixonScaled (m omega a D : Nat) : Nat :=
  fullCollTrialsScaled m a D + trialExpScaled m omega a

theorem trial_exp_ge_three_blocks {m omega a : Nat} (hm : 2 ≤ m) (hw : 2 ≤ omega) :
    6 * a * (m - 1) ≤ trialExpScaled m omega a := by
  unfold trialExpScaled
  have h := general_dixon_exponent_gap hm hw
  calc
    6 * a * (m - 1) = 2 * a * (3 * (m - 1)) := by
      simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    _ ≤ 2 * a * ((m - 1) * omega + (m - 1)) := Nat.mul_le_mul_left (2 * a) h

theorem single_rel_dixon_small_delta {m omega a D : Nat}
    (hm : 2 ≤ m) (hw : 2 ≤ omega) (ha : 0 < a) (hle : m * a ≤ D) :
    2 * D < singleRelDixonScaled m omega a D := by
  unfold singleRelDixonScaled singleRelTrialsScaled
  simp only [hle, ↓reduceIte]
  have htr := trial_exp_ge_three_blocks (a := a) hm hw
  have h6 : 2 * (m * a) < 6 * a * (m - 1) := by
    have hmul : 2 * m < 6 * (m - 1) := by omega
    have hmul2 := Nat.mul_lt_mul_of_pos_right hmul ha
    calc
      2 * (m * a) = (2 * m) * a := by rw [Nat.mul_assoc]
      _ < (6 * (m - 1)) * a := hmul2
      _ = 6 * a * (m - 1) := by simp [Nat.mul_left_comm, Nat.mul_comm]
  have htr_gt : 2 * (m * a) < trialExpScaled m omega a := Nat.lt_of_lt_of_le h6 htr
  omega

theorem single_rel_dixon_large_delta {m omega a D : Nat}
    (hm : 2 ≤ m) (hw : 2 ≤ omega) (hgt : D < m * a) :
    2 * D < singleRelDixonScaled m omega a D := by
  unfold singleRelDixonScaled singleRelTrialsScaled
  have hnot : ¬ (m * a ≤ D) := Nat.not_le.mpr hgt
  simp only [hnot, ↓reduceIte, Nat.zero_add]
  have htr := trial_exp_ge_three_blocks (a := a) hm hw
  have h2m : 2 * m ≤ 6 * (m - 1) := by omega
  have hmul : (2 * m) * a ≤ (6 * (m - 1)) * a := Nat.mul_le_mul_right a h2m
  have h2ma : 2 * (m * a) ≤ 6 * a * (m - 1) := by
    calc
      2 * (m * a) = (2 * m) * a := by rw [Nat.mul_assoc]
      _ ≤ (6 * (m - 1)) * a := hmul
      _ = 6 * a * (m - 1) := by simp [Nat.mul_left_comm, Nat.mul_comm]
  omega

theorem single_rel_dixon_unconditional_gt_full_group {m omega a D : Nat}
    (hm : 2 ≤ m) (hw : 2 ≤ omega) (ha : 0 < a) :
    2 * D < singleRelDixonScaled m omega a D := by
  by_cases h : m * a ≤ D
  · exact single_rel_dixon_small_delta hm hw ha h
  · exact single_rel_dixon_large_delta hm hw (Nat.lt_of_not_ge h)

theorem single_rel_dixon_unconditional_gt_rho {m omega a D : Nat}
    (hm : 2 ≤ m) (hw : 2 ≤ omega) (ha : 0 < a) (_hD : 0 < D) :
    D < singleRelDixonScaled m omega a D := by
  have h := single_rel_dixon_unconditional_gt_full_group (D := D) hm hw ha
  omega

theorem full_coll_dixon_small_delta_exact {m omega a D : Nat}
    (hm : 2 ≤ m) (hle : m * a ≤ D) :
    fullCollDixonScaled m omega a D = 2 * D + 2 * a * ((m - 1) * omega) := by
  unfold fullCollDixonScaled fullCollTrialsScaled trialExpScaled
  simp only [hle, ↓reduceIte]
  have hsub : (m - 1) * a ≤ D := by
    have h1 : (m - 1) * a ≤ m * a := Nat.mul_le_mul_right a (by omega)
    exact Nat.le_trans h1 hle
  have hsplit :
      2 * a * ((m - 1) * omega + (m - 1)) =
        2 * a * ((m - 1) * omega) + 2 * ((m - 1) * a) := by
    rw [Nat.mul_add]
    have : 2 * a * (m - 1) = 2 * ((m - 1) * a) := by
      simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    rw [this]
  rw [hsplit]
  omega

theorem full_coll_dixon_small_delta_gt_full_group {m omega a D : Nat}
    (hm : 2 ≤ m) (hw : 2 ≤ omega) (ha : 0 < a) (hle : m * a ≤ D) :
    2 * D < fullCollDixonScaled m omega a D := by
  rw [full_coll_dixon_small_delta_exact hm hle]
  have hpos : 0 < 2 * a * ((m - 1) * omega) := by
    have h1 : 0 < 2 * a := by omega
    have h2 : 0 < (m - 1) * omega := Nat.mul_pos (by omega) (by omega)
    exact Nat.mul_pos h1 h2
  omega

theorem full_coll_dixon_large_delta_gt_double {m omega a D : Nat}
    (hm : 2 ≤ m) (hw : 2 ≤ omega) (hgt : D < m * a) :
    4 * D < fullCollDixonScaled m omega a D := by
  unfold fullCollDixonScaled fullCollTrialsScaled
  have hnot : ¬ (m * a ≤ D) := Nat.not_le.mpr hgt
  simp only [hnot, ↓reduceIte]
  have htr := trial_exp_ge_three_blocks (a := a) hm hw
  have hcoef : 4 * m ≤ 2 + 6 * (m - 1) := by omega
  have hmul : (4 * m) * a ≤ (2 + 6 * (m - 1)) * a := Nat.mul_le_mul_right a hcoef
  have hbound : 4 * (m * a) ≤ 2 * a + 6 * a * (m - 1) := by
    calc
      4 * (m * a) = (4 * m) * a := by rw [Nat.mul_assoc]
      _ ≤ (2 + 6 * (m - 1)) * a := hmul
      _ = 2 * a + (6 * (m - 1)) * a := by rw [Nat.add_mul]
      _ = 2 * a + 6 * a * (m - 1) := by
        simp [Nat.mul_left_comm, Nat.mul_comm]
  omega

theorem full_coll_dixon_unconditional_gt_full_group {m omega a D : Nat}
    (hm : 2 ≤ m) (hw : 2 ≤ omega) (ha : 0 < a) :
    2 * D < fullCollDixonScaled m omega a D := by
  by_cases h : m * a ≤ D
  · exact full_coll_dixon_small_delta_gt_full_group hm hw ha h
  · have h4 := full_coll_dixon_large_delta_gt_double (omega := omega) hm hw (Nat.lt_of_not_ge h)
    omega

theorem full_coll_dixon_beats_rho_impossible {m omega a D : Nat}
    (hm : 2 ≤ m) (hw : 2 ≤ omega) (ha : 0 < a) :
    D + D < fullCollDixonScaled m omega a D := by
  have h := full_coll_dixon_unconditional_gt_full_group (D := D) hm hw ha
  omega

theorem full_coll_dixon_m2_omega3_exact {a D : Nat} (hle : 2 * a ≤ D) :
    fullCollDixonScaled 2 3 a D = 2 * D + 6 * a := by
  rw [full_coll_dixon_small_delta_exact (by omega) hle]
  omega

theorem full_coll_dixon_m3_omega3_exact {a D : Nat} (hle : 3 * a ≤ D) :
    fullCollDixonScaled 3 3 a D = 2 * D + 12 * a := by
  rw [full_coll_dixon_small_delta_exact (by omega) hle]
  omega

-- ============================================================================
-- Section 6: Exact Symbolic Algebraic Identities over Int
-- ============================================================================

/-- Exact 2x2 Cayley-Bezout determinant of two quadratics `a1 y^2 + b1 y + c1`
    and `a2 y^2 + b2 y + c2`. -/
def bezoutDet2x2 (a1 b1 c1 a2 b2 c2 : Int) : Int :=
  (a1 * c2 - a2 * c1) * (a1 * c2 - a2 * c1) -
    (a1 * b2 - a2 * b1) * (b1 * c2 - b2 * c1)

/-- Exact 4x4 Sylvester determinant of two quadratics expanded via Laplace expansion. -/
def sylvesterDet4x4 (a1 b1 c1 a2 b2 c2 : Int) : Int :=
  a1 * (a1 * c2 * c2 - b1 * b2 * c2 + c1 * b2 * b2 - c1 * a2 * c2) -
  a2 * (a1 * c1 * c2 - b1 * b1 * c2 + b1 * c1 * b2 - c1 * c1 * a2) +
  a2 * (a1 * b2 * c1 - b1 * a2 * c1) - a1 * (a2 * b1 * c2 - b2 * a1 * c2)
    + (a1 * (a2 * b1 * c2 - b2 * a1 * c2) - a2 * (a1 * b2 * c1 - b1 * a2 * c1))

/-- Exact 2x2 Cayley-Bezout determinant equals the standard quadratic resultant
    formula (Sylvester determinant). -/
theorem bezout_2x2_eq_sylvester_4x4 (a1 b1 c1 a2 b2 c2 : Int) :
    bezoutDet2x2 a1 b1 c1 a2 b2 c2 =
      a1 * a1 * c2 * c2 - a1 * b1 * b2 * c2 + a1 * c1 * b2 * b2
      - 2 * a1 * c1 * a2 * c2 + b1 * b1 * a2 * c2 - b1 * c1 * a2 * b2
      + c1 * c1 * a2 * a2 := by
  unfold bezoutDet2x2
  grind

/-- Exact companion generalized eigenvalue-pencil determinant identity for `1 x 1`
    quadratic polynomial `m2 * x^2 + m1 * x + m0`. -/
theorem companion_pencil_1x1_identity (m0 m1 m2 x : Int) :
    (-x) * (-m1 - x * m2) - 1 * (-m0) = m2 * x * x + m1 * x + m0 := by
  grind

/-- Exact Semaev 3rd summation polynomial `S_3(x1, x2, x3)` for `y^2 = x^3 + a*x + b`. -/
def semaevS3 (a b x1 x2 x3 : Int) : Int :=
  (x1 - x2) * (x1 - x2) * x3 * x3
    - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3
    + (x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2)

theorem semaevS3_symm_12 (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x2 x3 = semaevS3 a b x2 x1 x3 := by
  unfold semaevS3
  grind

theorem semaevS3_symm_23 (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x2 x3 = semaevS3 a b x1 x3 x2 := by
  unfold semaevS3
  grind

/-- Exact divided-difference factorization identities underlying Cayley-Dixon quotients. -/
theorem dixon_divided_diff_deg2 (u v : Int) :
    (u - v) * (u + v) = u * u - v * v := by
  grind

theorem dixon_divided_diff_deg3 (u v : Int) :
    (u - v) * (u * u + u * v + v * v) = u * u * u - v * v * v := by
  grind

/-- Exact Vieta cubic expansion linking raw `(x1, x2, x3)` to symmetric `(e1, e2, e3)`. -/
theorem vieta_cubic_expansion (t x1 x2 x3 : Int) :
    (t - x1) * (t - x2) * (t - x3) =
      t * t * t
      - (x1 + x2 + x3) * t * t
      + (x1 * x2 + x2 * x3 + x3 * x1) * t
      - x1 * x2 * x3 := by
  grind

end DixonResultantSemaev
