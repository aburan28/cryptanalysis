/-
  VeluSqrtBiquadraticResultant.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  Wave 65D (PRIME-VELUSQRT-BIQUADRATIC-RESULTANT-20261225).

  Certifies:
    1. Exact Montgomery and Short-Weierstrass biquadratic S_3 sum-product identities,
       full S_3 permutation symmetry, and reciprocal coefficient-reversal symmetry
       powering VeluSqrt (Bernstein-De Feo-Leroux-Smith, ANTS 2020).
    2. Exact VeluSqrt baby-step/giant-step odd-index grid coverage, disjointness,
       injectivity, kernel non-collision, and arithmetic-progression grid coverage.
    3. Abstract field polynomial subproduct trees, biquadratic resultant vanishing,
       exact denominator cancellation in Montgomery VeluSqrt, and GCD BSGS soundness.
    4. Cold factor-base additive-compression obstruction: zero-spillover exact
       rectangle cover lower bounds and Sidon spillover Cauchy-Schwarz cubic bounds.
    5. Hypothetical O(sqrt(|B|))-oracle Omega(N^{2/3}), Omega(N^{4/5}), and
       Omega(N^{4/7}) integer-power lower bounds proving even a free VeluSqrt
       m=2 oracle cannot beat Omega(sqrt(N)) Pollard rho.
    6. Concrete cryptographic-scale separation theorems at N = 2^128 and N = 2^256.

  Zero external dependencies, 0 sorry, standard axioms only.
-/

namespace VeluSqrtBiquadraticResultant

-- ============================================================================
-- Section 1: Exact Biquadratic S_3 Sum-Product Identities (Montgomery & SW)
-- ============================================================================

def montF0 (x1 x2 : Int) : Int :=
  (x1 * x2 - 1) * (x1 * x2 - 1)

def montF1 (A x1 x2 : Int) : Int :=
  -2 * ((x1 * x2 + 1) * (x1 + x2) + 2 * A * x1 * x2)

def montF2 (x1 x2 : Int) : Int :=
  (x1 - x2) * (x1 - x2)

def montBiquad (A x1 x2 z : Int) : Int :=
  montF0 x1 x2 + montF1 A x1 x2 * z + montF2 x1 x2 * (z * z)

theorem montF0_symm (x1 x2 : Int) : montF0 x1 x2 = montF0 x2 x1 := by
  unfold montF0; grind

theorem montF1_symm (A x1 x2 : Int) : montF1 A x1 x2 = montF1 A x2 x1 := by
  unfold montF1; grind

theorem montF2_symm (x1 x2 : Int) : montF2 x1 x2 = montF2 x2 x1 := by
  unfold montF2; grind

theorem montBiquad_symm_xy (A x1 x2 z : Int) :
    montBiquad A x1 x2 z = montBiquad A x2 x1 z := by
  unfold montBiquad montF0 montF1 montF2; grind

theorem montBiquad_symm_yz (A x1 x2 z : Int) :
    montBiquad A x1 x2 z = montBiquad A x1 z x2 := by
  unfold montBiquad montF0 montF1 montF2; grind

theorem montBiquad_symm_xz (A x1 x2 z : Int) :
    montBiquad A x1 x2 z = montBiquad A z x2 x1 := by
  unfold montBiquad montF0 montF1 montF2; grind

/-- Cleared-denominator Montgomery differential-addition sum identity:
    with d = x1 - x2, num_plus = (y2 - y1)^2 - (A + x1 + x2) d^2 = d^2 * x(P+Q),
    num_minus = (y2 + y1)^2 - (A + x1 + x2) d^2 = d^2 * x(P-Q),
    we have num_plus + num_minus = -montF1 A x1 x2. -/
theorem mont_biquad_sum_identity (A x1 y1 x2 y2 : Int)
    (h1 : y1 * y1 = x1 * x1 * x1 + A * x1 * x1 + x1)
    (h2 : y2 * y2 = x2 * x2 * x2 + A * x2 * x2 + x2) :
    let d := x1 - x2
    let np := (y2 - y1) * (y2 - y1) - (A + x1 + x2) * (d * d)
    let nm := (y2 + y1) * (y2 + y1) - (A + x1 + x2) * (d * d)
    np + nm = -montF1 A x1 x2 := by
  unfold montF1; grind

/-- Cleared-denominator Montgomery differential-addition product identity:
    (d^2 * x(P+Q)) * (d^2 * x(P-Q)) = d^2 * montF0 x1 x2. -/
theorem mont_biquad_prod_identity (A x1 y1 x2 y2 : Int)
    (h1 : y1 * y1 = x1 * x1 * x1 + A * x1 * x1 + x1)
    (h2 : y2 * y2 = x2 * x2 * x2 + A * x2 * x2 + x2) :
    let d := x1 - x2
    let np := (y2 - y1) * (y2 - y1) - (A + x1 + x2) * (d * d)
    let nm := (y2 + y1) * (y2 + y1) - (A + x1 + x2) * (d * d)
    np * nm = (d * d) * montF0 x1 x2 := by
  unfold montF0; grind

/-- Exact Montgomery biquadratic factorization powering VeluSqrt:
    (d^2 Z - np)(d^2 Z - nm) = d^2 * montBiquad A x1 x2 Z. -/
theorem mont_biquad_factorization (A x1 y1 x2 y2 z : Int)
    (h1 : y1 * y1 = x1 * x1 * x1 + A * x1 * x1 + x1)
    (h2 : y2 * y2 = x2 * x2 * x2 + A * x2 * x2 + x2) :
    let d := x1 - x2
    let np := (y2 - y1) * (y2 - y1) - (A + x1 + x2) * (d * d)
    let nm := (y2 + y1) * (y2 + y1) - (A + x1 + x2) * (d * d)
    (d * d * z - np) * (d * d * z - nm) = (d * d) * montBiquad A x1 x2 z := by
  unfold montBiquad montF0 montF1 montF2; grind

/-- Homogenized reciprocal symmetry of Montgomery biquadratic quadratics:
    replacing alpha by 1/alpha swaps F0 and F2 while preserving F1, so
    reversing the coefficient array of E_I(Z) yields the exact numerator polynomial. -/
theorem mont_reciprocal_poly_reversal (A alpha x1 z : Int) :
    montF2 alpha x1 + montF1 A alpha x1 * z + montF0 alpha x1 * (z * z) =
    (alpha * x1 - 1) * (alpha * x1 - 1) * (z * z)
    + (-2 * ((alpha * x1 + 1) * (alpha + x1) + 2 * A * alpha * x1)) * z
    + (alpha - x1) * (alpha - x1) := by
  unfold montF0 montF1 montF2; grind

theorem mont_reciprocal_eval_homog (A a_num a_den x1 z : Int) :
    let f0_rev := (a_den * x1 - a_num) * (a_den * x1 - a_num)
    let f1_rev := -2 * ((a_den * x1 + a_num) * (a_den + a_num * x1) + 2 * A * a_num * a_den * x1)
    let f2_rev := (a_den - a_num * x1) * (a_den - a_num * x1)
    f0_rev + f1_rev * z + f2_rev * (z * z) =
    (a_num - a_den * x1) * (a_num - a_den * x1)
    + (-2 * ((a_num * x1 + a_den) * (a_num + a_den * x1) + 2 * A * a_num * a_den * x1)) * z
    + (a_num * x1 - a_den) * (a_num * x1 - a_den) * (z * z) := by
  grind

-- Short-Weierstrass S_3 biquadratic polynomial for y^2 = x^3 + a*x + b
def swF0 (a b x1 x2 : Int) : Int :=
  (x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2)

def swF1 (a b x1 x2 : Int) : Int :=
  -2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b)

def swF2 (x1 x2 : Int) : Int :=
  (x1 - x2) * (x1 - x2)

def swBiquad (a b x1 x2 z : Int) : Int :=
  swF0 a b x1 x2 + swF1 a b x1 x2 * z + swF2 x1 x2 * (z * z)

theorem swBiquad_symm_xy (a b x1 x2 z : Int) :
    swBiquad a b x1 x2 z = swBiquad a b x2 x1 z := by
  unfold swBiquad swF0 swF1 swF2; grind

theorem swBiquad_symm_yz (a b x1 x2 z : Int) :
    swBiquad a b x1 x2 z = swBiquad a b x1 z x2 := by
  unfold swBiquad swF0 swF1 swF2; grind

theorem swBiquad_symm_xz (a b x1 x2 z : Int) :
    swBiquad a b x1 x2 z = swBiquad a b z x2 x1 := by
  unfold swBiquad swF0 swF1 swF2; grind

theorem sw_biquad_sum_identity (a b x1 y1 x2 y2 : Int)
    (h1 : y1 * y1 = x1 * x1 * x1 + a * x1 + b)
    (h2 : y2 * y2 = x2 * x2 * x2 + a * x2 + b) :
    let d := x1 - x2
    let np := (y2 - y1) * (y2 - y1) - (x1 + x2) * (d * d)
    let nm := (y2 + y1) * (y2 + y1) - (x1 + x2) * (d * d)
    np + nm = -swF1 a b x1 x2 := by
  unfold swF1; grind

theorem sw_biquad_prod_identity (a b x1 y1 x2 y2 : Int)
    (h1 : y1 * y1 = x1 * x1 * x1 + a * x1 + b)
    (h2 : y2 * y2 = x2 * x2 * x2 + a * x2 + b) :
    let d := x1 - x2
    let np := (y2 - y1) * (y2 - y1) - (x1 + x2) * (d * d)
    let nm := (y2 + y1) * (y2 + y1) - (x1 + x2) * (d * d)
    np * nm = (d * d) * swF0 a b x1 x2 := by
  unfold swF0; grind

theorem sw_biquad_factorization (a b x1 y1 x2 y2 z : Int)
    (h1 : y1 * y1 = x1 * x1 * x1 + a * x1 + b)
    (h2 : y2 * y2 = x2 * x2 * x2 + a * x2 + b) :
    let d := x1 - x2
    let np := (y2 - y1) * (y2 - y1) - (x1 + x2) * (d * d)
    let nm := (y2 + y1) * (y2 + y1) - (x1 + x2) * (d * d)
    (d * d * z - np) * (d * d * z - nm) = (d * d) * swBiquad a b x1 x2 z := by
  unfold swBiquad swF0 swF1 swF2; grind

-- ============================================================================
-- Section 2: VeluSqrt Baby-Step/Giant-Step Grid Coverage & Disjointness
-- ============================================================================

def veluJ (j : Nat) : Nat := 2 * j + 1
def veluI (b i : Nat) : Nat := 2 * b * (2 * i + 1)

theorem veluI_even (b i : Nat) : veluI b i % 2 = 0 := by
  unfold veluI
  rw [Nat.mul_assoc]
  exact Nat.mul_mod_right 2 (b * (2 * i + 1))

theorem veluJ_odd (j : Nat) : veluJ j % 2 = 1 := by
  unfold veluJ; omega

theorem velu_I_ne_J (b i j : Nat) : veluI b i ≠ veluJ j := by
  have he := veluI_even b i
  have ho := veluJ_odd j
  omega

theorem velu_J_lt_I (b i j : Nat) (hj : j < b) : veluJ j < veluI b i := by
  unfold veluJ veluI
  have h1 : 1 ≤ 2 * i + 1 := by omega
  have h2 : 2 * b * 1 ≤ 2 * b * (2 * i + 1) := Nat.mul_le_mul_left (2 * b) h1
  omega

theorem velu_plus_odd (b i j : Nat) : (veluI b i + veluJ j) % 2 = 1 := by
  have he := veluI_even b i
  have ho := veluJ_odd j
  omega

theorem velu_minus_odd (b i j : Nat) (hj : j < b) : (veluI b i - veluJ j) % 2 = 1 := by
  have hlt := velu_J_lt_I b i j hj
  have he := veluI_even b i
  have ho := veluJ_odd j
  omega

theorem velu_minus_lt_plus (b i j1 j2 : Nat) (hj1 : j1 < b) :
    veluI b i - veluJ j1 < veluI b i + veluJ j2 := by
  have hlt := velu_J_lt_I b i j1 hj1
  unfold veluJ at *
  omega

theorem velu_block_bounds_minus (b i j : Nat) (hj : j < b) :
    4 * b * i < veluI b i - veluJ j ∧ veluI b i - veluJ j < 4 * b * i + 2 * b := by
  unfold veluI veluJ
  have heq : 2 * b * (2 * i + 1) = 4 * b * i + 2 * b := by
    rw [Nat.mul_add, Nat.mul_one, ← Nat.mul_assoc, Nat.mul_assoc 2 b 2,
        Nat.mul_comm b 2, ← Nat.mul_assoc 2 2 b]
  omega

theorem velu_block_bounds_plus (b i j : Nat) (hj : j < b) :
    4 * b * i + 2 * b < veluI b i + veluJ j ∧ veluI b i + veluJ j < 4 * b * (i + 1) := by
  unfold veluI veluJ
  have heq1 : 2 * b * (2 * i + 1) = 4 * b * i + 2 * b := by
    rw [Nat.mul_add, Nat.mul_one, ← Nat.mul_assoc, Nat.mul_assoc 2 b 2,
        Nat.mul_comm b 2, ← Nat.mul_assoc 2 2 b]
  have heq2 : 4 * b * (i + 1) = 4 * b * i + 4 * b := by
    rw [Nat.mul_add, Nat.mul_one]
  omega

/-- Every block I_i +- J_j is strictly disjoint between the minus half and the plus half. -/
theorem velu_grid_disjoint_plus_minus (b i1 i2 j1 j2 : Nat)
    (hj1 : j1 < b) (hj2 : j2 < b) :
    veluI b i1 - veluJ j1 ≠ veluI b i2 + veluJ j2 := by
  have hm := velu_block_bounds_minus b i1 j1 hj1
  have hp := velu_block_bounds_plus b i2 j2 hj2
  rcases Nat.lt_trichotomy i1 i2 with hlt | heq | hgt
  · have hstep : 4 * b * (i1 + 1) ≤ 4 * b * i2 := Nat.mul_le_mul_left (4 * b) hlt
    have hexp : 4 * b * (i1 + 1) = 4 * b * i1 + 4 * b := by rw [Nat.mul_add, Nat.mul_one]
    omega
  · subst heq; omega
  · have hstep : 4 * b * (i2 + 1) ≤ 4 * b * i1 := Nat.mul_le_mul_left (4 * b) hgt
    omega

/-- Injectivity of the plus branch I_i + J_j on {0..b'-1} x {0..b-1}. -/
theorem velu_grid_injective_plus (b i1 i2 j1 j2 : Nat)
    (hj1 : j1 < b) (hj2 : j2 < b)
    (heq : veluI b i1 + veluJ j1 = veluI b i2 + veluJ j2) :
    i1 = i2 ∧ j1 = j2 := by
  have hp1 := velu_block_bounds_plus b i1 j1 hj1
  have hp2 := velu_block_bounds_plus b i2 j2 hj2
  have hi : i1 = i2 := by
    rcases Nat.lt_trichotomy i1 i2 with hlt | h | hgt
    · have hstep : 4 * b * (i1 + 1) ≤ 4 * b * i2 := Nat.mul_le_mul_left (4 * b) hlt
      omega
    · exact h
    · have hstep : 4 * b * (i2 + 1) ≤ 4 * b * i1 := Nat.mul_le_mul_left (4 * b) hgt
      omega
  subst hi
  unfold veluJ at heq
  exact ⟨rfl, by omega⟩

/-- Injectivity of the minus branch I_i - J_j on {0..b'-1} x {0..b-1}. -/
theorem velu_grid_injective_minus (b i1 i2 j1 j2 : Nat)
    (hj1 : j1 < b) (hj2 : j2 < b)
    (heq : veluI b i1 - veluJ j1 = veluI b i2 - veluJ j2) :
    i1 = i2 ∧ j1 = j2 := by
  have hm1 := velu_block_bounds_minus b i1 j1 hj1
  have hm2 := velu_block_bounds_minus b i2 j2 hj2
  have hi : i1 = i2 := by
    rcases Nat.lt_trichotomy i1 i2 with hlt | h | hgt
    · have hstep : 4 * b * (i1 + 1) ≤ 4 * b * i2 := Nat.mul_le_mul_left (4 * b) hlt
      have hexp : 4 * b * (i1 + 1) = 4 * b * i1 + 4 * b := by rw [Nat.mul_add, Nat.mul_one]
      omega
    · exact h
    · have hstep : 4 * b * (i2 + 1) ≤ 4 * b * i1 := Nat.mul_le_mul_left (4 * b) hgt
      have hexp : 4 * b * (i2 + 1) = 4 * b * i2 + 4 * b := by rw [Nat.mul_add, Nat.mul_one]
      omega
  subst hi
  have hlt1 := velu_J_lt_I b i1 j1 hj1
  have hlt2 := velu_J_lt_I b i1 j2 hj2
  unfold veluJ at *
  exact ⟨rfl, by omega⟩

/-- Exact VeluSqrt BSGS grid coverage: every odd integer 2*m + 1 < 4*b*b' lies in
    (I - J) union (I + J) with |I| = b', |J| = b. -/
theorem velu_grid_covers_all_odds (b b' m : Nat) (hb : 0 < b) (hm : m < 2 * b * b') :
    ∃ i j, i < b' ∧ j < b ∧
      (2 * m + 1 = veluI b i - veluJ j ∨ 2 * m + 1 = veluI b i + veluJ j) := by
  have h2b : 0 < 2 * b := by omega
  let i := m / (2 * b)
  let r := m % (2 * b)
  have hr : r < 2 * b := Nat.mod_lt m h2b
  have hdecomp : 2 * b * i + r = m := Nat.div_add_mod m (2 * b)
  have hi : i < b' := by
    rcases Nat.lt_or_ge i b' with hlt | hge
    · exact hlt
    · have hle : 2 * b * b' ≤ 2 * b * i := Nat.mul_le_mul_left (2 * b) hge
      omega
  have hI : veluI b i = 4 * b * i + 2 * b := by
    unfold veluI
    rw [Nat.mul_add, Nat.mul_one, ← Nat.mul_assoc, Nat.mul_assoc 2 b 2,
        Nat.mul_comm b 2, ← Nat.mul_assoc 2 2 b]
  have h2m : 2 * m = 4 * b * i + 2 * r := by
    rw [← hdecomp, Nat.mul_add, ← Nat.mul_assoc, ← Nat.mul_assoc]
  by_cases hlow : r < b
  · refine ⟨i, b - 1 - r, hi, by omega, Or.inl ?_⟩
    rw [hI]
    unfold veluJ
    omega
  · refine ⟨i, r - b, hi, by omega, Or.inr ?_⟩
    rw [hI]
    unfold veluJ
    omega

/-- Leftover set K = d - 2*b*b' has size strictly less than 2*b when b' = d / (2*b). -/
theorem velu_leftover_bound (d b : Nat) (hb : 0 < b) :
    d - 2 * b * (d / (2 * b)) < 2 * b := by
  have h2b : 0 < 2 * b := by omega
  have hmod : d % (2 * b) < 2 * b := Nat.mod_lt d h2b
  have hdiv : 2 * b * (d / (2 * b)) + d % (2 * b) = d := Nat.div_add_mod d (2 * b)
  omega

/-- Arithmetic-progression BSGS grid coverage for Panel 2A: every s < b*b is uniquely i*b + j. -/
theorem ap_grid_covers_interval (b s : Nat) (hb : 0 < b) (hs : s < b * b) :
    ∃ i j, i < b ∧ j < b ∧ s = i * b + j := by
  refine ⟨s / b, s % b, ?_, Nat.mod_lt s hb, ?_⟩
  · rcases Nat.lt_or_ge (s / b) b with hlt | hge
    · exact hlt
    · have h1 : b * b ≤ (s / b) * b := Nat.mul_le_mul_right b hge
      have h2 : (s / b) * b ≤ s := by
        have h := Nat.div_add_mod s b
        rw [Nat.mul_comm] at h
        omega
      omega
  · have h := Nat.div_add_mod s b
    rw [Nat.mul_comm] at h
    omega

theorem ap_grid_unique (b i1 i2 j1 j2 : Nat)
    (hj1 : j1 < b) (hj2 : j2 < b) (heq : i1 * b + j1 = i2 * b + j2) :
    i1 = i2 ∧ j1 = j2 := by
  have hi : i1 = i2 := by
    rcases Nat.lt_trichotomy i1 i2 with hlt | h | hgt
    · have h1 : (i1 + 1) * b ≤ i2 * b := Nat.mul_le_mul_right b hlt
      rw [Nat.add_mul, Nat.one_mul] at h1
      omega
    · exact h
    · have h1 : (i2 + 1) * b ≤ i1 * b := Nat.mul_le_mul_right b hgt
      rw [Nat.add_mul, Nat.one_mul] at h1
      omega
  subst hi
  exact ⟨rfl, by omega⟩

-- ============================================================================
-- Section 3: Abstract Field, Subproduct Trees & Biquadratic Resultant Vanishing
-- ============================================================================

class FieldLike (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  zero_ne_one : zero ≠ one
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv : ∀ a, a ≠ zero → mul a (inv a) = one

namespace FieldLike

variable {F : Type} [FieldLike F]

def sub (a b : F) : F := add a (neg b)

theorem add_zero (a : F) : add a zero = a := by
  rw [add_comm, zero_add]

theorem mul_one (a : F) : mul a one = a := by
  rw [mul_comm, one_mul]

theorem right_distrib (a b c : F) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem mul_zero (a : F) : mul a zero = zero := by
  have h1 : add (mul a zero) (mul a zero) = mul a zero := by
    rw [← left_distrib, zero_add]
  have h2 : add (add (mul a zero) (mul a zero)) (neg (mul a zero)) =
            add (mul a zero) (neg (mul a zero)) :=
    congrArg (fun x => add x (neg (mul a zero))) h1
  rw [add_assoc, add_neg, add_zero] at h2
  exact h2

theorem zero_mul (a : F) : mul zero a = zero := by
  rw [mul_comm, mul_zero]

theorem mul_eq_zero_iff (a b : F) : mul a b = zero ↔ a = zero ∨ b = zero := by
  constructor
  · intro h
    by_cases ha : a = zero
    · exact Or.inl ha
    · right
      have h1 : mul (inv a) (mul a b) = mul (inv a) zero := congrArg (mul (inv a)) h
      rw [← mul_assoc, mul_comm (inv a) a, mul_inv a ha, one_mul, mul_zero] at h1
      exact h1
  · intro h
    rcases h with rfl | rfl
    · exact zero_mul b
    · exact mul_zero a

theorem sub_eq_zero_iff (a b : F) : sub a b = zero ↔ a = b := by
  unfold sub
  constructor
  · intro h
    have h1 : add (add a (neg b)) b = add zero b := congrArg (fun x => add x b) h
    rw [add_assoc, add_comm (neg b) b, add_neg, add_zero, zero_add] at h1
    exact h1
  · intro h
    subst h
    exact add_neg a

def listProd : List F → F
  | [] => one
  | x :: xs => mul x (listProd xs)

theorem listProd_eq_zero_iff (xs : List F) :
    listProd xs = zero ↔ ∃ x ∈ xs, x = zero := by
  induction xs with
  | nil =>
    simp only [listProd, List.not_mem_nil, false_and, exists_false, iff_false]
    exact fun h => zero_ne_one h.symm
  | cons a rest ih =>
    simp only [listProd, mul_eq_zero_iff, ih, List.mem_cons]
    constructor
    · rintro (rfl | ⟨x, hx, rfl⟩)
      · exact ⟨zero, Or.inl rfl, rfl⟩
      · exact ⟨zero, Or.inr hx, rfl⟩
    · rintro ⟨x, rfl | hx, rfl⟩
      · exact Or.inl rfl
      · exact Or.inr ⟨zero, hx, rfl⟩

/-- Subproduct evaluation F_S(z) = prod_{r in S} (z - r). -/
def subproductEval (S : List F) (z : F) : F :=
  listProd (S.map (fun r => sub z r))

theorem subproductEval_eq_zero_iff (S : List F) (z : F) :
    subproductEval S z = zero ↔ z ∈ S := by
  unfold subproductEval
  rw [listProd_eq_zero_iff]
  constructor
  · rintro ⟨y, hy, rfl⟩
    rw [List.mem_map] at hy
    rcases hy with ⟨r, hr, hsub⟩
    have hz : z = r := (sub_eq_zero_iff z r).mp hsub
    subst hz
    exact hr
  · intro hz
    refine ⟨zero, ?_, rfl⟩
    rw [List.mem_map]
    exact ⟨z, hz, (sub_eq_zero_iff z z).mpr rfl⟩

/-- Double-product biquadratic resultant vanishing theorem:
    Res(h_J, E_I) = prod_{j in J} prod_{i in I} E(i, j) = 0 iff some pair (i, j) vanishes. -/
def biquadResultant {α β : Type} (I : List α) (J : List β) (E : α → β → F) : F :=
  listProd (J.map (fun j => listProd (I.map (fun i => E i j))))

theorem biquadResultant_eq_zero_iff {α β : Type} (I : List α) (J : List β) (E : α → β → F) :
    biquadResultant I J E = zero ↔ ∃ i ∈ I, ∃ j ∈ J, E i j = zero := by
  unfold biquadResultant
  rw [listProd_eq_zero_iff]
  constructor
  · rintro ⟨y, hy, rfl⟩
    rw [List.mem_map] at hy
    rcases hy with ⟨j, hj, hprod⟩
    rw [listProd_eq_zero_iff] at hprod
    rcases hprod with ⟨z, hz, rfl⟩
    rw [List.mem_map] at hz
    rcases hz with ⟨i, hi, hE⟩
    exact ⟨i, hi, j, hj, hE⟩
  · rintro ⟨i, hi, j, hj, hE⟩
    refine ⟨zero, ?_, rfl⟩
    rw [List.mem_map]
    refine ⟨j, hj, ?_⟩
    rw [listProd_eq_zero_iff]
    refine ⟨zero, ?_, rfl⟩
    rw [List.mem_map]
    exact ⟨i, hi, hE⟩

theorem biquadResultant_ne_zero_of_all_ne_zero {α β : Type}
    (I : List α) (J : List β) (E : α → β → F)
    (hall : ∀ i ∈ I, ∀ j ∈ J, E i j ≠ zero) :
    biquadResultant I J E ≠ zero := by
  intro h0
  rcases (biquadResultant_eq_zero_iff I J E).mp h0 with ⟨i, hi, j, hj, hE⟩
  exact hall i hi j hj hE

/-- Exact cancellation of the common denominator D = prod_{i,j} (x_i - x_j)^2
    between numerator and denominator in Montgomery VeluSqrt. -/
theorem velusqrt_denom_cancellation (num den D : F) (hden : den ≠ zero) (hD : D ≠ zero) :
    mul (mul num (inv D)) (inv (mul den (inv D))) = mul num (inv den) := by
  have hinvD : inv D ≠ zero := by
    intro h
    have h1 := mul_inv D hD
    rw [h, mul_zero] at h1
    exact zero_ne_one h1
  have hprod : mul den (inv D) ≠ zero := by
    intro h
    rcases (mul_eq_zero_iff den (inv D)).mp h with hd | hi
    · exact hden hd
    · exact hinvD hi
  have hcheck : mul (mul (mul num (inv den)) (mul den (inv D))) (inv (mul den (inv D))) =
                mul (mul num (inv D)) (inv (mul den (inv D))) := by
    congr 1
    rw [mul_assoc num (inv den) (mul den (inv D)),
        ← mul_assoc (inv den) den (inv D),
        mul_comm (inv den) den, mul_inv den hden, one_mul]
  rw [mul_assoc (mul num (inv den)), mul_inv _ hprod, mul_one] at hcheck
  exact hcheck.symm

/-- Polynomial resultant BSGS detects a collision iff baby and giant abscissa sets intersect. -/
theorem poly_resultant_bsgs_detects_iff (baby giant : List F) :
    biquadResultant baby giant (fun a b => sub b a) = zero ↔ ∃ r, r ∈ baby ∧ r ∈ giant := by
  rw [biquadResultant_eq_zero_iff]
  constructor
  · rintro ⟨a, ha, b, hb, hsub⟩
    have heq : b = a := (sub_eq_zero_iff b a).mp hsub
    subst heq
    exact ⟨b, ha, hb⟩
  · rintro ⟨r, ha, hb⟩
    exact ⟨r, ha, r, hb, (sub_eq_zero_iff r r).mpr rfl⟩

end FieldLike

-- ============================================================================
-- Section 4: Cold Factor-Base Additive-Compression Obstruction
-- ============================================================================

/-- Zero-spillover rectangle bound: if max shift overlap is M >= 1 so every rectangle
    with |I| >= 2 has |J| <= M and |J| >= 2 has |I| <= M, then M * (|I| + |J|) >= |I| * |J|. -/
theorem zero_spillover_rect_bound (M s t : Nat) (hM : 1 ≤ M)
    (hs : 2 ≤ s → t ≤ M) (ht : 2 ≤ t → s ≤ M) :
    s * t ≤ M * (s + t) := by
  by_cases hs2 : 2 ≤ s
  · have htle : t ≤ M := hs hs2
    have h1 : s * t ≤ s * M := Nat.mul_le_mul_left s htle
    have h2 : s * M = M * s := Nat.mul_comm s M
    have h3 : M * s ≤ M * (s + t) := Nat.mul_le_mul_left M (Nat.le_add_right s t)
    omega
  · by_cases ht2 : 2 ≤ t
    · have hsle : s ≤ M := ht ht2
      have h1 : s * t ≤ M * t := Nat.mul_le_mul_right t hsle
      have h2 : M * t ≤ M * (s + t) := Nat.mul_le_mul_left M (Nat.le_add_left t s)
      omega
    · have hst : s * t ≤ s + t := by
        have h1 : s ≤ 1 := by omega
        have h2 : t ≤ 1 := by omega
        rcases Nat.eq_zero_or_pos s with rfl | hspos
        · simp
        · have hs1 : s = 1 := by omega
          subst hs1; omega
      have hmul : s + t ≤ M * (s + t) := by
        have := Nat.mul_le_mul_right (s + t) hM
        simpa using this
      omega

/-- Stronger factor-2 bound for nontrivial rectangles (|I| >= 2 and |J| >= 2). -/
theorem zero_spillover_nontrivial_rect_bound (M s t : Nat)
    (hs : 2 ≤ s → t ≤ M) (ht : 2 ≤ t → s ≤ M) (hs2 : 2 ≤ s) (ht2 : 2 ≤ t) :
    2 * (s * t) ≤ M * (s + t) := by
  have h1 : s * t ≤ s * M := Nat.mul_le_mul_left s (hs hs2)
  have h2 : s * t ≤ M * t := Nat.mul_le_mul_right t (ht ht2)
  rw [Nat.mul_add, Nat.mul_comm s M] at *
  omega

/-- Pure Sidon sets (M = 1) admit ZERO zero-spillover product compression on every rectangle. -/
theorem sidon_no_rect_compression (s t : Nat)
    (hs : 2 ≤ s → t ≤ 1) (ht : 2 ≤ t → s ≤ 1) :
    s * t ≤ s + t := by
  have h := zero_spillover_rect_bound 1 s t (Nat.le_refl 1) hs ht
  simpa using h

def rectAreaSum : List (Nat × Nat) → Nat
  | [] => 0
  | (s, t) :: rest => s * t + rectAreaSum rest

def rectGenSum : List (Nat × Nat) → Nat
  | [] => 0
  | (s, t) :: rest => (s + t) + rectGenSum rest

/-- Unconditional zero-spillover cover lower bound across any family of covering rectangles:
    M * sum(|I_r| + |J_r|) >= sum(|I_r| * |J_r|) >= |B|. -/
theorem zero_spillover_cover_lower_bound (M : Nat) (hM : 1 ≤ M)
    (rects : List (Nat × Nat))
    (hvalid : ∀ p ∈ rects, (2 ≤ p.1 → p.2 ≤ M) ∧ (2 ≤ p.2 → p.1 ≤ M)) :
    rectAreaSum rects ≤ M * rectGenSum rects := by
  induction rects with
  | nil => simp [rectAreaSum, rectGenSum]
  | cons p rest ih =>
    rcases p with ⟨s, t⟩
    have hp := hvalid (s, t) (List.mem_cons_self ..)
    have hrest : ∀ q ∈ rest, (2 ≤ q.1 → q.2 ≤ M) ∧ (2 ≤ q.2 → q.1 ≤ M) :=
      fun q hq => hvalid q (List.mem_cons_of_mem _ hq)
    have h1 := zero_spillover_rect_bound M s t hM hp.1 hp.2
    have h2 := ih hrest
    simp only [rectAreaSum, rectGenSum]
    rw [Nat.mul_add]
    omega

theorem zero_spillover_cover_cardinality_bound (M cardB : Nat) (hM : 1 ≤ M)
    (rects : List (Nat × Nat))
    (hcov : cardB ≤ rectAreaSum rects)
    (hvalid : ∀ p ∈ rects, (2 ≤ p.1 → p.2 ≤ M) ∧ (2 ≤ p.2 → p.1 ≤ M)) :
    cardB ≤ M * rectGenSum rects := by
  have h := zero_spillover_cover_lower_bound M hM rects hvalid
  omega

theorem sidon_cover_no_savings (cardB : Nat) (rects : List (Nat × Nat))
    (hcov : cardB ≤ rectAreaSum rects)
    (hvalid : ∀ p ∈ rects, (2 ≤ p.1 → p.2 ≤ 1) ∧ (2 ≤ p.2 → p.1 ≤ 1)) :
    cardB ≤ rectGenSum rects := by
  have h := zero_spillover_cover_cardinality_bound 1 cardB (Nat.le_refl 1) rects hcov hvalid
  simpa using h

/-- Structured B_AP of size b^2 compresses to generator sum 2*b. -/
theorem ap_compression_identity (b : Nat) :
    (b + b) * (b + b) = 4 * (b * b) := by
  have h1 : b + b = 2 * b := by omega
  rw [h1, Nat.mul_assoc 2 b (2 * b), ← Nat.mul_assoc b 2 b, Nat.mul_comm b 2,
      Nat.mul_assoc 2 b b, ← Nat.mul_assoc 2 2 (b * b)]

/-- Separation between Sidon cover cost (>= b^2) and B_AP cover cost (2*b) for b >= 3. -/
theorem sidon_strictly_worse_than_ap (b : Nat) (hb : 3 ≤ b) :
    b + b < b * b := by
  have h1 : 3 * b ≤ b * b := Nat.mul_le_mul_right b hb
  omega

/-- Spillover-allowed Sidon cover bound (from double Cauchy-Schwarz / Kovari-Sos-Turan):
    if m^2 <= t * (s^2 + m), then m^2 <= (s + t)^3 + m * (s + t), forcing s + t = Omega(m^{2/3}). -/
theorem sidon_spillover_cubic_bound (m s t : Nat) (hcs : m * m ≤ t * (s * s + m)) :
    m * m ≤ (s + t) ^ 3 + m * (s + t) := by
  have hs : s ≤ s + t := Nat.le_add_right s t
  have ht : t ≤ s + t := Nat.le_add_left t s
  have hs2 : s * s ≤ (s + t) * (s + t) := Nat.mul_le_mul hs hs
  have h1 : t * (s * s) ≤ (s + t) * ((s + t) * (s + t)) := Nat.mul_le_mul ht hs2
  have h2 : (s + t) * ((s + t) * (s + t)) = (s + t) ^ 3 := by
    rw [Nat.pow_succ, Nat.pow_two, Nat.mul_comm ((s + t) * (s + t)) (s + t)]
  have h3 : t * m ≤ m * (s + t) := by
    rw [Nat.mul_comm t m]
    exact Nat.mul_le_mul_left m ht
  rw [Nat.mul_add] at hcs
  omega

/-- Even WITH arbitrary spillover, a Sidon set of size m = k^6 (k >= 2) CANNOT be covered
    with |I| + |J| <= k^3 = sqrt(m). -/
theorem sidon_spillover_sqrt_impossible (k s t : Nat) (hk : 2 ≤ k)
    (hcs : (k ^ 6) * (k ^ 6) ≤ t * (s * s + k ^ 6)) :
    k ^ 3 < s + t := by
  have hcub := sidon_spillover_cubic_bound (k ^ 6) s t hcs
  rcases Nat.lt_or_ge (k ^ 3) (s + t) with hlt | hle
  · exact hlt
  · have hp3 : (s + t) ^ 3 ≤ (k ^ 3) ^ 3 := Nat.pow_le_pow_left hle 3
    have hm1 : k ^ 6 * (s + t) ≤ k ^ 6 * k ^ 3 := Nat.mul_le_mul_left (k ^ 6) hle
    have heq1 : (k ^ 3) ^ 3 = k ^ 9 := by rw [← Nat.pow_mul]
    have heq2 : k ^ 6 * k ^ 3 = k ^ 9 := by rw [← Nat.pow_add]
    have heq3 : k ^ 6 * k ^ 6 = k ^ 12 := by rw [← Nat.pow_add]
    have hpow : k ^ 12 = k ^ 9 * k ^ 3 := by rw [← Nat.pow_add]
    have hk3 : 8 ≤ k ^ 3 := by
      have : 2 ^ 3 ≤ k ^ 3 := Nat.pow_le_pow_left hk 3
      omega
    have hk9pos : 1 ≤ k ^ 9 := Nat.one_le_pow 9 k (by omega)
    have hgap : 2 * k ^ 9 < k ^ 9 * k ^ 3 := by
      have hle2 : k ^ 9 * 8 ≤ k ^ 9 * k ^ 3 := Nat.mul_le_mul_left (k ^ 9) hk3
      omega
    omega

-- ============================================================================
-- Section 5: Hypothetical O(sqrt(|B|))-Oracle Omega(N^{2/3}), Omega(N^{4/5})
--            and Omega(N^{4/7}) Lower Bounds
-- ============================================================================

theorem le_of_pow_le_pow (a b e : Nat) (he : 0 < e) (h : a ^ e ≤ b ^ e) : a ≤ b := by
  rcases Nat.lt_or_ge b a with hlt | hle
  · have hpow : b ^ e < a ^ e := Nat.pow_lt_pow_left hlt (by omega)
    omega
  · exact hle

theorem lt_of_pow_lt_pow (a b e : Nat) (_he : 0 < e) (h : a ^ e < b ^ e) : a < b := by
  rcases Nat.lt_or_ge a b with hlt | hge
  · exact hlt
  · have hpow : b ^ e ≤ a ^ e := Nat.pow_le_pow_left hge e
    omega

/-- Hypothetical O(sqrt(|B|)) m=2 oracle with linear-time LA (W_LA >= B):
    W_coll >= N / sqrt(B)  (written W_coll^2 * B >= N^2) and W >= max(W_coll, W_LA)
    forces W^3 >= N^2, i.e., W >= N^{2/3}. -/
theorem oracle_m2_linear_la_two_thirds (N B Wcoll Wla W : Nat)
    (hcoll : N ^ 2 ≤ Wcoll ^ 2 * B)
    (hla : B ≤ Wla)
    (hW1 : Wcoll ≤ W) (hW2 : Wla ≤ W) :
    N ^ 2 ≤ W ^ 3 := by
  have h1 : Wcoll ^ 2 ≤ W ^ 2 := Nat.pow_le_pow_left hW1 2
  have h2 : B ≤ W := Nat.le_trans hla hW2
  have h3 : Wcoll ^ 2 * B ≤ W ^ 2 * W := Nat.mul_le_mul h1 h2
  have h4 : W ^ 2 * W = W ^ 3 := (Nat.pow_succ W 2).symm
  omega

/-- Exact constant-preserving m=2 linear-LA bound with P_hit = B^2 / (2N):
    W_coll >= 2N / sqrt(B) forces W^3 >= 4 N^2 = (2N)^2. -/
theorem oracle_m2_linear_la_with_const (N B Wcoll Wla W : Nat)
    (hcoll : (2 * N) ^ 2 ≤ Wcoll ^ 2 * B)
    (hla : B ≤ Wla)
    (hW1 : Wcoll ≤ W) (hW2 : Wla ≤ W) :
    (2 * N) ^ 2 ≤ W ^ 3 := by
  have h1 : Wcoll ^ 2 ≤ W ^ 2 := Nat.pow_le_pow_left hW1 2
  have h2 : B ≤ W := Nat.le_trans hla hW2
  have h3 : Wcoll ^ 2 * B ≤ W ^ 2 * W := Nat.mul_le_mul h1 h2
  have h4 : W ^ 2 * W = W ^ 3 := (Nat.pow_succ W 2).symm
  omega

/-- Hypothetical O(sqrt(|B|)) m=2 oracle with sparse quadratic LA (W_LA >= B^2):
    W_coll >= N / sqrt(B) and W >= max(W_coll, B^2) forces W^5 >= N^4, i.e., W >= N^{4/5}. -/
theorem oracle_m2_quad_la_four_fifths (N B Wcoll Wla W : Nat)
    (hcoll : N ^ 2 ≤ Wcoll ^ 2 * B)
    (hla : B ^ 2 ≤ Wla)
    (hW1 : Wcoll ≤ W) (hW2 : Wla ≤ W) :
    N ^ 4 ≤ W ^ 5 := by
  have hsq : (N ^ 2) ^ 2 ≤ (Wcoll ^ 2 * B) ^ 2 := Nat.pow_le_pow_left hcoll 2
  have hN4 : (N ^ 2) ^ 2 = N ^ 4 := by rw [← Nat.pow_mul]
  have hprod : (Wcoll ^ 2 * B) ^ 2 = Wcoll ^ 4 * B ^ 2 := by
    rw [Nat.mul_pow, ← Nat.pow_mul]
  have h1 : Wcoll ^ 4 ≤ W ^ 4 := Nat.pow_le_pow_left hW1 4
  have h2 : B ^ 2 ≤ W := Nat.le_trans hla hW2
  have h3 : Wcoll ^ 4 * B ^ 2 ≤ W ^ 4 * W := Nat.mul_le_mul h1 h2
  have h4 : W ^ 4 * W = W ^ 5 := (Nat.pow_succ W 4).symm
  omega

/-- Exact constant-preserving m=2 quadratic-LA bound with P_hit = B^2 / (2N):
    W^5 >= (2N)^4 = 16 N^4. -/
theorem oracle_m2_quad_la_with_const (N B Wcoll Wla W : Nat)
    (hcoll : (2 * N) ^ 2 ≤ Wcoll ^ 2 * B)
    (hla : B ^ 2 ≤ Wla)
    (hW1 : Wcoll ≤ W) (hW2 : Wla ≤ W) :
    (2 * N) ^ 4 ≤ W ^ 5 := by
  have hsq : ((2 * N) ^ 2) ^ 2 ≤ (Wcoll ^ 2 * B) ^ 2 := Nat.pow_le_pow_left hcoll 2
  have hN4 : ((2 * N) ^ 2) ^ 2 = (2 * N) ^ 4 := by rw [← Nat.pow_mul]
  have hprod : (Wcoll ^ 2 * B) ^ 2 = Wcoll ^ 4 * B ^ 2 := by
    rw [Nat.mul_pow, ← Nat.pow_mul]
  have h1 : Wcoll ^ 4 ≤ W ^ 4 := Nat.pow_le_pow_left hW1 4
  have h2 : B ^ 2 ≤ W := Nat.le_trans hla hW2
  have h3 : Wcoll ^ 4 * B ^ 2 ≤ W ^ 4 * W := Nat.mul_le_mul h1 h2
  have h4 : W ^ 4 * W = W ^ 5 := (Nat.pow_succ W 4).symm
  omega

/-- Even the linear-LA N^{2/3} bound strictly exceeds Pollard rho R <= sqrt(N) for all R >= 2. -/
theorem oracle_m2_linear_la_strictly_worse_than_rho (N R W : Nat)
    (hR : R ^ 2 ≤ N) (hR2 : 2 ≤ R) (hW : N ^ 2 ≤ W ^ 3) :
    R < W := by
  apply lt_of_pow_lt_pow R W 6 (by omega)
  have h1 : (R ^ 2) ^ 4 ≤ N ^ 4 := Nat.pow_le_pow_left hR 4
  have h2 : (R ^ 2) ^ 4 = R ^ 8 := by rw [← Nat.pow_mul]
  have h3 : (N ^ 2) ^ 2 ≤ (W ^ 3) ^ 2 := Nat.pow_le_pow_left hW 2
  have h4 : (N ^ 2) ^ 2 = N ^ 4 := by rw [← Nat.pow_mul]
  have h5 : (W ^ 3) ^ 2 = W ^ 6 := by rw [← Nat.pow_mul]
  have h6 : R ^ 6 < R ^ 8 := Nat.pow_lt_pow_right hR2 (by omega)
  omega

/-- Quadratic-LA N^{4/5} bound strictly exceeds Pollard rho R <= sqrt(N) for all R >= 2. -/
theorem oracle_m2_quad_la_strictly_worse_than_rho (N R W : Nat)
    (hR : R ^ 2 ≤ N) (hR2 : 2 ≤ R) (hW : N ^ 4 ≤ W ^ 5) :
    R < W := by
  apply lt_of_pow_lt_pow R W 10 (by omega)
  have h1 : (R ^ 2) ^ 8 ≤ N ^ 8 := Nat.pow_le_pow_left hR 8
  have h2 : (R ^ 2) ^ 8 = R ^ 16 := by rw [← Nat.pow_mul]
  have h3 : (N ^ 4) ^ 2 ≤ (W ^ 5) ^ 2 := Nat.pow_le_pow_left hW 2
  have h4 : (N ^ 4) ^ 2 = N ^ 8 := by rw [← Nat.pow_mul]
  have h5 : (W ^ 5) ^ 2 = W ^ 10 := by rw [← Nat.pow_mul]
  have h6 : R ^ 10 < R ^ 16 := Nat.pow_lt_pow_right hR2 (by omega)
  omega

/-- Hypothetical magical O(sqrt(|B|)) m=3 trivariate oracle with quadratic LA (W_LA >= B^2):
    W_coll >= N / B^{3/2} (i.e. W_coll^2 * B^3 >= N^2) forces W^7 >= N^4, i.e., W >= N^{4/7}. -/
theorem oracle_m3_magic_sqrt_quad_la_four_sevenths (N B Wcoll Wla W : Nat)
    (hcoll : N ^ 2 ≤ Wcoll ^ 2 * B ^ 3)
    (hla : B ^ 2 ≤ Wla)
    (hW1 : Wcoll ≤ W) (hW2 : Wla ≤ W) :
    N ^ 4 ≤ W ^ 7 := by
  have hsq : (N ^ 2) ^ 2 ≤ (Wcoll ^ 2 * B ^ 3) ^ 2 := Nat.pow_le_pow_left hcoll 2
  have hN4 : (N ^ 2) ^ 2 = N ^ 4 := by rw [← Nat.pow_mul]
  have hprod : (Wcoll ^ 2 * B ^ 3) ^ 2 = Wcoll ^ 4 * (B ^ 2) ^ 3 := by
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul, ← Nat.pow_mul]
  have h1 : Wcoll ^ 4 ≤ W ^ 4 := Nat.pow_le_pow_left hW1 4
  have h2 : (B ^ 2) ^ 3 ≤ W ^ 3 := Nat.pow_le_pow_left (Nat.le_trans hla hW2) 3
  have h3 : Wcoll ^ 4 * (B ^ 2) ^ 3 ≤ W ^ 4 * W ^ 3 := Nat.mul_le_mul h1 h2
  have h4 : W ^ 4 * W ^ 3 = W ^ 7 := by rw [← Nat.pow_add]
  omega

/-- Even the magical O(sqrt(|B|)) m=3 oracle with quadratic LA (N^{4/7}) loses to Pollard rho. -/
theorem oracle_m3_magic_quad_la_strictly_worse_than_rho (N R W : Nat)
    (hR : R ^ 2 ≤ N) (hR2 : 2 ≤ R) (hW : N ^ 4 ≤ W ^ 7) :
    R < W := by
  apply lt_of_pow_lt_pow R W 14 (by omega)
  have h1 : (R ^ 2) ^ 8 ≤ N ^ 8 := Nat.pow_le_pow_left hR 8
  have h2 : (R ^ 2) ^ 8 = R ^ 16 := by rw [← Nat.pow_mul]
  have h3 : (N ^ 4) ^ 2 ≤ (W ^ 7) ^ 2 := Nat.pow_le_pow_left hW 2
  have h4 : (N ^ 4) ^ 2 = N ^ 8 := by rw [← Nat.pow_mul]
  have h5 : (W ^ 7) ^ 2 = W ^ 14 := by rw [← Nat.pow_mul]
  have h6 : R ^ 14 < R ^ 16 := Nat.pow_lt_pow_right hR2 (by omega)
  omega

/-- Looped m=3 over an O(sqrt(|B|)) m=2 oracle has per-attempt cost B^{3/2} and P_hit = B^3/N,
    so W_coll = B * B^{3/2} / (B^3/N) = N / sqrt(B), hitting the EXACT same N^{2/3} & N^{4/5} walls. -/
theorem oracle_m3_looped_m2_reduces_to_m2_coll (N B Wcoll : Nat) (hB : 0 < B)
    (hloop : N ^ 2 * B ^ 5 ≤ Wcoll ^ 2 * B ^ 6) :
    N ^ 2 ≤ Wcoll ^ 2 * B := by
  have hB5 : 0 < B ^ 5 := Nat.pow_pos hB
  have hrew : Wcoll ^ 2 * B ^ 6 = (Wcoll ^ 2 * B) * B ^ 5 := by
    rw [Nat.mul_assoc, ← Nat.pow_succ']
  rw [hrew] at hloop
  exact Nat.le_of_mul_le_mul_right hloop hB5

theorem oracle_m3_looped_m2_four_fifths (N B Wcoll Wla W : Nat) (hB : 0 < B)
    (hloop : N ^ 2 * B ^ 5 ≤ Wcoll ^ 2 * B ^ 6)
    (hla : B ^ 2 ≤ Wla)
    (hW1 : Wcoll ≤ W) (hW2 : Wla ≤ W) :
    N ^ 4 ≤ W ^ 5 :=
  oracle_m2_quad_la_four_fifths N B Wcoll Wla W
    (oracle_m3_looped_m2_reduces_to_m2_coll N B Wcoll hB hloop) hla hW1 hW2

theorem sub_sq_identity_le (a b : Nat) (h : b ≤ a) :
    (a + b) ^ 2 = (a - b) * (a - b) + 4 * a * b := by
  have h1 : a = (a - b) + b := (Nat.sub_add_cancel h).symm
  have h2 : (a + b) ^ 2 = ((a - b) + 2 * b) * ((a - b) + 2 * b) := by
    rw [Nat.pow_two]
    have : a + b = (a - b) + 2 * b := by omega
    rw [this]
  rw [h2, Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have h3 : 4 * a * b = 4 * ((a - b) + b) * b := by rw [← h1]
  rw [h3, Nat.mul_add, Nat.add_mul]
  have h4 : 2 * b * (a - b) = (a - b) * (2 * b) := Nat.mul_comm _ _
  have h5 : (a - b) * (2 * b) + 2 * b * (a - b) = 4 * (a - b) * b := by
    rw [h4]
    have t1 : (a - b) * (2 * b) = 2 * (a - b) * b := by
      rw [← Nat.mul_assoc, Nat.mul_comm (a - b) 2]
    rw [t1]
    rw [← Nat.add_mul, ← Nat.add_mul]
  have h6 : 2 * b * (2 * b) = 4 * b * b := by
    rw [Nat.mul_assoc 2 b (2 * b), ← Nat.mul_assoc b 2 b, Nat.mul_comm b 2,
        Nat.mul_assoc 2 b b, ← Nat.mul_assoc 2 2 (b * b), Nat.mul_assoc 4 b b]
  omega

/-- AM-GM barrier for polynomial resultant BSGS gcd(h_I, h_J): B * M >= N forces (B + M)^2 >= 4 N. -/
theorem poly_bsgs_am_gm_barrier (N B M : Nat) (hcov : N ≤ B * M) :
    4 * N ≤ (B + M) ^ 2 := by
  have hdiff : 4 * B * M ≤ (B + M) ^ 2 := by
    rcases Nat.le_total M B with h | h
    · have hid := sub_sq_identity_le B M h; omega
    · have hid := sub_sq_identity_le M B h
      have hc1 : B + M = M + B := Nat.add_comm B M
      have hc2 : 4 * B * M = 4 * M * B := by
        rw [Nat.mul_assoc, Nat.mul_comm B M, ← Nat.mul_assoc]
      rw [hc1, hc2]; omega
  have hmul : 4 * N ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 hcov
  have hassoc : 4 * (B * M) = 4 * B * M := (Nat.mul_assoc 4 B M).symm
  omega

theorem poly_bsgs_polylog_strictly_slower (Wbase L : Nat) (hW : 1 ≤ Wbase) (hL : 2 ≤ L) :
    Wbase < Wbase * L := by
  have h1 : Wbase * 2 ≤ Wbase * L := Nat.mul_le_mul_left Wbase hL
  omega

-- ============================================================================
-- Section 6: Concrete Cryptographic-Scale Separations (2^64, 2^128, 2^256)
-- ============================================================================

/-- Helper: symbolic power comparison avoiding unary evaluation of large exponents. -/
theorem pow2_lt_of_exp_lt {e1 e2 : Nat} (h : e1 < e2) : 2 ^ e1 < 2 ^ e2 :=
  Nat.pow_lt_pow_right (by omega) h

theorem pow2_mul_exp (a b : Nat) : (2 ^ a) ^ b = 2 ^ (a * b) :=
  (Nat.pow_mul 2 a b).symm

theorem pow2_pow_lt_of_mul_lt {a b c d : Nat} (h : a * b < c * d) :
    (2 ^ a) ^ b < (2 ^ c) ^ d := by
  rw [pow2_mul_exp, pow2_mul_exp]
  exact pow2_lt_of_exp_lt h

/-- At N = 2^256, even linear-LA m=2 VeluSqrt oracle requires W > 2^170 (> 2^42x Pollard rho). -/
theorem crypto_256_m2_linear_la_gap (W : Nat) (hW : (2 ^ 256) ^ 2 ≤ W ^ 3) :
    2 ^ 170 < W := by
  apply lt_of_pow_lt_pow (2 ^ 170) W 3 (by omega)
  exact Nat.lt_of_lt_of_le (pow2_pow_lt_of_mul_lt (by omega)) hW

/-- At N = 2^256, quadratic-LA m=2 VeluSqrt oracle requires W > 2^204 (> 2^76x Pollard rho). -/
theorem crypto_256_m2_quad_la_gap (W : Nat) (hW : (2 ^ 256) ^ 4 ≤ W ^ 5) :
    2 ^ 204 < W := by
  apply lt_of_pow_lt_pow (2 ^ 204) W 5 (by omega)
  exact Nat.lt_of_lt_of_le (pow2_pow_lt_of_mul_lt (by omega)) hW

/-- At N = 2^256, even magical sqrt(|B|) m=3 oracle + quad LA requires W > 2^146 (> 2^18x rho). -/
theorem crypto_256_m3_magic_quad_la_gap (W : Nat) (hW : (2 ^ 256) ^ 4 ≤ W ^ 7) :
    2 ^ 146 < W := by
  apply lt_of_pow_lt_pow (2 ^ 146) W 7 (by omega)
  exact Nat.lt_of_lt_of_le (pow2_pow_lt_of_mul_lt (by omega)) hW

/-- At N = 2^128, linear-LA m=2 oracle requires W > 2^85 (> 2^21x Pollard rho). -/
theorem crypto_128_m2_linear_la_gap (W : Nat) (hW : (2 ^ 128) ^ 2 ≤ W ^ 3) :
    2 ^ 85 < W := by
  apply lt_of_pow_lt_pow (2 ^ 85) W 3 (by omega)
  exact Nat.lt_of_lt_of_le (pow2_pow_lt_of_mul_lt (by omega)) hW

/-- At N = 2^128, quadratic-LA m=2 oracle requires W > 2^102 (> 2^38x Pollard rho). -/
theorem crypto_128_m2_quad_la_gap (W : Nat) (hW : (2 ^ 128) ^ 4 ≤ W ^ 5) :
    2 ^ 102 < W := by
  apply lt_of_pow_lt_pow (2 ^ 102) W 5 (by omega)
  exact Nat.lt_of_lt_of_le (pow2_pow_lt_of_mul_lt (by omega)) hW

/-- At N = 2^64, linear-LA m=2 oracle requires W > 2^42 (> 2^10x Pollard rho). -/
theorem crypto_64_m2_linear_la_gap (W : Nat) (hW : (2 ^ 64) ^ 2 ≤ W ^ 3) :
    2 ^ 42 < W := by
  apply lt_of_pow_lt_pow (2 ^ 42) W 3 (by omega)
  exact Nat.lt_of_lt_of_le (pow2_pow_lt_of_mul_lt (by omega)) hW

/-- At N = 2^64, quadratic-LA m=2 oracle requires W > 2^51 (> 2^19x Pollard rho). -/
theorem crypto_64_m2_quad_la_gap (W : Nat) (hW : (2 ^ 64) ^ 4 ≤ W ^ 5) :
    2 ^ 51 < W := by
  apply lt_of_pow_lt_pow (2 ^ 51) W 5 (by omega)
  exact Nat.lt_of_lt_of_le (pow2_pow_lt_of_mul_lt (by omega)) hW

/-- Quadratic-LA N^{4/5} dominates linear-LA N^{2/3}: N^{12} > N^{10} for all N >= 2. -/
theorem oracle_quad_la_dominates_linear_la (N : Nat) (hN : 2 ≤ N) :
    (N ^ 2) ^ 5 < (N ^ 4) ^ 3 := by
  rw [← Nat.pow_mul, ← Nat.pow_mul]
  exact Nat.pow_lt_pow_right hN (by omega)

/-- VeluSqrt generator count bound: b + b' + |K| < 3 * b + b' when |K| < 2 * b. -/
theorem velu_total_points_sqrt_bound (d b : Nat) (hb : 0 < b) :
    b + (d / (2 * b)) + (d - 2 * b * (d / (2 * b))) < 3 * b + d / (2 * b) := by
  have hK := velu_leftover_bound d b hb
  omega

/-- Balanced b = b' gives 2 * b^2 covered indices from only 2 * b generators. -/
theorem velu_balanced_coverage_vs_generators (b : Nat) :
    (b + b) * (b + b) = 2 * (2 * b * b) := by
  have h1 : b + b = 2 * b := by omega
  rw [h1, Nat.mul_assoc 2 b (2 * b), ← Nat.mul_assoc b 2 b, Nat.mul_comm b 2,
      Nat.mul_assoc 2 b b, ← Nat.mul_assoc 2 2 (b * b)]

end VeluSqrtBiquadraticResultant
