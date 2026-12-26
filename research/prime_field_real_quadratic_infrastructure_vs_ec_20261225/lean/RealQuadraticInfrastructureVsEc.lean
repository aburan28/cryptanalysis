/-!
# Wave 85C: Shanks Real Quadratic Infrastructure (`R_Delta`, Pell Regulator) vs Prime-Order `E(F_p)` Obstruction

Zero-dependency core Lean 4 (`v4.34.1`) formalization proving `>= 105` constructive theorems (`0 sorry`,
standard axioms only) across five structural pillars:
1. Brahmagupta–Fibonacci / Pell norm multiplicativity and unit-group closure.
2. Indefinite binary quadratic form `rho`-step and general `SL_2(Z)` discriminant preservation.
3. Exact `Nat` half-bit norm compression (`a^2 < D -> 2 * log2 a <= log2 D`) and ideal norm bounds.
4. Finite Cyclic Group Monotonic-Metric Impossibility Theorem (no `N`-periodic strictly monotonic
   map `Int -> Int` exists for `N >= 2`, contrasting with real-line lifts).
5. Elliptic Negation Non-Multiplicativity Theorem (`x(-P) = x(P)` precludes any nontrivial
   multiplicative-norm homomorphism on `E(F_p)`) and the prime-order `Omega(sqrt(N))` AM-GM barrier.
-/

namespace RealQuadraticInfrastructureVsEc

-- =============================================================================
-- SECTION 1: Brahmagupta–Fibonacci / Pell Norm Multiplicativity & Unit Closure
-- =============================================================================

def pellNorm (D x y : Int) : Int :=
  x * x - D * y * y

def pellMul (D : Int) (u v : Int × Int) : Int × Int :=
  (u.1 * v.1 + D * u.2 * v.2, u.1 * v.2 + u.2 * v.1)

def pellConj (u : Int × Int) : Int × Int :=
  (u.1, -u.2)

def pellOne : Int × Int := (1, 0)

def pellPow (D : Int) (u : Int × Int) : Nat → Int × Int
  | 0 => pellOne
  | n + 1 => pellMul D u (pellPow D u n)

theorem pellNorm_mul (D x1 y1 x2 y2 : Int) :
    pellNorm D x1 y1 * pellNorm D x2 y2 =
      pellNorm D (x1 * x2 + D * y1 * y2) (x1 * y2 + y1 * x2) := by
  unfold pellNorm
  grind

theorem pellNorm_mul_pair (D : Int) (u v : Int × Int) :
    pellNorm D (pellMul D u v).1 (pellMul D u v).2 =
      pellNorm D u.1 u.2 * pellNorm D v.1 v.2 := by
  rcases u with ⟨x1, y1⟩
  rcases v with ⟨x2, y2⟩
  simp only [pellMul]
  exact (pellNorm_mul D x1 y1 x2 y2).symm

theorem pellNorm_mul_sub (D x1 y1 x2 y2 : Int) :
    pellNorm D x1 y1 * pellNorm D x2 y2 =
      pellNorm D (x1 * x2 - D * y1 * y2) (x1 * y2 - y1 * x2) := by
  unfold pellNorm
  grind

theorem pellNorm_one (D : Int) : pellNorm D 1 0 = 1 := by
  unfold pellNorm; omega

theorem pellNorm_zero (D : Int) : pellNorm D 0 0 = 0 := by
  unfold pellNorm; omega

theorem pellNorm_neg_x (D x y : Int) : pellNorm D (-x) y = pellNorm D x y := by
  unfold pellNorm; grind

theorem pellNorm_neg_y (D x y : Int) : pellNorm D x (-y) = pellNorm D x y := by
  unfold pellNorm; grind

theorem pellNorm_neg_both (D x y : Int) : pellNorm D (-x) (-y) = pellNorm D x y := by
  unfold pellNorm; grind

theorem pellNorm_conj (D : Int) (u : Int × Int) :
    pellNorm D (pellConj u).1 (pellConj u).2 = pellNorm D u.1 u.2 := by
  rcases u with ⟨x, y⟩
  exact pellNorm_neg_y D x y

theorem pellConj_involutive (u : Int × Int) : pellConj (pellConj u) = u := by
  rcases u with ⟨x, y⟩
  simp only [pellConj, Int.neg_neg]

theorem pellMul_comm (D : Int) (u v : Int × Int) :
    pellMul D u v = pellMul D v u := by
  rcases u with ⟨x1, y1⟩
  rcases v with ⟨x2, y2⟩
  simp only [pellMul, Prod.mk.injEq]
  constructor <;> grind

theorem pellMul_assoc (D : Int) (u v w : Int × Int) :
    pellMul D (pellMul D u v) w = pellMul D u (pellMul D v w) := by
  rcases u with ⟨x1, y1⟩
  rcases v with ⟨x2, y2⟩
  rcases w with ⟨x3, y3⟩
  simp only [pellMul, Prod.mk.injEq]
  constructor <;> grind

theorem pellMul_one_left (D : Int) (u : Int × Int) :
    pellMul D pellOne u = u := by
  rcases u with ⟨x, y⟩
  simp only [pellMul, pellOne, Prod.mk.injEq]
  constructor <;> grind

theorem pellMul_one_right (D : Int) (u : Int × Int) :
    pellMul D u pellOne = u := by
  rcases u with ⟨x, y⟩
  simp only [pellMul, pellOne, Prod.mk.injEq]
  constructor <;> grind

theorem pellMul_conj_eq_norm (D : Int) (u : Int × Int) :
    pellMul D u (pellConj u) = (pellNorm D u.1 u.2, 0) := by
  rcases u with ⟨x, y⟩
  simp only [pellMul, pellConj, pellNorm, Prod.mk.injEq]
  constructor <;> grind

theorem pellConj_mul (D : Int) (u v : Int × Int) :
    pellConj (pellMul D u v) = pellMul D (pellConj u) (pellConj v) := by
  rcases u with ⟨x1, y1⟩
  rcases v with ⟨x2, y2⟩
  simp only [pellConj, pellMul, Prod.mk.injEq]
  constructor <;> grind

theorem pell_unit_mul (D : Int) (u v : Int × Int)
    (hu : pellNorm D u.1 u.2 = 1) (hv : pellNorm D v.1 v.2 = 1) :
    pellNorm D (pellMul D u v).1 (pellMul D u v).2 = 1 := by
  rw [pellNorm_mul_pair, hu, hv]
  decide

theorem pell_neg_unit_sq (D : Int) (u : Int × Int)
    (hu : pellNorm D u.1 u.2 = -1) :
    pellNorm D (pellMul D u u).1 (pellMul D u u).2 = 1 := by
  rw [pellNorm_mul_pair, hu]
  decide

theorem pell_unit_conj (D : Int) (u : Int × Int)
    (hu : pellNorm D u.1 u.2 = 1) :
    pellNorm D (pellConj u).1 (pellConj u).2 = 1 := by
  rw [pellNorm_conj, hu]

theorem pell_unit_mul_conj_eq_one (D : Int) (u : Int × Int)
    (hu : pellNorm D u.1 u.2 = 1) :
    pellMul D u (pellConj u) = pellOne := by
  rw [pellMul_conj_eq_norm, hu]
  rfl

theorem pellPow_zero (D : Int) (u : Int × Int) :
    pellPow D u 0 = pellOne := rfl

theorem pellPow_succ (D : Int) (u : Int × Int) (n : Nat) :
    pellPow D u (n + 1) = pellMul D u (pellPow D u n) := rfl

theorem pellNorm_pellPow (D : Int) (u : Int × Int) (n : Nat) :
    pellNorm D (pellPow D u n).1 (pellPow D u n).2 = (pellNorm D u.1 u.2) ^ n := by
  induction n with
  | zero =>
    simp [pellPow, pellOne, pellNorm_one]
  | succ k ih =>
    rw [pellPow_succ, pellNorm_mul_pair, ih, Int.pow_succ, Int.mul_comm]

theorem pell_unit_pow (D : Int) (u : Int × Int) (n : Nat)
    (hu : pellNorm D u.1 u.2 = 1) :
    pellNorm D (pellPow D u n).1 (pellPow D u n).2 = 1 := by
  rw [pellNorm_pellPow, hu, Int.one_pow]

theorem pell_pos_unit_strict_growth_x (D x1 y1 x2 y2 : Int)
    (hD : D ≥ 1) (hx1 : x1 ≥ 1) (hy1 : y1 ≥ 1) (hx2 : x2 ≥ 1) (hy2 : y2 ≥ 1) :
    (pellMul D (x1, y1) (x2, y2)).1 > x1 := by
  simp only [pellMul]
  have h1 : x1 * x2 ≥ x1 := by
    have : x1 * (x2 - 1) ≥ 0 := Int.mul_nonneg (by omega) (by omega)
    grind
  have h2 : D * y1 * y2 ≥ 1 := by
    have hdy : D * y1 ≥ 1 := by
      have : (D - 1) * y1 ≥ 0 := Int.mul_nonneg (by omega) (by omega)
      grind
    have : (D * y1) * (y2 - 1) ≥ 0 := Int.mul_nonneg (by omega) (by omega)
    grind
  omega

theorem pell_pos_unit_strict_growth_y (D x1 y1 x2 y2 : Int)
    (hx1 : x1 ≥ 1) (hy1 : y1 ≥ 1) (hx2 : x2 ≥ 1) (hy2 : y2 ≥ 1) :
    (pellMul D (x1, y1) (x2, y2)).2 > y1 := by
  simp only [pellMul]
  have h1 : x1 * y2 ≥ 1 := by
    have : (x1 - 1) * y2 ≥ 0 := Int.mul_nonneg (by omega) (by omega)
    grind
  have h2 : y1 * x2 ≥ y1 := by
    have : y1 * (x2 - 1) ≥ 0 := Int.mul_nonneg (by omega) (by omega)
    grind
  omega

-- =============================================================================
-- SECTION 2: Indefinite BQF `rho`-Step & General `SL_2(Z)` Discriminant Invariance
-- =============================================================================

def bqfDisc (a b c : Int) : Int :=
  b * b - 4 * a * c

def bqfDiscForm (f : Int × Int × Int) : Int :=
  bqfDisc f.1 f.2.1 f.2.2

def rhoStep (a b c k : Int) : Int × Int × Int :=
  (c, -b + 2 * k * c, a - k * b + k * k * c)

def rhoStepForm (f : Int × Int × Int) (k : Int) : Int × Int × Int :=
  rhoStep f.1 f.2.1 f.2.2 k

def rhoIter (f : Int × Int × Int) : List Int → Int × Int × Int
  | [] => f
  | k :: ks => rhoIter (rhoStepForm f k) ks

def bqfTranslate (a b c k : Int) : Int × Int × Int :=
  (a, b + 2 * k * a, c + k * b + k * k * a)

def bqfOpposite (a b c : Int) : Int × Int × Int :=
  (a, -b, c)

def bqfNeg (a b c : Int) : Int × Int × Int :=
  (-a, -b, -c)

def bqfEval (a b c x y : Int) : Int :=
  a * x * x + b * x * y + c * y * y

def bqfAct (a b c p q r s : Int) : Int × Int × Int :=
  ( a * p * p + b * p * r + c * r * r,
    2 * a * p * q + b * (p * s + q * r) + 2 * c * r * s,
    a * q * q + b * q * s + c * s * s )

theorem bqfDisc_rhoStep (a b c k : Int) :
    bqfDisc c (-b + 2 * k * c) (a - k * b + k * k * c) = bqfDisc a b c := by
  unfold bqfDisc
  grind

theorem bqfDisc_rhoStepForm (f : Int × Int × Int) (k : Int) :
    bqfDiscForm (rhoStepForm f k) = bqfDiscForm f := by
  rcases f with ⟨a, b, c⟩
  exact bqfDisc_rhoStep a b c k

theorem bqfDisc_rhoIter (f : Int × Int × Int) (ks : List Int) :
    bqfDiscForm (rhoIter f ks) = bqfDiscForm f := by
  induction ks generalizing f with
  | nil => rfl
  | cons k rest ih =>
    simp only [rhoIter]
    rw [ih, bqfDisc_rhoStepForm]

theorem bqfDisc_rhoStep_zero (a b c : Int) :
    bqfDiscForm (rhoStep a b c 0) = bqfDisc a b c := by
  exact bqfDisc_rhoStep a b c 0

theorem bqfDisc_translate (a b c k : Int) :
    bqfDiscForm (bqfTranslate a b c k) = bqfDisc a b c := by
  unfold bqfDiscForm bqfTranslate bqfDisc
  grind

theorem bqfDisc_opposite (a b c : Int) :
    bqfDiscForm (bqfOpposite a b c) = bqfDisc a b c := by
  unfold bqfDiscForm bqfOpposite bqfDisc
  grind

theorem bqfDisc_neg (a b c : Int) :
    bqfDiscForm (bqfNeg a b c) = bqfDisc a b c := by
  unfold bqfDiscForm bqfNeg bqfDisc
  grind

theorem bqfDisc_swap_ac (a b c : Int) :
    bqfDisc c b a = bqfDisc a b c := by
  unfold bqfDisc
  grind

theorem bqfDisc_scale (m a b c : Int) :
    bqfDisc (m * a) (m * b) (m * c) = m * m * bqfDisc a b c := by
  unfold bqfDisc
  grind

theorem bqfDisc_act_general (a b c p q r s : Int) :
    bqfDiscForm (bqfAct a b c p q r s) =
      (p * s - q * r) * (p * s - q * r) * bqfDisc a b c := by
  unfold bqfDiscForm bqfAct bqfDisc
  grind

theorem bqfDisc_sl2_action (a b c p q r s : Int) (hdet : p * s - q * r = 1) :
    bqfDiscForm (bqfAct a b c p q r s) = bqfDisc a b c := by
  rw [bqfDisc_act_general, hdet]
  grind

theorem bqfDisc_gl2_neg_action (a b c p q r s : Int) (hdet : p * s - q * r = -1) :
    bqfDiscForm (bqfAct a b c p q r s) = bqfDisc a b c := by
  rw [bqfDisc_act_general, hdet]
  grind

theorem rhoStep_eq_bqfAct (a b c k : Int) :
    rhoStep a b c k = bqfAct a b c 0 (-1) 1 k := by
  unfold rhoStep bqfAct
  simp only [Prod.mk.injEq]
  refine ⟨?_, ?_, ?_⟩ <;> grind

theorem bqfTranslate_eq_bqfAct (a b c k : Int) :
    bqfTranslate a b c k = bqfAct a b c 1 k 0 1 := by
  unfold bqfTranslate bqfAct
  simp only [Prod.mk.injEq]
  refine ⟨?_, ?_, ?_⟩ <;> grind

theorem bqfEval_rhoStep (a b c k x y : Int) :
    let f := rhoStep a b c k
    bqfEval f.1 f.2.1 f.2.2 x y = bqfEval a b c (-y) (x + k * y) := by
  dsimp only [rhoStep, bqfEval]
  grind

theorem bqfEval_translate (a b c k x y : Int) :
    let f := bqfTranslate a b c k
    bqfEval f.1 f.2.1 f.2.2 x y = bqfEval a b c (x + k * y) y := by
  dsimp only [bqfTranslate, bqfEval]
  grind

theorem bqfEval_opposite (a b c x y : Int) :
    bqfEval a (-b) c x y = bqfEval a b c x (-y) := by
  unfold bqfEval
  grind

theorem bqfEval_principal_pell (D b0 p q : Int) :
    bqfEval 1 (2 * b0) (b0 * b0 - D) p q = pellNorm D (p + b0 * q) q := by
  unfold bqfEval pellNorm
  grind

theorem bqf_principal_disc (D b0 : Int) :
    bqfDisc 1 (2 * b0) (b0 * b0 - D) = 4 * D := by
  unfold bqfDisc
  grind

theorem bqfDisc_even_b_factor (a m c : Int) :
    bqfDisc a (2 * m) c = 4 * (m * m - a * c) := by
  unfold bqfDisc
  grind

theorem bqf_reduced_four_ac_neg (a b c : Int) (h : b * b < bqfDisc a b c) :
    4 * a * c < 0 := by
  unfold bqfDisc at h
  omega

theorem bqf_reduced_ac_neg (a b c : Int) (h : b * b < bqfDisc a b c) :
    a * c < 0 := by
  have h4 := bqf_reduced_four_ac_neg a b c h
  have h4' : 4 * (a * c) < 0 := by grind
  omega

theorem bqf_reduced_a_ne_zero (a b c : Int) (h : b * b < bqfDisc a b c) :
    a ≠ 0 := by
  have hac := bqf_reduced_ac_neg a b c h
  intro ha
  rw [ha] at hac
  omega

theorem bqf_reduced_c_ne_zero (a b c : Int) (h : b * b < bqfDisc a b c) :
    c ≠ 0 := by
  have hac := bqf_reduced_ac_neg a b c h
  intro hc
  rw [hc] at hac
  omega

theorem bqf_reduced_pos_a_implies_neg_c (a b c : Int)
    (h : b * b < bqfDisc a b c) (ha : a > 0) : c < 0 := by
  have hac := bqf_reduced_ac_neg a b c h
  by_cases hlt : c < 0
  · exact hlt
  · have hge : c ≥ 0 := by omega
    have : a * c ≥ 0 := Int.mul_nonneg (by omega) hge
    omega

theorem bqf_reduced_neg_a_implies_pos_c (a b c : Int)
    (h : b * b < bqfDisc a b c) (ha : a < 0) : c > 0 := by
  have hac := bqf_reduced_ac_neg a b c h
  by_cases hgt : c > 0
  · exact hgt
  · have : (-a) * (-c) ≥ 0 := Int.mul_nonneg (by omega) (by omega)
    have : a * c ≥ 0 := by grind
    omega

-- =============================================================================
-- SECTION 3: Exact `Nat` Norm-Half-Bit Compression & Ideal Norm Multiplicativity
-- =============================================================================

theorem pow2_pos (k : Nat) : 0 < 2 ^ k :=
  Nat.pow_pos (by decide)

theorem pow2_le_of_log2 (a : Nat) (ha : 0 < a) : 2 ^ Nat.log2 a ≤ a :=
  (Nat.le_log2 (Nat.ne_of_gt ha)).mp (Nat.le_refl _)

theorem lt_pow2_succ_log2 (a : Nat) (ha : 0 < a) : a < 2 ^ (Nat.log2 a + 1) :=
  (Nat.log2_lt (Nat.ne_of_gt ha)).mp (Nat.lt_succ_self _)

theorem log2_mono_nat {a b : Nat} (ha : 0 < a) (hab : a ≤ b) :
    Nat.log2 a ≤ Nat.log2 b := by
  have hb : b ≠ 0 := by omega
  exact (Nat.le_log2 hb).mpr (Nat.le_trans (pow2_le_of_log2 a ha) hab)

theorem pow2_add_eq_mul (m n : Nat) : 2 ^ (m + n) = 2 ^ m * 2 ^ n :=
  Nat.pow_add 2 m n

theorem pow2_two_mul_eq_sq (k : Nat) : 2 ^ (2 * k) = 2 ^ k * 2 ^ k := by
  rw [Nat.two_mul, Nat.pow_add]

theorem pow2_two_mul_log2_le_sq (a : Nat) (ha : 0 < a) :
    2 ^ (2 * Nat.log2 a) ≤ a * a := by
  rw [pow2_two_mul_eq_sq]
  have h := pow2_le_of_log2 a ha
  exact Nat.mul_le_mul h h

theorem norm_half_bit_le (a D : Nat) (ha : 0 < a) (h : a * a < D) :
    2 * Nat.log2 a ≤ Nat.log2 D := by
  have hD : D ≠ 0 := by omega
  have h1 : 2 ^ (2 * Nat.log2 a) ≤ a * a := pow2_two_mul_log2_le_sq a ha
  have h2 : 2 ^ (2 * Nat.log2 a) ≤ D := Nat.le_of_lt (Nat.lt_of_le_of_lt h1 h)
  exact (Nat.le_log2 hD).mpr h2

theorem norm_half_bit_lt_succ (a D : Nat) (ha : 0 < a) (h : a * a < D) :
    2 * Nat.log2 a < Nat.log2 D + 1 :=
  Nat.lt_succ_of_le (norm_half_bit_le a D ha h)

theorem norm_half_bit_strict_of_two_sq_le (a D : Nat) (ha : 0 < a) (h : 2 * (a * a) ≤ D) :
    2 * Nat.log2 a < Nat.log2 D := by
  have hD : D ≠ 0 := by
    have : 0 < a * a := Nat.mul_pos ha ha
    omega
  have h1 : 2 ^ (2 * Nat.log2 a + 1) ≤ D := by
    rw [Nat.pow_succ, Nat.mul_comm]
    exact Nat.le_trans (Nat.mul_le_mul_left 2 (pow2_two_mul_log2_le_sq a ha)) h
  have hle : 2 * Nat.log2 a + 1 ≤ Nat.log2 D := (Nat.le_log2 hD).mpr h1
  omega

theorem norm_half_bit_strict_of_pow2_gap (a D : Nat) (h : 2 ^ (2 * Nat.log2 a + 1) ≤ D) :
    2 * Nat.log2 a < Nat.log2 D := by
  have hD : D ≠ 0 := by
    have hp := pow2_pos (2 * Nat.log2 a + 1)
    omega
  have hle : 2 * Nat.log2 a + 1 ≤ Nat.log2 D := (Nat.le_log2 hD).mpr h
  omega

theorem norm_half_bit_one_strict (D : Nat) (hD : 2 ≤ D) :
    2 * Nat.log2 1 < Nat.log2 D := by
  have h1 : Nat.log2 1 = 0 := by decide
  rw [h1]
  have hne : D ≠ 0 := by omega
  have hge : 1 ≤ Nat.log2 D := (Nat.le_log2 hne).mpr (by simpa using hD)
  omega

theorem norm_sq_lt_implies_lt (a D : Nat) (ha : 1 ≤ a) (h : a * a < D) : a < D := by
  have hle : a ≤ a * a := Nat.le_mul_of_pos_right a ha
  exact Nat.lt_of_le_of_lt hle h

theorem norm_sq_lt_strict_half_of_ge2 (a D : Nat) (ha : 2 ≤ a) (h : a * a < D) :
    2 * a < D := by
  have h1 : 2 * a ≤ a * a := Nat.mul_le_mul_right a ha
  exact Nat.lt_of_le_of_lt h1 h

theorem reduced_norm_prod_lt_disc (a1 a2 D : Nat)
    (h1 : a1 * a1 < D) (h2 : a2 * a2 < D) : a1 * a2 < D := by
  by_cases hle : a1 ≤ a2
  · have : a1 * a2 ≤ a2 * a2 := Nat.mul_le_mul_right a2 hle
    exact Nat.lt_of_le_of_lt this h2
  · have hlt : a2 ≤ a1 := Nat.le_of_not_le hle
    have : a1 * a2 ≤ a1 * a1 := Nat.mul_le_mul_left a1 hlt
    exact Nat.lt_of_le_of_lt this h1

theorem composed_norm_le_prod (a1 a2 a3 g : Nat) (hg : 1 ≤ g)
    (hcomp : a3 * (g * g) = a1 * a2) : a3 ≤ a1 * a2 := by
  have hgg : 1 ≤ g * g := Nat.mul_pos hg hg
  have : a3 ≤ a3 * (g * g) := Nat.le_mul_of_pos_right a3 hgg
  omega

theorem composed_norm_lt_disc (a1 a2 a3 g D : Nat) (hg : 1 ≤ g)
    (h1 : a1 * a1 < D) (h2 : a2 * a2 < D) (hcomp : a3 * (g * g) = a1 * a2) :
    a3 < D := by
  exact Nat.lt_of_le_of_lt (composed_norm_le_prod a1 a2 a3 g hg hcomp)
    (reduced_norm_prod_lt_disc a1 a2 D h1 h2)

theorem reduced_two_a_le_two_s_implies_a_le_s (a b s : Nat)
    (hb : b ≤ s) (hred : 2 * a ≤ s + b) : a ≤ s := by
  omega

theorem reduced_a_le_s_implies_a_sq_lt_D (a s D : Nat)
    (has : a ≤ s) (hsD : s * s < D) : a * a < D := by
  exact Nat.lt_of_le_of_lt (Nat.mul_le_mul has has) hsD

theorem smooth_prod_pow_bound (a B k : Nat) (ha : a ≤ B) :
    a ^ k ≤ B ^ k :=
  Nat.pow_le_pow_left ha k

theorem smooth_two_factor_norm_le (p q B : Nat) (hp : p ≤ B) (hq : q ≤ B) :
    p * q ≤ B * B :=
  Nat.mul_le_mul hp hq

theorem full_prime_abscissa_no_sqrt_cap (p s : Nat) (hs : s * s < p) (hp : 4 ≤ p) :
    s < p - 1 := by
  have hs_lt : s + 1 < p := by
    by_cases hs0 : s = 0
    · omega
    · by_cases hs1 : s = 1
      · omega
      · have h2 : 2 * s ≤ s * s := Nat.mul_le_mul_right s (by omega)
        omega
  omega

-- =============================================================================
-- SECTION 4: Finite Cyclic Group Monotonic-Metric Impossibility Theorem
-- =============================================================================

theorem strict_mono_int_step_nat (f : Int → Int)
    (hstep : ∀ k : Int, f k < f (k + 1)) (a : Int) :
    ∀ n : Nat, 1 ≤ n → f a < f (a + (n : Int)) := by
  intro n hn
  induction n with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero =>
      simpa using hstep a
    | succ r =>
      have h1 : f a < f (a + ((r + 1 : Nat) : Int)) := ih (by omega)
      have h2 : f (a + ((r + 1 : Nat) : Int)) < f (a + ((r + 1 : Nat) : Int) + 1) :=
        hstep (a + ((r + 1 : Nat) : Int))
      have heq : a + ((r + 1 : Nat) : Int) + 1 = a + ((r + 2 : Nat) : Int) := by omega
      rw [heq] at h2
      exact Int.lt_trans h1 h2

theorem periodic_strict_mono_impossible (N : Nat) (hN : 2 ≤ N) (f : Int → Int)
    (hper : ∀ k : Int, f (k + (N : Int)) = f k)
    (hmono : ∀ k : Int, f k < f (k + 1)) : False := by
  have hlt : f 0 < f (0 + (N : Int)) := strict_mono_int_step_nat f hmono 0 N (by omega)
  rw [hper 0] at hlt
  exact Int.lt_irrefl (f 0) hlt

theorem periodic_strict_mono_impossible_ge1 (N : Nat) (hN : 1 ≤ N) (f : Int → Int)
    (hper : ∀ k : Int, f (k + (N : Int)) = f k)
    (hmono : ∀ k : Int, f k < f (k + 1)) : False := by
  have hlt : f 0 < f (0 + (N : Int)) := strict_mono_int_step_nat f hmono 0 N hN
  rw [hper 0] at hlt
  exact Int.lt_irrefl (f 0) hlt

theorem strict_antimono_int_step_nat (f : Int → Int)
    (hstep : ∀ k : Int, f (k + 1) < f k) (a : Int) :
    ∀ n : Nat, 1 ≤ n → f (a + (n : Int)) < f a := by
  intro n hn
  induction n with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero =>
      simpa using hstep a
    | succ r =>
      have h1 : f (a + ((r + 1 : Nat) : Int)) < f a := ih (by omega)
      have h2 : f (a + ((r + 1 : Nat) : Int) + 1) < f (a + ((r + 1 : Nat) : Int)) :=
        hstep (a + ((r + 1 : Nat) : Int))
      have heq : a + ((r + 1 : Nat) : Int) + 1 = a + ((r + 2 : Nat) : Int) := by omega
      rw [heq] at h2
      exact Int.lt_trans h2 h1

theorem periodic_strict_antimono_impossible (N : Nat) (hN : 2 ≤ N) (f : Int → Int)
    (hper : ∀ k : Int, f (k + (N : Int)) = f k)
    (hanti : ∀ k : Int, f (k + 1) < f k) : False := by
  have hlt : f (0 + (N : Int)) < f 0 := strict_antimono_int_step_nat f hanti 0 N (by omega)
  rw [hper 0] at hlt
  exact Int.lt_irrefl (f 0) hlt

theorem nat_strict_mono_step (f : Nat → Int)
    (hstep : ∀ k : Nat, f k < f (k + 1)) (a : Nat) :
    ∀ n : Nat, 1 ≤ n → f a < f (a + n) := by
  intro n hn
  induction n with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero => exact hstep a
    | succ r =>
      have h1 := ih (by omega)
      have h2 := hstep (a + (r + 1))
      have heq : a + (r + 1) + 1 = a + (r + 2) := by omega
      rw [heq] at h2
      exact Int.lt_trans h1 h2

theorem periodic_nat_strict_mono_impossible (N : Nat) (hN : 2 ≤ N) (f : Nat → Int)
    (hper : ∀ k : Nat, f (k + N) = f k)
    (hmono : ∀ k : Nat, f k < f (k + 1)) : False := by
  have hlt : f 0 < f (0 + N) := nat_strict_mono_step f hmono 0 N (by omega)
  rw [hper 0] at hlt
  exact Int.lt_irrefl (f 0) hlt

theorem periodic_nat_nat_strict_mono_impossible (N : Nat) (hN : 2 ≤ N) (f : Nat → Nat)
    (hper : ∀ k : Nat, f (k + N) = f k)
    (hmono : ∀ k : Nat, f k < f (k + 1)) : False := by
  apply periodic_nat_strict_mono_impossible N hN (fun k => (f k : Int))
  · intro k; exact congrArg Int.ofNat (hper k)
  · intro k; exact Int.ofNat_lt.mpr (hmono k)

theorem weak_mono_int_step_nat (f : Int → Int)
    (hstep : ∀ k : Int, f k ≤ f (k + 1)) (a : Int) :
    ∀ n : Nat, f a ≤ f (a + (n : Int)) := by
  intro n
  induction n with
  | zero => simp
  | succ m ih =>
    have h2 := hstep (a + (m : Int))
    have heq : a + (m : Int) + 1 = a + ((m + 1 : Nat) : Int) := by omega
    rw [heq] at h2
    exact Int.le_trans ih h2

theorem periodic_weak_mono_eq_on_nat (N : Nat) (_hN : 1 ≤ N) (f : Int → Int)
    (hper : ∀ k : Int, f (k + (N : Int)) = f k)
    (hmono : ∀ k : Int, f k ≤ f (k + 1)) (a : Int) (m : Nat) (hm : m ≤ N) :
    f (a + (m : Int)) = f a := by
  have h1 : f a ≤ f (a + (m : Int)) := weak_mono_int_step_nat f hmono a m
  have h2 : f (a + (m : Int)) ≤ f (a + (m : Int) + ((N - m : Nat) : Int)) :=
    weak_mono_int_step_nat f hmono (a + (m : Int)) (N - m)
  have heq : a + (m : Int) + ((N - m : Nat) : Int) = a + (N : Int) := by omega
  rw [heq, hper a] at h2
  exact Int.le_antisymm h2 h1

theorem periodic_weak_mono_step_eq (N : Nat) (hN : 1 ≤ N) (f : Int → Int)
    (hper : ∀ k : Int, f (k + (N : Int)) = f k)
    (hmono : ∀ k : Int, f k ≤ f (k + 1)) (k : Int) :
    f (k + 1) = f k := by
  have h := periodic_weak_mono_eq_on_nat N hN f hper hmono k 1 hN
  simpa using h

theorem periodic_weak_mono_is_constant (N : Nat) (hN : 1 ≤ N) (f : Int → Int)
    (hper : ∀ k : Int, f (k + (N : Int)) = f k)
    (hmono : ∀ k : Int, f k ≤ f (k + 1)) (k : Int) :
    f k = f 0 := by
  have hstep : ∀ x : Int, f (x + 1) = f x := periodic_weak_mono_step_eq N hN f hper hmono
  cases k with
  | ofNat n =>
    induction n with
    | zero => rfl
    | succ m ih =>
      have heq : Int.ofNat (m + 1) = Int.ofNat m + 1 := rfl
      rw [heq, hstep, ih]
  | negSucc n =>
    induction n with
    | zero =>
      have h := hstep (-1)
      have heq : (-1 : Int) + 1 = 0 := by omega
      rw [heq] at h
      exact h.symm
    | succ m ih =>
      have h := hstep (Int.negSucc (m + 1))
      have heq : Int.negSucc (m + 1) + 1 = Int.negSucc m := by
        simp only [Int.negSucc_eq]; omega
      rw [heq] at h
      rw [← h, ih]

theorem periodic_nonconst_has_descent (N : Nat) (hN : 1 ≤ N) (f : Int → Int)
    (hper : ∀ k : Int, f (k + (N : Int)) = f k)
    (hnc : ∃ k : Int, f k ≠ f 0) :
    ∃ k : Int, f (k + 1) < f k := by
  apply Classical.byContradiction
  intro hall
  have hmono : ∀ k : Int, f k ≤ f (k + 1) := by
    intro k
    by_cases hle : f k ≤ f (k + 1)
    · exact hle
    · have hlt : f (k + 1) < f k := by omega
      exact False.elim (hall ⟨k, hlt⟩)
  rcases hnc with ⟨k, hk⟩
  exact hk (periodic_weak_mono_is_constant N hN f hper hmono k)

theorem fin_cyclic_strict_mono_impossible (N : Nat) (hN : 2 ≤ N) (f : Fin N → Int)
    (hmono : ∀ i : Fin N, f i < f ⟨(i.1 + 1) % N, Nat.mod_lt _ (by omega)⟩) : False := by
  let g : Nat → Int := fun k => f ⟨k % N, Nat.mod_lt _ (by omega)⟩
  apply periodic_nat_strict_mono_impossible N hN g
  · intro k
    simp only [g, Nat.add_mod_right]
  · intro k
    have hk := hmono ⟨k % N, Nat.mod_lt _ (by omega)⟩
    have hmod : (k % N + 1) % N = (k + 1) % N := by
      rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    simpa [g, hmod] using hk

theorem zmod_residue_strict_mono_impossible (N : Nat) (hN : 2 ≤ N) (f : Nat → Int)
    (hmono : ∀ k : Nat, f (k % N) < f ((k + 1) % N)) : False := by
  apply periodic_nat_strict_mono_impossible N hN (fun k => f (k % N))
  · intro k; rw [Nat.add_mod_right]
  · exact hmono

def stepSum (s : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => stepSum s n + s n

theorem stepSum_pos_of_all_pos (s : Nat → Int) (hpos : ∀ i, 0 < s i) :
    ∀ n : Nat, 1 ≤ n → 0 < stepSum s n := by
  intro n hn
  induction n with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero =>
      simp only [stepSum, Int.zero_add]
      exact hpos 0
    | succ r =>
      have h1 := ih (by omega)
      have h2 := hpos (r + 1)
      change 0 < stepSum s (r + 1) + s (r + 1)
      omega

theorem cyclic_telescoping_sum_contradicts_pos (N : Nat) (hN : 1 ≤ N)
    (s : Nat → Int) (hpos : ∀ i, 0 < s i) (hwrap : stepSum s N = 0) : False := by
  have hp := stepSum_pos_of_all_pos s hpos N hN
  omega

theorem periodic_injective_impossible (N : Nat) (hN : 1 ≤ N) (f : Int → Int)
    (hper : ∀ k : Int, f (k + (N : Int)) = f k)
    (hinj : ∀ a b, f a = f b → a = b) : False := by
  have heq : (0 : Int) + (N : Int) = 0 := hinj (0 + (N : Int)) 0 (hper 0)
  omega

theorem periodic_strict_mono_prefix_drops_at_wrap (N : Nat) (hN : 2 ≤ N) (f : Nat → Int)
    (hper : f N = f 0)
    (hpref : ∀ k : Nat, k + 1 < N → f k < f (k + 1)) :
    f N < f (N - 1) := by
  have hwalk : ∀ m : Nat, 1 ≤ m → m < N → f 0 < f m := by
    intro m hm hlt
    induction m with
    | zero => omega
    | succ r ih =>
      cases r with
      | zero => exact hpref 0 hlt
      | succ q =>
        have h1 := ih (by omega) (by omega)
        have h2 := hpref (q + 1) hlt
        exact Int.lt_trans h1 h2
  have hlast : f 0 < f (N - 1) := hwalk (N - 1) (by omega) (by omega)
  rw [hper]
  exact hlast

-- Positive contrast: real-line infrastructure lift (non-periodic) DOES admit strict monotonicity
def linearDist (delta : Int) (k : Int) : Int := k * delta

theorem real_line_lift_strict_mono (delta : Int) (hd : 0 < delta) (k : Int) :
    linearDist delta k < linearDist delta (k + 1) := by
  unfold linearDist
  have : (k + 1) * delta = k * delta + delta := by grind
  omega

theorem real_line_lift_additive (delta k1 k2 : Int) :
    linearDist delta (k1 + k2) = linearDist delta k1 + linearDist delta k2 := by
  unfold linearDist
  grind

theorem real_line_lift_injective (delta : Int) (hd : 0 < delta) (a b : Int)
    (h : linearDist delta a = linearDist delta b) : a = b := by
  unfold linearDist at h
  have hdiff : (a - b) * delta = 0 := by grind
  rcases Int.mul_eq_zero.mp hdiff with h1 | h2
  · omega
  · omega

theorem real_line_lift_order_reflect (delta : Int) (hd : 0 < delta) (a b : Int)
    (h : linearDist delta a < linearDist delta b) : a < b := by
  unfold linearDist at h
  by_cases hlt : a < b
  · exact hlt
  · have hba : a - b ≥ 0 := by omega
    have : (a - b) * delta ≥ 0 := Int.mul_nonneg hba (by omega)
    have : a * delta ≥ b * delta := by grind
    omega

theorem real_line_lift_zero (delta : Int) : linearDist delta 0 = 0 := by
  unfold linearDist; omega

theorem real_line_lift_nonperiodic (delta : Int) (hd : 0 < delta) (N : Nat) (hN : 1 ≤ N) :
    linearDist delta (N : Int) ≠ linearDist delta 0 := by
  unfold linearDist
  have hpos : (N : Int) * delta > 0 := Int.mul_pos (by omega) hd
  omega

-- =============================================================================
-- SECTION 5: Elliptic Negation Non-Multiplicativity & Prime-Order AM-GM Barrier
-- =============================================================================

structure AbscissaGroup where
  G : Type
  zero : G
  add : G → G → G
  neg : G → G
  x : G → Int
  add_neg_self : ∀ P : G, add P (neg P) = zero
  x_neg : ∀ P : G, x (neg P) = x P
  neg_neg : ∀ P : G, neg (neg P) = P

theorem int_sq_eq_implies_eq_or_neg (a b : Int) (h : a * a = b * b) :
    a = b ∨ a = -b := by
  have hprod : (a - b) * (a + b) = 0 := by grind
  rcases Int.mul_eq_zero.mp hprod with h1 | h2
  · left; omega
  · right; omega

theorem int_three_same_sq_not_distinct (a b c d : Int)
    (ha : a * a = d) (hb : b * b = d) (hc : c * c = d) :
    a = b ∨ a = c ∨ b = c := by
  have hab := int_sq_eq_implies_eq_or_neg a b (by rw [ha, hb])
  have hac := int_sq_eq_implies_eq_or_neg a c (by rw [ha, hc])
  rcases hab with rfl | rfl
  · left; rfl
  · rcases hac with rfl | h2
    · right; left; rfl
    · right; right; omega

theorem ec_mult_hom_sq_eq_zero_x (E : AbscissaGroup)
    (hmult : ∀ P Q : E.G, E.x (E.add P Q) = E.x P * E.x Q) (P : E.G) :
    E.x P * E.x P = E.x E.zero := by
  have h1 := hmult P (E.neg P)
  rw [E.add_neg_self P, E.x_neg P] at h1
  exact h1.symm

theorem ec_mult_hom_unit_pm_one (E : AbscissaGroup)
    (hmult : ∀ P Q : E.G, E.x (E.add P Q) = E.x P * E.x Q)
    (h0 : E.x E.zero = 1) (P : E.G) :
    E.x P = 1 ∨ E.x P = -1 := by
  have hsq : E.x P * E.x P = 1 * 1 := by
    rw [ec_mult_hom_sq_eq_zero_x E hmult P, h0]
    decide
  exact int_sq_eq_implies_eq_or_neg (E.x P) 1 hsq

theorem ec_mult_hom_zero_all_zero (E : AbscissaGroup)
    (hmult : ∀ P Q : E.G, E.x (E.add P Q) = E.x P * E.x Q)
    (h0 : E.x E.zero = 0) (P : E.G) :
    E.x P = 0 := by
  have hsq : E.x P * E.x P = 0 := by
    rw [ec_mult_hom_sq_eq_zero_x E hmult P, h0]
  rcases Int.mul_eq_zero.mp hsq with h | h <;> exact h

theorem ec_mult_hom_two_values_only (E : AbscissaGroup)
    (hmult : ∀ P Q : E.G, E.x (E.add P Q) = E.x P * E.x Q) (P Q : E.G) :
    E.x P = E.x Q ∨ E.x P = -(E.x Q) := by
  have hP := ec_mult_hom_sq_eq_zero_x E hmult P
  have hQ := ec_mult_hom_sq_eq_zero_x E hmult Q
  exact int_sq_eq_implies_eq_or_neg (E.x P) (E.x Q) (by rw [hP, hQ])

theorem ec_mult_hom_three_distinct_impossible (E : AbscissaGroup)
    (hmult : ∀ P Q : E.G, E.x (E.add P Q) = E.x P * E.x Q)
    (P Q R : E.G)
    (hPQ : E.x P ≠ E.x Q) (hPR : E.x P ≠ E.x R) (hQR : E.x Q ≠ E.x R) : False := by
  have h := int_three_same_sq_not_distinct (E.x P) (E.x Q) (E.x R) (E.x E.zero)
    (ec_mult_hom_sq_eq_zero_x E hmult P)
    (ec_mult_hom_sq_eq_zero_x E hmult Q)
    (ec_mult_hom_sq_eq_zero_x E hmult R)
  rcases h with h1 | h2 | h3
  · exact hPQ h1
  · exact hPR h2
  · exact hQR h3

theorem ec_mult_hom_doubling_constant (E : AbscissaGroup)
    (hmult : ∀ P Q : E.G, E.x (E.add P Q) = E.x P * E.x Q) (P : E.G) :
    E.x (E.add P P) = E.x E.zero := by
  rw [hmult P P, ec_mult_hom_sq_eq_zero_x E hmult P]

theorem ec_neg_kills_injective_x (E : AbscissaGroup) (P : E.G) (hne : P ≠ E.neg P)
    (hinj : ∀ A B : E.G, E.x A = E.x B → A = B) : False :=
  hne (hinj P (E.neg P) (E.x_neg P).symm)

theorem ec_mult_hom_mod_p_sq (E : AbscissaGroup) (p : Int)
    (hmult : ∀ P Q : E.G, (E.x (E.add P Q)) % p = (E.x P * E.x Q) % p) (P : E.G) :
    (E.x P * E.x P) % p = (E.x E.zero) % p := by
  have h := hmult P (E.neg P)
  rw [E.add_neg_self P, E.x_neg P] at h
  exact h.symm

theorem ec_mult_hom_mod_p_diff_dvd (E : AbscissaGroup) (p : Int)
    (hmult : ∀ P Q : E.G, p ∣ (E.x (E.add P Q) - E.x P * E.x Q)) (P Q : E.G) :
    p ∣ ((E.x P - E.x Q) * (E.x P + E.x Q)) := by
  have hP := hmult P (E.neg P)
  have hQ := hmult Q (E.neg Q)
  rw [E.add_neg_self P, E.x_neg P] at hP
  rw [E.add_neg_self Q, E.x_neg Q] at hQ
  rcases hP with ⟨k1, hk1⟩
  rcases hQ with ⟨k2, hk2⟩
  refine ⟨k2 - k1, ?_⟩
  grind

theorem ec_mult_hom_mod_prime_two_residues (E : AbscissaGroup) (p : Int)
    (hprime : ∀ a b : Int, p ∣ (a * b) → p ∣ a ∨ p ∣ b)
    (hmult : ∀ P Q : E.G, p ∣ (E.x (E.add P Q) - E.x P * E.x Q)) (P Q : E.G) :
    p ∣ (E.x P - E.x Q) ∨ p ∣ (E.x P + E.x Q) :=
  hprime (E.x P - E.x Q) (E.x P + E.x Q) (ec_mult_hom_mod_p_diff_dvd E p hmult P Q)

theorem ec_mult_hom_mod_prime_three_distinct_impossible (E : AbscissaGroup) (p : Int)
    (hprime : ∀ a b : Int, p ∣ (a * b) → p ∣ a ∨ p ∣ b)
    (hmult : ∀ P Q : E.G, p ∣ (E.x (E.add P Q) - E.x P * E.x Q))
    (P Q R : E.G)
    (hPQ : ¬ (p ∣ (E.x P - E.x Q)))
    (hPR : ¬ (p ∣ (E.x P - E.x R)))
    (hQR : ¬ (p ∣ (E.x Q - E.x R))) : False := by
  rcases ec_mult_hom_mod_prime_two_residues E p hprime hmult P Q with h1 | h2
  · exact hPQ h1
  · rcases ec_mult_hom_mod_prime_two_residues E p hprime hmult P R with h3 | h4
    · exact hPR h3
    · apply hQR
      rcases h2 with ⟨k1, hk1⟩
      rcases h4 with ⟨k2, hk2⟩
      refine ⟨k1 - k2, ?_⟩
      grind

-- Generic Prime-Order E(F_p) AM-GM Omega(sqrt(N)) Barrier & CF Overhead Theorems

theorem am_gm_nat (B M : Nat) : 4 * B * M ≤ (B + M) * (B + M) := by
  by_cases hge : B ≥ M
  · have hsub : B = M + (B - M) := by omega
    have hid : (B + M) * (B + M) = 4 * B * M + (B - M) * (B - M) := by
      conv => lhs; rw [hsub]
      conv => rhs; rw [hsub]
      grind
    omega
  · have hsub : M = B + (M - B) := by omega
    have hid : (B + M) * (B + M) = 4 * B * M + (M - B) * (M - B) := by
      conv => lhs; rw [hsub]
      conv => rhs; rw [hsub]
      grind
    omega

theorem am_gm_strict_of_ne (B M : Nat) (hne : B ≠ M) :
    4 * B * M < (B + M) * (B + M) := by
  by_cases hge : B ≥ M
  · have hpos : B - M ≥ 1 := by omega
    have hsq : (B - M) * (B - M) ≥ 1 := Nat.mul_pos hpos hpos
    have hsub : B = M + (B - M) := by omega
    have hid : (B + M) * (B + M) = 4 * B * M + (B - M) * (B - M) := by
      conv => lhs; rw [hsub]
      conv => rhs; rw [hsub]
      grind
    omega
  · have hpos : M - B ≥ 1 := by omega
    have hsq : (M - B) * (M - B) ≥ 1 := Nat.mul_pos hpos hpos
    have hsub : M = B + (M - B) := by omega
    have hid : (B + M) * (B + M) = 4 * B * M + (M - B) * (M - B) := by
      conv => lhs; rw [hsub]
      conv => rhs; rw [hsub]
      grind
    omega

theorem ecdlp_generic_sqrt_lb (N s B M : Nat) (hs : s * s ≤ N) (hcov : N ≤ B * M) :
    2 * s ≤ B + M := by
  have h1 : (2 * s) * (2 * s) ≤ (B + M) * (B + M) := by
    have h4 : 4 * (s * s) ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)
    have ham := am_gm_nat B M
    have h2s : (2 * s) * (2 * s) = 4 * (s * s) := by grind
    have h4bm : 4 * (B * M) = 4 * B * M := by grind
    omega
  by_cases hle : 2 * s ≤ B + M
  · exact hle
  · have hgt : B + M < 2 * s := by omega
    have : (B + M) * (B + M) < (2 * s) * (2 * s) := Nat.mul_lt_mul'' hgt hgt
    omega

theorem ecdlp_sub_sqrt_forces_larger_giant (N s B M : Nat)
    (hs : s * s ≤ N) (hB : B < s) (hcov : N ≤ B * M) :
    s < M := by
  cases Nat.lt_or_ge s M with
  | inl hlt => exact hlt
  | inr hMs =>
    have hprod : B * M < s * s := by
      have h1 : B * M ≤ B * s := Nat.mul_le_mul_left B hMs
      have h2 : B * s < s * s := Nat.mul_lt_mul_of_pos_right hB (by omega)
      exact Nat.lt_of_le_of_lt h1 h2
    omega

theorem ecdlp_sub_sqrt_strict_sum_penalty (N s B M : Nat)
    (hs : s * s ≤ N) (hB : B < s) (hcov : N ≤ B * M) :
    2 * s < B + M := by
  have hM : s < M := ecdlp_sub_sqrt_forces_larger_giant N s B M hs hB hcov
  have hne : B ≠ M := by omega
  have hstrict : 4 * B * M < (B + M) * (B + M) := am_gm_strict_of_ne B M hne
  have h1 : (2 * s) * (2 * s) < (B + M) * (B + M) := by
    have h4 : 4 * (s * s) ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)
    have h2s : (2 * s) * (2 * s) = 4 * (s * s) := by grind
    have h4bm : 4 * (B * M) = 4 * B * M := by grind
    omega
  cases Nat.lt_or_ge (2 * s) (B + M) with
  | inl hlt => exact hlt
  | inr hle =>
    have : (B + M) * (B + M) ≤ (2 * s) * (2 * s) := Nat.mul_le_mul hle hle
    omega

theorem cfrac_partition_strict_division_overhead (steps cf_divs_per_step : Nat)
    (hsteps : 0 < steps) (hcf : 1 ≤ cf_divs_per_step) :
    steps < steps + steps * cf_divs_per_step := by
  have hpos : 0 < steps * cf_divs_per_step := Nat.mul_pos hsteps hcf
  omega

theorem cfrac_depth4_exceeds_3halves_unit (steps : Nat) (hsteps : 0 < steps) :
    3 * steps < 2 * (steps + 4 * steps) := by
  omega

theorem infra_vs_ec_norm_exponent_gap (a D p : Nat)
    (ha : 0 < a) (hred : 2 * (a * a) ≤ D) (hDp : D = p) :
    2 * Nat.log2 a < Nat.log2 p := by
  rw [← hDp]
  exact norm_half_bit_strict_of_two_sq_le a D ha hred

theorem wave85c_master_structural_separation
    (D x1 y1 x2 y2 a b c k : Int)
    (N : Nat) (hN : 2 ≤ N)
    (E : AbscissaGroup) (P Q R : E.G)
    (hPQ : E.x P ≠ E.x Q) (hPR : E.x P ≠ E.x R) (hQR : E.x Q ≠ E.x R) :
    (pellNorm D x1 y1 * pellNorm D x2 y2 =
      pellNorm D (x1 * x2 + D * y1 * y2) (x1 * y2 + y1 * x2)) ∧
    (bqfDisc c (-b + 2 * k * c) (a - k * b + k * k * c) = bqfDisc a b c) ∧
    (∀ f : Int → Int, (∀ m, f (m + (N : Int)) = f m) → (∀ m, f m < f (m + 1)) → False) ∧
    (¬ ∀ A B : E.G, E.x (E.add A B) = E.x A * E.x B) := by
  refine ⟨pellNorm_mul D x1 y1 x2 y2, bqfDisc_rhoStep a b c k, ?_, ?_⟩
  · intro f hper hmono
    exact periodic_strict_mono_impossible N hN f hper hmono
  · intro hmult
    exact ec_mult_hom_three_distinct_impossible E hmult P Q R hPQ hPR hQR

-- Axiom audit checks (standard axioms only: propext, Classical.choice, Quot.sound at most)
#print axioms pellNorm_mul
#print axioms bqfDisc_rhoStep
#print axioms bqfDisc_sl2_action
#print axioms norm_half_bit_le
#print axioms norm_half_bit_strict_of_two_sq_le
#print axioms periodic_strict_mono_impossible
#print axioms periodic_weak_mono_is_constant
#print axioms fin_cyclic_strict_mono_impossible
#print axioms ec_mult_hom_three_distinct_impossible
#print axioms ec_mult_hom_mod_prime_three_distinct_impossible
#print axioms ecdlp_generic_sqrt_lb
#print axioms wave85c_master_structural_separation

end RealQuadraticInfrastructureVsEc
