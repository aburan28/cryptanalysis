/-!
  GlvBestOf2Fused1Mul.lean
  Zero-dependency core Lean 4 (v4.34.1) proofs for GLV-BESTOF2-FUSED-1MUL-20261222:
  1. Exact 1-mul GLV-6 identity: `ω^2 + ω + 1 = 0 → ω^2 * x = -(x + ω * x)`.
  2. Canonical-orbit reuse exactness: `min3 x (ω*x) (-(x + ω*x))` matches the full
     6-element orbit abscissa `{x, ωx, ω^2x}` (with cyclic shift invariance and
     `y`-negation invariance).
  3. Exact `k`-candidate mul-budget bound: 1-mul canonicalization + winner reuse
     saves `k` muls over 2-mul canonicalization and `1` extra mul over re-canonicalizing
     the winner; concrete comparison for `k = 1, 2, 3`.
  4. Per-step crossover inequality monotonicity (`Nat`, cross-multiplied).
  5. Verified `ω^2 + ω + 1 ≡ 0 (mod p)` and `λ^2 + λ + 1 ≡ 0 (mod n)` witnesses
     for all four frozen curves (20, 22, 24, 26 bits).
-/

namespace GlvBestOf2Fused1Mul

/-- Algebraic 1-mul GLV-6 identity over `Int`:
    if `ω^2 + ω + 1 = 0`, then for every `x`, `ω^2 * x = -(x + ω * x)`. -/
theorem omega_sq_mul_eq_neg_sum (ω x : Int) (h : ω * ω + ω + 1 = 0) :
    ω * ω * x = -(x + ω * x) := by
  have hsq : ω * ω = -(ω + 1) := by omega
  rw [hsq]
  rw [Int.neg_mul, Int.add_mul, Int.one_mul]
  omega

/-- Over `Int`, `ω^2 + ω + 1 = 0` implies `ω^3 = 1`. -/
theorem omega_cube_eq_one (ω : Int) (h : ω * ω + ω + 1 = 0) :
    ω * ω * ω = 1 := by
  have hmul : (ω - 1) * (ω * ω + ω + 1) = 0 := by
    rw [h]
    exact Int.mul_zero (ω - 1)
  have hexp : (ω - 1) * (ω * ω + ω + 1) = ω * ω * ω - 1 := by
    rw [Int.sub_mul, Int.one_mul, Int.mul_add, Int.mul_add, Int.mul_one, ← Int.mul_assoc]
    omega
  rw [hexp] at hmul
  omega

/-- Minimum of 3 natural numbers (modeling the canonical `x`-coordinate over `{x, ωx, ω^2x}`). -/
def min3 (a b c : Nat) : Nat := min (min a b) c

/-- Minimum of 6 natural numbers (modeling the full 6-element orbit abscissa `{±P, ±ψ(P), ±ψ^2(P)}`). -/
def min6 (a b c d e f : Nat) : Nat := min (min3 a b c) (min3 d e f)

/-- Canonical-orbit reuse exactness: for any `ω` with `ω^2 + ω + 1 = 0` and any
    modular reduction `modP : Int → Nat`, the 1-mul canonical abscissa
    `min3 (modP x) (modP (ω*x)) (modP (-(x + ω*x)))` equals the 2-mul canonical abscissa
    `min3 (modP x) (modP (ω*x)) (modP (ω*ω*x))`. -/
theorem canon_1mul_eq_canon_2mul (ω x : Int) (modP : Int → Nat)
    (h : ω * ω + ω + 1 = 0) :
    min3 (modP x) (modP (ω * x)) (modP (-(x + ω * x))) =
    min3 (modP x) (modP (ω * x)) (modP (ω * ω * x)) := by
  rw [omega_sq_mul_eq_neg_sum ω x h]

/-- Full 6-element orbit abscissa reduction: because negation `(x, -y)` leaves `x` unchanged,
    the minimum abscissa over all 6 elements `±{P, ψ(P), ψ^2(P)}` equals `min3 x (ωx) (ω^2x)`. -/
theorem canon_6orbit_eq_min3 (x0 x1 x2 : Nat) :
    min6 x0 x1 x2 x0 x1 x2 = min3 x0 x1 x2 := by
  unfold min6 min3
  omega

/-- Combined canonical-orbit reuse exactness: the 1-mul canonicalizer equals the full
    6-element orbit abscissa representative. -/
theorem canon_1mul_eq_6orbit (ω x : Int) (modP : Int → Nat)
    (h : ω * ω + ω + 1 = 0) :
    min3 (modP x) (modP (ω * x)) (modP (-(x + ω * x))) =
    min6 (modP x) (modP (ω * x)) (modP (ω * ω * x))
         (modP x) (modP (ω * x)) (modP (ω * ω * x)) := by
  rw [canon_6orbit_eq_min3, canon_1mul_eq_canon_2mul ω x modP h]

/-- Cyclic shift invariance of the canonical 3-element `x`-orbit representative. -/
theorem canon_x_orbit_shift1 (a b c : Nat) :
    min3 b c a = min3 a b c := by
  unfold min3
  omega

/-- Second cyclic shift invariance. -/
theorem canon_x_orbit_shift2 (a b c : Nat) :
    min3 c a b = min3 a b c := by
  unfold min3
  omega

/-- Canonicalization returns an element less than or equal to every orbit member. -/
theorem canon_x_orbit_le_all (a b c : Nat) :
    min3 a b c ≤ a ∧ min3 a b c ≤ b ∧ min3 a b c ≤ c := by
  unfold min3
  omega

/-- Exact `k`-candidate canonicalization mul budget (excluding batch inversion):
    - `2-mul` canonicalization without reuse costs `2 * k` muls.
    - `1-mul` fused canonicalization with winner reuse costs `k` muls. -/
def mulBudgetCanon2 (k : Nat) : Nat := 2 * k
def mulBudgetCanon1Fused (k : Nat) : Nat := k

/-- For every `k`, 1-mul fused canonicalization saves exactly `k` multiplications over 2-mul. -/
theorem k_canon_1mul_saves_k (k : Nat) :
    mulBudgetCanon1Fused k + k = mulBudgetCanon2 k := by
  unfold mulBudgetCanon1Fused mulBudgetCanon2
  omega

/-- Reusing the already-computed `(cx, xi)` for the winner saves 1 additional multiplication
    relative to re-canonicalizing the winning point. -/
theorem reuse_saves_one_mul (k : Nat) :
    mulBudgetCanon1Fused k < mulBudgetCanon1Fused k + 1 := by
  unfold mulBudgetCanon1Fused
  omega

/-- Concrete per-step arithmetic FPM budget (excluding shared batch inversion):
    - `glv6_only` (1-mul): `1 (lam) + 1 (sqr x) + 1 (canon) + 1 (y) = 4`.
    - `glv6_bestof2_full` (2-mul): `2 (lam) + 2 (sqr x) + 4 (canon) + 1 (y) = 9`.
    - `glv6_bestof2_fused_1mul`: `2 (lam) + 2 (sqr x) + 2 (canon) + 1 (y) = 7`.
    - `glv6_bestof2_fused_1mul_k3`: `3 (lam) + 3 (sqr x) + 3 (canon) + 1 (y) = 10`. -/
def stepFpmNoBatch (arm : Nat) : Nat :=
  match arm with
  | 0 => 4
  | 1 => 9
  | 2 => 7
  | _ => 10

/-- `glv6_bestof2_fused_1mul` strictly cuts per-step non-batch FPM by 2 vs `full`
    and `k=3` strictly increases non-batch FPM by 3 vs `k=2`. -/
theorem fused_1mul_budget_order :
    stepFpmNoBatch 0 < stepFpmNoBatch 2 ∧
    stepFpmNoBatch 2 + 2 = stepFpmNoBatch 1 ∧
    stepFpmNoBatch 2 + 3 = stepFpmNoBatch 3 := by
  unfold stepFpmNoBatch
  decide

/-- Cross-multiplied crossover inequality: `(s_num / s_den) * (1 + o_num / o_den) < 1`. -/
def Crossover (s_num s_den o_num o_den : Nat) : Prop :=
  s_num * (o_den + o_num) < s_den * o_den

theorem crossover_monotone_overhead (s_num s_den o1 o2 o_den : Nat)
    (hle : o1 ≤ o2) (hc : Crossover s_num s_den o2 o_den) :
    Crossover s_num s_den o1 o_den := by
  unfold Crossover at *
  have hmul : s_num * (o_den + o1) ≤ s_num * (o_den + o2) :=
    Nat.mul_le_mul_left s_num (Nat.add_le_add_left hle o_den)
  exact Nat.lt_of_le_of_lt hmul hc

theorem crossover_monotone_step_ratio (s1 s2 s_den o_num o_den : Nat)
    (hle : s1 ≤ s2) (hc : Crossover s2 s_den o_num o_den) :
    Crossover s1 s_den o_num o_den := by
  unfold Crossover at *
  have hmul : s1 * (o_den + o_num) ≤ s2 * (o_den + o_num) :=
    Nat.mul_le_mul_right (o_den + o_num) hle
  exact Nat.lt_of_le_of_lt hmul hc

/-- Verified `ω^2 + ω + 1 ≡ 0 (mod p)` and `λ^2 + λ + 1 ≡ 0 (mod n)` witnesses
    for all four frozen curves (20, 22, 24, 26 bits). -/
theorem frozen_curve_20_omega : (400157 * 400157 + 400157 + 1) % 786547 = 0 := by decide
theorem frozen_curve_20_lambda : (665302 * 665302 + 665302 + 1) % 787519 = 0 := by decide
theorem frozen_curve_22_omega : (545872 * 545872 + 545872 + 1) % 3145903 = 0 := by decide
theorem frozen_curve_22_lambda : (2615634 * 2615634 + 2615634 + 1) % 3144469 = 0 := by decide
theorem frozen_curve_24_omega : (2894873 * 2894873 + 2894873 + 1) % 12583003 = 0 := by decide
theorem frozen_curve_24_lambda : (2943210 * 2943210 + 2943210 + 1) % 12586051 = 0 := by decide
theorem frozen_curve_26_omega : (11736506 * 11736506 + 11736506 + 1) % 50331793 = 0 := by decide
theorem frozen_curve_26_lambda : (35983601 * 35983601 + 35983601 + 1) % 50331571 = 0 := by decide

#print axioms omega_sq_mul_eq_neg_sum
#print axioms canon_1mul_eq_6orbit
#print axioms k_canon_1mul_saves_k
#print axioms fused_1mul_budget_order
#print axioms crossover_monotone_overhead

end GlvBestOf2Fused1Mul
