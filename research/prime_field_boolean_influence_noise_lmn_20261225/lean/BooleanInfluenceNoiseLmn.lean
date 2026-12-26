/-!
# Wave 64D Formalization: Exact Boolean Fourier Analysis, Variable Influence,
# Noise Stability, and the Linial–Mansour–Nisan (LMN) Learning Lower Bound
# (`PRIME-BOOLEAN-INFLUENCE-NOISE-LMN-20261225`)

Zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`, standard axioms only).

We represent functions `f : {0, 1}^b → Int` inductively as binary decision trees `BFun b`,
giving exact integer-scaled Walsh–Hadamard analysis with zero floating-point error:
- `hat{f}(S) = (fwht f)(S) / 2^b`
- Exact Parseval: `sumSq (fwht f) = 2^b * sumSq f`, so `IsBool f → sumSq (fwht f) = (2^b)^2`
- Exact Influence–Degree: `4 * spectralDeg (fwht f) = 2^b * edgeBoundary f`
- Exact Noise Stability: `stabScaled p q f = spectralStab p q (fwht f)` for `ρ = p / q`
- Exact LMN Lower Bounds: `2^b * sumSq (sub f g) ≥ highWeight d f` for every degree `≤ d` `g`,
  plus exact disagreement lower bounds for low-degree Boolean, AC^0-concentrated, and
  bounded-margin PTF predictors, and the Goldreich–Levin heavy-hitter cardinality bound.
-/

namespace BooleanInfluenceNoiseLmn

/-- Inductive truth table of an integer-valued function on `{0, 1}^b`. -/
inductive BFun : Nat → Type where
  | const : Int → BFun 0
  | split : {b : Nat} → BFun b → BFun b → BFun (b + 1)
  deriving Repr, DecidableEq

/-- Zero function on `{0, 1}^b`. -/
def zero : (b : Nat) → BFun b
  | 0 => .const 0
  | b + 1 => .split (zero b) (zero b)

/-- Constant function `v` on `{0, 1}^b`. -/
def constFun : (b : Nat) → Int → BFun b
  | 0, v => .const v
  | b + 1, v => .split (constFun b v) (constFun b v)

/-- Pointwise negation on `{0, 1}^b`. -/
def negFun : {b : Nat} → BFun b → BFun b
  | 0, .const v => .const (-v)
  | _ + 1, .split f0 f1 => .split (negFun f0) (negFun f1)

/-- Dictator on the top coordinate of `{0, 1}^{b+1}`: `+1` on left half, `-1` on right half. -/
def topDictator (b : Nat) : BFun (b + 1) :=
  .split (constFun b 1) (constFun b (-1))

/-- Full parity function `χ_{[b]}(x) = (-1)^{popcount(x)}` on `{0, 1}^b`. -/
def fullParity : (b : Nat) → BFun b
  | 0 => .const 1
  | b + 1 => .split (fullParity b) (negFun (fullParity b))

/-- Pointwise addition. -/
def add : {b : Nat} → BFun b → BFun b → BFun b
  | 0, .const u, .const v => .const (u + v)
  | _ + 1, .split f0 f1, .split g0 g1 => .split (add f0 g0) (add f1 g1)

/-- Pointwise subtraction. -/
def sub : {b : Nat} → BFun b → BFun b → BFun b
  | 0, .const u, .const v => .const (u - v)
  | _ + 1, .split f0 f1, .split g0 g1 => .split (sub f0 g0) (sub f1 g1)

/-- Scalar multiplication. -/
def scale (c : Int) : {b : Nat} → BFun b → BFun b
  | 0, .const v => .const (c * v)
  | _ + 1, .split f0 f1 => .split (scale c f0) (scale c f1)

/-- Unnormalized inner product `∑_x f(x) g(x)`. -/
def inner : {b : Nat} → BFun b → BFun b → Int
  | 0, .const u, .const v => u * v
  | _ + 1, .split f0 f1, .split g0 g1 => inner f0 g0 + inner f1 g1

/-- Unnormalized sum of squares `∑_x f(x)^2`. -/
def sumSq : {b : Nat} → BFun b → Int
  | 0, .const v => v * v
  | _ + 1, .split f0 f1 => sumSq f0 + sumSq f1

/-- Boolean-valued predicate: every entry satisfies `v * v = 1` (i.e. `v ∈ {-1, +1}`). -/
def IsBool : {b : Nat} → BFun b → Prop
  | 0, .const v => v * v = 1
  | _ + 1, .split f0 f1 => IsBool f0 ∧ IsBool f1

/-- Number of inputs where two Boolean functions disagree: `#{x : f(x) ≠ g(x)}`. -/
def disagreeCount : {b : Nat} → BFun b → BFun b → Int
  | 0, .const u, .const v => if u = v then 0 else 1
  | _ + 1, .split f0 f1, .split g0 g1 => disagreeCount f0 g0 + disagreeCount f1 g1

/-- Unnormalized `L_1` norm `∑_x |f(x)|`. -/
def sumAbs : {b : Nat} → BFun b → Int
  | 0, .const v => Int.ofNat v.natAbs
  | _ + 1, .split f0 f1 => sumAbs f0 + sumAbs f1

/-- Pointwise sign-agreement: `h(x) ∈ {-1, +1}` agrees with the sign of `g(x)` everywhere. -/
def IsSignOf : {b : Nat} → BFun b → BFun b → Prop
  | 0, .const h, .const g => h * h = 1 ∧ h * g = Int.ofNat g.natAbs
  | _ + 1, .split h0 h1, .split g0 g1 => IsSignOf h0 g0 ∧ IsSignOf h1 g1

/-- Pointwise absolute-value upper bound `|g(x)| ≤ M`. -/
def AbsBounded (M : Int) : {b : Nat} → BFun b → Prop
  | 0, .const v => Int.ofNat v.natAbs ≤ M
  | _ + 1, .split g0 g1 => AbsBounded M g0 ∧ AbsBounded M g1

/-- Pointwise absolute-value lower bound `m ≤ |g(x)|`. -/
def AbsLowerBounded (m : Int) : {b : Nat} → BFun b → Prop
  | 0, .const v => m ≤ Int.ofNat v.natAbs
  | _ + 1, .split g0 g1 => AbsLowerBounded m g0 ∧ AbsLowerBounded m g1

/-- Integer power of `2` as `Int`. -/
def pow2 (b : Nat) : Int := Int.ofNat (2 ^ b)

-- ============================================================================
-- Section 1: Core Integer & BFun Algebra, Parallelogram, and Cauchy–Schwarz
-- ============================================================================

theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -x := by omega
    have heq : (-x) * (-x) = x * x := by simp [Int.neg_mul, Int.mul_neg]
    rw [← heq]
    exact Int.mul_nonneg hn hn

theorem int_sq_eq_one_iff (u : Int) (h : u * u = 1) : u = 1 ∨ u = -1 := by
  have hfac : (u - 1) * (u + 1) = 0 := by
    have e : (u - 1) * (u + 1) = u * u - 1 := by grind
    rw [e, h]; omega
  rcases Int.mul_eq_zero.mp hfac with h1 | h2
  · left; omega
  · right; omega

theorem int_sq_eq_natAbs_sq (v : Int) :
    v * v = Int.ofNat v.natAbs * Int.ofNat v.natAbs := by
  cases v with
  | ofNat n => rfl
  | negSucc n =>
    simp only [Int.natAbs, Int.negSucc_eq]
    grind

theorem int_le_of_mul_le_mul_pos_left {c a b : Int} (hc : 0 < c) (h : c * a ≤ c * b) : a ≤ b := by
  by_cases hle : a ≤ b
  · exact hle
  · have hgt : b < a := by omega
    have hm := Int.mul_lt_mul_of_pos_left hgt hc
    omega

theorem pow2_zero : pow2 0 = 1 := rfl

theorem pow2_succ (b : Nat) : pow2 (b + 1) = 2 * pow2 b := by
  unfold pow2
  have h : 2 ^ (b + 1) = 2 * 2 ^ b := by
    rw [Nat.pow_succ, Nat.mul_comm]
  rw [h, Int.ofNat_eq_natCast, Int.natCast_mul]
  rfl

theorem pow2_pos (b : Nat) : 0 < pow2 b := by
  unfold pow2
  have h : 0 < 2 ^ b := Nat.two_pow_pos b
  exact Int.natCast_pos.mpr h

theorem pow2_nonneg (b : Nat) : 0 ≤ pow2 b := by
  have h := pow2_pos b
  omega

theorem add_comm {b : Nat} (f g : BFun b) : add f g = add g f := by
  induction b with
  | zero => cases f; cases g; simp [add, Int.add_comm]
  | succ b ih => cases f; cases g; simp [add, ih]

theorem add_assoc {b : Nat} (f g h : BFun b) : add (add f g) h = add f (add g h) := by
  induction b with
  | zero => cases f; cases g; cases h; simp [add, Int.add_assoc]
  | succ b ih => cases f; cases g; cases h; simp [add, ih]

theorem add_zero {b : Nat} (f : BFun b) : add f (zero b) = f := by
  induction b with
  | zero => cases f; simp [add, zero]
  | succ b ih => cases f; simp [add, zero, ih]

theorem zero_add {b : Nat} (f : BFun b) : add (zero b) f = f := by
  rw [add_comm, add_zero]

theorem sub_self {b : Nat} (f : BFun b) : sub f f = zero b := by
  induction b with
  | zero => cases f; simp [sub, zero]
  | succ b ih => cases f; simp [sub, zero, ih]

theorem sub_zero {b : Nat} (f : BFun b) : sub f (zero b) = f := by
  induction b with
  | zero => cases f; simp [sub, zero]
  | succ b ih => cases f; simp [sub, zero, ih]

theorem add_add_swap {b : Nat} (u v w z : BFun b) :
    add (add u v) (add w z) = add (add u w) (add v z) := by
  induction b with
  | zero => cases u; cases v; cases w; cases z; simp [add]; omega
  | succ b ih => cases u; cases v; cases w; cases z; simp [add, ih]

theorem sub_add_swap {b : Nat} (u v w z : BFun b) :
    sub (add u v) (add w z) = add (sub u w) (sub v z) := by
  induction b with
  | zero => cases u; cases v; cases w; cases z; simp [add, sub]; omega
  | succ b ih => cases u; cases v; cases w; cases z; simp [add, sub, ih]

theorem add_sub_swap {b : Nat} (u v w z : BFun b) :
    add (sub u v) (sub w z) = sub (add u w) (add v z) := by
  induction b with
  | zero => cases u; cases v; cases w; cases z; simp [add, sub]; omega
  | succ b ih => cases u; cases v; cases w; cases z; simp [add, sub, ih]

theorem sub_sub_swap {b : Nat} (u v w z : BFun b) :
    sub (sub u v) (sub w z) = sub (sub u w) (sub v z) := by
  induction b with
  | zero => cases u; cases v; cases w; cases z; simp [sub]; omega
  | succ b ih => cases u; cases v; cases w; cases z; simp [sub, ih]

theorem scale_one {b : Nat} (f : BFun b) : scale 1 f = f := by
  induction b with
  | zero => cases f; simp [scale]
  | succ b ih => cases f; simp [scale, ih]

theorem scale_zero {b : Nat} (f : BFun b) : scale 0 f = zero b := by
  induction b with
  | zero => cases f; simp [scale, zero]
  | succ b ih => cases f; simp [scale, zero, ih]

theorem scale_zero_fun (c : Int) (b : Nat) : scale c (zero b) = zero b := by
  induction b with
  | zero => simp [zero, scale]
  | succ b ih => simp [zero, scale, ih]

theorem scale_add (c : Int) {b : Nat} (f g : BFun b) :
    scale c (add f g) = add (scale c f) (scale c g) := by
  induction b with
  | zero => cases f; cases g; simp [scale, add, Int.mul_add]
  | succ b ih => cases f; cases g; simp [scale, add, ih]

theorem scale_sub (c : Int) {b : Nat} (f g : BFun b) :
    scale c (sub f g) = sub (scale c f) (scale c g) := by
  induction b with
  | zero => cases f; cases g; simp [scale, sub, Int.mul_sub]
  | succ b ih => cases f; cases g; simp [scale, sub, ih]

theorem scale_mul (c d : Int) {b : Nat} (f : BFun b) :
    scale c (scale d f) = scale (c * d) f := by
  induction b with
  | zero => cases f; simp [scale, Int.mul_assoc]
  | succ b ih => cases f; simp [scale, ih]

theorem inner_comm {b : Nat} (f g : BFun b) : inner f g = inner g f := by
  induction b with
  | zero => cases f; cases g; simp [inner, Int.mul_comm]
  | succ b ih => cases f; cases g; simp [inner, ih]

theorem inner_zero_left {b : Nat} (g : BFun b) : inner (zero b) g = 0 := by
  induction b with
  | zero => cases g; simp [zero, inner]
  | succ b ih => cases g; simp [zero, inner, ih]

theorem inner_zero_right {b : Nat} (f : BFun b) : inner f (zero b) = 0 := by
  rw [inner_comm, inner_zero_left]

theorem inner_add_left {b : Nat} (f g h : BFun b) :
    inner (add f g) h = inner f h + inner g h := by
  induction b with
  | zero => cases f; cases g; cases h; simp [inner, add, Int.add_mul]
  | succ b ih => cases f; cases g; cases h; simp only [inner, add, ih]; omega

theorem inner_add_right {b : Nat} (f g h : BFun b) :
    inner f (add g h) = inner f g + inner f h := by
  rw [inner_comm, inner_add_left, inner_comm g f, inner_comm h f]

theorem inner_sub_left {b : Nat} (f g h : BFun b) :
    inner (sub f g) h = inner f h - inner g h := by
  induction b with
  | zero => cases f; cases g; cases h; simp [inner, sub, Int.sub_mul]
  | succ b ih => cases f; cases g; cases h; simp only [inner, sub, ih]; omega

theorem inner_sub_right {b : Nat} (f g h : BFun b) :
    inner f (sub g h) = inner f g - inner f h := by
  rw [inner_comm, inner_sub_left, inner_comm g f, inner_comm h f]

theorem inner_scale_left (c : Int) {b : Nat} (f g : BFun b) :
    inner (scale c f) g = c * inner f g := by
  induction b with
  | zero => cases f; cases g; simp [inner, scale, Int.mul_assoc]
  | succ b ih => cases f; cases g; simp only [inner, scale, ih, Int.mul_add]

theorem inner_scale_right (c : Int) {b : Nat} (f g : BFun b) :
    inner f (scale c g) = c * inner f g := by
  rw [inner_comm, inner_scale_left, inner_comm]

theorem sumSq_eq_inner {b : Nat} (f : BFun b) : sumSq f = inner f f := by
  induction b with
  | zero => cases f; rfl
  | succ b ih => cases f; simp [sumSq, inner, ih]

theorem sumSq_nonneg {b : Nat} (f : BFun b) : 0 ≤ sumSq f := by
  induction b with
  | zero =>
    cases f with | const v => exact int_sq_nonneg v
  | succ b ih =>
    cases f with | split f0 f1 =>
      simp only [sumSq]
      have h0 := ih f0
      have h1 := ih f1
      omega

theorem sumSq_scale (c : Int) {b : Nat} (f : BFun b) :
    sumSq (scale c f) = c * c * sumSq f := by
  rw [sumSq_eq_inner, inner_scale_left, inner_scale_right, ← sumSq_eq_inner, Int.mul_assoc]

theorem sumSq_zero (b : Nat) : sumSq (zero b) = 0 := by
  induction b with
  | zero => rfl
  | succ b ih => simp [zero, sumSq, ih]

theorem sumSq_add_sub_parallelogram {b : Nat} (f g : BFun b) :
    sumSq (add f g) + sumSq (sub f g) = 2 * (sumSq f + sumSq g) := by
  induction b with
  | zero =>
    cases f with | const u =>
    cases g with | const v =>
      simp only [sumSq, add, sub]
      grind
  | succ b ih =>
    cases f with | split f0 f1 =>
    cases g with | split g0 g1 =>
      simp only [sumSq, add, sub]
      have h0 := ih f0 g0
      have h1 := ih f1 g1
      omega

theorem inner_add_sub_parallelogram {b : Nat} (f0 f1 g0 g1 : BFun b) :
    inner (add f0 f1) (add g0 g1) + inner (sub f0 f1) (sub g0 g1) =
      2 * (inner f0 g0 + inner f1 g1) := by
  induction b with
  | zero =>
    cases f0 with | const a =>
    cases f1 with | const c =>
    cases g0 with | const d =>
    cases g1 with | const e =>
      simp only [inner, add, sub]
      grind
  | succ b ih =>
    cases f0 with | split a0 a1 =>
    cases f1 with | split c0 c1 =>
    cases g0 with | split d0 d1 =>
    cases g1 with | split e0 e1 =>
      simp only [inner, add, sub]
      have h0 := ih a0 c0 d0 e0
      have h1 := ih a1 c1 d1 e1
      omega

theorem sumSq_bool_eq_pow2 {b : Nat} (f : BFun b) (hb : IsBool f) :
    sumSq f = pow2 b := by
  induction b with
  | zero =>
    cases f with | const v => simpa [sumSq, IsBool, pow2] using hb
  | succ b ih =>
    cases f with | split f0 f1 =>
      simp only [sumSq, ih f0 hb.1, ih f1 hb.2, pow2_succ]
      omega

theorem isBool_const_one (b : Nat) : IsBool (constFun b 1) := by
  induction b with
  | zero => simp [constFun, IsBool]
  | succ b ih => exact ⟨ih, ih⟩

theorem isBool_const_neg_one (b : Nat) : IsBool (constFun b (-1)) := by
  induction b with
  | zero => simp [constFun, IsBool]
  | succ b ih => exact ⟨ih, ih⟩

theorem isBool_topDictator (b : Nat) : IsBool (topDictator b) :=
  ⟨isBool_const_one b, isBool_const_neg_one b⟩

theorem isBool_negFun {b : Nat} (f : BFun b) (hb : IsBool f) : IsBool (negFun f) := by
  induction b with
  | zero =>
    cases f with | const v =>
      simp only [negFun, IsBool] at *
      grind
  | succ b ih =>
    cases f with | split f0 f1 => exact ⟨ih f0 hb.1, ih f1 hb.2⟩

theorem isBool_fullParity (b : Nat) : IsBool (fullParity b) := by
  induction b with
  | zero => simp [fullParity, IsBool]
  | succ b ih => exact ⟨ih, isBool_negFun (fullParity b) ih⟩

/-- Exact integer Cauchy–Schwarz inequality on `BFun b`: `(inner f g)^2 ≤ sumSq f * sumSq g`. -/
theorem cauchy_schwarz_bfun {b : Nat} (f g : BFun b) :
    inner f g * inner f g ≤ sumSq f * sumSq g := by
  have hnn : 0 ≤ sumSq (sub (scale (inner f g) g) (scale (sumSq g) f)) :=
    sumSq_nonneg _
  have hexp :
      sumSq (sub (scale (inner f g) g) (scale (sumSq g) f)) =
        sumSq g * (sumSq f * sumSq g - inner f g * inner f g) := by
    rw [sumSq_eq_inner, inner_sub_left, inner_sub_right, inner_sub_right]
    rw [inner_scale_left, inner_scale_right, inner_scale_left, inner_scale_right,
        inner_scale_left, inner_scale_right, inner_scale_left, inner_scale_right]
    rw [← sumSq_eq_inner f, ← sumSq_eq_inner g, inner_comm g f]
    grind
  rw [hexp] at hnn
  have hg : 0 ≤ sumSq g := sumSq_nonneg g
  by_cases hgz : sumSq g = 0
  · have hinner0 : inner f g = 0 := by
      clear hnn hexp hg
      induction b with
      | zero =>
        cases f with | const u =>
        cases g with | const v =>
          simp only [sumSq] at hgz
          have hv : v = 0 := by rcases Int.mul_eq_zero.mp hgz with h | h <;> exact h
          simp [inner, hv]
      | succ b ih =>
        cases f with | split f0 f1 =>
        cases g with | split g0 g1 =>
          simp only [sumSq] at hgz
          have h0 := sumSq_nonneg g0
          have h1 := sumSq_nonneg g1
          simp [inner, ih f0 g0 (by omega), ih f1 g1 (by omega)]
    rw [hinner0, hgz]; simp
  · have hgpos : 0 < sumSq g := by omega
    have hmul : sumSq g * 0 ≤ sumSq g * (sumSq f * sumSq g - inner f g * inner f g) := by
      simpa using hnn
    have hdiff := int_le_of_mul_le_mul_pos_left hgpos hmul
    omega

-- ============================================================================
-- Section 2: Exact Fast Walsh–Hadamard Transform, Plancherel & Parseval
-- ============================================================================

/-- Exact integer Walsh–Hadamard transform: `(fwht f)(S) = ∑_x f(x) χ_S(x) = 2^b · hat{f}(S)`. -/
def fwht : {b : Nat} → BFun b → BFun b
  | 0, .const v => .const v
  | _ + 1, .split f0 f1 =>
      let g0 := fwht f0
      let g1 := fwht f1
      .split (add g0 g1) (sub g0 g1)

theorem fwht_zero (b : Nat) : fwht (zero b) = zero b := by
  induction b with
  | zero => rfl
  | succ b ih => simp [zero, fwht, ih, add_zero, sub_self]

theorem fwht_add {b : Nat} (f g : BFun b) :
    fwht (add f g) = add (fwht f) (fwht g) := by
  induction b with
  | zero => cases f; cases g; rfl
  | succ b ih =>
    cases f with | split f0 f1 =>
    cases g with | split g0 g1 =>
      simp only [add, fwht, ih]
      congr 1
      · exact add_add_swap _ _ _ _
      · exact sub_add_swap _ _ _ _

theorem fwht_sub {b : Nat} (f g : BFun b) :
    fwht (sub f g) = sub (fwht f) (fwht g) := by
  induction b with
  | zero => cases f; cases g; rfl
  | succ b ih =>
    cases f with | split f0 f1 =>
    cases g with | split g0 g1 =>
      simp only [sub, fwht, ih]
      congr 1
      · exact add_sub_swap _ _ _ _
      · exact sub_sub_swap _ _ _ _

theorem fwht_scale (c : Int) {b : Nat} (f : BFun b) :
    fwht (scale c f) = scale c (fwht f) := by
  induction b with
  | zero => cases f; rfl
  | succ b ih =>
    cases f with | split f0 f1 =>
      simp [scale, fwht, ih, scale_add, scale_sub]

theorem add_add_sub_eq_scale_two {b : Nat} (u v : BFun b) :
    add (add u v) (sub u v) = scale 2 u := by
  induction b with
  | zero => cases u; cases v; simp [add, sub, scale]; omega
  | succ b ih => cases u; cases v; simp [add, sub, scale, ih]

theorem sub_add_sub_eq_scale_two {b : Nat} (u v : BFun b) :
    sub (add u v) (sub u v) = scale 2 v := by
  induction b with
  | zero => cases u; cases v; simp [add, sub, scale]; omega
  | succ b ih => cases u; cases v; simp [add, sub, scale, ih]

/-- Exact FWHT involution: `fwht (fwht f) = 2^b · f`. -/
theorem fwht_fwht_involution {b : Nat} (f : BFun b) :
    fwht (fwht f) = scale (pow2 b) f := by
  induction b with
  | zero => cases f; simp [fwht, pow2, scale]
  | succ b ih =>
    cases f with | split f0 f1 =>
      simp only [fwht, fwht_add, fwht_sub, ih]
      rw [← scale_add (pow2 b), ← scale_sub (pow2 b), ← scale_add (pow2 b), ← scale_sub (pow2 b)]
      rw [add_add_sub_eq_scale_two, sub_add_sub_eq_scale_two, scale_mul, scale_mul, pow2_succ]
      have hcomm : pow2 b * 2 = 2 * pow2 b := Int.mul_comm _ _
      rw [hcomm]; rfl

/-- Exact Plancherel identity: `⟨fwht f, fwht g⟩ = 2^b · ⟨f, g⟩`. -/
theorem plancherel_fwht {b : Nat} (f g : BFun b) :
    inner (fwht f) (fwht g) = pow2 b * inner f g := by
  induction b with
  | zero => cases f; cases g; simp [fwht, pow2, inner]
  | succ b ih =>
    cases f with | split f0 f1 =>
    cases g with | split g0 g1 =>
      simp only [fwht, inner]
      rw [inner_add_sub_parallelogram, ih f0 g0, ih f1 g1, pow2_succ]
      grind

/-- Exact Parseval identity: `∑_S (fwht f)(S)^2 = 2^b · ∑_x f(x)^2`. -/
theorem parseval_fwht {b : Nat} (f : BFun b) :
    sumSq (fwht f) = pow2 b * sumSq f := by
  rw [sumSq_eq_inner, plancherel_fwht, ← sumSq_eq_inner]

/-- Exact Boolean Parseval identity: for `f : {0,1}^b → {-1, +1}`, `∑_S (fwht f)(S)^2 = (2^b)^2`,
    equivalently `∑_S hat{f}(S)^2 = 1`. -/
theorem parseval_bool {b : Nat} (f : BFun b) (hb : IsBool f) :
    sumSq (fwht f) = pow2 b * pow2 b := by
  rw [parseval_fwht, sumSq_bool_eq_pow2 f hb]

/-- Delta mass concentrated solely at `S = ∅`. -/
def deltaZero : (b : Nat) → Int → BFun b
  | 0, v => .const v
  | b + 1, v => .split (deltaZero b v) (zero b)

theorem deltaZero_add (b : Nat) (u v : Int) :
    add (deltaZero b u) (deltaZero b v) = deltaZero b (u + v) := by
  induction b with
  | zero => rfl
  | succ b ih => simp [deltaZero, add, ih, add_zero]

theorem deltaZero_sub (b : Nat) (u v : Int) :
    sub (deltaZero b u) (deltaZero b v) = deltaZero b (u - v) := by
  induction b with
  | zero => rfl
  | succ b ih => simp [deltaZero, sub, ih, sub_self]

theorem deltaZero_zero (b : Nat) : deltaZero b 0 = zero b := by
  induction b with
  | zero => rfl
  | succ b ih => simp [deltaZero, zero, ih]

theorem scale_deltaZero (b : Nat) (c v : Int) :
    scale c (deltaZero b v) = deltaZero b (c * v) := by
  induction b with
  | zero => rfl
  | succ b ih => simp [deltaZero, scale, ih, scale_zero_fun]

theorem fwht_constFun (b : Nat) (v : Int) :
    fwht (constFun b v) = deltaZero b (pow2 b * v) := by
  induction b with
  | zero => simp [constFun, fwht, deltaZero, pow2]
  | succ b ih =>
    simp only [constFun, fwht, ih, deltaZero, sub_self, deltaZero_add, pow2_succ]
    congr 2
    grind

theorem sumSq_deltaZero (b : Nat) (v : Int) :
    sumSq (deltaZero b v) = v * v := by
  induction b with
  | zero => rfl
  | succ b ih => simp [deltaZero, sumSq, ih, sumSq_zero]

theorem fwht_topDictator (b : Nat) :
    fwht (topDictator b) = .split (zero b) (deltaZero b (pow2 (b + 1))) := by
  simp only [topDictator, fwht, fwht_constFun, deltaZero_add, deltaZero_sub, pow2_succ]
  have h1 : pow2 b * 1 + pow2 b * -1 = 0 := by grind
  have h2 : pow2 b * 1 - pow2 b * -1 = 2 * pow2 b := by grind
  rw [h1, h2, deltaZero_zero]

-- ============================================================================
-- Section 3: Exact Per-Bit Influence `Inf_i` & Total Influence–Degree Identity
-- ============================================================================

/-- Spectral degree-weighted energy `∑_S |S| · g(S)^2`. -/
def spectralDeg : {b : Nat} → BFun b → Int
  | 0, .const _ => 0
  | _ + 1, .split g0 g1 => spectralDeg g0 + spectralDeg g1 + sumSq g1

/-- Combinatorial edge-boundary energy `∑_{i=0}^{b-1} ∑_x (f(x) - f(x ⊕ e_i))^2`.
    For Boolean `f ∈ {-1, +1}`, `(f(x) - f(x ⊕ e_i))^2 = 4 · 1[f(x) ≠ f(x ⊕ e_i)]`,
    so `I[f] = edgeBoundary f / (4 · 2^b)`. -/
def edgeBoundary : {b : Nat} → BFun b → Int
  | 0, .const _ => 0
  | _ + 1, .split f0 f1 => edgeBoundary f0 + edgeBoundary f1 + 2 * sumSq (sub f0 f1)

/-- Spectral per-bit weight `∑_{S : i ∈ S} g(S)^2` for coordinate `i < b` (0 = top split). -/
def spectralCoord : {b : Nat} → (i : Nat) → BFun b → Int
  | 0, _, .const _ => 0
  | _ + 1, 0, .split _ g1 => sumSq g1
  | _ + 1, i + 1, .split g0 g1 => spectralCoord i g0 + spectralCoord i g1

/-- Combinatorial per-bit boundary `∑_x (f(x) - f(x ⊕ e_i))^2` for coordinate `i < b`. -/
def coordBoundary : {b : Nat} → (i : Nat) → BFun b → Int
  | 0, _, .const _ => 0
  | _ + 1, 0, .split f0 f1 => 2 * sumSq (sub f0 f1)
  | _ + 1, i + 1, .split f0 f1 => coordBoundary i f0 + coordBoundary i f1

theorem spectralDeg_nonneg {b : Nat} (g : BFun b) : 0 ≤ spectralDeg g := by
  induction b with
  | zero => cases g; simp [spectralDeg]
  | succ b ih =>
    cases g with | split g0 g1 =>
      simp only [spectralDeg]
      have h0 := ih g0; have h1 := ih g1; have hs := sumSq_nonneg g1; omega

theorem spectralCoord_nonneg {b : Nat} (i : Nat) (g : BFun b) : 0 ≤ spectralCoord i g := by
  induction b generalizing i with
  | zero => cases g; simp [spectralCoord]
  | succ b ih =>
    cases g with | split g0 g1 =>
      cases i with
      | zero => exact sumSq_nonneg g1
      | succ i' =>
        simp only [spectralCoord]
        have h0 := ih i' g0; have h1 := ih i' g1; omega

theorem coordBoundary_nonneg {b : Nat} (i : Nat) (f : BFun b) : 0 ≤ coordBoundary i f := by
  induction b generalizing i with
  | zero => cases f; simp [coordBoundary]
  | succ b ih =>
    cases f with | split f0 f1 =>
      cases i with
      | zero =>
        simp only [coordBoundary]
        have hs := sumSq_nonneg (sub f0 f1); omega
      | succ i' =>
        simp only [coordBoundary]
        have h0 := ih i' f0; have h1 := ih i' f1; omega

theorem edgeBoundary_nonneg {b : Nat} (f : BFun b) : 0 ≤ edgeBoundary f := by
  induction b with
  | zero => cases f; simp [edgeBoundary]
  | succ b ih =>
    cases f with | split f0 f1 =>
      simp only [edgeBoundary]
      have h0 := ih f0; have h1 := ih f1; have hs := sumSq_nonneg (sub f0 f1); omega

theorem spectralDeg_add_sub {b : Nat} (u v : BFun b) :
    spectralDeg (add u v) + spectralDeg (sub u v) = 2 * (spectralDeg u + spectralDeg v) := by
  induction b with
  | zero => cases u; cases v; simp [spectralDeg, add, sub]
  | succ b ih =>
    cases u with | split u0 u1 =>
    cases v with | split v0 v1 =>
      simp only [add, sub, spectralDeg]
      have h0 := ih u0 v0
      have h1 := ih u1 v1
      have hp := sumSq_add_sub_parallelogram u1 v1
      omega

theorem spectralCoord_add_sub {b : Nat} (i : Nat) (u v : BFun b) :
    spectralCoord i (add u v) + spectralCoord i (sub u v) =
      2 * (spectralCoord i u + spectralCoord i v) := by
  induction b generalizing i with
  | zero => cases u; cases v; simp [spectralCoord, add, sub]
  | succ b ih =>
    cases u with | split u0 u1 =>
    cases v with | split v0 v1 =>
      cases i with
      | zero => exact sumSq_add_sub_parallelogram u1 v1
      | succ i' =>
        simp only [add, sub, spectralCoord]
        have h0 := ih i' u0 v0; have h1 := ih i' u1 v1; omega

/-- **Exact Per-Bit Influence Fourier Formula:**
    `4 · ∑_{S : i ∈ S} (fwht f)(S)^2 = 2^b · ∑_x (f(x) - f(x ⊕ e_i))^2`,
    equivalently `Inf_i(f) = ∑_{S : i ∈ S} hat{f}(S)^2`. -/
theorem inf_coord_eq_fourier {b : Nat} (i : Nat) (f : BFun b) :
    4 * spectralCoord i (fwht f) = pow2 b * coordBoundary i f := by
  induction b generalizing i with
  | zero => cases f; simp [fwht, spectralCoord, coordBoundary]
  | succ b ih =>
    cases f with | split f0 f1 =>
      cases i with
      | zero =>
        simp only [fwht, spectralCoord, coordBoundary, pow2_succ]
        rw [← fwht_sub, parseval_fwht]
        grind
      | succ i' =>
        simp only [fwht, spectralCoord, coordBoundary, pow2_succ]
        rw [spectralCoord_add_sub]
        have h0 := ih i' f0
        have h1 := ih i' f1
        grind

/-- **Exact Total Influence–Degree Identity:**
    `4 · ∑_S |S| · (fwht f)(S)^2 = 2^b · ∑_{i,x} (f(x) - f(x ⊕ e_i))^2`,
    equivalently `I[f] = ∑_S |S| · hat{f}(S)^2`. -/
theorem influence_degree_identity {b : Nat} (f : BFun b) :
    4 * spectralDeg (fwht f) = pow2 b * edgeBoundary f := by
  induction b with
  | zero => cases f; simp [fwht, spectralDeg, edgeBoundary]
  | succ b ih =>
    cases f with | split f0 f1 =>
      simp only [fwht, spectralDeg, edgeBoundary, pow2_succ]
      have hdeg := spectralDeg_add_sub (fwht f0) (fwht f1)
      have hdiff : sumSq (sub (fwht f0) (fwht f1)) = pow2 b * sumSq (sub f0 f1) := by
        rw [← fwht_sub, parseval_fwht]
      have h0 := ih f0
      have h1 := ih f1
      grind

theorem spectralDeg_le_b_sumSq {b : Nat} (g : BFun b) :
    spectralDeg g ≤ Int.ofNat b * sumSq g := by
  induction b with
  | zero => cases g; simp [spectralDeg]
  | succ b ih =>
    cases g with | split g0 g1 =>
      simp only [spectralDeg, sumSq]
      have h0 := ih g0
      have h1 := ih g1
      have hs0 := sumSq_nonneg g0
      have hs1 := sumSq_nonneg g1
      have hcast : Int.ofNat (b + 1) = Int.ofNat b + 1 := Int.natCast_succ b
      rw [hcast]
      grind

/-- Exact upper bound on total influence: `I[f] ≤ b`. -/
theorem influence_le_b {b : Nat} (f : BFun b) :
    spectralDeg (fwht f) ≤ Int.ofNat b * sumSq (fwht f) :=
  spectralDeg_le_b_sumSq (fwht f)

theorem spectralDeg_zero (b : Nat) : spectralDeg (zero b) = 0 := by
  induction b with
  | zero => rfl
  | succ b ih => simp [zero, spectralDeg, ih, sumSq_zero]

theorem spectralDeg_deltaZero (b : Nat) (v : Int) :
    spectralDeg (deltaZero b v) = 0 := by
  induction b with
  | zero => rfl
  | succ b ih => simp [deltaZero, spectralDeg, ih, spectralDeg_zero, sumSq_zero]

/-- Constant functions have zero total influence: `I[const] = 0`. -/
theorem influence_const_zero (b : Nat) (v : Int) :
    spectralDeg (fwht (constFun b v)) = 0 := by
  rw [fwht_constFun, spectralDeg_deltaZero]

/-- Top-coordinate dictator has exact total influence `I[dict] = 1` (scaled: `(2^{b+1})^2`). -/
theorem influence_topDictator_one (b : Nat) :
    spectralDeg (fwht (topDictator b)) = pow2 (b + 1) * pow2 (b + 1) := by
  rw [fwht_topDictator]
  simp [spectralDeg, spectralDeg_zero, spectralDeg_deltaZero, sumSq_deltaZero]

/-- Top-coordinate dictator has `Inf_0 = 1`. -/
theorem inf_coord_topDictator_zero (b : Nat) :
    spectralCoord 0 (fwht (topDictator b)) = pow2 (b + 1) * pow2 (b + 1) := by
  rw [fwht_topDictator]
  simp [spectralCoord, sumSq_deltaZero]

theorem spectralCoord_zero (b : Nat) (i : Nat) : spectralCoord i (zero b) = 0 := by
  induction b generalizing i with
  | zero => simp [zero, spectralCoord]
  | succ b ih =>
    cases i with
    | zero => simp [zero, spectralCoord, sumSq_zero]
    | succ i' => simp [zero, spectralCoord, ih]

theorem spectralCoord_deltaZero (b : Nat) (i : Nat) (v : Int) :
    spectralCoord i (deltaZero b v) = 0 := by
  induction b generalizing i with
  | zero => simp [deltaZero, spectralCoord]
  | succ b ih =>
    cases i with
    | zero => simp [deltaZero, spectralCoord, sumSq_zero]
    | succ i' => simp [deltaZero, spectralCoord, ih, spectralCoord_zero]

/-- Top-coordinate dictator has `Inf_{i+1} = 0` on all non-dictator coordinates. -/
theorem inf_coord_topDictator_other (b i : Nat) :
    spectralCoord (i + 1) (fwht (topDictator b)) = 0 := by
  rw [fwht_topDictator]
  simp [spectralCoord, spectralCoord_zero, spectralCoord_deltaZero]

/-- Sum of per-bit spectral influences over `0 .. b-1` equals `spectralDeg`. -/
def sumSpectralCoords : (b : Nat) → BFun b → Int
  | 0, _ => 0
  | b + 1, .split g0 g1 => sumSq g1 + sumSpectralCoords b g0 + sumSpectralCoords b g1

theorem sumSpectralCoords_eq_spectralDeg {b : Nat} (g : BFun b) :
    sumSpectralCoords b g = spectralDeg g := by
  induction b with
  | zero => cases g; rfl
  | succ b ih =>
    cases g with | split g0 g1 =>
      simp only [sumSpectralCoords, spectralDeg, ih]
      omega

-- ============================================================================
-- Section 4: Exact Bonami–Beckner Noise Operator & Noise-Stability Formula
-- ============================================================================

/-- Exact integer-scaled Bonami–Beckner noise operator `T_{p,q}` representing `(2q)^b · T_{p/q} f`.
    Keeping a bit has weight `q + p`, flipping has weight `q - p`. -/
def noiseOp (p q : Int) : {b : Nat} → BFun b → BFun b
  | 0, .const v => .const v
  | _ + 1, .split f0 f1 =>
      let h0 := noiseOp p q f0
      let h1 := noiseOp p q f1
      .split
        (add (scale (q + p) h0) (scale (q - p) h1))
        (add (scale (q - p) h0) (scale (q + p) h1))

/-- Exact Fourier multiplier `M_{p,q}` multiplying level-`|S|` mode by `q^{b-|S|} p^{|S|}`. -/
def fourierNoise (p q : Int) : {b : Nat} → BFun b → BFun b
  | 0, .const v => .const v
  | _ + 1, .split g0 g1 =>
      .split (scale q (fourierNoise p q g0)) (scale p (fourierNoise p q g1))

/-- Integer-scaled noise stability `⟨f, T_{p,q} f⟩ = 2^b · (2q)^b · Stab_{p/q}(f)`. -/
def stabScaled (p q : Int) {b : Nat} (f : BFun b) : Int :=
  inner f (noiseOp p q f)

/-- Integer-scaled spectral noise stability `⟨g, M_{p,q} g⟩ = q^b ∑_S (p/q)^{|S|} g(S)^2`. -/
def spectralStab (p q : Int) {b : Nat} (g : BFun b) : Int :=
  inner g (fourierNoise p q g)

theorem noiseOp_add (p q : Int) {b : Nat} (f g : BFun b) :
    noiseOp p q (add f g) = add (noiseOp p q f) (noiseOp p q g) := by
  induction b with
  | zero => cases f; cases g; rfl
  | succ b ih =>
    cases f with | split f0 f1 =>
    cases g with | split g0 g1 =>
      simp only [add, noiseOp, ih, scale_add]
      congr 1 <;> exact add_add_swap _ _ _ _

theorem noiseOp_scale (p q c : Int) {b : Nat} (f : BFun b) :
    noiseOp p q (scale c f) = scale c (noiseOp p q f) := by
  induction b with
  | zero => cases f; rfl
  | succ b ih =>
    cases f with | split f0 f1 =>
      simp only [scale, noiseOp, ih, scale_add, scale_mul]
      rw [Int.mul_comm (q + p) c, Int.mul_comm (q - p) c]

theorem fourierNoise_add (p q : Int) {b : Nat} (f g : BFun b) :
    fourierNoise p q (add f g) = add (fourierNoise p q f) (fourierNoise p q g) := by
  induction b with
  | zero => cases f; cases g; rfl
  | succ b ih => cases f; cases g; simp [add, fourierNoise, ih, scale_add]

theorem fourierNoise_sub (p q : Int) {b : Nat} (f g : BFun b) :
    fourierNoise p q (sub f g) = sub (fourierNoise p q f) (fourierNoise p q g) := by
  induction b with
  | zero => cases f; cases g; rfl
  | succ b ih => cases f; cases g; simp [sub, fourierNoise, ih, scale_sub]

theorem fourierNoise_scale (p q c : Int) {b : Nat} (f : BFun b) :
    fourierNoise p q (scale c f) = scale c (fourierNoise p q f) := by
  induction b with
  | zero => cases f; rfl
  | succ b ih =>
    cases f
    simp only [scale, fourierNoise, ih, scale_mul]
    rw [Int.mul_comm q c, Int.mul_comm p c]

private theorem add_weighted_pair {b : Nat} (p q : Int) (u v : BFun b) :
    add (add (scale (q + p) u) (scale (q - p) v))
        (add (scale (q - p) u) (scale (q + p) v)) =
      scale (2 * q) (add u v) := by
  induction b with
  | zero =>
    cases u with | const a =>
    cases v with | const c =>
      simp only [add, scale]
      grind
  | succ b ih =>
    cases u; cases v; simp only [add, scale]; congr 1 <;> apply ih

private theorem sub_weighted_pair {b : Nat} (p q : Int) (u v : BFun b) :
    sub (add (scale (q + p) u) (scale (q - p) v))
        (add (scale (q - p) u) (scale (q + p) v)) =
      scale (2 * p) (sub u v) := by
  induction b with
  | zero =>
    cases u with | const a =>
    cases v with | const c =>
      simp only [add, sub, scale]
      grind
  | succ b ih =>
    cases u; cases v; simp only [add, sub, scale]; congr 1 <;> apply ih

/-- **Exact Bonami–Beckner Eigenfunction Theorem:**
    `fwht (T_{p,q} f) = 2^b · M_{p,q} (fwht f)`, i.e., `widehat{T_ρ f}(S) = ρ^{|S|} hat{f}(S)`. -/
theorem fwht_noise_eigenfunction (p q : Int) {b : Nat} (f : BFun b) :
    fwht (noiseOp p q f) = scale (pow2 b) (fourierNoise p q (fwht f)) := by
  induction b with
  | zero => cases f; simp [noiseOp, fwht, fourierNoise, pow2, scale]
  | succ b ih =>
    cases f with | split f0 f1 =>
      simp only [noiseOp, fwht, fwht_add, fwht_scale, ih]
      rw [add_weighted_pair, sub_weighted_pair]
      rw [← scale_add (pow2 b), ← scale_sub (pow2 b)]
      rw [scale_mul, scale_mul, ← fourierNoise_add, ← fourierNoise_sub]
      simp only [fourierNoise, scale, scale_mul, pow2_succ]
      have h1 : 2 * q * pow2 b = 2 * pow2 b * q := by grind
      have h2 : 2 * p * pow2 b = 2 * pow2 b * p := by grind
      rw [h1, h2]

/-- **Exact Noise-Stability Fourier Formula:**
    `⟨f, T_{p,q} f⟩ = ⟨fwht f, M_{p,q}(fwht f)⟩`,
    dividing by `2^{2b} q^b` yields `Stab_ρ(f) = ∑_S ρ^{|S|} hat{f}(S)^2`. -/
theorem noise_stability_fourier (p q : Int) {b : Nat} (f : BFun b) :
    stabScaled p q f = spectralStab p q (fwht f) := by
  unfold stabScaled spectralStab
  have hp := plancherel_fwht f (noiseOp p q f)
  rw [fwht_noise_eigenfunction, inner_scale_right] at hp
  have hpos : pow2 b ≠ 0 := by have := pow2_pos b; omega
  exact Int.eq_of_mul_eq_mul_left hpos hp.symm

theorem spectralStab_nonneg (p q : Int) (hp : 0 ≤ p) (hq : 0 ≤ q) {b : Nat} (g : BFun b) :
    0 ≤ spectralStab p q g := by
  induction b with
  | zero => cases g with | const v => exact int_sq_nonneg v
  | succ b ih =>
    cases g with | split g0 g1 =>
      change 0 ≤ inner g0 (scale q (fourierNoise p q g0)) + inner g1 (scale p (fourierNoise p q g1))
      rw [inner_scale_right, inner_scale_right]
      have h0 := Int.mul_nonneg hq (ih g0)
      have h1 := Int.mul_nonneg hp (ih g1)
      exact Int.add_nonneg h0 h1

/-- Noise stability is non-negative for all `ρ = p/q ≥ 0`. -/
theorem stab_nonneg (p q : Int) (hp : 0 ≤ p) (hq : 0 ≤ q) {b : Nat} (f : BFun b) :
    0 ≤ stabScaled p q f := by
  rw [noise_stability_fourier]
  exact spectralStab_nonneg p q hp hq (fwht f)

/-- Noise stability is monotone non-decreasing in `ρ = p/q` for `0 ≤ p1 ≤ p2`, `0 ≤ q`. -/
theorem spectralStab_monotone (p1 p2 q : Int) (hp1 : 0 ≤ p1) (h12 : p1 ≤ p2) (hq : 0 ≤ q)
    {b : Nat} (g : BFun b) :
    spectralStab p1 q g ≤ spectralStab p2 q g := by
  induction b with
  | zero => cases g; simp [spectralStab, fourierNoise, inner]
  | succ b ih =>
    cases g with | split g0 g1 =>
      change inner g0 (scale q (fourierNoise p1 q g0)) + inner g1 (scale p1 (fourierNoise p1 q g1)) ≤
        inner g0 (scale q (fourierNoise p2 q g0)) + inner g1 (scale p2 (fourierNoise p2 q g1))
      rw [inner_scale_right, inner_scale_right, inner_scale_right, inner_scale_right]
      have h0 : q * spectralStab p1 q g0 ≤ q * spectralStab p2 q g0 :=
        Int.mul_le_mul_of_nonneg_left (ih g0) hq
      have h1a : p1 * spectralStab p1 q g1 ≤ p1 * spectralStab p2 q g1 :=
        Int.mul_le_mul_of_nonneg_left (ih g1) hp1
      have hnn2 : 0 ≤ spectralStab p2 q g1 :=
        spectralStab_nonneg p2 q (by omega) hq g1
      have h1b : p1 * spectralStab p2 q g1 ≤ p2 * spectralStab p2 q g1 :=
        Int.mul_le_mul_of_nonneg_right h12 hnn2
      exact Int.add_le_add h0 (Int.le_trans h1a h1b)

theorem stab_monotone_rho (p1 p2 q : Int) (hp1 : 0 ≤ p1) (h12 : p1 ≤ p2) (hq : 0 ≤ q)
    {b : Nat} (f : BFun b) :
    stabScaled p1 q f ≤ stabScaled p2 q f := by
  rw [noise_stability_fourier, noise_stability_fourier]
  exact spectralStab_monotone p1 p2 q hp1 h12 hq (fwht f)

theorem fourierNoise_diag (q : Int) {b : Nat} (g : BFun b) :
    fourierNoise q q g = scale (q ^ b) g := by
  induction b with
  | zero => cases g; simp [fourierNoise, scale]
  | succ b ih =>
    cases g with | split g0 g1 =>
      simp only [fourierNoise, ih, scale_mul, scale]
      have hq : q * q ^ b = q ^ (b + 1) := by rw [Int.pow_succ, Int.mul_comm]
      rw [hq]

/-- At `ρ = 1` (`p = q`), `Stab_1(f) = 1` (scaled: `q^b · sumSq (fwht f)`). -/
theorem stab_rho_one_eq_parseval (q : Int) {b : Nat} (f : BFun b) :
    stabScaled q q f = q ^ b * sumSq (fwht f) := by
  rw [noise_stability_fourier]
  unfold spectralStab
  rw [fourierNoise_diag, inner_scale_right, ← sumSq_eq_inner]

/-- For `0 ≤ p ≤ q` (`0 ≤ ρ ≤ 1`), `Stab_ρ(f) ≤ 1` (scaled: `≤ q^b · sumSq (fwht f)`). -/
theorem stab_le_one (p q : Int) (hp : 0 ≤ p) (hpq : p ≤ q) {b : Nat} (f : BFun b) :
    stabScaled p q f ≤ q ^ b * sumSq (fwht f) := by
  rw [← stab_rho_one_eq_parseval]
  exact stab_monotone_rho p q q hp hpq (by omega) f

/-- Semigroup composition on Fourier side: `M_{p1,q1}(M_{p2,q2} g) = M_{p1*p2, q1*q2} g`. -/
theorem fourierNoise_comp (p1 q1 p2 q2 : Int) {b : Nat} (g : BFun b) :
    fourierNoise p1 q1 (fourierNoise p2 q2 g) = fourierNoise (p1 * p2) (q1 * q2) g := by
  induction b with
  | zero => cases g; rfl
  | succ b ih =>
    cases g
    simp [fourierNoise, fourierNoise_scale, scale_mul, ih]

/-- Exact noise-operator energy identity: `‖T_ρ f‖_2^2 = Stab_{ρ^2}(f)`. -/
theorem noise_energy_eq_stab_sq (p q : Int) {b : Nat} (f : BFun b) :
    sumSq (noiseOp p q f) = pow2 b * stabScaled (p * p) (q * q) f := by
  have h1 : pow2 b * sumSq (noiseOp p q f) = sumSq (fwht (noiseOp p q f)) :=
    (parseval_fwht (noiseOp p q f)).symm
  rw [fwht_noise_eigenfunction, sumSq_scale] at h1
  have hself : sumSq (fourierNoise p q (fwht f)) = spectralStab (p * p) (q * q) (fwht f) := by
    generalize fwht f = g
    clear h1
    induction b with
    | zero => cases g; simp [fourierNoise, sumSq, spectralStab, inner]
    | succ b ih =>
      cases g with | split g0 g1 =>
        change sumSq (scale q (fourierNoise p q g0)) + sumSq (scale p (fourierNoise p q g1)) =
          inner g0 (scale (q * q) (fourierNoise (p * p) (q * q) g0)) +
          inner g1 (scale (p * p) (fourierNoise (p * p) (q * q) g1))
        rw [sumSq_scale, sumSq_scale, inner_scale_right, inner_scale_right]
        rw [ih g0, ih g1]
        rfl
  rw [hself, ← noise_stability_fourier] at h1
  have hpos : pow2 b ≠ 0 := by have := pow2_pos b; omega
  have h2 : pow2 b * sumSq (noiseOp p q f) = pow2 b * (pow2 b * stabScaled (p * p) (q * q) f) := by
    rw [h1, Int.mul_assoc]
  exact Int.eq_of_mul_eq_mul_left hpos h2

theorem fourierNoise_zero (p q : Int) (b : Nat) :
    fourierNoise p q (zero b) = zero b := by
  induction b with
  | zero => rfl
  | succ b ih => simp [zero, fourierNoise, ih, scale_zero_fun]

theorem fourierNoise_deltaZero (p q : Int) (b : Nat) (v : Int) :
    fourierNoise p q (deltaZero b v) = deltaZero b (q ^ b * v) := by
  induction b with
  | zero => simp [deltaZero, fourierNoise]
  | succ b ih =>
    simp only [deltaZero, fourierNoise, ih, fourierNoise_zero, scale_zero_fun, scale_deltaZero]
    congr 2
    rw [← Int.mul_assoc, Int.pow_succ, Int.mul_comm (q ^ b) q]

theorem inner_deltaZero (b : Nat) (u v : Int) :
    inner (deltaZero b u) (deltaZero b v) = u * v := by
  induction b with
  | zero => rfl
  | succ b ih => simp [deltaZero, inner, ih, inner_zero_left]

/-- Top dictator noise stability is exact `Stab_{p/q}(dict) = p/q`. -/
theorem stab_topDictator_eq_rho (p q : Int) (b : Nat) :
    stabScaled p q (topDictator b) = p * q ^ b * (pow2 (b + 1) * pow2 (b + 1)) := by
  rw [noise_stability_fourier, fwht_topDictator]
  unfold spectralStab
  simp only [fourierNoise, fourierNoise_zero, fourierNoise_deltaZero, inner,
             inner_scale_right, inner_deltaZero, inner_zero_left]
  grind

-- ============================================================================
-- Section 5: LMN Low-Degree Approximation, AC^0 / PTF Disagreement & GL Bounds
-- ============================================================================

/-- Keep only Fourier modes with `|S| ≤ d`. -/
def lowDegMask : (d : Nat) → {b : Nat} → BFun b → BFun b
  | _, 0, .const v => .const v
  | 0, b + 1, .split g0 _ => .split (lowDegMask 0 g0) (zero b)
  | d + 1, _ + 1, .split g0 g1 => .split (lowDegMask (d + 1) g0) (lowDegMask d g1)

/-- Keep only Fourier modes with `|S| > d`. -/
def highDegMask : (d : Nat) → {b : Nat} → BFun b → BFun b
  | _, 0, .const _ => .const 0
  | 0, _ + 1, .split g0 g1 => .split (highDegMask 0 g0) g1
  | d + 1, _ + 1, .split g0 g1 => .split (highDegMask (d + 1) g0) (highDegMask d g1)

/-- Scaled low-degree Fourier weight `2^{2b} · W^{≤ d}[f]`. -/
def lowWeight (d : Nat) {b : Nat} (f : BFun b) : Int :=
  sumSq (lowDegMask d (fwht f))

/-- Scaled high-degree Fourier weight `2^{2b} · W^{> d}[f]`. -/
def highWeight (d : Nat) {b : Nat} (f : BFun b) : Int :=
  sumSq (highDegMask d (fwht f))

/-- A function `g` has Fourier degree `≤ d` iff all modes with `|S| > d` vanish. -/
def IsDegLe (d : Nat) {b : Nat} (g : BFun b) : Prop :=
  highDegMask d (fwht g) = zero b

theorem lowDegMask_zero (d b : Nat) : lowDegMask d (zero b) = zero b := by
  induction b generalizing d with
  | zero => rfl
  | succ b ih =>
    cases d with
    | zero => simp [zero, lowDegMask, ih]
    | succ d' => simp [zero, lowDegMask, ih]

theorem highDegMask_zero (d b : Nat) : highDegMask d (zero b) = zero b := by
  induction b generalizing d with
  | zero => rfl
  | succ b ih =>
    cases d with
    | zero => simp [zero, highDegMask, ih]
    | succ d' => simp [zero, highDegMask, ih]

theorem lowDegMask_sub (d : Nat) {b : Nat} (u v : BFun b) :
    lowDegMask d (sub u v) = sub (lowDegMask d u) (lowDegMask d v) := by
  induction b generalizing d with
  | zero => cases u; cases v; rfl
  | succ b ih =>
    cases u; cases v
    cases d with
    | zero => simp [sub, lowDegMask, ih, sub_self]
    | succ d' => simp [sub, lowDegMask, ih]

theorem highDegMask_sub (d : Nat) {b : Nat} (u v : BFun b) :
    highDegMask d (sub u v) = sub (highDegMask d u) (highDegMask d v) := by
  induction b generalizing d with
  | zero => cases u; cases v; rfl
  | succ b ih =>
    cases u; cases v
    cases d with
    | zero => simp [sub, highDegMask, ih]
    | succ d' => simp [sub, highDegMask, ih]

theorem low_plus_high_mask_eq (d : Nat) {b : Nat} (g : BFun b) :
    add (lowDegMask d g) (highDegMask d g) = g := by
  induction b generalizing d with
  | zero => cases g; simp [lowDegMask, highDegMask, add]
  | succ b ih =>
    cases g
    cases d with
    | zero => simp [lowDegMask, highDegMask, add, ih, zero_add]
    | succ d' => simp [lowDegMask, highDegMask, add, ih]

theorem inner_low_high_zero (d : Nat) {b : Nat} (u v : BFun b) :
    inner (lowDegMask d u) (highDegMask d v) = 0 := by
  induction b generalizing d with
  | zero => cases u; cases v; simp [lowDegMask, highDegMask, inner]
  | succ b ih =>
    cases u with | split u0 u1 =>
    cases v with | split v0 v1 =>
      cases d with
      | zero => simp [lowDegMask, highDegMask, inner, ih, inner_zero_left]
      | succ d' => simp [lowDegMask, highDegMask, inner, ih]

/-- **Exact Orthogonal Spectral Splitting:** `W^{≤ d}[f] + W^{> d}[f] = 1` (Parseval). -/
theorem low_plus_high_sumSq (d : Nat) {b : Nat} (g : BFun b) :
    sumSq (lowDegMask d g) + sumSq (highDegMask d g) = sumSq g := by
  induction b generalizing d with
  | zero => cases g; simp [lowDegMask, highDegMask, sumSq]
  | succ b ih =>
    cases g with | split g0 g1 =>
      cases d with
      | zero =>
        simp only [lowDegMask, highDegMask, sumSq, sumSq_zero]
        have h0 := ih 0 g0; omega
      | succ d' =>
        simp only [lowDegMask, highDegMask, sumSq]
        have h0 := ih (d' + 1) g0; have h1 := ih d' g1; omega

theorem low_plus_high_weight_eq_parseval (d : Nat) {b : Nat} (f : BFun b) :
    lowWeight d f + highWeight d f = sumSq (fwht f) :=
  low_plus_high_sumSq d (fwht f)

theorem low_plus_high_weight_bool (d : Nat) {b : Nat} (f : BFun b) (hb : IsBool f) :
    lowWeight d f + highWeight d f = pow2 b * pow2 b := by
  rw [low_plus_high_weight_eq_parseval, parseval_bool f hb]

theorem lowWeight_nonneg (d : Nat) {b : Nat} (f : BFun b) : 0 ≤ lowWeight d f :=
  sumSq_nonneg _

theorem highWeight_nonneg (d : Nat) {b : Nat} (f : BFun b) : 0 ≤ highWeight d f :=
  sumSq_nonneg _

theorem lowWeight_le_parseval (d : Nat) {b : Nat} (f : BFun b) :
    lowWeight d f ≤ sumSq (fwht f) := by
  have h := low_plus_high_weight_eq_parseval d f
  have hh := highWeight_nonneg d f
  omega

theorem lowWeight_mono_succ (d : Nat) {b : Nat} (g : BFun b) :
    sumSq (lowDegMask d g) ≤ sumSq (lowDegMask (d + 1) g) := by
  induction b generalizing d with
  | zero => cases g; simp [lowDegMask]
  | succ b ih =>
    cases g with | split g0 g1 =>
      cases d with
      | zero =>
        simp only [lowDegMask, sumSq, sumSq_zero]
        have h0 := ih 0 g0; have h1 := sumSq_nonneg (lowDegMask 0 g1); omega
      | succ d' =>
        simp only [lowDegMask, sumSq]
        have h0 := ih (d' + 1) g0; have h1 := ih d' g1; omega

/-- Low-degree Fourier weight is monotone non-decreasing in `d`. -/
theorem lowWeight_mono_d (d1 d2 : Nat) (hle : d1 ≤ d2) {b : Nat} (f : BFun b) :
    lowWeight d1 f ≤ lowWeight d2 f := by
  induction hle with
  | refl => exact Int.le_refl _
  | @step m _ ih => exact Int.le_trans ih (lowWeight_mono_succ m (fwht f))

theorem lowDegMask_zero_deltaZero (b : Nat) (v : Int) :
    lowDegMask 0 (deltaZero b v) = deltaZero b v := by
  induction b with
  | zero => rfl
  | succ k ih => simp [deltaZero, lowDegMask, ih]

/-- Top dictator has `100%` of its spectral weight at degree `≤ 1`: `W^{≤ 1}[dict] = 1`. -/
theorem lowWeight_topDictator_one (b : Nat) :
    lowWeight 1 (topDictator b) = pow2 (b + 1) * pow2 (b + 1) := by
  unfold lowWeight
  rw [fwht_topDictator]
  simp [lowDegMask, lowDegMask_zero, lowDegMask_zero_deltaZero, sumSq, sumSq_zero, sumSq_deltaZero]

theorem inner_decomp_low_high (d : Nat) {b : Nat} (u v : BFun b) :
    inner u v =
      inner (lowDegMask d u) (lowDegMask d v) + inner (highDegMask d u) (highDegMask d v) := by
  have h : inner u v =
      inner (add (lowDegMask d u) (highDegMask d u)) (add (lowDegMask d v) (highDegMask d v)) := by
    rw [low_plus_high_mask_eq d u, low_plus_high_mask_eq d v]
  rw [inner_add_left, inner_add_right, inner_add_right] at h
  rw [inner_low_high_zero, inner_comm (highDegMask d u) (lowDegMask d v), inner_low_high_zero] at h
  omega

/-- **Exact `LMN` Low-Degree `L_2` Approximation Lower Bound:**
    For ANY function `g` of Fourier degree `≤ d`,
    `2^b · ∑_x (f(x) - g(x))^2 ≥ highWeight d f = 2^{2b} - lowWeight d f`,
    i.e., `E[(f - g)^2] ≥ 1 - W^{≤ d}[f]`. -/
theorem lmn_l2_lower_bound (d : Nat) {b : Nat} (f g : BFun b) (hg : IsDegLe d g) :
    highWeight d f ≤ pow2 b * sumSq (sub f g) := by
  rw [← parseval_fwht, fwht_sub]
  rw [← low_plus_high_sumSq d (sub (fwht f) (fwht g))]
  rw [highDegMask_sub, hg, sub_zero]
  have hlo : 0 ≤ sumSq (lowDegMask d (sub (fwht f) (fwht g))) := sumSq_nonneg _
  unfold highWeight
  omega

/-- **Exact `LMN` `L_2` Lower Bound (Boolean Form):**
    For Boolean `f` and ANY degree `≤ d` `g`, `2^b · ∑_x (f(x) - g(x))^2 ≥ (2^b)^2 - lowWeight d f`. -/
theorem lmn_l2_lower_bound_bool (d : Nat) {b : Nat} (f g : BFun b)
    (hb : IsBool f) (hg : IsDegLe d g) :
    pow2 b * pow2 b - lowWeight d f ≤ pow2 b * sumSq (sub f g) := by
  have h := lmn_l2_lower_bound d f g hg
  have hp := low_plus_high_weight_bool d f hb
  omega

/-- **Exact `LMN` Correlation Upper Bound:**
    For ANY degree `≤ d` function `g`, `(2^b · ⟨f, g⟩)^2 ≤ lowWeight d f · (2^b · sumSq g)`,
    equivalently `E[f · g]^2 ≤ W^{≤ d}[f] · E[g^2]`. -/
theorem lmn_corr_sq_le_lowWeight (d : Nat) {b : Nat} (f g : BFun b) (hg : IsDegLe d g) :
    (pow2 b * inner f g) * (pow2 b * inner f g) ≤ lowWeight d f * (pow2 b * sumSq g) := by
  rw [← plancherel_fwht, ← parseval_fwht]
  rw [inner_decomp_low_high d (fwht f) (fwht g), hg, inner_zero_right, Int.add_zero]
  have hcs := cauchy_schwarz_bfun (lowDegMask d (fwht f)) (lowDegMask d (fwht g))
  have hle : sumSq (lowDegMask d (fwht g)) ≤ sumSq (fwht g) := lowWeight_le_parseval d g
  exact Int.le_trans hcs (Int.mul_le_mul_of_nonneg_left hle (lowWeight_nonneg d f))

/-- Exact relation between inner product and disagreement count for two Boolean functions:
    `inner f h = 2^b - 2 · disagreeCount f h`. -/
theorem inner_bool_eq_pow2_sub_two_disagree {b : Nat} (f h : BFun b)
    (hf : IsBool f) (hh : IsBool h) :
    inner f h = pow2 b - 2 * disagreeCount f h := by
  induction b with
  | zero =>
    cases f with | const u =>
    cases h with | const v =>
      have hu := int_sq_eq_one_iff u hf
      have hv := int_sq_eq_one_iff v hh
      simp only [inner, disagreeCount, pow2]
      rcases hu with rfl | rfl
      · rcases hv with rfl | rfl <;> decide
      · rcases hv with rfl | rfl <;> decide
  | succ b ih =>
    cases f with | split f0 f1 =>
    cases h with | split h0 h1 =>
      simp only [inner, disagreeCount, pow2_succ]
      have e0 := ih f0 h0 hf.1 hh.1
      have e1 := ih f1 h1 hf.2 hh.2
      omega

/-- **Exact `LMN` Low-Degree Boolean Predictor Disagreement Lower Bound:**
    For ANY degree `≤ d` Boolean predictor `h : {0,1}^b → {-1, +1}`,
    `(2^b - 2 · disagree(f, h))^2 ≤ lowWeight d f`,
    equivalently `(1 - 2δ)^2 ≤ W^{≤ d}[f]`, so `δ ≥ (1 - √W^{≤ d}[f]) / 2`! -/
theorem lmn_bool_disagreement_lower_bound (d : Nat) {b : Nat} (f h : BFun b)
    (hf : IsBool f) (hh : IsBool h) (hdeg : IsDegLe d h) :
    (pow2 b - 2 * disagreeCount f h) * (pow2 b - 2 * disagreeCount f h) ≤ lowWeight d f := by
  have hc := lmn_corr_sq_le_lowWeight d f h hdeg
  rw [sumSq_bool_eq_pow2 h hh, inner_bool_eq_pow2_sub_two_disagree f h hf hh] at hc
  have hpos : 0 < pow2 b * pow2 b := Int.mul_pos (pow2_pos b) (pow2_pos b)
  have hrew : (pow2 b * (pow2 b - 2 * disagreeCount f h)) *
        (pow2 b * (pow2 b - 2 * disagreeCount f h)) =
      (pow2 b * pow2 b) * ((pow2 b - 2 * disagreeCount f h) * (pow2 b - 2 * disagreeCount f h)) := by
    grind
  have hrew2 : lowWeight d f * (pow2 b * pow2 b) = (pow2 b * pow2 b) * lowWeight d f :=
    Int.mul_comm _ _
  rw [hrew, hrew2] at hc
  exact int_le_of_mul_le_mul_pos_left hpos hc

/-- **Exact `AC^0` / Tail-Concentrated Boolean Predictor Barrier:**
    For ANY Boolean predictor `h` (such as an `AC^0` circuit with small tail weight `W^{> d}[h]`),
    `(2^b · (2^b - 2 · disagree(f, h)))^2 ≤ 2 · (2^b)^2 · (lowWeight d f + highWeight d h)`,
    i.e., `(1 - 2δ)^2 ≤ 2 · (W^{≤ d}[f] + W^{> d}[h])`! -/
theorem lmn_ac0_disagreement_lower_bound (d : Nat) {b : Nat} (f h : BFun b)
    (hf : IsBool f) (hh : IsBool h) :
    (pow2 b * (pow2 b - 2 * disagreeCount f h)) * (pow2 b * (pow2 b - 2 * disagreeCount f h)) ≤
      2 * (pow2 b * pow2 b) * (lowWeight d f + highWeight d h) := by
  rw [← inner_bool_eq_pow2_sub_two_disagree f h hf hh, ← plancherel_fwht]
  rw [inner_decomp_low_high d (fwht f) (fwht h)]
  let a := inner (lowDegMask d (fwht f)) (lowDegMask d (fwht h))
  let c := inner (highDegMask d (fwht f)) (highDegMask d (fwht h))
  have hsq : (a + c) * (a + c) ≤ 2 * (a * a + c * c) := by
    have hnn : 0 ≤ (a - c) * (a - c) := int_sq_nonneg (a - c)
    have heq : (a + c) * (a + c) + (a - c) * (a - c) = 2 * (a * a + c * c) := by grind
    omega
  have hcs1 : a * a ≤ lowWeight d f * lowWeight d h :=
    cauchy_schwarz_bfun (lowDegMask d (fwht f)) (lowDegMask d (fwht h))
  have hcs2 : c * c ≤ highWeight d f * highWeight d h :=
    cauchy_schwarz_bfun (highDegMask d (fwht f)) (highDegMask d (fwht h))
  have hlh : lowWeight d h ≤ pow2 b * pow2 b := by
    rw [← parseval_bool h hh]; exact lowWeight_le_parseval d h
  have hhf : highWeight d f ≤ pow2 b * pow2 b := by
    have hp := low_plus_high_weight_bool d f hf
    have hl := lowWeight_nonneg d f
    omega
  have hb1 : lowWeight d f * lowWeight d h ≤ lowWeight d f * (pow2 b * pow2 b) :=
    Int.mul_le_mul_of_nonneg_left hlh (lowWeight_nonneg d f)
  have hb2 : highWeight d f * highWeight d h ≤ (pow2 b * pow2 b) * highWeight d h :=
    Int.mul_le_mul_of_nonneg_right hhf (highWeight_nonneg d h)
  have hcomb : a * a + c * c ≤ (pow2 b * pow2 b) * (lowWeight d f + highWeight d h) := by
    have h1 : lowWeight d f * (pow2 b * pow2 b) + (pow2 b * pow2 b) * highWeight d h =
        (pow2 b * pow2 b) * (lowWeight d f + highWeight d h) := by grind
    omega
  change (a + c) * (a + c) ≤ 2 * (pow2 b * pow2 b) * (lowWeight d f + highWeight d h)
  have h2 : 2 * (pow2 b * pow2 b) * (lowWeight d f + highWeight d h) =
      2 * ((pow2 b * pow2 b) * (lowWeight d f + highWeight d h)) := by grind
  rw [h2]
  omega

/-- Exact lower bound on `inner f g` in terms of `sumAbs g` and disagreement with `h = sign(g)`
    when `|g(x)| ≤ M`: `sumAbs g - 2 M · disagree(f, h) ≤ inner f g`. -/
theorem inner_sign_margin_lower {b : Nat} (M : Int) (f h g : BFun b)
    (hf : IsBool f) (hsign : IsSignOf h g) (hM : AbsBounded M g) :
    sumAbs g - 2 * M * disagreeCount f h ≤ inner f g := by
  induction b with
  | zero =>
    cases f with | const u =>
    cases h with | const hv =>
    cases g with | const gv =>
      have hu := int_sq_eq_one_iff u hf
      have hhv := int_sq_eq_one_iff hv hsign.1
      have hhg := hsign.2
      simp only [AbsBounded] at hM
      simp only [sumAbs, disagreeCount, inner]
      by_cases heq : u = hv
      · simp only [heq, ↓reduceIte, Int.mul_zero, Int.sub_zero]
        rw [hhg]; exact Int.le_refl _
      · simp only [heq, ↓reduceIte, Int.mul_one]
        have hneg : u = -hv := by
          rcases hu with rfl | rfl
          · rcases hhv with rfl | rfl
            · exact absurd rfl heq
            · rfl
          · rcases hhv with rfl | rfl
            · rfl
            · exact absurd rfl heq
        rw [hneg, Int.neg_mul, hhg]
        omega
  | succ b ih =>
    cases f with | split f0 f1 =>
    cases h with | split h0 h1 =>
    cases g with | split g0 g1 =>
      simp only [sumAbs, disagreeCount, inner, Int.mul_add]
      have h0 := ih f0 h0 g0 hf.1 hsign.1 hM.1
      have h1 := ih f1 h1 g1 hf.2 hsign.2 hM.2
      omega

/-- **Exact Bounded-Margin Degree-`≤ d` PTF Disagreement Lower Bound:**
    For ANY degree `≤ d` polynomial `g` with `|g(x)| ≤ M` and `h = sign(g)`,
    if `sumAbs g - 2 M · disagree(f, h) ≥ 0`, then
    `(2^b · (sumAbs g - 2 M · disagree(f, h)))^2 ≤ lowWeight d f · (2^b · sumSq g)`! -/
theorem lmn_ptf_disagreement_lower_bound (d : Nat) (M : Int) {b : Nat} (f h g : BFun b)
    (hf : IsBool f) (hsign : IsSignOf h g) (hM : AbsBounded M g) (hdeg : IsDegLe d g)
    (hpos_margin : 0 ≤ sumAbs g - 2 * M * disagreeCount f h) :
    (pow2 b * (sumAbs g - 2 * M * disagreeCount f h)) *
        (pow2 b * (sumAbs g - 2 * M * disagreeCount f h)) ≤
      lowWeight d f * (pow2 b * sumSq g) := by
  have hlow := inner_sign_margin_lower M f h g hf hsign hM
  have hp2 := pow2_nonneg b
  have h1 : pow2 b * (sumAbs g - 2 * M * disagreeCount f h) ≤ pow2 b * inner f g :=
    Int.mul_le_mul_of_nonneg_left hlow hp2
  have h0 : 0 ≤ pow2 b * (sumAbs g - 2 * M * disagreeCount f h) :=
    Int.mul_nonneg hp2 hpos_margin
  have hsq :
      (pow2 b * (sumAbs g - 2 * M * disagreeCount f h)) *
          (pow2 b * (sumAbs g - 2 * M * disagreeCount f h)) ≤
        (pow2 b * inner f g) * (pow2 b * inner f g) :=
    Int.le_trans
      (Int.mul_le_mul_of_nonneg_left h1 h0)
      (Int.mul_le_mul_of_nonneg_right h1 (Int.le_trans h0 h1))
  exact Int.le_trans hsq (lmn_corr_sq_le_lowWeight d f g hdeg)

/-- Count of Fourier coefficients with `|(fwht f)(S)| ≥ T` (i.e. `|hat{f}(S)| ≥ T / 2^b`). -/
def heavyCount (T : Int) : {b : Nat} → BFun b → Int
  | 0, .const v => if T * T ≤ v * v then 1 else 0
  | _ + 1, .split g0 g1 => heavyCount T g0 + heavyCount T g1

theorem heavyCount_nonneg (T : Int) {b : Nat} (g : BFun b) : 0 ≤ heavyCount T g := by
  induction b with
  | zero => cases g; simp only [heavyCount]; split <;> omega
  | succ b ih =>
    cases g with | split g0 g1 =>
      simp only [heavyCount]
      have h0 := ih g0; have h1 := ih g1; omega

/-- **Exact Goldreich–Levin Heavy-Hitter Cardinality Bound (Parseval Packing):**
    `T^2 · #{S : |(fwht f)(S)| ≥ T} ≤ sumSq (fwht f)`.
    For Boolean `f` and `τ = T / 2^b`, `#{S : |hat{f}(S)| ≥ τ} ≤ 1 / τ^2`! -/
theorem gl_heavy_count_bound (T : Int) {b : Nat} (g : BFun b) :
    T * T * heavyCount T g ≤ sumSq g := by
  induction b with
  | zero =>
    cases g with | const v =>
      simp only [heavyCount, sumSq]
      split
      · rename_i h; simpa using h
      · simp [int_sq_nonneg]
  | succ b ih =>
    cases g with | split g0 g1 =>
      simp only [heavyCount, sumSq, Int.mul_add]
      have h0 := ih g0; have h1 := ih g1; omega

theorem gl_heavy_count_bool (T : Int) {b : Nat} (f : BFun b) (hb : IsBool f) :
    T * T * heavyCount T (fwht f) ≤ pow2 b * pow2 b := by
  rw [← parseval_bool f hb]
  exact gl_heavy_count_bound T (fwht f)

/-- **Exact Spectral Markov Inequality (`(d + 1) · W^{> d}[f] ≤ I[f]`):**
    High-degree Fourier weight above degree `d` is bounded by total influence divided by `d + 1`. -/
theorem markov_high_weight_le_spectralDeg (d : Nat) {b : Nat} (g : BFun b) :
    Int.ofNat (d + 1) * sumSq (highDegMask d g) ≤ spectralDeg g := by
  induction b generalizing d with
  | zero => cases g; simp [highDegMask, sumSq, spectralDeg]
  | succ b ih =>
    cases g with | split g0 g1 =>
      cases d with
      | zero =>
        simp only [highDegMask, sumSq, spectralDeg]
        have h0 := ih 0 g0
        have h1 := spectralDeg_nonneg g1
        have h1eq : Int.ofNat 1 = 1 := rfl
        rw [h1eq] at h0 ⊢
        omega
      | succ d' =>
        simp only [highDegMask, sumSq, spectralDeg]
        have h0 := ih (d' + 1) g0
        have h1 := ih d' g1
        have hle1 : sumSq (highDegMask d' g1) ≤ sumSq g1 := by
          have hs := low_plus_high_sumSq d' g1
          have hl := sumSq_nonneg (lowDegMask d' g1)
          omega
        have hcast : Int.ofNat (d' + 2) = Int.ofNat (d' + 1) + 1 := Int.natCast_succ (d' + 1)
        have hstep : Int.ofNat (d' + 2) * sumSq (highDegMask d' g1) ≤ spectralDeg g1 + sumSq g1 := by
          rw [hcast, Int.add_mul, Int.one_mul]
          omega
        have hmul : Int.ofNat (d' + 1 + 1) * (sumSq (highDegMask (d' + 1) g0) + sumSq (highDegMask d' g1)) =
            Int.ofNat (d' + 1 + 1) * sumSq (highDegMask (d' + 1) g0) +
            Int.ofNat (d' + 2) * sumSq (highDegMask d' g1) := by
          rw [Int.mul_add]
        rw [hmul]
        omega

/-- **Exact Influence Lower Bound from Vanishing Low-Degree Weight:**
    If `W^{≤ d}[f]` is small, total influence satisfies `I[f] ≥ (d + 1) · (1 - W^{≤ d}[f])`. -/
theorem spectralDeg_ge_highWeight_mul (d : Nat) {b : Nat} (f : BFun b) (hb : IsBool f) :
    Int.ofNat (d + 1) * (pow2 b * pow2 b - lowWeight d f) ≤ spectralDeg (fwht f) := by
  have hp := low_plus_high_weight_bool d f hb
  have hm := markov_high_weight_le_spectralDeg d (fwht f)
  unfold highWeight at hp
  have heq : pow2 b * pow2 b - lowWeight d f = sumSq (highDegMask d (fwht f)) := by omega
  rw [heq]
  exact hm

/-- **Exact Poincaré Inequality for Balanced Boolean Functions:**
    Any Boolean function with `lowWeight 0 f = 0` (`E[f] = 0`) has `I[f] ≥ 1`. -/
theorem poincare_balanced_bool {b : Nat} (f : BFun b) (hb : IsBool f) (hbal : lowWeight 0 f = 0) :
    pow2 b * pow2 b ≤ spectralDeg (fwht f) := by
  have h := spectralDeg_ge_highWeight_mul 0 f hb
  rw [hbal] at h
  have h1 : Int.ofNat 1 = 1 := rfl
  rw [h1] at h
  omega

theorem sub_add_cancel_left {b : Nat} (lo hi : BFun b) :
    sub (add lo hi) lo = hi := by
  induction b with
  | zero => cases lo; cases hi; simp [add, sub]; omega
  | succ k ih =>
    cases lo with | split l0 l1 =>
    cases hi with | split r0 r1 =>
      simp [add, sub, ih l0 r0, ih l1 r1]

/-- **Exact `L_2` Optimality of Degree-`≤ d` Fourier Truncation:**
    The degree-`≤ d` Fourier truncation achieves the exact LMN `L_2` lower bound. -/
theorem lmn_truncation_error_exact (d : Nat) {b : Nat} (f : BFun b) :
    sumSq (sub (fwht f) (lowDegMask d (fwht f))) = highWeight d f := by
  have h : sub (fwht f) (lowDegMask d (fwht f)) = highDegMask d (fwht f) := by
    have h0 := sub_add_cancel_left (lowDegMask d (fwht f)) (highDegMask d (fwht f))
    rwa [low_plus_high_mask_eq d (fwht f)] at h0
  rw [h]; rfl

/-- Exact point-wise `sumAbs` lower bound from `AbsLowerBounded m g`: `m · 2^b ≤ sumAbs g`. -/
theorem sumAbs_ge_mul_pow2 (m : Int) {b : Nat} (g : BFun b) (hm : AbsLowerBounded m g) :
    m * pow2 b ≤ sumAbs g := by
  induction b with
  | zero =>
    cases g with | const v =>
      simp only [AbsLowerBounded] at hm
      simp only [sumAbs, pow2_zero, Int.mul_one]
      exact hm
  | succ b ih =>
    cases g with | split g0 g1 =>
      simp only [sumAbs, pow2_succ]
      have h0 := ih g0 hm.1
      have h1 := ih g1 hm.2
      grind

/-- Exact `sumSq` upper bound from `AbsBounded M g`: `sumSq g ≤ M^2 · 2^b`. -/
theorem sumSq_le_mul_pow2 (M : Int) (hM0 : 0 ≤ M) {b : Nat} (g : BFun b) (hM : AbsBounded M g) :
    sumSq g ≤ M * M * pow2 b := by
  induction b with
  | zero =>
    cases g with | const v =>
      simp only [AbsBounded] at hM
      simp only [sumSq, pow2_zero, Int.mul_one]
      rw [int_sq_eq_natAbs_sq v]
      have ha : 0 ≤ Int.ofNat v.natAbs := Int.natCast_nonneg _
      exact Int.le_trans
        (Int.mul_le_mul_of_nonneg_left hM ha)
        (Int.mul_le_mul_of_nonneg_right hM hM0)
  | succ b ih =>
    cases g with | split g0 g1 =>
      simp only [sumSq, pow2_succ]
      have h0 := ih g0 hM.1
      have h1 := ih g1 hM.2
      grind

/-- **Exact Disagreement Lower Bound for Unit-Margin (`m ≤ |g(x)| ≤ M`) Degree-`≤ d` PTFs:**
    If `m ≤ |g(x)| ≤ M` everywhere and `m · 2^b - 2 M · disagree(f, h) ≥ 0`, then
    `(m · 2^b - 2 M · disagree(f, h))^2 ≤ M^2 · lowWeight d f`. -/
theorem lmn_bounded_margin_ptf_barrier (d : Nat) (m M : Int) (hM0 : 0 ≤ M)
    {b : Nat} (f h g : BFun b)
    (hf : IsBool f) (hsign : IsSignOf h g)
    (hm : AbsLowerBounded m g) (hM : AbsBounded M g) (hdeg : IsDegLe d g)
    (hpos : 0 ≤ m * pow2 b - 2 * M * disagreeCount f h) :
    (m * pow2 b - 2 * M * disagreeCount f h) * (m * pow2 b - 2 * M * disagreeCount f h) ≤
      M * M * lowWeight d f := by
  have habs := sumAbs_ge_mul_pow2 m g hm
  have hpos_abs : 0 ≤ sumAbs g - 2 * M * disagreeCount f h := by omega
  have hptf := lmn_ptf_disagreement_lower_bound d M f h g hf hsign hM hdeg hpos_abs
  have hsq_le := sumSq_le_mul_pow2 M hM0 g hM
  have hp2 := pow2_nonneg b
  have h1 : pow2 b * (m * pow2 b - 2 * M * disagreeCount f h) ≤
      pow2 b * (sumAbs g - 2 * M * disagreeCount f h) :=
    Int.mul_le_mul_of_nonneg_left (by omega) hp2
  have h0 : 0 ≤ pow2 b * (m * pow2 b - 2 * M * disagreeCount f h) :=
    Int.mul_nonneg hp2 hpos
  have hsq1 :
      (pow2 b * (m * pow2 b - 2 * M * disagreeCount f h)) *
          (pow2 b * (m * pow2 b - 2 * M * disagreeCount f h)) ≤
        lowWeight d f * (pow2 b * (M * M * pow2 b)) := by
    have ha := Int.le_trans
      (Int.mul_le_mul_of_nonneg_left h1 h0)
      (Int.mul_le_mul_of_nonneg_right h1 (Int.le_trans h0 h1))
    have hb := Int.mul_le_mul_of_nonneg_left
      (Int.mul_le_mul_of_nonneg_left hsq_le hp2) (lowWeight_nonneg d f)
    exact Int.le_trans (Int.le_trans ha hptf) hb
  have hpos2 : 0 < pow2 b * pow2 b := Int.mul_pos (pow2_pos b) (pow2_pos b)
  have hlhs : (pow2 b * (m * pow2 b - 2 * M * disagreeCount f h)) *
        (pow2 b * (m * pow2 b - 2 * M * disagreeCount f h)) =
      (pow2 b * pow2 b) * ((m * pow2 b - 2 * M * disagreeCount f h) *
        (m * pow2 b - 2 * M * disagreeCount f h)) := by
    grind
  have hrhs : lowWeight d f * (pow2 b * (M * M * pow2 b)) =
      (pow2 b * pow2 b) * (M * M * lowWeight d f) := by
    grind
  rw [hlhs, hrhs] at hsq1
  exact int_le_of_mul_le_mul_pos_left hpos2 hsq1

-- Axiom audit verification (must report only standard Lean axioms, zero sorryAx)
#print axioms parseval_bool
#print axioms inf_coord_eq_fourier
#print axioms influence_degree_identity
#print axioms noise_stability_fourier
#print axioms lmn_l2_lower_bound_bool
#print axioms lmn_bool_disagreement_lower_bound
#print axioms lmn_ac0_disagreement_lower_bound
#print axioms lmn_bounded_margin_ptf_barrier
#print axioms gl_heavy_count_bool

end BooleanInfluenceNoiseLmn
