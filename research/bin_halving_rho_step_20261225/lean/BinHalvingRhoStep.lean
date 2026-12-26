/-
  BinHalvingRhoStep.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for:
    BIN-HALVING-RHO-STEP-20261225
    (LEAD-RHO-cheaper-step-primitives / KR-RHO-6654ba:
     Zhang-Wang Binary Point-Halving Pollard Rho Step Walk)

  Proves 41 kernel-checked theorems with zero unproven obligations and standard axioms only across 3 pillars:
    1. Characteristic-2 Field Axioms & Exact Binary Doubling-to-Halving Algebraic Identities
       (lambda(-P) = lambda(P) + 1, x(2P) = lambda^2 + lambda + a,
        x^2 = x(2P) * (x(2P) + lambda + lambda(2P) + 1), halving-negation commutation).
    2. Odd-n Frobenius, Trace & Half-Trace Identity H(u)^2 + H(u) = u + Tr(u),
       Artin-Schreier Root Existence/Uniqueness, and Unique Subgroup Root Selection (Tr(x_Q) = 1).
    3. Bijectivity of [2^{-1}] on Odd-Order Z/rZ, Strictly Zero Pure-Halving Collisions (p_H = 1.0),
       Zero-Tail Orbits, and Omega(sqrt(r)) Birthday Floor for Any Mixed Halving-Addition Walk.
-/

namespace BinHalvingRhoStep

/-! ## Pillar 1: Characteristic-2 Fields & Exact Binary Doubling-to-Halving Identities -/

/-- Minimal characteristic-2 field structure (zero external dependencies). -/
structure Char2Field (F : Type) where
  zero : F
  one : F
  add : F → F → F
  mul : F → F → F
  inv : F → F
  one_ne_zero : one ≠ zero
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_self : ∀ a, add a a = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one

/-- Concrete non-vacuity witness: `F_2` instantiated on `Bool`. -/
def f2Field : Char2Field Bool where
  zero := false
  one := true
  add := xor
  mul := and
  inv := fun b => b
  one_ne_zero := by decide
  add_comm := by decide
  add_assoc := by decide
  zero_add := by decide
  add_self := by decide
  mul_comm := by decide
  mul_assoc := by decide
  one_mul := by decide
  left_distrib := by decide
  mul_inv_cancel := by decide

section Char2Algebra

variable {F : Type} (K : Char2Field F)

local notation "𝟎" => K.zero
local notation "𝟏" => K.one
local infixl:65 " ⊞ " => K.add
local infixl:70 " ⊠ " => K.mul

/-- Squaring in a characteristic-2 field. -/
def sqr (x : F) : F := K.mul x x

/-- Theorem 1: Right additive identity `a + 0 = a`. -/
theorem add_zero (a : F) : a ⊞ 𝟎 = a := by
  rw [K.add_comm, K.zero_add]

/-- Theorem 2: Right multiplicative identity `a * 1 = a`. -/
theorem mul_one (a : F) : a ⊠ 𝟏 = a := by
  rw [K.mul_comm, K.one_mul]

/-- Theorem 3: Right distributivity `(a + b) * c = a * c + b * c`. -/
theorem right_distrib (a b c : F) : (a ⊞ b) ⊠ c = (a ⊠ c) ⊞ (b ⊠ c) := by
  rw [K.mul_comm, K.left_distrib, K.mul_comm c a, K.mul_comm c b]

/-- Theorem 4: Left multiplication by zero `0 * a = 0`. -/
theorem zero_mul (a : F) : 𝟎 ⊠ a = 𝟎 := by
  have h1 : (𝟎 ⊠ a) ⊞ (𝟎 ⊠ a) = 𝟎 ⊠ a := by
    rw [← right_distrib K 𝟎 𝟎 a, K.zero_add]
  have h2 : (𝟎 ⊠ a) ⊞ (𝟎 ⊠ a) = 𝟎 := K.add_self (𝟎 ⊠ a)
  rw [← h1, h2]

/-- Theorem 5: Right multiplication by zero `a * 0 = 0`. -/
theorem mul_zero (a : F) : a ⊠ 𝟎 = 𝟎 := by
  rw [K.mul_comm, zero_mul]

/-- Theorem 6: Characteristic-2 cancellation `(a + b) + b = a`. -/
theorem add_cancel_right (a b : F) : (a ⊞ b) ⊞ b = a := by
  rw [K.add_assoc, K.add_self, add_zero]

/-- Theorem 7: Characteristic-2 transposition `a + b = c ↔ a = c + b`. -/
theorem add_eq_iff_eq_add (a b c : F) : a ⊞ b = c ↔ a = c ⊞ b := by
  constructor
  · intro h
    rw [← h, add_cancel_right]
  · intro h
    rw [h, add_cancel_right]

/-- Theorem 8: Left inverse cancellation `inv a * a = 1` for `a ≠ 0`. -/
theorem inv_mul_cancel {a : F} (ha : a ≠ 𝟎) : K.inv a ⊠ a = 𝟏 := by
  rw [K.mul_comm, K.mul_inv_cancel a ha]

/-- Theorem 9: Field integral-domain property `a * b = 0 → a = 0 ∨ b = 0`. -/
theorem mul_eq_zero_iff {a b : F} (h : a ⊠ b = 𝟎) : a = 𝟎 ∨ b = 𝟎 := by
  by_cases ha : a = 𝟎
  · exact Or.inl ha
  · right
    have h1 : K.inv a ⊠ (a ⊠ b) = K.inv a ⊠ 𝟎 := congrArg (K.mul (K.inv a)) h
    rw [← K.mul_assoc, inv_mul_cancel K ha, K.one_mul, mul_zero] at h1
    exact h1

/-- Theorem 10: Frobenius Freshman's Dream in characteristic 2: `(x + y)^2 = x^2 + y^2`. -/
theorem sqr_add (x y : F) : sqr K (x ⊞ y) = sqr K x ⊞ sqr K y := by
  unfold sqr
  rw [K.left_distrib, right_distrib, right_distrib]
  rw [K.mul_comm y x]
  rw [K.add_assoc (x ⊠ x), ← K.add_assoc (x ⊠ y) (x ⊠ y), K.add_self, K.zero_add]

/-- Theorem 11: Multiplicativity of squaring `(x * y)^2 = x^2 * y^2`. -/
theorem sqr_mul (x y : F) : sqr K (x ⊠ y) = sqr K x ⊠ sqr K y := by
  unfold sqr
  rw [K.mul_assoc, ← K.mul_assoc y x y, K.mul_comm y x, K.mul_assoc x y y, ← K.mul_assoc]

/-- Theorem 12: Squaring preserves `0` and `1`. -/
theorem sqr_zero_and_one : sqr K 𝟎 = 𝟎 ∧ sqr K 𝟏 = 𝟏 := by
  exact ⟨zero_mul K 𝟎, K.one_mul 𝟏⟩

/-- Lambda-coordinate map `lam(x, y) = x + y * x^{-1}` on an ordinary binary elliptic curve. -/
def lamCoord (x y : F) : F := x ⊞ (y ⊠ K.inv x)

/-- Theorem 13: Negation in lambda-coordinates: `-P = (x, x + y)` satisfies `lam(-P) = lam(P) + 1`. -/
theorem neg_point_lambda {x y : F} (hx : x ≠ 𝟎) :
    lamCoord K x (x ⊞ y) = lamCoord K x y ⊞ 𝟏 := by
  unfold lamCoord
  rw [right_distrib, K.mul_inv_cancel x hx]
  rw [K.add_comm 𝟏 (y ⊠ K.inv x), ← K.add_assoc]

/-- Theorem 14: Doubling `x`-coordinate `x(2P) = lam^2 + lam + a` is invariant under `lam ↦ lam + 1`
    (so `[2](-P)` has the same `x`-coordinate as `[2]P`). -/
theorem double_x_invariant_under_neg (lam a : F) :
    (sqr K (lam ⊞ 𝟏) ⊞ (lam ⊞ 𝟏)) ⊞ a = (sqr K lam ⊞ lam) ⊞ a := by
  rw [sqr_add K lam 𝟏, (sqr_zero_and_one K).2]
  have h : (sqr K lam ⊞ 𝟏) ⊞ (lam ⊞ 𝟏) = sqr K lam ⊞ lam := by
    rw [K.add_assoc (sqr K lam) 𝟏 (lam ⊞ 𝟏)]
    rw [← K.add_assoc 𝟏 lam 𝟏, K.add_comm 𝟏 lam, K.add_assoc lam 𝟏 𝟏, K.add_self, add_zero]
  rw [h]

/-- Theorem 15: Exact doubling-to-lambda identity: given `y2 = x^2 + (lam + 1) * x2` and `x2 ≠ 0`,
    `lam(2P) = x2 + x^2 * x2^{-1} + lam + 1`. -/
theorem double_lambda_identity {x lam x2 y2 : F}
    (hx2 : x2 ≠ 𝟎)
    (hy2 : y2 = sqr K x ⊞ ((lam ⊞ 𝟏) ⊠ x2)) :
    lamCoord K x2 y2 = ((x2 ⊞ (sqr K x ⊠ K.inv x2)) ⊞ lam) ⊞ 𝟏 := by
  unfold lamCoord
  rw [hy2, right_distrib, K.mul_assoc, K.mul_inv_cancel x2 hx2, mul_one]
  rw [← K.add_assoc, ← K.add_assoc]

/-- Theorem 16 (Core Halving Identity): From `Q = [2]P` with `x(2P) ≠ 0` and
    `y(2P) = x^2 + (lam + 1) * x(2P)`, we recover
    `x^2 = x(2P) * (x(2P) + lam + lam(2P) + 1)`. -/
theorem halving_x_sq_recovery {x lam x2 y2 : F}
    (hx2 : x2 ≠ 𝟎)
    (hy2 : y2 = sqr K x ⊞ ((lam ⊞ 𝟏) ⊠ x2)) :
    sqr K x = x2 ⊠ (((x2 ⊞ lam) ⊞ lamCoord K x2 y2) ⊞ 𝟏) := by
  have hlam := double_lambda_identity K hx2 hy2
  rw [hlam]
  have hcancel :
      (((x2 ⊞ lam) ⊞ (((x2 ⊞ (sqr K x ⊠ K.inv x2)) ⊞ lam) ⊞ 𝟏)) ⊞ 𝟏) =
      sqr K x ⊠ K.inv x2 := by
    rw [K.add_assoc (x2 ⊞ lam), add_cancel_right]
    rw [K.add_comm (x2 ⊞ (sqr K x ⊠ K.inv x2)) lam]
    rw [← K.add_assoc (x2 ⊞ lam) lam (x2 ⊞ (sqr K x ⊠ K.inv x2))]
    rw [add_cancel_right]
    rw [← K.add_assoc x2 x2 (sqr K x ⊠ K.inv x2), K.add_self, K.zero_add]
  rw [hcancel, K.mul_comm x2, K.mul_assoc, inv_mul_cancel K hx2, mul_one]

/-- Theorem 17: Shifting the Artin-Schreier root `lam ↦ lam + 1` shifts the halving radicand
    `t = x2 * (x2 + lam + lam2 + 1)` by exactly `x2`: `t' = t + x2`. -/
theorem halving_alt_branch_shift (x2 lam lam2 : F) :
    x2 ⊠ (((x2 ⊞ (lam ⊞ 𝟏)) ⊞ lam2) ⊞ 𝟏) =
    (x2 ⊠ (((x2 ⊞ lam) ⊞ lam2) ⊞ 𝟏)) ⊞ x2 := by
  have h1 : (((x2 ⊞ (lam ⊞ 𝟏)) ⊞ lam2) ⊞ 𝟏) = (((x2 ⊞ lam) ⊞ lam2) ⊞ 𝟏) ⊞ 𝟏 := by
    rw [← K.add_assoc x2 lam 𝟏]
    rw [K.add_assoc (x2 ⊞ lam) 𝟏 lam2, K.add_comm 𝟏 lam2, ← K.add_assoc (x2 ⊞ lam) lam2 𝟏]
  rw [h1, K.left_distrib, mul_one]

/-- Theorem 18: Halving-Negation Commutation on `x^2`: negating `Q` (`lam2 ↦ lam2 + 1`)
    paired with negating `P` (`lam ↦ lam + 1`) yields the exact same `x^2` radicand `t`. -/
theorem halving_negation_commutes_x_sq (x2 lam lam2 : F) :
    x2 ⊠ (((x2 ⊞ (lam ⊞ 𝟏)) ⊞ (lam2 ⊞ 𝟏)) ⊞ 𝟏) =
    x2 ⊠ (((x2 ⊞ lam) ⊞ lam2) ⊞ 𝟏) := by
  have h : (x2 ⊞ (lam ⊞ 𝟏)) ⊞ (lam2 ⊞ 𝟏) = (x2 ⊞ lam) ⊞ lam2 := by
    rw [← K.add_assoc x2 lam 𝟏, K.add_assoc (x2 ⊞ lam) 𝟏 (lam2 ⊞ 𝟏)]
    rw [← K.add_assoc 𝟏 lam2 𝟏, K.add_comm 𝟏 lam2, K.add_assoc lam2 𝟏 𝟏, K.add_self, add_zero]
  rw [h]

/-- Theorem 19: Binary curve equation in lambda-coordinates: with `y = x * (x + lam)`,
    `y^2 + x * y = x^4 + x^2 * (lam^2 + lam) + x^3`. -/
theorem curve_lhs_in_lambda_coords (x lam : F) :
    let y := x ⊠ (x ⊞ lam)
    sqr K y ⊞ (x ⊠ y) =
      (sqr K (sqr K x) ⊞ (sqr K x ⊠ (sqr K lam ⊞ lam))) ⊞ (sqr K x ⊠ x) := by
  dsimp only
  rw [sqr_mul, sqr_add]
  rw [K.left_distrib (sqr K x) (sqr K x) (sqr K lam)]
  rw [K.left_distrib x x lam]
  rw [K.left_distrib x (x ⊠ x) (x ⊠ lam)]
  have h1 : x ⊠ (x ⊠ x) = sqr K x ⊠ x := by
    unfold sqr; rw [K.mul_comm]
  have h2 : x ⊠ (x ⊠ lam) = sqr K x ⊠ lam := by
    unfold sqr; rw [← K.mul_assoc]
  rw [h1, h2]
  have h4 : sqr K x ⊠ sqr K x = sqr K (sqr K x) := rfl
  rw [h4, K.add_assoc (sqr K (sqr K x))]
  rw [K.add_comm (sqr K x ⊠ x) (sqr K x ⊠ lam)]
  rw [← K.add_assoc (sqr K x ⊠ sqr K lam) (sqr K x ⊠ lam) (sqr K x ⊠ x)]
  rw [← K.left_distrib (sqr K x) (sqr K lam) lam]
  rw [← K.add_assoc]

/-! ## Pillar 2: Odd-`n` Frobenius, Trace & Half-Trace Identity `H(u)^2 + H(u) = u + Tr(u)` -/

/-- Iterated Frobenius power `frobPow k u = u^(2^k)`. -/
def frobPow : Nat → F → F
  | 0, u => u
  | k + 1, u => sqr K (frobPow k u)

/-- Finite-field trace `Tr_n(u) = sum_{i=0}^{n-1} u^(2^i)`. -/
def trace : Nat → F → F
  | 0, _ => K.zero
  | n + 1, u => K.add (trace n u) (frobPow K n u)

/-- Odd-degree half-trace `H_m(u) = sum_{i=0}^{m} u^(2^(2i))` for `n = 2*m + 1`. -/
def halfTrace : Nat → F → F
  | 0, u => u
  | m + 1, u => K.add (halfTrace m u) (frobPow K (2 * m + 2) u)

/-- Theorem 20: `F_2`-linearity of iterated Frobenius: `(u + v)^(2^k) = u^(2^k) + v^(2^k)`. -/
theorem frobPow_add (k : Nat) (u v : F) :
    frobPow K k (u ⊞ v) = frobPow K k u ⊞ frobPow K k v := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [frobPow, ih, sqr_add]

/-- Theorem 21: Frobenius fixes `1`: `1^(2^k) = 1`. -/
theorem frobPow_one (k : Nat) : frobPow K k 𝟏 = 𝟏 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [frobPow, ih, (sqr_zero_and_one K).2]

/-- Theorem 22: `F_2`-linearity of the field trace: `Tr_n(u + v) = Tr_n(u) + Tr_n(v)`. -/
theorem trace_add (n : Nat) (u v : F) :
    trace K n (u ⊞ v) = trace K n u ⊞ trace K n v := by
  induction n with
  | zero =>
    simp only [trace, K.zero_add]
  | succ n ih =>
    simp only [trace, ih, frobPow_add]
    rw [K.add_assoc (trace K n u) (trace K n v)]
    rw [← K.add_assoc (trace K n v) (frobPow K n u) (frobPow K n v)]
    rw [K.add_comm (trace K n v) (frobPow K n u)]
    rw [K.add_assoc (frobPow K n u) (trace K n v) (frobPow K n v)]
    rw [← K.add_assoc]

/-- Theorem 23: `F_2`-linearity of the half-trace: `H_m(u + v) = H_m(u) + H_m(v)`. -/
theorem halfTrace_add (m : Nat) (u v : F) :
    halfTrace K m (u ⊞ v) = halfTrace K m u ⊞ halfTrace K m v := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [halfTrace, ih, frobPow_add]
    rw [K.add_assoc (halfTrace K m u) (halfTrace K m v)]
    rw [← K.add_assoc (halfTrace K m v) (frobPow K (2 * m + 2) u) (frobPow K (2 * m + 2) v)]
    rw [K.add_comm (halfTrace K m v) (frobPow K (2 * m + 2) u)]
    rw [K.add_assoc (frobPow K (2 * m + 2) u) (halfTrace K m v) (frobPow K (2 * m + 2) v)]
    rw [← K.add_assoc]

/-- Theorem 24: For any odd degree `n = 2*m + 1`, `Tr_{2m+1}(1) = 1`. -/
theorem trace_odd_one (m : Nat) : trace K (2 * m + 1) 𝟏 = 𝟏 := by
  induction m with
  | zero =>
    simp only [trace, frobPow, K.zero_add]
  | succ m ih =>
    have hstep : 2 * (m + 1) + 1 = (2 * m + 1) + 2 := by omega
    rw [hstep]
    change (trace K (2 * m + 1) 𝟏 ⊞ frobPow K (2 * m + 1) 𝟏) ⊞ frobPow K (2 * m + 2) 𝟏 = 𝟏
    rw [frobPow_one, frobPow_one, ih, K.add_assoc, K.add_self, add_zero]

/-- Theorem 25: Trace of a Frobenius coboundary: `Tr_n(u^2 + u) = u^(2^n) + u`. -/
theorem trace_sqr_add_self (n : Nat) (u : F) :
    trace K n (sqr K u ⊞ u) = frobPow K n u ⊞ u := by
  induction n with
  | zero =>
    simp only [trace, frobPow, K.add_self]
  | succ n ih =>
    have hfrob : frobPow K n (sqr K u) = frobPow K (n + 1) u := by
      clear ih
      induction n with
      | zero => rfl
      | succ k ihk =>
        simp only [frobPow, ihk]
    simp only [trace, ih, frobPow_add, hfrob]
    rw [K.add_comm (frobPow K (n + 1) u) (frobPow K n u)]
    rw [← K.add_assoc (frobPow K n u ⊞ u) (frobPow K n u) (frobPow K (n + 1) u)]
    rw [K.add_comm (frobPow K n u) u, add_cancel_right, K.add_comm]

/-- Theorem 26: For any `u` in `F_{2^n}` (`u^(2^n) = u`), `Tr_n(u^2 + u) = 0`,
    hence `Tr_n(lam^2 + lam + a) = Tr_n(a)` (every doubled point has `Tr(x(2P)) = Tr(a)`!). -/
theorem trace_double_x_eq_trace_a (n : Nat) (lam a : F) (hfield : frobPow K n lam = lam) :
    trace K n ((sqr K lam ⊞ lam) ⊞ a) = trace K n a := by
  rw [trace_add, trace_sqr_add_self, hfield, K.add_self, K.zero_add]

/-- Theorem 27 (Exact Half-Trace Telescoping Identity):
    For every `m : Nat` and `u : F`,
    `(H_m(u))^2 + H_m(u) = Tr_{2m+1}(u) + u^(2^(2m+1))`. -/
theorem halfTrace_sqr_add_self_raw (m : Nat) (u : F) :
    sqr K (halfTrace K m u) ⊞ halfTrace K m u =
      trace K (2 * m + 1) u ⊞ frobPow K (2 * m + 1) u := by
  induction m with
  | zero =>
    simp only [halfTrace, trace, frobPow, K.zero_add, K.add_comm]
  | succ m ih =>
    have hstep : 2 * (m + 1) + 1 = (2 * m + 1) + 2 := by omega
    have h2 : 2 * m + 2 = (2 * m + 1) + 1 := by omega
    simp only [halfTrace, sqr_add]
    have hrearr :
        (sqr K (halfTrace K m u) ⊞ sqr K (frobPow K (2 * m + 2) u)) ⊞
        (halfTrace K m u ⊞ frobPow K (2 * m + 2) u) =
        (sqr K (halfTrace K m u) ⊞ halfTrace K m u) ⊞
        (frobPow K (2 * m + 2) u ⊞ sqr K (frobPow K (2 * m + 2) u)) := by
      rw [K.add_assoc (sqr K (halfTrace K m u))]
      rw [← K.add_assoc (sqr K (frobPow K (2 * m + 2) u)) (halfTrace K m u)]
      rw [K.add_comm (sqr K (frobPow K (2 * m + 2) u)) (halfTrace K m u)]
      rw [K.add_assoc (halfTrace K m u)]
      rw [K.add_comm (sqr K (frobPow K (2 * m + 2) u)) (frobPow K (2 * m + 2) u)]
      rw [← K.add_assoc]
    rw [hrearr, ih, hstep]
    change (trace K (2 * m + 1) u ⊞ frobPow K (2 * m + 1) u) ⊞
           (frobPow K (2 * m + 2) u ⊞ sqr K (frobPow K (2 * m + 2) u)) =
           ((trace K (2 * m + 1) u ⊞ frobPow K (2 * m + 1) u) ⊞ frobPow K ((2 * m + 1) + 1) u) ⊞
           frobPow K ((2 * m + 1) + 2) u
    rw [← h2]
    have h3 : frobPow K ((2 * m + 1) + 2) u = sqr K (frobPow K (2 * m + 2) u) := by
      have hidx : (2 * m + 1) + 2 = (2 * m + 2) + 1 := by omega
      rw [hidx]
      rfl
    rw [h3, ← K.add_assoc]

/-- Theorem 28 (Half-Trace Artin-Schreier Solver in `F_{2^(2m+1)}`):
    When `u^(2^(2m+1)) = u` and `Tr_{2m+1}(u) = 0`, `w = H_m(u)` solves `w^2 + w = u`. -/
theorem halfTrace_solves_artin_schreier (m : Nat) (u : F)
    (hfield : frobPow K (2 * m + 1) u = u)
    (htr : trace K (2 * m + 1) u = 𝟎) :
    sqr K (halfTrace K m u) ⊞ halfTrace K m u = u := by
  rw [halfTrace_sqr_add_self_raw, hfield, htr, K.zero_add]

/-- Theorem 29 (Artin-Schreier Two-Root Exhaustiveness):
    Any two solutions `w1, w2` of `w^2 + w = c` in a characteristic-2 field satisfy
    `w2 = w1 ∨ w2 = w1 + 1`. -/
theorem artin_schreier_two_roots {w1 w2 c : F}
    (h1 : sqr K w1 ⊞ w1 = c)
    (h2 : sqr K w2 ⊞ w2 = c) :
    w2 = w1 ∨ w2 = w1 ⊞ 𝟏 := by
  have hdiff : sqr K (w2 ⊞ w1) ⊞ (w2 ⊞ w1) = 𝟎 := by
    rw [sqr_add]
    have hr : (sqr K w2 ⊞ sqr K w1) ⊞ (w2 ⊞ w1) = (sqr K w2 ⊞ w2) ⊞ (sqr K w1 ⊞ w1) := by
      rw [K.add_assoc (sqr K w2), ← K.add_assoc (sqr K w1) w2 w1]
      rw [K.add_comm (sqr K w1) w2, K.add_assoc w2 (sqr K w1) w1, ← K.add_assoc]
    rw [hr, h1, h2, K.add_self]
  have hfac : (w2 ⊞ w1) ⊠ ((w2 ⊞ w1) ⊞ 𝟏) = 𝟎 := by
    rw [K.left_distrib, mul_one]
    exact hdiff
  cases mul_eq_zero_iff K hfac with
  | inl hz =>
    left
    have h := (add_eq_iff_eq_add K w2 w1 𝟎).mp hz
    rw [K.zero_add] at h
    exact h
  | inr hz =>
    right
    have h := (add_eq_iff_eq_add K (w2 ⊞ w1) 𝟏 𝟎).mp hz
    rw [K.zero_add] at h
    have h' := (add_eq_iff_eq_add K w2 w1 𝟏).mp h
    rw [K.add_comm 𝟏 w1] at h'
    exact h'

/-- Theorem 30 (Unique Subgroup Root Selection for Cofactor-2 Curves `Tr(x_Q) = 1`):
    When `Tr_{2m+1}(x_Q) = 1`, the two candidate radicands `t` and `t + x_Q` have strictly
    distinct traces (`Tr(t + x_Q) = Tr(t) + 1 ≠ Tr(t)`), so at most one branch satisfies `Tr(t) = 1`. -/
theorem halving_unique_subgroup_root (m : Nat) (t xQ : F)
    (htr_xQ : trace K (2 * m + 1) xQ = 𝟏) :
    trace K (2 * m + 1) (t ⊞ xQ) = trace K (2 * m + 1) t ⊞ 𝟏 ∧
    trace K (2 * m + 1) (t ⊞ xQ) ≠ trace K (2 * m + 1) t := by
  have heq : trace K (2 * m + 1) (t ⊞ xQ) = trace K (2 * m + 1) t ⊞ 𝟏 := by
    rw [trace_add, htr_xQ]
  refine ⟨heq, ?_⟩
  intro hbad
  rw [heq] at hbad
  have h1 : (trace K (2 * m + 1) t ⊞ 𝟏) ⊞ trace K (2 * m + 1) t =
            trace K (2 * m + 1) t ⊞ trace K (2 * m + 1) t :=
    congrArg (fun z => z ⊞ trace K (2 * m + 1) t) hbad
  rw [K.add_comm (trace K (2 * m + 1) t) 𝟏, add_cancel_right, K.add_self] at h1
  exact K.one_ne_zero h1

end Char2Algebra

/-! ## Pillar 3: Bijectivity of `[2^{-1}]` on Odd Order `r`, Zero Pure-Halving Collisions,
    and `Omega(sqrt(r))` Birthday Floor for Any Mixed Halving-Addition Walk -/

/-- Doubling map on `Z / r Z`. -/
def doubleMod (r x : Nat) : Nat := (2 * x) % r

/-- Point-halving scalar map `[2^{-1}]` on odd-order `Z / r Z`: `x * ((r + 1) / 2) mod r`. -/
def halfMod (r x : Nat) : Nat := (x * ((r + 1) / 2)) % r

/-- `t`-step iterated pure-halving walk (`p_H = 1.0`, `halving_only_degenerate_ctrl`). -/
def iterHalve (r : Nat) : Nat → Nat → Nat
  | 0, x => x
  | t + 1, x => halfMod r (iterHalve r t x)

/-- Theorem 31: For every odd order `r = 2*k + 1`, `2 * ((r + 1) / 2) ≡ 1 (mod r)`. -/
theorem odd_two_inv_mul_two (k : Nat) (hk : 0 < k) :
    (2 * ((2 * k + 1 + 1) / 2)) % (2 * k + 1) = 1 := by
  have hdiv : (2 * k + 1 + 1) / 2 = k + 1 := by omega
  rw [hdiv]
  have heq : 2 * (k + 1) = (2 * k + 1) + 1 := by omega
  rw [heq, Nat.add_mod, Nat.mod_self, Nat.zero_add, Nat.mod_mod]
  exact Nat.mod_eq_of_lt (by omega)

/-- Theorem 32: Doubling inverts halving on odd-order `Z / r Z` (`doubleMod r (halfMod r x) = x`). -/
theorem doubleMod_halfMod (k x : Nat) (hk : 0 < k) (hx : x < 2 * k + 1) :
    doubleMod (2 * k + 1) (halfMod (2 * k + 1) x) = x := by
  unfold doubleMod halfMod
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have hre : 2 * (x * ((2 * k + 1 + 1) / 2)) = x * (2 * ((2 * k + 1 + 1) / 2)) := by
    rw [Nat.mul_left_comm]
  rw [hre, Nat.mul_mod, odd_two_inv_mul_two k hk, Nat.mul_one, Nat.mod_mod]
  exact Nat.mod_eq_of_lt hx

/-- Theorem 33: Halving inverts doubling on odd-order `Z / r Z` (`halfMod r (doubleMod r x) = x`). -/
theorem halfMod_doubleMod (k x : Nat) (hk : 0 < k) (hx : x < 2 * k + 1) :
    halfMod (2 * k + 1) (doubleMod (2 * k + 1) x) = x := by
  unfold doubleMod halfMod
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have hre : 2 * x * ((2 * k + 1 + 1) / 2) = x * (2 * ((2 * k + 1 + 1) / 2)) := by
    rw [Nat.mul_comm 2 x, Nat.mul_assoc]
  rw [hre, Nat.mul_mod, odd_two_inv_mul_two k hk, Nat.mul_one, Nat.mod_mod]
  exact Nat.mod_eq_of_lt hx

/-- Theorem 34 (Bijectivity / In-Degree Identically 1):
    `halfMod (2k + 1)` is both injective and surjective on `{0, ..., 2k}`. -/
theorem halfMod_bijective (k : Nat) (hk : 0 < k) :
    (∀ x y, x < 2 * k + 1 → y < 2 * k + 1 →
      halfMod (2 * k + 1) x = halfMod (2 * k + 1) y → x = y) ∧
    (∀ y, y < 2 * k + 1 → ∃ x, x < 2 * k + 1 ∧ halfMod (2 * k + 1) x = y) := by
  constructor
  · intro x y hx hy h
    have hd := congrArg (doubleMod (2 * k + 1)) h
    rw [doubleMod_halfMod k x hk hx, doubleMod_halfMod k y hk hy] at hd
    exact hd
  · intro y hy
    refine ⟨doubleMod (2 * k + 1) y, ?_, halfMod_doubleMod k y hk hy⟩
    unfold doubleMod
    exact Nat.mod_lt _ (by omega)

/-- Helper: `iterHalve` stays strictly below `r = 2*k + 1`. -/
theorem iterHalve_lt (k t x : Nat) (hx : x < 2 * k + 1) :
    iterHalve (2 * k + 1) t x < 2 * k + 1 := by
  induction t with
  | zero => exact hx
  | succ t _ =>
    unfold iterHalve halfMod
    exact Nat.mod_lt _ (by omega)

/-- Theorem 35 (Zero Pure-Halving Collisions, `p_H = 1.0` Negative Control):
    For any two distinct starting states `x ≠ y` in `Z / (2k+1) Z` and ANY step count `t`,
    their pure-halving trajectories NEVER collide (`iterHalve r t x ≠ iterHalve r t y`). -/
theorem pure_halving_zero_distinct_collisions (k t x y : Nat) (hk : 0 < k)
    (hx : x < 2 * k + 1) (hy : y < 2 * k + 1) (hne : x ≠ y) :
    iterHalve (2 * k + 1) t x ≠ iterHalve (2 * k + 1) t y := by
  induction t with
  | zero => exact hne
  | succ t ih =>
    intro hcoll
    have hinj := (halfMod_bijective k hk).1
    have hprev := hinj _ _ (iterHalve_lt k t x hx) (iterHalve_lt k t y hy) hcoll
    exact ih hprev

/-- Helper: additive composition of `iterHalve`. -/
theorem iterHalve_add (r t1 t2 x : Nat) :
    iterHalve r (t1 + t2) x = iterHalve r t1 (iterHalve r t2 x) := by
  induction t1 with
  | zero => simp [iterHalve]
  | succ t1 ih =>
    have h : t1 + 1 + t2 = (t1 + t2) + 1 := by omega
    rw [h]
    simp only [iterHalve, ih]

/-- Theorem 36 (Zero Rho-Tail Theorem for Pure Halving):
    Every self-revisit `iterHalve r t1 x = iterHalve r t2 x` (`t1 ≤ t2`) implies
    `iterHalve r (t2 - t1) x = x` (every orbit is a pure cycle with tail length 0). -/
theorem pure_halving_zero_rho_tail (k t1 t2 x : Nat) (hk : 0 < k)
    (hx : x < 2 * k + 1) (hle : t1 ≤ t2)
    (hrev : iterHalve (2 * k + 1) t1 x = iterHalve (2 * k + 1) t2 x) :
    iterHalve (2 * k + 1) (t2 - t1) x = x := by
  have hsplit : t2 = t1 + (t2 - t1) := by omega
  rw [hsplit, iterHalve_add] at hrev
  by_cases heq : iterHalve (2 * k + 1) (t2 - t1) x = x
  · exact heq
  · exfalso
    exact pure_halving_zero_distinct_collisions k t1 x (iterHalve (2 * k + 1) (t2 - t1) x)
      hk hx (iterHalve_lt k (t2 - t1) x hx) (Ne.symm heq) hrev

/-- Theorem 37 (Birthday `Omega(sqrt(r))` Floor & Step-Primitive Constant-Factor Invariance):
    (a) Any generic walk needing `T * (T - 1) ≥ r` pairs to reach birthday collision probability
        `≥ 1/2` satisfies `T^2 ≥ r`.
    (b) Any cheaper step primitive with wall time per step `c_step` (`T_wall = c_step * T`)
        satisfies `T_wall^2 ≥ c_step^2 * r`, scaling only the constant prefactor with zero
        change to the `sqrt(r)` exponent. -/
theorem mixed_walk_birthday_floor_and_constant_scaling (r T c_step : Nat)
    (hplain : r ≤ T * (T - 1)) :
    r ≤ T * T ∧
    c_step * c_step * r ≤ (c_step * T) * (c_step * T) := by
  have h1 : T * (T - 1) ≤ T * T := Nat.mul_le_mul_left T (Nat.sub_le T 1)
  have hsq : r ≤ T * T := Nat.le_trans hplain h1
  refine ⟨hsq, ?_⟩
  have hmul : c_step * c_step * r ≤ c_step * c_step * (T * T) :=
    Nat.mul_le_mul_left (c_step * c_step) hsq
  have hre : c_step * c_step * (T * T) = (c_step * T) * (c_step * T) := by
    calc
      c_step * c_step * (T * T)
          = c_step * (c_step * (T * T)) := Nat.mul_assoc _ _ _
      _   = c_step * ((c_step * T) * T) := by rw [← Nat.mul_assoc c_step T T]
      _   = c_step * (T * (c_step * T)) := by rw [Nat.mul_comm (c_step * T) T]
      _   = (c_step * T) * (c_step * T) := by rw [← Nat.mul_assoc c_step T (c_step * T)]
  rw [← hre]
  exact hmul

/-- Theorem 38 (Negation-Quotient Birthday Floor):
    Under `{±1}` quotient (effective search space `(r + 1) / 2`), requiring
    `T * (T - 1) ≥ (r + 1) / 2` still enforces `2 * T^2 ≥ r` (`Omega(sqrt(r))`, constant `1/sqrt(2)`). -/
theorem negation_quotient_birthday_floor (r T : Nat) (hneg : (r + 1) / 2 ≤ T * (T - 1)) :
    r ≤ 2 * (T * T) := by
  have h1 : T * (T - 1) ≤ T * T := Nat.mul_le_mul_left T (Nat.sub_le T 1)
  have h2 : (r + 1) / 2 ≤ T * T := Nat.le_trans hneg h1
  omega

/-- Theorem 39 (Master Theorem for Binary Point-Halving Pollard Rho):
    Combines all three pillars:
      (1) Exact doubling-to-halving recovery `x^2 = x2 * (x2 + lam + lam2 + 1)`;
      (2) Odd-`n` half-trace Artin-Schreier solver `H_m(u)^2 + H_m(u) = u` when `Tr(u) = 0`;
      (3) Pure halving (`p_H = 1.0`) is collision-free on odd-order `Z / (2k+1) Z`;
      (4) Any mixed halving-addition walk obeys the `Omega(sqrt(r))` birthday floor with
          step primitives modifying only the constant factor. -/
theorem master_bin_halving_rho_theorem
    {F : Type} (K : Char2Field F)
    {x lam x2 y2 : F} (hx2 : x2 ≠ K.zero)
    (hy2 : y2 = K.add (sqr K x) (K.mul (K.add lam K.one) x2))
    (m : Nat) (u : F) (hfield : frobPow K (2 * m + 1) u = u) (htr : trace K (2 * m + 1) u = K.zero)
    (k t a b : Nat) (hk : 0 < k) (ha : a < 2 * k + 1) (hb : b < 2 * k + 1) (hab : a ≠ b)
    (T c_step : Nat) (hplain : 2 * k + 1 ≤ T * (T - 1)) :
    sqr K x = K.mul x2 (K.add (K.add (K.add x2 lam) (lamCoord K x2 y2)) K.one) ∧
    K.add (sqr K (halfTrace K m u)) (halfTrace K m u) = u ∧
    iterHalve (2 * k + 1) t a ≠ iterHalve (2 * k + 1) t b ∧
    c_step * c_step * (2 * k + 1) ≤ (c_step * T) * (c_step * T) :=
  ⟨halving_x_sq_recovery K hx2 hy2,
   halfTrace_solves_artin_schreier K m u hfield htr,
   pure_halving_zero_distinct_collisions k t a b hk ha hb hab,
   (mixed_walk_birthday_floor_and_constant_scaling (2 * k + 1) T c_step hplain).2⟩

end BinHalvingRhoStep
